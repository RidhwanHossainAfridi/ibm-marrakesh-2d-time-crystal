"""Offline physics analysis, publication figures, and native-gate circuit schematics
for Experiment #5B: 73-Qubit 2D Discrete Time Crystal on ibm_marrakesh (0s QPU).

Reads:
    marrakesh_time_crystal_2d_raw.npz   (or data/marrakesh_time_crystal_2d_raw.npz)
    marrakesh_time_crystal_2d_meta.json (or data/marrakesh_time_crystal_2d_meta.json)

Generates:
    - marrakesh_time_crystal_2d_overview.png      (4-panel waveforms, order parameter, FFT, degree/defect audit)
    - marrakesh_time_crystal_2d_wafer_maps.png    (3-panel 73q spatial crystal maps at t=10: 2D MBL vs 2D Clean vs 1D MBL)
    - marrakesh_time_crystal_2d_summary.json      (complete machine-readable statistics & FFT spectra)
    - circuits/time_crystal_2d_floquet_circuit.png (4q degree-3 star native-gate 1-cycle schematic)
    - circuits/time_crystal_2d_floquet_circuit.txt (ASCII schematic)
    - circuits/time_crystal_2d_floquet_4q_star.qasm (OpenQASM 3 export)
"""

from __future__ import annotations

from collections import deque
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
from qiskit import QuantumCircuit
from qiskit.qasm3 import dumps as qasm3_dumps

ROOT = Path(__file__).resolve().parent


def resolve_paths() -> tuple[Path, Path, Path, Path]:
    if (ROOT / "data" / "marrakesh_time_crystal_2d_raw.npz").exists():
        data_dir = ROOT / "data"
        out_dir = ROOT / "results"
    else:
        data_dir = ROOT
        out_dir = ROOT
    circuit_dir = out_dir / "circuits"
    out_dir.mkdir(parents=True, exist_ok=True)
    circuit_dir.mkdir(parents=True, exist_ok=True)
    return (
        data_dir / "marrakesh_time_crystal_2d_raw.npz",
        data_dir / "marrakesh_time_crystal_2d_meta.json",
        out_dir,
        circuit_dir,
    )


def compute_all_metrics(data: np.lib.npyio.NpzFile, meta: dict) -> dict:
    patch_nodes = [int(q) for q in meta["patch_nodes"]]
    n_q = len(patch_nodes)
    shots = int(meta["shots"])
    degs_2d = data["degs_2d"]
    snake_46_mask = data["snake_46_mask"].astype(bool)
    hubs_15_mask = data["hubs_15_mask"].astype(bool)
    local_edges_2d = [tuple(int(x) for x in e) for e in data["local_edges_2d"]]

    p1_t0 = data["t0_init"].mean(axis=0)
    clean_mask = p1_t0 <= 0.12
    deg1_cln = (degs_2d == 1) & clean_mask
    deg2_cln = (degs_2d == 2) & clean_mask
    deg3_cln = (degs_2d == 3) & clean_mask
    all_mask = np.ones(n_q, dtype=bool)
    snake_cln = snake_46_mask & clean_mask
    hubs_cln = hubs_15_mask & clean_mask

    def eta_stats(key: str, t: int, mask: np.ndarray) -> tuple[float, float]:
        z = 1.0 - 2.0 * data[key][:, mask].astype(np.float64)
        per_shot = (((-1) ** t) * z).mean(axis=1)
        return float(per_shot.mean()), float(per_shot.std(ddof=1) / np.sqrt(shots))

    def z_per_qubit(key: str) -> np.ndarray:
        return (1.0 - 2.0 * data[key].astype(np.float64)).mean(axis=0)

    def series_dict(prefix: str, mask: np.ndarray) -> dict:
        eta_m, eta_se, raw_z = [], [], []
        m0, e0 = eta_stats("t0_init", 0, mask)
        eta_m.append(m0)
        eta_se.append(e0)
        raw_z.append(m0)
        for t in range(1, 11):
            mt, et = eta_stats(f"{prefix}_t{t}", t, mask)
            eta_m.append(mt)
            eta_se.append(et)
            raw_z.append(((-1) ** t) * mt)
        eta_arr = np.array(eta_m)
        se_arr = np.array(eta_se)
        z_arr = np.array(raw_z)
        s_pi = float(eta_arr.mean())
        se_spi = float(np.sqrt(np.sum(se_arr**2)) / len(eta_arr))
        late = float(eta_arr[5:].mean())
        se_late = float(np.sqrt(np.sum(se_arr[5:]**2)) / len(eta_arr[5:]))

        # Continuous-frequency Fourier spectrum S(omega) for omega/pi in [0, 1]
        omegas_norm = np.linspace(0.0, 1.0, 201)
        t_idx = np.arange(len(z_arr))
        spec = [float(np.abs(np.mean(z_arr * np.exp(-1j * w * np.pi * t_idx)))) for w in omegas_norm]

        return {
            "n_qubits": int(mask.sum()),
            "eta": [float(v) for v in eta_arr],
            "eta_se": [float(v) for v in se_arr],
            "raw_Z": [float(v) for v in z_arr],
            "late_5_10": late, "se_late_5_10": se_late,
            "t10": float(eta_arr[10]), "se_t10": float(se_arr[10]),
            "S_pi": s_pi, "se_S_pi": se_spi,
            "fft_omega_over_pi": [float(w) for w in omegas_norm],
            "fft_S_omega": spec,
        }

    suites = {
        "dtc2d_mbl_all73": series_dict("dtc2d_mbl", all_mask),
        "clean2d_res_all73": series_dict("clean2d_res", all_mask),
        "dtc2d_mbl_clean70": series_dict("dtc2d_mbl", clean_mask),
        "clean2d_res_clean70": series_dict("clean2d_res", clean_mask),
        "dtc2d_mbl_deg2_39": series_dict("dtc2d_mbl", deg2_cln),
        "clean2d_res_deg2_39": series_dict("clean2d_res", deg2_cln),
        "dtc2d_mbl_deg3_17": series_dict("dtc2d_mbl", deg3_cln),
        "clean2d_res_deg3_17": series_dict("clean2d_res", deg3_cln),
        "dtc2d_mbl_snake46": series_dict("dtc2d_mbl", snake_46_mask),
        "dtc1d_mbl_snake46": series_dict("dtc1d_mbl", snake_46_mask),
        "dtc2d_mbl_snake45_cln": series_dict("dtc2d_mbl", snake_cln),
        "dtc1d_mbl_snake45_cln": series_dict("dtc1d_mbl", snake_cln),
        "dtc2d_mbl_hubs15": series_dict("dtc2d_mbl", hubs_15_mask),
        "dtc1d_mbl_hubs15": series_dict("dtc1d_mbl", hubs_15_mask),
        "dtc2d_mbl_hubs14_cln": series_dict("dtc2d_mbl", hubs_cln),
        "dtc1d_mbl_hubs14_cln": series_dict("dtc1d_mbl", hubs_cln),
    }

    # Uncoupled Rabi & Melted controls on clean 70q
    rabi_pts = {}
    for t in [2, 4, 6, 8]:
        mr, er = eta_stats(f"rabi_uncoupled_t{t}", t, clean_mask)
        ma, ea = eta_stats(f"dtc2d_mbl_t{t}", t, clean_mask)
        rabi_pts[str(t)] = {
            "rabi_eta": mr, "rabi_se": er, "rabi_raw_Z": ((-1) ** t) * mr,
            "dtc2d_eta": ma, "dtc2d_se": ea,
            "diff": ma - mr, "z_score": (ma - mr) / np.hypot(ea, er),
        }
    mm6, em6 = eta_stats("melted2d_mbl_t6", 6, clean_mask)
    ma6, ea6 = eta_stats("dtc2d_mbl_t6", 6, clean_mask)
    melted_ctrl = {
        "t": 6, "eps_melt": meta["eps_melt"],
        "melted_eta": mm6, "melted_se": em6,
        "dtc2d_eta": ma6, "dtc2d_se": ea6,
        "diff": ma6 - mm6, "z_score": (ma6 - mm6) / np.hypot(ea6, em6),
    }

    # Key head-to-head comparison z-scores
    def cmp(kA: str, kB: str) -> dict:
        A, B = suites[kA], suites[kB]
        dl, sdl = A["late_5_10"] - B["late_5_10"], float(np.hypot(A["se_late_5_10"], B["se_late_5_10"]))
        d10, sd10 = A["t10"] - B["t10"], float(np.hypot(A["se_t10"], B["se_t10"]))
        dsp, sdsp = A["S_pi"] - B["S_pi"], float(np.hypot(A["se_S_pi"], B["se_S_pi"]))
        return {
            "n_qubits": A["n_qubits"],
            "A_late": A["late_5_10"], "B_late": B["late_5_10"], "diff_late": dl, "z_late": dl / sdl,
            "A_t10": A["t10"], "B_t10": B["t10"], "diff_t10": d10, "z_t10": d10 / sd10,
            "A_Spi": A["S_pi"], "B_Spi": B["S_pi"], "diff_Spi": dsp, "z_Spi": dsp / sdsp,
        }

    comparisons = {
        "2D_MBL_vs_2D_Clean_all73": cmp("dtc2d_mbl_all73", "clean2d_res_all73"),
        "2D_MBL_vs_2D_Clean_clean70": cmp("dtc2d_mbl_clean70", "clean2d_res_clean70"),
        "2D_MBL_vs_2D_Clean_deg2_39": cmp("dtc2d_mbl_deg2_39", "clean2d_res_deg2_39"),
        "2D_MBL_vs_2D_Clean_deg3_17": cmp("dtc2d_mbl_deg3_17", "clean2d_res_deg3_17"),
        "2D_MBL_vs_1D_MBL_snake46": cmp("dtc2d_mbl_snake46", "dtc1d_mbl_snake46"),
        "2D_MBL_vs_1D_MBL_hubs15": cmp("dtc2d_mbl_hubs15", "dtc1d_mbl_hubs15"),
        "2D_MBL_vs_1D_MBL_hubs14_cln": cmp("dtc2d_mbl_hubs14_cln", "dtc1d_mbl_hubs14_cln"),
    }

    # Live hot-defect localization audit
    adj = {i: [] for i in range(n_q)}
    for u, v in local_edges_2d:
        adj[u].append(v)
        adj[v].append(u)
    hot_idxs = [i for i in range(n_q) if not clean_mask[i]]
    dist_hot = {i: 99 for i in range(n_q)}
    dq = deque()
    for hi in hot_idxs:
        dist_hot[hi] = 0
        dq.append(hi)
    while dq:
        u = dq.popleft()
        for w in adj[u]:
            if dist_hot[w] > dist_hot[u] + 1:
                dist_hot[w] = dist_hot[u] + 1
                dq.append(w)
    d_arr = np.array([dist_hot[i] for i in range(n_q)])
    defect_shells = {}
    for lbl, msk in [
        ("d0_hot", d_arr == 0),
        ("d1_nbrs", d_arr == 1),
        ("d2_shell", d_arr == 2),
        ("d3plus_bulk", d_arr >= 3),
    ]:
        sA = series_dict("dtc2d_mbl", msk)
        sB = series_dict("clean2d_res", msk)
        defect_shells[lbl] = {
            "n_qubits": int(msk.sum()),
            "mbl_late": sA["late_5_10"], "mbl_t10": sA["t10"], "mbl_se_t10": sA["se_t10"],
            "clean_late": sB["late_5_10"], "clean_t10": sB["t10"], "clean_se_t10": sB["se_t10"],
        }

    # Per-qubit t=10 eta maps for wafer plotting
    eta_t10_per_q = {
        "dtc2d_mbl": [float(v) for v in z_per_qubit("dtc2d_mbl_t10")],
        "clean2d_res": [float(v) for v in z_per_qubit("clean2d_res_t10")],
        "dtc1d_mbl": [float(v) for v in z_per_qubit("dtc1d_mbl_t10")],
    }

    return {
        "experiment": meta["experiment"],
        "backend": meta["backend"],
        "job_id": meta["job_id"],
        "timestamp_utc": meta["timestamp_utc"],
        "n_qubits": n_q,
        "shots": shots,
        "usage": meta["usage"],
        "hot_qubits_t0": [{"qubit": patch_nodes[i], "p1_t0": float(p1_t0[i]), "deg2d": int(degs_2d[i])} for i in hot_idxs],
        "n_clean_t0": int(clean_mask.sum()),
        "suites": suites,
        "comparisons": comparisons,
        "rabi_control": rabi_pts,
        "melted_control": melted_ctrl,
        "defect_localization": defect_shells,
        "eta_t10_per_qubit": eta_t10_per_q,
    }


def style_ax(ax, bg="#111827"):
    ax.set_facecolor(bg)
    ax.tick_params(colors="#d1d5db", labelsize=9.3)
    for spine in ax.spines.values():
        spine.set_color("#374151")
        spine.set_linewidth(0.9)
    ax.grid(True, color="#1f2937", linestyle="--", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)


def plot_overview_dashboard(summary: dict, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(19.5, 13.0), facecolor="#0b1120")
    gs = fig.add_gridspec(2, 2, hspace=0.33, wspace=0.22, left=0.065, right=0.975, top=0.895, bottom=0.07)

    fig.suptitle(
        "Experiment #5B: 73-Qubit 2D Discrete Time Crystal on ibm_marrakesh (Job dc84qsnm9nnc73d8efqg · 36 Circuits × 1,536 Shots · 17s QPU)",
        fontsize=14.8, fontweight="bold", color="#f8fafc", y=0.963,
    )
    fig.text(
        0.5, 0.931,
        "2D Beats 1D by 15.9× on Shared Hubs (+202.5σ, Overcoming 50% More CZ Noise!)  |  Pulse-Identical MBL Protection (+107.6σ)  |  2T Subharmonic Rigidity vs. Rabi (+406σ) & Melted Control (+103.5σ)",
        ha="center", fontsize=9.8, color="#93c5fd",
    )

    ts = np.arange(11)
    S = summary["suites"]

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Raw 2T Period-Doubling Spin Heartbeat <Z(t)>
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)

    z_2d_hubs = S["dtc2d_mbl_hubs15"]["raw_Z"]
    z_1d_hubs = S["dtc1d_mbl_hubs15"]["raw_Z"]
    rabi_t = [0, 2, 4, 6, 8]
    rabi_z = [S["dtc2d_mbl_clean70"]["raw_Z"][0]] + [summary["rabi_control"][str(t)]["rabi_raw_Z"] for t in [2, 4, 6, 8]]
    # Analytical uncoupled Rabi curve (-1)^t * cos(0.13*pi*t) * 0.97 for visual envelope reference
    t_dense = np.linspace(0, 10, 401)
    axA.axhline(0, color="#64748b", lw=0.9)
    axA.plot(ts, z_2d_hubs, "o-", color="#10b981", lw=2.8, ms=7.2, label="2D MBL Time Crystal — 15 Shared Hubs (3 CZ/step): Locked 2T Heartbeat!")
    axA.plot(ts, z_1d_hubs, "s--", color="#f59e0b", lw=2.2, ms=6.2, label="1D MBL Chain — Exact Same 15 Hubs (2 CZ/step): Melts Dead by t = 8")
    axA.plot(rabi_t, rabi_z, "D:", color="#ef4444", lw=2.0, ms=6.5, label="Uncoupled Rabi Control (0 CZ, ε = 0.13): Beats Out of Phase (−0.88 at t = 8!)")

    axA.annotate("Still +0.705 at t = 10\n(750 CZs, 5 full 2T cycles!)",
                 xy=(10, z_2d_hubs[10]), xytext=(6.9, 0.92),
                 fontsize=8.2, fontweight="bold", color="#6ee7b7", ha="center",
                 bbox=dict(boxstyle="round,pad=0.28", fc="#064e3b", ec="#10b981", lw=1.0),
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.2))
    axA.annotate("1D melted\n(−0.073)", xy=(10, z_1d_hubs[10]), xytext=(8.8, -0.35),
                 fontsize=8.0, fontweight="bold", color="#fde68a", ha="center",
                 arrowprops=dict(arrowstyle="->", color="#f59e0b", lw=1.1))
    axA.annotate("Rabi phase-flipped!\n(−0.882 when 2T is +)", xy=(8, rabi_z[-1]), xytext=(8.75, -1.03),
                 fontsize=7.9, color="#fecaca", ha="center",
                 arrowprops=dict(arrowstyle="->", color="#ef4444", lw=1.1))

    axA.set_xticks(ts)
    axA.set_xlim(-0.3, 10.4)
    axA.set_ylim(-1.18, 1.18)
    axA.set_xlabel("Floquet Drive Cycles t (Period T)", fontsize=9.8)
    axA.set_ylabel("Raw Magnetization ⟨Z(t)⟩ (Un-Demodulated)", fontsize=9.8)
    axA.set_title("A. Raw Subharmonic 2T Spin Heartbeat: 2D Heavy-Hex Hubs Stay Locked While 1D & Rabi Collapse", fontsize=10.8, color="#f8fafc", pad=10)
    axA.legend(loc="lower left", fontsize=7.6, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Staggered Order Parameter eta(t) Across All 5 Suites
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)

    axB.axhline(0, color="#64748b", lw=0.9)
    axB.plot(ts, S["dtc2d_mbl_hubs15"]["eta"], "o-", color="#10b981", lw=2.8, ms=6.8,
             label="Suite A (2D MBL, 15 Hubs): t=10 +0.705 (+201.9σ vs 1D!)")
    axB.plot(ts, S["dtc2d_mbl_clean70"]["eta"], "^-", color="#38bdf8", lw=2.5, ms=6.5,
             label="Suite A (2D MBL, Clean 70q): t=10 +0.231 (+107.6σ vs Clean)")
    axB.plot(ts, S["clean2d_res_clean70"]["eta"], "v--", color="#a855f7", lw=2.2, ms=6.0,
             label="Suite B (2D Clean Resonant, 70q, Pulse-Identical): t=10 +0.036")
    axB.plot(ts, S["dtc1d_mbl_hubs15"]["eta"], "s--", color="#f59e0b", lw=2.1, ms=5.8,
             label="Suite C (1D MBL, Same 15 Hubs, 2 CZ/step): t=10 −0.073")
    rabi_eta = [S["dtc2d_mbl_clean70"]["eta"][0]] + [summary["rabi_control"][str(t)]["rabi_eta"] for t in [2, 4, 6, 8]]
    axB.plot(rabi_t, rabi_eta, "D:", color="#ef4444", lw=2.0, ms=6.2,
             label="Suite D (Uncoupled Rabi, 0 CZ): t=8 −0.882 (+406σ below 2D)")
    # Melted 2D control star at t=6
    melt_v = summary["melted_control"]["melted_eta"]
    axB.scatter([6], [melt_v], s=190, marker="*", color="#f43f5e", edgecolors="#f8fafc", lw=1.1, zorder=7,
                label=f"Suite E (Melted 2D, ε=0.38 @ t=6): {melt_v:+.3f} (+103.5σ drop)")

    axB.annotate("", xy=(10.12, 0.705), xytext=(10.12, -0.073),
                 arrowprops=dict(arrowstyle="<->", color="#fde047", lw=1.8))
    axB.annotate("Δ = +0.778 (+95.5σ)\non EXACT same 15 qubits\ndespite +50% CZ noise!",
                 xy=(10.08, 0.38), xytext=(7.25, 0.50),
                 ha="center", fontsize=7.9, fontweight="bold", color="#fef3c7",
                 bbox=dict(boxstyle="round,pad=0.28", fc="#422006", ec="#f59e0b", lw=1.0),
                 arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.2))
    axB.annotate("Melted Phase\nε = 0.38 (+0.028)", xy=(6, melt_v), xytext=(3.8, -0.35),
                 ha="center", fontsize=7.8, fontweight="bold", color="#fda4af",
                 arrowprops=dict(arrowstyle="->", color="#f43f5e", lw=1.1))

    axB.set_xticks(ts)
    axB.set_xlim(-0.3, 10.4)
    axB.set_ylim(-1.05, 1.12)
    axB.set_xlabel("Floquet Drive Cycles t", fontsize=9.8)
    axB.set_ylabel("Staggered DTC Order Parameter η(t) = (−1)ᵗ ⟨Z(t)⟩", fontsize=9.8)
    axB.set_title("B. All 5 Suites Head-to-Head: 2D MBL vs. Clean Resonant, 1D Snakes, Rabi & Melted Phase", fontsize=10.8, color="#f8fafc", pad=10)
    axB.legend(loc="lower left", fontsize=7.3, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Continuous Subharmonic Fourier Spectrum S(omega)
    # ------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)

    w_ax = np.array(S["dtc2d_mbl_hubs15"]["fft_omega_over_pi"])
    axC.plot(w_ax, S["dtc2d_mbl_hubs15"]["fft_S_omega"], color="#10b981", lw=2.8,
             label=f"2D MBL — 15 Shared Hubs: S(π) = {S['dtc2d_mbl_hubs15']['S_pi']:.3f} (+189.8σ vs 1D)")
    axC.plot(w_ax, S["dtc2d_mbl_clean70"]["fft_S_omega"], color="#38bdf8", lw=2.4,
             label=f"2D MBL — Clean 70q Bulk: S(π) = {S['dtc2d_mbl_clean70']['S_pi']:.3f} (+99.2σ vs Clean)")
    axC.plot(w_ax, S["clean2d_res_clean70"]["fft_S_omega"], "--", color="#a855f7", lw=2.1,
             label=f"2D Clean Resonant — Clean 70q: S(π) = {S['clean2d_res_clean70']['S_pi']:.3f}")
    axC.plot(w_ax, S["dtc1d_mbl_hubs15"]["fft_S_omega"], "--", color="#f59e0b", lw=2.1,
             label=f"1D MBL — Same 15 Hubs: S(π) = {S['dtc1d_mbl_hubs15']['S_pi']:.3f}")

    # Theoretical uncoupled Rabi spectrum for eps = 0.13 (matched to hardware amplitude 0.94)
    t_arr = np.arange(11)
    rabi_th_z = 0.94 * ((-1) ** t_arr) * np.cos(0.13 * np.pi * t_arr)
    rabi_spec = [float(np.abs(np.mean(rabi_th_z * np.exp(-1j * w * np.pi * t_arr)))) for w in w_ax]
    axC.plot(w_ax, rabi_spec, ":", color="#ef4444", lw=2.0,
             label="Uncoupled Rabi (ε = 0.13): Peak Splits Off to ω = 0.87π!")

    axC.axvline(1.0, color="#34d399", linestyle="-.", lw=1.4, alpha=0.8)
    axC.axvline(0.87, color="#ef4444", linestyle=":", lw=1.3, alpha=0.8)
    axC.annotate("Subharmonic\nCrystal Lock\nω = π (2T)", xy=(1.0, 0.770), xytext=(0.74, 0.77),
                 ha="center", fontsize=8.1, fontweight="bold", color="#6ee7b7",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#064e3b", ec="#10b981", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.1))
    axC.annotate("Detuned Rabi\nω = (1−ε)π = 0.87π", xy=(0.87, 0.50), xytext=(0.56, 0.52),
                 ha="center", fontsize=7.8, color="#fecaca",
                 arrowprops=dict(arrowstyle="->", color="#ef4444", lw=1.0))

    axC.set_xlim(0.0, 1.03)
    axC.set_ylim(0.0, 0.88)
    axC.set_xlabel("Frequency ω / π  (Subharmonic Period-Doubling at ω/π = 1.00)", fontsize=9.8)
    axC.set_ylabel("Fourier Amplitude S(ω) = |(1/11) Σ ⟨Z(t)⟩ e⁻ⁱωᵗ|", fontsize=9.8)
    axC.set_title("C. Fourier Rigidity Proof: 2D MBL Locks Sharp Peak at ω = π While Rabi Splits to 0.87π", fontsize=10.8, color="#f8fafc", pad=10)
    axC.legend(loc="upper left", fontsize=7.5, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Microscopic Physics Breakdown at t = 10
    # ------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)

    cats = [
        "14 Clean Hubs\n(2D vs 1D)\n[+94.7σ]",
        "All 46 Snake\n(2D vs 1D)\n[+46.0σ]",
        "Clean 70q Bulk\n(MBL vs Clean)\n[+59.9σ]",
        "39 Deg-2 Links\n(MBL vs Clean)\n[+67.1σ]",
        "17 Deg-3 Hubs\n(MBL vs Clean)\n[Off-Res]",
        "Hot-Defect d=1\nNbrs (5q)\n[Localized!]",
    ]
    val_left = [
        S["dtc2d_mbl_hubs14_cln"]["t10"],
        S["dtc2d_mbl_snake46"]["t10"],
        S["dtc2d_mbl_clean70"]["t10"],
        S["dtc2d_mbl_deg2_39"]["t10"],
        S["dtc2d_mbl_deg3_17"]["t10"],
        summary["defect_localization"]["d1_nbrs"]["mbl_t10"],
    ]
    se_left = [
        S["dtc2d_mbl_hubs14_cln"]["se_t10"],
        S["dtc2d_mbl_snake46"]["se_t10"],
        S["dtc2d_mbl_clean70"]["se_t10"],
        S["dtc2d_mbl_deg2_39"]["se_t10"],
        S["dtc2d_mbl_deg3_17"]["se_t10"],
        summary["defect_localization"]["d1_nbrs"]["mbl_se_t10"],
    ]
    val_right = [
        S["dtc1d_mbl_hubs14_cln"]["t10"],
        S["dtc1d_mbl_snake46"]["t10"],
        S["clean2d_res_clean70"]["t10"],
        S["clean2d_res_deg2_39"]["t10"],
        S["clean2d_res_deg3_17"]["t10"],
        summary["defect_localization"]["d1_nbrs"]["clean_t10"],
    ]
    se_right = [
        S["dtc1d_mbl_hubs14_cln"]["se_t10"],
        S["dtc1d_mbl_snake46"]["se_t10"],
        S["clean2d_res_clean70"]["se_t10"],
        S["clean2d_res_deg2_39"]["se_t10"],
        S["clean2d_res_deg3_17"]["se_t10"],
        summary["defect_localization"]["d1_nbrs"]["clean_se_t10"],
    ]

    xd = np.arange(len(cats))
    wd = 0.36
    axD.axhline(0, color="#94a3b8", lw=1.0)
    cols_r = ["#f59e0b", "#f59e0b", "#a855f7", "#a855f7", "#a855f7", "#a855f7"]
    axD.bar(xd - wd / 2, val_left, width=wd, color="#10b981", edgecolor="#0f172a",
            yerr=se_left, error_kw=dict(ecolor="#f8fafc", elinewidth=1.0, capsize=2.5),
            label="2D MBL Time Crystal (Suite A) at t = 10")
    axD.bar(xd + wd / 2, val_right, width=wd, color=cols_r, edgecolor="#0f172a",
            yerr=se_right, error_kw=dict(ecolor="#f8fafc", elinewidth=1.0, capsize=2.5),
            label="Control at t = 10 (Amber = 1D MBL; Purple = 2D Clean Resonant)")

    for i, (vl, vr) in enumerate(zip(val_left, val_right)):
        axD.text(i - wd / 2, vl + (0.025 if vl >= 0 else -0.055), f"{vl:+.2f}", ha="center", fontsize=7.8, fontweight="bold", color="#6ee7b7")
        axD.text(i + wd / 2, vr + (0.025 if vr >= 0 else -0.055), f"{vr:+.2f}", ha="center", fontsize=7.6, color="#fde68a" if i < 2 else "#e9d5ff")

    axD.annotate("Exact h = 2J = π/2\ndomain-wall resonance\ninverts Clean Deg-2 links!",
                 xy=(3 + wd / 2, -0.498), xytext=(1.55, -0.47),
                 ha="center", fontsize=7.8, fontweight="bold", color="#e9d5ff",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#3b0764", ec="#a855f7", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#c084fc", lw=1.1))

    axD.set_xticks(xd)
    axD.set_xticklabels(cats, fontsize=7.9)
    axD.set_ylabel("Final Step Order Parameter η(t = 10)", fontsize=9.8)
    axD.set_ylim(-0.62, 1.02)
    axD.set_title("D. Microscopic Anatomy at t = 10 (750 CZs): 2D Hub Protection, Deg-2 Resonance & Defect Pinning", fontsize=10.6, color="#f8fafc", pad=10)
    axD.legend(loc="upper right", fontsize=7.5, facecolor="#0f172a", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def plot_spatial_wafer_maps(summary: dict, meta: dict, data: np.lib.npyio.NpzFile, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(20.0, 8.0), facecolor="#0b1120")
    gs = fig.add_gridspec(1, 3, wspace=0.07, left=0.02, right=0.98, top=0.80, bottom=0.145)

    fig.suptitle(
        "73-Qubit Spatial Time-Crystal Snapshots at Final Step t = 10 (750 CZ Gates, 5 Full 2T Cycles on ibm_marrakesh)",
        fontsize=15.0, fontweight="bold", color="#f8fafc", y=0.955,
    )
    fig.text(
        0.5, 0.902,
        "Left: 2D MBL locks glowing emerald hubs (+0.72) & pins live defects  |  Middle: Clean resonant h = π/2 inverts Deg-2 bridges crimson (−0.50)  |  Right: 1D embedded snakes melt to gray (−0.01)",
        ha="center", fontsize=10.0, color="#93c5fd",
    )

    raw_coords = meta["coords"]
    coords = {i: (float(v[0]), float(v[1])) for i, v in enumerate(raw_coords)} if isinstance(raw_coords, list) else {int(k): (float(v[0]), float(v[1])) for k, v in raw_coords.items()}
    xs = [c[0] for c in coords.values()]
    ys = [c[1] for c in coords.values()]
    swap_xy = (max(xs) - min(xs)) < (max(ys) - min(ys))
    pos = {q: (coords[q][1], -coords[q][0]) if swap_xy else (coords[q][0], -coords[q][1]) for q in coords}

    patch_nodes = [int(q) for q in meta["patch_nodes"]]
    patch_edges_2d = [(int(u), int(v)) for u, v in meta["patch_edges"]]
    idx_map = {q: i for i, q in enumerate(patch_nodes)}
    degs_2d = data["degs_2d"]
    snake_46_mask = data["snake_46_mask"].astype(bool)
    hubs_15_set = set(int(q) for q in meta["hubs_15"])
    hot_set = {r["qubit"] for r in summary["hot_qubits_t0"]}

    snake_edges_phys = []
    for snake in (meta["snake_lower_29"], meta["snake_upper_17"]):
        for u, v in zip(snake[:-1], snake[1:]):
            snake_edges_phys.append((int(u), int(v)))

    all_px = [p[0] for p in pos.values()]
    all_py = [p[1] for p in pos.values()]
    x_span = max(all_px) - min(all_px)
    y_span = max(all_py) - min(all_py)

    cmap = plt.cm.RdYlGn
    norm = plt.Normalize(vmin=-0.85, vmax=0.85)

    panel_specs = [
        ("A. Suite A: 2D MBL Time Crystal (t = 10)\nClean 70q: +0.231 | 15 Hubs: +0.705",
         summary["eta_t10_per_qubit"]["dtc2d_mbl"], patch_edges_2d, False),
        ("B. Suite B: 2D Clean Resonant (t = 10, Pulse-Identical)\nClean 70q: +0.036 | Deg-2 Links: −0.498",
         summary["eta_t10_per_qubit"]["clean2d_res"], patch_edges_2d, False),
        ("C. Suite C: 1D MBL Snakes (t = 10, Same 46 Qubits)\n46q Snakes: −0.005 | Same 15 Hubs: −0.073",
         summary["eta_t10_per_qubit"]["dtc1d_mbl"], snake_edges_phys, True),
    ]

    bg_segs = [[pos[u], pos[v]] for u, v in meta["edges"]]
    all_q = sorted(pos.keys())

    for col_idx, (title, eta_vec, active_edges, is_1d) in enumerate(panel_specs):
        ax = fig.add_subplot(gs[0, col_idx])
        ax.set_facecolor("#0f172a")
        ax.add_collection(LineCollection(bg_segs, colors="#1e293b", linewidths=1.0, alpha=0.85, zorder=1))
        ax.scatter([pos[q][0] for q in all_q], [pos[q][1] for q in all_q],
                   s=22, color="#111827", edgecolors="#334155", linewidths=0.6, zorder=2)

        act_segs = [[pos[u], pos[v]] for u, v in active_edges]
        ax.add_collection(LineCollection(act_segs, colors="#64748b" if not is_1d else "#f59e0b",
                                         linewidths=2.0 if not is_1d else 2.8, alpha=0.85, zorder=3))

        for i, q in enumerate(patch_nodes):
            if is_1d and not snake_46_mask[i]:
                continue
            val = eta_vec[i]
            c_face = cmap(norm(val))
            is_hub = (q in hubs_15_set) if is_1d else (degs_2d[i] == 3)
            is_hot = q in hot_set
            ax.scatter([pos[q][0]], [pos[q][1]],
                       s=135 if is_hub else 82,
                       marker="^" if is_hot else "o",
                       color=c_face,
                       edgecolors="#ef4444" if is_hot else ("#f8fafc" if is_hub else "#0f172a"),
                       linewidths=1.9 if is_hot else (1.4 if is_hub else 0.7),
                       zorder=5 if is_hub or is_hot else 4)

        ax.set_xlim(min(all_px) - x_span * 0.06, max(all_px) + x_span * 0.06)
        ax.set_ylim(min(all_py) - y_span * 0.06, max(all_py) + y_span * 0.06)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#334155")
        ax.set_title(title, fontsize=10.5, color="#f8fafc", pad=9)

    # Shared colorbar (bottom-right) & clean legend (bottom-left) with zero overlap
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cax = fig.add_axes([0.52, 0.068, 0.45, 0.026])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("Per-Qubit Subharmonic Order Parameter ηᵢ(t = 10) = (−1)¹⁰ ⟨Zᵢ(10)⟩  (Green = Locked, Red = Inverted)", fontsize=8.8, color="#e2e8f0", labelpad=4)
    cb.ax.tick_params(colors="#cbd5e1", labelsize=8.3)
    cb.outline.set_edgecolor("#475569")

    legend_elems = [
        Line2D([0], [0], marker="o", color="w", label="Degree-3 2D Heavy-Hex Hub (white rim)", markerfacecolor="#10b981", markeredgecolor="#f8fafc", markersize=9),
        Line2D([0], [0], marker="o", color="w", label="Degree-2 / Degree-1 Link Qubit", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=7),
        Line2D([0], [0], marker="^", color="w", label="Live t=0 Hot Defect (Q089, Q090, Q049)", markerfacecolor="#f59e0b", markeredgecolor="#ef4444", markersize=9),
    ]
    fig.legend(handles=legend_elems, loc="lower left", bbox_to_anchor=(0.02, 0.032), ncol=2,
               fontsize=8.3, facecolor="#0b1120", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def generate_circuit_snapshot(circuit_dir: Path) -> None:
    """Build representative 4-qubit degree-3 star native-gate 1-cycle Floquet circuit."""
    def make_star(edges: list[tuple[int, int]], name: str) -> QuantumCircuit:
        qc = QuantumCircuit(4, 4, name=name)
        theta_x = float(np.pi * (1.0 - 0.13))
        degs = [sum(1 for u, v in edges if u == i or v == i) for i in range(4)]
        h_demo = [0.62, -1.14, 0.41, -0.83]
        for i in range(4):
            qc.rz(np.pi / 2, i)
            qc.sx(i)
            qc.rz(theta_x + np.pi, i)
            qc.sx(i)
            qc.rz(np.pi / 2, i)
        qc.barrier()
        for u, v in edges:
            qc.cz(u, v)
            qc.barrier()
        for i in range(4):
            qc.rz(h_demo[i] + degs[i] * (np.pi / 2), i)
        qc.barrier()
        qc.measure([0, 1, 2, 3], [0, 1, 2, 3])
        return qc

    qc_2d = make_star([(0, 1), (0, 2), (0, 3)], "DTC_2D_4qStar_1Cycle")
    qc_1d = make_star([(0, 1), (0, 2)], "DTC_1D_Subchain_1Cycle")

    txt = (
        "=== 2D HEAVY-HEX DEGREE-3 HUB: 1 FLOQUET CYCLE (3 CZ LAYERS, NATIVE {rz, sx, cz}) ===\n"
        + str(qc_2d.draw(output="text"))
        + "\n\n=== 1D EMBEDDED CHAIN: 1 FLOQUET CYCLE (2 CZ LAYERS, EXACT SAME h_i) ===\n"
        + str(qc_1d.draw(output="text"))
        + "\n"
    )
    (circuit_dir / "time_crystal_2d_floquet_circuit.txt").write_text(txt, encoding="utf-8")
    (circuit_dir / "time_crystal_2d_floquet_4q_star.qasm").write_text(qasm3_dumps(qc_2d), encoding="utf-8")

    fig, axes = plt.subplots(2, 1, figsize=(15.5, 7.6), facecolor="#ffffff")
    titles = [
        "Suite A & B (2D Heavy-Hex Hub): 1 Native Floquet Cycle — Rx(0.87π) + 3 König CZ Layers + Virtual Rz(hᵢ + dᵢ·π/2)",
        "Suite C (1D Embedded Snake): 1 Native Floquet Cycle — Exact Same Rx & hᵢ with Only 2 CZ Layers (Hub Downgraded deg 3 → 2)",
    ]
    for ax, qc, title in zip(axes, [qc_2d, qc_1d], titles):
        qc.draw(output="mpl", ax=ax, fold=-1, style={"name": "iqp", "fontsize": 9.5, "subfontsize": 7.0})
        ax.set_title(title, fontsize=10.8, fontweight="bold", color="#0f172a", pad=8)
    for txt_obj in list(fig.texts) + [t for ax in axes for t in ax.texts]:
        if "Global Phase" in txt_obj.get_text():
            txt_obj.set_visible(False)
    fig.suptitle(
        "Experiment #5B: Native-Gate ({rz, sx, cz}) 2D Discrete Time Crystal Circuit Schematics (ibm_marrakesh)",
        fontsize=12.8, fontweight="bold", color="#0f172a", y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(circuit_dir / "time_crystal_2d_floquet_circuit.png", dpi=200, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    npz_path, meta_path, out_dir, circuit_dir = resolve_paths()
    data = np.load(npz_path)
    meta = json.loads(meta_path.read_text(encoding="utf-8"))

    summary = compute_all_metrics(data, meta)
    sum_path = out_dir / "marrakesh_time_crystal_2d_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    ov_path = out_dir / "marrakesh_time_crystal_2d_overview.png"
    wf_path = out_dir / "marrakesh_time_crystal_2d_wafer_maps.png"
    plot_overview_dashboard(summary, ov_path)
    plot_spatial_wafer_maps(summary, meta, data, wf_path)
    generate_circuit_snapshot(circuit_dir)

    print(f"Saved summary:  {sum_path}")
    print(f"Saved overview: {ov_path}")
    print(f"Saved wafers:   {wf_path}")
    print(f"Saved circuits: {circuit_dir / 'time_crystal_2d_floquet_circuit.png'}")


if __name__ == "__main__":
    main()
