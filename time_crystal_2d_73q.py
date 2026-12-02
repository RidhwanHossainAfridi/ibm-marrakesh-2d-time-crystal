"""Experiment #5B: 73-Qubit 2D Discrete Time Crystal (DTC) on ibm_marrakesh.

Reuses our forensics-screened 73-qubit, 75-edge 2D heavy-hex web (exact König
3-edge-coloring, 0 SWAPs) to drive a native-gate Floquet Ising Time Crystal
(1 CZ per edge = exact RZZ(+pi/2) via virtual Rz(+pi/2) endpoint compensation)
under deliberate 13% spin-flip detuning (eps = 0.13, theta_x = 0.87*pi):

  - Circuit 0 (1 circuit):  t0_init (|0...0> live readout & hot-defect audit)
  - Suite A (10 circuits):  2D MBL Heavy-Hex DTC (75 CZ/step, random h_i, RMS=0.50*pi, t=1..10)
  - Suite B (10 circuits):  2D Clean Resonant Control (75 CZ/step, 100% pulse-identical to A,
                            uniform h_i = +0.50*pi matching exact RMS=0.50*pi, t=1..10)
  - Suite C (10 circuits):  1D MBL Embedded Snakes (46 clean qubits, 44 CZ/step, 15 interior
                            2D degree-3 hubs downgraded to degree-2, exact same h_i, t=1..10)
  - Suite D (4 circuits):   Uncoupled Rabi Control (0 CZ, eps=0.13, t=2, 4, 6, 8)
  - Suite E (1 circuit):    Melted 2D Control (75 CZ/step, eps=0.38, h_mbl, t=6)

Usage:
    python time_crystal_2d_73q.py --validate   # Exact unitary + 12q sim + 0-SWAP transpile check (0s QPU)
    python time_crystal_2d_73q.py              # Execute all 36 circuits live on ibm_marrakesh (~16-19s QPU)
"""

from __future__ import annotations

import argparse
from collections import deque
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import qiskit
import qiskit_ibm_runtime
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.quantum_info import Operator, Statevector
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from ibm_quantum import get_service

try:
    from qiskit_ibm_runtime.executor_sampler import Sampler
except ImportError:
    from qiskit_ibm_runtime import SamplerV2 as Sampler

SHOTS = 1536
STEPS_FULL = list(range(1, 11))
STEPS_RABI = [2, 4, 6, 8]
EPS_DTC = 0.13
EPS_MELT = 0.38
H_RMS_TARGET = float(0.50 * np.pi)
DISORDER_SEED = 20261202

# Two strictly vertex-disjoint pristine 1D snakes embedded inside the 73q Exp #3 patch
# (avoiding Q089 and Q121, which exhibited elevated idle P(1) in Exp #4B)
SNAKE_LOWER_29 = [
    96, 103, 104, 105, 106, 107, 108, 109, 118, 129, 128, 127, 126, 125,
    124, 123, 136, 143, 144, 145, 146, 147, 148, 149, 150, 151, 138, 131, 132,
]
SNAKE_UPPER_17 = [
    52, 51, 50, 49, 48, 47, 57, 67, 68, 69, 70, 71, 72, 73, 79, 93, 92,
]
HUBS_15 = [105, 107, 109, 127, 125, 123, 143, 147, 151, 51, 49, 47, 67, 69, 71]

PROJECT_ROOT = Path(__file__).resolve().parent
BUTTERFLY_META = PROJECT_ROOT / "marrakesh_butterfly_2d_meta.json"
OUTPUT_NPZ = PROJECT_ROOT / "marrakesh_time_crystal_2d_raw.npz"
OUTPUT_META = PROJECT_ROOT / "marrakesh_time_crystal_2d_meta.json"


def three_edge_color(n_local: int, local_edges: list[tuple[int, int]]) -> list[list[tuple[int, int]]]:
    """Exact König / Kempe-chain 3-edge-coloring for any bipartite graph of max degree <= 3."""
    edge_color: dict[tuple[int, int], int] = {}
    node_inc: list[dict[int, int | None]] = [{0: None, 1: None, 2: None} for _ in range(n_local)]

    def set_color(u: int, v: int, c: int) -> None:
        key = (min(u, v), max(u, v))
        edge_color[key] = c
        node_inc[u][c] = v
        node_inc[v][c] = u

    for u, v in local_edges:
        free_u = [c for c in (0, 1, 2) if node_inc[u][c] is None]
        free_v = [c for c in (0, 1, 2) if node_inc[v][c] is None]
        shared = [c for c in free_u if c in free_v]
        if shared:
            set_color(u, v, shared[0])
            continue

        c1, c2 = free_u[0], free_v[0]
        path = []
        curr, cur_c = v, c1
        while node_inc[curr][cur_c] is not None:
            nxt = node_inc[curr][cur_c]
            path.append((curr, nxt, cur_c))
            curr = nxt
            cur_c = c2 if cur_c == c1 else c1

        for a, b, c in path:
            node_inc[a][c] = None
            node_inc[b][c] = None
        for a, b, c in path:
            set_color(a, b, c2 if c == c1 else c1)
        set_color(u, v, c1)

    layers: list[list[tuple[int, int]]] = [[], [], []]
    for (u, v), c in edge_color.items():
        layers[c].append((u, v))

    for c, layer in enumerate(layers):
        used: set[int] = set()
        for u, v in layer:
            assert u not in used and v not in used, f"Color {c} conflict on {(u, v)}"
            used.update((u, v))
    return layers


def build_1d_snake_layers(
    idx_map: dict[int, int], patch_edge_set: set[tuple[int, int]]
) -> tuple[list[list[tuple[int, int]]], list[tuple[int, int]]]:
    """Build 2 conflict-free CZ layers for the two vertex-disjoint 1D snakes."""
    assert set(SNAKE_LOWER_29).isdisjoint(set(SNAKE_UPPER_17)), "1D snakes overlap!"
    layer0: list[tuple[int, int]] = []
    layer1: list[tuple[int, int]] = []
    all_edges_1d: list[tuple[int, int]] = []

    for snake in (SNAKE_LOWER_29, SNAKE_UPPER_17):
        for step_idx, (u_phys, v_phys) in enumerate(zip(snake[:-1], snake[1:])):
            ek = (min(u_phys, v_phys), max(u_phys, v_phys))
            assert ek in patch_edge_set, f"1D snake edge {ek} missing from 73q patch_edges!"
            u, v = idx_map[u_phys], idx_map[v_phys]
            e_loc = (min(u, v), max(u, v))
            all_edges_1d.append(e_loc)
            if step_idx % 2 == 0:
                layer0.append(e_loc)
            else:
                layer1.append(e_loc)

    for c, layer in enumerate((layer0, layer1)):
        used: set[int] = set()
        for u, v in layer:
            assert u not in used and v not in used, f"1D layer {c} conflict on {(u, v)}"
            used.update((u, v))
    assert len(all_edges_1d) == 44, f"Expected 44 1D edges, got {len(all_edges_1d)}"
    return [layer0, layer1], all_edges_1d


def make_equal_rms_fields(n_q: int, seed: int, rms_target: float) -> tuple[np.ndarray, np.ndarray]:
    """Generate clean uniform (+rms_target) and disordered MBL fields with identical empirical RMS."""
    h_clean = np.full(n_q, rms_target, dtype=np.float64)
    rng = np.random.default_rng(seed)
    raw_mbl = rng.uniform(-np.sqrt(3.0) * rms_target, np.sqrt(3.0) * rms_target, size=n_q)
    h_mbl = raw_mbl * (rms_target / np.sqrt(np.mean(raw_mbl**2)))
    assert abs(np.sqrt(np.mean(h_mbl**2)) - rms_target) < 1e-12
    assert abs(np.sqrt(np.mean(h_clean**2)) - rms_target) < 1e-12
    return h_clean, h_mbl


def build_floquet_circuit(
    n_q: int,
    steps: int,
    eps: float,
    color_layers: list[list[tuple[int, int]]],
    degs: list[int],
    h_vec: np.ndarray,
    name: str,
    measure: bool = True,
) -> QuantumCircuit:
    """Native-gate ({rz, sx, cz}) Floquet Discrete Time Crystal circuit starting from |0...0>."""
    q = QuantumRegister(n_q, "q")
    if measure:
        c = ClassicalRegister(n_q, "meas")
        qc = QuantumCircuit(q, c, name=name)
    else:
        qc = QuantumCircuit(q, name=name)

    if steps == 0:
        if measure:
            qc.measure(q, c)
        return qc

    theta_x = float(np.pi * (1.0 - eps))
    has_z_layer = bool(color_layers) or bool(np.any(h_vec != 0.0))

    for _ in range(steps):
        # 1. Exact native Rx(theta_x) = Rz(pi/2) SX Rz(theta_x + pi) SX Rz(pi/2)
        for i in range(n_q):
            qc.rz(np.pi / 2, q[i])
            qc.sx(q[i])
            qc.rz(theta_x + np.pi, q[i])
            qc.sx(q[i])
            qc.rz(np.pi / 2, q[i])
        qc.barrier(q)

        # 2. Parallel conflict-free CZ layers
        for layer in color_layers:
            for u, v in layer:
                qc.cz(q[u], q[v])
            qc.barrier(q)

        # 3. Exact CZ -> RZZ(+pi/2) phase compensation + longitudinal field
        if has_z_layer:
            for i in range(n_q):
                qc.rz(float(h_vec[i]) + degs[i] * (np.pi / 2), q[i])
            qc.barrier(q)

    if measure:
        qc.measure(q, c)
    return qc


def bitarray_to_bool_matrix(bit_array) -> np.ndarray:
    if hasattr(bit_array, "to_bool_array"):
        return bit_array.to_bool_array(order="little")
    strings = bit_array.get_bitstrings()
    return np.array([[ch == "1" for ch in reversed(s)] for s in strings], dtype=bool)


def run_local_validation() -> None:
    """Exact 1q/2q unitary proofs + 12-qubit closed heavy-hex vs 1D chain simulation (0s QPU)."""
    print("=== 1. EXACT NATIVE UNITARY VERIFICATION (0 QPU SECONDS) ===")
    theta_x = np.pi * (1.0 - EPS_DTC)
    qc_rx_ideal = QuantumCircuit(1)
    qc_rx_ideal.rx(theta_x, 0)
    qc_rx_native = QuantumCircuit(1)
    qc_rx_native.rz(np.pi / 2, 0)
    qc_rx_native.sx(0)
    qc_rx_native.rz(theta_x + np.pi, 0)
    qc_rx_native.sx(0)
    qc_rx_native.rz(np.pi / 2, 0)
    fid_rx = float(abs(np.trace(Operator(qc_rx_ideal).data.conj().T @ Operator(qc_rx_native).data)) / 2.0)

    qc_rzz_ideal = QuantumCircuit(2)
    qc_rzz_ideal.rzz(np.pi / 2, 0, 1)
    qc_rzz_native = QuantumCircuit(2)
    qc_rzz_native.cz(0, 1)
    qc_rzz_native.rz(np.pi / 2, 0)
    qc_rzz_native.rz(np.pi / 2, 1)
    fid_rzz = float(abs(np.trace(Operator(qc_rzz_ideal).data.conj().T @ Operator(qc_rzz_native).data)) / 4.0)

    print(f"  Rx(0.87*pi) native fidelity = {fid_rx:.12f}")
    print(f"  RZZ(+pi/2)  native fidelity = {fid_rzz:.12f}")
    assert fid_rx > 0.999999999, f"Rx fidelity failed: {fid_rx}"
    assert fid_rzz > 0.999999999, f"RZZ fidelity failed: {fid_rzz}"

    print("\n=== 2. EXACT 12-QUBIT 2D HEAVY-HEX vs. 1D CHAIN SIMULATION (NATIVE GATES) ===")
    nq = 12
    e_2d = [(i, (i + 1) % 12) for i in range(12)] + [(0, 5), (6, 11)]
    e_1d = [(i, i + 1) for i in range(11)]
    hubs = [0, 5, 6, 11]
    layers_2d = three_edge_color(nq, e_2d)
    layers_1d = [e_1d[0::2], e_1d[1::2]]
    degs_2d = [sum(1 for u, v in e_2d if u == i or v == i) for i in range(nq)]
    degs_1d = [sum(1 for u, v in e_1d if u == i or v == i) for i in range(nq)]
    degs_0 = [0] * nq

    h_clean_12, h_mbl_12 = make_equal_rms_fields(nq, seed=42, rms_target=H_RMS_TARGET)
    h_zero_12 = np.zeros(nq)

    grid = ((np.arange(1 << nq)[:, None] >> np.arange(nq)[None, :]) & 1)
    z_mat = 1.0 - 2.0 * grid

    def eval_series(eps: float, clayers, degs, hvec, n_steps: int = 10):
        step_qc = build_floquet_circuit(nq, 1, eps, clayers, degs, hvec, name="step", measure=False)
        sv = Statevector.from_int(0, 1 << nq)
        eta_all, eta_hub = [1.0], [1.0]
        for t in range(1, n_steps + 1):
            sv = sv.evolve(step_qc)
            zt = sv.probabilities() @ z_mat
            loc = ((-1) ** t) * zt
            eta_all.append(float(np.mean(loc)))
            eta_hub.append(float(np.mean(loc[hubs])))
        return eta_all, eta_hub

    e_unc_a, _ = eval_series(EPS_DTC, [], degs_0, h_zero_12)
    e_2d_mbl_a, e_2d_mbl_h = eval_series(EPS_DTC, layers_2d, degs_2d, h_mbl_12)
    e_2d_cln_a, e_2d_cln_h = eval_series(EPS_DTC, layers_2d, degs_2d, h_clean_12)
    e_1d_mbl_a, e_1d_mbl_h = eval_series(EPS_DTC, layers_1d, degs_1d, h_mbl_12)
    e_melt_a, _ = eval_series(EPS_MELT, layers_2d, degs_2d, h_mbl_12, n_steps=6)

    m_unc = float(np.mean(e_unc_a[5:]))
    m_2d_mbl = float(np.mean(e_2d_mbl_a[5:]))
    m_2d_cln = float(np.mean(e_2d_cln_a[5:]))
    m_1d_mbl = float(np.mean(e_1d_mbl_a[5:]))
    h_2d_mbl = float(np.mean(e_2d_mbl_h[5:]))
    h_1d_mbl = float(np.mean(e_1d_mbl_h[5:]))
    melt_6 = float(e_melt_a[6])

    print(f"  Uncoupled Rabi (0 CZ)  | late(5..10)={m_unc:+.3f} | t=1..10: " + " ".join(f"{v:+.2f}" for v in e_unc_a[1:]))
    print(f"  2D MBL DTC (12q hex)   | late(5..10)={m_2d_mbl:+.3f} (hubs={h_2d_mbl:+.3f}) | t=1..10: " + " ".join(f"{v:+.2f}" for v in e_2d_mbl_a[1:]))
    print(f"  2D Clean Resonant      | late(5..10)={m_2d_cln:+.3f} (hubs={np.mean(e_2d_cln_h[5:]):+.3f}) | t=1..10: " + " ".join(f"{v:+.2f}" for v in e_2d_cln_a[1:]))
    print(f"  1D MBL Chain (12q)     | late(5..10)={m_1d_mbl:+.3f} (hubs={h_1d_mbl:+.3f}) | t=1..10: " + " ".join(f"{v:+.2f}" for v in e_1d_mbl_a[1:]))
    print(f"  2D Melted (eps=0.38)   | eta(t=6)={melt_6:+.3f}")

    assert m_unc < -0.50, f"Expected Uncoupled late < -0.50, got {m_unc}"
    assert (m_2d_mbl - m_2d_cln) > 0.15, f"Expected 2D MBL - 2D Clean > +0.15, got {m_2d_mbl - m_2d_cln}"
    assert (h_2d_mbl - h_1d_mbl) > 0.25, f"Expected 2D MBL - 1D MBL on hubs > +0.25, got {h_2d_mbl - h_1d_mbl}"
    assert abs(melt_6) < 0.08, f"Expected |Melted(t=6)| < 0.08, got {melt_6}"
    print("  All 4 local 12-qubit DTC physics assertions PASSED!")


def build_specs() -> list[dict]:
    specs = [{"name": "t0_init", "suite": "init", "t": 0, "eps": 0.0}]
    for t in STEPS_FULL:
        specs.append({"name": f"dtc2d_mbl_t{t}", "suite": "dtc2d_mbl", "t": t, "eps": EPS_DTC})
    for t in STEPS_FULL:
        specs.append({"name": f"clean2d_res_t{t}", "suite": "clean2d_res", "t": t, "eps": EPS_DTC})
    for t in STEPS_FULL:
        specs.append({"name": f"dtc1d_mbl_t{t}", "suite": "dtc1d_mbl", "t": t, "eps": EPS_DTC})
    for t in STEPS_RABI:
        specs.append({"name": f"rabi_uncoupled_t{t}", "suite": "rabi_uncoupled", "t": t, "eps": EPS_DTC})
    specs.append({"name": "melted2d_mbl_t6", "suite": "melted2d_mbl", "t": 6, "eps": EPS_MELT})
    return specs


def main() -> None:
    parser = argparse.ArgumentParser(description="Experiment #5B: 73-Qubit 2D Discrete Time Crystal on ibm_marrakesh")
    parser.add_argument("--validate", action="store_true", help="Run exact math + 12q sim + 0-SWAP transpile audit (0s QPU)")
    args = parser.parse_args()

    if args.validate:
        run_local_validation()

    meta_src = next(
        (
            p for p in (
                PROJECT_ROOT / "data" / "marrakesh_time_crystal_2d_meta.json",
                PROJECT_ROOT / "marrakesh_time_crystal_2d_meta.json",
                BUTTERFLY_META,
            )
            if p.exists()
        ),
        None,
    )
    if meta_src is None:
        raise FileNotFoundError("Could not locate 73q patch geometry metadata JSON.")
    bmeta = json.loads(meta_src.read_text(encoding="utf-8"))
    patch_nodes = [int(q) for q in bmeta["patch_nodes"]]
    patch_edges = [(int(u), int(v)) for u, v in bmeta["patch_edges"]]
    n_q = len(patch_nodes)
    assert n_q == 73 and len(patch_edges) == 75, f"Unexpected Exp #3 geometry: {n_q}q, {len(patch_edges)}e"

    service = get_service()
    backend = service.backend("ibm_marrakesh")
    hw_edges = {(min(u, v), max(u, v)) for u, v in backend.coupling_map.get_edges()}
    patch_edge_set = {(min(u, v), max(u, v)) for u, v in patch_edges}
    for ek in patch_edge_set:
        assert ek in hw_edges, f"Patch edge {ek} not found in live ibm_marrakesh coupling_map!"

    idx_map = {q: i for i, q in enumerate(patch_nodes)}
    local_edges_2d = [(min(idx_map[u], idx_map[v]), max(idx_map[u], idx_map[v])) for u, v in patch_edges]
    color_layers_2d = three_edge_color(n_q, local_edges_2d)
    color_layers_1d, local_edges_1d = build_1d_snake_layers(idx_map, patch_edge_set)

    degs_2d = [sum(1 for u, v in local_edges_2d if u == i or v == i) for i in range(n_q)]
    degs_1d = [sum(1 for u, v in local_edges_1d if u == i or v == i) for i in range(n_q)]
    degs_0 = [0] * n_q

    for hq in HUBS_15:
        hi = idx_map[hq]
        assert degs_2d[hi] == 3 and degs_1d[hi] == 2, f"Hub Q{hq} degree mismatch: 2D={degs_2d[hi]}, 1D={degs_1d[hi]}"

    h_clean, h_mbl = make_equal_rms_fields(n_q, DISORDER_SEED, H_RMS_TARGET)
    h_zero = np.zeros(n_q, dtype=np.float64)

    snake_46_set = set(SNAKE_LOWER_29) | set(SNAKE_UPPER_17)
    snake_46_mask = np.array([q in snake_46_set for q in patch_nodes], dtype=bool)
    hubs_15_mask = np.array([q in set(HUBS_15) for q in patch_nodes], dtype=bool)
    assert int(snake_46_mask.sum()) == 46 and int(hubs_15_mask.sum()) == 15

    specs = build_specs()
    circuits: list[QuantumCircuit] = []
    for sp in specs:
        suite, t, eps, name = sp["suite"], sp["t"], sp["eps"], sp["name"]
        if suite == "init":
            qc = build_floquet_circuit(n_q, 0, 0.0, [], degs_0, h_zero, name)
        elif suite == "dtc2d_mbl":
            qc = build_floquet_circuit(n_q, t, eps, color_layers_2d, degs_2d, h_mbl, name)
        elif suite == "clean2d_res":
            qc = build_floquet_circuit(n_q, t, eps, color_layers_2d, degs_2d, h_clean, name)
        elif suite == "dtc1d_mbl":
            qc = build_floquet_circuit(n_q, t, eps, color_layers_1d, degs_1d, h_mbl, name)
        elif suite == "rabi_uncoupled":
            qc = build_floquet_circuit(n_q, t, eps, [], degs_0, h_zero, name)
        elif suite == "melted2d_mbl":
            qc = build_floquet_circuit(n_q, t, eps, color_layers_2d, degs_2d, h_mbl, name)
        else:
            raise ValueError(f"Unknown suite {suite}")
        circuits.append(qc)

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=0,
        initial_layout=patch_nodes,
        routing_method="none",
    )
    isa_circuits = pm.run(circuits)

    print(f"\n=== 3. HARDWARE TRANSPILATION & PULSE-MATCH AUDIT ({len(isa_circuits)} CIRCUITS, {SHOTS} SHOTS) ===")
    print(f"  Backend: {backend.name} | 2D Patch: {n_q}q, {len(local_edges_2d)}e (layers {[len(l) for l in color_layers_2d]})")
    print(f"  1D Snakes: 46q, {len(local_edges_1d)}e (layers {[len(l) for l in color_layers_1d]}) | 15 interior 2D hubs")
    print(f"  Equal-RMS check: RMS(h_mbl)={np.sqrt(np.mean(h_mbl**2))/np.pi:.6f}*pi, RMS(h_clean)={np.sqrt(np.mean(h_clean**2))/np.pi:.6f}*pi")

    transpile_rows = []
    ops_by_name = {}
    for sp, qc in zip(specs, isa_circuits):
        ops = {k: int(v) for k, v in qc.count_ops().items()}
        ops_by_name[sp["name"]] = ops
        assert ops.get("swap", 0) == 0, f"Unexpected SWAP in {sp['name']}!"
        t = sp["t"]
        if sp["suite"] in ("dtc2d_mbl", "clean2d_res", "melted2d_mbl"):
            assert ops.get("cz", 0) == 75 * t, f"CZ count mismatch in {sp['name']}: {ops.get('cz', 0)} != {75 * t}"
            assert ops.get("sx", 0) == 146 * t, f"SX count mismatch in {sp['name']}: {ops.get('sx', 0)} != {146 * t}"
        elif sp["suite"] == "dtc1d_mbl":
            assert ops.get("cz", 0) == 44 * t, f"CZ count mismatch in {sp['name']}: {ops.get('cz', 0)} != {44 * t}"
            assert ops.get("sx", 0) == 146 * t, f"SX count mismatch in {sp['name']}: {ops.get('sx', 0)} != {146 * t}"
        elif sp["suite"] in ("init", "rabi_uncoupled"):
            assert ops.get("cz", 0) == 0, f"Unexpected CZ in {sp['name']}!"
            assert ops.get("sx", 0) == 146 * t, f"SX count mismatch in {sp['name']}: {ops.get('sx', 0)} != {146 * t}"

        transpile_rows.append({
            "name": sp["name"], "suite": sp["suite"], "t": t, "eps": sp["eps"],
            "depth": int(qc.depth()), "cz": ops.get("cz", 0), "sx": ops.get("sx", 0), "rz": ops.get("rz", 0),
        })

    for t in STEPS_FULL:
        op_a = ops_by_name[f"dtc2d_mbl_t{t}"]
        op_b = ops_by_name[f"clean2d_res_t{t}"]
        assert op_a.get("cz", 0) == op_b.get("cz", 0) and op_a.get("sx", 0) == op_b.get("sx", 0), (
            f"Suite A vs Suite B pulse mismatch at t={t}!"
        )
    print(f"  Verified all {len(isa_circuits)} circuits: 0 SWAPs, 100% pulse-matched Suite A vs Suite B (t=10: depth={transpile_rows[10]['depth']}, cz={transpile_rows[10]['cz']}, sx={transpile_rows[10]['sx']}).")

    if args.validate:
        print("\nValidation PASSED! Remove --validate to run Experiment #5B live on ibm_marrakesh.")
        return

    coords = None
    try:
        cfg = backend.configuration()
        if hasattr(cfg, "coords") and cfg.coords is not None:
            coords = [[float(c[0]), float(c[1])] for c in cfg.coords]
    except Exception:
        coords = bmeta.get("coords")

    sampler = Sampler(mode=backend)
    job = sampler.run(isa_circuits, shots=SHOTS)
    job_id = job.job_id()
    print(f"\nSubmitted Job ID: {job_id} ({len(isa_circuits)} circuits x {SHOTS} shots on {n_q} qubits)...", flush=True)
    result = job.result()
    now_utc = datetime.now(timezone.utc)

    mats = {specs[i]["name"]: bitarray_to_bool_matrix(result[i].data.meas) for i in range(len(specs))}

    usage_info: dict = {}
    try:
        usage_info["job_usage_seconds"] = job.usage()
    except Exception:
        pass
    try:
        jm = job.metrics().get("usage", {})
        usage_info["quantum_seconds"] = jm.get("quantum_seconds")
        usage_info["billed_seconds"] = jm.get("seconds")
    except Exception:
        pass
    try:
        acct = service.usage()
        usage_info["quota_consumed_seconds"] = acct.get("usage_consumed_seconds")
        usage_info["quota_limit_seconds"] = acct.get("usage_limit_seconds")
        usage_info["quota_remaining_seconds"] = acct.get("usage_remaining_seconds")
    except Exception:
        pass

    np.savez_compressed(
        OUTPUT_NPZ,
        **mats,
        patch_nodes=np.array(patch_nodes, dtype=np.int16),
        local_edges_2d=np.array(local_edges_2d, dtype=np.int16),
        local_edges_1d=np.array(local_edges_1d, dtype=np.int16),
        degs_2d=np.array(degs_2d, dtype=np.int8),
        degs_1d=np.array(degs_1d, dtype=np.int8),
        h_mbl=h_mbl,
        h_clean=h_clean,
        snake_46_mask=snake_46_mask,
        hubs_15_mask=hubs_15_mask,
    )
    with open(OUTPUT_META, "w", encoding="utf-8") as f:
        json.dump(
            {
                "experiment": "Experiment #5B: 73-Qubit 2D Discrete Time Crystal on ibm_marrakesh",
                "backend": backend.name,
                "job_id": job_id,
                "timestamp_utc": now_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "n_qubits": n_q,
                "shots": SHOTS,
                "eps_dtc": EPS_DTC,
                "eps_melt": EPS_MELT,
                "h_rms_target": H_RMS_TARGET,
                "disorder_seed": DISORDER_SEED,
                "patch_nodes": patch_nodes,
                "patch_edges": patch_edges,
                "color_layers_2d_counts": [len(l) for l in color_layers_2d],
                "color_layers_1d_counts": [len(l) for l in color_layers_1d],
                "snake_lower_29": SNAKE_LOWER_29,
                "snake_upper_17": SNAKE_UPPER_17,
                "hubs_15": HUBS_15,
                "h_mbl": [float(v) for v in h_mbl],
                "h_clean": [float(v) for v in h_clean],
                "edges": bmeta.get("edges"),
                "coords": coords,
                "transpilation": transpile_rows,
                "usage": usage_info,
                "versions": {
                    "qiskit": qiskit.__version__,
                    "qiskit_ibm_runtime": qiskit_ibm_runtime.__version__,
                },
            },
            f,
            indent=2,
        )

    print(f"Saved raw dataset -> {OUTPUT_NPZ.name} & {OUTPUT_META.name}")
    print(f"Usage: {usage_info}\n")

    # Quick live summary printout
    p1_t0 = mats["t0_init"].mean(axis=0)
    clean_mask = p1_t0 <= 0.12
    hot_qs = [(patch_nodes[i], float(p1_t0[i])) for i in range(n_q) if not clean_mask[i]]
    print(f"=== LIVE t=0 READOUT AUDIT: {int(clean_mask.sum())}/{n_q} clean (P1<=0.12) | Hot qubits: {hot_qs} ===")

    def eta_of(key: str, t: int, mask: np.ndarray) -> float:
        z = 1.0 - 2.0 * mats[key][:, mask].astype(np.float64)
        return float(np.mean(((-1) ** t) * z))

    print("\n=== QUICK LIVE SUBHARMONIC ORDER PARAMETER eta(t) = (-1)^t <Z(t)> ===")
    print(f"{'t':>2s} | {'2D_MBL(cln)':>11s} {'2D_Cln(cln)':>11s} | {'2D_MBL(46s)':>11s} {'1D_MBL(46s)':>11s} | {'2D_Hubs15':>10s} {'1D_Hubs15':>10s} | {'Rabi(0CZ)':>10s}")
    for t in [0] + STEPS_FULL:
        if t == 0:
            k = "t0_init"
            print(
                f"{t:2d} | {eta_of(k,0,clean_mask):+11.4f} {eta_of(k,0,clean_mask):+11.4f} | "
                f"{eta_of(k,0,snake_46_mask):+11.4f} {eta_of(k,0,snake_46_mask):+11.4f} | "
                f"{eta_of(k,0,hubs_15_mask):+10.4f} {eta_of(k,0,hubs_15_mask):+10.4f} | {eta_of(k,0,clean_mask):+10.4f}"
            )
            continue
        rabi_str = f"{eta_of(f'rabi_uncoupled_t{t}', t, clean_mask):+10.4f}" if t in STEPS_RABI else f"{'—':>10s}"
        print(
            f"{t:2d} | {eta_of(f'dtc2d_mbl_t{t}', t, clean_mask):+11.4f} {eta_of(f'clean2d_res_t{t}', t, clean_mask):+11.4f} | "
            f"{eta_of(f'dtc2d_mbl_t{t}', t, snake_46_mask):+11.4f} {eta_of(f'dtc1d_mbl_t{t}', t, snake_46_mask):+11.4f} | "
            f"{eta_of(f'dtc2d_mbl_t{t}', t, hubs_15_mask):+10.4f} {eta_of(f'dtc1d_mbl_t{t}', t, hubs_15_mask):+10.4f} | {rabi_str}"
        )
    print(f"\nMelted 2D control (eps=0.38, t=6) on clean bulk: eta(6) = {eta_of('melted2d_mbl_t6', 6, clean_mask):+.4f}")


if __name__ == "__main__":
    main()
