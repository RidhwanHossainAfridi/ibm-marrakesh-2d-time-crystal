# Technical Physics Report — Experiment #5B: 73-Qubit 2D Discrete Time Crystal (`ibm_marrakesh`)

- **Backend:** `ibm_marrakesh` (156-qubit Heron r2, Open Plan)
- **IBM Quantum Job ID:** `dc84qsnm9nnc73d8efqg`
- **Execution Timestamp (UTC):** `2026-12-02T16:56:09Z`
- **Software Versions:** `qiskit 2.6.2`, `qiskit-ibm-runtime 0.52.1`
- **Batch & Billing:** `36 circuits × 1,536 shots = 55,296 shots` (`4,036,608` qubit measurements), **17s QPU billed** (`102s / 600s` cumulative, `498s` remaining)

---

## 1. Exact Native-Gate & Pulse-Match Transpilation Audit (`optimization_level = 0`, `routing_method = "none"`)

Every circuit was bound strictly to `initial_layout = patch_nodes` (`73` physical qubits). Local exact unitary checks verified `Rx(0.87π)` native decomposition fidelity = **`1.000000000000`** and `CZ · (Rz(+π/2) ⊗ Rz(+π/2))` vs. `RZZ(+π/2)` fidelity = **`1.000000000000`**.

| Suite | Circuits (`t`) | Edges / Step | Parallel `CZ` Layers / Step | `CZ` Count (`t = 1..10`) | `√X` Count (`t = 1..10`) | Depth at `t = 10` | SWAPs |
|---|---|---:|---:|---:|---:|---:|---:|
| `t0_init` | `1` (`t = 0`) | `0` | `0` | `0` | `0` | `1` | `0` |
| **Suite A (`dtc2d_mbl`)** | `10` (`t = 1..10`) | `75` | `3` (`[28, 28, 19]`) | `75 · t` (`750` @ `t=10`) | `146 · t` (`1,460` @ `t=10`) | `91` | `0` |
| **Suite B (`clean2d_res`)** | `10` (`t = 1..10`) | `75` | `3` (`[28, 28, 19]`) | `75 · t` (`750` @ `t=10`) | `146 · t` (`1,460` @ `t=10`) | `91` | `0` |
| **Suite C (`dtc1d_mbl`)** | `10` (`t = 1..10`) | `44` | `2` (`[22, 22]`) | `44 · t` (`440` @ `t=10`) | `146 · t` (`1,460` @ `t=10`) | `81` | `0` |
| **Suite D (`rabi_uncoupled`)** | `4` (`t = 2, 4, 6, 8`) | `0` | `0` | `0` | `146 · t` | `41` (`@ t=8`) | `0` |
| **Suite E (`melted2d_mbl`)** | `1` (`t = 6`, `ε = 0.38`) | `75` | `3` (`[28, 28, 19]`) | `450` | `876` | `55` | `0` |

- **Empirical Longitudinal Field RMS:** `RMS(h_mbl) = 0.500000π`, `RMS(h_clean) = 0.500000π` (seed `20261202`).
- **Embedded 1D Benchmark Snakes (disjoint from `Q089`, `Q121`):**
  - Lower 29q snake: `[96, 103, 104, 105, 106, 107, 108, 109, 118, 129, 128, 127, 126, 125, 124, 123, 136, 143, 144, 145, 146, 147, 148, 149, 150, 151, 138, 131, 132]` (`9` interior 2D hubs)
  - Upper 17q snake: `[52, 51, 50, 49, 48, 47, 57, 67, 68, 69, 70, 71, 72, 73, 79, 93, 92]` (`6` interior 2D hubs)

---

## 2. Degree-2 vs. Degree-3 Microscopic Physics Breakdown (`Clean 70q`)

| Sublattice (`Clean`) | Suite | `t = 1` | `t = 2` | `t = 3` | `t = 4` | `t = 5` | `t = 6` | `t = 7` | `t = 8` | `t = 9` | `t = 10` | Late (`5..10`) | `S(ω = π)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Deg-2 Links (`39q`)** | `2D_MBL` | `+0.847` | `+0.816` | `+0.612` | `+0.521` | `+0.296` | `+0.188` | `-0.006` | `-0.059` | `-0.178` | **`-0.161`** | **`+0.013`** | **`+0.350`** |
| **Deg-2 Links (`39q`)** | `2D_Clean` | `+0.842` | `+0.784` | `+0.553` | `+0.404` | `+0.134` | `-0.049` | `-0.268` | `-0.372` | `-0.506` | **`-0.498`** | **`-0.260`** | **`+0.181`** |
| **Deg-3 Hubs (`17q`)** | `2D_MBL` | `+0.832` | `+0.782` | `+0.779` | `+0.815` | `+0.758` | `+0.757` | `+0.709` | `+0.726` | `+0.695` | **`+0.707`** | **`+0.725`** | **`+0.774`** |
| **Deg-3 Hubs (`17q`)** | `2D_Clean` | `+0.839` | `+0.878` | `+0.802` | `+0.835` | `+0.801` | `+0.804` | `+0.759` | `+0.773` | `+0.733` | **`+0.733`** | **`+0.767`** | **`+0.811`** |

- Under uniform clean field $h = +0.50\pi$, every degree-2 link experiences an exact $h = 2J = \pi/2$ domain-wall creation resonance that resonantly inverts the bridges to `-0.498` by `t = 10`. Random MBL disorder detunes this resonance across the 39 bridges by **`+0.273` (`+126.5σ`)** over `t = 5..10` and **`+0.337` (`+67.1σ`)** at `t = 10`.
- Degree-3 hubs have Ising domain-wall cost $3J = 3\pi/4$, which is naturally detuned from $h = \pi/2$, locking them onto a flat **`> +0.70`** plateau across all 10 Floquet cycles in 2D (`+0.707` / `+0.733`) — whereas downgrading those exact hubs from degree 3 to degree 2 in 1D (`Suite C`) destroys that protection completely (`-0.076` at `t = 10`, **`+202.5σ`** below 2D!).

---

## 3. Live `t = 0` Readout Audit & Hot-Defect Spatial Localization

Live `t0_init` measurement caught `70 / 73` qubits pristine (`P₁(0) ≤ 0.12`; earlier suspects `Q121 = 0.113`, `Q073 = 0.0085`, `Q038 = 0.0000`, `Q058 = 0.0143` were healthy) and `3` hot qubits (`Q089 = 0.3789`, `Q090 = 0.2077`, `Q049 = 0.1712`).

| Graph Distance from Hot Sites (`Q089, Q090, Q049`) | Qubits (`N`) | `2D_MBL` Late (`t=5..10`) | `2D_MBL` (`t = 10`) | `2D_Clean` Late (`t=5..10`) | `2D_Clean` (`t = 10`) |
|---|---:|---:|---:|---:|---:|
| `d = 0` (Hot sites themselves) | 3 | `+0.455` | `+0.320` | `+0.494` | `+0.360` |
| **`d = 1` (Immediate neighbors)** | **5** | **`+0.283`** | **`+0.149`** | **`-0.153`** | **`-0.358`** |
| `d = 2` (Next shell) | 4 | **`+0.755`** | **`+0.743`** | `+0.793` | `+0.767` |
| `d ≥ 3` (Far bulk) | 61 | **`+0.317`** | **`+0.204`** | `+0.180` | `+0.020` |

Immediately adjacent (`d = 1`) to the live hardware hot defects, 2D MBL maintains positive crystal order (`+0.149` at `t = 10`) while clean resonant dynamics inverts (`-0.358`), and by `d = 2` the crystal recovers completely (`+0.743`).
