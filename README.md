# 73-Qubit 2D Discrete Time Crystal (`ibm_marrakesh`, Heavy-Hex Lattice)

Live **73-qubit, 75-edge 2D Discrete Time Crystal (DTC)** ($2^{73} \approx 9.4 \times 10^{21}$ computational basis states) driven across **10 full Floquet cycles** (`5` complete `2T` period-doubling beats, `750 CZ` gates, `depth = 91`, **0 SWAPs**) on IBM Quantum's 156-qubit Heron r2 processor (`ibm_marrakesh`) in just **17 seconds** of QPU time (`Job dc84qsnm9nnc73d8efqg`).

Reusing our forensics-screened heavy-hex web from [**Experiment #3 (`ibm-marrakesh-2d-quantum-butterfly`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-2d-quantum-butterfly) with exact **König / Kempe-chain 3-edge-coloring** and a **1-`CZ`-per-edge native Floquet Ising decomposition**, this 36-circuit experiment tests five smoking-gun hallmarks of a 2D non-equilibrium phase of matter in a single hardware job:

1. **2D vs. 1D Topological Protection (`+202.5σ` on the Exact Same 14 Clean Hubs!):** Embedding two pristine 1D snakes (`46` qubits, `44` edges, `2` `CZ` layers/step) directly inside the 73-qubit 2D web (`75` edges, `3` `CZ` layers/step) with identical disorder $h_i$ and `13%` spin-flip detuning (`ε = 0.13`) reveals that the **exact same 14 clean degree-3 heavy-hex junctions** stay locked at **`η(t=10) = +0.7234`** in 2D (`late = +0.7357`, `S(π) = +0.7820`) while melting and inverting to **`-0.0763`** in 1D (`late = +0.0463`, **`15.9×` weaker**)—even though 2D executes **50% more `CZ` gates per hub** (`30` vs. `20` `CZ`s)!
2. **Pulse-Identical Many-Body Localization Protection (`+107.6σ` Late Plateau, `+99.2σ` Subharmonic Peak):** Comparing disordered 2D MBL (**Suite A**) against a **100% pulse-identical** disorder-free resonant control (**Suite B**, identical `750 CZ`s, identical `1,460 √X`s, identical empirical RMS longitudinal field `0.500000π`) proves MBL disorder lifts late-time crystal order from `+0.1908` to **`+0.3398` (`+107.6σ`)** and `t = 10` survival **`6.4×`** (`+0.2307` vs. `+0.0360`, `+59.9σ`).
3. **Subharmonic Rigidity vs. Uncoupled Rabi Beating (`+406.0σ`) & Floquet Melting (`+103.5σ`):** Uncoupled spins (`0 CZ`, `ε = 0.13`) beat straight through zero by `t = 4` (`-0.070`) and invert to **`-0.8822`** at `t = 8` (splitting the Fourier peak off $\omega = \pi$ to $\omega = 0.87\pi$), while driving past the Floquet phase boundary (`ε = 0.38` at `t = 6`) melts the 2D crystal **`16×`** to **`+0.0278`**.
4. **Microscopic Degree-2 Resonance vs. Degree-3 Immunity & Live Hardware Defect Pinning:** Clean uniform field $h = +0.50\pi$ triggers exact $h = 2J = \pi/2$ domain-wall resonance on degree-2 link qubits (inverting them to `-0.4984` at `t = 10`, detuned by **`+0.3371 / +67.1σ`** under MBL), while 3 live `t = 0` hot hardware qubits (`Q089, Q090, Q049`) remain spatially pinned without melting the bulk crystal.

![4-Panel 73-Qubit 2D Discrete Time Crystal Master Dashboard](results/marrakesh_time_crystal_2d_overview.png)

---

## Executive Summary (Job `dc84qsnm9nnc73d8efqg`)

| Metric | Live `ibm_marrakesh` Result |
| :--- | :--- |
| **Backend** | `ibm_marrakesh` (156-qubit Heron r2, Open Plan) |
| **IBM Quantum Job ID** | `dc84qsnm9nnc73d8efqg` (`2026-12-02T16:56:09Z`) |
| **Active 2D Heavy-Hex Web** | **73 qubits, 75 edges** (3 closed 2D hex loops, 3 König `CZ` layers `[28, 28, 19]`, $2^{73} \approx 9.4 \times 10^{21}$ states) |
| **Embedded 1D Benchmark Snakes** | **46 pristine qubits, 44 edges** (`29q` lower + `17q` upper vertex-disjoint snakes, `[22, 22]` `CZ` layers, **15 shared interior 2D hubs**) |
| **Batch Size & QPU Time** | 36 circuits × 1,536 shots (`55,296` shots; `4.04M` qubit measurements); **17 seconds** billed (`102s / 600s` cumulative) |
| **Transpilation & Pulse-Match (`opt = 0`)** | **0 SWAPs** across all 36 circuits; Suite A & B **100% pulse-identical** (`t = 10`: `depth = 91`, `750 CZ`, `1,460 √X`); equal empirical field RMS `0.500000π` |
| **Live `t = 0` Readout Audit** | **`70 / 73`** clean (`P₁(0) ≤ 0.12`, mean `η(0) = +0.9711`); 3 live hot sites (`Q089: 0.379`, `Q090: 0.208`, `Q049: 0.171`) spatially localized |
| **2D vs. 1D on Shared Clean Hubs (14q)** | Late (`t=5..10`): **`+0.7357` vs. `+0.0463`** (**`15.9×`**, **`+202.5σ`**) \| `t = 10`: **`+0.7234` vs. `-0.0763`** (**`+94.7σ`**) \| `S(π)`: **`+0.7820` vs. `+0.3606`** (**`+192.4σ`**) |
| **2D vs. 1D on All 46 Shared Snake Qubits** | Late (`t=5..10`): **`+0.3247` vs. `+0.1315`** (**`2.5×`**, **`+102.5σ`**) \| `t = 10`: **`+0.2093` vs. `-0.0053`** (**`+46.0σ`**) \| `S(π)`: **`+0.5371` vs. `+0.4190`** (**`+97.0σ`**) |
| **2D MBL vs. Pulse-Identical 2D Clean (70q)** | Late (`t=5..10`): **`+0.3398` vs. `+0.1908`** (**`+107.6σ`**) \| `t = 10`: **`+0.2307` vs. `+0.0360`** (**`6.4×`**, **`+59.9σ`**) \| `S(π)`: **`+0.5484` vs. `+0.4568`** (**`+99.2σ`**) |
| **Period-Doubling vs. Uncoupled Rabi (`0 CZ`)** | At `t = 8`: **`+0.3083` vs. `-0.8822`** (**`Δ = +1.1905`, `+406.0σ`**); Rabi crosses zero by `t = 4` (`-0.0699`) |
| **Floquet Melting Transition (`ε = 0.13 → 0.38`)** | At `t = 6`: **`+0.4488` → `+0.0278`** (**`16×` collapse**, **`+103.5σ`**) |

---

## 1. 73-Qubit Spatial Time-Crystal Maps at `t = 10` (`750 CZ` Gates)

![3-Panel 73-Qubit Spatial Time-Crystal Snapshots at Final Step t=10](results/marrakesh_time_crystal_2d_wafer_maps.png)

Looking directly at the 156-qubit wafer at final step `t = 10` (`5` complete `2T` period-doubling cycles) reveals three distinct physical regimes simultaneously:
- **Left (`Suite A: 2D MBL Time Crystal`):** Degree-3 heavy-hex hubs glow bright emerald (`+0.70` to `+0.85`), locking the 2D lattice into rigid `2T` subharmonic oscillation while pinning the three live `t = 0` hot defects (`Q089, Q090, Q049`, red-rimmed triangles) so their `d = 1` neighbors stay positive (`+0.149`) and `d = 2` neighbors recover to `+0.743`.
- **Middle (`Suite B: 2D Clean Resonant Control`, 100% pulse-identical):** Setting uniform longitudinal field $h_i = +0.50\pi$ matches the exact domain-wall creation energy $2J = \pi/2$ on every degree-2 link qubit, turning the degree-2 bridges deep crimson (`mean = -0.498`) while leaving the intrinsically off-resonance degree-3 hubs ($3J = 3\pi/4 \neq \pi/2$) green (`+0.733`).
- **Right (`Suite C: 1D MBL Embedded Snakes`):** Removing the 31 cross-links that weld the two embedded 1D snakes (`46` qubits, `44` edges) into 2D hexagons downgrades all 15 interior hubs from degree `3` to degree `2`. Even though those hubs now suffer **33% fewer `CZ` gates**, the entire 1D backbone melts to neutral gray/pale yellow (`-0.005` overall; `-0.073` on the exact same 15 hubs!).

---

## 2. Native-Gate Floquet Architecture (`1 CZ` per Edge, Exact `fid = 1.000000000000`)

Standard fractional `RZZ(θ)` implementations require `2 CZ` gates per edge (`6` `CZ` layers/cycle), doubling circuit depth and noise. Instead, we exploit the exact identity between IBM Heron's native `CZ` gate and maximal Ising coupling $\text{RZZ}(+\pi/2) = \exp(-i\frac{\pi}{4} Z_u Z_v)$:

$$\text{RZZ}_{u,v}\!\left(+\frac{\pi}{2}\right) = e^{+i\pi/4}\bigl(R_z(+\pi/2) \otimes R_z(+\pi/2)\bigr)\cdot \text{CZ}_{u,v}$$

Because all `CZ` gates and longitudinal $R_z(h_i)$ fields commute in the $Z$-basis, every endpoint compensation $R_z(+\pi/2)$ merges with the site disorder $h_i$ into a **single zero-duration virtual `Rz(h_i + d_i · π/2)` instruction per qubit per cycle**, where $d_i \in \{0, 1, 2, 3\}$ is qubit $i$'s degree in that suite's graph!

Each Floquet cycle $U_F$ executes strictly in `ibm_marrakesh`'s native gate set (`rz`, `sx`, `cz`) at `optimization_level = 0`, `routing_method = "none"`:

$$U_F = \left[\prod_{i=1}^{73} R_z\!\left(h_i + d_i\frac{\pi}{2}\right)\right] \left[\prod_{c=0}^{2}\prod_{(u,v)\in E_c} \text{CZ}_{u,v}\right] \left[\prod_{i=1}^{73} R_x\bigl(\pi(1-\epsilon)\bigr)\right]$$

where $R_x(\theta_x)$ compiles to exact 2-`√X` native Euler form $R_z(\pi/2)\,\sqrt{X}\,R_z(\theta_x + \pi)\,\sqrt{X}\,R_z(\pi/2)$ (verified to `1.000000000000` operator fidelity in `time_crystal_2d_73q.py --validate`).

### Equal-RMS Disorder & Resonance Design
- **Suite A (2D MBL):** $h_i \sim \text{Uniform}[-\frac{\sqrt{3}}{2}\pi,\; +\frac{\sqrt{3}}{2}\pi]$ rescaled so the exact empirical 73-qubit RMS equals `0.500000π`.
- **Suite B (2D Clean Resonant):** $h_i = +0.50\pi$ uniform on all 73 qubits (exact same RMS `0.500000π` and **100% identical physical `CZ` and `√X` pulse counts** at every `t = 1..10`).
- **Suite C (1D MBL):** Exact same `h_i` and `ε = 0.13` applied to the two vertex-disjoint 1D snakes (`SNAKE_LOWER_29` + `SNAKE_UPPER_17`, `46` qubits, `44` edges in 2 `CZ` layers `[22, 22]`).

---

## 3. Complete Experimental Tables (`t = 0..10`)

### 3.1 Staggered Subharmonic Order Parameter $\eta(t) = (-1)^t \langle Z(t) \rangle$

| Step `t` | `2D_MBL` (70q cln) | `2D_Clean` (70q cln) | `2D_MBL` (46q snake) | `1D_MBL` (46q snake) | **`2D_Hubs15`** (`3 CZ`/step) | **`1D_Hubs15`** (`2 CZ`/step) | `Rabi` (`0 CZ`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `+0.9711` | `+0.9711` | `+0.9649` | `+0.9649` | `+0.9474` | `+0.9474` | `+0.9711` |
| `1` | `+0.8430` | `+0.8422` | `+0.8432` | `+0.8498` | `+0.8258` | `+0.8470` | — |
| `2` | `+0.8153` | `+0.7884` | `+0.8081` | `+0.8171` | `+0.7686` | `+0.7907` | `+0.6521` |
| `3` | `+0.6957` | `+0.6679` | `+0.6898` | `+0.6424` | `+0.7730` | `+0.6016` | — |
| `4` | `+0.6683` | `+0.6099` | `+0.6541` | `+0.5455` | **`+0.8051`** | `+0.4747` | **`-0.0699`** |
| `5` | `+0.5086` | `+0.4258` | `+0.5038` | `+0.3516` | **`+0.7587`** | `+0.2842` | — |
| `6` | **`+0.4488`**\* | `+0.3048` | `+0.4363` | `+0.2542` | **`+0.7510`** | `+0.1740` | **`-0.7149`** |
| `7` | `+0.3236` | `+0.1876` | `+0.3127` | `+0.1213` | **`+0.7191`** | `+0.0538` | — |
| `8` | `+0.3083` | `+0.1480` | `+0.2842` | `+0.0698` | **`+0.7190`** | **`-0.0048`** | **`-0.8822`** |
| `9` | `+0.2188` | `+0.0429` | `+0.2020` | `-0.0027` | **`+0.7004`** | `-0.0620` | — |
| **`10`** | **`+0.2307`** | **`+0.0360`** | **`+0.2093`** | **`-0.0053`** | **`+0.7049`** | **`-0.0733`** | — |

*\*Suite E (Melted 2D Control, `ε = 0.38` at `t = 6`) collapsed to **`+0.0278 ± 0.0032`** (`+103.5σ` below `2D_MBL`).*

### 3.2 Head-to-Head Statistical Audit (Shot-Level Standard Errors)

| Comparison | Qubits (`N`) | Late Plateau (`t = 5..10`) | `z` (Late) | Final Step (`t = 10`) | `z` (`t = 10`) | Fourier Peak `S(ω = π)` | `z` (`S(π)`) |
|---|---:|---|---:|---|---:|---|---:|
| **Clean 14 Hubs: `2D_MBL` vs. `1D_MBL`** | 14 | **`+0.7357` vs. `+0.0463`** | **`+202.5σ`** | **`+0.7234` vs. `-0.0763`** | **`+94.7σ`** | **`+0.7820` vs. `+0.3606`** | **`+192.4σ`** |
| **All 15 Hubs: `2D_MBL` vs. `1D_MBL`** | 15 | **`+0.7255` vs. `+0.0620`** | **`+201.9σ`** | **`+0.7049` vs. `-0.0733`** | **`+95.5σ`** | **`+0.7703` vs. `+0.3667`** | **`+189.8σ`** |
| **Shared 46q Snakes: `2D_MBL` vs. `1D_MBL`** | 46 | **`+0.3247` vs. `+0.1315`** | **`+102.5σ`** | **`+0.2093` vs. `-0.0053`** | **`+46.0σ`** | **`+0.5371` vs. `+0.4190`** | **`+97.0σ`** |
| **Clean 70q Bulk: `2D_MBL` vs. `2D_Clean`** | 70 | **`+0.3398` vs. `+0.1908`** | **`+107.6σ`** | **`+0.2307` vs. `+0.0360`** | **`+59.9σ`** | **`+0.5484` vs. `+0.4568`** | **`+99.2σ`** |
| **All 73q Patch: `2D_MBL` vs. `2D_Clean`** | 73 | **`+0.3445` vs. `+0.2033`** | **`+103.1σ`** | **`+0.2344` vs. `+0.0493`** | **`+57.3σ`** | **`+0.5455` vs. `+0.4588`** | **`+94.6σ`** |
| **Deg-2 Links: `2D_MBL` vs. `2D_Clean`** | 39 | **`+0.0132` vs. `-0.2599`** | **`+126.5σ`** | **`-0.1614` vs. `-0.4984`** | **`+67.1σ`** | **`+0.3496` vs. `+0.1814`** | **`+119.5σ`** |
| **Deg-3 Hubs: `2D_MBL` vs. `2D_Clean`** | 17 | `+0.7253` vs. `+0.7673` | `-17.5σ` | `+0.7066` vs. `+0.7328` | `-4.3σ` | `+0.7744` vs. `+0.8106` | `-22.5σ` |

---

## 4. Native-Gate Circuit Schematics (1 Floquet Cycle)

![Native-Gate 2D vs 1D Discrete Time Crystal Circuit Schematics](results/circuits/time_crystal_2d_floquet_circuit.png)

---

## Repository Contents

- **Live 36-Circuit QPU Experiment & Local 12q Validator:** [time_crystal_2d_73q.py](time_crystal_2d_73q.py) (supports `--validate` for exact `Rx`/`RZZ` unitary check + 12q 2D-vs-1D simulation + 0-SWAP pulse-match transpilation audit)
- **Standalone Offline Analyzer, Figure & Circuit Renderer:** [analyze_time_crystal_2d.py](analyze_time_crystal_2d.py)
- **IBM Credentials Loader:** [ibm_quantum.py](ibm_quantum.py)
- **Raw 73-Qubit Dataset (`36 × 1,536 × 73 = 4.04M` live measurements):** [data/marrakesh_time_crystal_2d_raw.npz](data/marrakesh_time_crystal_2d_raw.npz)
- **Patch Geometry, Embedded 1D Snakes, Disorder Vectors & Transpilation Metadata:** [data/marrakesh_time_crystal_2d_meta.json](data/marrakesh_time_crystal_2d_meta.json)
- **Machine-Readable Audit Summary & FFT Spectra (JSON):** [results/marrakesh_time_crystal_2d_summary.json](results/marrakesh_time_crystal_2d_summary.json)
- **Detailed Technical Report:** [results/marrakesh_time_crystal_2d_report.md](results/marrakesh_time_crystal_2d_report.md)
- **Publication Figures & Circuit Artifacts:**
  - [results/marrakesh_time_crystal_2d_overview.png](results/marrakesh_time_crystal_2d_overview.png)
  - [results/marrakesh_time_crystal_2d_wafer_maps.png](results/marrakesh_time_crystal_2d_wafer_maps.png)
  - [results/circuits/time_crystal_2d_floquet_circuit.png](results/circuits/time_crystal_2d_floquet_circuit.png)
  - [results/circuits/time_crystal_2d_floquet_circuit.txt](results/circuits/time_crystal_2d_floquet_circuit.txt)
  - [results/circuits/time_crystal_2d_floquet_4q_star.qasm](results/circuits/time_crystal_2d_floquet_4q_star.qasm)

---

## Reproducing Offline (0s QPU Time, No IBM Account Needed)

All 4,036,608 live qubit measurements (`data/marrakesh_time_crystal_2d_raw.npz`) and hardware metadata (`data/marrakesh_time_crystal_2d_meta.json`) are included so you can reproduce every statistical comparison, Fourier spectrum, wafer map, and circuit schematic locally:

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate
pip install -r requirements.txt

# Re-compute all statistics, FFT spectra, 4-panel dashboard, 3-panel wafer maps & circuit schematics
python analyze_time_crystal_2d.py
```

## Running Fresh Live Data on `ibm_marrakesh`

1. Copy `.env.example` to `.env` and add your IBM Quantum Platform API key.
2. Run the exact unitary + 12-qubit simulation + 0-SWAP transpilation audit (`0s` QPU):
   ```bash
   python time_crystal_2d_73q.py --validate
   ```
3. Execute all 36 circuits live on `ibm_marrakesh` (~17s QPU time):
   ```bash
   python time_crystal_2d_73q.py
   ```

## Related Experiments in This Series

1. [ibm-quantum-chsh-bell-test](https://github.com/RidhwanHossainAfridi/ibm-quantum-chsh-bell-test) — Live CHSH Bell inequality violation (`|S| = 2.6333 ± 0.0235`, `26.93σ`)
2. [blind-brane-5d-interferometer](https://github.com/RidhwanHossainAfridi/blind-brane-5d-interferometer) — Synthetic 5D Golden-Ratio extra-dimensions interferometer (`r = 0.9982`, `-0.4493` / `21.9σ < 0`)
3. [ibm-marrakesh-156q-seismograph](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph) — 156-qubit hardware forensics & live TLS telegraphing map (Exp #1)
4. [ibm-marrakesh-false-vacuum-decay](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay) — 86-qubit False Vacuum Decay & quark-style confinement snake (Exp #2)
5. [ibm-marrakesh-2d-quantum-butterfly](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-2d-quantum-butterfly) — 73-qubit 2D Quantum Butterfly Effect & Lieb–Robinson causality audit (Exp #3)
6. [ibm-marrakesh-dark-physics-autopsy](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-dark-physics-autopsy) — `+28.7σ` zero-gate `XY8` Bell entanglement (`0 CZ`s), Heron r2 Werner ceiling & `ZZ` ghost-bridge autopsy (Exp #4 & #4B)

## License

MIT — see [LICENSE](LICENSE).
