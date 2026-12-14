# Validation Thresholds — `atome-core`

These are the concrete numeric pass/fail gates required before closing each milestone in [ROADMAP.md](ROADMAP.md).

**Quick glossary of units and terms:**
- **pcm:** Per cent mille (`1e-5` reactivity), a standard unit for tiny differences in reactor power balance.
- **CPU oracle:** Exact double-precision (`FP64`) CPU reference run used to verify GPU calculations.
- **RT (Real Time):** Simulation finishes faster than the physical time being simulated (for example, 100 s of reactor transient takes less than 100 s to compute).
- **MMS:** Method of Manufactured Solutions, a mathematical test checking that numerical error shrinks at the expected theoretical rate when the mesh is refined.

---

## M10 — Finish the Current Prototype

| Check | Pass Threshold |
| :--- | :--- |
| CPU 33-group full-core nodal steady state | `<= 10 s` (Apple M2 CPU) |
| CPU 33-group full-core depletion cycle (20–40 steps) | `<= 5 min` |
| CPU 100 s coupled transient | Faster than real time (`< 100 s`) |
| GPU 33-group full-core eigen solve (`G4` / `H100`) | `<= 1 s` |
| GPU full-core coupled thermal-hydraulics solve | `<= 10 s` within `<= 6 GB` VRAM |
| GPU 21-point 33-group S-curve | `<= 5 s` (`>= 4x` speedup) |
| GPU 59-replica 33-group steady uncertainty run | `<= 60 s` |
| GPU vs. CPU FP64 parity | `<= 1e-10` |
| Formal proofs (`Creusot` `C1`–`C35` & `Kani`) | `100%` proved / passing |

## M15 — Repository Split & Public `atome-sdk`

| Check | Pass Threshold |
| :--- | :--- |
| External consumer parity (`atome-results/superphenix`) | Compiles via `atome-sdk` and matches M10 results bit-identically |
| Formal proofs after split | Zero regression in Creusot and Kani pass counts |
| Unsafe code policy | Zero `unsafe` Rust outside explicit HDF5 and CUDA FFI boundaries |

## M20 — Support Any Reactor Type (`XYZ` Mesh & New Coolants)

| Check | Pass Threshold |
| :--- | :--- |
| Cartesian `XYZ` & square-subchannel MMS convergence | Passes expected order-2 / order-4 convergence rates |
| Reactor portability | Switching reactor type requires configuration only (`atome-sdk`) |
| Sodium fast reactor regression | Zero regression on all existing M10 SFR benchmarks |
| New formal proofs (`C36`–`C40`) | `100%` proved on Cartesian indexing, discontinuity factors, and EOS clamping |

## M25 — Built-In 2D Lattice Solver & Multi-Cycle Burnup

| Check | Pass Threshold |
| :--- | :--- |
| Native 2D lattice reactivity vs. OpenMC reference | `<= 25 pcm` |
| Native 2D pin power distribution vs. OpenMC reference | `<= 0.5%` RMS error |
| Multi-cycle GPU pin-resolved burnup (200+ isotopes) | `<= 2 min` |
| New formal proofs (`C41`–`C44`) | `100%` proved on ray tracking and isotope mass conservation |

## M30 — Whole-Plant Thermal-Hydraulics & Core Mechanics

| Check | Pass Threshold |
| :--- | :--- |
| Coupled 100–300 s whole-plant ULOF transient on GPU | Faster than real time (including boiling + natural circulation) |
| Cooling loop energy conservation | `< 1e-12` relative energy balance error |

## M35 — Exact Adjoint Sensitivity, Data Assimilation & Optimization

| Check | Pass Threshold |
| :--- | :--- |
| Adjoint sensitivities vs. finite differences | `< 1e-4` relative error across all observables |
| Analytical uncertainty vs. Monte Carlo ensemble (`BEPU`) | `< 1%` agreement across all responses |
| Automated CI verification | Full sensitivity + `BEPU` verification suite passes in CI |
