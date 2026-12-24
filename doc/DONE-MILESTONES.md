# Done Milestones — `atome-core`

Milestones **`M0` through `M10`** and **`M15`** are implemented and verified as part of the **`0.1.0`** baseline. `M1`–`M10` reflect the pre-split historical baseline prior to extracting physics-agnostic **`atome-core`** (`229` Creusot proofs, `11` Kani harnesses) from `atome-nuclear`.

For upcoming work (`M11`, `M20`–`M35`), see [ROADMAP.md](ROADMAP.md). For release versions, see [CHANGELOG.md](../CHANGELOG.md).

---

## Verified Solver Milestones (`M0`–`M10`, `M15`)

### M0 — Foundations, Analytical Proofs & Closure Baseline
- Set up the zero-dependency Rust math crate (`atome-kernel` verified with **Creusot** and **Kani**) and locked the five core analytical proofs (`P1`–`P5`).
- Built exact rational differential tests for fuel conductivity, specific heat, sodium properties, and wire-wrap friction correlations.

### M1 — Nuclear Data Bundle Reader (`C1`–`C3`)
- Built the pure-Rust HDF5 `NuclearDataBundle` reader (`atome-io`) and flat cross-section tables (`atome-data`).
- Implemented Doppler (`sqrt(T)`) and background self-shielding (`ln(sigma0)`) interpolation (`C1`–`C3`).

### M2 — 3D Geometry & Finite-Volume Transport (`C4`–`C6`)
- Built `atome-mesh` (`RZ`, `Hex2D`, `HexZ`, triangular sub-meshing) and multigroup `SP3`/`P1` FVM transport (`atome-neutronics`) with second-order convergence (`C4`–`C6`).

### M3 — Eigenvalue Solvers, Adjoint & Kinetics (`C7`–`C8`)
- Added Krylov solvers (`PCG`, `BiCGSTAB`, `GMRES`), Wielandt shift, Krylov–Schur eigenvalue solvers, exact discrete adjoint (`~1e-9 pcm` parity), and kinetics parameters (`C7`–`C8`).

### M4 — Fuel Burnup & Isotope Depletion (`C9`–`C10`)
- Implemented substepped `CRAM-14`/`CRAM-16` Bateman depletion (`atome-depletion`) with cached sparse LU reuse and `CE/LI` + `LE/QI` coupling (`< 1e-13` mass conservation, `C9`–`C10`).

### M5 — Liquid-Sodium Thermal-Hydraulics & Multiphysics Coupling (`C11`–`C13`)
- Built radial MOX pin `TDMA` conduction, sodium channel TH (`atome-th`), plenum pressure-drop flow split, Anderson-accelerated coupling, and thermal expansion feedbacks (`C11`–`C13`).

### M6 — Fast-Reactor Transients (`C14`)
- Implemented `PCQM` + `Radau IIA`, Direct `BDF-2`, and 23-group `ANS-5.1` decay heat (`C14`), validated on rod ejection (`PCQM` vs. `BDF-2` within `0.5%`) and `KGH` feedbacks.

### M7a — Full 919-Assembly Core & 117,493-Pin Reconstruction (`C15`–`C17`, `C22`–`C23`)
- Scaled to 919 assemblies (and exact `120°` 307-SA sector), reconstructing power across **117,493 pins** and coupling **941 representative pins** (`C15`–`C17`, `C22`–`C23`).

### M7b — Nodal `SP3`, `odCMFD` Acceleration & Rod-Cusping Fix (`C18`, `C24`–`C28`)
- Implemented Trigonal-Z Nodal `SP3` (`NEM`), `1G`/`2G-odCMFD` acceleration (forward & adjoint), and bilinear control-rod cusping mitigation (`C18`, `C24`–`C28`).

### M8a — Hot-Assembly Subchannel Zoom (`C29`)
- Added wire-wrapped **546-subchannel** (`271`-pin MOX) and **186-subchannel** (`91`-pin blanket) GPU-ready flat-array thermal-hydraulics (`C29`).

### M8b — CUDA GPU Backend & Full-Core Pin Thermal-Hydraulics (`C30`–`C32`)
- Implemented runtime-compiled header-free C++20 CUDA kernels in `atome-cuda` (`sp3_bsr_kernels.cu`, `cmfd_resident.cu`, `cram16_batched.cu`, `subchannel_th.cu`, `atg_int8_kernels.cu`) with **111/111 `CheckedLaunch`** sites.
- Verified parity against the CPU `FP64` oracle (`4.00e-15` `k_eff`, `2.20e-16` pins) across `L4`, `A100`, and `G4 Blackwell` (`0.759 s` full-core `33G` `SP3`).

### M8c — GPU Uncertainty Engine (`atome-uq`, `C19`–`C21`)
- Built i.i.d. SRS/LHS sampling, covariance propagation, one-sided (`N=59`) & simultaneous two-sided (`N=93`) Wilks `95/95` bounds, Spearman sensitivity rankings, and warp-batched GPU `BEPU` (`C19`–`C21`).

### M9 — Local Explicit Pin-Mesh Neutronics Cutouts (`C33`–`C35`)
- Added conformal 3D explicit pin-cell cutouts (`271`-pin MOX, `31`-pin control rod, `85`-rod diluent) coupled to subchannel TH on CPU and CUDA GPUs (`C33`–`C35`).

### M10 (`v0.1.0`) — Pinnacle Solver Hardening & `A100`/`G4`/`L4` Verification *(H100 optional)*
- Completed Creusot proofs **`C42`–`C47`** (**`344` combined proved files** across the split: `229` in `atome-core` + `115` in `atome-nuclear`), **`39` Kani symbolic `f64` harnesses** (`11` in `atome-core` + `28` in `atome-nuclear`), and `111/111` `CheckedLaunch` coverage.
- Wired `SingleBatch` S-curve (`18.57 s` on `A100`), full-core `33G` `deplete-3d-bench-gpu` (`115.64 s` on `A100`, `<= 120 s`), and `transient-3d-bench-gpu`.
- Verified live 80 GB `A100` Hero Regimes A & B (`72.15 GiB` / `61.34 GiB`, `0/93` failed) alongside `G4 Blackwell` (`0.759 s`, `72.72`/`61.37 GiB`) and `L4` (`2.65 s`). `H100` shakedown runs once an `H100` slot is available.

### M15 (`v0.1.0`) — 7-Repo Split, `atome-sfr` Extraction & Public `atome-sdk`
- Extracted Tier 2 **`crates/atome-sfr`** (`AxialSegmentSpec`, `from_segments` for `CFV` multi-zone stacks, `SfrCoreSpec`, `SfrPipeline`, `compute_rod_worth_pcm`, `sweep_rod_scurve`, `evaluate_sfr_safety_margins`).
- Made **`crates/atome-sdk`** 100% reactor-family-agnostic (`--no-default-features` tested on `RzMesh` + adjoint + `N=93` Wilks), re-exporting `atome_sdk::sfr` under `features = ["sfr"]`.
- Generalized `atome-th::build_core_channels`, made style checkers portable between monorepo and standalone `atome-core`, and added standalone `Makefile` + `CI` + `doc/specs/`.

---

- **Next Milestones (`M11`, `M20`–`M35`):** [ROADMAP.md](ROADMAP.md)
- **Release Versions (`0.1.0`–`1.0.0`):** [CHANGELOG.md](../CHANGELOG.md)
