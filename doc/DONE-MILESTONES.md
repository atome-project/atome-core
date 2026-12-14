# Done Milestones — `atome-core`

Milestones **`M0` through `M9`** are already implemented and verified in the prototype solver workspace (`service_b/`). They will migrate cleanly into **`atome-core`** at Milestone `M15` (`v0.2.0`).

For upcoming work (`M10` to `M35`), see [ROADMAP.md](ROADMAP.md). For release versions, see [CHANGELOG.md](../CHANGELOG.md).

---

## Summary of Completed Solver Milestones (`M0`–`M9`)

### M0 — Foundations, Analytical Proofs & Closure Baseline
- Set up the pure-Rust math crates (`atome-kernel` verified with **Creusot** and **Kani**) and locked the five core analytical proofs (`P1`–`P5`).
- Built exact rational differential tests for fuel conductivity, specific heat, sodium properties, and wire-wrap friction correlations.

### M1 — Nuclear Data Bundle Reader (`C1`–`C3`)
- Built the pure-Rust HDF5 `NuclearDataBundle` reader (`atome-io`) and fast flat cross-section tables (`atome-data`).
- Implemented Doppler temperature interpolation (`sqrt(T)`) and background self-shielding interpolation (`ln(sigma0)`), backed by Creusot proofs `C1`–`C3`.

### M2 — 3D Geometry & Finite-Volume Transport (`C4`–`C6`)
- Built the unified geometry engine (`atome-mesh`) for 2D cylindrical (`RZ`), 2D hexagonal (`Hex2D`), and 3D hexagonal-axial (`HexZ`) cores with triangular sub-meshing.
- Implemented finite-volume multigroup `SP3` transport and `P1` diffusion (`atome-neutronics`), achieving second-order convergence across all geometries (`C4`–`C6`).

### M3 — Eigenvalue Solvers, Adjoint & Kinetics (`C7`–`C8`)
- Added Krylov linear solvers (`PCG`, `BiCGSTAB`, `GMRES`) with Wielandt shift and Krylov–Schur criticality eigenvalue solvers.
- Implemented the exact algebraic discrete adjoint (`~1e-10 pcm` parity), reactor kinetics parameters, and exact perturbation reactivity (`C7`–`C8`).

### M4 — Fuel Burnup & Isotope Depletion (`C9`–`C10`)
- Implemented the substepped `CRAM-14` / `CRAM-16` Bateman depletion solver (`atome-depletion`) with cached sparse LU reuse and `CE/LI` + `LE/QI` flux coupling.
- Verified closed-chain atom conservation (`< 1e-13`) and post-shutdown xenon peaking (`C9`–`C10`).

### M5 — Liquid-Sodium Thermal-Hydraulics & Multiphysics Coupling (`C11`–`C13`)
- Built the 1D radial MOX fuel-pin conduction solver (`TDMA`), 1D sodium channel model (`atome-th`), plenum pressure-drop flow split, and Anderson-accelerated neutronics–TH coupling (`C11`–`C13`).
- Added Doppler, sodium density, and axial/radial thermal expansion feedbacks.

### M6 — Fast-Reactor Transients (`C14`)
- Implemented stiff transient drivers: Predictor-Corrector Quasi-Static (`PCQM` + `Radau IIA`), Direct `BDF-2`, and 23-group `ANS-5.1` decay heat (`C14`).
- Validated super-prompt-critical rod ejection (`PCQM` vs. `BDF-2` within `0.5%`) and Superphénix stationary feedback coefficients (`KGH`).

### M7a — Full 919-Assembly Core & 117,493-Pin Reconstruction (`C15`–`C17`, `C22`–`C23`)
- Scaled from small test problems to the full 919-assembly core (plus exact `120°` 307-assembly rotational sector), reconstructing power across all **117,493 fuel and blanket pins** and coupling **941 representative pins**.
- Proved hexagonal lattice, fill-reducing ordering, and `120°` rotational symmetry contracts (`C15`–`C17`, `C22`–`C23`).

### M7b — Nodal `SP3`, `odCMFD` Acceleration & Rod-Cusping Fix (`C18`, `C24`–`C28`)
- Implemented Level 2 **Trigonal-Z Nodal `SP3` (`NEM`)** and hexagon-aggregated **1-group / 2-group `odCMFD`** acceleration for both forward and adjoint solves.
- Added bilinear control-rod cusping mitigation to eliminate stair-step reactivity plateaus along the control-rod S-curve (`C18`, `C24`–`C28`).

### M8a — Hot-Assembly Subchannel Zoom (`C29`)
- Added wire-wrapped **546-subchannel** (271-pin MOX) and **186-subchannel** (91-pin blanket) thermal-hydraulics (`SubchannelThModel`) stored strictly in flat GPU-ready arrays (`C29`).

### M8b — CUDA GPU Backend & Full-Core Pin Thermal-Hydraulics (`C30`–`C32`)
- Implemented runtime-compiled CUDA kernels in isolated `atome-cuda`: device-resident 33-group `odCMFD` forward and Wielandt solves, chunked GPU `CRAM-16` depletion, and simultaneous **117,493-pin / 237,318-subchannel** core thermal-hydraulics.
- Verified bit-exact / machine-precision parity (`1.64e-14` reactivity delta) against the CPU `FP64` oracle across L4, A100, and G4 Blackwell GPUs (`C30`–`C32`).

### M8c — GPU Uncertainty Engine (`atome-uq`, `C19`–`C21`)
- Built seeded Monte Carlo / Latin Hypercube sampling, covariance perturbation propagation, Wilks `95/95` bounds, Spearman sensitivity rankings, and lockstep **warp-batched** GPU steady and transient `BEPU` runs (`C19`–`C21`).

### M9 — Local Explicit Pin-Mesh Neutronics Cutouts (`C33`–`C35`)
- Added conformal 3D explicit pin-cell cutouts (`271`-pin fuel, `31`-pin control rod, `85`-rod diluent) embedded seamlessly inside homogenized 919-assembly cores and coupled directly to subchannel TH on both CPU and CUDA GPUs.
- Closed with **`250` Creusot deductive proof files (`C1`–`C35`)** and **`86` Kani bounded model-checking harnesses** green.

---

- **Next Milestones (`M10`–`M35`):** [ROADMAP.md](ROADMAP.md)
- **Release Versions (`0.1.0`–`1.0.0`):** [CHANGELOG.md](../CHANGELOG.md)
