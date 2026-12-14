# Roadmap — `atome-core`

This roadmap tracks how `atome-core` evolves from a fast-reactor prototype into a general, self-contained multiphysics reactor solver (`M10` to `M35`).

For completed work (`M0`–`M9`), see [Done Milestones](DONE-MILESTONES.md). For release versions (`0.1.0` = `M10` through `1.0.0` = `M35`), see [Changelog](../CHANGELOG.md). For exact numeric pass/fail targets, see [Validation Thresholds](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## Milestones

### M10 (`v0.1.0`) — Finish the Current Prototype (Before the Repo Split)
- Fix slow CPU 33-group nodal solves and speed up GPU batch runs by sharing unchanged reactor data across parallel runs.
- Wire full-core 33-group fuel depletion and transient simulations on GPU.
- Complete the H100 GPU benchmark alongside G4 Blackwell, A100, L4, and Apple M2 CPU.

### M15 (`v0.2.0`) — Repository Split & Public `atome-sdk`
- Move the verified solver crates and formal specification documents cleanly into `atome-core`.
- Introduce the public `atome-sdk` API so reactors are configured from outside the solver.
- Remove all hard-coded Superphénix constants and move them to `atome-results`.

### M20 (`v0.4.0`) — Support Any Reactor Type (`XYZ` Mesh & New Coolants)
- Add 3D square/Cartesian `XYZ` geometry alongside hexagonal fast-reactor geometry.
- Add thermal neutron upscatter, soluble boron searches, and assembly discontinuity factors needed for Light Water Reactors (PWR/BWR/SMR).
- Support Water/Steam, Lead/LBE, Helium, and Molten Salt coolants in addition to liquid sodium.
- Extend Creusot and Kani formal proofs to cover the new geometry and coolant models.

### M25 (`v0.6.0`) — Built-In 2D Lattice Solver & Multi-Cycle Burnup
- Build a native 2D Method of Characteristics (`2D MOC`) lattice solver inside `atome-core` to compute pin form factors and equivalence factors directly.
- Remove any production reliance on OpenMC for generating lattice data (OpenMC remains an external verification check only).
- Support multi-cycle refueling, assembly shuffling, cooling periods, and 150–300 tracked isotopes.

### M30 (`v0.8.0`) — Whole-Plant Thermal-Hydraulics & Core Mechanics
- Model the full primary and secondary cooling loops (pumps, heat exchangers, plenums, and natural circulation).
- Add two-phase boiling physics (sodium boiling and water departure from nucleate boiling).
- Add 3D core mechanics such as wrapper bowing and assembly contact feedback.

### M35 (`v1.0.0`) — Exact Adjoint Sensitivity, Data Assimilation & Optimization
- Compute exact adjoint sensitivities for power peaks, reactivity coefficients, and end-of-cycle burnup in under a second on GPU.
- Cross-check analytical sensitivities against Monte Carlo ensemble runs.
- Add data assimilation (`GLLS`) and gradient-based core design optimization through `atome-sdk`.

---

## Companion Roadmaps

- [`atome-ndgen` Roadmap](https://github.com/atome-project/atome-ndgen/blob/main/doc/ROADMAP.md)
- [`atome-results` Roadmap](https://github.com/atome-project/atome-results/blob/main/doc/ROADMAP.md)
