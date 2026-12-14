# Changelog — `atome-core`

All notable changes to **`atome-core`** will be documented in this file.

Releases follow a shared project scale where **`0.1.0`** corresponds to Milestone **`M10`** (the first complete release) and **`1.0.0`** corresponds to Milestone **`M35`** (the final roadmap goal).

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Goal in `atome-core` |
| :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Complete CPU/GPU 33-group fast-reactor prototype (`<= 10 s` CPU, `<= 1 s` GPU, shared-CSR BEPU, `H100` benchmark) |
| **`0.2.0`** | **M15** | Clean repository split with public `atome-sdk` API and zero hard-coded reactor constants |
| **`0.4.0`** | **M20** | Multi-reactor support: 3D Cartesian `XYZ` mesh, thermal upscatter, Water/Lead/Helium/Salt coolants |
| **`0.6.0`** | **M25** | Native built-in `2D MOC` lattice solver (`SPH` & pin form factors without OpenMC) and multi-cycle burnup |
| **`0.8.0`** | **M30** | Whole-plant coupled loop thermal-hydraulics, two-phase boiling dynamics, and 3D core mechanics |
| **`1.0.0`** | **M35** | Exact discrete-adjoint `GPT` sensitivities, `GLLS` data assimilation, and gradient-based core optimization |

Details and numeric pass/fail gates: [doc/ROADMAP.md](doc/ROADMAP.md) · [doc/ROADMAP-VALIDATION-THRESHOLDS.md](doc/ROADMAP-VALIDATION-THRESHOLDS.md).

---

## [Unreleased]

### Added
- Initialized the standalone `atome-core` repository scaffold (`ci/`, `doc/`, `scripts/`, `Makefile`).
- Added dual licensing: MIT ([`LICENSE`](LICENSE)) for source code and CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)) for documentation.
- Added plain-language documentation covering the architecture ([`doc/OVERVIEW.md`](doc/OVERVIEW.md)), already-completed work ([`doc/DONE-MILESTONES.md`](doc/DONE-MILESTONES.md)), future roadmap ([`doc/ROADMAP.md`](doc/ROADMAP.md)), and numeric pass/fail gates ([`doc/ROADMAP-VALIDATION-THRESHOLDS.md`](doc/ROADMAP-VALIDATION-THRESHOLDS.md)).

### Planned for `0.1.0` (`M10`)
- Stabilize and speed up full-core 33-group CPU nodal `SP3` (`<= 10 s` on M2 CPU).
- Share unchanged CSR structure and assembly blocks across GPU `M8c` warp-batched lanes (`<= 5 s` S-curve, `<= 60 s` 59-replica BEPU).
- Wire full-core 33-group GPU depletion and transients, and verify on `H100` alongside `G4 Blackwell`.

---

## Pre-`0.1.0` Prototype History (`M0`–`M9`)

Solver crates (`atome-kernel`, `atome-data`, `atome-io`, `atome-mesh`, `atome-neutronics`, `atome-depletion`, `atome-th`, `atome-uq`, `atome-viz`, `atome-cuda`), **`250` Creusot proofs (`C1`–`C35`)**, and **`86` Kani harnesses** were built and verified in the prototype monorepo before the split. See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md) for the full list.
