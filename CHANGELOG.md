# Changelog — `atome-core`

All notable changes to **`atome-core`** are documented in this file.

Releases follow the shared project scale where **`0.1.0`** corresponds to **`M10`** and **`1.0.0`** corresponds to **`M35`**.

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-core` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Complete | Pre-split verified baseline (`330` Creusot, `39` Kani, `111/111` `CheckedLaunch`) |
| **`0.2.0`** | **M15** | Complete | Physics-agnostic split: `atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz` (`216` Creusot, `11` Kani); nuclear crates moved to [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) |
| **`0.3.0`** | **M11** | Next | Layered verification (`Rocq` Layer 1, SIMD `Lane`, host panic-freedom) in `atome-proof-layering` |
| **`0.4.0`** | **M20** | Planned | 3D Cartesian `XYZ` and general unstructured finite-volume meshes reusable across physics |
| **`0.8.0`** | **M30** | Planned | Continuum mechanics & fluid-structure mesh deformation primitives |
| **`1.0.0`** | **M35** | Planned | Differentiable sparse linear-algebra & sensitivity kernels |

---

## [0.2.0] — M15 Physics-Agnostic Core Split (Unreleased Tag)

### Changed
- Split `atome-kernel` into physics-agnostic **`atome-core/crates/atome-kernel`** (`30` modules, `216` Creusot proof files, `11` Kani harnesses) and nuclear-specific **`atome-nuclear/crates/atome-nuclear-kernel`** (`17` modules, `114` Creusot proof files, `26` Kani harnesses).
- Decoupled **`atome-mesh`** from `atome-data` by moving `VtkGeometryData` and pure hexagonal symmetry helpers (`hex_ring_of`, `in_sector120_fundamental`, `canonical_sector120_coord`) into `atome-mesh`, and moving SFR core-region / rod-weight / cutout-preset mappers into `atome-nuclear/crates/atome-data/src/core_regions.rs`.
- Relocated `atome-data`, `atome-io`, `atome-neutronics`, `atome-depletion`, `atome-th`, `atome-sfr`, `atome-sdk`, `atome-cli`, `atome-cuda`, CUDA scripts, and `ATOME-SPEC-01/02` into [`atome-nuclear`](https://github.com/atome-project/atome-nuclear).
- Updated `atome-core` workspace manifest, `Makefile`, `scripts/ci.sh`, and `.github/workflows/ci.yml` for standalone physics-agnostic builds.

---

## [0.1.0] — M10 Verified Prototype Baseline

- Pre-split baseline: `330` Creusot deductive proof files (`C1`–`C47`), `39` Kani harnesses, and `111/111` `CheckedLaunch` CUDA descriptors. See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md).
