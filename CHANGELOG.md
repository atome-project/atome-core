# Changelog — `atome-core`

All notable changes to **`atome-core`** are documented in this file.

The initial public crates.io release **`0.1.0`** packages the post-split, Creusot `0.16`-verified physics-agnostic workspace (`M10` + `M15`).

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-core` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10 + M15** | Ready for release | Initial public crates.io release: physics-agnostic split (`atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`), Creusot `0.16` (`229` proof files), `11` Kani harnesses, MSRV `1.89` |
| **`0.2.0`** | **M11** | In progress | Layered verification (`Rocq` Layer 1 proved in `atome-proof-layering`; SIMD `Lane`, host panic-freedom) |
| **`0.4.0`** | **M20** | Planned | 3D Cartesian `XYZ` and general unstructured finite-volume meshes reusable across physics |
| **`0.8.0`** | **M30** | Planned | Continuum mechanics & fluid-structure mesh deformation primitives |
| **`1.0.0`** | **M35** | Planned | Differentiable sparse linear-algebra & sensitivity kernels |

---

## [0.1.0] — Initial Public Release (`M10` + `M15` + Creusot `0.16`)

### Added & Changed
- Split `atome-kernel` into physics-agnostic **`atome-core/crates/atome-kernel`** (`30` modules, **`229` Creusot proof files**, `11` Kani harnesses) and nuclear-specific **`atome-nuclear/crates/atome-nuclear-kernel`** (`17` modules, `115` Creusot proof files, `26` Kani harnesses; **`344` combined**).
- Decoupled **`atome-mesh`** from `atome-data` by moving `VtkGeometryData` and pure hexagonal symmetry helpers (`hex_ring_of`, `in_sector120_fundamental`, `canonical_sector120_coord`) into `atome-mesh`, and moving SFR core-region / rod-weight / cutout-preset mappers into `atome-nuclear/crates/atome-data/src/core_regions.rs`.
- Relocated `atome-data`, `atome-io`, `atome-neutronics`, `atome-depletion`, `atome-th`, `atome-sfr`, `atome-sdk`, `atome-cli`, `atome-cuda`, CUDA scripts, and `ATOME-SPEC-01/02` into [`atome-nuclear`](https://github.com/atome-project/atome-nuclear).
- Added crates.io publication metadata (`rust-version = "1.89"`, `resolver = "3"`, `documentation`, defensive `[package] exclude`, per-crate `crates/*/README.md`), `#[must_use]` on `build_cell_to_node` and key domain types (`BoundaryCond`, `FaceDescriptor`, `CovarianceFactor`, `BrentSearch`), standardized `#[cfg(all(test, not(creusot)))]`, removed 2 test-only redundant clones, added compiled crate-root doc-tests (4 total), switched `make package-check` to `cargo package --workspace --no-verify --allow-dirty`, added `make help` / `make check-all`, and hardened CI (`actions/checkout@v6` for SHA-256 repos, explicit `RUSTUP_TOOLCHAIN` per job, `shellcheck`, `CARGO_ENCODED_RUSTFLAGS="-Dwarnings"`, `ubuntu-latest` + `macos-latest` matrix, mandatory `kani-verify` with `Kani 0.68.0`, and `ci-gate`).
- See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md) for historical `M1`–`M10` details.
