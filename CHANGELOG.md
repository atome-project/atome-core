# Changelog — `atome-core`

All notable changes to **`atome-core`** are documented in this file.

The initial public crates.io release **`0.1.0`** packages the post-split, Creusot `0.16`-verified physics-agnostic workspace (historical milestones `M10` + `M15`). Subsequent releases on `dev/0.2.0` add layered Rocq/Creusot/Kani proof coverage, 3D Cartesian `XYZ` meshes, continuum deformation & contact mechanics, and differentiable sparse adjoint/VJP algebra.

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-core` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10 + M15** | Ready for release | Initial public crates.io release: physics-agnostic split (`atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`), Creusot `0.16` (`229` proof files at split), `11` Kani harnesses, MSRV `1.89` |
| **`0.2.0`** | **M11** | Ready for release | Layered verification shipped in-repo (`9` Rocq modules / `60/60` headline theorems / `201 Qed.`, `274 + 34` Creusot proofs, `18 + 3 = 21` Kani harnesses, `171` workspace tests incl. `40` doc-tests + `3` `simd_lane` tests); `creusot-replay` CI job wired, Criterion microbenchmarks done; 3D `XYZ` mesh, continuum & sparse adjoint contracts |
| **`0.4.0`** | **M20** | Complete in `dev/0.2.0` | 3D Cartesian `XYZ` finite-volume meshes (`Xyz3dMesh`, `VTK_HEXAHEDRON`), checked 3D indexing (`atome-kernel::xyz`), and general polyhedral face-graph validation (`atome-kernel::face_graph`, `L1_8_XyzIndexing.v`) |
| **`0.8.0`** | **M30** | Implemented in `dev/0.2.0` | 3D hexahedral nodal deformation (`DeformationField3d`) and Signorini/Coulomb/thermal surface contact primitives (`atome-kernel::continuum`, `atome-mesh::continuum`, `L1_9_ContinuumAdjoint.v`) |
| **`1.0.0`** | **M35** | Implemented in `dev/0.2.0` | Differentiable CSR and `2×2` BSR sparse transpose, adjoint SpMV, VJP, and implicit-solve sensitivity kernels (`atome-kernel::sparse_adjoint`, `L1_9_ContinuumAdjoint.v`) |

---

## [0.2.0] - 2026-12-31

### Added & Changed
- **Layered verification closure & CI:** `9` Rocq modules / `60/60` headline theorems / `201 Qed.`, `274 + 34` Creusot `.coma` proofs with live CI `creusot-replay` (`ghcr.io/atome-project/creusot-why3:0.16`), and `18 + 3 = 21` Kani harnesses.
- **3D meshes, continuum mechanics & sparse adjoints:** Added 3D Cartesian `XYZ` finite-volume meshes (`Xyz3dMesh`, `VTK_HEXAHEDRON`), checked 3D indexing (`atome-kernel::xyz`), polyhedral face-graph validation (`atome-kernel::face_graph`), 3D hexahedral nodal deformation & Signorini/Coulomb/thermal surface contact (`atome-kernel::continuum`, `atome-mesh::continuum`), and differentiable CSR / `2×2` BSR sparse transpose, adjoint SpMV, VJP, and implicit-solve sensitivity kernels (`atome-kernel::sparse_adjoint`).
- **CPU Pass 3 micro-optimizations:** Batched Thomas solver (`tdma_solve_batch4`, `3.1×/sys` at `5.07 IPC` / `66.8%` TMA Useful) and `pav_increasing_f64` (`-66%` L1D store misses, `53.0%` TMA Useful).
- **Error, logging & documentation hygiene:** Implemented `TdmaCoreErr` `Display`/`Error` and `UqError::Kernel`, standardized script stderr/`ERR` trap handling, added crate-root doc-tests, and kept MSRV `1.89`.

---

## [0.1.0] — Initial Public Release (Physics-Agnostic Split & Creusot `0.16`)

### Added & Changed
- Split `atome-kernel` into physics-agnostic **`atome-core/crates/atome-kernel`** (`30` modules, **`229` Creusot proof files**, `11` Kani harnesses at release `0.1.0`) and nuclear-specific **`atome-nuclear/crates/atome-nuclear-kernel`** (`17` modules, `115` Creusot proof files, `26` Kani harnesses; **`344` combined**).
- Decoupled **`atome-mesh`** from `atome-data` by moving `VtkGeometryData` and pure hexagonal symmetry helpers (`hex_ring_of`, `in_sector120_fundamental`, `canonical_sector120_coord`) into `atome-mesh`, and moving SFR core-region / rod-weight / cutout-preset mappers into `atome-nuclear/crates/atome-data/src/core_regions.rs`.
- Relocated `atome-data`, `atome-io`, `atome-neutronics`, `atome-depletion`, `atome-th`, `atome-sfr`, `atome-sdk`, `atome-cli`, `atome-cuda`, CUDA scripts, and nuclear specifications into [`atome-nuclear`](https://github.com/atome-project/atome-nuclear).
- Added crates.io publication metadata (`rust-version = "1.89"`, `resolver = "3"`, `documentation`, defensive `[package] exclude`, per-crate `crates/*/README.md`), `#[must_use]` on `build_cell_to_node` and key domain types (`BoundaryCond`, `FaceDescriptor`, `CovarianceFactor`, `BrentSearch`), standardized `#[cfg(all(test, not(creusot)))]`, removed test-only redundant clones, added compiled crate-root doc-tests, switched `make package-check` to `cargo package --workspace --no-verify --allow-dirty`, added `make help` / `make check-all`, and hardened CI (`actions/checkout@v6` for SHA-256 repos, explicit `RUSTUP_TOOLCHAIN` per job, `shellcheck`, `CARGO_ENCODED_RUSTFLAGS="-Dwarnings"`, `ubuntu-latest` + `macos-latest` matrix, mandatory `kani-verify` with `Kani 0.68.0`, and `ci-gate`).
- See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md) for historical `M0`–`M10` and `M15` details.
