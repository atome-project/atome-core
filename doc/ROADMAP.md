# Roadmap — `atome-core`

This roadmap covers the **physics-agnostic** numerical foundation (`atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`). Nuclear solver and reactor-family milestones live in [`atome-nuclear/doc/ROADMAP.md`](https://github.com/atome-project/atome-nuclear/blob/main/doc/ROADMAP.md).

---

## Milestones

### M15 (`v0.1.0`) — Physics-Agnostic Split *(Status: Complete)*
- Separated `atome-core` (`4` general crates: `atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`; `229` Creusot proofs and `11` Kani harnesses at split) from `atome-nuclear`.
- Removed the `atome-data` dependency from `atome-mesh`; moved `VtkGeometryData` and pure hexagonal symmetry helpers into `atome-mesh`.

### M11 (`v0.2.0`) — Layered Formal Verification & Hardening *(Status: Substantially complete in `atome-core` — awaiting live GHCR Creusot CI run & post-`0.1.0` `semver-checks`)*
- Shipped directly in `atome-core`: `9` Rocq modules (`AtomeCore`, **`60/60`** audited headline theorems, **`201 Qed.`**, `0 Admitted`), structured 3D `XYZ` indexing and polyhedral face-graph contracts (`xyz.rs`, `face_graph.rs`), continuum deformation/contact and differentiable sparse adjoint contracts (`continuum.rs`, `sparse_adjoint.rs`), verified Brent–Dekker root finding (`brent.rs`), Criterion baseline microbenchmarks (`kernel_bench.rs`), **`250 + 34`** Creusot proofs (`layer2_rust/simd_lane/` with `10` locked `#[trusted]` FP methods), **`18 + 1`** Kani harnesses, **`171`** workspace tests (`131` unit/integration + `40` doc-tests) + `3` `simd_lane` tests, [`BRIDGE-MAP.md`](BRIDGE-MAP.md) (`60/60`), and deepened [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md).
- Remaining `0.2.0` closure items (post-`0.1.0` blocking `semver-checks`, live execution of `creusot-replay` once `ghcr.io/atome-project/creusot-why3:0.16` publishes): see [`M20-XYZ-SPEC.md`](M20-XYZ-SPEC.md) and [`TODO.md`](TODO.md).

### M20 (`v0.4.0`) — General 3D `XYZ` & Polyhedral Face-Graph Meshes *(Status: Complete in `atome-core` — see [`M20-XYZ-SPEC.md`](M20-XYZ-SPEC.md))*
- Implemented Cartesian `XYZ` finite-volume meshes (`Xyz3dMesh`) with `VTK_HEXAHEDRON` (`12`) export alongside `RZ`, hexagonal, and pin-cutout meshes in `atome-mesh`.
- Completed Creusot/Kani/Rocq verification (`xyz.rs`, `face_graph.rs`, `L1_8_XyzIndexing.v`) for 3D structured indexing and general face-graph topology checks.

> **Note (`M25` / `v0.6.0`):** `M25` (`v0.6.0`) requires no new physics-agnostic primitives in `atome-core` — its nuclear-domain 2D/1D MOC and multi-cycle burnup features consume `atome-core`'s `M15`/`M20` crates as-is.

### M30 (`v0.8.0`) — Continuum Mechanics & Multi-Physics Mesh Primitives *(Status: Implemented in `atome-core`)*
- Added verified non-uniform 3D hexahedral nodal deformation (`DeformationField3d`) and Signorini/Coulomb/thermal contact-interface primitives (`ContactInterface`, `crates/atome-kernel/src/continuum.rs`, `crates/atome-mesh/src/continuum.rs`, `L1_9_ContinuumAdjoint.v`).

### M35 (`v1.0.0`) — Differentiable Sparse Linear Algebra *(Status: Implemented in `atome-core`)*
- Added verified CSR and `2×2` BSR sparse transpose, adjoint SpMV (`A^T y`), VJP `(dx, dvalues)`, and implicit-solve sensitivity primitives (`crates/atome-kernel/src/sparse_adjoint.rs`, `L1_9_ContinuumAdjoint.v`).
