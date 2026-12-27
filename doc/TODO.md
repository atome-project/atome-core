# Implementation TODO — `atome-core` (`dev/0.2.0` → `1.0.0`)

Actionable, milestone-ordered checklist for **`atome-core`** on branch `dev/0.2.0` (`v0.1.0` is tagged on `main` at `2d54f95`; `dev/0.2.0` is staged for `v0.2.0` merge).

For the technical spec, see [`M20-XYZ-SPEC.md`](M20-XYZ-SPEC.md); for live gates, see [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md); for the theorem bijection, see [`BRIDGE-MAP.md`](BRIDGE-MAP.md).

---

## `0.2.0` Hardening & Gate 6 Closure (Historical Track `C-0.2a`)

- [x] Add Criterion benchmark harness `crates/atome-kernel/benches/kernel_bench.rs` (`csr_transpose`, `tdma_solve`, `hex_ring_coords`, `pav_increasing_f64`) under `[dev-dependencies]` and record baseline timings in [`M20-XYZ-SPEC.md`](M20-XYZ-SPEC.md).
- [x] Split `crates/atome-mesh/src/lib.rs` into `engine.rs` + `expansion.rs` (zero public API change, `make check-all` green).
- [x] Split `crates/atome-viz/src/lib.rs` into `cast.rs` + `typography.rs` (zero public API change).
- [ ] After `0.1.0` publishes to crates.io, promote `cargo-semver-checks` from informational to blocking in `.github/workflows/ci.yml`.
- [x] Wire the shared `ghcr.io/atome-project/creusot-why3:0.16` CI job (`creusot-replay`) into `.github/workflows/ci.yml` and `ci-gate` to run `make creusot && make layer2`.
- [ ] Confirm live `creusot-replay` CI execution once `atome-ci-images` publishes `ghcr.io/atome-project/creusot-why3:0.16` (closes **Gate 6**).

---

## 3D `XYZ` Indexing & Face-Graph Verification (`M20` / `v0.4.0` Kernel Contracts)

- [x] Implement `crates/atome-kernel/src/xyz.rs` (checked `xyz_index`, `xyz_coords`, bijectivity & overflow-free Creusot `0.16` contracts + Kani symbolic harness).
- [x] Implement `crates/atome-kernel/src/face_graph.rs` (polyhedral face-graph validation: symmetric neighbor adjacency, positive areas/volumes, boundary completeness, zero self-loops + Creusot/Kani/`SplitMix64` property tests).
- [x] Prove `rocq/theories/L1_8_XyzIndexing.v` (3D index bijection, bounds, exact face count) on the locked `atome-rocq` switch (`0 Admitted`).
- [x] Update [`BRIDGE-MAP.md`](BRIDGE-MAP.md) and `scripts/check_rocq_assumptions.sh` theorem count lock atomically.

---

## `Xyz3dMesh` in `atome-mesh` (`M20` / `v0.4.0`)

- [x] Add `Xyz3dMesh` implementing `GeometryEngine` (`dx`/`dy`/`dz`, `6` boundary faces `Left/Right/Front/Back/Bottom/Top`, idempotent anisotropic thermal expansion).
- [x] Add `VtkGeometryData` export emitting `VTK_HEXAHEDRON` (`12`) cells compatible with `atome-viz` VTU/PVD writers.
- [x] Add `crates/atome-mesh/tests/xyz_mesh_integration.rs` (round-trip `build -> validate -> expand -> VTU -> parse back` + 3D MMS Laplacian convergence).
- [x] Confirm zero regression across all `RZ`, `Hex2D`, `HexZ`, and `PinCutout*` tests and proof replays.

---

## Continuum Primitives & Differentiable Sparse Ops (`M30` / `v0.8.0` & `M35` / `v1.0.0`)

- [x] `M30` (`v0.8.0`): non-uniform 3D hexahedral nodal deformation and Signorini/Coulomb/thermal contact-interface primitives (`crates/atome-kernel/src/continuum.rs` + `crates/atome-mesh/src/continuum.rs` + `continuum_integration.rs` + `L1_9_ContinuumAdjoint.v`).
- [x] `M35` (`v1.0.0`): verified CSR & `2×2` BSR sparse transpose, adjoint SpMV, VJP, and implicit-solve sensitivity primitives (`crates/atome-kernel/src/sparse_adjoint.rs` + `L1_9_ContinuumAdjoint.v`).

---

## Downstream Synchronization Matrix

| Consumer Repo | Blocking? | Hand-Off Point |
| :--- | :---: | :--- |
| `atome-nuclear` | **No** (`dev/0.2.0`) | `Xyz3dMesh`, `continuum`, and `sparse_adjoint` consumed by `atome-pwr`/`atome-htgr`/`atome-neutronics` on `dev/0.2.0`; `0.1.0` publish drops pre-publish CI patches |
| `atome-mc` | **No** | Consumes unchanged `0.1.0` contracts (activates on `crates.io` publish; offline `MC-2` ACE+HDF5, `MC-3` collision/Woodcock, and `MC-4` ICSBEP decks complete) |
| `atome-ndgen` | **No** | Shares `SplitMix64` stream specification (`C19`) for deterministic URR probability tables (`130/130` tests + `217 Qed.` verified offline) |
| `atome-results` | **No** | Cartesian VTU export verified in `vera-model`; all offline study runners, `scorecard` (`12/12`), and `9/9` Typst PDFs green |
