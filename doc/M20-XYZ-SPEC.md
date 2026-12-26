# `0.2.0` Hardening, `M20` 3D `XYZ` Mesh, Continuum & Adjoint Specification — `atome-core`

Technical specification for **`0.2.0` hardening (`M11` Gate 6 & performance baseline)**, **`M20` (`v0.4.0`) 3D Cartesian `XYZ` and polyhedral face-graph meshes**, **`M30` (`v0.8.0`) 3D continuum deformation/contact**, and **`M35` (`v1.0.0`) differentiable sparse linear algebra** on branch `dev/0.2.0`.

For the actionable step-by-step checklist, see [`TODO.md`](TODO.md). For live verification gates, see [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md).

---

## 1. `0.2.0` Hardening & Gate 6 Closure

`atome-core` ships `9` Rocq modules (`60/60` audited headline theorems, `201 Qed.`, `0 Admitted`), `250 + 34` Creusot proofs (`0` `#[trusted]` in `crates/`, `10` locked `#[trusted]` FP methods in `layer2_rust/simd_lane/`), `18 + 1` Kani harnesses, and `171` workspace tests (`131` unit/integration + `40` doc-tests) plus `3` `simd_lane` tests. The `0.2.0` engineering items are:

1. **Gate 6 — Automated Creusot Replay in CI:**
   - `.github/workflows/ci.yml` wires the `creusot-replay` job (`ghcr.io/atome-project/creusot-why3:0.16`) into `ci-gate` to run `make creusot && make layer2`; live CI execution awaits initial GHCR image publication by `atome-ci-images`.
2. **Criterion Benchmark Baseline (`crates/atome-kernel/benches/kernel_bench.rs` — completed):**
   - Baseline timings (`cargo bench -p atome-kernel --bench kernel_bench -- --sample-size 10 --warm-up-time 0.5 --measurement-time 1.0`, optimized `bench` profile):
     - `csr_transpose` (`32x32` 5-point 2D grid, `1024` rows): `[41.057 µs 46.310 µs 55.844 µs]`
     - `tdma_solve` (`n = 256`): `[18.281 µs 23.875 µs 28.060 µs]`
     - `hex_ring_coords` (`R = 17`, `919` hexagons): `[9.3174 µs 13.796 µs 19.787 µs]`
     - `pav_increasing_f64` (`n = 1024`): `[11.004 µs 11.581 µs 13.121 µs]`
   - Zero changes to library dependencies; `criterion = { version = "0.8", default-features = false }` under `[dev-dependencies]` only.
3. **Blocking `cargo-semver-checks`:**
   - Once `0.1.0` lands on crates.io, promote `make semver-check` from informational to blocking in CI for all `4` published crates.
4. **Non-Breaking Internal Module Splits (zero public API change):**
   - `crates/atome-mesh/src/lib.rs` → extracted `engine.rs` (`GeometryEngine` trait & shared helpers) and `expansion.rs` (idempotent thermal expansion), re-exported identically at crate root.
   - `crates/atome-viz/src/lib.rs` → extracted `cast.rs` and `typography.rs`, re-exported identically at crate root.

---

## 2. 3D `XYZ` Meshes, Continuum Mechanics & Differentiable Sparse Algebra

### 2.1 Verified Kernel Contracts (`crates/atome-kernel/`, `#![forbid(unsafe_code)]`)

| Contract ID | Module (Implemented) | Formal Specification | Verification Stack |
| :--- | :--- | :--- | :--- |
| **`C48`** (3D `XYZ` indexing) | `crates/atome-kernel/src/xyz.rs` | `xyz_index(i, j, k, nx, ny, nz) = i + nx * (j + ny * k)` is bijective onto `[0, nx * ny * nz)`, strictly bounds-checked, and overflow-free (checked `usize` products); inverse `xyz_coords(idx, nx, ny, nz)` satisfies exact round-trip | Creusot `0.16` + Kani symbolic `(nx, ny, nz)` + Rocq `L1_8_XyzIndexing.v` |
| **`C49`** (Face-graph validity) | `crates/atome-kernel/src/face_graph.rs` | General polyhedral face-graph validator: symmetric neighbor adjacency (`nbr(c, f) = c' => exists f', nbr(c', f') = c`), strictly positive finite face areas and cell volumes, boundary-face tag completeness, zero self-loops | Creusot `0.16` + Kani + `SplitMix64` property tests |
| **`C57`** (Continuum & contact) | `crates/atome-kernel/src/continuum.rs` | 3D hexahedral node indexing bijection, contact-pair validation, exact `2×2×2` Gauss–Legendre hex volume, Signorini penalty pressure, Coulomb friction clamp, thermal contact conductance | Creusot `0.16` + Kani + Rocq `L1_9_ContinuumAdjoint.v` |
| **`C58`** (Sparse adjoint/VJP) | `crates/atome-kernel/src/sparse_adjoint.rs` | CSR and `2×2` BSR transpose permutation validation, adjoint SpMV duality, VJP, and implicit-solve sensitivity | Creusot `0.16` + Kani + Rocq `L1_9_ContinuumAdjoint.v` |

### 2.2 `Xyz3dMesh` (`crates/atome-mesh/`)

- **Struct:** `Xyz3dMesh` storing strictly positive non-uniform cell widths `dx: Vec<f64>` (`nx`), `dy: Vec<f64>` (`ny`), `dz: Vec<f64>` (`nz`), reference coordinates `(x0, y0, z0)`, immutable cold corner nodes `(nx+1)*(ny+1)*(nz+1)`, and `6` boundary labels (`Left`, `Right`, `Front`, `Back`, `Bottom`, `Top`).
- **Constructor invariants (fail-closed `MeshError`):**
  - `nx >= 1`, `ny >= 1`, `nz >= 1`; checked `nx * ny * nz` fits in `usize`.
  - All widths strictly positive and finite (`w > 0.0 && w.is_finite()`).
  - Satisfies `atome_kernel::xyz` indexing and `atome_kernel::face_graph` validation at construction time.
- **`GeometryEngine` implementation:**
  - `6` faces per interior cell (`-x, +x, -y, +y, -z, +z`), exact cell centers, volumes `dx_i * dy_j * dz_k`, face areas, and center-to-center distances `0.5 * (w_a + w_b)`.
  - Idempotent 3D thermal expansion scaling `dx`, `dy`, `dz` uniformly or anisotropically from immutable cold reference state without cumulative drift (zero-allocation in-place face metric refresh).
  - `VtkGeometryData` export emitting standard VTK hexahedral cells (`VTK_HEXAHEDRON = 12`) compatible with `atome-viz` VTU/PVD writers.
- **Verification & Acceptance Gates:**
  - Round-trip integration test (`build -> validate -> expand -> VTU -> parse back`) and 3D Method of Manufactured Solutions (MMS) order-2 finite-volume Laplacian convergence test under `crates/atome-mesh/tests/xyz_mesh_integration.rs`.
  - **Zero regression:** All existing `RZ`, `Hex2D`, `HexZ`, and `PinCutout*` tests, `250 + 34` Creusot proofs, `18 + 1` Kani harnesses, and `60/60` Rocq theorems stay green.
  - **`#![forbid(unsafe_code)]`:** Preserved workspace-wide across all crates and `layer2_rust/`.

---

## 3. Consumer Impact

| Consumer | Benefit |
| :--- | :--- |
| **`atome-nuclear`** | Powers Cartesian `PWR` (`VERA`) & `HTGR` block solvers via `Xyz3dMesh` behind `atome-sdk` |
| **`atome-mc`** | Zero breaking changes to reused kernel contracts (interpolation, prefix sums, hex geometry/symmetry, UQ sampler, GPU launch); Criterion benches establish baseline for shared kernels |
| **`atome-results`** | Enables `studies/pwr/vera/` VTU visualization and geometry parity checks |
