# Implementation TODO — `atome-core` (`dev/0.2.0` → `1.0.0`)

Open items for **`atome-core`** on branch `dev/0.2.0` (`v0.1.0` tagged on `main` at `2d54f95`).

For technical specs, see [`M20-XYZ-SPEC.md`](M20-XYZ-SPEC.md); for live gates, see [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md); for the theorem bijection, see [`BRIDGE-MAP.md`](BRIDGE-MAP.md).

---

## Completed in `0.2.0`

- Criterion microbenchmark harness (`csr_transpose`, `tdma_solve`, `tdma_solve_batch4`, `hex_ring_coords`, `pav_increasing_f64`) + Pass 3 CPU PMU optimizations.
- Crate splits (`atome-mesh/{engine,expansion}.rs`, `atome-viz/{cast,typography}.rs`) and shared `impl_geometry_accessors!` macro.
- `M20` 3D `XYZ` indexing & face-graph contracts (`L1_8_XyzIndexing.v`) + `Xyz3dMesh` (`GeometryEngine`, `VTK_HEXAHEDRON`).
- `M30` continuum/contact primitives & `M35` sparse transpose/adjoint primitives (`L1_9_ContinuumAdjoint.v`).
- Fail-closed `creusot-replay` CI job wired to `ghcr.io/atome-project/creusot-why3:0.16`.

---

## Remaining Open Items

- [ ] After `0.1.0`/`0.2.0` publish to crates.io, promote `cargo-semver-checks` from informational to blocking in `.github/workflows/ci.yml`.
- [ ] Confirm live `creusot-replay` CI execution on the published `ghcr.io/atome-project/creusot-why3:0.16` image (closes **Gate 6**).

---

## Downstream Synchronization Matrix

| Consumer Repo | Blocking? | Hand-Off Point |
| :--- | :---: | :--- |
| `atome-nuclear` | **No** (`dev/0.2.0`) | `Xyz3dMesh`, `continuum`, and `sparse_adjoint` consumed by `atome-pwr`/`atome-htgr`/`atome-neutronics`; crates.io publish drops pre-publish CI patches |
| `atome-mc` | **No** | Consumes unchanged `0.1.0` contracts (activates on crates.io publish) |
| `atome-ndgen` | **No** | Shares `SplitMix64` stream specification (`C19`) for deterministic URR probability tables (`130/130` tests verified offline) |
| `atome-results` | **No** | Cartesian VTU export verified in `vera-model`; all offline study runners and `scorecard` green |
