# atome-kernel

Physics-agnostic, formally verified discrete indexing, sparse linear algebra, 3D continuum mechanics, hexagonal geometry, numerical kernels, uncertainty sampling, GPU launch layouts, and tensor-compression contracts for **[`atome-core`](https://github.com/atome-project/atome-core)**.

`atome-kernel` is the zero-runtime-dependency verification core of the workspace (only `creusot-std` is linked for formal contracts, which compile out on standard builds). Downstream physics solvers—including nuclear, CFD, thermo-mechanics, and Monte Carlo codes—call these checked runtime helpers directly instead of duplicating index math or boundary guards.

## Verification & Safety Posture

- **Deductive proofs (Creusot `0.16` / Why3):** `250` replayed proof files (`verif/` + `why3find.proofs/`), `0` `#[trusted]` attributes.
- **Bounded model checking (Kani `0.68`):** `18` symbolic `f64`/integer harnesses (`make kani`).
- **Foundational Layer 1 correspondence:** backed by `9` Rocq `9.3.1` modules (`60/60` headline theorems, `201 Qed.`, `0 Admitted` in `rocq/theories/`).
- **Automated tests:** `82` tests (`62` unit + `7` property-based integration + `13` doc-tests).
- **Memory safety:** `#![forbid(unsafe_code)]` crate-wide (`0` `unsafe` blocks); manual `Display` error types (`KernelError`, `SolverErr`) to remain Creusot-compatible.

## Module Overview (`35` Submodules)

| Domain | Modules | Key Capabilities |
| :--- | :--- | :--- |
| **3D Structured & Polyhedral Meshes** | `xyz`, `face_graph`, `graph`, `aggregate` | Checked `i + nx * (j + ny * k)` indexing & inverse decoding, exact face counts, polyhedral face-graph validation, cell-face CSR & coarse-block aggregation |
| **Continuum Mechanics & Contact** | `continuum` | Hexahedral corner indexing (`(nx+1)*(ny+1)*(nz+1)`), 8-corner gather, corner Jacobian & exact `2×2×2` Gauss–Legendre hex volume, Signorini normal penalty, Coulomb friction clamp, thermal contact conductance |
| **Sparse Linear Algebra & Adjoint** | `csr`, `bsr`, `transpose`, `sparse_adjoint`, `etree` | CSR and `2×2` BSR validation, `O(n_rows + n_cols + nnz)` counting-sort CSR transpose, forward/adjoint SpMV (`A x`, `A^T y`), exact VJP `(dx, dvalues)`, implicit-solve sensitivity, elimination-tree invariants |
| **Hexagonal & Pin-Cutout Geometry** | `hexgeom`, `hexsym`, `cutout` | Hex ring counts & bijections, `120°` rotational symmetry quotient orbits, Voronoi pin/rim counts, fixed-point flat tick interval overlay |
| **Indexing, Permutations & Layouts** | `prefix`, `perm`, `slab`, `split`, `batch_layout`, `launch` | Overflow-checked exclusive prefix sums & skyline envelopes, permutation inversion/validation, slab/split partitions, GPU batch & `CheckedLaunch` grid descriptors |
| **Numerical Solvers & Units** | `tdma`, `brent`, `anderson`, `interp`, `rat`, `units` | Diagonally dominant tridiagonal elimination (`solve_tdma_f64`), verified Brent–Dekker bracket/config invariants & root finder, Anderson ring-buffer indexing, monotone bracket search, exact rational helpers, physical unit newtypes |
| **UQ & Tensor Compression** | `uq_sampler`, `wilks`, `atg_codec`, `atg_dyadic`, `atg_layout`, `atg_pav`, `atg_screen` | Injective `SplitMix64` stream counters & LHS draws, one-/two-sided `95/95` Wilks order indices, dyadic quantization, tensor-train layouts, `O(n)` isotonic Pool-Adjacent-Violators (`pav_increasing_f64`), verified-tail screening |
| **Schema & Checked Casts** | `hdf5_schema`, `cast`, `error` | Bundle schema bounds, overflow-checked numeric casts, `KernelError` / `SolverErr` |

## Quick Example

```rust
use atome_kernel::prefix::exclusive_prefix_sum_opt;
use atome_kernel::sparse_adjoint::{csr_spmv_adjoint_f64, csr_spmv_f64};

let offsets = exclusive_prefix_sum_opt(&[2, 3, 1]);
assert_eq!(offsets, Some(vec![0, 2, 5, 6]));

// Discrete adjoint duality: <A x, y> == <x, A^T y>
let (indptr, indices, values) = ([0_u32, 2, 3], [0_u32, 2, 1], [1.5_f64, -2.0, 3.0]);
let (x, y) = ([1.0, 2.0, -1.0], [0.5, -1.5]);
let (mut ax, mut aty) = ([0.0; 2], [0.0; 3]);
csr_spmv_f64(2, 3, &indptr, &indices, &values, &x, &mut ax)?;
csr_spmv_adjoint_f64(2, 3, &indptr, &indices, &values, &y, &mut aty)?;
let dot_fwd = ax[0] * y[0] + ax[1] * y[1];
let dot_adj = x[0] * aty[0] + x[1] * aty[1] + x[2] * aty[2];
assert!((dot_fwd - dot_adj).abs() < 1.0e-14);
# Ok::<(), atome_kernel::SolverErr>(())
```

## Verification & Benchmarks (from repo root)

```bash
cargo test -p atome-kernel --locked
RUSTDOCFLAGS="-D warnings" cargo doc -p atome-kernel --no-deps
make creusot   # Replay all 250 Creusot proof files
make kani      # Run all 18 Kani symbolic harnesses
cargo bench -p atome-kernel --bench kernel_bench
```

## Documentation & Links

- API reference: <https://docs.rs/atome-kernel>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`../../LICENSE`)
- Documentation: CC-BY 4.0 (`../../doc/LICENSE`)
