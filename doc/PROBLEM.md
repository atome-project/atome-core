# Bounded Verification Scope — `atome-core`

**`atome-core`** applies a two-layer formal verification stack (Layer 1 Rocq/Flocq/Interval + Layer 2 Creusot/Kani) to its physics-agnostic numerical, discrete-indexing, graph, continuum, sparse-adjoint, UQ, and tensor-compression building blocks. Layer 3 CUDA `ExprDag` equivalence resides in [`atome-nuclear`](https://github.com/atome-project/atome-nuclear), which owns the GPU kernels.

---

## 1. Why Split Obligations Across Layers?

No single verifier handles dependent IEEE-754 rounding analysis, Rust borrow semantics, and bounded symbolic arithmetic equally well:

1. **Real and IEEE-754 error analysis (Layer 1 — Rocq + Flocq + Interval):** Proves integer non-overflow bounds, orthogonal-projector optimality, exact rounding bounds under IEEE-754 `binary64`/`binary32`, algebraic continuum/adjoint identities, and constructive discrete bijections without tool-timeout compromises.
2. **Systems-level safety, indexing & vectorization (Layer 2 — Creusot + Kani):** Proves zero panics, CSR/BSR/face-graph validity, 3D structured indexing, prefix-sum and permutation inverses, overflow-checked arithmetic, and lane-width-independent SIMD loop equivalence directly on Rust source code with `unsafe_code = "forbid"`.
3. **Host-to-device kernel equivalence (Layer 3 — in `atome-nuclear`):** Compiles live production `.cu` kernels with a non-reassociating symbolic `ExprDag` scalar against Rust mirrors.

---

## 2. Layer 1 Mathematical Algorithms (`rocq/theories/`, `AtomeCore`)

| Algorithm | Problem Statement | Core Property Proved | Module |
| :--- | :--- | :--- | :--- |
| **INT8-sliced `binary64` matrix multiply (Ozaki scheme)** | Split floating-point matrix entries into `S` signed `i8` slices (`1 <= S <= 8`), accumulate per-slice products in `i32` (or chunked `mma.sync`) and cross-slice sums in `i64`, then reconstruct via `ldexp` and `1/127^2` in `binary64`. | Exact non-overflow (`k <= 133,144` in `i32`, `G_q = 0` in `i64`), chunked vs. flat integer equivalence over `Z`, exact diagonal-sum identity, truncation bound, and unconditional `error_N_FLT` reconstruction. | `L1_1_Ozaki.v` |
| **TT-SVD compression & dyadic quantization** | Approximate a high-order tensor via sequential orthogonal projections (Oseledets `TT-SVD`), quantize cores onto a `b`-bit dyadic grid, and fall back to uncompressed storage above `0.85x`. | Pythagorean error orthogonality, concrete `proj_first_k` witnesses, unweighted and weighted Eckart–Young tail bounds, Cauchy–Schwarz contraction, multilinear quantization bound, and exact zero-error fallback. | `L1_2_TTQuant.v` |
| **Weighted isotonic projection (Barlow PAV)** | Compute the unique weighted `L2`-best non-decreasing sequence via Pool-Adjacent-Violators (`PAV`). | Length and range-clamp preservation, monotonicity (`mono_violations = 0`), variational inequality, global weighted `L2` optimality, cone non-expansiveness, and firm non-expansiveness. | `L1_3_PAV.v` |
| **Verified-tail order-statistic screening (Wilks)** | Partition samples into pilot, verified-tail, and interior subsets; screen tail candidates using a residual bound; aggregate failure risk across replicas. | Disjoint partition cover, conditional deterministic exactness over concrete `merged_val`, Bonferroni finite-union risk bound, and concrete uniform finite `ProbSpace` witness. | `L1_4_WilksScreen.v` |
| **`binary32` 2×2 block-Jacobi preconditioning** | Store pre-inverted 2×2 diagonal blocks cast from `binary64` to `binary32` and apply them in `binary64`. | Normal-range reciprocal safety (`\|d\| in [2^-126, 2^126]`), `f64 -> f32` cast safety, and unconditional `error_N_FLT` relative error bound (2×2 inversion itself is outside scope). | `L1_5_F32Precond.v` |
| **Two-pass GPU reductions & SpMV dot products** | Reduce arrays across thread blocks via intra-block binary trees plus deterministic ascending pass-2 summation; compute SpMV row dot products with explicit FMA or unfused arithmetic. | Subnormal-exact `binary64` addition (`--ftz=false`), arbitrary CTA `Permutation` invariance, Higham tree + sequential depth bound (`h_intra + len(blocks)`), and unconditional `error_N_FLT` SpMV bounds. | `L1_6_GpuReductions.v` |
| **Exclusive prefix sums & permutation pairs** | Compute exclusive segment offsets (`prefix.rs`) and verify mutually inverse permutation pairs (`perm.rs`) for CSR/envelope layouts and fill-reducing reorderings. | Constructive length `S (length xs)`, adjacent recurrence, monotonicity, total-sum conservation, symmetry, injectivity, exact in-range multiplicity `1`, and out-of-range multiplicity `0`. | `L1_7_PrefixPerm.v` |
| **3D Cartesian `XYZ` indexing & face counts** | Linearize structured 3D grid cells as `i + nx * (j + ny * k)` (`xyz.rs`), decode linear indices back to `(i, j, k)`, and count total interior + boundary faces. | Constructive upper bound `xyz_index < nx * ny * nz`, exact left/right coordinate inverses, injectivity, and exact total face count `3*nx*ny*nz + ny*nz + nx*nz + nx*ny`. | `L1_8_XyzIndexing.v` |
| **Continuum deformation, Signorini contact & sparse adjoint** | Preserve positive hexahedral volume under deformation from a cold reference, enforce Signorini normal contact complementarity (`continuum.rs`), and differentiate sparse CSR matrix-vector products (`sparse_adjoint.rs`). | Positive principal-stretch volume preservation, reference-state idempotence, Signorini non-negativity & complementarity, exact CSR transpose duality `<A x, y> = <x, A^T y>`, and exact sparse VJP directional derivative. | `L1_9_ContinuumAdjoint.v` |

---

## 3. Layer 2 Rust Components

| Component | Problem Statement | Core Property Proved | Location |
| :--- | :--- | :--- | :--- |
| **Physics-agnostic verified kernel crate** | Structured 3D `XYZ` indexing, polyhedral face-graph checks, continuum hex/contact contracts, sparse transpose/adjoint/VJP, Brent–Dekker bracket/config invariants, CSR/BSR validity, prefix sums, permutation inverses, hex geometry/symmetry, UQ sampler, Wilks statistics, GPU launch descriptors, and `ATG` tensor contracts. | **`274`** Creusot `0.16` proof files (`verif/` + `why3find.proofs/`), **`18`** Kani harnesses, `unsafe_code = "forbid"`, and **`0`** `#[trusted]` attributes. | `crates/atome-kernel/` |
| **Lane-width-independent SIMD kernels** | Generic `axpy`, Horner `fma_poly`, `envelope_accum_step`, and `select_clamp` over a 9-op `Lane` trait (`ScalarLane` `W=1`, `Simd4Lane` `W=4`). | Universal equivalence across all slice lengths `n` via opaque FP logic ops (`34` Creusot proof files), verified `load`/`store`, `3` Kani harnesses (`alpha = 1.5`), `2` `to_bits()` unit tests + `1` doc-test; TCB locked at `10` `#[trusted]` FP leaf methods. | `layer2_rust/simd_lane/` |

---

## 4. Out of Scope

- Nuclear-physics closures, codec (`ZAI`), Bateman clamping, host controller typestate (`host_audit`), and live CUDA `ExprDag` equivalence (`opgraph/`) live in [`atome-nuclear`](https://github.com/atome-project/atome-nuclear).
- Full PDE/ODE mesh convergence, compiler/hardware verification (`rustc`, LLVM, CPUs), and regulatory certification are outside proof scope.
