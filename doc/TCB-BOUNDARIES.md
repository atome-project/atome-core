# Threat Model & Trusted Computing Base (`atome-core`)

This document defines the assurance boundaries, residual trust assumptions, explicit non-goals, hypothesis-preservation contracts, and concrete failure-mode mitigations for everything verified inside **`atome-core`**.

---

## 1. Trusted Computing Base Matrix

| Component | Verification Mechanism | Assured Property | Residual TCB (Unproved) |
| :--- | :--- | :--- | :--- |
| **Layer 1 (`rocq/theories/`, `AtomeCore`)** | `Rocq 9.3.1` + `Flocq 4.2.2` + `Interval 4.11.5` (`9` files, **`201 Qed.`**, **`60/60`** headline theorems audited) | Unconditional `error_N_FLT` rounding (`L1_1`/`L1_5`/`L1_6`), Ozaki `i32`/`i64` & `z_diag_acc` reconstruction, TT+dyadic projectors (+ concrete `proj_first_k` witnesses), Barlow `PAV` `L2`-optimality & firm non-expansiveness, conditional Wilks soundness (+ concrete `finite_uniform_prob` witness), CTA-perm invariance & sequential pass-2 reductions, constructive prefix-sum & permutation bijections (`L1_7`), 3D `XYZ` indexing bijection & exact face count (`L1_8`), continuum deformation/Signorini contact & sparse adjoint/VJP duality (`L1_9`) | Rocq kernel, `rocq-stdlib` classical-reals axioms (`ClassicalDedekindReals`, `Classical_Prop`, `FunctionalExtensionality`), and specification fidelity between `.v` statements and Rust source code |
| **Bridge Seam** | `doc/BRIDGE-MAP.md` (`scripts/check_bridge_map.sh`) | Machine-checked `60/60` theorem-to-module bijection, theorem existence in `.v`, local file (`16`) & harness (`1`) existence | Semi-automated `Real`-to-`f64` seam (not automated refinement from Rocq to Rust) |
| **Layer 2 (`crates/atome-kernel/`)** | `Creusot 0.16` (**`274`** proofs) + **`18`** `Kani` harnesses + `unsafe_code = "forbid"` + **`0`** `#[trusted]` | 3D structured indexing (`xyz.rs`), CSR/BSR/polyhedral face-graph validity (`csr.rs`, `bsr.rs`, `face_graph.rs`), continuum hex/contact (`continuum.rs`), sparse adjoint/transpose (`sparse_adjoint.rs`, `transpose.rs`), Brent–Dekker bracket/config invariants (`brent.rs`), prefix sums, permutation inverses, hex geometry, UQ sampling, Wilks statistics, launch descriptors, `ATG` contracts | `rustc`/LLVM, `creusot-std`, Why3, Alt-Ergo/Z3/CVC5, CBMC bounds |
| **Layer 2 (`layer2_rust/simd_lane/`)** | `Creusot 0.16` (**`34`** proofs, `verif/` + `why3find.proofs/`) + **`3`** `Kani` harnesses (`alpha = 1.5_f64`) + **`3`** tests (`2` `to_bits()` unit + `1` doc-test) + `unsafe_code = "forbid"` + `#![deny(clippy::indexing_slicing)]` | Lane-for-lane scalar↔SIMD equivalence across all `n` (`0`, `< W`, `k*W`, `k*W+r`); `load`/`store` proved directly in Creusot | `2` leaf implementations (`ScalarLane`, `Simd4Lane`), comprising **`10` `#[trusted]` FP-arithmetic methods** (5 per leaf: `add`, `sub`, `mul`, `fma`, `clamp_low`) — **count locked `crates=0, layer2_rust=10` in `scripts/check_trusted_count.sh`** |

---

## 2. Explicit Non-Goals

1. **No CUDA kernel equivalence in `atome-core`:** Production `.cu` kernels and Layer 3 C++20 `ExprDag` equivalence live in `atome-nuclear/opgraph/`.
2. **No static GPU data-race-freedom proof:** Static DRF verification of CUDA shared-memory kernels is outside `atome-core`.
3. **No monolithic PDE/ODE convergence proof:** Mesh refinement convergence, global nonlinear solver stability, and discretization accuracy are outside proof scope.
4. **No verified compiler or hardware proof:** `rustc`, LLVM, and CPU silicon remain inside the TCB.
5. **No regulatory certification claim:** Formal verification strengthens mathematical and software assurance but does not replace qualification standards (e.g., ASME NQA-1 / ISO 19443).

---

## 3. Mandatory Mathematical & Statistical Caveats

Any report, specification, or paper excerpt citing `atome-core` proofs must preserve these qualifiers:

- **Ozaki precision factor & dynamic-range caveat (`L1_1_Ozaki.v`):** `ozaki_dot_triangular_bound_R` proves the exact bound `k * 2^(ea+eb) * 2^(-7S) * (64/127) * (S+1)` (not raw `2^(-(7S-1))`), relative to per-row scale exponents `e_{a,r}, e_{b,c}`. Rows mixing extreme magnitudes lose mantissa bits on tiny entries unless further split or equilibrated; `1/127^2` contributes up to `0.5 ulp` during `ldexp` reconstruction, and `ozaki_ldexp_reconstruction_bound` applies unconditional `error_N_FLT` rounding across the `S`-diagonal `binary64` loop.
- **Probabilistic tail-screening caveat (`L1_4_WilksScreen.v`):** The `±3·LOO` closure is probabilistic (~99.7% per point under Gaussian residuals), *not* an unconditional deterministic exactness proof. Deterministic exactness holds over concrete `merged_val` only under a certified residual bound, and `wilks_conformal_union_bound_risk` performs Bonferroni finite-union aggregation given per-replica risk `<= alpha_per_rep`.
- **`binary32` Jacobi preconditioner scope (`L1_5_F32Precond.v`):** `block2x2_diag_precond_f32_rel_err` proves unconditional `error_N_FLT` rounding for pre-inverted 2×2 entries cast `f64 -> f32` and applied in `f64`; the 2×2 determinant inversion itself is not modeled.
- **Sequential pass-2 GPU reduction model (`L1_6_GpuReductions.v`):** `two_pass_block_seq_sum_error_bound` matches a sequential ascending pass-2 loop over block partials with depth `h_intra + length blocks` (not a binary tree), assuming `--fmad=false` and `--ftz=false` on device; `spmv_row_fma_depth_d_bound` / `spmv_row_nofmad_depth_d1_bound` hold unconditionally via `error_N_FLT`.
- **Constructive integer indexing scope (`L1_7_PrefixPerm.v`, `L1_8_XyzIndexing.v`):** Proofs hold over unbounded mathematical `nat` / `list nat`; machine-width `usize` overflow prevention is discharged separately in Layer 2 (`crates/atome-kernel/src/{prefix,perm,xyz}.rs` + Kani overflow/bijection harnesses).
- **Real-valued continuum & sparse-adjoint identities (`L1_9_ContinuumAdjoint.v`):** Volume preservation, idempotence, Signorini complementarity, and CSR adjoint/VJP duality hold over exact mathematical `R`; IEEE-754 `f64` finiteness, positive Jacobian guards, and bounded symbolic checks are discharged in Layer 2 (`crates/atome-kernel/src/{continuum,sparse_adjoint}.rs` + Kani harnesses).
- **Inline PTX (`mma.sync.m16n8k32`):** Integer equivalence over `Z` (`ozaki_mma_sync_eq_dp4a_integer_sum`) equates chunked tile summation to flat `__dp4a` over `Z`, not raw GPU PTX instruction execution.

---

## 4. Per-Module Hypothesis-Preservation Matrix

| Layer 1 Module | Key Formal Preconditions | Where Discharged at Runtime / Layer 2 | Residual Unverified Gap |
| :--- | :--- | :--- | :--- |
| `L1_1_Ozaki.v` | Slice entries in `[-127, 127]`, `S` slices, non-overflowing `i32`/`i64` accumulators, per-row scale exponents `e_a, e_b` | `atome-kernel::split` / `atg_codec` / `atg_dyadic` + Creusot integer contracts | Extreme intra-row dynamic range loss; PTX `mma.sync` silicon behavior |
| `L1_2_TTQuant.v` | Valid orthogonal projector (`is_orth_projector`), dyadic step `2^-b`, concrete `proj_first_k` witness | `atome-kernel::atg_dyadic` + `atg_layout` + `atg_codec` | Specific runtime SVD truncation error vs. exact Eckart–Young optimum |
| `L1_3_PAV.v` | Non-empty real vector, non-negative weights | `atome-kernel::atg_pav` (Creusot + Kani + unit tests) | Floating-point pooling rounding relative to exact `R` |
| `L1_4_WilksScreen.v` | Probability space axioms (`finite_uniform_prob` witness), per-replica risk `<= alpha_per_rep`, certified residual bound | `atome-kernel::wilks` + `atg_screen` + `atome-uq::stats` | Gaussianity of `±3·LOO` residuals (probabilistic screening, not deterministic) |
| `L1_5_F32Precond.v` | Pre-inverted finite `2×2` blocks cast `f64 -> f32`, unconditional `error_N_FLT` | Caller supplies non-singular `2×2` inverse (`atome-kernel::bsr`) | Determinant inversion itself is outside Layer 1 |
| `L1_6_GpuReductions.v` | Ascending sequential pass-2 block order, `--fmad=false --ftz=false` | Downstream GPU harness (`atome-nuclear/opgraph/`) + `atome-kernel::{tdma,transpose,bsr,launch}` | Device compiler flag enforcement lives in `atome-nuclear` |
| `L1_7_PrefixPerm.v` | Unbounded `nat` counts and valid permutations | `atome-kernel::{prefix,perm}` + Kani `check_exclusive_prefix_sum_overflow` + property tests | None for bounded `usize` lengths verified by Creusot/Kani |
| `L1_8_XyzIndexing.v` | Positive grid extents `nx, ny, nz >= 1` over `nat` | `atome-kernel::xyz` (Creusot checked `usize` products + Kani bijection harness) + `atome-mesh::Xyz3dMesh` | None for bounded `usize` dimensions verified by Creusot/Kani |
| `L1_9_ContinuumAdjoint.v` | Strictly positive Jacobian/stretch, positive contact stiffness `k > 0`, matching CSR dimensions over `R` | `atome-kernel::{continuum,sparse_adjoint}` (Creusot + 4 Kani harnesses) + `atome-mesh::continuum` | IEEE-754 `f64` rounding difference vs. exact `R` arithmetic |

---

## 5. Layer 1 → Layer 2 → Layer 3 Semantic Seam Contracts

| Seam Boundary | What Crosses the Seam | Mechanized Enforcement | What Remains Outside |
| :--- | :--- | :--- | :--- |
| **Rocq `R`/`Z`/`nat` ↔ Creusot `Real`/`Int`** | Algorithm definitions, loop invariants, integer bounds | `doc/BRIDGE-MAP.md` + `scripts/check_bridge_map.sh` (`60/60` bijection + file/theorem existence) | Automated machine extraction / refinement proof from Rocq to Rust |
| **Creusot `Real` ↔ IEEE-754 `f64` / `f32`** | Checked runtime helpers, rounding envelopes, overflow guards | `Kani 0.68.0` symbolic `f64` harnesses (`18` core + `3` `simd_lane`), `#[trusted]` lock (`check_trusted_count.sh`), SplitMix64 property tests | Full universal IEEE-754 equivalence across arbitrary vector lengths |
| **Scalar Rust ↔ SIMD Lane (`layer2_rust/simd_lane/`)** | Lane-for-lane `add`/`sub`/`mul`/`fma`/`clamp_low` | `34` Creusot proofs (`load`/`store` proved), `3` Kani harnesses, `2` `to_bits()` unit tests + `1` doc-test | `10` locked `#[trusted]` leaf FP methods (`5` per leaf impl) |
| **Host Rust ↔ GPU Kernels (cross-repo)** | Mesh/CSR/launch descriptors (`atome-kernel::launch`) | Verified descriptor invariants in `atome-core`; live `.cu` `ExprDag` parity in `atome-nuclear/opgraph/` | NVRTC, PTXAS, CUDA driver, GPU silicon |

---

## 6. Threat Model: Concrete Failure Modes & Mitigations

| Failure Mode | Impact | Detecting Gate / Control | Residual Risk |
| :--- | :--- | :--- | :--- |
| **Silent `Admitted` / custom `Axiom` in Rocq** | Invalidates Layer 1 soundness | `make check-axioms-strict` + `make check-assumptions` (`rocq-replay` CI) | None (fail-closed) |
| **Stale `BRIDGE-MAP.md` vs. actual theorems/code** | Misleading traceability / dead links | `make check-bridge-map` (exact `60/60` bijection) | Human review for semantic fidelity |
| **`#[trusted]` creep in `crates/` or `layer2_rust/`** | Silently expands Layer 2 TCB | `scripts/check_trusted_count.sh` (locked `crates=0, layer2_rust=10`) | None (fail-closed) |
| **Memory-safety regression via `unsafe`** | UB, out-of-bounds read/write | `#![forbid(unsafe_code)]` workspace-wide + `check_rust_style.sh` | Compiler (`rustc`/LLVM) bugs only |
| **Integer overflow or malformed CSR/BSR/mesh inputs** | Panics or silent indexing bugs | Creusot contracts, Kani harnesses, `kernel_properties.rs` (2,000+ SplitMix64 trials/property), `mesh_pipeline.rs`, `xyz_mesh_integration.rs`, `continuum_integration.rs` | Unbounded adversarial heap allocation sizes |
| **MSRV or dependency license/advisory drift** | Downstream build or supply-chain failure | CI `msrv` (`1.89.0`), `hygiene` (`cargo-deny`, `cargo-machete`, `shellcheck`), `windows-check` | Zero-day upstream crate defects |
