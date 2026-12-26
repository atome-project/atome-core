# Machine-Checked Layer 1 ↔ Layer 2 Bridge Map (`atome-core`)

Maps **all `60/60` audited Layer 1 Rocq headline theorems** (verified against `scripts/check_rocq_assumptions.sh`, `rocq/theories/*.v`, and local artifacts by `scripts/check_bridge_map.sh`) to the `atome-kernel` modules and isolated `layer2_rust/simd_lane/` harnesses inside `atome-core`.

> **Semantic seam status:** Semi-automated (`doc/BRIDGE-MAP.md` `60/60` bijection check in CI + bounded `Kani` harnesses + `#[trusted]` count lock). Automated `Real`-to-`f64` refinement from Rocq to Rust is out of scope. Layer 3 CUDA `ExprDag` equivalence lives in `atome-nuclear`.

---

## 1. Complete 60-Theorem Layer 1 → `atome-kernel` Map

| Layer 1 Rocq Theorem | Module | Rust Target (`atome-core`) | Key Hypothesis / Caveat |
| :--- | :--- | :--- | :--- |
| `OzakiZ.ozaki_guard_bits_ge_b_plus_2` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | `1 <= S <= 8`, `b_eff = 7S - 1`, `q >= b_eff + 2` |
| `OzakiZ.ozaki_i32_slice_no_overflow` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Single-slice `i32`: `k * 127^2 <= 2^31 - 1` |
| `OzakiZ.ozaki_i32_max_k_sharp` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Sharp bound `k <= 133,144` |
| `OzakiZ.ozaki_i64_cross_slice_wraparound_free` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Cross-slice `i64`: `S * k * 127^2 < 2^62` (`G_q = 0`) |
| `OzakiZ.ozaki_mma_sync_eq_dp4a_integer_sum` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Chunked tile summation equals flat `dp4a` over `Z` |
| `OzakiFP64.ozaki_splitting_invariant_R` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Bounded intra-row dynamic range vs `e_{a,r}` |
| `OzakiFP64.ozaki_triangular_truncation_bound_R` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Triangular pruning `s_a + s_b < S` |
| `OzakiFP64.ozaki_dot_triangular_bound_R` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Exact factor `k * 2^(ea+eb) * 2^(-7S) * (64/127) * (S+1)` |
| `OzakiFP64.ozaki_diag_acc_eq_triang_dot` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Exact identity equating `OzakiZ.z_diag_acc` to `ozaki_triang_dot_R` |
| `OzakiFP64.ozaki_inv_127_sq_f64_err` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | `1/127^2` incurs `<= 0.5 ulp` in `binary64` |
| `OzakiFP64.ozaki_ldexp_exact_normal` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Power-of-two scaling exact in normal range |
| `OzakiFP64.ozaki_ldexp_reconstruction_bound` | `rocq/theories/L1_1_Ozaki.v` | `crates/atome-kernel/src/atg_dyadic.rs` | Unconditional `error_N_FLT`; dynamic-range caveat applies |
| `orth_projector_error_orthogonal` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Pythagorean orthogonality `(I - P) T ⊥ (P T - T_hat)` |
| `proj_first_k_is_orth_projector` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Concrete witness inhabiting `is_orth_projector` for `k <= n` |
| `proj_first_k_is_w_orth_projector` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Concrete witness inhabiting `is_w_orth_projector` |
| `tt_svd_eckart_young_tail` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Sequential orthogonal-projector truncation bound |
| `tt_svd_weighted_eckart_young_tail` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Weighted Frobenius norm truncation |
| `mat_vec_normF_le` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_layout.rs` | Submultiplicativity via Cauchy–Schwarz |
| `tt_dyadic_core_quantization_bound` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_codec.rs` | `b`-bit dyadic core quantization multilinear bound |
| `anti_bloat_fallback_exact` | `rocq/theories/L1_2_TTQuant.v` | `crates/atome-kernel/src/atg_codec.rs` | Exact `17/20 = 0.85x` fallback gives error `0` |
| `pav_length` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | Block-count conservation `sum cnts == n` |
| `pav_in_monotone_cone` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | `mono_violations = 0` on output |
| `pav_preserves_range_clamp` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | Output lies inside `[min_orig, max_orig]` |
| `pav_variational_inequality` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | First-order monotone-cone variational inequality |
| `pav_l2_optimal` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | Weighted `L2` optimality for all monotone `y` |
| `pav_cone_nonexpansive` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | `||P_C(x) - y||_w <= ||x - y||_w` for monotone `y` |
| `pav_firmly_nonexpansive` | `rocq/theories/L1_3_PAV.v` | `crates/atome-kernel/src/atg_pav.rs` | Firm non-expansiveness for all `x1, x2` |
| `wilks_partition_disjoint_cover` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/atg_screen.rs` | Disjoint `pilot` / `verified` / `interior` partition |
| `wilks_upper_exact_under_deterministic_residual_bound` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/wilks.rs` | Conditional on certified deterministic residual bound |
| `wilks_lower_exact_under_deterministic_residual_bound` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/wilks.rs` | Conditional on certified deterministic residual bound |
| `wilks_two_sided_exact_under_deterministic_residual_bound` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/wilks.rs` | `±3·LOO` heuristic is probabilistic, not unconditional |
| `wilks_conformal_union_bound_risk` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/atg_screen.rs` | Bonferroni finite-union risk aggregation |
| `finite_uniform_prob_bonferroni` | `rocq/theories/L1_4_WilksScreen.v` | `crates/atome-kernel/src/wilks.rs` | Concrete `ProbSpace` witness on `{0, ..., n - 1}` |
| `binary32_normal_reciprocal_finite_normal` | `rocq/theories/L1_5_F32Precond.v` | `crates/atome-kernel/src/bsr.rs` | `|diag| in [2^-126, 2^126]` required |
| `binary64_to_binary32_normal_safe` | `rocq/theories/L1_5_F32Precond.v` | `crates/atome-kernel/src/bsr.rs` | Cast safety inside normal `binary32` range |
| `block2x2_diag_precond_f32_rel_err` | `rocq/theories/L1_5_F32Precond.v` | `crates/atome-kernel/src/bsr.rs` | Pre-inverted 2×2 entries cast `f64 -> f32` |
| `b64_plus_rel_error_exact_subnormal` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/tdma.rs` | Requires `--ftz=false` on GPU devices |
| `two_pass_reduction_cta_perm_independent` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/transpose.rs` | Arbitrary CTA arrival permutation invariance |
| `tree_sum_error_bound` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/tdma.rs` | Higham `gamma_h * sum |x_i|` bound |
| `two_pass_block_seq_sum_error_bound` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/transpose.rs` | Sequential ascending pass-2 (`--fmad=false`) |
| `spmv_row_fma_depth_d_bound` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/bsr.rs` | Unconditional `error_N_FLT` fused-FMA tree |
| `spmv_row_nofmad_depth_d1_bound` | `rocq/theories/L1_6_GpuReductions.v` | `crates/atome-kernel/src/bsr.rs` | Unconditional `error_N_FLT` non-fused tree |
| `exclusive_prefix_sum_length` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/prefix.rs` | Constructive length `S (length xs)` (`C16`) |
| `exclusive_prefix_sum_step` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/prefix.rs` | Exact recurrence `ptr[i+1] = ptr[i] + xs[i]` |
| `exclusive_prefix_sum_monotone` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/prefix.rs` | Non-decreasing for `i <= j <= length xs` |
| `exclusive_prefix_sum_last` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/prefix.rs` | Total conservation `ptr[n] = list_sum xs` |
| `perm_pair_symmetric` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/perm.rs` | `is_perm_pair perm inv -> is_perm_pair inv perm` (`C15`) |
| `perm_pair_injective` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/perm.rs` | Forward map injectivity over `0..n` |
| `perm_pair_bijection_count` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/perm.rs` | Exact multiplicity `1` for `k < length perm` |
| `perm_pair_out_of_range_count` | `rocq/theories/L1_7_PrefixPerm.v` | `crates/atome-kernel/src/perm.rs` | Exact multiplicity `0` for `k >= length perm` |
| `xyz_index_lt_count` | `rocq/theories/L1_8_XyzIndexing.v` | `crates/atome-kernel/src/xyz.rs` | Constructive bound `xyz_index < nx * ny * nz` (`C48`) |
| `xyz_coords_index_roundtrip` | `rocq/theories/L1_8_XyzIndexing.v` | `crates/atome-kernel/src/xyz.rs` | Left inverse `xyz_coords(xyz_index(i,j,k)) = (i,j,k)` |
| `xyz_index_coords_roundtrip` | `rocq/theories/L1_8_XyzIndexing.v` | `crates/atome-kernel/src/xyz.rs` | Right inverse `xyz_index(xyz_coords(idx)) = idx` |
| `xyz_index_injective` | `rocq/theories/L1_8_XyzIndexing.v` | `crates/atome-kernel/src/xyz.rs` | Distinct valid `(i, j, k)` yield distinct linear indices |
| `xyz_face_count_exact` | `rocq/theories/L1_8_XyzIndexing.v` | `crates/atome-kernel/src/xyz.rs` | Exact `3*nx*ny*nz + ny*nz + nx*nz + nx*ny` for `nx,ny,nz >= 1` |
| `deform_volume_scaling_pos` | `rocq/theories/L1_9_ContinuumAdjoint.v` | `crates/atome-kernel/src/continuum.rs` | Positive Jacobian determinant preserves positive element volume (`C57`) |
| `deform_idempotent_from_ref` | `rocq/theories/L1_9_ContinuumAdjoint.v` | `crates/atome-kernel/src/continuum.rs` | Displacement applied from immutable reference config is idempotent (`C57`) |
| `contact_penalty_signorini_nonneg_compl` | `rocq/theories/L1_9_ContinuumAdjoint.v` | `crates/atome-kernel/src/continuum.rs` | Signorini penalty pressure satisfies non-negativity & complementarity (`C57`) |
| `sparse_adjoint_dot_duality` | `rocq/theories/L1_9_ContinuumAdjoint.v` | `crates/atome-kernel/src/sparse_adjoint.rs` | Exact discrete adjoint identity `<A x, y> = <x, A^T y>` (`C58`) |
| `sparse_vjp_directional_deriv` | `rocq/theories/L1_9_ContinuumAdjoint.v` | `crates/atome-kernel/src/sparse_adjoint.rs` | Exact sparse VJP directional derivative linearity (`C58`) |

---

## 2. Isolated Layer 2 Verification Targets

| Layer Obligation | File | Proof / Test Mechanism |
| :--- | :--- | :--- |
| **SIMD Lane Congruence** | `layer2_rust/simd_lane/src/lib.rs` | Creusot (`34` proofs; `10` `#[trusted]` FP leaf methods locked by `scripts/check_trusted_count.sh`) + `check_simd4_matches_scalar_axpy_f64` |
| **In-Kernel Contracts** | `crates/atome-kernel/src/` | Creusot (`250` proofs, `0` `#[trusted]`) + `18` Kani harnesses + `unsafe_code = "forbid"` |
