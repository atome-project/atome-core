# Formal Proof Layers — `atome-core`

This document states the exact mathematical obligations, proof techniques, formal hypotheses, and verification commands implemented inside **`atome-core`**. For problem statements, see [`PROBLEM.md`](PROBLEM.md); for the `60/60` theorem-to-module bijection, see [`BRIDGE-MAP.md`](BRIDGE-MAP.md).

Layer 3 CUDA `ExprDag` equivalence resides in `atome-nuclear/opgraph/`, which owns the production `.cu` kernels.

---

## Verification Summary

| Component | Verified Count | Command |
| :--- | :--- | :--- |
| Layer 1 `Rocq` modules (`rocq/theories/`, `AtomeCore`) | **`9`** files, **`201 Qed.`** total (**`60/60`** audited headline theorems, `0 Admitted`) | `make check-rocq-all` |
| Layer 2 in-kernel contracts (`crates/atome-kernel/`) | **`274`** Creusot proof files, **`18`** Kani harnesses, **`0`** `#[trusted]` | `make creusot && make kani` |
| Layer 2 SIMD congruence (`layer2_rust/simd_lane/`) | **`34`** Creusot proof files (`verif/` + `why3find.proofs/`), `2` leaf impls (**`10`** locked `#[trusted]` FP methods), **`3`** Kani harnesses, **`3`** tests (`2` unit + `1` doc-test) | `make layer2 && make check-trusted` |
| Theorem-to-code bridge map (`doc/BRIDGE-MAP.md`) | **`60/60`** exact bijection + **`16`** local files + **`1`** harness | `make check-bridge-map` |
| `opam` switch lock (`rocq/atome-rocq.opam.switch`) | **`10/10`** pinned packages verified | `make check-rocq-switch` |
| Workspace automated tests (`4` crates) | **`176`** tests (`131` unit/integration + `45` doc-tests), `0` `unsafe` | `make test` |

---

## Layer 1 — Foundational Real, Integer & IEEE-754 Proofs (`rocq/theories/`)

Verified with **The Rocq Prover 9.3.1**, **rocq-stdlib 9.2.0**, **coq-flocq 4.2.2**, and **coq-interval 4.11.5** inside the shared `atome-rocq` `opam` switch (`rocq/atome-rocq.opam.switch`; override via `ROCQ_SWITCH=<name>`).

`make check-assumptions` runs `Print Assumptions` (with a portable `300 s` timeout, overridable via `ROCQ_ASSUMPTIONS_TIMEOUT`) on all **`60`** headline theorems and fails closed on any custom or unapproved axiom:

- **`19`** theorems closed under the global context (zero axioms — `OzakiZ`, `L1_7_PrefixPerm`, `L1_8_XyzIndexing`, etc.)
- **`41`** theorems using only approved stdlib classical-reals axioms (`ClassicalDedekindReals`, `Classical_Prop`, `FunctionalExtensionality`)
- **`0`** theorems requiring kernel machine primitives (`PrimFloat`/`PrimInt63`/`PrimArray`)

| Module | Headline Theorems | Total `Qed.` | Proof Technique, Obligations & Key Hypotheses |
| :--- | ---: | ---: | :--- |
| [`rocq/theories/L1_1_Ozaki.v`](../rocq/theories/L1_1_Ozaki.v) | `12` | `40` | Exact integer non-overflow (`k <= 133,144` in `i32`, `G_q = 0` in `i64`), chunked `mma.sync` vs. flat `__dp4a` equivalence over `Z`, exact `z_diag_acc` identity, sharp factor `k * 2^(ea+eb) * 2^(-7S) * (64/127) * (S+1)`, `1/127^2 <= 0.5 ulp`, and unconditional `error_N_FLT` `S`-diagonal `binary64` loop. **Hypothesis:** bounded intra-row dynamic range relative to `e_{a,r}`. |
| [`rocq/theories/L1_2_TTQuant.v`](../rocq/theories/L1_2_TTQuant.v) | `8` | `35` | Orthogonal-projector Pythagorean lemma (`orth_projector_error_orthogonal`), concrete witnesses `proj_first_k_is_orth_projector` and `proj_first_k_is_w_orth_projector`, unweighted and weighted `TT-SVD` Eckart–Young tail bounds, Cauchy–Schwarz `mat_vec_normF_le`, multilinear `b`-bit dyadic quantization bound, and exact `17/20 = 0.85x` fallback. |
| [`rocq/theories/L1_3_PAV.v`](../rocq/theories/L1_3_PAV.v) | `7` | `47` | Barlow `PAV` length/cone/range preservation (`mono_violations = 0`), first-order variational inequality, exact weighted `L2` optimality (`pav_l2_optimal`), cone non-expansiveness, and firm non-expansiveness for all inputs `x1, x2`. |
| [`rocq/theories/L1_4_WilksScreen.v`](../rocq/theories/L1_4_WilksScreen.v) | `6` | `26` | Disjoint `pilot`/`verified`/`interior` partition, concrete `merged_val`, conditional verified-tail Wilks soundness under a certified deterministic residual bound, Bonferroni finite-union risk aggregation, and concrete `finite_uniform_prob` `ProbSpace` witness. **Caveat:** `±3·LOO` is probabilistic, not unconditional. |
| [`rocq/theories/L1_5_F32Precond.v`](../rocq/theories/L1_5_F32Precond.v) | `3` | `10` | Normal-range `binary32` reciprocal safety (`\|diag\| in [2^-126, 2^126]`), `f64 -> f32` cast safety, and unconditional `error_N_FLT` relative error bound on pre-inverted 2×2 diagonal entries applied in `f64` (2×2 determinant inversion not modeled). |
| [`rocq/theories/L1_6_GpuReductions.v`](../rocq/theories/L1_6_GpuReductions.v) | `6` | `18` | Subnormal-exact `binary64` addition (`--ftz=false`), arbitrary `Permutation` CTA-arrival invariance, Higham depth `h_intra + length blocks` sequential pass-2 bound, and unconditional `error_N_FLT` SpMV FMA / non-FMA bounds. |
| [`rocq/theories/L1_7_PrefixPerm.v`](../rocq/theories/L1_7_PrefixPerm.v) | `8` | `16` | Constructive proofs over `nat` / `list nat` mirroring `prefix.rs` and `perm.rs`: length, step recurrence, monotonicity, total-sum conservation, symmetry, injectivity, exact in-range `count_occ = 1`, and out-of-range `count_occ = 0`. |
| [`rocq/theories/L1_8_XyzIndexing.v`](../rocq/theories/L1_8_XyzIndexing.v) | `5` | `5` | Constructive proofs over `nat` mirroring `xyz.rs`: bound `xyz_index < nx * ny * nz`, left/right coordinate round-trips, injectivity, and exact total face count `3*nx*ny*nz + ny*nz + nx*nz + nx*ny`. |
| [`rocq/theories/L1_9_ContinuumAdjoint.v`](../rocq/theories/L1_9_ContinuumAdjoint.v) | `5` | `5` | Real-valued proofs mirroring `continuum.rs` and `sparse_adjoint.rs`: positive principal-stretch volume preservation, reference-state deformation idempotence, Signorini penalty non-negativity & complementarity, exact CSR adjoint dot-product duality `<A x, y> = <x, A^T y>`, and exact first-order sparse VJP directional derivative linearity. |

> **Why `60` vs. `201 Qed.`?** `check_rocq_assumptions.sh` and `BRIDGE-MAP.md` track the **`60` headline theorems** exposed as contracts. The remaining **`141 Qed.`** are internal helper lemmas proved inside the same files (zero `Admitted`).

---

## Layer 2 — Deductive Rust Verification & Bounded Checking

Verified with **Creusot 0.16 / Why3** (Alt-Ergo, Z3, CVC5) on `nightly-2026-10-26` and **Kani 0.68.0** (CBMC 6.11.0):

1. **In-kernel contracts (`crates/atome-kernel/`):**
   - **`274`** Creusot proof files (`verif/` + `why3find.proofs/`), **`18`** Kani harnesses, `unsafe_code = "forbid"`, and **`0`** `#[trusted]` attributes.
   - Verifies 3D `XYZ` indexing (`xyz.rs`), polyhedral face-graph checks (`face_graph.rs`), continuum hexahedral indexing & contact pairs (`continuum.rs`), sparse transpose/adjoint/VJP invariants (`sparse_adjoint.rs`, `transpose.rs`), Brent–Dekker bracket/config invariants (`brent.rs`), CSR/BSR validity, prefix sums, permutation inverses, hexagonal geometry/symmetry, UQ sampling, Wilks statistics, GPU launch descriptors, and `ATG` tensor contracts.
2. **Isolated SIMD congruence (`layer2_rust/simd_lane/`):**
   - **`34`** Creusot proof files (`verif/` + `why3find.proofs/`), **`3`** Kani harnesses (`alpha = 1.5_f64`), `2` silicon `to_bits()` unit tests across 15 lengths + `1` doc-test, `unsafe_code = "forbid"`, and `#![deny(clippy::indexing_slicing)]`.
   - Models FP primitives as opaque uninterpreted `#[logic(opaque)]` functions, proving lane-for-lane equivalence across all slice lengths `n` (`0`, `< W`, `k*W`, `k*W+r`). Only `2` leaf implementations (`ScalarLane`, `Simd4Lane`) carry `#[trusted]` (`10` methods total, locked by `scripts/check_trusted_count.sh`).
   - Host-controller typestate proofs (`host_audit/`) live in `atome-nuclear/layer2_rust/`.
