(* SPDX-License-Identifier: MIT *)
(* AtomeCore -- Rocq Layer 1 Proofs: L1_9_ContinuumAdjoint
 *
 * Models continuum mesh deformation, Signorini penalty contact mechanics, and
 * sparse CSR adjoint / VJP duality:
 *   - Strictly positive principal-stretch volume scaling
 *   - Reference-state idempotence under repeated thermo-mechanical updates
 *   - Signorini penalty non-negativity, complementarity, and monotonicity
 *   - Exact sparse CSR transpose duality `<A x, y> = <x, A^T y>`
 *   - Exact first-order sparse VJP directional derivative for `J(A, x) = <y, A x>`
 *)

From Stdlib Require Import Unicode.Utf8 Reals Lra List.

Import ListNotations.
Open Scope R_scope.

(* - definitions section                                                    - *)

(* Deformed volume under principal stretches `(1 + ex, 1 + ey, 1 + ez)`. *)
Definition deform_volume (V0 ex ey ez : R) : R :=
  V0 * (1 + ex) * (1 + ey) * (1 + ez).

(* Deformed coordinate computed directly from cold reference `x0`. *)
Definition deform_coord (x0 disp : R) : R :=
  x0 + disp.

(* Recomputes deformed `(V, x)` from the cold reference `(V0, x0)`, ignoring
 * any prior hot state `(hot_V, hot_x)`. *)
Definition deform_from_ref (V0 x0 _hot_V _hot_x ex ey ez disp : R) : R * R :=
  (deform_volume V0 ex ey ez, deform_coord x0 disp).

(* Penalty contact pressure `p_n = max(0, -k_n * g_n)` for gap `g_n`. *)
Definition contact_penalty (k_n g_n : R) : R :=
  Rmax 0 (-k_n * g_n).

(* Weighted sparse matrix triplet `(row, col, val)`. *)
Record csr_triplet : Type := mk_triplet {
  tr_row : nat;
  tr_col : nat;
  tr_val : R
}.

(* Inner product `<A x, y>` accumulated over a finite list of CSR triplets. *)
Fixpoint spmv_dot (ts : list csr_triplet) (x y : nat → R) : R :=
  match ts with
  | [] => 0
  | t :: rest =>
      y (tr_row t) * (tr_val t * x (tr_col t)) + spmv_dot rest x y
  end.

(* Transpose inner product `<x, A^T y>` over the same CSR triplet list. *)
Fixpoint spmv_t_dot (ts : list csr_triplet) (x y : nat → R) : R :=
  match ts with
  | [] => 0
  | t :: rest =>
      x (tr_col t) * (tr_val t * y (tr_row t)) + spmv_t_dot rest x y
  end.

(* Entrywise perturbation of CSR triplet values by `dvs`. *)
Fixpoint spmv_perturb (ts : list csr_triplet) (dvs : list R) : list csr_triplet :=
  match ts, dvs with
  | t :: trest, dv :: drest =>
      mk_triplet (tr_row t) (tr_col t) (tr_val t + dv) :: spmv_perturb trest drest
  | ts', [] => ts'
  | [], _ => []
  end.

(* Exact VJP contraction `sum_k dA_k * (y(row_k) * x(col_k))`. *)
Fixpoint spmv_vjp_sum (ts : list csr_triplet) (dvs : list R) (x y : nat → R) : R :=
  match ts, dvs with
  | t :: trest, dv :: drest =>
      dv * (y (tr_row t) * x (tr_col t)) + spmv_vjp_sum trest drest x y
  | _, _ => 0
  end.

(* - deformation theorems section                                           - *)

(* Headline: strictly positive reference volume and principal stretches imply
 * strictly positive deformed volume. *)
Theorem deform_volume_scaling_pos :
  ∀ V0 ex ey ez : R,
    0 < V0 →
    0 < 1 + ex →
    0 < 1 + ey →
    0 < 1 + ez →
    0 < deform_volume V0 ex ey ez.
Proof.
  intros V0 ex ey ez HV0 Hx Hy Hz.
  unfold deform_volume.
  apply Rmult_lt_0_compat; [| exact Hz].
  apply Rmult_lt_0_compat; [| exact Hy].
  apply Rmult_lt_0_compat; assumption.
Qed.

(* Headline: applying the same strain and displacement to the cold reference
 * yields identical deformed volume and coordinate regardless of prior hot state. *)
Theorem deform_idempotent_from_ref :
  ∀ V0 x0 hot_V1 hot_x1 hot_V2 hot_x2 ex ey ez disp : R,
    deform_from_ref V0 x0 hot_V1 hot_x1 ex ey ez disp =
    deform_from_ref V0 x0 hot_V2 hot_x2 ex ey ez disp.
Proof.
  intros V0 x0 hot_V1 hot_x1 hot_V2 hot_x2 ex ey ez disp.
  reflexivity.
Qed.

(* - contact penalty theorems section                                       - *)

(* Headline: penalty contact pressure satisfies non-negativity, Signorini
 * complementarity (`g_n >= 0 -> p_n = 0`, `g_n < 0 -> p_n > 0`), and
 * antitone monotonicity in the gap (`g1 <= g2 -> p(g2) <= p(g1)`). *)
Theorem contact_penalty_signorini_nonneg_compl :
  ∀ k_n g_n : R,
    0 < k_n →
    0 <= contact_penalty k_n g_n ∧
    (0 <= g_n → contact_penalty k_n g_n = 0) ∧
    (g_n < 0 → 0 < contact_penalty k_n g_n) ∧
    (∀ g1 g2 : R, g1 <= g2 → contact_penalty k_n g2 <= contact_penalty k_n g1).
Proof.
  intros k_n g_n Hk.
  unfold contact_penalty.
  repeat split.
  - apply Rmax_l.
  - intro Hg.
    apply Rmax_left.
    nra.
  - intro Hg.
    eapply Rlt_le_trans; [| apply Rmax_r].
    nra.
  - intros g1 g2 Hg.
    apply Rmax_lub.
    + apply Rmax_l.
    + eapply Rle_trans; [| apply Rmax_r].
      nra.
Qed.

(* - sparse adjoint theorems section                                        - *)

(* Headline: exact sparse CSR adjoint duality `<A x, y> = <x, A^T y>`. *)
Theorem sparse_adjoint_dot_duality :
  ∀ (ts : list csr_triplet) (x y : nat → R),
    spmv_dot ts x y = spmv_t_dot ts x y.
Proof.
  induction ts as [| t rest IH]; intros x y; simpl.
  - reflexivity.
  - rewrite IH.
    ring.
Qed.

(* Headline: exact first-order directional derivative (VJP) identity for
 * `J(A, x) = <y, A x>` under arbitrary triplet perturbations `dvs`. *)
Theorem sparse_vjp_directional_deriv :
  ∀ (ts : list csr_triplet) (dvs : list R) (x y : nat → R),
    spmv_dot (spmv_perturb ts dvs) x y - spmv_dot ts x y =
    spmv_vjp_sum ts dvs x y.
Proof.
  induction ts as [| t trest IH]; intros dvs x y; destruct dvs as [| dv drest]; simpl.
  - ring.
  - ring.
  - ring.
  - pose proof (IH drest x y) as Hrest.
    lra.
Qed.
