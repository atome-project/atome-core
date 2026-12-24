(* SPDX-License-Identifier: MIT *)
(* AtomeCore -- Rocq Layer 1 Proofs: L1_7_PrefixPerm
 *
 * Models the two foundational discrete indexing primitives in `atome-kernel`:
 *   - Exclusive prefix sums (`crates/atome-kernel/src/prefix.rs`, C16):
 *     length, adjacent recurrence, monotonicity, and total-sum conservation.
 *   - Mutually inverse permutation pairs (`crates/atome-kernel/src/perm.rs`, C15):
 *     symmetry, injectivity, exact in-range multiplicity 1, and out-of-range
 *     multiplicity 0 via `count_occ`.
 *)

From Stdlib Require Import Utf8 Arith Lia List.

Import ListNotations.

(* - definitions section                                                    - *)

(* Total sum of a list of natural-number segment counts. *)
Fixpoint list_sum (xs : list nat) : nat :=
  match xs with
  | [] => 0
  | x :: rest => x + list_sum rest
  end.

(* Accumulator helper building `[acc, acc+x0, acc+x0+x1, ..., acc+sum(xs)]`. *)
Fixpoint excl_prefix_aux (acc : nat) (xs : list nat) : list nat :=
  match xs with
  | [] => [acc]
  | x :: rest => acc :: excl_prefix_aux (acc + x) rest
  end.

(* Exclusive prefix sum starting at offset 0 (mirrors `exclusive_prefix_sum`). *)
Definition excl_prefix_sum (xs : list nat) : list nat :=
  excl_prefix_aux 0 xs.

(* Mutual-inverse bijection predicate over `0 .. length perm - 1` (mirrors
 * `is_perm_pair` in `crates/atome-kernel/src/perm.rs`). *)
Definition is_perm_pair (perm inv : list nat) : Prop :=
  length perm = length inv ∧
  (∀ i, i < length perm →
    nth i perm 0 < length inv ∧ nth (nth i perm 0) inv 0 = i) ∧
  (∀ j, j < length inv →
    nth j inv 0 < length perm ∧ nth (nth j inv 0) perm 0 = j).

(* - prefix sum lemmas section                                              - *)

(* General length invariant of the accumulator helper for any starting offset. *)
Lemma excl_prefix_aux_length :
  ∀ acc xs, length (excl_prefix_aux acc xs) = S (length xs).
Proof.
  intros acc xs. generalize dependent acc.
  induction xs as [| x rest IH]; intro acc; simpl; [reflexivity | rewrite IH; reflexivity].
Qed.

(* Adjacent step recurrence `ptr[i + 1] = ptr[i] + xs[i]` for any starting offset. *)
Lemma excl_prefix_aux_step :
  ∀ acc xs i,
    i < length xs →
    nth (S i) (excl_prefix_aux acc xs) 0 =
    nth i (excl_prefix_aux acc xs) 0 + nth i xs 0.
Proof.
  intros acc xs. generalize dependent acc.
  induction xs as [| x rest IH]; intros acc i Hi; simpl in *.
  - lia.
  - destruct i as [| i'].
    + destruct rest as [| y rest']; simpl; reflexivity.
    + apply IH. lia.
Qed.

(* Non-decreasing prefix offsets across any pair `i <= j <= length xs`. *)
Lemma excl_prefix_aux_monotone :
  ∀ acc xs i j,
    i <= j →
    j <= length xs →
    nth i (excl_prefix_aux acc xs) 0 <= nth j (excl_prefix_aux acc xs) 0.
Proof.
  intros acc xs i j Hij Hj.
  induction Hij as [| j' Hij' IH].
  - apply Nat.le_refl.
  - assert (Hj'_lt : j' < length xs) by lia.
    rewrite (excl_prefix_aux_step acc xs j' Hj'_lt).
    assert (Hprev := IH (Nat.lt_le_incl _ _ Hj'_lt)).
    lia.
Qed.

(* Final sentinel equals the initial offset plus the sum of all counts. *)
Lemma excl_prefix_aux_last :
  ∀ acc xs,
    nth (length xs) (excl_prefix_aux acc xs) 0 = acc + list_sum xs.
Proof.
  intros acc xs. generalize dependent acc.
  induction xs as [| x rest IH]; intro acc; simpl.
  - lia.
  - rewrite IH. lia.
Qed.

(* - prefix sum theorems section                                            - *)

(* Headline: exclusive prefix array has exactly `n + 1` entries. *)
Theorem exclusive_prefix_sum_length :
  ∀ xs, length (excl_prefix_sum xs) = S (length xs).
Proof.
  intro xs. unfold excl_prefix_sum. apply excl_prefix_aux_length.
Qed.

(* Headline: every segment span satisfies `ptr[i + 1] = ptr[i] + xs[i]`. *)
Theorem exclusive_prefix_sum_step :
  ∀ xs i,
    i < length xs →
    nth (S i) (excl_prefix_sum xs) 0 =
    nth i (excl_prefix_sum xs) 0 + nth i xs 0.
Proof.
  intros xs i Hi. unfold excl_prefix_sum. apply excl_prefix_aux_step. exact Hi.
Qed.

(* Headline: prefix offsets are monotonically non-decreasing. *)
Theorem exclusive_prefix_sum_monotone :
  ∀ xs i j,
    i <= j →
    j <= length xs →
    nth i (excl_prefix_sum xs) 0 <= nth j (excl_prefix_sum xs) 0.
Proof.
  intros xs i j Hij Hj. unfold excl_prefix_sum.
  apply excl_prefix_aux_monotone; assumption.
Qed.

(* Headline: final sentinel `ptr[n]` conserves the total count `list_sum xs`. *)
Theorem exclusive_prefix_sum_last :
  ∀ xs,
    nth (length xs) (excl_prefix_sum xs) 0 = list_sum xs.
Proof.
  intro xs. unfold excl_prefix_sum. rewrite excl_prefix_aux_last. reflexivity.
Qed.

(* - permutation theorems section                                           - *)

(* Headline: validity of a permutation pair is symmetric in `(perm, inv)`. *)
Theorem perm_pair_symmetric :
  ∀ perm inv,
    is_perm_pair perm inv → is_perm_pair inv perm.
Proof.
  intros perm inv [Hlen [Hfwd Hbwd]].
  unfold is_perm_pair.
  split; [symmetry; exact Hlen | split; [exact Hbwd | exact Hfwd]].
Qed.

(* Headline: forward map is injective (no two indices share a destination). *)
Theorem perm_pair_injective :
  ∀ perm inv i j,
    is_perm_pair perm inv →
    i < length perm →
    j < length perm →
    nth i perm 0 = nth j perm 0 →
    i = j.
Proof.
  intros perm inv i j [_ [Hfwd _]] Hi Hj Heq.
  destruct (Hfwd i Hi) as [_ Hinv_i].
  destruct (Hfwd j Hj) as [_ Hinv_j].
  rewrite <- Hinv_i, Heq, Hinv_j. reflexivity.
Qed.

(* - permutation lemmas section                                             - *)

(* Splits `firstn (S i) xs` into `firstn i xs` followed by element `i`. *)
Lemma firstn_S_nth_eq :
  ∀ (xs : list nat) (i : nat),
    i < length xs →
    firstn (S i) xs = firstn i xs ++ [nth i xs 0].
Proof.
  induction xs as [| x rest IH]; intros i Hi; simpl in *.
  - lia.
  - destruct i as [| i'].
    + reflexivity.
    + simpl. f_equal. apply IH. lia.
Qed.

(* Incremental step update for `count_occ` across list prefixes. *)
Lemma count_occ_firstn_step :
  ∀ (xs : list nat) (k i : nat),
    i < length xs →
    count_occ Nat.eq_dec (firstn (S i) xs) k =
    count_occ Nat.eq_dec (firstn i xs) k +
    (if Nat.eq_dec (nth i xs 0) k then 1 else 0).
Proof.
  intros xs k i Hi.
  rewrite (firstn_S_nth_eq xs i Hi).
  rewrite count_occ_app. simpl.
  destruct (Nat.eq_dec (nth i xs 0) k); lia.
Qed.

(* Prefix multiplicity invariant: `k` occurs 0 times before `inv[k]` and once
 * at or after `inv[k]`. *)
Lemma perm_pair_count_prefix :
  ∀ perm inv k hi,
    is_perm_pair perm inv →
    k < length perm →
    hi <= length perm →
    count_occ Nat.eq_dec (firstn hi perm) k =
    (if Nat.ltb (nth k inv 0) hi then 1 else 0).
Proof.
  intros perm inv k hi Hpp Hk Hhi.
  destruct Hpp as [Hlen [Hfwd Hbwd]].
  assert (Hk_inv : k < length inv) by lia.
  destruct (Hbwd k Hk_inv) as [Hpre_lt Hpre_eq].
  induction hi as [| hi' IH].
  - simpl. reflexivity.
  - assert (Hhi'_lt : hi' < length perm) by lia.
    rewrite (count_occ_firstn_step perm k hi' Hhi'_lt).
    rewrite (IH (Nat.lt_le_incl _ _ Hhi'_lt)).
    destruct (Nat.eq_dec (nth hi' perm 0) k) as [Heq | Hneq].
    + assert (Hidx : hi' = nth k inv 0).
      { eapply perm_pair_injective.
        - unfold is_perm_pair.
          split; [exact Hlen | split; [exact Hfwd | exact Hbwd]].
        - exact Hhi'_lt.
        - exact Hpre_lt.
        - rewrite Heq, Hpre_eq. reflexivity. }
      subst hi'.
      assert (Hltb_irr : Nat.ltb (nth k inv 0) (nth k inv 0) = false)
        by apply Nat.ltb_irrefl.
      rewrite Hltb_irr.
      assert (Hltb_S : Nat.ltb (nth k inv 0) (S (nth k inv 0)) = true)
        by (apply Nat.ltb_lt; lia).
      rewrite Hltb_S. lia.
    + destruct (Nat.lt_ge_cases (nth k inv 0) hi') as [Hlt | Hge].
      * assert (H1 : Nat.ltb (nth k inv 0) hi' = true) by (apply Nat.ltb_lt; exact Hlt).
        assert (H2 : Nat.ltb (nth k inv 0) (S hi') = true) by (apply Nat.ltb_lt; lia).
        rewrite H1, H2. lia.
      * assert (Hneq_idx : nth k inv 0 <> hi').
        { intro He. subst hi'. contradiction. }
        assert (H1 : Nat.ltb (nth k inv 0) hi' = false) by (apply Nat.ltb_ge; lia).
        assert (H2 : Nat.ltb (nth k inv 0) (S hi') = false) by (apply Nat.ltb_ge; lia).
        rewrite H1, H2. lia.
Qed.

(* Prefix helper showing out-of-range indices never appear in `firstn hi perm`. *)
Lemma perm_pair_out_of_range_prefix :
  ∀ perm inv k hi,
    is_perm_pair perm inv →
    length perm <= k →
    hi <= length perm →
    count_occ Nat.eq_dec (firstn hi perm) k = 0.
Proof.
  intros perm inv k hi [Hlen [Hfwd _]] Hk Hhi.
  induction hi as [| hi' IH].
  - simpl. reflexivity.
  - assert (Hhi'_lt : hi' < length perm) by lia.
    rewrite (count_occ_firstn_step perm k hi' Hhi'_lt).
    rewrite (IH (Nat.lt_le_incl _ _ Hhi'_lt)).
    destruct (Hfwd hi' Hhi'_lt) as [Hval_lt _].
    destruct (Nat.eq_dec (nth hi' perm 0) k); lia.
Qed.

(* - permutation count theorems section                                     - *)

(* Headline: every in-range index `k < n` occurs exactly once in `perm`. *)
Theorem perm_pair_bijection_count :
  ∀ perm inv k,
    is_perm_pair perm inv →
    k < length perm →
    count_occ Nat.eq_dec perm k = 1.
Proof.
  intros perm inv k Hpp Hk.
  replace perm with (firstn (length perm) perm) by apply firstn_all.
  rewrite (perm_pair_count_prefix perm inv k (length perm) Hpp Hk (Nat.le_refl _)).
  destruct Hpp as [Hlen [_ Hbwd]].
  assert (Hk_inv : k < length inv) by lia.
  destruct (Hbwd k Hk_inv) as [Hpre_lt _].
  assert (Hltb : Nat.ltb (nth k inv 0) (length perm) = true)
    by (apply Nat.ltb_lt; exact Hpre_lt).
  rewrite Hltb. reflexivity.
Qed.

(* Headline: every out-of-range index `k >= n` occurs zero times in `perm`. *)
Theorem perm_pair_out_of_range_count :
  ∀ perm inv k,
    is_perm_pair perm inv →
    length perm <= k →
    count_occ Nat.eq_dec perm k = 0.
Proof.
  intros perm inv k Hpp Hk.
  replace perm with (firstn (length perm) perm) by apply firstn_all.
  apply (perm_pair_out_of_range_prefix perm inv k (length perm) Hpp Hk (Nat.le_refl _)).
Qed.
