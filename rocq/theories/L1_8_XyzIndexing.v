(* SPDX-License-Identifier: MIT *)
(* AtomeCore -- Rocq Layer 1 Proofs: L1_8_XyzIndexing
 *
 * Models the structured 3D Cartesian XYZ grid indexing and exact face counts
 * in `crates/atome-kernel/src/xyz.rs` (C48):
 *   - Linearization `i + nx * (j + ny * k)` onto `[0, nx * ny * nz)`
 *   - Exact left/right inverse coordinate decoding (`xyz_coords`)
 *   - Injectivity over valid `(i, j, k)` triples
 *   - Exact total face count `3 * nx * ny * nz + ny * nz + nx * nz + nx * ny`
 *)

From Stdlib Require Import Utf8 Arith Lia.

(* - definitions section                                                    - *)

(* Total cell count `nx * ny * nz`. *)
Definition xyz_count (nx ny nz : nat) : nat :=
  nx * ny * nz.

(* Row-major 3D-to-1D linearization matching `xyz_index`. *)
Definition xyz_index (i j k nx ny : nat) : nat :=
  i + nx * (j + ny * k).

(* Inverse 1D-to-3D coordinate decoding matching `xyz_coords`. *)
Definition xyz_coords (idx nx ny : nat) : nat * nat * nat :=
  let i := idx mod nx in
  let rem := idx / nx in
  let j := rem mod ny in
  let k := rem / ny in
  (i, j, k).

(* Interior faces between adjacent cells along x, y, and z. *)
Definition xyz_interior_faces (nx ny nz : nat) : nat :=
  (nx - 1) * ny * nz + nx * (ny - 1) * nz + nx * ny * (nz - 1).

(* Exterior boundary faces across the 6 box sides. *)
Definition xyz_boundary_faces (nx ny nz : nat) : nat :=
  2 * (ny * nz + nx * nz + nx * ny).

(* Total face count (interior + boundary). *)
Definition xyz_total_faces (nx ny nz : nat) : nat :=
  xyz_interior_faces nx ny nz + xyz_boundary_faces nx ny nz.

(* - theorems section                                                       - *)

(* Every in-bounds coordinate triple maps strictly below `xyz_count nx ny nz`. *)
Theorem xyz_index_lt_count :
  ∀ i j k nx ny nz,
    i < nx → j < ny → k < nz →
    xyz_index i j k nx ny < xyz_count nx ny nz.
Proof.
  intros i j k nx ny nz Hi Hj Hk.
  unfold xyz_index, xyz_count.
  assert (Hjk : j + ny * k < ny * nz) by nia.
  nia.
Qed.

(* Decoding an encoded in-bounds coordinate triple recovers `(i, j, k)`. *)
Theorem xyz_coords_index_roundtrip :
  ∀ i j k nx ny,
    i < nx → j < ny →
    xyz_coords (xyz_index i j k nx ny) nx ny = (i, j, k).
Proof.
  intros i j k nx ny Hi Hj.
  assert (Hnx : nx <> 0) by lia.
  assert (Hny : ny <> 0) by lia.
  unfold xyz_coords, xyz_index.
  assert (Hmod1 : (i + nx * (j + ny * k)) mod nx = i).
  { rewrite (Nat.mul_comm nx (j + ny * k)), Nat.Div0.mod_add.
    apply Nat.mod_small; exact Hi. }
  assert (Hdiv1 : (i + nx * (j + ny * k)) / nx = j + ny * k).
  { rewrite (Nat.mul_comm nx (j + ny * k)), Nat.div_add by exact Hnx.
    rewrite Nat.div_small by exact Hi. lia. }
  rewrite Hmod1, Hdiv1.
  assert (Hmod2 : (j + ny * k) mod ny = j).
  { rewrite (Nat.mul_comm ny k), Nat.Div0.mod_add.
    apply Nat.mod_small; exact Hj. }
  assert (Hdiv2 : (j + ny * k) / ny = k).
  { rewrite (Nat.mul_comm ny k), Nat.div_add by exact Hny.
    rewrite Nat.div_small by exact Hj. lia. }
  rewrite Hmod2, Hdiv2.
  reflexivity.
Qed.

(* Decoding any in-bounds linear index yields in-bounds coords that re-encode. *)
Theorem xyz_index_coords_roundtrip :
  ∀ idx nx ny nz i j k,
    0 < nx → 0 < ny → 0 < nz →
    idx < xyz_count nx ny nz →
    xyz_coords idx nx ny = (i, j, k) →
    i < nx ∧ j < ny ∧ k < nz ∧ xyz_index i j k nx ny = idx.
Proof.
  intros idx nx ny nz i j k Hnx Hny Hnz Hidx Hcoords.
  unfold xyz_coords in Hcoords.
  inversion Hcoords; subst; clear Hcoords.
  unfold xyz_index.
  unfold xyz_count in Hidx.
  assert (Hnx0 : nx <> 0) by lia.
  assert (Hny0 : ny <> 0) by lia.
  pose proof (Nat.div_mod idx nx Hnx0) as Hdm1.
  pose proof (Nat.div_mod (idx / nx) ny Hny0) as Hdm2.
  assert (Hi : idx mod nx < nx) by (apply Nat.mod_upper_bound; exact Hnx0).
  assert (Hj : (idx / nx) mod ny < ny)
    by (apply Nat.mod_upper_bound; exact Hny0).
  assert (Hrem_lt : idx / nx < ny * nz).
  { apply Nat.Div0.div_lt_upper_bound. lia. }
  assert (Hk : (idx / nx) / ny < nz).
  { apply Nat.Div0.div_lt_upper_bound. lia. }
  repeat split; try assumption.
  lia.
Qed.

(* Linearization is injective on in-bounds coordinate triples. *)
Theorem xyz_index_injective :
  ∀ i1 j1 k1 i2 j2 k2 nx ny,
    i1 < nx → j1 < ny → i2 < nx → j2 < ny →
    xyz_index i1 j1 k1 nx ny = xyz_index i2 j2 k2 nx ny →
    i1 = i2 ∧ j1 = j2 ∧ k1 = k2.
Proof.
  intros i1 j1 k1 i2 j2 k2 nx ny Hi1 Hj1 Hi2 Hj2 Heq.
  assert (Hc : xyz_coords (xyz_index i1 j1 k1 nx ny) nx ny =
               xyz_coords (xyz_index i2 j2 k2 nx ny) nx ny)
    by (rewrite Heq; reflexivity).
  rewrite !xyz_coords_index_roundtrip in Hc by assumption.
  inversion Hc. auto.
Qed.

(* Total faces on any non-empty 3D grid equal `3*nx*ny*nz + ny*nz + nx*nz + nx*ny`. *)
Theorem xyz_face_count_exact :
  ∀ nx ny nz,
    1 <= nx → 1 <= ny → 1 <= nz →
    xyz_total_faces nx ny nz =
      3 * nx * ny * nz + ny * nz + nx * nz + nx * ny.
Proof.
  intros nx ny nz Hnx Hny Hnz.
  unfold xyz_total_faces, xyz_interior_faces, xyz_boundary_faces.
  nia.
Qed.
