// SPDX-License-Identifier: MIT

//! Zero-dependency deterministic `SplitMix64` property tests for `atome-kernel`.
//!
//! Exercises CSR/BSR validation, permutation bijections and involution, diagonally
//! dominant TDMA residuals, exclusive prefix-sum invariants, and Wilks order-statistic
//! selection across `2,000+` deterministic randomized trials per property.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    reason = "integration property tests assert invariants with explicit context"
)]

use atome_kernel::bsr::{
    find_bsr_entry, validate_bsr_has_all_diagonals, validate_bsr_pattern,
};
use atome_kernel::csr::{csr_row_range, validate_csr};
use atome_kernel::face_graph::{
    validate_cells_have_faces, validate_polyhedral_face_graph,
    validate_unique_interior_faces,
};
use atome_kernel::graph::BOUNDARY_NEIGHBOR;
use atome_kernel::perm::{invert_permutation, validate_perm_pair};
use atome_kernel::prefix::{exclusive_prefix_sum_opt, validate_exclusive_prefix};
use atome_kernel::tdma::{solve_tdma_f64, validate_tdma_dims};
use atome_kernel::wilks::{
    wilks_lower_index, wilks_order_95_95, wilks_two_sided_95_95,
    wilks_two_sided_order_95_95, wilks_upper_index,
};
use atome_kernel::xyz::{xyz_cell_count, xyz_coords, xyz_face_count, xyz_index};

// - helpers section                                                                  - //

/// Deterministic `SplitMix64` PRNG (zero external dependencies).
struct Rng(u64);

impl Rng {
    const fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_usize(&mut self, upper: usize) -> usize {
        assert!(upper > 0);
        let u = u64::try_from(upper).expect("upper fits u64");
        usize::try_from(self.next_u64() % u).expect("mod fits usize")
    }

    #[allow(
        clippy::cast_precision_loss,
        clippy::as_conversions,
        reason = "53-bit shift produces uniform f64 in [0, 1)"
    )]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1_u64 << 53) as f64)
    }

    fn next_range_f64(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[test]
fn prop_csr_and_bsr_validation_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0001);
    for trial in 0..2_000_usize {
        let n_rows = 1 + rng.next_usize(12);
        let n_cols = n_rows + rng.next_usize(4);
        let mut indptr = Vec::with_capacity(n_rows + 1);
        let mut indices = Vec::new();
        indptr.push(0_u32);
        for r in 0..n_rows {
            // Guarantee sorted unique column indices including diagonal `r`.
            let mut cols = vec![u32::try_from(r).expect("r fits u32")];
            let extra = rng.next_usize(n_cols.min(5));
            for _ in 0..extra {
                cols.push(u32::try_from(rng.next_usize(n_cols)).expect("c fits u32"));
            }
            cols.sort_unstable();
            cols.dedup();
            indices.extend_from_slice(&cols);
            indptr.push(u32::try_from(indices.len()).expect("len fits u32"));
        }

        assert!(
            validate_csr(n_rows, n_cols, &indptr, &indices),
            "trial {trial}: valid CSR rejected"
        );
        let (s0, e0) = csr_row_range(&indptr, 0);
        assert!(s0 <= e0 && e0 <= indices.len());

        // Square BSR checks on the diagonal-bearing matrix (`n_cols == n_rows`).
        let mut bsr_indices = Vec::new();
        let mut bsr_indptr = Vec::with_capacity(n_rows + 1);
        bsr_indptr.push(0_u32);
        for r in 0..n_rows {
            let mut cols = vec![u32::try_from(r).expect("r fits u32")];
            for _ in 0..rng.next_usize(4) {
                cols.push(u32::try_from(rng.next_usize(n_rows)).expect("c fits u32"));
            }
            cols.sort_unstable();
            cols.dedup();
            bsr_indices.extend_from_slice(&cols);
            bsr_indptr.push(u32::try_from(bsr_indices.len()).expect("len fits u32"));
        }
        assert!(
            validate_bsr_pattern(n_rows, &bsr_indptr, &bsr_indices),
            "trial {trial}: valid BSR pattern rejected"
        );
        assert!(
            validate_bsr_has_all_diagonals(n_rows, &bsr_indptr, &bsr_indices),
            "trial {trial}: BSR diagonal check failed"
        );
        for r in 0..n_rows {
            let r_u32 = u32::try_from(r).expect("r fits u32");
            assert!(
                find_bsr_entry(&bsr_indptr, &bsr_indices, r, r_u32).is_some(),
                "trial {trial}: missing diagonal entry ({r}, {r})"
            );
        }

        // Single-mutation corruptions must be rejected by `validate_csr`.
        let mut bad_col = indices.clone();
        if let Some(first) = bad_col.first_mut() {
            *first = u32::try_from(n_cols).expect("n_cols fits u32");
            assert!(
                !validate_csr(n_rows, n_cols, &indptr, &bad_col),
                "trial {trial}: out-of-range column accepted"
            );
        }
        let mut bad_ptr = indptr.clone();
        if let Some(last) = bad_ptr.last_mut() {
            *last = last.saturating_add(1);
            assert!(
                !validate_csr(n_rows, n_cols, &bad_ptr, &indices),
                "trial {trial}: wrong final indptr accepted"
            );
        }
        if n_rows >= 2 && indptr[1] > indptr[0] {
            let mut non_mono = indptr.clone();
            non_mono[1] = 0;
            non_mono[0] = 1;
            assert!(
                !validate_csr(n_rows, n_cols, &non_mono, &indices),
                "trial {trial}: non-monotone indptr accepted"
            );
        }
    }
}

#[test]
fn prop_permutation_involution_and_bijection_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0002);
    for trial in 0..2_000_usize {
        let n = 1 + rng.next_usize(64);
        let mut perm: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            let j = rng.next_usize(i + 1);
            perm.swap(i, j);
        }
        let inv = invert_permutation(&perm).expect("valid permutation");
        assert!(
            validate_perm_pair(&perm, &inv),
            "trial {trial}: validate_perm_pair failed"
        );
        let inv2 = invert_permutation(&inv).expect("valid inverse");
        assert_eq!(inv2, perm, "trial {trial}: invert(invert(p)) != p");
        for i in 0..n {
            assert_eq!(perm[inv[i]], i, "trial {trial}: right inverse failed");
            assert_eq!(inv[perm[i]], i, "trial {trial}: left inverse failed");
        }
    }
}

#[test]
fn prop_tdma_diagonally_dominant_residual_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0003);
    for trial in 0..2_000_usize {
        let n = 2 + rng.next_usize(47);
        let mut a = vec![0.0; n];
        let mut b = vec![0.0; n];
        let mut c = vec![0.0; n];
        let mut d = vec![0.0; n];
        for i in 0..n {
            if i > 0 {
                a[i] = -rng.next_range_f64(0.1, 1.0);
            }
            if i + 1 < n {
                c[i] = -rng.next_range_f64(0.1, 1.0);
            }
            b[i] = a[i].abs() + c[i].abs() + rng.next_range_f64(0.5, 3.0);
            d[i] = rng.next_range_f64(-10.0, 10.0);
        }
        assert!(validate_tdma_dims(n, a.len(), b.len(), c.len(), d.len(), n));
        let mut x = vec![0.0; n];
        let mut cp = vec![0.0; n];
        let mut dp = vec![0.0; n];
        solve_tdma_f64(&a, &b, &c, &d, &mut x, &mut cp, &mut dp)
            .expect("diagonally dominant TDMA succeeds");
        let mut max_res = 0.0_f64;
        for i in 0..n {
            let mut ax = b[i] * x[i];
            if i > 0 {
                ax += a[i] * x[i - 1];
            }
            if i + 1 < n {
                ax += c[i] * x[i + 1];
            }
            max_res = max_res.max((ax - d[i]).abs());
        }
        assert!(
            max_res.is_finite() && max_res < 1.0e-10,
            "trial {trial}: n={n} TDMA residual {max_res} >= 1e-10"
        );
    }
}

#[test]
fn prop_exclusive_prefix_sum_invariants_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0004);
    for trial in 0..2_000_usize {
        let n = rng.next_usize(65);
        let counts: Vec<usize> = (0..n).map(|_| rng.next_usize(1_000)).collect();
        let ptr = exclusive_prefix_sum_opt(&counts).expect("small counts never overflow");
        assert_eq!(ptr.len(), n + 1, "trial {trial}: wrong length");
        assert_eq!(ptr[0], 0, "trial {trial}: ptr[0] != 0");
        assert!(
            validate_exclusive_prefix(&counts, &ptr),
            "trial {trial}: validator rejected prefix sum"
        );
        for i in 0..n {
            assert!(ptr[i] <= ptr[i + 1], "trial {trial}: non-monotone");
            assert_eq!(
                ptr[i + 1] - ptr[i],
                counts[i],
                "trial {trial}: step mismatch at {i}"
            );
        }
    }
}

#[test]
fn prop_wilks_order_statistic_selection_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0005);
    let mut prev_one = 0_usize;
    let mut prev_two = 0_usize;
    for n in 1..=2_000_usize {
        let o1 = wilks_order_95_95(n);
        let o2 = wilks_two_sided_order_95_95(n);
        assert!(o1 >= prev_one, "one-sided order decreased at n={n}");
        assert!(o2 >= prev_two, "two-sided order decreased at n={n}");
        prev_one = o1;
        prev_two = o2;
        if o1 >= 1 {
            let ui = wilks_upper_index(n, o1);
            let li = wilks_lower_index(n, o1);
            assert!(ui < n && li < n && li <= ui);
        }
    }
    for trial in 0..200_usize {
        let n = 93 + rng.next_usize(120);
        let mut sorted: Vec<f64> =
            (0..n).map(|_| rng.next_range_f64(-5.0, 5.0)).collect();
        sorted.sort_by(f64::total_cmp);
        let (ord, lo, hi) =
            wilks_two_sided_95_95(&sorted).expect("n >= 93 has two-sided Wilks bounds");
        assert!(ord >= 1, "trial {trial}: expected order >= 1");
        assert!(lo <= hi, "trial {trial}: inverted Wilks bounds");
    }
}

#[test]
fn prop_xyz_index_bijection_and_face_count_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0006);
    for trial in 0..2_000_usize {
        let nx = 1 + rng.next_usize(32);
        let ny = 1 + rng.next_usize(32);
        let nz = 1 + rng.next_usize(16);
        let n = xyz_cell_count(nx, ny, nz).expect("small dims never overflow");
        let i = rng.next_usize(nx);
        let j = rng.next_usize(ny);
        let k = rng.next_usize(nz);
        let idx = xyz_index(i, j, k, nx, ny, nz).expect("in-bounds index");
        assert!(idx < n, "trial {trial}: idx out of bounds");
        assert_eq!(
            xyz_coords(idx, nx, ny, nz),
            Some((i, j, k)),
            "trial {trial}: roundtrip mismatch"
        );
        let f_expect = 3 * nx * ny * nz + ny * nz + nx * nz + nx * ny;
        assert_eq!(
            xyz_face_count(nx, ny, nz),
            Some(f_expect),
            "trial {trial}: face count mismatch"
        );
    }
}

#[test]
fn prop_polyhedral_face_graph_validation_2000_trials() {
    let mut rng = Rng::new(0xA70E_C0DE_0001_0007);
    for trial in 0..2_000_usize {
        let n_cells = 2 + rng.next_usize(12);
        let mut owners = Vec::new();
        let mut neighbors = Vec::new();
        // Connected chain guarantees every cell has >= 1 face and unique pairs.
        for c in 0..(n_cells - 1) {
            let cu = u32::try_from(c).unwrap();
            let nu = u32::try_from(c + 1).unwrap();
            if rng.next_u64() & 1 == 0 {
                owners.push(cu);
                neighbors.push(nu);
            } else {
                owners.push(nu);
                neighbors.push(cu);
            }
        }
        // Add random exterior boundary faces.
        for _ in 0..rng.next_usize(4) {
            owners.push(u32::try_from(rng.next_usize(n_cells)).unwrap());
            neighbors.push(BOUNDARY_NEIGHBOR);
        }
        let areas: Vec<f64> = (0..owners.len())
            .map(|_| rng.next_range_f64(0.1, 10.0))
            .collect();
        let vols: Vec<f64> = (0..n_cells)
            .map(|_| rng.next_range_f64(0.1, 10.0))
            .collect();
        assert!(
            validate_unique_interior_faces(n_cells, &owners, &neighbors),
            "trial {trial}: valid chain rejected by C49 unique check"
        );
        assert!(
            validate_cells_have_faces(n_cells, &owners, &neighbors),
            "trial {trial}: valid chain rejected by C49 incidence check"
        );
        assert!(
            validate_polyhedral_face_graph(n_cells, &owners, &neighbors, &areas, &vols),
            "trial {trial}: valid chain rejected by C49 runtime validator"
        );
        // Inject reversed duplicate of face 0 -> must reject.
        owners.push(neighbors[0]);
        neighbors.push(owners[0]);
        let mut areas_dup = areas;
        areas_dup.push(1.0);
        assert!(
            !validate_unique_interior_faces(n_cells, &owners, &neighbors),
            "trial {trial}: reversed duplicate face slipped through"
        );
        assert!(
            !validate_polyhedral_face_graph(
                n_cells, &owners, &neighbors, &areas_dup, &vols
            ),
            "trial {trial}: reversed duplicate slipped through runtime validator"
        );
    }
}
