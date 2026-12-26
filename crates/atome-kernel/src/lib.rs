// SPDX-License-Identifier: MIT

//! Formally verified pure discrete indexing, graph, mesh, numerical, UQ, GPU-layout, and
//! tensor-compression invariant kernels for `atome-core`.
//!
//! Serves as the single physics-agnostic source of truth shared between Creusot deductive
//! proofs (`#[cfg(creusot)]`), Kani bounded model checking (`#[cfg(kani)]`), and checked
//! `f64`/`usize`/`i32` runtime helpers across downstream solver repositories.
//!
//! Nuclear-specific physics kernels (`closures`, `channel`, `marshak`, `nodal`, `wielandt`,
//! `bateman`, `cram_ctrl`, `cram_lu`, `pcqm_ctrl`, `subchannel`, `zai`, etc.) reside in the
//! sibling `atome-nuclear-kernel` crate inside `atome-nuclear`.
//!
//! # Examples
//!
//! ```
//! use atome_kernel::prefix::exclusive_prefix_sum_opt;
//!
//! assert_eq!(exclusive_prefix_sum_opt(&[2, 3, 1]), Some(vec![0, 2, 5, 6]));
//! ```
//!
//! Validate a CSR matrix pattern and inspect row slices:
//!
//! ```
//! use atome_kernel::csr::{csr_row_range, validate_csr};
//!
//! let indptr = [0_u32, 2, 3, 5];
//! let indices = [0_u32, 2, 1, 0, 2];
//! assert!(validate_csr(3, 3, &indptr, &indices));
//! assert_eq!(csr_row_range(&indptr, 1), (2, 3));
//! ```
//!
//! Invert a permutation and verify round-trip bijection:
//!
//! ```
//! use atome_kernel::perm::{invert_permutation, validate_perm_pair};
//!
//! let perm = [2_usize, 0, 1];
//! let inv = invert_permutation(&perm)?;
//! assert!(validate_perm_pair(&perm, &inv));
//! assert_eq!(inv, vec![1, 2, 0]);
//! # Ok::<(), atome_kernel::SolverErr>(())
//! ```
//!
//! Solve a strictly diagonally dominant tridiagonal system via TDMA:
//!
//! ```
//! use atome_kernel::tdma::solve_tdma_f64;
//!
//! let (a, b, c, d) = ([0.0, -1.0, -1.0], [2.0, 2.0, 2.0], [-1.0, -1.0, 0.0], [1.0, 0.0, 1.0]);
//! let (mut x, mut cp, mut dp) = ([0.0; 3], [0.0; 3], [0.0; 3]);
//! solve_tdma_f64(&a, &b, &c, &d, &mut x, &mut cp, &mut dp)?;
//! assert!((x[0] - 1.0).abs() < 1.0e-12 && (x[1] - 1.0).abs() < 1.0e-12);
//! # Ok::<(), atome_kernel::SolverErr>(())
//! ```

#![cfg_attr(
    creusot,
    allow(
        trivial_numeric_casts,
        reason = "Creusot pearlite proc-macros emit identity integer casts inside specification blocks"
    )
)]

pub mod aggregate;
pub mod anderson;
pub mod atg_codec;
pub mod atg_dyadic;
pub mod atg_layout;
pub mod atg_pav;
pub mod atg_screen;
pub mod batch_layout;
pub mod brent;
pub mod bsr;
#[cfg(not(creusot))]
pub mod cast;
pub mod continuum;
pub mod csr;
pub mod cutout;
pub mod error;
pub mod etree;
pub mod face_graph;
pub mod graph;
pub mod hdf5_schema;
pub mod hexgeom;
pub mod hexsym;
pub mod interp;
pub mod launch;
pub mod perm;
pub mod prefix;
pub mod rat;
pub mod slab;
pub mod sparse_adjoint;
pub mod split;
pub mod tdma;
pub mod transpose;
pub mod units;
pub mod uq_sampler;
pub mod wilks;
pub mod xyz;

#[cfg(not(creusot))]
pub use brent::{BrentConfig, BrentError, BrentSearch, BrentSolution};
pub use error::{KernelError, KernelResult, SolverErr};

#[cfg_attr(
    not(creusot),
    allow(
        unused_imports,
        reason = "Creusot Real type used only under cfg(creusot)"
    )
)]
use creusot_std::logic::real::Real;
use creusot_std::prelude::*;

// - functions section                                                                - //

/// Smoke-test executable contract verifying Creusot + SMT pipeline.
#[requires(a@ + b@ <= u32::MAX@)]
#[ensures(result@ == a@ + b@)]
#[must_use]
pub fn smoke_checked_add(a: u32, b: u32) -> u32 {
    a + b
}

/// Smoke-test ghost `Real` lemma verifying Why3/SMT real arithmetic.
#[logic]
#[requires(x > Real::zero())]
#[requires(y > Real::zero())]
#[ensures(x + y > Real::zero())]
pub fn smoke_positive_real_sum(x: Real, y: Real) {}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::anderson::{
        anderson_col_offset, anderson_depth, anderson_ring_col, anderson_ring_push,
    };
    use super::bsr::{
        find_bsr_entry, validate_bsr_pattern, validate_bsr_symmetric_with_diag,
    };
    use super::csr::{csr_row_range, validate_csr};
    use super::graph::{BOUNDARY_NEIGHBOR, validate_cell_face_refs, validate_mesh_graph};
    use super::interp::{find_bracket_u64, is_strictly_ascending_u64};
    use super::smoke_checked_add;
    use super::tdma::{solve_tdma_f64, tdma_backsub_index, validate_tdma_dims};
    use super::transpose::{
        csr_transpose_u32_map, reverse_group_index, transpose_block2x2_f64,
        validate_csr_transpose,
    };
    use super::units::{
        CmInv, JPerKg, JPerKgK, JPerMolK, Kelvin, KgPerS, Pascal, SolverErr,
    };

    #[test]
    fn smoke_checked_add_works() {
        assert_eq!(smoke_checked_add(2, 3), 5);
    }

    #[test]
    fn bracket_search_works_and_clamps() {
        let axis = [10_u64, 20, 35, 50];
        assert!(is_strictly_ascending_u64(&axis));
        assert_eq!(find_bracket_u64(&axis, 5), (0, 1));
        assert_eq!(find_bracket_u64(&axis, 10), (0, 1));
        assert_eq!(find_bracket_u64(&axis, 20), (1, 2));
        assert_eq!(find_bracket_u64(&axis, 27), (1, 2));
        assert_eq!(find_bracket_u64(&axis, 35), (2, 3));
        assert_eq!(find_bracket_u64(&axis, 50), (2, 3));
        assert_eq!(find_bracket_u64(&axis, 99), (2, 3));
        assert!(!is_strictly_ascending_u64(&[10, 10, 20]));
    }

    #[test]
    fn csr_validation_and_slices() {
        let indptr = [0_u32, 2, 3, 5];
        let indices = [0_u32, 2, 1, 0, 2];
        assert!(validate_csr(3, 3, &indptr, &indices));
        assert_eq!(csr_row_range(&indptr, 0), (0, 2));
        assert_eq!(csr_row_range(&indptr, 1), (2, 3));
        assert_eq!(csr_row_range(&indptr, 2), (3, 5));

        assert!(!validate_csr(3, 3, &[0, 3, 2, 5], &indices));
        assert!(!validate_csr(3, 2, &indptr, &indices));
    }

    #[test]
    fn graph_and_bsr_validation_works() {
        let owners = [0_u32, 0, 1, 2];
        let neighbors = [1_u32, BOUNDARY_NEIGHBOR, 2, BOUNDARY_NEIGHBOR];
        assert!(validate_mesh_graph(3, &owners, &neighbors));
        // Self-loop rejected
        assert!(!validate_mesh_graph(3, &[0, 1], &[0, BOUNDARY_NEIGHBOR]));
        // Out-of-bounds neighbor rejected
        assert!(!validate_mesh_graph(3, &[0], &[3]));
        // Cell-to-face refs
        let cf_ptr = [0_u32, 2, 4, 5];
        let cf_idx = [0_u32, 1, 0, 2, 3];
        assert!(validate_cell_face_refs(3, 4, &cf_ptr, &cf_idx));
        assert!(!validate_cell_face_refs(3, 4, &cf_ptr, &[0, 1, 0, 2, 4]));

        // Symmetric tridiagonal BSR pattern
        let indptr = [0_u32, 2, 5, 7];
        let indices = [0_u32, 1, 0, 1, 2, 1, 2];
        assert!(validate_bsr_pattern(3, &indptr, &indices));
        assert!(validate_bsr_symmetric_with_diag(3, &indptr, &indices));
        assert_eq!(find_bsr_entry(&indptr, &indices, 1, 0), Some(2));
        assert_eq!(find_bsr_entry(&indptr, &indices, 1, 2), Some(4));
        assert_eq!(find_bsr_entry(&indptr, &indices, 0, 2), None);

        // Missing transpose or missing diagonal rejected
        assert!(!validate_bsr_symmetric_with_diag(
            3,
            &[0, 2, 4, 6],
            &[0, 1, 1, 2, 1, 2]
        ));
        assert!(!validate_bsr_symmetric_with_diag(2, &[0, 1, 2], &[1, 0]));
    }

    #[test]
    fn unit_newtypes_are_copy() {
        let t = Kelvin::new(600.0);
        let t2 = t;
        assert_eq!(t.get().to_bits(), t2.get().to_bits());
        assert_eq!(CmInv::new(1.5).get().to_bits(), 1.5_f64.to_bits());
        assert_eq!(Pascal::new(1e5).get().to_bits(), 1e5_f64.to_bits());
        assert_eq!(JPerKg::new(2.5e5).get().to_bits(), 2.5e5_f64.to_bits());
        assert_eq!(
            KgPerS::new(16_400.0).get().to_bits(),
            16_400.0_f64.to_bits()
        );
        assert_eq!(JPerMolK::new(80.0).get().to_bits(), 80.0_f64.to_bits());
        assert_eq!(JPerKgK::new(300.0).get().to_bits(), 300.0_f64.to_bits());
    }

    #[test]
    fn transpose_c7_reverse_group_and_csr_map_work() {
        for step in 0..8 {
            let g = reverse_group_index(8, step);
            assert_eq!(g, 7 - step);
        }
        let t2 = transpose_block2x2_f64([1.0, 2.0, 3.0, 4.0]);
        assert!((t2[0] - 1.0).abs() < 1e-15 && (t2[1] - 3.0).abs() < 1e-15);
        assert!((t2[2] - 2.0).abs() < 1e-15 && (t2[3] - 4.0).abs() < 1e-15);

        // Rectangular 2x3 sparse matrix:
        // row 0: cols [2, 0] (unsorted input supported) -> A_02 = 5, A_00 = 2
        // row 1: cols [1, 2] -> A_11 = 7, A_12 = 9
        let indptr = [0_u32, 2, 4];
        let indices = [2_u32, 0, 1, 2];
        let vals = [5.0_f64, 2.0, 7.0, 9.0];
        let (t_indptr, t_indices, perm) =
            csr_transpose_u32_map(2, 3, &indptr, &indices).unwrap();
        assert_eq!(t_indptr, vec![0, 1, 2, 4]);
        assert_eq!(t_indices, vec![0, 1, 0, 1]);
        let t_vals: Vec<f64> = perm.iter().map(|&k| vals[k]).collect();
        assert_eq!(t_vals, vec![2.0, 7.0, 5.0, 9.0]);
        assert!(validate_csr_transpose(
            2, 3, &indptr, &indices, &t_indptr, &t_indices, &perm
        ));

        // Corrupt permutation and verify C7 validator rejects it
        let mut bad_perm = perm;
        bad_perm[2] = 1;
        assert!(!validate_csr_transpose(
            2, 3, &indptr, &indices, &t_indptr, &t_indices, &bad_perm
        ));
    }

    #[test]
    fn cast_helpers_work() {
        // Checked casts (`atome_kernel::cast`)
        assert_eq!(super::cast::u32_to_usize(42), 42_usize);
        assert_eq!(super::cast::usize_to_u32(42), Ok(42_u32));
        assert!(super::cast::usize_to_u32(usize::MAX).is_err());
        assert_eq!(super::cast::f64_to_u8_clamped(f64::NAN), 0);
        assert_eq!(super::cast::f64_to_u8_clamped(300.0), 255);
        assert_eq!(super::cast::f64_to_u8_clamped(127.6), 128);
        assert_eq!(super::cast::f64_to_usize_trunc(12.9), Ok(12));
        assert!(super::cast::f64_to_usize_trunc(-0.5).is_err());
        assert!(super::cast::f64_to_i32_round(f64::INFINITY).is_err());
        assert_eq!(super::cast::f64_to_i32_round(-12.6), Ok(-13));
    }

    #[test]
    fn tdma_c11_guards_work() {
        // C11: TDMA P5a system
        assert!(validate_tdma_dims(3, 3, 3, 3, 3, 3));
        assert!(!validate_tdma_dims(1, 1, 1, 1, 1, 1));
        assert_eq!(tdma_backsub_index(0, 4), (2, 3));
        assert_eq!(tdma_backsub_index(2, 4), (0, 1));

        let a = [0.0, -1.0, -2.0];
        let b = [1.0, 3.0, 5.0];
        let c = [-1.0, -2.0, 0.0];
        let d = [1.0, 2.0, 3.0];
        let mut x = [0.0; 3];
        let mut cp = [0.0; 3];
        let mut dp = [0.0; 3];
        solve_tdma_f64(&a, &b, &c, &d, &mut x, &mut cp, &mut dp).unwrap();
        assert!((x[0] - (b[1] * x[1] * 0.0 + d[0] - c[0] * x[1])).abs() < 1e-12);
        assert!((a[0] * 0.0 + b[0] * x[0] + c[0] * x[1] - d[0]).abs() < 1e-12);
        assert!((a[1] * x[0] + b[1] * x[1] + c[1] * x[2] - d[1]).abs() < 1e-12);
        assert!((a[2] * x[1] + b[2] * x[2] - d[2]).abs() < 1e-12);

        // Singular pivot rejected cleanly
        let mut bad_x = [0.0; 2];
        assert!(matches!(
            solve_tdma_f64(
                &[0.0, -1.0],
                &[1.0, 1.0],
                &[-1.0, 0.0],
                &[1.0, 1.0],
                &mut bad_x,
                &mut cp,
                &mut dp,
            ),
            Err(SolverErr::NonConverged(_))
        ));
    }

    #[test]
    fn tdma_nan_rejection_works() {
        let mut bad_x = [0.0; 2];
        let mut cp = [0.0; 2];
        let mut dp = [0.0; 2];
        assert!(
            solve_tdma_f64(
                &[0.0, -1.0],
                &[2.0, 2.0],
                &[-1.0, 0.0],
                &[1.0, f64::NAN],
                &mut bad_x,
                &mut cp,
                &mut dp,
            )
            .is_err()
        );
    }

    #[test]
    fn anderson_c13_ring_buffer_works() {
        // C13: Anderson ring buffer
        assert_eq!(anderson_depth(0, 4), 0);
        assert_eq!(anderson_depth(2, 4), 2);
        assert_eq!(anderson_depth(9, 4), 4);
        assert_eq!(anderson_col_offset(3, 100, 4), Some(300));
        let mut head = 0;
        let mut len = 0;
        let expected_slots = [0, 1, 2, 0, 1, 2];
        for &exp in &expected_slots {
            let (slot, nh, nl) = anderson_ring_push(head, len, 3);
            assert_eq!(slot, exp);
            head = nh;
            len = nl;
        }
        assert_eq!(head, 0);
        assert_eq!(len, 3);
        assert_eq!(anderson_ring_col(2, 3, 3, 0), 2);
        assert_eq!(anderson_ring_col(2, 3, 3, 1), 0);
        assert_eq!(anderson_ring_col(2, 3, 3, 2), 1);
    }
}

#[cfg(kani)]
mod kani_proofs {
    /// Actual 3-node (`n = 3`) strictly diagonally dominant symbolic TDMA proof: guaranteed `Ok`
    /// with finite solution `x[0..3]`.
    #[kani::proof]
    #[kani::unwind(6)]
    #[kani::solver(kissat)]
    fn check_solve_tdma_f64_p5a_3node() {
        let a1: f64 = kani::any();
        let a2: f64 = kani::any();
        let c0: f64 = kani::any();
        let c1: f64 = kani::any();
        let b0: f64 = kani::any();
        let b1: f64 = kani::any();
        let b2: f64 = kani::any();
        let d0: f64 = kani::any();
        let d1: f64 = kani::any();
        let d2: f64 = kani::any();
        kani::assume(a1.is_finite() && (-5.0..=-0.1).contains(&a1));
        kani::assume(a2.is_finite() && (-5.0..=-0.1).contains(&a2));
        kani::assume(c0.is_finite() && (-5.0..=-0.1).contains(&c0));
        kani::assume(c1.is_finite() && (-5.0..=-0.1).contains(&c1));
        // Strict diagonal dominance by >= 0.5 ensures non-vanishing pivots for all 3 nodes.
        kani::assume(b0.is_finite() && b0 >= -c0 + 0.5 && b0 <= 25.0);
        kani::assume(b1.is_finite() && b1 >= -(a1 + c1) + 0.5 && b1 <= 25.0);
        kani::assume(b2.is_finite() && b2 >= -a2 + 0.5 && b2 <= 25.0);
        kani::assume(d0.is_finite() && (-100.0..=100.0).contains(&d0));
        kani::assume(d1.is_finite() && (-100.0..=100.0).contains(&d1));
        kani::assume(d2.is_finite() && (-100.0..=100.0).contains(&d2));

        let a = [0.0, a1, a2];
        let b = [b0, b1, b2];
        let c = [c0, c1, 0.0];
        let d = [d0, d1, d2];
        let mut x = [0.0; 3];
        let mut cp = [0.0; 3];
        let mut dp = [0.0; 3];
        let Ok(()) =
            super::tdma::solve_tdma_f64(&a, &b, &c, &d, &mut x, &mut cp, &mut dp)
        else {
            kani::assert(
                false,
                "3-node strictly diagonally dominant TDMA must return Ok",
            );
            return;
        };
        assert!(x[0].is_finite() && x[1].is_finite() && x[2].is_finite());
    }

    #[kani::proof]
    fn check_cast_f64_to_u8_clamped_and_trunc() {
        let x: f64 = kani::any();
        let byte = super::cast::f64_to_u8_clamped(x);
        assert!(byte <= u8::MAX);
        if x.is_nan() {
            assert!(byte == 0);
        }
        let r_i32 = super::cast::f64_to_i32_round(x);
        if !x.is_finite() {
            assert!(r_i32.is_err());
        } else {
            kani::cover!(r_i32.is_ok(), "finite f64_to_i32_round Ok reachable");
        }
        let r_usize = super::cast::f64_to_usize_trunc(x);
        if !x.is_finite() || x < 0.0 {
            assert!(r_usize.is_err());
        } else {
            kani::cover!(
                r_usize.is_ok(),
                "non-negative f64_to_usize_trunc Ok reachable"
            );
        }
    }

    /// `C37`: 1D PCHIP Hermite cubic segment with Fritsch-Carlson monotone slopes (`0 <= d*h <= 3*dy`)
    /// stays finite and bounded within `[y0, y1]` across all full symbolic `f64` endpoint slopes
    /// `(d0, d1) in [0, 3]^2` at dyadic nodes `t in {0.0, 0.25, 0.5, 0.75, 1.0}` (canonical unit
    /// interval `[y0, y1] = [0.5, 1.5]`, `h = 1.0`; general `y0 <= y1`, `h > 0`, `t in [0, 1]` is
    /// proved over `Real` in Creusot `pchip_hermite_shape_preserving_real`).
    #[kani::proof]
    fn check_c37_pchip_hermite_shape_preserving() {
        let idx: u8 = kani::any();
        let d0: f64 = kani::any();
        let d1: f64 = kani::any();
        kani::assume(idx < 5);
        kani::assume(d0.is_finite() && (0.0..=3.0).contains(&d0));
        kani::assume(d1.is_finite() && (0.0..=3.0).contains(&d1));
        let y0 = 0.5;
        let y1 = 1.5;
        let val = match idx {
            0 => super::interp::pchip_hermite_segment_f64(0.0, 1.0, y0, y1, d0, d1),
            1 => super::interp::pchip_hermite_segment_f64(0.25, 1.0, y0, y1, d0, d1),
            2 => super::interp::pchip_hermite_segment_f64(0.5, 1.0, y0, y1, d0, d1),
            3 => super::interp::pchip_hermite_segment_f64(0.75, 1.0, y0, y1, d0, d1),
            _ => super::interp::pchip_hermite_segment_f64(1.0, 1.0, y0, y1, d0, d1),
        };
        assert!(val.is_finite());
        let eps = 1.0e-12;
        assert!(val >= y0 - eps && val <= y1 + eps);
        kani::cover!(
            val > y0 && val < y1,
            "strictly interior PCHIP value reachable"
        );
    }
}
