// SPDX-License-Identifier: MIT

//! Creusot-verified 3D Cartesian `XYZ` indexing and face counts (`C48`).
//!
//! Defines checked, overflow-free linearizations `i + nx * (j + ny * k)` onto
//! `[0, nx * ny * nz)`, their exact inverse coordinate decoding, and exact face counts
//! `3 * nx * ny * nz + ny * nz + nx * nz + nx * ny` for structured hexahedral grids.
//!
//! Layer 1 counterpart: `rocq/theories/L1_8_XyzIndexing.v`.
//!
//! # Examples
//!
//! ```
//! use atome_kernel::xyz::{xyz_cell_count, xyz_coords, xyz_face_count, xyz_index};
//!
//! assert_eq!(xyz_cell_count(2, 3, 4), Some(24));
//! assert_eq!(xyz_face_count(2, 3, 4), Some(98));
//! let idx = xyz_index(1, 2, 3, 2, 3, 4);
//! assert_eq!(idx, Some(23));
//! assert_eq!(xyz_coords(23, 2, 3, 4), Some((1, 2, 3)));
//! ```

#[cfg_attr(
    not(creusot),
    allow(
        unused_imports,
        reason = "Creusot Int type used only in logic specs under cfg(creusot)"
    )
)]
use creusot_std::prelude::*;

// - logic specs section                                                              - //

/// Mathematical cell count `nx * ny * nz`.
#[logic(open)]
pub fn xyz_cell_count_spec(nx: Int, ny: Int, nz: Int) -> Int {
    pearlite! { nx * ny * nz }
}

/// Mathematical linearization `i + nx * (j + ny * k)`.
#[logic(open)]
pub fn xyz_index_spec(i: Int, j: Int, k: Int, nx: Int, ny: Int) -> Int {
    pearlite! { i + nx * (j + ny * k) }
}

/// Mathematical total face count `3*nx*ny*nz + ny*nz + nx*nz + nx*ny` for an `nx x ny x nz`
/// structured Cartesian grid (interior + 6 exterior boundary planes).
#[logic(open)]
pub fn xyz_face_count_spec(nx: Int, ny: Int, nz: Int) -> Int {
    pearlite! { 3 * nx * ny * nz + ny * nz + nx * nz + nx * ny }
}

// - functions section                                                                - //

/// Checked cell count `nx * ny * nz` for strictly positive dimensions.
///
/// Returns `None` when any dimension is zero or when the product overflows `usize`.
#[ensures(match result {
    Some(n) => nx@ >= 1 && ny@ >= 1 && nz@ >= 1
        && n@ == xyz_cell_count_spec(nx@, ny@, nz@)
        && n@ >= 1,
    None => nx@ == 0 || ny@ == 0 || nz@ == 0
        || xyz_cell_count_spec(nx@, ny@, nz@) > usize::MAX@,
})]
#[inline]
#[must_use]
pub fn xyz_cell_count(nx: usize, ny: usize, nz: usize) -> Option<usize> {
    if nx == 0 || ny == 0 || nz == 0 {
        return None;
    }
    let xy = nx.checked_mul(ny)?;
    xy.checked_mul(nz)
}

/// Checked total face count `3*nx*ny*nz + ny*nz + nx*nz + nx*ny` for a 3D Cartesian grid.
///
/// Returns `None` when any dimension is zero or when any intermediate product/sum overflows.
#[ensures(match result {
    Some(f) => nx@ >= 1 && ny@ >= 1 && nz@ >= 1
        && f@ == xyz_face_count_spec(nx@, ny@, nz@),
    None => true,
})]
#[must_use]
pub fn xyz_face_count(nx: usize, ny: usize, nz: usize) -> Option<usize> {
    if nx == 0 || ny == 0 || nz == 0 {
        return None;
    }
    let yz = ny.checked_mul(nz)?;
    let xz = nx.checked_mul(nz)?;
    let xy = nx.checked_mul(ny)?;
    let xyz = xy.checked_mul(nz)?;
    let c3 = xyz.checked_mul(3)?;
    let s1 = c3.checked_add(yz)?;
    let s2 = s1.checked_add(xz)?;
    s2.checked_add(xy)
}

/// Checked linear cell index `i + nx * (j + ny * k)` in `[0, nx * ny * nz)`.
///
/// Returns `None` when any dimension is zero, any coordinate is out of bounds, or
/// `nx * ny * nz` overflows `usize`.
#[ensures(match result {
    Some(idx) => nx@ >= 1 && ny@ >= 1 && nz@ >= 1
        && i@ < nx@ && j@ < ny@ && k@ < nz@
        && idx@ == xyz_index_spec(i@, j@, k@, nx@, ny@)
        && idx@ < xyz_cell_count_spec(nx@, ny@, nz@),
    None => i@ >= nx@ || j@ >= ny@ || k@ >= nz@
        || nx@ == 0 || ny@ == 0 || nz@ == 0
        || xyz_cell_count_spec(nx@, ny@, nz@) > usize::MAX@,
})]
#[inline]
#[must_use]
pub fn xyz_index(
    i: usize,
    j: usize,
    k: usize,
    nx: usize,
    ny: usize,
    nz: usize,
) -> Option<usize> {
    if i >= nx || j >= ny || k >= nz {
        return None;
    }
    let _total = xyz_cell_count(nx, ny, nz)?;
    let yk = ny * k;
    let jyk = j + yk;
    Some(i + nx * jyk)
}

/// Checked inverse decoding of linear index `idx` back into `(i, j, k)`.
///
/// Returns `None` when any dimension is zero, `nx * ny * nz` overflows `usize`, or
/// `idx >= nx * ny * nz`.
#[ensures(match result {
    Some((i, j, k)) => nx@ >= 1 && ny@ >= 1 && nz@ >= 1
        && i@ < nx@ && j@ < ny@ && k@ < nz@
        && idx@ < xyz_cell_count_spec(nx@, ny@, nz@)
        && xyz_index_spec(i@, j@, k@, nx@, ny@) == idx@,
    None => nx@ == 0 || ny@ == 0 || nz@ == 0
        || xyz_cell_count_spec(nx@, ny@, nz@) > usize::MAX@
        || idx@ >= xyz_cell_count_spec(nx@, ny@, nz@),
})]
#[inline]
#[must_use]
pub fn xyz_coords(
    idx: usize,
    nx: usize,
    ny: usize,
    nz: usize,
) -> Option<(usize, usize, usize)> {
    let total = xyz_cell_count(nx, ny, nz)?;
    if idx >= total {
        return None;
    }
    let i = idx % nx;
    let rem = idx / nx;
    let j = rem % ny;
    let k = rem / ny;
    Some((i, j, k))
}

// - kani harnesses section                                                           - //

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    /// Verifies exact bijection and bounds for symbolic `nx, ny, nz` in `1..=6`.
    #[kani::proof]
    fn check_xyz_index_bijection_kani() {
        let nx: usize = kani::any();
        let ny: usize = kani::any();
        let nz: usize = kani::any();
        kani::assume((1..=6).contains(&nx));
        kani::assume((1..=6).contains(&ny));
        kani::assume((1..=6).contains(&nz));

        let i: usize = kani::any();
        let j: usize = kani::any();
        let k: usize = kani::any();
        kani::assume(i < nx && j < ny && k < nz);

        let total = xyz_cell_count(nx, ny, nz).unwrap();
        let idx = xyz_index(i, j, k, nx, ny, nz).unwrap();
        assert!(idx < total);
        assert_eq!(xyz_coords(idx, nx, ny, nz), Some((i, j, k)));

        let idx2: usize = kani::any();
        kani::assume(idx2 < total);
        let (ci, cj, ck) = xyz_coords(idx2, nx, ny, nz).unwrap();
        assert!(ci < nx && cj < ny && ck < nz);
        assert_eq!(xyz_index(ci, cj, ck, nx, ny, nz), Some(idx2));
    }
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    #[test]
    fn c48_xyz_zero_bounds_and_overflow() {
        assert_eq!(xyz_cell_count(0, 3, 4), None);
        assert_eq!(xyz_cell_count(2, 0, 4), None);
        assert_eq!(xyz_cell_count(2, 3, 0), None);
        assert_eq!(xyz_cell_count(usize::MAX, 2, 1), None);
        assert_eq!(xyz_face_count(0, 1, 1), None);
        assert_eq!(xyz_face_count(usize::MAX, 2, 2), None);
        assert_eq!(xyz_index(2, 0, 0, 2, 2, 2), None);
        assert_eq!(xyz_index(0, 2, 0, 2, 2, 2), None);
        assert_eq!(xyz_index(0, 0, 2, 2, 2, 2), None);
        assert_eq!(xyz_coords(8, 2, 2, 2), None);
    }

    #[test]
    fn c48_xyz_roundtrip_and_face_count() {
        assert_eq!(xyz_face_count(1, 1, 1), Some(6));
        assert_eq!(xyz_face_count(2, 3, 4), Some(72 + 12 + 8 + 6));
        for nx in 1..=5_usize {
            for ny in 1..=5_usize {
                for nz in 1..=4_usize {
                    let total = xyz_cell_count(nx, ny, nz);
                    assert_eq!(total, Some(nx * ny * nz));
                    for k in 0..nz {
                        for j in 0..ny {
                            for i in 0..nx {
                                let idx = xyz_index(i, j, k, nx, ny, nz);
                                assert!(idx.is_some());
                                if let Some(idx_val) = idx {
                                    assert!(idx_val < nx * ny * nz);
                                    assert_eq!(
                                        xyz_coords(idx_val, nx, ny, nz),
                                        Some((i, j, k))
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
