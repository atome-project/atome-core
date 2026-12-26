// SPDX-License-Identifier: MIT

//! Creusot-verified structured hexahedral node indexing, contact pair bounds, and
//! runtime continuum mechanics primitives (`C57`).
//!
//! Combines:
//! - Creusot-verified discrete contracts for `(nx + 1) * (ny + 1) * (nz + 1)` hex-corner
//!   node indexing, 8-corner cell gather indices, and contact face-pair validation;
//! - checked `f64` runtime primitives for tetrahedron signed volume, hex corner Jacobians,
//!   exact trilinear hexahedral volume via 2x2x2 Gauss-Legendre quadrature (rejecting
//!   inverted or degenerate cells), Signorini normal contact penalty pressure, Coulomb
//!   friction return mapping, and thermal contact gap conductance.
//!
//! Runtime primitives are unit-agnostic and accept any consistent unit system
//! (e.g., lengths in `[cm]`, volumes in `[cm^3]`, pressures/tractions in `[Pa]`, and
//! conductances in `[W/(cm^2*K)]`).
//!
//! # Examples
//!
//! ```
//! use atome_kernel::continuum::{
//!     coulomb_friction_clamp, hex_node_index, signorini_penalty_pressure,
//!     thermal_contact_conductance,
//! };
//!
//! assert_eq!(hex_node_index(1, 2, 0, 2, 2, 2), Some(7));
//! let p_n = signorini_penalty_pressure(-0.02, 1.0e5)?;
//! assert!((p_n - 2000.0).abs() < 1.0e-12);
//! let (t, sliding) = coulomb_friction_clamp([600.0, 800.0], 0.4, p_n)?;
//! assert!(sliding && (t[0].hypot(t[1]) - 800.0).abs() < 1.0e-10);
//! let h_c = thermal_contact_conductance(p_n, -0.02, 1.0e-3, 0.25, 0.05)?;
//! assert!(h_c > 0.0);
//! # Ok::<(), atome_kernel::SolverErr>(())
//! ```

#[cfg(not(creusot))]
use crate::units::SolverErr;
#[cfg_attr(
    not(creusot),
    allow(
        unused_imports,
        reason = "Creusot Int and Seq types used only in logic specs under cfg(creusot)"
    )
)]
use creusot_std::prelude::*;

// - logic specs section                                                              - //

/// Mathematical corner-node count `(nx + 1) * (ny + 1) * (nz + 1)` for a structured
/// hexahedral grid with `nx x ny x nz` cells.
#[logic(open)]
pub fn hex_node_count_spec(nx: Int, ny: Int, nz: Int) -> Int {
    pearlite! { (nx + 1) * (ny + 1) * (nz + 1) }
}

/// Mathematical node linearization `i + (nx + 1) * (j + (ny + 1) * k)`.
#[logic(open)]
pub fn hex_node_index_spec(i: Int, j: Int, k: Int, nx: Int, ny: Int) -> Int {
    pearlite! { i + (nx + 1) * (j + (ny + 1) * k) }
}

/// Logic predicate asserting a contact face pair `(master, slave)` is in bounds and
/// non-degenerate (`master != slave`).
#[logic(open)]
pub fn contact_pair_valid_spec(master: Int, slave: Int, n_faces: Int) -> bool {
    pearlite! {
        0 <= master && master < n_faces
            && 0 <= slave && slave < n_faces
            && master != slave
    }
}

/// Logic predicate asserting parallel arrays of contact pairs `(masters, slaves)` have
/// matching lengths and every pair satisfies [`contact_pair_valid_spec`].
#[logic(open)]
pub fn contact_pairs_valid_spec(
    n_faces: Int,
    masters: Seq<u32>,
    slaves: Seq<u32>,
) -> bool {
    pearlite! {
        masters.len() == slaves.len()
            && forall<p: Int> 0 <= p && p < masters.len() ==>
                contact_pair_valid_spec(masters[p]@, slaves[p]@, n_faces)
    }
}

// - discrete kernels section                                                         - //

/// Checked node count `(nx + 1) * (ny + 1) * (nz + 1)` for a structured hexahedral grid.
///
/// Returns `None` if any incremented dimension or product overflows `usize`.
#[ensures(match result {
    Some(n) => n@ == hex_node_count_spec(nx@, ny@, nz@) && n@ >= 1,
    None => hex_node_count_spec(nx@, ny@, nz@) > usize::MAX@,
})]
#[inline]
#[must_use]
pub fn hex_node_count(nx: usize, ny: usize, nz: usize) -> Option<usize> {
    let nx1 = nx.checked_add(1)?;
    let ny1 = ny.checked_add(1)?;
    let nz1 = nz.checked_add(1)?;
    let xy = nx1.checked_mul(ny1)?;
    xy.checked_mul(nz1)
}

/// Checked hex-corner node index `i + (nx + 1) * (j + (ny + 1) * k)` in
/// `[0, (nx + 1) * (ny + 1) * (nz + 1))`.
///
/// Returns `None` when any coordinate exceeds its grid bound (`i > nx`, `j > ny`, or
/// `k > nz`) or when `(nx + 1) * (ny + 1) * (nz + 1)` overflows `usize`.
#[ensures(match result {
    Some(idx) => i@ <= nx@ && j@ <= ny@ && k@ <= nz@
        && idx@ == hex_node_index_spec(i@, j@, k@, nx@, ny@)
        && idx@ < hex_node_count_spec(nx@, ny@, nz@),
    None => i@ > nx@ || j@ > ny@ || k@ > nz@
        || hex_node_count_spec(nx@, ny@, nz@) > usize::MAX@,
})]
#[inline]
#[must_use]
pub fn hex_node_index(
    i: usize,
    j: usize,
    k: usize,
    nx: usize,
    ny: usize,
    nz: usize,
) -> Option<usize> {
    if i > nx || j > ny || k > nz {
        return None;
    }
    let _total = hex_node_count(nx, ny, nz)?;
    let nx1 = nx + 1;
    let ny1 = ny + 1;
    let yk = ny1 * k;
    let jyk = j + yk;
    Some(i + nx1 * jyk)
}

/// Checked inverse decoding of hex-corner node index `idx` back into `(i, j, k)`.
///
/// Returns `None` when `(nx + 1) * (ny + 1) * (nz + 1)` overflows `usize` or when
/// `idx >= (nx + 1) * (ny + 1) * (nz + 1)`.
#[ensures(match result {
    Some((i, j, k)) => i@ <= nx@ && j@ <= ny@ && k@ <= nz@
        && idx@ < hex_node_count_spec(nx@, ny@, nz@)
        && hex_node_index_spec(i@, j@, k@, nx@, ny@) == idx@,
    None => hex_node_count_spec(nx@, ny@, nz@) > usize::MAX@
        || idx@ >= hex_node_count_spec(nx@, ny@, nz@),
})]
#[must_use]
pub fn hex_node_coords(
    idx: usize,
    nx: usize,
    ny: usize,
    nz: usize,
) -> Option<(usize, usize, usize)> {
    let total = hex_node_count(nx, ny, nz)?;
    if idx >= total {
        return None;
    }
    let nx1 = nx + 1;
    let ny1 = ny + 1;
    let i = idx % nx1;
    let rem = idx / nx1;
    let j = rem % ny1;
    let k = rem / ny1;
    Some((i, j, k))
}

/// Checked 8-corner gather node indices for hexahedral cell `(i, j, k)` in standard
/// right-handed VTK/FEM ordering:
/// `(0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)`.
///
/// Returns `None` if `i >= nx`, `j >= ny`, `k >= nz`, or if the node count overflows
/// `usize`.
#[ensures(match result {
    Some(corners) => i@ < nx@ && j@ < ny@ && k@ < nz@
        && corners[0]@ == hex_node_index_spec(i@, j@, k@, nx@, ny@)
        && corners[1]@ == hex_node_index_spec(i@ + 1, j@, k@, nx@, ny@)
        && corners[2]@ == hex_node_index_spec(i@ + 1, j@ + 1, k@, nx@, ny@)
        && corners[3]@ == hex_node_index_spec(i@, j@ + 1, k@, nx@, ny@)
        && corners[4]@ == hex_node_index_spec(i@, j@, k@ + 1, nx@, ny@)
        && corners[5]@ == hex_node_index_spec(i@ + 1, j@, k@ + 1, nx@, ny@)
        && corners[6]@ == hex_node_index_spec(i@ + 1, j@ + 1, k@ + 1, nx@, ny@)
        && corners[7]@ == hex_node_index_spec(i@, j@ + 1, k@ + 1, nx@, ny@)
        && corners[0]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[1]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[2]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[3]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[4]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[5]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[6]@ < hex_node_count_spec(nx@, ny@, nz@)
        && corners[7]@ < hex_node_count_spec(nx@, ny@, nz@),
    None => i@ >= nx@ || j@ >= ny@ || k@ >= nz@
        || hex_node_count_spec(nx@, ny@, nz@) > usize::MAX@,
})]
#[inline]
#[must_use]
pub fn hex_cell_corner_indices(
    i: usize,
    j: usize,
    k: usize,
    nx: usize,
    ny: usize,
    nz: usize,
) -> Option<[usize; 8]> {
    if i >= nx || j >= ny || k >= nz {
        return None;
    }
    let _total = hex_node_count(nx, ny, nz)?;
    let n0 = hex_node_index(i, j, k, nx, ny, nz)?;
    let n1 = hex_node_index(i + 1, j, k, nx, ny, nz)?;
    let n2 = hex_node_index(i + 1, j + 1, k, nx, ny, nz)?;
    let n3 = hex_node_index(i, j + 1, k, nx, ny, nz)?;
    let n4 = hex_node_index(i, j, k + 1, nx, ny, nz)?;
    let n5 = hex_node_index(i + 1, j, k + 1, nx, ny, nz)?;
    let n6 = hex_node_index(i + 1, j + 1, k + 1, nx, ny, nz)?;
    let n7 = hex_node_index(i, j + 1, k + 1, nx, ny, nz)?;
    Some([n0, n1, n2, n3, n4, n5, n6, n7])
}

/// Validates a single contact face pair `(master, slave)` against `n_faces`.
#[ensures(result == contact_pair_valid_spec(master@, slave@, n_faces@))]
#[must_use]
pub fn validate_contact_pair(master: usize, slave: usize, n_faces: usize) -> bool {
    master < n_faces && slave < n_faces && master != slave
}

/// Validates parallel contact-pair index arrays `(masters, slaves)` against `n_faces`.
#[requires(n_faces@ <= u32::MAX@)]
#[ensures(result == contact_pairs_valid_spec(n_faces@, masters@, slaves@))]
#[must_use]
#[allow(
    clippy::as_conversions,
    reason = "Creusot proof session requires direct u32-to-usize widening casts"
)]
pub fn validate_contact_pairs(n_faces: usize, masters: &[u32], slaves: &[u32]) -> bool {
    if masters.len() != slaves.len() {
        return false;
    }
    let len = masters.len();
    let mut p: usize = 0;
    #[invariant(p@ <= len@)]
    #[invariant(forall<q: Int> 0 <= q && q < p@ ==>
        contact_pair_valid_spec(masters@[q]@, slaves@[q]@, n_faces@))]
    #[variant(len@ - p@)]
    while p < len {
        let m = masters[p] as usize;
        let s = slaves[p] as usize;
        if !validate_contact_pair(m, s, n_faces) {
            return false;
        }
        p += 1;
    }
    true
}

// - runtime continuum primitives section                                             - //

#[cfg(not(creusot))]
#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[cfg(not(creusot))]
#[inline]
fn det3(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// Signed six-times tetrahedron volume `det([p1 - p0, p2 - p0, p3 - p0])`.
#[cfg(not(creusot))]
#[inline]
#[must_use]
pub fn tet_signed_volume_6(
    p0: [f64; 3],
    p1: [f64; 3],
    p2: [f64; 3],
    p3: [f64; 3],
) -> f64 {
    det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0))
}

/// Corner connectivity `(origin, +xi, +eta, +zeta)` forming a right-handed local triad
/// at each of the 8 standard VTK/FEM hexahedron corners.
#[cfg(not(creusot))]
const HEX_CORNER_TRIADS: [[usize; 4]; 8] = [
    [0, 1, 3, 4],
    [1, 2, 0, 5],
    [2, 3, 1, 6],
    [3, 0, 2, 7],
    [4, 7, 5, 0],
    [5, 4, 6, 1],
    [6, 5, 7, 2],
    [7, 6, 4, 3],
];

/// Reference coordinates `(xi, eta, zeta) in {-1, +1}^3` of each hex corner.
#[cfg(not(creusot))]
const HEX_REF_SIGNS: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

/// Minimum determinant of the edge-vector triad across all 8 corners of a hexahedron.
///
/// For a right-handed axis-aligned box of edge lengths `(dx, dy, dz)`, every corner
/// Jacobian equals `dx * dy * dz`. Returns `f64::NAN` if any corner Jacobian is `NaN`.
#[cfg(not(creusot))]
#[inline]
#[must_use]
pub fn hex_min_corner_jacobian(corners: &[[f64; 3]; 8]) -> f64 {
    let mut min_j = f64::INFINITY;
    for &[o, i1, i2, i3] in &HEX_CORNER_TRIADS {
        let j = tet_signed_volume_6(corners[o], corners[i1], corners[i2], corners[i3]);
        if j.is_nan() {
            return f64::NAN;
        }
        if j < min_j {
            min_j = j;
        }
    }
    min_j
}

/// Exact volume of a trilinear hexahedron via 2x2x2 Gauss-Legendre quadrature.
///
/// Because the Jacobian determinant of a trilinear mapping is at most quadratic in each
/// reference coordinate separately, 2-point Gauss-Legendre quadrature per axis integrates
/// the volume exactly up to floating-point rounding.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if any coordinate is non-finite, any corner Jacobian
/// is `<= 0.0` or non-finite, any Gauss-point Jacobian is `<= 0.0` or non-finite, or the
/// resulting volume is `<= 0.0` or non-finite.
#[cfg(not(creusot))]
pub fn hex_volume_exact(corners: &[[f64; 3]; 8]) -> Result<f64, SolverErr> {
    // Factor 1/8 out of each of the 3 partial-derivative vectors (1/8^3 = 1/512, exact in IEEE-754).
    const INV_512: f64 = 1.0 / 512.0;
    // 1 / sqrt(3) rounded to exact 53-bit IEEE-754 binary64.
    const G: f64 = 0.577_350_269_189_625_8;
    for corner in corners {
        if !corner[0].is_finite() || !corner[1].is_finite() || !corner[2].is_finite() {
            return Err(SolverErr::InvalidInput(
                "hex_volume_exact received non-finite corner coordinate".to_string(),
            ));
        }
    }
    let min_corner_j = hex_min_corner_jacobian(corners);
    if !min_corner_j.is_finite() || min_corner_j <= 0.0 {
        return Err(SolverErr::InvalidInput(
            "hex_volume_exact rejected inverted or degenerate hexahedron".to_string(),
        ));
    }

    let pts = [-G, G];
    let mut vol = 0.0_f64;
    for &xi in &pts {
        for &eta in &pts {
            for &zeta in &pts {
                let mut d_xi = [0.0_f64; 3];
                let mut d_eta = [0.0_f64; 3];
                let mut d_zeta = [0.0_f64; 3];
                for (a, &s) in HEX_REF_SIGNS.iter().enumerate() {
                    let fx = 1.0 + s[0] * xi;
                    let fy = 1.0 + s[1] * eta;
                    let fz = 1.0 + s[2] * zeta;
                    let c_xi = s[0] * fy * fz;
                    let c_eta = s[1] * fx * fz;
                    let c_zeta = s[2] * fx * fy;
                    let p = corners[a];
                    for d in 0..3 {
                        d_xi[d] += c_xi * p[d];
                        d_eta[d] += c_eta * p[d];
                        d_zeta[d] += c_zeta * p[d];
                    }
                }
                let j_gauss = det3(d_xi, d_eta, d_zeta) * INV_512;
                if !j_gauss.is_finite() || j_gauss <= 0.0 {
                    return Err(SolverErr::InvalidInput(
                        "hex_volume_exact rejected hexahedron with non-positive Gauss Jacobian"
                            .to_string(),
                    ));
                }
                vol += j_gauss;
            }
        }
    }
    if !vol.is_finite() || vol <= 0.0 {
        return Err(SolverErr::InvalidInput(
            "hex_volume_exact produced non-positive or non-finite volume".to_string(),
        ));
    }
    Ok(vol)
}

/// Signorini normal contact penalty pressure `max(0, -k_normal * gap)`.
///
/// Positive `gap` represents separation (zero contact pressure); negative `gap` represents
/// penetration and yields compressive pressure `-k_normal * gap`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if `gap` is non-finite, `k_normal` is non-finite or
/// `<= 0.0`, or the resulting pressure overflows to non-finite.
#[cfg(not(creusot))]
#[inline]
pub fn signorini_penalty_pressure(gap: f64, k_normal: f64) -> Result<f64, SolverErr> {
    if !gap.is_finite() {
        return Err(SolverErr::InvalidInput(
            "signorini_penalty_pressure received non-finite gap".to_string(),
        ));
    }
    if !k_normal.is_finite() || k_normal <= 0.0 {
        return Err(SolverErr::InvalidInput(
            "signorini_penalty_pressure requires finite k_normal > 0".to_string(),
        ));
    }
    let p = (-k_normal * gap).max(0.0);
    if !p.is_finite() {
        return Err(SolverErr::InvalidInput(
            "signorini_penalty_pressure produced non-finite pressure".to_string(),
        ));
    }
    Ok(p)
}

/// Coulomb isotropic friction return-mapping clamp for trial tangential traction
/// `t_trial`, friction coefficient `mu >= 0`, and normal contact pressure `p_normal >= 0`.
///
/// Returns `(t_clamped, is_sliding)` where `is_sliding` is `true` when `||t_trial|| > mu * p_normal`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if any input is non-finite, `mu < 0.0`, `p_normal < 0.0`,
/// or the traction limit / norm overflows to non-finite.
#[cfg(not(creusot))]
#[inline]
pub fn coulomb_friction_clamp(
    t_trial: [f64; 2],
    mu: f64,
    p_normal: f64,
) -> Result<([f64; 2], bool), SolverErr> {
    if !t_trial[0].is_finite() || !t_trial[1].is_finite() {
        return Err(SolverErr::InvalidInput(
            "coulomb_friction_clamp received non-finite tangential traction".to_string(),
        ));
    }
    if !mu.is_finite() || mu < 0.0 {
        return Err(SolverErr::InvalidInput(
            "coulomb_friction_clamp requires finite mu >= 0".to_string(),
        ));
    }
    if !p_normal.is_finite() || p_normal < 0.0 {
        return Err(SolverErr::InvalidInput(
            "coulomb_friction_clamp requires finite p_normal >= 0".to_string(),
        ));
    }
    let t_lim = mu * p_normal;
    let norm = t_trial[0].hypot(t_trial[1]);
    if !t_lim.is_finite() || !norm.is_finite() {
        return Err(SolverErr::InvalidInput(
            "coulomb_friction_clamp encountered non-finite limit or norm".to_string(),
        ));
    }
    if norm > t_lim {
        if t_lim <= 0.0 {
            return Ok(([0.0, 0.0], true));
        }
        let scale = t_lim / norm;
        Ok(([t_trial[0] * scale, t_trial[1] * scale], true))
    } else {
        Ok((t_trial, false))
    }
}

/// Thermal contact conductance combining solid constriction and gap gas conduction:
///
/// `h_c = h_solid_coeff * p_normal + k_gas / (roughness + max(gap, 0))`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if any input is non-finite, `p_normal < 0`,
/// `h_solid_coeff < 0`, `k_gas < 0`, `roughness < 0`, the effective gap denominator is
/// `<= 0` or non-finite, or the resulting conductance is non-finite.
#[cfg(not(creusot))]
#[inline]
pub fn thermal_contact_conductance(
    p_normal: f64,
    gap: f64,
    h_solid_coeff: f64,
    k_gas: f64,
    roughness: f64,
) -> Result<f64, SolverErr> {
    if !p_normal.is_finite()
        || !gap.is_finite()
        || !h_solid_coeff.is_finite()
        || !k_gas.is_finite()
        || !roughness.is_finite()
    {
        return Err(SolverErr::InvalidInput(
            "thermal_contact_conductance received non-finite input".to_string(),
        ));
    }
    if p_normal < 0.0 || h_solid_coeff < 0.0 || k_gas < 0.0 || roughness < 0.0 {
        return Err(SolverErr::InvalidInput(
            "thermal_contact_conductance requires non-negative pressure, coefficients, and roughness"
                .to_string(),
        ));
    }
    let denom = roughness + gap.max(0.0);
    if !denom.is_finite() || denom <= 0.0 {
        return Err(SolverErr::InvalidInput(
            "thermal_contact_conductance requires positive finite roughness + max(gap, 0)"
                .to_string(),
        ));
    }
    let h_solid = h_solid_coeff * p_normal;
    let h_gas = k_gas / denom;
    let h_total = h_solid + h_gas;
    if !h_total.is_finite() || h_total < 0.0 {
        return Err(SolverErr::InvalidInput(
            "thermal_contact_conductance produced non-finite or negative conductance"
                .to_string(),
        ));
    }
    Ok(h_total)
}

// - kani harnesses section                                                           - //

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    /// Verifies bounds, exact bijection, and 8-corner gather validity for
    /// `hex_node_index` / `hex_node_coords` / `hex_cell_corner_indices`.
    #[kani::proof]
    fn check_hex_node_index_bijection_kani() {
        let nx: usize = kani::any();
        let ny: usize = kani::any();
        let nz: usize = kani::any();
        kani::assume((1..=5).contains(&nx));
        kani::assume((1..=5).contains(&ny));
        kani::assume((1..=5).contains(&nz));

        let i: usize = kani::any();
        let j: usize = kani::any();
        let k: usize = kani::any();
        kani::assume(i <= nx && j <= ny && k <= nz);

        let Some(total) = hex_node_count(nx, ny, nz) else {
            kani::assert(false, "small grid node count cannot overflow");
            return;
        };
        let Some(idx) = hex_node_index(i, j, k, nx, ny, nz) else {
            kani::assert(false, "in-bounds hex node index must succeed");
            return;
        };
        assert!(idx < total);
        assert_eq!(hex_node_coords(idx, nx, ny, nz), Some((i, j, k)));

        let idx2: usize = kani::any();
        kani::assume(idx2 < total);
        let Some((ci, cj, ck)) = hex_node_coords(idx2, nx, ny, nz) else {
            kani::assert(false, "in-bounds node index must decode");
            return;
        };
        assert!(ci <= nx && cj <= ny && ck <= nz);
        assert_eq!(hex_node_index(ci, cj, ck, nx, ny, nz), Some(idx2));

        if i < nx && j < ny && k < nz {
            let Some(corners) = hex_cell_corner_indices(i, j, k, nx, ny, nz) else {
                kani::assert(false, "in-bounds hex cell corner gather must succeed");
                return;
            };
            for &c in &corners {
                assert!(c < total);
            }
            assert_eq!(corners[0], idx);
        }
    }

    /// Verifies `validate_contact_pair` and `validate_contact_pairs` enforce bounds
    /// and non-self-pairing across all symbolic inputs.
    #[kani::proof]
    fn check_contact_pair_validation_kani() {
        let n_faces: usize = kani::any();
        let master: usize = kani::any();
        let slave: usize = kani::any();
        let valid = validate_contact_pair(master, slave, n_faces);
        assert_eq!(
            valid,
            master < n_faces && slave < n_faces && master != slave
        );

        let nf: usize = kani::any();
        kani::assume(nf <= 64);
        let masters = [kani::any::<u32>(), kani::any::<u32>(), kani::any::<u32>()];
        let slaves = [kani::any::<u32>(), kani::any::<u32>(), kani::any::<u32>()];
        let all_valid = validate_contact_pairs(nf, &masters, &slaves);
        if all_valid {
            for p in 0..3 {
                assert!((masters[p] as usize) < nf);
                assert!((slaves[p] as usize) < nf);
                assert_ne!(masters[p], slaves[p]);
            }
        }
    }
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    fn unit_cube() -> [[f64; 3]; 8] {
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    }

    #[test]
    fn c57_hex_node_and_corner_gather_roundtrip() {
        assert_eq!(hex_node_count(2, 3, 4), Some(3 * 4 * 5));
        assert_eq!(hex_node_index(3, 0, 0, 2, 3, 4), None);
        assert_eq!(hex_cell_corner_indices(2, 0, 0, 2, 3, 4), None);
        assert_eq!(hex_node_count(usize::MAX, 1, 1), None);
        for k in 0..=2_usize {
            for j in 0..=3_usize {
                for i in 0..=2_usize {
                    let idx = hex_node_index(i, j, k, 2, 3, 2);
                    assert!(idx.is_some());
                    if let Some(id) = idx {
                        assert_eq!(hex_node_coords(id, 2, 3, 2), Some((i, j, k)));
                    }
                }
            }
        }
        assert_eq!(
            hex_cell_corner_indices(0, 0, 0, 2, 2, 2),
            Some([0, 1, 4, 3, 9, 10, 13, 12])
        );
    }

    #[test]
    fn c57_contact_pair_bounds() {
        assert!(validate_contact_pair(0, 2, 3));
        assert!(!validate_contact_pair(1, 1, 3));
        assert!(!validate_contact_pair(3, 0, 3));
        assert!(validate_contact_pairs(4, &[0, 2], &[1, 3]));
        assert!(!validate_contact_pairs(4, &[0, 2], &[1]));
        assert!(!validate_contact_pairs(4, &[0, 2], &[1, 2]));
    }

    #[test]
    fn c57_tet_and_hex_geometry() {
        let v6 = tet_signed_volume_6(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        );
        assert!((v6 - 1.0).abs() < 1.0e-15);

        let cube = unit_cube();
        assert!((hex_min_corner_jacobian(&cube) - 1.0).abs() < 1.0e-15);
        let vol = hex_volume_exact(&cube);
        assert!(vol.is_ok());
        if let Ok(v) = vol {
            assert!((v - 1.0).abs() < 1.0e-14);
        }

        // Skewed box with exact volume 2 * 3 * 4 = 24
        let box_pts = [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.5, 3.0, 0.0],
            [0.5, 3.0, 0.0],
            [0.0, 0.2, 4.0],
            [2.0, 0.2, 4.0],
            [2.5, 3.2, 4.0],
            [0.5, 3.2, 4.0],
        ];
        assert!(
            matches!(hex_volume_exact(&box_pts), Ok(v) if (v - 24.0).abs() < 1.0e-13),
            "valid skewed hex must succeed with volume 24"
        );

        // Inverted cube (swap bottom and top) must be rejected
        let mut inverted = cube;
        inverted.swap(0, 4);
        inverted.swap(1, 5);
        inverted.swap(2, 6);
        inverted.swap(3, 7);
        assert!(hex_min_corner_jacobian(&inverted) < 0.0);
        assert!(hex_volume_exact(&inverted).is_err());

        // Degenerate flat hex must be rejected
        let mut flat = cube;
        for p in &mut flat {
            p[2] = 0.0;
        }
        assert!(hex_volume_exact(&flat).is_err());

        // NaN corner must yield NaN min Jacobian and Err volume
        let mut nan_hex = cube;
        nan_hex[3][1] = f64::NAN;
        assert!(hex_min_corner_jacobian(&nan_hex).is_nan());
        assert!(hex_volume_exact(&nan_hex).is_err());
    }

    #[test]
    fn c57_contact_physics_primitives() {
        assert_eq!(signorini_penalty_pressure(0.5, 100.0), Ok(0.0));
        assert_eq!(signorini_penalty_pressure(-0.2, 100.0), Ok(20.0));
        assert!(signorini_penalty_pressure(-0.2, 0.0).is_err());
        assert!(signorini_penalty_pressure(f64::NAN, 10.0).is_err());

        let stick = coulomb_friction_clamp([3.0, 4.0], 0.5, 20.0);
        assert_eq!(stick, Ok(([3.0, 4.0], false)));

        let slip = coulomb_friction_clamp([6.0, 8.0], 0.5, 10.0);
        assert!(slip.is_ok());
        if let Ok((t, is_sliding)) = slip {
            assert!(is_sliding);
            assert!((t[0] - 3.0).abs() < 1.0e-14);
            assert!((t[1] - 4.0).abs() < 1.0e-14);
        }
        assert_eq!(
            coulomb_friction_clamp([1.0, 0.0], 0.5, 0.0),
            Ok(([0.0, 0.0], true))
        );
        assert!(coulomb_friction_clamp([1.0, 0.0], -0.1, 10.0).is_err());

        // Closed gap uses roughness floor
        let h_closed = thermal_contact_conductance(10.0, -0.5, 2.0, 0.1, 0.05);
        assert!(h_closed.is_ok());
        if let Ok(h) = h_closed {
            assert!((h - 22.0).abs() < 1.0e-14);
        }
        // Open gap adds gap to roughness
        let h_open = thermal_contact_conductance(0.0, 0.15, 2.0, 0.1, 0.05);
        assert!(h_open.is_ok());
        if let Ok(h) = h_open {
            assert!((h - 0.5).abs() < 1.0e-14);
        }
        assert!(thermal_contact_conductance(0.0, 0.0, 1.0, 0.1, 0.0).is_err());
    }
}
