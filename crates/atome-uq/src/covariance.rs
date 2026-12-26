// SPDX-License-Identifier: MIT

//! Correlated parameters: PSD clipping and Cholesky factors of relative covariance matrices.
//!
//! Turns an arbitrary symmetric relative covariance matrix `C` (which may be slightly
//! indefinite after upstream data processing or experimental evaluation) into a sampling factor:
//! 1. symmetrize and check relative asymmetry against `‖C‖_F`;
//! 2. clip to the nearest positive semi-definite matrix in the Frobenius norm via cyclic Jacobi
//!    eigendecomposition `C = V Λ Vᵀ` with negative eigenvalues zeroed. The Frobenius change
//!    `‖C − C⁺‖_F = sqrt(Σ λ⁻²)` is retained for diagnostics (`CovarianceFactor::clip_relative`);
//! 3. split into standard deviations `σ_p = sqrt(C⁺_pp)` and the correlation matrix
//!    `R = C⁺ / (σ σᵀ)` normalized in place inside the PSD buffer;
//! 4. factor `R = L Lᵀ` via semi-definite Cholesky (columns with vanishing pivot stay zero).
//!
//! Workspace lifecycle: `from_relative_covariance` eagerly drops intermediate `n × n` buffers
//! (`sym`, `vecs`, `psd`) between stages and exploits symmetry when reconstructing `C⁺`, keeping
//! post-Jacobi peak memory to `2 n²` `f64`s (`vecs + psd`, then `psd + l`). A replica's
//! correlated normals are `L z` (zero-allocation via `correlate_into`) and its multipliers
//! `1 + σ_p (L z)_p`.

use std::fmt::Write as _;

use atome_kernel::cast::usize_to_f64;

use crate::UqError;

// - constants section                                                                - //

/// Pivot below which a correlation column is treated as linearly dependent (semi-definite).
const PIVOT_TOL: f64 = 1.0e-12;
/// Largest relative asymmetry accepted before symmetrizing.
const SYMMETRY_TOL: f64 = 1.0e-9;

// - structures section                                                               - //

/// Standard deviations and the Cholesky factor of a PSD-clipped correlation matrix.
#[derive(Clone, Debug, PartialEq)]
#[must_use = "CovarianceFactor must be passed to sampling routines, not dropped"]
pub struct CovarianceFactor {
    names: Vec<String>,
    sigma: Vec<f64>,
    /// Lower-triangular factor `L` of the correlation matrix, row-major `n x n`.
    l: Vec<f64>,
    /// `‖C − C⁺‖_F`, the Frobenius norm removed by the PSD clip.
    clip_frobenius: f64,
    /// `‖C‖_F`.
    norm_frobenius: f64,
}

impl CovarianceFactor {
    // constructors
    /// Factors the relative covariance matrix `cov` (row-major `n x n`, `n = names.len()`).
    ///
    /// # Errors
    /// Returns [`UqError::InvalidInput`] if the sizes disagree, an entry is not finite, the matrix
    /// is not symmetric (beyond rounding) or a variance is negative after clipping; returns
    /// [`UqError::NonConverged`] if the Jacobi sweeps do not converge.
    pub fn from_relative_covariance(
        names: &[String],
        cov: &[f64],
    ) -> Result<Self, UqError> {
        let n = names.len();
        if n == 0 || cov.len() != n * n {
            return Err(UqError::InvalidInput(format!(
                "covariance of {} entries for {n} parameters",
                cov.len()
            )));
        }
        if cov.iter().any(|v| !v.is_finite()) {
            return Err(UqError::InvalidInput(
                "covariance has a non-finite entry".to_owned(),
            ));
        }
        let norm_frobenius = cov.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut sym = cov.to_vec();
        // Check relative skew against ||C||_F and average pairs into an exact symmetric matrix.
        for i in 0..n {
            for j in (i + 1)..n {
                let (a, b) = (cov[i * n + j], cov[j * n + i]);
                if (a - b).abs() > SYMMETRY_TOL * norm_frobenius.max(f64::MIN_POSITIVE) {
                    return Err(UqError::InvalidInput(format!(
                        "covariance is not symmetric at ({i}, {j}): {a} vs {b}"
                    )));
                }
                let m = f64::midpoint(a, b);
                sym[i * n + j] = m;
                sym[j * n + i] = m;
            }
        }
        // Fast path: if all variances are strictly positive and the normalized correlation matrix
        // admits a strict Cholesky factor (every pivot > PIVOT_TOL), then `C` is strictly positive
        // definite by Sylvester's criterion (`C^+ = C`, zero PSD clip), skipping O(n^3) Jacobi.
        if (0..n).all(|i| sym[i * n + i] > 0.0) {
            let sigma: Vec<f64> = (0..n).map(|i| sym[i * n + i].sqrt()).collect();
            if let Some(l) = cholesky_strict_from_cov(&sym, &sigma, n) {
                return Ok(Self {
                    names: names.to_vec(),
                    sigma,
                    l,
                    clip_frobenius: 0.0,
                    norm_frobenius,
                });
            }
        }
        let (eig, vecs_t) = jacobi_eigen(&sym, n)?;
        // Free `sym` before allocating `psd`, keeping post-Jacobi workspace bounded at `2 n^2`.
        drop(sym);
        let clip_frobenius = eig
            .iter()
            .filter(|&&l| l < 0.0)
            .map(|l| l * l)
            .sum::<f64>()
            .sqrt();
        let mut psd = vec![0.0_f64; n * n];
        for (k, &lam) in eig.iter().enumerate() {
            if lam <= 0.0 {
                continue;
            }
            let vk = &vecs_t[k * n..(k + 1) * n];
            for i in 0..n {
                let vi = vk[i] * lam;
                // Exploit symmetry: accumulate contiguous upper-triangle row slices, then mirror.
                let dst_row = &mut psd[i * n + i..i * n + n];
                for (dst, &vj) in dst_row.iter_mut().zip(&vk[i..]) {
                    *dst += vi * vj;
                }
            }
        }
        // Release eigensystem before mirroring and normalizing `psd -> R` in place (`1 n^2`).
        drop(eig);
        drop(vecs_t);
        for i in 0..n {
            for j in (i + 1)..n {
                psd[j * n + i] = psd[i * n + j];
            }
        }
        let sigma: Vec<f64> = (0..n).map(|i| psd[i * n + i].max(0.0).sqrt()).collect();
        let inv_sigma: Vec<f64> = sigma
            .iter()
            .map(|&s| if s > 0.0 { 1.0 / s } else { 0.0 })
            .collect();
        // Normalize `psd` in place into the correlation matrix `R`.
        for (i, &inv_si) in inv_sigma.iter().enumerate() {
            let row = &mut psd[i * n..(i + 1) * n];
            for (j, (dst, &inv_sj)) in row.iter_mut().zip(&inv_sigma).enumerate() {
                *dst = if i == j {
                    1.0
                } else if inv_si > 0.0 && inv_sj > 0.0 {
                    // Guard against rounding slightly past ±1 after PSD clipping.
                    (*dst * inv_si * inv_sj).clamp(-1.0, 1.0)
                } else {
                    0.0
                };
            }
        }
        let l = cholesky_semidefinite(&psd, n);
        drop(psd);
        Ok(Self {
            names: names.to_vec(),
            sigma,
            l,
            clip_frobenius,
            norm_frobenius,
        })
    }

    /// Diagonal (uncorrelated) factor of the relative standard deviations `sigma`.
    ///
    /// # Errors
    /// Returns [`UqError::InvalidInput`] if the sizes disagree or a deviation is negative or not
    /// finite.
    pub fn diagonal(names: &[String], sigma: &[f64]) -> Result<Self, UqError> {
        if names.len() != sigma.len() || sigma.iter().any(|s| !s.is_finite() || *s < 0.0)
        {
            return Err(UqError::InvalidInput(
                "diagonal factor needs one finite sigma >= 0 per name".to_owned(),
            ));
        }
        let n = names.len();
        if n == 0 {
            return Err(UqError::InvalidInput(
                "covariance of 0 entries for 0 parameters".to_owned(),
            ));
        }
        let mut l = vec![0.0_f64; n * n];
        let mut norm_sq = 0.0_f64;
        for (i, &s) in sigma.iter().enumerate() {
            l[i * n + i] = 1.0;
            let var = s * s;
            norm_sq += var * var;
        }
        Ok(Self {
            names: names.to_vec(),
            sigma: sigma.to_vec(),
            l,
            clip_frobenius: 0.0,
            norm_frobenius: norm_sq.sqrt(),
        })
    }

    /// Number of parameters.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.sigma.len()
    }

    /// Whether the factor has no parameter.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.sigma.is_empty()
    }

    /// Parameter labels.
    #[must_use]
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Relative standard deviations `σ`.
    #[must_use]
    pub fn sigma(&self) -> &[f64] {
        &self.sigma
    }

    /// The lower-triangular correlation factor `L`, row-major.
    #[must_use]
    pub fn factor(&self) -> &[f64] {
        &self.l
    }

    /// `‖C − C⁺‖_F / ‖C‖_F`: the relative Frobenius change of the PSD clip.
    #[must_use]
    pub fn clip_relative(&self) -> f64 {
        self.clip_frobenius / self.norm_frobenius.max(f64::MIN_POSITIVE)
    }

    /// Correlated standard normals `L z` from independent ones `z`.
    ///
    /// # Examples
    /// ```
    /// use atome_uq::CovarianceFactor;
    ///
    /// let names = vec!["a".to_owned(), "b".to_owned()];
    /// let f = CovarianceFactor::diagonal(&names, &[0.02, 0.05])?;
    /// assert_eq!(f.correlate(&[1.0, -2.0]), vec![1.0, -2.0]);
    /// # Ok::<(), atome_uq::UqError>(())
    /// ```
    #[must_use]
    pub fn correlate(&self, z: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0_f64; self.sigma.len()];
        self.correlate_into(z, &mut out);
        out
    }

    /// Writes correlated standard normals `L z` into caller-supplied `out` (zero allocation).
    pub(crate) fn correlate_into(&self, z: &[f64], out: &mut [f64]) {
        let n = self.sigma.len();
        for (i, dst) in out.iter_mut().take(n).enumerate() {
            let row = i * n;
            let k_end = (i + 1).min(z.len());
            *dst = self.l[row..row + k_end]
                .iter()
                .zip(&z[..k_end])
                .map(|(&lij, &zj)| lij * zj)
                .sum();
        }
    }

    /// The clipped relative covariance `σ_i σ_j (L Lᵀ)_ij`.
    #[must_use]
    pub fn covariance(&self) -> Vec<f64> {
        let n = self.sigma.len();
        let mut c = vec![0.0_f64; n * n];
        for i in 0..n {
            let row_i = i * n;
            let si = self.sigma[i];
            for j in i..n {
                let row_j = j * n;
                let r: f64 = self.l[row_i..=(row_i + i)]
                    .iter()
                    .zip(&self.l[row_j..=(row_j + i)])
                    .map(|(&lik, &ljk)| lik * ljk)
                    .sum();
                let val = si * self.sigma[j] * r;
                c[row_i + j] = val;
                c[row_j + i] = val;
            }
        }
        c
    }

    /// Parses a relative covariance matrix in CSV: a header `name,<p0>,<p1>,...` and one row per
    /// parameter `<p_i>,c_i0,c_i1,...`.
    ///
    /// # Errors
    /// Returns [`UqError::InvalidInput`] if the table is malformed, then the errors of
    /// [`Self::from_relative_covariance`].
    pub fn from_csv(text: &str) -> Result<Self, UqError> {
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let header = lines
            .next()
            .ok_or_else(|| UqError::InvalidInput("empty covariance CSV".to_owned()))?;
        let names: Vec<String> = header
            .split(',')
            .skip(1)
            .map(|s| s.trim().to_owned())
            .collect();
        let n = names.len();
        let mut cov = Vec::with_capacity(n * n);
        for (i, line) in lines.enumerate() {
            let mut cells = line.split(',');
            let label = cells.next().unwrap_or("").trim();
            if names.get(i).is_none_or(|nm| nm != label) {
                return Err(UqError::InvalidInput(format!(
                    "covariance row {i} is '{label}', expected '{}'",
                    names.get(i).map_or("", String::as_str)
                )));
            }
            let mut row_len = 0_usize;
            for c in cells {
                cov.push(c.trim().parse::<f64>().map_err(|e| {
                    UqError::InvalidInput(format!("covariance entry '{c}': {e}"))
                })?);
                row_len += 1;
            }
            if row_len != n {
                return Err(UqError::InvalidInput(format!(
                    "covariance row {i} has {row_len} entries, expected {n}"
                )));
            }
        }
        Self::from_relative_covariance(&names, &cov)
    }

    /// The factor as CSV: `name,sigma,l_0,...,l_{n-1}` per parameter.
    #[must_use]
    pub fn to_csv(&self) -> String {
        let n = self.sigma.len();
        let mut out = String::with_capacity((n + 2) * (n + 1) * 16);
        out.push_str("name,sigma");
        for j in 0..n {
            let _ = write!(out, ",l{j}");
        }
        out.push('\n');
        for i in 0..n {
            let _ = write!(out, "{},{:.12e}", self.names[i], self.sigma[i]);
            for j in 0..n {
                let _ = write!(out, ",{:.12e}", self.l[i * n + j]);
            }
            out.push('\n');
        }
        out
    }
}

// - functions section                                                                - //

/// Cyclic Jacobi eigendecomposition of the symmetric `n x n` matrix `a`.
///
/// Exploits symmetry via upper-triangular Givens updates and stores eigenvectors transposed
/// (`v_t[k * n + i]` = component `i` of eigenvector `k`) so both rotation and PSD reconstruction
/// stream over contiguous rows.
fn jacobi_eigen(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<f64>), UqError> {
    let mut m = a.to_vec();
    let mut v_t = vec![0.0_f64; n * n];
    for i in 0..n {
        v_t[i * n + i] = 1.0;
    }
    let total: f64 = m.iter().map(|x| x * x).sum();
    let stop_tol = 1.0e-30 * total.max(f64::MIN_POSITIVE);
    let pair_tol = (1.0e-32 * total) / usize_to_f64((n * n).max(1));
    for _sweep in 0..100 {
        // Symmetric off-diagonal Frobenius norm squared: sum_{i < j} 2 * m_ij^2.
        let mut off = 0.0_f64;
        for i in 0..n {
            let row = &m[i * n + i + 1..(i + 1) * n];
            for &mij in row {
                off += mij * mij;
            }
        }
        if 2.0 * off <= stop_tol {
            let eig = (0..n).map(|i| m[i * n + i]).collect();
            return Ok((eig, v_t));
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p * n + q];
                if apq.abs() <= f64::MIN_POSITIVE || apq * apq <= pair_tol {
                    continue;
                }
                let app = m[p * n + p];
                let aqq = m[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                // Smaller-magnitude root of t^2 + 2*theta*t - 1 = 0 avoids cancellation.
                let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                // Symmetric upper-triangle update of M <- G^T M G.
                m[p * n + p] = app - t * apq;
                m[q * n + q] = aqq + t * apq;
                m[p * n + q] = 0.0;
                for k in 0..p {
                    let row = k * n;
                    let (mkp, mkq) = (m[row + p], m[row + q]);
                    m[row + p] = c * mkp - s * mkq;
                    m[row + q] = s * mkp + c * mkq;
                }
                for k in (p + 1)..q {
                    let (mpk, mkq) = (m[p * n + k], m[k * n + q]);
                    m[p * n + k] = c * mpk - s * mkq;
                    m[k * n + q] = s * mpk + c * mkq;
                }
                let (m_head, m_tail) = m.split_at_mut(q * n);
                let mp = &mut m_head[p * n + q + 1..(p + 1) * n];
                let mq = &mut m_tail[q + 1..n];
                for (x, y) in mp.iter_mut().zip(mq.iter_mut()) {
                    let (a_val, b_val) = (*x, *y);
                    *x = c * a_val - s * b_val;
                    *y = s * a_val + c * b_val;
                }
                // Accumulate V <- V G as contiguous row rotations on V^T.
                let (v_head, v_tail) = v_t.split_at_mut(q * n);
                let vp = &mut v_head[p * n..(p + 1) * n];
                let vq = &mut v_tail[..n];
                for (xp, xq) in vp.iter_mut().zip(vq.iter_mut()) {
                    let (a_val, b_val) = (*xp, *xq);
                    *xp = c * a_val - s * b_val;
                    *xq = s * a_val + c * b_val;
                }
            }
        }
    }
    Err(UqError::NonConverged(format!(
        "Jacobi eigendecomposition of a {n} x {n} covariance"
    )))
}

/// Attempts a strict Cholesky factorization directly on the normalized correlation matrix of a
/// symmetric covariance `sym` with strictly positive `sigma`. Returns `None` if any pivot drops
/// at or below [`PIVOT_TOL`] (semi-definite or indefinite), prompting the Jacobi PSD-clip path.
fn cholesky_strict_from_cov(sym: &[f64], sigma: &[f64], n: usize) -> Option<Vec<f64>> {
    let inv_sigma: Vec<f64> = sigma.iter().map(|&s| 1.0 / s).collect();
    let mut l = vec![0.0_f64; n * n];
    for j in 0..n {
        let row_j = j * n;
        let d = 1.0 - l[row_j..row_j + j].iter().map(|&v| v * v).sum::<f64>();
        if d <= PIVOT_TOL {
            return None;
        }
        let ljj = d.sqrt();
        let inv_ljj = 1.0 / ljj;
        l[row_j + j] = ljj;
        let inv_sj = inv_sigma[j];
        let (upper, lower) = l.split_at_mut((j + 1) * n);
        let lj = &upper[row_j..row_j + j];
        for (offset, li_row) in lower.chunks_exact_mut(n).enumerate() {
            let i = j + 1 + offset;
            let dot: f64 = li_row[..j]
                .iter()
                .zip(lj)
                .map(|(&lik, &ljk)| lik * ljk)
                .sum();
            let rij = (sym[i * n + j] * inv_sigma[i] * inv_sj).clamp(-1.0, 1.0);
            li_row[j] = (rij - dot) * inv_ljj;
        }
    }
    Some(l)
}

/// Lower Cholesky factor of the PSD correlation matrix `r`; a pivot below [`PIVOT_TOL`] marks a
/// linearly dependent column, which is left zero.
fn cholesky_semidefinite(r: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0_f64; n * n];
    for j in 0..n {
        let row_j = j * n;
        let d = r[row_j + j] - l[row_j..row_j + j].iter().map(|&v| v * v).sum::<f64>();
        // Zero-pivot skip yields a rank-deficient lower factor without pivoting.
        if d <= PIVOT_TOL {
            continue;
        }
        let ljj = d.sqrt();
        let inv_ljj = 1.0 / ljj;
        l[row_j + j] = ljj;
        let (upper, lower) = l.split_at_mut((j + 1) * n);
        let lj = &upper[row_j..row_j + j];
        for (offset, li_row) in lower.chunks_exact_mut(n).enumerate() {
            let i = j + 1 + offset;
            let dot: f64 = li_row[..j]
                .iter()
                .zip(lj)
                .map(|(&lik, &ljk)| lik * ljk)
                .sum();
            li_row[j] = (r[i * n + j] - dot) * inv_ljj;
        }
    }
    l
}

/// Sample covariance `[n x n]` of `rows` (`[sample][variable]`), for tests and diagnostics.
#[must_use]
pub fn sample_covariance(rows: &[Vec<f64>]) -> Vec<f64> {
    let n = rows.first().map_or(0, Vec::len);
    if rows.len() < 2 {
        return vec![0.0_f64; n * n];
    }
    let m = usize_to_f64(rows.len());
    let mean: Vec<f64> = (0..n)
        .map(|j| rows.iter().map(|r| r[j]).sum::<f64>() / m)
        .collect();
    let mut c = vec![0.0_f64; n * n];
    for r in rows {
        for i in 0..n {
            let di = r[i] - mean[i];
            let row_i = i * n;
            // Exploit symmetry: accumulate upper triangle only.
            for j in i..n {
                c[row_i + j] += di * (r[j] - mean[j]);
            }
        }
    }
    let inv = 1.0 / (m - 1.0);
    for i in 0..n {
        let row_i = i * n;
        c[row_i + i] *= inv;
        for j in (i + 1)..n {
            let val = c[row_i + j] * inv;
            c[row_i + j] = val;
            c[j * n + i] = val;
        }
    }
    c
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "tests unwrap fixtures")]
    use super::*;

    fn names(n: usize) -> Vec<String> {
        (0..n).map(|i| format!("p{i}")).collect()
    }

    #[test]
    fn positive_definite_covariance_round_trips() {
        let s = [0.02, 0.05, 0.01];
        let rho = [[1.0, 0.6, -0.3], [0.6, 1.0, 0.1], [-0.3, 0.1, 1.0]];
        let cov: Vec<f64> = (0..9)
            .map(|k| s[k / 3] * s[k % 3] * rho[k / 3][k % 3])
            .collect();
        let f = CovarianceFactor::from_relative_covariance(&names(3), &cov).unwrap();
        assert!(f.clip_relative() < 1.0e-14, "{}", f.clip_relative());
        for (a, b) in f.covariance().iter().zip(&cov) {
            assert!((a - b).abs() < 1.0e-15, "{a} vs {b}");
        }
        for (got, want) in f.sigma().iter().zip(&s) {
            assert!((got - want).abs() < 1.0e-15);
        }
        // L is lower triangular.
        assert!(f.factor()[1].abs() < 1.0e-300 && f.factor()[2].abs() < 1.0e-300);
    }

    #[test]
    fn indefinite_covariance_is_clipped_to_the_nearest_psd_matrix() {
        // Correlations 0.9, 0.9, -0.9 are not jointly realizable: one negative eigenvalue.
        let rho = [[1.0, 0.9, 0.9], [0.9, 1.0, -0.9], [0.9, -0.9, 1.0]];
        let cov: Vec<f64> = (0..9).map(|k| 0.04 * rho[k / 3][k % 3]).collect();
        let f = CovarianceFactor::from_relative_covariance(&names(3), &cov).unwrap();
        assert!(f.clip_relative() > 1.0e-3, "{}", f.clip_relative());
        let c = f.covariance();
        // The clipped matrix is PSD: its factorization reproduces it.
        let g = CovarianceFactor::from_relative_covariance(&names(3), &c).unwrap();
        assert!(g.clip_relative() < 1.0e-10, "{}", g.clip_relative());
    }

    #[test]
    fn correlated_samples_reproduce_the_covariance() {
        use crate::sampling::{Design, Parameter, Scheme};
        let s = [0.03, 0.02];
        let cov = vec![
            s[0] * s[0],
            0.7 * s[0] * s[1],
            0.7 * s[0] * s[1],
            s[1] * s[1],
        ];
        let f = CovarianceFactor::from_relative_covariance(&names(2), &cov).unwrap();
        let d = Design::new(
            7,
            4000,
            vec![Parameter::new("p0", 0.0), Parameter::new("p1", 0.0)],
            Scheme::Random,
        )
        .with_correlation(f);
        let m = d.multipliers().unwrap();
        let c = sample_covariance(&m);
        for (got, want) in c.iter().zip(&cov) {
            assert!((got - want).abs() < 0.08 * s[0] * s[0], "{got} vs {want}");
        }
    }

    #[test]
    fn csv_round_trip_and_refusals() {
        let text = "name,a,b\na,4e-4,1e-4\nb,1e-4,9e-4\n";
        let f = CovarianceFactor::from_csv(text).unwrap();
        assert_eq!(f.names(), ["a".to_owned(), "b".to_owned()]);
        assert!(f.to_csv().starts_with("name,sigma,l0,l1\na,"));
        assert!(CovarianceFactor::from_csv("name,a,b\nb,1,0\na,0,1\n").is_err());
        assert!(CovarianceFactor::from_csv("name,a,b\na,1,0.5\nb,0.1,1\n").is_err());
        assert!(CovarianceFactor::from_csv("name,a,b\na,1,0,0\nb,1\n").is_err());
        assert!(CovarianceFactor::diagonal(&names(2), &[0.1, -0.1]).is_err());
        assert_eq!(sample_covariance(&[vec![3.0, 5.0]]), vec![0.0; 4]);
    }
}
