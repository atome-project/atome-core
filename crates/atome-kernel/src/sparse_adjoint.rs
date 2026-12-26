// SPDX-License-Identifier: MIT

//! Creusot-verified CSR transpose construction, permutation validation, and
//! differentiable sparse linear-algebra adjoint / VJP primitives (`C58`).
//!
//! Builds directly on `C3` ([`crate::csr`]) and `C7` ([`crate::transpose`]) to provide:
//! - Creusot-verified `build_csr_transpose_pattern`, `validate_csr_transpose_perm`, and
//!   `bsr2x2_transpose_block` involution contracts;
//! - runtime `f64` CSR and `2x2` BSR transpose, forward `SpMV`, adjoint `SpMV` (`A^T y`),
//!   exact vector-Jacobian products `(dx, dvalues)`, and implicit linear-solve adjoint
//!   sensitivity `dJ/dA_k = -lambda[row_k] * x[col_k]`.
//!
//! # Examples
//!
//! ```
//! use atome_kernel::sparse_adjoint::{
//!     csr_spmv_adjoint_f64, csr_spmv_f64, csr_transpose_pattern_and_perm,
//! };
//!
//! let (indptr, indices, values) = ([0_u32, 2, 3], [0_u32, 2, 1], [1.5_f64, -2.0, 3.0]);
//! let (t_ptr, t_idx, perm) = csr_transpose_pattern_and_perm(2, 3, &indptr, &indices)?;
//! assert_eq!((t_ptr, t_idx, perm), (vec![0, 1, 2, 3], vec![0, 1, 0], vec![0, 2, 1]));
//!
//! let (x, y) = ([1.0, 2.0, -1.0], [0.5, -1.5]);
//! let (mut ax, mut aty) = ([0.0; 2], [0.0; 3]);
//! csr_spmv_f64(2, 3, &indptr, &indices, &values, &x, &mut ax)?;
//! csr_spmv_adjoint_f64(2, 3, &indptr, &indices, &values, &y, &mut aty)?;
//! let dot_fwd = ax[0] * y[0] + ax[1] * y[1];
//! let dot_adj = x[0] * aty[0] + x[1] * aty[1] + x[2] * aty[2];
//! assert!((dot_fwd - dot_adj).abs() < 1.0e-14);
//! # Ok::<(), atome_kernel::SolverErr>(())
//! ```

#[cfg(not(creusot))]
use crate::csr::ValidatedCsr;
#[cfg(creusot)]
use crate::csr::{csr_indptr_le, csr_valid};
#[cfg(creusot)]
use crate::transpose::csr_transpose_valid;
use crate::transpose::validate_csr_transpose;
#[cfg(not(creusot))]
use crate::transpose::{csr_transpose_u32_map, transpose_block2x2_f64};
#[cfg(not(creusot))]
use crate::units::SolverErr;
use creusot_std::prelude::*;

// - types section                                                                    - //

/// CSR transpose pattern and gather permutation `(t_indptr, t_indices, perm)`.
#[cfg(not(creusot))]
pub type CsrTransposeParts = (Vec<u32>, Vec<u32>, Vec<usize>);

/// `2x2` BSR transpose result `(t_indptr, t_indices, t_values, perm)`.
#[cfg(not(creusot))]
pub type Bsr2x2TransposeParts = (Vec<u32>, Vec<u32>, Vec<[f64; 4]>, Vec<usize>);

/// Vector-Jacobian product `(dx, dvalues)` for scalar CSR `SpMV`.
#[cfg(not(creusot))]
pub type CsrVjp = (Vec<f64>, Vec<f64>);

/// Vector-Jacobian product `(dx, dvalues)` for `2x2` BSR `SpMV`.
#[cfg(not(creusot))]
pub type Bsr2x2Vjp = (Vec<[f64; 2]>, Vec<[f64; 4]>);

// - creusot kernels section                                                          - //

/// Generic `2x2` row-major block transpose `[b00, b01, b10, b11] -> [b00, b10, b01, b11]`.
#[ensures(result == (b.0, b.2, b.1, b.3))]
#[must_use]
pub fn bsr2x2_transpose_block<T>(b: (T, T, T, T)) -> (T, T, T, T) {
    (b.0, b.2, b.1, b.3)
}

/// Proves double application of [`bsr2x2_transpose_block`] is the identity involution.
#[ensures(result == b)]
#[must_use]
pub fn bsr2x2_transpose_involution<T>(b: (T, T, T, T)) -> (T, T, T, T) {
    bsr2x2_transpose_block(bsr2x2_transpose_block(b))
}

/// Validates that `(t_indptr, t_indices, perm)` is a valid sorted CSR transpose of
/// `(indptr, indices)` per `C7` `csr_transpose_valid`.
#[requires(n_rows@ < u32::MAX@)]
#[requires(n_cols@ < u32::MAX@)]
#[ensures(result == csr_transpose_valid(n_rows@, n_cols@, indptr@, indices@, t_indptr@, t_indices@, perm@))]
#[must_use]
pub fn validate_csr_transpose_perm(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    t_indptr: &[u32],
    t_indices: &[u32],
    perm: &[usize],
) -> bool {
    validate_csr_transpose(n_rows, n_cols, indptr, indices, t_indptr, t_indices, perm)
}

/// Builds the CSR transpose sparsity `(t_indptr, t_indices)` and source-slot gather
/// permutation `perm` via counting sort, verified by [`validate_csr_transpose_perm`].
///
/// Returns `None` if counting-sort validation fails (e.g., duplicate `(row, col)` entry
/// in source `CSR`).
#[requires(n_rows@ < u32::MAX@ && n_cols@ < u32::MAX@)]
#[requires(csr_valid(n_rows@, n_cols@, indptr@, indices@))]
#[ensures(match result {
    Some((t_indptr, t_indices, perm)) =>
        csr_transpose_valid(n_rows@, n_cols@, indptr@, indices@, t_indptr@, t_indices@, perm@),
    None => true,
})]
#[must_use]
#[allow(
    clippy::as_conversions,
    clippy::cast_possible_truncation,
    reason = "Creusot preconditions bound n_rows/n_cols < u32::MAX and indices.len() <= u32::MAX"
)]
pub fn build_csr_transpose_pattern(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
) -> Option<(Vec<u32>, Vec<u32>, Vec<usize>)> {
    let nnz = indices.len();
    let max_u32 = u32::MAX as usize;
    if nnz > max_u32 {
        return None;
    }

    let mut counts: Vec<usize> = std::vec![0_usize; n_cols];
    let mut k: usize = 0;
    #[invariant(k@ <= nnz@)]
    #[invariant(counts@.len() == n_cols@)]
    #[variant(nnz@ - k@)]
    while k < nnz {
        let c = indices[k] as usize;
        if counts[c] >= max_u32 {
            return None;
        }
        counts[c] += 1;
        k += 1;
    }

    let mut t_indptr: Vec<u32> = std::vec![0_u32; n_cols + 1];
    let mut next_slot: Vec<usize> = std::vec![0_usize; n_cols];
    let mut acc: usize = 0;
    let mut c: usize = 0;
    #[invariant(c@ <= n_cols@)]
    #[invariant(t_indptr@.len() == n_cols@ + 1)]
    #[invariant(next_slot@.len() == n_cols@)]
    #[invariant(acc@ <= max_u32@)]
    #[variant(n_cols@ - c@)]
    while c < n_cols {
        next_slot[c] = acc;
        let cnt = counts[c];
        if cnt > max_u32 - acc {
            return None;
        }
        acc += cnt;
        t_indptr[c + 1] = acc as u32;
        c += 1;
    }

    let mut t_indices: Vec<u32> = std::vec![0_u32; nnz];
    let mut perm: Vec<usize> = std::vec![0_usize; nnz];
    let mut r: usize = 0;
    #[invariant(r@ <= n_rows@)]
    #[invariant(t_indices@.len() == nnz@)]
    #[invariant(perm@.len() == nnz@)]
    #[invariant(next_slot@.len() == n_cols@)]
    #[invariant(t_indptr@.len() == n_cols@ + 1)]
    #[variant(n_rows@ - r@)]
    while r < n_rows {
        let _ = snapshot! { csr_indptr_le(n_rows@, n_cols@, indptr@, indices@, r@ + 1, n_rows@) };
        let start = indptr[r] as usize;
        let end = indptr[r + 1] as usize;
        let mut idx = start;
        #[invariant(start@ <= idx@ && idx@ <= end@)]
        #[invariant(t_indices@.len() == nnz@)]
        #[invariant(perm@.len() == nnz@)]
        #[invariant(next_slot@.len() == n_cols@)]
        #[invariant(t_indptr@.len() == n_cols@ + 1)]
        #[variant(end@ - idx@)]
        while idx < end {
            let col = indices[idx] as usize;
            let dst = next_slot[col];
            if dst >= nnz {
                return None;
            }
            next_slot[col] = dst + 1;
            t_indices[dst] = r as u32;
            perm[dst] = idx;
            idx += 1;
        }
        r += 1;
    }

    if !validate_csr_transpose_perm(
        n_rows, n_cols, indptr, indices, &t_indptr, &t_indices, &perm,
    ) {
        return None;
    }
    Some((t_indptr, t_indices, perm))
}

// - runtime sparse adjoint section                                                   - //

#[cfg(not(creusot))]
#[inline]
fn check_csr_and_values<'a>(
    n_rows: usize,
    n_cols: usize,
    indptr: &'a [u32],
    indices: &'a [u32],
    n_values: usize,
    label: &str,
) -> Result<ValidatedCsr<'a>, SolverErr> {
    let csr = ValidatedCsr::new(n_rows, n_cols, indptr, indices).ok_or_else(|| {
        SolverErr::InvalidInput(format!("{label}: invalid CSR sparsity pattern"))
    })?;
    if n_values != csr.nnz() {
        return Err(SolverErr::InvalidInput(format!(
            "{label}: values length mismatch ({n_values} != {})",
            csr.nnz()
        )));
    }
    Ok(csr)
}

#[cfg(not(creusot))]
#[inline]
fn ensure_all_finite_f64(slice: &[f64], label: &str) -> Result<(), SolverErr> {
    if slice.iter().any(|&v| !v.is_finite()) {
        return Err(SolverErr::InvalidInput(format!(
            "{label}: non-finite value encountered"
        )));
    }
    Ok(())
}

#[cfg(not(creusot))]
#[inline]
fn ensure_all_finite_blocks<const K: usize>(
    slice: &[[f64; K]],
    label: &str,
) -> Result<(), SolverErr> {
    if slice.iter().any(|blk| blk.iter().any(|&v| !v.is_finite())) {
        return Err(SolverErr::InvalidInput(format!(
            "{label}: non-finite block entry encountered"
        )));
    }
    Ok(())
}

/// Computes CSR transpose sparsity `(t_indptr, t_indices)` and gather permutation `perm`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if dimensions exceed `u32::MAX - 1`, `nnz` overflows
/// `u32`, or the source CSR fails CSR or transpose validation (including duplicate entries).
#[cfg(not(creusot))]
pub fn csr_transpose_pattern_and_perm(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
) -> Result<CsrTransposeParts, SolverErr> {
    csr_transpose_u32_map(n_rows, n_cols, indptr, indices)
}

/// Gathers transposed CSR values `t_values[kt] = values[perm[kt]]`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if `values.len() != perm.len()` or any permutation
/// index is out of bounds.
#[cfg(not(creusot))]
#[inline]
pub fn csr_transpose_values(
    values: &[f64],
    perm: &[usize],
) -> Result<Vec<f64>, SolverErr> {
    if values.len() != perm.len() {
        return Err(SolverErr::InvalidInput(
            "csr_transpose_values: values and perm lengths differ".to_string(),
        ));
    }
    let mut out = Vec::with_capacity(perm.len());
    for &src in perm {
        let val = *values.get(src).ok_or_else(|| {
            SolverErr::InvalidInput(
                "csr_transpose_values: permutation index out of bounds".to_string(),
            )
        })?;
        out.push(val);
    }
    Ok(out)
}

/// Forward scalar CSR sparse matrix-vector product `y = A * x`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn csr_spmv_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
) -> Result<(), SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "csr_spmv_f64",
    )?;
    if x.len() != csr.n_cols() || y.len() != csr.n_rows() {
        return Err(SolverErr::InvalidInput(
            "csr_spmv_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_f64(values, "csr_spmv_f64")?;
    ensure_all_finite_f64(x, "csr_spmv_f64")?;

    let cols = csr.indices();
    for (r, yr) in y.iter_mut().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        let mut acc = 0.0_f64;
        for (&col_u32, &val) in cols[start..end].iter().zip(&values[start..end]) {
            let c = crate::cast::u32_to_usize(col_u32);
            acc += val * x[c];
        }
        if !acc.is_finite() {
            return Err(SolverErr::InvalidInput(
                "csr_spmv_f64: non-finite output encountered".to_string(),
            ));
        }
        *yr = acc;
    }
    Ok(())
}

/// Adjoint scalar CSR sparse matrix-vector product `x_adj = A^T * y_adj`.
///
/// Computed directly via row scatter (`x_adj[col] += A[r, col] * y_adj[r]`) without
/// materializing `A^T`. Overwrites `x_adj` completely (zero-initialized internally).
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn csr_spmv_adjoint_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[f64],
    y_adj: &[f64],
    x_adj: &mut [f64],
) -> Result<(), SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "csr_spmv_adjoint_f64",
    )?;
    if y_adj.len() != csr.n_rows() || x_adj.len() != csr.n_cols() {
        return Err(SolverErr::InvalidInput(
            "csr_spmv_adjoint_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_f64(values, "csr_spmv_adjoint_f64")?;
    ensure_all_finite_f64(y_adj, "csr_spmv_adjoint_f64")?;

    x_adj.fill(0.0);
    let cols = csr.indices();
    for (r, &yr) in y_adj.iter().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        for (&col_u32, &val) in cols[start..end].iter().zip(&values[start..end]) {
            let c = crate::cast::u32_to_usize(col_u32);
            x_adj[c] += val * yr;
        }
    }
    ensure_all_finite_f64(x_adj, "csr_spmv_adjoint_f64")?;
    Ok(())
}

/// Vector-Jacobian product for `y = A(values) * x`, returning `(dx, dvalues)` where
/// `dx = A^T * dy` and `dvalues[k] = dy[row_k] * x[col_k]`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn csr_spmv_vjp_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[f64],
    x: &[f64],
    dy: &[f64],
) -> Result<CsrVjp, SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "csr_spmv_vjp_f64",
    )?;
    if x.len() != csr.n_cols() || dy.len() != csr.n_rows() {
        return Err(SolverErr::InvalidInput(
            "csr_spmv_vjp_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_f64(values, "csr_spmv_vjp_f64")?;
    ensure_all_finite_f64(x, "csr_spmv_vjp_f64")?;
    ensure_all_finite_f64(dy, "csr_spmv_vjp_f64")?;

    let cols = csr.indices();
    let mut dx = std::vec![0.0_f64; csr.n_cols()];
    let mut dvalues = std::vec![0.0_f64; values.len()];
    for (r, &dyr) in dy.iter().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        for ((&col_u32, &val), dval) in cols[start..end]
            .iter()
            .zip(&values[start..end])
            .zip(&mut dvalues[start..end])
        {
            let c = crate::cast::u32_to_usize(col_u32);
            dx[c] += val * dyr;
            *dval = dyr * x[c];
        }
    }
    ensure_all_finite_f64(&dx, "csr_spmv_vjp_f64")?;
    ensure_all_finite_f64(&dvalues, "csr_spmv_vjp_f64")?;
    Ok((dx, dvalues))
}

/// Transposes a `2x2` row-major BSR matrix, returning `(t_indptr, t_indices, t_values, perm)`
/// with every gathered block transposed via [`transpose_block2x2_f64`].
///
/// # Errors
/// Returns `SolverErr::InvalidInput` if dimensions exceed `u32::MAX - 1`, `values` length
/// mismatches `indices`, or the source pattern fails CSR or transpose validation.
#[cfg(not(creusot))]
pub fn bsr2x2_transpose_pattern_and_values(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[[f64; 4]],
) -> Result<Bsr2x2TransposeParts, SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "bsr2x2_transpose_pattern_and_values",
    )?;
    let (t_indptr, t_indices, perm) = csr_transpose_pattern_and_perm(
        csr.n_rows(),
        csr.n_cols(),
        csr.indptr(),
        csr.indices(),
    )?;
    let mut t_values = Vec::with_capacity(perm.len());
    for &src in &perm {
        let blk = *values.get(src).ok_or_else(|| {
            SolverErr::InvalidInput(
                "bsr2x2_transpose_pattern_and_values: permutation index out of bounds"
                    .to_string(),
            )
        })?;
        t_values.push(transpose_block2x2_f64(blk));
    }
    Ok((t_indptr, t_indices, t_values, perm))
}

/// Forward `2x2` row-major BSR sparse matrix-vector product `y = A * x`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn bsr2x2_spmv_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[[f64; 4]],
    x: &[[f64; 2]],
    y: &mut [[f64; 2]],
) -> Result<(), SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "bsr2x2_spmv_f64",
    )?;
    if x.len() != csr.n_cols() || y.len() != csr.n_rows() {
        return Err(SolverErr::InvalidInput(
            "bsr2x2_spmv_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_blocks(values, "bsr2x2_spmv_f64")?;
    ensure_all_finite_blocks(x, "bsr2x2_spmv_f64")?;

    let cols = csr.indices();
    for (r, yr) in y.iter_mut().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        let mut a0 = 0.0_f64;
        let mut a1 = 0.0_f64;
        for (&col_u32, &b) in cols[start..end].iter().zip(&values[start..end]) {
            let c = crate::cast::u32_to_usize(col_u32);
            let xc = x[c];
            a0 += b[0] * xc[0] + b[1] * xc[1];
            a1 += b[2] * xc[0] + b[3] * xc[1];
        }
        if !a0.is_finite() || !a1.is_finite() {
            return Err(SolverErr::InvalidInput(
                "bsr2x2_spmv_f64: non-finite output encountered".to_string(),
            ));
        }
        *yr = [a0, a1];
    }
    Ok(())
}

/// Adjoint `2x2` row-major BSR sparse matrix-vector product `x_adj = A^T * y_adj`.
///
/// Computed directly via row scatter using transposed `2x2` block contractions without
/// materializing `A^T`. Overwrites `x_adj` completely (zero-initialized internally).
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn bsr2x2_spmv_adjoint_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[[f64; 4]],
    y_adj: &[[f64; 2]],
    x_adj: &mut [[f64; 2]],
) -> Result<(), SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "bsr2x2_spmv_adjoint_f64",
    )?;
    if y_adj.len() != csr.n_rows() || x_adj.len() != csr.n_cols() {
        return Err(SolverErr::InvalidInput(
            "bsr2x2_spmv_adjoint_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_blocks(values, "bsr2x2_spmv_adjoint_f64")?;
    ensure_all_finite_blocks(y_adj, "bsr2x2_spmv_adjoint_f64")?;

    x_adj.fill([0.0, 0.0]);
    let cols = csr.indices();
    for (r, &yr) in y_adj.iter().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        for (&col_u32, &b) in cols[start..end].iter().zip(&values[start..end]) {
            let c = crate::cast::u32_to_usize(col_u32);
            x_adj[c][0] += b[0] * yr[0] + b[2] * yr[1];
            x_adj[c][1] += b[1] * yr[0] + b[3] * yr[1];
        }
    }
    ensure_all_finite_blocks(x_adj, "bsr2x2_spmv_adjoint_f64")?;
    Ok(())
}

/// Vector-Jacobian product for `2x2` row-major BSR `SpMV` `y = A(values) * x`, returning
/// `(dx, dvalues)` where `dx = A^T * dy` and `dvalues[k] = outer(dy[row_k], x[col_k])`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn bsr2x2_spmv_vjp_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    values: &[[f64; 4]],
    x: &[[f64; 2]],
    dy: &[[f64; 2]],
) -> Result<Bsr2x2Vjp, SolverErr> {
    let csr = check_csr_and_values(
        n_rows,
        n_cols,
        indptr,
        indices,
        values.len(),
        "bsr2x2_spmv_vjp_f64",
    )?;
    if x.len() != csr.n_cols() || dy.len() != csr.n_rows() {
        return Err(SolverErr::InvalidInput(
            "bsr2x2_spmv_vjp_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_blocks(values, "bsr2x2_spmv_vjp_f64")?;
    ensure_all_finite_blocks(x, "bsr2x2_spmv_vjp_f64")?;
    ensure_all_finite_blocks(dy, "bsr2x2_spmv_vjp_f64")?;

    let cols = csr.indices();
    let mut dx = std::vec![[0.0_f64; 2]; csr.n_cols()];
    let mut dvalues = std::vec![[0.0_f64; 4]; values.len()];
    for (r, &dyr) in dy.iter().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        for ((&col_u32, &b), dval) in cols[start..end]
            .iter()
            .zip(&values[start..end])
            .zip(&mut dvalues[start..end])
        {
            let c = crate::cast::u32_to_usize(col_u32);
            let xc = x[c];
            dx[c][0] += b[0] * dyr[0] + b[2] * dyr[1];
            dx[c][1] += b[1] * dyr[0] + b[3] * dyr[1];
            *dval = [
                dyr[0] * xc[0],
                dyr[0] * xc[1],
                dyr[1] * xc[0],
                dyr[1] * xc[1],
            ];
        }
    }
    ensure_all_finite_blocks(&dx, "bsr2x2_spmv_vjp_f64")?;
    ensure_all_finite_blocks(&dvalues, "bsr2x2_spmv_vjp_f64")?;
    Ok((dx, dvalues))
}

/// Implicit differentiation sensitivity of a scalar objective `J(x)` with respect to the
/// nonzero entries of `A` in `A x = b`, given adjoint solution `lambda` (`A^T lambda = dJ/dx`):
///
/// `dJ / dA_k = -lambda[row_k] * x[col_k]`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on invalid CSR structure, length mismatch, or
/// non-finite inputs/outputs.
#[cfg(not(creusot))]
pub fn implicit_linear_solve_adjoint_vjp_f64(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
    x: &[f64],
    lambda: &[f64],
) -> Result<Vec<f64>, SolverErr> {
    let csr = ValidatedCsr::new(n_rows, n_cols, indptr, indices).ok_or_else(|| {
        SolverErr::InvalidInput(
            "implicit_linear_solve_adjoint_vjp_f64: invalid CSR sparsity pattern"
                .to_string(),
        )
    })?;
    if x.len() != csr.n_cols() || lambda.len() != csr.n_rows() {
        return Err(SolverErr::InvalidInput(
            "implicit_linear_solve_adjoint_vjp_f64: vector length mismatch".to_string(),
        ));
    }
    ensure_all_finite_f64(x, "implicit_linear_solve_adjoint_vjp_f64")?;
    ensure_all_finite_f64(lambda, "implicit_linear_solve_adjoint_vjp_f64")?;

    let cols = csr.indices();
    let mut grad = std::vec![0.0_f64; csr.nnz()];
    for (r, &lam_r) in lambda.iter().enumerate().take(csr.n_rows()) {
        let (start, end) = csr.row_range(r);
        for (&col_u32, g_slot) in cols[start..end].iter().zip(&mut grad[start..end]) {
            let c = crate::cast::u32_to_usize(col_u32);
            *g_slot = -lam_r * x[c];
        }
    }
    ensure_all_finite_f64(&grad, "implicit_linear_solve_adjoint_vjp_f64")?;
    Ok(grad)
}

// - kani harnesses section                                                           - //

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    /// Verifies `build_csr_transpose_pattern` produces a valid bijective CSR transpose
    /// for symbolic 2x3 matrices with up to 3 nonzeros.
    #[kani::proof]
    #[kani::unwind(6)]
    fn check_csr_transpose_bijectivity_kani() {
        let c0: u32 = kani::any();
        let c1: u32 = kani::any();
        let c2: u32 = kani::any();
        kani::assume(c0 < 3 && c1 < 3 && c2 < 3);
        let indptr = [0_u32, 2, 3];
        let indices = [c0, c1, c2];
        let res = build_csr_transpose_pattern(2, 3, &indptr, &indices);
        if c0 == c1 {
            // Duplicate column in row 0 must be rejected by C7 validator.
            assert!(res.is_none());
        } else {
            let Some((t_ptr, t_idx, perm)) = res else {
                kani::assert(false, "duplicate-free CSR transpose must succeed");
                return;
            };
            assert_eq!(t_ptr.len(), 4);
            assert_eq!(t_idx.len(), 3);
            assert_eq!(perm.len(), 3);
            assert_eq!(t_ptr[0], 0);
            assert_eq!(t_ptr[3], 3);
            assert!(perm[0] < 3 && perm[1] < 3 && perm[2] < 3);
            assert!(perm[0] != perm[1] && perm[0] != perm[2] && perm[1] != perm[2]);
            // Verify every transposed slot maps back to the right column and row.
            for c in 0..3_usize {
                let s = crate::cast::u32_to_usize(t_ptr[c]);
                let e = crate::cast::u32_to_usize(t_ptr[c + 1]);
                for kt in s..e {
                    let k = perm[kt];
                    assert_eq!(crate::cast::u32_to_usize(indices[k]), c);
                    let r = crate::cast::u32_to_usize(t_idx[kt]);
                    assert!(k >= crate::cast::u32_to_usize(indptr[r]));
                    assert!(k < crate::cast::u32_to_usize(indptr[r + 1]));
                }
            }
        }
    }

    /// Verifies `bsr2x2_transpose_block` involution and `bsr2x2` transpose permutation
    /// bijectivity on a symbolic 2x2 block matrix with 2 blocks.
    #[kani::proof]
    #[kani::unwind(6)]
    fn check_bsr2x2_transpose_bijectivity_kani() {
        let b: [u32; 4] = [kani::any(), kani::any(), kani::any(), kani::any()];
        let t1 = bsr2x2_transpose_block((b[0], b[1], b[2], b[3]));
        let t2 = bsr2x2_transpose_involution((b[0], b[1], b[2], b[3]));
        assert_eq!(t1, (b[0], b[2], b[1], b[3]));
        assert_eq!(t2, (b[0], b[1], b[2], b[3]));

        let c0: u32 = kani::any();
        let c1: u32 = kani::any();
        kani::assume(c0 < 2 && c1 < 2);
        let indptr = [0_u32, 1, 2];
        let indices = [c0, c1];
        let vals = [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]];
        let Some((t_ptr, t_idx, perm)) =
            build_csr_transpose_pattern(2, 2, &indptr, &indices)
        else {
            kani::assert(false, "1-entry-per-row BSR transpose must succeed");
            return;
        };
        assert_eq!(t_ptr.len(), 3);
        assert_eq!(t_idx.len(), 2);
        assert_eq!(perm.len(), 2);
        assert!(perm[0] < 2 && perm[1] < 2 && perm[0] != perm[1]);
        // Transposing each gathered 2x2 block twice restores the original block.
        let t_blk0 = transpose_block2x2_f64(vals[perm[0]]);
        let t_blk1 = transpose_block2x2_f64(vals[perm[1]]);
        assert_eq!(transpose_block2x2_f64(t_blk0), vals[perm[0]]);
        assert_eq!(transpose_block2x2_f64(t_blk1), vals[perm[1]]);
    }
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    fn dot(a: &[f64], b: &[f64]) -> f64 {
        a.iter().zip(b).map(|(x, y)| x * y).sum()
    }

    fn dot2(a: &[[f64; 2]], b: &[[f64; 2]]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(x, y)| x[0] * y[0] + x[1] * y[1])
            .sum()
    }

    fn solve_dense(n: usize, a_in: &[f64], b_in: &[f64]) -> Vec<f64> {
        let mut a = a_in.to_vec();
        let mut b = b_in.to_vec();
        for i in 0..n {
            let mut piv = i;
            for r in (i + 1)..n {
                if a[r * n + i].abs() > a[piv * n + i].abs() {
                    piv = r;
                }
            }
            if piv != i {
                for c in i..n {
                    a.swap(i * n + c, piv * n + c);
                }
                b.swap(i, piv);
            }
            let d = a[i * n + i];
            for r in (i + 1)..n {
                let f = a[r * n + i] / d;
                for c in i..n {
                    a[r * n + c] -= f * a[i * n + c];
                }
                b[r] -= f * b[i];
            }
        }
        let mut x = std::vec![0.0_f64; n];
        for i in (0..n).rev() {
            let mut s = b[i];
            for c in (i + 1)..n {
                s -= a[i * n + c] * x[c];
            }
            x[i] = s / a[i * n + i];
        }
        x
    }

    #[test]
    fn c58_csr_adjoint_dot_test_and_vjp_fd() -> Result<(), SolverErr> {
        // Rectangular 3x4 sparse matrix
        let n_rows = 3;
        let n_cols = 4;
        let indptr = [0_u32, 2, 5, 7];
        let indices = [0_u32, 3, 1, 2, 3, 0, 2];
        let values = [1.5_f64, -2.0, 3.25, 0.75, -1.25, 2.5, 4.0];
        let x = [0.8_f64, -1.3, 2.1, 0.5];
        let y = [-0.7_f64, 1.9, -0.4];

        let (t_ptr, t_idx, perm) =
            csr_transpose_pattern_and_perm(n_rows, n_cols, &indptr, &indices)?;
        assert!(validate_csr_transpose_perm(
            n_rows, n_cols, &indptr, &indices, &t_ptr, &t_idx, &perm
        ));
        let t_vals = csr_transpose_values(&values, &perm)?;

        let mut ax = std::vec![0.0; n_rows];
        csr_spmv_f64(n_rows, n_cols, &indptr, &indices, &values, &x, &mut ax)?;
        let mut aty = std::vec![0.0; n_cols];
        csr_spmv_adjoint_f64(n_rows, n_cols, &indptr, &indices, &values, &y, &mut aty)?;
        let mut aty_explicit = std::vec![0.0; n_cols];
        csr_spmv_f64(
            n_cols,
            n_rows,
            &t_ptr,
            &t_idx,
            &t_vals,
            &y,
            &mut aty_explicit,
        )?;

        assert!((dot(&ax, &y) - dot(&x, &aty)).abs() < 1.0e-13);
        for (a, b) in aty.iter().zip(&aty_explicit) {
            assert!((a - b).abs() < 1.0e-14);
        }

        // VJP vs central finite differences
        let (dx, dvals) =
            csr_spmv_vjp_f64(n_rows, n_cols, &indptr, &indices, &values, &x, &y)?;
        let eps = 1.0e-4;
        let mut y_plus = std::vec![0.0; n_rows];
        let mut y_minus = std::vec![0.0; n_rows];

        for j in 0..n_cols {
            let mut xp = x;
            let mut xm = x;
            xp[j] += eps;
            xm[j] -= eps;
            csr_spmv_f64(n_rows, n_cols, &indptr, &indices, &values, &xp, &mut y_plus)?;
            csr_spmv_f64(
                n_rows,
                n_cols,
                &indptr,
                &indices,
                &values,
                &xm,
                &mut y_minus,
            )?;
            let fd = (dot(&y, &y_plus) - dot(&y, &y_minus)) / (2.0 * eps);
            assert!(
                (dx[j] - fd).abs() < 1.0e-10,
                "dx[{j}]={} fd={fd} err={}",
                dx[j],
                (dx[j] - fd).abs()
            );
        }
        for k in 0..values.len() {
            let mut vp = values;
            let mut vm = values;
            vp[k] += eps;
            vm[k] -= eps;
            csr_spmv_f64(n_rows, n_cols, &indptr, &indices, &vp, &x, &mut y_plus)?;
            csr_spmv_f64(n_rows, n_cols, &indptr, &indices, &vm, &x, &mut y_minus)?;
            let fd = (dot(&y, &y_plus) - dot(&y, &y_minus)) / (2.0 * eps);
            assert!((dvals[k] - fd).abs() < 1.0e-10);
        }
        Ok(())
    }

    #[test]
    fn c58_bsr2x2_adjoint_dot_test_and_vjp_fd() -> Result<(), SolverErr> {
        let n_rows = 2;
        let n_cols = 3;
        let indptr = [0_u32, 2, 4];
        let indices = [0_u32, 2, 1, 2];
        let values = [
            [1.0_f64, -0.5, 0.25, 2.0],
            [0.75, 1.25, -1.5, 0.5],
            [-2.0, 0.4, 0.8, 1.5],
            [1.1, -0.9, 0.3, -1.2],
        ];
        let x = [[0.5_f64, -1.2], [1.7, 0.3], [-0.4, 2.0]];
        let y = [[1.3_f64, -0.6], [-0.8, 1.4]];

        let (t_ptr, t_idx, t_vals, _perm) = bsr2x2_transpose_pattern_and_values(
            n_rows, n_cols, &indptr, &indices, &values,
        )?;
        let mut ax = std::vec![[0.0; 2]; n_rows];
        bsr2x2_spmv_f64(n_rows, n_cols, &indptr, &indices, &values, &x, &mut ax)?;
        let mut aty = std::vec![[0.0; 2]; n_cols];
        bsr2x2_spmv_adjoint_f64(
            n_rows, n_cols, &indptr, &indices, &values, &y, &mut aty,
        )?;
        let mut aty_exp = std::vec![[0.0; 2]; n_cols];
        bsr2x2_spmv_f64(n_cols, n_rows, &t_ptr, &t_idx, &t_vals, &y, &mut aty_exp)?;

        assert!((dot2(&ax, &y) - dot2(&x, &aty)).abs() < 1.0e-13);
        for (a, b) in aty.iter().zip(&aty_exp) {
            assert!((a[0] - b[0]).abs() < 1.0e-14 && (a[1] - b[1]).abs() < 1.0e-14);
        }

        let (dx, dvals) =
            bsr2x2_spmv_vjp_f64(n_rows, n_cols, &indptr, &indices, &values, &x, &y)?;
        let eps = 1.0e-4;
        let mut yp = std::vec![[0.0; 2]; n_rows];
        let mut ym = std::vec![[0.0; 2]; n_rows];
        for c in 0..n_cols {
            for comp in 0..2 {
                let mut xp = x;
                let mut xm = x;
                xp[c][comp] += eps;
                xm[c][comp] -= eps;
                bsr2x2_spmv_f64(
                    n_rows, n_cols, &indptr, &indices, &values, &xp, &mut yp,
                )?;
                bsr2x2_spmv_f64(
                    n_rows, n_cols, &indptr, &indices, &values, &xm, &mut ym,
                )?;
                let fd = (dot2(&y, &yp) - dot2(&y, &ym)) / (2.0 * eps);
                assert!(
                    (dx[c][comp] - fd).abs() < 1.0e-10,
                    "dx[{c}][{comp}]={} fd={fd} err={}",
                    dx[c][comp],
                    (dx[c][comp] - fd).abs()
                );
            }
        }
        for k in 0..values.len() {
            for comp in 0..4 {
                let mut vp = values;
                let mut vm = values;
                vp[k][comp] += eps;
                vm[k][comp] -= eps;
                bsr2x2_spmv_f64(n_rows, n_cols, &indptr, &indices, &vp, &x, &mut yp)?;
                bsr2x2_spmv_f64(n_rows, n_cols, &indptr, &indices, &vm, &x, &mut ym)?;
                let fd = (dot2(&y, &yp) - dot2(&y, &ym)) / (2.0 * eps);
                assert!((dvals[k][comp] - fd).abs() < 1.0e-10);
            }
        }
        Ok(())
    }

    #[test]
    fn c58_implicit_linear_solve_adjoint_vs_fd() -> Result<(), SolverErr> {
        let n = 3;
        let indptr = [0_u32, 2, 5, 7];
        let indices = [0_u32, 1, 0, 1, 2, 1, 2];
        let values = [4.0_f64, -1.0, -0.5, 3.5, -1.2, -0.8, 2.5];
        let b = [1.2_f64, -0.7, 2.3];
        let w = [0.6_f64, -1.1, 0.4];

        let to_dense = |vals: &[f64]| {
            let mut a = std::vec![0.0_f64; n * n];
            for r in 0..n {
                let start = crate::cast::u32_to_usize(indptr[r]);
                let end = crate::cast::u32_to_usize(indptr[r + 1]);
                for k in start..end {
                    let c = crate::cast::u32_to_usize(indices[k]);
                    a[r * n + c] = vals[k];
                }
            }
            a
        };
        let to_dense_t = |vals: &[f64]| {
            let mut a = std::vec![0.0_f64; n * n];
            for r in 0..n {
                let start = crate::cast::u32_to_usize(indptr[r]);
                let end = crate::cast::u32_to_usize(indptr[r + 1]);
                for k in start..end {
                    let c = crate::cast::u32_to_usize(indices[k]);
                    a[c * n + r] = vals[k];
                }
            }
            a
        };

        let x = solve_dense(n, &to_dense(&values), &b);
        let lambda = solve_dense(n, &to_dense_t(&values), &w);
        let grad =
            implicit_linear_solve_adjoint_vjp_f64(n, n, &indptr, &indices, &x, &lambda)?;

        let eps = 1.0e-6;
        for k in 0..values.len() {
            let mut vp = values;
            let mut vm = values;
            vp[k] += eps;
            vm[k] -= eps;
            let xp = solve_dense(n, &to_dense(&vp), &b);
            let xm = solve_dense(n, &to_dense(&vm), &b);
            let fd = (dot(&w, &xp) - dot(&w, &xm)) / (2.0 * eps);
            assert!((grad[k] - fd).abs() < 1.0e-10);
        }
        Ok(())
    }

    #[test]
    fn c58_build_transpose_pattern_matches_runtime() {
        let indptr = [0_u32, 2, 4];
        let indices = [2_u32, 0, 1, 2];
        let built = build_csr_transpose_pattern(2, 3, &indptr, &indices);
        assert!(built.is_some());
        if let Some((tp, ti, perm)) = built {
            assert_eq!(tp, [0, 1, 2, 4]);
            assert_eq!(ti, [0, 1, 0, 1]);
            assert_eq!(perm, [1, 2, 0, 3]);
        }
        assert_eq!(build_csr_transpose_pattern(1, 2, &[0, 2], &[1, 1]), None);
    }
}
