// SPDX-License-Identifier: MIT

//! Creusot-verified radial pin TDMA elimination (`P5a`) & index safety (`C11`).
//!
//! Single source of truth for `ATOME-SPEC-02` Sec. 5.1 (`Proof P5a`):
//! - Proves over ghost `Real` that under weak diagonal dominance (`b_k >= |a_k| + |c_k|`,
//!   adiabatic bore `a_0 = 0`, outer convective conductance `b_{N_r-1} > |a_{N_r-1}|`, and
//!   strictly negative couplings `a_k < 0, c_k < 0`), every Thomas forward-elimination pivot
//!   remains strictly positive (`b_k' > 0`), requiring no pivoting in steady or transient solves;
//! - Proves TDMA back-substitution index bounds and wraps runtime `f64` Thomas elimination with
//!   explicit finite and pivot-magnitude guards.

#[cfg_attr(
    not(creusot),
    allow(
        unused_imports,
        reason = "Creusot Real type used only under cfg(creusot)"
    )
)]
use creusot_std::logic::real::Real;
use creusot_std::prelude::*;

#[cfg(not(creusot))]
use std::fmt;

#[cfg(not(creusot))]
use crate::units::SolverErr;

// - types section                                                                    - //

mod witness {
    use super::validate_tdma_dims;
    use creusot_std::prelude::*;

    /// Witness token guaranteeing uniform TDMA slice lengths (`n >= 2`).
    ///
    /// Fields are private to this submodule so sibling code in `tdma` cannot forge or
    /// mutate validated slices outside [`ValidatedTdmaSlices::new`].
    #[derive(core::clone::Clone, Copy, Debug)]
    pub struct ValidatedTdmaSlices<'a> {
        a: &'a [f64],
        b: &'a [f64],
        c: &'a [f64],
        d: &'a [f64],
    }

    #[cfg(creusot)]
    impl Invariant for ValidatedTdmaSlices<'_> {
        #[logic(open(self))]
        fn invariant(self) -> bool {
            pearlite! {
                self.b@.len() >= 2
                    && self.a@.len() == self.b@.len()
                    && self.c@.len() == self.b@.len()
                    && self.d@.len() == self.b@.len()
            }
        }
    }

    impl<'a> ValidatedTdmaSlices<'a> {
        /// Logical system dimension (`b@.len()`) for specification contracts.
        #[logic(open(self))]
        #[must_use]
        pub fn len_spec(self) -> Int {
            pearlite! { self.b@.len() }
        }

        /// Logical view of the subdiagonal slice `a`.
        #[logic(open(self))]
        #[must_use]
        pub fn a_spec(self) -> Seq<f64> {
            pearlite! { self.a@ }
        }

        /// Logical view of the diagonal slice `b`.
        #[logic(open(self))]
        #[must_use]
        pub fn b_spec(self) -> Seq<f64> {
            pearlite! { self.b@ }
        }

        /// Logical view of the superdiagonal slice `c`.
        #[logic(open(self))]
        #[must_use]
        pub fn c_spec(self) -> Seq<f64> {
            pearlite! { self.c@ }
        }

        /// Logical view of the RHS slice `d`.
        #[logic(open(self))]
        #[must_use]
        pub fn d_spec(self) -> Seq<f64> {
            pearlite! { self.d@ }
        }

        /// Validates uniform TDMA slice lengths (`n >= 2`) and returns a witness token.
        #[ensures(match result {
            Some(sys) => b@.len() >= 2
                && a@.len() == b@.len()
                && c@.len() == b@.len()
                && d@.len() == b@.len()
                && sys.len_spec() == b@.len()
                && sys.a_spec() == a@
                && sys.b_spec() == b@
                && sys.c_spec() == c@
                && sys.d_spec() == d@,
            None => !(b@.len() >= 2
                && a@.len() == b@.len()
                && c@.len() == b@.len()
                && d@.len() == b@.len()),
        })]
        #[inline]
        #[must_use]
        pub fn new(
            a: &'a [f64],
            b: &'a [f64],
            c: &'a [f64],
            d: &'a [f64],
        ) -> Option<Self> {
            let n = b.len();
            if validate_tdma_dims(n, a.len(), b.len(), c.len(), d.len(), n) {
                Some(Self { a, b, c, d })
            } else {
                None
            }
        }

        /// Returns the validated system length `n >= 2`.
        #[ensures(result@ == self.len_spec())]
        #[ensures(result@ >= 2)]
        #[inline]
        #[must_use]
        pub fn len(&self) -> usize {
            self.b.len()
        }

        /// Returns `false` because every validated TDMA system has `len() >= 2`.
        #[ensures(!result)]
        #[inline]
        #[must_use]
        pub fn is_empty(&self) -> bool {
            false
        }

        /// Returns the validated subdiagonal slice `a` (`len() == self.len()`).
        #[ensures(result@ == self.a_spec())]
        #[ensures(result@.len() == self.len_spec())]
        #[inline]
        #[must_use]
        pub fn a(&self) -> &'a [f64] {
            self.a
        }

        /// Returns the validated diagonal slice `b` (`len() == self.len()`).
        #[ensures(result@ == self.b_spec())]
        #[ensures(result@.len() == self.len_spec())]
        #[inline]
        #[must_use]
        pub fn b(&self) -> &'a [f64] {
            self.b
        }

        /// Returns the validated superdiagonal slice `c` (`len() == self.len()`).
        #[ensures(result@ == self.c_spec())]
        #[ensures(result@.len() == self.len_spec())]
        #[inline]
        #[must_use]
        pub fn c(&self) -> &'a [f64] {
            self.c
        }

        /// Returns the validated RHS slice `d` (`len() == self.len()`).
        #[ensures(result@ == self.d_spec())]
        #[ensures(result@.len() == self.len_spec())]
        #[inline]
        #[must_use]
        pub fn d(&self) -> &'a [f64] {
            self.d
        }
    }
}

pub use witness::ValidatedTdmaSlices;

/// Opaque floating-point predicate contract for Creusot-verified TDMA control flow.
///
/// `creusot-std 0.16.0` does not expose `to_bits`, `from_bits`, `F64Logic`, or `is_finite`
/// for `f64`. Abstracting finiteness and pivot-magnitude checks behind this trait allows
/// [`solve_tdma_core`] to be verified in Creusot with zero `#[trusted]` attributes and zero
/// `unsafe` blocks, while runtime callers instantiate it with an `#[inline(always)]` ZST.
pub trait TdmaFloatOps {
    /// Returns `true` when `x` is finite (neither NaN nor infinite).
    fn is_finite(x: f64) -> bool;

    /// Returns `true` when `x` is finite and strictly exceeds the pivot threshold.
    fn is_valid_pivot(x: f64) -> bool;
}

/// Fail-closed error returned by the Creusot-verified solver core [`solve_tdma_core`].
#[derive(core::clone::Clone, Copy, Debug)]
#[cfg_attr(not(creusot), derive(core::cmp::Eq, core::cmp::PartialEq))]
pub enum TdmaCoreErr {
    /// Output slice `x` length does not match `sys.len()`.
    OutputLenMismatch,
    /// Workspace slice `c_prime` or `d_prime` is shorter than `sys.len()`.
    WorkspaceTooSmall,
    /// At least one input coefficient or RHS entry at row `row` is non-finite.
    NonFiniteInput {
        /// Row index where a non-finite coefficient or RHS entry was found.
        row: usize,
    },
    /// Elimination pivot at row `row` is non-finite or below the pivot threshold.
    BadPivot {
        /// Row index where the invalid pivot occurred.
        row: usize,
    },
    /// Forward elimination produced a non-finite entry at row `row`.
    ForwardOverflow {
        /// Row index where forward elimination overflowed or produced NaN.
        row: usize,
    },
    /// Back-substitution produced a non-finite solution value at row `row`.
    BackSubOverflow {
        /// Row index where back-substitution produced a non-finite value.
        row: usize,
    },
}

#[cfg(not(creusot))]
impl fmt::Display for TdmaCoreErr {
    // required functions
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutputLenMismatch => write!(f, "TDMA output length mismatch"),
            Self::WorkspaceTooSmall => write!(f, "TDMA workspace too small"),
            Self::NonFiniteInput { row } => {
                write!(f, "TDMA non-finite input at row {row}")
            }
            Self::BadPivot { row } => {
                write!(f, "TDMA invalid or singular pivot at row {row}")
            }
            Self::ForwardOverflow { row } => {
                write!(f, "TDMA forward-elimination overflow at row {row}")
            }
            Self::BackSubOverflow { row } => {
                write!(f, "TDMA back-substitution overflow at row {row}")
            }
        }
    }
}

#[cfg(not(creusot))]
impl std::error::Error for TdmaCoreErr {
    // empty impl
}

/// Zero-sized native `f64` implementation of [`TdmaFloatOps`] for runtime execution.
#[cfg(not(creusot))]
struct NativeTdmaF64;

#[cfg(not(creusot))]
#[allow(
    clippy::inline_always,
    reason = "zero-cost native f64 predicate specialization for hot TDMA inner loop"
)]
impl TdmaFloatOps for NativeTdmaF64 {
    #[inline(always)]
    fn is_finite(x: f64) -> bool {
        x.is_finite()
    }

    #[inline(always)]
    fn is_valid_pivot(x: f64) -> bool {
        x.is_finite() && x.abs() > TDMA_PIVOT_EPS
    }
}

// - constants section                                                                - //

/// Minimum pivot magnitude permitted in runtime `f64` Thomas elimination.
#[cfg(not(creusot))]
pub const TDMA_PIVOT_EPS: f64 = 1.0e-30;

// - functions section                                                                - //

/// Ghost `Real` specification of `Proof P5a` radial pin tridiagonal matrix hypotheses.
#[logic(open)]
pub fn tdma_p5a_valid(a: Seq<Real>, b: Seq<Real>, c: Seq<Real>) -> bool {
    pearlite! {
        let n = a.len();
        n >= 2
            && b.len() == n
            && c.len() == n
            && a[0] == Real::zero()
            && c[n - 1] == Real::zero()
            && (forall<k: Int> 1 <= k && k < n ==> a[k] < Real::zero())
            && (forall<k: Int> 0 <= k && k < n - 1 ==> c[k] < Real::zero())
            && (forall<k: Int> 0 <= k && k < n - 1 ==> b[k] >= -a[k] - c[k])
            && b[n - 1] > -a[n - 1]
    }
}

/// Exact Thomas forward-elimination pivot `b_k'` defined recursively in `Real`.
#[logic(open)]
#[variant(k)]
pub fn tdma_pivot(a: Seq<Real>, b: Seq<Real>, c: Seq<Real>, k: Int) -> Real {
    pearlite! {
        if k <= 0 {
            b[0]
        } else {
            b[k] - (a[k] * c[k - 1]) / tdma_pivot(a, b, c, k - 1)
        }
    }
}

/// Elementary inequality helper for `Real`: if `x > 0`, `y > 0`, and `z >= y`, then `(x * y) / z <= x`.
#[logic]
#[requires(x > Real::zero() && y > Real::zero() && z >= y)]
#[ensures((x * y) / z <= x)]
fn lemma_pos_mul_div_le(x: Real, y: Real, z: Real) {}

/// Inductive `Proof P5a`: for every `k in [0, n)`, `b_k' >= -c_k > 0` for `k < n - 1`, and
/// `b_{n-1}' >= b_{n-1} + a_{n-1} > 0` at the outer convective surface.
#[logic]
#[variant(k)]
#[requires(tdma_p5a_valid(a, b, c))]
#[requires(0 <= k && k < a.len())]
#[ensures(tdma_pivot(a, b, c, k) > Real::zero())]
#[ensures(k < a.len() - 1 ==> tdma_pivot(a, b, c, k) >= -c[k])]
#[ensures(k == a.len() - 1 ==> tdma_pivot(a, b, c, k) >= b[k] + a[k])]
pub fn tdma_p5a_pivot_bound(a: Seq<Real>, b: Seq<Real>, c: Seq<Real>, k: Int) {
    if k > 0 {
        tdma_p5a_pivot_bound(a, b, c, k - 1);
        lemma_pos_mul_div_le(-a[k], -c[k - 1], tdma_pivot(a, b, c, k - 1));
    }
}

/// Corollary of `Proof P5a`: every forward-elimination pivot `0 <= k < n` is strictly positive.
#[logic]
#[requires(tdma_p5a_valid(a, b, c))]
#[requires(0 <= k && k < a.len())]
#[ensures(tdma_pivot(a, b, c, k) > Real::zero())]
pub fn tdma_p5a_all_pivots_positive(a: Seq<Real>, b: Seq<Real>, c: Seq<Real>, k: Int) {
    tdma_p5a_pivot_bound(a, b, c, k);
}

/// Validates uniform TDMA vector lengths (`n >= 2`) for zero-panic indexing.
#[ensures(result == (n@ >= 2
    && a_len@ == n@
    && b_len@ == n@
    && c_len@ == n@
    && d_len@ == n@
    && x_len@ == n@))]
#[inline]
#[must_use]
pub fn validate_tdma_dims(
    n: usize,
    a_len: usize,
    b_len: usize,
    c_len: usize,
    d_len: usize,
    x_len: usize,
) -> bool {
    n >= 2 && a_len == n && b_len == n && c_len == n && d_len == n && x_len == n
}

/// Validates solution/workspace lengths against a [`ValidatedTdmaSlices`] witness.
#[ensures(match result {
    Some(n) => n@ == sys.len_spec()
        && n@ >= 2
        && x_len@ == n@
        && cp_len@ >= n@
        && dp_len@ >= n@,
    None => !(x_len@ == sys.len_spec()
        && cp_len@ >= sys.len_spec()
        && dp_len@ >= sys.len_spec()),
})]
#[inline]
#[must_use]
pub fn validate_tdma_work_len(
    sys: ValidatedTdmaSlices<'_>,
    x_len: usize,
    cp_len: usize,
    dp_len: usize,
) -> Option<usize> {
    let n = sys.len();
    if x_len == n && cp_len >= n && dp_len >= n {
        Some(n)
    } else {
        None
    }
}

/// Maps back-substitution step `step in [0, n - 1)` to `(i, i + 1)` with `i = n - 2 - step`.
#[requires(n@ >= 2 && step@ < n@ - 1)]
#[ensures(result.0@ == n@ - 2 - step@)]
#[ensures(result.1@ == result.0@ + 1 && result.1@ < n@)]
#[inline]
#[must_use]
pub fn tdma_backsub_index(step: usize, n: usize) -> (usize, usize) {
    let i = n - 2 - step;
    (i, i + 1)
}

/// Builds a [`SolverErr::InvalidInput`] error, avoiding formatting closures under `kani`.
#[cfg(not(creusot))]
fn tdma_invalid(msg: impl FnOnce() -> String) -> SolverErr {
    #[cfg(kani)]
    {
        let _ = msg;
        SolverErr::InvalidInput(
            "invalid TDMA system dimensions or non-finite inputs".to_string(),
        )
    }
    #[cfg(not(kani))]
    {
        SolverErr::InvalidInput(msg())
    }
}

/// Builds a [`SolverErr::NonConverged`] error, avoiding formatting closures under `kani`.
#[cfg(not(creusot))]
fn tdma_nonconv(msg: impl FnOnce() -> String) -> SolverErr {
    #[cfg(kani)]
    {
        let _ = msg;
        SolverErr::NonConverged("TDMA pivot near zero or non-finite".to_string())
    }
    #[cfg(not(kani))]
    {
        SolverErr::NonConverged(msg())
    }
}

/// Creusot-verified Thomas (TDMA) core over a [`ValidatedTdmaSlices`] witness and opaque
/// floating-point predicates [`TdmaFloatOps`].
///
/// Proves termination across all three loops (input finiteness sweep, forward elimination,
/// and back-substitution), panic-free in-bounds indexing, length preservation of `x`,
/// `c_prime`, and `d_prime`, and fail-closed `Err` reporting with in-bounds row indices.
///
/// # Errors
/// Returns [`TdmaCoreErr`] on output/workspace mismatch, non-finite input, invalid pivot,
/// or non-finite intermediate/solution values.
#[ensures(match result {
    Ok(()) => x@.len() == sys.len_spec()
        && c_prime@.len() >= sys.len_spec()
        && d_prime@.len() >= sys.len_spec(),
    Err(TdmaCoreErr::OutputLenMismatch) => x@.len() != sys.len_spec(),
    Err(TdmaCoreErr::WorkspaceTooSmall) => x@.len() == sys.len_spec()
        && (c_prime@.len() < sys.len_spec() || d_prime@.len() < sys.len_spec()),
    Err(TdmaCoreErr::NonFiniteInput { row }) => x@.len() == sys.len_spec()
        && c_prime@.len() >= sys.len_spec()
        && d_prime@.len() >= sys.len_spec()
        && row@ < sys.len_spec(),
    Err(TdmaCoreErr::BadPivot { row }) => x@.len() == sys.len_spec()
        && c_prime@.len() >= sys.len_spec()
        && d_prime@.len() >= sys.len_spec()
        && row@ < sys.len_spec(),
    Err(TdmaCoreErr::ForwardOverflow { row }) => x@.len() == sys.len_spec()
        && c_prime@.len() >= sys.len_spec()
        && d_prime@.len() >= sys.len_spec()
        && row@ < sys.len_spec(),
    Err(TdmaCoreErr::BackSubOverflow { row }) => x@.len() == sys.len_spec()
        && c_prime@.len() >= sys.len_spec()
        && d_prime@.len() >= sys.len_spec()
        && row@ < sys.len_spec(),
})]
#[ensures((^x)@.len() == x@.len())]
#[ensures((^c_prime)@.len() == c_prime@.len())]
#[ensures((^d_prime)@.len() == d_prime@.len())]
#[inline]
pub fn solve_tdma_core<F: TdmaFloatOps>(
    sys: ValidatedTdmaSlices<'_>,
    x: &mut [f64],
    c_prime: &mut [f64],
    d_prime: &mut [f64],
) -> Result<(), TdmaCoreErr> {
    let Some(n) = validate_tdma_work_len(sys, x.len(), c_prime.len(), d_prime.len())
    else {
        if x.len() != sys.len() {
            return Err(TdmaCoreErr::OutputLenMismatch);
        }
        return Err(TdmaCoreErr::WorkspaceTooSmall);
    };
    let a = sys.a();
    let b = sys.b();
    let c = sys.c();
    let d = sys.d();
    let cp = &mut c_prime[..n];
    let dp = &mut d_prime[..n];

    // Single fused pass over all four coefficient/RHS slices avoids four separate sweeps.
    let mut k: usize = 0;
    #[invariant(k@ <= n@)]
    #[variant(n@ - k@)]
    while k < n {
        if !F::is_finite(a[k])
            || !F::is_finite(b[k])
            || !F::is_finite(c[k])
            || !F::is_finite(d[k])
        {
            return Err(TdmaCoreErr::NonFiniteInput { row: k });
        }
        k += 1;
    }

    let b0 = b[0];
    if !F::is_valid_pivot(b0) {
        return Err(TdmaCoreErr::BadPivot { row: 0 });
    }
    let inv_b0 = 1.0 / b0;
    let mut prev_cp = c[0] * inv_b0;
    let mut prev_dp = d[0] * inv_b0;
    if !F::is_finite(prev_cp) || !F::is_finite(prev_dp) {
        return Err(TdmaCoreErr::ForwardOverflow { row: 0 });
    }
    cp[0] = prev_cp;
    dp[0] = prev_dp;

    let last = n - 1;
    let mut k: usize = 1;
    #[invariant(1 <= k@ && k@ <= last@)]
    #[invariant(cp@.len() == n@ && dp@.len() == n@)]
    #[variant(last@ - k@)]
    while k < last {
        let ak = a[k];
        let denom = b[k] - ak * prev_cp;
        if !F::is_valid_pivot(denom) {
            return Err(TdmaCoreErr::BadPivot { row: k });
        }
        // One reciprocal replaces two floating-point divisions per elimination row.
        let inv_denom = 1.0 / denom;
        let cp_k = c[k] * inv_denom;
        let dp_k = (d[k] - ak * prev_dp) * inv_denom;
        if !F::is_finite(cp_k) || !F::is_finite(dp_k) {
            return Err(TdmaCoreErr::ForwardOverflow { row: k });
        }
        cp[k] = cp_k;
        dp[k] = dp_k;
        prev_cp = cp_k;
        prev_dp = dp_k;
        k += 1;
    }

    let denom_last = b[last] - a[last] * prev_cp;
    if !F::is_valid_pivot(denom_last) {
        return Err(TdmaCoreErr::BadPivot { row: last });
    }
    cp[last] = 0.0;
    let mut next_x = (d[last] - a[last] * prev_dp) / denom_last;
    if !F::is_finite(next_x) {
        return Err(TdmaCoreErr::ForwardOverflow { row: last });
    }
    dp[last] = next_x;
    x[last] = next_x;

    let mut step: usize = 0;
    #[invariant(step@ <= last@)]
    #[invariant(x@.len() == n@)]
    #[variant(last@ - step@)]
    while step < last {
        let (i, _) = tdma_backsub_index(step, n);
        let xi = dp[i] - cp[i] * next_x;
        if !F::is_finite(xi) {
            return Err(TdmaCoreErr::BackSubOverflow { row: i });
        }
        x[i] = xi;
        next_x = xi;
        step += 1;
    }

    Ok(())
}

/// Validates lengths and finiteness for all 4 lanes of a batched TDMA solve.
#[cfg(not(creusot))]
fn validate_batch4_inputs(
    a: &[[f64; 4]],
    b: &[[f64; 4]],
    c: &[[f64; 4]],
    d: &[[f64; 4]],
    x_len: usize,
    cp_len: usize,
    dp_len: usize,
) -> Result<usize, SolverErr> {
    let n = a.len();
    if n < 2
        || b.len() != n
        || c.len() != n
        || d.len() != n
        || x_len != n
        || cp_len < n
        || dp_len < n
    {
        return Err(tdma_invalid(|| {
            format!(
                "TDMA batch4 requires equal lengths >= 2 (n={n}, b={}, c={}, d={}, x={x_len}, cp={cp_len}, dp={dp_len})",
                b.len(),
                c.len(),
                d.len()
            )
        }));
    }
    for k in 0..n {
        for lane in 0..4 {
            if !a[k][lane].is_finite()
                || !b[k][lane].is_finite()
                || !c[k][lane].is_finite()
                || !d[k][lane].is_finite()
            {
                return Err(tdma_invalid(|| {
                    format!("TDMA batch4 non-finite input at row {k} lane {lane}")
                }));
            }
        }
    }
    Ok(n)
}

/// Solves 4 independent tridiagonal systems simultaneously using packed
/// `[f64; 4]` lanes so LLVM auto-vectorizes across lanes and breaks the scalar
/// Thomas forward/back-substitution latency chain (`solve_tdma_core` untouched).
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on length/workspace mismatch or non-finite
/// inputs, or `SolverErr::NonConverged` if any lane encounters a pivot
/// `<= TDMA_PIVOT_EPS` or a non-finite intermediate/solution entry.
#[cfg(not(creusot))]
pub fn solve_tdma_batch4_f64(
    a: &[[f64; 4]],
    b: &[[f64; 4]],
    c: &[[f64; 4]],
    d: &[[f64; 4]],
    x: &mut [[f64; 4]],
    c_prime: &mut [[f64; 4]],
    d_prime: &mut [[f64; 4]],
) -> Result<(), SolverErr> {
    let n = validate_batch4_inputs(a, b, c, d, x.len(), c_prime.len(), d_prime.len())?;

    let mut prev_cp = [0.0_f64; 4];
    let mut prev_dp = [0.0_f64; 4];
    for lane in 0..4 {
        let b0 = b[0][lane];
        if !NativeTdmaF64::is_valid_pivot(b0) {
            return Err(tdma_nonconv(|| {
                format!("TDMA batch4 singular pivot at row 0 lane {lane}: b0={b0}")
            }));
        }
        let inv_b0 = 1.0 / b0;
        let cp0 = c[0][lane] * inv_b0;
        let dp0 = d[0][lane] * inv_b0;
        if !cp0.is_finite() || !dp0.is_finite() {
            return Err(tdma_nonconv(|| {
                format!("TDMA batch4 overflow at row 0 lane {lane}")
            }));
        }
        prev_cp[lane] = cp0;
        prev_dp[lane] = dp0;
    }
    c_prime[0] = prev_cp;
    d_prime[0] = prev_dp;

    let last = n - 1;
    for k in 1..last {
        let mut cur_cp = [0.0_f64; 4];
        let mut cur_dp = [0.0_f64; 4];
        for lane in 0..4 {
            let ak = a[k][lane];
            let denom = b[k][lane] - ak * prev_cp[lane];
            if !NativeTdmaF64::is_valid_pivot(denom) {
                return Err(tdma_nonconv(|| {
                    format!(
                        "TDMA batch4 singular pivot at row {k} lane {lane}: denom={denom}"
                    )
                }));
            }
            let inv_denom = 1.0 / denom;
            let cp_k = c[k][lane] * inv_denom;
            let dp_k = (d[k][lane] - ak * prev_dp[lane]) * inv_denom;
            if !cp_k.is_finite() || !dp_k.is_finite() {
                return Err(tdma_nonconv(|| {
                    format!("TDMA batch4 forward overflow at row {k} lane {lane}")
                }));
            }
            cur_cp[lane] = cp_k;
            cur_dp[lane] = dp_k;
        }
        c_prime[k] = cur_cp;
        d_prime[k] = cur_dp;
        prev_cp = cur_cp;
        prev_dp = cur_dp;
    }

    let mut next_x = [0.0_f64; 4];
    for lane in 0..4 {
        let denom_last = b[last][lane] - a[last][lane] * prev_cp[lane];
        if !NativeTdmaF64::is_valid_pivot(denom_last) {
            return Err(tdma_nonconv(|| {
                format!(
                    "TDMA batch4 singular pivot at row {last} lane {lane}: denom={denom_last}"
                )
            }));
        }
        let xl = (d[last][lane] - a[last][lane] * prev_dp[lane]) / denom_last;
        if !xl.is_finite() {
            return Err(tdma_nonconv(|| {
                format!("TDMA batch4 overflow at row {last} lane {lane}")
            }));
        }
        next_x[lane] = xl;
    }
    c_prime[last] = [0.0; 4];
    d_prime[last] = next_x;
    x[last] = next_x;

    for i in (0..last).rev() {
        let cpi = c_prime[i];
        let dpi = d_prime[i];
        let mut xi = [0.0_f64; 4];
        for lane in 0..4 {
            let v = dpi[lane] - cpi[lane] * next_x[lane];
            if !v.is_finite() {
                return Err(tdma_nonconv(|| {
                    format!("TDMA batch4 back-sub overflow at row {i} lane {lane}")
                }));
            }
            xi[lane] = v;
        }
        x[i] = xi;
        next_x = xi;
    }
    Ok(())
}

/// Solves a pre-validated tridiagonal system `a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = d[i]`
/// into caller-supplied workspace slices `c_prime` and `d_prime`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on output/workspace mismatch or non-finite inputs, or
/// `SolverErr::NonConverged` if any forward elimination pivot is `<= TDMA_PIVOT_EPS` or overflows.
#[cfg(not(creusot))]
pub fn solve_tdma_validated_f64(
    sys: ValidatedTdmaSlices<'_>,
    x: &mut [f64],
    c_prime: &mut [f64],
    d_prime: &mut [f64],
) -> Result<(), SolverErr> {
    match solve_tdma_core::<NativeTdmaF64>(sys, x, c_prime, d_prime) {
        Ok(()) => Ok(()),
        Err(TdmaCoreErr::OutputLenMismatch) => {
            let n = sys.len();
            Err(tdma_invalid(|| {
                format!(
                    "TDMA requires equal lengths >= 2 (n={n}, a={}, b={}, c={}, d={}, x={})",
                    sys.a().len(),
                    sys.b().len(),
                    sys.c().len(),
                    sys.d().len(),
                    x.len()
                )
            }))
        }
        Err(TdmaCoreErr::WorkspaceTooSmall) => {
            let n = sys.len();
            Err(tdma_invalid(|| {
                format!(
                    "TDMA workspace too small (need {n}, c_prime={}, d_prime={})",
                    c_prime.len(),
                    d_prime.len()
                )
            }))
        }
        Err(TdmaCoreErr::NonFiniteInput { .. }) => Err(tdma_invalid(|| {
            "TDMA inputs contain non-finite coefficient or RHS".to_string()
        })),
        Err(TdmaCoreErr::BadPivot { row: 0 }) => Err(tdma_nonconv(|| {
            format!("TDMA zero/singular pivot at row 0: b0={}", sys.b()[0])
        })),
        Err(TdmaCoreErr::BadPivot { row }) => Err(tdma_nonconv(|| {
            let denom = sys.b()[row] - sys.a()[row] * c_prime[row - 1];
            format!("TDMA singular or non-finite pivot at row {row}: denom={denom}")
        })),
        Err(TdmaCoreErr::ForwardOverflow { row: 0 }) => Err(tdma_nonconv(|| {
            "TDMA non-finite eliminated entry at row 0".to_string()
        })),
        Err(TdmaCoreErr::ForwardOverflow { row }) => Err(tdma_nonconv(|| {
            format!("TDMA overflow during forward elimination at row {row}")
        })),
        Err(TdmaCoreErr::BackSubOverflow { row }) => Err(tdma_nonconv(|| {
            format!("TDMA non-finite solution during back-substitution at row {row}")
        })),
    }
}

/// Solves tridiagonal system `a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = d[i]` using Thomas (TDMA)
/// into caller-supplied workspace slices `c_prime` and `d_prime`.
///
/// # Errors
/// Returns `SolverErr::InvalidInput` on dimension/workspace mismatch or non-finite inputs, or
/// `SolverErr::NonConverged` if any forward elimination pivot is `<= TDMA_PIVOT_EPS` or overflows.
///
/// # Examples
/// ```
/// use atome_kernel::tdma::solve_tdma_f64;
///
/// let (a, b, c, d) = ([0.0, -1.0], [2.0, 2.0], [-1.0, 0.0], [1.0, 1.0]);
/// let (mut x, mut cp, mut dp) = ([0.0; 2], [0.0; 2], [0.0; 2]);
/// solve_tdma_f64(&a, &b, &c, &d, &mut x, &mut cp, &mut dp)?;
/// assert!((x[0] - 1.0).abs() < 1.0e-12 && (x[1] - 1.0).abs() < 1.0e-12);
/// # Ok::<(), atome_kernel::SolverErr>(())
/// ```
#[cfg(not(creusot))]
pub fn solve_tdma_f64(
    a: &[f64],
    b: &[f64],
    c: &[f64],
    d: &[f64],
    x: &mut [f64],
    c_prime: &mut [f64],
    d_prime: &mut [f64],
) -> Result<(), SolverErr> {
    let Some(sys) = ValidatedTdmaSlices::new(a, b, c, d) else {
        let n = b.len();
        return Err(tdma_invalid(|| {
            format!(
                "TDMA requires equal lengths >= 2 (n={n}, a={}, b={}, c={}, d={}, x={})",
                a.len(),
                b.len(),
                c.len(),
                d.len(),
                x.len()
            )
        }));
    };
    solve_tdma_validated_f64(sys, x, c_prime, d_prime)
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    #[test]
    fn validated_tdma_slices_witness_round_trip() {
        let a = [0.0, -1.0, -1.0];
        let b = [2.0, 2.0, 2.0];
        let c = [-1.0, -1.0, 0.0];
        let d = [1.0, 0.0, 1.0];
        let sys = ValidatedTdmaSlices::new(&a, &b, &c, &d).expect("valid slices");
        assert_eq!(sys.len(), 3);
        assert!(!sys.is_empty());
        assert_eq!(sys.a(), &a);
        assert_eq!(sys.b(), &b);
        assert_eq!(sys.c(), &c);
        assert_eq!(sys.d(), &d);
        assert_eq!(validate_tdma_work_len(sys, 3, 3, 4), Some(3));
        assert_eq!(validate_tdma_work_len(sys, 2, 3, 3), None);
        assert_eq!(validate_tdma_work_len(sys, 3, 2, 3), None);
        assert_eq!(validate_tdma_work_len(sys, 3, 3, 2), None);

        let mut x = [0.0; 3];
        let mut cp = [0.0; 3];
        let mut dp = [0.0; 3];
        solve_tdma_validated_f64(sys, &mut x, &mut cp, &mut dp).expect("solve ok");
        assert!((x[0] - 1.0).abs() < 1.0e-12);
        assert!((x[1] - 1.0).abs() < 1.0e-12);
        assert!((x[2] - 1.0).abs() < 1.0e-12);

        assert!(ValidatedTdmaSlices::new(&[0.0], &[2.0], &[0.0], &[1.0]).is_none());
        assert!(ValidatedTdmaSlices::new(&[0.0, -1.0], &b, &c, &d).is_none());
    }

    #[test]
    fn tdma_core_err_display_and_error() {
        let cases = [
            (
                TdmaCoreErr::OutputLenMismatch,
                "TDMA output length mismatch",
            ),
            (TdmaCoreErr::WorkspaceTooSmall, "TDMA workspace too small"),
            (
                TdmaCoreErr::NonFiniteInput { row: 2 },
                "TDMA non-finite input at row 2",
            ),
            (
                TdmaCoreErr::BadPivot { row: 1 },
                "TDMA invalid or singular pivot at row 1",
            ),
            (
                TdmaCoreErr::ForwardOverflow { row: 3 },
                "TDMA forward-elimination overflow at row 3",
            ),
            (
                TdmaCoreErr::BackSubOverflow { row: 0 },
                "TDMA back-substitution overflow at row 0",
            ),
        ];
        for (err, expected) in cases {
            assert_eq!(err.to_string(), expected);
            let dyn_err: &dyn std::error::Error = &err;
            assert!(dyn_err.source().is_none());
        }
    }

    #[test]
    fn batch4_matches_scalar_bitwise_and_fails_closed() {
        let n = 12_usize;
        let mut a4 = std::vec![[0.0_f64; 4]; n];
        let mut b4 = std::vec![[0.0_f64; 4]; n];
        let mut c4 = std::vec![[0.0_f64; 4]; n];
        let mut d4 = std::vec![[0.0_f64; 4]; n];
        for k in 0..n {
            for lane in 0..4 {
                let lf = f64::from(u32::try_from(lane + 1).expect("lane"));
                let kf = f64::from(u32::try_from(k).expect("k"));
                a4[k][lane] = if k == 0 { 0.0 } else { -1.0 - 0.05 * lf };
                b4[k][lane] = 4.0 + 0.25 * lf + 0.01 * kf;
                c4[k][lane] = if k + 1 == n { 0.0 } else { -1.0 - 0.03 * lf };
                d4[k][lane] = 1.0 + 0.1 * lf + 0.05 * kf;
            }
        }
        let mut x4 = std::vec![[0.0_f64; 4]; n];
        let mut cp4 = std::vec![[0.0_f64; 4]; n];
        let mut dp4 = std::vec![[0.0_f64; 4]; n];
        super::solve_tdma_batch4_f64(
            &a4, &b4, &c4, &d4, &mut x4, &mut cp4, &mut dp4,
        )
        .expect("batch4 ok");

        for lane in 0..4 {
            let a: Vec<f64> = a4.iter().map(|v| v[lane]).collect();
            let b: Vec<f64> = b4.iter().map(|v| v[lane]).collect();
            let c: Vec<f64> = c4.iter().map(|v| v[lane]).collect();
            let d: Vec<f64> = d4.iter().map(|v| v[lane]).collect();
            let sys = ValidatedTdmaSlices::new(&a, &b, &c, &d).expect("valid");
            let mut xs = std::vec![0.0_f64; n];
            let mut cps = std::vec![0.0_f64; n];
            let mut dps = std::vec![0.0_f64; n];
            solve_tdma_validated_f64(sys, &mut xs, &mut cps, &mut dps)
                .expect("scalar ok");
            for k in 0..n {
                assert_eq!(x4[k][lane].to_bits(), xs[k].to_bits());
            }
        }

        // Singular pivot in a single lane fails closed.
        b4[0][2] = 0.0;
        assert!(
            super::solve_tdma_batch4_f64(
                &a4, &b4, &c4, &d4, &mut x4, &mut cp4, &mut dp4
            )
            .is_err()
        );
        // NaN input fails closed.
        b4[0][2] = 4.75;
        d4[1][0] = f64::NAN;
        assert!(
            super::solve_tdma_batch4_f64(
                &a4, &b4, &c4, &d4, &mut x4, &mut cp4, &mut dp4
            )
            .is_err()
        );
    }
}
