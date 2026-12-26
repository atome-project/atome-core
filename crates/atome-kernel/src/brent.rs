// SPDX-License-Identifier: MIT

//! Creusot- and Kani-verified bracketed Brent-Dekker root finder (`BrentSearch`).
//!
//! Provides a physics-agnostic 1D scalar root solver combining inverse quadratic
//! interpolation, secant steps, and guaranteed bisection fallback with fail-closed
//! validation on configuration, bracket endpoints, finiteness, and iteration budgets.
//!
//! The discrete bracket/configuration predicates and bisection-step bound are verified
//! with Creusot (`#[cfg(creusot)]`) and Kani (`#[cfg(kani)]`), while the runtime `f64`
//! driver runs under `#[cfg(not(creusot))]` with zero panics and zero `unsafe` code.
//!
//! # Examples
//!
//! ```
//! use atome_kernel::{BrentConfig, BrentSearch, SolverErr};
//!
//! let sol = BrentSearch::solve::<SolverErr, _>(1.0, 2.0, BrentConfig::default(), |x| {
//!     Ok(x * x - 2.0)
//! })?;
//! assert!((sol.root - std::f64::consts::SQRT_2).abs() < 1.0e-12);
//! # Ok::<(), atome_kernel::BrentError>(())
//! ```

#[cfg(not(creusot))]
use std::fmt;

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
use crate::units::SolverErr;

// - constants section                                                                - //

/// Default spatial/parameter tolerance for [`BrentConfig`].
#[cfg(not(creusot))]
pub const BRENT_DEFAULT_X_TOL: f64 = 1.0e-12;

/// Default residual tolerance for [`BrentConfig`].
#[cfg(not(creusot))]
pub const BRENT_DEFAULT_F_TOL: f64 = 1.0e-12;

/// Default maximum iteration count for [`BrentConfig`].
#[cfg(not(creusot))]
pub const BRENT_DEFAULT_MAX_ITER: usize = 100;

/// Maximum number of binary halvings needed for any `u64` interval width.
pub const BRENT_MAX_BISECTION_STEPS: usize = 64;

// - logic specs section                                                              - //

/// Mathematical predicate: two non-zero signs strictly straddle zero.
#[logic(open)]
pub fn brent_sign_change_spec(fa_sign: Int, fb_sign: Int) -> bool {
    pearlite! { (fa_sign < 0 && fb_sign > 0) || (fa_sign > 0 && fb_sign < 0) }
}

/// Mathematical predicate: valid Brent tolerances (`x_tol >= 0`, `f_tol >= 0`, at least
/// one strictly positive).
#[logic(open)]
pub fn brent_tol_valid(x_tol: Real, f_tol: Real) -> bool {
    pearlite! {
        x_tol >= Real::zero()
            && f_tol >= Real::zero()
            && (x_tol > Real::zero() || f_tol > Real::zero())
    }
}

/// Mathematical predicate: valid real search bracket `[a, b]` with valid tolerances.
#[logic(open)]
pub fn brent_bracket_real_valid(a: Real, b: Real, x_tol: Real, f_tol: Real) -> bool {
    pearlite! { a < b && brent_tol_valid(x_tol, f_tol) }
}

/// Proves strict sign change is symmetric under swapping bracket endpoints.
#[logic]
#[ensures(brent_sign_change_spec(fa_sign, fb_sign)
    == brent_sign_change_spec(fb_sign, fa_sign))]
pub fn brent_sign_change_symmetric(fa_sign: Int, fb_sign: Int) {}

/// Proves a strict sign change implies both signs are non-zero and distinct.
#[logic]
#[requires(brent_sign_change_spec(fa_sign, fb_sign))]
#[ensures(fa_sign != 0 && fb_sign != 0 && fa_sign != fb_sign)]
pub fn brent_sign_change_nonzero_distinct(fa_sign: Int, fb_sign: Int) {}

// - verified discrete helpers section                                                - //

/// Returns `true` iff discrete signs `fa_sign` and `fb_sign` strictly straddle zero.
#[ensures(result == brent_sign_change_spec(fa_sign@, fb_sign@))]
#[must_use]
pub fn brent_bracket_has_sign_change(fa_sign: i8, fb_sign: i8) -> bool {
    (fa_sign < 0 && fb_sign > 0) || (fa_sign > 0 && fb_sign < 0)
}

/// Validates the discrete parts of a [`BrentConfig`].
#[ensures(result == (max_iter@ >= 1 && x_tol_nonneg && f_tol_nonneg && has_pos_tol))]
#[must_use]
pub fn validate_brent_config(
    max_iter: usize,
    x_tol_nonneg: bool,
    f_tol_nonneg: bool,
    has_pos_tol: bool,
) -> bool {
    max_iter >= 1 && x_tol_nonneg && f_tol_nonneg && has_pos_tol
}

/// Upper bound on binary halvings needed to reduce integer `width` to `<= tol`.
///
/// Always bounded above by [`BRENT_MAX_BISECTION_STEPS`] (`64`) for any `u64` inputs.
#[requires(tol@ >= 1)]
#[ensures(result@ <= BRENT_MAX_BISECTION_STEPS@)]
#[ensures(width@ <= tol@ ==> result@ == 0)]
#[ensures(width@ > tol@ ==> result@ >= 1)]
#[must_use]
pub fn brent_max_bisection_steps(width: u64, tol: u64) -> usize {
    let mut w = width;
    let mut steps: usize = 0;
    #[invariant(steps@ <= BRENT_MAX_BISECTION_STEPS@)]
    #[invariant(steps@ == 0 ==> w@ == width@)]
    #[invariant(width@ > tol@ && steps@ == 0 ==> w@ > tol@)]
    #[invariant(width@ <= tol@ ==> steps@ == 0)]
    #[invariant(width@ > tol@ && w@ <= tol@ ==> steps@ >= 1)]
    #[variant(w@)]
    while w > tol && steps < BRENT_MAX_BISECTION_STEPS {
        w /= 2;
        steps += 1;
    }
    steps
}

// - types section                                                                    - //

/// Configuration controlling termination of [`BrentSearch::solve`].
#[cfg(not(creusot))]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BrentConfig {
    /// Absolute/relative interval tolerance (`x_tol >= 0.0`).
    pub x_tol: f64,
    /// Residual magnitude tolerance (`f_tol >= 0.0`).
    pub f_tol: f64,
    /// Maximum number of Brent update iterations after evaluating endpoints (`>= 1`).
    pub max_iter: usize,
}

#[cfg(not(creusot))]
impl Default for BrentConfig {
    fn default() -> Self {
        Self {
            x_tol: BRENT_DEFAULT_X_TOL,
            f_tol: BRENT_DEFAULT_F_TOL,
            max_iter: BRENT_DEFAULT_MAX_ITER,
        }
    }
}

/// Converged root and evaluation counters returned by [`BrentSearch::solve`].
#[cfg(not(creusot))]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BrentSolution {
    /// Estimated root location within the initial bracket `[a, b]`.
    pub root: f64,
    /// Residual value `f(root)`.
    pub f_root: f64,
    /// Total number of calls to the objective closure `f` (including the 2 endpoints).
    pub evals: usize,
    /// Number of Brent update iterations executed after the initial endpoint checks.
    pub iterations: usize,
}

/// Fail-closed error returned by [`BrentSearch::solve`].
#[cfg(not(creusot))]
#[derive(Clone, Debug, PartialEq)]
pub enum BrentError<E = SolverErr> {
    /// Invalid configuration, non-finite endpoint or residual, or malformed bracket.
    Domain(SolverErr),
    /// Endpoints `a` and `b` do not strictly bracket a sign change.
    Unbracketed {
        /// Lower bracket endpoint.
        a: f64,
        /// Residual evaluated at `a`.
        fa: f64,
        /// Upper bracket endpoint.
        b: f64,
        /// Residual evaluated at `b`.
        fb: f64,
    },
    /// Iteration cap reached without meeting `x_tol` or `f_tol`.
    NonConverged {
        /// Best root estimate found before termination.
        best_x: f64,
        /// Residual value at `best_x`.
        best_f: f64,
        /// Total objective evaluations performed.
        evals: usize,
    },
    /// Error propagated directly from the user objective closure `f`.
    Eval(E),
}

#[cfg(not(creusot))]
impl<E: fmt::Display> fmt::Display for BrentError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Domain(err) => write!(f, "brent domain error: {err}"),
            Self::Unbracketed { a, fa, b, fb } => write!(
                f,
                "brent bracket does not change sign: f({a}) = {fa}, f({b}) = {fb}"
            ),
            Self::NonConverged {
                best_x,
                best_f,
                evals,
            } => write!(
                f,
                "brent failed to converge after {evals} evals (best x={best_x}, f={best_f})"
            ),
            Self::Eval(err) => write!(f, "brent objective evaluation failed: {err}"),
        }
    }
}

#[cfg(not(creusot))]
impl<E: std::error::Error + 'static> std::error::Error for BrentError<E> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Domain(err) => Some(err),
            Self::Eval(err) => Some(err),
            Self::Unbracketed { .. } | Self::NonConverged { .. } => None,
        }
    }
}

/// Bracketed 1D Brent-Dekker root finder with guaranteed bisection fallback.
#[cfg(not(creusot))]
pub struct BrentSearch;

// - runtime implementation section                                                   - //

#[cfg(not(creusot))]
#[inline]
fn sign_i8(x: f64) -> i8 {
    if x < 0.0 { -1 } else { i8::from(x > 0.0) }
}

#[cfg(not(creusot))]
fn validate_inputs(a: f64, b: f64, cfg: BrentConfig) -> Result<(), SolverErr> {
    if !a.is_finite() || !b.is_finite() {
        return Err(SolverErr::InvalidInput(
            "brent bracket endpoints must be finite".to_string(),
        ));
    }
    if a >= b {
        return Err(SolverErr::InvalidInput(format!(
            "brent bracket requires a < b (got a={a}, b={b})"
        )));
    }
    if !cfg.x_tol.is_finite() || !cfg.f_tol.is_finite() {
        return Err(SolverErr::InvalidInput(
            "brent tolerances must be finite".to_string(),
        ));
    }
    let valid = validate_brent_config(
        cfg.max_iter,
        cfg.x_tol >= 0.0,
        cfg.f_tol >= 0.0,
        cfg.x_tol > 0.0 || cfg.f_tol > 0.0,
    );
    if !valid {
        return Err(SolverErr::InvalidInput(format!(
            "brent invalid config (x_tol={}, f_tol={}, max_iter={})",
            cfg.x_tol, cfg.f_tol, cfg.max_iter
        )));
    }
    Ok(())
}

#[cfg(not(creusot))]
struct BrentState {
    a: f64,
    fa: f64,
    b: f64,
    fb: f64,
    c: f64,
    fc: f64,
    d: f64,
    e: f64,
}

#[cfg(not(creusot))]
fn compute_brent_step(st: &BrentState, tol1: f64) -> (f64, f64) {
    let xm = 0.5 * (st.c - st.b);
    if st.e.abs() < tol1 || st.fa.abs() <= st.fb.abs() {
        return (xm, xm);
    }
    let s = st.fb / st.fa;
    let (mut p, mut q) = if st.a.to_bits() == st.c.to_bits() {
        (2.0 * xm * s, 1.0 - s)
    } else {
        let q_ratio = st.fa / st.fc;
        let r_ratio = st.fb / st.fc;
        let num = s
            * (2.0 * xm * q_ratio * (q_ratio - r_ratio)
                - (st.b - st.a) * (r_ratio - 1.0));
        let den = (q_ratio - 1.0) * (r_ratio - 1.0) * (s - 1.0);
        (num, den)
    };
    if p > 0.0 {
        q = -q;
    }
    p = p.abs();
    let lim1 = 3.0 * xm * q - (tol1 * q).abs();
    let lim2 = (st.e * q).abs();
    if p.is_finite() && q.is_finite() && q.abs() > 0.0 && 2.0 * p < lim1.min(lim2) {
        let d_next = p / q;
        if d_next.is_finite() {
            return (d_next, st.d);
        }
    }
    (xm, xm)
}

#[cfg(not(creusot))]
impl BrentSearch {
    /// Solves `f(x) = 0` on the strict bracket `[a, b]` using the Brent-Dekker method.
    ///
    /// Returns [`BrentSolution`] once `|f(x)| <= cfg.f_tol` or the half-bracket width
    /// drops below `2 * f64::EPSILON * |x| + 0.5 * cfg.x_tol`. Fails closed on invalid
    /// configuration, non-finite endpoints/residuals, unbracketed endpoints, or reaching
    /// `cfg.max_iter` iterations.
    ///
    /// # Errors
    ///
    /// Returns [`BrentError::Domain`] for invalid brackets/tolerances or non-finite values,
    /// [`BrentError::Unbracketed`] if `f(a)` and `f(b)` share the same non-zero sign,
    /// [`BrentError::NonConverged`] if `cfg.max_iter` is exhausted, or [`BrentError::Eval`]
    /// if `f` returns `Err`.
    pub fn solve<E, F>(
        a: f64,
        b: f64,
        cfg: BrentConfig,
        mut f: F,
    ) -> Result<BrentSolution, BrentError<E>>
    where
        F: FnMut(f64) -> Result<f64, E>,
    {
        validate_inputs(a, b, cfg).map_err(BrentError::Domain)?;

        let fa = f(a).map_err(BrentError::Eval)?;
        let fb = f(b).map_err(BrentError::Eval)?;
        let mut evals: usize = 2;

        if !fa.is_finite() || !fb.is_finite() {
            return Err(BrentError::Domain(SolverErr::InvalidInput(format!(
                "brent non-finite endpoint residual: f({a})={fa}, f({b})={fb}"
            ))));
        }
        if fa.abs() <= cfg.f_tol {
            return Ok(BrentSolution {
                root: a,
                f_root: fa,
                evals,
                iterations: 0,
            });
        }
        if fb.abs() <= cfg.f_tol {
            return Ok(BrentSolution {
                root: b,
                f_root: fb,
                evals,
                iterations: 0,
            });
        }
        if !brent_bracket_has_sign_change(sign_i8(fa), sign_i8(fb)) {
            return Err(BrentError::Unbracketed { a, fa, b, fb });
        }

        let mut st = BrentState {
            a,
            fa,
            b,
            fb,
            c: b,
            fc: fb,
            d: 0.0_f64,
            e: 0.0_f64,
        };

        for iter in 0..cfg.max_iter {
            if (st.fb > 0.0 && st.fc > 0.0) || (st.fb < 0.0 && st.fc < 0.0) {
                st.c = st.a;
                st.fc = st.fa;
                st.d = st.b - st.a;
                st.e = st.d;
            }
            if st.fc.abs() < st.fb.abs() {
                st.a = st.b;
                st.b = st.c;
                st.c = st.a;
                st.fa = st.fb;
                st.fb = st.fc;
                st.fc = st.fa;
            }
            let tol1 = 2.0 * f64::EPSILON * st.b.abs() + 0.5 * cfg.x_tol;
            let xm = 0.5 * (st.c - st.b);
            if xm.abs() <= tol1 || st.fb.abs() <= cfg.f_tol {
                return Ok(BrentSolution {
                    root: st.b,
                    f_root: st.fb,
                    evals,
                    iterations: iter,
                });
            }

            let (d_next, e_next) = compute_brent_step(&st, tol1);
            st.d = d_next;
            st.e = e_next;

            st.a = st.b;
            st.fa = st.fb;
            if st.d.abs() > tol1 {
                st.b += st.d;
            } else if xm > 0.0 {
                st.b += tol1;
            } else {
                st.b -= tol1;
            }
            if !st.b.is_finite() {
                return Err(BrentError::Domain(SolverErr::InvalidInput(
                    "brent produced non-finite iterate".to_string(),
                )));
            }
            st.fb = f(st.b).map_err(BrentError::Eval)?;
            evals += 1;
            if !st.fb.is_finite() {
                return Err(BrentError::Domain(SolverErr::InvalidInput(format!(
                    "brent non-finite residual at x={}: f(x)={}",
                    st.b, st.fb
                ))));
            }
        }

        if (st.fb > 0.0 && st.fc > 0.0) || (st.fb < 0.0 && st.fc < 0.0) {
            st.c = st.a;
            st.fc = st.fa;
        }
        if st.fc.abs() < st.fb.abs() {
            st.b = st.c;
            st.fb = st.fc;
        }
        let tol1 = 2.0 * f64::EPSILON * st.b.abs() + 0.5 * cfg.x_tol;
        let xm = 0.5 * (st.c - st.b);
        if xm.abs() <= tol1 || st.fb.abs() <= cfg.f_tol {
            return Ok(BrentSolution {
                root: st.b,
                f_root: st.fb,
                evals,
                iterations: cfg.max_iter,
            });
        }
        Err(BrentError::NonConverged {
            best_x: st.b,
            best_f: st.fb,
            evals,
        })
    }

    /// Convenience wrapper over [`Self::solve`] mapping all failures to [`SolverErr`].
    ///
    /// # Errors
    ///
    /// Returns [`SolverErr::InvalidInput`] for invalid configuration, unbracketed endpoints,
    /// or non-finite values; [`SolverErr::NonConverged`] when `cfg.max_iter` is exhausted;
    /// or propagates the closure's [`SolverErr`] directly.
    pub fn solve_kernel<F>(
        a: f64,
        b: f64,
        cfg: BrentConfig,
        f: F,
    ) -> Result<BrentSolution, SolverErr>
    where
        F: FnMut(f64) -> Result<f64, SolverErr>,
    {
        match Self::solve(a, b, cfg, f) {
            Ok(sol) => Ok(sol),
            Err(BrentError::Domain(err) | BrentError::Eval(err)) => Err(err),
            Err(BrentError::Unbracketed { a, fa, b, fb }) => {
                Err(SolverErr::InvalidInput(format!(
                    "brent unbracketed: f({a})={fa}, f({b})={fb}"
                )))
            }
            Err(BrentError::NonConverged {
                best_x,
                best_f,
                evals,
            }) => Err(SolverErr::NonConverged(format!(
                "brent did not converge in {evals} evals (best x={best_x}, f={best_f})"
            ))),
        }
    }
}

// - kani harnesses section                                                           - //

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    /// Verifies discrete Brent bracket, configuration, and bisection-step invariants
    /// symbolically across all `i8` signs, config flags, and bounded `u64` widths.
    #[kani::proof]
    #[kani::unwind(66)]
    fn check_brent_bracket_invariants_kani() {
        let sa: i8 = kani::any();
        let sb: i8 = kani::any();
        let sc = brent_bracket_has_sign_change(sa, sb);
        assert_eq!(sc, brent_bracket_has_sign_change(sb, sa));
        if sa == 0 || sb == 0 {
            assert!(!sc);
        }
        if (sa > 0 && sb > 0) || (sa < 0 && sb < 0) {
            assert!(!sc);
        }
        if (sa < 0 && sb > 0) || (sa > 0 && sb < 0) {
            assert!(sc);
        }

        let max_iter: usize = kani::any();
        let x_nn: bool = kani::any();
        let f_nn: bool = kani::any();
        let pos: bool = kani::any();
        let cfg_ok = validate_brent_config(max_iter, x_nn, f_nn, pos);
        if max_iter == 0 || !x_nn || !f_nn || !pos {
            assert!(!cfg_ok);
        } else {
            assert!(cfg_ok);
        }

        let width: u64 = kani::any();
        let tol: u64 = kani::any();
        kani::assume(tol >= 1);
        let steps = brent_max_bisection_steps(width, tol);
        assert!(steps <= BRENT_MAX_BISECTION_STEPS);
        if width <= tol {
            assert_eq!(steps, 0);
        } else {
            assert!(steps >= 1);
        }
    }
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    #[test]
    fn brent_solves_cubic_polynomial() {
        let cfg = BrentConfig {
            x_tol: 1.0e-13,
            f_tol: 1.0e-13,
            max_iter: 100,
        };
        let sol = BrentSearch::solve::<SolverErr, _>(1.0, 2.0, cfg, |x| {
            Ok(x * x * x - x - 2.0)
        });
        assert!(sol.is_ok());
        if let Ok(s) = sol {
            let expected = 1.521_379_706_804_567_6_f64;
            assert!((s.root - expected).abs() < 1.0e-12);
            assert!(s.f_root.abs() < 1.0e-12);
            assert!(s.evals >= 3 && s.iterations < 20);
        }
    }

    #[test]
    fn brent_solves_transcendental_dottie() {
        let cfg = BrentConfig::default();
        let sol = BrentSearch::solve::<SolverErr, _>(0.0, 1.5, cfg, |x| Ok(x.cos() - x));
        assert!(sol.is_ok());
        if let Ok(s) = sol {
            let expected = 0.739_085_133_215_160_7_f64;
            assert!((s.root - expected).abs() < 1.0e-12);
            assert!(s.f_root.abs() < 1.0e-12);
        }
    }

    #[test]
    fn brent_solves_monotone_decreasing_keff_minus_one() {
        // Synthetic PWR soluble boron curve: k_eff(ppm) = 1.18 * exp(-ppm / 7500)
        let cfg = BrentConfig {
            x_tol: 1.0e-10,
            f_tol: 1.0e-11,
            max_iter: 80,
        };
        let sol = BrentSearch::solve_kernel(0.0, 4000.0, cfg, |ppm| {
            Ok(1.18 * (-ppm / 7500.0).exp() - 1.0)
        });
        assert!(sol.is_ok());
        if let Ok(s) = sol {
            let expected = 7500.0 * 1.18_f64.ln();
            assert!((s.root - expected).abs() < 1.0e-8);
            assert!(s.f_root.abs() < 1.0e-10);
        }
    }

    #[test]
    fn brent_returns_exact_endpoint_roots() {
        let cfg = BrentConfig::default();
        let left = BrentSearch::solve::<SolverErr, _>(2.0, 5.0, cfg, |x| Ok(x - 2.0));
        assert!(left.is_ok());
        if let Ok(s) = left {
            assert!((s.root - 2.0).abs() < 1.0e-15);
            assert_eq!(s.evals, 2);
            assert_eq!(s.iterations, 0);
        }
        let right = BrentSearch::solve::<SolverErr, _>(0.0, 5.0, cfg, |x| Ok(x - 5.0));
        assert!(right.is_ok());
        if let Ok(s) = right {
            assert!((s.root - 5.0).abs() < 1.0e-15);
            assert_eq!(s.evals, 2);
            assert_eq!(s.iterations, 0);
        }
    }

    #[test]
    fn brent_rejects_unbracketed_and_bad_inputs() {
        let cfg = BrentConfig::default();
        // Same sign (+, +)
        let err = BrentSearch::solve::<SolverErr, _>(0.0, 2.0, cfg, |x| Ok(x * x + 1.0));
        assert!(matches!(err, Err(BrentError::Unbracketed { .. })));

        // Reversed/degenerate bracket
        assert!(matches!(
            BrentSearch::solve::<SolverErr, _>(2.0, 2.0, cfg, Ok),
            Err(BrentError::Domain(_))
        ));
        assert!(matches!(
            BrentSearch::solve::<SolverErr, _>(3.0, 1.0, cfg, Ok),
            Err(BrentError::Domain(_))
        ));

        // Non-finite endpoint
        assert!(matches!(
            BrentSearch::solve::<SolverErr, _>(0.0, f64::INFINITY, cfg, Ok),
            Err(BrentError::Domain(_))
        ));

        // Non-finite residual at endpoint and interior
        assert!(matches!(
            BrentSearch::solve::<SolverErr, _>(0.0, 1.0, cfg, |_| Ok(f64::NAN)),
            Err(BrentError::Domain(_))
        ));
        assert!(matches!(
            BrentSearch::solve::<SolverErr, _>(0.0, 2.0, cfg, |x| {
                if x > 0.1 && x < 1.9 {
                    Ok(f64::NAN)
                } else {
                    Ok(x - 1.0)
                }
            }),
            Err(BrentError::Domain(_))
        ));

        // Invalid configs
        let bad_configs = [
            BrentConfig {
                x_tol: -1.0,
                f_tol: 1.0e-6,
                max_iter: 10,
            },
            BrentConfig {
                x_tol: 0.0,
                f_tol: 0.0,
                max_iter: 10,
            },
            BrentConfig {
                x_tol: 1.0e-6,
                f_tol: 1.0e-6,
                max_iter: 0,
            },
            BrentConfig {
                x_tol: f64::NAN,
                f_tol: 1.0e-6,
                max_iter: 10,
            },
        ];
        for bad in bad_configs {
            assert!(matches!(
                BrentSearch::solve::<SolverErr, _>(0.0, 2.0, bad, |x| Ok(x - 1.0)),
                Err(BrentError::Domain(_))
            ));
        }

        // Propagated closure error
        let eval_err = BrentSearch::solve(0.0, 2.0, cfg, |_| Err::<f64, &str>("boom"));
        assert_eq!(eval_err, Err(BrentError::Eval("boom")));

        // Max-iteration exhaustion
        let tight = BrentConfig {
            x_tol: 1.0e-15,
            f_tol: 1.0e-15,
            max_iter: 2,
        };
        let nonconv = BrentSearch::solve::<SolverErr, _>(0.0, 10.0, tight, |x| {
            Ok((x - std::f64::consts::PI).powi(5))
        });
        assert!(matches!(nonconv, Err(BrentError::NonConverged { .. })));
    }

    #[test]
    fn brent_discrete_helpers_match_spec() {
        assert!(brent_bracket_has_sign_change(-1, 1));
        assert!(brent_bracket_has_sign_change(1, -1));
        assert!(!brent_bracket_has_sign_change(0, 1));
        assert!(!brent_bracket_has_sign_change(-1, 0));
        assert!(!brent_bracket_has_sign_change(1, 1));
        assert!(!brent_bracket_has_sign_change(-1, -1));
        assert_eq!(brent_max_bisection_steps(10, 10), 0);
        assert_eq!(brent_max_bisection_steps(10, 1), 3);
        assert_eq!(brent_max_bisection_steps(u64::MAX, 1), 63);
    }
}
