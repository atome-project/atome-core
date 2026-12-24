// SPDX-License-Identifier: MIT

//! End-to-end integration tests for `atome-uq`.
//!
//! Exercises SRS, LHS, and correlated `CovarianceFactor` ensemble sampling through
//! `run_ensemble`, `summarize_finite`, one- and two-sided Wilks 95/95 bounds, Spearman
//! rank sensitivities, and CSV serialization.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    reason = "integration tests assert statistical pipeline invariants"
)]

use atome_uq::stats::{spearman, wilks_95_95, wilks_two_sided_95_95};
use atome_uq::{
    CovarianceFactor, Design, Parameter, ReplicaLoop, ReplicaSolver, Scheme, run_ensemble,
};

// - structures section                                                               - //

/// Simple deterministic linear response solver `y = 1 + 4*(x0-1) - 3*(x1-1) + 0.05*(x2-1)`.
struct LinearModel;

impl ReplicaSolver for LinearModel {
    fn output_names(&self) -> Vec<String> {
        vec!["response".to_owned()]
    }

    fn solve(
        &self,
        _replica: usize,
        input: &[f64],
    ) -> Result<Vec<f64>, atome_uq::UqError> {
        let y = 1.0 + 4.0 * (input[0] - 1.0) - 3.0 * (input[1] - 1.0)
            + 0.05 * (input[2] - 1.0);
        Ok(vec![y])
    }
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[test]
fn srs_and_lhs_ensemble_end_to_end() {
    let params = vec![
        Parameter::new("p_pos", 0.05),
        Parameter::new("p_neg", 0.05),
        Parameter::new("p_weak", 0.01),
    ];
    let names: Vec<String> = params.iter().map(|p| p.name.clone()).collect();
    // Mild positive correlation between p_pos and p_weak, uncorrelated p_neg.
    let cov = [0.0025, 0.0, 0.0001, 0.0, 0.0025, 0.0, 0.0001, 0.0, 0.0001];
    let factor = CovarianceFactor::from_relative_covariance(&names, &cov)
        .expect("valid PSD covariance matrix");

    for (scheme, corr) in [
        (Scheme::Random, None),
        (Scheme::LatinHypercube, None),
        (Scheme::LatinHypercube, Some(factor)),
    ] {
        let mut design = Design::new(2026, 93, params.clone(), scheme);
        if let Some(f) = corr {
            design = design.with_correlation(f);
        }
        let inputs = design.multipliers().expect("generate multipliers");
        assert_eq!(inputs.len(), 93);

        let mut solver = ReplicaLoop {
            solver: &LinearModel,
            parallel: false,
        };
        let mut run = run_ensemble(&design.names(), inputs, &mut solver)
            .expect("run linear ensemble");
        let n_dropped = run.summarize_finite();
        assert_eq!(n_dropped, 0);
        assert_eq!(run.summarized, 93);

        let y = run.output("response").expect("response output present");
        let one_sided = wilks_95_95(&y);
        let two_sided = wilks_two_sided_95_95(&y);
        assert_eq!(one_sided.order, 2);
        assert_eq!(two_sided.order, 1);
        let (lo, hi) = (
            two_sided.lower.expect("lower"),
            two_sided.upper.expect("upper"),
        );
        assert!(lo < hi);

        let x0: Vec<f64> = run.inputs.iter().map(|row| row[0]).collect();
        let x1: Vec<f64> = run.inputs.iter().map(|row| row[1]).collect();
        let rho_pos = spearman(&x0, &y);
        let rho_neg = spearman(&x1, &y);
        assert!(rho_pos > 0.65, "expected positive rho, got {rho_pos}");
        assert!(rho_neg < -0.50, "expected negative rho, got {rho_neg}");

        let sum_csv = run.summary_csv(design.seed);
        let rep_csv = run.replicas_csv(design.seed);
        assert!(sum_csv.contains("response"));
        assert_eq!(rep_csv.lines().count(), 94);
    }
}
