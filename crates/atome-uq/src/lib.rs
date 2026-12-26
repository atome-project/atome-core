// SPDX-License-Identifier: MIT

//! `atome-uq`: physics-agnostic BEPU uncertainty ensemble engine.
//!
//! An ensemble solves a forward model many times with perturbed inputs. This crate holds
//! everything that does not depend on a specific physics domain:
//! - [`sampling`]: seeded, replayable draws (`atome_kernel::uq_sampler`), simple random or
//!   Latin-hypercube, turned into strictly positive multipliers, optionally correlated through
//!   a [`covariance`] factor;
//! - [`covariance`]: PSD clipping and Cholesky factors of relative covariance matrices;
//! - [`stats`]: moments, one-sided and simultaneous two-sided 95/95 Wilks bounds
//!   (`atome_kernel::wilks`), Spearman rank sensitivities and fan-chart envelopes of time series;
//! - [`ensemble`]: the runner over a [`BatchSolver`], implemented by CPU loops, GPU replica
//!   sessions, and batched kernels;
//! - [`search`]: Brent root finding of a control parameter, steppable so a whole batch of
//!   replicas advances one solve per round (operational critical search).
//!
//! Downstream solvers supply the mapping from multipliers to domain parameters and the forward
//! solve implementation.
//!
//! # Examples
//!
//! ```
//! use atome_uq::stats::wilks_95_95;
//!
//! let samples: Vec<f64> = (1..=59).map(f64::from).collect();
//! let bounds = wilks_95_95(&samples);
//! assert_eq!(bounds.order, 1);
//! assert_eq!(bounds.upper, Some(59.0));
//! ```
//!
//! Generate deterministic Latin-hypercube multiplier draws:
//!
//! ```
//! use atome_uq::{Design, Parameter, Scheme, UqError};
//!
//! # fn main() -> Result<(), UqError> {
//! let design = Design::new(42, 10, vec![Parameter::new("xs", 0.05)], Scheme::LatinHypercube);
//! let draws = design.multipliers()?;
//! assert_eq!(draws.len(), 10);
//! assert!(draws.iter().all(|row| row[0] > 0.0));
//! # Ok(())
//! # }
//! ```
//!
//! Run an ensemble over a custom [`ReplicaSolver`]:
//!
//! ```
//! use atome_uq::{Design, Parameter, ReplicaLoop, ReplicaSolver, Scheme, UqError, run_ensemble};
//!
//! struct Scale;
//! impl ReplicaSolver for Scale {
//!     fn output_names(&self) -> Vec<String> { vec!["y".to_owned()] }
//!     fn solve(&self, _r: usize, x: &[f64]) -> Result<Vec<f64>, UqError> { Ok(vec![2.0 * x[0]]) }
//! }
//!
//! # fn main() -> Result<(), UqError> {
//! let design = Design::new(7, 8, vec![Parameter::new("a", 0.02)], Scheme::Random);
//! let inputs = design.multipliers()?;
//! let mut loop_solver = ReplicaLoop { solver: &Scale, parallel: false };
//! let run = run_ensemble(&design.names(), inputs, &mut loop_solver)?;
//! assert_eq!(run.outputs.len(), 8);
//! # Ok(())
//! # }
//! ```

// - modules section                                                                  - //

pub mod covariance;
pub mod ensemble;
pub mod error;
pub mod sampling;
pub mod search;
pub mod stats;

pub use covariance::CovarianceFactor;
pub use ensemble::{BatchSolver, EnsembleRun, ReplicaLoop, ReplicaSolver, run_ensemble};
pub use error::{Result as UqResult, UqError};
pub use sampling::{Design, Parameter, Scheme, inverse_normal_cdf};
pub use search::{BrentSearch, CriticalPoint, critical_search};
pub use stats::{FanChart, Moments, OutputSummary, WilksBounds};
