// SPDX-License-Identifier: MIT

//! `atome-uq`: physics-agnostic BEPU uncertainty ensemble engine.
//!
//! An ensemble solves a forward model many times with perturbed inputs. This crate holds
//! everything that does not depend on a specific physics domain:
//! - [`sampling`]: seeded, replayable draws (`C19`), simple random or Latin-hypercube, turned
//!   into strictly positive multipliers, optionally correlated through a [`covariance`] factor;
//! - [`covariance`]: PSD clipping and Cholesky factors of relative covariance matrices;
//! - [`stats`]: moments, one-sided and simultaneous two-sided 95/95 Wilks bounds (`C20`),
//!   Spearman rank sensitivities and fan-chart envelopes of time series;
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
