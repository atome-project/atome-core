// SPDX-License-Identifier: MIT

//! Typed error definitions for `atome-uq`.

use atome_kernel::SolverErr;
use thiserror::Error;

// - types section                                                                    - //

/// Convenience result alias for ensemble UQ routines.
pub type Result<T> = std::result::Result<T, UqError>;

/// Crate-qualified result alias for downstream callers.
pub type UqResult<T> = Result<T>;

// - enumerations section                                                             - //

/// Errors of the ensemble engine.
#[derive(Clone, Debug, PartialEq, Error)]
pub enum UqError {
    /// Failure originating from a verified `atome-kernel` routine.
    #[error(transparent)]
    Kernel(#[from] SolverErr),
    /// The request is malformed (sizes, bounds, non-finite values).
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// A replica solve failed.
    #[error("replica solve: {0}")]
    Solver(String),
    /// A search or factorization did not converge.
    #[error("not converged: {0}")]
    NonConverged(String),
}

// - tests section                                                                    - //

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kernel_error_conversion_preserves_display() {
        let inner = SolverErr::InvalidInput("bad dimension".to_owned());
        let expected = inner.to_string();
        let err: UqError = inner.into();
        assert_eq!(err.to_string(), expected);
        assert!(matches!(err, UqError::Kernel(SolverErr::InvalidInput(_))));
    }
}
