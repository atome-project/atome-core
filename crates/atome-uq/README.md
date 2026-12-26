# atome-uq

Physics-agnostic uncertainty quantification (UQ) and Best-Estimate Plus Uncertainty (BEPU) ensemble engine for **[`atome-core`](https://github.com/atome-project/atome-core)**.

## Crate Boundary & Architecture

- **Dependencies:** depends on `atome-kernel`, `rayon`, and `thiserror`. Forward physics models and parameter-to-input mappings live in downstream crates implementing `ReplicaSolver` or `BatchSolver`.
- **Determinism:** every draw is a pure function of `(seed, replica, parameter, draw)` via `atome_kernel::uq_sampler`'s injective `SplitMix64` stream counter, so any single replica can be replayed independently and parallel `rayon` batches produce bit-identical results.
- **Memory efficiency:** `CovarianceFactor::from_relative_covariance` drops intermediate `n × n` buffers eagerly and normalizes `psd -> R` in place (keeping post-Jacobi workspace bounded at `2 n^2` `f64`s); `correlate_into` and `stats::summarize_rows` reuse caller/scratch buffers to avoid per-replica or per-column heap allocations.
- **Safety & tests:** `#![forbid(unsafe_code)]`; `31` automated tests (`22` unit + `1` integration pipeline + `8` doc-tests).

## Capabilities & Modules

| Module | Key Types & Functions | Purpose |
| :--- | :--- | :--- |
| `sampling` | `Design`, `Parameter`, `Scheme`, `inverse_normal_cdf` | Seeded i.i.d. simple random (`Scheme::Random`) and Latin-hypercube (`Scheme::LatinHypercube`) sampling, Acklam inverse-normal CDF, strictly positive clamped multipliers |
| `covariance` | `CovarianceFactor`, `sample_covariance` | Symmetric relative covariance validation, cyclic Jacobi PSD clipping with Frobenius clip diagnostic, rank-deficient lower Cholesky factorization, zero-alloc correlation, CSV round-trip |
| `stats` | `Moments`, `WilksBounds`, `OutputSummary`, `FanChart`, `wilks_95_95`, `wilks_two_sided_95_95`, `spearman`, `summarize`, `fan_chart` | Unbiased moments, one-sided (`N >= 59/93/124`) and simultaneous two-sided (`N >= 93/153`) `95/95` Wilks tolerance bounds, tie-averaged Spearman rank sensitivities, pointwise time-series fan charts |
| `ensemble` | `BatchSolver`, `ReplicaSolver`, `ReplicaLoop`, `EnsembleRun`, `run_ensemble` | Batched replica runner preserving deterministic order, `summarize_finite` filtering for failed `NaN` replicas, replica/summary CSV export |
| `search` | `BrentSearch`, `CriticalPoint`, `critical_search` | Steppable Brent–Dekker root-finding state machine enabling lockstep batched critical searches across an ensemble |
| `error` | `UqError`, `UqResult` | Fail-closed input validation and non-convergence diagnostics |

## Quick Examples

Compute one-sided and simultaneous two-sided `95/95` Wilks bounds and correlated Latin-hypercube draws:

```rust
use atome_uq::stats::{wilks_95_95, wilks_two_sided_95_95};
use atome_uq::{CovarianceFactor, Design, Parameter, Scheme, UqError};

fn run_uq_demo() -> Result<(), UqError> {
    let samples: Vec<f64> = (1..=93).map(f64::from).collect();
    let one_sided = wilks_95_95(&samples);
    let two_sided = wilks_two_sided_95_95(&samples);
    assert_eq!((one_sided.order, one_sided.upper), (2, Some(92.0)));
    assert_eq!((two_sided.order, two_sided.lower, two_sided.upper), (1, Some(1.0), Some(93.0)));

    let names = vec!["a".to_owned(), "b".to_owned()];
    let cov = [4.0e-4, 2.0e-4, 2.0e-4, 9.0e-4];
    let factor = CovarianceFactor::from_relative_covariance(&names, &cov)?;
    let design = Design::new(
        42,
        16,
        vec![Parameter::new("a", 0.02), Parameter::new("b", 0.03)],
        Scheme::LatinHypercube,
    )
    .with_correlation(factor);
    let draws = design.multipliers()?;
    assert_eq!(draws.len(), 16);
    Ok(())
}
```

## Verification Commands (from repo root)

```bash
cargo test -p atome-uq --locked
cargo clippy -p atome-uq --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc -p atome-uq --no-deps
```

## Documentation & Links

- API reference: <https://docs.rs/atome-uq>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`../../LICENSE`)
- Documentation: CC-BY 4.0 (`../../doc/LICENSE`)
