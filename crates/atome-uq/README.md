# atome-uq

Physics-agnostic uncertainty quantification ensemble engine for **[`atome-core`](https://github.com/atome-project/atome-core)**.

Includes seeded i.i.d. SRS/LHS sampling (`C19`), correlated `CovarianceFactor` (PSD clipping and Cholesky factorization), one-sided and simultaneous two-sided `95/95` Wilks tolerance bounds (`C20`), Spearman rank sensitivities, fan-chart envelopes, and batched Brent critical search.

## Example

```rust
use atome_uq::stats::wilks_95_95;

let samples: Vec<f64> = (1..=59).map(f64::from).collect();
let bounds = wilks_95_95(&samples);
assert_eq!(bounds.order, 1);
assert_eq!(bounds.upper, Some(59.0));
```

## Documentation & Links

- API reference: <https://docs.rs/atome-uq>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`LICENSE`)
- Documentation: CC-BY 4.0 (`doc/LICENSE`)
