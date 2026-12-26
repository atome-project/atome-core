// SPDX-License-Identifier: MIT

//! Ensemble statistics: moments, one-sided and simultaneous two-sided 95/95 Wilks bounds
//! (`atome_kernel::wilks`), Spearman rank sensitivities, and fan-chart envelopes of time series.

use atome_kernel::cast::usize_to_f64;
use atome_kernel::wilks::{
    wilks_lower_index, wilks_order_95_95, wilks_two_sided_order_95_95, wilks_upper_index,
};

// - constants section                                                                - //

/// Minimal i.i.d. SRS run counts for simultaneous two-sided 95/95 Wilks tolerance intervals:
/// order 1 (`[X_(1), X_(N)]`) requires `N = 93` (confidence `0.950024`), order 2
/// (`[X_(2), X_(N-1)]`) requires `N = 153` (confidence `0.9503+`).
pub use atome_kernel::wilks::WILKS_TWO_SIDED_95_95_SIZES;

// - structures section                                                               - //

/// Sample mean and (unbiased) standard deviation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moments {
    /// Mean.
    pub mean: f64,
    /// Standard deviation (`n - 1` normalization; `0` for one sample).
    pub std: f64,
}

/// Mean and standard deviation of `v` (`NaN` mean for an empty sample).
#[must_use]
pub fn moments(v: &[f64]) -> Moments {
    let n = usize_to_f64(v.len());
    let mean = v.iter().sum::<f64>() / n;
    let ss: f64 = v.iter().map(|x| (x - mean) * (x - mean)).sum();
    let std = if v.len() > 1 {
        (ss / (n - 1.0)).sqrt()
    } else {
        0.0
    };
    Moments { mean, std }
}

/// One-sided 95/95 Wilks bounds of a sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WilksBounds {
    /// Order `m` (`0` below 59 runs, then `1`, `2`, `3` from 59, 93, 124 runs).
    pub order: usize,
    /// The `m`-th smallest value (`None` below 59 runs).
    pub lower: Option<f64>,
    /// The `m`-th largest value (`None` below 59 runs).
    pub upper: Option<f64>,
}

/// Empty Wilks bounds returned when the sample is too small or contains a non-finite entry.
const EMPTY_WILKS: WilksBounds = WilksBounds {
    order: 0,
    lower: None,
    upper: None,
};

/// Single-pass `O(N)` zero-allocation selection of the `order`-th smallest and `order`-th largest
/// finite entries (`1 <= order <= 3`) using IEEE-754 `f64::total_cmp`. Returns `None` if any
/// entry in `v` is non-finite.
fn wilks_extremes_finite(v: &[f64], order: usize) -> Option<(f64, f64)> {
    debug_assert!((1..=3).contains(&order) && v.len() >= order);
    let n = v.len();
    let lo_slot = wilks_lower_index(n, order);
    let hi_slot = n - 1 - wilks_upper_index(n, order);
    let last = order - 1;
    let mut small = [f64::INFINITY; 3];
    let mut large = [f64::NEG_INFINITY; 3];
    for &x in v {
        if !x.is_finite() {
            return None;
        }
        if x.total_cmp(&small[last]).is_lt() {
            small[last] = x;
            let mut i = last;
            while i > 0 && small[i].total_cmp(&small[i - 1]).is_lt() {
                small.swap(i, i - 1);
                i -= 1;
            }
        }
        if x.total_cmp(&large[last]).is_gt() {
            large[last] = x;
            let mut i = last;
            while i > 0 && large[i].total_cmp(&large[i - 1]).is_gt() {
                large.swap(i, i - 1);
                i -= 1;
            }
        }
    }
    Some((small[lo_slot], large[hi_slot]))
}

/// Computes one-sided and two-sided 95/95 Wilks bounds directly from `v` and an already-sorted
/// ascending index permutation `sorted_idx` (reused from [`ranks_into`] with zero extra sort).
fn wilks_pair_from_sorted_indices(
    v: &[f64],
    sorted_idx: &[usize],
) -> (WilksBounds, WilksBounds) {
    let n = v.len();
    if n == 0 || !v[sorted_idx[0]].is_finite() || !v[sorted_idx[n - 1]].is_finite() {
        return (EMPTY_WILKS, EMPTY_WILKS);
    }
    let one_order = wilks_order_95_95(n);
    let one_sided = if one_order == 0 {
        EMPTY_WILKS
    } else {
        WilksBounds {
            order: one_order,
            lower: Some(v[sorted_idx[wilks_lower_index(n, one_order)]]),
            upper: Some(v[sorted_idx[wilks_upper_index(n, one_order)]]),
        }
    };
    let two_order = wilks_two_sided_order_95_95(n);
    let two_sided = if two_order == 0 {
        EMPTY_WILKS
    } else {
        WilksBounds {
            order: two_order,
            lower: Some(v[sorted_idx[wilks_lower_index(n, two_order)]]),
            upper: Some(v[sorted_idx[wilks_upper_index(n, two_order)]]),
        }
    };
    (one_sided, two_sided)
}

/// One-sided 95/95 Wilks bounds of `v` (indices verified in range by `atome_kernel::wilks`).
/// Returns empty bounds (`order = 0`, `None`) if any sample is non-finite (`NaN`/`±Inf`).
#[must_use]
pub fn wilks_95_95(v: &[f64]) -> WilksBounds {
    let order = wilks_order_95_95(v.len());
    if order == 0 {
        return EMPTY_WILKS;
    }
    match wilks_extremes_finite(v, order) {
        Some((lo, hi)) => WilksBounds {
            order,
            lower: Some(lo),
            upper: Some(hi),
        },
        None => EMPTY_WILKS,
    }
}

/// Simultaneous two-sided 95/95 Wilks tolerance interval `[X_(m), X_(N-m+1)]` of `v` under
/// i.i.d. simple random sampling (order 0 below `93` runs, order 1 for `93..153`, order 2 for
/// `N >= 153`). Reuses the Creusot-verified index helpers
/// [`atome_kernel::wilks::wilks_lower_index`] and [`atome_kernel::wilks::wilks_upper_index`].
/// Returns empty bounds if any sample is non-finite (`NaN`/`±Inf`).
///
/// # Examples
/// ```
/// use atome_uq::stats::wilks_two_sided_95_95;
///
/// let samples: Vec<f64> = (1..=93).map(f64::from).collect();
/// let bounds = wilks_two_sided_95_95(&samples);
/// assert_eq!(bounds.order, 1);
/// assert_eq!((bounds.lower, bounds.upper), (Some(1.0), Some(93.0)));
/// ```
#[must_use]
pub fn wilks_two_sided_95_95(v: &[f64]) -> WilksBounds {
    let order = wilks_two_sided_order_95_95(v.len());
    if order == 0 {
        return EMPTY_WILKS;
    }
    match wilks_extremes_finite(v, order) {
        Some((lo, hi)) => WilksBounds {
            order,
            lower: Some(lo),
            upper: Some(hi),
        },
        None => EMPTY_WILKS,
    }
}

/// Writes mid-ranks `1..=n` of `v` into `out`, reusing `idx` as scratch space (zero alloc when
/// callers keep buffers across repeated columns). Leaves `idx` sorted ascending by `v[i]`.
fn ranks_into(v: &[f64], idx: &mut Vec<usize>, out: &mut Vec<f64>) {
    idx.clear();
    idx.extend(0..v.len());
    // `.then(a.cmp(&b))` defines a strict total order, so unstable sort matches stable sort
    // identically without allocating a merge buffer.
    idx.sort_unstable_by(|&a, &b| v[a].total_cmp(&v[b]).then(a.cmp(&b)));
    out.clear();
    out.resize(v.len(), 0.0);
    let mut start = 0_usize;
    while start < idx.len() {
        let val = v[idx[start]];
        let mut end = start + 1;
        while end < idx.len() && v[idx[end]].total_cmp(&val).is_eq() {
            end += 1;
        }
        // Average of 1-based ranks `(start + 1)..=end` is `(start + 1 + end) / 2.0`.
        let mid_rank = 0.5 * usize_to_f64(start + 1 + end);
        for &i in &idx[start..end] {
            out[i] = mid_rank;
        }
        start = end;
    }
}

/// Mid-ranks `1..=n` of `v` (exact average rank across tied values so constant slices yield uniform ranks).
#[must_use]
pub fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx = Vec::with_capacity(v.len());
    let mut r = Vec::with_capacity(v.len());
    ranks_into(v, &mut idx, &mut r);
    r
}

/// Pearson correlation of two equal-length samples (`0` for a constant sample).
#[must_use]
pub fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = usize_to_f64(a.len().max(1));
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (&x, &y) in a.iter().zip(b) {
        sab += (x - ma) * (y - mb);
        saa += (x - ma) * (x - ma);
        sbb += (y - mb) * (y - mb);
    }
    if saa <= 0.0 || sbb <= 0.0 {
        0.0
    } else {
        sab / (saa * sbb).sqrt()
    }
}

/// Spearman rank correlation of two equal-length samples.
///
/// # Examples
/// ```
/// use atome_uq::stats::spearman;
///
/// let x = [1.0, 2.0, 3.0, 4.0];
/// let y = [10.0, 20.0, 40.0, 80.0];
/// assert!((spearman(&x, &y) - 1.0).abs() < 1.0e-12);
/// ```
#[must_use]
pub fn spearman(a: &[f64], b: &[f64]) -> f64 {
    let mut idx = Vec::with_capacity(a.len().max(b.len()));
    let mut ra = Vec::with_capacity(a.len());
    let mut rb = Vec::with_capacity(b.len());
    ranks_into(a, &mut idx, &mut ra);
    ranks_into(b, &mut idx, &mut rb);
    pearson(&ra, &rb)
}

/// Statistics of one output quantity over an ensemble.
#[derive(Clone, Debug, PartialEq)]
pub struct OutputSummary {
    /// Output label.
    pub name: String,
    /// Mean and standard deviation.
    pub moments: Moments,
    /// One-sided 95/95 Wilks bounds.
    pub wilks: WilksBounds,
    /// Simultaneous two-sided 95/95 Wilks interval (`None` below 93 i.i.d. runs).
    pub wilks_two_sided: WilksBounds,
    /// Spearman rank correlation with each input parameter.
    pub spearman: Vec<f64>,
}

/// Summaries of every output: `inputs` is `[replica][parameter]`, `outputs` is
/// `[replica][output]`, `names` labels the outputs.
#[must_use]
pub fn summarize(
    names: &[String],
    inputs: &[Vec<f64>],
    outputs: &[Vec<f64>],
) -> Vec<OutputSummary> {
    let input_refs: Vec<&[f64]> = inputs.iter().map(Vec::as_slice).collect();
    let output_refs: Vec<&[f64]> = outputs.iter().map(Vec::as_slice).collect();
    summarize_rows(names, &input_refs, &output_refs)
}

/// Slice-borrowed counterpart to [`summarize`] used by [`crate::EnsembleRun::summarize_finite`]
/// to avoid cloning surviving replica rows.
///
/// Precomputes all input-parameter mid-ranks once into a flat contiguous `n_params * n_in_rows`
/// buffer and reuses `col`/`idx_scratch` across every output column to avoid per-column heap
/// allocations and duplicate sorting.
#[must_use]
pub(crate) fn summarize_rows(
    names: &[String],
    inputs: &[&[f64]],
    outputs: &[&[f64]],
) -> Vec<OutputSummary> {
    let n_params = inputs.first().map_or(0, |r| r.len());
    let n_rows = inputs.len().max(outputs.len());
    let n_in_rows = inputs.len();
    let mut col = Vec::with_capacity(n_rows);
    let mut idx_scratch = Vec::with_capacity(n_rows);
    let mut param_ranks = Vec::with_capacity(n_params * n_in_rows);
    let mut r_buf = Vec::with_capacity(n_in_rows);
    for p in 0..n_params {
        col.clear();
        col.extend(inputs.iter().map(|r| r[p]));
        ranks_into(&col, &mut idx_scratch, &mut r_buf);
        param_ranks.extend_from_slice(&r_buf);
    }
    drop(r_buf);
    let mut y_ranks = Vec::with_capacity(outputs.len());
    names
        .iter()
        .enumerate()
        .map(|(o, name)| {
            col.clear();
            col.extend(outputs.iter().map(|r| r[o]));
            ranks_into(&col, &mut idx_scratch, &mut y_ranks);
            let m = moments(&col);
            let (wilks, wilks_two_sided) =
                wilks_pair_from_sorted_indices(&col, &idx_scratch);
            let spearman = if n_in_rows == 0 {
                vec![f64::NAN; n_params]
            } else {
                param_ranks
                    .chunks_exact(n_in_rows)
                    .map(|xr| pearson(xr, &y_ranks))
                    .collect()
            };
            OutputSummary {
                name: name.clone(),
                moments: m,
                wilks,
                wilks_two_sided,
                spearman,
            }
        })
        .collect()
}

/// Mean and 95/95 Wilks envelopes of an ensemble of time series.
#[derive(Clone, Debug, PartialEq)]
pub struct FanChart {
    /// Time points.
    pub time: Vec<f64>,
    /// Ensemble mean at each time.
    pub mean: Vec<f64>,
    /// Lower one-sided 95/95 bound at each time (`None` below 59 runs).
    pub lower: Vec<Option<f64>>,
    /// Upper one-sided 95/95 bound at each time (`None` below 59 runs).
    pub upper: Vec<Option<f64>>,
}

/// Fan chart of `series` (`[replica][time]`, every replica on the shared `time` grid). Each
/// time's bounds are its own order statistics, so the envelope is pointwise.
///
/// # Examples
/// ```
/// use atome_uq::stats::fan_chart;
///
/// let time = [0.0, 1.0];
/// let series: Vec<Vec<f64>> = (1..=59).map(|r| vec![f64::from(r), 2.0 * f64::from(r)]).collect();
/// let chart = fan_chart(&time, &series);
/// assert_eq!(chart.upper, vec![Some(59.0), Some(118.0)]);
/// ```
#[must_use]
pub fn fan_chart(time: &[f64], series: &[Vec<f64>]) -> FanChart {
    let mut chart = FanChart {
        time: time.to_vec(),
        mean: Vec::with_capacity(time.len()),
        lower: Vec::with_capacity(time.len()),
        upper: Vec::with_capacity(time.len()),
    };
    let mut col = Vec::with_capacity(series.len());
    for t in 0..time.len() {
        col.clear();
        col.extend(series.iter().filter_map(|s| s.get(t).copied()));
        let mean = col.iter().sum::<f64>() / usize_to_f64(col.len());
        let w = wilks_95_95(&col);
        chart.mean.push(mean);
        chart.lower.push(w.lower);
        chart.upper.push(w.upper);
    }
    chart
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(test)]
mod tests {
    #![allow(
        clippy::float_cmp,
        reason = "exact order statistics are compared exactly"
    )]
    use super::*;

    #[test]
    fn moments_and_wilks_follow_the_order_statistics() {
        let v: Vec<f64> = (0..59).map(|i| usize_to_f64((i * 37) % 59)).collect();
        let m = moments(&v);
        assert!((m.mean - 29.0).abs() < 1.0e-12);
        let w = wilks_95_95(&v);
        assert_eq!((w.order, w.lower, w.upper), (1, Some(0.0), Some(58.0)));
        let v93: Vec<f64> = (0..93).map(usize_to_f64).collect();
        let w = wilks_95_95(&v93);
        assert_eq!((w.order, w.lower, w.upper), (2, Some(1.0), Some(91.0)));
        assert_eq!(wilks_95_95(&v[..58]).order, 0);
        assert_eq!(wilks_95_95(&v[..58]).upper, None);
    }

    #[test]
    fn spearman_sees_monotone_relations() {
        let x: Vec<f64> = (0..20).map(usize_to_f64).collect();
        let up: Vec<f64> = x.iter().map(|v| v.powi(3)).collect();
        let down: Vec<f64> = x.iter().map(|v| -v.exp()).collect();
        assert!((spearman(&x, &up) - 1.0).abs() < 1.0e-12);
        assert!((spearman(&x, &down) + 1.0).abs() < 1.0e-12);
        assert_eq!(pearson(&x, &[1.0; 20]), 0.0);
    }

    #[test]
    fn spearman_averages_ties_and_is_zero_on_constants() {
        assert_eq!(ranks(&[5.0, 5.0, 5.0, 5.0]), vec![2.5; 4]);
        assert_eq!(ranks(&[10.0, 20.0, 20.0, 30.0]), vec![1.0, 2.5, 2.5, 4.0]);
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let c = [42.0; 5];
        assert_eq!(spearman(&x, &c), 0.0);
        assert_eq!(spearman(&c, &x), 0.0);
    }

    #[test]
    fn two_sided_wilks_sizes_and_bounds_match_exact_binomial_coverage() {
        /// Exact `P(at least m below q_2.5 AND at least m above q_97.5)` = `P(at least 2m in tails)`
        /// approximated via exact order-statistic Beta-binomial tail sum `1 - sum_{j=0}^{2m-1} C(n,j) q^j p^{n-j}`.
        fn two_sided_confidence(n: usize, m: usize) -> f64 {
            let (p, q) = (0.95_f64, 0.05_f64);
            let mut miss = 0.0_f64;
            let mut ln_c = 0.0_f64;
            for j in 0..(2 * m) {
                if j > 0 {
                    ln_c += usize_to_f64(n + 1 - j).ln() - usize_to_f64(j).ln();
                }
                let jf = usize_to_f64(j);
                let nf = usize_to_f64(n);
                miss += (ln_c + jf * q.ln() + (nf - jf) * p.ln()).exp();
            }
            1.0 - miss
        }

        for (i, &n) in WILKS_TWO_SIDED_95_95_SIZES.iter().enumerate() {
            let m = i + 1;
            assert!(two_sided_confidence(n, m) >= 0.95, "order {m}: N = {n}");
            assert!(
                two_sided_confidence(n - 1, m) < 0.95,
                "order {m}: N - 1 = {}",
                n - 1
            );
        }
        let v153: Vec<f64> = (0..153).map(usize_to_f64).collect();
        assert_eq!(
            wilks_two_sided_95_95(&v153[..59]),
            WilksBounds {
                order: 0,
                lower: None,
                upper: None,
            }
        );
        assert_eq!(
            wilks_two_sided_95_95(&v153[..92]),
            WilksBounds {
                order: 0,
                lower: None,
                upper: None,
            }
        );
        assert_eq!(
            wilks_two_sided_95_95(&v153[..93]),
            WilksBounds {
                order: 1,
                lower: Some(0.0),
                upper: Some(92.0),
            }
        );
        assert_eq!(
            wilks_two_sided_95_95(&v153),
            WilksBounds {
                order: 2,
                lower: Some(1.0),
                upper: Some(151.0),
            }
        );
    }

    #[test]
    fn fan_chart_is_pointwise() {
        let time = [0.0, 1.0];
        let series: Vec<Vec<f64>> = (0..59)
            .map(|r| vec![usize_to_f64(r), -usize_to_f64(r)])
            .collect();
        let f = fan_chart(&time, &series);
        assert_eq!(f.upper, vec![Some(58.0), Some(0.0)]);
        assert_eq!(f.lower, vec![Some(0.0), Some(-58.0)]);
    }

    #[test]
    fn wilks_rejects_nan_and_inf_samples() {
        let mut v: Vec<f64> = (0..93).map(usize_to_f64).collect();
        v[10] = f64::NAN;
        let empty = WilksBounds {
            order: 0,
            lower: None,
            upper: None,
        };
        assert_eq!(wilks_95_95(&v), empty);
        assert_eq!(wilks_two_sided_95_95(&v), empty);
        v[10] = f64::INFINITY;
        assert_eq!(wilks_95_95(&v), empty);
        assert_eq!(wilks_two_sided_95_95(&v), empty);
    }
}
