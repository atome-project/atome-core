// SPDX-License-Identifier: MIT

//! Shared print typography constants, SVG rich-text (`_{...}`/`^{...}`) parsing, glyph-width
//! estimation, Heckbert nice-tick snapping, and colorbar tick formatting for `atome-viz`.

use std::fmt::Write as _;

use crate::cast;

// - constants section                                                                - //

/// Default sans-serif font stack embedded in generated SVG documents.
pub(crate) const SVG_FONT_STACK: &str =
    "Atkinson Hyperlegible Next, Helvetica Neue, Arial, sans-serif";

// Report-figure typography, in SVG px. The reports print a ~760 px chart canvas at about half the
// 160 mm text width (two panels side by side), so 1 px prints at ~0.29 pt: tick and legend labels
// land near 7 pt, axis titles near 7.8 pt and chart titles near 8.6 pt, next to 8.8 pt captions.
// Every chart and heatmap takes its sizes from here so all figures of all documents match.
/// Chart title size.
pub(crate) const FONT_TITLE: f64 = 30.0;
/// Chart subtitle size.
pub(crate) const FONT_SUBTITLE: f64 = 23.0;
/// Axis and colorbar title size.
pub(crate) const FONT_AXIS_TITLE: f64 = 27.0;
/// Tick label size (axes and colorbars).
pub(crate) const FONT_TICK: f64 = 25.0;
/// Legend label size.
pub(crate) const FONT_LEGEND: f64 = 24.0;
/// Floor for labels shrunk to fit their space (about 6 pt printed).
pub(crate) const FONT_MIN: f64 = 21.0;
/// Gridlines: solid hairlines one shade off white (dashed grids read as thresholds).
pub(crate) const GRID_STROKE: &str = "#e2e8f0";
/// Fill of cells that carry no value (e.g. non-fuel assemblies in a power map).
pub(crate) const NO_DATA_RGB: [u8; 3] = [212, 212, 216];

/// Categorical series colors for print charts. Series take slots in this order unless a chart's
/// meaning fixes a colour (e.g. red for the hottest quantity); either way the sequence a chart
/// shows must pass the report's colour-vision check.
///
/// Validated on a white surface: every slot inside the OKLCH lightness band with chroma >= 0.1
/// and at >= 3:1 contrast (thin lines stay visible in print); adjacent slots separated under
/// protanopia and deuteranopia (worst ΔE 8.6, red–green) and for normal vision; the first three
/// slots (blue, red, green) also pairwise, so any three-series chart may use them in any order.
/// Red is never placed next to amber (normal-vision ΔE 14.4, below the floor of 15).
pub const SERIES_COLORS: [&str; 8] = [
    "#2563eb", // 0 blue
    "#dc2626", // 1 red
    "#059669", // 2 green
    "#9333ea", // 3 purple
    "#d97706", // 4 amber
    "#0891b2", // 5 cyan
    "#db2777", // 6 pink
    "#65a30d", // 7 lime
];

// - functions section                                                                - //

/// Appends XML-escaped `s` into `out`, stripping ASCII control chars except `\n` and `\t`.
pub(crate) fn push_escaped_xml(out: &mut String, s: &str) {
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if u32::from(c) < 0x20 && c != '\n' && c != '\t' => {}
            c => out.push(c),
        }
    }
}

/// Escapes XML markup characters and strips ASCII control chars except `\n` and `\t`.
pub(crate) fn escape_xml(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    push_escaped_xml(&mut out, s);
    out
}

/// Run kind produced by the lightweight `_{...}` / `^{...}` rich-text scanner.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ScriptKind {
    Normal,
    Sub,
    Super,
}

/// Splits the leading plain, `_{...}` subscript, or `^{...}` superscript run from `s`.
///
/// Unclosed braces or bare `_`/`^` stay in `ScriptKind::Normal`. Returns `(kind, segment, rest)`.
fn next_rich_segment(s: &str) -> (ScriptKind, &str, &str) {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if (bytes[i] == b'_' || bytes[i] == b'^')
            && bytes.get(i + 1) == Some(&b'{')
            && let Some(rel_end) = s[i + 2..].find('}')
        {
            if i > 0 {
                return (ScriptKind::Normal, &s[..i], &s[i..]);
            }
            let kind = if bytes[i] == b'_' {
                ScriptKind::Sub
            } else {
                ScriptKind::Super
            };
            let content = &s[i + 2..i + 2 + rel_end];
            let rest = &s[i + 3 + rel_end..];
            return (kind, content, rest);
        }
        i += 1;
        // Advance past UTF-8 continuation bytes so the next `&s[i..]` slice cannot panic.
        while i < bytes.len() && !s.is_char_boundary(i) {
            i += 1;
        }
    }
    (ScriptKind::Normal, s, "")
}

/// Renders lightweight `_{...}` subscript and `^{...}` superscript markup as XML-escaped SVG `<tspan>` runs.
pub(crate) fn render_svg_rich_text(s: &str, font_size: f64) -> String {
    let sub_fs = (font_size * 0.72).max(8.5);
    let mut out = String::with_capacity(s.len() + 32);
    let mut rest = s;
    while !rest.is_empty() {
        let (kind, seg, next) = next_rich_segment(rest);
        match kind {
            ScriptKind::Normal => push_escaped_xml(&mut out, seg),
            ScriptKind::Sub => {
                let _ = write!(
                    out,
                    r#"<tspan font-size="{sub_fs:.1}" baseline-shift="sub">"#
                );
                push_escaped_xml(&mut out, seg);
                out.push_str("</tspan>");
            }
            ScriptKind::Super => {
                let _ = write!(
                    out,
                    r#"<tspan font-size="{sub_fs:.1}" baseline-shift="super">"#
                );
                push_escaped_xml(&mut out, seg);
                out.push_str("</tspan>");
            }
        }
        rest = next;
    }
    out
}

/// Strips `_{...}` and `^{...}` braces into plain text for bitmap `plotters` captions.
pub(crate) fn strip_rich_text_plain(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while !rest.is_empty() {
        let (_, seg, next) = next_rich_segment(rest);
        out.push_str(seg);
        rest = next;
    }
    out
}

/// Snaps `range` to a base-10 multiple in `{1, 2, 5, 10} * 10^k` (Heckbert's nice-number rule).
///
/// `round = true` picks the nearest step for tick spacing; `false` rounds upward for extents.
fn nice_num(range: f64, round: bool) -> f64 {
    if range <= 0.0 || !range.is_finite() {
        return 1.0;
    }
    let exp = range.log10().floor();
    let pow10 = 10.0_f64.powf(exp);
    let f = range / pow10;
    let nf = if round {
        if f < 1.5 {
            1.0
        } else if f < 3.0 {
            2.0
        } else if f < 7.0 {
            5.0
        } else {
            10.0
        }
    } else if f <= 1.0 {
        1.0
    } else if f <= 2.0 {
        2.0
    } else if f <= 5.0 {
        5.0
    } else {
        10.0
    };
    nf * pow10
}

/// Generates round tick positions inside `[lo, hi]` for at most roughly `max_ticks` ticks.
///
/// Returns `(ticks, step)`; snaps near-zero residuals (`|t| < 1e-12 * step`) to exact `0.0`.
/// Guards overflowing spans (e.g. `[-1e308, 1e308]`) so tick iteration is always strictly bounded.
pub(crate) fn nice_ticks(lo: f64, hi: f64, max_ticks: usize) -> (Vec<f64>, f64) {
    if !lo.is_finite() || !hi.is_finite() || hi <= lo || max_ticks < 2 {
        return (vec![lo], 1.0);
    }
    let span = hi - lo;
    if !span.is_finite() {
        return (vec![lo, hi], 1.0);
    }
    let step = nice_num(span / cast::usize_to_f64(max_ticks - 1), true);
    if !step.is_finite() || step <= 0.0 {
        return (vec![lo, hi], 1.0);
    }
    let k_lo_f = (lo / step - 1.0e-11).ceil();
    let k_hi_f = (hi / step + 1.0e-11).floor();
    if !k_lo_f.is_finite() || !k_hi_f.is_finite() || k_hi_f < k_lo_f {
        return (vec![lo, hi], step);
    }
    let k_start = cast::f64_to_i64_trunc(k_lo_f);
    let k_end = cast::f64_to_i64_trunc(k_hi_f);
    let max_cap = i64::try_from(max_ticks.saturating_mul(8).max(64)).unwrap_or(1_024);
    if k_end.saturating_sub(k_start) > max_cap {
        return (vec![lo, hi], step);
    }
    let est_cap = usize::try_from(k_end.saturating_sub(k_start).saturating_add(1))
        .unwrap_or(max_ticks);
    let mut ticks = Vec::with_capacity(est_cap);
    for k in k_start..=k_end {
        let mut t = cast::i64_to_f64(k) * step;
        if t.abs() < 1.0e-12 * step {
            t = 0.0;
        }
        if t >= lo - 1.0e-9 * span && t <= hi + 1.0e-9 * span {
            ticks.push(t.clamp(lo, hi));
        }
    }
    if ticks.is_empty() {
        ticks.push(lo);
        ticks.push(hi);
    }
    (ticks, step)
}

/// Estimates rendered SVG advance width in `px` using per-glyph em factors and `0.72` script scale.
pub(crate) fn estimate_text_width(text: &str, font_size: f64, bold: bool) -> f64 {
    let sub_fs = (font_size * 0.72).max(8.5);
    let mut total = 0.0_f64;
    let mut rest = text;
    while !rest.is_empty() {
        let (kind, seg, next) = next_rich_segment(rest);
        let seg_fs = match kind {
            ScriptKind::Normal => font_size,
            ScriptKind::Sub | ScriptKind::Super => sub_fs,
        };
        let units: f64 = seg
            .chars()
            .map(|ch| match ch {
                'i' | 'l' | 'I' | '!' | '|' | '.' | ',' | ':' | ';' | '\'' | ' '
                | '·' => 0.34,
                'f' | 'j' | 'r' | 't' | '(' | ')' | '[' | ']' | '-' | '/' | '\\'
                | '⟨' | '⟩' => 0.44,
                '0'..='9' => 0.62,
                'W' | 'M' | 'm' | 'w' | '%' | '@' | '&' | 'Δ' | 'φ' => 0.84,
                '×' | '−' | '+' | '=' => 0.66,
                'A'..='Z' | '†' => 0.72,
                _ => 0.58,
            })
            .sum();
        let weight_factor = if bold { 1.07 } else { 1.02 };
        total += units * seg_fs * weight_factor;
        rest = next;
    }
    total
}

/// Shrinks `preferred` font size (floor `min_size`) so `text` fits inside `max_width` `px`.
///
/// Floors to `0.1` `px` increments so fitted sizes stay conservative under slight font variance.
pub(crate) fn fit_font_size(
    text: &str,
    preferred: f64,
    min_size: f64,
    max_width: f64,
    bold: bool,
) -> f64 {
    if text.is_empty() || max_width <= 0.0 {
        return preferred;
    }
    let est = estimate_text_width(text, preferred, bold);
    if est <= max_width {
        preferred
    } else {
        let scaled = preferred * (max_width / est);
        (scaled * 10.0).floor() / 10.0
    }
    .clamp(min_size, preferred)
}

/// Picks up to `preferred_max` horizontal ticks whose formatted labels keep at least `14` `px` gap.
///
/// Decrements the target count down to `3` until the narrowest adjacent interval clears `max_lbl_w`.
pub(crate) fn fit_nice_x_ticks(
    lo: f64,
    hi: f64,
    plot_w: f64,
    font_size: f64,
    preferred_max: usize,
) -> (Vec<f64>, Vec<String>) {
    let span = hi - lo;
    for max_t in (3..=preferred_max.max(3)).rev() {
        let (ticks, step) = nice_ticks(lo, hi, max_t);
        let labels: Vec<String> =
            ticks.iter().map(|&t| format_tick_label(t, step)).collect();
        if ticks.len() <= 2 || span <= 0.0 || !span.is_finite() {
            return (ticks, labels);
        }
        let max_lbl_w = labels
            .iter()
            .map(|l| estimate_text_width(l, font_size, false))
            .fold(0.0_f64, f64::max);
        let min_dx = ticks
            .windows(2)
            .map(|w| plot_w * ((w[1] - w[0]) / span))
            .fold(f64::INFINITY, f64::min);
        if min_dx >= max_lbl_w + 14.0 || max_t == 3 {
            return (ticks, labels);
        }
    }
    let (ticks, step) = nice_ticks(lo, hi, 3);
    let labels = ticks.iter().map(|&t| format_tick_label(t, step)).collect();
    (ticks, labels)
}

/// Fast lookup for `10^dec` with `dec` clamped to `4`.
#[inline]
fn pow10_small(dec: usize) -> f64 {
    match dec {
        0 => 1.0,
        1 => 10.0,
        2 => 100.0,
        3 => 1_000.0,
        _ => 10_000.0,
    }
}

/// Formats `v` as `m×10^{e}` rich text with Unicode minus signs and optional trailing-zero trim.
fn format_sci_compact(v: f64, decimals: usize, trim: bool) -> String {
    let mag = v.abs();
    let mut exp = cast::f64_to_i32_trunc(mag.log10().floor());
    let mut mant = v / 10.0_f64.powi(exp);
    let scale = pow10_small(decimals);
    // Carry into the exponent when rounding pushes e.g. 9.999 to 10.00.
    if (mant.abs() * scale).round() >= 10.0 * scale {
        mant /= 10.0;
        exp += 1;
    }
    let mant_str = format!("{mant:.decimals$}");
    let exp_str = if exp < 0 {
        format!("−{}", exp.unsigned_abs())
    } else {
        format!("{exp}")
    };
    if trim && decimals > 0 {
        let trimmed = mant_str.trim_end_matches('0').trim_end_matches('.');
        format!("{trimmed}×10^{{{exp_str}}}")
    } else {
        format!("{mant_str}×10^{{{exp_str}}}")
    }
}

/// Infers fractional decimal digits needed to display `step` cleanly (capped at `4`).
fn step_decimals(step: f64) -> usize {
    let s = step.abs();
    if !s.is_finite() || s >= 1.0 - 1.0e-9 {
        return 0;
    }
    for dec in 1..=4 {
        let scaled = s * pow10_small(dec);
        if (scaled - scaled.round()).abs() <= 1.0e-5 * scaled.abs().max(1.0) {
            return dec;
        }
    }
    cast::f64_to_usize_nonneg(-s.log10().floor()).clamp(1, 4)
}

/// Formats a tick value in fixed notation on `[1e-3, 1e4)` or compact `×10^{e}` otherwise.
///
/// Suppresses `-0` strings and replaces ASCII hyphen-minus with typographic minus (`−`).
pub(crate) fn format_tick_label(val: f64, step: f64) -> String {
    let tol = 1.0e-12 * step.abs().max(1.0e-30);
    if val.abs() < tol {
        return "0".to_owned();
    }
    let mag = val.abs();
    let s = if (1.0e-3..1.0e4).contains(&mag) {
        let dec = step_decimals(step);
        let s = format!("{val:.dec$}");
        if s == "-0" || s.starts_with("-0.") && s[3..].chars().all(|c| c == '0') {
            return "0".to_owned();
        }
        s
    } else {
        format_sci_compact(val, 2, true)
    };
    // Typeset negative values with a true minus sign, as in the document text.
    match s.strip_prefix('-') {
        Some(rest) => format!("−{rest}"),
        None => s,
    }
}

/// Colorbar ticks: round values inside `[v_lo, v_hi]`, each as `(fraction along the bar, label)`.
///
/// Picks 4 to 6 ticks when the range allows it. The ends of the bar are labelled only when they
/// fall on a round value, so every label is a number a reader can quote.
pub(crate) fn colorbar_ticks(v_lo: f64, v_hi: f64) -> Vec<(f64, String)> {
    let span = v_hi - v_lo;
    if !span.is_finite() || span <= 0.0 {
        return vec![(0.5, format_tick_label(v_lo, v_lo.abs().max(1.0)))];
    }
    let mut chosen = nice_ticks(v_lo, v_hi, 5);
    for max_t in [6, 4, 7] {
        if (4..=6).contains(&chosen.0.len()) {
            break;
        }
        let cand = nice_ticks(v_lo, v_hi, max_t);
        if (4..=7).contains(&cand.0.len()) {
            chosen = cand;
        }
    }
    let (ticks, step) = chosen;
    ticks
        .into_iter()
        .map(|t| ((t - v_lo) / span, format_tick_label(t, step)))
        .collect()
}
