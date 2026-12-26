// SPDX-License-Identifier: MIT

//! Audited internal numeric conversions preserving `atome-viz`'s zero internal dependency
//! policy.

// - functions section                                                                - //

/// Losslessly converts `usize` up to `u32::MAX` to `f64`, rounding larger 64-bit counts.
#[inline]
pub(crate) fn usize_to_f64(x: usize) -> f64 {
    if let Ok(u) = u32::try_from(x) {
        return f64::from(u);
    }
    #[allow(
        clippy::as_conversions,
        clippy::cast_precision_loss,
        reason = "exact for counts <= u32::MAX; large 64-bit counts round to nearest f64 for SVG coordinates"
    )]
    {
        x as f64
    }
}

/// Losslessly widens `u32` to `usize` (enforced at compile time for `>= 32`-bit targets).
#[inline]
pub(crate) const fn u32_to_usize(x: u32) -> usize {
    const {
        assert!(usize::BITS >= 32, "atome-viz requires >= 32-bit usize");
    }
    #[allow(
        clippy::as_conversions,
        reason = "compile-time check guarantees lossless u32 -> usize widening"
    )]
    {
        x as usize
    }
}

/// Converts `i64` tick indices to `f64` (exact up to `2^53`).
#[inline]
pub(crate) fn i64_to_f64(x: i64) -> f64 {
    if let Ok(i) = i32::try_from(x) {
        return f64::from(i);
    }
    #[allow(
        clippy::as_conversions,
        clippy::cast_precision_loss,
        reason = "exact up to 2^53 tick indices; larger values round for SVG tick generation"
    )]
    {
        x as f64
    }
}

/// Truncates a pre-checked `f64` tick index to `i64`.
#[inline]
pub(crate) fn f64_to_i64_trunc(x: f64) -> i64 {
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        reason = "caller checks/clamps nice_ticks exponent bounds before integer conversion"
    )]
    {
        x as i64
    }
}

/// Truncates a finite base-10 exponent from `f64` to `i32`.
#[inline]
pub(crate) fn f64_to_i32_trunc(x: f64) -> i32 {
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        reason = "caller converts base-10 exponent from finite f64 magnitude"
    )]
    {
        x as i32
    }
}

/// Clamps non-finite or negative `f64` inputs to `0` before truncating to `usize`.
#[inline]
pub(crate) fn f64_to_usize_nonneg(x: f64) -> usize {
    let clamped = if x.is_finite() { x.max(0.0) } else { 0.0 };
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "input is non-negative finite value bounded to small index/precision counts"
    )]
    {
        clamped as usize
    }
}

/// Rounds and clamps a finite `f64` color channel into `[0, 255]` (`0` if non-finite).
#[inline]
pub(crate) fn f64_to_u8_clamped(x: f64) -> u8 {
    let clamped = if x.is_finite() {
        x.round().clamp(0.0, 255.0)
    } else {
        0.0
    };
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "value is finite, rounded, and clamped inside [0.0, 255.0]"
    )]
    {
        clamped as u8
    }
}
