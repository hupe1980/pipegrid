//! Elementary functions that give the same bits on every platform.
//!
//! The platform's mathematical libraries differ between systems in the last bit (Gladman,
//! Innocente, Mather & Zimmermann 2024, *Accuracy of Mathematical Functions in Single, Double,
//! Double Extended, and Quadruple Precision*, HAL hal-03141101). The functions here come from
//! the `libm` crate, a port of musl's library, itself from Sun's fdlibm (1993), or consist of the
//! four operations alone, as [`log`] and [`power`] for the friction of many pipes at once. Square
//! roots and the four operations are correctly rounded everywhere (IEEE 754-2019, §5.4.1) and need
//! no library. Clippy refuses the platform functions (`clippy.toml`).

/// e to the power `x`.
pub(crate) fn exp(x: f64) -> f64 {
    libm::exp(x)
}

/// `exp(x) − 1`, accurate for small `x`.
pub(crate) fn exp_m1(x: f64) -> f64 {
    libm::expm1(x)
}

/// Natural logarithm.
pub(crate) fn ln(x: f64) -> f64 {
    libm::log(x)
}

/// `x` to the power `y`.
pub(crate) fn pow(x: f64, y: f64) -> f64 {
    libm::pow(x, y)
}

/// Natural logarithm of a normal `x > 0` to some 2e-16. Without a branch or a table, so that a loop
/// over it computes several at once: the series of `artanh((m − 1)/(m + 1))` for the mantissa `m`
/// in [√½, √2) (Muller, J.-M. (2016), Elementary Functions, 3rd ed., Birkhäuser, ch. 3 and 11).
#[inline(always)]
#[allow(clippy::inline_always)] // The loops over it are only vectorised inline.
pub(crate) fn log(x: f64) -> f64 {
    /// The bits of √½, from which on the mantissa is counted.
    const HALF_ROOT: u64 = 0x3fe6_a09e_667f_3bcd;
    const LN_2_HIGH: f64 = 0.693_147_180_369_123_8;
    const LN_2_LOW: f64 = 1.908_214_929_270_587_7e-10;
    // x = m·2^e.
    let up = x.to_bits().wrapping_sub(HALF_ROOT) & 0xfff0_0000_0000_0000;
    let m = f64::from_bits(x.to_bits().wrapping_sub(up));
    // The exponent as a number: its bits, made positive, as the last ones of a mantissa.
    let e =
        f64::from_bits(((up ^ (1 << 63)) >> 52) | 0x4330_0000_0000_0000) - (4_503_599_627_370_496.0 + 2048.0);
    let s = (m - 1.0) / (m + 1.0);
    let t = s * s;
    let pair = |a: f64, b: f64| 1.0 / a + t * (1.0 / b);
    let (t2, t4) = (t * t, (t * t) * (t * t));
    let low = (pair(3.0, 5.0) + t2 * pair(7.0, 9.0)) + t4 * (pair(11.0, 13.0) + t2 * pair(15.0, 17.0));
    let a = low + (t4 * t4) * pair(19.0, 21.0);
    e * LN_2_HIGH + (2.0 * s + (2.0 * s * t * a + e * LN_2_LOW))
}

/// `x` to the power `y` for a normal `x > 0`, where the result is within 1e±300: `exp(y·ln x)` with
/// a relative error of some 1e-15 where it is within 1e±6. Without a branch, as [`log`]; the
/// exponential is Taylor's over ±½·ln 2.
#[inline(always)]
#[allow(clippy::inline_always)] // As above.
pub(crate) fn power(x: f64, y: f64) -> f64 {
    use core::f64::consts::{LN_2, LOG2_E};
    /// Adding it leaves a whole number in the last bits of the mantissa.
    const WHOLE: f64 = 6_755_399_441_055_744.0;
    let z = y * log(x);
    // 2^k·exp(r).
    let k = z * LOG2_E + WHOLE;
    let r = z - (k - WHOLE) * LN_2;
    // The terms rⁿ/n! up to n = 13.
    let pair = |a: f64, b: f64| 1.0 / a + r * (1.0 / b);
    let (r2, r4) = (r * r, (r * r) * (r * r));
    let low = (pair(1.0, 1.0) + r2 * pair(2.0, 6.0)) + r4 * (pair(24.0, 120.0) + r2 * pair(720.0, 5_040.0));
    let high = (pair(40_320.0, 362_880.0) + r2 * pair(3_628_800.0, 39_916_800.0))
        + r4 * pair(479_001_600.0, 6_227_020_800.0);
    let p = low + (r4 * r4) * high;
    f64::from_bits(p.to_bits().wrapping_add(k.to_bits() << 52))
}

/// Every `x` to its power `y` ([`power`]).
pub(crate) fn powers(x: &mut [f64], y: &[f64]) {
    for (x, y) in x.iter_mut().zip(y) {
        *x = power(*x, *y);
    }
}

/// Cube root.
pub(crate) fn cbrt(x: f64) -> f64 {
    libm::cbrt(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn powers_are_accurate() {
        for i in 0..200_000 {
            let x = exp(f64::from(i) * 2e-4 - 23.0);
            for y in [0.852, 1.0, 0.5, -0.4, 4.0 / 3.0] {
                let (fast, exact) = (power(x, y), pow(x, y));
                assert!((fast / exact - 1.0).abs() < 1e-14, "{x}^{y}: {fast} {exact}");
            }
            assert!((log(x) - ln(x)).abs() <= 4e-16 * ln(x).abs().max(1e-3), "ln {x}: {} {}", log(x), ln(x));
        }
        for x in [1.0, 2.0, 0.5, core::f64::consts::SQRT_2, core::f64::consts::FRAC_1_SQRT_2, 1e-150, 1e150] {
            assert!((power(x, 1.0) / x - 1.0).abs() < 1e-13, "{x}");
        }
        let mut x = [0.3, 7.0, 1e-9];
        powers(&mut x, &[0.852; 3]);
        assert_eq!(x, [power(0.3, 0.852), power(7.0, 0.852), power(1e-9, 0.852)]);
    }

    #[test]
    fn agrees_with_the_definitions() {
        assert!((exp(1.0) - core::f64::consts::E).abs() < 1e-15);
        assert!((ln(core::f64::consts::E) - 1.0).abs() < 1e-15);
        assert!((pow(2.0, 0.5) - core::f64::consts::SQRT_2).abs() < 1e-15);
    }
}
