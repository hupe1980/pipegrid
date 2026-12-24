//! Elementary functions that give the same bits on every platform.
//!
//! The platform's mathematical libraries differ between systems in the last bit (Gladman,
//! Innocente, Mather & Zimmermann 2024, *Accuracy of Mathematical Functions in Single, Double,
//! Double Extended, and Quadruple Precision*, HAL hal-03141101). Every function here comes from
//! the `libm` crate, a port of musl's library, itself from Sun's fdlibm (1993). Square roots and
//! the four operations are correctly rounded everywhere (IEEE 754-2019, §5.4.1) and need no
//! library. Clippy refuses the platform functions (`clippy.toml`).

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

/// Cube root.
pub(crate) fn cbrt(x: f64) -> f64 {
    libm::cbrt(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn agrees_with_the_definitions() {
        assert!((exp(1.0) - core::f64::consts::E).abs() < 1e-15);
        assert!((ln(core::f64::consts::E) - 1.0).abs() < 1e-15);
        assert!((pow(2.0, 0.5) - core::f64::consts::SQRT_2).abs() < 1e-15);
    }
}
