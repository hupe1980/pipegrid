//! Physical quantities at the public boundary.
//!
//! Every quantity that enters or leaves the crate carries its unit in its type: a length is
//! [`Metres`], never a bare `f64`. Each type holds its SI value; constructors read like the
//! quantity a planner writes (`bar(6.0)`, `celsius(80.0)`, `mm(100.0)`, `kw(200.0)`), and
//! accessors give it back in the same units (`.bar()`, `.celsius()`, `.kw()`). In files and
//! tables the same quantities are plain numbers whose name carries the unit (`p_bar`, `t_c`,
//! `mdot_kg_per_s`).
//!
//! Pressures are **gauge** pressures, relative to the atmosphere at the junction's height above
//! sea level ([`atmosphere`]: 101 325 Pa at sea level), as in district-heating, gas and
//! pandapipes practice.

use core::fmt;
use core::ops::{Add, Neg, Sub};

macro_rules! unit {
    ($(#[$doc:meta])* $name:ident, $symbol:literal) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
        pub struct $name(pub f64);

        impl $name {
            /// The value in the SI unit of this type.
            #[must_use]
            pub const fn value(self) -> f64 {
                self.0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                match f.precision() {
                    Some(p) => write!(f, "{:.*} {}", p, self.0, $symbol),
                    None => write!(f, "{} {}", self.0, $symbol),
                }
            }
        }

        impl Add for $name {
            type Output = $name;
            fn add(self, rhs: $name) -> $name {
                $name(self.0 + rhs.0)
            }
        }

        impl Sub for $name {
            type Output = $name;
            fn sub(self, rhs: $name) -> $name {
                $name(self.0 - rhs.0)
            }
        }

        impl Neg for $name {
            type Output = $name;
            fn neg(self) -> $name {
                $name(-self.0)
            }
        }
    };
}

unit!(
    /// Gauge pressure (or a pressure difference) in pascals.
    Pascals,
    "Pa"
);
unit!(
    /// Absolute temperature in kelvin.
    Kelvin,
    "K"
);
unit!(
    /// A temperature difference in kelvin.
    KelvinDelta,
    "K"
);
unit!(
    /// Length in metres.
    Metres,
    "m"
);
unit!(
    /// Mass flow in kilograms per second.
    KilogramsPerSecond,
    "kg/s"
);
unit!(
    /// Volume flow in cubic metres per second.
    CubicMetresPerSecond,
    "m³/s"
);
unit!(
    /// Velocity in metres per second.
    MetresPerSecond,
    "m/s"
);
unit!(
    /// Heat or power in watts.
    Watts,
    "W"
);
unit!(
    /// Heat loss per metre of pipe and kelvin of temperature difference, in W/(m·K).
    WattsPerMetreKelvin,
    "W/(m·K)"
);

unit!(
    /// Calorific value of a gas per normal cubic metre, in J/m³.
    JoulesPerCubicMetre,
    "J/m³"
);
unit!(
    /// Heat capacity per metre of pipe, in J/(m·K).
    JoulesPerMetreKelvin,
    "J/(m·K)"
);

/// 0 °C in kelvin.
pub(crate) const ZERO_CELSIUS: f64 = 273.15;
/// Pascals per bar.
pub(crate) const PA_PER_BAR: f64 = 1e5;
/// Standard atmosphere at sea level in pascals.
pub(crate) const ATMOSPHERE: f64 = 101_325.0;

/// The pressure of the ISO 2533 standard atmosphere at `elevation` metres above sea level, Pa:
/// the reference of gauge pressures. In the troposphere, `p = p₀·(1 − L·z/T₀)^(g·M/(R·L))`
/// with `p₀` = 101 325 Pa, `T₀` = 288.15 K, lapse rate `L` = 0.0065 K/m and exponent 5.25588
/// (ISO 2533:1975, Standard Atmosphere). Air at sea level weighs 12.0 Pa per metre.
#[must_use]
pub fn atmosphere(elevation: Metres) -> Pascals {
    Pascals(ATMOSPHERE * crate::math::pow(1.0 - 0.0065 / 288.15 * elevation.0, 5.255_88))
}

/// Pascals.
#[must_use]
pub const fn pa(value: f64) -> Pascals {
    Pascals(value)
}
/// Bar (gauge).
#[must_use]
pub const fn bar(value: f64) -> Pascals {
    Pascals(value * PA_PER_BAR)
}
/// Kelvin (absolute).
#[must_use]
pub const fn kelvin(value: f64) -> Kelvin {
    Kelvin(value)
}
/// Degrees Celsius.
#[must_use]
pub const fn celsius(value: f64) -> Kelvin {
    Kelvin(value + ZERO_CELSIUS)
}
/// A temperature difference in kelvin.
#[must_use]
pub const fn k(value: f64) -> KelvinDelta {
    KelvinDelta(value)
}
/// Metres.
#[must_use]
pub const fn m(value: f64) -> Metres {
    Metres(value)
}
/// Kilometres.
#[must_use]
pub const fn km(value: f64) -> Metres {
    Metres(value * 1e3)
}
/// Millimetres.
#[must_use]
pub const fn mm(value: f64) -> Metres {
    Metres(value * 1e-3)
}
/// Kilograms per second.
#[must_use]
pub const fn kg_per_s(value: f64) -> KilogramsPerSecond {
    KilogramsPerSecond(value)
}
/// Cubic metres per second.
#[must_use]
pub const fn m3_per_s(value: f64) -> CubicMetresPerSecond {
    CubicMetresPerSecond(value)
}
/// Cubic metres per hour.
#[must_use]
pub const fn m3_per_h(value: f64) -> CubicMetresPerSecond {
    CubicMetresPerSecond(value / 3600.0)
}
/// Metres per second.
#[must_use]
pub const fn m_per_s(value: f64) -> MetresPerSecond {
    MetresPerSecond(value)
}
/// Watts.
#[must_use]
pub const fn w(value: f64) -> Watts {
    Watts(value)
}
/// Kilowatts.
#[must_use]
pub const fn kw(value: f64) -> Watts {
    Watts(value * 1e3)
}
/// Megawatts.
#[must_use]
pub const fn mw(value: f64) -> Watts {
    Watts(value * 1e6)
}
/// Watts per metre and kelvin.
#[must_use]
pub const fn w_per_mk(value: f64) -> WattsPerMetreKelvin {
    WattsPerMetreKelvin(value)
}

/// Heat capacity per metre of pipe in J/(m·K).
#[must_use]
pub const fn j_per_mk(value: f64) -> JoulesPerMetreKelvin {
    JoulesPerMetreKelvin(value)
}

impl Pascals {
    /// The value in bar.
    #[must_use]
    pub const fn bar(self) -> f64 {
        self.0 / PA_PER_BAR
    }
}

impl Kelvin {
    /// The value in degrees Celsius.
    #[must_use]
    pub const fn celsius(self) -> f64 {
        self.0 - ZERO_CELSIUS
    }
}

impl Metres {
    /// The value in millimetres.
    #[must_use]
    pub const fn mm(self) -> f64 {
        self.0 * 1e3
    }
}

impl CubicMetresPerSecond {
    /// The value in cubic metres per hour.
    #[must_use]
    pub const fn m3_per_h(self) -> f64 {
        self.0 * 3600.0
    }
}

impl JoulesPerCubicMetre {
    /// The value in kilowatt-hours per cubic metre.
    #[must_use]
    pub const fn kwh_per_m3(self) -> f64 {
        self.0 / 3.6e6
    }
}

impl Watts {
    /// The value in kilowatts.
    #[must_use]
    pub const fn kw(self) -> f64 {
        self.0 / 1e3
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors_round_trip() {
        assert!((bar(6.0).bar() - 6.0).abs() < 1e-12);
        assert!((celsius(80.0).celsius() - 80.0).abs() < 1e-12);
        assert!((mm(100.0).mm() - 100.0).abs() < 1e-12);
        assert!((kw(200.0).kw() - 200.0).abs() < 1e-12);
        assert!((m3_per_h(36.0).m3_per_h() - 36.0).abs() < 1e-12);
        assert_eq!(format!("{:.1}", bar(1.0)), "100000.0 Pa");
    }
}
