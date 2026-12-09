//! The fluid in the pipes: density, dynamic viscosity and specific heat capacity as functions
//! of temperature.
//!
//! [`Fluid::water`] is liquid water by the formulas of Popiel & Wojtkowiak (1998), valid from
//! 0 °C to 150 °C; a temperature outside that range is an error of the solve, never an
//! extrapolation. A custom fluid gives each property as a constant, a linear function of
//! temperature, or a table (linear interpolation inside, linear extrapolation outside, as
//! pandapipes files expect).
//!
//! Popiel, C.O. & Wojtkowiak, J. (1998), "Simple formulas for thermophysical properties of
//! liquid water for heat transfer calculations (from 0 °C to 150 °C)", Heat Transfer
//! Engineering 19(3):87–101, doi:10.1080/01457639808939929.

use crate::units::{Kelvin, ZERO_CELSIUS};

/// One property of a custom fluid as a function of absolute temperature.
#[derive(Clone, Debug, PartialEq)]
pub enum Property {
    /// The same value at every temperature.
    Constant(f64),
    /// `intercept + slope · T` with `T` in kelvin.
    Linear {
        /// Value at 0 K.
        intercept: f64,
        /// Change per kelvin.
        slope: f64,
    },
    /// `(temperature in K, value)` points, strictly increasing in temperature; at least two.
    Table(Vec<(f64, f64)>),
}

impl Property {
    fn at(&self, t: f64) -> f64 {
        match self {
            Property::Constant(v) => *v,
            Property::Linear { intercept, slope } => intercept + slope * t,
            Property::Table(points) => interpolate(points, t),
        }
    }

    /// The integral from `t0` to `t1` (exact for every kind).
    fn integral(&self, t0: f64, t1: f64) -> f64 {
        match self {
            Property::Constant(v) => v * (t1 - t0),
            Property::Linear { intercept, slope } => {
                intercept * (t1 - t0) + slope * (t1 * t1 - t0 * t0) / 2.0
            }
            Property::Table(points) => {
                // Piecewise linear: integrate segment by segment, with the end segments
                // extended beyond the table.
                let (lo, hi, sign) = if t0 <= t1 { (t0, t1, 1.0) } else { (t1, t0, -1.0) };
                let mut cuts: Vec<f64> = vec![lo];
                cuts.extend(points.iter().map(|p| p.0).filter(|&x| x > lo && x < hi));
                cuts.push(hi);
                let total: f64 = cuts
                    .windows(2)
                    .map(|w| match w {
                        [a, b] => f64::midpoint(interpolate(points, *a), interpolate(points, *b)) * (b - a),
                        _ => 0.0,
                    })
                    .sum();
                sign * total
            }
        }
    }

    /// Whether the definition is usable: finite numbers, a table of two or more increasing
    /// points.
    pub(crate) fn is_well_formed(&self) -> bool {
        match self {
            Property::Constant(v) => v.is_finite(),
            Property::Linear { intercept, slope } => intercept.is_finite() && slope.is_finite(),
            Property::Table(points) => {
                points.len() >= 2
                    && points.iter().all(|(t, v)| t.is_finite() && v.is_finite())
                    && points.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0))
            }
        }
    }
}

fn interpolate(points: &[(f64, f64)], t: f64) -> f64 {
    let n = points.len();
    let i = points.partition_point(|p| p.0 <= t).clamp(1, n.saturating_sub(1).max(1));
    match (points.get(i - 1), points.get(i)) {
        (Some(&(t0, v0)), Some(&(t1, v1))) => v0 + (v1 - v0) * (t - t0) / (t1 - t0),
        (Some(&(_, v0)), None) => v0,
        _ => f64::NAN,
    }
}

#[derive(Clone, Debug, PartialEq)]
enum Kind {
    Water,
    Custom { density: Property, viscosity: Property, heat_capacity: Property },
}

/// A liquid: water, or properties given by the user or a pandapipes file.
#[derive(Clone, Debug, PartialEq)]
pub struct Fluid {
    name: String,
    kind: Kind,
}

impl Default for Fluid {
    fn default() -> Fluid {
        Fluid::water()
    }
}

/// Lower and upper limit of the water formulas, in kelvin.
const WATER_RANGE: (f64, f64) = (ZERO_CELSIUS, ZERO_CELSIUS + 150.0);

impl Fluid {
    /// Liquid water, 0 °C to 150 °C (Popiel & Wojtkowiak 1998).
    #[must_use]
    pub fn water() -> Fluid {
        Fluid { name: "water".into(), kind: Kind::Water }
    }

    /// A liquid with constant density (kg/m³), dynamic viscosity (Pa·s) and specific heat
    /// capacity (J/(kg·K)).
    #[must_use]
    pub fn constant(density: f64, viscosity: f64, heat_capacity: f64) -> Fluid {
        Fluid::custom(
            "constant",
            Property::Constant(density),
            Property::Constant(viscosity),
            Property::Constant(heat_capacity),
        )
    }

    /// A liquid with each property given as a function of temperature.
    #[must_use]
    pub fn custom(name: &str, density: Property, viscosity: Property, heat_capacity: Property) -> Fluid {
        Fluid { name: name.into(), kind: Kind::Custom { density, viscosity, heat_capacity } }
    }

    /// The fluid's name.
    #[must_use]
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Whether this is the built-in water.
    #[must_use]
    pub fn is_water(&self) -> bool {
        self.kind == Kind::Water
    }

    /// The temperature range in which the properties are defined, in kelvin; `None` for a
    /// custom fluid (whose properties are checked to be positive instead).
    #[must_use]
    pub fn range(&self) -> Option<(Kelvin, Kelvin)> {
        match self.kind {
            Kind::Water => Some((Kelvin(WATER_RANGE.0), Kelvin(WATER_RANGE.1))),
            Kind::Custom { .. } => None,
        }
    }

    /// Density in kg/m³ at `t`.
    #[must_use]
    pub fn density(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for ρ(t), t in °C.
                let t = water_celsius(t.0);
                999.796_84 + 0.068_317_355 * t - 0.010_740_248 * t * t + 0.000_821_409_05 * t.powf(2.5)
                    - 2.303_098_8e-5 * t * t * t
            }
            Kind::Custom { density, .. } => density.at(t.0),
        }
    }

    /// Dynamic viscosity in Pa·s at `t`.
    #[must_use]
    pub fn viscosity(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for μ(t), t in °C.
                let t = water_celsius(t.0);
                1.0 / (557.824_68 + 19.408_782 * t + 0.136_045_9 * t * t - 3.116_083_2e-4 * t * t * t)
            }
            Kind::Custom { viscosity, .. } => viscosity.at(t.0),
        }
    }

    /// Specific heat capacity in J/(kg·K) at `t`.
    #[must_use]
    pub fn heat_capacity(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for c_p(t), t in °C, kJ/(kg·K).
                let t = water_celsius(t.0);
                1e3 * (4.217_435_6 - 0.005_618_162_5 * t + 0.001_299_252_8 * t.powf(1.5)
                    - 0.000_115_353_53 * t * t
                    + 4.149_64e-6 * t.powf(2.5))
            }
            Kind::Custom { heat_capacity, .. } => heat_capacity.at(t.0),
        }
    }

    /// Specific enthalpy in J/kg relative to 0 °C: the integral of the heat capacity. Heat
    /// flows are differences of it, so heat delivered, drawn and lost add up.
    #[must_use]
    pub fn enthalpy(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Integral of the Popiel & Wojtkowiak (1998) c_p(t); linear beyond the range.
                let h = |t: f64| {
                    1e3 * (4.217_435_6 * t - 0.005_618_162_5 * t * t / 2.0
                        + 0.001_299_252_8 * t.powf(2.5) / 2.5
                        - 0.000_115_353_53 * t * t * t / 3.0
                        + 4.149_64e-6 * t.powf(3.5) / 3.5)
                };
                let tc = t.0 - ZERO_CELSIUS;
                let clamped = water_celsius(t.0);
                h(clamped) + self.heat_capacity(t) * (tc - clamped)
            }
            Kind::Custom { heat_capacity, .. } => heat_capacity.integral(ZERO_CELSIUS, t.0),
        }
    }

    /// The temperature at which the specific enthalpy is `h` (J/kg), starting the search at
    /// `guess`.
    pub(crate) fn temperature_at(&self, h: f64, guess: Kelvin) -> Kelvin {
        let mut t = guess.0;
        for _ in 0..8 {
            let cp = self.heat_capacity(Kelvin(t));
            let step = (self.enthalpy(Kelvin(t)) - h) / cp;
            t -= step;
            // Also stops on NaN.
            if step.is_nan() || step.abs() <= 1e-12 {
                break;
            }
        }
        Kelvin(t)
    }

    /// The custom properties, if any (for validation and serialisation).
    pub(crate) fn properties(&self) -> Option<[(&'static str, &Property); 3]> {
        match &self.kind {
            Kind::Water => None,
            Kind::Custom { density, viscosity, heat_capacity } => {
                Some([("density", density), ("viscosity", viscosity), ("heat_capacity", heat_capacity)])
            }
        }
    }

    /// Whether all three properties are finite and positive at `t`.
    pub(crate) fn valid_at(&self, t: Kelvin) -> bool {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        ok(self.density(t)) && ok(self.viscosity(t)) && ok(self.heat_capacity(t))
    }
}

/// Celsius clamped into the water formulas' range: properties are only ever evaluated inside
/// it; temperatures outside are reported by the solve.
fn water_celsius(t: f64) -> f64 {
    (t.clamp(WATER_RANGE.0, WATER_RANGE.1)) - ZERO_CELSIUS
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::celsius;

    #[test]
    fn water_matches_reference_values() {
        // IAPWS-95 at 0.1 MPa: 20 °C ρ = 998.21 kg/m³, μ = 1.0016 mPa·s, c_p = 4184.1 J/(kg·K);
        // 80 °C ρ = 971.79, μ = 0.3544 mPa·s, c_p = 4196.4.
        let w = Fluid::water();
        let rel = |a: f64, b: f64| ((a - b) / b).abs();
        assert!(rel(w.density(celsius(20.0)), 998.21) < 2e-4);
        assert!(rel(w.viscosity(celsius(20.0)), 1.0016e-3) < 2e-3);
        assert!(rel(w.heat_capacity(celsius(20.0)), 4184.1) < 1e-3);
        assert!(rel(w.density(celsius(80.0)), 971.79) < 2e-4);
        assert!(rel(w.viscosity(celsius(80.0)), 0.3544e-3) < 2e-3);
        assert!(rel(w.heat_capacity(celsius(80.0)), 4196.4) < 1e-3);
    }

    #[test]
    fn enthalpy_integrates_heat_capacity() {
        let w = Fluid::water();
        let (a, b) = (celsius(40.0), celsius(90.0));
        let mut numeric = 0.0;
        let n = 10_000;
        for i in 0..n {
            let t = a.0 + (b.0 - a.0) * (f64::from(i) + 0.5) / f64::from(n);
            numeric += w.heat_capacity(Kelvin(t)) * (b.0 - a.0) / f64::from(n);
        }
        assert!(((w.enthalpy(b) - w.enthalpy(a)) - numeric).abs() < 1e-6 * numeric);
        let t = w.temperature_at(w.enthalpy(celsius(61.3)), celsius(80.0));
        assert!((t.0 - celsius(61.3).0).abs() < 1e-9);
        let c = Fluid::custom(
            "t",
            Property::Constant(1000.0),
            Property::Constant(1e-3),
            Property::Table(vec![(300.0, 4000.0), (350.0, 4200.0)]),
        );
        let h = c.enthalpy(Kelvin(320.0)) - c.enthalpy(Kelvin(310.0));
        // c_p is linear: its mean over 310–320 K is c_p(315 K) = 4060 J/(kg·K).
        assert!((h - 10.0 * 4060.0).abs() < 1e-6);
    }

    #[test]
    fn tables_interpolate_and_extrapolate() {
        let p = Property::Table(vec![(300.0, 1.0), (310.0, 2.0), (320.0, 4.0)]);
        assert!((p.at(305.0) - 1.5).abs() < 1e-12);
        assert!((p.at(315.0) - 3.0).abs() < 1e-12);
        assert!((p.at(290.0) - 0.0).abs() < 1e-12);
        assert!((p.at(330.0) - 6.0).abs() < 1e-12);
        assert!(p.is_well_formed());
        assert!(!Property::Table(vec![(300.0, 1.0)]).is_well_formed());
    }
}
