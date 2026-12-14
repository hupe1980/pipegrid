//! The fluid in the pipes: a liquid, with density, dynamic viscosity and specific heat
//! capacity as functions of temperature, or a gas.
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
//!
//! A gas ([`Fluid::methane`], [`Fluid::hydrogen`], [`Fluid::ideal_gas`], [`Fluid::real_gas`])
//! has a molar mass, a viscosity and a compressibility factor `Z(p, T)`; its density is
//! `ρ = p·M/(Z·R·T)` at absolute pressure `p`. A real gas follows the virial equation truncated
//! after the second coefficient, `Z = 1 + B(T)·p/(R·T)`, with `B` from the generalised
//! correlation of Abbott, `B·p_c/(R·T_c) = B⁰ + ω·B¹`, `B⁰ = 0.083 − 0.422/T_r^1.6`,
//! `B¹ = 0.139 − 0.172/T_r^4.2` (Smith, J.M., Van Ness, H.C. & Abbott, M.M. (2005),
//! Introduction to Chemical Engineering Thermodynamics, 7th ed., McGraw-Hill, §3.7). Hydrogen
//! takes the quantum-corrected effective critical constants of Gunn, R.D., Chueh, P.L. &
//! Prausnitz, J.M. (1966), "Prediction of thermodynamic properties of dense gas mixtures
//! containing one or more of the quantum gases", `AIChE` Journal 12(5):937–941,
//! doi:10.1002/aic.690120518: `T_c = 43.6 K/(1 + 21.8/(M·T))`, `p_c = 20.5 bar/(1 + 44.2/(M·T))`
//! (M in g/mol, T in K), `ω = 0`. The truncated virial equation holds up to 30 bar absolute,
//! the range a solve accepts; against the NIST reference equations (Lemmon, E.W., `McLinden`,
//! M.O. & Friend, D.G., "Thermophysical Properties of Fluid Systems", NIST Chemistry `WebBook`,
//! SRD 69) it is within 0.1 % for methane and 0.4 % for hydrogen from 1 to 31 bar at 0 to
//! 30 °C. The built-in viscosities are `μ = μ₀·(T/288.15 K)^n` through the NIST values at
//! 1 bar, 10 °C and 15 °C.

use crate::units::{ATMOSPHERE, Kelvin, Pascals, ZERO_CELSIUS};

/// The molar gas constant, J/(mol·K) (exact in the SI since 2019).
pub const R: f64 = 8.314_462_618;

/// Normal conditions of a gas's normal volume: 0 °C and 1.01325 bar (DIN 1343).
pub const NORMAL: (Kelvin, Pascals) = (Kelvin(ZERO_CELSIUS), Pascals(ATMOSPHERE));

/// The highest absolute pressure of the truncated virial equation, 30 bar.
const VIRIAL_LIMIT: f64 = 30e5;

/// Temperature range of a gas network's ground temperature, kelvin.
const GAS_RANGE: (f64, f64) = (ZERO_CELSIUS - 20.0, ZERO_CELSIUS + 50.0);

/// Reference temperature of the gas viscosity law, K.
const T0: f64 = 288.15;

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
    /// The value at `t` K.
    pub(crate) fn value_at(&self, t: f64) -> f64 {
        self.at(t)
    }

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
                // The points strictly inside (lo, hi); the table is sorted.
                let inside = points
                    .get(points.partition_point(|p| p.0 <= lo)..points.partition_point(|p| p.0 < hi))
                    .unwrap_or(&[]);
                let mut prev = (lo, interpolate(points, lo));
                let mut total = 0.0;
                for &(x, v) in inside {
                    total += f64::midpoint(prev.1, v) * (x - prev.0);
                    prev = (x, v);
                }
                total += f64::midpoint(prev.1, interpolate(points, hi)) * (hi - prev.0);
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

/// How a gas's compressibility factor depends on pressure and temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Compressibility {
    /// `Z = 1`.
    Ideal,
    /// Truncated virial equation with Abbott's correlation.
    Virial {
        /// K.
        critical_temperature: f64,
        /// Pa.
        critical_pressure: f64,
        acentric_factor: f64,
    },
    /// As `Virial`, with the effective critical constants of Gunn, Chueh & Prausnitz (1966).
    Hydrogen,
    /// `Z = z0 + slope·p` with `p` absolute in Pa (pandapipes' and STANET's gas model).
    Linear { z0: f64, slope: f64 },
}

/// A gas's properties.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Gas {
    /// kg/mol.
    pub molar_mass: f64,
    /// Viscosity at 288.15 K, Pa·s.
    pub viscosity: f64,
    /// Exponent of the viscosity's temperature dependence.
    pub exponent: f64,
    pub compressibility: Compressibility,
}

impl Gas {
    /// The second virial coefficient in m³/mol at `t` K (zero for an ideal gas).
    fn virial(&self, t: f64) -> f64 {
        let (tc, pc, omega) = match self.compressibility {
            Compressibility::Ideal | Compressibility::Linear { .. } => return 0.0,
            Compressibility::Virial { critical_temperature, critical_pressure, acentric_factor } => {
                (critical_temperature, critical_pressure, acentric_factor)
            }
            Compressibility::Hydrogen => {
                // Gunn, Chueh & Prausnitz (1966), eq. 9 and 10 with M in g/mol.
                let mt = self.molar_mass * 1e3 * t;
                (43.6 / (1.0 + 21.8 / mt), 20.5e5 / (1.0 + 44.2 / mt), 0.0)
            }
        };
        // Smith, Van Ness & Abbott (2005), eq. 3.61–3.66.
        let tr = t / tc;
        let b0 = 0.083 - 0.422 / crate::math::pow(tr, 1.6);
        let b1 = 0.139 - 0.172 / crate::math::pow(tr, 4.2);
        R * tc / pc * (b0 + omega * b1)
    }
}

#[derive(Clone, Debug, PartialEq)]
enum Kind {
    Water,
    Gas(Gas),
    Custom {
        density: Property,
        viscosity: Property,
        heat_capacity: Property,
        /// For a tabulated heat capacity: the enthalpy at each point, so that an enthalpy
        /// integrates one segment only.
        knots: Vec<f64>,
    },
}

/// The fluid: liquid water, a liquid given by the user or a pandapipes file, or a gas.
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
        let knots = match &heat_capacity {
            Property::Table(points) => {
                let mut h = 0.0;
                let mut prev = ZERO_CELSIUS;
                points
                    .iter()
                    .map(|&(x, _)| {
                        h += heat_capacity.integral(prev, x);
                        prev = x;
                        h
                    })
                    .collect()
            }
            _ => Vec::new(),
        };
        Fluid { name: name.into(), kind: Kind::Custom { density, viscosity, heat_capacity, knots } }
    }

    /// Methane (M = 16.0428 g/mol) as a real gas: `T_c` = 190.564 K, `p_c` = 45.992 bar,
    /// `ω` = 0.01142 (Smith, Van Ness & Abbott 2005, Table B.1); viscosity 10.750 µPa·s at
    /// 15 °C, `n` = 0.877 (NIST `WebBook`).
    #[must_use]
    pub fn methane() -> Fluid {
        Fluid::gas(
            "methane",
            Gas {
                molar_mass: 16.0428e-3,
                viscosity: 1.0750e-5,
                // ln(10.750/10.5863) / ln(288.15/283.15): NIST at 15 °C and 10 °C, 1 bar.
                exponent: 0.8767,
                compressibility: Compressibility::Virial {
                    critical_temperature: 190.564,
                    critical_pressure: 45.992e5,
                    acentric_factor: 0.011_42,
                },
            },
        )
    }

    /// Hydrogen (M = 2.01588 g/mol) as a real gas with the effective critical constants of
    /// Gunn, Chueh & Prausnitz (1966); viscosity 8.6927 µPa·s at 15 °C, `n` = 0.692 (NIST
    /// `WebBook`).
    #[must_use]
    pub fn hydrogen() -> Fluid {
        Fluid::gas(
            "hydrogen",
            Gas {
                molar_mass: 2.01588e-3,
                viscosity: 8.6927e-6,
                // ln(8.6927/8.58804) / ln(288.15/283.15): NIST at 15 °C and 10 °C, 1 bar.
                exponent: 0.6920,
                compressibility: Compressibility::Hydrogen,
            },
        )
    }

    /// An ideal gas (`Z = 1`) of molar mass `molar_mass` (kg/mol) and dynamic viscosity
    /// `viscosity` (Pa·s, at every temperature).
    #[must_use]
    pub fn ideal_gas(name: &str, molar_mass: f64, viscosity: f64) -> Fluid {
        Fluid::gas(
            name,
            Gas { molar_mass, viscosity, exponent: 0.0, compressibility: Compressibility::Ideal },
        )
    }

    /// A real gas of molar mass `molar_mass` (kg/mol) and dynamic viscosity `viscosity` (Pa·s,
    /// at every temperature), whose compressibility follows from its critical temperature,
    /// critical pressure (absolute) and acentric factor. For a natural gas, the
    /// pseudo-critical constants of the mixture (Kay's rule: mole-fraction weighted means).
    #[must_use]
    pub fn real_gas(
        name: &str,
        molar_mass: f64,
        viscosity: f64,
        critical_temperature: Kelvin,
        critical_pressure: Pascals,
        acentric_factor: f64,
    ) -> Fluid {
        Fluid::gas(
            name,
            Gas {
                molar_mass,
                viscosity,
                exponent: 0.0,
                compressibility: Compressibility::Virial {
                    critical_temperature: critical_temperature.0,
                    critical_pressure: critical_pressure.0,
                    acentric_factor,
                },
            },
        )
    }

    /// A gas whose compressibility factor is linear in the absolute pressure,
    /// `Z = z0 + slope·p` (`slope` per Pa), at every temperature: the model of pandapipes and
    /// STANET. Molar mass in kg/mol, viscosity in Pa·s.
    #[must_use]
    pub fn linear_gas(name: &str, molar_mass: f64, viscosity: f64, z0: f64, slope: f64) -> Fluid {
        Fluid::gas(
            name,
            Gas {
                molar_mass,
                viscosity,
                exponent: 0.0,
                compressibility: Compressibility::Linear { z0, slope },
            },
        )
    }

    fn gas(name: &str, gas: Gas) -> Fluid {
        Fluid { name: name.into(), kind: Kind::Gas(gas) }
    }

    /// Whether this is a gas.
    #[must_use]
    pub fn is_gas(&self) -> bool {
        matches!(self.kind, Kind::Gas(_))
    }

    /// The gas's properties, if it is one.
    pub(crate) fn gas_properties(&self) -> Option<&Gas> {
        match &self.kind {
            Kind::Gas(g) => Some(g),
            _ => None,
        }
    }

    /// A gas's molar mass in kg/mol; `None` for a liquid.
    #[must_use]
    pub fn molar_mass(&self) -> Option<f64> {
        self.gas_properties().map(|g| g.molar_mass)
    }

    /// A gas's compressibility factor `Z` at absolute pressure `pressure` and temperature `t`;
    /// 1 for an ideal gas, `NaN` for a liquid.
    #[must_use]
    pub fn compressibility(&self, pressure: Pascals, t: Kelvin) -> f64 {
        self.gas_properties().map_or(f64::NAN, |g| match g.compressibility {
            Compressibility::Linear { z0, slope } => z0 + slope * pressure.0,
            _ => 1.0 + g.virial(t.0) * pressure.0 / (R * t.0),
        })
    }

    /// A gas's density in kg/m³ at absolute pressure `pressure` and temperature `t`, `p·M/(Z·R·T)`;
    /// `NaN` for a liquid.
    #[must_use]
    pub fn gas_density(&self, pressure: Pascals, t: Kelvin) -> f64 {
        self.gas_properties()
            .map_or(f64::NAN, |g| pressure.0 * g.molar_mass / (self.compressibility(pressure, t) * R * t.0))
    }

    /// A gas's density at normal conditions (0 °C, 1.01325 bar), kg/m³; `NaN` for a liquid.
    #[must_use]
    pub fn normal_density(&self) -> f64 {
        self.gas_density(NORMAL.1, NORMAL.0)
    }

    /// The highest absolute pressure of a gas's compressibility model: 30 bar for the virial
    /// equation, `None` for an ideal or linear gas (whose `Z` is checked to stay positive) or a
    /// liquid.
    #[must_use]
    pub fn max_pressure(&self) -> Option<Pascals> {
        match self.gas_properties()?.compressibility {
            Compressibility::Ideal | Compressibility::Linear { .. } => None,
            _ => Some(Pascals(VIRIAL_LIMIT)),
        }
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

    /// The temperature range in which the properties are defined, in kelvin (for a gas, the
    /// ground temperatures it accepts, −20 °C to 50 °C); `None` for a custom liquid (whose
    /// properties are checked to be positive instead).
    #[must_use]
    pub fn range(&self) -> Option<(Kelvin, Kelvin)> {
        match self.kind {
            Kind::Water => Some((Kelvin(WATER_RANGE.0), Kelvin(WATER_RANGE.1))),
            Kind::Gas(_) => Some((Kelvin(GAS_RANGE.0), Kelvin(GAS_RANGE.1))),
            Kind::Custom { .. } => None,
        }
    }

    /// Density in kg/m³ at `t` (for a gas: at 1.01325 bar absolute).
    #[must_use]
    pub fn density(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Gas(_) => self.gas_density(NORMAL.1, t),
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for ρ(t), t in °C.
                let t = water_celsius(t.0);
                999.796_84 + 0.068_317_355 * t - 0.010_740_248 * t * t + 0.000_821_409_05 * t * t * t.sqrt()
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
            Kind::Gas(g) => g.viscosity * crate::math::pow(t.0 / T0, g.exponent),
        }
    }

    /// Specific heat capacity in J/(kg·K) at `t`.
    #[must_use]
    pub fn heat_capacity(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for c_p(t), t in °C, kJ/(kg·K).
                let t = water_celsius(t.0);
                1e3 * (4.217_435_6 - 0.005_618_162_5 * t + 0.001_299_252_8 * t * t.sqrt()
                    - 0.000_115_353_53 * t * t
                    + 4.149_64e-6 * t * t * t.sqrt())
            }
            Kind::Custom { heat_capacity, .. } => heat_capacity.at(t.0),
            // Gas networks are isothermal: no heat balance.
            Kind::Gas(_) => f64::NAN,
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
                        + 0.001_299_252_8 * t * t * t.sqrt() / 2.5
                        - 0.000_115_353_53 * t * t * t / 3.0
                        + 4.149_64e-6 * t * t * t * t.sqrt() / 3.5)
                };
                let tc = t.0 - ZERO_CELSIUS;
                let clamped = water_celsius(t.0);
                h(clamped) + self.heat_capacity(t) * (tc - clamped)
            }
            Kind::Custom { heat_capacity: cp @ Property::Table(points), knots, .. } => {
                // From the nearest point at or below `t` (the first point below the table).
                let i = points.partition_point(|p| p.0 <= t.0).saturating_sub(1);
                match (points.get(i), knots.get(i)) {
                    (Some(&(x, _)), Some(&h)) => h + cp.integral(x, t.0),
                    _ => f64::NAN,
                }
            }
            Kind::Custom { heat_capacity, .. } => heat_capacity.integral(ZERO_CELSIUS, t.0),
            Kind::Gas(_) => f64::NAN,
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
            Kind::Water | Kind::Gas(_) => None,
            Kind::Custom { density, viscosity, heat_capacity, .. } => {
                Some([("density", density), ("viscosity", viscosity), ("heat_capacity", heat_capacity)])
            }
        }
    }

    /// Whether all properties are finite and positive at `t`.
    pub(crate) fn valid_at(&self, t: Kelvin) -> bool {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        if self.is_gas() {
            return ok(self.density(t)) && ok(self.viscosity(t));
        }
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
    fn gases_follow_their_models() {
        // NIST WebBook (Lemmon et al.), 15 °C and 16 bar: methane Z = 0.968923, hydrogen 1.009608.
        let t = celsius(15.0);
        let z = Fluid::methane().compressibility(Pascals(16e5), t);
        assert!((z - 0.968_923).abs() < 1e-3, "{z}");
        let z = Fluid::hydrogen().compressibility(Pascals(16e5), t);
        assert!((z - 1.009_608).abs() < 5e-3, "{z}");
        // Normal density of methane, 0.7175 kg/m³ (ideal 0.7158, Z_n = 0.9976).
        let rho = Fluid::methane().normal_density();
        assert!((rho - 0.7175).abs() < 2e-3, "{rho}");
        let ideal = Fluid::ideal_gas("x", 0.016, 1e-5);
        assert!((ideal.compressibility(Pascals(1e6), t) - 1.0).abs() < 1e-15);
        assert!((ideal.gas_density(Pascals(1e5), t) - 1e5 * 0.016 / (R * t.0)).abs() < 1e-12);
        assert!(Fluid::water().gas_density(Pascals(1e5), t).is_nan());
        assert!((Fluid::methane().viscosity(t) - 1.075e-5).abs() < 1e-12);
        assert_eq!(Fluid::hydrogen().max_pressure(), Some(Pascals(30e5)));
        assert_eq!(ideal.max_pressure(), None);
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
