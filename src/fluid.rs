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
//! A gas ([`Fluid::mixture`], [`Fluid::methane`], [`Fluid::hydrogen`]) follows GERG-2008
//! (Kunz, O. & Wagner, W. (2012), Journal of Chemical & Engineering Data 57(11):3032–3091; ISO
//! 20765-2) up to 350 bar absolute; its density is
//! `ρ = p·M/(Z·R·T)` at absolute pressure `p`. The equation's uncertainty for the density of
//! natural gas is 0.1 % below 350 bar. The viscosity comes from the dilute gases (Wilke 1950)
//! and the density (Jossi, Stiel & Thodos 1962). [`Fluid::ideal_gas`] and
//! [`Fluid::linear_gas`] take constants of your own.

use crate::gerg::{Component, DenseViscosity, Fractions, Isotherm, dilute_viscosity};
use crate::units::{ATMOSPHERE, JoulesPerCubicMetre, Kelvin, Pascals, ZERO_CELSIUS};

/// The molar gas constant, J/(mol·K) (exact in the SI since 2019).
pub const R: f64 = 8.314_462_618;

/// Normal conditions of a gas's normal volume: 0 °C and 1.01325 bar (DIN 1343).
pub const NORMAL: (Kelvin, Pascals) = (Kelvin(ZERO_CELSIUS), Pascals(ATMOSPHERE));

/// Density of dry air at [`NORMAL`], kg/m³ (ISO 6976:2016).
pub(crate) const AIR: f64 = 1.292_923;

/// Temperature range of a gas network's ground temperature, kelvin.
const GAS_RANGE: (f64, f64) = (ZERO_CELSIUS - 20.0, ZERO_CELSIUS + 50.0);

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
    pub(crate) fn at(&self, t: f64) -> f64 {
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

/// How a gas's compressibility factor and viscosity depend on pressure and temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Gas {
    /// A normal density and the K number `K = Z/Z_n = k0 + slope·p` with `p` absolute in Pa.
    Linear {
        /// kg/m³ at [`NORMAL`].
        normal_density: f64,
        /// Pa·s.
        viscosity: f64,
        k0: f64,
        slope: f64,
    },
    /// The GERG equation of state, with the mole fractions as given.
    Mixture(Fractions),
}

impl Gas {
    /// The gas at `t`, ready for many pressures.
    pub fn at(&self, t: Kelvin) -> GasAt {
        match *self {
            // ρ = p·M/(K·R·T) with M = ρ_n·R·T_n/p_n is ρ_n·(p/p_n)·(T_n/T)/K.
            Gas::Linear { normal_density, viscosity, k0, slope } => GasAt {
                t: t.0,
                molar_mass: normal_density * R * NORMAL.0.0 / NORMAL.1.0,
                viscosity,
                law: GasLaw::Linear { k0, slope },
            },
            Gas::Mixture(given) => {
                let sum: f64 = given.iter().sum();
                let x = given.map(|v| v / sum);
                GasAt {
                    t: t.0,
                    molar_mass: crate::gerg::molar_mass(&x),
                    viscosity: dilute_viscosity(&x, t.0),
                    law: GasLaw::Mixture(Box::new((Isotherm::new(&x, t.0), DenseViscosity::new(&x)))),
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
enum GasLaw {
    Linear { k0: f64, slope: f64 },
    Mixture(Box<(Isotherm, DenseViscosity)>),
}

/// A gas at one temperature.
#[derive(Clone, Debug)]
pub(crate) struct GasAt {
    /// K.
    t: f64,
    /// kg/mol; for a linear gas the one an ideal gas of its normal density has.
    pub molar_mass: f64,
    /// Pa·s at low pressure.
    viscosity: f64,
    law: GasLaw,
}

impl GasAt {
    /// Compressibility factor (K number of a linear gas) at `p` Pa absolute; `NaN` where a
    /// mixture has no gas state.
    pub fn compressibility(&self, p: f64) -> f64 {
        match &self.law {
            GasLaw::Linear { k0, slope } => k0 + slope * p,
            GasLaw::Mixture(m) => m.0.compressibility(p),
        }
    }

    /// kg/m³ at `p` Pa absolute and compressibility `z`.
    pub fn density(&self, p: f64, z: f64) -> f64 {
        p * self.molar_mass / (z * R * self.t)
    }

    /// Pa·s at `p` Pa absolute and compressibility `z`.
    pub fn viscosity(&self, p: f64, z: f64) -> f64 {
        match &self.law {
            GasLaw::Linear { .. } => self.viscosity,
            GasLaw::Mixture(m) => self.viscosity + m.1.excess(p / (z * R * self.t)),
        }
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

    /// A real gas of `components` with their mole fractions, such as natural gas with hydrogen.
    /// The fractions add up to 1 within 0.001, which validation checks, and are scaled to 1;
    /// fractions of a component given twice add up.
    ///
    /// ```
    /// use pipegrid::prelude::*;
    /// use pipegrid::{Component, Fluid};
    ///
    /// let blend = Fluid::mixture(
    ///     "natural gas with 20 % hydrogen",
    ///     &[
    ///         (Component::Methane, 0.76),
    ///         (Component::Ethane, 0.03),
    ///         (Component::Nitrogen, 0.01),
    ///         (Component::Hydrogen, 0.20),
    ///     ],
    /// );
    /// let z = blend.compressibility(bar(70.0), celsius(10.0));
    /// assert!((z - 0.919).abs() < 1e-3);
    /// ```
    ///
    /// The dew point is not computed: only a pressure at which no gas can exist is an error.
    #[must_use]
    pub fn mixture(name: &str, components: &[(Component, f64)]) -> Fluid {
        let mut x: Fractions = [0.0; 18];
        for &(c, fraction) in components {
            if let Some(v) = x.get_mut(c as usize) {
                *v += fraction;
            }
        }
        Fluid::gas(name, Gas::Mixture(x))
    }

    /// Pure methane.
    #[must_use]
    pub fn methane() -> Fluid {
        Fluid::mixture("methane", &[(Component::Methane, 1.0)])
    }

    /// Pure hydrogen.
    #[must_use]
    pub fn hydrogen() -> Fluid {
        Fluid::mixture("hydrogen", &[(Component::Hydrogen, 1.0)])
    }

    /// An ideal gas (`Z = 1`) of molar mass `molar_mass` (kg/mol) and dynamic viscosity
    /// `viscosity` (Pa·s, at every temperature).
    #[must_use]
    pub fn ideal_gas(name: &str, molar_mass: f64, viscosity: f64) -> Fluid {
        let normal_density = NORMAL.1.0 * molar_mass / (R * NORMAL.0.0);
        Fluid::linear_gas(name, normal_density, viscosity, 1.0, 0.0)
    }

    /// A gas given by its density at normal conditions (kg/m³ at 0 °C and 1.01325 bar), its
    /// dynamic viscosity (Pa·s) and a K number linear in the absolute pressure,
    /// `K = Z/Z_n = k0 + slope·p` (`slope` per Pa), at every temperature: STANET's gas model.
    /// Its density is `ρ = ρ_n·(p/p_n)·(T_n/T)/K` (Cerbe, G. & Lendt, B. (2017), Grundlagen der
    /// Gastechnik, Hanser, ch. 1).
    #[must_use]
    pub fn linear_gas(name: &str, normal_density: f64, viscosity: f64, k0: f64, slope: f64) -> Fluid {
        Fluid::gas(name, Gas::Linear { normal_density, viscosity, k0, slope })
    }

    /// What several gases mix to, with mole fractions that add up to 1.
    pub(crate) fn blend(x: Fractions) -> Fluid {
        Fluid::gas("mixture", Gas::Mixture(x))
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

    /// A gas's molar mass in kg/mol; `None` for a liquid. A [`Fluid::linear_gas`] has the one of
    /// an ideal gas of its normal density.
    #[must_use]
    pub fn molar_mass(&self) -> Option<f64> {
        self.gas_at(NORMAL.0).map(|g| g.molar_mass)
    }

    /// The gas at `t`, if this is one.
    pub(crate) fn gas_at(&self, t: Kelvin) -> Option<GasAt> {
        self.gas_properties().map(|g| g.at(t))
    }

    /// A gas's compressibility factor `Z` at absolute pressure `pressure` and temperature `t`;
    /// 1 for an ideal gas, the K number of a [`Fluid::linear_gas`], `NaN` for a liquid and where a
    /// mixture has no gas state.
    #[must_use]
    pub fn compressibility(&self, pressure: Pascals, t: Kelvin) -> f64 {
        self.gas_at(t).map_or(f64::NAN, |g| g.compressibility(pressure.0))
    }

    /// A gas's density in kg/m³ at absolute pressure `pressure` and temperature `t`, `p·M/(Z·R·T)`;
    /// `NaN` for a liquid.
    #[must_use]
    pub fn gas_density(&self, pressure: Pascals, t: Kelvin) -> f64 {
        self.gas_at(t).map_or(f64::NAN, |g| g.density(pressure.0, g.compressibility(pressure.0)))
    }

    /// A gas's dynamic viscosity in Pa·s at absolute pressure `pressure` and temperature `t`;
    /// `NaN` for a liquid.
    #[must_use]
    pub fn gas_viscosity(&self, pressure: Pascals, t: Kelvin) -> f64 {
        self.gas_at(t).map_or(f64::NAN, |g| g.viscosity(pressure.0, g.compressibility(pressure.0)))
    }

    /// A gas's density at normal conditions (0 °C, 1.01325 bar), kg/m³; `NaN` for a liquid.
    #[must_use]
    pub fn normal_density(&self) -> f64 {
        match self.gas_properties() {
            Some(&Gas::Linear { normal_density, .. }) => normal_density,
            _ => self.gas_density(NORMAL.1, NORMAL.0),
        }
    }

    /// The mole fraction of `component`; 0 in a liquid and in a gas without a composition.
    #[must_use]
    pub fn fraction(&self, component: Component) -> f64 {
        self.fractions().and_then(|x| x.get(component as usize).copied()).unwrap_or(0.0)
    }

    /// A gas's mole fractions, scaled to 1.
    pub(crate) fn fractions(&self) -> Option<Fractions> {
        match self.gas_properties()? {
            Gas::Linear { .. } => None,
            Gas::Mixture(given) => {
                let sum: f64 = given.iter().sum();
                Some(given.map(|v| v / sum))
            }
        }
    }

    /// The superior calorific value: the heat of burning a normal cubic metre with the water
    /// condensed (ISO 6976:2016; combustion at 25 °C, volume at 0 °C and 1.01325 bar). `None`
    /// without a composition.
    ///
    /// ```
    /// use pipegrid::Fluid;
    /// let h = Fluid::methane().calorific_value().unwrap();
    /// assert!((h.kwh_per_m3() - 11.06).abs() < 0.01);
    /// ```
    #[must_use]
    pub fn calorific_value(&self) -> Option<JoulesPerCubicMetre> {
        self.calorific_value_at(self.normal_density())
    }

    /// [`Fluid::calorific_value`] with the normal density already known.
    pub(crate) fn calorific_value_at(&self, normal_density: f64) -> Option<JoulesPerCubicMetre> {
        let x = self.fractions()?;
        let volume = crate::gerg::molar_mass(&x) / normal_density;
        Some(JoulesPerCubicMetre(crate::gerg::combustion(&x) / volume))
    }

    /// The density relative to dry air, both at normal conditions (air 1.292923 kg/m³,
    /// ISO 6976:2016). `None` for a liquid.
    #[must_use]
    pub fn relative_density(&self) -> Option<f64> {
        self.is_gas().then(|| self.normal_density() / AIR)
    }

    /// The superior Wobbe index, calorific value over the root of the relative density: gases of
    /// the same index give a burner the same power. `None` without a composition.
    #[must_use]
    pub fn wobbe_index(&self) -> Option<JoulesPerCubicMetre> {
        Some(JoulesPerCubicMetre(self.calorific_value()?.0 / self.relative_density()?.sqrt()))
    }

    /// The highest absolute pressure of a gas's compressibility model: 350 bar for a mixture,
    /// `None` for an ideal or linear gas (whose `K` is checked to stay positive) or a liquid.
    #[must_use]
    pub fn max_pressure(&self) -> Option<Pascals> {
        match self.gas_properties()? {
            Gas::Linear { .. } => None,
            Gas::Mixture(_) => Some(Pascals(crate::gerg::MAX_PRESSURE)),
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

    /// The absolute pressure below which water boils at `t`; `None` for a liquid not named
    /// "water", whose vapour pressure is not known, and for a gas. Saturation pressure of IAPWS-IF97, eq. 30
    /// (Wagner, W. et al. (2000), The IAPWS Industrial Formulation 1997, J. Eng. Gas Turbines
    /// Power 122(1):150–184, doi:10.1115/1.483186).
    #[must_use]
    pub fn vapour_pressure(&self, t: Kelvin) -> Option<Pascals> {
        if self.is_gas() || self.name != "water" {
            return None;
        }
        // The range of the equation: the triple point to the critical point.
        let t = t.0.clamp(273.15, 647.096);
        let x = t - 0.238_555_575_678_49 / (t - 650.175_348_447_98);
        let a = x * x + 1_167.052_145_276_7 * x - 724_213.167_032_06;
        let b = -17.073_846_940_092 * x * x + 12_020.824_702_47 * x - 3_232_555.032_233_3;
        let c = 14.915_108_613_53 * x * x - 4_823.265_736_159_1 * x + 405_113.405_420_57;
        let root = 2.0 * c / (-b + (b * b - 4.0 * a * c).sqrt());
        Some(Pascals(1e6 * root * root * root * root))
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

    /// Dynamic viscosity in Pa·s at `t` (for a gas: at 1.01325 bar absolute).
    #[must_use]
    pub fn viscosity(&self, t: Kelvin) -> f64 {
        match &self.kind {
            Kind::Water => {
                // Popiel & Wojtkowiak (1998), eq. for μ(t), t in °C.
                let t = water_celsius(t.0);
                1.0 / (557.824_68 + 19.408_782 * t + 0.136_045_9 * t * t - 3.116_083_2e-4 * t * t * t)
            }
            Kind::Custom { viscosity, .. } => viscosity.at(t.0),
            Kind::Gas(_) => self.gas_viscosity(NORMAL.1, t),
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
        // Newton's method, which seldom needs more than four steps. Enthalpy rises with
        // temperature, so each one also bounds the root: where a sharp peak of the heat capacity
        // keeps it from settling, a step that leaves the bounds halves them instead.
        let mut t = guess.0;
        let (mut below, mut above) = (f64::NEG_INFINITY, f64::INFINITY);
        for i in 0..200 {
            let excess = self.enthalpy(Kelvin(t)) - h;
            if excess > 0.0 {
                above = above.min(t);
            } else {
                below = below.max(t);
            }
            let step = excess / self.heat_capacity(Kelvin(t));
            let next = t - step;
            let halved = f64::midpoint(below, above);
            t = if i >= 7 && (next <= below || next >= above) && halved.is_finite() { halved } else { next };
            // Also stops on NaN. After eight steps only a peak keeps it from round-off.
            if step.is_nan() || step.abs() <= if i < 7 { 1e-12 } else { 1e-9 } {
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

    /// Whether `t` and all properties at it are finite and positive.
    pub(crate) fn valid_at(&self, t: Kelvin) -> bool {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        if !ok(t.0) {
            return false;
        }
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
    fn vapour_pressure_matches_iapws() {
        // The verification values of IAPWS-IF97, table 35 (300 K), and the normal boiling point.
        let w = Fluid::water();
        let p = |t| w.vapour_pressure(t).unwrap().0;
        assert!((p(Kelvin(300.0)) / 3_536.589_41 - 1.0).abs() < 1e-8);
        assert!((p(Kelvin(373.124)) / 101_325.0 - 1.0).abs() < 1e-3);
        assert!(Fluid::constant(1000.0, 1e-3, 4180.0).vapour_pressure(Kelvin(300.0)).is_none());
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
        let t = celsius(15.0);
        // Normal density of methane, 0.7175 kg/m³ (ISO 6976:2016, ideal 0.7158).
        let rho = Fluid::methane().normal_density();
        assert!((rho - 0.7175).abs() < 1e-4, "{rho}");
        let ideal = Fluid::ideal_gas("x", 0.016, 1e-5);
        assert!((ideal.compressibility(Pascals(1e6), t) - 1.0).abs() < 1e-15);
        assert!((ideal.gas_density(Pascals(1e5), t) - 1e5 * 0.016 / (R * t.0)).abs() < 1e-12);
        assert!(Fluid::water().gas_density(Pascals(1e5), t).is_nan());
        assert_eq!(Fluid::hydrogen().max_pressure(), Some(Pascals(350e5)));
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
