//! The network: junctions and the elements between and at them.
//!
//! Every element is a plain struct with public fields and a constructor that takes what the
//! element cannot do without; optional fields have builder methods with documented defaults.
//! [`Network::add`] returns a typed id (`PipeId`, `ConsumerId`, …), which indexes the network
//! (`net[pipe]`) and the solution (`sol.pipe(pipe)`). An element that is out of service is
//! treated as absent.
//!
//! Direction conventions: a pipe, valve or pump runs `from → to`, and a mass flow in that
//! direction is positive. A consumer takes water at its `inlet` (on the supply line) and
//! returns it at its `outlet` (on the return line); a plant takes it back at its `inlet` (on
//! the return line) and delivers it at its `outlet` (on the supply line).

use core::ops::{Index, IndexMut};

use crate::fluid::Fluid;
use crate::units::{
    CubicMetresPerSecond, JoulesPerMetreKelvin, Kelvin, KelvinDelta, KilogramsPerSecond, Metres, Pascals,
    Watts, WattsPerMetreKelvin, celsius, mm,
};

macro_rules! id {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub struct $name(pub(crate) usize);

        impl $name {
            /// The position in its list.
            #[must_use]
            pub const fn index(self) -> usize {
                self.0
            }

            /// The id of the element at position `index` (whether it exists is checked where
            /// it is used).
            #[must_use]
            pub const fn from_index(index: usize) -> $name {
                $name(index)
            }
        }
    };
}

id!(
    /// A junction.
    JunctionId
);
id!(
    /// A pipe.
    PipeId
);
id!(
    /// A valve.
    ValveId
);
id!(
    /// A pump.
    PumpId
);
id!(
    /// A plant.
    PlantId
);
id!(
    /// A feed.
    FeedId
);
id!(
    /// A sink.
    SinkId
);
id!(
    /// A source.
    SourceId
);
id!(
    /// A consumer.
    ConsumerId
);

/// A point of the network where elements meet.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Junction {
    /// Height above sea level (default 0 m). It sets the hydrostatic pressure differences and
    /// the atmosphere that gauge pressures refer to ([`crate::units::atmosphere`]).
    pub elevation: Metres,
    /// An optional name.
    pub name: Option<String>,
}

impl Junction {
    /// A junction at `elevation` above sea level: `net.add(Junction::at(m(112.0)))`.
    #[must_use]
    pub fn at(elevation: Metres) -> Junction {
        Junction { elevation, name: None }
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Junction {
        self.name = Some(name.into());
        self
    }
}

/// A pipe with friction, minor losses and heat loss to its surroundings.
#[derive(Clone, Debug, PartialEq)]
pub struct Pipe {
    /// Start junction.
    pub from: JunctionId,
    /// End junction.
    pub to: JunctionId,
    /// Length (≥ 0; a zero-length pipe without a loss coefficient is an ideal connection).
    pub length: Metres,
    /// Inner diameter (> 0).
    pub diameter: Metres,
    /// Absolute wall roughness (≥ 0; default 0.1 mm).
    pub roughness: Metres,
    /// Heat loss per metre and kelvin to the surroundings, U′ (≥ 0; default 0, adiabatic).
    pub heat_loss: WattsPerMetreKelvin,
    /// Heat capacity of the wall per metre (≥ 0; default 0). In a time series it delays
    /// temperature fronts; a steady state does not depend on it.
    pub wall_capacity: JoulesPerMetreKelvin,
    /// Temperature of the surroundings (default: the network's ambient temperature).
    pub ambient: Option<Kelvin>,
    /// Sum of minor-loss coefficients ζ of fittings along the pipe (≥ 0; default 0).
    pub loss_coefficient: f64,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Pipe {
    /// A pipe of `length` and inner `diameter` from `from` to `to`; roughness 0.1 mm,
    /// adiabatic, no minor losses.
    #[must_use]
    pub fn new(from: JunctionId, to: JunctionId, length: Metres, diameter: Metres) -> Pipe {
        Pipe {
            from,
            to,
            length,
            diameter,
            roughness: mm(0.1),
            heat_loss: WattsPerMetreKelvin(0.0),
            wall_capacity: JoulesPerMetreKelvin(0.0),
            ambient: None,
            loss_coefficient: 0.0,
            in_service: true,
            name: None,
        }
    }

    /// With absolute wall roughness `roughness`.
    #[must_use]
    pub fn roughness(mut self, roughness: Metres) -> Pipe {
        self.roughness = roughness;
        self
    }

    /// With heat loss coefficient U′ per metre of pipe.
    #[must_use]
    pub fn heat_loss(mut self, heat_loss: WattsPerMetreKelvin) -> Pipe {
        self.heat_loss = heat_loss;
        self
    }

    /// With the heat capacity of its wall per metre: steel holds about 3.9 MJ/(m³·K).
    #[must_use]
    pub fn wall_capacity(mut self, wall_capacity: JoulesPerMetreKelvin) -> Pipe {
        self.wall_capacity = wall_capacity;
        self
    }

    /// With its own surrounding temperature.
    #[must_use]
    pub fn ambient(mut self, ambient: Kelvin) -> Pipe {
        self.ambient = Some(ambient);
        self
    }

    /// With minor-loss coefficient ζ.
    #[must_use]
    pub fn loss_coefficient(mut self, zeta: f64) -> Pipe {
        self.loss_coefficient = zeta;
        self
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Pipe {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Pipe {
        self.in_service = false;
        self
    }
}

/// A valve: open with a minor-loss coefficient, or closed.
#[derive(Clone, Debug, PartialEq)]
pub struct Valve {
    /// Start junction.
    pub from: JunctionId,
    /// End junction.
    pub to: JunctionId,
    /// Inner diameter (> 0).
    pub diameter: Metres,
    /// Minor-loss coefficient ζ when open (≥ 0; default 0: an ideal connection, its two
    /// junctions at one pressure).
    pub loss_coefficient: f64,
    /// Open (default true).
    pub open: bool,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Valve {
    /// An open valve of inner `diameter` without loss.
    #[must_use]
    pub fn new(from: JunctionId, to: JunctionId, diameter: Metres) -> Valve {
        Valve { from, to, diameter, loss_coefficient: 0.0, open: true, in_service: true, name: None }
    }

    /// With minor-loss coefficient ζ.
    #[must_use]
    pub fn loss_coefficient(mut self, zeta: f64) -> Valve {
        self.loss_coefficient = zeta;
        self
    }

    /// Closed.
    #[must_use]
    pub fn closed(mut self) -> Valve {
        self.open = false;
        self
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Valve {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Valve {
        self.in_service = false;
        self
    }
}

/// A pump's lift as a quadratic in volume flow: `lift(V) = a₀ + a₁·V + a₂·V²`, falling.
///
/// Beyond the flow at which the lift reaches zero it stays zero: the pump neither lifts nor
/// resists. For reverse flow the curve goes on with its tangent at zero flow. Both keep it from
/// rising, which the solver's line search needs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PumpCurve {
    /// Lift at zero flow, a₀ (Pa).
    pub a0: f64,
    /// Linear coefficient a₁ (Pa per m³/s).
    pub a1: f64,
    /// Quadratic coefficient a₂ (Pa per (m³/s)²).
    pub a2: f64,
}

impl PumpCurve {
    /// From SI coefficients (Pa, Pa·s/m³, Pa·s²/m⁶).
    #[must_use]
    pub const fn coefficients(a0: f64, a1: f64, a2: f64) -> PumpCurve {
        PumpCurve { a0, a1, a2 }
    }

    /// Through one point (a constant lift), two points (a line) or the least-squares quadratic
    /// through three or more points of (volume flow, lift).
    #[must_use]
    pub fn from_points(points: &[(CubicMetresPerSecond, Pascals)]) -> PumpCurve {
        match points {
            [] => PumpCurve { a0: f64::NAN, a1: 0.0, a2: 0.0 },
            [(_, p)] => PumpCurve { a0: p.0, a1: 0.0, a2: 0.0 },
            [(v0, p0), (v1, p1)] => {
                let a1 = (p1.0 - p0.0) / (v1.0 - v0.0);
                PumpCurve { a0: p0.0 - a1 * v0.0, a1, a2: 0.0 }
            }
            _ => {
                let largest = points.iter().fold(0.0_f64, |m, p| m.max(p.0.0.abs()));
                least_squares_quadratic(points).settled(largest)
            }
        }
    }

    /// A curve fitted to flows up to `largest` without the rise that only round-off gives it.
    pub(crate) fn settled(mut self, largest: f64) -> PumpCurve {
        let negligible = 1e-9 * self.a0;
        if self.a1.abs() * largest + self.a2.abs() * largest * largest <= negligible {
            (self.a1, self.a2) = (0.0, 0.0);
        } else if self.a1 > 0.0 && self.a2 < 0.0 && self.a1 * self.a1 <= -4.0 * self.a2 * negligible {
            self.a1 = 0.0;
        }
        self
    }

    /// Lift in Pa and its derivative in Pa·s/m³ at volume flow `v`.
    pub(crate) fn lift(&self, v: f64) -> (f64, f64) {
        if v < 0.0 {
            return (self.a0 + self.a1 * v, self.a1);
        }
        let lift = self.a0 + self.a1 * v + self.a2 * v * v;
        let slope = self.a1 + 2.0 * self.a2 * v;
        if lift <= 0.0 || slope > 0.0 { (0.0, 0.0) } else { (lift, slope) }
    }
}

fn least_squares_quadratic(points: &[(CubicMetresPerSecond, Pascals)]) -> PumpCurve {
    // Normal equations of the 3-parameter fit, solved by Cramer's rule.
    let mut s = [0.0_f64; 5];
    let mut t = [0.0_f64; 3];
    for (v, p) in points {
        let (v, p) = (v.0, p.0);
        let mut vk = 1.0;
        for sk in &mut s {
            *sk += vk;
            vk *= v;
        }
        t[0] += p;
        t[1] += p * v;
        t[2] += p * v * v;
    }
    let m = [[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]];
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&m);
    let col = |c: usize| {
        let mut mc = m;
        for (row, ti) in mc.iter_mut().zip(t) {
            row[c] = ti;
        }
        det(&mc) / d
    };
    PumpCurve { a0: col(0), a1: col(1), a2: col(2) }
}

/// A fixed-speed pump with a falling lift curve.
#[derive(Clone, Debug, PartialEq)]
pub struct Pump {
    /// Suction junction.
    pub from: JunctionId,
    /// Discharge junction.
    pub to: JunctionId,
    /// Lift as a function of volume flow.
    pub curve: PumpCurve,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Pump {
    /// A pump from `from` (suction) to `to` (discharge).
    #[must_use]
    pub fn new(from: JunctionId, to: JunctionId, curve: PumpCurve) -> Pump {
        Pump { from, to, curve, in_service: true, name: None }
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Pump {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Pump {
        self.in_service = false;
        self
    }
}

/// What a plant's circulation pump holds besides the supply pressure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PlantControl {
    /// The pressure difference between supply and return (> 0).
    Lift(Pascals),
    /// The mass flow it circulates (> 0); the return pressure follows.
    MassFlow(KilogramsPerSecond),
}

/// A heat plant with its circulation pump: takes water back at its inlet (return line),
/// heats it to the supply temperature and delivers it at its outlet (supply line) at the
/// supply pressure. Supply and return flows must match within 1e-9 times the larger
/// magnitude, with a tolerance floor of 1e-9 kg/s. Use a [`Feed`] for one-way supply.
#[derive(Clone, Debug, PartialEq)]
pub struct Plant {
    /// Junction on the return line.
    pub inlet: JunctionId,
    /// Junction on the supply line.
    pub outlet: JunctionId,
    /// Pressure at the outlet.
    pub supply_pressure: Pascals,
    /// Temperature at the outlet.
    pub supply_temperature: Kelvin,
    /// Lift or mass flow.
    pub control: PlantControl,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Plant {
    /// A plant holding `supply_pressure` at its outlet and `lift` between outlet and inlet.
    #[must_use]
    pub fn with_lift(
        inlet: JunctionId,
        outlet: JunctionId,
        supply_pressure: Pascals,
        lift: Pascals,
        supply_temperature: Kelvin,
    ) -> Plant {
        Plant {
            inlet,
            outlet,
            supply_pressure,
            supply_temperature,
            control: PlantControl::Lift(lift),
            in_service: true,
            name: None,
        }
    }

    /// A plant holding `supply_pressure` at its outlet and circulating `mass_flow`.
    #[must_use]
    pub fn with_mass_flow(
        inlet: JunctionId,
        outlet: JunctionId,
        supply_pressure: Pascals,
        mass_flow: KilogramsPerSecond,
        supply_temperature: Kelvin,
    ) -> Plant {
        Plant {
            inlet,
            outlet,
            supply_pressure,
            supply_temperature,
            control: PlantControl::MassFlow(mass_flow),
            in_service: true,
            name: None,
        }
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Plant {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Plant {
        self.in_service = false;
        self
    }
}

/// A fixed pressure at a junction, delivering or taking whatever flow balances the network;
/// what it delivers has its temperature. The pressure reference of a network without a plant.
#[derive(Clone, Debug, PartialEq)]
pub struct Feed {
    /// The junction.
    pub junction: JunctionId,
    /// The pressure held.
    pub pressure: Pascals,
    /// The temperature of the liquid it delivers; `None` in a gas network, where gas flows at
    /// the ground temperature.
    pub temperature: Option<Kelvin>,
    /// The gas it delivers, given by its composition; `None`: the network's.
    pub fluid: Option<Fluid>,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Feed {
    /// A feed holding `pressure` at `junction`, delivering liquid at `temperature`.
    #[must_use]
    pub fn new(junction: JunctionId, pressure: Pascals, temperature: Kelvin) -> Feed {
        Feed { junction, pressure, temperature: Some(temperature), fluid: None, in_service: true, name: None }
    }

    /// A gas feed (a pressure-regulating station) holding `pressure` at `junction`.
    #[must_use]
    pub fn gas(junction: JunctionId, pressure: Pascals) -> Feed {
        Feed { junction, pressure, temperature: None, fluid: None, in_service: true, name: None }
    }

    /// Delivering a gas of its own, such as [`Fluid::hydrogen`] or a [`Fluid::mixture`].
    #[must_use]
    pub fn delivering(mut self, fluid: Fluid) -> Feed {
        self.fluid = Some(fluid);
        self
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Feed {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Feed {
        self.in_service = false;
        self
    }
}

/// What a sink draws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SinkDemand {
    /// A mass flow (≥ 0).
    MassFlow(KilogramsPerSecond),
    /// Power (≥ 0) from a gas given by its composition: the volume flow at normal conditions
    /// times the superior calorific value of the gas that arrives.
    Power(Watts),
}

/// A demand at a junction: a fixed mass flow, or the energy a gas customer needs.
#[derive(Clone, Debug, PartialEq)]
pub struct Sink {
    /// The junction.
    pub junction: JunctionId,
    /// What it draws.
    pub demand: SinkDemand,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Sink {
    /// A sink drawing `mass_flow` at `junction`.
    #[must_use]
    pub fn new(junction: JunctionId, mass_flow: KilogramsPerSecond) -> Sink {
        Sink { junction, demand: SinkDemand::MassFlow(mass_flow), in_service: true, name: None }
    }

    /// A gas customer drawing `power`, on the superior calorific value, at `junction`.
    #[must_use]
    pub fn with_power(junction: JunctionId, power: Watts) -> Sink {
        Sink { junction, demand: SinkDemand::Power(power), in_service: true, name: None }
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Sink {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Sink {
        self.in_service = false;
        self
    }
}

/// A fixed mass flow delivered into a junction at a temperature.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    /// The junction.
    pub junction: JunctionId,
    /// The mass flow delivered (≥ 0).
    pub mass_flow: KilogramsPerSecond,
    /// The temperature of what it delivers; `None`: the temperature of its junction, so it
    /// does not change it.
    pub temperature: Option<Kelvin>,
    /// The gas it delivers, given by its composition; `None`: the network's.
    pub fluid: Option<Fluid>,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Source {
    /// A source delivering `mass_flow` into `junction` at the junction's temperature.
    #[must_use]
    pub fn new(junction: JunctionId, mass_flow: KilogramsPerSecond) -> Source {
        Source { junction, mass_flow, temperature: None, fluid: None, in_service: true, name: None }
    }

    /// Delivering at `temperature`.
    #[must_use]
    pub fn with_temperature(mut self, temperature: Kelvin) -> Source {
        self.temperature = Some(temperature);
        self
    }

    /// Delivering a gas of its own, such as [`Fluid::hydrogen`] or a [`Fluid::mixture`].
    #[must_use]
    pub fn delivering(mut self, fluid: Fluid) -> Source {
        self.fluid = Some(fluid);
        self
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Source {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Source {
        self.in_service = false;
        self
    }
}

/// How a consumer's flow follows from its heat demand.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ConsumerControl {
    /// The water cools by this much (> 0): `ṁ = Q / (h(T_in) − h(T_in − ΔT))`, with the
    /// fluid's enthalpy `h`.
    TemperatureDrop(KelvinDelta),
    /// The water leaves at this temperature: `ṁ = Q / (h(T_in) − h(T_return))`; the supply
    /// temperature reaching the consumer must be above it.
    ReturnTemperature(Kelvin),
    /// The flow is fixed (> 0): the water leaves at the temperature `T_out` with
    /// `h(T_out) = h(T_in) − Q / ṁ`.
    MassFlow(KilogramsPerSecond),
}

/// A heat consumer (a substation): draws its heat demand from the water flowing from its
/// inlet (supply line) to its outlet (return line). The differential pressure across it is a
/// result.
#[derive(Clone, Debug, PartialEq)]
pub struct Consumer {
    /// Junction on the supply line.
    pub inlet: JunctionId,
    /// Junction on the return line.
    pub outlet: JunctionId,
    /// Heat drawn (≥ 0).
    pub demand: Watts,
    /// How the flow follows from the demand.
    pub control: ConsumerControl,
    /// The supply temperature it needs at its inlet, for [`Network::lowest_supply`] and [`Network::check_service`].
    pub min_supply: Option<Kelvin>,
    /// The differential pressure it needs, for [`Network::lowest_supply`] and [`Network::check_service`].
    pub min_dp: Option<Pascals>,
    /// The most it can draw, its valve fully open (> 0; default none). A steady state that needs
    /// more is an error. Over a time step ([`crate::Batch::time_step`]) it goes short instead:
    /// with cold supply after a standstill it draws this flow until warm water arrives.
    pub max_flow: Option<KilogramsPerSecond>,
    /// In service (default true).
    pub in_service: bool,
    /// An optional name.
    pub name: Option<String>,
}

impl Consumer {
    /// A consumer cooling the water by `drop`.
    #[must_use]
    pub fn with_temperature_drop(
        inlet: JunctionId,
        outlet: JunctionId,
        demand: Watts,
        drop: KelvinDelta,
    ) -> Consumer {
        Consumer::new(inlet, outlet, demand, ConsumerControl::TemperatureDrop(drop))
    }

    /// A consumer returning the water at `return_temperature`.
    #[must_use]
    pub fn with_return_temperature(
        inlet: JunctionId,
        outlet: JunctionId,
        demand: Watts,
        return_temperature: Kelvin,
    ) -> Consumer {
        Consumer::new(inlet, outlet, demand, ConsumerControl::ReturnTemperature(return_temperature))
    }

    /// A consumer with a fixed `mass_flow`.
    #[must_use]
    pub fn with_mass_flow(
        inlet: JunctionId,
        outlet: JunctionId,
        demand: Watts,
        mass_flow: KilogramsPerSecond,
    ) -> Consumer {
        Consumer::new(inlet, outlet, demand, ConsumerControl::MassFlow(mass_flow))
    }

    fn new(inlet: JunctionId, outlet: JunctionId, demand: Watts, control: ConsumerControl) -> Consumer {
        Consumer {
            inlet,
            outlet,
            demand,
            control,
            min_supply: None,
            min_dp: None,
            max_flow: None,
            in_service: true,
            name: None,
        }
    }

    /// Needing a supply temperature of at least `t` at its inlet.
    #[must_use]
    pub fn min_supply(mut self, t: Kelvin) -> Consumer {
        self.min_supply = Some(t);
        self
    }

    /// Needing a differential pressure of at least `dp`.
    #[must_use]
    pub fn min_dp(mut self, dp: Pascals) -> Consumer {
        self.min_dp = Some(dp);
        self
    }

    /// With the most it can draw.
    #[must_use]
    pub fn max_flow(mut self, mass_flow: KilogramsPerSecond) -> Consumer {
        self.max_flow = Some(mass_flow);
        self
    }

    /// Named.
    #[must_use]
    pub fn named(mut self, name: &str) -> Consumer {
        self.name = Some(name.into());
        self
    }

    /// Out of service.
    #[must_use]
    pub fn out_of_service(mut self) -> Consumer {
        self.in_service = false;
        self
    }
}

/// A district-heating network: a fluid, an ambient temperature, junctions and elements.
#[derive(Clone, Debug, PartialEq)]
pub struct Network {
    /// The fluid (default water).
    pub fluid: Fluid,
    /// Temperature of the surroundings of pipes without their own (default 10 °C), and the
    /// temperature of supplied junctions that no water flows into.
    pub ambient: Kelvin,
    /// Junctions.
    pub junctions: Vec<Junction>,
    /// Pipes.
    pub pipes: Vec<Pipe>,
    /// Valves.
    pub valves: Vec<Valve>,
    /// Pumps.
    pub pumps: Vec<Pump>,
    /// Plants.
    pub plants: Vec<Plant>,
    /// Feeds.
    pub feeds: Vec<Feed>,
    /// Sinks.
    pub sinks: Vec<Sink>,
    /// Sources.
    pub sources: Vec<Source>,
    /// Consumers.
    pub consumers: Vec<Consumer>,
}

impl Default for Network {
    fn default() -> Network {
        Network::new()
    }
}

impl Network {
    /// An empty network of water with ambient temperature 10 °C.
    #[must_use]
    pub fn new() -> Network {
        Network::with_fluid(Fluid::water())
    }

    /// An empty network of `fluid` with ambient temperature 10 °C.
    #[must_use]
    pub fn with_fluid(fluid: Fluid) -> Network {
        Network {
            fluid,
            ambient: celsius(10.0),
            junctions: Vec::new(),
            pipes: Vec::new(),
            valves: Vec::new(),
            pumps: Vec::new(),
            plants: Vec::new(),
            feeds: Vec::new(),
            sinks: Vec::new(),
            sources: Vec::new(),
            consumers: Vec::new(),
        }
    }

    /// A new junction at elevation 0.
    pub fn junction(&mut self) -> JunctionId {
        self.add(Junction::default())
    }

    /// `N` new junctions at elevation 0.
    pub fn junctions<const N: usize>(&mut self) -> [JunctionId; N] {
        core::array::from_fn(|_| self.junction())
    }

    /// Add a junction or an element; returns its id.
    pub fn add<E: Element>(&mut self, element: E) -> E::Id {
        element.push(self)
    }

    /// The number of junctions and elements.
    #[must_use]
    pub fn len(&self) -> usize {
        self.junctions.len()
            + self.pipes.len()
            + self.valves.len()
            + self.pumps.len()
            + self.plants.len()
            + self.feeds.len()
            + self.sinks.len()
            + self.sources.len()
            + self.consumers.len()
    }

    /// The number of elements of `kind` (1 for [`crate::Kind::Network`], 0 for [`crate::Kind::Fluid`]).
    #[must_use]
    pub fn count(&self, kind: crate::Kind) -> usize {
        use crate::Kind;
        match kind {
            Kind::Network => 1,
            Kind::Junction => self.junctions.len(),
            Kind::Pipe => self.pipes.len(),
            Kind::Valve => self.valves.len(),
            Kind::Pump => self.pumps.len(),
            Kind::Plant => self.plants.len(),
            Kind::Feed => self.feeds.len(),
            Kind::Sink => self.sinks.len(),
            Kind::Source => self.sources.len(),
            Kind::Consumer => self.consumers.len(),
            Kind::Fluid | Kind::Reservoir | Kind::Tank => 0,
        }
    }

    /// The name of every element of `kind`, in id order; empty for [`crate::Kind::Network`] and
    /// [`crate::Kind::Fluid`].
    #[must_use]
    pub fn names(&self, kind: crate::Kind) -> Vec<Option<&str>> {
        use crate::Kind;
        macro_rules! names {
            ($rows:expr) => {
                $rows.iter().map(|x| x.name.as_deref()).collect()
            };
        }
        match kind {
            Kind::Junction => names!(self.junctions),
            Kind::Pipe => names!(self.pipes),
            Kind::Valve => names!(self.valves),
            Kind::Pump => names!(self.pumps),
            Kind::Plant => names!(self.plants),
            Kind::Feed => names!(self.feeds),
            Kind::Sink => names!(self.sinks),
            Kind::Source => names!(self.sources),
            Kind::Consumer => names!(self.consumers),
            Kind::Network | Kind::Fluid | Kind::Reservoir | Kind::Tank => Vec::new(),
        }
    }

    /// Whether the network has no junctions and no elements.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

mod sealed {
    pub trait Sealed {}
}

/// Something that can be added to a [`Network`]: a junction or an element.
pub trait Element: sealed::Sealed {
    /// The id type it gets.
    type Id;
    #[doc(hidden)]
    fn push(self, net: &mut Network) -> Self::Id;
}

macro_rules! element {
    ($ty:ident, $id:ident, $list:ident) => {
        impl sealed::Sealed for $ty {}
        impl Element for $ty {
            type Id = $id;
            fn push(self, net: &mut Network) -> $id {
                net.$list.push(self);
                $id(net.$list.len() - 1)
            }
        }

        /// # Panics
        ///
        /// If the id does not belong to this network.
        impl Index<$id> for Network {
            type Output = $ty;
            #[allow(clippy::indexing_slicing)]
            fn index(&self, id: $id) -> &$ty {
                &self.$list[id.0]
            }
        }

        /// # Panics
        ///
        /// If the id does not belong to this network.
        impl IndexMut<$id> for Network {
            #[allow(clippy::indexing_slicing)]
            fn index_mut(&mut self, id: $id) -> &mut $ty {
                &mut self.$list[id.0]
            }
        }
    };
}

element!(Junction, JunctionId, junctions);
element!(Pipe, PipeId, pipes);
element!(Valve, ValveId, valves);
element!(Pump, PumpId, pumps);
element!(Plant, PlantId, plants);
element!(Feed, FeedId, feeds);
element!(Sink, SinkId, sinks);
element!(Source, SourceId, sources);
element!(Consumer, ConsumerId, consumers);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::{bar, m3_per_h};

    #[test]
    fn pump_curve_through_three_points_is_exact() {
        let c = PumpCurve::from_points(&[
            (m3_per_h(0.0), bar(2.0)),
            (m3_per_h(50.0), bar(1.6)),
            (m3_per_h(100.0), bar(0.4)),
        ]);
        let v = m3_per_h(50.0).0;
        assert!((c.lift(v).0 - bar(1.6).0).abs() < 1e-6);
        // Through these points a1 = 0 exactly, up to round-off.
        assert!(c.a1.abs() < 1e-3 && c.a2 < 0.0);
    }

    #[test]
    fn ids_index_the_network() {
        let mut net = Network::new();
        let [a, b] = net.junctions();
        let p = net.add(Pipe::new(a, b, crate::units::m(10.0), mm(50.0)));
        net[p].loss_coefficient = 2.0;
        assert_eq!(net[p].loss_coefficient, 2.0);
    }
}
