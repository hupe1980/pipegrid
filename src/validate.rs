//! Validation: every problem of a network at once, before anything is solved.
//!
//! Each problem names the element, the field (as in pipegrid JSON), the rule and the fix.
//! Out-of-service elements are checked too: switching one on must not reveal a hidden error.

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::fluid::{Fluid, Gas};
use crate::gerg::{Component, Fractions};
use crate::model::{ConsumerControl, JunctionId, Network, PlantControl, SinkDemand};

struct Check<'a> {
    net: &'a Network,
    problems: Vec<Problem>,
}

/// The most gases that feeds and sources may bring: every junction keeps a share of each.
const GASES: usize = 64;

impl Check<'_> {
    /// Mole fractions from 0 to 1 that add up to 1.
    fn composition(&mut self, e: &ElementRef, x: &Fractions) {
        for (component, x) in Component::ALL.iter().zip(x) {
            if !(x.is_finite() && *x >= 0.0) {
                self.push(
                    e,
                    "composition",
                    &format!("has the fraction {x} for {}", component.name()),
                    "give mole fractions from 0 to 1",
                );
            }
        }
        let sum: f64 = x.iter().sum();
        if (sum - 1.0).abs() > 1e-3 {
            self.push(
                e,
                "composition",
                &format!("adds up to {sum}, not to 1"),
                "give every component as a mole fraction, 0.2 for 20 %",
            );
        }
    }

    /// The gas of its own that feed or source `e` delivers: gases mix by composition.
    fn delivered(&mut self, e: &ElementRef, own: Option<&Fluid>, composed: bool) {
        let Some(own) = own else { return };
        match own.gas_properties() {
            Some(Gas::Mixture(x)) if composed => self.composition(e, x),
            Some(Gas::Mixture(_)) => self.push(
                e,
                "fluid",
                &format!("cannot mix with the network's fluid, {}", self.net.fluid.name()),
                "give the network's gas by its composition",
            ),
            _ => self.push(
                e,
                "fluid",
                &format!("is {}, which has no composition to mix", own.name()),
                "give the gas by its composition",
            ),
        }
    }

    fn push(&mut self, element: &ElementRef, field: &'static str, rule: &str, fix: &str) {
        self.problems.push(Problem { element: element.clone(), field, rule: rule.into(), fix: fix.into() });
    }

    fn junction(&mut self, e: &ElementRef, field: &'static str, j: JunctionId) {
        if j.0 >= self.net.junctions.len() {
            let n = self.net.junctions.len();
            self.push(
                e,
                field,
                &format!("refers to junction {}, which does not exist", j.0),
                &format!("use a junction id below {n}"),
            );
        }
    }

    fn distinct(&mut self, e: &ElementRef, field: &'static str, a: JunctionId, b: JunctionId) {
        if a == b {
            self.push(e, field, "connects a junction to itself", "connect two different junctions");
        }
    }

    fn positive(&mut self, e: &ElementRef, field: &'static str, v: f64) {
        if !(v.is_finite() && v > 0.0) {
            let shown = in_unit_of(field, v);
            self.push(e, field, &format!("must be a positive number, is {shown}"), "give a value above zero");
        }
    }

    fn non_negative(&mut self, e: &ElementRef, field: &'static str, v: f64) {
        if !(v.is_finite() && v >= 0.0) {
            let shown = in_unit_of(field, v);
            self.push(
                e,
                field,
                &format!("must be zero or positive, is {shown}"),
                "give a value of zero or more",
            );
        }
    }

    fn finite(&mut self, e: &ElementRef, field: &'static str, v: f64) {
        if !v.is_finite() {
            self.push(e, field, &format!("must be a finite number, is {v}"), "give a finite value");
        }
    }

    /// A gauge pressure: finite and not one given in pascals.
    fn pressure(&mut self, e: &ElementRef, field: &'static str, pa: f64) {
        self.finite(e, field, pa);
        if pa.is_finite() && pa > 1000.0 * crate::units::PA_PER_BAR {
            self.push(
                e,
                field,
                &format!("is {} bar, above 1000 bar", pa / crate::units::PA_PER_BAR),
                "give the gauge pressure in bar",
            );
        }
    }

    /// An absolute temperature: positive, and inside the fluid's range if it has one.
    fn temperature(&mut self, e: &ElementRef, field: &'static str, kelvin: f64) {
        if !(kelvin.is_finite() && kelvin > 0.0) {
            self.push(
                e,
                field,
                &format!("must be above absolute zero, is {kelvin} K"),
                "give a temperature in °C above −273.15",
            );
            return;
        }
        if let Some((lo, hi)) = self.net.fluid.range() {
            if kelvin < lo.0 || kelvin > hi.0 {
                self.push(
                    e,
                    field,
                    &format!(
                        "is {:.2} °C, outside {}–{} °C, the range of the {} properties",
                        kelvin - 273.15,
                        lo.celsius(),
                        hi.celsius(),
                        self.net.fluid.name()
                    ),
                    "give a temperature inside the range",
                );
            }
        }
    }
}

/// A value in SI units shown in the unit its field name states.
fn in_unit_of(field: &str, si: f64) -> f64 {
    if field.ends_with("_mm") {
        si * 1e3
    } else if field.ends_with("_bar") {
        si / crate::units::PA_PER_BAR
    } else if field.ends_with("_kw") {
        si / 1e3
    } else {
        si
    }
}

/// Options a solve can meet.
pub(crate) fn options(o: &crate::solve::Options) -> Result<(), Error> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    let what = if !positive(o.pressure_tolerance.0) {
        format!("a pressure tolerance of {} Pa: give a positive number", o.pressure_tolerance.0)
    } else if !positive(o.temperature_tolerance.0) {
        format!("a temperature tolerance of {} K: give a positive number", o.temperature_tolerance.0)
    } else if o.max_iterations == 0 || o.max_coupling_iterations == 0 {
        "an iteration limit of 0: give at least 1".into()
    } else {
        return Ok(());
    };
    Err(Error::Unsupported { what })
}

/// Every problem of `net`, or `Ok`.
pub(crate) fn validate(net: &Network) -> Result<(), Error> {
    let mut c = Check { net, problems: Vec::new() };
    let fluid = ElementRef::new(Kind::Fluid, 0, None);
    if let Some(props) = net.fluid.properties() {
        for (name, p) in props {
            if !p.is_well_formed() {
                c.push(
                    &fluid,
                    name,
                    "is not well-formed",
                    "give a finite constant, a finite linear function, or a table of two or more points increasing in temperature",
                );
            }
        }
    }
    let network = ElementRef::network();
    let gas = net.fluid.is_gas();
    if gas {
        // The ground temperature is the gas's: it must lie in the gas model's range.
        c.temperature(&network, "ambient_c", net.ambient.0);
    } else if !(net.ambient.0.is_finite() && net.ambient.0 > 0.0) {
        c.push(&network, "ambient_c", "must be above absolute zero", "give the soil temperature in °C");
    }
    match net.fluid.gas_properties() {
        Some(&Gas::Linear { normal_density, viscosity, k0, slope }) => {
            c.positive(&fluid, "normal_density_kg_per_m3", normal_density);
            c.positive(&fluid, "viscosity_pa_s", viscosity);
            c.positive(&fluid, "k_number_linear_bar", k0);
            c.finite(&fluid, "k_number_linear_bar", slope);
        }
        Some(Gas::Mixture(x)) => c.composition(&fluid, x),
        None => {}
    }
    let composed = matches!(net.fluid.gas_properties(), Some(Gas::Mixture(_)));
    let mut gases: Vec<&Gas> = Vec::new();
    let own = net.feeds.iter().map(|x| &x.fluid).chain(net.sources.iter().map(|x| &x.fluid));
    for gas in own.flatten().filter_map(Fluid::gas_properties) {
        if !gases.contains(&gas) {
            gases.push(gas);
        }
        if gases.len() > GASES {
            c.push(
                &network,
                "fluid",
                &format!("has feeds and sources with more than {GASES} different gases"),
                "give plants with a similar gas the same composition",
            );
            break;
        }
    }
    // Elements a gas network does not have: every one is a problem.
    let not_gas = |c: &mut Check<'_>, e: &ElementRef| {
        c.push(
            e,
            "fluid",
            &format!("is not part of a gas network (the fluid is {})", net.fluid.name()),
            "remove it: a gas network has feeds, sinks, sources, pipes and valves",
        );
    };

    for (i, x) in net.junctions.iter().enumerate() {
        let e = ElementRef::new(Kind::Junction, i, x.name.as_deref());
        if !(x.elevation.0.is_finite() && (-1_000.0..=10_000.0).contains(&x.elevation.0)) {
            c.push(
                &e,
                "elevation_m",
                &format!("must be a height above sea level from −1,000 m to 10,000 m, is {}", x.elevation.0),
                "give the junction's height above sea level",
            );
        }
    }
    for (i, x) in net.pipes.iter().enumerate() {
        let e = ElementRef::new(Kind::Pipe, i, x.name.as_deref());
        c.junction(&e, "from", x.from);
        c.junction(&e, "to", x.to);
        c.distinct(&e, "to", x.from, x.to);
        c.non_negative(&e, "length_m", x.length.0);
        c.positive(&e, "inner_diameter_mm", x.diameter.0);
        c.non_negative(&e, "roughness_mm", x.roughness.0);
        // The range of the Moody chart (Moody, L.F. (1944), Friction factors for pipe flow, Trans.
        // ASME 66:671–684).
        if x.roughness.0 > 0.05 * x.diameter.0 && x.diameter.0 > 0.0 {
            c.push(
                &e,
                "roughness_mm",
                &format!(
                    "is {} mm in a pipe of {} mm, above the 5 % that friction laws cover",
                    x.roughness.0 * 1e3,
                    x.diameter.0 * 1e3
                ),
                "give the roughness in mm: 0.1 for steel, 0.007 for plastic",
            );
        }
        c.non_negative(&e, "heat_loss_w_per_mk", x.heat_loss.0);
        c.non_negative(&e, "wall_capacity_j_per_mk", x.wall_capacity.0);
        c.non_negative(&e, "loss_coefficient", x.loss_coefficient);
        if gas && x.heat_loss.0 != 0.0 {
            c.push(
                &e,
                "heat_loss_w_per_mk",
                "must be zero in a gas network, which flows at the ground temperature",
                "leave the heat loss out",
            );
        }
        if gas && x.ambient.is_some() {
            c.push(
                &e,
                "ambient_c",
                "must be left out in a gas network, which flows at the network's ground temperature",
                "set the network's ambient temperature instead",
            );
        }
        if let Some(t) = x.ambient {
            if !(t.0.is_finite() && t.0 > 0.0) {
                c.push(
                    &e,
                    "ambient_c",
                    "must be above absolute zero",
                    "give the surrounding temperature in °C",
                );
            }
        }
    }
    for (i, x) in net.valves.iter().enumerate() {
        let e = ElementRef::new(Kind::Valve, i, x.name.as_deref());
        c.junction(&e, "from", x.from);
        c.junction(&e, "to", x.to);
        c.distinct(&e, "to", x.from, x.to);
        c.positive(&e, "diameter_mm", x.diameter.0);
        c.non_negative(&e, "loss_coefficient", x.loss_coefficient);
    }
    for (i, x) in net.pumps.iter().enumerate() {
        let e = ElementRef::new(Kind::Pump, i, x.name.as_deref());
        if gas {
            not_gas(&mut c, &e);
        }
        c.junction(&e, "from", x.from);
        c.junction(&e, "to", x.to);
        c.distinct(&e, "to", x.from, x.to);
        let k = x.curve;
        if !(k.a0.is_finite() && k.a1.is_finite() && k.a2.is_finite()) {
            c.push(&e, "lift_bar", "must have finite coefficients", "give the curve as finite numbers");
        } else if k.a0 <= 0.0 {
            c.push(&e, "lift_bar", "must lift at zero flow", "give a positive lift at zero flow");
        } else if k.a1 > 0.0 {
            c.push(
                &e,
                "lift_bar",
                "rises at low flow; the solver needs a falling curve",
                "fit the curve to points on its falling part",
            );
        } else if k.a2 > 0.0 && k.a0 - k.a1 * k.a1 / (4.0 * k.a2) > 0.0 {
            c.push(
                &e,
                "lift_bar",
                "turns up again before its lift reaches zero",
                "fit the curve to points on its falling part",
            );
        }
    }
    let mut fixed_by: Vec<Option<ElementRef>> = vec![None; net.junctions.len()];
    let mut fix = |c: &mut Check<'_>, j: JunctionId, e: &ElementRef, field: &'static str| {
        if let Some(slot) = fixed_by.get_mut(j.0) {
            match slot {
                Some(other) => c.push(
                    e,
                    field,
                    &format!("holds the pressure of junction {}, which {other} already holds", j.0),
                    "keep one feed or plant per junction",
                ),
                None => *slot = Some(e.clone()),
            }
        }
    };
    for (i, x) in net.plants.iter().enumerate() {
        let e = ElementRef::new(Kind::Plant, i, x.name.as_deref());
        if gas {
            not_gas(&mut c, &e);
        }
        c.junction(&e, "inlet", x.inlet);
        c.junction(&e, "outlet", x.outlet);
        c.distinct(&e, "outlet", x.inlet, x.outlet);
        c.pressure(&e, "supply_pressure_bar", x.supply_pressure.0);
        c.temperature(&e, "supply_c", x.supply_temperature.0);
        match x.control {
            PlantControl::Lift(l) => c.positive(&e, "lift_bar", l.0),
            PlantControl::MassFlow(m) => c.positive(&e, "mdot_kg_per_s", m.0),
        }
        if x.in_service {
            fix(&mut c, x.outlet, &e, "outlet");
            if matches!(x.control, PlantControl::Lift(_)) {
                fix(&mut c, x.inlet, &e, "inlet");
            }
        }
    }
    for (i, x) in net.feeds.iter().enumerate() {
        let e = ElementRef::new(Kind::Feed, i, x.name.as_deref());
        c.junction(&e, "junction", x.junction);
        c.pressure(&e, "pressure_bar", x.pressure.0);
        match (x.temperature, gas) {
            (Some(t), false) => c.temperature(&e, "temperature_c", t.0),
            (None, false) => c.push(
                &e,
                "temperature_c",
                &format!("is required: the feed delivers {}", net.fluid.name()),
                "give the temperature of what it delivers",
            ),
            (Some(_), true) => c.push(
                &e,
                "temperature_c",
                "must be left out in a gas network, which flows at the ground temperature",
                "leave the temperature out",
            ),
            (None, true) => {}
        }
        c.delivered(&e, x.fluid.as_ref(), composed);
        if x.in_service {
            fix(&mut c, x.junction, &e, "junction");
        }
    }
    for (i, x) in net.sinks.iter().enumerate() {
        let e = ElementRef::new(Kind::Sink, i, x.name.as_deref());
        c.junction(&e, "junction", x.junction);
        match x.demand {
            SinkDemand::MassFlow(m) => c.non_negative(&e, "mdot_kg_per_s", m.0),
            SinkDemand::Power(p) => {
                c.non_negative(&e, "power_kw", p.0);
                if !composed {
                    c.push(
                        &e,
                        "power_kw",
                        &format!("needs a calorific value, which {} does not have", net.fluid.name()),
                        "give the network's gas by its composition, or the sink's mass flow",
                    );
                }
            }
        }
    }
    for (i, x) in net.sources.iter().enumerate() {
        let e = ElementRef::new(Kind::Source, i, x.name.as_deref());
        c.junction(&e, "junction", x.junction);
        c.non_negative(&e, "mdot_kg_per_s", x.mass_flow.0);
        c.delivered(&e, x.fluid.as_ref(), composed);
        match x.temperature {
            Some(_) if gas => c.push(
                &e,
                "temperature_c",
                "must be left out in a gas network, which flows at the ground temperature",
                "leave the temperature out",
            ),
            Some(t) => c.temperature(&e, "temperature_c", t.0),
            None => {}
        }
    }
    for (i, x) in net.consumers.iter().enumerate() {
        let e = ElementRef::new(Kind::Consumer, i, x.name.as_deref());
        if gas {
            not_gas(&mut c, &e);
        }
        c.junction(&e, "inlet", x.inlet);
        c.junction(&e, "outlet", x.outlet);
        c.distinct(&e, "outlet", x.inlet, x.outlet);
        c.non_negative(&e, "heat_kw", x.demand.0);
        match x.control {
            ConsumerControl::TemperatureDrop(dt) => c.positive(&e, "dt_k", dt.0),
            ConsumerControl::ReturnTemperature(t) => c.temperature(&e, "return_c", t.0),
            ConsumerControl::MassFlow(m) => c.positive(&e, "mdot_kg_per_s", m.0),
        }
        if let Some(t) = x.min_supply {
            c.temperature(&e, "min_supply_c", t.0);
        }
        if let Some(m) = x.max_flow {
            c.positive(&e, "max_mdot_kg_per_s", m.0);
        }
        if let Some(p) = x.min_dp {
            c.non_negative(&e, "min_dp_bar", p.0);
        }
    }
    if c.problems.is_empty() { Ok(()) } else { Err(Error::Invalid(c.problems)) }
}
