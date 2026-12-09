//! pipegrid JSON: the network as a file whose field names carry their units.
//!
//! Temperatures in °C, pressures in bar (gauge), lengths in m, diameters and roughness in mm,
//! heat in kW, mass flows in kg/s; junctions are referred to by their position in
//! `junctions`. Unknown fields are refused, absent optional fields take their defaults.
//! Loading checks the size limits first and reports every problem of the network at once.
#![deny(clippy::indexing_slicing)]

use serde::{Deserialize, Serialize};

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::fluid::{Fluid, Property};
use crate::limits::Limits;
use crate::model::{
    Consumer, ConsumerControl, Feed, Junction, JunctionId, Network, Pipe, Plant, PlantControl, Pump,
    PumpCurve, Sink, Source, Valve,
};
use crate::units::{
    KelvinDelta, KilogramsPerSecond, Metres, PA_PER_BAR, Pascals, Watts, WattsPerMetreKelvin, ZERO_CELSIUS,
};

const FORMAT: &str = "pipegrid";
const VERSION: u32 = 1;

fn yes() -> bool {
    true
}
fn ten() -> f64 {
    10.0
}
fn roughness() -> f64 {
    0.1
}
fn water() -> FluidJson {
    FluidJson::Name("water".into())
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    format: String,
    version: u32,
    #[serde(default = "water")]
    fluid: FluidJson,
    #[serde(default = "ten")]
    ambient_c: f64,
    #[serde(default)]
    junctions: Vec<JunctionJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pipes: Vec<PipeJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    valves: Vec<ValveJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pumps: Vec<PumpJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    plants: Vec<PlantJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    feeds: Vec<FeedJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    sinks: Vec<SinkJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    sources: Vec<SourceJson>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    consumers: Vec<ConsumerJson>,
}

#[derive(Serialize, Deserialize)]
#[serde(untagged)]
enum FluidJson {
    Name(String),
    Custom(CustomFluid),
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct CustomFluid {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    density_kg_per_m3: PropertyJson,
    viscosity_pa_s: PropertyJson,
    heat_capacity_j_per_kgk: PropertyJson,
}

#[derive(Serialize, Deserialize)]
#[serde(untagged)]
enum PropertyJson {
    Constant(f64),
    Linear { linear_k: [f64; 2] },
    Table { table_c: Vec<[f64; 2]> },
}

#[derive(Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct JunctionJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    #[serde(default)]
    elevation_m: f64,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PipeJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    from: usize,
    to: usize,
    length_m: f64,
    inner_diameter_mm: f64,
    #[serde(default = "roughness")]
    roughness_mm: f64,
    #[serde(default)]
    heat_loss_w_per_mk: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    ambient_c: Option<f64>,
    #[serde(default)]
    loss_coefficient: f64,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ValveJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    from: usize,
    to: usize,
    diameter_mm: f64,
    #[serde(default)]
    loss_coefficient: f64,
    #[serde(default = "yes")]
    open: bool,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PumpJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    from: usize,
    to: usize,
    /// Lift in bar as `[a0, a1, a2]` for a volume flow `V` in m³/h.
    lift_bar: [f64; 3],
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PlantJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    inlet: usize,
    outlet: usize,
    supply_pressure_bar: f64,
    supply_c: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    lift_bar: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mdot_kg_per_s: Option<f64>,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FeedJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    junction: usize,
    pressure_bar: f64,
    temperature_c: f64,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SinkJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    junction: usize,
    mdot_kg_per_s: f64,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SourceJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    junction: usize,
    mdot_kg_per_s: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    temperature_c: Option<f64>,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ConsumerJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    inlet: usize,
    outlet: usize,
    heat_kw: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    dt_k: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    return_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mdot_kg_per_s: Option<f64>,
    #[serde(default = "yes")]
    in_service: bool,
}

fn c_to_k(c: f64) -> crate::units::Kelvin {
    crate::units::Kelvin(c + ZERO_CELSIUS)
}

/// m³/h → m³/s for the curve coefficients: `lift(V) = a0 + a1·3600·V + a2·3600²·V²`.
const H: f64 = 3600.0;

impl Network {
    /// Load a network from pipegrid JSON with the default [`Limits`].
    ///
    /// # Errors
    ///
    /// [`Error::Limit`], [`Error::Parse`], or [`Error::Invalid`] with every problem.
    pub fn from_json(text: &str) -> Result<Network, Error> {
        Network::from_json_with(text, &Limits::default())
    }

    /// Load a network from pipegrid JSON with `limits`.
    ///
    /// # Errors
    ///
    /// As [`Network::from_json`].
    pub fn from_json_with(text: &str, limits: &Limits) -> Result<Network, Error> {
        limits.check_bytes(text.len())?;
        let file: File = serde_json::from_str(text)
            .map_err(|e| Error::Parse { format: FORMAT, message: e.to_string() })?;
        if file.format != FORMAT || file.version != VERSION {
            return Err(Error::Parse {
                format: FORMAT,
                message: format!(
                    "expected format \"{FORMAT}\" version {VERSION}, found \"{}\" version {}",
                    crate::error::escape(&file.format),
                    file.version
                ),
            });
        }
        let count = file.junctions.len()
            + file.pipes.len()
            + file.valves.len()
            + file.pumps.len()
            + file.plants.len()
            + file.feeds.len()
            + file.sinks.len()
            + file.sources.len()
            + file.consumers.len();
        limits.check_elements(count)?;
        let mut problems = Vec::new();
        let net = build(file, &mut problems);
        if let Err(Error::Invalid(more)) = crate::validate::validate(&net) {
            problems.extend(more);
        }
        if problems.is_empty() { Ok(net) } else { Err(Error::Invalid(problems)) }
    }

    /// The network as pipegrid JSON (pretty-printed). Loading it gives an equal network.
    #[must_use]
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(&write(self)).unwrap_or_default()
    }
}

fn property(p: PropertyJson) -> Property {
    match p {
        PropertyJson::Constant(v) => Property::Constant(v),
        PropertyJson::Linear { linear_k: [intercept, slope] } => Property::Linear { intercept, slope },
        PropertyJson::Table { table_c } => {
            Property::Table(table_c.into_iter().map(|[t, v]| (t + ZERO_CELSIUS, v)).collect())
        }
    }
}

fn property_json(p: &Property) -> PropertyJson {
    match p {
        Property::Constant(v) => PropertyJson::Constant(*v),
        Property::Linear { intercept, slope } => PropertyJson::Linear { linear_k: [*intercept, *slope] },
        Property::Table(points) => {
            PropertyJson::Table { table_c: points.iter().map(|&(t, v)| [t - ZERO_CELSIUS, v]).collect() }
        }
    }
}

fn exactly_one(problems: &mut Vec<Problem>, e: ElementRef, fields: &'static str, given: usize) {
    if given != 1 {
        problems.push(Problem {
            element: e,
            field: fields,
            rule: format!("needs exactly one of {fields}, has {given}"),
            fix: format!("give exactly one of {fields}"),
        });
    }
}

#[allow(clippy::too_many_lines)]
fn build(file: File, problems: &mut Vec<Problem>) -> Network {
    let fluid = match file.fluid {
        FluidJson::Name(name) if name == "water" => Fluid::water(),
        FluidJson::Name(name) => {
            problems.push(Problem {
                element: ElementRef::new(Kind::Fluid, 0, None),
                field: "fluid",
                rule: format!("names \"{}\", which is not built in", crate::error::escape(&name)),
                fix: "use \"water\" or give density_kg_per_m3, viscosity_pa_s and heat_capacity_j_per_kgk"
                    .into(),
            });
            Fluid::water()
        }
        FluidJson::Custom(c) => Fluid::custom(
            c.name.as_deref().unwrap_or("custom"),
            property(c.density_kg_per_m3),
            property(c.viscosity_pa_s),
            property(c.heat_capacity_j_per_kgk),
        ),
    };
    let mut net = Network::with_fluid(fluid);
    net.ambient = c_to_k(file.ambient_c);
    net.junctions = file
        .junctions
        .into_iter()
        .map(|j| Junction { elevation: Metres(j.elevation_m), name: j.name })
        .collect();
    net.pipes = file
        .pipes
        .into_iter()
        .map(|p| Pipe {
            from: JunctionId(p.from),
            to: JunctionId(p.to),
            length: Metres(p.length_m),
            diameter: Metres(p.inner_diameter_mm * 1e-3),
            roughness: Metres(p.roughness_mm * 1e-3),
            heat_loss: WattsPerMetreKelvin(p.heat_loss_w_per_mk),
            ambient: p.ambient_c.map(c_to_k),
            loss_coefficient: p.loss_coefficient,
            in_service: p.in_service,
            name: p.name,
        })
        .collect();
    net.valves = file
        .valves
        .into_iter()
        .map(|v| Valve {
            from: JunctionId(v.from),
            to: JunctionId(v.to),
            diameter: Metres(v.diameter_mm * 1e-3),
            loss_coefficient: v.loss_coefficient,
            open: v.open,
            in_service: v.in_service,
            name: v.name,
        })
        .collect();
    net.pumps = file
        .pumps
        .into_iter()
        .map(|p| {
            let [a0, a1, a2] = p.lift_bar;
            Pump {
                from: JunctionId(p.from),
                to: JunctionId(p.to),
                curve: PumpCurve::coefficients(a0 * PA_PER_BAR, a1 * PA_PER_BAR * H, a2 * PA_PER_BAR * H * H),
                in_service: p.in_service,
                name: p.name,
            }
        })
        .collect();
    for (i, p) in file.plants.into_iter().enumerate() {
        let e = ElementRef::new(Kind::Plant, i, p.name.as_deref());
        exactly_one(
            problems,
            e,
            "lift_bar, mdot_kg_per_s",
            usize::from(p.lift_bar.is_some()) + usize::from(p.mdot_kg_per_s.is_some()),
        );
        let control = match (p.lift_bar, p.mdot_kg_per_s) {
            (_, Some(m)) => PlantControl::MassFlow(KilogramsPerSecond(m)),
            (Some(l), None) => PlantControl::Lift(Pascals(l * PA_PER_BAR)),
            (None, None) => PlantControl::Lift(Pascals(PA_PER_BAR)),
        };
        net.plants.push(Plant {
            inlet: JunctionId(p.inlet),
            outlet: JunctionId(p.outlet),
            supply_pressure: Pascals(p.supply_pressure_bar * PA_PER_BAR),
            supply_temperature: c_to_k(p.supply_c),
            control,
            in_service: p.in_service,
            name: p.name,
        });
    }
    net.feeds = file
        .feeds
        .into_iter()
        .map(|f| Feed {
            junction: JunctionId(f.junction),
            pressure: Pascals(f.pressure_bar * PA_PER_BAR),
            temperature: c_to_k(f.temperature_c),
            in_service: f.in_service,
            name: f.name,
        })
        .collect();
    net.sinks = file
        .sinks
        .into_iter()
        .map(|s| Sink {
            junction: JunctionId(s.junction),
            mass_flow: KilogramsPerSecond(s.mdot_kg_per_s),
            in_service: s.in_service,
            name: s.name,
        })
        .collect();
    net.sources = file
        .sources
        .into_iter()
        .map(|s| Source {
            junction: JunctionId(s.junction),
            mass_flow: KilogramsPerSecond(s.mdot_kg_per_s),
            temperature: s.temperature_c.map(c_to_k),
            in_service: s.in_service,
            name: s.name,
        })
        .collect();
    for (i, c) in file.consumers.into_iter().enumerate() {
        let e = ElementRef::new(Kind::Consumer, i, c.name.as_deref());
        let given = usize::from(c.dt_k.is_some())
            + usize::from(c.return_c.is_some())
            + usize::from(c.mdot_kg_per_s.is_some());
        exactly_one(problems, e, "dt_k, return_c, mdot_kg_per_s", given);
        let control = match (c.dt_k, c.return_c, c.mdot_kg_per_s) {
            (Some(dt), _, _) => ConsumerControl::TemperatureDrop(KelvinDelta(dt)),
            (None, Some(t), _) => ConsumerControl::ReturnTemperature(c_to_k(t)),
            (None, None, Some(m)) => ConsumerControl::MassFlow(KilogramsPerSecond(m)),
            (None, None, None) => ConsumerControl::TemperatureDrop(KelvinDelta(30.0)),
        };
        net.consumers.push(Consumer {
            inlet: JunctionId(c.inlet),
            outlet: JunctionId(c.outlet),
            demand: Watts(c.heat_kw * 1e3),
            control,
            in_service: c.in_service,
            name: c.name,
        });
    }
    net
}

fn write(net: &Network) -> File {
    let fluid = match net.fluid.properties() {
        None => FluidJson::Name("water".into()),
        Some([(_, d), (_, v), (_, c)]) => FluidJson::Custom(CustomFluid {
            name: Some(net.fluid.name().to_owned()),
            density_kg_per_m3: property_json(d),
            viscosity_pa_s: property_json(v),
            heat_capacity_j_per_kgk: property_json(c),
        }),
    };
    let c = |k: crate::units::Kelvin| k.0 - ZERO_CELSIUS;
    File {
        format: FORMAT.into(),
        version: VERSION,
        fluid,
        ambient_c: c(net.ambient),
        junctions: net
            .junctions
            .iter()
            .map(|j| JunctionJson { name: j.name.clone(), elevation_m: j.elevation.0 })
            .collect(),
        pipes: net
            .pipes
            .iter()
            .map(|p| PipeJson {
                name: p.name.clone(),
                from: p.from.0,
                to: p.to.0,
                length_m: p.length.0,
                inner_diameter_mm: p.diameter.0 * 1e3,
                roughness_mm: p.roughness.0 * 1e3,
                heat_loss_w_per_mk: p.heat_loss.0,
                ambient_c: p.ambient.map(c),
                loss_coefficient: p.loss_coefficient,
                in_service: p.in_service,
            })
            .collect(),
        valves: net
            .valves
            .iter()
            .map(|v| ValveJson {
                name: v.name.clone(),
                from: v.from.0,
                to: v.to.0,
                diameter_mm: v.diameter.0 * 1e3,
                loss_coefficient: v.loss_coefficient,
                open: v.open,
                in_service: v.in_service,
            })
            .collect(),
        pumps: net
            .pumps
            .iter()
            .map(|p| PumpJson {
                name: p.name.clone(),
                from: p.from.0,
                to: p.to.0,
                lift_bar: [
                    p.curve.a0 / PA_PER_BAR,
                    p.curve.a1 / (PA_PER_BAR * H),
                    p.curve.a2 / (PA_PER_BAR * H * H),
                ],
                in_service: p.in_service,
            })
            .collect(),
        plants: net
            .plants
            .iter()
            .map(|p| PlantJson {
                name: p.name.clone(),
                inlet: p.inlet.0,
                outlet: p.outlet.0,
                supply_pressure_bar: p.supply_pressure.0 / PA_PER_BAR,
                supply_c: c(p.supply_temperature),
                lift_bar: match p.control {
                    PlantControl::Lift(l) => Some(l.0 / PA_PER_BAR),
                    PlantControl::MassFlow(_) => None,
                },
                mdot_kg_per_s: match p.control {
                    PlantControl::MassFlow(m) => Some(m.0),
                    PlantControl::Lift(_) => None,
                },
                in_service: p.in_service,
            })
            .collect(),
        feeds: net
            .feeds
            .iter()
            .map(|f| FeedJson {
                name: f.name.clone(),
                junction: f.junction.0,
                pressure_bar: f.pressure.0 / PA_PER_BAR,
                temperature_c: c(f.temperature),
                in_service: f.in_service,
            })
            .collect(),
        sinks: net
            .sinks
            .iter()
            .map(|s| SinkJson {
                name: s.name.clone(),
                junction: s.junction.0,
                mdot_kg_per_s: s.mass_flow.0,
                in_service: s.in_service,
            })
            .collect(),
        sources: net
            .sources
            .iter()
            .map(|s| SourceJson {
                name: s.name.clone(),
                junction: s.junction.0,
                mdot_kg_per_s: s.mass_flow.0,
                temperature_c: s.temperature.map(c),
                in_service: s.in_service,
            })
            .collect(),
        consumers: net
            .consumers
            .iter()
            .map(|x| ConsumerJson {
                name: x.name.clone(),
                inlet: x.inlet.0,
                outlet: x.outlet.0,
                heat_kw: x.demand.0 / 1e3,
                dt_k: match x.control {
                    ConsumerControl::TemperatureDrop(d) => Some(d.0),
                    _ => None,
                },
                return_c: match x.control {
                    ConsumerControl::ReturnTemperature(t) => Some(c(t)),
                    _ => None,
                },
                mdot_kg_per_s: match x.control {
                    ConsumerControl::MassFlow(m) => Some(m.0),
                    _ => None,
                },
                in_service: x.in_service,
            })
            .collect(),
    }
}
