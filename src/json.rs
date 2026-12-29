//! pipegrid JSON: the network as a file whose field names carry their units.
//!
//! Temperatures in °C, pressures in bar (gauge), lengths in m, diameters and roughness in mm,
//! heat in kW, mass flows in kg/s; junctions are referred to by their position in
//! `junctions`. Unknown fields are refused, absent optional fields take their defaults.
//! Loading checks the size limits first and reports every problem of the network at once.
#![deny(clippy::indexing_slicing)]

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::fluid::{Fluid, Gas, Property};
use crate::gerg::Component;
use crate::limits::Limits;
use crate::model::{
    Consumer, ConsumerControl, Feed, Junction, JunctionId, Network, Pipe, Plant, PlantControl, Pump,
    PumpCurve, Sink, SinkDemand, Source, Valve,
};
use crate::units::{
    JoulesPerMetreKelvin, Kelvin, KelvinDelta, KilogramsPerSecond, Metres, PA_PER_BAR, Pascals, Watts,
    WattsPerMetreKelvin, ZERO_CELSIUS,
};

const FORMAT: &str = "pipegrid";
const VERSION: u32 = 1;

impl File {
    fn empty() -> File {
        File {
            format: FORMAT.into(),
            version: VERSION,
            fluid: water(),
            ambient_c: ten(),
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
}

fn yes() -> bool {
    true
}
fn ten() -> f64 {
    10.0
}
#[allow(clippy::trivially_copy_pass_by_ref)] // serde's signature
fn is_zero(v: &f64) -> bool {
    *v == 0.0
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

#[derive(Serialize)]
#[serde(untagged)]
enum FluidJson {
    Name(String),
    Custom(CustomFluid),
    Mixture(MixtureJson),
    Gas(GasJson),
}

/// The form follows from the keys, so that an error names the field that is wrong.
impl<'de> Deserialize<'de> for FluidJson {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<FluidJson, D::Error> {
        use serde::de::Error as _;
        let v = serde_json::Value::deserialize(d)?;
        let has = |key: &str| v.get(key).is_some();
        if let Some(name) = v.as_str() {
            Ok(FluidJson::Name(name.to_owned()))
        } else if has("composition") {
            serde_json::from_value(v)
                .map(FluidJson::Mixture)
                .map_err(|e| D::Error::custom(format!("fluid: {e}")))
        } else if has("normal_density_kg_per_m3") {
            serde_json::from_value(v).map(FluidJson::Gas).map_err(|e| D::Error::custom(format!("fluid: {e}")))
        } else if v.is_object() {
            serde_json::from_value(v).map(FluidJson::Custom).map_err(|e| {
                D::Error::custom(format!(
                    "fluid: {e} (a liquid; a gas has \"composition\" or \"normal_density_kg_per_m3\")"
                ))
            })
        } else {
            Err(D::Error::custom("fluid: must be a name or an object"))
        }
    }
}

/// A real gas by its composition.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct MixtureJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    /// Mole fractions by component name.
    composition: BTreeMap<String, f64>,
}

/// A gas of the user's own by its normal density: ideal, or with a linear K number.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct GasJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    normal_density_kg_per_m3: f64,
    viscosity_pa_s: f64,
    /// `[k0, slope per bar]`: K = k0 + slope·p with p absolute in bar.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    k_number_linear_bar: Option<[f64; 2]>,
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

#[derive(Serialize)]
#[serde(untagged)]
enum PropertyJson {
    Constant(f64),
    Linear { linear_k: [f64; 2] },
    Table { table_c: Vec<[f64; 2]> },
}

impl<'de> Deserialize<'de> for PropertyJson {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<PropertyJson, D::Error> {
        use serde::de::Error as _;
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Fields {
            linear_k: Option<[f64; 2]>,
            table_c: Option<Vec<[f64; 2]>>,
        }
        let v = serde_json::Value::deserialize(d)?;
        if let Some(x) = v.as_f64() {
            return Ok(PropertyJson::Constant(x));
        }
        match serde_json::from_value(v).map_err(D::Error::custom)? {
            Fields { linear_k: Some(linear_k), table_c: None } => Ok(PropertyJson::Linear { linear_k }),
            Fields { linear_k: None, table_c: Some(table_c) } => Ok(PropertyJson::Table { table_c }),
            _ => Err(D::Error::custom("a property is a number, \"linear_k\" or \"table_c\"")),
        }
    }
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
    #[serde(default, skip_serializing_if = "is_zero")]
    wall_capacity_j_per_mk: f64,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    temperature_c: Option<f64>,
    /// The gas it delivers, as the network's fluid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fluid: Option<FluidJson>,
    #[serde(default = "yes")]
    in_service: bool,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SinkJson {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    junction: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mdot_kg_per_s: Option<f64>,
    /// On the superior calorific value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    power_kw: Option<f64>,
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
    /// The gas it delivers, as the network's fluid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fluid: Option<FluidJson>,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    min_supply_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    min_dp_bar: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    max_mdot_kg_per_s: Option<f64>,
    #[serde(default = "yes")]
    in_service: bool,
}

fn c_to_k(c: f64) -> crate::units::Kelvin {
    crate::units::Kelvin(c + ZERO_CELSIUS)
}

/// m³/h → m³/s for the curve coefficients: `lift(V) = a0 + a1·3600·V + a2·3600²·V²`.
const H: f64 = 3600.0;

impl Network {
    /// Load a network from pipegrid JSON with the default [`Limits`]. A file written by
    /// pandapipes, told by its content, is read as by [`Network::from_pandapipes_json`].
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
        let head = text.as_bytes().get(..4096).unwrap_or(text.as_bytes());
        // A quote inside a string of the file is escaped: only a key can match.
        let class = b"\"_class\"";
        let names_class = |i: usize| {
            let rest = head.get(i + class.len()..).unwrap_or_default().trim_ascii_start();
            rest.strip_prefix(b":").is_some_and(|r| r.trim_ascii_start().starts_with(b"\"pandapipesNet\""))
        };
        if head.windows(class.len()).enumerate().any(|(i, w)| w == class && names_class(i)) {
            return Network::from_pandapipes_json_with(text, limits);
        }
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

    /// Add one element given as a pipegrid JSON object, the form of one entry of `junctions`,
    /// `pipes`, `consumers` and the other lists, and return its id. Fields, defaults and units
    /// are those of [`Network::from_json`]; values are checked when the network is solved.
    ///
    /// ```
    /// use pipegrid::{Kind, Network};
    /// let mut net = Network::new();
    /// let a = net.add_json(Kind::Junction, "{}")?;
    /// let b = net.add_json(Kind::Junction, r#"{"elevation_m": 4}"#)?;
    /// let pipe = net.add_json(Kind::Pipe, &format!(
    ///     r#"{{"from": {a}, "to": {b}, "length_m": 200, "inner_diameter_mm": 80}}"#))?;
    /// assert_eq!((a, b, pipe), (0, 1, 0));
    /// # Ok::<(), pipegrid::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`Error::Parse`] for malformed JSON, a missing or unknown field; [`Error::Invalid`] when
    /// alternative fields conflict (a consumer with both `dt_k` and `return_c`);
    /// [`Error::Unsupported`] for [`Kind::Network`] and [`Kind::Fluid`].
    pub fn add_json(&mut self, kind: Kind, element: &str) -> Result<usize, Error> {
        let id = self.count(kind);
        let mut one = Network::one_json(kind, id, element)?;
        self.junctions.append(&mut one.junctions);
        self.pipes.append(&mut one.pipes);
        self.valves.append(&mut one.valves);
        self.pumps.append(&mut one.pumps);
        self.plants.append(&mut one.plants);
        self.feeds.append(&mut one.feeds);
        self.sinks.append(&mut one.sinks);
        self.sources.append(&mut one.sources);
        self.consumers.append(&mut one.consumers);
        Ok(id)
    }

    /// Replace one element by a pipegrid JSON object, the form [`Self::add_json`] takes and
    /// [`Self::element_json`] gives. On an error the network is unchanged.
    ///
    /// ```
    /// use pipegrid::{Kind, Network};
    /// let mut net = Network::new();
    /// net.add_json(Kind::Junction, "{}")?;
    /// net.replace_json(Kind::Junction, 0, r#"{"elevation_m": 4}"#)?;
    /// assert!(net.element_json(Kind::Junction, 0)?.contains(r#""elevation_m":4"#));
    /// assert!(net.replace_json(Kind::Junction, 1, "{}").is_err());
    /// # Ok::<(), pipegrid::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Self::add_json`], and [`Error::Unsupported`] if there is no element at `index`.
    pub fn replace_json(&mut self, kind: Kind, index: usize, element: &str) -> Result<(), Error> {
        /// Put the only element of `one` at `index`.
        fn put<T>(all: &mut [T], index: usize, one: Vec<T>) {
            if let (Some(old), Some(new)) = (all.get_mut(index), one.into_iter().next()) {
                *old = new;
            }
        }
        let one = Network::one_json(kind, index, element)?;
        if index >= self.count(kind) {
            return Err(no_element(kind, index));
        }
        put(&mut self.junctions, index, one.junctions);
        put(&mut self.pipes, index, one.pipes);
        put(&mut self.valves, index, one.valves);
        put(&mut self.pumps, index, one.pumps);
        put(&mut self.plants, index, one.plants);
        put(&mut self.feeds, index, one.feeds);
        put(&mut self.sinks, index, one.sinks);
        put(&mut self.sources, index, one.sources);
        put(&mut self.consumers, index, one.consumers);
        Ok(())
    }

    /// A network of one element, which errors call `id`.
    fn one_json(kind: Kind, id: usize, element: &str) -> Result<Network, Error> {
        fn parse<T: for<'de> Deserialize<'de>>(text: &str) -> Result<T, Error> {
            serde_json::from_str(text).map_err(|e| Error::Parse { format: FORMAT, message: e.to_string() })
        }
        let mut file = File::empty();
        match kind {
            Kind::Junction => file.junctions.push(parse(element)?),
            Kind::Pipe => file.pipes.push(parse(element)?),
            Kind::Valve => file.valves.push(parse(element)?),
            Kind::Pump => file.pumps.push(parse(element)?),
            Kind::Plant => file.plants.push(parse(element)?),
            Kind::Feed => file.feeds.push(parse(element)?),
            Kind::Sink => file.sinks.push(parse(element)?),
            Kind::Source => file.sources.push(parse(element)?),
            Kind::Consumer => file.consumers.push(parse(element)?),
            Kind::Network | Kind::Fluid | Kind::Reservoir | Kind::Tank => {
                return Err(Error::Unsupported {
                    what: format!("adding the {} as an element", kind.as_str()),
                });
            }
        }
        let mut problems = Vec::new();
        let one = build(file, &mut problems);
        if problems.is_empty() {
            return Ok(one);
        }
        for p in &mut problems {
            p.element.index = id;
        }
        Err(Error::Invalid(problems))
    }

    /// One input element as a compact pipegrid JSON object, in the same units as
    /// [`Self::to_json`]. Only the selected row is converted. IDs are zero-based.
    ///
    /// # Errors
    /// [`Error::Unsupported`] for a missing element, a non-element kind or an encoding failure.
    pub fn element_json(&self, kind: Kind, index: usize) -> Result<String, Error> {
        fn encode<T: Serialize>(row: T) -> Result<String, Error> {
            serde_json::to_string(&row).map_err(|e| Error::Unsupported { what: e.to_string() })
        }
        match kind {
            Kind::Junction => self.junctions.get(index).map(junction_json).map(encode),
            Kind::Pipe => self.pipes.get(index).map(pipe_json).map(encode),
            Kind::Valve => self.valves.get(index).map(valve_json).map(encode),
            Kind::Pump => self.pumps.get(index).map(pump_json).map(encode),
            Kind::Plant => self.plants.get(index).map(plant_json).map(encode),
            Kind::Feed => self.feeds.get(index).map(feed_json).map(encode),
            Kind::Sink => self.sinks.get(index).map(sink_json).map(encode),
            Kind::Source => self.sources.get(index).map(source_json).map(encode),
            Kind::Consumer => self.consumers.get(index).map(consumer_json).map(encode),
            Kind::Network | Kind::Fluid | Kind::Reservoir | Kind::Tank => None,
        }
        .ok_or_else(|| no_element(kind, index))?
    }

    /// The network as pipegrid JSON (pretty-printed).
    #[must_use]
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(&write(self)).unwrap_or_default()
    }
}

fn no_element(kind: Kind, index: usize) -> Error {
    Error::Unsupported { what: format!("no {} element at index {index}", kind.as_str()) }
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

/// A fluid, of the network or of `element`.
fn read_fluid(json: FluidJson, element: &ElementRef, problems: &mut Vec<Problem>) -> Fluid {
    match json {
        FluidJson::Name(name) if name == "water" => Fluid::water(),
        FluidJson::Name(name) if name == "methane" => Fluid::methane(),
        FluidJson::Name(name) if name == "hydrogen" => Fluid::hydrogen(),
        FluidJson::Name(name) => {
            problems.push(Problem {
                element: element.clone(),
                field: "fluid",
                rule: format!("names \"{}\", which is not built in", crate::error::escape(&name)),
                fix: "use \"water\", \"methane\" or \"hydrogen\", or give the properties of your own".into(),
            });
            Fluid::water()
        }
        FluidJson::Gas(g) => {
            let name = g.name.as_deref().unwrap_or("gas");
            let [k0, slope] = g.k_number_linear_bar.unwrap_or([1.0, 0.0]);
            Fluid::linear_gas(name, g.normal_density_kg_per_m3, g.viscosity_pa_s, k0, slope / PA_PER_BAR)
        }
        FluidJson::Mixture(g) => {
            let mut parts = Vec::new();
            for (name, fraction) in g.composition {
                if let Some(c) = Component::from_name(&name) {
                    parts.push((c, fraction));
                } else {
                    problems.push(Problem {
                        element: element.clone(),
                        field: "composition",
                        rule: format!("names \"{}\", which is not a component", crate::error::escape(&name)),
                        fix: format!("use {}", Component::ALL.map(Component::name).join(", ")),
                    });
                }
            }
            Fluid::mixture(g.name.as_deref().unwrap_or("gas"), &parts)
        }
        FluidJson::Custom(c) => Fluid::custom(
            c.name.as_deref().unwrap_or("custom"),
            property(c.density_kg_per_m3),
            property(c.viscosity_pa_s),
            property(c.heat_capacity_j_per_kgk),
        ),
    }
}

#[allow(clippy::too_many_lines)]
fn build(file: File, problems: &mut Vec<Problem>) -> Network {
    let fluid = read_fluid(file.fluid, &ElementRef::new(Kind::Fluid, 0, None), problems);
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
            wall_capacity: JoulesPerMetreKelvin(p.wall_capacity_j_per_mk),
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
        .enumerate()
        .map(|(i, f)| Feed {
            junction: JunctionId(f.junction),
            pressure: Pascals(f.pressure_bar * PA_PER_BAR),
            temperature: f.temperature_c.map(c_to_k),
            fluid: f
                .fluid
                .map(|x| read_fluid(x, &ElementRef::new(Kind::Feed, i, f.name.as_deref()), problems)),
            in_service: f.in_service,
            name: f.name,
        })
        .collect();
    for (i, s) in file.sinks.into_iter().enumerate() {
        let e = ElementRef::new(Kind::Sink, i, s.name.as_deref());
        let given = usize::from(s.mdot_kg_per_s.is_some()) + usize::from(s.power_kw.is_some());
        exactly_one(problems, e, "mdot_kg_per_s, power_kw", given);
        net.sinks.push(Sink {
            junction: JunctionId(s.junction),
            demand: match (s.mdot_kg_per_s, s.power_kw) {
                (None, Some(p)) => SinkDemand::Power(Watts(p * 1e3)),
                (m, _) => SinkDemand::MassFlow(KilogramsPerSecond(m.unwrap_or(0.0))),
            },
            in_service: s.in_service,
            name: s.name,
        });
    }
    net.sources = file
        .sources
        .into_iter()
        .enumerate()
        .map(|(i, s)| Source {
            junction: JunctionId(s.junction),
            mass_flow: KilogramsPerSecond(s.mdot_kg_per_s),
            temperature: s.temperature_c.map(c_to_k),
            fluid: s
                .fluid
                .map(|x| read_fluid(x, &ElementRef::new(Kind::Source, i, s.name.as_deref()), problems)),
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
            min_supply: c.min_supply_c.map(c_to_k),
            min_dp: c.min_dp_bar.map(|p| Pascals(p * PA_PER_BAR)),
            max_flow: c.max_mdot_kg_per_s.map(KilogramsPerSecond),
            in_service: c.in_service,
            name: c.name,
        });
    }
    net
}

/// A fluid as JSON has it.
fn fluid_json(fluid: &Fluid) -> FluidJson {
    match (fluid.properties(), fluid.gas_properties()) {
        (_, Some(_)) if *fluid == Fluid::methane() || *fluid == Fluid::hydrogen() => {
            FluidJson::Name(fluid.name().to_owned())
        }
        (_, Some(&Gas::Mixture(x))) => FluidJson::Mixture(MixtureJson {
            name: Some(fluid.name().to_owned()),
            composition: Component::ALL
                .iter()
                .zip(x)
                .filter(|(_, x)| *x != 0.0)
                .map(|(c, x)| (c.name().to_owned(), x))
                .collect(),
        }),
        (_, Some(&Gas::Linear { normal_density, viscosity, k0, slope })) => FluidJson::Gas(GasJson {
            name: Some(fluid.name().to_owned()),
            normal_density_kg_per_m3: normal_density,
            viscosity_pa_s: viscosity,
            k_number_linear_bar: ((k0, slope) != (1.0, 0.0)).then_some([k0, slope * PA_PER_BAR]),
        }),
        (None, None) => FluidJson::Name("water".into()),
        (Some([(_, d), (_, v), (_, c)]), None) => FluidJson::Custom(CustomFluid {
            name: Some(fluid.name().to_owned()),
            density_kg_per_m3: property_json(d),
            viscosity_pa_s: property_json(v),
            heat_capacity_j_per_kgk: property_json(c),
        }),
    }
}

fn write(net: &Network) -> File {
    File {
        format: FORMAT.into(),
        version: VERSION,
        fluid: fluid_json(&net.fluid),
        ambient_c: net.ambient.celsius(),
        junctions: net.junctions.iter().map(junction_json).collect(),
        pipes: net.pipes.iter().map(pipe_json).collect(),
        valves: net.valves.iter().map(valve_json).collect(),
        pumps: net.pumps.iter().map(pump_json).collect(),
        plants: net.plants.iter().map(plant_json).collect(),
        feeds: net.feeds.iter().map(feed_json).collect(),
        sinks: net.sinks.iter().map(sink_json).collect(),
        sources: net.sources.iter().map(source_json).collect(),
        consumers: net.consumers.iter().map(consumer_json).collect(),
    }
}

fn junction_json(j: &Junction) -> JunctionJson {
    JunctionJson { name: j.name.clone(), elevation_m: j.elevation.0 }
}

fn pipe_json(p: &Pipe) -> PipeJson {
    PipeJson {
        name: p.name.clone(),
        from: p.from.0,
        to: p.to.0,
        length_m: p.length.0,
        inner_diameter_mm: p.diameter.0 * 1e3,
        roughness_mm: p.roughness.0 * 1e3,
        heat_loss_w_per_mk: p.heat_loss.0,
        wall_capacity_j_per_mk: p.wall_capacity.0,
        ambient_c: p.ambient.map(Kelvin::celsius),
        loss_coefficient: p.loss_coefficient,
        in_service: p.in_service,
    }
}

fn valve_json(v: &Valve) -> ValveJson {
    ValveJson {
        name: v.name.clone(),
        from: v.from.0,
        to: v.to.0,
        diameter_mm: v.diameter.0 * 1e3,
        loss_coefficient: v.loss_coefficient,
        open: v.open,
        in_service: v.in_service,
    }
}

fn pump_json(p: &Pump) -> PumpJson {
    PumpJson {
        name: p.name.clone(),
        from: p.from.0,
        to: p.to.0,
        lift_bar: [p.curve.a0 / PA_PER_BAR, p.curve.a1 / (PA_PER_BAR * H), p.curve.a2 / (PA_PER_BAR * H * H)],
        in_service: p.in_service,
    }
}

fn plant_json(p: &Plant) -> PlantJson {
    PlantJson {
        name: p.name.clone(),
        inlet: p.inlet.0,
        outlet: p.outlet.0,
        supply_pressure_bar: p.supply_pressure.0 / PA_PER_BAR,
        supply_c: p.supply_temperature.celsius(),
        lift_bar: match p.control {
            PlantControl::Lift(l) => Some(l.0 / PA_PER_BAR),
            PlantControl::MassFlow(_) => None,
        },
        mdot_kg_per_s: match p.control {
            PlantControl::MassFlow(m) => Some(m.0),
            PlantControl::Lift(_) => None,
        },
        in_service: p.in_service,
    }
}

fn feed_json(f: &Feed) -> FeedJson {
    FeedJson {
        name: f.name.clone(),
        junction: f.junction.0,
        pressure_bar: f.pressure.0 / PA_PER_BAR,
        temperature_c: f.temperature.map(Kelvin::celsius),
        fluid: f.fluid.as_ref().map(fluid_json),
        in_service: f.in_service,
    }
}

fn sink_json(s: &Sink) -> SinkJson {
    SinkJson {
        name: s.name.clone(),
        junction: s.junction.0,
        mdot_kg_per_s: match s.demand {
            SinkDemand::MassFlow(m) => Some(m.0),
            SinkDemand::Power(_) => None,
        },
        power_kw: match s.demand {
            SinkDemand::MassFlow(_) => None,
            SinkDemand::Power(p) => Some(p.0 / 1e3),
        },
        in_service: s.in_service,
    }
}

fn source_json(s: &Source) -> SourceJson {
    SourceJson {
        name: s.name.clone(),
        junction: s.junction.0,
        mdot_kg_per_s: s.mass_flow.0,
        temperature_c: s.temperature.map(Kelvin::celsius),
        fluid: s.fluid.as_ref().map(fluid_json),
        in_service: s.in_service,
    }
}

fn consumer_json(x: &Consumer) -> ConsumerJson {
    ConsumerJson {
        name: x.name.clone(),
        inlet: x.inlet.0,
        outlet: x.outlet.0,
        heat_kw: x.demand.0 / 1e3,
        dt_k: match x.control {
            ConsumerControl::TemperatureDrop(d) => Some(d.0),
            _ => None,
        },
        return_c: match x.control {
            ConsumerControl::ReturnTemperature(t) => Some(t.celsius()),
            _ => None,
        },
        mdot_kg_per_s: match x.control {
            ConsumerControl::MassFlow(m) => Some(m.0),
            _ => None,
        },
        min_supply_c: x.min_supply.map(Kelvin::celsius),
        min_dp_bar: x.min_dp.map(|p| p.0 / PA_PER_BAR),
        max_mdot_kg_per_s: x.max_flow.map(|m| m.0),
        in_service: x.in_service,
    }
}
