//! Reading pandapipes JSON networks (pandapipes 0.8 and later, as written by
//! `pandapipes.to_json`).
//!
//! Implemented from the documented file layout: a `pandapipesNet` object whose tables are
//! pandas data frames serialised in the `split` orientation, a fluid whose properties are
//! constant, linear or interpolated, and pump standard types with regression polynomials in
//! bar over m³/h. Supported tables: `junction`, `pipe`, `valve`, `pump`, `ext_grid` (types
//! `p` and `pt`), `sink`, `source`, `heat_consumer`, `circ_pump_pressure`, `circ_pump_mass`.
//! Another table that attaches to junctions and is not empty, a non-empty `controller` table,
//! or a pipe with external heat is refused by name; tables that attach to nothing (a list of
//! substations, geodata, results) are ignored. Python's `NaN` and `Infinity` tokens are read
//! as missing values.
//!
//! A gas fluid becomes a [`Fluid::linear_gas`]: pandapipes' density property is its normal
//! density, and its compressibility property a constant or linear function of the absolute
//! pressure in bar. That function is the compressibility factor `Z`, divided here by its value
//! at normal conditions to give the K number, unless the file marks it as a K number
//! (`is_k_factor`, or a fluid named `STANET_fluid` from before that mark): the reading of
//! pandapipes 0.19. The viscosity is taken at the junctions' temperature, which must be the same
//! everywhere and becomes the network's ground temperature. Pumps (compressors) in a gas network are refused.
//!
//! Conversions: pipe heat transfer `u_w_per_m2k` refers to the outer surface, as in pandapipes
//! since 0.14, so the heat loss per metre is `u·π·d_o` (the inner diameter where the file gives
//! no `outer_diameter_mm`); a source carries no temperature and enters at its junction's;
//! elements at a junction that is out of service are out of service; the ambient temperature
//! of junctions nothing flows into is that of their pipes (pandapipes' `text_k`).
//!
//! Where results differ from pandapipes' by design (the test suite measures it): pipegrid
//! uses Hagen–Poiseuille for laminar flow where pandapipes' Colebrook model applies Colebrook
//! at every Reynolds number, which changes flow splits in meshes with laminar pipes; and
//! pipegrid's hydrostatic term ρ·gₙ·Δz with standard gravity comes out 0.034 % below
//! pandapipes', which takes g = 9.81 m/s².
#![deny(clippy::indexing_slicing)]

use std::collections::HashMap;

use serde_json::Value;

use crate::error::{ElementRef, Error, Kind, Problem};
use crate::fluid::{Fluid, Property};
use crate::limits::Limits;
use crate::model::{
    Consumer, ConsumerControl, Feed, Junction, JunctionId, Network, Pipe, Plant, PlantControl, Pump,
    PumpCurve, Sink, SinkDemand, Source, Valve,
};
use crate::units::{
    JoulesPerMetreKelvin, Kelvin, KelvinDelta, KilogramsPerSecond, Metres, PA_PER_BAR, Pascals, Watts,
    WattsPerMetreKelvin,
};

const FORMAT: &str = "pandapipes";

/// Columns by which a pandapipes component attaches to junctions.
const JUNCTION_COLUMNS: [&str; 5] =
    ["junction", "from_junction", "to_junction", "flow_junction", "return_junction"];

/// Tables read. Result tables (`res_*`), geodata and tables that reference no junction (such as
/// a list of substations) are ignored; any other non-empty table, and a non-empty `controller`
/// table, is refused: it would change the result.
const SUPPORTED: [&str; 10] = [
    "junction",
    "pipe",
    "valve",
    "pump",
    "ext_grid",
    "sink",
    "source",
    "heat_consumer",
    "circ_pump_pressure",
    "circ_pump_mass",
];

fn parse_err(message: impl Into<String>) -> Error {
    Error::Parse { format: FORMAT, message: message.into() }
}

/// A numeric value: a number, a numpy scalar wrapper, `null` (NaN), or a boolean.
fn number(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap_or(f64::NAN),
        Value::Bool(b) => f64::from(u8::from(*b)),
        Value::Object(o) => o.get("_object").map_or(f64::NAN, number),
        _ => f64::NAN,
    }
}

/// A list of numbers from a numpy array wrapper or a plain array.
fn numbers(v: &Value) -> Vec<f64> {
    match v {
        Value::Array(a) => a.iter().map(number).collect(),
        Value::Object(o) => o.get("_object").map(numbers).unwrap_or_default(),
        _ => Vec::new(),
    }
}

/// Parse JSON as Python's `json` module writes it: the bare tokens `NaN`, `Infinity` and
/// `-Infinity` outside strings are read as `null`, which [`number`] reads as NaN.
fn parse_json(text: &str) -> Result<Value, Error> {
    let parse = |t: &str| serde_json::from_str(t).map_err(|e| parse_err(e.to_string()));
    if !(text.contains("NaN") || text.contains("Infinity")) {
        return parse(text);
    }
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    let mut in_string = false;
    while let Some(c) = rest.chars().next() {
        if in_string {
            if c == '\\' {
                let n = rest[1..].chars().next().map_or(0, char::len_utf8);
                out.push_str(&rest[..=n]);
                rest = &rest[1 + n..];
                continue;
            }
            in_string = c != '"';
        } else if c == '"' {
            in_string = true;
        } else if let Some(token) = ["NaN", "Infinity", "-Infinity"].into_iter().find(|t| rest.starts_with(t))
        {
            out.push_str("null");
            rest = &rest[token.len()..];
            continue;
        }
        out.push(c);
        rest = &rest[c.len_utf8()..];
    }
    parse(&out)
}

/// An object stored as a JSON string inside `_object`, or inline.
fn inner(v: &Value) -> Result<Value, Error> {
    match v.get("_object") {
        Some(Value::String(s)) => parse_json(s),
        Some(other) => Ok(other.clone()),
        None => Ok(v.clone()),
    }
}

/// A data frame: column names and rows.
struct Frame {
    index: Vec<i64>,
    columns: HashMap<String, usize>,
    rows: Vec<Vec<Value>>,
}

impl Frame {
    fn parse(v: &Value) -> Result<Frame, Error> {
        let o = inner(v)?;
        let names = o
            .get("columns")
            .and_then(Value::as_array)
            .ok_or_else(|| parse_err("a data frame without columns"))?;
        let columns: HashMap<String, usize> = names
            .iter()
            .enumerate()
            .map(|(i, c)| (c.as_str().map_or_else(|| c.to_string(), str::to_owned), i))
            .collect();
        let mut index = Vec::new();
        for x in o.get("index").and_then(Value::as_array).map_or(&[][..], Vec::as_slice) {
            let i = number(x);
            if !(i.is_finite() && i.fract() == 0.0 && i.abs() < 9e15) {
                return Err(parse_err(format!("a data frame index entry that is not an integer: {x}")));
            }
            index.push(i as i64);
        }
        let mut sorted = index.clone();
        sorted.sort_unstable();
        if sorted.windows(2).any(|w| w.first() == w.last()) {
            return Err(parse_err("a data frame with a repeated index entry"));
        }
        let mut rows = Vec::new();
        for r in o.get("data").and_then(Value::as_array).map_or(&[][..], Vec::as_slice) {
            match r.as_array() {
                Some(r) if r.len() == names.len() => rows.push(r.clone()),
                _ => return Err(parse_err("a data frame row whose width differs from its columns")),
            }
        }
        if index.len() != rows.len() {
            return Err(parse_err("a data frame whose index and data differ in length"));
        }
        for flag in ["in_service", "opened"] {
            let column = columns.get(flag).copied();
            let text = |r: &Vec<Value>| column.and_then(|c| r.get(c)).is_some_and(Value::is_string);
            if let Some(row) = rows.iter().position(text) {
                return Err(parse_err(format!(
                    "row {row} of a table has text in \"{flag}\", not true or false"
                )));
            }
        }
        Ok(Frame { index, columns, rows })
    }

    fn len(&self) -> usize {
        self.rows.len()
    }

    fn get(&self, row: usize, col: &str) -> Option<&Value> {
        let c = *self.columns.get(col)?;
        self.rows.get(row)?.get(c)
    }

    fn has(&self, col: &str) -> bool {
        self.columns.contains_key(col)
    }

    fn num(&self, row: usize, col: &str) -> f64 {
        self.get(row, col).map_or(f64::NAN, number)
    }

    fn flag(&self, row: usize, col: &str) -> bool {
        match self.get(row, col) {
            Some(Value::Bool(b)) => *b,
            Some(Value::Null) | None => true,
            Some(v) => number(v) != 0.0,
        }
    }

    fn text(&self, row: usize, col: &str) -> Option<String> {
        match self.get(row, col)? {
            Value::String(s) => Some(s.clone()),
            Value::Null => None,
            v => Some(v.to_string()),
        }
    }
}

impl Network {
    /// Load a pandapipes JSON network with the default [`Limits`].
    ///
    /// # Errors
    ///
    /// [`Error::Limit`], [`Error::Parse`], [`Error::Unsupported`] naming what is not
    /// modelled, or [`Error::Invalid`] with every problem.
    pub fn from_pandapipes_json(text: &str) -> Result<Network, Error> {
        Network::from_pandapipes_json_with(text, &Limits::default())
    }

    /// Load a pandapipes JSON network with `limits`.
    ///
    /// # Errors
    ///
    /// As [`Network::from_pandapipes_json`].
    pub fn from_pandapipes_json_with(text: &str, limits: &Limits) -> Result<Network, Error> {
        limits.check_bytes(text.len())?;
        let root = parse_json(text)?;
        if root.get("_class").and_then(Value::as_str) != Some("pandapipesNet") {
            return Err(parse_err("not a pandapipes network (no \"_class\": \"pandapipesNet\")"));
        }
        let obj =
            root.get("_object").and_then(Value::as_object).ok_or_else(|| parse_err("no \"_object\""))?;

        // Tables: supported ones parsed, others refused when not empty.
        let mut frames: HashMap<&str, Frame> = HashMap::new();
        for (key, value) in obj {
            let is_frame = value.get("_class").and_then(Value::as_str) == Some("DataFrame");
            if !is_frame || key.starts_with("res_") || key.ends_with("_geodata") {
                continue;
            }
            let frame = Frame::parse(value)?;
            if let Some(name) = SUPPORTED.iter().find(|s| **s == key.as_str()) {
                frames.insert(name, frame);
            } else if frame.len() > 0
                && (key == "controller" || JUNCTION_COLUMNS.iter().any(|c| frame.has(c)))
            {
                return Err(Error::Unsupported {
                    what: format!(
                        "pandapipes table \"{key}\" ({} rows): pipegrid does not model it",
                        frame.len()
                    ),
                });
            }
        }
        let count: usize = frames.values().map(Frame::len).sum();
        limits.check_elements(count)?;

        let (fluid, ground) = fluid(obj.get("fluid"), frames.get("junction"))?;
        if fluid.is_gas() {
            if let Some(t) = frames.get("pump").filter(|t| t.len() > 0) {
                return Err(Error::Unsupported {
                    what: format!(
                        "pandapipes table \"pump\" ({} rows) in a gas network: pipegrid does not model compressors",
                        t.len()
                    ),
                });
            }
        }
        let pumps_std = obj.get("std_types").and_then(|s| s.get("pump"));
        let mut problems = Vec::new();
        // Pipes without a temperature around them take the one the file's options set, by default
        // 293.15 K. A gas flows at its junctions' temperature.
        let ambient = obj.get("user_pf_options").and_then(|o| o.get("ambient_temperature")).map(number);
        let ambient =
            if fluid.is_gas() { ground.0 } else { ambient.filter(|t| t.is_finite()).unwrap_or(293.15) };
        let net = build(fluid, Kelvin(ambient), &frames, pumps_std, &mut problems)?;
        if let Err(Error::Invalid(more)) = crate::validate::validate(&net) {
            problems.extend(more);
        }
        if problems.is_empty() { Ok(net) } else { Err(Error::Invalid(problems)) }
    }
}

/// The junctions' fluid temperature, if it is the same at every junction that gives one
/// (pandapipes' default 293.15 K if none does); an error naming the spread otherwise.
fn ground_temperature(junctions: Option<&Frame>) -> Result<Kelvin, Error> {
    let t: Vec<f64> = junctions
        .map(|f| (0..f.len()).map(|r| f.num(r, "tfluid_k")).filter(|v| v.is_finite()).collect())
        .unwrap_or_default();
    let (lo, hi) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    if t.is_empty() {
        Ok(Kelvin(293.15))
    } else if hi - lo <= 1e-9 * hi {
        Ok(Kelvin(lo))
    } else {
        Err(Error::Unsupported {
            what: format!(
                "junction temperatures tfluid_k from {lo} K to {hi} K: pipegrid's gas flows at one ground temperature"
            ),
        })
    }
}

/// The fluid, and for a gas the ground temperature it flows at.
fn fluid(v: Option<&Value>, junctions: Option<&Frame>) -> Result<(Fluid, Kelvin), Error> {
    let Some(v) = v else { return Ok((Fluid::water(), Kelvin(f64::NAN))) };
    let f = inner(v)?;
    let name = f.get("name").and_then(Value::as_str).unwrap_or("pandapipes fluid").to_owned();
    let gas = f.get("is_gas").and_then(Value::as_bool) == Some(true)
        || f.get("fluid_type").and_then(Value::as_str) == Some("gas");
    let props = f.get("all_properties").ok_or_else(|| parse_err("fluid without properties"))?;
    let prop = |key: &str| -> Result<Property, Error> {
        let p = props.get(key).ok_or_else(|| parse_err(format!("fluid without {key}")))?;
        let class = p.get("_class").and_then(Value::as_str).unwrap_or("");
        let o = inner(p)?;
        match class {
            "FluidPropertyConstant" => Ok(Property::Constant(o.get("value").map_or(f64::NAN, number))),
            "FluidPropertyLinear" => Ok(Property::Linear {
                intercept: o.get("offset").map_or(f64::NAN, number),
                slope: o.get("slope").map_or(f64::NAN, number),
            }),
            "FluidPropertyInterExtra" => {
                let x = o.get("x").map(numbers).unwrap_or_default();
                let y = o.get("y").map(numbers).unwrap_or_default();
                if x.len() != y.len() {
                    return Err(parse_err(format!(
                        "fluid property {key} with {} x and {} y values",
                        x.len(),
                        y.len()
                    )));
                }
                Ok(Property::Table(x.into_iter().zip(y).collect()))
            }
            other => Err(Error::Unsupported { what: format!("fluid property {key} of type \"{other}\"") }),
        }
    };
    if gas {
        let ground = ground_temperature(junctions)?;
        // pandapipes' density property of a gas is its normal density (at 0 °C, 1.01325 bar).
        let (tn, pn) = crate::fluid::NORMAL;
        let rho_n = prop("density")?.at(tn.0);
        let mu = prop("viscosity")?.at(ground.0);
        // offset + slope·p with p absolute in bar.
        let (k0, slope) = match prop("compressibility")? {
            Property::Constant(z) => (z, 0.0),
            Property::Linear { intercept, slope } => (intercept, slope / PA_PER_BAR),
            Property::Table(_) => {
                return Err(Error::Unsupported {
                    what: "a tabulated gas compressibility (pipegrid takes a constant or linear one)".into(),
                });
            }
        };
        let marked = props.get("compressibility").and_then(|p| inner(p).ok()?.get("is_k_factor")?.as_bool());
        let z_n = if marked.unwrap_or(name == "STANET_fluid") { 1.0 } else { k0 + slope * pn.0 };
        return Ok((Fluid::linear_gas(&name, rho_n, mu, k0 / z_n, slope / z_n), ground));
    }
    Ok((Fluid::custom(&name, prop("density")?, prop("viscosity")?, prop("heat_capacity")?), Kelvin(f64::NAN)))
}

#[allow(clippy::too_many_lines)]
fn build(
    fluid: Fluid,
    ambient: Kelvin,
    frames: &HashMap<&str, Frame>,
    pumps_std: Option<&Value>,
    problems: &mut Vec<Problem>,
) -> Result<Network, Error> {
    let gas = fluid.is_gas();
    let mut net = Network::with_fluid(fluid);
    net.ambient = ambient;
    let empty = Frame { index: Vec::new(), columns: HashMap::new(), rows: Vec::new() };
    let table = |name: &str| frames.get(name).unwrap_or(&empty);

    let jt = table("junction");
    let mut index: HashMap<i64, usize> = HashMap::new();
    let mut live: Vec<bool> = Vec::with_capacity(jt.len());
    let mut tfluid: Vec<f64> = Vec::with_capacity(jt.len());
    for r in 0..jt.len() {
        if let Some(&idx) = jt.index.get(r) {
            index.insert(idx, r);
        }
        net.junctions.push(Junction {
            elevation: Metres(if jt.has("height_m") { jt.num(r, "height_m") } else { 0.0 }),
            name: jt.text(r, "name"),
        });
        live.push(jt.flag(r, "in_service"));
        tfluid.push(jt.num(r, "tfluid_k"));
    }
    let n = net.junctions.len();
    let mut junction =
        |kind: Kind, i: usize, name: Option<&str>, field: &'static str, v: f64| -> JunctionId {
            if let Some(j) = index.get(&(v as i64)).copied().filter(|_| v.fract() == 0.0) {
                JunctionId(j)
            } else {
                problems.push(Problem {
                    element: ElementRef::new(kind, i, name),
                    field,
                    rule: format!("refers to junction {v}, which is not in the junction table"),
                    fix: "refer to a junction index of the junction table".into(),
                });
                JunctionId(n)
            }
        };
    let alive = |live: &[bool], js: &[JunctionId]| js.iter().all(|j| live.get(j.0).copied().unwrap_or(true));

    let t = table("pipe");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let from = junction(Kind::Pipe, r, name.as_deref(), "from", t.num(r, "from_junction"));
        let to = junction(Kind::Pipe, r, name.as_deref(), "to", t.num(r, "to_junction"));
        let d = if t.has("inner_diameter_mm") {
            t.num(r, "inner_diameter_mm") * 1e-3
        } else {
            t.num(r, "diameter_m")
        };
        let outer = t.num(r, "outer_diameter_mm") * 1e-3;
        let u = if t.has("u_w_per_m2k") { t.num(r, "u_w_per_m2k") } else { t.num(r, "alpha_w_per_m2k") };
        let qext = t.num(r, "qext_w");
        if qext.is_finite() && qext != 0.0 {
            return Err(Error::Unsupported { what: format!("pipe {r}: external heat qext_w = {qext} W") });
        }
        let ta = t.num(r, "text_k");
        net.pipes.push(Pipe {
            from,
            to,
            length: Metres(t.num(r, "length_km") * 1e3),
            diameter: Metres(d),
            roughness: Metres(t.num(r, "k_mm") * 1e-3),
            heat_loss: WattsPerMetreKelvin(if u.is_finite() && !gas {
                u * core::f64::consts::PI * if outer.is_finite() { outer } else { d }
            } else {
                0.0
            }),
            wall_capacity: JoulesPerMetreKelvin(0.0),
            ambient: (ta.is_finite() && !gas).then_some(Kelvin(ta)),
            loss_coefficient: zero_if_nan(t.num(r, "loss_coefficient")),
            in_service: t.flag(r, "in_service") && alive(&live, &[from, to]),
            name,
        });
    }

    let t = table("valve");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let (fc, tc) = if t.has("from_junction") {
            ("from_junction", "to_junction")
        } else {
            if t.text(r, "et").as_deref().is_some_and(|et| et != "j" && et != "ju") {
                return Err(Error::Unsupported {
                    what: format!("valve {r} to an element other than a junction"),
                });
            }
            ("junction", "element")
        };
        let from = junction(Kind::Valve, r, name.as_deref(), "from", t.num(r, fc));
        let to = junction(Kind::Valve, r, name.as_deref(), "to", t.num(r, tc));
        let d = if t.has("inner_diameter_mm") {
            t.num(r, "inner_diameter_mm") * 1e-3
        } else {
            t.num(r, "diameter_m")
        };
        net.valves.push(Valve {
            from,
            to,
            diameter: Metres(d),
            loss_coefficient: zero_if_nan(t.num(r, "loss_coefficient")),
            open: t.flag(r, "opened"),
            in_service: t.flag(r, "in_service") && alive(&live, &[from, to]),
            name,
        });
    }

    let t = table("pump");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let from = junction(Kind::Pump, r, name.as_deref(), "from", t.num(r, "from_junction"));
        let to = junction(Kind::Pump, r, name.as_deref(), "to", t.num(r, "to_junction"));
        let std = t.text(r, "std_type").unwrap_or_default();
        let reg = pumps_std
            .and_then(|s| s.get(&std))
            .map(inner)
            .transpose()?
            .and_then(|o| o.get("reg_par").map(numbers))
            .ok_or_else(|| Error::Unsupported {
                what: format!("pump {r}: standard type \"{std}\" without a regression polynomial"),
            })?;
        // numpy polyfit order: highest degree first; bar over m³/h.
        let mut coef: Vec<f64> = reg.iter().rev().copied().collect();
        while coef.len() > 3 && coef.last().is_some_and(|c| c.abs() < 1e-12) {
            coef.pop();
        }
        if coef.len() > 3 {
            return Err(Error::Unsupported {
                what: format!("pump {r}: a curve of degree {} (pipegrid takes up to 2)", coef.len() - 1),
            });
        }
        let c = |k: usize| coef.get(k).copied().unwrap_or(0.0);
        let h = 3600.0;
        net.pumps.push(Pump {
            from,
            to,
            // The file does not say up to which flow the curve was fitted: none has 10⁴ m³/h.
            curve: PumpCurve::coefficients(
                c(0) * PA_PER_BAR,
                c(1) * PA_PER_BAR * h,
                c(2) * PA_PER_BAR * h * h,
            )
            .settled(1e4 / h),
            in_service: t.flag(r, "in_service") && alive(&live, &[from, to]),
            name,
        });
    }

    let t = table("ext_grid");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let ty = t.text(r, "type").unwrap_or_else(|| "pt".into());
        if ty == "t" {
            return Err(Error::Unsupported {
                what: format!("ext_grid {r} of type \"t\" (a temperature without a pressure)"),
            });
        }
        let j = junction(Kind::Feed, r, name.as_deref(), "junction", t.num(r, "junction"));
        let mut tk = t.num(r, "t_k");
        if !tk.is_finite() {
            tk = tfluid.get(j.0).copied().filter(|v| v.is_finite()).unwrap_or(293.15);
        }
        net.feeds.push(Feed {
            junction: j,
            pressure: Pascals(t.num(r, "p_bar") * PA_PER_BAR),
            temperature: (!gas).then_some(Kelvin(tk)),
            fluid: None,
            in_service: t.flag(r, "in_service") && alive(&live, &[j]),
            name,
        });
    }

    let t = table("sink");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let j = junction(Kind::Sink, r, name.as_deref(), "junction", t.num(r, "junction"));
        let scaling = if t.has("scaling") { t.num(r, "scaling") } else { 1.0 };
        net.sinks.push(Sink {
            junction: j,
            demand: SinkDemand::MassFlow(KilogramsPerSecond(t.num(r, "mdot_kg_per_s") * scaling)),
            in_service: t.flag(r, "in_service") && alive(&live, &[j]),
            name,
        });
    }

    let t = table("source");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let j = junction(Kind::Source, r, name.as_deref(), "junction", t.num(r, "junction"));
        let scaling = if t.has("scaling") { t.num(r, "scaling") } else { 1.0 };
        net.sources.push(Source {
            junction: j,
            mass_flow: KilogramsPerSecond(t.num(r, "mdot_kg_per_s") * scaling),
            // A pandapipes source carries no temperature: it enters at its junction's.
            temperature: None,
            fluid: None,
            in_service: t.flag(r, "in_service") && alive(&live, &[j]),
            name,
        });
    }

    let t = table("heat_consumer");
    for r in 0..t.len() {
        let name = t.text(r, "name");
        let inlet = junction(Kind::Consumer, r, name.as_deref(), "inlet", t.num(r, "from_junction"));
        let outlet = junction(Kind::Consumer, r, name.as_deref(), "outlet", t.num(r, "to_junction"));
        let (q, m, dt, tr) = (
            t.num(r, "qext_w"),
            t.num(r, "controlled_mdot_kg_per_s"),
            t.num(r, "deltat_k"),
            t.num(r, "treturn_k"),
        );
        let control = match (q.is_finite(), m.is_finite(), dt.is_finite(), tr.is_finite()) {
            (true, true, false, false) => ConsumerControl::MassFlow(KilogramsPerSecond(m)),
            (true, false, true, false) => ConsumerControl::TemperatureDrop(KelvinDelta(dt)),
            (true, false, false, true) => ConsumerControl::ReturnTemperature(Kelvin(tr)),
            _ => {
                return Err(Error::Unsupported {
                    what: format!(
                        "heat_consumer {r}: pipegrid takes qext_w with exactly one of controlled_mdot_kg_per_s, deltat_k, treturn_k"
                    ),
                });
            }
        };
        net.consumers.push(Consumer {
            inlet,
            outlet,
            demand: Watts(q),
            control,
            min_supply: None,
            min_dp: None,
            max_flow: None,
            in_service: t.flag(r, "in_service") && alive(&live, &[inlet, outlet]),
            name,
        });
    }

    for (table_name, mass) in [("circ_pump_pressure", false), ("circ_pump_mass", true)] {
        let t = table(table_name);
        for r in 0..t.len() {
            let name = t.text(r, "name");
            // Type "t" holds a temperature only; every other one holds the pressure too.
            if t.text(r, "type").as_deref() == Some("t") {
                return Err(Error::Unsupported {
                    what: format!("{table_name} {r} of type \"t\" (a temperature without a pressure)"),
                });
            }
            let inlet = junction(Kind::Plant, r, name.as_deref(), "inlet", t.num(r, "return_junction"));
            let outlet = junction(Kind::Plant, r, name.as_deref(), "outlet", t.num(r, "flow_junction"));
            let control = if mass {
                PlantControl::MassFlow(KilogramsPerSecond(t.num(r, "mdot_flow_kg_per_s")))
            } else {
                PlantControl::Lift(Pascals(t.num(r, "plift_bar") * PA_PER_BAR))
            };
            net.plants.push(Plant {
                inlet,
                outlet,
                supply_pressure: Pascals(t.num(r, "p_flow_bar") * PA_PER_BAR),
                supply_temperature: Kelvin(t.num(r, "t_flow_k")),
                control,
                in_service: t.flag(r, "in_service") && alive(&live, &[inlet, outlet]),
                name,
            });
        }
    }
    Ok(net)
}

fn zero_if_nan(v: f64) -> f64 {
    if v.is_nan() { 0.0 } else { v }
}
