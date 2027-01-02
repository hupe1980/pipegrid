//! The network an INP file describes, in SI units.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Arc;

use super::rules::{self, Rule};
use super::{Inp, Remark};
use crate::error::{ElementRef, Error, Kind, Problem};
use crate::math::{ln, pow};

/// Feet, inches and US gallons are exact (NIST SP 811 (2008), Appendix B.8).
const FOOT: f64 = 0.3048;
const GALLON: f64 = 3.785_411_784e-3;
/// Standard gravity, m/s².
pub(super) const G: f64 = 9.806_65;
/// Water's density in this format, kg/m³: heads and volume flows do not depend on it.
pub(super) const RHO: f64 = 1000.0;
/// Water's kinematic viscosity at 20 °C in this format, m²/s: 1.1e-5 ft²/s (EPANET manual,
/// §3.1, property VISCOSITY of the analysis options).
const VISCOSITY: f64 = 1.1e-5 * FOOT * FOOT;

pub(super) const DAY: u32 = 86_400;

/// Flow units: name, m³/s, and whether lengths are in feet.
const UNITS: [(&str, f64, bool); 12] = [
    ("CFS", FOOT * FOOT * FOOT, true),
    ("GPM", GALLON / 60.0, true),
    ("MGD", GALLON * 1e6 / 86_400.0, true),
    ("IMGD", 4.546_09e-3 * 1e6 / 86_400.0, true),
    ("AFD", 43_560.0 * FOOT * FOOT * FOOT / 86_400.0, true),
    ("LPS", 1e-3, false),
    ("SI", 1e-3, false),
    ("LPM", 1e-3 / 60.0, false),
    ("MLD", 1e3 / 86_400.0, false),
    ("CMH", 1.0 / 3600.0, false),
    ("CMD", 1.0 / 86_400.0, false),
    ("CMS", 1.0, false),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Headloss {
    HazenWilliams,
    DarcyWeisbach,
    ChezyManning,
}

#[derive(Debug)]
pub(super) struct Node {
    pub id: String,
    pub kind: Kind,
    /// Position among the nodes of its kind.
    pub index: usize,
    pub elevation: f64,
    /// Demands in m³/s with their patterns; for a reservoir its head in m.
    pub demands: Vec<(f64, Option<usize>)>,
    pub tank: Option<Tank>,
}

#[derive(Debug)]
pub(super) struct Tank {
    pub level: f64,
    pub min: f64,
    pub max: f64,
    pub area: f64,
    /// Depth in m and volume in m³, both rising.
    pub curve: Option<Vec<(f64, f64)>>,
    pub overflow: bool,
}

impl Tank {
    /// The volume at `level`; the curve's end pieces go on beyond it.
    pub fn volume(&self, level: f64) -> f64 {
        self.curve.as_ref().map_or(level * self.area, |c| line(c, level, |p| p))
    }

    pub fn level_at(&self, volume: f64) -> f64 {
        self.curve.as_ref().map_or(volume / self.area, |c| line(c, volume, |(a, b)| (b, a)))
    }
}

/// The piecewise straight line through `points` at `x`, after `axes` has ordered each point.
pub(super) fn line(points: &[(f64, f64)], x: f64, axes: impl Fn((f64, f64)) -> (f64, f64)) -> f64 {
    let i = points.partition_point(|p| axes(*p).0 <= x).clamp(1, points.len().max(2) - 1);
    match (points.get(i - 1), points.get(i)) {
        (Some(&a), Some(&b)) => {
            let (a, b) = (axes(a), axes(b));
            a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
        }
        _ => f64::NAN,
    }
}

#[derive(Clone, Debug)]
pub(super) enum Curve {
    /// `h0 − r·Q^n`, in m and m³/s.
    Power { h0: f64, r: f64, n: f64 },
    /// Points of flow in m³/s and lift in m.
    Points(Arc<[(f64, f64)]>),
    /// Constant power, W.
    Constant(f64),
}

#[derive(Debug)]
pub(super) enum Device {
    /// Roughness in the unit of the headloss formula (m for Darcy–Weisbach), loss coefficient.
    Pipe {
        length: f64,
        diameter: f64,
        roughness: f64,
        minor: f64,
        check: bool,
    },
    Pump {
        curve: Curve,
        pattern: Option<usize>,
    },
    /// The loss coefficient when fully open.
    Valve {
        diameter: f64,
        minor: f64,
        kind: Valve,
    },
}

/// What a valve's setting is (EPANET manual, §3.1, Valves).
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Valve {
    /// TCV: its loss coefficient.
    Throttle,
    /// PRV and PSV: the most pressure behind it and the least before it, m.
    Reducing,
    Sustaining,
    /// PBV: the pressure it takes off, m.
    Breaker,
    /// FCV: the most flow, m³/s.
    Flow,
    /// GPV: none. The flow in m³/s and the loss in m at the points of its curve.
    Curve(Vec<(f64, f64)>),
    /// PCV: how far it is open in percent, with the share of the open valve's flow coefficient
    /// in percent over that.
    Position(Vec<(f64, f64)>),
}

#[derive(Debug)]
pub(super) struct Link {
    pub id: String,
    pub kind: Kind,
    pub index: usize,
    pub from: usize,
    pub to: usize,
    pub device: Device,
    pub open: bool,
    /// A pump's speed or what [`Valve`] says; `None` where a valve is held fully open.
    pub setting: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum When {
    /// Seconds from the start.
    Time(u32),
    /// Seconds after midnight.
    Clock(u32),
    /// The head of a node in m, reached from below or from above.
    Above(usize, f64),
    Below(usize, f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Action {
    Open,
    Close,
    Set(f64),
}

#[derive(Debug)]
pub(super) struct Control {
    pub link: usize,
    pub action: Action,
    pub when: When,
}

/// Demand that depends on pressure: none below `min`, all from `required` on, both in m, and
/// `((p − min)/(required − min))^exponent` of it in between.
#[derive(Clone, Copy, Debug)]
pub(super) struct PressureDriven {
    pub min: f64,
    pub required: f64,
    pub exponent: f64,
}

/// An opening through which `c·p^exponent` leaves a junction, m³/s with p in m.
#[derive(Debug)]
pub(super) struct Emitter {
    pub node: usize,
    pub c: f64,
}

/// What leaves a pipe through its leaks: `fixed·√h + expanding·h^1.5` in m³/s at a head of `h` m,
/// in equal parts at `nodes`.
#[derive(Debug)]
pub(super) struct Leak {
    pub link: usize,
    pub nodes: Vec<usize>,
    pub fixed: f64,
    pub expanding: f64,
}

/// What a pump's energy depends on beside its flow and lift.
#[derive(Clone, Debug)]
pub(super) struct Drive {
    pub link: usize,
    /// Efficiency in percent over the flow in m³/s at full speed; one point where it is constant.
    pub efficiency: Vec<(f64, f64)>,
    /// Per kWh, and the pattern it follows.
    pub price: f64,
    pub pattern: Option<usize>,
}

impl Drive {
    /// The share of the electrical power that reaches the water. Between its points the curve is
    /// straight, beyond them flat. At another speed it is read at the flow of full speed and
    /// corrected by `η = 100 − (100 − η₀)·(1/speed)^0.1` (Sârbu, I. & Borza, I. (1998), Energetic
    /// optimization of water pumping in distribution systems, Periodica Polytechnica Mech. Eng.
    /// 42(2):141–152).
    pub fn efficiency(&self, flow: f64, speed: f64) -> f64 {
        let points = &self.efficiency;
        let (Some(first), Some(last)) = (points.first(), points.last()) else { return f64::NAN };
        if points.len() == 1 {
            return (first.1 / 100.0).clamp(0.01, 1.0);
        }
        let percent = line(points, (flow / speed).clamp(first.0, last.0), |p| p);
        ((100.0 - (100.0 - percent) * pow(speed, -0.1)) / 100.0).clamp(0.01, 1.0)
    }
}

/// SI units per unit of the file; pressures in m.
pub(super) struct Units {
    pub flow: f64,
    pub length: f64,
    pub head: f64,
}

#[derive(Debug)]
pub(super) struct Times {
    pub duration: u32,
    pub hydraulic: u32,
    pub pattern: u32,
    pub pattern_start: u32,
    pub report: u32,
    pub report_start: u32,
    pub clock: u32,
    pub rule: u32,
}

#[derive(Debug)]
pub(super) struct Model {
    pub nodes: Vec<Node>,
    pub links: Vec<Link>,
    pub patterns: Vec<Vec<f64>>,
    pub controls: Vec<Control>,
    pub rules: Vec<Rule>,
    pub pressure_driven: Option<PressureDriven>,
    pub emitters: Vec<Emitter>,
    /// The exponent of every emitter, and whether water may enter through them.
    pub emitter_exponent: f64,
    pub backflow: bool,
    pub leaks: Vec<Leak>,
    /// One for every pump, in their order.
    pub drives: Vec<Drive>,
    /// The cost of every kW of the highest power all pumps draw together.
    pub demand_charge: f64,
    pub times: Times,
    pub headloss: Headloss,
    /// Kinematic viscosity, m²/s.
    pub viscosity: f64,
    /// Pressure in Pa per metre of water.
    pub weight: f64,
    pub multiplier: f64,
}

impl Model {
    /// Loss of head in a pipe as `c·Q^n`, m and m³/s. Hazen–Williams as in Table 3.1 of the
    /// manual, whose constant 4.727 is for feet and ft³/s. Manning's `v = R^(2/3)·S^(1/2)/n` with
    /// `R = d/4` (Chow, V.T. (1959), Open-Channel Hydraulics, McGraw-Hill, §5-6), solved for the
    /// loss. EPANET's rounded constant gives 0.6 % less.
    pub fn resistance(&self, length: f64, diameter: f64, roughness: f64) -> (f64, f64) {
        match self.headloss {
            Headloss::ChezyManning => {
                let v = 4.0 / (core::f64::consts::PI * diameter * diameter);
                (length * roughness * roughness * v * v * pow(diameter / 4.0, -4.0 / 3.0), 2.0)
            }
            _ => (
                4.727
                    * pow(FOOT, 4.871 - 3.0 * 1.852)
                    * pow(roughness, -1.852)
                    * pow(diameter, -4.871)
                    * length,
                1.852,
            ),
        }
    }
}

/// `H:MM`, `H:MM:SS` or a number in `unit` (hours by default), or a time of day with AM or PM.
pub(super) fn seconds(words: &[&str]) -> Option<u32> {
    let (value, unit) = (words.first()?, words.get(1).map(|u| u.to_ascii_uppercase()));
    let (hours, clock) = if value.contains(':') {
        let mut parts = value.split(':').map(str::parse::<f64>);
        let mut next = || parts.next().map_or(Some(0.0), Result::ok);
        let (h, m, s) = (next()?, next()?, next()?);
        if parts.next().is_some() || m >= 60.0 || s >= 60.0 {
            return None;
        }
        (h + m / 60.0 + s / 3600.0, true)
    } else {
        (value.parse::<f64>().ok()?, false)
    };
    let hours = match unit.as_deref() {
        None => hours,
        Some("AM") if hours < 13.0 => hours % 12.0,
        Some("PM") if hours < 13.0 => hours % 12.0 + 12.0,
        Some(_) if clock => return None,
        Some(u) if u.starts_with("SEC") => hours / 3600.0,
        Some(u) if u.starts_with("MIN") => hours / 60.0,
        Some(u) if u.starts_with("HOU") => hours,
        Some(u) if u.starts_with("DAY") => hours * 24.0,
        Some(_) => return None,
    };
    let s = (hours * 3600.0).round();
    (s >= 0.0 && s <= f64::from(u32::MAX / 4)).then_some(s as u32)
}

/// Collects every problem; values of the wrong form read as 1 meanwhile.
pub(super) struct Reader<'a> {
    pub inp: &'a Inp,
    problems: Vec<Problem>,
    nodes: HashMap<&'a str, usize>,
    links: HashMap<&'a str, usize>,
    patterns: HashMap<&'a str, usize>,
    curves: HashMap<&'a str, Vec<(f64, f64)>>,
}

impl<'a> Reader<'a> {
    pub fn push(&mut self, e: &ElementRef, field: &'static str, line: usize, rule: &str, fix: &str) {
        let rule = format!("{} (line {line})", crate::error::escape(rule));
        self.problems.push(Problem { element: e.clone(), field, rule, fix: fix.into() });
    }

    /// The number in column `i`; `default` where the line ends before it.
    fn number(
        &mut self,
        e: &ElementRef,
        field: &'static str,
        row: &(usize, Vec<&'a str>),
        i: usize,
        default: Option<f64>,
    ) -> f64 {
        let value = row.1.get(i).map(|v| v.parse::<f64>().ok().filter(|x| x.is_finite()));
        match (value, default) {
            (Some(Some(v)), _) => return v,
            (None, Some(d)) => return d,
            (None, None) => self.push(e, field, row.0, "is missing", "add the value"),
            (Some(None), _) => {
                let rule = format!("is {:?}, not a number", row.1.get(i).unwrap_or(&""));
                self.push(e, field, row.0, &rule, "give a finite number");
            }
        }
        1.0
    }

    /// `check` holds for a value of the file, or it is a problem.
    fn must(&mut self, ok: bool, e: &ElementRef, field: &'static str, line: usize, rule: &str) {
        if !ok {
            self.push(e, field, line, rule, "correct the value");
        }
    }

    pub fn known(&mut self, map: Which, e: &ElementRef, field: &'static str, line: usize, id: &str) -> usize {
        let (found, what) = match map {
            Which::Node => (self.nodes.get(id), "node"),
            Which::Link => (self.links.get(id), "link"),
            Which::Pattern => (self.patterns.get(id), "pattern"),
        };
        found.copied().unwrap_or_else(|| {
            self.push(
                e,
                field,
                line,
                &format!("names the {what} {id:?}, which does not exist"),
                "correct the id",
            );
            0
        })
    }

    fn pattern(&mut self, e: &ElementRef, line: usize, id: Option<&&str>) -> Option<usize> {
        id.map(|id| self.known(Which::Pattern, e, "pattern", line, id))
    }

    fn curve(&mut self, e: &ElementRef, line: usize, id: &str) -> Vec<(f64, f64)> {
        self.curves.get(id).cloned().unwrap_or_else(|| {
            self.push(
                e,
                "curve",
                line,
                &format!("names the curve {id:?}, which does not exist"),
                "correct the id",
            );
            Vec::new()
        })
    }

    /// Whether a control or rule may do `action` to `link`.
    pub fn controls(&mut self, link: &Link, action: Action, field: &'static str, line: usize) {
        let whole = ElementRef::network();
        let check = matches!(link.device, Device::Pipe { check: true, .. });
        self.must(!check, &whole, field, line, "controls a pipe with a check valve");
        self.setting(link, action, &whole, field, line);
    }

    /// Whether `link` can have the setting of `action`.
    fn setting(&mut self, link: &Link, action: Action, e: &ElementRef, field: &'static str, line: usize) {
        let Action::Set(v) = action else { return };
        let Device::Valve { kind, .. } = &link.device else { return };
        let rule = match kind {
            Valve::Curve(_) => "sets a GPV, which has a curve and no setting",
            Valve::Throttle | Valve::Flow | Valve::Breaker if v < 0.0 => "must not be negative",
            Valve::Position(_) if !(0.0..=100.0).contains(&v) => "is a percentage from 0 to 100",
            _ => return,
        };
        self.push(e, field, line, rule, "correct the value");
    }
}

#[derive(Clone, Copy)]
pub(super) enum Which {
    Node,
    Link,
    Pattern,
}

/// Options that pressures and flows do not depend on, or that only steer another solver.
const HARMLESS: [&str; 14] = [
    "TRIALS",
    "ACCURACY",
    "HEADERROR",
    "FLOWCHANGE",
    "CHECKFREQ",
    "MAXCHECK",
    "DAMPLIMIT",
    "UNBALANCED",
    "QUALITY",
    "DIFFUSIVITY",
    "TOLERANCE",
    "MAP",
    "SEGMENTS",
    "VERIFY",
];

/// The value of an option, by the first word or words of its line.
pub(super) fn option<'a>(row: &[&'a str]) -> (String, Option<&'a str>) {
    let first = row.first().map(|w| w.to_ascii_uppercase()).unwrap_or_default();
    let two = ["DEMAND", "SPECIFIC", "EMITTER", "MINIMUM", "REQUIRED", "PRESSURE"].contains(&first.as_str());
    match (two, row.get(1), row.get(2)) {
        (true, Some(second), Some(value)) => {
            (format!("{first} {}", second.to_ascii_uppercase()), Some(value))
        }
        _ => (first, row.get(1).copied()),
    }
}

pub(super) fn remarks(inp: &Inp) -> Vec<Remark> {
    let mut out: Vec<Remark> = Vec::new();
    let mut note = |section: &str, line: usize, what: String, blocks: bool| {
        let what = crate::error::escape(&what);
        out.push(Remark { section: crate::error::escape(section), line, what, blocks });
    };
    let nonzero = |v: Option<&&str>| v.is_none_or(|v| v.parse::<f64>() != Ok(0.0));
    for (section, what) in [
        ("QUALITY", "initial water quality"),
        ("SOURCES", "sources of a substance"),
        ("REACTIONS", "reactions of a substance"),
        ("MIXING", "mixing inside tanks"),
        ("REPORT", "the layout of EPANET's report"),
        ("END", "text after the end of the network"),
    ] {
        let mut rows = inp.rows(section);
        if let Some((line, _)) = rows.next() {
            note(section, line, format!("{what} ({} lines)", rows.count() + 1), false);
        }
    }
    for (section, columns) in [
        ("JUNCTIONS", 4),
        ("RESERVOIRS", 3),
        ("TANKS", 9),
        ("PIPES", 8),
        ("VALVES", 8),
        ("DEMANDS", 3),
        ("EMITTERS", 2),
        ("LEAKAGE", 3),
        ("ENERGY", 3),
        ("STATUS", 2),
        ("CONTROLS", 8),
        ("OPTIONS", 3),
    ] {
        for (line, row) in inp.rows(section) {
            let columns = match (section, row.get(3), option(&row).0.as_str()) {
                // LINK id status AT TIME t, or CLOCKTIME t AM.
                ("CONTROLS", Some(at), _) if at.eq_ignore_ascii_case("AT") => 7,
                ("ENERGY", ..) if row.first().is_some_and(|w| w.eq_ignore_ascii_case("PUMP")) => 4,
                ("RESERVOIRS", ..) if is_tank(section, &row) => 9,
                ("OPTIONS", _, "QUALITY" | "MAP" | "HYDRAULICS" | "UNBALANCED") => usize::MAX,
                ("OPTIONS", _, name) if !name.contains(' ') => 2,
                _ => columns,
            };
            let disabled =
                section == "CONTROLS" && row.last().is_some_and(|w| w.eq_ignore_ascii_case("DISABLED"));
            let more = row.get(columns..row.len() - usize::from(disabled)).unwrap_or_default();
            if !more.is_empty() {
                note(
                    section,
                    line,
                    format!("more values than the line has columns: {}", more.join(" ")),
                    false,
                );
            }
        }
    }
    if let Some((line, _)) = inp.rows("ROUGHNESS").next() {
        note("ROUGHNESS", line, "roughness values of EPANET 1".into(), true);
    }
    let mut leaks =
        inp.rows("LEAKAGE").filter(|(_, r)| r.iter().skip(1).any(|v| nonzero(Some(v)))).peekable();
    if leaks.peek().is_some() {
        let tanks: HashSet<&str> = ["TANKS", "RESERVOIRS"]
            .iter()
            .flat_map(|s| inp.rows(s))
            .filter_map(|(_, r)| r.first().copied())
            .collect();
        let between: HashSet<&str> = (inp.rows("PIPES"))
            .filter(|(_, r)| matches!(r[..], [_, a, b, ..] if tanks.contains(a) && tanks.contains(b)))
            .filter_map(|(_, r)| r.first().copied())
            .collect();
        for (line, row) in leaks {
            if let Some(id) = row.first().filter(|id| between.contains(*id)) {
                note("LEAKAGE", line, format!("leakage from pipe {id} between two tanks"), false);
            }
        }
    }
    for (line, row) in inp.rows("OPTIONS") {
        let (name, value) = option(&row);
        let value = value.unwrap_or_default().to_ascii_uppercase();
        let what = row.join(" ");
        match name.as_str() {
            "HYDRAULICS" if value == "SAVE" => {
                note("OPTIONS", line, format!("{what}: a binary results file"), false);
            }
            // Read below.
            "DEMAND MODEL" | "UNITS" | "HEADLOSS" | "VISCOSITY" | "SPECIFIC GRAVITY" | "PATTERN"
            | "DEMAND MULTIPLIER" | "PRESSURE" | "EMITTER EXPONENT" | "EMITTER BACKFLOW" | "BACKFLOW"
            | "MINIMUM PRESSURE" | "REQUIRED PRESSURE" | "PRESSURE EXPONENT" => {}
            n if HARMLESS.contains(&n) => note("OPTIONS", line, format!("{what}: not used"), false),
            // In many copies of EPANET's examples; 1 is the value without it.
            "SPECIFIC VISCOSITY" if value == "1" => {}
            _ => note("OPTIONS", line, format!("{what}: an option pipegrid does not know"), true),
        }
    }
    for (line, row) in inp.rows("TIMES") {
        let first = row.first().map(|w| w.to_ascii_uppercase()).unwrap_or_default();
        let value = row.get(1).map(|w| w.to_ascii_uppercase()).unwrap_or_default();
        if first == "QUALITY" || (first == "STATISTIC" && value != "NONE") {
            note("TIMES", line, format!("{}: not used", row.join(" ")), false);
        }
    }
    let mut unknown = false;
    let mut name = "";
    for (i, l) in inp.lines.iter().enumerate() {
        if l.header {
            unknown = l.section.is_none();
            name = l.text.trim();
        } else if l.section.is_none() && !super::tokens(&l.text).is_empty() {
            let (section, what) = if unknown {
                (name.trim_matches(['[', ']']), "a section pipegrid does not know")
            } else {
                ("", "text before the first section")
            };
            note(section, i + 1, what.into(), unknown);
            unknown = false;
            if section.is_empty() {
                break;
            }
        }
    }
    out.sort_by_key(|r| r.line);
    out
}

/// A status word; `None` for a setting.
pub(super) fn is_open(word: &str) -> Option<bool> {
    match word.to_ascii_uppercase().as_str() {
        "OPEN" => Some(true),
        "CLOSED" => Some(false),
        _ => None,
    }
}

/// Fit `h0 − r·q^n` through a pump's points (EPANET manual, §3.1, Pumps): with one point the
/// shutoff head is 133 % of its head and the largest flow twice its flow; with three, the first
/// at zero flow, the curve passes through all of them; other curves are straight between points.
fn pump_curve(points: &[(f64, f64)]) -> Option<Curve> {
    let power = |h0: f64, (q1, h1): (f64, f64), (q2, h2): (f64, f64)| {
        let n = ln((h0 - h2) / (h0 - h1)) / ln(q2 / q1);
        let r = (h0 - h1) / pow(q1, n);
        (r.is_finite() && r > 0.0 && n > 0.0 && n <= 20.0).then_some(Curve::Power { h0, r, n })
    };
    match *points {
        [(q, h)] if q > 0.0 && h > 0.0 => power(4.0 / 3.0 * h, (q, h), (2.0 * q, 0.0)),
        [(0.0, h0), a, b] if h0 > a.1 && a.1 > b.1 && 0.0 < a.0 && a.0 < b.0 => power(h0, a, b),
        _ => {
            let falls = points.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0 && a.1 > b.1));
            (points.len() >= 2 && falls).then(|| Curve::Points(points.into()))
        }
    }
}

/// Whether a line of `[TANKS]` or `[RESERVOIRS]` is a tank. EPANET goes by its columns: one with a
/// head and at most a pattern is a reservoir, one that reaches the diameter a tank.
fn is_tank(section: &str, row: &[&str]) -> bool {
    row.len() > if section == "TANKS" { 3 } else { 5 }
}

/// Read the network, or every problem of the file.
#[allow(clippy::too_many_lines)]
pub(super) fn read(inp: &Inp) -> Result<Model, Error> {
    let blocking: Vec<String> = remarks(inp).iter().filter(|r| r.blocks).map(ToString::to_string).collect();
    if !blocking.is_empty() {
        let more =
            if blocking.len() > 10 { format!("; and {} more", blocking.len() - 10) } else { String::new() };
        let shown: Vec<String> = blocking.into_iter().take(10).collect();
        return Err(Error::Unsupported {
            what: format!("pressures and flows depend on {}{more}", shown.join("; ")),
        });
    }
    let count = [
        "JUNCTIONS",
        "RESERVOIRS",
        "TANKS",
        "PIPES",
        "PUMPS",
        "VALVES",
        "DEMANDS",
        "EMITTERS",
        "LEAKAGE",
        "ENERGY",
        "CONTROLS",
        "RULES",
    ]
    .iter()
    .map(|s| inp.rows(s).count())
    .sum();
    inp.limits.check_elements(count)?;

    let whole = ElementRef::network();
    let mut r = Reader {
        inp,
        problems: Vec::new(),
        nodes: HashMap::new(),
        links: HashMap::new(),
        patterns: HashMap::new(),
        curves: HashMap::new(),
    };

    // Options and units.
    let mut flow = GALLON / 60.0;
    let mut feet = true;
    let mut headloss = Headloss::HazenWilliams;
    let (mut viscosity, mut gravity, mut multiplier) = (1.0, 1.0, 1.0);
    let mut default_pattern = "1";
    let mut pressure = None;
    let (mut driven, mut backflow, mut emitter_exponent) = (false, true, 0.5);
    let mut wagner = PressureDriven { min: 0.0, required: 0.1, exponent: 0.5 };
    for row in inp.rows("OPTIONS") {
        let (name, value) = option(&row.1);
        let last = row.1.len() - 1;
        let word = value.unwrap_or_default().to_ascii_uppercase();
        match name.as_str() {
            "UNITS" => match UNITS.iter().find(|u| u.0 == word) {
                Some(u) => (flow, feet) = (u.1, u.2),
                None => r.push(
                    &whole,
                    "units",
                    row.0,
                    &format!("is {word:?}"),
                    "use a flow unit such as LPS or GPM",
                ),
            },
            "HEADLOSS" => match word.as_str() {
                "H-W" => headloss = Headloss::HazenWilliams,
                "D-W" => headloss = Headloss::DarcyWeisbach,
                "C-M" => headloss = Headloss::ChezyManning,
                _ => r.push(&whole, "headloss", row.0, &format!("is {word:?}"), "use H-W, D-W or C-M"),
            },
            "PRESSURE" => pressure = Some((row.0, word)),
            "DEMAND MODEL" => match word.as_str() {
                "DDA" => driven = false,
                "PDA" => driven = true,
                _ => r.push(&whole, "demand_model", row.0, &format!("is {word:?}"), "use DDA or PDA"),
            },
            "MINIMUM PRESSURE" => wagner.min = r.number(&whole, "minimum_pressure", &row, last, None),
            "REQUIRED PRESSURE" => wagner.required = r.number(&whole, "required_pressure", &row, last, None),
            "PRESSURE EXPONENT" => wagner.exponent = r.number(&whole, "pressure_exponent", &row, last, None),
            "EMITTER EXPONENT" => emitter_exponent = r.number(&whole, "emitter_exponent", &row, last, None),
            "EMITTER BACKFLOW" | "BACKFLOW" => match word.as_str() {
                "YES" => backflow = true,
                "NO" => backflow = false,
                _ => r.push(&whole, "emitter_backflow", row.0, &format!("is {word:?}"), "use YES or NO"),
            },
            "PATTERN" => default_pattern = value.unwrap_or(default_pattern),
            "VISCOSITY" => viscosity = r.number(&whole, "viscosity", &row, last, None),
            "SPECIFIC GRAVITY" => gravity = r.number(&whole, "specific_gravity", &row, last, None),
            "DEMAND MULTIPLIER" => multiplier = r.number(&whole, "demand_multiplier", &row, last, None),
            _ => continue,
        }
        r.must(viscosity > 0.0 && gravity > 0.0, &whole, "options", row.0, "must be a positive number");
        let exponents = [wagner.exponent, emitter_exponent];
        let fine = exponents.iter().all(|e| (0.05..=5.0).contains(e));
        r.must(fine, &whole, "options", row.0, "must be an exponent from 0.05 to 5");
    }
    // A viscosity above 1e-3 is relative to water at 20 °C, a smaller one a value in the file's units.
    let viscosity = if viscosity > 1e-3 {
        viscosity * VISCOSITY
    } else if feet {
        viscosity * FOOT * FOOT
    } else {
        viscosity
    };
    let length = if feet { FOOT } else { 1.0 };
    let bore = if feet { FOOT / 12.0 } else { 1e-3 };
    let weight = RHO * gravity * G;
    // Metres of water per unit of pressure in controls.
    let psi = 6_894.757_293_168 / weight;
    let one = if feet { psi } else { 1.0 / gravity };
    let head_of = match pressure {
        None => one,
        Some((line, unit)) => match unit.as_str() {
            "PSI" => psi,
            "KPA" => 1e3 / weight,
            "BAR" => 1e5 / weight,
            "METERS" => 1.0 / gravity,
            "FEET" => FOOT / gravity,
            _ => {
                r.push(
                    &whole,
                    "pressure",
                    line,
                    &format!("is {unit:?}"),
                    "use PSI, KPA, BAR, METERS or FEET",
                );
                1.0
            }
        },
    };

    let units = Units { flow, length, head: head_of };
    wagner.min *= head_of;
    wagner.required *= head_of;
    if driven && wagner.required <= wagner.min {
        let line = inp.rows("OPTIONS").map(|(line, _)| line).last().unwrap_or(0);
        r.push(&whole, "required_pressure", line, "is not above the minimum pressure", "raise it");
    }

    // Patterns and curves.
    let mut patterns: Vec<Vec<f64>> = Vec::new();
    for row in inp.rows("PATTERNS") {
        let Some(id) = row.1.first() else { continue };
        let k = *r.patterns.entry(id).or_insert_with(|| {
            patterns.push(Vec::new());
            patterns.len() - 1
        });
        for i in 1..row.1.len() {
            let v = r.number(&whole, "patterns", &row, i, None);
            if let Some(p) = patterns.get_mut(k) {
                p.push(v);
            }
        }
        r.must(row.1.len() > 1, &whole, "patterns", row.0, "has no multiplier");
    }
    for row in inp.rows("CURVES") {
        let Some(id) = row.1.first() else { continue };
        r.must(row.1.len() % 2 == 1 && row.1.len() > 1, &whole, "curves", row.0, "needs pairs of x and y");
        for i in (1..row.1.len()).step_by(2) {
            let (x, y) =
                (r.number(&whole, "curves", &row, i, None), r.number(&whole, "curves", &row, i + 1, None));
            r.curves.entry(id).or_default().push((x, y));
        }
    }

    // Nodes.
    let mut nodes: Vec<Node> = Vec::new();
    let usual = r.patterns.get(default_pattern).copied();
    for (kind, sections) in [
        (Kind::Junction, &["JUNCTIONS"][..]),
        (Kind::Reservoir, &["RESERVOIRS", "TANKS"]),
        (Kind::Tank, &["TANKS", "RESERVOIRS"]),
    ] {
        let rows = sections.iter().flat_map(|s| inp.rows(s).map(move |row| (*s, row)));
        let rows =
            rows.filter(|(s, row)| kind == Kind::Junction || is_tank(s, &row.1) == (kind == Kind::Tank));
        for (index, (_, row)) in rows.enumerate() {
            let id = row.1.first().copied().unwrap_or_default();
            let e = ElementRef::new(kind, index, Some(id));
            if r.nodes.insert(id, nodes.len()).is_some() {
                r.push(&e, "id", row.0, "is used by another node", "give every node its own id");
            }
            let field = if kind == Kind::Reservoir { "head" } else { "elevation" };
            let elevation =
                r.number(&e, field, &row, 1, if kind == Kind::Junction { Some(0.0) } else { None }) * length;
            let mut demands = Vec::new();
            let mut tank = None;
            match kind {
                Kind::Junction => {
                    let base = r.number(&e, "demand", &row, 2, Some(0.0)) * flow;
                    demands.push((base, r.pattern(&e, row.0, row.1.get(3)).or(usual)));
                }
                Kind::Reservoir => demands.push((elevation, r.pattern(&e, row.0, row.1.get(2)))),
                _ => {
                    let level = r.number(&e, "initial_level", &row, 2, None) * length;
                    let min = r.number(&e, "min_level", &row, 3, None) * length;
                    let max = r.number(&e, "max_level", &row, 4, None) * length;
                    let diameter = r.number(&e, "diameter", &row, 5, None) * length;
                    // The minimum volume matters for water quality only.
                    r.number(&e, "min_volume", &row, 6, Some(0.0));
                    let curve = row.1.get(7).filter(|c| **c != "*").map(|c| r.curve(&e, row.0, c));
                    let curve: Option<Vec<(f64, f64)>> = curve
                        .map(|c| c.iter().map(|(x, y)| (x * length, y * length * length * length)).collect());
                    let overflow = match row.1.get(8).map(|w| w.to_ascii_uppercase()).as_deref() {
                        None | Some("NO") => false,
                        Some("YES") => true,
                        Some(w) => {
                            r.push(&e, "overflow", row.0, &format!("is {w:?}"), "use YES or NO");
                            false
                        }
                    };
                    if let Some(c) = &curve {
                        let rises = c.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0 && a.1 < b.1));
                        let covers =
                            c.first().is_some_and(|p| p.0 <= min) && c.last().is_some_and(|p| p.0 >= max);
                        r.must(
                            c.len() >= 2 && rises,
                            &e,
                            "volume_curve",
                            row.0,
                            "must rise in depth and volume",
                        );
                        r.must(
                            covers,
                            &e,
                            "volume_curve",
                            row.0,
                            "does not cover the minimum to the maximum level",
                        );
                    } else {
                        r.must(diameter > 0.0, &e, "diameter", row.0, "must be a positive number");
                    }
                    r.must(min <= max, &e, "min_level", row.0, "is above the maximum level");
                    r.must(
                        min <= level && level <= max,
                        &e,
                        "initial_level",
                        row.0,
                        "is outside the minimum to the maximum level",
                    );
                    let area = core::f64::consts::PI * diameter * diameter / 4.0;
                    tank = Some(Tank { level, min, max, area, curve, overflow });
                }
            }
            nodes.push(Node { id: id.into(), kind, index, elevation, demands, tank });
        }
    }
    // Demands by category replace the junction's own.
    let mut replaced = vec![false; nodes.len()];
    for row in inp.rows("DEMANDS") {
        let Some(id) = row.1.first() else { continue };
        let j = r.known(Which::Node, &whole, "demands", row.0, id);
        let base = r.number(&whole, "demands", &row, 1, None) * flow;
        let pattern = r.pattern(&whole, row.0, row.1.get(2)).or(usual);
        if let (Some(node), Some(seen)) =
            (nodes.get_mut(j).filter(|n| n.kind == Kind::Junction), replaced.get_mut(j))
        {
            if !core::mem::replace(seen, true) {
                node.demands.clear();
            }
            node.demands.push((base, pattern));
        }
    }

    // Links.
    let mut links: Vec<Link> = Vec::new();
    for (section, kind) in [("PIPES", Kind::Pipe), ("PUMPS", Kind::Pump), ("VALVES", Kind::Valve)] {
        for (index, row) in inp.rows(section).enumerate() {
            let (line, words) = (row.0, &row.1);
            let id = words.first().copied().unwrap_or_default();
            let e = ElementRef::new(kind, index, Some(id));
            if r.links.insert(id, links.len()).is_some() {
                r.push(&e, "id", line, "is used by another link", "give every link its own id");
            }
            if words.len() < 3 {
                r.push(&e, "to", line, "is missing", "name the two nodes it connects");
                continue;
            }
            let from = r.known(Which::Node, &e, "from", line, words.get(1).unwrap_or(&""));
            let to = r.known(Which::Node, &e, "to", line, words.get(2).unwrap_or(&""));
            r.must(from != to, &e, "to", line, "is the node it starts from");
            let (mut open, mut setting) = (true, None);
            let device = match kind {
                Kind::Pipe => {
                    let l = r.number(&e, "length", &row, 3, None) * length;
                    let diameter = r.number(&e, "diameter", &row, 4, None) * bore;
                    let rough = r.number(&e, "roughness", &row, 5, None);
                    // Darcy–Weisbach roughness is in thousandths of a foot or in mm.
                    let roughness =
                        if headloss == Headloss::DarcyWeisbach { rough * length * 1e-3 } else { rough };
                    r.must(l > 0.0, &e, "length", line, "must be a positive number");
                    r.must(diameter > 0.0, &e, "diameter", line, "must be a positive number");
                    let smooth = headloss == Headloss::DarcyWeisbach && roughness == 0.0;
                    r.must(roughness > 0.0 || smooth, &e, "roughness", line, "must be a positive number");
                    // A status may stand in the place of the loss coefficient.
                    let status = words.last().filter(|_| words.len() > 6).map(|w| w.to_ascii_uppercase());
                    let check = status.as_deref() == Some("CV");
                    let named = check || status.as_deref().is_some_and(|w| is_open(w).is_some());
                    open = status.as_deref().and_then(is_open).unwrap_or(true);
                    let minor = if named && words.len() == 7 {
                        0.0
                    } else {
                        r.number(&e, "minor_loss", &row, 6, Some(0.0))
                    };
                    if words.len() > 7 && !named {
                        r.push(
                            &e,
                            "status",
                            line,
                            &format!("is {:?}", status.unwrap_or_default()),
                            "use OPEN, CLOSED or CV",
                        );
                    }
                    r.must(minor >= 0.0, &e, "minor_loss", line, "must not be negative");
                    Device::Pipe { length: l, diameter, roughness, minor, check }
                }
                Kind::Pump => {
                    let (mut curve, mut pattern) = (None, None);
                    setting = Some(1.0);
                    for i in (3..words.len()).step_by(2) {
                        let value = words.get(i + 1).copied().unwrap_or_default();
                        match words.get(i).map(|w| w.to_ascii_uppercase()).as_deref() {
                            Some("HEAD") => {
                                let points: Vec<(f64, f64)> = r
                                    .curve(&e, line, value)
                                    .iter()
                                    .map(|p| (p.0 * flow, p.1 * length))
                                    .collect();
                                curve = pump_curve(&points);
                                r.must(
                                    curve.is_some() || points.is_empty(),
                                    &e,
                                    "head",
                                    line,
                                    "names a curve that is not falling everywhere",
                                );
                                curve = curve.or(Some(Curve::Constant(1.0)));
                            }
                            Some("POWER") => {
                                // Horsepower (550 ft·lbf/s) or kW.
                                let unit = if feet { 745.699_871_582_270_2 } else { 1e3 };
                                let watts = r.number(&e, "power", &row, i + 1, None) * unit;
                                r.must(watts > 0.0, &e, "power", line, "must be a positive number");
                                curve = Some(Curve::Constant(watts));
                            }
                            Some("SPEED") => setting = Some(r.number(&e, "speed", &row, i + 1, None)),
                            Some("PATTERN") => pattern = r.pattern(&e, line, words.get(i + 1)),
                            other => {
                                let rule = format!("has the keyword {:?}", other.unwrap_or_default());
                                r.push(
                                    &e,
                                    "parameters",
                                    line,
                                    &rule,
                                    "use HEAD, POWER, SPEED or PATTERN with a value",
                                );
                            }
                        }
                    }
                    let curve = curve.unwrap_or_else(|| {
                        r.push(&e, "head", line, "is missing", "give a HEAD curve or its POWER");
                        Curve::Constant(1.0)
                    });
                    Device::Pump { curve, pattern }
                }
                _ => {
                    let diameter = r.number(&e, "diameter", &row, 3, None) * bore;
                    r.must(diameter > 0.0, &e, "diameter", line, "must be a positive number");
                    let minor = r.number(&e, "minor_loss", &row, 6, Some(0.0));
                    r.must(minor >= 0.0, &e, "minor_loss", line, "must not be negative");
                    let name = words.get(4).map(|k| k.to_ascii_uppercase()).unwrap_or_default();
                    let kind = match name.as_str() {
                        "TCV" => Valve::Throttle,
                        "PRV" => Valve::Reducing,
                        "PSV" => Valve::Sustaining,
                        "PBV" => Valve::Breaker,
                        "FCV" => Valve::Flow,
                        "GPV" => {
                            let points = r.curve(&e, line, words.get(5).unwrap_or(&""));
                            let points: Vec<(f64, f64)> =
                                points.iter().map(|p| (p.0 * flow, p.1 * length)).collect();
                            let rises =
                                points.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0 && a.1 <= b.1));
                            let whole = points.first().is_none_or(|p| p.0 >= 0.0 && p.1 >= 0.0);
                            let rule = "names a curve that does not rise in flow and loss from zero on";
                            r.must(
                                (rises && whole && points.len() >= 2) || points.is_empty(),
                                &e,
                                "setting",
                                line,
                                rule,
                            );
                            Valve::Curve(points)
                        }
                        "PCV" => {
                            let points = words.get(7).map(|c| r.curve(&e, line, c)).unwrap_or_default();
                            let rises =
                                points.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0 && a.1 <= b.1));
                            let within =
                                points.iter().all(|p| [p.0, p.1].iter().all(|v| (0.0..=100.0).contains(v)));
                            r.must(
                                rises && within,
                                &e,
                                "curve",
                                line,
                                "names a curve that does not rise within 0 to 100 percent",
                            );
                            Valve::Position(points)
                        }
                        _ => {
                            let fix = "use PRV, PSV, PBV, FCV, TCV, GPV or PCV";
                            r.push(&e, "type", line, &format!("is {name:?}"), fix);
                            Valve::Throttle
                        }
                    };
                    let link = Link {
                        id: id.into(),
                        kind: Kind::Valve,
                        index,
                        from,
                        to,
                        device: Device::Valve { diameter, minor, kind },
                        open,
                        setting,
                    };
                    if !matches!(link.device, Device::Valve { kind: Valve::Curve(_), .. }) {
                        let v = r.number(&e, "setting", &row, 5, None) * link.unit(&units);
                        r.setting(&link, Action::Set(v), &e, "setting", line);
                        setting = Some(v);
                    }
                    links.push(Link { setting, ..link });
                    continue;
                }
            };
            links.push(Link { id: id.into(), kind, index, from, to, device, open, setting });
        }
    }
    let is_check = |l: &Link| matches!(l.device, Device::Pipe { check: true, .. });
    for (line, row) in inp.rows("STATUS") {
        let (Some(id), Some(word)) = (row.first(), row.get(1)) else { continue };
        let i = r.known(Which::Link, &whole, "status", line, id);
        let value = word.parse::<f64>().ok();
        let Some(link) = links.get_mut(i) else { continue };
        let e = ElementRef::new(link.kind, link.index, Some(&link.id));
        match (is_open(word), value) {
            (Some(open), _) => link.act(if open { Action::Open } else { Action::Close }),
            (None, Some(v)) => {
                r.setting(link, Action::Set(v * link.unit(&units)), &e, "status", line);
                link.act(Action::Set(v * link.unit(&units)));
            }
            _ => r.push(&e, "status", line, &format!("is {word:?}"), "use OPEN, CLOSED or a number"),
        }
        let check = is_check(link);
        r.must(!check, &e, "status", line, "is given for a pipe with a check valve");
    }

    // Controls.
    let mut controls = Vec::new();
    for (line, row) in inp.rows("CONTROLS") {
        if row.last().is_some_and(|w| w.eq_ignore_ascii_case("DISABLED")) {
            continue;
        }
        let words: Vec<String> = row.iter().map(|w| w.to_ascii_uppercase()).collect();
        let word = |i: usize| words.get(i).map_or("", String::as_str);
        let i = r.known(Which::Link, &whole, "controls", line, row.get(1).unwrap_or(&""));
        let Some(link) = links.get(i) else { continue };
        let action = match is_open(word(2)) {
            Some(true) => Some(Action::Open),
            Some(false) => Some(Action::Close),
            None => {
                let value = word(2).parse().ok().filter(|v: &f64| v.is_finite());
                value.map(|v| Action::Set(v * link.unit(&units)))
            }
        };
        let time = seconds(row.get(5..).unwrap_or_default());
        let when = match (word(3), word(4)) {
            ("AT", "TIME") => time.map(When::Time),
            ("AT", "CLOCKTIME") => time.map(|t| When::Clock(t % DAY)),
            ("IF", "NODE") => {
                let j = r.known(Which::Node, &whole, "controls", line, row.get(5).unwrap_or(&""));
                let value = word(7).parse::<f64>().ok().filter(|v| v.is_finite());
                nodes.get(j).zip(value).and_then(|(node, v)| {
                    let above = if node.kind == Kind::Junction { v * head_of } else { v * length };
                    let head = node.elevation + above;
                    match word(6) {
                        "ABOVE" => Some(When::Above(j, head)),
                        "BELOW" => Some(When::Below(j, head)),
                        _ => None,
                    }
                })
            }
            _ => None,
        };
        r.controls(link, action.unwrap_or(Action::Open), "controls", line);
        match (word(0), action, when) {
            ("LINK", Some(action), Some(when)) => controls.push(Control { link: i, action, when }),
            _ => r.push(
                &whole,
                "controls",
                line,
                "is not a control",
                "write LINK id OPEN IF NODE id BELOW value",
            ),
        }
    }

    let rules = rules::read(&mut r, &nodes, &links, &units);
    let mut emitters = Vec::new();
    for row in inp.rows("EMITTERS") {
        let Some(id) = row.1.first() else { continue };
        let node = r.known(Which::Node, &whole, "emitters", row.0, id);
        let c = r.number(&whole, "emitters", &row, 1, None);
        r.must(c >= 0.0, &whole, "emitters", row.0, "must not be negative");
        let junction = nodes.get(node).is_none_or(|n| n.kind == Kind::Junction);
        r.must(junction, &whole, "emitters", row.0, "names a tank or reservoir");
        if c > 0.0 {
            // The last line of a junction counts.
            emitters.retain(|e: &Emitter| e.node != node);
            // The flow at 1 psi or 1 m, whatever the unit of pressures.
            emitters.push(Emitter { node, c: c * flow / pow(one, emitter_exponent) });
        }
    }

    let leaks = leaks(&mut r, &nodes, &links, length);
    let (drives, demand_charge) = drives(&mut r, &links, flow);

    let sets = |i: usize| {
        let set = |(link, action): (usize, Action)| link == i && matches!(action, Action::Set(_));
        controls.iter().any(|c: &Control| set((c.link, c.action)))
            || rules.iter().flat_map(Rule::actions).any(set)
    };
    holding_valves(&mut r, &nodes, &links, sets);
    let times = times(&mut r);
    if nodes.is_empty() {
        r.push(&whole, "junctions", 1, "are missing", "add nodes");
    }
    if !r.problems.is_empty() {
        return Err(Error::Invalid(r.problems));
    }
    Ok(Model {
        nodes,
        links,
        patterns,
        controls,
        rules,
        pressure_driven: driven.then_some(wagner),
        emitters,
        emitter_exponent,
        backflow,
        leaks,
        drives,
        demand_charge,
        times,
        headloss,
        viscosity,
        weight,
        multiplier,
    })
}

/// Leaks of pipes as fixed and variable areas (FAVAD; van Zyl, J.E., Lambert, A.O. & Collins, R.
/// (2017), Realistic modeling of leakage and intrusion flows through leak openings in pipes,
/// J. Hydraul. Eng. 143(9), doi:10.1061/(ASCE)HY.1943-7900.0001346): an area that grows
/// with the head, `A + m·h`, lets out `q = C·√(2g)·(A·√h + m·h^1.5)`. The format has `C = 0.6`, `A` in
/// mm² per 100 ft or m of pipe and `m` in mm² more per ft or m of head.
fn leaks(r: &mut Reader, nodes: &[Node], links: &[Link], length: f64) -> Vec<Leak> {
    const DISCHARGE: f64 = 0.6;
    let whole = ElementRef::network();
    let mut leaks: BTreeMap<usize, Leak> = BTreeMap::new();
    // The last line of a pipe counts.
    for row in r.inp.rows("LEAKAGE") {
        let Some(id) = row.1.first() else { continue };
        let i = r.known(Which::Link, &whole, "leakage", row.0, id);
        let (area, expansion) =
            (r.number(&whole, "leakage", &row, 1, None), r.number(&whole, "leakage", &row, 2, None));
        r.must(area >= 0.0 && expansion >= 0.0, &whole, "leakage", row.0, "must not be negative");
        let Some(link) = links.get(i) else { continue };
        let Device::Pipe { length: l, .. } = link.device else {
            r.push(&whole, "leakage", row.0, &format!("names {id:?}, which is no pipe"), "name a pipe");
            continue;
        };
        let c = DISCHARGE * (2.0 * G).sqrt() * 1e-6 * l / length / 100.0;
        let junction = |j: &usize| nodes.get(*j).is_some_and(|n| n.kind == Kind::Junction);
        let leak = Leak {
            link: i,
            nodes: [link.from, link.to].into_iter().filter(junction).collect(),
            fixed: c * area,
            expanding: c * expansion / length,
        };
        leaks.insert(i, leak);
    }
    leaks.into_values().collect()
}

/// Efficiency, price and price pattern of every pump and the charge for the highest power (EPANET
/// manual, Appendix C, `[ENERGY]`). What a pump does not say, or says as 0, the global values do.
fn drives<'a>(r: &mut Reader<'a>, links: &[Link], flow: f64) -> (Vec<Drive>, f64) {
    let whole = ElementRef::network();
    let pumps = links.iter().enumerate().filter(|(_, l)| l.kind == Kind::Pump);
    let mut drives: Vec<Drive> =
        pumps.map(|(link, _)| Drive { link, efficiency: Vec::new(), price: 0.0, pattern: None }).collect();
    let mut global = Drive { link: 0, efficiency: vec![(0.0, 75.0)], price: 0.0, pattern: None };
    let mut charge = 0.0;
    for row in r.inp.rows("ENERGY") {
        let line = row.0;
        let start = |i: usize| {
            row.1.get(i).map_or(String::new(), |w| w.chars().take(4).collect::<String>().to_ascii_uppercase())
        };
        let (pump, at) = match start(0).as_str() {
            "GLOB" => (None, 1),
            "PUMP" => {
                let i = r.known(Which::Link, &whole, "energy", line, row.1.get(1).unwrap_or(&""));
                let pump = drives.iter().position(|d| d.link == i);
                r.must(pump.is_some(), &whole, "energy", line, "names a link that is no pump");
                (Some(pump.unwrap_or(0)), 2)
            }
            "DEMA" => {
                charge = r.number(&whole, "energy", &row, 2, None);
                r.must(charge >= 0.0, &whole, "energy", line, "must not be negative");
                continue;
            }
            _ => (None, usize::MAX - 1),
        };
        let word = start(at);
        // Read the value first: what it is given to borrows the pumps.
        let number = |r: &mut Reader<'a>| r.number(&whole, "energy", &row, at + 1, None);
        let value = row.1.get(at + 1).copied().unwrap_or_default();
        match (word.as_str(), pump) {
            ("PRIC", _) => {
                let price = number(r);
                r.must(price >= 0.0, &whole, "energy", line, "must not be negative");
                if let Some(d) = pump.map_or(Some(&mut global), |k| drives.get_mut(k)) {
                    d.price = price;
                }
            }
            ("PATT", _) => {
                let pattern = r.pattern(&whole, line, Some(&value));
                if let Some(d) = pump.map_or(Some(&mut global), |k| drives.get_mut(k)) {
                    d.pattern = pattern;
                }
            }
            ("EFFI", None) => {
                let percent = number(r);
                r.must(percent > 0.0, &whole, "energy", line, "must be a positive number");
                global.efficiency = vec![(0.0, percent)];
            }
            ("EFFI", Some(k)) => {
                let points: Vec<(f64, f64)> =
                    r.curve(&whole, line, value).iter().map(|p| (p.0 * flow, p.1)).collect();
                let rises = points.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0));
                r.must(rises, &whole, "energy", line, "names a curve whose flow does not rise");
                if let Some(d) = drives.get_mut(k) {
                    d.efficiency = points;
                }
            }
            _ => {
                let fix = "write GLOBAL or PUMP id, then PRICE, PATTERN or EFFICIENCY, or DEMAND CHARGE";
                r.push(&whole, "energy", line, &format!("is {:?}", row.1.join(" ")), fix);
            }
        }
    }
    for d in &mut drives {
        if d.efficiency.is_empty() {
            d.efficiency.clone_from(&global.efficiency);
        }
        d.price = if d.price == 0.0 { global.price } else { d.price };
        d.pattern = d.pattern.or(global.pattern);
    }
    (drives, charge)
}

/// A valve that holds a pressure needs a node of its own to hold it at, as in EPANET (manual, §3.1,
/// Valves): no tank or reservoir at either end, and no second valve that holds the same node or
/// lies behind it without a pipe.
fn holding_valves(r: &mut Reader, nodes: &[Node], links: &[Link], sets: impl Fn(usize) -> bool) {
    let of = |kind: Valve| -> Vec<&Link> {
        let works = |i: usize, l: &Link| l.is(&kind) && ((l.open && l.setting.is_some()) || sets(i));
        links.iter().enumerate().filter(|(i, l)| works(*i, l)).map(|(_, l)| l).collect()
    };
    let (reducing, sustaining) = (of(Valve::Reducing), of(Valve::Sustaining));
    let (mut outlets, mut inlets) = (HashMap::new(), HashMap::new());
    for v in &reducing {
        outlets.entry(v.to).or_insert(v.index);
    }
    for v in &sustaining {
        inlets.entry(v.from).or_insert(v.index);
    }
    let lines: Vec<usize> = r.inp.rows("VALVES").map(|(line, _)| line).collect();
    for v in reducing.iter().chain(&sustaining) {
        let e = ElementRef::new(v.kind, v.index, Some(&v.id));
        let line = lines.get(v.index).copied().unwrap_or(0);
        for (field, j) in [("from", v.from), ("to", v.to)] {
            if nodes.get(j).is_some_and(|n| n.kind != Kind::Junction) {
                r.push(&e, field, line, "is a tank or reservoir", "put a pipe between it and the valve");
            }
        }
        let fix = "put a pipe between the valves";
        let taken = |by: &HashMap<usize, usize>, j: usize| by.get(&j).is_some_and(|first| *first != v.index);
        if v.is(&Valve::Reducing) && taken(&outlets, v.to) {
            r.push(&e, "to", line, "is the outlet of another PRV", fix);
        }
        if outlets.contains_key(&v.from) {
            r.push(&e, "from", line, "is the outlet of another PRV", fix);
        }
        if v.is(&Valve::Sustaining) {
            for (field, j) in [("from", v.from), ("to", v.to)] {
                if taken(&inlets, j) {
                    r.push(&e, field, line, "is the inlet of another PSV", fix);
                }
            }
        }
    }
}

impl Link {
    /// Whether it is a valve of this kind.
    pub fn is(&self, what: &Valve) -> bool {
        matches!(&self.device, Device::Valve { kind, .. } if kind == what)
    }

    /// What a setting in the file is multiplied by.
    pub fn unit(&self, units: &Units) -> f64 {
        match &self.device {
            Device::Valve { kind: Valve::Reducing | Valve::Sustaining | Valve::Breaker, .. } => units.head,
            Device::Valve { kind: Valve::Flow, .. } => units.flow,
            _ => 1.0,
        }
    }

    /// Whether it is open and its setting once `action` is done.
    pub fn after(&self, action: Action) -> (bool, Option<f64>) {
        let pump = matches!(self.device, Device::Pump { .. });
        match (action, &self.device) {
            // A pump runs at full speed, a valve stands fully open.
            (Action::Open, _) => (true, pump.then_some(1.0)),
            (Action::Close, _) => (false, self.setting),
            // A setting has no meaning for a pipe beyond closing it.
            (Action::Set(v), Device::Pipe { .. }) => (v != 0.0, None),
            (Action::Set(v), Device::Pump { .. }) => (v > 0.0, Some(v)),
            (Action::Set(v), Device::Valve { .. }) => (true, Some(v)),
        }
    }

    pub fn act(&mut self, action: Action) {
        (self.open, self.setting) = self.after(action);
    }

    /// Whether `action` would change anything.
    pub fn changes(&self, action: Action) -> bool {
        self.after(action) != (self.open, self.setting)
    }

    /// Open, and for a pump also turning.
    pub fn runs(&self) -> bool {
        self.open && !(matches!(self.device, Device::Pump { .. }) && self.setting.is_some_and(|s| s <= 0.0))
    }
}

fn times(r: &mut Reader) -> Times {
    let whole = ElementRef::network();
    let mut t = Times {
        duration: 0,
        hydraulic: 3600,
        pattern: 3600,
        pattern_start: 0,
        report: 3600,
        report_start: 0,
        clock: 0,
        rule: 0,
    };
    for (line, row) in r.inp.rows("TIMES") {
        let words: Vec<String> = row.iter().map(|w| w.to_ascii_uppercase()).collect();
        let first = words.first().map_or("", String::as_str);
        if first == "STATISTIC" {
            continue;
        }
        let second = words.get(1).map_or("", String::as_str);
        let skip = 1 + usize::from(second.starts_with(|c: char| c.is_ascii_alphabetic()));
        let Some(value) = seconds(row.get(skip..).unwrap_or_default()) else {
            r.push(
                &whole,
                "times",
                line,
                &format!("holds no time: {}", row.join(" ")),
                "write hours or H:MM",
            );
            continue;
        };
        let start = second.starts_with("START");
        let step = match (first, start) {
            ("DURATION", _) => {
                t.duration = value;
                continue;
            }
            ("START", _) => {
                t.clock = value % DAY;
                continue;
            }
            ("PATTERN", true) => {
                t.pattern_start = value;
                continue;
            }
            ("REPORT", true) => {
                t.report_start = value;
                continue;
            }
            ("HYDRAULIC", _) => &mut t.hydraulic,
            ("PATTERN", _) => &mut t.pattern,
            ("REPORT", _) => &mut t.report,
            ("RULE", _) => &mut t.rule,
            ("QUALITY", _) => continue,
            _ => {
                r.push(
                    &whole,
                    "times",
                    line,
                    &format!("is unknown: {}", row.join(" ")),
                    "correct the keyword",
                );
                continue;
            }
        };
        *step = value;
    }
    // What EPANET takes for a step of 0.
    for step in [&mut t.hydraulic, &mut t.pattern] {
        if *step == 0 {
            *step = 3600;
        }
    }
    if t.report == 0 {
        t.report = t.pattern;
    }
    let longest = t.hydraulic.min(t.pattern).min(t.report);
    if t.rule == 0 {
        t.rule = (longest / 10).max(1);
    }
    t.rule = t.rule.min(longest).max(1);
    t
}
