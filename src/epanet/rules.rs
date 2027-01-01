//! Rule-based controls (EPANET manual, §3.2 and Appendix C, `[RULES]`).

use super::model::{Action, DAY, Link, Node, Reader, Units, Which, is_open, seconds};
use crate::error::{ElementRef, Kind};

/// A quantity a premise asks for, by the index of its node or link.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Quantity {
    /// Water drawn at a node, or in all, kg/s.
    Demand(Option<usize>),
    /// Head in m.
    Head(usize),
    /// Head above the node, or the level of a tank, m.
    Pressure(usize),
    /// Hours until a tank is full or empty at its present flow.
    FillTime(usize),
    DrainTime(usize),
    /// kg/s, without its direction.
    Flow(usize),
    /// [`CLOSED`], [`OPEN`] or [`ACTIVE`].
    Status(usize),
    Setting(usize),
    /// Seconds from the start and after midnight.
    Time,
    Clock,
}

pub(super) const CLOSED: f64 = 0.0;
pub(super) const OPEN: f64 = 1.0;
/// A valve that throttles to its setting.
pub(super) const ACTIVE: f64 = 2.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Relation {
    Is,
    Not,
    Below,
    Above,
    AtMost,
    AtLeast,
}

#[derive(Debug)]
struct Premise {
    /// Joined to the one before by OR, else by AND.
    or: bool,
    quantity: Quantity,
    relation: Relation,
    value: f64,
    /// Values closer than this are equal.
    slack: f64,
}

#[derive(Debug)]
pub(super) struct Rule {
    premises: Vec<Premise>,
    then: Vec<(usize, Action)>,
    otherwise: Vec<(usize, Action)>,
    priority: f64,
}

impl Rule {
    /// Everything it may do.
    pub fn actions(&self) -> impl Iterator<Item = (usize, Action)> {
        self.then.iter().chain(&self.otherwise).copied()
    }
}

/// EPANET takes values as equal that differ by less than this in the file's units, and lets `<` and
/// `>` hold within it (observed, 2.3.5): a pump then starts at the same rule step.
const SLACK: f64 = 1e-3;

impl Premise {
    /// Whether it holds at the second `to`, the rules having been asked last at `from`. A time that
    /// is to be equal need only lie between the two.
    fn holds(&self, now: f64, from: u32, to: u32) -> bool {
        let gap = self.value - now;
        let same = match self.quantity {
            Quantity::Time => gap <= 0.0 && -gap < f64::from(to - from),
            Quantity::Clock => (-gap).rem_euclid(f64::from(DAY)) < f64::from(to - from),
            _ => gap.abs() < self.slack,
        };
        match self.relation {
            Relation::Is => same,
            Relation::Not => !now.is_nan() && !same,
            Relation::Below => now < self.value + self.slack,
            Relation::Above => now > self.value - self.slack,
            Relation::AtMost => now <= self.value,
            Relation::AtLeast => now >= self.value,
        }
    }
}

/// What the rules want of the links at the second `to`: per link the action of the rule with the
/// highest priority, among equals of the first one.
pub(super) fn decide(
    rules: &[Rule],
    (from, to): (u32, u32),
    now: impl Fn(Quantity) -> f64,
) -> Vec<(usize, Action)> {
    let mut wanted: std::collections::BTreeMap<usize, (f64, Action)> = std::collections::BTreeMap::new();
    for rule in rules {
        // OR binds more tightly: `A or B and C` is `(A or B) and C`.
        let mut holds = true;
        let mut group = false;
        for (i, p) in rule.premises.iter().enumerate() {
            if !p.or && i > 0 {
                holds &= group;
                group = false;
            }
            group |= p.holds(now(p.quantity), from, to);
        }
        for &(link, action) in if holds && group { &rule.then } else { &rule.otherwise } {
            let slot = wanted.entry(link).or_insert((rule.priority, action));
            if rule.priority > slot.0 {
                *slot = (rule.priority, action);
            }
        }
    }
    wanted.into_iter().map(|(link, (_, action))| (link, action)).collect()
}

/// The part of a rule a line belongs to.
#[derive(Clone, Copy, PartialEq)]
enum Part {
    If,
    Then,
    Else,
}

pub(super) fn read(r: &mut Reader, nodes: &[Node], links: &[Link], units: &Units) -> Vec<Rule> {
    let whole = ElementRef::network();
    let mut rules: Vec<Rule> = Vec::new();
    let mut part = None;
    for (line, row) in r.inp.rows("RULES") {
        // Some programs write the rest of a line as `";"`.
        let row: Vec<&str> = row.into_iter().filter(|w| *w != ";").collect();
        let Some((first, rest)) = row.split_first() else { continue };
        let first = first.to_ascii_uppercase();
        if first == "RULE" {
            rules.push(Rule {
                premises: Vec::new(),
                then: Vec::new(),
                otherwise: Vec::new(),
                priority: f64::NEG_INFINITY,
            });
            part = None;
            continue;
        }
        let Some(rule) = rules.last_mut() else {
            r.push(&whole, "rules", line, "stands before the first RULE", "start with RULE and an id");
            continue;
        };
        let known = match (first.as_str(), part) {
            ("IF", None) => {
                part = Some(Part::If);
                premise(r, line, rest, false, nodes, links, units).map(|p| rule.premises.push(p))
            }
            ("AND" | "OR", Some(Part::If)) => {
                premise(r, line, rest, first == "OR", nodes, links, units).map(|p| rule.premises.push(p))
            }
            ("THEN", Some(Part::If)) => {
                part = Some(Part::Then);
                action(r, line, rest, links, units).map(|a| rule.then.push(a))
            }
            ("AND", Some(Part::Then)) => action(r, line, rest, links, units).map(|a| rule.then.push(a)),
            ("ELSE", Some(Part::Then)) => {
                part = Some(Part::Else);
                action(r, line, rest, links, units).map(|a| rule.otherwise.push(a))
            }
            ("AND", Some(Part::Else)) => action(r, line, rest, links, units).map(|a| rule.otherwise.push(a)),
            ("PRIORITY", Some(Part::Then | Part::Else)) => {
                let value = rest.first().and_then(|v| v.parse::<f64>().ok()).filter(|v| v.is_finite());
                value.map(|v| rule.priority = v)
            }
            _ => None,
        };
        if known.is_none() {
            let rule = format!("is not a part of a rule here: {}", row.join(" "));
            r.push(&whole, "rules", line, &rule, "write IF premises, THEN actions, ELSE actions, PRIORITY");
        }
    }
    rules
}

/// `object id attribute relation value`, or without an id for SYSTEM.
fn premise(
    r: &mut Reader,
    line: usize,
    words: &[&str],
    or: bool,
    nodes: &[Node],
    links: &[Link],
    units: &Units,
) -> Option<Premise> {
    let whole = ElementRef::network();
    let upper: Vec<String> = words.iter().map(|w| w.to_ascii_uppercase()).collect();
    let word = |i: usize| upper.get(i).map_or("", String::as_str);
    let at = usize::from(word(0) != "SYSTEM");
    let (attribute, value) = (word(1 + at), words.get(3 + at..)?);
    let relation = match word(2 + at) {
        "=" | "IS" => Relation::Is,
        "<>" | "NOT" => Relation::Not,
        "<" | "BELOW" => Relation::Below,
        ">" | "ABOVE" => Relation::Above,
        "<=" => Relation::AtMost,
        ">=" => Relation::AtLeast,
        _ => return None,
    };
    let id = words.get(1).unwrap_or(&"");
    let number = value.first().and_then(|v| v.parse::<f64>().ok()).filter(|v| v.is_finite());
    // SI units per unit of the file; times and states are exact.
    let mut unit = 0.0;
    let mut scaled = |u: f64| {
        unit = u;
        Some(number? * u)
    };
    let (quantity, value) = match word(0) {
        "SYSTEM" => match attribute {
            "DEMAND" => (Quantity::Demand(None), scaled(units.flow)?),
            "TIME" => (Quantity::Time, f64::from(seconds(value)?)),
            "CLOCKTIME" => (Quantity::Clock, f64::from(seconds(value)?)),
            _ => return None,
        },
        "NODE" | "JUNCTION" | "JUNC" | "RESERVOIR" | "RESERV" | "TANK" => {
            let j = r.known(Which::Node, &whole, "rules", line, id);
            let node = nodes.get(j)?;
            let above = if node.kind == Kind::Junction { units.head } else { units.length };
            match attribute {
                "DEMAND" => (Quantity::Demand(Some(j)), scaled(units.flow)?),
                "HEAD" => (Quantity::Head(j), scaled(units.length)?),
                "PRESSURE" => (Quantity::Pressure(j), scaled(above)?),
                "LEVEL" if node.tank.is_some() => (Quantity::Pressure(j), scaled(units.length)?),
                "FILLTIME" if node.tank.is_some() => (Quantity::FillTime(j), scaled(1.0)?),
                "DRAINTIME" if node.tank.is_some() => (Quantity::DrainTime(j), scaled(1.0)?),
                _ => return None,
            }
        }
        "LINK" | "PIPE" | "PUMP" | "VALVE" => {
            let i = r.known(Which::Link, &whole, "rules", line, id);
            match attribute {
                "FLOW" => (Quantity::Flow(i), scaled(units.flow)?),
                "SETTING" => (Quantity::Setting(i), scaled(links.get(i)?.unit(units))?),
                "STATUS" => {
                    let state = match word(3 + at) {
                        "ACTIVE" => ACTIVE,
                        w => {
                            if is_open(w)? {
                                OPEN
                            } else {
                                CLOSED
                            }
                        }
                    };
                    (Quantity::Status(i), state)
                }
                _ => return None,
            }
        }
        _ => return None,
    };
    Some(Premise { or, quantity, relation, value, slack: SLACK * unit })
}

/// `object id STATUS IS OPEN` or `object id SETTING IS value`.
fn action(
    r: &mut Reader,
    line: usize,
    words: &[&str],
    links: &[Link],
    units: &Units,
) -> Option<(usize, Action)> {
    let whole = ElementRef::network();
    let upper: Vec<String> = words.iter().map(|w| w.to_ascii_uppercase()).collect();
    let word = |i: usize| upper.get(i).map_or("", String::as_str);
    if !matches!(word(0), "LINK" | "PIPE" | "PUMP" | "VALVE") || !matches!(word(3), "IS" | "=") {
        return None;
    }
    let i = r.known(Which::Link, &whole, "rules", line, words.get(1).unwrap_or(&""));
    let link = links.get(i)?;
    let action = match word(2) {
        "STATUS" => {
            if is_open(word(4))? {
                Action::Open
            } else {
                Action::Close
            }
        }
        "SETTING" => Action::Set(word(4).parse::<f64>().ok().filter(|v| v.is_finite())? * link.unit(units)),
        _ => return None,
    };
    r.controls(link, action, "rules", line);
    Some((i, action))
}
