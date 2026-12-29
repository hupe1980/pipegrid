//! Errors: what went wrong, where, and how to fix it.
//!
//! Loading and validating report every problem of a network at once ([`Error::Invalid`]); a
//! solve that cannot reach its tolerance says at which stage, iteration and element, and with
//! which residual ([`Error::NotConverged`]); a network that cannot physically work says why
//! ([`Error::Infeasible`], [`Error::Unsupplied`]). Text taken from the input is shown with
//! control characters escaped, so an error message cannot rewrite a terminal or a log.

use core::fmt;

/// The kind of an element of a network.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[non_exhaustive]
pub enum Kind {
    /// The network as a whole.
    Network,
    /// The fluid.
    Fluid,
    /// A junction.
    Junction,
    /// A pipe.
    Pipe,
    /// A valve.
    Valve,
    /// A pump.
    Pump,
    /// A plant.
    Plant,
    /// A feed (fixed pressure).
    Feed,
    /// A sink.
    Sink,
    /// A source.
    Source,
    /// A consumer.
    Consumer,
    /// A reservoir of a water network ([`crate::epanet`]).
    Reservoir,
    /// A tank of a water network ([`crate::epanet`]).
    Tank,
}

impl Kind {
    /// The kind's name in lower case, as used in tables and messages.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Kind::Network => "network",
            Kind::Fluid => "fluid",
            Kind::Junction => "junction",
            Kind::Pipe => "pipe",
            Kind::Valve => "valve",
            Kind::Pump => "pump",
            Kind::Plant => "plant",
            Kind::Feed => "feed",
            Kind::Sink => "sink",
            Kind::Source => "source",
            Kind::Consumer => "consumer",
            Kind::Reservoir => "reservoir",
            Kind::Tank => "tank",
        }
    }
}

/// One element of a network: its kind, its position in its list, and its name if it has one.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ElementRef {
    /// The element's kind.
    pub kind: Kind,
    /// The element's position in its list (its id).
    pub index: usize,
    /// The element's name, if it has one.
    pub name: Option<String>,
}

impl ElementRef {
    pub(crate) fn new(kind: Kind, index: usize, name: Option<&str>) -> ElementRef {
        ElementRef { kind, index, name: name.map(str::to_owned) }
    }

    pub(crate) fn network() -> ElementRef {
        ElementRef { kind: Kind::Network, index: 0, name: None }
    }
}

impl fmt::Display for ElementRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.kind {
            Kind::Network | Kind::Fluid => f.write_str(self.kind.as_str()),
            kind => {
                write!(f, "{} {}", kind.as_str(), self.index)?;
                match &self.name {
                    Some(name) => write!(f, " \"{}\"", escape(name)),
                    None => Ok(()),
                }
            }
        }
    }
}

/// One problem of a network: which element, which field, which rule it breaks and the fix.
#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    /// The element.
    pub element: ElementRef,
    /// The field, as named in pipegrid JSON (`inner_diameter_mm`, `from`, …).
    pub field: &'static str,
    /// The rule that is broken.
    pub rule: String,
    /// How to fix it.
    pub fix: String,
}

impl fmt::Display for Problem {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: `{}` {}; {}", self.element, self.field, self.rule, self.fix)
    }
}

/// The part of a solve that did not converge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Stage {
    /// Pressures and mass flows.
    Hydraulic,
    /// The alternation of hydraulics and temperatures.
    Coupling,
    /// The search of the lowest supply temperature ([`crate::SupplySearch`]).
    Search,
    /// The fit of [`Network::calibrate`](crate::Network::calibrate).
    Calibration,
}

impl Stage {
    /// The stage's name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Stage::Hydraulic => "hydraulic",
            Stage::Coupling => "coupling",
            Stage::Search => "search",
            Stage::Calibration => "calibration",
        }
    }
}

/// The details of a solve that did not reach its tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct NotConverged {
    /// The stage that stopped.
    pub stage: Stage,
    /// Iterations done in that stage.
    pub iterations: u32,
    /// The largest residual at the end, in `unit`.
    pub residual: f64,
    /// The tolerance it had to reach, in `unit`.
    pub tolerance: f64,
    /// The unit of `residual` and `tolerance`.
    pub unit: &'static str,
    /// The element with the largest residual.
    pub worst: Option<ElementRef>,
}

/// Everything that can go wrong when loading or solving a network.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The input is not well-formed (JSON syntax, wrong types, unknown fields).
    Parse {
        /// The input format: `pipegrid`, `pandapipes` or `EPANET`.
        format: &'static str,
        /// What the parser reports.
        message: String,
    },
    /// The input is larger than a configured limit.
    Limit {
        /// The resource counted, such as scenarios or output bytes.
        what: &'static str,
        /// The limit.
        limit: u64,
        /// The size found (or a lower bound of it).
        actual: u64,
    },
    /// The input uses something pipegrid does not model.
    Unsupported {
        /// What it is.
        what: String,
    },
    /// The network has problems; all of them are listed.
    Invalid(Vec<Problem>),
    /// A stage of the solve did not reach its tolerance.
    NotConverged(Box<NotConverged>),
    /// Parts of the network carry demand but have no pressure reference (no feed, no plant).
    Unsupplied {
        /// The junctions of those parts.
        junctions: Vec<ElementRef>,
        /// The mass flow they would have to draw or deliver, in kg/s.
        demand_kg_per_s: f64,
    },
    /// The network cannot work as specified.
    Infeasible {
        /// Where.
        element: ElementRef,
        /// What is impossible.
        message: String,
        /// How to fix it.
        fix: String,
    },
    /// An earlier step of a series with transport delays failed, so the water in the pipes is
    /// unknown from there on ([`crate::Batch::time_step`]).
    Interrupted {
        /// The step that failed.
        step: usize,
    },
    /// The simulation of a water network failed at this time ([`crate::epanet::Inp::simulate`]).
    At {
        /// Seconds from the start.
        time_s: u32,
        /// What went wrong.
        error: Box<Error>,
    },
    /// The caller stopped the work ([`crate::Batch::cancel_on`]).
    Cancelled,
}

impl Error {
    /// A stable snake-case name of the kind of error.
    #[must_use]
    pub fn kind(&self) -> &'static str {
        match self {
            Error::Parse { .. } => "parse",
            Error::Limit { .. } => "limit",
            Error::Unsupported { .. } => "unsupported",
            Error::Invalid(_) => "invalid",
            Error::NotConverged(_) => "not_converged",
            Error::Unsupplied { .. } => "unsupplied",
            Error::Infeasible { .. } => "infeasible",
            Error::Interrupted { .. } => "interrupted",
            Error::At { error, .. } => error.kind(),
            Error::Cancelled => "cancelled",
        }
    }

    /// The problems of an [`Error::Invalid`]; empty otherwise.
    #[must_use]
    pub fn problems(&self) -> &[Problem] {
        match self {
            Error::Invalid(problems) => problems,
            _ => &[],
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Parse { format, message } => write!(f, "{format} input: {}", escape(message)),
            Error::Limit { what: "output bytes", limit, actual } => {
                write!(
                    f,
                    "batch needs {actual} output bytes, limit {limit}. Select fewer columns or raise the limit"
                )
            }
            Error::Limit { what, limit, actual } => {
                write!(f, "input exceeds the limit of {limit} {what} (found {actual}); raise the limit")
            }
            Error::Unsupported { what } => write!(f, "unsupported: {}", escape(what)),
            Error::Invalid(problems) => {
                let n = problems.len();
                write!(f, "{n} problem{} in the network:", if n == 1 { "" } else { "s" })?;
                for p in problems {
                    write!(f, "\n  - {p}")?;
                }
                Ok(())
            }
            Error::NotConverged(nc) => {
                write!(
                    f,
                    "the {} solve did not converge: residual {:.3e} {} after {} iterations (tolerance {:.1e} {})",
                    nc.stage.as_str(),
                    nc.residual,
                    nc.unit,
                    nc.iterations,
                    nc.tolerance,
                    nc.unit
                )?;
                if let Some(worst) = &nc.worst {
                    write!(f, ", largest at {worst}")?;
                }
                Ok(())
            }
            Error::Unsupplied { junctions, demand_kg_per_s } => {
                let one = junctions.len() == 1;
                write!(
                    f,
                    "{} {} demand ({demand_kg_per_s:.4} kg/s) without a pressure reference (",
                    junctions.len(),
                    if one { "junction carries" } else { "junctions carry" }
                )?;
                for (i, j) in junctions.iter().take(5).enumerate() {
                    if i > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{j}")?;
                }
                if junctions.len() > 5 {
                    write!(f, ", … {} more", junctions.len() - 5)?;
                }
                write!(
                    f,
                    "); connect {} to a feed, plant, tank or reservoir, or take the demand out of service",
                    if one { "it" } else { "them" }
                )
            }
            Error::Infeasible { element, message, fix } => write!(f, "{element}: {message}; {fix}"),
            Error::At { time_s, error } => {
                write!(f, "at {}:{:02}:{:02}: {error}", time_s / 3600, time_s / 60 % 60, time_s % 60)
            }
            Error::Cancelled => f.write_str("cancelled"),
            Error::Interrupted { step } => write!(
                f,
                "step {step} failed, so the water in the pipes is unknown from there on; fix that step first"
            ),
        }
    }
}

impl std::error::Error for Error {}

/// Text with control characters (C0, DEL, C1) shown as escapes.
pub(crate) fn escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        if c.is_control() {
            out.extend(c.escape_default());
        } else {
            out.push(c);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn control_characters_are_escaped() {
        let e = Error::Unsupported { what: "table \u{1b}[2J".into() };
        let text = e.to_string();
        assert!(!text.contains('\u{1b}'));
        assert!(text.contains("\\u{1b}"));
    }
}
