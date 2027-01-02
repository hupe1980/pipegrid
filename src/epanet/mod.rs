//! Water networks in EPANET's INP format: read, change, simulate, write.
//!
//! [`Inp`] is the file itself. Every line stays as it was read, comments and unknown sections
//! included, so writing gives back what was read except for the values changed with
//! [`Inp::set`]. [`Inp::simulate`] computes pressures and flows over the file's duration;
//! [`Inp::remarks`] says what the file holds beyond that.
//!
//! ```
//! use pipegrid::epanet::Inp;
//!
//! let mut inp = Inp::parse("
//! [JUNCTIONS]
//!  town   10   5
//! [RESERVOIRS]
//!  lake   60
//! [PIPES]
//!  main   lake  town  1000  150  120  ; laid 1978
//! [OPTIONS]
//!  Units LPS
//! ")?;
//! let day = inp.simulate()?;
//! let before = day.node("town").unwrap().get("p_bar", 0).unwrap();
//! inp.set("PIPES", "main", "diameter", "200")?;
//! assert!(inp.simulate()?.node("town").unwrap().get("p_bar", 0).unwrap() > before);
//! assert!(inp.to_string().contains("; laid 1978"));
//! # Ok::<(), pipegrid::Error>(())
//! ```
//!
//! The format and its meaning follow the manual (Rossman, L.A., Woo, H., Tryby, M., Shang, F.,
//! Janke, R. & Haxton, T. (2020), EPANET 2.2 User Manual, EPA/600/R-20/133, Appendix C, and its
//! edition for EPANET 2.3 by the Open Water Analytics community).
#![deny(clippy::indexing_slicing)]

mod model;
mod rules;
mod run;

use core::fmt;
use std::collections::HashMap;
use std::sync::OnceLock;

use crate::error::Error;
use crate::limits::Limits;

pub use run::{Change, Event, Options, Pumping, Row, Run, Series};

const FORMAT: &str = "EPANET";

/// The sections of the format.
const SECTIONS: [&str; 30] = [
    "TITLE",
    "JUNCTIONS",
    "RESERVOIRS",
    "TANKS",
    "PIPES",
    "PUMPS",
    "VALVES",
    "CONTROLS",
    "RULES",
    "DEMANDS",
    "SOURCES",
    "EMITTERS",
    "LEAKAGE",
    "PATTERNS",
    "CURVES",
    "QUALITY",
    "STATUS",
    "ROUGHNESS",
    "ENERGY",
    "REACTIONS",
    "MIXING",
    "REPORT",
    "TIMES",
    "OPTIONS",
    "COORDINATES",
    "VERTICES",
    "LABELS",
    "BACKDROP",
    "TAGS",
    "END",
];

/// The fields of the sections [`Inp::set`] can change by id, in column order after it. Those of a
/// pump after `to` stand behind their keyword.
const FIELDS: [(&str, &[&str]); 10] = [
    ("JUNCTIONS", &["elevation", "demand", "pattern"]),
    ("RESERVOIRS", &["head", "pattern"]),
    (
        "TANKS",
        &[
            "elevation",
            "initial_level",
            "min_level",
            "max_level",
            "diameter",
            "min_volume",
            "volume_curve",
            "overflow",
        ],
    ),
    ("PIPES", &["from", "to", "length", "diameter", "roughness", "minor_loss", "status"]),
    ("PUMPS", &["from", "to", "head", "power", "speed", "pattern"]),
    ("VALVES", &["from", "to", "diameter", "type", "setting", "minor_loss"]),
    ("DEMANDS", &["demand", "pattern"]),
    ("STATUS", &["status"]),
    ("EMITTERS", &["coefficient"]),
    ("LEAKAGE", &["area", "expansion"]),
];

/// Where a pump's keywords start.
const KEYWORDS: usize = 3;

/// The sections with a name and a value on each line.
const NAMED: [(&str, &[&str]); 3] = [
    (
        "OPTIONS",
        &[
            "Units",
            "Pressure",
            "Headloss",
            "Viscosity",
            "Specific Gravity",
            "Pattern",
            "Demand Multiplier",
            "Demand Model",
            "Minimum Pressure",
            "Required Pressure",
            "Pressure Exponent",
            "Emitter Exponent",
            "Backflow Allowed",
        ],
    ),
    (
        "TIMES",
        &[
            "Duration",
            "Hydraulic Timestep",
            "Pattern Timestep",
            "Pattern Start",
            "Report Timestep",
            "Report Start",
            "Rule Timestep",
            "Start Clocktime",
        ],
    ),
    ("ENERGY", &["Global Efficiency", "Global Price", "Global Pattern", "Demand Charge"]),
];

/// Lines of the second section take the place of these fields of the first.
const REPLACED: [(&str, &[&str], &str); 4] = [
    ("JUNCTIONS", &["demand", "pattern"], "DEMANDS"),
    ("PIPES", &["status"], "STATUS"),
    ("PUMPS", &["speed"], "STATUS"),
    ("VALVES", &["setting"], "STATUS"),
];

/// Where a value of the file is or would be.
enum Spot {
    /// These tokens of a line.
    At(usize, std::ops::Range<usize>),
    /// At the end of a line, after this text.
    After(usize, &'static str),
    /// On a new line of a section, between these two texts.
    New(&'static str, String, &'static str),
}

/// Something a file holds that [`Inp::simulate`] does not calculate.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Remark {
    /// The section, such as `QUALITY`.
    pub section: String,
    /// The first line it is on, counted from 1.
    pub line: usize,
    /// What it is.
    pub what: String,
    /// Whether pressures and flows depend on it. [`Inp::simulate`] then refuses the file.
    pub blocks: bool,
}

impl fmt::Display for Remark {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let text = crate::error::escape(&self.what);
        write!(f, "[{}] line {}: {text}", crate::error::escape(&self.section), self.line)
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Line {
    /// The text with its line ending.
    text: String,
    /// Index into [`SECTIONS`]; `None` before the first and in unknown sections.
    section: Option<usize>,
    /// The line opens its section.
    header: bool,
}

/// An EPANET input file.
#[derive(Clone, Debug)]
pub struct Inp {
    lines: Vec<Line>,
    latin1: bool,
    limits: Limits,
    /// The last line of every id by section and how many it has, made when first asked for.
    ids: OnceLock<HashMap<(usize, String), (usize, usize)>>,
}

/// The same text, encoding and limits.
impl PartialEq for Inp {
    fn eq(&self, other: &Inp) -> bool {
        (&self.lines, self.latin1, &self.limits) == (&other.lines, other.latin1, &other.limits)
    }
}

/// The tokens of a line before its comment, with their positions. A token in double quotes may
/// hold blanks.
fn tokens(text: &str) -> Vec<(std::ops::Range<usize>, &str)> {
    let mut out = Vec::new();
    let mut chars = text.char_indices().peekable();
    while let Some((i, c)) = chars.next() {
        if c == ';' {
            break;
        }
        if c.is_whitespace() {
            continue;
        }
        let quoted = c == '"';
        let mut end = text.len();
        let mut closed = false;
        while let Some(&(k, d)) = chars.peek() {
            if quoted && d == '"' {
                chars.next();
                (end, closed) = (k, true);
                break;
            }
            if !quoted && (d.is_whitespace() || d == ';') {
                end = k;
                break;
            }
            chars.next();
        }
        let start = if quoted { i + 1 } else { i };
        let whole = if quoted { i..(end + usize::from(closed)) } else { i..end };
        out.push((whole, text.get(start..end).unwrap_or_default().trim_end()));
    }
    out
}

fn no(what: String) -> Error {
    Error::Unsupported { what }
}

/// The name on a line of `[OPTIONS]`, `[TIMES]` or `[ENERGY]` as the reader takes it, and the number
/// of its words.
fn named(section: &str, row: &[&str]) -> (String, usize) {
    let word = |i: usize| row.get(i).map(|w| w.to_ascii_uppercase()).unwrap_or_default();
    let four = |i: usize| word(i).chars().take(4).collect::<String>();
    match section {
        "TIMES" => {
            let second = word(1).starts_with(|c: char| c.is_ascii_alphabetic());
            let start = if word(1).starts_with("START") { " START" } else { "" };
            (format!("{}{start}", word(0)), 1 + usize::from(second))
        }
        // The lines of a pump are its own.
        "ENERGY" if four(0) == "PUMP" => (format!("PUMP {}", row.get(1).unwrap_or(&"")), 2),
        "ENERGY" => (format!("{} {}", four(0), four(1)), 2),
        _ => {
            let (name, _) = model::option(row);
            let words = name.split(' ').count();
            // `BACKFLOW ALLOWED` and `EMITTER BACKFLOW` say the same.
            if name.contains("BACKFLOW") { ("BACKFLOW".into(), 2) } else { (name, words) }
        }
    }
}

/// The section a header names: any spelling that agrees in its first four letters.
fn section(header: &str) -> Option<usize> {
    let name: String =
        header.trim_matches(['[', ']']).chars().take(4).collect::<String>().to_ascii_uppercase();
    SECTIONS.iter().position(|s| name.len() >= 3 && s.get(..4).unwrap_or(s) == name)
}

impl Inp {
    /// Read the text of an INP file.
    ///
    /// # Errors
    ///
    /// [`Error::Limit`] for a file above the default [`Limits`]; [`Error::Parse`] for text
    /// without a section.
    pub fn parse(text: &str) -> Result<Inp, Error> {
        Inp::from_bytes_with(text.as_bytes(), &Limits::default())
    }

    /// Read a file's bytes: UTF-8, else Latin-1, in which it is written again.
    ///
    /// # Errors
    ///
    /// As [`Inp::parse`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Inp, Error> {
        Inp::from_bytes_with(bytes, &Limits::default())
    }

    /// [`Inp::from_bytes`] with limits: `bytes` and `elements` of the file, `scenarios` for
    /// the time steps of a simulation, `result_bytes` for its results.
    ///
    /// # Errors
    ///
    /// As [`Inp::parse`].
    pub fn from_bytes_with(bytes: &[u8], limits: &Limits) -> Result<Inp, Error> {
        limits.check_bytes(bytes.len())?;
        let utf8 = std::str::from_utf8(bytes);
        let latin1 = utf8.is_err();
        let text = utf8.map_or_else(|_| bytes.iter().map(|b| char::from(*b)).collect(), str::to_owned);
        let mut current = None;
        let mut any = false;
        let lines: Vec<Line> = text
            .split_inclusive('\n')
            .map(|line| {
                let start = line.trim_start_matches('\u{feff}').trim();
                let header = start.starts_with('[') && current != Some(SECTIONS.len() - 1);
                if header {
                    current = section(start.split(']').next().unwrap_or(start));
                    any |= current.is_some();
                }
                Line { text: line.to_owned(), section: current, header }
            })
            .collect();
        if !any {
            return Err(Error::Parse { format: FORMAT, message: "no section such as [JUNCTIONS]".into() });
        }
        Ok(Inp { lines, latin1, limits: *limits, ids: OnceLock::new() })
    }

    /// The file as bytes, in the encoding it was read in.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        let text = self.to_string();
        if self.latin1 {
            text.chars().map(|c| u8::try_from(c).unwrap_or(b'?')).collect()
        } else {
            text.into_bytes()
        }
    }

    /// The data lines of a section: line number from 1 and tokens.
    fn rows(&self, name: &str) -> impl Iterator<Item = (usize, Vec<&str>)> {
        let wanted = SECTIONS.iter().position(|s| *s == name);
        self.lines.iter().enumerate().filter(move |(_, l)| l.section == wanted && !l.header).filter_map(
            |(i, l)| {
                let row: Vec<&str> = tokens(&l.text).into_iter().map(|t| t.1).collect();
                (!row.is_empty()).then_some((i + 1, row))
            },
        )
    }

    /// The last line of an id in a section and the number of its lines.
    fn line_of(&self, section: &str, id: &str) -> Option<(usize, usize)> {
        let ids = self.ids.get_or_init(|| {
            let mut ids: HashMap<(usize, String), (usize, usize)> = HashMap::new();
            for (i, line) in self.lines.iter().enumerate().filter(|(_, l)| !l.header) {
                let known = line.section.filter(|s| FIELDS.iter().any(|f| SECTIONS.get(*s) == Some(&f.0)));
                if let (Some(section), Some((_, id))) = (known, tokens(&line.text).first()) {
                    let lines = ids.entry((section, (*id).to_owned())).or_default();
                    *lines = (i, lines.1 + 1);
                }
            }
            ids
        });
        let section = SECTIONS.iter().position(|s| *s == section)?;
        ids.get(&(section, id.to_owned())).copied()
    }

    /// Where a value stands, or where it would.
    fn find(&self, section: &str, id: &str, field: &str) -> Result<Spot, Error> {
        let name = section.to_ascii_uppercase();
        if let Some(&(name, names)) = NAMED.iter().find(|(s, _)| *s == name) {
            return self.find_named(name, names, id, field);
        }
        let Some(&(name, fields)) = FIELDS.iter().find(|(s, _)| *s == name) else {
            let known: Vec<&str> = FIELDS.iter().map(|f| f.0).chain(NAMED.iter().map(|n| n.0)).collect();
            return Err(no(format!(
                "section {section:?} for single values; use one of {}",
                known.join(", ")
            )));
        };
        let Some(column) = fields.iter().position(|f| *f == field) else {
            return Err(no(format!("field {field:?} of {name}; use one of {}", fields.join(", "))));
        };
        let Some((line, lines)) = self.line_of(name, id) else {
            // What these sections say of an element is often left out.
            let (owners, before, after): (&[&str], _, _) = match (name, field) {
                ("STATUS", _) => (&["PIPES", "PUMPS", "VALVES"], "", ""),
                ("EMITTERS", _) => (&["JUNCTIONS"], "", ""),
                ("LEAKAGE", "area") => (&["PIPES"], "", "  0"),
                ("LEAKAGE", _) => (&["PIPES"], "0  ", ""),
                _ => (&[], "", ""),
            };
            let quoted = if id.contains(char::is_whitespace) { format!("\"{id}\"") } else { id.to_owned() };
            return if owners.iter().any(|s| self.line_of(s, id).is_some()) {
                Ok(Spot::New(name, format!("{quoted}  {before}"), after))
            } else if owners.is_empty() {
                Err(no(format!("{name} without a line for {id:?}")))
            } else {
                Err(no(format!("{name} for {id:?}, which has no line in {}", owners.join(", "))))
            };
        };
        if name == "DEMANDS" && lines > 1 {
            return Err(no(format!("a single value for {id:?}, which has {lines} lines in DEMANDS")));
        }
        let text = self.lines.get(line).map_or("", |l| &l.text);
        let words = tokens(text);
        if name == "PUMPS" && column + 1 >= KEYWORDS {
            let keyword = |f: &str| {
                let places = (KEYWORDS..words.len()).step_by(2);
                places.rev().find(|&i| words.get(i).is_some_and(|w| w.1.eq_ignore_ascii_case(f)))
            };
            return Ok(match keyword(field) {
                Some(i) if i + 1 < words.len() => Spot::At(line, i + 1..i + 2),
                _ => Spot::After(
                    line,
                    match field {
                        "head" => "HEAD ",
                        "power" => "POWER ",
                        "speed" => "SPEED ",
                        _ => "PATTERN ",
                    },
                ),
            });
        }
        Ok(match column + 1 {
            c if c < words.len() => Spot::At(line, c..c + 1),
            c if c == words.len() => Spot::After(line, ""),
            _ => {
                let what =
                    format!("{field:?} on a line of {} values: set the fields before it first", words.len());
                return Err(no(what));
            }
        })
    }

    /// The value of an option, time or global energy value.
    fn find_named(&self, name: &str, names: &[&'static str], id: &str, field: &str) -> Result<Spot, Error> {
        if field != "value" {
            return Err(no(format!("field {field:?} of {name}; use \"value\"")));
        }
        let wanted: Vec<&str> = id.split_whitespace().chain(["0"]).collect();
        let key = named(name, &wanted);
        let Some(known) = names.iter().find(|n| {
            let words: Vec<&str> = n.split_whitespace().chain(["0"]).collect();
            named(name, &words) == key
        }) else {
            return Err(no(format!("{id:?} in {name}; use one of {}", names.join(", "))));
        };
        let section = names.as_ptr();
        let section = NAMED.iter().find(|n| n.1.as_ptr() == section).map_or("", |n| n.0);
        Ok(match self.rows(name).filter(|(_, row)| named(name, row) == key).last() {
            Some((line, row)) if row.len() > key.1 => Spot::At(line - 1, key.1..row.len()),
            Some((line, _)) => Spot::After(line - 1, ""),
            None => Spot::New(section, format!("{known}  "), ""),
        })
    }

    /// A value of the file as it is written, in the file's units: section, id and field, such
    /// as `("PIPES", "12", "diameter")`, or for options, times and energy the name and `value`, such
    /// as `("TIMES", "Duration", "value")`. `None` where the file does not say it.
    ///
    /// # Errors
    ///
    /// [`Error::Unsupported`] names the sections, fields and ids there are.
    pub fn get(&self, section: &str, id: &str, field: &str) -> Result<Option<&str>, Error> {
        let Spot::At(line, place) = self.find(section, id, field)? else { return Ok(None) };
        let Some(line) = self.lines.get(line) else { return Ok(None) };
        let words = tokens(&line.text);
        Ok(match words.get(place).unwrap_or_default() {
            [(_, word)] => Some(word),
            [first, .., last] => line.text.get(first.0.start..last.0.end),
            [] => None,
        })
    }

    /// Change a value, in the file's units. The rest of the file stays as it is; a value the file
    /// does not say gets a line in its section. The value is checked by the next
    /// [`simulate`](Inp::simulate).
    ///
    /// ```
    /// # let mut inp = pipegrid::epanet::Inp::parse("[JUNCTIONS]\n town 10 5\n[RESERVOIRS]\n lake 60\n\
    /// #     [PIPES]\n main lake town 1000 150 120\n[OPTIONS]\n Units LPS\n")?;
    /// inp.set("PIPES", "main", "diameter", "200")?;
    /// inp.set("TIMES", "Duration", "value", "24")?;
    /// inp.set("STATUS", "main", "status", "Closed")?;
    /// # assert!(inp.to_string().contains("[TIMES]\n Duration  24\n"));
    /// # Ok::<(), pipegrid::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`Error::Unsupported`] for a section, id or field that does not exist, a field whose left
    /// neighbour is missing on the line or that another line of the file replaces, and a value that
    /// is empty or holds a quote, a semicolon or a line break. The file is unchanged then.
    pub fn set(&mut self, section: &str, id: &str, field: &str, value: &str) -> Result<(), Error> {
        let spot = self.find(section, id, field)?;
        if value.trim().is_empty() || value.contains(['"', ';']) || value.chars().any(char::is_control) {
            return Err(no(format!("the value {value:?} in an INP file")));
        }
        self.has_effect(&section.to_ascii_uppercase(), id, field)?;
        // An option or time may have two words.
        let whole = NAMED.iter().any(|(s, _)| s.eq_ignore_ascii_case(section));
        let value = match value.trim() {
            v if !whole && value.contains(char::is_whitespace) => format!("\"{v}\""),
            v => v.to_owned(),
        };
        self.latin1 &= value.chars().all(|c| u8::try_from(c).is_ok());
        match spot {
            Spot::At(line, place) => {
                let Some(line) = self.lines.get_mut(line) else { return Ok(()) };
                let words = tokens(&line.text);
                let Some([first, .., last] | [first @ last]) = words.get(place) else { return Ok(()) };
                let range = first.0.start..last.0.end;
                // Columns to the right keep their place where the blanks allow it.
                let (old, new) = (range.len(), value.chars().count());
                let blanks =
                    line.text.get(range.end..).map_or(0, |r| r.len() - r.trim_start_matches(' ').len());
                let take = new.saturating_sub(old).min(blanks.saturating_sub(1));
                let pad = if blanks > 0 { old.saturating_sub(new) } else { 0 };
                let text = format!("{value}{}", " ".repeat(pad));
                line.text.replace_range(range.start..range.end + take, &text);
            }
            Spot::After(line, before) => {
                let Some(line) = self.lines.get_mut(line) else { return Ok(()) };
                let end = tokens(&line.text).last().map_or(0, |w| w.0.end);
                line.text.insert_str(end, &format!("  {before}{value}"));
            }
            Spot::New(section, before, after) => self.add(section, &format!("{before}{value}{after}")),
        }
        Ok(())
    }

    /// An error where another line of the file takes the place of a field, so that a new value would
    /// change nothing.
    fn has_effect(&self, name: &str, id: &str, field: &str) -> Result<(), Error> {
        let other = REPLACED.iter().find(|r| r.0 == name && r.1.contains(&field)).map(|r| r.2);
        if let Some(other) = other.filter(|o| self.line_of(o, id).is_some()) {
            return Err(no(format!(
                "{field:?} of {id:?} in {name}: its line in {other} replaces it, set that"
            )));
        }
        if name == "PUMPS" {
            let has = |f: &str| matches!(self.find(name, id, f), Ok(Spot::At(..)));
            let other = match field {
                "head" => "power",
                "power" => "head",
                "speed" => "pattern",
                _ => return Ok(()),
            };
            if has(other) {
                return Err(no(format!("{field:?} of pump {id:?}, which has a {other} instead")));
            }
        }
        Ok(())
    }

    /// Add a line to a section: after its last one, or in a new section before `[END]`.
    fn add(&mut self, name: &str, text: &str) {
        let windows = self.lines.first().is_some_and(|l| l.text.ends_with("\r\n"));
        let end = if windows { "\r\n" } else { "\n" };
        let section = SECTIONS.iter().position(|s| *s == name);
        let of = |l: &Line| l.section == section && (l.header || !l.text.trim().is_empty());
        let last = self.lines.iter().rposition(of);
        let new = last.is_none();
        let at = last.map_or_else(
            || {
                let end = |l: &Line| l.header && l.section == Some(SECTIONS.len() - 1);
                self.lines.iter().position(end).unwrap_or(self.lines.len())
            },
            |i| i + 1,
        );
        if let Some(before) = at.checked_sub(1).and_then(|i| self.lines.get_mut(i)) {
            if !before.text.ends_with('\n') {
                before.text.push_str(end);
            }
        }
        let line = |text: String, header: bool| Line { text, section, header };
        let mut lines = vec![line(format!(" {text}{end}"), false)];
        if new {
            lines.insert(0, line(format!("[{name}]{end}"), true));
        }
        let added = lines.len();
        self.lines.splice(at..at, lines);
        if let Some(ids) = self.ids.get_mut() {
            ids.values_mut().filter(|l| l.0 >= at).for_each(|l| l.0 += added);
            let id = tokens(text).first().map(|t| t.1.to_owned());
            if let (Some(section), Some(id)) = (section, id) {
                ids.insert((section, id), (at + added - 1, 1));
            }
        }
    }

    /// What the file holds that [`Inp::simulate`] does not calculate, in file order. Titles,
    /// coordinates and other data for drawing are not listed. Everything is kept on writing.
    #[must_use]
    pub fn remarks(&self) -> Vec<Remark> {
        model::remarks(self)
    }
}

impl std::str::FromStr for Inp {
    type Err = Error;

    fn from_str(text: &str) -> Result<Inp, Error> {
        Inp::parse(text)
    }
}

/// The file's text.
impl fmt::Display for Inp {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.lines.iter().try_for_each(|l| f.write_str(&l.text))
    }
}
