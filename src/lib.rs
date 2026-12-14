//! Steady-state flow in district-heating and gas networks in pure Rust: pressures, mass flows
//! and temperatures, radial and meshed.
//!
//! Describe a network — junctions, pipes, valves, pumps, plants, feeds, sinks, sources and
//! consumers — in code, in pipegrid JSON or from a pandapipes file, and solve it. The result
//! is either converged within the stated tolerance, with pressures, flows, temperatures,
//! heat losses and a planner's summary, or an error that says what is wrong, where, and how
//! to fix it.
//!
//! ```
//! use pipegrid::prelude::*;
//!
//! let mut net = Network::new();
//! let [a, b] = net.junctions();
//! net.add(Feed::new(a, bar(3.0), celsius(70.0)));
//! net.add(Pipe::new(a, b, m(200.0), mm(80.0)));
//! net.add(Sink::new(b, kg_per_s(2.0)));
//! let p = net.solve()?.pressure(b).unwrap();
//! assert!(p.bar() < 3.0);
//! # Ok::<(), pipegrid::Error>(())
//! ```
//!
//! A heat network with a plant and consumers: see `examples/heat_ring.rs`. A gas network
//! takes [`Fluid::methane`], [`Fluid::hydrogen`] or a gas of your own, and [`Feed::gas`].
//!
//! ```
//! use pipegrid::prelude::*;
//!
//! let mut net = Network::with_fluid(Fluid::methane());
//! let [a, b] = net.junctions();
//! net.add(Feed::gas(a, bar(0.05)));
//! net.add(Pipe::new(a, b, m(300.0), mm(100.0)));
//! net.add(Sink::new(b, kg_per_s(0.01)));
//! assert!(net.solve()?.pressure(b).unwrap().bar() < 0.05);
//! # Ok::<(), pipegrid::Error>(())
//! ```
//!
//! # How results are computed
//!
//! - Friction: Darcy–Weisbach with Colebrook–White solved exactly (Clamond 2009), laminar
//!   flow, and a smooth transition ([`friction`](crate) module docs).
//! - Hydraulics: the Global Gradient Algorithm (Todini & Pilati 1988) with an exact line
//!   search on the network's convex content (Collins et al. 1978), so no damping factor has
//!   to be chosen and zero and reverse flows need no special case.
//! - Temperatures: the exact exponential decay along each pipe (Frederiksen & Werner 2013)
//!   and enthalpy mixing, solved as one sparse linear system.
//! - Water properties depend on temperature (Popiel & Wojtkowiak 1998); hydraulics and
//!   temperatures alternate until they agree.
//! - Gas: isothermal flow in the squared pressure (Osiadacz 1987; Menon 2005), real-gas
//!   compressibility by the virial equation (Smith, Van Ness & Abbott 2005), checked against
//!   NIST.
//!
//! The results are compared in the test suite with pandapipes and with the `OpenModelica` and
//! STANET reference values that ship with pandapipes' example networks.
#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]

mod batch;
mod error;
mod fluid;
mod friction;
mod json;
mod limits;
mod linalg;
mod math;
mod model;
mod pandapipes;
mod results;
mod service;
mod solve;
mod supply;
pub mod units;
mod validate;

pub use batch::{BLOCK, Batch, BatchColumn, BatchSolution, BatchTable, Profile, Scenario};
pub use error::{ElementRef, Error, Kind, NotConverged, Problem, Stage};
pub use fluid::{Fluid, Property};
pub use limits::Limits;
pub use model::{
    Consumer, ConsumerControl, ConsumerId, Element, Feed, FeedId, Junction, JunctionId, Network, Pipe,
    PipeId, Plant, PlantControl, PlantId, Pump, PumpCurve, PumpId, Sink, SinkId, Source, SourceId, Valve,
    ValveId,
};
pub use results::{
    Column, ConsumerResult, FeedResult, JunctionResult, PipeResult, PlantResult, PumpResult, Report,
    Solution, Summary, TABLE_KINDS, Table, Values, ValveResult,
};
pub use service::{Coverage, Service, ServiceCheck, ServiceReport, ServiceStatus, Witness};
pub use solve::Options;
pub use supply::{MAX_SOLVES, SetBy, SupplyCurve, SupplyPoint, SupplySearch};

/// The README and the site's guides compile and run as doctests.
#[cfg(doctest)]
mod docs {
    #[doc = include_str!("../README.md")]
    struct Readme;
    #[doc = include_str!("../site/content/docs/getting-started.md")]
    struct GettingStarted;
    #[doc = include_str!("../site/content/docs/model.md")]
    struct Model;
    #[doc = include_str!("../site/content/docs/pandapipes.md")]
    struct Pandapipes;
    #[doc = include_str!("../site/content/docs/time-series.md")]
    struct TimeSeries;
    #[doc = include_str!("../site/content/docs/service.md")]
    struct ServiceGuide;
    #[doc = include_str!("../site/content/docs/gas.md")]
    struct Gas;
    #[doc = include_str!("../site/content/docs/supply-temperature.md")]
    struct SupplyTemperature;
}

/// Everything for building and solving a network: `use pipegrid::prelude::*;`.
pub mod prelude {
    pub use crate::units::*;
    pub use crate::{
        Consumer, ConsumerId, Error, Feed, FeedId, Fluid, Junction, JunctionId, Network, Options, Pipe,
        PipeId, Plant, PlantId, Pump, PumpCurve, PumpId, Sink, SinkId, Solution, Source, SourceId,
        SupplySearch, Valve, ValveId,
    };
}
