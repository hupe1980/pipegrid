//! Simulate district heating, gas and water networks in pure Rust.
//!
//! Build a radial or meshed network in Rust or load pipegrid or pandapipes JSON.
//! [`Network::solve`] returns steady-state pressures, mass flows and temperatures
//! or an error if the solver cannot meet its tolerances. [`Network::solve_batch`] runs many
//! scenarios or, with [`Batch::time_step`], a series with transport delays, and
//! [`Network::calibrate`] fits the network to sensors. [`epanet`] reads, simulates and writes
//! water networks in EPANET's INP format.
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
//! takes a [`Fluid::mixture`] by its mole fractions, [`Fluid::methane`], [`Fluid::hydrogen`] or a
//! gas of your own, and [`Feed::gas`].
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
//! - Friction: Darcy–Weisbach with Colebrook–White (Clamond 2009), laminar
//!   flow, and a smooth transition.
//! - Hydraulics: the Global Gradient Algorithm (Todini & Pilati 1988) with an exact line
//!   search on the network's convex content (Collins et al. 1978), so no damping factor has
//!   to be chosen and zero and reverse flows need no special case.
//! - Temperatures: the exact exponential decay along each pipe (Frederiksen & Werner 2013)
//!   and enthalpy mixing, solved as one sparse linear system.
//! - Water properties depend on temperature (Popiel & Wojtkowiak 1998); hydraulics and
//!   temperatures alternate until they agree, or are solved at once by Newton–GMRES where that
//!   does not settle (Knoll & Keyes 2004).
//! - Gas: isothermal flow in the squared pressure (Osiadacz 1987; Menon 2005), real-gas
//!   compressibility of natural gas and hydrogen mixtures by GERG-2008 (Kunz & Wagner
//!   2012, ISO 20765-2), checked against NIST data and an independent implementation.
//! - Transport delays ([`Batch::time_step`]): water keeps its order in every pipe and cools by
//!   the time it spends there (van der Heijde et al. 2017).
//! - Water networks ([`epanet`]): Hazen–Williams, Darcy–Weisbach or Manning, tanks by explicit
//!   Euler steps, pumps, check valves and control valves as one-way links, bounds and losses in the
//!   same solver (Piller et al. 2020; Deuerlein et al. 2023).
//! - Calibration ([`Network::calibrate`]): weighted least squares by Levenberg–Marquardt
//!   (Marquardt 1963).
//!
//! The results are compared in the test suite with EPANET, with pandapipes and with the `OpenModelica` and
//! STANET reference values that ship with pandapipes' example networks.
#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]

mod batch;
mod calibrate;
pub mod epanet;
mod error;
mod fluid;
mod friction;
mod gerg;
mod json;
mod limits;
mod linalg;
mod math;
mod model;
mod pandapipes;
mod results;
mod route;
mod service;
mod solve;
mod supply;
pub mod units;
mod validate;

pub use batch::{BLOCK, Batch, BatchColumn, BatchSolution, BatchTable, Cancel, Profile, Scenario};
pub use calibrate::{Calibration, Factor, Group, Quantity, Score, Sensor};
pub use error::{ElementRef, Error, Kind, NotConverged, Problem, Stage};
pub use fluid::{Fluid, Property};
pub use gerg::Component;
pub use limits::Limits;
pub use model::{
    Consumer, ConsumerControl, ConsumerId, Element, Feed, FeedId, Junction, JunctionId, Network, Pipe,
    PipeId, Plant, PlantControl, PlantId, Pump, PumpCurve, PumpId, Sink, SinkDemand, SinkId, Source,
    SourceId, Valve, ValveId,
};
pub use results::{
    Column, ConsumerResult, ExternalFlow, JunctionResult, PipeResult, PlantResult, PumpResult, Report,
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
    #[doc = include_str!("../site/content/docs/pressure-diagram.md")]
    struct PressureDiagram;
    #[doc = include_str!("../site/content/docs/gas.md")]
    struct Gas;
    #[doc = include_str!("../site/content/docs/transport-delays.md")]
    struct TransportDelays;
    #[doc = include_str!("../site/content/docs/calibration.md")]
    struct CalibrationGuide;
    #[doc = include_str!("../site/content/docs/water.md")]
    struct Water;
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
