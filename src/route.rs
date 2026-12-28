//! The route of the water or gas through a solved network, for the pressure diagram.

use crate::error::Kind;
use crate::model::JunctionId;
use crate::results::{Column, Solution, Table, Values};

/// Flows below this fraction of the largest are rounding, not flow.
const STILL: f64 = 1e-9;

/// What brings the largest flow into a junction.
#[derive(Clone, Copy)]
enum Origin {
    /// A pipe, valve or pump from another junction.
    Junction { from: usize, kind: Kind, id: usize },
    /// A plant, feed, source, sink or consumer: the route's end.
    End,
}

impl Solution {
    /// The way most of the water or gas took to a junction: one row per junction, from the
    /// plant, feed, source or consumer it came from. `None` if the junction is unsupplied.
    ///
    /// The columns are `junction`, `name`, `distance_m` (length of the pipes from the first
    /// row), `elevation_m`, `p_bar`, `t_c`, and the element that leads here from the row
    /// before: `via` (`pipe`, `valve`, `pump`) and `via_id`, −1 in the first row.
    ///
    /// At each junction the route follows the largest inflow. It has a single row where nothing
    /// flows, and ends early where the flow goes round in a circle, as a pump can make it.
    /// With [`route_from`](Self::route_from) it gives the pressure diagram of a consumer
    /// (Phetteplace 1995, *Optimal Design of Piping Systems for District Heating*, CRREL
    /// Report 95-17).
    ///
    /// ```
    /// use pipegrid::prelude::*;
    /// let mut net = Network::new();
    /// let [s0, s1, r1, r0] = net.junctions();
    /// net.add(Plant::with_lift(r0, s0, bar(6.0), bar(1.0), celsius(80.0)));
    /// net.add(Pipe::new(s0, s1, m(300.0), mm(80.0)));
    /// net.add(Pipe::new(r1, r0, m(300.0), mm(80.0)));
    /// net.add(Consumer::with_return_temperature(s1, r1, kw(200.0), celsius(45.0)));
    /// let sol = net.solve()?;
    /// let supply = sol.route_to(s1).unwrap(); // s0, s1
    /// let back = sol.route_from(r1).unwrap(); // r0, r1: from the plant too
    /// assert_eq!(supply.column("distance_m"), back.column("distance_m"));
    /// # Ok::<(), Error>(())
    /// ```
    #[must_use]
    pub fn route_to(&self, junction: JunctionId) -> Option<Table> {
        self.route(junction.0, 1.0)
    }

    /// The way most of the water or gas takes from a junction, listed from its far end: the
    /// plant, sink or consumer it goes to. The columns are those of
    /// [`route_to`](Self::route_to), so a consumer's supply and return share one axis.
    #[must_use]
    pub fn route_from(&self, junction: JunctionId) -> Option<Table> {
        self.route(junction.0, -1.0)
    }

    /// Against the flow (`sign` 1) or with it (−1) from `junction`, then turned round.
    fn route(&self, junction: usize, sign: f64) -> Option<Table> {
        self.junctions.get(junction)?.as_ref()?;
        let origins = self.origins(sign);
        let mut seen = vec![false; self.junctions.len()];
        let (mut stops, mut vias, mut lengths) = (vec![junction], Vec::new(), Vec::new());
        let mut at = junction;
        seen[at] = true;
        while let Some(Origin::Junction { from, kind, id }) = origins[at] {
            if seen[from] {
                break;
            }
            seen[from] = true;
            stops.push(from);
            vias.push((kind, id));
            lengths.push(if kind == Kind::Pipe { self.network.pipes[id].length.0 } else { 0.0 });
            at = from;
        }
        stops.reverse();
        vias.reverse();
        lengths.reverse();

        let mut distance = vec![0.0];
        for l in lengths {
            distance.push(distance[distance.len() - 1] + l);
        }
        let numbers =
            |get: &dyn Fn(usize) -> f64| Values::F64(stops.iter().map(|&j| get(j)).collect::<Vec<f64>>());
        let state = |j: usize| self.junctions[j].as_ref();
        let via = |(kind, _): &(Kind, usize)| Some(kind.as_str().to_owned());
        let columns = [
            ("junction", Values::I64(stops.iter().map(|&j| j as i64).collect())),
            ("name", Values::Text(stops.iter().map(|&j| self.network.junctions[j].name.clone()).collect())),
            ("distance_m", Values::F64(distance)),
            ("elevation_m", numbers(&|j| self.network.junctions[j].elevation.0)),
            ("p_bar", numbers(&|j| state(j).map_or(f64::NAN, |r| r.pressure.bar()))),
            ("t_c", numbers(&|j| state(j).map_or(f64::NAN, |r| r.temperature.celsius()))),
            ("via", Values::Text(core::iter::once(None).chain(vias.iter().map(via)).collect())),
            ("via_id", Values::I64(core::iter::once(-1).chain(vias.iter().map(|v| v.1 as i64)).collect())),
        ];
        let columns = columns.into_iter().map(|(name, values)| Column { name, values }).collect();
        Some(Table { name: "route", columns })
    }

    /// The largest flow into every junction, or out of it for a `sign` of −1.
    fn origins(&self, sign: f64) -> Vec<Option<Origin>> {
        let net = &self.network;
        let largest = self
            .pipes
            .iter()
            .flatten()
            .map(|r| r.mass_flow.0)
            .chain(self.valves.iter().flatten().map(|r| r.mass_flow.0))
            .chain(self.pumps.iter().flatten().map(|r| r.mass_flow.0))
            .fold(0.0, |a: f64, m| a.max(m.abs()));
        let mut best: Vec<(f64, Option<Origin>)> = vec![(STILL * largest, None); self.junctions.len()];
        let mut offer = |to: usize, m: f64, origin: Origin| {
            if sign * m > best[to].0 {
                best[to] = (sign * m, Some(origin));
            }
        };
        let mut joint = |from: usize, to: usize, m: f64, kind: Kind, id: usize| {
            offer(to, m, Origin::Junction { from, kind, id });
            offer(from, -m, Origin::Junction { from: to, kind, id });
        };
        for (id, (x, r)) in net.pipes.iter().zip(&self.pipes).enumerate() {
            joint(x.from.0, x.to.0, r.map_or(0.0, |r| r.mass_flow.0), Kind::Pipe, id);
        }
        for (id, (x, r)) in net.valves.iter().zip(&self.valves).enumerate() {
            joint(x.from.0, x.to.0, r.map_or(0.0, |r| r.mass_flow.0), Kind::Valve, id);
        }
        for (id, (x, r)) in net.pumps.iter().zip(&self.pumps).enumerate() {
            joint(x.from.0, x.to.0, r.map_or(0.0, |r| r.mass_flow.0), Kind::Pump, id);
        }
        for (x, r) in net.plants.iter().zip(&self.plants) {
            let m = r.map_or(0.0, |r| r.mass_flow.0);
            offer(x.outlet.0, m, Origin::End);
            offer(x.inlet.0, -m, Origin::End);
        }
        for (x, r) in net.consumers.iter().zip(&self.consumers) {
            let m = r.map_or(0.0, |r| r.mass_flow.0);
            offer(x.outlet.0, m, Origin::End);
            offer(x.inlet.0, -m, Origin::End);
        }
        for (x, r) in net.feeds.iter().zip(&self.feeds) {
            offer(x.junction.0, r.map_or(0.0, |r| r.mass_flow.0), Origin::End);
        }
        for (x, r) in net.sources.iter().zip(&self.sources) {
            offer(x.junction.0, r.map_or(0.0, |r| r.mass_flow.0), Origin::End);
        }
        for (x, r) in net.sinks.iter().zip(&self.sinks) {
            offer(x.junction.0, -r.map_or(0.0, |r| r.mass_flow.0), Origin::End);
        }
        best.into_iter().map(|(_, origin)| origin).collect()
    }
}
