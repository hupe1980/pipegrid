//! Check the service delivered by fixed plant settings. For the role of differential
//! pressure at substations see Brange et al. (2017), Energy 137, §1. Targets are supplied
//! by the caller. A margin is defined here as the measured value less that target.

use crate::units::{Kelvin, KelvinDelta, Pascals};
use crate::{Consumer, ConsumerId, ElementRef, Error, Kind, Solution};

/// The consumer with the smallest margin for one requirement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Witness<T, D> {
    /// Index in the original network.
    pub consumer: ConsumerId,
    /// Delivered value.
    pub actual: T,
    /// Target in this scenario.
    pub required: T,
    /// Actual minus required. A negative margin is a violation.
    pub margin: D,
}

/// Coverage of a single requirement in one scenario.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ServiceCheck<T, D> {
    /// Active consumers drawing heat with this requirement.
    pub checked: usize,
    /// Checked consumers strictly below their requirement.
    pub violated: usize,
    /// Smallest margin, ties going to the first consumer.
    pub worst: Option<Witness<T, D>>,
}

impl<T, D: PartialOrd + Default> ServiceCheck<T, D> {
    fn observe(&mut self, w: Witness<T, D>) {
        self.checked += 1;
        self.violated += usize::from(w.margin < D::default());
        if self.worst.as_ref().is_none_or(|old| w.margin < old.margin) {
            self.worst = Some(w);
        }
    }
}

/// Service at the actual plant settings of one scenario.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Service {
    /// Inlet temperatures and margins in kelvin.
    pub temperature: ServiceCheck<Kelvin, KelvinDelta>,
    /// Differential pressures and margins in pascals. A consumer with a target for its supply only
    /// is checked against 0 Pa where its differential pressure is negative: it would need a pump.
    pub pressure: ServiceCheck<Pascals, Pascals>,
}

pub(crate) fn eligible(c: &Consumer) -> bool {
    c.in_service && c.demand.0 > 0. && (c.min_supply.is_some() || c.min_dp.is_some())
}

impl Solution {
    /// Check consumer targets without another solve. Equality meets a target.
    ///
    /// # Errors
    /// Gas networks are unsupported. Missing required readings are infeasible.
    pub fn service(&self) -> Result<Service, Error> {
        if self.network.fluid.is_gas() {
            return Err(Error::Unsupported { what: "consumer service in a gas network".into() });
        }
        let mut service = Service::default();
        for (i, c) in self.network.consumers.iter().enumerate().filter(|(_, c)| eligible(c)) {
            let consumer = ConsumerId(i);
            let missing = || Error::Infeasible {
                element: ElementRef::new(Kind::Consumer, i, c.name.as_deref()),
                message: "missing or non-finite service measurement".into(),
                fix: "check the supplied path and consumer settings".into(),
            };
            let r = self.consumer(consumer).ok_or_else(missing)?;
            if let Some(required) = c.min_supply {
                let actual = r.inlet_temperature;
                let margin = KelvinDelta(actual.0 - required.0);
                if !margin.0.is_finite() {
                    return Err(missing());
                }
                service.temperature.observe(Witness { consumer, actual, required, margin });
            }
            // Water does not flow against the pressure by itself: without a target the least is 0.
            let actual = r.differential_pressure;
            let required = c.min_dp.unwrap_or_default();
            let margin = actual - required;
            if !margin.0.is_finite() {
                return Err(missing());
            }
            if c.min_dp.is_some() || margin.0 < 0.0 {
                service.pressure.observe(Witness { consumer, actual, required, margin });
            }
        }
        Ok(service)
    }
}

/// Coverage and the critical scenario for a single type of requirement.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Coverage {
    /// Scenarios with at least one measured requirement.
    pub checked: usize,
    /// Scenarios with one or more negative margins.
    pub violated: usize,
    /// Index of the first scenario with the smallest margin.
    pub worst: Option<usize>,
}

/// Overall assessment. Failures take precedence over known violations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ServiceStatus {
    /// At least one scenario failed.
    Incomplete,
    /// All solves succeeded and at least one target was missed.
    Violated,
    /// All solves succeeded, with at least one check and no violations.
    Met,
    /// No scenario had an applicable requirement.
    Unconstrained,
}

/// Minimum margins in scenario order at fixed or searched plant settings.
#[derive(Debug, Clone)]
pub struct ServiceReport {
    /// Scenario measurements or the original failure.
    pub hours: Vec<Result<Service, Error>>,
    /// Temperature coverage.
    pub temperature: Coverage,
    /// Differential pressure coverage.
    pub pressure: Coverage,
    /// Scenarios with at least one target and no shortfalls.
    pub met: usize,
    /// Scenarios below at least one target, counted once each.
    pub violated: usize,
    /// Failed scenarios.
    pub failed: usize,
    /// Successful scenarios without targets.
    pub unconstrained: usize,
}

impl ServiceReport {
    /// Summarize existing service results in scenario order without solving again.
    /// Use the results of [`Solution::service`] or entries from [`Self::hours`].
    /// The first occurrence of a tied minimum wins. An empty study is unconstrained.
    #[must_use]
    pub fn from_hours(hours: Vec<Result<Service, Error>>) -> Self {
        let mut temperature = Coverage::default();
        let mut pressure = Coverage::default();
        let (mut min_t, mut min_p) = (f64::INFINITY, f64::INFINITY);
        let (mut met, mut violated, mut failed, mut unconstrained) = (0, 0, 0, 0);
        for (i, hour) in hours.iter().enumerate() {
            let Ok(service) = hour else {
                failed += 1;
                continue;
            };
            let t = service.temperature.worst.map(|w| w.margin.0);
            let p = service.pressure.worst.map(|w| w.margin.0);
            if let Some(value) = t {
                temperature.observe(i, value, &mut min_t);
            }
            if let Some(value) = p {
                pressure.observe(i, value, &mut min_p);
            }
            if t.is_none() && p.is_none() {
                unconstrained += 1;
            } else if service.temperature.violated > 0 || service.pressure.violated > 0 {
                violated += 1;
            } else {
                met += 1;
            }
        }
        Self { hours, temperature, pressure, met, violated, failed, unconstrained }
    }

    /// Whether the study is complete and the checked targets are met.
    #[must_use]
    pub fn status(&self) -> ServiceStatus {
        if self.failed > 0 {
            ServiceStatus::Incomplete
        } else if self.violated > 0 {
            ServiceStatus::Violated
        } else if self.met > 0 {
            ServiceStatus::Met
        } else {
            ServiceStatus::Unconstrained
        }
    }
}

impl Coverage {
    fn observe(&mut self, index: usize, margin: f64, min: &mut f64) {
        self.checked += 1;
        self.violated += usize::from(margin < 0.);
        if margin < *min {
            self.worst = Some(index);
            *min = margin;
        }
    }
}

impl crate::Network {
    /// Check consumer requirements over a batch without retaining full tables.
    /// Each scenario runs once with the same initialization policy as [`Self::solve_batch`].
    ///
    /// # Errors
    /// Invalid profiles, scenario limits, explicit table selection or gas networks.
    /// Individual solve failures remain in [`ServiceReport::hours`].
    pub fn check_service(
        &self,
        batch: &crate::Batch,
        options: &crate::Options,
    ) -> Result<ServiceReport, Error> {
        if self.fluid.is_gas() {
            return Err(Error::Unsupported { what: "consumer service in a gas network".into() });
        }
        if batch.selects_tables() {
            return Err(Error::Unsupported {
                what: "table selection in check_service, use solve_batch to retain tables".into(),
            });
        }
        let fields = batch.check(self)?;
        let (hours, _) = self.map_batch(batch, &fields, options, false, |_, s| s.service())?;
        Ok(ServiceReport::from_hours(hours))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::*;

    #[test]
    fn a_required_station_needs_a_measurement() {
        let mut net = Network::new();
        let [a, b] = net.junctions();
        net.add(Consumer::with_temperature_drop(a, b, kw(25.), k(20.)).min_supply(celsius(60.)));
        assert!(
            matches!(Solution::unsolved(&net).service(),Err(Error::Infeasible{element,..}) if element.kind==Kind::Consumer)
        );
    }
}
