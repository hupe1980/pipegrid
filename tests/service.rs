//! Consumer service at fixed plant settings.
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind, ServiceStatus};

fn pair() -> Network {
    let mut net = Network::new();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(70.)));
    for (temp, dp) in [(71., 1.9), (69., 2.3)] {
        let [a, b] = net.junctions();
        net.add(Pipe::new(s, a, m(0.), mm(80.)));
        net.add(Pipe::new(b, r, m(0.), mm(80.)));
        net.add(
            Consumer::with_temperature_drop(a, b, kw(100.), k(20.)).min_supply(celsius(temp)).min_dp(bar(dp)),
        );
    }
    net
}

#[test]
fn separate_minima_ties_and_failure_coverage() {
    let net = pair();
    let check = net.solve().unwrap().service().unwrap();
    let t = check.temperature.worst.unwrap();
    let p = check.pressure.worst.unwrap();
    assert_eq!((t.consumer.index(), p.consumer.index()), (0, 1));
    assert!((t.margin.0 + 1.).abs() < 1e-8);
    assert!((p.margin.bar() + 0.3).abs() < 1e-10);
    let batch = Batch::new(4).set(
        Kind::Consumer,
        "heat_kw",
        &[0, 1],
        vec![100., 100., 100., 100., 0., 0., -1., 100.],
    );
    let report = net.check_service(&batch, &Options::default()).unwrap();
    assert_eq!(report.status(), ServiceStatus::Incomplete);
    assert_eq!((report.failed, report.unconstrained), (1, 1));
    assert_eq!((report.met, report.violated), (0, 2));
    assert!(report.hours[3].is_err());
    for c in [report.temperature, report.pressure] {
        assert_eq!((c.checked, c.violated, c.worst), (2, 2, Some(0)));
    }
}

#[test]
fn profiled_targets_and_absent_checks() {
    let net = pair();
    let batch = Batch::new(2).set(Kind::Consumer, "min_supply_c", &[1], vec![60., 80.]);
    let report = net.check_service(&batch, &Options::default()).unwrap();
    assert_eq!(report.status(), ServiceStatus::Violated);
    assert_eq!(report.temperature.worst, Some(1));
    assert_eq!(report.hours[1].as_ref().unwrap().temperature.worst.unwrap().consumer.index(), 1);
    let idle = Batch::new(1).set(Kind::Consumer, "heat_kw", &[0, 1], vec![0., 0.]);
    assert_eq!(net.check_service(&idle, &Options::default()).unwrap().status(), ServiceStatus::Unconstrained);
    assert!(Network::with_fluid(Fluid::methane()).check_service(&batch, &Options::default()).is_err());
    assert!(net.check_service(&batch.keep(&[Kind::Pipe]), &Options::default()).is_err());
}

#[test]
fn equality_passes_and_ties_keep_the_first_station() {
    let mut net = pair();
    let solution = net.solve().unwrap();
    for (i, c) in net.consumers.iter_mut().enumerate() {
        let result = solution.consumer(ConsumerId::from_index(i)).unwrap();
        c.min_supply = Some(result.inlet_temperature);
        c.min_dp = Some(result.differential_pressure);
    }
    let report = net.check_service(&Batch::new(1), &Options::default()).unwrap();
    assert_eq!(report.status(), ServiceStatus::Met);
    let first = report.hours[0].as_ref().unwrap();
    assert_eq!(first.temperature.worst.unwrap().consumer.index(), 0);
    assert_eq!(first.pressure.worst.unwrap().consumer.index(), 0);
}

#[test]
fn each_scenario_has_one_outcome() {
    let batch = Batch::new(4).set(Kind::Plant, "supply_c", &[0], vec![72., 70., 72., 70.]).set(
        Kind::Plant,
        "lift_bar",
        &[0],
        vec![3., 3., 2., 2.],
    );
    let report = pair().check_service(&batch, &Options::default()).unwrap();
    assert_eq!((report.temperature.violated, report.pressure.violated), (2, 2));
    assert_eq!((report.met, report.violated), (1, 3));
    assert_eq!(report.status(), ServiceStatus::Violated);
}

#[test]
fn aggregate_existing_service_results() {
    let service = pair().solve().unwrap().service().unwrap();
    let report = pipegrid::ServiceReport::from_hours(vec![Ok(service)]);
    assert_eq!(report.violated, 1);
    assert_eq!(report.pressure.worst, Some(0));
    assert_eq!(report.hours[0].as_ref().unwrap(), &service);
    let empty = pipegrid::ServiceReport::from_hours(Vec::new());
    assert_eq!(empty.status(), ServiceStatus::Unconstrained);
}

/// Warm enough, but only with a pump of its own: not served.
#[test]
fn a_negative_differential_pressure_is_no_service() {
    let mut net = Network::new();
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(12.0), bar(0.5), celsius(70.0)));
    net.add(Pipe::new(s, a, m(1000.0), mm(50.0)));
    net.add(Pipe::new(b, r, m(1000.0), mm(50.0)));
    let c = net.add(Consumer::with_return_temperature(a, b, kw(200.0), celsius(40.0)));
    net.consumers[c.index()].min_supply = Some(celsius(60.0));
    let sol = net.solve().unwrap();
    assert!(sol.consumer(c).unwrap().differential_pressure.0 < 0.0);
    let service = sol.service().unwrap();
    assert_eq!(
        (service.temperature.violated, service.pressure.checked, service.pressure.violated),
        (0, 1, 1)
    );
    let search = pipegrid::SupplySearch::new(celsius(55.0), celsius(95.0));
    // Hotter water needs less flow and with it less pressure.
    let curve = net.lowest_supply(&Batch::new(1), &search, &pipegrid::Options::default()).unwrap();
    if let Some(supply) = curve.supply(0) {
        assert!(supply > celsius(60.5), "{supply:?}");
    }
}
