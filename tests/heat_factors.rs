//! Relative heat profiles preserve each consumer's base demand.
use pipegrid::prelude::*;
use pipegrid::{Batch, Kind};

fn network() -> Network {
    let mut net = Network::new();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(2.), celsius(70.)));
    for power in [200., 150.] {
        net.add(Consumer::with_temperature_drop(s, r, kw(power), k(20.)).min_supply(celsius(65.)));
    }
    net
}

#[test]
fn shared_factors_start_from_base() {
    let net = network();
    let batch = Batch::new(4).broadcast(Kind::Consumer, "heat_factor", &[1, 0], vec![0.5, 2., f64::NAN, 0.]);
    let result = net.solve_batch(&batch, &Options::default()).unwrap();
    for (i, expected) in [175., 700., 350., 0.].into_iter().enumerate() {
        assert_eq!(result.summary(i).unwrap().consumer_heat, kw(expected));
        assert_eq!(result.solution(i).unwrap().summary().consumer_heat, kw(expected));
    }
    let report = net.check_service(&batch, &Options::default()).unwrap();
    assert_eq!((report.met, report.unconstrained), (3, 1));
    let year = Batch::new(8760).broadcast(Kind::Consumer, "heat_factor", &[0, 1], vec![0.5; 8760]);
    assert_eq!(std::mem::size_of_val(year.profiles()[0].values.as_slice()), 70080);
}

#[test]
fn overrides_are_disjoint_by_id_and_scenario() {
    let net = network();
    let batch = Batch::new(2).set(Kind::Consumer, "heat_factor", &[1, 0], vec![0.5, 2., 1., f64::NAN]).set(
        Kind::Consumer,
        "heat_kw",
        &[0],
        vec![f64::NAN, 42.],
    );
    let first = batch.network(&net, 0).unwrap();
    assert_eq!(first.consumers[0].demand, kw(400.));
    assert_eq!(first.consumers[1].demand, kw(75.));
    assert_eq!(batch.network(&net, 1).unwrap().consumers[0].demand, kw(42.));
    assert_eq!(net.consumers[0].demand, kw(200.));
}

#[test]
fn invalid_base_and_overflow_never_pass() {
    let mut net = network();
    let batch = Batch::new(2).broadcast(Kind::Consumer, "heat_factor", &[0], vec![0., f64::MAX]);
    let study = net.check_service(&batch, &Options::default()).unwrap();
    assert!(study.hours[0].is_ok() && study.hours[1].is_err());
    net.consumers[0].demand = kw(-1.);
    assert!(net.check_service(&batch, &Options::default()).unwrap().hours[0].is_err());
}
