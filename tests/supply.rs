//! The lowest supply temperature: every answer serves every station and one tolerance less
//! does not; raised requirements never lower it; hours that cannot be served say why.
// Test inputs and references may use the platform's functions; the crate does not.
#![allow(clippy::disallowed_methods)]

use pipegrid::prelude::*;
use pipegrid::{Batch, Kind, SetBy, SupplyCurve, SupplySearch};

const TOL: f64 = 0.01;

/// A radial line: plant, three stations needing 55, 60 and 65 °C, the farthest the
/// most demanding.
fn line(needs: [f64; 3]) -> Network {
    let mut net = Network::new();
    let s: [_; 4] = net.junctions();
    let r: [_; 4] = net.junctions();
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(90.0)));
    let pipe = |a, b| Pipe::new(a, b, m(600.0), mm(80.0)).heat_loss(w_per_mk(0.3));
    for (i, need) in needs.into_iter().enumerate() {
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(
            Consumer::with_temperature_drop(s[i + 1], r[i + 1], kw(120.0), k(25.0)).min_supply(celsius(need)),
        );
    }
    net
}

/// `n` hours of demand for the three stations, low enough at night that losses matter.
fn hours(n: usize) -> Batch {
    let demand: Vec<f64> = (0..n)
        .flat_map(|h| (0..3).map(move |c| 100.0 + 50.0 * ((h as f64) / 5.0 + f64::from(c)).sin()))
        .collect();
    Batch::new(n).set(Kind::Consumer, "heat_kw", &[0, 1, 2], demand)
}

fn search() -> SupplySearch {
    SupplySearch::new(celsius(50.0), celsius(95.0))
}

fn run(net: &Network, batch: &Batch, search: &SupplySearch) -> SupplyCurve {
    net.lowest_supply(batch, search, &Options::default()).unwrap()
}

/// Every answer serves every station that draws heat; one tolerance lower the named station
/// is not served (or the answer is the floor).
fn check_closed(net: &Network, batch: &Batch, curve: &SupplyCurve) {
    let tol = curve.search().tolerance.0;
    for k in 0..curve.len() {
        let Some(Ok(point)) = curve.point(k) else { continue };
        let scenario = batch.network(net, k).unwrap();
        let at = |t: f64| {
            let mut n = scenario.clone();
            for p in &mut n.plants {
                p.supply_temperature = Kelvin(t);
            }
            n.solve().ok()
        };
        let served = |s: &Solution| {
            scenario.consumers.iter().enumerate().all(|(i, c)| {
                s.consumer(ConsumerId::from_index(i)).is_none_or(|r| {
                    r.heat.0 <= 0.0
                        || (c.min_supply.is_none_or(|t| r.inlet_temperature.0 >= t.0)
                            && c.min_dp.is_none_or(|p| r.differential_pressure.0 >= p.0))
                })
            })
        };
        let s = at(point.supply.0).unwrap();
        assert!(served(&s), "hour {k}: {} not served", point.supply.celsius());
        assert_eq!(curve.solution(k).unwrap().summary(), &point.summary, "hour {k}");
        match point.set_by {
            SetBy::Floor => assert_eq!(point.supply, curve.search().floor, "hour {k}"),
            SetBy::Infeasible(_) => assert!(at(point.supply.0 - tol).is_none()),
            SetBy::Supply(c) => {
                let below = at(point.supply.0 - tol);
                let need = scenario.consumers[c.index()].min_supply.unwrap().0;
                let got =
                    below.as_ref().map_or(f64::NEG_INFINITY, |b| b.consumer(c).unwrap().inlet_temperature.0);
                // Within the solver's temperature tolerance: a warm and a cold start may differ there.
                assert!(got < need + 1e-3, "hour {k}: {c:?} still served a tolerance lower ({got} ≥ {need})");
            }
            SetBy::DifferentialPressure(c) => {
                let below = at(point.supply.0 - tol).unwrap();
                let need = scenario.consumers[c.index()].min_dp.unwrap().0;
                assert!(below.consumer(c).unwrap().differential_pressure.0 < need, "hour {k}");
            }
        }
    }
}

#[test]
fn every_answer_serves_and_a_tolerance_less_does_not() {
    let net = line([55.0, 60.0, 65.0]);
    let batch = hours(96);
    let curve = run(&net, &batch, &search());
    assert_eq!(curve.failed(), 0);
    check_closed(&net, &batch, &curve);
    // The farthest, most demanding station sets every hour, and it takes few solves.
    let solves: u32 = curve.points().iter().map(|p| p.as_ref().unwrap().solves).sum();
    for p in curve.points() {
        let p = p.as_ref().unwrap();
        assert_eq!(p.set_by, SetBy::Supply(ConsumerId::from_index(2)));
        assert!(p.supply.celsius() > 65.0 && p.supply.celsius() < 75.0);
    }
    assert!(f64::from(solves) / 96.0 <= 6.0, "{} solves per hour", f64::from(solves) / 96.0);
}

#[test]
fn raising_a_requirement_never_lowers_the_curve() {
    let batch = hours(48);
    let before = run(&line([55.0, 64.0, 65.0]), &batch, &search());
    let after = run(&line([55.0, 69.0, 65.0]), &batch, &search());
    let mut rose = 0;
    for k in 0..48 {
        let (b, a) = (before.supply(k).unwrap(), after.supply(k).unwrap());
        assert!(a.0 >= b.0 - TOL, "hour {k}");
        if let Some(Ok(p)) = after.point(k) {
            if p.set_by == SetBy::Supply(ConsumerId::from_index(1)) {
                assert!(a.0 > b.0, "hour {k}");
                rose += 1;
            }
        }
    }
    assert!(rose > 0, "the middle station sets some hours");
}

#[test]
fn stations_without_demand_or_out_of_service_impose_nothing() {
    let net = line([55.0, 60.0, 80.0]);
    // The 80 °C station draws nothing in even hours, and is out of service in hour 1.
    let demand: Vec<f64> = (0..6).map(|h| if h % 2 == 0 { 0.0 } else { 100.0 }).collect();
    let flag: Vec<f64> = (0..6).map(|h| if h == 1 { 0.0 } else { 1.0 }).collect();
    let batch = Batch::new(6).set(Kind::Consumer, "heat_kw", &[2], demand).set(
        Kind::Consumer,
        "in_service",
        &[2],
        flag,
    );
    let curve = run(&net, &batch, &search());
    for k in 0..6 {
        let p = curve.point(k).unwrap().as_ref().unwrap();
        if k % 2 == 0 || k == 1 {
            assert!(p.supply.celsius() < 70.0, "hour {k}: {}", p.supply.celsius());
            assert_ne!(p.set_by, SetBy::Supply(ConsumerId::from_index(2)));
        } else {
            assert_eq!(p.set_by, SetBy::Supply(ConsumerId::from_index(2)));
        }
    }
    check_closed(&net, &batch, &curve);
}

#[test]
fn requirements_met_at_the_floor_give_the_floor() {
    let net = line([40.0, 40.0, 40.0]);
    let curve = run(&net, &Batch::new(2), &search());
    for p in curve.points() {
        let p = p.as_ref().unwrap();
        assert_eq!((p.supply, p.set_by), (celsius(50.0), SetBy::Floor));
    }
    // No requirement at all: the floor too, in one solve.
    let mut free = line([40.0, 40.0, 40.0]);
    for c in &mut free.consumers {
        c.min_supply = None;
    }
    let p = *run(&free, &Batch::new(1), &search()).point(0).unwrap().as_ref().unwrap();
    assert_eq!((p.supply, p.set_by, p.solves), (celsius(50.0), SetBy::Floor, 1));
}

/// A single pipe to a station of fixed flow: `T_in = T_a + (T_s − T_a)·e^(−UL/(ṁ·c_p))`, so the
/// lowest supply is `T_a + (T_req − T_a)·e^(UL/(ṁ·c_p))`.
#[test]
fn a_single_pipe_against_the_closed_form() {
    let (l, u, mdot, req) = (2000.0, 0.4, 0.5, celsius(60.0).0);
    let mut net = Network::new();
    let [s, r, a, b] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(90.0)));
    net.add(Pipe::new(s, a, m(l), mm(60.0)).heat_loss(w_per_mk(u)));
    net.add(Pipe::new(b, r, m(100.0), mm(60.0)));
    net.add(Consumer::with_mass_flow(a, b, kw(50.0), kg_per_s(mdot)).min_supply(Kelvin(req)));
    let water = Fluid::water();
    let ta = net.ambient.0;
    let mut exact = req;
    for _ in 0..20 {
        exact = ta + (req - ta) * (u * l / (mdot * water.heat_capacity(Kelvin(exact)))).exp();
    }
    let p = *run(&net, &Batch::new(1), &search()).point(0).unwrap().as_ref().unwrap();
    assert!(p.supply.0 >= exact - 1e-3 && p.supply.0 <= exact + TOL + 1e-3, "{} vs {}", p.supply.0, exact);
}

#[test]
fn a_meshed_ring_is_closed_too() {
    let mut net = Network::new();
    let s: [_; 5] = net.junctions();
    let r: [_; 5] = net.junctions();
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    let pipe = |a, b| Pipe::new(a, b, m(400.0), mm(80.0)).heat_loss(w_per_mk(0.3));
    for i in 0..4 {
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        let need = [58.0, 62.0, 60.0, 57.0][i];
        net.add(
            Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(150.0), celsius(40.0))
                .min_supply(celsius(need)),
        );
    }
    net.add(pipe(s[4], s[0]));
    net.add(pipe(r[0], r[4]));
    let demand: Vec<f64> = (0..40_u32)
        .flat_map(|h| (0..4).map(move |c| 60.0 + 50.0 * (f64::from(h) / 3.0 + f64::from(c)).cos()))
        .collect();
    let batch = Batch::new(40).set(Kind::Consumer, "heat_kw", &[0, 1, 2, 3], demand);
    let curve = run(&net, &batch, &search());
    assert_eq!(curve.failed(), 0);
    check_closed(&net, &batch, &curve);
}

#[test]
fn hours_beyond_the_ceiling_name_the_station() {
    let net = line([55.0, 60.0, 90.0]);
    let demand: Vec<f64> = (0..4).map(|h| if h == 2 { 0.0 } else { 100.0 }).collect();
    let batch = Batch::new(4).set(Kind::Consumer, "heat_kw", &[2], demand);
    let curve = run(&net, &batch, &SupplySearch::new(celsius(50.0), celsius(85.0)));
    assert_eq!(curve.failed(), 3);
    assert!(curve.point(2).unwrap().is_ok());
    let e = curve.error(0).unwrap().to_string();
    assert!(e.contains("consumer 2") && e.contains("90.00 °C") && e.contains("85.00 °C"), "{e}");
    // Reachable at the ceiling's temperature, but not through the losses.
    let curve =
        run(&line([55.0, 60.0, 84.9]), &Batch::new(1), &SupplySearch::new(celsius(50.0), celsius(85.0)));
    let e = curve.error(0).unwrap().to_string();
    assert!(
        e.contains("consumer 2") && e.contains("the supply reaching it is") && e.contains("84.90 °C"),
        "{e}"
    );
}

/// A station with return-temperature control draws more water at a lower supply, so its
/// differential pressure needs a hotter supply than its temperature does.
#[test]
fn a_differential_pressure_can_set_the_supply() {
    let mut net = Network::new();
    let [s, r, a, b] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(1.5), celsius(90.0)));
    net.add(Pipe::new(s, a, m(1500.0), mm(65.0)).heat_loss(w_per_mk(0.2)));
    net.add(Pipe::new(b, r, m(1500.0), mm(65.0)));
    let home = net.add(
        Consumer::with_return_temperature(a, b, kw(250.0), celsius(40.0))
            .min_supply(celsius(55.0))
            .min_dp(bar(0.5)),
    );
    let batch = Batch::new(1);
    let curve = run(&net, &batch, &search());
    let p = *curve.point(0).unwrap().as_ref().unwrap();
    assert_eq!(p.set_by, SetBy::DifferentialPressure(home), "{p:?}");
    check_closed(&net, &batch, &curve);
    // Out of reach even at the ceiling: both pressures in the error.
    net.consumers[0].min_dp = Some(bar(1.5));
    let e = run(&net, &batch, &search()).error(0).unwrap().to_string();
    assert!(e.contains("differential pressure") && e.contains("1.500 bar"), "{e}");
}

#[test]
fn settings_problems_come_together_before_solving() {
    let net = line([55.0, 60.0, 65.0]);
    let bad = SupplySearch::new(celsius(90.0), celsius(80.0)).tolerance(KelvinDelta(1e-9)).plants(&[
        PlantId::from_index(0),
        PlantId::from_index(0),
        PlantId::from_index(7),
    ]);
    let e = net.lowest_supply(&Batch::new(1), &bad, &Options::default()).unwrap_err();
    let Error::Invalid(problems) = &e else { panic!("{e}") };
    let fields: Vec<&str> = problems.iter().map(|p| p.field).collect();
    assert_eq!(fields, ["ceiling_c", "tolerance_k", "plants", "plants"], "{e}");
    let wide = SupplySearch::new(celsius(0.0), Kelvin(celsius(0.0).0 + 1001.0));
    assert!(net.lowest_supply(&Batch::new(1), &wide, &Options::default()).is_err());
    let gas = Network::with_fluid(Fluid::methane());
    assert!(matches!(
        gas.lowest_supply(&Batch::new(1), &search(), &Options::default()),
        Err(Error::Unsupported { .. })
    ));
}

#[test]
fn an_hour_without_a_plant_says_so_and_a_plain_solve_ignores_requirements() {
    let net = line([55.0, 60.0, 99.0]);
    net.solve().unwrap();
    let batch = Batch::new(2).set(Kind::Plant, "in_service", &[0], vec![1.0, 0.0]);
    let curve = run(&line([55.0, 60.0, 65.0]), &batch, &search());
    assert!(curve.point(0).unwrap().is_ok());
    let e = curve.error(1).unwrap().to_string();
    assert!(e.contains("no plant") || e.contains("unsupplied") || e.contains("pressure reference"), "{e}");
}

#[test]
fn wild_values_never_panic() {
    let net = line([55.0, 60.0, 65.0]);
    let wild = [f64::INFINITY, f64::NEG_INFINITY, -1e300, 1e300, 0.0, -0.0, f64::MIN_POSITIVE, 70.0];
    let n = wild.len() * wild.len();
    let mut supply = Vec::new();
    let mut dp = Vec::new();
    for a in wild {
        for b in wild {
            supply.extend([a, b, 60.0]);
            dp.extend([b, a, 0.1]);
        }
    }
    let batch = Batch::new(n)
        .set(Kind::Consumer, "min_supply_c", &[0, 1, 2], supply)
        .set(Kind::Consumer, "min_dp_bar", &[0, 1, 2], dp)
        .threads(4);
    let curve = run(&net, &batch, &search());
    assert_eq!(curve.len(), n);
    assert!(curve.failed() > 0 && curve.failed() < n);
}

#[test]
fn threads_do_not_change_a_bit() {
    let net = line([55.0, 60.0, 65.0]);
    let curves: Vec<SupplyCurve> =
        [1, 3, 8].iter().map(|&t| run(&net, &hours(200).threads(t), &search())).collect();
    for c in &curves[1..] {
        assert_eq!(c.points(), curves[0].points());
    }
}

#[test]
fn requirements_round_trip_through_json() {
    let net = line([55.0, 60.0, 65.0]);
    let mut net2 = net.clone();
    net2.consumers[0].min_dp = Some(bar(0.4));
    let back = Network::from_json(&net2.to_json()).unwrap();
    assert_eq!(back.consumers[0].min_supply, net2.consumers[0].min_supply);
    assert!((back.consumers[0].min_dp.unwrap().0 - 0.4e5).abs() < 1e-9);
    assert!(net2.to_json().contains("\"min_supply_c\""));
}

#[test]
fn ambient_gain_and_idle_circulation_do_not_exclude_a_served_floor() {
    for (ambient, idle) in [(80., false), (20., false), (10., true)] {
        let mut net = Network::new();
        let [s, a, b, r] = net.junctions();
        net.add(Plant::with_lift(r, s, bar(6.), bar(3.), celsius(50.)));
        net.add(Pipe::new(s, a, m(1000.), mm(80.)).heat_loss(w_per_mk(1.)).ambient(celsius(ambient)));
        net.add(Pipe::new(b, r, m(1000.), mm(80.)));
        let c = if idle {
            Consumer::with_mass_flow(a, b, kw(0.), kg_per_s(0.25))
        } else {
            Consumer::with_temperature_drop(a, b, kw(25.), k(25.))
        };
        let id = net.add(c.min_supply(celsius(60.)));
        let inlet = net.solve().unwrap().consumer(id).unwrap().inlet_temperature;
        let curve = run(&net, &Batch::new(1), &SupplySearch::new(celsius(50.), celsius(55.)));
        if idle || inlet >= celsius(60.) {
            assert_eq!(curve.supply(0), Some(celsius(50.)));
        } else {
            assert!(curve.error(0).unwrap().to_string().contains("32.87"));
        }
    }
}

/// A return line warmer than the floor: the pressure drop explodes on the way down, long before
/// the station's inlet meets its fixed return temperature. The search goes round it.
#[test]
fn trials_the_network_cannot_carry_are_not_served() {
    let mut net = Network::new();
    let [s, a, b, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.0), bar(2.0), celsius(80.0)));
    net.add(Pipe::new(s, a, m(800.0), mm(80.0)).heat_loss(w_per_mk(0.25)));
    net.add(Pipe::new(b, r, m(800.0), mm(80.0)).heat_loss(w_per_mk(0.25)));
    net.add(Consumer::with_return_temperature(a, b, kw(200.0), celsius(42.0)).min_dp(bar(0.3)));
    let expected = run(&net, &Batch::new(1), &SupplySearch::new(celsius(52.0), celsius(95.0))).supply(0);
    assert!((expected.unwrap().celsius() - 53.53).abs() < 0.02, "{expected:?}");
    for floor in [45.0, 48.0, 50.0] {
        let curve = run(&net, &Batch::new(1), &SupplySearch::new(celsius(floor), celsius(95.0)));
        assert!((curve.supply(0).unwrap().0 - expected.unwrap().0).abs() <= TOL, "floor {floor}");
        check_closed(&net, &Batch::new(1), &curve);
    }
}

/// Without requirements the lowest temperature is the one the network can work at.
#[test]
fn a_floor_that_cannot_work_is_searched_from() {
    let mut net = line([60.; 3]);
    for c in &mut net.consumers {
        c.min_supply = None;
        c.control = pipegrid::ConsumerControl::ReturnTemperature(celsius(55.));
    }
    let curve = run(&net, &Batch::new(1), &search());
    let point = curve.point(0).unwrap().as_ref().unwrap();
    assert!(point.supply.celsius() > 55.0 && matches!(point.set_by, SetBy::Infeasible(_)), "{point:?}");
    check_closed(&net, &Batch::new(1), &curve);
}

#[test]
fn a_profile_of_the_searched_temperature_is_refused() {
    let net = line([55., 60., 65.]);
    let batch = Batch::new(2).set(Kind::Plant, "supply_c", &[0], vec![80.0, 90.0]);
    let err = net.lowest_supply(&batch, &search(), &Options::default()).unwrap_err();
    assert!(err.to_string().contains("plant 0: `supply_c` has a profile"), "{err}");
}

#[test]
fn indexed_failure_and_narrow_interval() {
    let net = line([55., 60., 65.]);
    let mut req = vec![65.; 129];
    req[64] = 120.;
    let batch = Batch::new(129).set(Kind::Consumer, "min_supply_c", &[2], req);
    let one = run(&net, &batch.clone().threads(1), &search());
    let three = run(&net, &batch.threads(3), &search());
    assert_eq!(one.failed(), 1);
    assert!(one.error(64).is_some());
    assert_eq!(format!("{:?}", one.points()), format!("{:?}", three.points()));
    assert!(one.points().iter().flatten().all(|p| p.solves <= pipegrid::MAX_SOLVES));
    let narrow = SupplySearch::new(celsius(80.), celsius(80.001));
    assert_eq!(run(&net, &Batch::new(1), &narrow).supply(0), Some(celsius(80.)));
}

#[test]
fn independent_search_has_no_previous_hint() {
    let net = line([55., 60., 65.]);
    let cases = hours(66).independent().threads(4);
    let curve = run(&net, &cases, &search());
    for k in [0, 1, 21, 63, 64, 65] {
        let single = run(&cases.network(&net, k).unwrap(), &Batch::new(1), &search());
        assert_eq!(curve.point(k), single.point(0));
        assert_eq!(curve.solution(k).unwrap().summary(), single.solution(0).unwrap().summary());
    }
}

#[test]
fn return_limit_is_not_a_temperature_target() {
    let mut net = Network::new();
    let [s, r] = net.junctions();
    net.add(Plant::with_lift(r, s, bar(6.), bar(3.), celsius(80.)));
    let home = net.add(Consumer::with_return_temperature(s, r, kw(1.), celsius(55.)).min_dp(bar(1.)));
    let curve = run(&net, &Batch::new(1), &search());
    let point = curve.point(0).unwrap().as_ref().unwrap();
    assert_eq!(point.set_by, SetBy::Infeasible(Some(home)));
    assert_eq!(point.service.temperature.checked, 0);
    assert_eq!(point.service.pressure.worst.unwrap().margin, bar(2.));
    assert_eq!(point.service, curve.solution(0).unwrap().service().unwrap());
}

#[test]
fn service_matches_accepted_replay() {
    let mut net = line([55., 60., 65.]);
    net.consumers[0].min_dp = Some(bar(1.));
    assert_eq!(
        run(&net, &Batch::new(0), &search()).service().status(),
        pipegrid::ServiceStatus::Unconstrained
    );
    for batch in [hours(66), hours(66).independent()] {
        let curve = run(&net, &batch, &search());
        let report = curve.service();
        assert_eq!(report.status(), pipegrid::ServiceStatus::Met);
        assert_eq!(report.pressure.checked, 66);
        assert_eq!(report.temperature.checked, 66);
        for k in [0, 1, 63, 64, 65] {
            let at = curve.solution(k).unwrap().service().unwrap();
            assert_eq!(report.hours[k].as_ref().unwrap(), &at);
            assert_eq!(curve.point(k).unwrap().as_ref().unwrap().service, at);
        }
    }
}

/// A ceiling at which the water boils does not hide the settings below it, whatever hour came
/// before; and where the consumers need more than that, the error says so.
#[test]
fn a_boiling_ceiling_is_searched_from_below() {
    let mut net = Network::new();
    let [s0, s1, r1, r0] = net.junctions();
    net.add(Plant::with_lift(r0, s0, bar(2.0), bar(1.8), celsius(80.0)));
    net.add(Pipe::new(s0, s1, m(500.0), mm(80.0)).heat_loss(w_per_mk(0.3)));
    net.add(Pipe::new(r1, r0, m(500.0), mm(80.0)).heat_loss(w_per_mk(0.3)));
    net.add(Consumer::with_temperature_drop(s1, r1, kw(200.0), k(25.0)).min_supply(celsius(60.0)));
    let answer = |net: &Network, floor: f64, ceiling: f64| {
        let search = SupplySearch::new(celsius(floor), celsius(ceiling));
        net.lowest_supply(&Batch::new(3), &search, &Options::default()).unwrap()
    };
    let low = answer(&net, 50.0, 90.0);
    for (a, b) in low.points().iter().zip(answer(&net, 50.0, 145.0).points()) {
        let (a, b) = (a.as_ref().unwrap(), b.as_ref().unwrap());
        assert!((a.supply.0 - b.supply.0).abs() <= TOL, "{a:?} {b:?}");
    }
    let floor = answer(&net, 79.0, 145.0);
    assert_eq!(floor.points()[0].as_ref().unwrap().set_by, SetBy::Floor);
    net.consumers[0].min_supply = Some(celsius(140.0));
    let e = answer(&net, 50.0, 145.0).points()[0].as_ref().unwrap_err().to_string();
    assert!(e.contains("boil"), "{e}");
}
