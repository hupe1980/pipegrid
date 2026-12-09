//! A small district-heating network: a plant, a supply and a return line, four consumers.
//!
//! `cargo run --example heat_ring`

use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    // Supply line s0…s4 and return line r0…r4; the plant sits between r0 and s0.
    let s: [_; 5] = net.junctions();
    let r: [_; 5] = net.junctions();
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)).named("plant"));
    for i in 0..4 {
        let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0)).heat_loss(w_per_mk(0.25));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        let demand = kw(150.0 + 50.0 * i as f64);
        net.add(Consumer::with_return_temperature(s[i + 1], r[i + 1], demand, celsius(45.0)));
    }
    let sol = net.solve()?;

    let sum = sol.summary();
    println!("plant heat      {:8.1} kW", sum.plant_heat.kw());
    println!("consumer heat   {:8.1} kW", sum.consumer_heat.kw());
    println!("heat loss       {:8.1} kW", sum.heat_loss.kw());
    println!("pump power      {:8.2} kW", sum.pump_power.kw());
    if let Some((c, dp)) = sum.worst_consumer {
        println!("worst point     consumer {} with {:.3} bar", c.index(), dp.bar());
    }
    println!("\n{}", sol.table(pipegrid::Kind::Consumer).to_csv());
    let report = sol.report();
    println!(
        "{} coupling and {} hydraulic iterations",
        report.coupling_iterations, report.hydraulic_iterations
    );
    Ok(())
}
