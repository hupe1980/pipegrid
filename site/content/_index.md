+++
title = "pipegrid"
template = "index.html"

[extra]
example = '''
```rust
use pipegrid::prelude::*;

fn main() -> Result<(), Error> {
    let mut net = Network::new();
    let s: [_; 3] = net.junctions(); // supply line
    let r: [_; 3] = net.junctions(); // return line
    net.add(Plant::with_lift(r[0], s[0], bar(6.0), bar(3.0), celsius(80.0)));
    for i in 0..2 {
        let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0)).heat_loss(w_per_mk(0.25));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        net.add(Consumer::with_return_temperature(s[i + 1], r[i + 1], kw(200.0), celsius(45.0)));
    }
    let sol = net.solve()?;
    println!("{:.1} kW lost", sol.summary().heat_loss.kw());
    Ok(())
}
```
'''

[[extra.stats]]
label = "Reference cases"
value = "54 networks"
text = "Heat, water and gas examples from pandapipes"

[[extra.stats]]
label = "Heat comparison"
value = "6 submissions"
text = "Steady-state results from DESTEST Network_0"

[[extra.stats]]
label = "Time series"
value = "35,040 steps"
text = "A year of quarter-hours in the Schutterwald test"

[[extra.stats]]
label = "Service targets"
value = "K and bar"
text = "Separate temperature and differential pressure margins"

[[extra.features]]
title = "Check a heat schedule"
text = "Export the lowest margins, limiting consumers and UTC hours from an annual CSV as JSON."
link = "@/docs/service.md"

[[extra.features]]
title = "Find the lowest supply temperature"
text = "Find the limiting consumer and see the temperature and pressure margins at each hourly setting."
link = "@/docs/supply-temperature.md"

[[extra.features]]
title = "Run a year of scenarios"
text = "Scale consumer loads with one hourly profile, estimate memory and inspect individual scenarios."
link = "@/docs/time-series.md"

[[extra.features]]
title = "Model gas distribution"
text = "Calculate gauge pressure, velocity and normal volume flow for methane, hydrogen or a custom gas."
link = "@/docs/gas.md"

[[extra.features]]
title = "Import pandapipes networks"
text = "Load supported JSON files or Python network objects and check component coverage."
link = "@/docs/pandapipes.md"

[[extra.features]]
title = "Use Python and NumPy"
text = "Find the worst hour without copying a year of margins. Read it in NumPy, pandas or Polars."
link = "@/docs/python.md"

[[extra.faq]]
q = "What does pipegrid calculate?"
a = "It solves steady-state flow in radial and meshed pipe networks. Heat results include supply and return temperatures, pipe losses, heat balance and differential pressure at consumers."

[[extra.faq]]
q = "How do I check an existing plant schedule?"
a = "Pass hourly settings to check_service. It counts each hour below target once and reports failed solves separately."

[[extra.faq]]
q = "Can one hourly profile scale different consumer loads?"
a = "Yes. A heat_factor of 0.5 halves each selected consumer’s base demand. Loads of 200 and 150 kW become 100 and 75 kW."

[[extra.faq]]
q = "How is the minimum supply temperature calculated?"
a = "lowest_supply searches between two temperatures with a default tolerance of 0.01 K. It assumes that increasing supply preserves service."

[[extra.faq]]
q = "Can I inspect a single hour without running the solver again?"
a = "Yes. In Python, year.summary_at(k) reads one stored batch summary. For a supply search, curve.point(k) gives the answer and curve.service(k) gives the margins."

[[extra.faq]]
q = "Which gases does pipegrid support?"
a = "Choose methane, hydrogen or a custom gas. Flow is isothermal. The virial model supports pressures up to 30 bar absolute."

[[extra.faq]]
q = "Does a time series model heat transport delays?"
a = "No. Each hour is a separate steady state. A warm start speeds up the calculation without modelling travel time or heat storage."

[[extra.faq]]
q = "What happens if the solver cannot converge?"
a = "A convergence error identifies the stage, iteration count and residual. In a batch, other scenarios can still succeed."

+++
