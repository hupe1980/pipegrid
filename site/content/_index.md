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
    let (pressure, lift) = (bar(6.0), bar(3.0));
    net.add(Plant::with_lift(r[0], s[0], pressure, lift, celsius(80.0)));
    for i in 0..2 {
        let pipe = |a, b| Pipe::new(a, b, m(250.0), mm(100.0));
        net.add(pipe(s[i], s[i + 1]));
        net.add(pipe(r[i + 1], r[i]));
        let (inlet, outlet) = (s[i + 1], r[i + 1]);
        net.add(Consumer::with_temperature_drop(inlet, outlet, kw(200.0), k(30.0)));
    }
    let sol = net.solve()?;
    println!("{:.2} kW to pump", sol.summary().pump_power.kw());
    Ok(())
}
```
'''

[[extra.stats]]
label = "Reference cases"
value = "55 networks"
text = "Heat, water and gas examples from pandapipes"

[[extra.stats]]
label = "Transport delays"
value = "0.05 K"
text = "Mean deviation from the DESTEST plug-flow week"

[[extra.stats]]
label = "Water networks"
value = "0.6 mm"
text = "Largest head deviation from EPANET 2.3.5 on its three examples, over a day"

[[extra.stats]]
label = "Gas mixtures"
value = "350 bar"
text = "GERG-2008 for 18 components, hydrogen included"

[[extra.features]]
title = "Check a heat schedule"
text = "Export the lowest margins, limiting consumers and UTC hours from an annual CSV as JSON."
link = "@/docs/service.md"

[[extra.features]]
title = "Draw the pressure diagram"
text = "Follow supply and return from the plant to any consumer and find the pipe that is too narrow."
link = "@/docs/pressure-diagram.md"

[[extra.features]]
title = "Find the lowest supply temperature"
text = "Find the limiting consumer and see the temperature and pressure margins at each hourly setting."
link = "@/docs/supply-temperature.md"

[[extra.features]]
title = "Run a year of scenarios"
text = "Scale consumer loads with one hourly profile, estimate memory and inspect individual scenarios."
link = "@/docs/time-series.md"

[[extra.features]]
title = "Follow the heat through the pipes"
text = "See when a change at the plant reaches each building, with heat loss, pipe walls and stored heat."
link = "@/docs/transport-delays.md"

[[extra.features]]
title = "Calibrate from a few sensors"
text = "Fit heat loss, roughness and demand to your readings, with a standard error for every factor."
link = "@/docs/calibration.md"

[[extra.features]]
title = "Inject hydrogen or biomethane"
text = "Get hydrogen fraction, calorific value and Wobbe index at every junction. Customers draw their demand in kW."
link = "@/docs/gas.md"

[[extra.features]]
title = "Simulate EPANET water networks"
text = "Run an INP file over a day, see leakage and the cost of pumping, change a pipe and save the file with its comments."
link = "@/docs/water.md"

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
a = "Pressures, flows and temperatures in radial and meshed district heating, gas and water networks, as steady states or over time. Heat results include pipe losses, heat balance and differential pressure at consumers."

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
q = "Can pipegrid run EPANET INP files?"
a = "Yes, in Rust and Python, without installing EPANET: tanks, pumps, every control valve, patterns, rules, emitters, leakage, pressure-driven demand, and the energy and cost of pumping. It agrees with EPANET 2.3.5 within 2 mm of head on EPANET's three examples. Water quality is not calculated."

[[extra.faq]]
q = "How do I calculate pump energy cost and leakage from an EPANET file?"
a = "Call simulate and read run.pumps for the hours, kWh, highest power and cost of each pump, and run.leaked_m3 for the water lost. Prices, tariffs, efficiency curves and leak areas come from the file or are set in code."

[[extra.faq]]
q = "How does pipegrid compare with pandapipes?"
a = "pipegrid loads pandapipes networks and is checked against pandapipes on 55 of them. It solves a water network of 2,559 junctions in 3 ms, pandapipes 0.19 in 23 ms on the same machine. It adds the lowest supply temperature, calibration from sensors and EPANET files; compressors and heat exchangers are left to pandapipes."

[[extra.faq]]
q = "Which gases does pipegrid support?"
a = "Natural gas, hydrogen and any blend of 18 components by mole fraction, up to 350 bar absolute with the GERG-2008 equation of state. Flow is isothermal at ground temperature."

[[extra.faq]]
q = "Can pipegrid mix gases inside a network?"
a = "Yes. Give a feed or source its own gas. In the steady state each junction holds the mixture of what flows in, with its calorific value and Wobbe index. It does not follow a gas hour by hour."

[[extra.faq]]
q = "How do I draw a pressure diagram of a district heating network?"
a = "Call route_to for a consumer’s inlet and route_from for its outlet. Both return distance and pressure from the plant, ready to plot."

[[extra.faq]]
q = "Can pipegrid simulate transport delays in district heating?"
a = "Yes. Give a batch a time step and temperature fronts travel with the water, cooling on the way. Without a time step each scenario is a separate steady state."

[[extra.faq]]
q = "How do I calibrate a district heating model with measurements?"
a = "Pass sensor readings and groups of pipes or consumers to calibrate. It fits one factor per group for heat loss, roughness or demand and reports its standard error. An error names a group that the sensors cannot tell from the others."

[[extra.faq]]
q = "What happens if the solver cannot converge?"
a = "A convergence error identifies the stage, iteration count and residual. In a batch, other scenarios can still succeed."

+++
