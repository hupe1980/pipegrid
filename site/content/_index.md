+++
title = "pipegrid"
template = "index.html"

[extra]
example = '''
```rust
use pipegrid::prelude::*;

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
```
'''

[[extra.stats]]
label = "Checked against"
value = "54 networks"
text = "pandapipes' heat, water and gas examples with OpenModelica and STANET reference values"

[[extra.stats]]
label = "Agreement"
value = "4·10⁻⁵ bar"
text = "with pandapipes on turbulent networks of constant properties"

[[extra.stats]]
label = "2559 junctions"
value = "3 ms"
text = "per solve; pandapipes takes 19 ms on the same machine"

[[extra.stats]]
label = "Energy balance"
value = "10⁻¹¹"
text = "plant heat equals consumer heat plus pipe losses"

[[extra.features]]
title = "Hydraulics"
text = "Pressures and mass flows in radial and meshed networks: Darcy–Weisbach with Colebrook–White solved exactly, minor losses, valves, pumps, elevation. Flow direction is a result."
link = "@/docs/methods.md"

[[extra.features]]
title = "Temperatures and heat losses"
text = "Exact exponential cooling along every pipe, mixing at constant enthalpy, consumers by heat demand with a temperature drop, return temperature or mass flow."
link = "@/docs/methods.md"

[[extra.features]]
title = "Gas and hydrogen"
text = "Methane, hydrogen and natural-gas distribution networks up to 30 bar: isothermal flow in the squared pressure, real-gas compressibility checked against NIST, the weight of the gas column, normal volume flows."
link = "@/docs/gas.md"

[[extra.features]]
title = "A year in seconds"
text = "Every hour or quarter-hour of a year in one call: demand, temperature and switching profiles in, scenario × element arrays out, on every core. A failed hour is reported, never silently skipped."
link = "@/docs/time-series.md"

[[extra.features]]
title = "How low can the plant go?"
text = "The lowest supply temperature that still gives every consumer its required supply temperature and differential pressure, hour by hour over a year, and the consumer that sets it."
link = "@/docs/supply-temperature.md"

[[extra.features]]
title = "Converged, or an error that says why"
text = "Every problem of a network at once, with the element and a fix. A solve that misses its tolerance names the stage, the iteration and the residual."
link = "@/docs/getting-started.md"

[[extra.features]]
title = "Tables with units"
text = "Typed results per element, tables per element type with the unit in every column name, CSV, and a planner's summary: plant heat, losses, the worst consumer."
link = "@/docs/model.md"

[[extra.features]]
title = "Reads pandapipes"
text = "Load a pandapipes JSON file unchanged and solve it. Unsupported components are refused by name, never silently dropped."
link = "@/docs/pandapipes.md"

[[extra.features]]
title = "Python, NumPy, pandas"
text = "pip install pipegrid: the same solver with keyword arguments in their units, results as read-only NumPy arrays, one call to pandas or polars, an exception class per failure."
link = "@/docs/python.md"

[[extra.features]]
title = "Runs everywhere"
text = "Pure Rust without unsafe code or a C toolchain. The same bits on x86-64, ARM and WebAssembly, so a planning tool can solve networks in the browser and get the server's answer."
link = "@/docs/scope.md"

[[extra.faq]]
q = "What is pipegrid?"
a = "A Rust library with a Python package that computes the steady state of district-heating and gas networks: pressures, mass flows, velocities, temperatures, heat losses and the differential pressure at every consumer of a heat network, pressures and normal volume flows of methane, hydrogen and natural-gas networks, radial and meshed. It is an engine for planning tools, scripts and services, not a planning suite with a GUI."

[[extra.faq]]
q = "How do I calculate the pressure drop of a district-heating network in Rust?"
a = "Add pipegrid with cargo add pipegrid, build the network from junctions, pipes, a plant and consumers (or load it from JSON), call solve(), and read the pressure at each junction or the pressure drop of each pipe from the solution or its tables. The getting-started guide shows it in a dozen lines."

[[extra.faq]]
q = "How do I simulate a district-heating network in Python?"
a = "Install it with pip install pipegrid, build a pipegrid.Network with junctions, pipes, a plant and consumers (keyword arguments carry their units, such as length_m and heat_kw), or load a pipegrid or pandapipes file, call solve(), and read the tables as NumPy arrays or pandas and polars data frames. The results equal the Rust crate's bit for bit."

[[extra.faq]]
q = "How accurate is it?"
a = "On 54 example networks shipped with pandapipes, pipegrid agrees with pandapipes to 4·10⁻⁵ bar on turbulent heat and water networks with constant properties and to 1.2·10⁻⁴ bar on gas networks, and is never further from the OpenModelica and STANET reference values than pandapipes itself. The remaining differences have documented causes: laminar friction, the value of gravity and water properties. Gas compressibilities agree with NIST within 0.1 % for methane and 0.4 % for hydrogen."

[[extra.faq]]
q = "Is pipegrid an alternative to pandapipes?"
a = "For steady-state district heating and gas distribution, yes: it reads pandapipes JSON files and, in Python, pandapipes network objects, solves the same networks 4 to 24 times faster per solve, runs in the browser and reports failures precisely. pandapipes covers more (compressors, controllers, more components). pipegrid is an independent implementation, not a port, and is not affiliated with the pandapipes project."

[[extra.faq]]
q = "How do I simulate a district-heating network over a year?"
a = "Give solve_batch a profile per field, such as the heat demand of every consumer and the plant's supply temperature for each of the 8760 hours, and get every result as an array of hours × elements. It runs on every core and starts each hour from the one before: a year of quarter-hours of a 488-junction network takes 2 seconds. A failed hour is reported with its reason, and the results do not depend on the number of threads."

[[extra.faq]]
q = "How low can the supply temperature of a district-heating network be?"
a = "Give each consumer the supply temperature it needs at its inlet (min_supply_c) and optionally a minimum differential pressure (min_dp_bar), then call lowest_supply with the hours of a year. For every hour pipegrid finds the lowest plant supply temperature that serves every consumer, within 0.01 K, and names the consumer that sets it; an hour the plant's maximum cannot serve is an error naming the consumer. A year of hours of a 488-junction network takes about a second. Each hour is a steady state, so the curve is a planning bound, not a control schedule."

[[extra.faq]]
q = "How do I calculate a gas or hydrogen network?"
a = "Create the network with the fluid methane, hydrogen or a gas of your own (molar mass, viscosity and, for a real gas, critical constants), add a feed with the station's pressure, pipes and offtakes as sinks, and solve. You get the pressure at every junction and the mass flow, normal volume flow, velocity and pressure drop of every pipe. The flow is isothermal at the ground temperature, the compressibility follows the virial equation and is checked against NIST, and a pressure below vacuum or above the model's 30 bar is an error naming the junction."

[[extra.faq]]
q = "What happens when a network cannot be solved?"
a = "You get one error that says why: every problem of an invalid network at once with the element and a fix, the part of the network without supply, the physical impossibility (such as a return temperature above the supply), or the stage, iteration and residual where the solve stopped. A result is never a best effort."

[[extra.faq]]
q = "Which methods does it use?"
a = "The Global Gradient Algorithm (Todini and Pilati) with an exact line search for hydraulics, Colebrook–White solved by Clamond's method for friction, the exact exponential temperature decay along pipes, and water properties by Popiel and Wojtkowiak. Every method is cited in the documentation. Results are equal bit for bit on every platform, WebAssembly included."
+++
