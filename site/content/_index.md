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
value = "43 networks"
text = "pandapipes' examples with OpenModelica and STANET reference values"

[[extra.stats]]
label = "Agreement"
value = "4·10⁻⁵ bar"
text = "with pandapipes on turbulent networks of constant properties"

[[extra.stats]]
label = "2559 junctions"
value = "4.3 ms"
text = "per solve; pandapipes takes 21 ms on the same machine"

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
title = "Runs everywhere"
text = "Pure Rust without unsafe code or a C toolchain. Builds for WebAssembly, so a planning tool can solve networks in the browser."
link = "@/docs/scope.md"

[[extra.faq]]
q = "What is pipegrid?"
a = "A Rust library that computes the steady state of district-heating networks: pressures, mass flows, velocities, temperatures, heat losses and the differential pressure at every consumer, in radial and meshed networks. It is an engine for planning tools, scripts and services, not a planning suite with a GUI."

[[extra.faq]]
q = "How do I calculate the pressure drop of a district-heating network in Rust?"
a = "Add pipegrid with cargo add pipegrid, build the network from junctions, pipes, a plant and consumers (or load it from JSON), call solve(), and read the pressure at each junction or the pressure drop of each pipe from the solution or its tables. The getting-started guide shows it in a dozen lines."

[[extra.faq]]
q = "How accurate is it?"
a = "On 43 example networks shipped with pandapipes, pipegrid agrees with pandapipes to 4·10⁻⁵ bar on turbulent networks with constant properties and is never further from the OpenModelica and STANET reference values than pandapipes itself. The remaining differences have documented causes: laminar friction, the value of gravity and water properties."

[[extra.faq]]
q = "Is pipegrid an alternative to pandapipes?"
a = "For steady-state district heating, yes: it reads pandapipes JSON files, solves the same networks 5 to 13 times faster per solve, runs in the browser and reports failures precisely. pandapipes covers more (gas, controllers, more components). pipegrid is an independent implementation, not a port, and is not affiliated with the pandapipes project."

[[extra.faq]]
q = "What happens when a network cannot be solved?"
a = "You get one error that says why: every problem of an invalid network at once with the element and a fix, the part of the network without supply, the physical impossibility (such as a return temperature above the supply), or the stage, iteration and residual where the solve stopped. A result is never a best effort."

[[extra.faq]]
q = "Which methods does it use?"
a = "The Global Gradient Algorithm (Todini and Pilati) with an exact line search for hydraulics, Colebrook–White solved by Clamond's method for friction, the exact exponential temperature decay along pipes, and water properties by Popiel and Wojtkowiak. Every method is cited in the documentation."
+++
