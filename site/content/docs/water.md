+++
title = "Run EPANET INP files in Python and Rust"
description = "Simulate, change and write EPANET INP files in Python or Rust: tanks, pumps, demand patterns, controls and Hazen-Williams, checked against EPANET 2.3."
weight = 29
+++

pipegrid reads EPANET's INP files and calculates pressures, flows and tank levels over the
file's duration. On EPANET's three example networks it stays within 2 mm of head and
0.05 L/s of [EPANET 2.3.5](@/docs/verification.md#epanet) at every hour of a day.

## Simulate a day

Save this as `town.inp`:

```ini
[JUNCTIONS]
 low    10   6    day
 high   25   4    day
[RESERVOIRS]
 well   5
[TANKS]
 tower  60   2    0.5  4    10   0
[PIPES]
 rise   low    high   900   200  120
 main   high   tower  400   200  120  ; laid 1978
[PUMPS]
 lift   well   low    HEAD curve
[CURVES]
 curve  15   70
[PATTERNS]
 day    0.5  0.4  1.2  1.6  1.1  1.2
[CONTROLS]
 LINK lift OPEN IF NODE tower BELOW 1
 LINK lift CLOSED IF NODE tower ABOVE 3.8
[TIMES]
 Duration          24
 Pattern Timestep  4:00
[OPTIONS]
 Units     LPS
 Headloss  H-W
```

```python
from pipegrid import epanet

inp = epanet.load("town.inp")
day = inp.simulate()

day.nodes["p_bar"].min(axis=0)  # lowest pressure of every node, in the order of day.nodes.ids
day.nodes.get("tower", "head_m")  # one node over the day
day.links.to_pandas("flow_l_per_s")  # hours by links
for event in day.events:  # pumps switched, tanks full or empty
    print(event.time_s / 3600, event.id, event.change)
```

In Rust:

```rust
use pipegrid::epanet::Inp;

let file = "
[JUNCTIONS]
 town   10   5
[RESERVOIRS]
 lake   60
[PIPES]
 main   lake  town  1000  150  120  ; laid 1978
[OPTIONS]
 Units LPS
";
let mut inp = Inp::parse(file)?; // or Inp::from_bytes(&std::fs::read(path)?)
let day = inp.simulate()?;
println!("{:.2} bar", day.node("town").unwrap().get("p_bar", 0).unwrap()); // 4.82 bar
# assert!((day.node("town").unwrap().get("p_bar", 0).unwrap() - 4.82).abs() < 0.005);

inp.set("PIPES", "main", "diameter", "200")?;
assert!(inp.to_string().contains("; laid 1978"));
# Ok::<(), pipegrid::Error>(())
```

Results are in SI units whatever units the file has: `head_m`, `p_bar` and `demand_l_per_s` for
nodes, `flow_l_per_s`, `velocity_m_per_s`, `headloss_m` and `open` for links. A tank or reservoir
has the flow into it as its demand. The report times are the file's.

`day.residual_m3` is the water supplied less the water drawn, stored and spilled: a
check that nothing got lost.

## Change a file and keep the rest

```python
before = day.nodes.get("high", "p_bar").min()
inp.set("PIPES", "rise", "diameter", 250)  # in the file's own units
after = inp.simulate().nodes.get("high", "p_bar").min()
print(f"{before:.2f} -> {after:.2f} bar")
inp.save("wider.inp")
```

Only the changed value differs in the new file. Comments, order, coordinates and sections
pipegrid does not know stay as they were, byte for byte. `get` and `set` work on
`[JUNCTIONS]`, `[RESERVOIRS]`, `[TANKS]`, `[PIPES]`, `[VALVES]` and `[STATUS]`.

## What is not calculated

`remarks` lists what a file holds beyond pressures and flows, with section and line:

```python
for remark in inp.remarks:
    print(remark.section, remark.line, remark.what, remark.blocks)
```

A remark that `blocks` would change pressures or flows, so `simulate` refuses the file and
names it.

| In the file | Simulation |
|---|---|
| Pipes, check valves, minor losses; Hazen-Williams, Darcy-Weisbach, Chezy-Manning | calculated |
| Pumps: curves, constant power, speed, speed patterns | calculated |
| Tanks: cylinders and volume curves, overflow | calculated |
| Demand categories, demand and head patterns, multipliers | calculated |
| Controls by time, clock time, pressure or level | calculated |
| Throttle valves (TCV); other valves held open or closed by `[STATUS]` | calculated |
| Water quality, sources, reactions, mixing, energy cost, report layout | listed |
| Pressure and flow control valves (PRV, PSV, PBV, FCV, GPV, PCV) | refused |
| Rule-based controls, emitters, leakage, pressure-driven demand | refused |

An INP file is simulated as it is, not turned into a [`Network`](@/docs/model.md): heat,
transport delays and calibration apply to district heating networks. See
[how it is solved](@/docs/methods.md#water-networks) and
[where it differs from EPANET](@/docs/verification.md#epanet).
