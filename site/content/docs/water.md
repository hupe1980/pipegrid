+++
title = "Run EPANET INP files in Python and Rust"
description = "Simulate and edit EPANET INP files in Python or Rust: tanks, pumps, control valves, rules and pressure-driven demand, checked against EPANET 2.3."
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
day.nodes.of("tower", "head_m")  # one node over the day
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

## Demand that depends on pressure

By default every customer gets the full demand, and a pressure below vacuum is an error. With
`DEMAND MODEL PDA` the demand falls with the pressure, and the results say how much is missing:

```python
dry = epanet.loads("""
[JUNCTIONS]
 town   10   5
[RESERVOIRS]
 lake   60
[PIPES]
 main   lake  town  1000  50  120
[OPTIONS]
 Units              LPS
 Demand Model       PDA
 Required Pressure  20
[TIMES]
 Duration           24
""").simulate()

dry.nodes.of("town", "demand_l_per_s")  # 2.38 of the 5 L/s arrive
dry.nodes.of("town", "missing_l_per_s")  # 2.62
dry.missing_m3  # 226 over the day
```

## Where is pressure missing?

A pressure below vacuum is an error that names the worst junction, because no water flows like that.
To see where and when it happens, let the simulation go on:

```python
hill = epanet.loads("""
[JUNCTIONS]
 town   10   5
 hill   75   1
[RESERVOIRS]
 lake   60
[PIPES]
 main   lake  town  1000  150  120
 up     town  hill  500   100  120
[OPTIONS]
 Units LPS
""").simulate(allow_below_vacuum=True)

for event in hill.events:  # each junction once, when it first happens
    print(event.time_s, event.id, event.change)  # 0 hill below vacuum
hill.nodes.of("hill", "p_bar")  # -1.60: a pump or tank has to add this and more
```

In Rust, `simulate_with` takes `epanet::Options { allow_below_vacuum: true, ..Default::default() }`. The
numbers show how much pressure is missing, not what would flow; for that let the demand
depend on the pressure.

## Change a file and keep the rest

```python
before = day.nodes.of("high", "p_bar").min()
inp.set("PIPES", "rise", "diameter", 250)  # in the file's own units
after = inp.simulate().nodes.of("high", "p_bar").min()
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
| Controls by time, clock time, pressure or level; rules with IF, THEN, ELSE and PRIORITY | calculated |
| Valves that hold a pressure before or behind them (PSV, PRV), limit a flow (FCV), take a fixed loss (PBV) or follow a coefficient, curve or opening (TCV, GPV, PCV) | calculated |
| Emitters, with or without backflow; pressure-driven demand | calculated |
| Water quality, sources, reactions, mixing, energy cost, report layout | listed |
| Leakage from pipes (`[LEAKAGE]`) | refused |

## What should I know about valves, pumps and dry places?

- **PRV and PSV** need a pipe between them and any tank, reservoir or other valve that holds the same
  pressure, as in EPANET. Many that feed the same zones can, rarely, end in an error that names one.
- **A valve asked for the impossible** is an error that names it: an FCV whose customers have no other
  way and draw more than its setting, or a PSV that would cut off what lies behind it.
- **A pump of constant power** whose water has nowhere to go stands still. What only it supplies has no
  pressure (`NaN`).
- **Without flow**, a part behind closed valves keeps the highest pressure one of them lets through;
  EPANET can show another value. A junction too high for the pressure that draws nothing has none (`NaN`).
- **Placeholder pipes** of 0.0001 mm, common in files for the choice of diameters, carry nothing. One
  that has to is an error that names it.
- **Tank or reservoir** is decided by the columns of the line, as in EPANET: a head and at most a
  pattern is a reservoir. A time step of 0 is the default.

An INP file is simulated as it is, not turned into a [`Network`](@/docs/model.md): heat,
transport delays and calibration apply to district heating networks. See
[how it is solved](@/docs/methods.md#water-networks) and
[where it differs from EPANET](@/docs/verification.md#epanet).
