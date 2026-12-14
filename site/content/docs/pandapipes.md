+++
title = "Import from pandapipes"
description = "Load pandapipes networks and check supported components, units and model differences."
weight = 50
+++

pipegrid reads the JSON files `pandapipes.to_json` writes (pandapipes 0.8 and later):

```rust,no_run
fn main() -> Result<(), Box<dyn std::error::Error>> {
    // In Python: pandapipes.to_json(net, "net.json")
    let net = pipegrid::Network::from_pandapipes_json(&std::fs::read_to_string("net.json")?)?;
    let sol = net.solve()?;
    print!("{}", sol.table(pipegrid::Kind::Junction).to_csv());
    Ok(())
}
```

pipegrid is an independent implementation, not a port, and it is not affiliated with the
pandapipes project. The reader follows the documented file layout.

## What is read

| pandapipes table | pipegrid element |
|---|---|
| `junction` | junction (`height_m` as elevation) |
| `pipe` | pipe (`u_w_per_m2k` refers to the inner surface: heat loss per metre is `u·π·d`) |
| `valve` | valve |
| `pump` | pump, with the standard type's regression polynomial in bar over m³/h |
| `ext_grid` of type `p` or `pt` | feed (without `t_k`, at its junction's `tfluid_k`) |
| `sink`, `source` | sink, source (a source enters at its junction's temperature) |
| `heat_consumer` | consumer |
| `circ_pump_pressure`, `circ_pump_mass` | plant with a pressure lift or a mass flow |

The fluid's properties are read as constants, linear functions or tables. Elements at a
junction that is out of service are out of service.

## What is refused

A file that would give a different result if parts of it were ignored is refused, naming
what is unsupported: another non-empty table that attaches to junctions (a compressor, a
heat exchanger, a flow control), a non-empty `controller` table, a pump in a gas network (a
compressor), a pipe with external heat. Tables that attach to nothing, such as substations,
geodata and results, are ignored.

A gas keeps pandapipes' own model: its compressibility property, a constant or linear
function of the absolute pressure, and its density property, the normal density, from which
the molar mass follows. The junctions' temperature must be the same everywhere; it becomes
the network's ground temperature. See [Gas networks](@/docs/gas.md).

## Where results differ

| | pipegrid | pandapipes |
|---|---|---|
| Laminar flow | f = 64/Re below Re 2000, Colebrook from 2320, smooth blend between | the `colebrook` model applies Colebrook at every Reynolds number |
| Hydrostatics | ρ·gₙ·Δz with standard gravity 9.80665 m/s² | g = 9.81 m/s², 0.034 % higher |
| Water | Popiel & Wojtkowiak (1998), 0–150 °C | interpolated tables |
| Coupling | hydraulics and temperatures always iterate until they agree | depends on the mode; use `bidirectional` to compare |

[Verification](@/docs/verification.md) gives the size of each difference on pandapipes'
example networks.

## In practice

| pandapipes | pipegrid |
|---|---|
| `pp.pipeflow(net, mode="bidirectional")` | `net.solve()?` |
| `net.res_junction.p_bar` | `sol.table(Kind::Junction).column("p_bar")` |
| `net.res_pipe.mdot_from_kg_per_s` | column `mdot_kg_per_s` of the pipes table |
| a warning or a result after `max_iter` | `Error::NotConverged` naming stage, iteration and residual |
| islands without supply get `NaN` | the same for parts without demand; with demand it is `Error::Unsupplied` |
