"""Reference answers for pipegrid's tests, from pandapipes (run outside the crate).

For every case this writes tests/data/oracle/<case>.json with
- the network as pandapipes JSON (what pipegrid reads),
- pandapipes' results (pressures, temperatures, pipe flows and velocities),
- the independent reference values that ship with pandapipes' example networks, from
  OpenModelica (`p_om`, `v_om`, `T_om`) or STANET (`p_stanet`, `v_stanet`), where present.

The example networks are part of pandapipes (BSD-3-Clause); see tests/data/oracle/NOTICE.

    uv run --project oracle python oracle/generate.py
"""

from __future__ import annotations

import inspect
import json
import math
import pathlib
import warnings

import pandapipes as pp
from pandapipes.pf.pipeflow_setup import PipeflowNotConverged
from pandapipes.networks import simple_gas_networks as gas
from pandapipes.networks import simple_heat_transfer_networks as heat
from pandapipes.networks import simple_water_networks as water

warnings.filterwarnings("ignore")

OUT = pathlib.Path(__file__).resolve().parent.parent / "tests" / "data" / "oracle"


def nums(series) -> list[float | None]:
    return [None if (v is None or (isinstance(v, float) and math.isnan(v))) else float(v) for v in series]


def save(case: str, net, mode: str, source: str | None) -> None:
    """Solve and write one case. Water with temperature-dependent properties is solved
    'bidirectional' (hydraulics and heat coupled, as pipegrid does); constant-property fluids
    'sequential', which is the same there."""
    kwargs = {"friction_model": "colebrook", "mode": mode}
    pp.pipeflow(net, **kwargs)
    reference: dict[str, object] = {"source": source}
    for col, key in (("p_om", "p_bar"), ("p_stanet", "p_bar")):
        if col in net.junction:
            reference[key] = nums(net.junction[col])
    for col in ("v_om", "v_stanet"):
        if col in net.pipe:
            reference["v_m_per_s"] = nums(net.pipe[col])
    if "T_om" in net.pipe:
        # Section temperatures from the from-end to the to-end: the outlet is the last one in
        # flow direction.
        reference["pipe_t_out_k"] = [
            (float(t[-1]) if m >= 0 else float(t[0])) if isinstance(t, list) and t else None
            for t, m in zip(net.pipe["T_om"], net.res_pipe.mdot_from_kg_per_s)
        ]
    for t in ("junction", "pipe"):
        net[t] = net[t][[c for c in net[t].columns if not c.endswith(("_om", "_stanet", "_om_sections"))]]
    answer = {
        "p_bar": nums(net.res_junction.p_bar),
        "t_k": nums(net.res_junction.t_k),
        "pipe_mdot_kg_per_s": nums(net.res_pipe.mdot_from_kg_per_s),
        "pipe_v_m_per_s": nums(net.res_pipe.v_mean_m_per_s),
        "pipe_t_out_k": [
            t if m >= 0 else f
            for f, t, m in zip(
                nums(net.res_pipe.t_from_k), nums(net.res_pipe.t_to_k), net.res_pipe.mdot_from_kg_per_s
            )
        ],
    }
    if len(net.heat_consumer):
        answer["consumer_mdot_kg_per_s"] = nums(net.res_heat_consumer.mdot_from_kg_per_s)
        answer["consumer_t_out_k"] = nums(net.res_heat_consumer.t_to_k)
    if net.fluid.is_gas:
        answer["pipe_vdot_norm_m3_per_s"] = nums(net.res_pipe.vdot_norm_m3_per_s)
    for name in [k for k in net.keys() if k.startswith("res_")]:
        net[name] = net[name].iloc[0:0]
    record = {
        "case": case,
        "mode": mode,
        "pandapipes": pp.__version__,
        "network": pp.to_json(net),
        "answer": answer,
        "reference": reference,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{case}.json").write_text(json.dumps(record, indent=1) + "\n")
    print(f"{case:40s} {len(net.junction):5d} junctions  reference: {source}")


def examples() -> None:
    for module, mode in ((water, "hydraulics"), (heat, "sequential"), (gas, "hydraulics")):
        for name, fn in inspect.getmembers(module, inspect.isfunction):
            if fn.__module__ != module.__name__ or name.startswith("schutterwald"):
                continue
            params = inspect.signature(fn).parameters
            sources = ["openmodelica", "stanet"] if "results_from" in params else [None]
            for src in sources:
                kw = {}
                if "method" in params:
                    kw["method"] = "colebrook"
                if src:
                    kw["results_from"] = src
                try:
                    net = fn(**kw)
                except Exception as e:  # a combination pandapipes does not ship
                    print(f"{name} {kw}: skipped ({e})")
                    continue
                if src is None:
                    cols = list(net.junction.columns)
                    src = "openmodelica" if "p_om" in cols else ("stanet" if "p_stanet" in cols else None)
                try:
                    save(f"{name}_{src}" if src else name, net, mode, src)
                except PipeflowNotConverged as e:  # gas_meshed_pumps
                    print(f"{name} {kw}: skipped, pandapipes does not converge ({e})")


def heat_ring(control: str):
    """A plant, a supply and a return line, four consumers, temperature-dependent water."""
    net = pp.create_empty_network(fluid="water")
    s = [pp.create_junction(net, pn_bar=6, tfluid_k=353.15) for _ in range(5)]
    r = [pp.create_junction(net, pn_bar=3, tfluid_k=318.15) for _ in range(5)]
    pp.create_circ_pump_const_pressure(net, r[0], s[0], p_flow_bar=6, plift_bar=3, t_flow_k=353.15)
    for i in range(4):
        for a, b in ((s[i], s[i + 1]), (r[i + 1], r[i])):
            pp.create_pipe_from_parameters(
                net, a, b, length_km=0.25, inner_diameter_mm=100, k_mm=0.1, u_w_per_m2k=0.8, text_k=283.15
            )
        q = 150e3 + 50e3 * i
        if control == "treturn":
            pp.create_heat_consumer(net, s[i + 1], r[i + 1], qext_w=q, treturn_k=318.15)
        elif control == "deltat":
            pp.create_heat_consumer(net, s[i + 1], r[i + 1], qext_w=q, deltat_k=30)
        else:
            pp.create_heat_consumer(net, s[i + 1], r[i + 1], qext_w=q, controlled_mdot_kg_per_s=1.5)
    # A mesh: the ends of the supply and of the return line joined back.
    pp.create_pipe_from_parameters(net, s[4], s[1], length_km=0.6, inner_diameter_mm=65, k_mm=0.1, u_w_per_m2k=0.8)
    pp.create_pipe_from_parameters(net, r[1], r[4], length_km=0.6, inner_diameter_mm=65, k_mm=0.1, u_w_per_m2k=0.8)
    return net


def insulated_pipes():
    """Pre-insulated standard pipes: the heat transfer coefficient refers to the outer diameter,
    7 to 12 % above the inner one."""
    net = pp.create_empty_network(fluid="water")
    j = [pp.create_junction(net, pn_bar=6, tfluid_k=353.15) for _ in range(4)]
    pp.create_ext_grid(net, j[0], p_bar=6, t_k=353.15)
    for a, b, std_type in zip(j, j[1:], ("ISOPLUS_DRE100_1x", "ISOPLUS_DRE80_STD", "ISOPLUS_DRE50_2x")):
        pp.create_pipe(net, a, b, std_type=std_type, length_km=0.8, k_mm=0.05, text_k=283.15)
    for junction, mdot in ((j[2], 0.8), (j[3], 0.6)):
        pp.create_sink(net, junction, mdot_kg_per_s=mdot)
    return net


def schutterwald_heat_case() -> None:
    from pandapipes.networks import schutterwald_heat

    net = schutterwald_heat()
    save("schutterwald_heat_stanet", net, "bidirectional", "stanet")


def schutterwald_water() -> None:
    """The 2,559-junction Schutterwald topology with water: the speed case."""
    from pandapipes.networks import schutterwald

    net = schutterwald()
    pp.create_fluid_from_lib(net, "water", overwrite=True)
    net.ext_grid["p_bar"] = 4.0
    net.ext_grid["t_k"] = 293.15
    net.junction["tfluid_k"] = 293.15  # "hydraulics" mode takes properties from here
    net.sink["mdot_kg_per_s"] = 0.01
    save("schutterwald_water", net, "hydraulics", None)


def schutterwald_gas() -> None:
    """The 2,559-junction Schutterwald gas network (H-gas at 1 bar): agreement on a large
    mesh and the gas speed case."""
    from pandapipes.networks import schutterwald_gas as sg

    save("schutterwald_gas", sg(), "hydraulics", None)


def main() -> None:
    examples()
    for control in ("treturn", "deltat", "mdot"):
        save(f"heat_ring_{control}", heat_ring(control), "bidirectional", None)
    save("insulated_pipes", insulated_pipes(), "bidirectional", None)
    schutterwald_heat_case()
    schutterwald_water()
    schutterwald_gas()


if __name__ == "__main__":
    main()
