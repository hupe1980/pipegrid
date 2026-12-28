"""Reference temperatures over time for pipegrid's transport delays, from pandapipes.

pandapipes' transient mode is an implicit upwind scheme, first order in pipe section and time
step, so a front smears. This runs one network at three refinements, halving both each time,
and writes tests/data/transient/tree.json with
- the network as pandapipes JSON and the inputs per ten-minute row,
- `t_k`: junction temperatures as means over each row, per refinement, coarsest first,
- `extrapolated_k`: the two finest extrapolated to zero section and step (Richardson, L.F.
  (1911), Phil. Trans. R. Soc. A 210:307-357),
- `error_k`: the largest change the last halving still makes to that extrapolation.

    uv run --project oracle python oracle/transient.py
"""

from __future__ import annotations

import json
import math
import pathlib
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandapipes as pp
from pandapipes.idx_branch import IdxBranch

warnings.filterwarnings("ignore")

OUT = pathlib.Path(__file__).resolve().parent.parent / "tests" / "data" / "transient"
ROW = 600.0
ROWS = 60
HOLD = 4 * 3600.0
"""Seconds at the first row's inputs, for pandapipes to settle."""


def build(sections: int):
    """A plant, a trunk that branches to two consumers, and the returns that mix."""
    fluid = pp.create_constant_fluid(
        "constant water", "liquid", density=980.0, viscosity=4e-4, heat_capacity=4180.0
    )
    net = pp.create_empty_network(fluid=fluid)
    s, a, b, c, rb, rc, ra, r = pp.create_junctions(net, 8, pn_bar=6, tfluid_k=340.0)
    ends = [
        (s, a, 900.0, 125.0, 4),
        (a, b, 500.0, 80.0, 2),
        (a, c, 1200.0, 100.0, 5),
        (rb, ra, 500.0, 80.0, 2),
        (rc, ra, 1200.0, 100.0, 5),
        (ra, r, 900.0, 125.0, 4),
    ]
    for f, t, length, d, n in ends:
        pp.create_pipe_from_parameters(
            net,
            f,
            t,
            length_km=length / 1e3,
            inner_diameter_mm=d,
            k_mm=0.1,
            sections=n * sections,
            u_w_per_m2k=1.0,
            text_k=283.15,
        )
    pp.create_heat_consumer(net, b, rb, qext_w=200e3, controlled_mdot_kg_per_s=2.0)
    pp.create_heat_consumer(net, c, rc, qext_w=300e3, controlled_mdot_kg_per_s=3.0)
    pp.create_circ_pump_const_pressure(
        net, r, s, p_flow_bar=6, plift_bar=4, t_flow_k=353.15
    )
    return net


def inputs(row: int) -> tuple[float, float, float]:
    """Supply temperature (K) and the two mass flows (kg/s): a smooth swing, then more flow."""
    t = row * ROW / 3600.0
    swing = 0.5 - 0.5 * math.cos(math.pi * min(max((t - 0.5) / 3.0, 0.0), 2.0))
    return 353.15 - 15.0 * swing, 2.0 if t < 6 else 1.2, 3.0 if t < 7 else 3.8


def run(refine: int) -> np.ndarray:
    dt = 40.0 / refine
    net = build(4 * refine)
    out = np.zeros((ROWS, len(net.junction)))
    lead, per_row = round(HOLD / dt), round(ROW / dt)
    for step in range(lead + ROWS * per_row):
        row = max(step - lead, 0) // per_row
        supply, b, c = inputs(row)
        net.circ_pump_pressure["t_flow_k"] = supply
        if step > 0:
            # pandapipes (0.19.0 included) reads the pump's temperature at the first transient step only.
            pump, _ = net._lookups["branch_from_to"]["circ_pump_pressure"]
            net._pit["branch"][pump, IdxBranch.TOUTINIT] = supply
        net.heat_consumer.controlled_mdot_kg_per_s = [b, c]
        pp.pipeflow(
            net,
            mode="sequential",
            friction_model="colebrook",
            transient=True,
            dt=dt,
            simulation_time_step=step,
            tol_t=1e-7,
            tol_res=1e-6,
            iter=200,
        )
        if abs(net.res_junction.t_k[0] - supply) > 1e-6:
            raise RuntimeError(
                f"step {step}: the plant supplies {net.res_junction.t_k[0]} K, not {supply} K"
            )
        if step >= lead:
            out[row] += net.res_junction.t_k.to_numpy() / per_row
    if np.ptp(out, axis=0).min() < 5.0:
        raise RuntimeError(
            f"the change did not reach every junction: {np.ptp(out, axis=0)} K"
        )
    return out


def main() -> None:
    with ProcessPoolExecutor(3) as pool:
        coarse, medium, fine = pool.map(run, (4, 8, 16))
    first, second = 2 * medium - coarse, 2 * fine - medium
    error = float(np.abs(second - first).max())
    net = build(1)
    net.circ_pump_pressure.t_flow_k = inputs(0)[0]
    record = {
        "case": "tree",
        "source": f"pandapipes {pp.__version__}, transient, Richardson-extrapolated",
        "step_s": ROW,
        "error_k": error,
        "network": pp.to_json(net),
        "supply_k": [inputs(k)[0] for k in range(ROWS)],
        "mdot_kg_per_s": [list(inputs(k)[1:]) for k in range(ROWS)],
        "t_k": [np.round(run, 5).tolist() for run in (coarse, medium, fine)],
        "extrapolated_k": np.round(second, 5).tolist(),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "tree.json").write_text(json.dumps(record) + "\n")
    print(f"reference error {error:.3g} K")


if __name__ == "__main__":
    main()
