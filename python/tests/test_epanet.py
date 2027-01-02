"""Water networks through the Python layer; the numbers are checked in tests/epanet.rs."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np
import pytest

import pipegrid
from pipegrid import epanet

DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "epanet"


def test_a_day_matches_epanet() -> None:
    day = epanet.load(DATA / "Net3.inp").simulate()
    reference = json.loads((DATA / "Net3.json").read_text(encoding="utf-8"))
    order = [day.nodes.ids.index(i) for i in reference["nodes"]]
    assert np.abs(day.nodes["head_m"][:, order] - np.array(reference["head_m"])).max() < 0.002
    assert day.links.ids == reference["links"]
    assert np.abs(day.links["flow_l_per_s"] - np.array(reference["flow_l_per_s"])).max() < 0.05
    assert day.times_s[-1] == 86400 and not day.nodes["p_bar"].flags.writeable
    assert abs(day.residual_m3) < 1e-6 * day.drawn_m3
    assert epanet.Event(3600, "pump", "10", "opened") in day.events
    frame = day.nodes.to_pandas("p_bar")
    assert frame.shape == (25, 97) and frame.index[1] == 1.0
    np.testing.assert_array_equal(frame["River"], day.nodes.of("River", "p_bar"))
    with pytest.raises(KeyError, match="use one of head_m"):
        day.nodes["pressure"]
    with pytest.raises(KeyError, match="no element"):
        day.nodes.of("Atlantis", "p_bar")


def test_demand_falls_with_the_pressure() -> None:
    inp = epanet.loads("""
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
""")
    day = inp.simulate()
    got, less = (float(day.nodes.of("town", f"{c}_l_per_s")[0]) for c in ("demand", "missing"))
    assert got + less == pytest.approx(5.0)
    assert (day.drawn_m3, day.missing_m3) == pytest.approx((got * 86.4, less * 86.4))
    assert "missing_l_per_s" not in epanet.load(DATA / "Net1.inp").simulate().nodes


def test_leaks_and_pumping() -> None:
    day = epanet.load(DATA / "leaks.inp").simulate()
    leaks = day.nodes["leakage_l_per_s"].sum(axis=1)
    np.testing.assert_allclose(leaks, day.links["leakage_l_per_s"].sum(axis=1))
    assert 0 < day.leaked_m3 < day.drawn_m3
    assert day.pumps == [] and day.cost == 0 and "power_kw" not in day.links

    day = epanet.load(DATA / "energy.inp").simulate()
    reference = json.loads((DATA / "energy.json").read_text(encoding="utf-8"))["pumps"]
    for pump in day.pumps:
        got = (pump.running_h, pump.energy_kwh, pump.peak_kw, pump.cost)
        assert got == pytest.approx(reference[pump.id], rel=1e-3)
    assert day.energy_kwh == pytest.approx(sum(p.energy_kwh for p in day.pumps))
    assert day.cost == pytest.approx(sum(p.cost for p in day.pumps) + day.demand_charge)
    assert day.peak_kw == pytest.approx(day.links["power_kw"].sum(axis=1).max(), rel=0.01)


def test_change_and_save(tmp_path: Path) -> None:
    inp = epanet.load(DATA / "Net1.inp")
    before = (DATA / "Net1.inp").read_bytes()
    inp.save(tmp_path / "same.inp")
    assert (tmp_path / "same.inp").read_bytes() == before
    other = inp.copy()
    other.set("PIPES", "10", "diameter", np.float64(24))
    assert (inp.get("PIPES", "10", "diameter"), other.get("PIPES", "10", "diameter")) == (
        "18",
        "24.0",
    )
    changed = [
        a for a, b in zip(str(inp).splitlines(), str(other).splitlines(), strict=True) if a != b
    ]
    assert len(changed) == 1
    assert any(r.section == "QUALITY" and not r.blocks for r in inp.remarks)


def test_errors() -> None:
    text = (DATA / "Net1.inp").read_text(encoding="utf-8")
    with pytest.raises(pipegrid.UnsupportedError, match="an option pipegrid does not know"):
        epanet.loads(text.replace("[OPTIONS]", "[OPTIONS]\n Gravity 3")).simulate()
    with pytest.raises(pipegrid.ParseError):
        epanet.loads("{}")
    with pytest.raises(pipegrid.LimitError):
        epanet.load(DATA / "Net1.inp", max_bytes=10)
    with pytest.raises(pipegrid.InvalidNetworkError) as problems:
        epanet.loads(text.replace("[PIPES]", "[PIPES]\n x 10 99 1 1 1")).simulate()
    assert problems.value.problems[0]["field"] == "to"
    closed = "[CONTROLS]\n LINK 9 CLOSED AT TIME 2\n LINK 110 CLOSED AT TIME 2\n"
    with pytest.raises(pipegrid.UnsuppliedError, match=r"^at 2:00:00") as cut:
        epanet.loads(re.sub(r"(?s)\[CONTROLS\].*?(?=\n\[)", closed, text)).simulate()
    assert cut.value.time_s == 7200


def test_below_vacuum() -> None:
    inp = epanet.loads(
        "[JUNCTIONS]\n town 10 5\n hill 90 1\n[RESERVOIRS]\n lake 60\n[PIPES]\n"
        " main lake town 1000 150 120\n up town hill 100 150 120\n[OPTIONS]\n Units LPS\n"
    )
    with pytest.raises(pipegrid.InfeasibleError, match=r"below vacuum.*allow_below_vacuum"):
        inp.simulate()
    run = inp.simulate(allow_below_vacuum=True, pressure_tolerance_pa=1e-2, max_iterations=50)
    assert run.events == [epanet.Event(0, "junction", "hill", "below vacuum")]
    assert run.nodes.of("hill", "p_bar")[0] < -3
    with pytest.raises(TypeError, match="temperature_tolerance_k"):
        inp.simulate(temperature_tolerance_k=1)  # type: ignore[call-arg]


def test_values_and_limits_have_their_type() -> None:
    inp = epanet.load(DATA / "Net1.inp")
    with pytest.raises(TypeError, match="not None"):
        inp.set("PIPES", "10", "diameter", None)
    for load in (pipegrid.load, epanet.load):
        with pytest.raises(ValueError, match="max_bytes: expected a whole number"):
            load(DATA / "Net1.inp", max_bytes=-1)
        with pytest.raises(pipegrid.LimitError) as error:
            load(DATA / "Net1.inp", max_bytes=1)
        assert error.value.time_s is None


def test_many_changes_take_little_time() -> None:
    """Reading and setting a value does not copy or search the file."""
    n = 20_000
    pipes = "\n".join(f" p{i} a b 100 {100 + i % 7} 120" for i in range(n))
    inp = epanet.loads(f"[JUNCTIONS]\n a 0\n b 0\n[PIPES]\n{pipes}\n")
    start = time.perf_counter()
    for i in range(n):
        inp.set("PIPES", f"p{i}", "diameter", float(inp.get("PIPES", f"p{i}", "diameter") or 0) + 1)
    assert time.perf_counter() - start < 5
    assert inp.get("PIPES", f"p{n - 1}", "diameter") == str(101.0 + (n - 1) % 7)
