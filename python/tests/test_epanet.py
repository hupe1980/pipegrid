"""Water networks through the Python layer; the numbers are checked in tests/epanet.rs."""

from __future__ import annotations

import json
import re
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
    np.testing.assert_array_equal(frame["River"], day.nodes.get("River", "p_bar"))
    with pytest.raises(KeyError, match="use one of head_m"):
        day.nodes["pressure"]
    with pytest.raises(KeyError, match="no element"):
        day.nodes.get("Atlantis", "p_bar")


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
    with pytest.raises(pipegrid.UnsupportedError, match="outflow that depends on pressure"):
        epanet.loads(text.replace("[EMITTERS]", "[EMITTERS]\n 10 1")).simulate()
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
