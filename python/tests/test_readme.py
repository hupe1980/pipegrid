"""The Python examples of the READMEs and the Python guide run."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import heat_ring

import pipegrid

ROOT = Path(__file__).resolve().parents[2]
READMES = [ROOT / "README.md", ROOT / "python" / "README.md"]


def _blocks(path: Path) -> list[str]:
    return re.findall(r"```python\n(.*?)```", path.read_text(encoding="utf-8"), re.DOTALL)


@pytest.mark.parametrize("readme", READMES, ids=lambda p: str(p.relative_to(ROOT)))
def test_examples_run(
    readme: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    blocks = _blocks(readme)
    assert blocks, readme
    assert len(blocks[0].strip().splitlines()) <= 8  # import, blank, five lines, print
    heat_ring().save(tmp_path / "network.json")
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, object] = {}
    for block in blocks:
        exec(compile(block, str(readme), "exec"), namespace)
    lines = capsys.readouterr().out.splitlines()
    assert float(lines[0]) == pytest.approx(2.9525, abs=5e-5)
    assert lines[1] == "met 0"
    for key in ("year", "curve"):
        result = namespace[key]
        assert isinstance(result, pipegrid.BatchSolution | pipegrid.SupplyCurve)
        assert len(result) == 8760 and result.failed == 0


def test_the_guide_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    guide = ROOT / "site" / "content" / "docs" / "python.md"
    ring = heat_ring()
    ring.save(tmp_path / "network.json")
    monkeypatch.chdir(tmp_path)
    fixture = ROOT / "tests" / "data" / "oracle" / "water_one_pipe3_stanet.json"
    pandapipes_json = json.loads(fixture.read_text(encoding="utf-8"))["network"]
    fake = SimpleNamespace(to_json=lambda net: pandapipes_json)
    monkeypatch.setitem(sys.modules, "pandapipes", fake)
    namespace: dict[str, object] = {"text": ring.to_json(), "pp_net": object()}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    assert isinstance(namespace["solution"], pipegrid.Solution)


def test_the_time_series_guide_runs() -> None:
    guide = ROOT / "site" / "content" / "docs" / "time-series.md"
    net = pipegrid.Network()
    s, r = net.junctions(3), net.junctions(3)
    net.plant(r[0], s[0], supply_pressure_bar=6, supply_c=80, lift_bar=3)
    for i in range(2):
        net.pipe(s[i], s[i + 1], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
        net.pipe(r[i + 1], r[i], length_m=250, inner_diameter_mm=100, heat_loss_w_per_mk=0.25)
        net.consumer(s[i + 1], r[i + 1], heat_kw=(200, 150)[i], return_c=45)
    namespace: dict[str, object] = {"net": net}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    year = namespace["year"]
    assert isinstance(year, pipegrid.BatchSolution)
    assert len(year) == 8760 and year.failed == 0


def test_the_supply_temperature_guide_runs() -> None:
    guide = ROOT / "site" / "content" / "docs" / "supply-temperature.md"
    net = pipegrid.Network()
    s, r = net.junctions(3), net.junctions(3)
    net.plant(r[0], s[0], supply_pressure_bar=6, supply_c=80, lift_bar=3)
    for i in range(2):
        net.pipe(s[i], s[i + 1], length_m=800, inner_diameter_mm=100, heat_loss_w_per_mk=0.4)
        net.pipe(r[i + 1], r[i], length_m=800, inner_diameter_mm=100, heat_loss_w_per_mk=0.4)
        net.consumer(s[i + 1], r[i + 1], heat_kw=200, return_c=40, min_supply_c=60 + 5 * i)
    hours = np.arange(24)
    demand = np.outer(120 + 80 * np.cos(hours / 24 * 6.28), [1.0, 0.8])
    namespace: dict[str, object] = {"net": net, "demand": demand}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    curve = namespace["curve"]
    assert isinstance(curve, pipegrid.SupplyCurve)
    assert curve.failed == 0 and set(curve.consumer) == {1}


def test_the_gas_guide_runs(capsys: pytest.CaptureFixture[str]) -> None:
    guide = ROOT / "site" / "content" / "docs" / "gas.md"
    namespace: dict[str, object] = {}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    assert isinstance(namespace["solution"], pipegrid.Solution)
    # The numbers the guide quotes.
    out = capsys.readouterr().out
    assert "(4.6, 3.82)" in out and "(5.58, 4.83)" in out


def test_service_guide_runs() -> None:
    guide = ROOT / "site" / "content" / "docs" / "service.md"
    namespace: dict[str, object] = {}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    study = namespace["study"]
    assert isinstance(study, pipegrid.ServiceReport)
    assert study.status == "violated"
    assert study.temperature.worst == 1
    assert study.temperature["margin_k"][1] == pytest.approx(-3, abs=1e-10)


def test_the_transport_guide_runs() -> None:
    guide = ROOT / "site" / "content" / "docs" / "transport-delays.md"
    namespace: dict[str, object] = {}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    run = namespace["run"]
    assert isinstance(run, pipegrid.BatchSolution)
    inlet = run.consumers["t_in_c"][:, 0]
    # "The front arrives about 1.6 hours later" than step 4.
    assert (int(np.argmax(inlet > inlet[0] + 1)) - 4) / 6 == pytest.approx(1.6, abs=0.15)


def test_the_calibration_guide_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    guide = ROOT / "site" / "content" / "docs" / "calibration.md"
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, object] = {}
    for block in _blocks(guide):
        exec(compile(block, str(guide), "exec"), namespace)
    fit = namespace["fit"]
    assert isinstance(fit, pipegrid.Calibration)
    assert fit.factors["street"].value == pytest.approx(1.6, abs=0.02)
    assert (tmp_path / "calibrated.json").exists()
