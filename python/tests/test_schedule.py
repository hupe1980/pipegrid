"""Run the documented schedule example with real calendar timestamps."""

import json
import runpy
import sys
from calendar import isleap
from datetime import UTC, datetime, timedelta
from pathlib import Path

import pytest

import pipegrid

SCRIPT = Path(__file__).parents[1] / "examples" / "check_schedule.py"


def schedule(year: int) -> list[str]:
    start = datetime(year, 1, 1, tzinfo=UTC)
    return [
        f"{start + timedelta(hours=i):%Y-%m-%dT%H:00Z},70,2\n"
        for i in range(8784 if isleap(year) else 8760)
    ]


def run(
    tmp_path: Path,
    rows: list[str],
    monkeypatch: pytest.MonkeyPatch,
    plant: int = 0,
    targets: bool = True,
    summary: bool = False,
    factors: bool = False,
    pressure_target: bool = True,
) -> int:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    net.consumer(s, r, heat_kw=100, dt_k=20, min_supply_c=65 if targets else None)
    net.consumer(s, r, heat_kw=100, dt_k=20, min_dp_bar=1 if targets and pressure_target else None)
    x, y = net.junctions(2)
    net.plant(y, x, supply_pressure_bar=6, lift_bar=2, supply_c=70, in_service=False)
    net.plant(y, x, supply_pressure_bar=6, mdot_kg_per_s=1, supply_c=70, in_service=plant == 2)
    net.plant(y, x, supply_pressure_bar=6, lift_bar=2, supply_c=70, in_service=plant != 2)
    net.consumer(x, y, heat_kw=100, dt_k=20, min_supply_c=65 if targets else None)
    net.save(tmp_path / "heat.json")
    header = "hour_utc,supply_c,lift_bar" + (",heat_factor" if factors else "")
    (tmp_path / "year.csv").write_text(header + "\n" + "".join(rows), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    args = [str(SCRIPT), "heat.json", "year.csv"]
    if summary:
        args.append("--summary")
    if plant:
        args.extend(["--plant", str(plant)])
    monkeypatch.setattr(sys, "argv", args)
    with monkeypatch.context() as context, pytest.raises(SystemExit) as exc:
        context.delattr(pipegrid.Network, "to_json")
        runpy.run_path(str(SCRIPT), run_name="__main__")
    assert isinstance(exc.value.code, int)
    return exc.value.code


@pytest.mark.parametrize("year", [2024, 2025])
def test_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], year: int
) -> None:
    rows = schedule(year)
    rows[0] = rows[0].replace(",70,", ",62,")
    rows[-1] = rows[-1].replace(",2\n", ",0.5\n")
    if isleap(year):
        rows[64] = rows[64].replace(",70,", ",999,")
    assert run(tmp_path, rows, monkeypatch) == (3 if isleap(year) else 1)
    output = capsys.readouterr().out.splitlines()
    assert output[0] == ("incomplete" if isleap(year) else "violated")
    assert output[1] == f"{year}-01-01T00:00Z temperature consumer 0 -3 K"
    assert output[-1] == f"{year}-12-31T23:00Z pressure consumer 1 -0.5 bar"
    if isleap(year):
        assert output[2].startswith("2024-01-03T16:00Z failed ")
    assert len(output) == 3 + int(isleap(year))


def test_bad_hours(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    rows = schedule(2025)
    for bad in (
        rows[:-1],
        rows + rows[:1],
        [rows[0], rows[0]],
        [rows[0].replace(",70,", ",nan,")],
        [rows[0].replace(",70,", ",bad,")],
        ["bad,10,1"],
    ):
        assert run(tmp_path, bad, monkeypatch) == 2
        err = capsys.readouterr().err
        assert ("hour" in err or "row" in err) and "Traceback" not in err


def test_select_plant(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    rows = schedule(2025)
    for plant in (-1, 1, 2, 4):
        assert run(tmp_path, rows, monkeypatch, plant) == 2
        error = capsys.readouterr().err
        assert ("active pressure-lift plant" if plant in (1, 2) else "no plant with ID") in error
    assert run(tmp_path, rows, monkeypatch, 3) == 0
    assert run(tmp_path, rows, monkeypatch, 3, targets=False) == 4
    capsys.readouterr()
    rows[0] = rows[0].replace(",70,", ",62,")
    assert run(tmp_path, rows, monkeypatch, 3) == 1
    assert "temperature consumer 2 -3 K" in capsys.readouterr().out


def test_list_plants(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3, name="West\n\x1b[2J")
    net.plant(r, s, supply_pressure_bar=5, supply_c=75, mdot_kg_per_s=2, in_service=False)
    path = tmp_path / "network.json"
    net.save(path)
    monkeypatch.delattr(pipegrid.Network, "to_json")
    monkeypatch.delattr(pipegrid.Network, "check_service")
    for args, code in [
        (["--list-plants"], 0),
        (["--list-plants", "--summary"], 2),
        ([], 2),
        (["year.csv", "--list-plants"], 2),
        (["--list-plants", "--plant", "1"], 2),
    ]:
        monkeypatch.setattr(sys, "argv", [str(SCRIPT), str(path), *args])
        with pytest.raises(SystemExit) as exc:
            runpy.run_path(str(SCRIPT), run_name="__main__")
        assert exc.value.code == code
        out = capsys.readouterr().out
        if code == 0:
            assert "\x1b" not in out
            assert [json.loads(row) for row in out.splitlines()] == [
                {"id": i, **net.element("plants", i)} for i in range(2)
            ]
        else:
            assert not out


@pytest.mark.parametrize("year", [2024, 2025])
def test_summary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], year: int
) -> None:
    rows = schedule(year)
    rows[0] = rows[0].replace(",70,2", ",62,0.5")
    failed = int(isleap(year))
    if failed:
        rows[1] = rows[1].replace(",70,", ",999,")
    assert run(tmp_path, rows, monkeypatch, summary=True) == (3 if failed else 1)
    assert json.loads(capsys.readouterr().out) == {
        "status": "incomplete" if failed else "violated",
        "met": len(rows) - 1 - failed,
        "violated": 1,
        "failed": failed,
        "unconstrained": 0,
        "worst_temperature": {
            "hour_utc": f"{year}-01-01T00:00Z",
            "consumer": 0,
            "actual_c": pytest.approx(62, abs=1e-10),
            "required_c": 65,
            "margin_k": pytest.approx(-3, abs=1e-10),
        },
        "worst_pressure": {
            "hour_utc": f"{year}-01-01T00:00Z",
            "consumer": 1,
            "actual_bar": 0.5,
            "required_bar": 1,
            "margin_bar": -0.5,
        },
    }
    assert run(tmp_path, rows[:-1], monkeypatch, summary=True) == 2
    assert not capsys.readouterr().out


@pytest.mark.parametrize("year", [2024, 2025])
def test_demand_schedule(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], year: int
) -> None:
    rows = [row.rstrip() + ",0.5\n" for row in schedule(year)]
    rows[0] = rows[0].replace(",70,2,0.5", ",60,2,0")
    rows[-1] = rows[-1].replace(",70,", ",60,")
    assert run(tmp_path, rows, monkeypatch, summary=True, factors=True) == 1
    report = json.loads(capsys.readouterr().out)
    assert report["met"] == len(rows) - 2
    assert report["unconstrained"] == report["violated"] == 1
    assert report["worst_temperature"]["hour_utc"] == f"{year}-12-31T23:00Z"
    assert report["worst_pressure"]["hour_utc"] == f"{year}-01-01T01:00Z"
    for bad in ("-1", "nan", "inf", "", "abc"):
        bad_row = f"{year}-01-01T00:00Z,70,2,{bad}\n"
        assert run(tmp_path, [bad_row], monkeypatch, factors=True) == 2
        output = capsys.readouterr()
        assert "row 2" in output.err and "heat_factor" in output.err and not output.out


def test_summary_transfers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    rows = schedule(2024)
    rows[-1] = rows[-1].replace(",70,2", ",70,1")
    original = pipegrid.ServiceReport.scenario
    reads: list[tuple[pipegrid.ServiceReport, int]] = []

    def read(report: pipegrid.ServiceReport, k: int) -> pipegrid.ServiceReport:
        reads.append((report, k))
        return original(report, k)

    monkeypatch.setattr(pipegrid.ServiceReport, "scenario", read)
    assert run(tmp_path, rows, monkeypatch, summary=True) == 0
    report = json.loads(capsys.readouterr().out)
    assert sorted(k for _, k in reads) == [0, 8783]
    for annual, _ in reads:
        assert callable(annual.temperature._data) and callable(annual.pressure._data)
    assert report["worst_pressure"]["margin_bar"] == 0
    assert report["worst_pressure"]["hour_utc"] == "2024-12-31T23:00Z"
    assert report["worst_temperature"]["margin_k"] == 5


def test_summary_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    rows = schedule(2025)
    assert run(tmp_path, rows, monkeypatch, summary=True, targets=False) == 4
    report = json.loads(capsys.readouterr().out)
    assert report["worst_temperature"] is report["worst_pressure"] is None
    rows[0] = rows[0].replace(",70,", ",999,")
    assert run(tmp_path, rows, monkeypatch, summary=True, pressure_target=False) == 3
    report = json.loads(capsys.readouterr().out)
    assert report["failed"] == 1 and report["worst_pressure"] is None
    assert report["worst_temperature"]["hour_utc"] == "2025-01-01T01:00Z"
