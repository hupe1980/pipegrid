"""Run the documented schedule example with real calendar timestamps."""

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


def run(tmp_path: Path, rows: list[str], monkeypatch: pytest.MonkeyPatch) -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    net.consumer(s, r, heat_kw=100, dt_k=20, min_supply_c=65)
    net.consumer(s, r, heat_kw=100, dt_k=20, min_dp_bar=1)
    net.save(tmp_path / "heat.json")
    (tmp_path / "year.csv").write_text(
        "hour_utc,supply_c,lift_bar\n" + "".join(rows), encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), "heat.json", "year.csv"])
    runpy.run_path(str(SCRIPT), run_name="__main__")


@pytest.mark.parametrize("year", [2024, 2025])
def test_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], year: int
) -> None:
    rows = schedule(year)
    rows[0] = rows[0].replace(",70,", ",62,")
    rows[-1] = rows[-1].replace(",2\n", ",0.5\n")
    if isleap(year):
        rows[64] = rows[64].replace(",70,", ",999,")
    run(tmp_path, rows, monkeypatch)
    output = capsys.readouterr().out.splitlines()
    assert output[0] == ("incomplete" if isleap(year) else "violated")
    assert output[1] == f"{year}-01-01T00:00Z temperature consumer 0 -3 K"
    assert output[-1] == f"{year}-12-31T23:00Z pressure consumer 1 -0.5 bar"
    if isleap(year):
        assert output[2].startswith("2024-01-03T16:00Z failed ")
    assert len(output) == 3 + int(isleap(year))


def test_bad_hours(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rows = schedule(2025)
    for bad in (rows[:-1], rows + rows[:1], [rows[0], rows[0]], [rows[0].replace(",70,", ",nan,")]):
        with pytest.raises(ValueError, match=r"hour|row"):
            run(tmp_path, bad, monkeypatch)
