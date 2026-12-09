"""Results as tables of read-only arrays, convertible to pandas and polars (US2)."""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pytest

import pipegrid

ROOT = Path(__file__).resolve().parents[2]


def test_columns_are_read_only_arrays_with_units(ring: pipegrid.Network) -> None:
    solution = ring.solve()
    pipes = solution.pipes
    assert list(pipes)[:6] == ["id", "name", "from", "to", "mdot_kg_per_s", "v_m_per_s"]
    assert pipes["mdot_kg_per_s"].dtype == np.float64
    assert pipes["from"].dtype == np.int64
    assert solution.junctions["supplied"].dtype == np.bool_
    for column in pipes.values():
        assert not column.flags.writeable
        assert len(column) == pipes.rows == 8
    with pytest.raises(ValueError, match="read-only"):
        pipes["mdot_kg_per_s"][0] = 1.0


def test_values_that_do_not_exist_are_nan() -> None:
    net = pipegrid.Network()
    a, b = net.junctions(2)
    net.feed(a, pressure_bar=2, temperature_c=60)
    net.pipe(a, b, length_m=10, inner_diameter_mm=50)
    net.junction()  # unsupplied, without demand
    solution = net.solve()
    assert np.isnan(solution.junctions["p_bar"][2])
    assert not solution.junctions["supplied"][2]
    assert np.isnan(solution.pipes["friction_factor"][0])  # no flow


def test_pandas_and_polars(ring: pipegrid.Network) -> None:
    solution = ring.solve()
    for name, table in solution.tables().items():
        frame = table.to_pandas()
        assert list(frame.columns) == list(table)
        assert len(frame) == table.rows, name
        polars_frame = table.to_polars()
        assert polars_frame.columns == list(table)
        assert polars_frame.height == table.rows
    frame = solution.consumers.to_pandas()
    assert frame["heat_kw"].sum() == pytest.approx(920, rel=1e-6)


def test_summary_and_report(ring: pipegrid.Network) -> None:
    solution = ring.solve()
    summary = solution.summary
    assert summary["heat_loss_kw"] > 0
    assert summary["consumer_heat_kw"] == pytest.approx(920, rel=1e-6)
    assert summary["worst_consumer"] in range(5)
    report = solution.report
    assert report["method"]
    assert report["residuals_pa"][-1] <= report["pressure_tolerance_pa"]
    assert "coupling" in repr(solution)


def test_large_tables_read_without_per_row_work() -> None:
    case = json.loads(
        (ROOT / "tests/data/oracle/schutterwald_water.json").read_text(encoding="utf-8")
    )
    net = pipegrid.loads(case["network"])
    start = time.perf_counter()
    solution = net.solve()
    solve = time.perf_counter() - start
    start = time.perf_counter()
    tables = solution.tables()
    read = time.perf_counter() - start
    assert tables["junctions"].rows > 2000
    assert read < max(solve, 0.01), (read, solve)
