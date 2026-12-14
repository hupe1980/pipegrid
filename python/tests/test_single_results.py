"""Stored rows match full exports without replay or year-sized copies."""

from typing import Any
from unittest.mock import Mock

import numpy as np
import pytest

import pipegrid


@pytest.fixture
def net() -> pipegrid.Network:
    n = pipegrid.Network()
    s, r = n.junctions(2)
    n.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    n.consumer(s, r, heat_kw=100, dt_k=20, min_supply_c=65, min_dp_bar=1)
    return n


def same_row(row: pipegrid.Table, table: pipegrid.Table, k: int) -> None:
    assert list(row) == list(table) and row.rows == 1
    for name, array in row.items():
        assert array.dtype == table[name].dtype and not array.flags.writeable
        np.testing.assert_array_equal(array, [table[name][k]])
        if array.dtype != object:
            assert isinstance(array.base, bytes) and len(array.base) == 8


@pytest.mark.parametrize("independent", [False, True])
def test_parity(net: pipegrid.Network, independent: bool) -> None:
    profiles = {"consumers": {"heat_kw": [10, -1, 0, 100]}}
    batch = net.solve_batch(profiles, independent=independent)
    curve = net.lowest_supply(profiles, floor_c=50, ceiling_c=90, independent=independent)
    for k in (-4, -3, -2, -1, 0, 1, 2, 3):
        same_row(batch.summary_at(k), batch.summary, k)
        same_row(curve.point(k), curve.table, k)
        report = curve.service(k)
        assert len(report) == 1 and report.status == curve.service().scenario(k).status
        if k in (-3, 1):
            assert report.failed == 1
            assert report.errors[0].kind == curve.errors[1].kind
            for result in (batch, curve):
                error = result.error(k)
                assert error is not None and type(error) is type(result.errors[1])
                assert str(error) == str(result.errors[1])
                with pytest.raises(type(error)):
                    result.solution(k)
        else:
            assert batch.error(k) is curve.error(k) is None
            same_row(report.temperature, curve.service().temperature, k)
    for result in (batch, curve):
        np.testing.assert_array_equal(
            result.solution(-1).junctions["t_c"], result.solution(3).junctions["t_c"]
        )


@pytest.mark.parametrize("n", [0, 1])
def test_bounds(net: pipegrid.Network, n: int) -> None:
    batch = net.solve_batch(scenarios=n)
    curve = net.lowest_supply(scenarios=n, floor_c=50, ceiling_c=90)
    for read in (
        batch.summary_at,
        curve.point,
        curve.service,
        batch.error,
        curve.error,
        batch.solution,
        curve.solution,
    ):
        for k in (-n - 1, n, 2**100):
            with pytest.raises(IndexError):
                read(k)
        bad: Any = 1.5
        with pytest.raises(TypeError):
            read(bad)
    for native_read in (
        batch._native.summary,
        curve._native.table,
        curve._native.service,
        batch._native.error,
        curve._native.error,
    ):
        with pytest.raises(IndexError):
            native_read(n)


def test_annual_transfer(net: pipegrid.Network) -> None:
    b = Mock(wraps=net.solve_batch(scenarios=8760)._native)
    c = Mock(wraps=net.lowest_supply(scenarios=8760, floor_c=70, ceiling_c=90)._native)
    b.__len__ = Mock(return_value=8760)
    c.__len__ = Mock(return_value=8760)
    batch, curve = pipegrid.BatchSolution(b), pipegrid.SupplyCurve(c)
    assert batch.failed == 0
    assert batch.error(-1) is curve.error(-1) is None
    summary = batch.summary_at(-1)
    point = curve.point(-1)
    service = curve.service(-1)
    assert batch._summary is None and curve._table is None
    b.ok.assert_not_called()
    b.summary.assert_called_once_with(8759)
    c.table.assert_called_once_with(8759)
    c.service.assert_called_once_with(8759)
    for native in (b, c):
        native.errors.assert_not_called()
        native.solution.assert_not_called()
    del batch, curve
    assert summary.rows == point.rows == service.met == 1
    assert point["set_by"][0] == "floor"
    assert sum(a.nbytes for a in summary.values()) == 112
