"""Transfers between retained Rust tables and NumPy."""

from unittest.mock import Mock, call

import numpy as np
import pytest

import pipegrid


def test_transfer_scope(ring: pipegrid.Network) -> None:
    result = ring.solve_batch(scenarios=65, keep=["junctions"])
    native = Mock(wraps=result._native)
    native.__len__ = Mock(return_value=len(result))
    table = pipegrid.BatchSolution(native).tables()["junctions"]
    assert table.rows == 12 and table.scenarios == 65
    assert len(table) == 3 and "p_bar" in table and "t_c" in repr(table)
    names = list(table)
    with pytest.raises(KeyError):
        table["missing"]
    native.column.assert_not_called()
    pressure = table["p_bar"]
    assert table["p_bar"] is pressure
    native.column.assert_called_once_with("junctions", "p_bar", None)
    native.column.reset_mock()
    last = table.scenario(-1)
    assert native.column.call_args_list == [call("junctions", c, 64) for c in names]
    assert list(last) == names
    assert last["p_bar"].tobytes() == pressure[-1].tobytes()
    for array in last.values():
        assert not array.flags.writeable and array.shape == (12,)
        assert isinstance(array.base, bytes) and len(array.base) == array.nbytes


def test_indexed_failure(ring: pipegrid.Network) -> None:
    batch = ring.solve_batch(
        {"plants": {"supply_c": [80, 40, 75]}}, columns={"consumers": ["heat_kw", "dp_bar"]}
    )
    assert list(batch.errors) == [1]
    table = batch.consumers
    del batch
    for k in (-3, -2, -1, 0, 1, 2):
        hour = table.scenario(k)
        assert list(hour) == list(table)
        for key in table:
            assert hour[key].tobytes() == table[key][k].tobytes()
            assert np.isnan(hour[key]).all() == (k in (-2, 1))
    for k in (-4, 3, 10**80):
        with pytest.raises(IndexError):
            table.scenario(k)


def test_empty_axes(ring: pipegrid.Network) -> None:
    empty = ring.solve_batch(scenarios=0, keep=["junctions"]).junctions
    assert empty["p_bar"].shape == (0, 12)
    with pytest.raises(IndexError):
        empty.scenario(0)
    feeds = ring.solve_batch(scenarios=1, keep=["feeds"]).feeds
    assert feeds.rows == 0
    assert all(v.shape == (0,) for v in feeds.scenario(0).values())


def test_native_bounds(ring: pipegrid.Network) -> None:
    native = ring.solve_batch(scenarios=2, columns={"junctions": ["p_bar"]})._native
    with pytest.raises(KeyError):
        native.column("junctions", "t_c", None)
    with pytest.raises(KeyError):
        native.column("pipes", "mdot_kg_per_s", None)
    with pytest.raises(IndexError):
        native.column("junctions", "p_bar", 2)
    assert len(native.column("junctions", "p_bar", 1)) == 12 * 8


def test_manual_table() -> None:
    values = np.arange(6, dtype=np.float64).reshape(2, 3)
    table = pipegrid.BatchTable(2, 3, {"pressure": values})
    assert table["pressure"] is values
    np.testing.assert_array_equal(table.scenario(-1)["pressure"], values[1])
