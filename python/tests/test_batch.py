"""Batches: arrays in, arrays out, failures per scenario."""

from __future__ import annotations

import math

import numpy as np
import pytest

import pipegrid


def _day(n: int = 70) -> dict[str, dict[str, object]]:
    hours = np.arange(n)
    demand = 150 + 60 * np.sin(hours[:, None] / 7 + np.arange(5)[None, :])
    demand[:, 4] = 20  # the pumped consumer keeps its small demand
    return {
        "consumers": {"heat_kw": demand},
        "plants": {"supply_c": 75 + 8 * np.cos(hours / 24)},
    }


def test_arrays_in_arrays_out(ring: pipegrid.Network) -> None:
    day = ring.solve_batch(_day(), keep=("consumers", "plants", "junctions"))
    assert len(day) == 70
    assert day.failed == 0 and day.ok.all() and day.errors == {}
    assert day.consumers["dp_bar"].shape == (70, 5)
    assert day.plants["heat_kw"].shape == (70, 1)
    assert day.junctions.scenarios == 70 and day.junctions.rows == 12
    assert day.summary["heat_loss_kw"].shape == (70,)
    assert day.summary["hydraulic_iterations"].dtype == np.int64
    assert not day.consumers["dp_bar"].flags.writeable
    assert set(day.tables()) == {"junctions", "plants", "consumers"}
    np.testing.assert_allclose(
        day.consumers["heat_kw"][:, :4],
        np.asarray(_day()["consumers"]["heat_kw"])[:, :4],
        rtol=1e-5,
    )
    assert "70 scenarios" in repr(day)


def test_replay_matches_retained_values_exactly(ring: pipegrid.Network) -> None:
    day = ring.solve_batch(_day(), keep=("consumers", "plants"))
    for k in (0, 30, 63, 64, 69):
        single = day.solution(k)
        for name in ("consumers", "plants"):
            for column, values in day.table(name).items():
                np.testing.assert_array_equal(values[k], single.table(name)[column])


def test_threads_do_not_change_a_bit(ring: pipegrid.Network) -> None:
    one = ring.solve_batch(_day(140), threads=1)
    every = ring.solve_batch(_day(140))
    for name, table in one.tables().items():
        for column, values in table.items():
            np.testing.assert_array_equal(values, every.table(name)[column])


def test_ids_leave_the_others_alone(ring: pipegrid.Network) -> None:
    with pytest.raises(pipegrid.InvalidNetworkError, match="heat_kw has no value in scenario 0"):
        ring.solve_batch({"consumers": {"id": [1], "heat_kw": [math.nan, 300.0]}})
    b = ring.solve_batch({"consumers": {"id": [1], "heat_kw": [200.0, 300.0]}})
    heat = b.consumers["heat_kw"]
    assert heat[0, 1] == pytest.approx(200, rel=1e-6)
    assert heat[1, 1] == pytest.approx(300, rel=1e-6)
    assert heat[1, 0] == pytest.approx(150, rel=1e-6)


def test_flags_switch_elements(ring: pipegrid.Network) -> None:
    b = ring.solve_batch(
        {
            "sinks": {"in_service": [True, False]},
            "sources": {"in_service": [True, False]},
            "valves": {"open": [1, 1]},
        }
    )
    assert b.failed == 0
    assert b.sinks["mdot_kg_per_s"][0, 0] == pytest.approx(0.1)
    assert math.isnan(b.sinks["mdot_kg_per_s"][1, 0]) or b.sinks["mdot_kg_per_s"][1, 0] == 0


def test_a_failed_scenario_stays_local(ring: pipegrid.Network) -> None:
    supply = np.full(6, 80.0)
    supply[2] = 40.0  # below the consumers' 45 °C return: infeasible
    b = ring.solve_batch({"plants": {"supply_c": supply}}, keep=("consumers",))
    assert b.failed == 1 and list(b.ok) == [True, True, False, True, True, True]
    error = b.errors[2]
    assert isinstance(error, pipegrid.InfeasibleError)
    assert error.kind == "infeasible"
    assert math.isnan(b.summary["heat_loss_kw"][2]) and b.summary["worst_consumer"][2] == -1
    assert np.isnan(b.consumers["dp_bar"][2]).all()
    assert not np.isnan(b.consumers["dp_bar"][3]).any()
    with pytest.raises(pipegrid.InfeasibleError):
        b.solution(2)


def test_profile_problems(ring: pipegrid.Network) -> None:
    with pytest.raises(pipegrid.InvalidNetworkError) as e:
        ring.solve_batch({"consumers": {"heat": [1.0], "id": [9]}})
    assert e.value.kind == "invalid" and len(e.value.problems) >= 2
    with pytest.raises(pipegrid.InvalidNetworkError):
        ring.solve_batch({"sinks": {"in_service": [0.5]}})
    with pytest.raises(ValueError, match="scenarios, not 3"):
        ring.solve_batch(
            {"plants": {"supply_c": [80, 81, 82]}, "sinks": {"mdot_kg_per_s": [0.1, 0.2]}}
        )
    with pytest.raises(ValueError, match="elements, not 5"):
        ring.solve_batch({"consumers": {"heat_kw": np.ones((3, 2))}})
    with pytest.raises(ValueError, match="number of scenarios"):
        ring.solve_batch()
    with pytest.raises(pipegrid.LimitError):
        ring.solve_batch(scenarios=10, max_scenarios=5)
    with pytest.raises(ValueError, match=r"no table .houses.; use one of junctions"):
        ring.solve_batch(scenarios=1, keep=("houses",))
    b = ring.solve_batch(scenarios=2, keep=())
    assert len(b) == 2 and b.tables() == {}
    with pytest.raises(KeyError, match="not kept"):
        _ = b.consumers
