"""Routes and printed tables."""

from __future__ import annotations

import numpy as np
import pytest

import pipegrid


def branch(n: int = 3) -> tuple[pipegrid.Network, list[int], list[int]]:
    net = pipegrid.Network()
    s, r = net.junctions(n + 1), net.junctions(n + 1)
    net.plant(r[0], s[0], supply_pressure_bar=6, supply_c=80, lift_bar=2)
    for i in range(n):
        net.pipe(s[i], s[i + 1], length_m=200, inner_diameter_mm=80, name=f"S{i}")
        net.pipe(r[i + 1], r[i], length_m=200, inner_diameter_mm=80)
        net.consumer(s[i + 1], r[i + 1], heat_kw=100, return_c=45)
    return net, s, r


def test_routes_share_the_axis() -> None:
    net, s, r = branch()
    solution = net.solve()
    supply, back = solution.route_to(s[3]), solution.route_from(r[3])
    assert supply is not None and back is not None
    np.testing.assert_array_equal(supply["junction"], s)
    np.testing.assert_array_equal(back["junction"], r)
    np.testing.assert_array_equal(supply["distance_m"], [0, 200, 400, 600])
    np.testing.assert_array_equal(back["distance_m"], supply["distance_m"])
    np.testing.assert_array_equal(solution.pipes["name"][supply["via_id"][1:]], ["S0", "S1", "S2"])
    dp = supply["p_bar"] - back["p_bar"]
    np.testing.assert_allclose(dp[1:], solution.consumers["dp_bar"], rtol=0, atol=1e-12)


def test_no_route() -> None:
    net, _, _ = branch()
    island = net.junction()
    solution = net.solve()
    assert solution.route_to(island) is None
    with pytest.raises(IndexError, match="no junction 99"):
        solution.route_from(99)


def test_a_table_prints_its_values() -> None:
    net, _, _ = branch(12)
    consumers = net.solve().consumers
    lines = str(consumers).splitlines()
    assert len(lines) == 12
    assert lines[0].split()[:3] == ["id", "name", "inlet"]
    assert lines[1].split()[-1] == "100"
    assert lines[-1] == "… 2 more rows"
    assert str(net.solve().valves).split()[0] == "id"
    assert "\n" not in repr(consumers)


def test_an_unknown_column_names_the_others() -> None:
    net, _, _ = branch()
    pipes = net.solve().pipes
    with pytest.raises(KeyError, match=r"no column 'dp'; use one of id, name, .*dp_bar"):
        pipes["dp"]
    assert "dp" not in pipes and pipes.get("dp") is None
