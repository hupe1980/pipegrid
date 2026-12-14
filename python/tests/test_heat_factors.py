"""One load shape scales unequal consumers through the shared Rust profile path."""

import numpy as np
import pytest

import pipegrid


@pytest.mark.parametrize("independent", [False, True])
def test_relative_profiles(independent: bool) -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=75, lift_bar=2)
    for base in (200, 150):
        net.consumer(s, r, heat_kw=base, dt_k=20, min_supply_c=65, min_dp_bar=1)
    factor = np.array([0.5, 1.25, 0, 1])
    shared = {"consumers": {"heat_factor": factor}}
    dense = {"consumers": {"heat_kw": np.outer(factor, [200, 150])}}
    assert net.batch_output_bytes(shared) == net.batch_output_bytes(dense)
    actual = net.solve_batch(shared, independent=independent)
    expected = net.solve_batch(dense, independent=independent)
    np.testing.assert_array_equal(actual.consumers["heat_kw"], expected.consumers["heat_kw"])
    assert actual.solution(1).summary == expected.solution(1).summary
    study = net.check_service(shared, independent=independent)
    reference = net.check_service(dense, independent=independent)
    assert study.unconstrained == reference.unconstrained == 1
    for result, baseline in (
        (study.temperature, reference.temperature),
        (study.pressure, reference.pressure),
    ):
        for column in baseline:
            np.testing.assert_array_equal(result[column], baseline[column])
    a = net.lowest_supply(shared, floor_c=50, ceiling_c=95, independent=independent)
    b = net.lowest_supply(dense, floor_c=50, ceiling_c=95, independent=independent)
    assert a.failed == b.failed == 0
    np.testing.assert_array_equal(a.supply_c, b.supply_c)
    assert a.solution(1).summary == b.solution(1).summary


@pytest.mark.parametrize("reverse", [False, True])
def test_conflicting_load(ring: pipegrid.Network, reverse: bool) -> None:
    fields = [("heat_kw", [100, 100]), ("heat_factor", [np.nan, 0])]
    profiles = {"consumers": dict(reversed(fields) if reverse else fields)}
    for run in (ring.batch_output_bytes, ring.solve_batch, ring.check_service):
        with pytest.raises(pipegrid.InvalidNetworkError, match="scenario 1"):
            run(profiles)


@pytest.mark.parametrize("bad", [-1, np.inf, -np.inf])
def test_invalid_factor(ring: pipegrid.Network, bad: float) -> None:
    with pytest.raises(pipegrid.InvalidNetworkError, match=r"heat_factor.*scenario 1"):
        ring.batch_output_bytes({"consumers": {"heat_factor": [1, bad]}})


def test_annual_profile_storage(ring: pipegrid.Network) -> None:
    n, raw = ring._profiles({"consumers": {"heat_factor": np.ones(8760)}}, None, None)
    assert n == 8760
    [(_, _, _, shared, values)] = raw
    assert shared and len(values) == 8760 * 8
