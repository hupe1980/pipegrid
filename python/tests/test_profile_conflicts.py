"""Profile validation is independent of mapping insertion order."""

import numpy as np
import pytest

import pipegrid


@pytest.mark.parametrize("reverse", [False, True])
def test_control_conflict(ring: pipegrid.Network, reverse: bool) -> None:
    fields = [("dt_k", [20, 20]), ("return_c", [np.nan, 45])]
    profiles = {"consumers": dict(reversed(fields) if reverse else fields)}
    for run in (
        lambda: ring.batch_output_bytes(profiles),
        lambda: ring.solve_batch(profiles),
        lambda: ring.check_service(profiles),
        lambda: ring.lowest_supply(profiles, floor_c=50, ceiling_c=95),
    ):
        with pytest.raises(pipegrid.InvalidNetworkError) as exc:
            run()
        problems = exc.value.problems
        assert len(problems) == 1
        assert problems[0]["index"] == 0
        assert all(part in problems[0]["rule"] for part in ("dt_k", "return_c", "scenario 1"))


def test_repeated_id(ring: pipegrid.Network) -> None:
    with pytest.raises(pipegrid.InvalidNetworkError, match="duplicate"):
        ring.solve_batch({"consumers": {"id": [0, 0], "heat_kw": [[20, 30]]}})
    with pytest.raises(pipegrid.InvalidNetworkError, match="duplicate"):
        ring.check_service({"plants": {"id": [0, 0], "lift_bar": [2]}})


def test_control_switch() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=3)
    net.consumer(s, r, heat_kw=10, dt_k=10, min_supply_c=65)
    profiles = {"consumers": {"dt_k": [20, np.nan, np.nan], "return_c": [np.nan, 45, np.nan]}}
    result = net.solve_batch(profiles)
    np.testing.assert_allclose(result.consumers["t_out_c"][:, 0], [60, 45, 70])
    assert net.check_service(profiles).status == "met"
    assert net.lowest_supply(profiles, floor_c=55, ceiling_c=95).failed == 0
