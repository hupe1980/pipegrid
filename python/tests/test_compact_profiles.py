"""One value per time step stays compact through the native boundary."""

import numpy as np
import pytest

import pipegrid


def test_shared(ring: pipegrid.Network) -> None:
    values = np.array([100.0, 0.0, np.nan, 0.0, 120.0])[::2]
    shared = {"consumers": {"id": [2, 0], "heat_kw": values}}
    dense = {"consumers": {"id": [2, 0], "heat_kw": np.repeat(values[:, None], 2, axis=1)}}
    assert ring.batch_output_bytes(shared, max_scenarios=3) == ring.batch_output_bytes(dense)
    assert (
        ring.solve_batch(shared, keep=["junctions"]).junctions["p_bar"].tobytes()
        == ring.solve_batch(dense, keep=["junctions"]).junctions["p_bar"].tobytes()
    )
    for p in (shared, dense):
        assert ring.check_service(p).status == ring.check_service(dense).status
        curve = ring.lowest_supply(p, floor_c=75, ceiling_c=95)
        assert (
            curve.solution(1).junctions["p_bar"].tobytes()
            == ring.lowest_supply(dense, floor_c=75, ceiling_c=95)
            .solution(1)
            .junctions["p_bar"]
            .tobytes()
        )


def test_preflight(ring: pipegrid.Network) -> None:
    for count in (None, 3):
        with pytest.raises(pipegrid.LimitError) as exc:
            ring.batch_output_bytes(
                {"consumers": {"heat_kw": np.array(["bad"] * 3)}}, scenarios=count, max_scenarios=2
            )
        assert (exc.value.actual, exc.value.limit) == (3, 2)
    for ids in ([1.2], [-1], [[1]], [True], [True, 1]):
        with pytest.raises(ValueError, match="id"):
            ring.solve_batch({"consumers": {"id": ids, "heat_kw": [1]}})
    with pytest.raises(pipegrid.InvalidNetworkError) as err:
        ring.solve_batch({"consumers": {"bad\nname": [1]}})
    assert "bad\nname" not in str(err.value)
