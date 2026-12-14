"""Selection, forecast, validation and inclusive budgets."""

import numpy as np
import pytest

import pipegrid


def test_output_budget(ring: pipegrid.Network) -> None:
    cols = {"junctions": ["p_bar"]}
    profiles = {"consumers": {"heat_kw": np.arange(130.0)[::2]}}
    size = ring.batch_output_bytes(profiles, columns=cols)
    assert size == 65 * 12 * 8
    with pytest.raises(pipegrid.LimitError) as err:
        ring.solve_batch(profiles, columns=cols, max_output_bytes=size - 1)
    assert (err.value.actual, err.value.limit) == (size, size - 1)
    result = ring.solve_batch(profiles, columns=cols, max_output_bytes=size)
    assert list(result.junctions) == ["p_bar"]
    full = ring.solve_batch(profiles, keep=["junctions"])
    assert result.junctions["p_bar"].nbytes == size
    assert result.junctions["p_bar"].tobytes() == full.junctions["p_bar"].tobytes()
    assert ring.solve_batch(scenarios=1, columns={}, max_output_bytes=0).tables() == {}


def test_bad_projection(ring: pipegrid.Network) -> None:
    for names in [["bad\x1b"], ["p_bar", "p_bar"], ["name"]]:
        with pytest.raises(pipegrid.InvalidNetworkError) as err:
            ring.batch_output_bytes(scenarios=2, columns={"junctions": names})
        assert "\x1b" not in str(err.value)
    with pytest.raises(pipegrid.InvalidNetworkError):
        ring.solve_batch(scenarios=1, keep=[], columns={})
    with pytest.raises(ValueError):
        ring.solve_batch(scenarios=1, max_output_bytes=-1)
