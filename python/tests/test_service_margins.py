"""Separate witnesses, effective targets and coverage at fixed plant settings."""

import numpy as np
import pytest

import pipegrid


def test_coverage() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    for t, dp in [(71, 1.9), (69, 2.3)]:
        a, b = net.junctions(2)
        net.pipe(s, a, length_m=0, inner_diameter_mm=80)
        net.pipe(b, r, length_m=0, inner_diameter_mm=80)
        net.consumer(a, b, heat_kw=100, dt_k=20, min_supply_c=t, min_dp_bar=dp)
    assert net.check_service().status == "violated"
    report = net.check_service({"consumers": {"heat_kw": [100, 100, 0, -1]}})
    assert report.status == "incomplete"
    assert (report.failed, report.unconstrained) == (1, 1)
    assert isinstance(report.errors[3], pipegrid.InvalidNetworkError)
    for group in (report.temperature, report.pressure):
        assert (group.worst, group.checked, group.violated) == (0, 2, 2)
        np.testing.assert_array_equal(group.valid, [True, True, False, False])
        np.testing.assert_array_equal(group["checked"], [2, 2, 0, -1])
        assert not group["consumer"].flags.writeable
    assert report.temperature["margin_k"][0] == pytest.approx(-1)
    assert report.pressure["margin_bar"][0] == pytest.approx(-0.3)
    assert report.temperature["consumer"][0] == 0
    assert report.pressure["consumer"][0] == 1
    assert report.temperature["consumer"][2] == -1
    with pytest.raises(pipegrid.UnsupportedError):
        pipegrid.Network(fluid="methane").check_service()


def test_year_matches_full_scan_with_failures_and_ties() -> None:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=70)
    for _ in range(2):
        net.consumer(s, r, heat_kw=100, dt_k=20, min_dp_bar=2.1, min_supply_c=71)
    heat = np.full(8760, 100.0)
    heat[64] = -1
    heat[65] = 0
    profiles = {"consumers": {"heat_kw": heat}}
    report = net.check_service(profiles, threads=3)
    full = net.solve_batch(profiles, threads=1)
    assert report.errors.keys() == full.errors.keys() == {64}
    assert (report.met, report.violated, report.failed, report.unconstrained) == (0, 8758, 1, 1)
    for group, field, target, column in (
        (report.temperature, "t_in_c", 71, "margin_k"),
        (report.pressure, "dp_bar", 2.1, "margin_bar"),
    ):
        valid = full.ok & (heat > 0)
        np.testing.assert_array_equal(group.valid, valid)
        margins = full.consumers[field][valid] - target
        np.testing.assert_allclose(group[column][valid], margins.min(axis=1), atol=1e-10, rtol=0)
        np.testing.assert_array_equal(group["consumer"][valid], margins.argmin(axis=1))
        assert group.checked == group.violated == 8758
        # The first hour with the least margin.
        assert group.worst == np.flatnonzero(valid)[margins.min(axis=1).argmin()]


def test_summary_without_details() -> None:
    from unittest.mock import Mock

    native = Mock()
    native.status.return_value = "incomplete"
    native.counts.return_value = (4, 3, 2, 1)
    report = pipegrid.ServiceReport(native)
    assert (report.met, report.violated, report.failed, report.unconstrained) == (4, 3, 2, 1)
    assert len(report) == 10 and "10 scenarios" in repr(report)
    native.table.assert_not_called()
    native.errors.assert_not_called()
    native.errors.return_value = []
    assert report.errors is report.errors
    native.errors.assert_called_once()
    native.table.assert_not_called()
