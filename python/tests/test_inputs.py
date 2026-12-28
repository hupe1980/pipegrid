"""What users pass: data frames, masked arrays, numpy scalars, copies, threads, Ctrl-C."""

from __future__ import annotations

import copy
import os
import pickle
import signal
import subprocess
import sys
import textwrap
import threading
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import polars as pl
import pytest

import pipegrid


def street(names: tuple[str | None, ...] = ("a", "b", "c")) -> pipegrid.Network:
    net = pipegrid.Network()
    s, r = net.junctions(2)
    net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=2)
    for name in names:
        net.consumer(s, r, heat_kw=10, dt_k=20, name=name)
    return net


def heat(net: pipegrid.Network, values: Any, **more: Any) -> list[list[float]]:
    run = net.solve_batch({"consumers": {"heat_kw": values, **more}})
    return [[round(v, 6) for v in row] for row in run.consumers["heat_kw"].tolist()]


def test_columns_select_by_name_or_id() -> None:
    net = street()
    rows = [[1.0, 2.0], [3.0, 4.0]]
    expected = [[2, 10, 1], [4, 10, 3]]
    assert heat(net, pd.DataFrame(rows, columns=["c", "a"])) == expected
    assert heat(net, pl.DataFrame(rows, schema=["c", "a"], orient="row")) == expected
    assert heat(net, pd.DataFrame(rows, columns=[2, 0])) == expected
    # The ids may be repeated, but not contradicted.
    assert heat(net, pd.DataFrame(rows, columns=[2, 0]), id=[2, 0]) == expected
    with pytest.raises(ValueError, match="other elements than 'id'"):
        heat(net, pd.DataFrame(rows), id=[2, 0])
    assert heat(net, pd.DataFrame(rows).to_numpy(), id=[2, 0]) == expected


def test_labels_that_do_not_fit() -> None:
    rows = [[1.0, 2.0]]
    with pytest.raises(ValueError, match="no element has the name 'x'"):
        heat(street(), pd.DataFrame(rows, columns=["a", "x"]))
    with pytest.raises(ValueError, match="2 elements have the name 'a'"):
        heat(street(("a", "a", None)), pd.DataFrame(rows, columns=["a", "b"]))
    with pytest.raises(ValueError, match="neither ids nor names"):
        heat(street(), pd.DataFrame(rows, columns=["a", 1]))


def test_missing_values_are_never_filled_in() -> None:
    net = street()
    masked = np.ma.MaskedArray([1.0, 2.0], mask=[False, True])
    nullable = pd.DataFrame({"a": pd.array([1, None], dtype="Int64")})
    for values in (masked, nullable, [1.0, None], pl.DataFrame({"a": [1, None]})):
        with pytest.raises(pipegrid.InvalidNetworkError, match="no value in scenario 1"):
            heat(net, values)


@pytest.mark.parametrize(
    "values", [["1", "2"], np.array(["2024-01-01"], "M8[D]"), [1.0, "x"], [1j]]
)
def test_only_numbers(values: Any) -> None:
    with pytest.raises(ValueError, match="expected numbers"):
        heat(street(), values)
    with pytest.raises(ValueError, match="readings: expected numbers"):
        pipegrid.Sensor("plants", "t_in_c", 0, values, 1.0)._raw()


def test_profiles_that_say_nothing() -> None:
    net = street()
    with pytest.raises(ValueError, match="'id' without a field"):
        net.solve_batch({"consumers": {"id": [0]}}, scenarios=2)
    with pytest.raises(ValueError, match="no scenarios"):
        heat(net, [])
    with pytest.raises(pipegrid.InvalidNetworkError, match="names no element"):
        heat(net, np.empty((2, 0)), id=[])


def test_scalars_from_numpy_and_data_frames() -> None:
    net = pipegrid.Network(
        ambient_c=np.float32(8),  # type: ignore[arg-type]
        fluid={
            "density_kg_per_m3": np.float32(1000),
            "viscosity_pa_s": np.array(1e-3),
            "heat_capacity_j_per_kgk": np.int64(4186),
        },
    )
    a, b = net.junctions(2)
    row = pd.DataFrame({"name": [np.nan], "on": [np.bool_(True)], "to": [np.int32(b)]}).iloc[0]
    net.pipe(a, row["to"], length_m=1, inner_diameter_mm=80, in_service=row["on"], name=row["name"])
    element = net.element("pipes", 0)
    assert element["to"] == b and "name" not in element
    net.pump(a, b, lift_bar=1.5, in_service=0)  # type: ignore[arg-type]
    pump = net.element("pumps", 0)
    assert pump["lift_bar"] == [1.5, 0, 0] and pump["in_service"] is False
    with pytest.raises(pipegrid.InvalidNetworkError, match="`in_service` must be true or false"):
        net.sink(b, mdot_kg_per_s=1, in_service="yes")  # type: ignore[arg-type]
    with pytest.raises(pipegrid.InvalidNetworkError, match="`name` must be text, is 7"):
        net.sink(b, mdot_kg_per_s=1, name=7)  # type: ignore[arg-type]
    with pytest.raises(pipegrid.InvalidNetworkError, match="network: `ambient_c`"):
        pipegrid.Network(ambient_c=float("nan"))


def test_a_single_table_needs_no_list() -> None:
    assert list(street().solve_batch(scenarios=1, keep="pipes").tables()) == ["pipes"]
    with pytest.raises(TypeError, match="list of columns per table"):
        street().solve_batch(scenarios=1, columns=["p_bar"])  # type: ignore[arg-type]


def test_solver_options_are_checked() -> None:
    with pytest.raises(TypeError, match="'max_iteration'"):
        street().solve(max_iteration=3)  # type: ignore[call-arg]
    with pytest.raises(pipegrid.UnsupportedError, match="temperature tolerance"):
        street().solve_batch(scenarios=1, temperature_tolerance_k=0.0)


def test_copies_are_independent() -> None:
    net = street()
    for other in (net.copy(), copy.copy(net), copy.deepcopy(net), pickle.loads(pickle.dumps(net))):
        assert other.to_json() == net.to_json()
        other.junction()
        assert len(other) == len(net) + 1


def test_building_goes_on_during_a_solve() -> None:
    net = street()
    errors: list[BaseException] = []

    def solve() -> None:
        try:
            for _ in range(10):
                net.solve_batch(scenarios=200)
        except BaseException as e:
            errors.append(e)

    thread = threading.Thread(target=solve)
    thread.start()
    for _ in range(200):
        net.junction()
    thread.join(timeout=30)
    assert not errors and not thread.is_alive()
    assert net.count("junctions") == 202


def test_a_byte_order_mark_is_ignored(tmp_path: Path) -> None:
    path = tmp_path / "net.json"
    path.write_text(street().to_json(), encoding="utf-8-sig")
    assert len(pipegrid.load(path)) == len(street())


@pytest.mark.skipif(os.name == "nt", reason="sends a POSIX signal")
@pytest.mark.parametrize("step", ["None", "60.0"])
def test_ctrl_c_stops_a_long_run(step: str) -> None:
    code = f"""
        import pipegrid
        net = pipegrid.Network()
        s, r = net.junctions(2)
        net.plant(r, s, supply_pressure_bar=6, supply_c=80, lift_bar=2)
        for _ in range(500):
            net.consumer(s, r, heat_kw=10, dt_k=20)
        print("ready", flush=True)
        try:
            net.check_service(scenarios=200_000, time_step_s={step})
        except KeyboardInterrupt:
            print("stopped", flush=True)
    """
    child = subprocess.Popen(
        [sys.executable, "-c", textwrap.dedent(code)], stdout=subprocess.PIPE, text=True
    )
    assert child.stdout is not None and child.stdout.readline() == "ready\n"
    threading.Event().wait(0.5)
    child.send_signal(signal.SIGINT)
    try:
        out, _ = child.communicate(timeout=20)
    finally:
        child.kill()
    assert out == "stopped\n"
