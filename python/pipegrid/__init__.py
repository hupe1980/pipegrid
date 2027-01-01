"""Simulate district heating, gas and water networks, backed by the Rust crate ``pipegrid``.

    >>> import pipegrid
    >>> net = pipegrid.Network()
    >>> a, b = net.junctions(2)
    >>> net.feed(a, pressure_bar=3, temperature_c=70)
    0
    >>> net.pipe(a, b, length_m=200, inner_diameter_mm=80)
    0
    >>> net.sink(b, mdot_kg_per_s=2)
    0
    >>> round(float(net.solve().junctions["p_bar"][b]), 4)
    2.9525

Keyword arguments include units and follow pipegrid JSON. Load pipegrid or
pandapipes JSON with :func:`load` or :func:`loads`, or import a pandapipes
object with :func:`from_pandapipes`. Water networks in EPANET's INP format are in
:mod:`pipegrid.epanet`. Results use read-only NumPy arrays.
Solver errors inherit from :class:`Error`.
"""

from __future__ import annotations

import json
import math
import operator
import os
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    NamedTuple,
    TypeAlias,
    TypedDict,
    TypeVar,
    Unpack,
    cast,
)

import numpy as np
import numpy.typing as npt

from . import _native
from ._native import (
    Error,
    InfeasibleError,
    InterruptedSeriesError,
    InvalidNetworkError,
    LimitError,
    NotConvergedError,
    ParseError,
    UnsuppliedError,
    UnsupportedError,
    __version__,
)

if TYPE_CHECKING:
    import pandas
    import polars

__all__ = [
    "BatchSolution",
    "BatchTable",
    "Calibration",
    "Error",
    "Factor",
    "InfeasibleError",
    "InterruptedSeriesError",
    "InvalidNetworkError",
    "LimitError",
    "Network",
    "NotConvergedError",
    "ParseError",
    "Report",
    "Score",
    "Sensor",
    "ServiceMargins",
    "ServiceReport",
    "Solution",
    "SolverOptions",
    "Summary",
    "SupplyCurve",
    "Table",
    "UnsuppliedError",
    "UnsupportedError",
    "__version__",
    "epanet",
    "from_pandapipes",
    "load",
    "loads",
]

Quantity: TypeAlias = Literal["heat_loss", "roughness", "demand"]

_DTYPES = {"f8": "<f8", "i8": "<i8", "bool": "?"}
_TABLES = (
    "junctions",
    "pipes",
    "valves",
    "pumps",
    "plants",
    "feeds",
    "sinks",
    "sources",
    "consumers",
)


def _column(dtype: str, payload: Any) -> npt.NDArray[Any]:
    if dtype == "str":
        array = np.array(payload, dtype=object)
        array.flags.writeable = False
        return array
    return np.frombuffer(payload, dtype=_DTYPES[dtype])


_SHOWN = 10  # rows of a printed table


def _cell(value: Any) -> str:
    if value is None:
        return ""
    return f"{value:.6g}" if isinstance(value, float) else str(value)


def _no_column(name: object, columns: Iterable[str]) -> KeyError:
    return KeyError(f"no column {name!r}; use one of {', '.join(columns)}")


class Table(Mapping[str, "npt.NDArray[Any]"]):
    """Columns of read-only NumPy arrays, one row per element in id order.

    Column names carry their unit (``p_bar``, ``mdot_kg_per_s``, ``t_c``); ``NaN`` marks a
    value that does not exist, such as the pressure of an unsupplied junction.
    """

    def __init__(
        self, columns: dict[str, npt.NDArray[Any]] | Callable[[], dict[str, npt.NDArray[Any]]]
    ) -> None:
        self._data = columns

    @property
    def _columns(self) -> dict[str, npt.NDArray[Any]]:
        data = self._data
        if callable(data):
            data = data()
            self._data = data
        return data

    def __getitem__(self, name: str) -> npt.NDArray[Any]:
        columns = self._columns
        if name not in columns:
            raise _no_column(name, columns)
        return columns[name]

    def __contains__(self, name: object) -> bool:
        return name in self._columns

    def __iter__(self) -> Iterator[str]:
        return iter(self._columns)

    def __len__(self) -> int:
        """Number of columns; ``rows`` is the number of rows."""
        return len(self._columns)

    @property
    def rows(self) -> int:
        """Number of rows."""
        return len(next(iter(self._columns.values()), ()))

    def __repr__(self) -> str:
        return f"Table({self.rows} rows: {', '.join(self._columns)})"

    def __str__(self) -> str:
        """The first rows in aligned columns."""
        cells = [
            [name, *(_cell(v) for v in column[:_SHOWN].tolist())] for name, column in self.items()
        ]
        widths = [max(map(len, column)) for column in cells]
        lines = [
            "  ".join(v.rjust(w) for v, w in zip(row, widths, strict=True)).rstrip()
            for row in zip(*cells, strict=True)
        ]
        if self.rows > _SHOWN:
            lines.append(f"… {self.rows - _SHOWN} more rows")
        return "\n".join(lines)

    def to_pandas(self) -> pandas.DataFrame:
        """A pandas DataFrame (needs pandas)."""
        import pandas

        return pandas.DataFrame(dict(self._columns))

    def to_polars(self) -> polars.DataFrame:
        """A polars DataFrame (needs polars)."""
        import polars

        return polars.DataFrame(
            [
                polars.Series(name, column.tolist(), dtype=polars.String)
                if column.dtype == object
                else polars.Series(name, column)
                for name, column in self._columns.items()
            ]
        )


class Summary(TypedDict):
    """The figures a planner looks at first; ids are ``None`` when there is no such element."""

    plant_heat_kw: float
    consumer_heat_kw: float
    heat_loss_kw: float
    stored_heat_kw: float
    unmet_heat_kw: float
    boundary_heat_kw: float | None
    heat_residual_kw: float | None
    pump_power_kw: float
    worst_consumer: int | None
    worst_consumer_dp_bar: float | None
    max_velocity_pipe: int | None
    max_velocity_m_per_s: float | None
    min_pressure_junction: int | None
    min_pressure_bar: float | None


class Report(TypedDict):
    """How a solution was computed."""

    version: str
    method: str
    pressure_tolerance_pa: float
    temperature_tolerance_k: float
    coupling_iterations: int
    hydraulic_iterations: int
    residuals_pa: list[float]
    coupling_changes: list[float]
    """Largest change of every coupling iteration: K for a liquid, Pa for a gas."""


class SolverOptions(TypedDict, total=False):
    """Tolerances and iteration limits every solving method takes as keyword arguments."""

    pressure_tolerance_pa: float
    """Largest pressure residual (default 1 mPa)."""
    temperature_tolerance_k: float
    """Largest distance of a temperature from its fixed point (default 0.1 mK)."""
    max_iterations: int
    """Limit of each hydraulic solve (default 100)."""
    max_coupling_iterations: int
    """Limit of the coupling of hydraulics and temperatures (default 100); a steady state of a
    liquid may take 5 times as many, a step of a series with ``time_step_s`` 20 times."""


def _count(value: Any, name: str, bits: int = 32) -> int | None:
    """A whole number the crate can hold, or ``None``."""
    if value is None:
        return None
    n = operator.index(value)
    if not 0 <= n < 2**bits:
        raise ValueError(f"{name}: expected a whole number from 0 to 2**{bits} - 1, not {n}")
    return n


def _solver(options: SolverOptions) -> _native._RawOptions:
    unknown = options.keys() - SolverOptions.__annotations__.keys()
    if unknown:
        raise TypeError(f"unexpected keyword argument {min(unknown)!r}")
    return (
        options.get("pressure_tolerance_pa"),
        options.get("temperature_tolerance_k"),
        _count(options.get("max_iterations"), "max_iterations"),
        _count(options.get("max_coupling_iterations"), "max_coupling_iterations"),
    )


_T = TypeVar("_T")


class _Tables(Generic[_T]):
    """One property per element table."""

    def table(self, name: str) -> _T:
        raise NotImplementedError

    @property
    def junctions(self) -> _T:
        """Pressure ``p_bar`` and temperature ``t_c`` of every junction."""
        return self.table("junctions")

    @property
    def pipes(self) -> _T:
        """Mass flow, velocity, pressure drop, temperatures and heat loss of every pipe."""
        return self.table("pipes")

    @property
    def valves(self) -> _T:
        """Mass flow and pressure drop of every valve."""
        return self.table("valves")

    @property
    def pumps(self) -> _T:
        """Mass flow, lift and power of every pump."""
        return self.table("pumps")

    @property
    def plants(self) -> _T:
        """Mass flow, pressures, temperatures, heat and pump power of every plant."""
        return self.table("plants")

    @property
    def feeds(self) -> _T:
        """Mass flow delivered by every feed."""
        return self.table("feeds")

    @property
    def sinks(self) -> _T:
        """Flow of every sink with the pressure and temperature at its junction."""
        return self.table("sinks")

    @property
    def sources(self) -> _T:
        """Flow of every source with the pressure at its junction and its temperature."""
        return self.table("sources")

    @property
    def consumers(self) -> _T:
        """Mass flow, temperatures, differential pressure and heat of every consumer."""
        return self.table("consumers")


class Solution(_Tables[Table]):
    """A converged steady state: one :class:`Table` per element kind, a summary, a report."""

    def __init__(self, native: _native.Solution) -> None:
        self._native = native
        self._tables: dict[str, Table] = {}

    def service(self) -> ServiceReport:
        """Check consumer targets on this solved liquid network without another solve."""
        return ServiceReport(self._native.service())

    def gas(self, junction: int) -> dict[str, float] | None:
        """The mole fractions of the gas at a junction; ``None`` if it is unsupplied or the
        network's fluid has no composition. ``fluid={"composition": ...}`` takes them."""
        return self._native.gas(_junction(junction))

    def _route(self, junction: int, from_: bool) -> Table | None:
        columns = self._native.route(_junction(junction), from_)
        return None if columns is None else Table({c: _column(d, v) for c, d, v in columns})

    def route_to(self, junction: int) -> Table | None:
        """The way most of the water or gas took to a junction, one row per junction from the
        plant, feed, source or consumer it came from: ``distance_m``, ``p_bar``, ``t_c`` and
        the element that leads there (``via``, ``via_id``). ``None`` if it is unsupplied."""
        return self._route(junction, False)

    def route_from(self, junction: int) -> Table | None:
        """The way most of the water or gas takes from a junction, listed from its far end:
        the plant, sink or consumer it goes to. Same columns as :meth:`route_to`, so a
        consumer's supply and return share one axis."""
        return self._route(junction, True)

    def table(self, name: str) -> Table:
        """The table ``junctions``, ``pipes``, ``valves``, ``pumps``, ``plants``, ``feeds``,
        ``sinks``, ``sources`` or ``consumers``."""
        if name not in self._tables:
            columns = self._native.table(name)
            self._tables[name] = Table({c: _column(dtype, data) for c, dtype, data in columns})
        return self._tables[name]

    def tables(self) -> dict[str, Table]:
        """Every table by name."""
        return {name: self.table(name) for name in _TABLES}

    @property
    def summary(self) -> Summary:
        """Plant heat, consumer heat, heat loss and pump power (kW); the worst consumer, the
        fastest pipe and the lowest pressure with their ids. ``stored_heat_kw``, the heat the
        pipes take up, and ``unmet_heat_kw`` are 0 without a time step."""
        row = {c: _column(d, data)[0].item() for c, d, data in self._native.summary()}
        # Missing values: NaN, and -1 for an id.
        return cast(
            Summary,
            {c: None if (v == -1 if isinstance(v, int) else v != v) else v for c, v in row.items()},
        )

    @property
    def report(self) -> Report:
        """Crate version, method, tolerances reached, iteration counts and residuals."""
        return cast(Report, self._native.report())

    def __repr__(self) -> str:
        r = self.report
        return (
            f"Solution({r['hydraulic_iterations']} hydraulic and "
            f"{r['coupling_iterations']} coupling iterations)"
        )


def _scenario_index(k: int, count: int) -> int:
    k = operator.index(k)
    if k < 0:
        k += count
    if not 0 <= k < count:
        raise IndexError("scenario out of range")
    return k


def _junction(j: int) -> int:
    j = operator.index(j)
    if not 0 <= j < 2**64:
        raise IndexError(f"junction {j} does not exist")
    return j


class BatchTable(Mapping[str, "npt.NDArray[np.float64]"]):
    """The numeric columns of one table over a batch: read-only arrays of shape
    ``(scenarios, rows)``, ``NaN`` where a scenario failed or a value does not exist.
    Tables from a batch retain its native results and cache each column on first access."""

    def __init__(
        self, batch: _native.BatchSolution, name: str, rows: int, names: list[str]
    ) -> None:
        self._source = (batch, name)
        self._scenarios = len(batch)
        self._rows = rows
        self._names = tuple(names)
        self._columns: dict[str, npt.NDArray[np.float64]] = {}

    def _read(self, name: str, k: int | None) -> npt.NDArray[np.float64]:
        batch, table = self._source
        return np.frombuffer(batch.column(table, name, k), dtype="<f8")

    def __getitem__(self, name: str) -> npt.NDArray[np.float64]:
        if name not in self._names:
            raise _no_column(name, self._names)
        if name not in self._columns:
            self._columns[name] = self._read(name, None).reshape(self._scenarios, self._rows)
        return self._columns[name]

    def __contains__(self, name: object) -> bool:
        return name in self._names

    def __iter__(self) -> Iterator[str]:
        return iter(self._names)

    def __len__(self) -> int:
        """Number of columns."""
        return len(self._names)

    @property
    def scenarios(self) -> int:
        """Number of scenarios (the first dimension)."""
        return self._scenarios

    @property
    def rows(self) -> int:
        """Number of elements (the second dimension)."""
        return self._rows

    def scenario(self, k: int) -> Table:
        """Read only scenario ``k`` as a :class:`Table`. Negative indices count from the end."""
        k = _scenario_index(k, self._scenarios)
        return Table({name: self._read(name, k) for name in self})

    def __repr__(self) -> str:
        columns = ", ".join(self._names)
        return f"BatchTable({self._scenarios} scenarios, {self._rows} rows: {columns})"


class BatchSolution(_Tables[BatchTable]):
    """The solutions of a batch: the summary of every scenario, the kept tables as
    ``(scenarios, rows)`` arrays, and the error of every failed scenario."""

    def __init__(self, native: _native.BatchSolution) -> None:
        self._native = native
        self._tables: dict[str, BatchTable] = {}
        self._kept = tuple(native.kept())
        self._summary: Table | None = None

    def __len__(self) -> int:
        """Number of scenarios."""
        return len(self._native)

    @property
    def ok(self) -> npt.NDArray[np.bool_]:
        """Per scenario: whether it solved."""
        return np.frombuffer(self._native.ok(), dtype="?")

    @property
    def failed(self) -> int:
        """Number of failed scenarios."""
        return self._native.failed()

    def error(self, k: int) -> Error | None:
        """Return the stored error at index k, or None on success."""
        return self._native.error(_scenario_index(k, len(self)))

    @cached_property
    def errors(self) -> dict[int, Error]:
        """The error of every failed scenario, by scenario."""
        return dict(self._native.errors())

    def summary_at(self, k: int) -> Table:
        """Copy the stored summary and iteration counts for one scenario without replay."""
        columns = self._native.summary(_scenario_index(k, len(self)))
        return Table({c: _column(d, data) for c, d, data in columns})

    @property
    def summary(self) -> Table:
        """One row per scenario: the columns of :attr:`Solution.summary` plus the iteration
        counts. Failed scenarios have zero iterations, ``NaN`` measurements and ``-1`` IDs."""
        if self._summary is None:
            self._summary = Table(
                {c: _column(dtype, data) for c, dtype, data in self._native.summary()}
            )
        return self._summary

    def table(self, name: str) -> BatchTable:
        """A kept table (see ``keep`` of :meth:`Network.solve_batch`)."""
        if name not in self._tables:
            got = self._native.table(name)
            if got is None:
                kept = ", ".join(self._kept) or "none"
                raise KeyError(
                    f"the table {name!r} was not kept (kept: {kept}); pass keep=(..., {name!r})"
                )
            rows, columns = got
            self._tables[name] = BatchTable(self._native, name, rows, columns)
        return self._tables[name]

    def tables(self) -> dict[str, BatchTable]:
        """Every kept table by name."""
        return {name: self.table(name) for name in self._kept}

    def solution(self, k: int) -> Solution:
        """Every table of scenario ``k``, solved again to the same bits from a nearby start."""
        return Solution(self._native.solution(_scenario_index(k, len(self))))

    def __repr__(self) -> str:
        kept = ", ".join(self._kept) or "no tables"
        return f"BatchSolution({len(self)} scenarios, {self.failed} failed; kept: {kept})"


class ServiceMargins(Table):
    """Minimum margins by scenario. Counts on this object refer to scenarios.
    The checked and violated columns count consumers in each scenario.
    """

    def __init__(self, native: _native.ServiceReport, pressure: bool) -> None:
        super().__init__(lambda: {c: _column(d, v) for c, d, v in native.table(pressure)})
        self.checked, self.violated, self.worst = native.coverage(pressure)
        self._rows = sum(native.counts())

    @property
    def rows(self) -> int:
        """Number of scenarios, including failed solves."""
        return self._rows

    def __repr__(self) -> str:
        return (
            f"ServiceMargins({self.rows} scenarios, {self.checked} checked, "
            f"{self.violated} violated, worst={self.worst})"
        )

    @cached_property
    def valid(self) -> npt.NDArray[np.bool_]:
        """Read-only mask of scenarios with a measured minimum."""
        return np.frombuffer((self["consumer"] >= 0).tobytes(), dtype=np.bool_)


class ServiceReport:
    """Count each scenario once as met, violated, failed or unconstrained."""

    def __init__(self, native: _native.ServiceReport) -> None:
        self._native = native
        self.status = native.status()
        self.met, self.violated, self.failed, self.unconstrained = native.counts()
        self._rows = self.met + self.violated + self.failed + self.unconstrained

    def scenario(self, k: int) -> ServiceReport:
        """Copy one scenario without replay. Its measurements or error are at index zero."""
        return ServiceReport(self._native.scenario(_scenario_index(k, len(self))))

    @cached_property
    def errors(self) -> dict[int, Error]:
        """Failed scenarios by index."""
        return dict(self._native.errors())

    @cached_property
    def temperature(self) -> ServiceMargins:
        """Supply temperature margins by scenario."""
        return ServiceMargins(self._native, False)

    @cached_property
    def pressure(self) -> ServiceMargins:
        """Differential pressure margins by scenario."""
        return ServiceMargins(self._native, True)

    def __len__(self) -> int:
        return self._rows

    def __repr__(self) -> str:
        return (
            f"ServiceReport({self.status}, {len(self)} scenarios, {self.violated} violated, "
            f"{self.failed} failed, {self.unconstrained} unconstrained)"
        )


def _indices(ids: Any, field: str) -> list[int] | None:
    if ids is None:
        return None
    targets = np.asarray(ids, dtype=object)
    if targets.ndim != 1 or any(
        isinstance(i, bool) or not isinstance(i, (int, np.integer)) or not 0 <= i < 2**64
        for i in targets
    ):
        raise ValueError(f"{field}: expected a vector of element ids, integers from 0")
    return [int(i) for i in targets]


def _is_missing(value: Any) -> bool:
    return value is None or type(value).__name__ in ("NAType", "NaTType")


def _floats(values: Any, where: str) -> npt.NDArray[np.float64]:
    """Numbers as float64, missing ones (masked, ``None``, ``pandas.NA``) as ``NaN``."""
    if isinstance(values, np.ma.MaskedArray):
        return _floats(values.data, where) + np.where(np.ma.getmaskarray(values), np.nan, 0.0)
    a = np.asarray(values)
    if a.dtype.kind == "O":
        flat = [math.nan if _is_missing(v) else v for v in a.ravel()]
        wrong = next(
            (v for v in flat if not isinstance(v, int | float | np.number | np.bool_)), None
        )
        if wrong is not None:
            raise ValueError(f"{where}: expected numbers, found {wrong!r}")
        a = np.array(flat, dtype="<f8").reshape(a.shape)
    if a.dtype.kind not in "biuf":
        raise ValueError(f"{where}: expected numbers, not {a.dtype}")
    return a.astype("<f8", copy=False)


def _selection(columns: Mapping[str, Sequence[str]] | None) -> list[tuple[str, str]] | None:
    if columns is None:
        return None
    if not isinstance(columns, Mapping) or any(isinstance(c, str) for c in columns.values()):
        raise TypeError('give a list of columns per table, e.g. {"junctions": ["p_bar"]}')
    return [(kind, name) for kind, names in columns.items() for name in names]


def _kept(keep: str | Sequence[str] | None) -> list[str] | None:
    return keep if keep is None else [keep] if isinstance(keep, str) else list(keep)


class SupplyCurve:
    """The answer of :meth:`Network.lowest_supply`: per scenario the lowest supply
    temperature, what sets it, and the summary of the network at it."""

    def __init__(self, native: _native.SupplyCurve) -> None:
        self._native = native
        self._table: Table | None = None

    def __len__(self) -> int:
        """Number of scenarios."""
        return len(self._native)

    @property
    def table(self) -> Table:
        """One row per scenario: ``supply_c``, ``set_by``, ``consumer``, ``solves`` and the
        columns of :attr:`BatchSolution.summary` at the answer; ``NaN``, ``-1`` and
        ``None`` where a scenario has no answer."""
        if self._table is None:
            self._table = Table({c: _column(d, data) for c, d, data in self._native.table()})
        return self._table

    @property
    def supply_c(self) -> npt.NDArray[np.float64]:
        """The lowest supply temperature in °C; ``NaN`` where a scenario has none."""
        return self.table["supply_c"]

    @property
    def set_by(self) -> npt.NDArray[Any]:
        """What sets it: ``"supply"`` (a consumer's ``min_supply_c``), ``"dp"`` (its
        ``min_dp_bar``), ``"infeasible"`` (the network cannot work below) or ``"floor"``.
        Failed scenarios have ``None``."""
        return self.table["set_by"]

    @property
    def consumer(self) -> npt.NDArray[np.int64]:
        """The id of the consumer that sets it; ``-1`` where none does or without an answer."""
        return self.table["consumer"]

    @property
    def ok(self) -> npt.NDArray[np.bool_]:
        """Per scenario: whether it has an answer."""
        return np.frombuffer(self._native.ok(), dtype="?")

    @property
    def failed(self) -> int:
        """Number of scenarios without an answer."""
        return self._native.failed()

    def point(self, k: int) -> Table:
        """Copy one stored supply answer and its summary without replay."""
        columns = self._native.table(_scenario_index(k, len(self)))
        return Table({c: _column(d, data) for c, d, data in columns})

    def service(self, k: int | None = None) -> ServiceReport:
        """Read margins for all answers or one scenario at row zero, without replay."""
        index = None if k is None else _scenario_index(k, len(self))
        return ServiceReport(self._native.service(index))

    def error(self, k: int) -> Error | None:
        """Return the stored error at index k, or None on success."""
        return self._native.error(_scenario_index(k, len(self)))

    @cached_property
    def errors(self) -> dict[int, Error]:
        """The error of every scenario without an answer, by scenario."""
        return dict(self._native.errors())

    def solution(self, k: int) -> Solution:
        """Replay one independent search or up to 64 time steps for the served trial at ``k``."""
        return Solution(self._native.solution(_scenario_index(k, len(self))))

    def to_pandas(self) -> pandas.DataFrame:
        """:attr:`table` as a pandas DataFrame (needs pandas)."""
        return self.table.to_pandas()

    def __repr__(self) -> str:
        return f"SupplyCurve({len(self)} scenarios, {self.failed} without an answer)"


_IDS = {"from", "to", "inlet", "outlet", "junction"}
_FLAGS = {"in_service", "open"}


def _invalid(kind: str, field: str, rule: str, fix: str) -> InvalidNetworkError:
    error = InvalidNetworkError(f"1 problem in the network:\n  - {kind}: `{field}` {rule}; {fix}")
    error.kind = "invalid"
    error.problems = [
        {"element": kind, "index": None, "name": None, "field": field, "rule": rule, "fix": fix}
    ]
    return error


def _value(value: Any, kind: str, field: str) -> Any:
    """A field as JSON has it: numpy scalars unwrapped, the type the field needs."""
    if isinstance(value, np.generic) or (isinstance(value, np.ndarray) and value.ndim == 0):
        value = value.item()
    if field == "name":
        # A missing cell of a data frame.
        if _is_missing(value) or (isinstance(value, float) and math.isnan(value)):
            return None
        if not isinstance(value, str):
            raise _invalid(kind, field, f"must be text, is {value!r}", "convert it with str()")
        return value
    if field in _FLAGS:
        if isinstance(value, bool) or value in (0, 1):
            return bool(value)
        raise _invalid(kind, field, f"must be true or false, is {value!r}", "give True or False")
    if field in _IDS:
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            fix = "give the id its junction() returned"
            raise _invalid(kind, field, f"must be a junction id, is {value!r}", fix)
        return value
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise _invalid(kind, field, f"must be a number, is {value!r}", "give a number")
    if not math.isfinite(value):
        raise _invalid(kind, field, f"is {value}", "give a finite number")
    return value


def _curve(lift: Any) -> list[Any]:
    """A pump's coefficients; a number is a constant lift."""
    curve = lift if isinstance(lift, Sequence | np.ndarray) else (lift, 0.0, 0.0)
    return [_value(c, "pump", "lift_bar") for c in curve]


# Controls of which an element has exactly one.
_CHOICES = {
    "plant": {"lift_bar", "mdot_kg_per_s"},
    "sink": {"mdot_kg_per_s", "power_kw"},
    "consumer": {"dt_k", "return_c", "mdot_kg_per_s"},
}


def _plain(value: Any, field: str) -> Any:
    """A fluid as JSON has it."""
    if isinstance(value, str):
        return value
    if isinstance(value, Mapping):
        return {str(k): _plain(v, str(k)) for k, v in value.items()}
    if isinstance(value, list | tuple) or (isinstance(value, np.ndarray) and value.ndim > 0):
        return [_plain(v, field) for v in value]
    return _value(value, "fluid", field)


@dataclass(frozen=True, eq=False)
class Sensor:
    """Readings of a numeric result column at one element, one per scenario or step.

    ``Sensor("plants", "t_in_c", 0, readings, sigma=0.2)`` is a return thermometer at plant 0
    that is right to about 0.2 K (one standard deviation). ``NaN`` marks a missing reading."""

    table: str
    column: str
    id: int
    readings: npt.ArrayLike
    sigma: float

    def _raw(self) -> tuple[str, str, int, bytes, float]:
        readings = _floats(self.readings, "readings")
        if readings.ndim != 1:
            raise ValueError(f"readings: shape (scenarios,), not {readings.shape}")
        ids = _indices([self.id], "Sensor.id")
        assert ids is not None
        return self.table, self.column, ids[0], readings.tobytes(), float(self.sigma)


class Score(NamedTuple):
    """How far the model is from a sensor, in the column's unit; errors are model minus reading."""

    readings: int
    bias: float
    mae: float
    rmse: float
    worst_scenario: int
    worst_error: float


class Factor(NamedTuple):
    """A fitted factor and its standard error."""

    value: float
    std_error: float


class Calibration:
    """The result of :meth:`Network.calibrate`."""

    network: Network
    """The network with the factors applied."""
    factors: dict[str, Factor]
    """The factor of every group."""
    scores: list[Score]
    """The remaining error of every sensor, in order."""
    misfit: float
    """Root mean square residual in units of sigma: about 1 when the model explains the
    readings to within the sensors' noise."""
    iterations: int
    """Iterations taken."""

    def __init__(
        self,
        network: Network,
        factors: dict[str, Factor],
        scores: list[Score],
        misfit: float,
        iterations: int,
        demand: list[tuple[list[int], float]],
    ) -> None:
        self.network = network
        self.factors = factors
        self.scores = scores
        self.misfit = misfit
        self.iterations = iterations
        self._demand = demand

    def correct(self, profiles: Mapping[str, Mapping[str, Any]]) -> dict[str, dict[str, Any]]:
        """Apply the demand factors to the ``heat_kw`` profile of any schedule for
        :attr:`network`. Demand from the network itself or through ``heat_factor`` is
        corrected already."""
        out = {kind: dict(fields) for kind, fields in profiles.items()}
        fields = out.get("consumers", {})
        if self._demand and "heat_kw" in fields:
            ids, heat = self.network._series("consumers", "heat_kw", fields["heat_kw"], fields)
            if ids is None:
                ids = list(range(self.network.count("consumers")))
            scale = np.ones(len(ids))
            for consumers, factor in self._demand:
                scale[np.isin(ids, consumers)] = factor
            heat = (heat[:, None] if heat.ndim == 1 else heat) * scale
            frame = fields["heat_kw"]
            if hasattr(frame, "columns"):  # its columns name the consumers
                heat = type(frame)(dict(zip(frame.columns, heat.T, strict=True)))
            fields["heat_kw"] = heat
        return out

    def __repr__(self) -> str:
        factors = ", ".join(
            f"{name}={f.value:.4g}±{f.std_error:.2g}" for name, f in self.factors.items()
        )
        return f"Calibration({factors}; misfit {self.misfit:.3g})"


class Network:
    """A district-heating or gas network to build, load, save and solve.

    Element methods take junction ids positionally and everything else as keyword arguments
    named as in pipegrid JSON; each returns the new element's id. Values are checked when the
    network is solved, all problems at once.
    """

    # A misspelt attribute is an error.
    __slots__ = ("__weakref__", "_native")

    def __init__(
        self, *, ambient_c: float = 10.0, fluid: str | Mapping[str, Any] = "water"
    ) -> None:
        """An empty network. ``fluid`` is ``"water"``, ``"methane"``, ``"hydrogen"``, a
        liquid given as a mapping with ``density_kg_per_m3``, ``viscosity_pa_s`` and
        ``heat_capacity_j_per_kgk``, a gas analysis in mole fractions such as
        ``{"composition": {"methane": 0.8, "hydrogen": 0.2}}``, or a gas given as a mapping
        with ``normal_density_kg_per_m3`` (at 0 °C and 1.01325 bar) and ``viscosity_pa_s``.
        A gas flows at ``ambient_c``, the ground temperature."""
        header = {
            "format": "pipegrid",
            "version": 1,
            "fluid": _plain(fluid, "fluid"),
            "ambient_c": _value(ambient_c, "network", "ambient_c"),
        }
        self._native = _native.Network.from_json(json.dumps(header))

    @classmethod
    def _wrap(cls, native: _native.Network) -> Network:
        net = cls.__new__(cls)
        net._native = native
        return net

    @property
    def ambient_c(self) -> float:
        """The temperature around the pipes, °C; a gas flows at it."""
        return self._native.ambient_c

    @ambient_c.setter
    def ambient_c(self, value: float) -> None:
        self._native.ambient_c = float(value)

    def _add(self, kind: str, plain: Mapping[str, Any] | None = None, /, **fields: Any) -> int:
        element = {k: _value(v, kind, k) for k, v in fields.items() if v is not None}
        element.update(plain or {})
        return self._native.add(kind, json.dumps(element))

    def junction(self, *, elevation_m: float = 0.0, name: str | None = None) -> int:
        """Add a junction at ``elevation_m`` above sea level."""
        return self._add("junction", elevation_m=elevation_m, name=name)

    def junctions(self, n: int, *, elevation_m: float = 0.0) -> list[int]:
        """Add ``n`` junctions at ``elevation_m``."""
        return [self.junction(elevation_m=elevation_m) for _ in range(n)]

    def pipe(
        self,
        from_: int,
        to: int,
        /,
        *,
        length_m: float,
        inner_diameter_mm: float,
        roughness_mm: float | None = None,
        heat_loss_w_per_mk: float | None = None,
        ambient_c: float | None = None,
        loss_coefficient: float | None = None,
        wall_capacity_j_per_mk: float | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a pipe (roughness 0.1 mm, no heat loss and the network's ambient by default).
        ``wall_capacity_j_per_mk``, the heat capacity of the wall per metre, slows temperature
        changes in a series with a time step."""
        return self._add(
            "pipe",
            **{"from": from_, "to": to},
            length_m=length_m,
            inner_diameter_mm=inner_diameter_mm,
            roughness_mm=roughness_mm,
            heat_loss_w_per_mk=heat_loss_w_per_mk,
            ambient_c=ambient_c,
            loss_coefficient=loss_coefficient,
            wall_capacity_j_per_mk=wall_capacity_j_per_mk,
            in_service=in_service,
            name=name,
        )

    def valve(
        self,
        from_: int,
        to: int,
        /,
        *,
        diameter_mm: float,
        loss_coefficient: float | None = None,
        open: bool | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a valve (open, no loss by default)."""
        return self._add(
            "valve",
            **{"from": from_, "to": to},
            diameter_mm=diameter_mm,
            loss_coefficient=loss_coefficient,
            open=open,
            in_service=in_service,
            name=name,
        )

    def pump(
        self,
        from_: int,
        to: int,
        /,
        *,
        lift_bar: float | tuple[float, float, float],
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a pump with a constant lift in bar, or a fixed-speed one with the coefficients
        of ``a0 + a1·V + a2·V²``, ``V`` in m³/h."""
        return self._add(
            "pump",
            {"lift_bar": _curve(lift_bar)},
            **{"from": from_, "to": to},
            in_service=in_service,
            name=name,
        )

    def plant(
        self,
        inlet: int,
        outlet: int,
        /,
        *,
        supply_pressure_bar: float,
        supply_c: float,
        lift_bar: float | None = None,
        mdot_kg_per_s: float | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a plant from the return (``inlet``) to the supply (``outlet``): it holds the
        supply pressure and temperature, and either the lift or the mass flow."""
        return self._add(
            "plant",
            inlet=inlet,
            outlet=outlet,
            supply_pressure_bar=supply_pressure_bar,
            supply_c=supply_c,
            lift_bar=lift_bar,
            mdot_kg_per_s=mdot_kg_per_s,
            in_service=in_service,
            name=name,
        )

    def feed(
        self,
        junction: int,
        /,
        *,
        pressure_bar: float,
        temperature_c: float | None = None,
        fluid: str | Mapping[str, Any] | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a feed: a fixed pressure and, for a liquid, the temperature of what flows in
        (a gas flows at the ground temperature). ``fluid`` is a gas of its own, given as the
        network's is; gases mix where they meet."""
        return self._add(
            "feed",
            None if fluid is None else {"fluid": _plain(fluid, "fluid")},
            junction=junction,
            pressure_bar=pressure_bar,
            temperature_c=temperature_c,
            in_service=in_service,
            name=name,
        )

    def sink(
        self,
        junction: int,
        /,
        *,
        mdot_kg_per_s: float | None = None,
        power_kw: float | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a sink drawing ``mdot_kg_per_s``, or ``power_kw`` on the superior calorific value
        of the gas that reaches it."""
        return self._add(
            "sink",
            junction=junction,
            mdot_kg_per_s=mdot_kg_per_s,
            power_kw=power_kw,
            in_service=in_service,
            name=name,
        )

    def source(
        self,
        junction: int,
        /,
        *,
        mdot_kg_per_s: float,
        temperature_c: float | None = None,
        fluid: str | Mapping[str, Any] | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a source injecting ``mdot_kg_per_s`` (at the junction's temperature by default).
        ``fluid`` is a gas of its own, such as ``"hydrogen"``, given as the network's is."""
        return self._add(
            "source",
            None if fluid is None else {"fluid": _plain(fluid, "fluid")},
            junction=junction,
            mdot_kg_per_s=mdot_kg_per_s,
            temperature_c=temperature_c,
            in_service=in_service,
            name=name,
        )

    def consumer(
        self,
        inlet: int,
        outlet: int,
        /,
        *,
        heat_kw: float,
        dt_k: float | None = None,
        return_c: float | None = None,
        mdot_kg_per_s: float | None = None,
        min_supply_c: float | None = None,
        min_dp_bar: float | None = None,
        max_mdot_kg_per_s: float | None = None,
        in_service: bool | None = None,
        name: str | None = None,
    ) -> int:
        """Add a consumer drawing ``heat_kw`` from supply (``inlet``) to return (``outlet``),
        controlled by exactly one of ``dt_k``, ``return_c`` and ``mdot_kg_per_s``.
        ``min_supply_c`` and ``min_dp_bar`` set inlet temperature and differential pressure
        targets for :meth:`Network.check_service` and :meth:`Network.lowest_supply`.
        ``max_mdot_kg_per_s`` limits the flow: more is an error in a steady state and leaves
        ``unmet_heat_kw`` in a series with a time step."""
        return self._add(
            "consumer",
            inlet=inlet,
            outlet=outlet,
            heat_kw=heat_kw,
            dt_k=dt_k,
            return_c=return_c,
            mdot_kg_per_s=mdot_kg_per_s,
            min_supply_c=min_supply_c,
            min_dp_bar=min_dp_bar,
            max_mdot_kg_per_s=max_mdot_kg_per_s,
            in_service=in_service,
            name=name,
        )

    def solve(
        self,
        **solver: Unpack[SolverOptions],
    ) -> Solution:
        """Solve for pressures, mass flows and temperatures (defaults: 1 mPa, 0.1 mK, 100
        iterations each). Raises an :class:`Error` subclass if the network is invalid,
        unsupplied, infeasible or does not converge."""
        return Solution(self._native.solve(_solver(solver)))

    def _series(
        self, kind: str, field: str, values: Any, fields: Mapping[str, Any]
    ) -> tuple[list[int] | None, npt.NDArray[np.float64]]:
        """The ids and values of one profile. The columns of a data frame name its elements: by
        id if they are integers, by name if they are text."""
        where = f"profiles[{kind!r}][{field!r}]"
        ids = _indices(fields.get("id"), f"profiles[{kind!r}]['id']")
        labels = getattr(values, "columns", None)
        if labels is None or not hasattr(values, "to_numpy"):
            return ids, _floats(values, where)
        labels = list(labels)
        if all(isinstance(c, str) for c in labels):
            names = Counter(n for n in self._native.names(kind) if n is not None)
            for c in labels:
                if names[c] != 1:
                    found = "no element has" if names[c] == 0 else f"{names[c]} elements have"
                    raise ValueError(
                        f"{where}: {found} the name {c!r} of a column; "
                        "name the columns after elements, or pass values.to_numpy()"
                    )
            at = {n: i for i, n in enumerate(self._native.names(kind))}
            columns = [at[c] for c in labels]
        elif all(isinstance(c, int | np.integer) and not isinstance(c, bool) for c in labels):
            columns = [int(c) for c in labels]
        else:
            raise ValueError(
                f"{where}: columns {labels[:3]} are neither ids nor names; pass values.to_numpy()"
            )
        if ids is not None and ids != columns:
            raise ValueError(
                f"{where}: the columns name other elements than 'id'; "
                "drop 'id', or pass values.to_numpy()"
            )
        return columns, _floats(values.to_numpy(), where)

    def _profiles(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None,
        scenarios: int | None,
        maximum: int | None,
    ) -> tuple[int, list[_native._RawProfile]]:
        raw: list[_native._RawProfile] = []
        n = _count(scenarios, "scenarios", 64)
        if n is not None:
            self._native.check_scenarios(n, maximum)
        for kind, fields in (profiles or {}).items():
            count = self._native.count(kind)
            if "id" in fields and len(fields) == 1:
                raise ValueError(f"profiles[{kind!r}]: 'id' without a field to set")
            for field, values in fields.items():
                if field == "id":
                    continue
                where = f"profiles[{kind!r}][{field!r}]"
                shape = np.shape(values)
                if len(shape) not in (1, 2):
                    raise ValueError(
                        f"{where}: shape (scenarios,) or (scenarios, elements), not {shape}"
                    )
                if shape[0] == 0 and n is None:
                    raise ValueError(f"{where}: no scenarios")
                if n is None:
                    n = shape[0]
                    self._native.check_scenarios(n, maximum)
                elif shape[0] != n:
                    raise ValueError(f"{where}: {shape[0]} scenarios, not {n}")
                ids, a = self._series(kind, field, values, fields)
                width = count if ids is None else len(ids)
                if a.ndim == 2 and a.shape[1] != width:
                    raise ValueError(f"{where}: {a.shape[1]} elements, not {width}")
                raw.append((kind, field, ids, a.ndim == 1, a.tobytes()))
        if n is None:
            raise ValueError("give profiles or the number of scenarios")
        return n, raw

    def _batch(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None,
        scenarios: int | None,
        max_scenarios: int | None,
        threads: int | None = None,
        independent: bool = False,
        time_step_s: float | None = None,
    ) -> _native._RawBatch:
        max_scenarios = _count(max_scenarios, "max_scenarios", 64)
        n, raw = self._profiles(profiles, scenarios, max_scenarios)
        threads = _count(threads, "threads", 64)
        return n, raw, threads, independent, time_step_s, max_scenarios

    def batch_output_bytes(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        scenarios: int | None = None,
        keep: str | Sequence[str] | None = None,
        columns: Mapping[str, Sequence[str]] | None = None,
        max_scenarios: int | None = None,
    ) -> int:
        """Forecast numeric table bytes before solving, excluding inputs, summaries and copies."""
        return self._native.batch_output_bytes(
            self._batch(profiles, scenarios, max_scenarios), _kept(keep), _selection(columns)
        )

    def check_service(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        scenarios: int | None = None,
        threads: int | None = None,
        independent: bool = False,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        **solver: Unpack[SolverOptions],
    ) -> ServiceReport:
        """Check heat and differential-pressure requirements at the given settings.
        Use ``independent=True`` when comparing unrelated schedules or design cases.
        Without profiles the default is one scenario. The status is incomplete if
        any solve fails, otherwise violated, met or unconstrained. ``time_step_s`` is that of
        :meth:`solve_batch`.
        """
        if profiles is None and scenarios is None:
            scenarios = 1
        raw = self._batch(profiles, scenarios, max_scenarios, threads, independent, time_step_s)
        return ServiceReport(self._native.check_service(raw, _solver(solver)))

    def solve_batch(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        scenarios: int | None = None,
        keep: str | Sequence[str] | None = None,
        columns: Mapping[str, Sequence[str]] | None = None,
        max_output_bytes: int | None = None,
        threads: int | None = None,
        independent: bool = False,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        **solver: Unpack[SolverOptions],
    ) -> BatchSolution:
        """Solve many variants of the network at once, such as the hours of a year.

        ``profiles`` maps a table name (or ``"network"``) to fields and their values per
        scenario: an array of shape ``(scenarios, elements)``, or ``(scenarios,)`` for the
        same value at every element, stored once per step. ``"id"`` selects elements
        with a vector of unique non-negative integers (default: all, in order). The columns
        of a pandas or polars data frame select elements by id or by name.
        Consumer ``heat_factor`` scales base demand by a finite nonnegative value.
        Use either ``heat_kw`` or ``heat_factor`` per consumer per scenario.
        Where profiles offer a choice of controls, set exactly one per element and scenario
        and leave the others ``NaN``; any other ``NaN`` is an error.
        ``in_service`` and ``open`` take 0 and 1.
        ``scenarios`` is needed only without profiles. ``keep`` names the tables to return
        (default: all but junctions and pipes). ``threads`` limits workers up to the
        available parallelism. ``independent=True`` starts each case from scratch
        so reordering alternatives preserves their individual results. A failed
        scenario does not stop the others: see :attr:`BatchSolution.errors`.
        Use ``columns={"junctions": ["p_bar"]}`` instead of ``keep`` to select columns.
        ``max_output_bytes`` limits the retained numeric table payload only.

        ``time_step_s`` makes the scenarios consecutive steps of that length: temperatures
        travel with the water, starting from the steady state of the first step, and results
        are means over a step. After a failed step the rest are
        :class:`InterruptedSeriesError`.

            >>> import numpy as np
            >>> net = Network()
            >>> a, b = net.junctions(2)
            >>> net.feed(a, pressure_bar=3, temperature_c=70)
            0
            >>> net.pipe(a, b, length_m=200, inner_diameter_mm=80)
            0
            >>> net.sink(b, mdot_kg_per_s=2)
            0
            >>> flows = np.linspace(1, 3, 24)
            >>> day = net.solve_batch({"sinks": {"mdot_kg_per_s": flows}}, keep=("feeds",))
            >>> day.feeds["mdot_kg_per_s"].shape
            (24, 1)
        """
        max_output_bytes = _count(max_output_bytes, "max_output_bytes", 64)
        raw = self._batch(profiles, scenarios, max_scenarios, threads, independent, time_step_s)
        return BatchSolution(
            self._native.solve_batch(
                raw, _solver(solver), _kept(keep), _selection(columns), max_output_bytes
            )
        )

    def score(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        sensors: Sequence[Sensor],
        scenarios: int | None = None,
        threads: int | None = None,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        **solver: Unpack[SolverOptions],
    ) -> list[Score]:
        """Compare a schedule with sensors, one :class:`Score` each. Use it for readings that
        were kept back from :meth:`calibrate`."""
        raw = self._batch(profiles, scenarios, max_scenarios, threads, False, time_step_s)
        scores = self._native.score(raw, [s._raw() for s in sensors], _solver(solver))
        return [Score(*s) for s in scores]

    def calibrate(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        sensors: Sequence[Sensor],
        groups: Mapping[str, tuple[Quantity, Sequence[int]]],
        scenarios: int | None = None,
        threads: int | None = None,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        **solver: Unpack[SolverOptions],
    ) -> Calibration:
        """Fit one factor per group so that the schedule explains the sensors.

        ``groups`` maps a name to ``"heat_loss"`` or ``"roughness"`` with pipe ids, or to
        ``"demand"`` with consumer ids. Raises :class:`InfeasibleError` naming a group that
        the sensors cannot tell from the others. Set ``time_step_s`` when temperatures
        change: a steady model blames delays on the parameters.

            >>> net = Network()
            >>> plant, home = net.junctions(2)
            >>> net.feed(plant, pressure_bar=6, temperature_c=80)
            0
            >>> old = net.pipe(
            ...     plant, home, length_m=1000, inner_diameter_mm=80, heat_loss_w_per_mk=0.2
            ... )
            >>> net.sink(home, mdot_kg_per_s=1)
            0
            >>> thermometer = Sensor("junctions", "t_c", home, [75.17, 75.25, 75.21], sigma=0.1)
            >>> fit = net.calibrate(
            ...     scenarios=3, sensors=[thermometer], groups={"old": ("heat_loss", [old])}
            ... )
            >>> round(fit.factors["old"].value, 1)
            1.5
        """
        raw = self._batch(profiles, scenarios, max_scenarios, threads, False, time_step_s)
        members = {
            name: (quantity, _indices(ids, f"groups[{name!r}]") or [])
            for name, (quantity, ids) in groups.items()
        }
        network, factors, scores, misfit, iterations = self._native.calibrate(
            raw,
            [s._raw() for s in sensors],
            [(name, quantity, ids) for name, (quantity, ids) in members.items()],
            _solver(solver),
        )
        found = {name: Factor(*f) for name, f in zip(members, factors, strict=True)}
        return Calibration(
            Network._wrap(network),
            found,
            [Score(*s) for s in scores],
            misfit,
            iterations,
            [(ids, found[name].value) for name, (q, ids) in members.items() if q == "demand"],
        )

    def lowest_supply(
        self,
        profiles: Mapping[str, Mapping[str, Any]] | None = None,
        *,
        floor_c: float,
        ceiling_c: float,
        tolerance_k: float | None = None,
        plants: Sequence[int] | None = None,
        scenarios: int | None = None,
        threads: int | None = None,
        independent: bool = False,
        max_scenarios: int | None = None,
        **solver: Unpack[SolverOptions],
    ) -> SupplyCurve:
        """The lowest plant supply temperature of every scenario that still gives each
        consumer its ``min_supply_c`` and ``min_dp_bar``, and the consumer that sets it.

        The searched plants (``plants``, default all) use one common temperature between
        ``floor_c`` and ``ceiling_c``. The search tolerance defaults to 0.01 K.
        Set ``independent=True`` to start each search without the preceding answer.
        Trials within that search still share solver state.
        The minimum assumes that raising supply preserves service. See
        :meth:`solve_batch` for profiles and :attr:`SupplyCurve.errors` for failed hours.

            >>> net = Network(ambient_c=10)
            >>> s, r, a, b = net.junctions(4)
            >>> net.plant(r, s, supply_pressure_bar=6, lift_bar=2, supply_c=90)
            0
            >>> net.pipe(s, a, length_m=2000, inner_diameter_mm=80, heat_loss_w_per_mk=0.4)
            0
            >>> net.pipe(b, r, length_m=2000, inner_diameter_mm=80)
            1
            >>> net.consumer(a, b, heat_kw=50, return_c=40, min_supply_c=65)
            0
            >>> curve = net.lowest_supply(floor_c=50, ceiling_c=110, scenarios=1)
            >>> curve.set_by[0], int(curve.consumer[0])
            ('supply', 0)
        """
        raw = self._batch(profiles, scenarios, max_scenarios, threads, independent)
        return SupplyCurve(
            self._native.lowest_supply(
                raw, _solver(solver), floor_c, ceiling_c, tolerance_k, _indices(plants, "plants")
            )
        )

    def count(self, table: str) -> int:
        """Number of elements in an input table, including inactive elements."""
        if table == "network":
            raise ValueError("no table 'network', use an element table such as 'plants'")
        return self._native.count(table)

    def index(self, table: str, element: int | np.integer[Any] | str) -> int:
        """The id of an element, given by its id or by a name no other one of its table has."""
        if isinstance(element, str):
            found = self._native.named(table, element)
            if len(found) != 1:
                raise KeyError(f"{len(found) or 'no'} elements of {table} are named {element!r}")
            return found[0]
        if isinstance(element, bool) or not isinstance(element, int | np.integer):
            raise TypeError("expected an integer element ID or a name")
        i = int(element)
        count = self.count(table)
        if not 0 <= i < count:
            raise IndexError(f"{table} has {count} rows, no element at index {i}")
        return i

    def element(self, table: str, index: int | np.integer[Any] | str) -> dict[str, Any]:
        """Read one input row in pipegrid JSON units without solving or exporting the network.

        ``index`` is its ID, from zero, or its name. Editing the returned dictionary leaves the
        network unchanged.
        """
        i = self.index(table, index)
        return cast(dict[str, Any], json.loads(self._native.element_json(table, i)))

    def update(self, table: str, index: int | np.integer[Any] | str, **fields: Any) -> None:
        """Change fields of one element, named as in :meth:`element` (``from_`` for ``from``).

        ``None`` takes a field back to its default. A control replaces the other one of its
        choice: ``dt_k`` that of a consumer with ``return_c``. Values are checked when the
        network is solved.
        """
        i = self.index(table, index)
        element = self.element(table, i)
        kind = table.removesuffix("s")
        choice = _CHOICES.get(kind, set())
        controls = sorted(f for f in choice if fields.get(f) is not None)
        if len(controls) > 1:
            raise TypeError(f"{' and '.join(controls)} exclude each other: give one of them")
        for field, value in fields.items():
            field = "from" if field == "from_" else field
            if field in choice and value is not None:
                element = {k: v for k, v in element.items() if k not in choice}
            if value is None:
                element.pop(field, None)
            elif field == "fluid":
                element[field] = _plain(value, field)
            elif kind == "pump" and field == "lift_bar":
                element[field] = _curve(value)
            else:
                element[field] = _value(value, kind, field)
        self._native.replace(table, i, json.dumps(element))

    def copy(self) -> Network:
        """An independent copy, for a variant to change. It shares memory until one changes."""
        return Network._wrap(self._native.copy())

    __copy__ = copy

    def __deepcopy__(self, memo: dict[int, Any]) -> Network:
        return self.copy()

    def __reduce__(self) -> tuple[Callable[[str], Network], tuple[str]]:
        return loads, (self.to_json(),)

    def to_json(self) -> str:
        """The network as pipegrid JSON."""
        return self._native.to_json()

    def save(self, path: str | os.PathLike[str]) -> None:
        """Write the network as pipegrid JSON to ``path``."""
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.to_json())

    def __len__(self) -> int:
        """Number of junctions and elements."""
        return len(self._native)

    def __repr__(self) -> str:
        return f"Network({len(self)} junctions and elements)"


def _limit_error(limit: int, actual: int) -> LimitError:
    error = LimitError(
        f"input exceeds the limit of {limit} bytes (found {actual}); raise the limit"
    )
    error.kind = "limit"
    error.problems = []
    error.what = "bytes"
    error.limit = limit
    error.actual = actual
    return error


def _read(path: str | os.PathLike[str], max_bytes: int | None) -> bytes:
    """The bytes of a file, unless it is above the limit."""
    max_bytes = _count(max_bytes, "max_bytes", 64)
    limit = _native.MAX_BYTES if max_bytes is None else max_bytes
    size = os.stat(path).st_size
    if size > limit:
        raise _limit_error(limit, size)
    with open(path, "rb") as f:
        return f.read(limit + 1)


def loads(text: str, *, max_bytes: int | None = None, max_elements: int | None = None) -> Network:
    """A network from pipegrid JSON or pandapipes JSON text, the format told by the content.

    ``text`` is never taken for a path; use :func:`load` for files. Input above ``max_bytes``
    (256 MiB) or ``max_elements`` (10 million) raises :class:`LimitError`.
    """
    if not isinstance(text, str):
        raise TypeError(f"loads takes text (str), not {type(text).__name__}")
    limits = _count(max_bytes, "max_bytes", 64), _count(max_elements, "max_elements", 64)
    return Network._wrap(_native.Network.from_json(text, *limits))


def load(
    path: str | os.PathLike[str], *, max_bytes: int | None = None, max_elements: int | None = None
) -> Network:
    """A network from a pipegrid JSON or pandapipes JSON file.

    A file above ``max_bytes`` raises :class:`LimitError` before it is read.
    """
    data = _read(path, max_bytes)
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as e:
        error = ParseError(f"input is not UTF-8: {e.reason} at byte {e.start}")
        error.kind = "parse"
        error.problems = []
        raise error from None
    return loads(text, max_bytes=max_bytes, max_elements=max_elements)


def from_pandapipes(
    net: Any, *, max_bytes: int | None = None, max_elements: int | None = None
) -> Network:
    """A network from a pandapipes network object (needs pandapipes, which serialises it)."""
    import importlib

    pandapipes: Any = importlib.import_module("pandapipes")
    return loads(pandapipes.to_json(net), max_bytes=max_bytes, max_elements=max_elements)


from . import epanet as epanet  # noqa: E402  (it uses the helpers above)
