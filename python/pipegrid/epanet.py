"""Water networks in EPANET's INP format: read, change, simulate, write.

    >>> from pipegrid import epanet
    >>> inp = epanet.loads('''
    ... [JUNCTIONS]
    ...  town   10   5
    ... [RESERVOIRS]
    ...  lake   60
    ... [PIPES]
    ...  main   lake  town  1000  150  120
    ... [OPTIONS]
    ...  Units LPS
    ... ''')
    >>> day = inp.simulate()
    >>> round(float(day.nodes.of("town", "p_bar")[0]), 3)
    4.82

A file keeps its comments, its order and everything pipegrid does not calculate;
:attr:`Inp.remarks` names the latter.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Mapping
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np
import numpy.typing as npt

from . import _count, _native, _no_column, _read

if TYPE_CHECKING:
    import pandas

__all__ = ["Event", "Inp", "Pumping", "Remark", "Run", "Series", "load", "loads"]


class Remark(NamedTuple):
    """Something a file holds that :meth:`Inp.simulate` does not calculate."""

    section: str
    line: int
    what: str
    blocks: bool
    """Pressures and flows depend on it: :meth:`Inp.simulate` refuses the file."""


class Event(NamedTuple):
    """What a control, a rule, the level of a tank or a pressure below vacuum did."""

    time_s: int
    element: str
    """``pipe``, ``pump``, ``valve``, ``tank`` or ``junction``."""
    id: str
    change: str
    """``opened``, ``closed``, ``set to …`` (speed; of a valve the pressure in bar, the flow in
    L/s, the loss coefficient or the opening in percent), ``full``, ``empty`` or
    ``below vacuum``."""


class Pumping(NamedTuple):
    """What a pump did over a run."""

    id: str
    running_h: float
    volume_m3: float
    energy_kwh: float
    """Electricity it took."""
    efficiency: float
    """The share of that energy that reached the water; NaN if it never ran."""
    peak_kw: float
    cost: float
    """The price of its energy, in the currency of the file."""


class Series(Mapping[str, "npt.NDArray[np.float64]"]):
    """Results of all nodes or links: ``series[column]`` has a row per time, a column per id."""

    def __init__(self, raw: _native._RawSeries) -> None:
        times, ids, kinds, columns = raw
        self.times_s: npt.NDArray[np.int64] = np.array(times, dtype=np.int64)
        self.times_s.flags.writeable = False
        self.ids: list[str] = ids
        self.kinds: list[str] = kinds
        self._index = {id: i for i, id in enumerate(ids)}
        shape = (len(times), len(ids))
        self._columns = {n: np.frombuffer(b, dtype="<f8").reshape(shape) for n, b in columns}

    def __getitem__(self, column: str) -> npt.NDArray[np.float64]:
        try:
            return self._columns[column]
        except KeyError:
            raise _no_column(column, self._columns) from None

    def __iter__(self) -> Iterator[str]:
        return iter(self._columns)

    def __len__(self) -> int:
        return len(self._columns)

    def of(self, id: str, column: str) -> npt.NDArray[np.float64]:
        """One element's values over time."""
        if id not in self._index:
            raise KeyError(f"no element {id!r}")
        return self[column][:, self._index[id]]

    def to_pandas(self, column: str) -> pandas.DataFrame:
        """One column as a data frame: hours from the start by ids (needs pandas)."""
        import pandas

        hours = pandas.Index(self.times_s / 3600, name="hour")
        return pandas.DataFrame(self[column], index=hours, columns=self.ids)

    def __repr__(self) -> str:
        return f"<Series {len(self.times_s)} times, {len(self.ids)} elements: {', '.join(self)}>"


class Run:
    """The results of :meth:`Inp.simulate`.

    ``nodes`` has ``head_m``, ``p_bar`` and ``demand_l_per_s``, for a tank or reservoir the flow
    into it; with pressure-driven demand also ``missing_l_per_s``, with leaks ``leakage_l_per_s``,
    a part of the demand. ``links`` has ``flow_l_per_s``, ``velocity_m_per_s``, ``headloss_m``
    and ``open``; with pumps also ``power_kw``, with leaks ``leakage_l_per_s``.
    """

    def __init__(
        self,
        native: _native.Inp,
        pressure_tolerance_pa: float | None,
        max_iterations: int | None,
        allow_below_vacuum: bool,
    ) -> None:
        nodes, links, events, pumps, totals, steps = native.simulate(
            pressure_tolerance_pa, _count(max_iterations, "max_iterations"), allow_below_vacuum
        )
        self.nodes = Series(nodes)
        self.links = Series(links)
        self.events: list[Event] = [Event(*e) for e in events]
        """What controls, rules and tank levels did, also between report times, and the junctions
        below vacuum."""
        self.pumps: list[Pumping] = [Pumping(*p) for p in pumps]
        """Hours, water, energy and cost of each pump."""
        total = dict(totals)
        self.supplied_m3: float = total["supplied_m3"]
        """Water from reservoirs, less what flowed back into them."""
        self.drawn_m3: float = total["drawn_m3"]
        """Water drawn at the junctions and leaked."""
        self.leaked_m3: float = total["leaked_m3"]
        """The part of it that leaked from pipes."""
        self.stored_m3: float = total["stored_m3"]
        """Water the tanks hold more at the end than at the start."""
        self.spilled_m3: float = total["spilled_m3"]
        """Water spilled by tanks that may overflow."""
        self.missing_m3: float = total["missing_m3"]
        """Demand not met, with pressure-driven demand."""
        self.residual_m3: float = total["residual_m3"]
        """What the volumes leave unexplained: supplied less drawn, stored and spilled."""
        self.energy_kwh: float = total["energy_kwh"]
        """Electricity all pumps took."""
        self.peak_kw: float = total["peak_kw"]
        """The highest electrical power of all pumps together."""
        self.demand_charge: float = total["demand_charge"]
        """The file's charge for that power."""
        self.cost: float = total["cost"]
        """What pumping cost: the energy of every pump and the demand charge."""
        self.steps: int = steps
        """The number of instants solved."""

    @property
    def times_s(self) -> npt.NDArray[np.int64]:
        """The report times in seconds from the start."""
        return self.nodes.times_s

    def __repr__(self) -> str:
        return (
            f"<Run {len(self.times_s)} times, {len(self.nodes.ids)} nodes, "
            f"{len(self.links.ids)} links, {len(self.events)} events>"
        )


class Inp:
    """An EPANET input file. Make one with :func:`load` or :func:`loads`."""

    def __init__(self, native: _native.Inp) -> None:
        self._native = native

    @property
    def remarks(self) -> list[Remark]:
        """What the file holds that :meth:`simulate` does not calculate, in file order."""
        return [Remark(*r) for r in self._native.remarks()]

    def get(self, section: str, id: str, field: str) -> str | None:
        """A value as it is written, in the file's units: ``inp.get("PIPES", "12", "diameter")``.

        Options, times and energy go by their name: ``inp.get("TIMES", "Duration", "value")``.
        ``None`` where the file does not say it.
        """
        return self._native.value(section, id, field)

    def set(self, section: str, id: str, field: str, value: Any) -> None:
        """Change a value, in the file's units. The rest of the file stays as it is.

        A value the file does not say gets a line in its section:
        ``inp.set("STATUS", "main", "status", "Closed")``.
        """
        if value is None:
            raise TypeError("a value is a number or text, not None")
        # NumPy scalars are written as plain numbers.
        value = value.item() if isinstance(value, np.generic) else value
        self._native.set(section, id, field, str(value))

    def simulate(
        self,
        *,
        pressure_tolerance_pa: float | None = None,
        max_iterations: int | None = None,
        allow_below_vacuum: bool = False,
    ) -> Run:
        """Pressures and flows over the file's duration, at every report step.

        ``pressure_tolerance_pa`` is the largest pressure residual (default 1 mPa),
        ``max_iterations`` the limit of each hydraulic solve (default 100). A pressure below
        vacuum is an :class:`InfeasibleError`; with ``allow_below_vacuum`` the run goes on and
        its events name each such junction once.
        """
        return Run(self._native, pressure_tolerance_pa, max_iterations, allow_below_vacuum)

    def copy(self) -> Inp:
        """An independent copy."""
        return Inp(self._native.copy())

    def save(self, path: str | os.PathLike[str]) -> None:
        """Write the file, in the encoding it was read in."""
        with open(path, "wb") as f:
            f.write(self._native.to_bytes())

    def __str__(self) -> str:
        return self._native.text()

    def __repr__(self) -> str:
        return f"<Inp {len(str(self).splitlines())} lines>"


def _parse(data: bytes, max_bytes: int | None, max_elements: int | None) -> Inp:
    limits = _count(max_bytes, "max_bytes", 64), _count(max_elements, "max_elements", 64)
    return Inp(_native.Inp(data, *limits))


def loads(text: str, *, max_bytes: int | None = None, max_elements: int | None = None) -> Inp:
    """Read the text of an INP file."""
    if not isinstance(text, str):
        raise TypeError(f"loads takes text (str), not {type(text).__name__}")
    return _parse(text.encode(), max_bytes, max_elements)


def load(
    path: str | os.PathLike[str], *, max_bytes: int | None = None, max_elements: int | None = None
) -> Inp:
    """Read an INP file: UTF-8, else Latin-1."""
    return _parse(_read(path, max_bytes), max_bytes, max_elements)
