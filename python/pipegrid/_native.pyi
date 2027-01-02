from typing import Any, TypeAlias, final

__all__ = [
    "MAX_BYTES",
    "MAX_ELEMENTS",
    "BatchSolution",
    "Error",
    "InfeasibleError",
    "Inp",
    "InterruptedSeriesError",
    "InvalidNetworkError",
    "LimitError",
    "Network",
    "NotConvergedError",
    "ParseError",
    "ServiceReport",
    "Solution",
    "SupplyCurve",
    "UnsuppliedError",
    "UnsupportedError",
    "__version__",
]

__version__: str
MAX_BYTES: int
MAX_ELEMENTS: int

class Error(ValueError):
    """A network that cannot be loaded or solved."""

    kind: str
    problems: list[dict[str, Any]]
    time_s: int | None
    """When the simulation of a water network failed, in seconds from its start."""

class ParseError(Error):
    """The input is not well-formed: JSON syntax, a wrong type, a missing or unknown field."""

class LimitError(Error):
    """The input is larger than a size limit (`max_bytes`, `max_elements`)."""

    what: str
    limit: int
    actual: int

class UnsupportedError(Error):
    """The input uses something pipegrid does not model."""

class InvalidNetworkError(Error):
    """The network has problems; `problems` lists all of them."""

class NotConvergedError(Error):
    """A stage of the solve did not reach its tolerance."""

    stage: str
    iterations: int
    residual: float
    tolerance: float
    unit: str
    worst: dict[str, Any] | None

class UnsuppliedError(Error):
    """Parts of the network carry demand but have no feed or plant."""

    junctions: list[int]
    demand_kg_per_s: float

class InfeasibleError(Error):
    """The network cannot work as specified."""

    element: dict[str, Any]
    fix: str

class InterruptedSeriesError(Error):
    """An earlier step of a series with a time step failed; `step` names it."""

    step: int

_RawProfile: TypeAlias = tuple[str, str, list[int] | None, bool, bytes]
_RawBatch: TypeAlias = tuple[int, list[_RawProfile], int | None, bool, float | None, int | None]
_RawOptions: TypeAlias = tuple[float | None, float | None, int | None, int | None]
_Sensor: TypeAlias = tuple[str, str, int, bytes, float]
_Score: TypeAlias = tuple[int, float, float, float, int, float]

_RawSeries: TypeAlias = tuple[list[int], list[str], list[str], list[tuple[str, bytes]]]

@final
class Inp:
    def __new__(
        cls, data: bytes, max_bytes: int | None = None, max_elements: int | None = None
    ) -> Inp: ...
    def copy(self) -> Inp: ...
    def to_bytes(self) -> bytes: ...
    def text(self) -> str: ...
    def value(self, section: str, id: str, field: str) -> str | None: ...
    def set(self, section: str, id: str, field: str, value: str) -> None: ...
    def remarks(self) -> list[tuple[str, int, str, bool]]: ...
    def simulate(
        self,
        pressure_tolerance_pa: float | None,
        max_iterations: int | None,
        allow_below_vacuum: bool,
    ) -> tuple[
        _RawSeries,
        _RawSeries,
        list[tuple[int, str, str, str]],
        list[tuple[str, float, float, float, float, float, float]],
        list[tuple[str, float]],
        int,
    ]: ...

@final
class Network:
    @staticmethod
    def from_json(
        text: str, max_bytes: int | None = None, max_elements: int | None = None
    ) -> Network: ...
    def copy(self) -> Network: ...
    def add(self, kind_name: str, element: str) -> int: ...
    def replace(self, table: str, index: int, element: str) -> None: ...
    def element_json(self, table: str, index: int) -> str: ...
    def names(self, table: str) -> list[str | None]: ...
    def named(self, table: str, name: str) -> list[int]: ...
    @property
    def ambient_c(self) -> float: ...
    @ambient_c.setter
    def ambient_c(self, value: float) -> None: ...
    def to_json(self) -> str: ...
    def __len__(self) -> int: ...
    def check_scenarios(self, count: int, maximum: int | None) -> None: ...
    def count(self, kind_name: str) -> int: ...
    def batch_output_bytes(
        self,
        raw: _RawBatch,
        keep: list[str] | None = None,
        columns: list[tuple[str, str]] | None = None,
    ) -> int: ...
    def check_service(self, raw: _RawBatch, solver: _RawOptions) -> ServiceReport: ...
    def solve_batch(
        self,
        raw: _RawBatch,
        solver: _RawOptions,
        keep: list[str] | None = None,
        columns: list[tuple[str, str]] | None = None,
        max_output_bytes: int | None = None,
    ) -> BatchSolution: ...
    def score(
        self, raw: _RawBatch, sensors: list[_Sensor], solver: _RawOptions
    ) -> list[_Score]: ...
    def calibrate(
        self,
        raw: _RawBatch,
        sensors: list[_Sensor],
        groups: list[tuple[str, str, list[int]]],
        solver: _RawOptions,
    ) -> tuple[Network, list[tuple[float, float]], list[_Score], float, int]: ...
    def lowest_supply(
        self,
        raw: _RawBatch,
        solver: _RawOptions,
        floor_c: float,
        ceiling_c: float,
        tolerance_k: float | None = None,
        plants: list[int] | None = None,
    ) -> SupplyCurve: ...
    def solve(self, solver: _RawOptions) -> Solution: ...

@final
class Solution:
    def service(self) -> ServiceReport: ...
    def gas(self, junction: int) -> dict[str, float] | None: ...
    def table(self, name: str) -> list[tuple[str, str, Any]]: ...
    def route(self, junction: int, from_: bool, /) -> list[tuple[str, str, Any]] | None: ...
    def summary(self) -> list[tuple[str, str, bytes]]: ...
    def report(self) -> dict[str, Any]: ...

@final
class BatchSolution:
    def failed(self) -> int: ...
    def __len__(self) -> int: ...
    def ok(self) -> bytes: ...
    def errors(self) -> list[tuple[int, Error]]: ...
    def summary(self, k: int | None = None) -> list[tuple[str, str, bytes]]: ...
    def kept(self) -> list[str]: ...
    def table(self, name: str) -> tuple[int, list[str]] | None: ...
    def column(self, name: str, field: str, scenario: int | None) -> bytes: ...
    def error(self, k: int) -> Error | None: ...
    def solution(self, k: int) -> Solution: ...

@final
class SupplyCurve:
    def service(self, k: int | None = None) -> ServiceReport: ...
    def failed(self) -> int: ...
    def ok(self) -> bytes: ...
    def __len__(self) -> int: ...
    def table(self, k: int | None = None) -> list[tuple[str, str, Any]]: ...
    def errors(self) -> list[tuple[int, Error]]: ...
    def error(self, k: int) -> Error | None: ...
    def solution(self, k: int) -> Solution: ...

@final
class ServiceReport:
    def scenario(self, k: int) -> ServiceReport: ...
    def status(self) -> str: ...
    def counts(self) -> tuple[int, int, int, int]: ...
    def errors(self) -> list[tuple[int, Error]]: ...
    def coverage(self, pressure: bool) -> tuple[int, int, int | None]: ...
    def table(self, pressure: bool) -> list[tuple[str, str, Any]]: ...
