from typing import Any, final

__all__ = [
    "MAX_BYTES",
    "MAX_ELEMENTS",
    "BatchSolution",
    "Error",
    "InfeasibleError",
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

@final
class Network:
    @staticmethod
    def from_json(
        text: str, max_bytes: int | None = None, max_elements: int | None = None
    ) -> Network: ...
    @staticmethod
    def from_pandapipes_json(
        text: str, max_bytes: int | None = None, max_elements: int | None = None
    ) -> Network: ...
    def add(self, kind_name: str, element: str) -> int: ...
    def element_json(self, table: str, index: int) -> str: ...
    def to_json(self) -> str: ...
    def __len__(self) -> int: ...
    def check_scenarios(self, count: int, maximum: int | None) -> None: ...
    def count(self, kind_name: str) -> int: ...
    def solve_batch(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        keep: list[str] | None = None,
        columns: list[tuple[str, str]] | None = None,
        max_output_bytes: int | None = None,
        threads: int | None = None,
        independent: bool = False,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> BatchSolution: ...
    def check_service(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        threads: int | None = None,
        independent: bool = False,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> ServiceReport: ...
    def batch_output_bytes(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        keep: list[str] | None = None,
        columns: list[tuple[str, str]] | None = None,
        max_scenarios: int | None = None,
    ) -> int: ...
    def score(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        sensors: list[tuple[str, str, int, bytes, float]],
        threads: int | None = None,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> list[tuple[int, float, float, float, int, float]]: ...
    def calibrate(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        sensors: list[tuple[str, str, int, bytes, float]],
        groups: list[tuple[str, str, list[int]]],
        threads: int | None = None,
        time_step_s: float | None = None,
        max_scenarios: int | None = None,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> tuple[
        Network,
        list[tuple[float, float]],
        list[tuple[int, float, float, float, int, float]],
        float,
        int,
    ]: ...
    def lowest_supply(
        self,
        scenarios: int,
        profiles: list[tuple[str, str, list[int] | None, bool, bytes]],
        floor_c: float,
        ceiling_c: float,
        tolerance_k: float | None = None,
        plants: list[int] | None = None,
        threads: int | None = None,
        independent: bool = False,
        max_scenarios: int | None = None,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> SupplyCurve: ...
    def solve(
        self,
        pressure_tolerance_pa: float | None = None,
        temperature_tolerance_k: float | None = None,
        max_iterations: int | None = None,
        max_coupling_iterations: int | None = None,
    ) -> Solution: ...

@final
class Solution:
    def service(self) -> ServiceReport: ...
    def table(self, name: str) -> list[tuple[str, str, Any]]: ...
    def summary(self) -> dict[str, Any]: ...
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
