"""Check a UTC year of plant settings and optional network-wide heat demand factors."""

import argparse
import csv
import json
import math
from calendar import isleap
from datetime import UTC, datetime, timedelta

import pipegrid


def read_schedule(path: str) -> tuple[list[str], list[float], list[float], list[float] | None]:
    hours: list[str] = []
    supply, lift = [], []
    expected = 0
    with open(path, encoding="utf-8-sig", newline="") as file:
        reader = csv.reader(file, strict=True)
        header = next(reader, [])
        required = ["hour_utc", "supply_c", "lift_bar"]
        if header not in (required, [*required, "heat_factor"]):
            raise ValueError("expected hour_utc,supply_c,lift_bar with optional final heat_factor")
        factors: list[float] | None = [] if header != required else None
        for i, row in enumerate(reader):
            if len(row) != len(header):
                raise ValueError(f"row {i + 2}: expected {len(header)} columns")
            hour, temp, pressure = row[:3]
            if factors is not None:
                try:
                    factor = float(row[3])
                except ValueError as exc:
                    raise ValueError(f"row {i + 2}: expected numeric heat_factor") from exc
                if not math.isfinite(factor) or factor < 0:
                    raise ValueError(f"row {i + 2}: heat_factor must be finite and nonnegative")
                factors.append(factor)
            if i == 0:
                if not hour[:4].isdecimal() or int(hour[:4]) == 0:
                    raise ValueError("row 2: expected a UTC calendar year")
                year = int(hour[:4])
                start = datetime(year, 1, 1, tzinfo=UTC)
                expected = 8784 if isleap(year) else 8760
            if i >= expected:
                raise ValueError(f"row {i + 2}: extra hour after December 31")
            instant = start + timedelta(hours=i)
            if hour != instant.isoformat(timespec="minutes").replace("+00:00", "Z"):
                raise ValueError(f"row {i + 2}: expected consecutive UTC hours from January 1")
            try:
                t, p = float(temp), float(pressure)
            except ValueError as exc:
                raise ValueError(f"row {i + 2}: expected numeric supply_c and lift_bar") from exc
            if not (math.isfinite(t) and math.isfinite(p)):
                raise ValueError(f"row {i + 2}: settings must be finite")
            hours.append(hour)
            supply.append(t)
            lift.append(p)
    if not hours or len(hours) != expected:
        raise ValueError("expected one complete year of hourly settings")

    return hours, supply, lift, factors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("network")
    parser.add_argument("schedule", nargs="?")
    parser.add_argument(
        "--summary", action="store_true", help="print JSON counts and the lowest measured margins"
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--plant", type=int, default=0, help="zero-based plant ID (default 0)")
    selection.add_argument("--list-plants", action="store_true", help="list plant inputs and exit")
    args = parser.parse_args()
    if args.list_plants and (args.schedule is not None or args.summary):
        parser.error("omit the schedule and --summary when listing plants")
    if not args.list_plants and args.schedule is None:
        parser.error("provide a schedule or use --list-plants")
    try:
        net = pipegrid.load(args.network)
        if args.list_plants:
            for i in range(net.count("plants")):
                print(json.dumps({"id": i, **net.element("plants", i)}))
            return 0
        if not 0 <= args.plant < net.count("plants"):
            raise ValueError(f"no plant with ID {args.plant}")
        plant = net.element("plants", args.plant)
        if not plant.get("in_service", True) or "lift_bar" not in plant:
            raise ValueError(f"plant {args.plant} must be an active pressure-lift plant")
        hours, supply, lift, factors = read_schedule(args.schedule)
        profiles = {"plants": {"id": [args.plant], "supply_c": supply, "lift_bar": lift}}
        if factors is not None:
            profiles["consumers"] = {"heat_factor": factors}
        study = net.check_service(profiles)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
    if args.summary:
        print(
            json.dumps(
                {
                    "status": study.status,
                    "met": study.met,
                    "violated": study.violated,
                    "failed": study.failed,
                    "unconstrained": study.unconstrained,
                    "worst_temperature": worst_reading(hours, study, pressure=False),
                    "worst_pressure": worst_reading(hours, study, pressure=True),
                },
                allow_nan=False,
            )
        )
    else:
        print_details(hours, study)
    return {"met": 0, "violated": 1, "incomplete": 3, "unconstrained": 4}[study.status]


def worst_reading(
    hours: list[str], study: pipegrid.ServiceReport, *, pressure: bool
) -> dict[str, str | int | float] | None:
    """Read only the limiting hour for this metric."""
    index = (study.pressure if pressure else study.temperature).worst
    if index is None:
        return None
    hour = study.scenario(index)
    group = hour.pressure if pressure else hour.temperature
    fields = (
        ("actual_bar", "required_bar", "margin_bar")
        if pressure
        else ("actual_c", "required_c", "margin_k")
    )
    return {
        "hour_utc": hours[index],
        "consumer": int(group["consumer"][0]),
        **{field: float(group[field][0]) for field in fields},
    }


def print_details(hours: list[str], study: pipegrid.ServiceReport) -> None:
    print(study.status)
    for i, hour in enumerate(hours):
        if i in study.errors:
            print(hour, "failed", study.errors[i].kind)
            continue
        for metric, group, field, unit in (
            ("temperature", study.temperature, "margin_k", "K"),
            ("pressure", study.pressure, "margin_bar", "bar"),
        ):
            if group.valid[i] and group[field][i] < 0:
                print(hour, metric, "consumer", group["consumer"][i], f"{group[field][i]:g}", unit)


if __name__ == "__main__":
    raise SystemExit(main())
