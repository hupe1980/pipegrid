"""Check one UTC calendar year of supply temperature and pressure lift at plant 0."""

import argparse
import csv
import math
from calendar import isleap
from datetime import UTC, datetime, timedelta

import pipegrid


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("network")
    parser.add_argument("schedule")
    args = parser.parse_args()
    hours: list[str] = []
    supply, lift = [], []
    expected = 0
    with open(args.schedule, encoding="utf-8-sig", newline="") as file:
        reader = csv.reader(file, strict=True)
        if next(reader, None) != ["hour_utc", "supply_c", "lift_bar"]:
            raise ValueError("expected hour_utc,supply_c,lift_bar")
        for i, row in enumerate(reader):
            if len(row) != 3:
                raise ValueError(f"row {i + 2}: expected three columns")
            hour, temp, pressure = row
            if i == 0:
                year = int(hour[:4])
                start = datetime(year, 1, 1, tzinfo=UTC)
                expected = 8784 if isleap(year) else 8760
            if i >= expected or hour != f"{start + timedelta(hours=i):%Y-%m-%dT%H:00Z}":
                raise ValueError(f"row {i + 2}: expected consecutive UTC hours from January 1")
            t, p = float(temp), float(pressure)
            if not (math.isfinite(t) and math.isfinite(p)):
                raise ValueError(f"row {i + 2}: settings must be finite")
            hours.append(hour)
            supply.append(t)
            lift.append(p)
    if not hours or len(hours) != expected:
        raise ValueError("expected one complete year of hourly settings")

    net = pipegrid.load(args.network)
    study = net.check_service({"plants": {"id": [0], "supply_c": supply, "lift_bar": lift}})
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
    main()
