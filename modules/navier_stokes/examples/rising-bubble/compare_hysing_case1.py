#!/usr/bin/env python3

"""Compare a MOOSE Hysing CSV history with a published reference history."""

from __future__ import annotations

import argparse
import bisect
import csv
import math
from pathlib import Path


QUANTITIES = (
    ("bubble_circularity", 2),
    ("bubble_centroid_y", 3),
    ("bubble_rise_velocity", 4),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("simulation", type=Path)
    parser.add_argument("reference", type=Path)
    return parser.parse_args()


def read_simulation(path: Path) -> list[dict[str, float]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]


def read_reference(path: Path) -> list[tuple[float, ...]]:
    rows = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.split()
            if len(fields) < 5:
                continue
            try:
                rows.append(tuple(float(value) for value in fields[:5]))
            except ValueError:
                continue
    if len(rows) < 2:
        raise ValueError(f"Reference file {path} has fewer than two numeric rows")
    return rows


def interpolate(
    rows: list[tuple[float, ...]], times: list[float], time: float, column: int
) -> float:
    upper = bisect.bisect_left(times, time)
    if upper == 0:
        return rows[0][column]
    if upper == len(rows):
        return rows[-1][column]
    if times[upper] == time:
        return rows[upper][column]
    lower = upper - 1
    weight = (time - times[lower]) / (times[upper] - times[lower])
    return rows[lower][column] + weight * (rows[upper][column] - rows[lower][column])


def relative_errors(
    simulation: list[dict[str, float]],
    reference: list[tuple[float, ...]],
    reference_times: list[float],
    name: str,
    column: int,
):
    differences = []
    reference_values = []
    for row in simulation:
        ref = interpolate(reference, reference_times, row["time"], column)
        differences.append(abs(row[name] - ref))
        reference_values.append(abs(ref))
    l1 = sum(differences) / sum(reference_values)
    l2 = math.sqrt(
        sum(value * value for value in differences)
        / sum(value * value for value in reference_values)
    )
    linf = max(differences) / max(reference_values)
    return l1, l2, linf


def extremum(rows: list[dict[str, float]], name: str, minimum: bool):
    function = min if minimum else max
    row = function(rows, key=lambda item: item[name])
    return row[name], row["time"]


def main() -> None:
    args = parse_args()
    simulation = read_simulation(args.simulation)
    reference = read_reference(args.reference)
    reference_times = [row[0] for row in reference]
    if not simulation:
        raise ValueError(f"Simulation file {args.simulation} is empty")

    print("quantity,l1,l2,linf")
    for name, column in QUANTITIES:
        errors = relative_errors(simulation, reference, reference_times, name, column)
        print(f"{name},{errors[0]:.8e},{errors[1]:.8e},{errors[2]:.8e}")

    circularity, circularity_time = extremum(simulation, "bubble_circularity", True)
    velocity, velocity_time = extremum(simulation, "bubble_rise_velocity", False)
    final = simulation[-1]
    area0 = simulation[0]["bubble_area"]
    area_error = max(abs(row["bubble_area"] - area0) / area0 for row in simulation)
    print()
    print(f"minimum_circularity={circularity:.12g} at t={circularity_time:.12g}")
    print(f"maximum_rise_velocity={velocity:.12g} at t={velocity_time:.12g}")
    print(f"final_centroid_y={final['bubble_centroid_y']:.12g} at t={final['time']:.12g}")
    print(f"maximum_relative_area_error={area_error:.8e}")


if __name__ == "__main__":
    main()
