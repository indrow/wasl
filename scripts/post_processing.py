#!/usr/bin/env python3
"""Verify every post-processing path of a closed 1D Euler case.

The gas is enclosed by slip walls, so its mass and total energy are constant and
each output can be checked against another:
  history    history.csv masses are constant and equal the integral of the
             density in each snapshot.
  snapshots  solution.pvd lists them in time order, and their total energy is
             constant.
  export     "wasl export" of the final checkpoint reproduces the final snapshot.
  inspect    "wasl inspect" reports the final step and time.
  csv        snapshot_csv.py returns the primitive state of every cell.
"""

import argparse
import csv
import io
import math
import sys
import tempfile
from pathlib import Path

from wasl_case_tools import (
    copy_case, history_rows, line_cell_states, load, maximum_mass_drift, prepare_and_run, run,
    snapshots,
)

# Round-off for O(1) states over about a thousand steps.
ROUND_OFF = 1e-12


def integral(snapshot, variable):
    return sum((right - left) * state[variable]
               for left, right, state in line_cell_states(snapshot))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("wasl", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--elements", type=int, default=100)
    args = parser.parse_args()
    wasl = args.wasl.resolve()
    gamma = load(args.case, "physics.toml")["equation"]["heat_capacity_ratio"]

    with tempfile.TemporaryDirectory(prefix="wasl-post-") as temporary:
        work = copy_case(args.case.resolve(), Path(temporary) / "case")
        result = prepare_and_run(wasl, work, args.elements)
        frames = snapshots(result)
        final_step, final_time, _, _ = history_rows(result)[-1]
        masses = {time: mass for _, time, _, mass in history_rows(result)}
        final_checkpoint = max(result.glob("checkpoint-*.h5"))

        exported = Path(temporary) / "exported.vtu"
        run([wasl, "export", final_checkpoint, work / "mesh/prepared.h5", exported])
        inspected = dict(field.split("=") for field in
                         run([wasl, "inspect", final_checkpoint]).split())
        table = list(csv.DictReader(io.StringIO(run(
            [sys.executable, Path(__file__).with_name("snapshot_csv.py"), frames[-1][1],
             "--gamma", gamma]))))

        energies = [integral(path, 3) for _, path in frames]
        times = [time for time, _ in frames]
        checks = {
            "history mass drift": maximum_mass_drift(result),
            "snapshot mass": max(abs(integral(path, 0) - masses[time]) for time, path in frames),
            "snapshot energy drift": max(abs(energy - energies[0]) for energy in energies),
            "export difference": max(
                abs(a - b)
                for (_, _, left), (_, _, right) in zip(
                    line_cell_states(exported), line_cell_states(frames[-1][1]), strict=True)
                for a, b in zip(left, right, strict=True)),
            "csv energy": abs(energies[-1] - sum(
                (float(row["pressure"]) / (gamma - 1.0)
                 + 0.5 * float(row["density"]) * float(row["velocity_x"]) ** 2) / args.elements
                for row in table)),
        }

    print("check,error,tolerance")
    for name, error in checks.items():
        print(f"{name},{error:.1e},{ROUND_OFF:.0e}")
    failures = [name for name, error in checks.items() if not error <= ROUND_OFF]
    if times != sorted(times) or len(times) < 3 or not math.isclose(times[-1], final_time):
        failures.append("snapshot times")
    if (int(inspected["step"]), float(inspected["time"])) != (final_step, final_time):
        failures.append("inspected position")
    if failures:
        raise SystemExit("post-processing verification failed: " + ", ".join(failures))
    print("Post-processing verified")


if __name__ == "__main__":
    main()
