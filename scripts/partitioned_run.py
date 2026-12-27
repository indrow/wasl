#!/usr/bin/env python3
"""Verify a two-rank MPI case against a serial run and across a restart.

Requires a wasl binary built with --features mpi, and mpirun. Checks:
  serial     Cell averages and history masses of the two-rank run match a serial
             run of the same case to round-off, step for step.
  restart    Restarting both ranks from the middle checkpoint set reproduces the
             uninterrupted two-rank run exactly.
  pieces     Both ranks contribute owned cells to every PVTU snapshot.
"""

import argparse
import tempfile
from pathlib import Path

from wasl_case_tools import (
    cell_states, copy_case, history_rows, maximum_mass_drift, newest_run, prepare, run, snapshots,
    write_box_mesh,
)

RANKS = 2

# Owned cells see the serial operands in the serial order. The allowance covers
# only the global mass, which is summed in a different order.
ROUND_OFF = 1e-12


def largest_difference(left, right):
    """Largest cell-average difference over matching snapshots."""
    return max(
        abs(a - b)
        for (_, left_path), (_, right_path) in zip(left, right, strict=True)
        for (_, left_state), (_, right_state) in zip(
            cell_states(left_path), cell_states(right_path), strict=True)
        for a, b in zip(left_state, right_state, strict=True)
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("wasl", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--cells", type=int, default=16, help="cells per box side")
    parser.add_argument("--mpirun", nargs="+", default=["mpirun"], help="launcher and its options")
    args = parser.parse_args()
    wasl = args.wasl.resolve()
    parallel = [*args.mpirun, "-np", RANKS, wasl]

    with tempfile.TemporaryDirectory(prefix="wasl-partitioned-") as temporary:
        work = copy_case(args.case.resolve(), Path(temporary) / "case")
        prepare(wasl, work, args.cells, write_box_mesh)
        run([*parallel, "run", work])
        partitioned = newest_run(work)
        checkpoints = sorted(partitioned.glob("checkpoint-*-rank-000000.h5"))
        if len(checkpoints) < 3:
            raise SystemExit("the case must keep at least three checkpoint sets")
        run([*parallel, "restart", work, checkpoints[len(checkpoints) // 2 - 1]])
        restarted = newest_run(work)

        solver = (work / "solver.toml").read_text()
        (work / "solver.toml").write_text(solver.replace('type = "mpi"', 'type = "none"'))
        run([wasl, "run", work])
        serial = newest_run(work)

        cells = largest_difference(snapshots(partitioned), snapshots(serial))
        rows = list(zip(history_rows(partitioned), history_rows(serial), strict=True))
        same_steps = all(left[:3] == right[:3] for left, right in rows)
        mass = max(abs(left[3] - right[3]) for left, right in rows)
        drift = maximum_mass_drift(partitioned)

        # A restart also writes the state it loaded, which the full run may not have.
        restart_time = snapshots(restarted)[0][0]
        later = [entry for entry in snapshots(partitioned) if entry[0] > restart_time]
        restart = largest_difference(later, snapshots(restarted)[1:]) if later else float("inf")
        restart_step = history_rows(restarted)[0][0]
        restart_rows = (history_rows(restarted)[1:]
                        == [row for row in history_rows(partitioned) if row[0] > restart_step])
        pieces = all(
            cell_states(path.with_name(f"{path.stem}-rank-{rank:06}.vtu"))
            for _, path in snapshots(partitioned) for rank in range(RANKS))

    print("check,value,limit")
    print(f"serial cell averages,{cells:.1e},{ROUND_OFF:.0e}")
    print(f"serial history mass,{mass:.1e},{ROUND_OFF:.0e}")
    print(f"mass drift,{drift:.1e},{ROUND_OFF:.0e}")
    print(f"restart cell averages,{restart:.1e},0")
    failures = []
    if not (same_steps and cells <= ROUND_OFF and mass <= ROUND_OFF):
        failures.append("differs from the serial run")
    if not drift <= ROUND_OFF:
        failures.append("mass is not conserved")
    if restart != 0.0 or not restart_rows:
        failures.append(f"restart from step {restart_step} differs from the uninterrupted run")
    if not pieces:
        failures.append("a rank wrote no cells")
    if failures:
        raise SystemExit("partitioned verification failed: " + "; ".join(failures))
    print(f"Partitioned run verified over {rows[-1][0][0]} steps, restarted at {restart_step}")


if __name__ == "__main__":
    main()
