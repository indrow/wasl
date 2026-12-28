#!/usr/bin/env python3
"""Verify that a restarted run reproduces the uninterrupted run exactly.

The case runs once, then restarts from the middle checkpoint that run left on
disk. Checkpoints store the complete modal state, time, and step at full
precision and the solver is deterministic, so every later history row, and the
final solution file, must be identical. No tolerance is involved.
"""

import argparse
import tempfile
from pathlib import Path

from wasl_case_tools import (
    copy_case, final_solution, history_rows, newest_run, prepare_and_run, run,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("wasl", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--elements", type=int, default=100)
    args = parser.parse_args()
    wasl = args.wasl.resolve()

    with tempfile.TemporaryDirectory(prefix="wasl-restart-") as temporary:
        work = copy_case(args.case.resolve(), Path(temporary) / "case")
        full = prepare_and_run(wasl, work, args.elements)
        checkpoints = sorted(full.glob("checkpoint-*.h5"))
        if len(checkpoints) < 3:
            raise SystemExit("the case must keep at least three checkpoints")
        checkpoint = checkpoints[len(checkpoints) // 2 - 1]
        run([wasl, "restart", work, checkpoint])
        restarted = newest_run(work)

        restart_step = history_rows(restarted)[0][0]
        full_rows = [row for row in history_rows(full) if row[0] > restart_step]
        # The first row of a restart describes the loaded state, before a step.
        restarted_rows = history_rows(restarted)[1:]
        checks = {
            "provenance recorded": str(checkpoint) in (restarted / "restart.txt").read_text(),
            "history rows equal": full_rows == restarted_rows,
            "final solutions equal": final_solution(full).name == final_solution(restarted).name
            and final_solution(full).read_bytes() == final_solution(restarted).read_bytes(),
        }

    print(f"restarted at step {restart_step}, compared {len(full_rows)} later steps")
    for name, ok in checks.items():
        print(f"{name},{'yes' if ok else 'no'}")
    if not full_rows or not all(checks.values()):
        raise SystemExit("restart verification failed")
    print("Restart verified")


if __name__ == "__main__":
    main()
