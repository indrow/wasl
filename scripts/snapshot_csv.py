#!/usr/bin/env python3
"""Convert a VTU or PVTU snapshot to CSV on standard output.

Each row holds a cell centroid and its cell-average state. With --gamma the
four conserved Euler variables become density, velocity, and pressure.
"""

import argparse
import csv
import signal
import sys
from pathlib import Path

from wasl_case_tools import cell_states, euler_primitive


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--gamma", type=float, help="heat-capacity ratio of an Euler case")
    args = parser.parse_args()
    # Let a reader such as head close the pipe early without a traceback.
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

    cells = cell_states(args.snapshot)
    width = len(cells[0][1])
    names = [f"state_{index}" for index in range(width)]
    if args.gamma is not None:
        if width != 4:
            raise SystemExit("--gamma requires the four conserved Euler variables")
        names = ["density", "velocity_x", "velocity_y", "pressure"]
        cells = [(nodes, euler_primitive(state, args.gamma)) for nodes, state in cells]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["x", "y", *names])
    for nodes, state in cells:
        writer.writerow([*(sum(axis) / len(nodes) for axis in zip(*nodes)), *state])


if __name__ == "__main__":
    main()
