#!/usr/bin/env python3
"""Verify a supersonic wedge case against the exact oblique shock.

A supersonic stream over a wedge below the detachment angle carries a straight
attached shock from the corner, with uniform flow on both sides (the weak
solution of the theta-beta-Mach relation). Checks on mapped meshes:
  refinement   The L1 error of the density cell averages against the two-state
               solution decreases by at least --minimum-ratio per doubling.
  downstream   Behind the shock on the finest mesh, away from the shock, the
               corner, and the wall layer, density, pressure, and flow angle match
               the exact state.
  upstream     Ahead of the corner the free stream is undisturbed, because no
               signal travels upstream.

The corner sheds a numerical entropy layer that follows the wall ("wall
heating"). Its pressure is right but its density is about 3 percent low, and it
stays one to two cells thick at every resolution. The downstream check starts
above it, and the wall-row density is printed for reference.
"""

import argparse
import math
import tempfile
from pathlib import Path

from wasl_case_tools import (
    cell_measure, cell_states, copy_case, euler_primitive, final_solution, load, prepare_and_run,
    write_quad_grid_mesh,
)

# The channel of mesh/geometry.geo.
CORNER = 0.25
LENGTH = 1.0
HEIGHT = 1.0
WEDGE_ANGLE = math.radians(15.0)

# Cell rows next to the wedge that carry the entropy layer.
WALL_ROWS = 2

SAMPLES = 8  # sub-triangles per side for the exact average of a cell the shock cuts


def floor(x):
    return max(0.0, x - CORNER) * math.tan(WEDGE_ANGLE)


def write_wedge_mesh(path, cells):
    def position(i, j):
        x = LENGTH * i / cells
        return x, floor(x) + (HEIGHT - floor(x)) * j / cells

    write_quad_grid_mesh(path, cells, cells, position,
                         {"left": "inlet", "right": "outlet", "bottom": "wall", "top": "wall"})


def shock_angle(mach, gamma):
    """Weak-shock angle from the theta-beta-Mach relation, by bisection."""
    def deflection(beta):
        normal = (mach * math.sin(beta)) ** 2
        return math.atan(2.0 / math.tan(beta) * (normal - 1.0)
                         / (mach**2 * (gamma + math.cos(2.0 * beta)) + 2.0))

    lower = math.asin(1.0 / mach)
    # Deflection rises from zero at the Mach angle to its maximum.
    upper = max((lower + (math.pi / 2 - lower) * step / 2000 for step in range(2001)),
                key=deflection)
    if deflection(upper) < WEDGE_ANGLE:
        raise SystemExit("the shock detaches: the wedge angle is too large for this Mach number")
    for _ in range(100):
        middle = 0.5 * (lower + upper)
        lower, upper = (middle, upper) if deflection(middle) < WEDGE_ANGLE else (lower, middle)
    return 0.5 * (lower + upper)


def exact_density(nodes, beta, ahead, behind):
    """Average of the two-state density over a triangle."""
    (x0, y0), (x1, y1), (x2, y2) = nodes

    def is_behind(x, y):
        return y < (x - CORNER) * math.tan(beta)

    corners = {is_behind(x, y) for x, y in nodes}
    if len(corners) == 1:
        return behind if corners.pop() else ahead
    inside = 0
    for i in range(SAMPLES):
        for j in range(SAMPLES - i):
            # Centroids of the upright and inverted sub-triangles.
            for shift in ((1 / 3, 1 / 3), (2 / 3, 2 / 3))[:1 if j == SAMPLES - i - 1 else 2]:
                s, t = (i + shift[0]) / SAMPLES, (j + shift[1]) / SAMPLES
                inside += is_behind(x0 + s * (x1 - x0) + t * (x2 - x0),
                                    y0 + s * (y1 - y0) + t * (y2 - y0))
    return ahead + (behind - ahead) * inside / SAMPLES**2


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("wasl", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--levels", type=int, nargs="+", default=[12, 24], help="cells per side")
    parser.add_argument("--minimum-ratio", type=float, default=1.6)
    parser.add_argument("--downstream-tolerance", type=float, default=0.005)
    parser.add_argument("--upstream-tolerance", type=float, default=1e-6)
    args = parser.parse_args()

    case = args.case.resolve()
    gamma = load(case, "physics.toml")["equation"]["heat_capacity_ratio"]
    inlet = load(case, "mesh/boundaries.toml")["boundaries"]["inlet"]
    density, speed, pressure = inlet["density"], inlet["velocity"][0], inlet["pressure"]
    if inlet["velocity"][1] != 0.0:
        raise SystemExit("the inlet stream must follow the x axis")
    beta = shock_angle(speed / math.sqrt(gamma * pressure / density), gamma)
    normal = (speed / math.sqrt(gamma * pressure / density) * math.sin(beta)) ** 2
    density_behind = density * (gamma + 1.0) * normal / ((gamma - 1.0) * normal + 2.0)
    pressure_behind = pressure * (1.0 + 2.0 * gamma / (gamma + 1.0) * (normal - 1.0))

    errors = []
    with tempfile.TemporaryDirectory(prefix="wasl-wedge-") as temporary:
        work = copy_case(case, Path(temporary) / "case")
        for level in args.levels:
            cells = cell_states(
                final_solution(prepare_and_run(args.wasl.resolve(), work, level, write_wedge_mesh)))
            errors.append(sum(
                cell_measure(nodes) * abs(state[0] - exact_density(nodes, beta, density,
                                                                   density_behind))
                for nodes, state in cells))

    area = momentum_x = momentum_y = pressure_sum = density_sum = upstream = 0.0
    wall_densities = []
    for nodes, state in cells:
        x, y = (sum(axis) / 3 for axis in zip(*nodes))
        value = euler_primitive(state, gamma)
        ray = math.atan2(y, x - CORNER)
        if x < CORNER - 2.0 * LENGTH / args.levels[-1]:
            upstream = max(upstream, abs(value[0] - density), abs(value[3] - pressure))
        elif x > 0.6 * LENGTH and ray < 0.25 * WEDGE_ANGLE + 0.75 * beta:
            row = int((y - floor(x)) / (HEIGHT - floor(x)) * args.levels[-1])
            if row == 0:
                wall_densities.append(value[0])
            if row < WALL_ROWS:
                continue
            weight = cell_measure(nodes)
            area += weight
            density_sum += weight * value[0]
            pressure_sum += weight * value[3]
            momentum_x += weight * state[1]
            momentum_y += weight * state[2]
    checks = [
        ("density", density_sum / area, density_behind),
        ("pressure", pressure_sum / area, pressure_behind),
        ("flow_angle_degrees", math.degrees(math.atan2(momentum_y, momentum_x)),
         math.degrees(WEDGE_ANGLE)),
    ]

    ratios = [errors[index - 1] / errors[index] for index in range(1, len(errors))]
    print("cells_per_side,density_L1_error,ratio")
    for index, (level, error) in enumerate(zip(args.levels, errors)):
        print(f"{level},{error:.6e},{'' if index == 0 else f'{ratios[index - 1]:.3f}'}")
    print(f"shock angle {math.degrees(beta):.3f} degrees")
    print("downstream,computed,exact")
    for name, computed, expected in checks:
        print(f"{name},{computed:.5f},{expected:.5f}")
    print(f"wall-row density,{sum(wall_densities) / len(wall_densities):.5f}")
    print(f"upstream deviation,{upstream:.1e}")

    failures = []
    if not ratios or min(ratios) < args.minimum_ratio:
        failures.append(f"refinement ratio below {args.minimum_ratio}")
    failures += [f"downstream {name}" for name, computed, expected in checks
                 if not abs(computed / expected - 1.0) <= args.downstream_tolerance]
    if not upstream <= args.upstream_tolerance:
        failures.append("disturbed upstream flow")
    if failures:
        raise SystemExit("oblique-shock verification failed: " + "; ".join(failures))
    print("Oblique shock verified")


if __name__ == "__main__":
    main()
