#!/usr/bin/env python3
"""Verify that a case converges to its exact transported solution.

The exact solution is read from the case itself: scalar profiles follow the
configured velocity or rotation, a 1D Euler density sine and a 2D isentropic
vortex translate with their free stream. Each refinement level runs on a
generated unit-interval or unit-box mesh. The error is the norm of the
cell-average difference (density for Euler), maximized over every snapshot the
run wrote, so a solution that never moves cannot pass by returning to its
start. Fully periodic cases must also conserve mass at every history row.
"""

import argparse
import math
import tempfile
from pathlib import Path

from wasl_case_tools import (
    cell_measure, cell_states, copy_case, load, maximum_mass_drift, prepare_and_run, snapshots,
    write_box_mesh, write_line_mesh,
)

# Round-off for O(1) masses over a few thousand steps.
CONSERVATION = 1e-12

# Three-point Gauss rule on [0, 1].
GAUSS = [(0.5 - math.sqrt(0.15), 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(0.15), 5 / 18)]

# Panels per cell edge. Smooth averages are exact to round-off; a jump or kink
# inside a cell adds far less than the scheme error.
LINE_PANELS = 60
TRIANGLE_PANELS = 2


def composite_rule(panels):
    return [((panel + point) / panels, weight / panels)
            for panel in range(panels) for point, weight in GAUSS]


def cell_average(function, nodes):
    if len(nodes) == 2:
        (left, _), (right, _) = nodes
        return sum(weight * function(left + point * (right - left), 0.0)
                   for point, weight in composite_rule(LINE_PANELS))
    (x0, y0), (x1, y1), (x2, y2) = nodes
    rule = composite_rule(TRIANGLE_PANELS)
    total = 0.0
    for a, weight_a in rule:
        for b, weight_b in rule:
            # Collapsed square: the Jacobian over the triangle area is 2 (1 - a).
            s, t = a, b * (1.0 - a)
            total += 2.0 * (1.0 - a) * weight_a * weight_b * function(
                x0 + s * (x1 - x0) + t * (x2 - x0), y0 + s * (y1 - y0) + t * (y2 - y0))
    return total


def region_of(regions, shape):
    return next((region for region in regions if region["where"] == shape), None)


def scalar_profile(regions, dimensions):
    background = region_of(regions, "default")["value"]
    sine = region_of(regions, "sine")

    def profile(x, y):
        if sine:
            wave = sine["value"] * math.sin(2 * math.pi * x)
            return wave if dimensions == 1 else wave * math.sin(2 * math.pi * y)
        for region in regions:
            if region["where"] == "interval" and region["lower"][0] <= x <= region["upper"][0]:
                return region["value"]
            if region["where"] in ("circle", "cone"):
                distance = math.dist((x, y), region["center"]) / region["radius"]
                if distance <= 1.0:
                    slope = background - region["value"] if region["where"] == "cone" else 0.0
                    return region["value"] + slope * distance
        return background

    return profile


def density_profile(regions, gamma):
    sine, vortex = region_of(regions, "sine"), region_of(regions, "vortex")
    if sine:
        return sine, lambda x, y: sine["density"] + sine["value"] * math.sin(2 * math.pi * x)
    if not vortex:
        raise SystemExit("an Euler case needs a sine or vortex region")

    def profile(x, y):
        distance = math.dist((x, y), vortex["center"]) / vortex["radius"]
        swirl = vortex["strength"] / (2 * math.pi) * math.exp(0.5 * (1.0 - distance**2))
        sound_squared = gamma * vortex["pressure"] / vortex["density"]
        temperature = 1.0 - (gamma - 1.0) / (2.0 * sound_squared) * swirl**2
        return vortex["density"] * temperature ** (1.0 / (gamma - 1.0))

    return vortex, profile


def exact_solution(case):
    """Return exact(x, y, t) for the first conserved variable, and the dimension."""
    equation = load(case, "physics.toml")["equation"]
    regions = load(case, "initial/state.toml")["regions"]
    rotation = equation.get("rotation")
    if equation["type"] == "euler":
        moving, profile = density_profile(regions, equation["heat_capacity_ratio"])
        velocity = moving["velocity"]
    else:
        profile = scalar_profile(regions, equation["dimensions"])
        velocity = equation["velocity"]
    if rotation and any(velocity):
        raise SystemExit("combined rotation and translation has no closed form here")
    velocity_x, velocity_y = velocity[0], velocity[1] if len(velocity) > 1 else 0.0

    def exact(x, y, time):
        if rotation:
            angle = -rotation["angular_velocity"] * time
            center_x, center_y = rotation["center"]
            dx, dy = x - center_x, y - center_y
            return profile(center_x + dx * math.cos(angle) - dy * math.sin(angle),
                           center_y + dx * math.sin(angle) + dy * math.cos(angle))
        # Unit periods.
        return profile((x - velocity_x * time) % 1.0, (y - velocity_y * time) % 1.0)

    return exact, equation["dimensions"]


def snapshot_error(snapshot, exact, time, norm):
    total = 0.0
    for nodes, state in cell_states(snapshot):
        difference = abs(state[0] - cell_average(lambda x, y: exact(x, y, time), nodes))
        total += cell_measure(nodes) * (difference if norm == "L1" else difference**2)
    return total if norm == "L1" else math.sqrt(total)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("wasl", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--levels", type=int, nargs="+",
                        help="elements (1D, default 8 16 32) or cells per box side (2D, default "
                             "8 16 24)")
    parser.add_argument("--minimum-rate", type=float, default=2.7)
    parser.add_argument("--norm", choices=["L1", "L2"], default="L2")
    args = parser.parse_args()

    case = args.case.resolve()
    exact, dimensions = exact_solution(case)
    boundaries = load(case, "mesh/boundaries.toml")["boundaries"]
    periodic = all(boundary["type"] == "periodic" for boundary in boundaries.values())
    order = load(case, "numerics.toml")["dg"]["polynomial_order"]
    write_mesh = write_line_mesh if dimensions == 1 else write_box_mesh
    levels = args.levels or ([8, 16, 32] if dimensions == 1 else [8, 16, 24])

    errors, drifts = [], []
    with tempfile.TemporaryDirectory(prefix="wasl-convergence-") as temporary:
        work = copy_case(case, Path(temporary) / "case")
        for level in levels:
            result = prepare_and_run(args.wasl.resolve(), work, level, write_mesh)
            errors.append(max(snapshot_error(path, exact, time, args.norm)
                              for time, path in snapshots(result)))
            drifts.append(maximum_mass_drift(result))

    rates = [
        math.log(errors[index - 1] / errors[index])
        / math.log(levels[index] / levels[index - 1])
        for index in range(1, len(errors))
    ]
    print(f"{'elements' if dimensions == 1 else 'cells_per_side'},"
          f"{args.norm}_cell_average_error,rate,mass_drift")
    for index, (level, error) in enumerate(zip(levels, errors)):
        rate = "" if index == 0 else f"{rates[index - 1]:.3f}"
        print(f"{level},{error:.6e},{rate},{drifts[index]:.1e}")
    if not rates or min(rates) < args.minimum_rate:
        raise SystemExit(f"convergence failed: minimum rate {min(rates, default=0):.3f} < "
                         f"{args.minimum_rate}")
    if periodic and max(drifts) > CONSERVATION:
        raise SystemExit(f"conservation failed: mass drift {max(drifts):.1e} > {CONSERVATION}")
    print(f"P{order} convergence verified: minimum rate {min(rates):.3f}")


if __name__ == "__main__":
    main()
