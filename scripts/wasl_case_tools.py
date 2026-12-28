"""Shared helpers for tutorial verifiers: meshes, CLI runs, and run output."""

import shutil
import subprocess
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path


def load(case, name):
    """Parse one TOML file of a case directory."""
    with (Path(case) / name).open("rb") as stream:
        return tomllib.load(stream)


# Meshes


def write_line_mesh(path, element_count):
    """Write a uniform unit-interval MSH 4.1 mesh with points "left" and "right"."""
    interior = list(range(2, element_count + 1))
    node_blocks = 3 if interior else 2
    lines = [
        "$MeshFormat", "4.1 0 8", "$EndMeshFormat",
        "$PhysicalNames", "3", '0 2 "left"', '0 3 "right"', '1 1 "fluid"',
        "$EndPhysicalNames", "$Entities", "2 1 0 0", "1 0 0 0 1 2",
        "2 1 0 0 1 3", "1 0 0 0 1 0 0 1 1 2 1 -2", "$EndEntities", "$Nodes",
        f"{node_blocks} {element_count + 1} 1 {element_count + 1}",
        "0 1 0 1", "1", "0 0 0", "0 2 0 1", str(element_count + 1), "1 0 0",
    ]
    if interior:
        lines += ["1 1 0 " + str(len(interior))]
        lines += [str(tag) for tag in interior]
        lines += [f"{(tag - 1) / element_count:.17g} 0 0" for tag in interior]
    lines += [
        "$EndNodes", "$Elements", f"3 {element_count + 2} 1 {element_count + 2}",
        "0 1 15 1", "1 1", "0 2 15 1", f"2 {element_count + 1}",
        f"1 1 1 {element_count}",
    ]
    lines += [f"{index + 3} {index + 1} {index + 2}" for index in range(element_count)]
    lines += ["$EndElements"]
    path.write_text("\n".join(lines) + "\n")


def write_quad_grid_mesh(path, columns, rows, position, side_names):
    """Write an MSH 4.1 triangle mesh of a mapped columns x rows grid.

    position(i, j) returns the (x, y) of a grid node. Each quad is split along
    alternating diagonals. side_names maps "left", "right", "bottom", and "top"
    to physical curve names; sides may share one name.
    """
    def node(i, j):
        return j * (columns + 1) + i + 1

    sides = {
        "left": [(node(0, j), node(0, j + 1)) for j in range(rows)],
        "right": [(node(columns, j), node(columns, j + 1)) for j in range(rows)],
        "bottom": [(node(i, 0), node(i + 1, 0)) for i in range(columns)],
        "top": [(node(i, rows), node(i + 1, rows)) for i in range(columns)],
    }
    triangles = []
    for j in range(rows):
        for i in range(columns):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            triangles += [(a, b, c), (a, c, d)] if (i + j) % 2 == 0 else [(a, b, d), (b, c, d)]

    names = sorted(set(side_names.values()))
    points = [position(i, j) for j in range(rows + 1) for i in range(columns + 1)]
    box = (f"{min(x for x, _ in points):.17g} {min(y for _, y in points):.17g} 0 "
           f"{max(x for x, _ in points):.17g} {max(y for _, y in points):.17g} 0")
    lines = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(names) + 1)]
    lines += [f'1 {tag} "{name}"' for tag, name in enumerate(names, start=2)]
    lines += ['2 1 "fluid"', "$EndPhysicalNames", "$Entities", f"0 {len(sides)} 1 0"]
    lines += [f"{curve} {box} 1 {names.index(side_names[side]) + 2} 0"
              for curve, side in enumerate(sides, start=1)]
    lines += [f"1 {box} 1 1 0", "$EndEntities", "$Nodes",
              f"1 {len(points)} 1 {len(points)}", f"2 1 0 {len(points)}"]
    lines += [str(tag) for tag in range(1, len(points) + 1)]
    lines += [f"{x:.17g} {y:.17g} 0" for x, y in points]
    blocks = [(f"1 {curve} 1", edges) for curve, edges in enumerate(sides.values(), start=1)]
    blocks.append(("2 1 2", triangles))
    total = sum(len(elements) for _, elements in blocks)
    lines += ["$EndNodes", "$Elements", f"{len(blocks)} {total} 1 {total}"]
    tag = 0
    for entity, elements in blocks:
        lines.append(f"{entity} {len(elements)}")
        for nodes in elements:
            tag += 1
            lines.append(" ".join(str(value) for value in (tag, *nodes)))
    lines.append("$EndElements")
    path.write_text("\n".join(lines) + "\n")


def write_box_mesh(path, cells_per_side):
    """Write a unit-box triangle mesh whose whole boundary is the curve "domain"."""
    write_quad_grid_mesh(
        path, cells_per_side, cells_per_side,
        lambda i, j: (i / cells_per_side, j / cells_per_side),
        dict.fromkeys(("left", "right", "bottom", "top"), "domain"),
    )


# CLI runs


def run(command):
    """Run a command and return its output; a failure shows what it printed."""
    result = subprocess.run([str(part) for part in command], text=True, capture_output=True)
    if result.returncode != 0:
        raise SystemExit(f"command failed: {' '.join(map(str, command))}\n"
                         f"{result.stdout}{result.stderr}")
    return result.stdout


def copy_case(case, destination):
    """Copy a case without generated meshes or results."""
    shutil.copytree(case, destination, ignore=shutil.ignore_patterns("results", "*.h5", "*.msh"))
    return destination


def newest_run(case):
    return max((Path(case) / "results").glob("run-*"))


def prepare(wasl, case, resolution, write_mesh=write_line_mesh):
    """Write and prepare the case's mesh."""
    source = case / "mesh/source.msh"
    write_mesh(source, resolution)
    run([wasl, "mesh", "prepare", source, case / "mesh/prepared.h5"])


def prepare_and_run(wasl, case, resolution, write_mesh=write_line_mesh):
    """Mesh the case, run it, and return its run directory."""
    prepare(wasl, case, resolution, write_mesh)
    run([wasl, "run", case])
    return newest_run(case)


# Run output


def cell_states(snapshot):
    """Return ([(x, y) per node], [components]) for every cell of a VTU or PVTU file.

    PVTU pieces are concatenated in rank order, which is global element order.
    """
    snapshot = Path(snapshot)
    root = ET.parse(snapshot)
    if snapshot.suffix == ".pvtu":
        pieces = [piece.get("Source") for piece in root.findall(".//Piece")]
        return [cell for piece in pieces for cell in cell_states(snapshot.parent / piece)]
    piece = root.find(".//Piece")
    coordinates = [float(value) for value in piece.find("./Points/DataArray").text.split()]
    points = list(zip(coordinates[0::3], coordinates[1::3]))
    arrays = {array.get("Name"): array for array in piece.findall("./Cells/DataArray")}
    connectivity = [int(value) for value in arrays["connectivity"].text.split()]
    data = piece.find("./CellData/DataArray")
    width = int(data.get("NumberOfComponents"))
    values = [float(value) for value in data.text.split()]
    cell_count = len(values) // width
    nodes = len(connectivity) // cell_count
    return [
        (
            [points[index] for index in connectivity[nodes * cell:nodes * (cell + 1)]],
            values[width * cell:width * (cell + 1)],
        )
        for cell in range(cell_count)
    ]


def line_cell_states(vtu):
    """Return (left, right, [components]) for every cell of a 1D VTU file."""
    return [(nodes[0][0], nodes[1][0], state) for nodes, state in cell_states(vtu)]


def line_cells(vtu):
    """Return (left, right, cell average) for every cell of a scalar 1D VTU file."""
    return [(left, right, state[0]) for left, right, state in line_cell_states(vtu)]


def cell_measure(nodes):
    """Length of a line cell or area of a triangle cell."""
    if len(nodes) == 2:
        return abs(nodes[1][0] - nodes[0][0])
    (x0, y0), (x1, y1), (x2, y2) = nodes
    return 0.5 * abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0))


def euler_primitive(state, gamma):
    """(density, velocity x, velocity y, pressure) of a conserved state."""
    density, momentum_x, momentum_y, energy = state
    kinetic = 0.5 * (momentum_x**2 + momentum_y**2) / density
    return density, momentum_x / density, momentum_y / density, (gamma - 1.0) * (energy - kinetic)


def snapshots(run_directory):
    """Return (time, path) for every snapshot listed in solution.pvd."""
    run_directory = Path(run_directory)
    entries = ET.parse(run_directory / "solution.pvd").findall(".//DataSet")
    return [(float(entry.get("timestep")), run_directory / entry.get("file")) for entry in entries]


def final_solution(run_directory):
    return snapshots(run_directory)[-1][1]


def history_rows(run_directory):
    """Return (step, time, dt, mass) for every history row."""
    rows = (Path(run_directory) / "history.csv").read_text().splitlines()[1:]
    return [(int(step), float(time), float(dt), float(mass))
            for step, time, dt, mass in (row.split(",") for row in rows if row)]


def history(run_directory):
    """Return (time, mass) for every history row."""
    return [(time, mass) for _, time, _, mass in history_rows(run_directory)]


def maximum_mass_drift(run_directory):
    """Largest deviation from the initial mass, relative to max(1, |mass|)."""
    masses = [mass for _, mass in history(run_directory)]
    return max(abs(mass - masses[0]) for mass in masses) / max(1.0, abs(masses[0]))
