# Case Format

A case directory has one entry point and small included TOML files:

```text
case/
├── case.toml
├── physics.toml
├── numerics.toml
├── solver.toml
├── mesh/
│   ├── geometry.geo
│   ├── source.msh
│   ├── prepared.h5
│   └── boundaries.toml
├── initial/state.toml
└── results/
```

Every TOML file starts with `format_version = 1`. Paths are relative to the
case directory. `case.toml` names the prepared mesh and included files. A run
must validate all files before allocating numerical state and must write the
merged effective configuration to a new result directory.

Normal users select compiled equations, fluxes, basis/order, time integrator,
boundaries, and output intervals by name. v0.1 does not accept arbitrary PDE
expressions or scripts.

`cases/tutorials/README.md` lists a verified example of every feature below.
Generate ignored `prepared.h5` runtime caches with `wasl mesh prepare` after
producing a Gmsh MSH 4.1 file.

## Velocity

Scalar advection takes a uniform `velocity` with one component per dimension. 2D
cases may add a solid-body rotation, counterclockwise in radians per unit time:

```toml
[equation]
type = "scalar_advection"
dimensions = 2
velocity = [0.0, 0.0]

[equation.rotation]
center = [0.5, 0.5]
angular_velocity = 6.283185307179586
```

## Initial regions

`initial/state.toml` lists regions from a small controlled set. The first region
that contains a point sets its state, and exactly one `default` region fills the
rest.

| `where` | Fields | Dimensions | Equations |
| --- | --- | --- | --- |
| `default` | none | 1, 2 | both |
| `interval` | `lower`, `upper` | 1 | both |
| `circle` | `center`, `radius` | 2 | both |
| `cone` | `center`, `radius` | 2 | scalar |
| `sine` | none | 1, 2 (Euler: 1) | both |
| `vortex` | `center`, `radius`, `strength` | 2 | Euler |

Scalar regions set `value`. Euler regions set `density`, `velocity`, and
`pressure`.

- `cone` falls linearly from `value` at its center to the default value at its rim.
- A scalar `sine` is `value * sin(2 pi x)` in 1D and
  `value * sin(2 pi x) sin(2 pi y)` in 2D. It replaces every other region.
- An Euler `sine` adds `value * sin(2 pi x)` to `density`. The amplitude must stay
  below the density.
- `vortex` superposes an isentropic vortex on its state as the free stream. At
  distance `r` core radii from the center, the counterclockwise swirl speed is
  `strength / (2 pi) * r * exp((1 - r^2) / 2)`. Place periodic sides at least five
  radii from the center. A strength that would make the core temperature
  nonpositive is rejected.

## Boundaries

`mesh/boundaries.toml` assigns one condition to each boundary physical group,
keyed by its Gmsh physical name:

```toml
format_version = 1

[boundaries.left]
type = "inflow"
value = 1.0

[boundaries.right]
type = "outflow"
```

- `periodic` wraps to the opposite boundary; name it with `pair`. Periodic
  conditions apply to both ends of a line together.
- `inflow` prescribes a fixed exterior state. Scalar advection requires a
  finite `value`; where the flow leaves the domain the value is unused. Euler
  requires a primitive `density`, `velocity`, and `pressure`; all of it enters the
  domain at a supersonic inlet, and otherwise the HLLC flux selects the incoming
  waves.
- `outflow` copies the interior trace, so waves leave without reflection.
- `slip_wall` mirrors the normal momentum, so no mass or energy crosses (Euler
  only).

Serial Euler cases in 1D and 2D and serial 1D scalar advection accept every
condition of their equation. In 2D, `periodic` applies to all sides of an
axis-aligned box and cannot be combined with other conditions. 2D scalar advection
and MPI cases support `periodic` only.

At run time every boundary face's physical group must have a condition and
every configured name must match a boundary face; either mistake fails with the
boundary name.

## Commands

```bash
wasl check path/to/case
wasl mesh prepare path/to/source.msh path/to/prepared.h5
wasl run path/to/case
wasl restart path/to/case path/to/checkpoint.h5
wasl inspect path/to/checkpoint.h5
wasl export path/to/checkpoint.h5 path/to/prepared.h5 output.vtu
```

`check` validates configuration without requiring the prepared mesh. `run` and
`restart` require a readable prepared mesh and create the next
`results/run-NNNNNN` directory atomically. Each directory contains the fully
resolved `effective.toml`; restart directories also record checkpoint
provenance for serial runs. A completed serial run also contains `history.csv`,
numbered HDF5 checkpoints and VTU snapshots, and `solution.pvd`.

The serial case driver supports 1D line and 2D straight-triangle meshes:

- Scalar advection uses `equation.type = "scalar_advection"`, one velocity
  component per dimension, and `flux.type = "upwind"`.
- Euler uses `equation.type = "euler"`,
  `heat_capacity_ratio = 1.4`, `flux.type = "hllc"`, and primitive regions
  with positive `density`, a velocity vector, and positive `pressure`.
- Euler limiting is selected with `limiting.enabled = true`. Optional
  `sensor_threshold`, `density_floor`, and `pressure_floor` values default to
  `1e-3`, `1e-10`, and `1e-10`.

Periodic 1D scalar advection and periodic 2D Euler, with or without limiting, also
run on exactly two ranks with `parallel.type = "mpi"`. Build and run the MPI
variant with:

```bash
cargo build -p wasl-cli --features mpi
mpirun -np 2 target/debug/wasl-cli run path/to/case
mpirun -np 2 target/debug/wasl-cli restart path/to/case \
  path/to/checkpoint-NNNNNN-rank-000000.h5
```

The MPI restart command derives the other rank-local checkpoint path from the
rank-0 filename. Each rank writes its own checkpoint and VTU piece; rank 0 also
writes `solution-NNNNNN.pvtu`, `solution.pvd`, and `history.csv`. When one rank
fails, both stop with an error. Scalar limiting, 2D scalar advection with MPI, and
1D Euler with MPI fail explicitly at dispatch until their numerical drivers are
connected.
