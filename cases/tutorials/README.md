# Tutorials

Every tutorial is a complete case directory with a README, a Gmsh geometry, and
one verification command. The verification commands generate their own meshes,
work in a temporary directory, and do not need Gmsh.

Start with these two:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/advection/smooth-periodic
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/euler/isentropic-vortex
```

Run them from the repository root. Each prints its errors and ends with a line
that contains `verified`, or exits with an error that names the failed check.

## One dimension

| Tutorial | Shows |
| --- | --- |
| [`advection/line-pulse`](advection/line-pulse/README.md) | Periodic advection of a jump |
| [`advection/smooth-periodic`](advection/smooth-periodic/README.md) | P2 convergence |
| [`advection/line-inflow`](advection/line-inflow/README.md) | Inflow and outflow boundaries |
| [`euler/density-wave`](euler/density-wave/README.md) | Smooth Euler convergence |
| [`euler/sod-shock-tube`](euler/sod-shock-tube/README.md) | Shock capturing with WENO limiting |
| [`workflow/restart`](workflow/restart/README.md) | Checkpoints and exact restart |
| [`workflow/post-processing`](workflow/post-processing/README.md) | Reading and converting run output |

## Two dimensions

| Tutorial | Shows |
| --- | --- |
| [`advection/rotating-cone`](advection/rotating-cone/README.md) | Solid-body rotation |
| [`advection/diagonal-wave`](advection/diagonal-wave/README.md) | P2 convergence across the mesh |
| [`euler/isentropic-vortex`](euler/isentropic-vortex/README.md) | Smooth 2D Euler convergence |
| [`euler/supersonic-wedge`](euler/supersonic-wedge/README.md) | Inflow, outflow, and walls around a shock |
| [`euler/partitioned-vortex`](euler/partitioned-vortex/README.md) | Two MPI ranks and parallel restart |

`cargo test -p wasl-cli --test tutorials` runs every serial verification.
`cargo test -p wasl-cli --features mpi --test partitioned` runs the MPI one.
