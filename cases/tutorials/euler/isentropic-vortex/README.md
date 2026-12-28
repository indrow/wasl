# Isentropic vortex

This P2 tutorial advects an isentropic vortex across the periodic unit square
with velocity `[1.0, 1.0]`. Pressure gradient and swirl balance exactly, so the
vortex translates without changing shape: a smooth, fully nonlinear 2D solution
of the Euler equations. Limiting is off.

The `vortex` region superposes the vortex on its free stream. Its `radius` is the
core radius and `strength` is `2 pi` times the swirl speed at one core radius. The
box is ten core radii wide, so the swirl at its sides is below `3e-5`.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/euler/isentropic-vortex
gmsh -2 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/euler/isentropic-vortex
```

```text
cells_per_side,L2_cell_average_error,rate,mass_drift
8,2.176108e-03,,6.1e-15
16,2.834912e-04,2.940,1.5e-14
24,7.481018e-05,3.286,2.1e-14
```

The error compares density cell averages. Every P2 rate must be at least 2.7,
and mass must stay constant to `1e-12`. `../partitioned-vortex` runs the same
vortex on two MPI ranks.
