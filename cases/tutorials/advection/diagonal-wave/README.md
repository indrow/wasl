# Diagonal wave

This P2 tutorial advects `sin(2 pi x) sin(2 pi y)` along the diagonal of the
periodic unit square with velocity `[1.0, 1.0]`. No mesh direction is aligned
with the flow, and the wave is smooth, so it shows the full order of the 2D
scheme.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/advection/diagonal-wave
gmsh -2 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/advection/diagonal-wave
```

```text
cells_per_side,L2_cell_average_error,rate,mass_drift
8,2.928173e-04,,5.4e-17
16,1.665412e-05,4.136,3.2e-17
24,4.233084e-06,3.378,4.5e-17
```

Every P2 rate must be at least 2.7, and mass must stay constant to `1e-12`.
