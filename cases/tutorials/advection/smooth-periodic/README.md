# Smooth periodic advection

This CPU P2 tutorial transports `sin(2 pi x)` on the periodic unit interval.
From the repository root, generate the mesh with Gmsh, prepare it, and run:

```bash
case=cases/tutorials/advection/smooth-periodic
gmsh -1 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/advection/smooth-periodic
```

The command generates uniform 8, 16, and 32 element MSH 4.1 meshes in a
temporary directory, runs the case at each resolution, prints cell-average L2
errors and observed rates, and requires every P2 rate to be at least 2.7. Mass
must stay constant to `1e-12`.
