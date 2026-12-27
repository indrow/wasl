# Rotating cone

This P2 tutorial turns a cone once counterclockwise about the center of the unit
square. `physics.toml` adds a solid-body rotation to the (zero) uniform velocity:

```toml
[equation.rotation]
center = [0.5, 0.5]
angular_velocity = 6.283185307179586
```

The velocity normal to opposite sides of the box is equal, so periodic
boundaries conserve mass exactly. The cone itself never reaches them.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/advection/rotating-cone
gmsh -2 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/advection/rotating-cone \
  --norm L1 --minimum-rate 1.2
```

```text
cells_per_side,L1_cell_average_error,rate,mass_drift
8,5.927702e-03,,9.4e-16
16,1.583534e-03,1.904,1.8e-15
24,9.158927e-04,1.350,2.7e-15
```

The error is the largest over all snapshots, so a cone that turns the wrong way
or not at all fails. The kinks at the tip and the rim limit L1 convergence to
between first and second order. Mass must stay constant to `1e-12` at every step.
