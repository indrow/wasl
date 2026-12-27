# Supersonic wedge

A Mach 2.5 stream meets a 15 degree wedge. The shock stays attached to the
corner, and the exact solution has two uniform states separated by a straight
oblique shock at 36.945 degrees. This P1 tutorial starts from the undisturbed
stream and runs until the flow is steady, with characteristic WENO limiting of
troubled cells and positivity preservation.

`mesh/boundaries.toml` shows all three open Euler conditions: the `inlet`
prescribes a primitive state, the `outlet` lets every wave leave, and the `wall`
curves are slip walls.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/euler/supersonic-wedge
gmsh -2 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/oblique_shock.py target/debug/wasl-cli \
  cases/tutorials/euler/supersonic-wedge
```

```text
cells_per_side,density_L1_error,ratio
12,2.575260e-02,
24,1.339768e-02,1.922
shock angle 36.945 degrees
downstream,computed,exact
density,2.61345,2.61317
pressure,2.46786,2.46750
flow_angle_degrees,15.00016,15.00000
wall-row density,2.54644
upstream deviation,1.2e-14
```

A captured shock limits L1 convergence to first order, so the error should halve
per doubling; the verifier requires a ratio of at least 1.6. Behind the shock,
density, pressure, and flow angle must match the exact state to 0.5 percent, and
the flow ahead of the corner must stay undisturbed.

The downstream check leaves out the two cell rows next to the wedge. The corner
sheds a numerical entropy layer that follows the wall there. Its pressure is
right, but its density is about 3 percent low. The layer gets thinner with the
mesh, but its deficit does not vanish.
