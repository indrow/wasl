# Periodic pulse

This P2 tutorial carries a top-hat pulse once around the periodic unit interval
at unit speed. The Gmsh mesh is deliberately nonuniform. The scheme is unlimited,
so small oscillations appear at the two jumps.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/advection/line-pulse
gmsh -1 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/advection/line-pulse \
  --norm L1 --minimum-rate 0.6 --levels 20 40 80
```

```text
elements,L1_cell_average_error,rate,mass_drift
20,4.043275e-02,,5.3e-15
40,2.566998e-02,0.655,1.0e-14
80,1.463166e-02,0.811,1.9e-14
```

The error is the largest over all snapshots, so the pulse must be in the right
place during the run and not only at the end. A jump limits L1 convergence to
below first order. Mass must stay constant to `1e-12` at every step. See
`../smooth-periodic` for the full P2 rate on smooth data.
