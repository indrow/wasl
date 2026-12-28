# Advected density wave

This P2 tutorial is the smooth 1D Euler case. The density
`1 + 0.2 sin(2 pi x)` moves once around the periodic unit interval at uniform
velocity and pressure. That is an exact solution of the nonlinear equations: the
wave translates without changing shape. Limiting is off.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/euler/density-wave
gmsh -1 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/convergence.py target/debug/wasl-cli \
  cases/tutorials/euler/density-wave
```

```text
elements,L2_cell_average_error,rate,mass_drift
8,3.619264e-05,,5.6e-14
16,1.187403e-06,4.930,1.1e-13
32,3.772888e-08,4.976,2.2e-13
```

The error compares density cell averages. Every P2 rate must be at least 2.7;
cell averages of a DG solution on a uniform mesh converge faster than the
solution itself, up to order `2p + 1`. Mass must stay constant to `1e-12`.
