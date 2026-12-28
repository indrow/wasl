# Current Project State

Last updated: 2026-12-27
Current milestone: M10 (straight-sided 3D tetrahedral scalar RKDG), not started

## Working

### Repository and tooling

- Repository instructions, architecture, conventions, and roadmap exist.
- CMake builds the C++20 core library, a smoke executable, and registered
  numerical tests through the `cpu-debug` and `cpu-mpi` presets.
- Docker provides a reproducible development environment with HDF5 and
  Open MPI. CI runs the C++, Rust, and tutorial tests, the two-rank MPI tests, and
  the formatting checks.
- The C++ core is organized one concept per file in subsystem subdirectories
  (see `ARCHITECTURE.md`), with private headers beside their sources.

### Numerics

- 1D Legendre and 2D Dubiner modal bases, line and triangle quadrature, affine
  geometry, Gmsh MSH 4.1 import, and canonical line and triangle meshes.
- Deterministic scalar-advection and Euler DG residuals on lines and straight
  triangles, with upwind, Rusanov, and HLLC fluxes. 2D scalar advection takes a
  uniform velocity plus a solid-body rotation.
- SSP-RK3 time integration with CFL time steps, and periodic, inflow, outflow, and
  slip-wall boundary conditions.
- Euler limiting: Persson-style modal-decay sensor, stable troubled-cell
  compaction, neighbor polynomial transform, characteristic simple WENO, and
  density and pressure positivity limiting. Mode-zero coefficients are
  preserved.
- Irregular-mesh convergence and conservation are covered by regressions.
- `wasl.runtime.case-regression` pins every serial case driver (scalar 1D/2D
  P0-P3 with restart, Euler 1D/2D P0-P2 with and without limiting) to stored
  step counts, final times, coefficient norms, and masses at relative `1e-10`.

### Case workflow

- The Rust case loader merges the case TOML files into one checked model,
  names the owning field on every validation failure, and writes a
  deterministic `effective.toml`.
- The CLI provides `check`, `run`, `restart`, `mesh prepare`, `inspect`, and
  `export`. A coarse `cxx` bridge keeps numerical work in C++; Rust passes
  paths and summaries only.
- Prepared HDF5 meshes carry connectivity, metrics, face ownership, physical
  tags, and partition metadata. Versioned HDF5 checkpoints, CSV history, and
  VTU/PVD output are written without linking VTK.
- `wasl run` and `wasl restart` dispatch 1D and 2D scalar-advection and Euler
  cases, including Euler limiting when enabled. Serial Euler cases accept inflow,
  outflow, and slip-wall boundaries, and serial 1D scalar advection inflow and
  outflow, matched to mesh physical names.
- Initial states include intervals, circles, cones, sine waves, a 1D Euler density
  wave, and a 2D isentropic vortex.

### Distributed execution

- Deterministic contiguous-block partitioning with one face-adjacent ghost
  layer (see `ARCHITECTURE.md`).
- A transport-agnostic halo schedule with an in-process oracle, and a
  host-staged nonblocking MPI transport behind `WASL_ENABLE_MPI`.
- Two-rank periodic 1D scalar-advection and 2D Euler cases, with or without
  limiting, run with `parallel.type = "mpi"` and the Cargo `mpi` feature. Ranks
  write owned VTU and checkpoint pieces; rank 0 writes PVTU, PVD, history, and the
  effective configuration. Each rank restarts from its own piece.
- Partitioned 2D Euler is bitwise equal to the serial run, and a restarted run to
  an uninterrupted one. A failure on one rank stops both with an error.

### Tutorials

Every tutorial has a README, a Gmsh geometry, and one verification command that
`cargo test` runs. `cases/tutorials/README.md` is the index.

- `line-pulse`: 1D periodic top-hat; L1 convergence and conservation to `1e-12`.
- `smooth-periodic`, `diagonal-wave`, `density-wave`, `isentropic-vortex`: smooth
  P2 cases for 1D and 2D scalar advection and Euler; every observed rate must be at
  least 2.7, with mass conserved to `1e-12`.
- `rotating-cone`: 2D P2 solid-body rotation; L1 convergence at every snapshot and
  conservation to `1e-12`.
- `line-inflow`: 1D P2 inflow/outflow advection; mass balance, transport of
  the inflow state, and free-stream preservation are verified to `1e-12`.
- `sod-shock-tube`: 1D P2 limited Euler with outflow ends; density L1 error
  against the exact Riemann solution halves per mesh doubling (3.0e-3 at 200
  elements), and a uniform moving state is preserved to `1e-12`.
- `supersonic-wedge`: 2D P1 limited Euler at Mach 2.5 over 15 degrees; first-order
  L1 convergence to the exact oblique shock, and the post-shock state to 0.5
  percent above the wall layer.
- `partitioned-vortex`: 2D Euler on two MPI ranks; equal to the serial run, with an
  exact restart.
- `restart` and `post-processing`: exact 1D restart, and agreement between history,
  snapshots, checkpoints, and CSV conversion.

## Not implemented

- Non-periodic boundaries for 2D scalar advection and for MPI runs, and 2D periodic
  boundaries combined with other conditions.
- MPI for 2D scalar advection and 1D Euler, and scalar-advection limiting.

## Known constraints

- Distributed CPU cases use exactly two MPI ranks.
- Gmsh is not included in the Docker image.
- Slip walls carry a one to two cell numerical entropy layer behind a strong corner
  shock: about 3 percent low density at correct pressure in `supersonic-wedge`.
- Generated `.msh`, `.h5`, build, target, and result files are ignored.

## Next recommended task

Start M10 with the orthonormal tetrahedral basis and its quadrature, the pieces
every later 3D kernel depends on.

Acceptance criteria:

- The reference tetrahedron, its vertex and face order, and its mode order for P0
  to P3 are recorded in `NUMERICAL_CONVENTIONS.md` before the code uses them.
- The basis is orthonormal to `1e-13` under a volume rule that is exact for degree
  `2p`, mode zero is the cell average, and gradients match finite differences.
- Volume and triangular-face rules integrate every monomial up to their stated
  degree to `1e-13`.
- The 1D and 2D bases, and `wasl.runtime.case-regression`, are unchanged.
