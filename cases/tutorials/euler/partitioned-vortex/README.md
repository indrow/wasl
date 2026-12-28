# Partitioned vortex

This tutorial runs the vortex of `../isentropic-vortex` on two MPI ranks. Each
rank owns half of the elements and imports one layer of ghosts, including the
elements across the periodic sides. `solver.toml` selects the parallel run with
`parallel.type = "mpi"`.

It needs Open MPI and the opt-in MPI build. From the repository root, generate
the mesh, prepare it, and run:

```bash
case=cases/tutorials/euler/partitioned-vortex
gmsh -2 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo build --release -p wasl-cli --features mpi
target/release/wasl-cli mesh prepare $case/mesh/source.msh $case/mesh/prepared.h5
mpirun -np 2 target/release/wasl-cli run $case
```

Every rank writes its own `checkpoint-NNNNNN-rank-NNNNNN.h5` and VTU piece. Rank 0
writes the `.pvtu` files that join the pieces, `solution.pvd`, and `history.csv`.
To restart both ranks, name the rank 0 checkpoint of any step:

```bash
mpirun -np 2 target/release/wasl-cli restart $case \
  $case/results/run-000001/checkpoint-000040-rank-000000.h5
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli --features mpi
python3 scripts/partitioned_run.py target/debug/wasl-cli \
  cases/tutorials/euler/partitioned-vortex
```

The verifier runs the case on two ranks, restarts it from the middle checkpoint
set, and runs it serially:

```text
check,value,limit
serial cell averages,0.0e+00,1e-12
serial history mass,2.9e-15,1e-12
mass drift,3.1e-15,1e-12
restart cell averages,0.0e+00,0
```

The partitioned cell averages match the serial run, and the restarted run
reproduces the uninterrupted one exactly. If your MPI needs launcher options, pass
them last, for example `--mpirun mpirun --oversubscribe`.
