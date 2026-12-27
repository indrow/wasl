# Restart

This tutorial runs the Sod shock tube to the end, then restarts from a checkpoint
in the middle and shows that the second half is reproduced exactly. `solver.toml` writes a checkpoint every 100 steps and keeps
them all.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/workflow/restart
gmsh -1 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

Restart from step 500. The restart writes a new run directory and never changes
the old one:

```bash
cargo run --release -p wasl-cli -- restart $case \
  $case/results/run-000001/checkpoint-000500.h5
cat $case/results/run-000002/restart.txt
```

A checkpoint holds every modal coefficient, the time, and the step at full
precision, together with the path of its prepared mesh. A restart is rejected
when the mesh or the polynomial order differs. To extend a finished run, raise
`run.end_time` in `solver.toml` and restart from its last checkpoint.

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/restart.py target/debug/wasl-cli \
  cases/tutorials/workflow/restart
```

```text
restarted at step 500, compared 576 later steps
provenance recorded,yes
history rows equal,yes
final solutions equal,yes
```

The comparison has no tolerance: every later history row and the final VTU file
must be identical. See `../../euler/partitioned-vortex` for restarts on two MPI
ranks.
