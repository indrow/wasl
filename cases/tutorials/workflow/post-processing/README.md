# Post-processing

This tutorial covers what a run leaves behind and how to read it. The case is a
shock tube closed by slip walls. Its waves reflect at both ends while mass and
total energy stay constant, so every output can be checked against another.

From the repository root, generate the mesh, prepare it, and run:

```bash
case=cases/tutorials/workflow/post-processing
gmsh -1 $case/mesh/geometry.geo -format msh41 -o $case/mesh/source.msh
cargo run --release -p wasl-cli -- mesh prepare \
  $case/mesh/source.msh $case/mesh/prepared.h5
cargo run --release -p wasl-cli -- run $case
```

The run directory `$case/results/run-000001` contains:

| File | Content |
| --- | --- |
| `effective.toml` | The complete merged configuration of this run |
| `history.csv` | `step,time,dt,mass`, one row per history interval |
| `solution-NNNNNN.vtu` | Cell averages of one snapshot |
| `solution.pvd` | All snapshots with their times; open this in ParaView |
| `checkpoint-NNNNNN.h5` | Full modal state for restarts |

An Euler snapshot stores density, x-momentum, y-momentum, and total energy as the
four components of the `state` array. Convert one to density, velocity, and
pressure for a spreadsheet or plotting tool:

```bash
python3 scripts/snapshot_csv.py --gamma 1.4 \
  $case/results/run-000001/solution-001000.vtu > profile.csv
```

Inspect a checkpoint, or turn it back into a snapshot:

```bash
checkpoint=$(ls $case/results/run-000001/checkpoint-*.h5)
cargo run --release -p wasl-cli -- inspect $checkpoint
cargo run --release -p wasl-cli -- export \
  $checkpoint $case/mesh/prepared.h5 exported.vtu
```

Verify the case without Gmsh:

```bash
cargo build -p wasl-cli
python3 scripts/post_processing.py target/debug/wasl-cli \
  cases/tutorials/workflow/post-processing
```

The verifier checks to `1e-12` that the mass in `history.csv` is constant and
equals the density integral of each snapshot, that total energy is the same in
every snapshot, that `wasl export` reproduces the final snapshot, and that the CSV
conversion keeps the energy.
