# Building

## Dependencies

| Dependency | Version | Purpose |
| --- | --- | --- |
| CMake | 3.25+ | Presets and C++ build |
| Ninja | any | CMake generator |
| C++ compiler | C++20 | Numerical core |
| Rust and Cargo | 2021 edition | CLI and bridge |
| HDF5 (C++) | distribution package | Prepared meshes and checkpoints |
| Python | 3.11+ | Tutorial verifiers, standard library only |
| Open MPI | optional | `cpu-mpi` preset and Cargo `mpi` feature |
| Gmsh | optional | Generating tutorial meshes |
| clang-format, rustfmt | development | Formatting checks |

`docker/Dockerfile` installs everything except Gmsh.

## Native build

```bash
cmake --preset cpu-debug
cmake --build --preset cpu-debug
ctest --preset cpu-debug
cargo test --workspace
```

`cargo test` also runs every serial tutorial verification. Cargo compiles the C++
solver with optimization in dev builds, so these finish in about a minute.
The MPI checks need Open MPI:

```bash
cmake --preset cpu-mpi
cmake --build --preset cpu-mpi
ctest --preset cpu-mpi -R wasl.mpi
cargo test -p wasl-cli --features mpi --test partitioned
```

## Docker build

```bash
docker compose build dev
docker compose run --rm dev
```

This is the build used by the initial CI job.

## Formatting

```bash
find cpp crates -type f \( -name '*.hpp' -o -name '*.cpp' \) -print0 \
  | xargs -0 clang-format -i
cargo fmt --all
git diff --check
```

CI checks formatting without rewriting files.

## Presets

| Preset | Backend | Purpose |
| --- | --- | --- |
| `cpu-debug` | Standard C++ | CPU development and CI |
| `cpu-mpi` | Standard C++ and Open MPI | Two-rank transport and case tests |
