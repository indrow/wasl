//! The partitioned-vortex tutorial's verification command. It needs mpirun, so
//! it runs only with `--features mpi`.

#![cfg(feature = "mpi")]

mod verifier;

#[test]
fn partitioned_vortex_matches_serial_and_restarts_exactly() {
    verifier::verify("partitioned_run.py", "euler/partitioned-vortex", &[]);
}
