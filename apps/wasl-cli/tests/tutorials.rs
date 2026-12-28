//! Every serial tutorial's documented verification command, run against the
//! CLI built by Cargo. One binary, so the tutorials run in parallel threads.

mod verifier;

use verifier::verify;

#[test]
fn smooth_periodic_meets_the_p2_rate_and_conserves_mass() {
    verify("convergence.py", "advection/smooth-periodic", &[]);
}

#[test]
fn line_pulse_converges_in_l1_and_conserves_mass() {
    verify(
        "convergence.py",
        "advection/line-pulse",
        &[
            "--norm",
            "L1",
            "--minimum-rate",
            "0.6",
            "--levels",
            "20",
            "40",
            "80",
        ],
    );
}

#[test]
fn line_inflow_balances_mass_and_transports_the_inflow_state() {
    verify("inflow_advection.py", "advection/line-inflow", &[]);
}

#[test]
fn diagonal_wave_meets_the_p2_rate_and_conserves_mass() {
    verify("convergence.py", "advection/diagonal-wave", &[]);
}

#[test]
fn rotating_cone_converges_and_conserves_mass() {
    verify(
        "convergence.py",
        "advection/rotating-cone",
        &["--norm", "L1", "--minimum-rate", "1.2"],
    );
}

#[test]
fn density_wave_meets_the_p2_rate_and_conserves_mass() {
    verify("convergence.py", "euler/density-wave", &[]);
}

#[test]
fn sod_shock_tube_converges_to_the_exact_riemann_solution() {
    verify("sod_shock_tube.py", "euler/sod-shock-tube", &[]);
}

#[test]
fn isentropic_vortex_meets_the_p2_rate_and_conserves_mass() {
    verify("convergence.py", "euler/isentropic-vortex", &[]);
}

#[test]
fn supersonic_wedge_matches_the_exact_oblique_shock() {
    verify("oblique_shock.py", "euler/supersonic-wedge", &[]);
}

#[test]
fn restart_reproduces_the_uninterrupted_run() {
    verify("restart.py", "workflow/restart", &[]);
}

#[test]
fn post_processing_outputs_agree_with_each_other() {
    verify("post_processing.py", "workflow/post-processing", &[]);
}
