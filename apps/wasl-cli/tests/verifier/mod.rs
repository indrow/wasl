//! Runs a tutorial's verification script; shared by the tutorial test binaries.

use std::path::Path;
use std::process::Command;

/// Run `scripts/<script>` on `cases/tutorials/<tutorial>` and require success.
/// Scripts exit nonzero and print the failed property otherwise.
pub fn verify(script: &str, tutorial: &str, arguments: &[&str]) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let output = Command::new("python3")
        .arg(root.join("scripts").join(script))
        .arg(env!("CARGO_BIN_EXE_wasl-cli"))
        .arg(root.join("cases/tutorials").join(tutorial))
        .args(arguments)
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    println!("{stdout}");
    assert!(
        output.status.success(),
        "{stdout}{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(stdout.contains("verified"), "no verdict in: {stdout}");
}
