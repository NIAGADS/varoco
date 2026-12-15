//! `--version` is the only way to tell which build a cluster task ran.

use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let output = Command::new("git").current_dir(env!("CARGO_MANIFEST_DIR")).args(args).output().ok()?;
    output.status.success().then(|| String::from_utf8_lossy(&output.stdout).trim().to_string())
}

fn version_output() -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_varoco-export")).arg("--version").output().unwrap();
    assert!(output.status.success(), "--version failed: {}", String::from_utf8_lossy(&output.stderr));
    String::from_utf8_lossy(&output.stdout).trim().to_string()
}

#[test]
fn version_names_the_commit_it_was_built_from() {
    let Some(commit) = git(&["rev-parse", "--short", "HEAD"]) else {
        eprintln!("skipping: not a git checkout");
        return;
    };
    let version = version_output();
    assert!(version.starts_with("varoco-export "), "{version}");
    assert!(version.contains(&format!("({commit}")), "--version must name HEAD {commit}: {version}");
}

#[test]
fn version_flags_uncommitted_changes_to_the_sources_only() {
    let Some(root) = git(&["rev-parse", "--show-toplevel"]) else {
        eprintln!("skipping: not a git checkout");
        return;
    };
    let status = git(&[
        "-C", &root, "status", "--porcelain", "--", "src", "crates", "build_support", "build.rs",
        "Cargo.toml", "Cargo.lock",
    ])
    .unwrap();
    let version = version_output();
    assert_eq!(version.contains("+modified"), !status.is_empty(), "git status [{status}] vs {version}");
}
