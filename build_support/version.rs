// Shared by the build scripts of every binary package (`include!`d), so `--version` names the exact
// build a cluster task ran. Emits VAROCO_BUILD_VERSION, e.g.
// `0.1.0 (14c0138 2026-10-06, release, rustc 1.98.1)`.

use std::path::{Path, PathBuf};
use std::process::Command;

/// Paths whose uncommitted changes alter the compiled binaries. Pipeline config, docs and scripts
/// do not, so a locally edited nextflow.config must not mark a binary as modified.
const BUILD_INPUTS: [&str; 6] = ["src", "crates", "build_support", "build.rs", "Cargo.toml", "Cargo.lock"];

/// Docker builds exclude .git, so the image build passes the commit in through these instead.
const COMMIT_OVERRIDE: &str = "VAROCO_GIT_COMMIT";
const DATE_OVERRIDE: &str = "VAROCO_GIT_DATE";
const MODIFIED_OVERRIDE: &str = "VAROCO_GIT_MODIFIED";

fn git(repo: &Path, args: &[&str]) -> Option<String> {
    let output = Command::new("git").arg("-C").arg(repo).args(args).output().ok()?;
    output.status.success().then(|| String::from_utf8_lossy(&output.stdout).trim().to_string())
}

fn env(name: &str) -> Option<String> {
    std::env::var(name).ok().filter(|value| !value.is_empty())
}

/// Commit, commit date and modified flag, from the override variables or the git checkout.
fn source_state(manifest_dir: &Path) -> (String, String, bool) {
    if let Some(commit) = env(COMMIT_OVERRIDE) {
        let date = env(DATE_OVERRIDE).unwrap_or_else(|| "unknown-date".to_string());
        return (commit, date, env(MODIFIED_OVERRIDE).as_deref() == Some("true"));
    }
    let Some(root) = git(manifest_dir, &["rev-parse", "--show-toplevel"]).map(PathBuf::from) else {
        return ("unknown".to_string(), "unknown-date".to_string(), false);
    };
    watch_git_state(&root);
    let commit = git(&root, &["rev-parse", "--short", "HEAD"]).unwrap_or_else(|| "unknown".to_string());
    let date = git(&root, &["log", "-1", "--format=%cs"]).unwrap_or_else(|| "unknown-date".to_string());
    let mut status_args = vec!["status", "--porcelain", "--"];
    status_args.extend(BUILD_INPUTS);
    let modified = git(&root, &status_args).is_some_and(|status| !status.is_empty());
    (commit, date, modified)
}

/// Rerun when the checked-out commit or any build input changes, or the modified flag goes stale.
fn watch_git_state(root: &Path) {
    for input in BUILD_INPUTS {
        println!("cargo:rerun-if-changed={}", root.join(input).display());
    }
    let mut git_paths = vec!["HEAD".to_string(), "packed-refs".to_string()];
    if let Some(branch) = git(root, &["symbolic-ref", "-q", "HEAD"]) {
        git_paths.push(branch);
    }
    for git_path in git_paths {
        if let Some(path) = git(root, &["rev-parse", "--path-format=absolute", "--git-path", &git_path]) {
            println!("cargo:rerun-if-changed={path}");
        }
    }
}

fn build_description() -> String {
    let profile = env("PROFILE").unwrap_or_else(|| "unknown-profile".to_string());
    let mut description = profile;
    if env("DEBUG").is_some_and(|debug| debug != "false" && debug != "0") {
        description.push_str(" +debuginfo");
    }
    let rustflags: Vec<String> = env("CARGO_ENCODED_RUSTFLAGS")
        .map(|flags| flags.split('\u{1f}').map(str::to_string).collect())
        .unwrap_or_default();
    if !rustflags.is_empty() {
        description.push_str(&format!(", rustflags: {}", rustflags.join(" ")));
    }
    let rustc = env("RUSTC")
        .and_then(|rustc| Command::new(rustc).arg("--version").output().ok())
        .map(|output| String::from_utf8_lossy(&output.stdout).split_whitespace().take(2).collect::<Vec<_>>().join(" "))
        .filter(|version| !version.is_empty())
        .unwrap_or_else(|| "rustc unknown".to_string());
    format!("{description}, {rustc}")
}

fn emit_build_version() {
    for name in [COMMIT_OVERRIDE, DATE_OVERRIDE, MODIFIED_OVERRIDE] {
        println!("cargo:rerun-if-env-changed={name}");
    }
    let manifest_dir = PathBuf::from(env("CARGO_MANIFEST_DIR").unwrap_or_default());
    let (commit, date, modified) = source_state(&manifest_dir);
    let package_version = env("CARGO_PKG_VERSION").unwrap_or_default();
    let modified = if modified { "+modified" } else { "" };
    println!(
        "cargo:rustc-env=VAROCO_BUILD_VERSION={package_version} ({commit}{modified} {date}, {})",
        build_description()
    );
}
