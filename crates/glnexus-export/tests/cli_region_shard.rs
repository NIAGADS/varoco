//! CLI-level conflict rules. These cannot be exercised through the library: the defect they guard
//! is in clap's declarative `conflicts_with_all`, which `export()` never sees.

use std::process::Command;

fn export_bin() -> &'static str {
    env!("CARGO_BIN_EXE_varoco-export")
}

/// clap rejects before it ever opens `--input-dir`, so a nonexistent store still distinguishes a
/// conflict (exit 2, "cannot be used with") from an accepted combination (a later runtime error).
fn rejects_as_conflict(args: &[&str]) -> bool {
    let output = Command::new(export_bin()).args(args).output().expect("running varoco-export");
    String::from_utf8_lossy(&output.stderr).contains("cannot be used with")
}

#[test]
fn regions_is_accepted_alongside_shards_and_jobs() {
    let base = ["--input-dir", "/nonexistent", "--contig", "chr19", "--output", "/tmp/x.bcf"];

    let mut with_shards = base.to_vec();
    with_shards.extend(["--regions", "chr19:1-100", "--shards", "2", "--shard-id", "0"]);
    assert!(!rejects_as_conflict(&with_shards), "--regions must compose with --shard-id");

    let mut with_jobs = base.to_vec();
    with_jobs.extend(["--regions", "chr19:1-100", "--jobs", "4"]);
    assert!(!rejects_as_conflict(&with_jobs), "--regions must compose with --jobs");
}

#[test]
fn mutually_exclusive_combinations_stay_rejected() {
    let base = ["--input-dir", "/nonexistent", "--contig", "chr19", "--output", "/tmp/x.bcf"];

    let mut both_region_forms = base.to_vec();
    both_region_forms.extend(["--regions", "chr19:1-100", "--regions-file", "/tmp/r.txt"]);
    assert!(rejects_as_conflict(&both_region_forms), "--regions XOR --regions-file");

    let mut regions_file_sharded = base.to_vec();
    regions_file_sharded.extend(["--regions-file", "/tmp/r.txt", "--shards", "2", "--shard-id", "0"]);
    assert!(rejects_as_conflict(&regions_file_sharded), "--regions-file stays single-task");

    let mut region_with_row_groups = base.to_vec();
    region_with_row_groups
        .extend(["--regions", "chr19:1-100", "--row-group-start", "0", "--row-group-count", "1"]);
    assert!(rejects_as_conflict(&region_with_row_groups), "--regions XOR --row-group-*");
}
