//! Opt-in removal of joint-calling intermediates after the final genotypes_columnar.parquet is
//! written. Coverage and observations are genotyping INPUTS — discovery writes them and the
//! genotyper reads them for ref-fill; nothing downstream reads them, so once the final columnar
//! genotypes exist they are reclaimable scratch. Kept by default because `--db-mode reuse`
//! re-genotyping reads them.

use anyhow::{bail, Result};
use std::path::Path;
use tracing::{info, warn};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CleanupScope {
    Normal,
    Sharded,
}

/// A removable intermediate at a fixed, known-in-advance path under the output directory.
enum Fixed {
    Dir(&'static str),
    File(&'static str),
}

fn fixed_targets(scope: CleanupScope) -> Vec<Fixed> {
    // The AD sidecar (`--liftover-fields`, Stage 2a) is a KEPT deliverable, not a
    // regeneratable-by-rerun genotyping intermediate like coverage/observations: export
    // reads it directly (`glnexus-export`), so removing it here would leave export
    // hard-erroring "not found" on any run that opted into `--liftover-fields` and
    // `--cleanup-intermediates` together. Treated the same as `genotypes_columnar.parquet`
    // — never listed as reclaimable.
    let mut targets = vec![Fixed::Dir("coverage")];
    if scope == CleanupScope::Sharded {
        targets.push(Fixed::Dir("obs_buckets"));
        targets.push(Fixed::File("shard_manifest.json"));
    }
    targets
}

/// (prefix, suffix) pairs removed by a single directory scan — a dependency-free stand-in for
/// `prefix*suffix` globs, since the exact per-chunk filenames aren't known in advance.
fn prefix_patterns(scope: CleanupScope) -> Vec<(&'static str, &'static str)> {
    let mut patterns = vec![("observations_", ".parquet"), ("ref_coverage_", ".parquet")];
    if scope == CleanupScope::Sharded {
        patterns.push(("genotypes_columnar.shard_", ".parquet"));
        patterns.push(("an_sc.shard_", ".parquet"));
        // The `.shard_` infix keeps this from matching the assembled `format_fields.parquet`
        // (a kept deliverable — see `fixed_targets`'s comment); only the per-shard liftover
        // sidecar scratch (Task 1) is reclaimable here.
        patterns.push(("format_fields.shard_", ".parquet"));
    }
    patterns
}

/// Remove joint-calling intermediates under `output_dir`. Precondition: `genotypes_columnar.parquet`
/// must exist and be non-empty, else this returns an error WITHOUT removing anything — this is the
/// ONLY error this function returns. Cleanup runs after genotyping has already succeeded and every
/// output is durably written, so beyond the precondition it must never fail the run: individual
/// removal failures, a failed directory scan, and unreadable directory entries are all logged
/// (`warn!`) and skipped.
pub fn cleanup_intermediates(output_dir: &Path, scope: CleanupScope) -> Result<()> {
    let final_output = output_dir.join("genotypes_columnar.parquet");
    let is_present_nonempty = std::fs::metadata(&final_output)
        .map(|metadata| metadata.is_file() && metadata.len() > 0)
        .unwrap_or(false);
    if !is_present_nonempty {
        bail!(
            "refusing to clean intermediates: {} is missing or empty",
            final_output.display()
        );
    }

    let mut removed_count = 0usize;
    let mut reclaimed_bytes = 0u64;
    for target in fixed_targets(scope) {
        match target {
            Fixed::Dir(name) => {
                let path = output_dir.join(name);
                if path.is_dir() {
                    reclaimed_bytes += directory_size(&path);
                    remove_and_count(&path, true, &mut removed_count);
                }
            }
            Fixed::File(name) => {
                let path = output_dir.join(name);
                if path.is_file() {
                    reclaimed_bytes += file_len(&path);
                    remove_and_count(&path, false, &mut removed_count);
                }
            }
        }
    }

    // Single directory scan: each entry is checked against every prefix/suffix pattern for this
    // scope, rather than re-scanning the directory once per pattern.
    let patterns = prefix_patterns(scope);
    match std::fs::read_dir(output_dir) {
        Err(error) => {
            warn!("cleanup: failed to scan {} for intermediate patterns, skipping pattern sweep: {error}", output_dir.display());
        }
        Ok(entries) => {
            for entry in entries {
                let entry = match entry {
                    Ok(entry) => entry,
                    Err(error) => {
                        warn!("cleanup: failed to read a directory entry in {}: {error}", output_dir.display());
                        continue;
                    }
                };
                let path = entry.path();
                if !path.is_file() {
                    continue;
                }
                let file_name = entry.file_name();
                let file_name = file_name.to_string_lossy();
                let matches_pattern = patterns
                    .iter()
                    .any(|(prefix, suffix)| file_name.starts_with(prefix) && file_name.ends_with(suffix));
                if matches_pattern {
                    reclaimed_bytes += file_len(&path);
                    remove_and_count(&path, false, &mut removed_count);
                }
            }
        }
    }

    info!(
        "cleanup: removed {} intermediate item(s), reclaimed {:.1} MB",
        removed_count,
        reclaimed_bytes as f64 / (1024.0 * 1024.0)
    );
    Ok(())
}

fn remove_and_count(path: &Path, is_dir: bool, removed_count: &mut usize) {
    let result = if is_dir {
        std::fs::remove_dir_all(path)
    } else {
        std::fs::remove_file(path)
    };
    match result {
        Ok(()) => *removed_count += 1,
        Err(error) => warn!("failed to remove {}: {error}", path.display()),
    }
}

fn file_len(path: &Path) -> u64 {
    std::fs::metadata(path).map(|meta| meta.len()).unwrap_or(0)
}

/// Best-effort recursive byte count for the reclaim log; unreadable entries contribute 0.
/// Sizing only feeds the human-readable "reclaimed N MB" summary, not correctness, so failures
/// are intentionally swallowed here rather than `warn!`-logged like the rest of this module.
fn directory_size(dir: &Path) -> u64 {
    let mut total = 0u64;
    if let Ok(entries) = std::fs::read_dir(dir) {
        for entry in entries.filter_map(std::result::Result::ok) {
            match entry.file_type() {
                Ok(file_type) if file_type.is_dir() => total += directory_size(&entry.path()),
                Ok(file_type) if file_type.is_file() => total += file_len(&entry.path()),
                _ => {}
            }
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn seed_kept(dir: &Path) {
        // The final deliverable must be non-empty for the precondition to pass.
        fs::write(dir.join("genotypes_columnar.parquet"), b"PAR1_final_bytes").unwrap();
        fs::write(dir.join("unified_sites.parquet"), b"sites").unwrap();
        fs::write(dir.join("sample_map.parquet"), b"samples").unwrap();
        fs::write(dir.join("chrom_map.parquet"), b"chroms").unwrap();
        fs::write(dir.join("sample_genotypes.parquet"), b"genos").unwrap();
        // The AD sidecar (`--liftover-fields`) is a kept deliverable like
        // `genotypes_columnar.parquet` — export reads it directly, so cleanup must
        // never remove it.
        fs::write(dir.join("format_fields.parquet"), b"adsidecar").unwrap();
    }

    fn seed_normal_intermediates(dir: &Path) {
        let coverage = dir.join("coverage").join("chr0");
        fs::create_dir_all(&coverage).unwrap();
        fs::write(coverage.join("sample_0000.bin"), vec![0u8; 4096]).unwrap();
        fs::write(dir.join("observations_0000.parquet"), b"obs0").unwrap();
        fs::write(dir.join("observations_0001.parquet"), b"obs1").unwrap();
        fs::write(dir.join("ref_coverage_0000.parquet"), b"refcov").unwrap();
    }

    fn seed_sharded_intermediates(dir: &Path) {
        let buckets = dir.join("obs_buckets");
        fs::create_dir_all(&buckets).unwrap();
        fs::write(buckets.join("bucket_00000_0000.parquet"), b"bucket0").unwrap();
        fs::write(dir.join("genotypes_columnar.shard_0000.parquet"), b"slice0").unwrap();
        fs::write(dir.join("an_sc.shard_0000.parquet"), b"ansc0").unwrap();
        fs::write(dir.join("format_fields.shard_0000.parquet"), b"sidecar0").unwrap();
        fs::write(dir.join("shard_manifest.json"), b"{}").unwrap();
    }

    #[test]
    fn normal_removes_intermediates_and_keeps_final_store() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        seed_kept(path);
        seed_normal_intermediates(path);

        cleanup_intermediates(path, CleanupScope::Normal).unwrap();

        assert!(!path.join("coverage").exists());
        assert!(!path.join("observations_0000.parquet").exists());
        assert!(!path.join("observations_0001.parquet").exists());
        assert!(!path.join("ref_coverage_0000.parquet").exists());
        assert!(path.join("genotypes_columnar.parquet").exists());
        assert!(path.join("unified_sites.parquet").exists());
        assert!(path.join("sample_map.parquet").exists());
        assert!(path.join("chrom_map.parquet").exists());
        assert!(path.join("sample_genotypes.parquet").exists());
        // Kept deliverable, not cleanup scratch — export reads it directly.
        assert!(path.join("format_fields.parquet").exists());
    }

    #[test]
    fn sharded_also_removes_shard_scratch_and_keeps_final_columnar() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        seed_kept(path);
        seed_normal_intermediates(path);
        seed_sharded_intermediates(path);

        cleanup_intermediates(path, CleanupScope::Sharded).unwrap();

        assert!(!path.join("coverage").exists());
        assert!(!path.join("observations_0000.parquet").exists());
        assert!(!path.join("obs_buckets").exists());
        assert!(!path.join("genotypes_columnar.shard_0000.parquet").exists());
        assert!(!path.join("an_sc.shard_0000.parquet").exists());
        assert!(!path.join("format_fields.shard_0000.parquet").exists());
        assert!(!path.join("shard_manifest.json").exists());
        // The prefix rule must NOT match the final file (no `.shard_` infix).
        assert!(path.join("genotypes_columnar.parquet").exists());
        assert!(path.join("unified_sites.parquet").exists());
        // Kept deliverable, not cleanup scratch — export reads it directly.
        assert!(path.join("format_fields.parquet").exists());
    }

    #[test]
    fn precondition_missing_final_output_deletes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        seed_normal_intermediates(path); // no genotypes_columnar.parquet
        fs::write(path.join("unified_sites.parquet"), b"sites").unwrap();
        fs::write(path.join("format_fields.parquet"), b"adsidecar").unwrap();

        let result = cleanup_intermediates(path, CleanupScope::Normal);
        assert!(result.is_err());
        assert!(path.join("coverage").exists());
        assert!(path.join("observations_0000.parquet").exists());
        assert!(path.join("format_fields.parquet").exists());
    }

    #[test]
    fn precondition_empty_final_output_deletes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        fs::write(path.join("genotypes_columnar.parquet"), b"").unwrap(); // zero length == corrupt
        seed_normal_intermediates(path);

        let result = cleanup_intermediates(path, CleanupScope::Normal);
        assert!(result.is_err());
        assert!(path.join("coverage").exists());
    }

    #[test]
    fn idempotent_second_run_is_clean_noop() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        seed_kept(path);
        seed_normal_intermediates(path);

        cleanup_intermediates(path, CleanupScope::Normal).unwrap();
        cleanup_intermediates(path, CleanupScope::Normal).unwrap(); // targets already gone -> Ok
        assert!(path.join("genotypes_columnar.parquet").exists());
    }
}
