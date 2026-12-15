//! Shard manifest: groups the global Phase-P buckets into contiguous bucket-ranges
//! (shards) with FROZEN geometry, so Phase-3 shard processes reconstruct identical site
//! ranges without re-deriving bucket size (which depends on per-host available RAM).

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// One shard = a contiguous run of whole buckets. `start_site_idx`/`end_site_idx` are the
/// half-open site range (== `bucket_starts[bucket_lo]` .. `bucket_starts[bucket_hi]`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ShardEntry {
    pub shard_id: usize,
    pub bucket_lo: usize,
    pub bucket_hi: usize,
    pub start_site_idx: usize,
    pub end_site_idx: usize,
    pub site_count: usize,
}

/// Frozen Phase-2 geometry + the shard partition. Written once by Phase 2, read by every
/// Phase-3 shard and by Phase-4 assembly. Shards MUST take geometry from here, never re-derive.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ShardManifest {
    /// Variable-width bucket boundaries (`num_buckets + 1` entries): bucket `b` owns global
    /// sites `[bucket_starts[b], bucket_starts[b+1])`. Frozen here so every shard process
    /// reconstructs identical per-bucket site ranges without re-deriving width-aware sizing.
    pub bucket_starts: Vec<usize>,
    pub num_buckets: usize,
    pub num_sites: usize,
    pub num_samples: usize,
    pub shards: Vec<ShardEntry>,
}

impl ShardManifest {
    /// Largest bucket's site count — the output Parquet row-group cap, so no bucket auto-splits
    /// mid-write (the per-bucket flush in `run_phaseg_pipeline` then yields one row group per
    /// bucket). 0 only for an empty manifest.
    pub fn max_bucket_size(&self) -> usize {
        self.bucket_starts.windows(2).map(|w| w[1] - w[0]).max().unwrap_or(0)
    }

    pub fn to_json(&self) -> Result<String> {
        serde_json::to_string_pretty(self).context("serializing shard manifest")
    }
    pub fn from_json(s: &str) -> Result<Self> {
        serde_json::from_str(s).context("parsing shard manifest")
    }
    pub fn write(&self, path: &Path) -> Result<()> {
        std::fs::write(path, self.to_json()?)
            .with_context(|| format!("writing manifest {}", path.display()))
    }
    pub fn read(path: &Path) -> Result<Self> {
        let s = std::fs::read_to_string(path)
            .with_context(|| format!("reading manifest {}", path.display()))?;
        Self::from_json(&s)
    }
}

/// Partition `[0, num_buckets)` into `n_shards` contiguous bucket-ranges of approximately
/// equal bucket count (`ceil(num_buckets / n_shards)`). Site ranges come straight from
/// `bucket_starts` (`num_buckets + 1` boundaries, last == `num_sites`). Empty trailing shards
/// (when n_shards > num_buckets) are dropped.
pub fn group_buckets_into_shards(
    num_buckets: usize,
    n_shards: usize,
    bucket_starts: &[usize],
    num_sites: usize,
    num_samples: usize,
) -> ShardManifest {
    let n_shards = n_shards.max(1);
    let per = num_buckets.div_ceil(n_shards).max(1);
    let mut shards = Vec::new();
    let mut bucket_lo = 0usize;
    while bucket_lo < num_buckets {
        let bucket_hi = (bucket_lo + per).min(num_buckets);
        let start_site_idx = bucket_starts[bucket_lo];
        let end_site_idx = bucket_starts[bucket_hi];
        shards.push(ShardEntry {
            shard_id: shards.len(),
            bucket_lo,
            bucket_hi,
            start_site_idx,
            end_site_idx,
            site_count: end_site_idx - start_site_idx,
        });
        bucket_lo = bucket_hi;
    }
    ShardManifest { bucket_starts: bucket_starts.to_vec(), num_buckets, num_sites, num_samples, shards }
}

/// Reconstruct, from disk, the per-bucket shard files for buckets `[bucket_lo, bucket_hi)`.
/// Returns one `Vec<PathBuf>` per bucket in range (index 0 == bucket_lo), each holding that
/// bucket's `bucket_{b:05}_{file:04}.parquet` files sorted by name (empty if none — a bucket
/// no observation overlapped). Mirrors the naming in `observation_buckets::partition_one_file`.
pub fn bucket_files_in_range(
    bucket_dir: &Path,
    bucket_lo: usize,
    bucket_hi: usize,
) -> Result<Vec<Vec<PathBuf>>> {
    let mut groups: Vec<Vec<PathBuf>> = vec![Vec::new(); bucket_hi.saturating_sub(bucket_lo)];
    for entry in std::fs::read_dir(bucket_dir)
        .with_context(|| format!("reading bucket dir {}", bucket_dir.display()))?
    {
        let path = entry?.path();
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else { continue };
        // bucket_{b:05}_{file:04}.parquet
        let Some(rest) = name.strip_prefix("bucket_") else { continue };
        let Some(b_str) = rest.split('_').next() else { continue };
        let Ok(b) = b_str.parse::<usize>() else { continue };
        if b >= bucket_lo && b < bucket_hi {
            groups[b - bucket_lo].push(path);
        }
    }
    for g in &mut groups {
        g.sort();
    }
    Ok(groups)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Equal-stride boundaries for `num_buckets` buckets of `bucket_size` sites over
    /// `total_sites` — the uniform (liftover-off) geometry the old scalar `bucket_size` implied.
    fn stride_starts(num_buckets: usize, bucket_size: usize, total_sites: usize) -> Vec<usize> {
        (0..=num_buckets).map(|b| (b * bucket_size).min(total_sites)).collect()
    }

    #[test]
    fn groups_buckets_evenly_and_tiles_index_space() {
        let starts = stride_starts(10, 1000, 9500);
        let m = group_buckets_into_shards(10, 4, &starts, 9500, 25_000);
        assert_eq!(m.shards.len(), 4);
        assert_eq!(m.shards[0].bucket_lo, 0);
        assert_eq!(m.shards.last().unwrap().bucket_hi, 10);
        let mut prev = 0;
        let mut site_sum = 0usize;
        for s in &m.shards {
            assert_eq!(s.bucket_lo, prev, "contiguous bucket ranges");
            prev = s.bucket_hi;
            assert_eq!(s.start_site_idx, s.bucket_lo * 1000);
            site_sum += s.site_count;
        }
        assert_eq!(site_sum, 9500, "site_count tiles total_sites");
        assert_eq!(m.shards.last().unwrap().end_site_idx, 9500);
    }

    #[test]
    fn handles_more_shards_than_buckets() {
        let starts = stride_starts(3, 1000, 2500);
        let m = group_buckets_into_shards(3, 8, &starts, 2500, 25_000);
        let nonempty: usize = m.shards.iter().filter(|s| s.bucket_hi > s.bucket_lo).count();
        assert_eq!(nonempty, 3);
        let site_sum: usize = m.shards.iter().map(|s| s.site_count).sum();
        assert_eq!(site_sum, 2500);
    }

    #[test]
    fn addressor_groups_files_by_bucket_in_range() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        for name in [
            "bucket_00000_0000.parquet", "bucket_00000_0001.parquet", // bucket 0, two input files
            "bucket_00002_0000.parquet",                              // bucket 2
            "bucket_00005_0000.parquet",                              // bucket 5 (out of range)
            "not_a_bucket.parquet",                                   // ignored
        ] {
            std::fs::write(d.join(name), b"x").unwrap();
        }
        // Range [0,3): buckets 0,1,2. Bucket 0 has 2 files, 1 has none, 2 has one.
        let groups = bucket_files_in_range(d, 0, 3).unwrap();
        assert_eq!(groups.len(), 3);
        assert_eq!(groups[0].len(), 2, "bucket 0 has two input-file shards");
        assert_eq!(groups[1].len(), 0, "bucket 1 empty (no obs overlapped)");
        assert_eq!(groups[2].len(), 1);
        assert!(groups[0][0].file_name().unwrap().to_str().unwrap().ends_with("0000.parquet"));
    }

    #[test]
    fn json_round_trips() {
        let starts = stride_starts(10, 1000, 9500);
        let m = group_buckets_into_shards(10, 4, &starts, 9500, 25_000);
        let json = m.to_json().unwrap();
        let back = ShardManifest::from_json(&json).unwrap();
        assert_eq!(back.bucket_starts, starts);
        assert_eq!(back.max_bucket_size(), 1000);
        assert_eq!(back.num_buckets, 10);
        assert_eq!(back.num_sites, 9500);
        assert_eq!(back.num_samples, 25_000);
        assert_eq!(back.shards.len(), 4);
        assert_eq!(back.shards[2].bucket_lo, m.shards[2].bucket_lo);
    }
}
