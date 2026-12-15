//! Phase P of the streaming genotyper: partition observations into coordinate
//! buckets so genotyping can stream one self-contained bucket at a time.
//!
//! A bucket is a contiguous range of site indices (= a coordinate range, because
//! sites are coordinate-sorted). Each observation is written into the bucket(s) of
//! every site it overlaps (`find_overlapping_sites_into`), once per *distinct* bucket.
//! Spanning deletions overlap many sites and so land in every bucket they touch,
//! making each bucket self-contained (no cross-bucket dependency). The per-bucket
//! `load_observations_into_sites_from_files` re-matches locally and reproduces
//! byte-identical record_views for that bucket's sites.

use crate::parquet_loader::{build_site_interval_index, find_overlapping_sites_into, SiteIntervalIndex};
use anyhow::{bail, Context, Result};
use arrow::array::{ArrayRef, AsArray, RecordBatch, UInt32Array};
use arrow::datatypes::{UInt32Type, UInt64Type};
use glnexus_core::types::UnifiedSite;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use rayon::prelude::*;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Hard cap on simultaneously-open bucket writers (file descriptors).
const MAX_OPEN_BUCKETS: usize = 4096;

/// Per-(site, sample) bucket residency cost — `record_views` + `sample_genotypes`
/// + output cell + allocator overhead — calibrated conservatively from the 25k/
///   med-variants run (60.2 GB ÷ 10_000 sites ÷ 25_000 samples ≈ 240 B; rounded up
///   so the budget is a true ceiling). See the design spec for the density caveat.
///   +4 bytes/cell for the genotype-phase ref-coverage grid (RefCov = u32, sample-major,
///   num_sites * num_samples, transient per bucket).
const BYTES_PER_SITE_SAMPLE: u64 = 260;
/// Extra per-(site,sample) residency each liftover PL/AD/SB slot costs, sized so the
/// per-site weight below — once multiplied by `resident` — bounds the wide-allele sidecar at
/// peak (the Arrow output resident in the writer pipeline + the chunked intermediate).
/// Calibrated against the measured per-cell cost (genotyper `repro_liftover_bucket_memory_blowup`):
/// at K=30, `6 * (num_genotypes(K) + K + 4)` ≈ 2994 B/cell, and ×resident(2) ≈ the 5991 B/cell
/// both-resident peak. This is the term uniform sizing was blind to — it made dense
/// multiallelic tail buckets (PL width ~K²/cell) exceed budget by ~10× and OOM/reclaim-stall
/// at 80k. Only added when liftover (`--liftover-fields`) is on.
const LIFTOVER_BYTES_PER_SLOT: u64 = 6;
/// Always-resident per-site metadata (`UnifiedSite` range/alleles/freqs/unification).
const SITE_METADATA_BYTES: u64 = 512;
/// Fixed process + I/O headroom reserved out of the budget.
const BASE_RESERVE_BYTES: u64 = 2 * 1024 * 1024 * 1024;
/// Floor so output parquet row-groups stay efficient (one bucket = one row group).
const MIN_BUCKET: usize = 1_000;

/// Streaming bucket size (sites per bucket) that keeps peak memory ≈ `budget_bytes`,
/// scaling inversely with `num_samples`. Result is in `[1, total_sites]` (≥ MIN_BUCKET
/// where the cohort allows). Pure + total: never panics on zero/extreme inputs.
///
/// `resident_buckets`: how many buckets' transient `record_views` are simultaneously
/// resident (1 = serial path, 2 = pipelined prefetch — genotype bucket b while b+1
/// loads). Divides the usable budget so peak memory stays within `budget_bytes`. `0`
/// is treated as `1` (no divide-by-zero, no shrink).
pub fn derive_bucket_size(
    budget_bytes: u64,
    total_sites: usize,
    num_samples: usize,
    resident_buckets: u64,
) -> usize {
    if total_sites == 0 {
        return MIN_BUCKET;
    }
    let samples = (num_samples.max(1)) as u64;
    // How many buckets' transient record_views are live at once: 1 for the serial path,
    // 2 for the pipelined prefetch (genotype bucket b while bucket b+1 loads). Dividing the
    // usable budget keeps peak memory within budget. max(1) guards divide-by-zero.
    let resident = resident_buckets.max(1);
    let reserve = BASE_RESERVE_BYTES + total_sites as u64 * SITE_METADATA_BYTES;
    let usable = budget_bytes.saturating_sub(reserve);
    let raw = (usable / (BYTES_PER_SITE_SAMPLE * samples * resident)) as usize;
    // max(MIN_BUCKET) then min(total_sites): avoids clamp() panic when total_sites < MIN_BUCKET.
    raw.max(MIN_BUCKET).min(total_sites)
}

/// Per-(site, sample) residency weight (bytes) for width-aware bucket sizing. Base is the
/// width-blind `BYTES_PER_SITE_SAMPLE`; with liftover on, each site additionally costs its PL
/// (`num_genotypes(K)`) + AD (`K`) + SB (4) slots — the ~K²/cell term uniform sizing ignored.
/// `K = 1 + n_alts`.
fn site_cell_weight(site: &UnifiedSite, liftover: bool) -> u64 {
    if !liftover {
        return BYTES_PER_SITE_SAMPLE;
    }
    let k = 1 + site.alt_alleles.len();
    let slots = glnexus_core::types::diploid::num_genotypes(k) as u64 + k as u64 + 4;
    BYTES_PER_SITE_SAMPLE + LIFTOVER_BYTES_PER_SLOT * slots
}

/// Equal-stride bucket boundaries: `bucket_size` sites per bucket over `total_sites`, so
/// `out[b] = min(b*bucket_size, total_sites)` — identical to the old
/// `BucketSet::site_range`'s `[b*size, (b+1)*size)`. `out.len() == num_buckets + 1`.
fn equal_stride_boundaries(total_sites: usize, bucket_size: usize) -> Vec<usize> {
    let bs = bucket_size.max(1);
    let num_buckets = total_sites.div_ceil(bs).max(1);
    (0..=num_buckets).map(|b| (b * bs).min(total_sites)).collect()
}

/// Width-aware bucket boundaries: bucket `b` owns global sites `[out[b], out[b+1])`, with
/// `out[0] == 0` and `*out.last() == sites.len()` (so `out.len() == num_buckets + 1`). Sites
/// are packed greedily until the running per-bucket residency (`num_samples` × Σ weight ×
/// `resident_buckets`) would exceed `budget_bytes`; every bucket holds ≥ 1 site (a lone site
/// wider than the budget is its own bucket). This replaces the uniform `derive_bucket_size`
/// stride so a dense multiallelic bucket — whose liftover PL width is ~K²/cell — holds
/// proportionally fewer sites and stays within budget, while the common biallelic case is
/// unchanged.
///
/// With `liftover == false` every weight is `BYTES_PER_SITE_SAMPLE`, so the result is exactly
/// the old equal-stride `derive_bucket_size` bucketing: the non-liftover streaming and
/// region-shard paths (and their byte-identity gates) are byte-for-byte unaffected.
///
/// That uniformity is a real property of the non-liftover path, not an omission — worth stating
/// with evidence, because "the main output must have a K² term too, so this should be
/// width-aware as well" is the obvious objection and it is wrong on both halves:
///
/// - **The output carries no width-dependent field.** `columnar_genotypes_schema` is
///   `start`/`end` plus fixed-size `gt`/`dp_gq`/`rnc`(/`prov`) blocks — 2 B per sample each,
///   independent of allele count. PL, AD and SB exist ONLY in the liftover sidecar.
/// - **The input-side term is a rounding error.** `RecordView.pl_full` is loaded unconditionally
///   (`parquet_loader.rs`), so a multiallelic observation does carry `num_genotypes(K)` i32.
///   Measured over real observation stores it is present on 11% (5k chr19) to 15% (25k chr19) of
///   observations, averages 5.2–7.2 B each, and is capped at 36 slots = 144 B — against a
///   `BYTES_PER_SITE_SAMPLE` of 260 per (site, sample), and only for the minority of cells that
///   have an observation at all. ~2–3% on average.
///
/// So modelling it would move bucket boundaries — forfeiting byte-identity and forcing a full
/// concordance re-gate — to capture a couple of percent. Deliberately not done.
pub fn derive_bucket_boundaries(
    budget_bytes: u64,
    sites: &[UnifiedSite],
    num_samples: usize,
    resident_buckets: u64,
    liftover: bool,
) -> Vec<usize> {
    let total_sites = sites.len();
    if total_sites == 0 {
        return vec![0];
    }
    // Non-liftover weights are uniform, so equal stride == the greedy result; take the exact
    // old bucketing to preserve byte-identity for the shard/concordance gates.
    if !liftover {
        let bucket_size =
            derive_bucket_size(budget_bytes, total_sites, num_samples, resident_buckets);
        return equal_stride_boundaries(total_sites, bucket_size);
    }
    let samples = (num_samples.max(1)) as u64;
    let resident = resident_buckets.max(1);
    let reserve = BASE_RESERVE_BYTES + total_sites as u64 * SITE_METADATA_BYTES;
    let usable = budget_bytes.saturating_sub(reserve).max(1);
    // Max Σ(per-site weight) a single bucket may hold to stay within budget.
    let per_bucket_weight_budget = (usable / (samples * resident)).max(1);
    // Hard floor on bucket size to keep num_buckets within the open-fd cap. For realistic
    // budgets this is ~1 site and never binds (the byte budget dominates); it only rescues an
    // impossibly-small budget — whose `per_bucket_weight_budget` would otherwise fragment into
    // one bucket per site — or a region so wide the byte budget alone would exceed the cap. In
    // those cases it gracefully caps the bucket count instead of `partition_observations`
    // bailing (the budget is unhonorable regardless, so the slight overshoot is moot).
    let min_bucket_sites = total_sites.div_ceil(MAX_OPEN_BUCKETS).max(1);

    let mut out = vec![0usize];
    let mut acc: u64 = 0;
    let mut count: usize = 0;
    for (i, site) in sites.iter().enumerate() {
        let w = site_cell_weight(site, liftover);
        // Close the current bucket before a site that would push it over budget, but only once
        // it holds at least `min_bucket_sites` (so num_buckets stays within the fd cap). The
        // last bucket is exempt (a lone trailing/over-budget site still forms one bucket).
        if count >= min_bucket_sites && acc.saturating_add(w) > per_bucket_weight_budget {
            out.push(i);
            acc = 0;
            count = 0;
        }
        acc = acc.saturating_add(w);
        count += 1;
    }
    out.push(total_sites);
    out
}

/// Fallback budget when `/proc/meminfo` is unreadable.
const MEMINFO_FALLBACK_BYTES: u64 = 8 * 1024 * 1024 * 1024;

/// Parse a `/proc/meminfo` field (e.g. "MemAvailable") into bytes. meminfo reports
/// kB; this returns bytes. `None` if the field is absent or unparseable. Requires the
/// field to be followed by ':' so "MemTotal" does not match "MemTotalFoo".
fn parse_meminfo_field(contents: &str, field: &str) -> Option<u64> {
    for line in contents.lines() {
        if let Some(rest) = line.strip_prefix(field) {
            if !rest.starts_with(':') {
                continue;
            }
            let kb: u64 = rest[1..].split_whitespace().next()?.parse().ok()?;
            return Some(kb * 1024);
        }
    }
    None
}

fn read_meminfo_field(field: &str) -> Option<u64> {
    let contents = std::fs::read_to_string("/proc/meminfo").ok()?;
    parse_meminfo_field(&contents, field)
}

/// The cgroup memory ceiling for this process, if one is set.
///
/// `/proc/meminfo` reports the HOST, not the container: inside a 2 GiB container on a 256 GiB
/// instance it still says 256 GiB. A budget derived from that is silently ~100x too large and the
/// container is OOM-killed seconds in — the exact failure that cost a full afternoon of AWS Batch
/// jobs, and one already recorded at 62k where "default mem-budget = avail RAM" would OOM.
///
/// Reads cgroup v2 (`memory.max`) then v1 (`memory.limit_in_bytes`). Both express "no limit"
/// differently — v2 as the literal `max`, v1 as a near-`u64::MAX` sentinel — so anything at or
/// above the host's own MemTotal is treated as unlimited and returns `None`.
fn cgroup_memory_limit_bytes() -> Option<u64> {
    const V2: &str = "/sys/fs/cgroup/memory.max";
    const V1: &str = "/sys/fs/cgroup/memory/memory.limit_in_bytes";
    let raw = std::fs::read_to_string(V2)
        .or_else(|_| std::fs::read_to_string(V1))
        .ok()?;
    parse_cgroup_limit(&raw, read_meminfo_field("MemTotal").unwrap_or(0))
}

/// The value decision for [`cgroup_memory_limit_bytes`], split out so it can be tested against
/// the shapes both cgroup versions actually emit rather than only whatever this host reports.
fn parse_cgroup_limit(raw: &str, host_total: u64) -> Option<u64> {
    let trimmed = raw.trim();
    if trimmed == "max" {
        return None;
    }
    let limit: u64 = trimmed.parse().ok()?;
    // v1's unlimited sentinel is astronomically large; so is a limit above physical RAM. Either
    // way there is no real ceiling to honour.
    if limit == 0 || (host_total > 0 && limit >= host_total) {
        return None;
    }
    Some(limit)
}

/// Available memory (bytes) for the memory budget: `/proc/meminfo` `MemAvailable` (free +
/// reclaimable), CLAMPED to the cgroup ceiling when running under one. Falls back to 8 GiB with a
/// warning if `/proc/meminfo` is unreadable.
pub fn available_system_memory_bytes() -> u64 {
    let host_available = read_meminfo_field("MemAvailable").unwrap_or_else(|| {
        tracing::warn!("could not read MemAvailable from /proc/meminfo; defaulting to 8 GiB budget");
        MEMINFO_FALLBACK_BYTES
    });
    match cgroup_memory_limit_bytes() {
        Some(limit) if limit < host_available => {
            tracing::info!(
                "cgroup memory limit {:.1} GiB is below host MemAvailable {:.1} GiB; \
                 budgeting against the container, not the host",
                limit as f64 / 1_073_741_824.0,
                host_available as f64 / 1_073_741_824.0,
            );
            limit
        }
        _ => host_available,
    }
}

/// Total memory (bytes) for the over-budget warning: `/proc/meminfo` `MemTotal`, CLAMPED to the
/// cgroup ceiling. Returns 0 if unreadable (callers treat 0 as "unknown" and skip the warning).
pub fn total_system_memory_bytes() -> u64 {
    let host_total = read_meminfo_field("MemTotal").unwrap_or(0);
    match (cgroup_memory_limit_bytes(), host_total) {
        (Some(limit), 0) => limit,
        (Some(limit), total) => limit.min(total),
        (None, total) => total,
    }
}

/// Peak RSS as a multiple of the bucket budget that a container must allow for. Measured peaks
/// run 1.06-1.72x at 80k chr21 and past 1.9x on dense chrY satellite regions; varoco-nf sizes
/// RUN_REGION at 1.5x + 8 GB, so this matches the pipeline's own rule.
const PEAK_OVER_BUDGET: f64 = 1.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BudgetFit {
    Fits,
    Tight,
    Exceeds,
}

fn classify_budget(budget_bytes: u64, memory_limit_bytes: u64) -> BudgetFit {
    if memory_limit_bytes == 0 {
        BudgetFit::Fits
    } else if budget_bytes > memory_limit_bytes {
        BudgetFit::Exceeds
    } else if budget_bytes as f64 * PEAK_OVER_BUDGET > memory_limit_bytes as f64 {
        BudgetFit::Tight
    } else {
        BudgetFit::Fits
    }
}

/// Refuse a memory budget larger than the memory this process may use (the cgroup limit inside a
/// container), and warn when its typical peak would overrun it. Call before ingest: an explicit
/// `--mem-gbytes` is NOT clamped to the container, so without this an impossible budget is only
/// discovered when Phase G is OOM-killed, after the whole ingest.
pub fn check_memory_budget(budget_bytes: u64) -> Result<()> {
    check_memory_budget_against(budget_bytes, total_system_memory_bytes())
}

fn check_memory_budget_against(budget_bytes: u64, memory_limit_bytes: u64) -> Result<()> {
    let gib = |bytes: u64| bytes as f64 / 1_073_741_824.0;
    let suggested = gib((memory_limit_bytes as f64 / PEAK_OVER_BUDGET) as u64).floor();
    match classify_budget(budget_bytes, memory_limit_bytes) {
        BudgetFit::Exceeds => bail!(
            "memory budget {:.1} GiB exceeds this process's memory limit {:.1} GiB (the container \
             limit when running in one). --mem-gbytes is the genotyper's bucket budget, not a \
             container size, and peak RSS runs above it, so this run would be OOM-killed during \
             genotyping. Use --mem-gbytes {} or less.",
            gib(budget_bytes),
            gib(memory_limit_bytes),
            suggested,
        ),
        BudgetFit::Tight => tracing::warn!(
            "memory budget {:.1} GiB leaves no headroom in a {:.1} GiB memory limit: peak RSS \
             typically runs {PEAK_OVER_BUDGET}x the budget, so dense regions may be OOM-killed. \
             Consider --mem-gbytes {} or less.",
            gib(budget_bytes),
            gib(memory_limit_bytes),
            suggested,
        ),
        BudgetFit::Fits => {}
    }
    Ok(())
}

/// Distinct buckets an observation must be written to: the bucket of every site it
/// overlaps. `find_overlapping_sites_into(pos, obs_end)` is a superset of the monolithic
/// loader's `site_indices` (it already includes exact-start sites), so this is the
/// complete, correct routing target. Returned sorted + deduped (once per bucket).
/// The bucket owning global site index `site_idx`: the last boundary `<= site_idx`. Assumes
/// `bucket_starts` is ascending with `bucket_starts[0] == 0`, so the result is always a valid
/// bucket in `0..num_buckets`. Replaces the old uniform `site_idx / bucket_size`.
fn bucket_of(bucket_starts: &[usize], site_idx: usize) -> usize {
    bucket_starts
        .partition_point(|&start| start <= site_idx)
        .saturating_sub(1)
        .min(bucket_starts.len().saturating_sub(2))
}

#[cfg(test)]
pub(crate) fn obs_target_buckets(
    index: &SiteIntervalIndex,
    chrom_id: u32,
    obs_start: u64,
    obs_end: u64,
    bucket_starts: &[usize],
) -> Vec<usize> {
    let mut out = Vec::new();
    obs_target_buckets_into(index, chrom_id, obs_start, obs_end, bucket_starts, &mut out);
    out
}

/// Like `obs_target_buckets` but writes into a caller-provided scratch `Vec` (cleared
/// first) so the Phase-P partition loop reuses one allocation across all rows instead of
/// allocating a fresh routing `Vec` per observation. Same sorted+deduped result.
///
/// `out` serves both roles in turn — first the overlapping site indices, then those same slots
/// rewritten in place as bucket indices — so the whole call allocates nothing. It previously
/// `extend`ed from a freshly allocated `find_overlapping_sites` result, which handed the
/// caller's saving straight back once per observation row.
pub(crate) fn obs_target_buckets_into(
    index: &SiteIntervalIndex,
    chrom_id: u32,
    obs_start: u64,
    obs_end: u64,
    bucket_starts: &[usize],
    out: &mut Vec<usize>,
) {
    find_overlapping_sites_into(index, chrom_id, obs_start, obs_end, out);
    for slot in out.iter_mut() {
        *slot = bucket_of(bucket_starts, *slot);
    }
    out.sort_unstable();
    out.dedup();
}

/// Handle to the transient bucket files produced by `partition_observations`.
/// Removes its directory on drop (success or error).
pub struct BucketSet {
    dir: PathBuf,
    /// Bucket boundaries: bucket `b` owns global sites `[bucket_starts[b], bucket_starts[b+1])`,
    /// with `bucket_starts[0] == 0`, `*bucket_starts.last() == num_sites`, and
    /// `bucket_starts.len() == num_buckets + 1`. Variable-width (width-aware sizing) replaces
    /// the old uniform scalar `bucket_size`; with uniform weights it is an equal stride.
    bucket_starts: Vec<usize>,
    num_sites: usize,
    num_buckets: usize,
    /// Per-bucket shard files: `shards[b]` lists every `bucket_{b}_{file}.parquet` an
    /// input file wrote rows to (Phase P shards each input file independently). Empty for
    /// a bucket no observation overlapped. Loaded together as one bucket in Phase G.
    shards: Vec<Vec<PathBuf>>,
    /// When true, `Drop` does NOT remove `dir` — the bucket files survive for cross-process
    /// (sharded) reads. Set via `persist()`. Default false (transient single-host behavior).
    persisted: bool,
}

impl BucketSet {
    pub fn num_buckets(&self) -> usize {
        self.num_buckets
    }

    /// The largest bucket's site count — used to size output Parquet row groups (one bucket =
    /// one row group). With variable-width buckets this is the max over all buckets, so the
    /// row-group cap never clips the widest bucket.
    pub fn max_bucket_size(&self) -> usize {
        self.bucket_starts.windows(2).map(|w| w[1] - w[0]).max().unwrap_or(0)
    }

    /// Bucket boundary array (`num_buckets + 1` entries) for callers that persist it (the shard
    /// manifest) so shard processes reconstruct each bucket's site range identically.
    pub fn bucket_starts(&self) -> &[usize] {
        &self.bucket_starts
    }

    pub fn num_sites(&self) -> usize {
        self.num_sites
    }

    /// Keep the bucket files on disk past this handle's lifetime (for sharded reads).
    /// Consumes self so the now-defused `Drop` cannot later remove the dir.
    pub fn persist(mut self) {
        self.persisted = true;
        // dropping `self` here runs Drop, which is now a no-op because `persisted` is set.
    }

    /// `[lo, hi)` site-index range owned by bucket `b`.
    pub fn site_range(&self, b: usize) -> (usize, usize) {
        (self.bucket_starts[b], self.bucket_starts[b + 1])
    }

    /// All shard files holding bucket `b`'s observations — one per input file that routed
    /// ≥1 row here (empty if none did). Pass the whole slice to
    /// `load_observations_into_sites_from_files`, which treats the shards as one bucket.
    pub fn paths(&self, b: usize) -> &[PathBuf] {
        &self.shards[b]
    }
}

impl Drop for BucketSet {
    fn drop(&mut self) {
        if self.persisted {
            return;
        }
        if let Err(e) = std::fs::remove_dir_all(&self.dir) {
            tracing::warn!("failed to remove bucket dir {}: {}", self.dir.display(), e);
        }
    }
}

/// Partition one input `observations_*.parquet` file (identified by `file_idx`) into its
/// own per-bucket shards `bucket_{b}_{file_idx}.parquet`. Each shard writer is owned
/// solely by this call — input files are partitioned independently, so no writer is ever
/// shared across threads (no locking) and a sample (which lives in exactly one input file)
/// is never split across shards. A shard is created lazily, only if ≥1 row routes to that
/// bucket. Returns the `(bucket, path)` pairs actually written. Peak open writers for this
/// call ≤ `num_buckets`.
#[allow(clippy::too_many_arguments)]
fn partition_one_file(
    file: &Path,
    file_idx: usize,
    index: &SiteIntervalIndex,
    bucket_starts: &[usize],
    num_buckets: usize,
    bucket_dir: &Path,
    schema: &Arc<arrow::datatypes::Schema>,
    props: &WriterProperties,
) -> Result<Vec<(usize, PathBuf)>> {
    let f = File::open(file).with_context(|| format!("opening {}", file.display()))?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(f)?.build()?;

    let mut writers: Vec<Option<ArrowWriter<File>>> = (0..num_buckets).map(|_| None).collect();
    let mut shard_paths: Vec<Option<PathBuf>> = vec![None; num_buckets];

    // Reused across batches (rows) and rows (bucket_scratch) so partitioning allocates
    // these once per file rather than once per batch / once per observation row.
    let mut rows: Vec<Vec<u32>> = (0..num_buckets).map(|_| Vec::new()).collect();
    let mut bucket_scratch: Vec<usize> = Vec::new();

    for batch in reader {
        let batch = batch?;
        // Columns 0=chrom_id, 1=pos, 3=ref_len (sparse_observation_schema).
        let chrom = batch.column(0).as_primitive::<UInt32Type>();
        let pos = batch.column(1).as_primitive::<UInt64Type>();
        let ref_len = batch.column(3).as_primitive::<UInt32Type>();

        for v in rows.iter_mut() {
            v.clear();
        }
        for i in 0..batch.num_rows() {
            let p = pos.value(i);
            let obs_end = p + ref_len.value(i) as u64;
            obs_target_buckets_into(
                index,
                chrom.value(i),
                p,
                obs_end,
                bucket_starts,
                &mut bucket_scratch,
            );
            for &b in &bucket_scratch {
                rows[b].push(i as u32);
            }
        }

        for (b, idx) in rows.iter().enumerate() {
            if idx.is_empty() {
                continue;
            }
            let take_idx = UInt32Array::from_iter_values(idx.iter().copied());
            let cols: Vec<ArrayRef> = batch
                .columns()
                .iter()
                .map(|c| arrow::compute::take(c, &take_idx, None))
                .collect::<arrow::error::Result<Vec<_>>>()?;
            let sub = RecordBatch::try_new(batch.schema(), cols)?;
            // Get this bucket's writer, creating its shard file lazily on first use
            // (`Option::insert` returns the &mut without a panicking unwrap).
            let writer = match writers[b].as_mut() {
                Some(w) => w,
                None => {
                    let path = bucket_dir.join(format!("bucket_{:05}_{:04}.parquet", b, file_idx));
                    let out = File::create(&path)
                        .with_context(|| format!("creating bucket shard {}", path.display()))?;
                    let w = ArrowWriter::try_new(out, schema.clone(), Some(props.clone()))
                        .with_context(|| format!("creating writer for bucket {b} shard {file_idx}"))?;
                    shard_paths[b] = Some(path);
                    writers[b].insert(w)
                }
            };
            writer
                .write(&sub)
                .with_context(|| format!("writing bucket {b} shard {file_idx}"))?;
        }
    }

    let mut created = Vec::new();
    for (b, w) in writers.into_iter().enumerate() {
        if let Some(w) = w {
            w.close()
                .with_context(|| format!("closing bucket {b} shard {file_idx}"))?;
            // shard_paths[b] is Some whenever writers[b] was Some (both set together).
            if let Some(path) = shard_paths[b].take() {
                created.push((b, path));
            }
        }
    }
    Ok(created)
}

/// Largest worker count for Phase P that keeps the aggregate open-writer count
/// (`num_buckets` per worker) within the `MAX_OPEN_BUCKETS` fd budget, also bounded by
/// the number of input files and available cores. Always ≥ 1.
fn partition_thread_count(num_files: usize, num_buckets: usize) -> usize {
    let fd_bound = (MAX_OPEN_BUCKETS / num_buckets.max(1)).max(1);
    let cores = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    num_files.max(1).min(fd_bound).min(cores).max(1)
}

/// Stream every `observations_*.parquet` in `obs_dir`, routing each observation row into
/// the coordinate bucket(s) of the site(s) it overlaps. Input files are partitioned in
/// parallel (one worker per file, capped to keep the aggregate open-writer count within
/// the fd budget); each writes per-bucket shards `bucket_{b}_{file}.parquet` under
/// `bucket_dir`. Phase G loads all shards for a bucket together (`BucketSet::paths`).
pub fn partition_observations(
    obs_dir: &Path,
    sites: &[UnifiedSite],
    bucket_starts: &[usize],
    bucket_dir: &Path,
) -> Result<BucketSet> {
    let num_sites = sites.len();
    // bucket_starts holds num_buckets+1 boundaries (see derive_bucket_boundaries).
    let num_buckets = bucket_starts.len().saturating_sub(1);
    if num_buckets > MAX_OPEN_BUCKETS {
        bail!(
            "partition_observations: {} buckets exceeds open-fd cap {} — raise --mem-gbytes so \
             width-aware sizing packs more sites per bucket",
            num_buckets, MAX_OPEN_BUCKETS
        );
    }

    std::fs::create_dir_all(bucket_dir)
        .with_context(|| format!("creating bucket dir {}", bucket_dir.display()))?;

    // Construct the RAII cleanup guard BEFORE writing anything, so an error mid-partition
    // drops it and removes the transient bucket dir (cleanup on success AND on error). The
    // shard lists are filled in after the parallel pass; on success it is moved out.
    let mut bucket_set = BucketSet {
        dir: bucket_dir.to_path_buf(),
        bucket_starts: bucket_starts.to_vec(),
        num_sites,
        num_buckets,
        shards: vec![Vec::new(); num_buckets],
        persisted: false,
    };

    let index = build_site_interval_index(sites);
    let schema = Arc::new(crate::streaming::sparse_observation_schema());
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(1)?))
        .set_max_row_group_row_count(Some(8192))
        .build();

    let pattern = obs_dir.join("observations_*.parquet");
    let files: Vec<PathBuf> = glob::glob(&pattern.to_string_lossy())
        .context("invalid observations glob")?
        .filter_map(|r| r.ok())
        .collect();

    // Partition each input file independently. Bounded-pool parallelism keeps the
    // aggregate open-writer count (num_buckets × workers) within MAX_OPEN_BUCKETS.
    let partition_file = |(file_idx, file): (usize, &PathBuf)| {
        partition_one_file(
            file, file_idx, &index, bucket_starts, num_buckets, bucket_dir, &schema, &props,
        )
    };
    let threads = partition_thread_count(files.len(), num_buckets);
    let shard_lists: Vec<Vec<(usize, PathBuf)>> = if threads <= 1 {
        files.iter().enumerate().map(partition_file).collect::<Result<Vec<_>>>()?
    } else {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .context("building Phase P partition thread pool")?;
        pool.install(|| {
            files
                .par_iter()
                .enumerate()
                .map(partition_file)
                .collect::<Result<Vec<_>>>()
        })?
    };

    for created in shard_lists {
        for (b, path) in created {
            bucket_set.shards[b].push(path);
        }
    }
    // Deterministic shard order per bucket (load is sample-order-independent regardless).
    for shard in &mut bucket_set.shards {
        shard.sort();
    }

    Ok(bucket_set)
}

#[cfg(test)]
mod tests {
    #[test]
    fn parse_cgroup_limit_reads_a_real_container_ceiling() {
        // The case that mattered: a 2 GiB Batch container on a 256 GiB instance. Before this,
        // /proc/meminfo reported the host and the budget was ~100x the container.
        const HOST: u64 = 256 * 1024 * 1024 * 1024;
        const CONTAINER: u64 = 2 * 1024 * 1024 * 1024;
        assert_eq!(parse_cgroup_limit("2147483648\n", HOST), Some(CONTAINER));
    }

    #[test]
    fn parse_cgroup_limit_treats_both_unlimited_forms_as_none() {
        const HOST: u64 = 256 * 1024 * 1024 * 1024;
        // cgroup v2 spells unlimited literally...
        assert_eq!(parse_cgroup_limit("max\n", HOST), None);
        // ...v1 uses a near-u64::MAX sentinel, which must not become a "limit" of 8 EiB.
        assert_eq!(parse_cgroup_limit("9223372036854771712\n", HOST), None);
        // A ceiling at or above physical RAM is no ceiling either.
        assert_eq!(parse_cgroup_limit(&HOST.to_string(), HOST), None);
    }

    #[test]
    fn parse_cgroup_limit_rejects_junk_and_zero() {
        const HOST: u64 = 256 * 1024 * 1024 * 1024;
        // A zero limit would derive a zero-size bucket; unparseable content must not panic.
        assert_eq!(parse_cgroup_limit("0\n", HOST), None);
        assert_eq!(parse_cgroup_limit("not-a-number", HOST), None);
        assert_eq!(parse_cgroup_limit("", HOST), None);
    }

    #[test]
    fn parse_cgroup_limit_honours_a_ceiling_when_host_total_is_unknown() {
        // MemTotal unreadable (host_total == 0): a real limit must still be honoured rather than
        // discarded, since that is the only ceiling information available.
        assert_eq!(parse_cgroup_limit("2147483648", 0), Some(2 * 1024 * 1024 * 1024));
    }

    #[test]
    fn cgroup_limit_is_none_without_a_cgroup_file() {
        // On a host with no cgroup memory file (or an unlimited one) the budget must fall back to
        // the host figure rather than to 0, which would derive a zero-size bucket.
        // Exercises the real filesystem: whatever this machine reports, the contract is that a
        // present limit is BELOW MemTotal and an absent one yields the host value unchanged.
        let host = read_meminfo_field("MemTotal").unwrap_or(0);
        if let Some(limit) = cgroup_memory_limit_bytes() {
            assert!(limit > 0, "a reported cgroup limit must be positive");
            assert!(
                host == 0 || limit < host,
                "limit {limit} should have been treated as unlimited against MemTotal {host}"
            );
        }
        assert!(available_system_memory_bytes() > 0);
    }

    #[test]
    fn total_memory_never_exceeds_the_cgroup_limit() {
        // The over-budget warning compares against this; if it reported the host total inside a
        // container it would stay silent while the budget already exceeded the container.
        if let Some(limit) = cgroup_memory_limit_bytes() {
            assert!(total_system_memory_bytes() <= limit);
            assert!(available_system_memory_bytes() <= limit);
        }
    }

    use super::*;
    use crate::streaming::{SparseObservation, ThreadLocalWriter};
    use glnexus_core::types::{GenomicRange, UnifiedSite};

    const GIB: u64 = 1024 * 1024 * 1024;

    #[test]
    fn budget_above_the_memory_limit_is_rejected() {
        // The 2026-09-28 chrY run: `--mem_gbytes 256` inside a 230 GB container OOM-killed every
        // retry after ~15 min of ingest. It must fail at startup, naming both numbers.
        assert_eq!(classify_budget(256 * GIB, 230 * GIB), BudgetFit::Exceeds);
        let message = format!("{:#}", check_memory_budget_against(256 * GIB, 230 * GIB).unwrap_err());
        assert!(message.contains("256.0 GiB"), "{message}");
        assert!(message.contains("230.0 GiB"), "{message}");
    }

    #[test]
    fn budget_whose_typical_peak_overruns_the_limit_is_tight_not_fatal() {
        // 180 and 160 in a 230 GB container: peak runs ~1.3-1.9x the budget, so these OOM on
        // dense regions but can finish sparse ones — warn, do not refuse.
        assert_eq!(classify_budget(180 * GIB, 230 * GIB), BudgetFit::Tight);
        assert_eq!(classify_budget(160 * GIB, 230 * GIB), BudgetFit::Tight);
        assert!(check_memory_budget_against(180 * GIB, 230 * GIB).is_ok());
    }

    #[test]
    fn budget_in_a_nextflow_sized_container_fits() {
        // varoco-nf sizes RUN_REGION at 1.5 * mem_gbytes + 8 GB; those pairs must stay silent,
        // or the warning fires on every run and nobody reads it (the old 50%-of-RAM rule did).
        assert_eq!(classify_budget(64 * GIB, 104 * GIB), BudgetFit::Fits);
        assert_eq!(classify_budget(120 * GIB, 188 * GIB), BudgetFit::Fits);
    }

    #[test]
    fn budget_with_unknown_memory_limit_fits() {
        // total_system_memory_bytes() returns 0 when /proc/meminfo is unreadable.
        assert_eq!(classify_budget(256 * GIB, 0), BudgetFit::Fits);
    }

    #[test]
    fn budget_scales_bucket_inversely_with_samples() {
        let b60_25k = derive_bucket_size(60 * GIB, 141_876, 25_000, 1);
        let b60_100k = derive_bucket_size(60 * GIB, 141_876, 100_000, 1);
        // ~9.7k sites at 25k samples ⇒ ~60 GB peak (matches the measured 10k-site/60 GB run)
        assert!((8_000..=11_000).contains(&b60_25k), "60GiB/25k -> {b60_25k}");
        // 4× the samples ⇒ roughly ¼ the bucket (auto-shrinks to hold the budget)
        assert!((1_800..=2_800).contains(&b60_100k), "60GiB/100k -> {b60_100k}");
        assert!(b60_100k < b60_25k, "bucket must shrink as samples grow");
    }

    #[test]
    fn huge_budget_clamps_to_total_sites() {
        assert_eq!(derive_bucket_size(10_000 * GIB, 5_000, 100, 1), 5_000);
    }

    fn sites_with_k(n: usize, k: usize) -> Vec<UnifiedSite> {
        (0..n)
            .map(|i| {
                let start = 10 + i as u64;
                let mut s = UnifiedSite::new(
                    GenomicRange { chrom_id: 0, start, end: start + 1 },
                    b"A".to_vec(),
                );
                s.alt_alleles = vec![b"C".to_vec(); k - 1];
                s
            })
            .collect()
    }

    #[test]
    fn boundaries_liftover_off_match_uniform_stride() {
        // With liftover off, weights are uniform, so the boundaries must reproduce the exact
        // old equal-stride derive_bucket_size bucketing (byte-identity for the shard gate).
        let sites = sites_with_k(4_000, 30); // wide sites, but liftover OFF -> width ignored
        let bs = derive_bucket_size(60 * GIB, sites.len(), 25_000, 2);
        let want = equal_stride_boundaries(sites.len(), bs);
        let got = derive_bucket_boundaries(60 * GIB, &sites, 25_000, 2, false);
        assert_eq!(got, want, "liftover-off boundaries must equal the uniform stride");
        // And the ranges match the old BucketSet::site_range formula.
        for b in 0..got.len() - 1 {
            assert_eq!((got[b], got[b + 1]), ((b * bs).min(sites.len()), ((b + 1) * bs).min(sites.len())));
        }
    }

    #[test]
    fn boundaries_shrink_for_wide_liftover_sites() {
        // Same count/budget/samples; wide (K=30) liftover buckets must hold FEWER sites than
        // narrow (K=2) ones -> strictly more buckets. This is the fix: uniform sizing gave both
        // the same (over-budget) bucket size.
        let narrow = sites_with_k(20_000, 2);
        let wide = sites_with_k(20_000, 30);
        let bn = derive_bucket_boundaries(48 * GIB, &narrow, 80_000, 2, true);
        let bw = derive_bucket_boundaries(48 * GIB, &wide, 80_000, 2, true);
        assert!(
            bw.len() > bn.len(),
            "wide liftover sites must split into more buckets: wide={} narrow={}",
            bw.len() - 1,
            bn.len() - 1,
        );
    }

    #[test]
    fn boundaries_cover_all_sites_contiguously() {
        for (k, liftover) in [(2, false), (30, true), (50, true)] {
            let sites = sites_with_k(3_000, k);
            let b = derive_bucket_boundaries(48 * GIB, &sites, 80_000, 2, liftover);
            assert_eq!(b[0], 0, "starts at 0");
            assert_eq!(*b.last().unwrap(), sites.len(), "ends at total_sites");
            for w in b.windows(2) {
                assert!(w[1] > w[0], "strictly increasing (no empty bucket): {b:?}");
            }
        }
        // empty + zero-site edge cases never panic.
        assert_eq!(derive_bucket_boundaries(48 * GIB, &[], 80_000, 2, true), vec![0]);
    }

    #[test]
    fn boundaries_lone_over_budget_site_gets_own_bucket() {
        // A tiny budget can't fit even one wide site, but each site must still land in its own
        // (single-site) bucket rather than being dropped or panicking.
        let sites = sites_with_k(5, 50);
        let b = derive_bucket_boundaries(GIB, &sites, 80_000, 2, true);
        assert_eq!(b, vec![0, 1, 2, 3, 4, 5], "each over-budget wide site is its own bucket");
    }

    #[test]
    fn boundaries_stay_within_open_fd_cap() {
        // An underwater budget (below the reserve) must NOT fragment into one bucket per site and
        // blow the open-fd cap — partition_observations would bail (the --mem-gbytes 1 sharding
        // gate regression). The fd floor keeps num_buckets <= MAX_OPEN_BUCKETS while still
        // covering every site contiguously.
        let sites = sites_with_k(20_000, 30);
        let b = derive_bucket_boundaries(1, &sites, 5_000, 2, true); // 1-byte budget: underwater
        assert!(b.len() - 1 <= MAX_OPEN_BUCKETS, "num_buckets {} exceeds fd cap", b.len() - 1);
        assert_eq!(b[0], 0);
        assert_eq!(*b.last().unwrap(), sites.len());
        for w in b.windows(2) {
            assert!(w[1] > w[0], "contiguous, no empty bucket");
        }
    }

    #[test]
    fn bucket_of_matches_old_uniform_stride() {
        // For equal-stride boundaries, bucket_of must equal the old `site_idx / bucket_size`
        // (clamped) mapping — the invariant that keeps Phase-P observation routing
        // byte-identical when liftover is off (the shard byte-identity gate).
        for &(total, bs) in &[(10usize, 3usize), (1000, 100), (7, 2), (5, 5), (5, 10)] {
            let starts = equal_stride_boundaries(total, bs);
            let num_buckets = starts.len() - 1;
            for site_idx in 0..total {
                let old = (site_idx / bs).min(num_buckets - 1);
                assert_eq!(bucket_of(&starts, site_idx), old, "site {site_idx} total {total} bs {bs}");
            }
        }
    }

    #[test]
    fn tiny_budget_clamps_to_min_bucket() {
        // budget below the reserve ⇒ usable 0 ⇒ MIN_BUCKET (here total_sites > MIN)
        assert_eq!(derive_bucket_size(GIB, 141_876, 25_000, 1), 1_000);
        // total_sites below MIN_BUCKET ⇒ capped at total_sites (no clamp panic)
        assert_eq!(derive_bucket_size(GIB, 500, 25_000, 1), 500);
    }

    #[test]
    fn zero_inputs_do_not_panic() {
        let _ = derive_bucket_size(0, 0, 0, 1);
        let _ = derive_bucket_size(0, 100, 0, 1);
        assert!(derive_bucket_size(60 * GIB, 100, 0, 1) >= 1);
    }

    #[test]
    fn resident_buckets_divides_capacity() {
        // resident=2 (pipelined prefetch: two buckets' record_views live at once) halves the
        // per-bucket capacity vs resident=1 (serial). Inputs chosen so both results sit in the
        // unclamped region (> MIN_BUCKET, < total_sites), where the divisor is exact.
        let d1 = derive_bucket_size(60 * GIB, 141_876, 25_000, 1);
        let d2 = derive_bucket_size(60 * GIB, 141_876, 25_000, 2);
        assert_eq!(d2, d1 / 2, "resident=2 must halve the per-bucket capacity (got {d2} from {d1})");
        // resident_buckets=0 is treated as 1 (no divide-by-zero, no shrink).
        assert_eq!(
            derive_bucket_size(60 * GIB, 141_876, 25_000, 0),
            derive_bucket_size(60 * GIB, 141_876, 25_000, 1),
        );
    }

    // Four sites at [10,11),[12,13),[20,21),[22,23); bucket_size=2 → 2 buckets:
    // sites 0,1 → bucket 0 ; sites 2,3 → bucket 1.
    fn fixture_sites() -> Vec<UnifiedSite> {
        [(10u64, 11u64), (12, 13), (20, 21), (22, 23)]
            .iter()
            .map(|&(start, end)| {
                UnifiedSite::new(GenomicRange { chrom_id: 0, start, end }, b"A".to_vec())
            })
            .collect()
    }

    #[test]
    fn non_spanning_obs_routes_to_one_bucket() {
        let sites = fixture_sites();
        let index = crate::parquet_loader::build_site_interval_index(&sites);
        // obs at [12,13) overlaps only site 1 → bucket 0
        assert_eq!(obs_target_buckets(&index, 0, 12, 13, &[0, 2, 4]), vec![0]);
    }

    #[test]
    fn spanning_obs_routes_once_per_distinct_bucket() {
        let sites = fixture_sites();
        let index = crate::parquet_loader::build_site_interval_index(&sites);
        // deletion [10,21) overlaps sites 0,1 (bucket 0) and site 2 (bucket 1)
        assert_eq!(obs_target_buckets(&index, 0, 10, 21, &[0, 2, 4]), vec![0, 1]);
    }

    #[test]
    fn two_sites_same_bucket_dedups_to_one() {
        let sites = fixture_sites();
        let index = crate::parquet_loader::build_site_interval_index(&sites);
        // [10,13) overlaps sites 0 and 1, both in bucket 0 → single bucket, no dup
        assert_eq!(obs_target_buckets(&index, 0, 10, 13, &[0, 2, 4]), vec![0]);
    }

    #[test]
    fn deletion_over_255bp_routes_to_sites_beyond_pos_plus_255() {
        // A >255bp deletion must route to every coordinate bucket it spans. Before
        // ref_len was widened to u32 it saturated at 255 (`.min(255) as u8`), so
        // obs_end = pos + ref_len truncated to pos+255 and Phase P silently dropped the
        // downstream sites a long deletion covers (→ over-resolution to 0/0 instead of
        // the spanning half-call). `ref_len: 300` does not even compile against the old
        // u8 field, so this test is also a type-level guard against re-narrowing.
        let sites: Vec<UnifiedSite> = [(10u64, 11u64), (280u64, 281u64)]
            .iter()
            .map(|&(s, e)| UnifiedSite::new(GenomicRange { chrom_id: 0, start: s, end: e }, b"A".to_vec()))
            .collect();

        let dir = std::env::temp_dir().join(format!("obsbkt_300del_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        {
            let mut w = ThreadLocalWriter::new(0, &dir, 1, 1024);
            // 300bp deletion at pos 10 → spans [10, 310), covering both sites; the tail
            // site at pos 280 is 270bp downstream (> the old 255 cap).
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 10, alt_allele: b"A".to_vec(), ref_len: 300,
                sample_idx: 0, gt_packed: 1, original_allele_idx: 1, dp: Some(20), gq: Some(40),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(10), alt_ad: Some(10), is_deletion: true,
                pl_biallelic: Some([40, 0, 50]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.finalize().unwrap();
        }

        // bucket_size=1 ⇒ site 0 → bucket 0, site 1 (pos 280) → bucket 1.
        let bucket_dir = dir.join("buckets");
        let buckets =
            partition_observations(&dir, &sites, &equal_stride_boundaries(sites.len(), 1), &bucket_dir)
                .unwrap();
        assert_eq!(buckets.num_buckets(), 2);
        for b in 0..buckets.num_buckets() {
            let rows: usize = buckets
                .paths(b)
                .iter()
                .map(|shard| {
                    let f = std::fs::File::open(shard).unwrap();
                    parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(f)
                        .unwrap()
                        .build()
                        .unwrap()
                        .map(|batch| batch.unwrap().num_rows())
                        .sum::<usize>()
                })
                .sum();
            assert!(rows >= 1, "bucket {b} must contain the >255bp spanning deletion (tail site is 270bp downstream)");
        }
        drop(buckets);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn no_overlap_routes_to_nothing() {
        let sites = fixture_sites();
        let index = crate::parquet_loader::build_site_interval_index(&sites);
        assert_eq!(obs_target_buckets(&index, 0, 30, 31, &[0, 2, 4]), Vec::<usize>::new());
    }

    // Compare record_views per site, order-independent (HashMap/work-stealing make
    // the per-site sample order nondeterministic), by sorting on the sample id.
    fn canonical(
        sites: &[UnifiedSite],
    ) -> Vec<Vec<(u32, Vec<glnexus_core::translate::RecordView>)>> {
        sites
            .iter()
            .map(|s| {
                let mut rv: Vec<(u32, Vec<_>)> = s
                    .record_views
                    .iter()
                    .map(|(id, views)| (*id, views.clone()))
                    .collect();
                rv.sort_by_key(|(id, _)| *id);
                rv
            })
            .collect()
    }

    #[test]
    fn streaming_load_matches_monolithic_load() {
        // 4 sites across 2 buckets (bucket_size=2), incl. a deletion spanning sites.
        let make = || fixture_sites();
        let names: Vec<Arc<str>> = vec![Arc::from("s0"), Arc::from("s1")];

        // Write a small observations parquet into a temp dir, including a spanning
        // deletion (s0 at [10,21)) and a point variant (s1 at [12,13)).
        let dir = std::env::temp_dir().join(format!("obsbkt_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        {
            let mut w = ThreadLocalWriter::new(0, &dir, 1, 1024);
            // s0: deletion REF len 11 at pos 10 (spans sites 0,1,2)
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 10, alt_allele: b"A".to_vec(), ref_len: 11,
                sample_idx: 0, gt_packed: 1, original_allele_idx: 1, dp: Some(20), gq: Some(40),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(10), alt_ad: Some(10), is_deletion: true,
                pl_biallelic: Some([40, 0, 50]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            // s1: point ALT at site 1 (pos 12)
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 12, alt_allele: b"C".to_vec(), ref_len: 1,
                sample_idx: 1, gt_packed: 1, original_allele_idx: 1, dp: Some(30), gq: Some(50),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(15), alt_ad: Some(15), is_deletion: false,
                pl_biallelic: Some([50, 0, 60]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.finalize().unwrap();
        }

        // Monolithic load.
        let mut mono = make();
        crate::load_observations_into_sites(&dir, &mut mono, &names, None, true).unwrap();

        // Streaming: partition then per-bucket load.
        let mut stream = make();
        let bucket_dir = dir.join("buckets");
        let buckets =
            partition_observations(&dir, &stream, &equal_stride_boundaries(stream.len(), 2), &bucket_dir)
                .unwrap();
        for b in 0..buckets.num_buckets() {
            let (lo, hi) = buckets.site_range(b);
            // build_sample_genotypes = false mirrors production streaming; canonical()
            // compares record_views (built unconditionally), so this also guards that the
            // lean path does not perturb record_views.
            let (_, _an, _sc) = crate::load_observations_into_sites_from_files(
                buckets.paths(b), &mut stream[lo..hi], &names, None, false,
            ).unwrap();
        }

        assert_eq!(canonical(&mono), canonical(&stream),
            "streaming per-bucket load must reproduce monolithic record_views");

        // Non-vacuity guard: the keystone test must actually exercise routing —
        // at least one site must have non-empty record_views, else mono==stream
        // would hold trivially (empty == empty) and prove nothing.
        assert!(canonical(&mono).iter().any(|site_views| !site_views.is_empty()),
            "fixture must populate at least one site's record_views, else this test is vacuous");

        drop(buckets);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn partition_shards_each_input_file_and_reassembles_to_monolithic() {
        // Two input observations files (two discovery workers, disjoint samples) exercise
        // Phase P's parallel per-file sharding: each file is partitioned independently into
        // its own per-bucket shards, so a bucket touched by both files carries one shard
        // per file. Phase G loads every shard for a bucket and must reproduce the monolithic
        // record_views (sample order-independent). Because each sample lives in exactly one
        // input file, no sample is split across shards — the equivalence is exact.
        let make = || fixture_sites();
        let names: Vec<Arc<str>> = vec![Arc::from("s0"), Arc::from("s1")];
        let dir = std::env::temp_dir().join(format!("obsbkt_multifile_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        // worker 0 → observations_0000.parquet: s0 spanning deletion [10,21) (buckets 0 and 1).
        {
            let mut w = ThreadLocalWriter::new(0, &dir, 1, 1024);
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 10, alt_allele: b"A".to_vec(), ref_len: 11,
                sample_idx: 0, gt_packed: 1, original_allele_idx: 1, dp: Some(20), gq: Some(40),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(10), alt_ad: Some(10), is_deletion: true,
                pl_biallelic: Some([40, 0, 50]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.finalize().unwrap();
        }
        // worker 1 → observations_0001.parquet: s1 point ALT at site 1 (pos 12, bucket 0).
        {
            let mut w = ThreadLocalWriter::new(1, &dir, 1, 1024);
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 12, alt_allele: b"C".to_vec(), ref_len: 1,
                sample_idx: 1, gt_packed: 1, original_allele_idx: 1, dp: Some(30), gq: Some(50),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(15), alt_ad: Some(15), is_deletion: false,
                pl_biallelic: Some([50, 0, 60]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.finalize().unwrap();
        }

        // Monolithic load of both files.
        let mut mono = make();
        crate::load_observations_into_sites(&dir, &mut mono, &names, None, true).unwrap();

        // Streaming: parallel partition, then per-bucket load over all shards.
        let mut stream = make();
        let bucket_dir = dir.join("buckets");
        let buckets =
            partition_observations(&dir, &stream, &equal_stride_boundaries(stream.len(), 2), &bucket_dir)
                .unwrap();
        // Bucket 0 holds sites 0,1 (pos 10,12): both the s0 deletion and the s1 point land
        // there, contributing one shard from each input file → 2 shards. This is the
        // structural proof that partitioning sharded per input file (it would be 1 under
        // the old single-writer-per-bucket scheme).
        assert_eq!(buckets.paths(0).len(), 2, "bucket 0 must have one shard per input file");
        for b in 0..buckets.num_buckets() {
            let (lo, hi) = buckets.site_range(b);
            let (_, _an, _sc) = crate::load_observations_into_sites_from_files(
                buckets.paths(b), &mut stream[lo..hi], &names, None, false,
            ).unwrap();
        }

        assert_eq!(canonical(&mono), canonical(&stream),
            "parallel per-file sharding must reproduce monolithic record_views");
        assert!(canonical(&mono).iter().any(|v| !v.is_empty()),
            "fixture must populate at least one site, else this test is vacuous");

        drop(buckets);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn lean_load_returns_faithful_stats_and_skips_sample_genotypes() {
        // Same fixture + observations as the keystone test: a spanning deletion (s0)
        // and a point variant (s1) over `fixture_sites()`.
        let names: Vec<Arc<str>> = vec![Arc::from("s0"), Arc::from("s1")];
        let dir = std::env::temp_dir().join(format!("obsbkt_stats_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        {
            let mut w = ThreadLocalWriter::new(0, &dir, 1, 1024);
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 10, alt_allele: b"A".to_vec(), ref_len: 11,
                sample_idx: 0, gt_packed: 1, original_allele_idx: 1, dp: Some(20), gq: Some(40),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(10), alt_ad: Some(10), is_deletion: true,
                pl_biallelic: Some([40, 0, 50]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.add_observation(SparseObservation {
                chrom_id: 0, pos: 12, alt_allele: b"C".to_vec(), ref_len: 1,
                sample_idx: 1, gt_packed: 1, original_allele_idx: 1, dp: Some(30), gq: Some(50),
                qual: None,
                aq: 0, zygosity: 1, ref_ad: Some(15), alt_ad: Some(15), is_deletion: false,
                pl_biallelic: Some([50, 0, 60]),
                calls_star: false, n_alts: 1, pl_full: None, sb: None,
            }).unwrap();
            w.finalize().unwrap();
        }
        let files: Vec<std::path::PathBuf> =
            glob::glob(&dir.join("observations_*.parquet").to_string_lossy())
                .unwrap()
                .filter_map(|r| r.ok())
                .collect();
        assert!(!files.is_empty(), "fixture must write at least one observations file");

        // build=true: the returned per-site stats must equal site.an() / sample_count().
        let mut full = fixture_sites();
        let (_, an_full, sc_full) = crate::load_observations_into_sites_from_files(
            &files, &mut full, &names, None, true,
        ).unwrap();
        for (i, site) in full.iter().enumerate() {
            assert_eq!(an_full[i], site.an(), "an_per_site must equal site.an() at site {i}");
            assert_eq!(
                sc_full[i], site.sample_count() as u32,
                "sample_count_per_site must equal site.sample_count() at site {i}"
            );
        }

        // build=false: identical stats, but sample_genotypes left empty (the residency win),
        // while record_views (the genotyper's input) are still built.
        let mut lean = fixture_sites();
        let (_, an_lean, sc_lean) = crate::load_observations_into_sites_from_files(
            &files, &mut lean, &names, None, false,
        ).unwrap();
        assert_eq!(an_full, an_lean, "lean load must produce identical AN per site");
        assert_eq!(sc_full, sc_lean, "lean load must produce identical sample count per site");
        assert!(
            lean.iter().all(|s| s.sample_genotypes.is_empty()),
            "lean load must not materialize sample_genotypes"
        );
        assert!(
            lean.iter().any(|s| !s.record_views.is_empty()),
            "lean load must still build record_views (the genotyper's input)"
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn persist_disarms_drop_cleanup_and_exposes_geometry() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("buckets_persist");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("bucket_00000_0000.parquet"), b"x").unwrap();
        // Construct a BucketSet directly (same fields partition_observations sets).
        let bs = BucketSet {
            dir: dir.clone(),
            // 3 buckets over 2500 sites at stride 1000: [0,1000), [1000,2000), [2000,2500).
            bucket_starts: vec![0, 1000, 2000, 2500],
            num_sites: 2500,
            num_buckets: 3,
            shards: vec![Vec::new(); 3],
            persisted: false,
        };
        assert_eq!(bs.max_bucket_size(), 1000);
        assert_eq!(bs.site_range(2), (2000, 2500));
        assert_eq!(bs.num_sites(), 2500);
        bs.persist(); // consumes + disarms Drop
        assert!(dir.exists(), "persist() must NOT remove the bucket dir");
        assert!(dir.join("bucket_00000_0000.parquet").exists());
    }

    #[test]
    fn parse_meminfo_picks_field_and_converts_kb_to_bytes() {
        let s = "MemTotal:       131923016 kB\nMemFree:         409600 kB\nMemAvailable:   116000000 kB\n";
        assert_eq!(parse_meminfo_field(s, "MemAvailable"), Some(116_000_000 * 1024));
        assert_eq!(parse_meminfo_field(s, "MemTotal"), Some(131_923_016 * 1024));
        assert_eq!(parse_meminfo_field(s, "Nonexistent"), None);
        // must not match a field that is only a prefix of another
        assert_eq!(parse_meminfo_field("MemTotalFoo: 5 kB\n", "MemTotal"), None);
    }
}
