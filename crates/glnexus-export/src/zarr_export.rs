//! VCF-Zarr 0.5 export from the columnar store.

use anyhow::{Context, Result};
use rayon::prelude::*;

use crate::{Call, CallFields};
use crate::SiteMeta;
use crate::decode::{FlatSidecarField, PairedReader, RegionSlice, SidecarRow, SiteMetaIter, SiteSource};
use crate::qc::{MaskedCell, QcLogWriter, QcThresholds, concat_qc_parts, mask_calls};
use crate::region::RegionFilter;
use crate::samples::SampleSelection;
use crate::store_dir::StoreDir;
use glnexus_zarr::store::{LocalStore, S3Store, Store, parse_s3_url};
use glnexus_zarr::{ArraySpec, DType, ZarrWriter};
use std::path::{Path, PathBuf};

/// Every S3-backed Zarr write (validation and the real export alike) shares this in-flight
/// request concurrency; a literal duplicated at each call site is how one gets bumped and the
/// other silently left behind.
const S3_IO_CONCURRENCY: usize = 16;

/// Open the Zarr store `output` names: `s3://bucket/prefix` reaches the object-storage backend,
/// anything else a local directory. The only place outside this module that needs to know a
/// Zarr store's backend even exists -- `glnexus-export.rs` calls this and never imports
/// `glnexus_zarr` itself.
pub(crate) fn open_store(output: &Path) -> Result<Box<dyn Store>> {
    let output_text = output.to_string_lossy();
    Ok(match parse_s3_url(&output_text) {
        Some((bucket, prefix)) => Box::new(S3Store::new(bucket, prefix, S3_IO_CONCURRENCY)?),
        None => Box::new(LocalStore::new(output.to_path_buf())),
    })
}

/// `--format vcz` flag compatibility. `row_group_range` is `Some` for any `--shard-id`/
/// `--shards` or `--row-group-*` invocation.
pub(crate) fn validate_vcz_flags(
    liftover_fields: bool,
    row_group_range: Option<(usize, usize)>,
    output: &Path,
    zarr_clevel: i32,
    enable_qc: bool,
) -> Result<()> {
    // LAD and LPL derive from the sidecar's AD and PL, so without it the local-allele arrays --
    // the only thing keeping a Number=G field bounded on cohort data -- have nothing to compute.
    anyhow::ensure!(
        liftover_fields,
        "--format vcz requires --liftover-fields: call_LAD and call_LPL are derived from the \
         AD and PL columns of format_fields.parquet (written by `varoco --liftover-fields`)"
    );
    anyhow::ensure!(
        row_group_range.is_none(),
        "--format vcz does not support --shard-id/--shards or --row-group-start/--row-group-count; \
         use --jobs for in-process parallelism, which writes one store with no concatenation step"
    );
    // zstd's own documented range; a value outside it would only surface once Pass 1 finishes
    // and the first chunk is about to be compressed.
    anyhow::ensure!(
        (1..=22).contains(&zarr_clevel),
        "--zarr-clevel {zarr_clevel} is out of zstd's 1-22 range",
    );
    anyhow::ensure!(
        !(enable_qc && parse_s3_url(&output.to_string_lossy()).is_some()),
        "--enable-qc cannot write its companion file beside an s3:// store"
    );
    // Routed through Store::exists rather than a local std::fs::read_dir, so local and s3://
    // outputs share one emptiness check instead of local getting a real one and s3 getting none
    // at all -- this is Store::exists's first production caller.
    let store = open_store(output)?;
    anyhow::ensure!(
        !store.exists(".zgroup")?,
        "--output {} already contains a Zarr store (.zgroup exists); refusing to write over it",
        output.display(),
    );
    Ok(())
}

/// Missing: the value exists in the model but this cell has none.
const MISSING: i32 = -1;
/// Fill: this slot is not part of the cell's local allele list at all.
const FILL: i32 = -2;

/// Ploidy is fixed at 2 because `Call.gt` is a two-tuple, so the local list holds at most
/// three alleles (REF plus two called ALTs) and there are at most six genotypes over it.
const PLOIDY: usize = 2;
const LOCAL_ALLELE_SLOTS: usize = PLOIDY + 1;
const LOCAL_GENOTYPE_SLOTS: usize = 6;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct LocalAlleles {
    pub laa: [i32; PLOIDY],
    pub lad: [i32; LOCAL_ALLELE_SLOTS],
    pub lpl: [i32; LOCAL_GENOTYPE_SLOTS],
}

/// Index of the diploid genotype (`lower`, `upper`) in VCF genotype order.
fn genotype_index(lower: usize, upper: usize) -> usize {
    upper * (upper + 1) / 2 + lower
}

/// Read slot `index` of one sample's per-slot field. A field absent for that sample, an absent
/// slot and a slot past the end of a short vector are all `MISSING` — never a panic, and never
/// silently `FILL`, which would claim the allele is not local.
fn slot(field: &FlatSidecarField, sample: usize, index: usize) -> i32 {
    match field.get(sample) {
        None => MISSING,
        Some(values) => values.get(index).copied().flatten().unwrap_or(MISSING),
    }
}

/// Derive `call_LAA`, `call_LAD` and `call_LPL` for one cell (spec section 5).
///
/// The local list is `[0]` followed by the distinct called ALT indices ascending; REF is always
/// local, which is why a hom-alt call keeps its REF depth and all three likelihoods. That is a
/// deliberate divergence from bio2zarr 0.2.1, whose local alleles keep only the called alleles.
pub(crate) fn derive_local_alleles(
    sidecar: &SidecarRow,
    sample: usize,
    gt: (Option<u8>, Option<u8>),
    allele_count: usize,
) -> Result<LocalAlleles> {
    // A fixed array, not a Vec: this runs once per cell — 3.55 billion times on the 25k store,
    // ~11 billion at 80k — so a per-cell heap allocation is visible against a 20-minute target.
    let mut storage = [0usize; LOCAL_ALLELE_SLOTS];
    let mut length = 1usize;
    for allele in [gt.0, gt.1] {
        let Some(index) = allele else { continue };
        let index = index as usize;
        anyhow::ensure!(
            index < allele_count,
            "GT allele index {index} is beyond the site's {allele_count} alleles",
        );
        if index != 0 && !storage.get(..length).is_some_and(|head| head.contains(&index)) {
            // `Call.gt` yields at most 2 alleles, so at most 2 new (non-REF, non-duplicate)
            // entries are ever added beyond the REF slot already at index 0 — `length` never
            // reaches LOCAL_ALLELE_SLOTS here, so `get_mut` below cannot silently drop an
            // allele. Asserted rather than only commented so a future change to PLOIDY that
            // breaks the arity argument fails loudly in debug/test builds.
            debug_assert!(length < LOCAL_ALLELE_SLOTS);
            if let Some(target) = storage.get_mut(length) {
                *target = index;
                length += 1;
            }
        }
    }
    if let Some(head) = storage.get_mut(..length) {
        head.sort_unstable();
    }
    let local = storage.get(..length).unwrap_or(&[]);

    let mut laa = [FILL; PLOIDY];
    for (slot_index, &allele) in local.iter().skip(1).enumerate() {
        // `local` holds at most PLOIDY ALTs beyond REF, so this cannot overflow `laa`.
        if let Some(target) = laa.get_mut(slot_index) {
            *target = allele as i32;
        }
    }

    let mut lad = [FILL; LOCAL_ALLELE_SLOTS];
    for (slot_index, &allele) in local.iter().enumerate() {
        if let Some(target) = lad.get_mut(slot_index) {
            *target = slot(&sidecar.ad, sample, allele);
        }
    }

    let mut lpl = [FILL; LOCAL_GENOTYPE_SLOTS];
    for upper in 0..local.len() {
        for lower in 0..=upper {
            let local_slot = genotype_index(lower, upper);
            // `local` is ascending, so local[lower] <= local[upper] and the global pair is
            // already in the (lower, upper) order VCF genotype order expects.
            let (Some(&global_lower), Some(&global_upper)) = (local.get(lower), local.get(upper))
            else {
                continue;
            };
            if let Some(target) = lpl.get_mut(local_slot) {
                *target = slot(&sidecar.pl, sample, genotype_index(global_lower, global_upper));
            }
        }
    }

    Ok(LocalAlleles { laa, lad, lpl })
}

/// Sum over the call arrays of bytes per cell: GT 2, mask 2, phased 1, DP 4, GQ 2, RNC 8,
/// LAA 2, LAD 12, LPL 24, SB 16.
const PER_CELL_BYTES: usize = 73;
/// The arrays that sum makes up. `CallSpecs::all` returns exactly this many, so a call array added
/// without updating this stops compiling rather than silently mis-sizing the codec's block.
const CALL_ARRAY_COUNT: usize = 10;
const CHUNK_BUDGET_BYTES: usize = 2 * 1024 * 1024 * 1024;
const CHUNK_LADDER: [usize; 4] = [1000, 500, 250, 100];
/// Pass 2's peak RSS as measured terms -- a fixed cost, a per-worker cost, and a codec cost that
/// follows the pool's width rather than the worker count.
///
/// From a `--jobs` sweep at FIXED worker count over test_25k_liftover (2026-09-11), W pinned with
/// `--mem-gbytes` so `--jobs` moved only the shared pool. Nine points across W=8 and W=16 fit
/// `peak = 2.19 GB + W x 3.26 GB + jobs x 0.129 GB`, worst residual 0.52 GB. Those are BYTES:
/// `/usr/bin/time` reports KiB, and a first pass that divided by 1e6 put every term 2.3% low.
///
/// This replaces a single `3.3x per worker`, which charged the whole FIXED cost once per worker.
/// That ratio was calibrated on a single-worker run, where it was accidentally right; multiplying
/// it by the worker count multiplies a constant.
const PASS2_FIXED_BYTES: usize = 2_190_000_000;
/// alpha: bytes a worker costs per byte of its resident buffer. MEASURED 2026-09-12 by a
/// `--variants-chunk-size` sweep on single-worker `--regions` exports, which moves the buffer while
/// the sample count -- and so the adaptive decode batch -- stays put: 1.107 at 25,000 samples and
/// 1.171 on the real 81,134-sample chr21 store, each a 4-point fit (worst residual 0.109 / 0.041 GB)
/// after removing the codec's share. The larger is used.
///
/// Against `resident_buffer_bytes`, NOT `chunk_buffer_bytes()`: the latter counts `sample_count`
/// where `FieldBuffer` allocates `samples_chunk * sample_chunks`, a padding of 20% at 25,000 samples
/// and 11% at 81,134, so the two denominators do not scale alike.
const PER_WORKER_OVER_RESIDENT_NUMERATOR: usize = 1172;
const PER_WORKER_OVER_RESIDENT_DENOMINATOR: usize = 1000;
/// beta: what a worker holds besides its buffer and footers -- chiefly the decode batch, which
/// `adaptive_batch_rows` keeps near 8M values anywhere between 7,812 and 125,000 samples. The 25k
/// whole-store per-worker slope (3.26 GB), less alpha on its 2.19 GB buffer and its footers, leaves
/// 0.833 GB; the region sweeps put beta 0.181 GB higher at 81k, so this covers both.
///
/// The larger alpha AND the larger beta over-charge a 25k worker: the whole-store 25k peaks land
/// 7-11% under this model rather than on it, which is the price of one model for both widths.
const PER_WORKER_FIXED_BYTES: usize = 1_015_000_000;
/// 129 MB per codec thread over a 73 MB average block: `encode_chunk` holds the block plus the
/// shuffled copy it makes for every array wider than one byte (all but GT, its mask and phased).
const CODEC_BLOCKS_PER_THREAD_NUMERATOR: usize = 1771;
const CODEC_BLOCKS_PER_THREAD_DENOMINATOR: usize = 1000;
/// Applied to both the fixed and the per-worker charge. The per-worker terms are measured at 25,000
/// and 81,134 samples, but at 81k only on a single worker: that footers stack per worker is measured
/// directly, while that the decode batch stacks the same way there is inferred. Under-charging OOMs
/// the host rather than merely wasting it.
const MEMORY_MODEL_MARGIN_NUMERATOR: usize = 5;
const MEMORY_MODEL_MARGIN_DENOMINATOR: usize = 4;
/// Held RSS over parquet's `memory_size()` for the footers one reader parses. MEASURED 2026-09-12 by
/// holding the three footers in 1, 2 and 4 concurrent threads under mimalloc: 1.245-1.302 on t_base
/// (50 MB estimate) and 1.291 on the 81,134-sample chr21 store (827 MB), linear in the thread count.
/// Above the 1.05 the system allocator gives because mimalloc keeps each parse's transient resident.
///
/// Measured per store at run time rather than modelled, because no static predictor held: across
/// those stores the footers cost 658-862 B per column chunk and 5.2-6.6x their on-disk size.
const FOOTER_HELD_OVER_ESTIMATE_NUMERATOR: usize = 13;
const FOOTER_HELD_OVER_ESTIMATE_DENOMINATOR: usize = 10;
/// Float missing, per the VCF-Zarr sentinel table.
const FLOAT_MISSING_BITS: u32 = 0x7F80_0001;
const FLOAT_FILL_BITS: u32 = 0x7F80_0002;

/// Spec section 4.4: the "." vs "PASS" divergence is easy to miss at just `variant_filter`, so
/// the same sentence is also carried on the root `.zattrs` (see `write_vcz`).
const PASS_WARNING: &str = "PASS is false for every site: varoco emits no FILTER on ordinary \
     sites, matching GLnexus. Use ~variant_filter[:, 1] to exclude MONOALLELIC sites.";

#[derive(Debug, Clone)]
pub(crate) struct VczSchema {
    pub variant_count: usize,
    pub sample_count: usize,
    pub max_alleles: usize,
    pub contig_length: u64,
    pub variants_chunk: usize,
    pub samples_chunk: usize,
    pub genotype_dtype: DType,
}

impl VczSchema {
    /// Allele indices are stored as signed integers alongside the -1/-2 sentinels, so 128
    /// alleles is the point at which the widest index stops fitting in an i1.
    pub(crate) fn genotype_dtype_for(max_alleles: usize) -> DType {
        if max_alleles <= 128 { DType::Int8 } else { DType::Int16 }
    }

    pub(crate) fn chunk_buffer_bytes(&self) -> usize {
        self.variants_chunk
            .saturating_mul(self.sample_count)
            .saturating_mul(PER_CELL_BYTES)
    }

    pub(crate) fn sample_chunks(&self) -> usize {
        self.sample_count.div_ceil(self.samples_chunk.max(1))
    }

    /// What one Pass 2 worker's `FieldBuffer`s allocate. `FieldBuffer::new` sizes a block
    /// `variants_chunk * samples_chunk * width * element_size` and keeps one per sample chunk, so a
    /// sample count that does not divide `samples_chunk` pays for the padding -- which is why this
    /// and `chunk_buffer_bytes` differ by 20% at 25,000 samples and not at all at 80,000.
    pub(crate) fn resident_buffer_bytes(&self) -> usize {
        self.variants_chunk
            .saturating_mul(self.samples_chunk)
            .saturating_mul(self.sample_chunks())
            .saturating_mul(PER_CELL_BYTES)
    }

    /// One `write_blocks` job's average size. A flush submits one job per (array, sample chunk),
    /// and the pool runs at most `--jobs` of them at once, so the codec charge is a multiple of
    /// THIS rather than of the whole buffer.
    pub(crate) fn codec_block_bytes(&self) -> usize {
        self.resident_buffer_bytes()
            / (CALL_ARRAY_COUNT.saturating_mul(self.sample_chunks())).max(1)
    }
}

/// Largest ladder rung whose in-flight chunk buffer fits the 2 GiB budget, or the floor.
///
/// A constant chunk size is the defect `adaptive-arrow-batch-size` fixed elsewhere in this
/// pipeline: resident memory scales with `variants x samples`, so 1000 is right at 5k and 5.8 GB
/// at 80k. The caller compares `chunk_buffer_bytes()` against the budget and warns when even the
/// floor overshoots; `--variants-chunk-size` overrides either way.
///
/// This is a per-worker figure and not the whole run's: size hosts with `pass2_memory_model`, which
/// adds the fixed and codec-pool terms this one does not carry.
pub(crate) fn variants_chunk_default(sample_count: usize) -> usize {
    CHUNK_LADDER
        .iter()
        .copied()
        .find(|&variants| {
            variants
                .saturating_mul(sample_count)
                .saturating_mul(PER_CELL_BYTES)
                <= CHUNK_BUDGET_BYTES
        })
        .unwrap_or(CHUNK_LADDER[CHUNK_LADDER.len() - 1])
}

/// Split `chunk_count` variant chunks into `workers` contiguous, balanced, ascending ranges.
///
/// Ascending and contiguous is load-bearing: a worker's chunk index IS its position in the store,
/// so any other ordering would scatter a worker's output across the variant axis.
pub(crate) fn partition_chunks(chunk_count: usize, workers: usize) -> Vec<std::ops::Range<usize>> {
    let workers = workers.max(1);
    let base = chunk_count / workers;
    let remainder = chunk_count % workers;
    let mut ranges = Vec::with_capacity(workers);
    let mut start = 0usize;
    for worker in 0..workers {
        let len = base + usize::from(worker < remainder);
        ranges.push(start..start + len);
        start += len;
    }
    ranges
}

/// Resolve this process's own cgroup memory limit as raw text ("max", a byte count, or the v1
/// `limit_in_bytes` value). A v2 cgroup ROOT never carries `memory.max` -- only a process's own
/// (possibly nested) cgroup does -- so this resolves the leaf from `/proc/self/cgroup` and walks
/// up, rather than assuming `/sys/fs/cgroup/memory.max` is reachable.
fn cgroup_limit_text() -> Option<String> {
    let cgroup_root = Path::new("/sys/fs/cgroup");
    if let Some(path) = self_cgroup_v2_path() {
        let trimmed = path.trim_start_matches('/');
        let mut dir = if trimmed.is_empty() { cgroup_root.to_path_buf() } else { cgroup_root.join(trimmed) };
        loop {
            // A missing memory.max at this level is an EXPECTED outcome, not a discarded error:
            // under `--cgroupns=host` the container sits partway down a live host cgroup tree, and
            // only some ancestors between the leaf and the cgroup root carry the file.
            if let Ok(text) = std::fs::read_to_string(dir.join("memory.max")) {
                return Some(text);
            }
            if dir == cgroup_root {
                break;
            }
            match dir.parent() {
                Some(parent) => dir = parent.to_path_buf(),
                None => break,
            }
        }
    }
    // The namespaced-container case: `/proc/self/cgroup` names a host-relative path that does not
    // exist under this container's OWN `/sys/fs/cgroup`, so the walk above found nothing and the
    // container's cgroup root -- which DOES carry `memory.max` inside a real container -- is the
    // next thing tried. A missing file here is equally expected on a bare host, where the v2 root
    // carries no `memory.max` at all (the fact that motivated resolving the leaf above).
    if let Ok(text) = std::fs::read_to_string(cgroup_root.join("memory.max")) {
        return Some(text);
    }
    // cgroup v1, for a host that has not migrated to v2. Absence here just means v2.
    std::fs::read_to_string("/sys/fs/cgroup/memory/memory.limit_in_bytes").ok()
}

/// The current process's cgroup v2 path, from the `0::<path>` line of `/proc/self/cgroup`.
/// `Ok`/`Err` from a missing or unreadable file is not surfaced -- a host with no cgroup v2
/// controller (or none at all) is an expected shape, handled by `cgroup_limit_text`'s v1 fallback.
fn self_cgroup_v2_path() -> Option<String> {
    let contents = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    contents.lines().find_map(|line| line.strip_prefix("0::").map(str::to_string))
}

/// `MemTotal:` out of `/proc/meminfo`, in bytes. `0` means "unreadable", which `resolve_budget`
/// treats correctly: its `limit < host_bytes` filter then rejects every cgroup value too, and
/// `worker_count`'s `.max(1)` floor keeps the export at one (degraded, not zero) worker.
fn host_ram_bytes() -> usize {
    let Ok(contents) = std::fs::read_to_string("/proc/meminfo") else {
        return 0;
    };
    contents
        .lines()
        .find_map(|line| line.strip_prefix("MemTotal:"))
        .and_then(|rest| rest.split_whitespace().next())
        .and_then(|kb| kb.parse::<usize>().ok())
        .map_or(0, |kb| kb.saturating_mul(1024))
}

/// Resolve the memory budget from already-read inputs. Pure, so every branch is testable.
///
/// An explicit `--mem-gbytes` wins outright. Otherwise a cgroup limit strictly below host RAM is
/// the binding one — in a container an AWS Batch job definition using `resourceRequirements` gives
/// a small default, and sizing workers off HOST RAM there asks for an instant OOM. A limit at or
/// above host RAM, "max", or unparseable text all mean "no container limit".
pub(crate) fn resolve_budget(
    explicit_gbytes: Option<usize>,
    cgroup_limit_text: Option<&str>,
    host_bytes: usize,
) -> usize {
    if let Some(gbytes) = explicit_gbytes {
        return gbytes.saturating_mul(1024 * 1024 * 1024);
    }
    let cgroup = cgroup_limit_text
        .map(str::trim)
        .filter(|text| *text != "max")
        .and_then(|text| text.parse::<usize>().ok())
        .filter(|limit| *limit > 0 && *limit < host_bytes);
    cgroup.unwrap_or(host_bytes).saturating_mul(3) / 4
}

pub(crate) fn memory_budget_bytes(explicit_gbytes: Option<usize>) -> usize {
    let host = host_ram_bytes();
    resolve_budget(explicit_gbytes, cgroup_limit_text().as_deref(), host)
}

/// Bytes Pass 2 holds OUTSIDE any worker: `variant_AN`, plus `variant_AC` and `variant_AF` as
/// offsets and values.
///
/// Exact rather than modelled. Pass 1 has just counted every site's alleles, and the recount that
/// fills AC and AF is one entry per ALT, so both the row count and the value count are known
/// before Pass 2 allocates anything. `worker_count` divides the budget among workers; whatever
/// this returns is never available to them, and leaving it in the dividend overcommits the host by
/// exactly this much.
pub(crate) fn pass2_baseline_bytes(variants: usize, alternates: usize) -> usize {
    let allele_number = variants.saturating_mul(size_of::<i32>());
    // AC and AF carry their own offsets (see `Pass2Output`) and are the same shape, so one ragged
    // array's cost is charged twice.
    let ragged = (variants.saturating_add(1))
        .saturating_mul(size_of::<u32>())
        .saturating_add(alternates.saturating_mul(size_of::<i32>()));
    allele_number.saturating_add(ragged.saturating_mul(2))
}

/// Pass 2's memory model, margin applied: `(bytes held outside the workers, bytes per worker)`.
///
/// Splitting the two is the correction. The codec pool is SHARED at the full `--jobs` width, so its
/// in-flight blocks are a fixed cost however many workers flush into it. Per worker are the resident
/// buffer and `reader_footer_bytes`: every worker parses and holds its OWN copy of the store's
/// footers, and on a store with thousands of row groups that copy outweighs the buffer.
pub(crate) fn pass2_memory_model(
    schema: &VczSchema,
    jobs: usize,
    reader_footer_bytes: usize,
) -> (usize, usize) {
    let (fixed, per_worker) = pass2_memory_model_unguarded(schema, jobs, reader_footer_bytes);
    (with_memory_margin(fixed), with_memory_margin(per_worker))
}

/// The fit exactly as measured. Separate from the margin so a test can hold it against the
/// measured peaks without the margin standing in the way.
fn pass2_memory_model_unguarded(
    schema: &VczSchema,
    jobs: usize,
    reader_footer_bytes: usize,
) -> (usize, usize) {
    let codec = schema
        .codec_block_bytes()
        .saturating_mul(jobs.max(1))
        .saturating_mul(CODEC_BLOCKS_PER_THREAD_NUMERATOR)
        / CODEC_BLOCKS_PER_THREAD_DENOMINATOR;
    let per_worker = schema
        .resident_buffer_bytes()
        .saturating_mul(PER_WORKER_OVER_RESIDENT_NUMERATOR)
        / PER_WORKER_OVER_RESIDENT_DENOMINATOR;
    (
        PASS2_FIXED_BYTES.saturating_add(codec),
        per_worker
            .saturating_add(PER_WORKER_FIXED_BYTES)
            .saturating_add(held_footer_bytes(reader_footer_bytes)),
    )
}

fn held_footer_bytes(reader_footer_bytes: usize) -> usize {
    reader_footer_bytes.saturating_mul(FOOTER_HELD_OVER_ESTIMATE_NUMERATOR)
        / FOOTER_HELD_OVER_ESTIMATE_DENOMINATOR
}

fn with_memory_margin(bytes: usize) -> usize {
    bytes.saturating_mul(MEMORY_MODEL_MARGIN_NUMERATOR) / MEMORY_MODEL_MARGIN_DENOMINATOR
}

/// Workers, and whether the memory budget rather than `--jobs` is what capped them.
///
/// `budget_bytes` is what remains AFTER everything Pass 2 holds outside its workers is reserved --
/// `pass2_baseline_bytes` plus `pass2_memory_model`'s fixed term. Passing the whole budget here is
/// the overcommit those two exist to prevent.
pub(crate) fn worker_count(
    jobs: usize,
    budget_bytes: usize,
    per_worker_bytes: usize,
) -> (usize, bool) {
    let jobs = jobs.max(1);
    if per_worker_bytes == 0 {
        return (jobs, false);
    }
    let affordable = (budget_bytes / per_worker_bytes).max(1);
    if affordable < jobs { (affordable, true) } else { (jobs, false) }
}

/// A ragged `Vec<Vec<T>>` held flat: one offsets array plus one values array.
///
/// `variant_AC`/`variant_AF` carry one entry per ALT, so the `Vec<Vec<_>>` form costs an outer
/// slot plus a heap allocation per variant -- ~1.6 GB and 50M allocations each at 50M variants,
/// all of it live through Pass 2's peak because Pass 2 is what builds it. A rectangular buffer is
/// not the alternative: real chromosomes reach 31 ALTs (measured on chr1), so padding every row
/// out to `max_alleles` would cost more than the ragged form it replaced.
struct FlatRows<T> {
    /// `offsets[row] .. offsets[row + 1]` bounds that row's slice of `values`. Always starts at
    /// one `0`, so it holds `rows + 1` entries.
    offsets: Vec<u32>,
    values: Vec<T>,
}

impl<T: Copy> FlatRows<T> {
    fn with_capacity(rows: usize) -> Self {
        let mut offsets = Vec::with_capacity(rows + 1);
        offsets.push(0);
        Self { offsets, values: Vec::with_capacity(rows) }
    }

    fn push_row(&mut self, values: impl IntoIterator<Item = T>) -> Result<()> {
        self.values.extend(values);
        let end = u32::try_from(self.values.len())
            .context("more than u4::MAX values across all rows")?;
        self.offsets.push(end);
        Ok(())
    }

    /// The element at `(row, column)`, or `None` past either edge -- which is what the callers
    /// turn into the array's fill value, exactly as indexing a short inner `Vec` used to.
    fn get(&self, row: usize, column: usize) -> Option<T> {
        let start = *self.offsets.get(row)? as usize;
        let end = *self.offsets.get(row + 1)? as usize;
        let index = start.checked_add(column)?;
        if index >= end {
            return None;
        }
        self.values.get(index).copied()
    }

    /// Concatenate `other`'s rows after this one's, rebasing its offsets.
    fn append(&mut self, other: Self) -> Result<()> {
        let base = self.values.len();
        self.values.extend(other.values);
        // `other.offsets` opens with the 0 that `self.offsets` already ends at as `base`, so
        // skipping it is what keeps the two seams from doubling up. Rebasing through `usize`
        // rather than adding two `u32`s is what makes the widening a checked conversion.
        for offset in other.offsets.into_iter().skip(1) {
            let rebased = u32::try_from(base + offset as usize)
                .context("more than u4::MAX values across all rows")?;
            self.offsets.push(rebased);
        }
        Ok(())
    }
}

/// Every site's REF-then-ALTs, held flat: one UTF-8 arena plus two levels of offsets.
///
/// `Vec<Vec<String>>` costs an outer slot, a heap allocation for the inner `Vec`, and one more
/// per allele -- ~93 bytes and 3.1 allocations per site as measured on chr1, i.e. ~4.6 GB and
/// 157M allocations at 50M variants. All of it would sit resident across Pass 2's peak, where
/// `SiteArrays` is already dead (see `write_vcz`).
pub(crate) struct FlatAlleles {
    /// `variant_offsets[variant] .. variant_offsets[variant + 1]` bounds that site's alleles
    /// within `allele_offsets`. Seeded with one `0`, as `allele_offsets` is.
    variant_offsets: Vec<u32>,
    /// `allele_offsets[allele] .. allele_offsets[allele + 1]` bounds that allele within `text`.
    /// Never empty, which is what lets `push_site` take `len() - 1` as the allele count.
    allele_offsets: Vec<u32>,
    /// Every allele's characters, concatenated. A `String` rather than a `Vec<u8>` so reads hand
    /// back `&str` without revalidating: pushes are whole lossy-converted alleles, so every
    /// offset lands on a character boundary.
    text: String,
}

impl FlatAlleles {
    fn new() -> Self {
        Self { variant_offsets: vec![0], allele_offsets: vec![0], text: String::new() }
    }

    fn push_site(&mut self, reference: &[u8], alternates: &[Vec<u8>]) -> Result<()> {
        for allele in std::iter::once(reference).chain(alternates.iter().map(Vec::as_slice)) {
            self.text.push_str(&String::from_utf8_lossy(allele));
            let end = u32::try_from(self.text.len())
                .context("allele text past the 4 GB a u4 offset can address")?;
            self.allele_offsets.push(end);
        }
        let alleles = u32::try_from(self.allele_offsets.len() - 1)
            .context("more than u4::MAX alleles across all sites")?;
        self.variant_offsets.push(alleles);
        Ok(())
    }

    /// Every allele of every site so far, REF included. Pass 2's AC/AF hold one entry per ALT,
    /// so subtracting the site count gives what they will accumulate.
    pub(crate) fn total_alleles(&self) -> usize {
        self.allele_offsets.len() - 1
    }

    /// Allele `allele` of site `variant`, or `None` past either edge -- the empty fill, for the
    /// padding columns `variant_allele` carries out to `max_alleles`.
    pub(crate) fn get(&self, variant: usize, allele: usize) -> Option<&str> {
        let first = *self.variant_offsets.get(variant)? as usize;
        let end = *self.variant_offsets.get(variant + 1)? as usize;
        let index = first.checked_add(allele)?;
        if index >= end {
            return None;
        }
        let start = *self.allele_offsets.get(index)? as usize;
        let stop = *self.allele_offsets.get(index + 1)? as usize;
        self.text.get(start..stop)
    }

    #[cfg(test)]
    fn allele_count(&self, variant: usize) -> usize {
        match (self.variant_offsets.get(variant), self.variant_offsets.get(variant + 1)) {
            (Some(first), Some(end)) => (end - first) as usize,
            _ => 0,
        }
    }

    #[cfg(test)]
    fn site(&self, variant: usize) -> Vec<&str> {
        (0..self.allele_count(variant)).filter_map(|allele| self.get(variant, allele)).collect()
    }
}

pub(crate) struct SiteArrays {
    pub position: Vec<i32>,
    pub alleles: FlatAlleles,
    pub quality: Vec<f32>,
    pub monoallelic: Vec<bool>,
    pub length: Vec<i32>,
    pub region_index: Vec<[i32; 6]>,
    pub max_alleles: usize,
    pub max_end: u64,
}

/// Drain the sites pass: every site-derived array plus the dimensions the schema needs.
///
/// AC, AN and AF are absent by design — AN and AC are always recounted over the genotypes
/// actually emitted and AF defaults to that recount, so all three belong to Pass 2.
pub(crate) fn accumulate_sites(
    sites: impl Iterator<Item = Result<SiteMeta>>,
    variants_chunk: usize,
) -> Result<SiteArrays> {
    anyhow::ensure!(variants_chunk > 0, "variants chunk size must be positive");
    let mut arrays = SiteArrays {
        position: Vec::new(),
        alleles: FlatAlleles::new(),
        quality: Vec::new(),
        monoallelic: Vec::new(),
        length: Vec::new(),
        region_index: Vec::new(),
        max_alleles: 0,
        max_end: 0,
    };
    for (index, site) in sites.enumerate() {
        let site = site?;
        let position = i32::try_from(site.start + 1)
            .with_context(|| format!("site {index} position {} exceeds i4", site.start + 1))?;
        let reference_length = i32::try_from(site.ref_allele.len())
            .with_context(|| format!("site {index} REF length exceeds i4"))?;
        let end_inclusive = (site.start + 1 + site.ref_allele.len() as u64).saturating_sub(1);
        // Two lines above, position and reference_length both go through i32::try_from rather
        // than a silent truncating `as i32`; region_index's end column must not be the one place
        // that cast overflows quietly.
        let end_inclusive_i32 = i32::try_from(end_inclusive)
            .with_context(|| format!("site {index} end {end_inclusive} exceeds i4"))?;

        arrays.max_alleles = arrays.max_alleles.max(1 + site.alt_alleles.len());
        arrays.max_end = arrays.max_end.max(end_inclusive);

        let chunk = index / variants_chunk;
        match arrays.region_index.get_mut(chunk) {
            Some(row) => {
                row[3] = position;
                row[4] = row[4].max(end_inclusive_i32);
                row[5] += 1;
            }
            None => arrays.region_index.push([
                chunk as i32,
                0,
                position,
                position,
                end_inclusive_i32,
                1,
            ]),
        }

        arrays.position.push(position);
        arrays.length.push(reference_length);
        arrays.monoallelic.push(site.monoallelic);
        arrays.quality.push(match site.qual {
            Some(value) => value as f32,
            None => f32::from_bits(FLOAT_MISSING_BITS),
        });
        arrays
            .alleles
            .push_site(&site.ref_allele, &site.alt_alleles)
            .with_context(|| format!("site {index} alleles"))?;
    }
    Ok(arrays)
}

fn spec(
    name: &str,
    shape: Vec<usize>,
    chunks: Vec<usize>,
    dtype: DType,
    dimensions: &[&str],
    clevel: i32,
) -> ArraySpec {
    ArraySpec {
        name: name.to_string(),
        shape,
        chunks,
        dtype,
        dimension_names: dimensions.iter().map(|d| (*d).to_string()).collect(),
        description: None,
        clevel,
    }
}

pub(crate) struct CallSpecs {
    pub genotype: ArraySpec,
    pub genotype_mask: ArraySpec,
    pub genotype_phased: ArraySpec,
    pub dp: ArraySpec,
    pub gq: ArraySpec,
    pub rnc: ArraySpec,
    pub laa: ArraySpec,
    pub lad: ArraySpec,
    pub lpl: ArraySpec,
    pub sb: ArraySpec,
}

impl CallSpecs {
    pub(crate) fn new(schema: &VczSchema, clevel: i32) -> Self {
        let (variants, samples) = (schema.variant_count, schema.sample_count);
        let (variants_chunk, samples_chunk) = (schema.variants_chunk, schema.samples_chunk);
        // The trailing dimension is never chunked: it is at most 6 wide and splitting it would
        // multiply the object count for no read benefit.
        let cell = |name: &str, width: usize, dtype: DType, third: &str| {
            spec(
                name,
                vec![variants, samples, width],
                vec![variants_chunk, samples_chunk, width],
                dtype,
                &["variants", "samples", third],
                clevel,
            )
        };
        let mut specs = Self {
            // Trailing dimension NAMES are load-bearing, not cosmetic: vcztools derives each
            // field's VCF Number purely from that name and accepts only `alt_alleles`,
            // `alleles`, `genotypes`, or `{FORMAT,INFO}_{KEY}_dim` — there is NO fallback, any
            // other name raises. The `FORMAT_<KEY>_dim` form yields Number from the dimension's
            // extent, so LAA reads back Number=2, LAD 3, LPL 6, RNC 2, SB 4. This is why we do
            // NOT use bio2zarr's semantic `local_alleles`: that exact name is what makes its own
            // stores unreadable by vcztools.
            genotype: cell("call_genotype", 2, schema.genotype_dtype, "ploidy"),
            genotype_mask: cell("call_genotype_mask", 2, DType::Bool, "ploidy"),
            genotype_phased: spec(
                "call_genotype_phased",
                vec![variants, samples],
                vec![variants_chunk, samples_chunk],
                DType::Bool,
                &["variants", "samples"],
                clevel,
            ),
            dp: spec(
                "call_DP",
                vec![variants, samples],
                vec![variants_chunk, samples_chunk],
                DType::Int32,
                &["variants", "samples"],
                clevel,
            ),
            gq: spec(
                "call_GQ",
                vec![variants, samples],
                vec![variants_chunk, samples_chunk],
                DType::Int16,
                &["variants", "samples"],
                clevel,
            ),
            rnc: cell("call_RNC", 2, DType::Char, "FORMAT_RNC_dim"),
            laa: cell("call_LAA", PLOIDY, schema.genotype_dtype, "FORMAT_LAA_dim"),
            lad: cell("call_LAD", LOCAL_ALLELE_SLOTS, DType::Int32, "FORMAT_LAD_dim"),
            lpl: cell("call_LPL", LOCAL_GENOTYPE_SLOTS, DType::Int32, "FORMAT_LPL_dim"),
            sb: cell("call_SB", 4, DType::Int32, "FORMAT_SB_dim"),
        };
        // vcztools renders `Description=""` for exactly these five. `variant_allele` and
        // `variant_filter` are reserved names it never turns into header lines, and DP and GQ
        // fall back to its reserved-key table — so this is where a description is worth writing.
        specs.laa.description =
            Some("Local alternate alleles, 1-based ALT indices; -2 pads an unused slot".into());
        specs.lad.description =
            Some("Read depth for each local allele, REF first; -1 missing, -2 unused".into());
        specs.lpl.description = Some(
            "Phred-scaled likelihoods over the local alleles in VCF genotype order; -1 missing, \
             -2 unused"
                .into(),
        );
        specs.rnc.description = Some("Reason for no call, one character per allele slot".into());
        specs.sb.description =
            Some("Strand bias counts: ref-forward, ref-reverse, alt-forward, alt-reverse".into());
        specs
    }

    pub(crate) fn all(&self) -> [&ArraySpec; CALL_ARRAY_COUNT] {
        [
            &self.genotype, &self.genotype_mask, &self.genotype_phased, &self.dp, &self.gq,
            &self.rnc, &self.laa, &self.lad, &self.lpl, &self.sb,
        ]
    }
}

/// Write every chunk of a fixed-dtype array of rank 1 or 2.
///
/// `element` appends one element's little-endian bytes. It receives `Some((row, column))` for a
/// real cell and `None` for a padding cell: Zarr v2 pads trailing chunks to the full chunk shape
/// and readers trim with `shape`, so a short buffer is unreadable.
fn write_chunked<F>(writer: &ZarrWriter, spec: &ArraySpec, element: F) -> Result<()>
where
    F: Fn(Option<(usize, usize)>, &mut Vec<u8>),
{
    let rows = spec.shape.first().copied().unwrap_or(0);
    let columns = spec.shape.get(1).copied().unwrap_or(1);
    let row_chunk = spec.chunks.first().copied().unwrap_or(1);
    let column_chunk = spec.chunks.get(1).copied().unwrap_or(1);
    let grid = spec.chunk_grid();
    let row_chunks = grid.first().copied().unwrap_or(0);
    let column_chunks = grid.get(1).copied().unwrap_or(1);
    let mut buffer = Vec::new();
    for row_index in 0..row_chunks {
        for column_index in 0..column_chunks {
            buffer.clear();
            for row_offset in 0..row_chunk {
                for column_offset in 0..column_chunk {
                    let row = row_index * row_chunk + row_offset;
                    let column = column_index * column_chunk + column_offset;
                    let logical = (row < rows && column < columns).then_some((row, column));
                    element(logical, &mut buffer);
                }
            }
            let indices: Vec<usize> = if spec.shape.len() == 1 {
                vec![row_index]
            } else {
                vec![row_index, column_index]
            };
            writer.write_chunk(spec, &indices, &buffer)?;
        }
    }
    Ok(())
}

/// The string counterpart of `write_chunked`. `value` returns the element for a real cell;
/// padding cells take the spec's `""` fill.
fn write_chunked_strings<'a, F>(writer: &ZarrWriter, spec: &ArraySpec, value: F) -> Result<()>
where
    F: Fn(usize, usize) -> &'a str,
{
    let rows = spec.shape.first().copied().unwrap_or(0);
    let columns = spec.shape.get(1).copied().unwrap_or(1);
    let row_chunk = spec.chunks.first().copied().unwrap_or(1);
    let column_chunk = spec.chunks.get(1).copied().unwrap_or(1);
    let grid = spec.chunk_grid();
    let row_chunks = grid.first().copied().unwrap_or(0);
    let column_chunks = grid.get(1).copied().unwrap_or(1);
    let mut values: Vec<&'a str> = Vec::new();
    for row_index in 0..row_chunks {
        for column_index in 0..column_chunks {
            values.clear();
            for row_offset in 0..row_chunk {
                for column_offset in 0..column_chunk {
                    let row = row_index * row_chunk + row_offset;
                    let column = column_index * column_chunk + column_offset;
                    values.push(if row < rows && column < columns {
                        value(row, column)
                    } else {
                        ""
                    });
                }
            }
            let indices: Vec<usize> = if spec.shape.len() == 1 {
                vec![row_index]
            } else {
                vec![row_index, column_index]
            };
            writer.write_string_chunk(spec, &indices, &values)?;
        }
    }
    Ok(())
}

pub(crate) fn write_site_arrays(
    writer: &ZarrWriter,
    schema: &VczSchema,
    arrays: &SiteArrays,
    contig: &str,
    sample_names: &[String],
    clevel: i32,
) -> Result<()> {
    let variants = schema.variant_count;
    let variants_chunk = schema.variants_chunk;
    let one = |name: &str, dtype: DType| {
        spec(name, vec![variants], vec![variants_chunk], dtype, &["variants"], clevel)
    };

    let contig_spec = one("variant_contig", DType::Int8);
    writer.write_array_metadata(&contig_spec)?;
    write_chunked(writer, &contig_spec, |cell, buffer| {
        buffer.push(if cell.is_some() { 0u8 } else { FILL as u8 });
    })?;

    let position = one("variant_position", DType::Int32);
    writer.write_array_metadata(&position)?;
    write_chunked(writer, &position, |cell, buffer| {
        let value = cell
            .and_then(|(row, _)| arrays.position.get(row).copied())
            .unwrap_or(FILL);
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    let length = one("variant_length", DType::Int32);
    writer.write_array_metadata(&length)?;
    write_chunked(writer, &length, |cell, buffer| {
        let value = cell.and_then(|(row, _)| arrays.length.get(row).copied()).unwrap_or(FILL);
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    let quality = one("variant_quality", DType::Float32);
    writer.write_array_metadata(&quality)?;
    write_chunked(writer, &quality, |cell, buffer| {
        let value = cell
            .and_then(|(row, _)| arrays.quality.get(row).copied())
            .unwrap_or_else(|| f32::from_bits(FLOAT_FILL_BITS));
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    // The store carries no ID column, so every site is the missing marker "." and the mask is
    // true throughout. Both arrays are still written: the spec defines them and readers expect
    // the pair.
    let id = spec("variant_id", vec![variants], vec![variants_chunk], DType::VlenUtf8,
                  &["variants"], clevel);
    writer.write_array_metadata(&id)?;
    write_chunked_strings(writer, &id, |_, _| ".")?;

    let id_mask = one("variant_id_mask", DType::Bool);
    writer.write_array_metadata(&id_mask)?;
    write_chunked(writer, &id_mask, |cell, buffer| {
        buffer.push(u8::from(cell.is_some()));
    })?;

    let mut allele = spec(
        "variant_allele",
        vec![variants, schema.max_alleles],
        vec![variants_chunk, schema.max_alleles],
        DType::VlenUtf8,
        &["variants", "alleles"],
        clevel,
    );
    allele.description = Some("REF followed by ALTs; unused slots are the empty fill".into());
    writer.write_array_metadata(&allele)?;
    write_chunked_strings(writer, &allele, |row, column| {
        arrays.alleles.get(row, column).unwrap_or_default()
    })?;

    // FILTER: PASS at index 0, MONOALLELIC at index 1. varoco emits no FILTER on ordinary
    // sites (rendered ".", never "PASS"), and spec 0.5 says a "." site is all false — so the
    // PASS column is false for EVERY site. Deliberate; see spec section 4.4. Select on
    // `~variant_filter[:, 1]` to exclude monoallelic sites.
    let mut filter = spec(
        "variant_filter",
        vec![variants, 2],
        vec![variants_chunk, 2],
        DType::Bool,
        &["variants", "filters"],
        clevel,
    );
    filter.description = Some(PASS_WARNING.to_string());
    writer.write_array_metadata(&filter)?;
    write_chunked(writer, &filter, |cell, buffer| {
        let value = match cell {
            Some((row, 1)) => arrays.monoallelic.get(row).copied().unwrap_or(false),
            _ => false,
        };
        buffer.push(u8::from(value));
    })?;

    let region = spec("region_index", vec![arrays.region_index.len(), 6],
                      vec![arrays.region_index.len().max(1), 6], DType::Int32,
                      &["region_index_values", "region_index_fields"], clevel);
    writer.write_array_metadata(&region)?;
    write_chunked(writer, &region, |cell, buffer| {
        let value = cell
            .and_then(|(row, column)| arrays.region_index.get(row).and_then(|r| r.get(column)))
            .copied()
            .unwrap_or(FILL);
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    let contig_id = spec("contig_id", vec![1], vec![1], DType::VlenUtf8, &["contigs"], clevel);
    writer.write_array_metadata(&contig_id)?;
    write_chunked_strings(writer, &contig_id, |_, _| contig)?;

    let contig_length = spec("contig_length", vec![1], vec![1], DType::Int64, &["contigs"], clevel);
    writer.write_array_metadata(&contig_length)?;
    let length_value = i64::try_from(schema.contig_length)
        .context("contig length exceeds i8")?;
    write_chunked(writer, &contig_length, |_, buffer| {
        buffer.extend_from_slice(&length_value.to_le_bytes());
    })?;

    let filter_id = spec("filter_id", vec![2], vec![2], DType::VlenUtf8, &["filters"], clevel);
    writer.write_array_metadata(&filter_id)?;
    write_chunked_strings(writer, &filter_id, |row, _| {
        if row == 0 { "PASS" } else { crate::writer::FILTER_MONOALLELIC }
    })?;

    let filter_description = spec("filter_description", vec![2], vec![2], DType::VlenUtf8,
                                  &["filters"], clevel);
    writer.write_array_metadata(&filter_description)?;
    write_chunked_strings(writer, &filter_description, |row, _| {
        if row == 0 {
            "All filters passed"
        } else {
            crate::writer::FILTER_MONOALLELIC_DESCRIPTION
        }
    })?;

    let sample_id = spec("sample_id", vec![sample_names.len()], vec![sample_names.len().max(1)],
                         DType::VlenUtf8, &["samples"], clevel);
    writer.write_array_metadata(&sample_id)?;
    write_chunked_strings(writer, &sample_id, |row, _| {
        sample_names.get(row).map(String::as_str).unwrap_or_default()
    })?;

    Ok(())
}

/// One array's buffers for one variant chunk: a byte block per sample chunk, each already in
/// `(variants_chunk, samples_chunk, width)` C order. Writing a cell computes its destination
/// directly, so the encode path performs no transpose.
struct FieldBuffer {
    name: String,
    dtype: DType,
    width: usize,
    samples_chunk: usize,
    variants_chunk: usize,
    blocks: Vec<Vec<u8>>,
}

impl FieldBuffer {
    fn new(spec: &ArraySpec, variants_chunk: usize, samples_chunk: usize, sample_chunks: usize) -> Self {
        let width = spec.shape.get(2).copied().unwrap_or(1);
        let element_size = spec.dtype.fixed_size().unwrap_or(1);
        let block_bytes = variants_chunk * samples_chunk * width * element_size;
        Self {
            name: spec.name.clone(),
            dtype: spec.dtype,
            width,
            samples_chunk,
            variants_chunk,
            blocks: vec![vec![0u8; block_bytes]; sample_chunks],
        }
    }

    /// The value an untouched element carries. Integers take the FILL sentinel; bool takes
    /// false and `<U1` takes the zero code point, which numpy renders as the empty string —
    /// the spec's string fill.
    fn fill_element(&self) -> i32 {
        match self.dtype {
            DType::Bool | DType::Char => 0,
            _ => FILL,
        }
    }

    fn reset(&mut self) {
        let fill = self.fill_element();
        for block in &mut self.blocks {
            block.fill(0);
            if fill != 0 {
                let element_size = self.dtype.fixed_size().unwrap_or(1);
                for element in block.chunks_exact_mut(element_size) {
                    write_element(self.dtype, fill, element);
                }
            }
        }
    }

    /// Write `value` at (row within the chunk, sample within the whole selection, slot).
    /// `value` is the code point for `DType::Char` and 0 or 1 for `DType::Bool`.
    fn put(&mut self, row: usize, sample: usize, slot: usize, value: i32) -> Result<()> {
        let block_index = sample / self.samples_chunk;
        let sample_in_block = sample % self.samples_chunk;
        let element_size = self.dtype.fixed_size().unwrap_or(1);
        let element = ((row * self.samples_chunk) + sample_in_block) * self.width + slot;
        let offset = element * element_size;
        let block = self.blocks.get_mut(block_index).with_context(|| {
            format!("{}: sample {sample} is past the last sample chunk", self.name)
        })?;
        let target = block.get_mut(offset..offset + element_size).with_context(|| {
            format!(
                "{}: cell (row {row}, sample {sample}, slot {slot}) is outside a \
                 {}x{}x{} chunk",
                self.name, self.variants_chunk, self.samples_chunk, self.width
            )
        })?;
        write_element(self.dtype, value, target);
        Ok(())
    }
}

fn write_element(dtype: DType, value: i32, target: &mut [u8]) {
    match dtype {
        DType::Int8 | DType::Bool => {
            if let Some(byte) = target.first_mut() {
                *byte = value as i8 as u8;
            }
        }
        DType::Int16 => target.copy_from_slice(&(value as i16).to_le_bytes()),
        DType::Char => target.copy_from_slice(&(value as u32).to_le_bytes()),
        DType::Int32 | DType::Float32 => target.copy_from_slice(&value.to_le_bytes()),
        // No call array uses these. Spelling them out stops a future widening of the catch-all
        // from copying 4 bytes into an 8-byte slot, which panics.
        DType::Int64 | DType::VlenUtf8 => debug_assert!(false, "unsupported call dtype"),
    }
}

/// Indices into `CallSpecs::all()`, which fixes the order of `ChunkBuffers::fields`.
const FIELD_GENOTYPE: usize = 0;
const FIELD_GENOTYPE_MASK: usize = 1;
const FIELD_PHASED: usize = 2;
const FIELD_DP: usize = 3;
const FIELD_GQ: usize = 4;
const FIELD_RNC: usize = 5;
const FIELD_LAA: usize = 6;
const FIELD_LAD: usize = 7;
const FIELD_LPL: usize = 8;
const FIELD_SB: usize = 9;

pub(crate) struct ChunkBuffers {
    fields: Vec<FieldBuffer>,
    sample_count: usize,
}

impl ChunkBuffers {
    pub(crate) fn new(schema: &VczSchema, specs: &CallSpecs) -> Self {
        let sample_chunks = schema.sample_count.div_ceil(schema.samples_chunk.max(1));
        Self {
            fields: specs
                .all()
                .iter()
                .map(|spec| {
                    FieldBuffer::new(spec, schema.variants_chunk, schema.samples_chunk, sample_chunks)
                })
                .collect(),
            sample_count: schema.sample_count,
        }
    }

    pub(crate) fn reset(&mut self) {
        for field in &mut self.fields {
            field.reset();
        }
    }

    fn field_mut(&mut self, index: usize) -> Result<&mut FieldBuffer> {
        self.fields
            .get_mut(index)
            .with_context(|| format!("call field {index} is missing from the chunk buffers"))
    }

    /// Fill one variant's row of every call array. `row` is the offset within the chunk. `calls` are
    /// already QC-masked; `masked` lists those cells in ascending position with their prior genotype.
    pub(crate) fn fill_row(
        &mut self,
        row: usize,
        calls: &[Call],
        sidecar: &SidecarRow,
        allele_count: usize,
        masked: &[MaskedCell],
    ) -> Result<()> {
        anyhow::ensure!(
            calls.len() == self.sample_count,
            "site carries {} calls but the schema has {} samples",
            calls.len(),
            self.sample_count,
        );
        // Where the calls and the sidecar MEET: `derive_local_alleles` and the SB loop below index
        // `sidecar` by the position of each call, so a short or foreign row would silently render
        // MISSING. Pass 2 hands each worker its own reader and its own `SidecarRow`, so this also
        // catches one worker's calls being paired with another worker's sidecar.
        sidecar.ensure_aligned(calls.len(), "vcz variant row")?;
        let mut pending_masked = masked.iter().peekable();
        for (sample, call) in calls.iter().enumerate() {
            for (slot, allele) in [call.gt.0, call.gt.1].into_iter().enumerate() {
                let value = allele.map(i32::from).unwrap_or(MISSING);
                self.field_mut(FIELD_GENOTYPE)?.put(row, sample, slot, value)?;
                self.field_mut(FIELD_GENOTYPE_MASK)?
                    .put(row, sample, slot, i32::from(value < 0))?;
            }
            // varoco emits no phased calls; the array exists because the spec defines it.
            self.field_mut(FIELD_PHASED)?.put(row, sample, 0, 0)?;
            let dp = call.dp.map(i32::from).unwrap_or(MISSING);
            self.field_mut(FIELD_DP)?.put(row, sample, 0, dp)?;
            let gq = call.gq.map(i32::from).unwrap_or(MISSING);
            self.field_mut(FIELD_GQ)?.put(row, sample, 0, gq)?;
            for (slot, character) in [call.rnc.0, call.rnc.1].into_iter().enumerate() {
                self.field_mut(FIELD_RNC)?.put(row, sample, slot, character as u32 as i32)?;
            }
            // AD and PL were called against the pre-mask genotype, so a masked cell keeps its local
            // alleles exactly as the masked `--liftover-fields` VCF keeps its AD and PL.
            let local_genotype = match pending_masked.next_if(|cell| cell.position == sample) {
                Some(cell) => cell.gt_before,
                None => call.gt,
            };
            // Spec section 5 requires an out-of-range GT allele to be reported with BOTH
            // the variant ordinal and the sample. `derive_local_alleles` receives neither,
            // and Task 8 wraps this call with the variant, so the sample must be added here
            // or it is named nowhere.
            let local = derive_local_alleles(sidecar, sample, local_genotype, allele_count)
                .with_context(|| format!("sample {sample}"))?;
            for (slot, &value) in local.laa.iter().enumerate() {
                self.field_mut(FIELD_LAA)?.put(row, sample, slot, value)?;
            }
            for (slot, &value) in local.lad.iter().enumerate() {
                self.field_mut(FIELD_LAD)?.put(row, sample, slot, value)?;
            }
            for (slot, &value) in local.lpl.iter().enumerate() {
                self.field_mut(FIELD_LPL)?.put(row, sample, slot, value)?;
            }
            for index in 0..4 {
                // SB carries no local-allele notion, so an absent field or slot is just missing.
                self.field_mut(FIELD_SB)?.put(row, sample, index, slot(&sidecar.sb, sample, index))?;
            }
        }
        anyhow::ensure!(
            pending_masked.next().is_none(),
            "masked cell positions must ascend within the site's {} calls",
            calls.len(),
        );
        Ok(())
    }

    /// Compress and write every (array, sample chunk) block of this variant chunk, in parallel.
    pub(crate) fn write_blocks(
        &self,
        writer: &ZarrWriter,
        specs: &CallSpecs,
        chunk_index: usize,
    ) -> Result<()> {
        let all = specs.all();
        let jobs: Vec<(&ArraySpec, &FieldBuffer, usize)> = self
            .fields
            .iter()
            .enumerate()
            .filter_map(|(index, field)| all.get(index).map(|spec| (index, field, *spec)))
            .flat_map(|(_, field, spec)| {
                (0..field.blocks.len()).map(move |block| (spec, field, block))
            })
            .collect();
        jobs.into_par_iter().try_for_each(|(spec, field, block)| {
            let bytes = field
                .blocks
                .get(block)
                .with_context(|| format!("{}: sample chunk {block} is missing", field.name))?;
            let indices: Vec<usize> = if spec.shape.len() == 2 {
                vec![chunk_index, block]
            } else {
                vec![chunk_index, block, 0]
            };
            writer.write_chunk(spec, &indices, bytes)
        })
    }

    #[cfg(test)]
    fn block_bytes(&self, specs: &CallSpecs, name: &str, block: usize) -> Option<&[u8]> {
        let index = specs.all().iter().position(|spec| spec.name == name)?;
        self.fields.get(index)?.blocks.get(block).map(Vec::as_slice)
    }
}

pub(crate) struct VczOptions<'a> {
    pub contig: &'a str,
    pub sample_names: &'a [String],
    pub glnexus_af: bool,
    pub variants_chunk: Option<usize>,
    pub samples_chunk: Option<usize>,
    pub clevel: i32,
    pub jobs: usize,
    /// From `--fai`. `None` falls back to the widest site end seen in Pass 1.
    pub contig_length: Option<u64>,
    /// `--mem-gbytes`. Caps how many Pass 2 workers `write_vcz` may run, since each holds its own
    /// chunk buffer. `None` defers to the cgroup limit or host RAM via `memory_budget_bytes`.
    pub mem_gbytes: Option<usize>,
    pub qc: Option<VczQc<'a>>,
}

/// `--enable-qc` inputs. `sample_ids` holds the store `sample_idx` of each emitted sample, in call order.
#[derive(Clone, Copy)]
pub(crate) struct VczQc<'a> {
    pub thresholds: QcThresholds,
    pub sample_ids: &'a [u32],
    pub companion: &'a Path,
    /// `qc::rows_per_group` for this export, shared by every worker's part.
    pub rows_per_group: usize,
}

pub(crate) type VczRegion = (Option<RegionSlice>, Option<RegionFilter>);

/// One Pass 2 worker's share of the store: how many variants it encoded, plus the allele stats it
/// recounted over them. The parent concatenates these in chunk order, so a worker that emitted the
/// wrong number of variants would shift every later variant's AN/AC/AF -- which is why the join
/// checks each worker's count against the range it was given rather than only the grand total.
struct Pass2Output {
    written: usize,
    allele_number: Vec<i32>,
    /// AC and AF keep separate offsets rather than sharing one: AC is always recounted and so is
    /// one entry per ALT, but under `--glnexus-af` the frequencies are the store's own and carry
    /// whatever width it recorded. Sharing would silently reshape such a row.
    allele_count: FlatRows<i32>,
    allele_frequency: FlatRows<f32>,
    /// Rows this worker wrote to its QC companion (part); 0 without `--enable-qc`.
    qc_rows: u64,
}

impl Pass2Output {
    fn with_capacity(variants: usize) -> Self {
        Self {
            written: 0,
            qc_rows: 0,
            allele_number: Vec::with_capacity(variants),
            allele_count: FlatRows::with_capacity(variants),
            allele_frequency: FlatRows::with_capacity(variants),
        }
    }
}

/// What every Pass 2 worker shares with its siblings. `&ZarrWriter` is safe to hand to several
/// threads -- its counters are atomics and `Store` is `Send + Sync` -- and `write_blocks` keys
/// every object on the chunk index, so workers owning disjoint chunk ranges write disjoint keys
/// and need no coordination.
struct Pass2Context<'a> {
    schema: &'a VczSchema,
    specs: &'a CallSpecs,
    writer: &'a ZarrWriter<'a>,
    pool: &'a rayon::ThreadPool,
    contig: &'a str,
    glnexus_af: bool,
    qc: Option<VczQc<'a>>,
}

/// Encode a contiguous run of variants, starting at chunk `first_chunk`, into the store.
///
/// `readers` are drained in order. The first `leading_rows_to_discard` sites are dropped: a
/// worker's row-group span starts at a row-group boundary, which is at or before its first
/// variant, so the distance is strictly less than one row group. `site_limit` stops the worker at
/// the end of its range for the mirror-image reason -- the span's LAST row group runs past the
/// worker's last variant, and those rows belong to the NEXT worker's chunks.
///
/// The chunk index and the within-chunk row both come from the GLOBAL variant index, so a worker's
/// output lands exactly where the serial loop would have put it.
///
/// QC masks and logs only the sites this worker emits, after both checks, so the rows a worker
/// discards are logged once, by the worker that owns them. `qc_log` is closed before returning.
fn encode_variant_range(
    context: &Pass2Context<'_>,
    readers: Vec<PairedReader>,
    first_chunk: usize,
    leading_rows_to_discard: usize,
    site_limit: Option<usize>,
    mut qc_log: Option<QcLogWriter>,
) -> Result<Pass2Output> {
    anyhow::ensure!(
        context.qc.is_some() == qc_log.is_some(),
        "a QC companion writer must be given exactly when --enable-qc is on"
    );
    let variants_chunk = context.schema.variants_chunk;
    let mut buffers = ChunkBuffers::new(context.schema, context.specs);
    buffers.reset();
    let mut output = Pass2Output::with_capacity(
        site_limit.unwrap_or(context.schema.variant_count),
    );
    let mut current_chunk = first_chunk;
    let mut discard_remaining = leading_rows_to_discard;
    let mut masked: Vec<MaskedCell> = Vec::new();

    // Nested `while let`, not one flattened `for`: the sidecar is LENT by the reader that
    // produced the row, so the reader has to stay named inside the loop body -- and `for` would
    // hold its mutable borrow across that body (see `SiteSource`).
    'readers: for mut reader in readers {
        while let Some(entry) = reader.next_site() {
            let (site, mut calls) = entry?;
            if discard_remaining > 0 {
                discard_remaining -= 1;
                continue;
            }
            if site_limit.is_some_and(|limit| output.written >= limit) {
                break 'readers;
            }
            let variant = first_chunk * variants_chunk + output.written;
            let chunk = variant / variants_chunk;
            if chunk != current_chunk {
                context
                    .pool
                    .install(|| buffers.write_blocks(context.writer, context.specs, current_chunk))?;
                buffers.reset();
                current_chunk = chunk;
            }
            let site_allele_count = 1 + site.alt_alleles.len();
            anyhow::ensure!(
                site_allele_count <= context.schema.max_alleles,
                "variant {variant} ({}:{}) carries {site_allele_count} alleles, past the {} the sites pass fixed",
                context.contig, site.start + 1, context.schema.max_alleles,
            );
            if let (Some(qc), Some(log)) = (context.qc.as_ref(), qc_log.as_mut()) {
                mask_calls(&mut calls, qc.thresholds, &mut masked);
                if !masked.is_empty() {
                    log.append_site(&site, qc.sample_ids, &masked).with_context(|| {
                        format!("logging QC for variant {variant} ({}:{})", context.contig, site.start + 1)
                    })?;
                }
            }
            buffers
                .fill_row(variant % variants_chunk, &calls, reader.sidecar(), site_allele_count, &masked)
                .with_context(|| {
                    format!("filling variant {variant} ({}:{})", context.contig, site.start + 1)
                })?;

            let recounted = crate::apply_emitted_allele_stats(site, &calls, context.glnexus_af);
            output.allele_number.push(recounted.an as i32);
            output
                .allele_count
                .push_row(recounted.ac.iter().map(|&value| value as i32))
                .with_context(|| format!("variant {variant} AC"))?;
            output
                .allele_frequency
                .push_row(recounted.af.iter().map(|&value| value as f32))
                .with_context(|| format!("variant {variant} AF"))?;
            output.written += 1;
        }
    }
    if output.written > 0 {
        context
            .pool
            .install(|| buffers.write_blocks(context.writer, context.specs, current_chunk))?;
    }
    if let Some(log) = qc_log {
        output.qc_rows = log.finish()?;
    }
    Ok(output)
}

/// The genotype rows one Pass 2 worker must read for the chunk range it owns.
///
/// `row_group_range` is what `open_worker_reader` hands to `PairedReader::open_range`, which
/// prunes only when that argument is `Some` -- `None` would have every worker decode every site in
/// the store and merely discard the ones outside its range, i.e. correct output and no speedup at
/// all. It is a (first, COUNT) pair because that is what `open_range` takes, while
/// `row_group_span_for_sites` returns an exclusive end; handing the end over unconverted would
/// silently widen every worker's scan instead of pruning it.
struct WorkerSpan {
    row_group_range: Option<(usize, usize)>,
    leading_rows_to_discard: usize,
    site_count: usize,
}

/// Map a worker's chunk range onto the genotype row groups holding its variants, or `None` when
/// the range holds no variants.
///
/// Split out so the mapping the export actually uses is the one under test.
fn worker_span(
    row_group_rows: &[usize],
    chunks: &std::ops::Range<usize>,
    variants_chunk: usize,
    variant_count: usize,
) -> Option<WorkerSpan> {
    let start = chunks.start.saturating_mul(variants_chunk).min(variant_count);
    let end = chunks.end.saturating_mul(variants_chunk).min(variant_count);
    let (first_row_group, exclusive_end, leading_rows_to_discard) =
        crate::decode::row_group_span_for_sites(row_group_rows, start..end)?;
    Some(WorkerSpan {
        row_group_range: Some((first_row_group, exclusive_end.saturating_sub(first_row_group))),
        leading_rows_to_discard,
        site_count: end - start,
    })
}

/// Open one worker's pruned reader. The single place a span reaches `open_range`, so a test that
/// pins `WorkerSpan::row_group_range` to `Some(..)` pins what the export actually requests.
fn open_worker_reader(
    input: &StoreDir,
    span: &WorkerSpan,
    selection: Option<&SampleSelection>,
) -> Result<PairedReader> {
    PairedReader::open_range(input, span.row_group_range, CallFields::Liftover, selection)
}

/// Run Pass 2 as one reader thread per chunk range, each pruned to the row groups its own variants
/// live in.
///
/// A worker failure aborts the whole run: a store missing one worker's chunks is not a partially
/// valid output, it is an invalid one.
///
/// Under `--enable-qc` each worker writes its own companion part beside the companion, and the
/// parts are joined in chunk order only once every worker has succeeded.
fn run_sharded_pass2(
    context: &Pass2Context<'_>,
    input: &StoreDir,
    selection: Option<&SampleSelection>,
    row_group_rows: &[usize],
    ranges: &[std::ops::Range<usize>],
) -> Result<Pass2Output> {
    let variants_chunk = context.schema.variants_chunk;
    let variant_count = context.schema.variant_count;
    let parts_directory = match &context.qc {
        Some(qc) => {
            let parent = qc
                .companion
                .parent()
                .filter(|path| !path.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."));
            Some(
                tempfile::Builder::new()
                    .prefix("varoco-vcz-qc-")
                    .tempdir_in(parent)
                    .with_context(|| format!("creating the QC part directory in {}", parent.display()))?,
            )
        }
        None => None,
    };
    std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(ranges.len());
        for range in ranges {
            let Some(span) = worker_span(row_group_rows, range, variants_chunk, variant_count)
            else {
                continue;
            };
            let (chunk_start, chunk_end) = (range.start, range.end);
            let site_count = span.site_count;
            let part_path = parts_directory
                .as_ref()
                .map(|directory| directory.path().join(format!("part_{chunk_start:010}.parquet")));
            let worker_part_path = part_path.clone();
            let handle = scope.spawn(move || -> Result<Pass2Output> {
                let qc_log = match (context.qc.as_ref(), worker_part_path) {
                    (Some(qc), Some(path)) => {
                        Some(QcLogWriter::create(&path, context.contig, qc.thresholds, qc.rows_per_group)?)
                    }
                    _ => None,
                };
                let reader = open_worker_reader(input, &span, selection)?;
                encode_variant_range(
                    context,
                    vec![reader],
                    chunk_start,
                    span.leading_rows_to_discard,
                    Some(span.site_count),
                    qc_log,
                )
            });
            handles.push((chunk_start, chunk_end, site_count, part_path, handle));
        }

        let mut combined = Pass2Output::with_capacity(variant_count);
        let mut part_paths: Vec<PathBuf> = Vec::with_capacity(handles.len());
        for (chunk_start, chunk_end, site_count, part_path, handle) in handles {
            // `ScopedJoinHandle::join` hands back `Box<dyn Any + Send>`, which is not an `Error`,
            // so `Context` does not apply to it.
            let outcome = handle.join().map_err(|_| {
                anyhow::anyhow!("worker for chunks {chunk_start}..{chunk_end} panicked")
            })?;
            let worker = outcome
                .with_context(|| format!("worker chunks {chunk_start}..{chunk_end}"))?;
            anyhow::ensure!(
                worker.written == site_count,
                "worker chunks {chunk_start}..{chunk_end} encoded {} variants, not the \
                 {site_count} its range holds",
                worker.written,
            );
            anyhow::ensure!(
                combined.written == chunk_start * variants_chunk,
                "worker chunks {chunk_start}..{chunk_end} starts at variant {}, but {} variants \
                 precede it in the joined output",
                chunk_start * variants_chunk,
                combined.written,
            );
            combined.written += worker.written;
            combined.allele_number.extend(worker.allele_number);
            combined
                .allele_count
                .append(worker.allele_count)
                .with_context(|| format!("joining chunks {chunk_start}..{chunk_end} AC"))?;
            combined
                .allele_frequency
                .append(worker.allele_frequency)
                .with_context(|| format!("joining chunks {chunk_start}..{chunk_end} AF"))?;
            combined.qc_rows += worker.qc_rows;
            part_paths.extend(part_path);
        }
        if let Some(qc) = &context.qc {
            let joined_rows = concat_qc_parts(&part_paths, qc.companion)?;
            anyhow::ensure!(
                joined_rows == combined.qc_rows,
                "the joined QC companion holds {joined_rows} rows, but the workers wrote {}",
                combined.qc_rows,
            );
        }
        Ok(combined)
    })
}

/// Write a complete VCF-Zarr 0.5 store from the columnar Parquet output in two passes.
///
/// Pass 1 (`accumulate_sites`) drains the sites iterators into the O(variants) site-derived
/// arrays and the schema's dimensions. Pass 2 opens a second, independent set of readers over
/// `genotypes_columnar.parquet` (plus the AD/PL sidecar under `liftover: true`) and streams the
/// per-chunk call buffers, accumulating AN/AC/AF over the emitted genotypes as it goes. Both
/// passes chain `regions` in the identical order, so their rows stay in lockstep; `written ==
/// schema.variant_count` at the end is the load-bearing proof of that, not decoration.
pub(crate) fn write_vcz(
    store: &dyn Store,
    input: &StoreDir,
    regions: &[VczRegion],
    selection: Option<&SampleSelection>,
    options: VczOptions<'_>,
) -> Result<()> {
    // The worker memory model has no term for an S3 file's column-chunk cache.
    input.local_path()?;
    anyhow::ensure!(!regions.is_empty(), "write_vcz needs at least one region entry");
    let sample_count = options.sample_names.len();
    anyhow::ensure!(sample_count > 0, "the store selects no samples");
    anyhow::ensure!(
        selection.is_none_or(|selection| selection.keep_indices.len() == sample_count),
        "sample_names has {sample_count} entries but the selection keeps {} samples",
        selection.map_or(0, |selection| selection.keep_indices.len()),
    );
    if let Some(qc) = &options.qc {
        anyhow::ensure!(
            qc.sample_ids.len() == sample_count,
            "QC: {} sample ids for {sample_count} exported samples",
            qc.sample_ids.len(),
        );
    }

    let variants_chunk = options
        .variants_chunk
        .unwrap_or_else(|| variants_chunk_default(sample_count));
    anyhow::ensure!(variants_chunk > 0, "--variants-chunk-size must be positive");
    let samples_chunk = match options.samples_chunk {
        Some(0) => anyhow::bail!("--samples-chunk-size must be positive"),
        Some(requested) => requested.min(sample_count),
        None => 10_000.min(sample_count),
    };

    // Chain the regions' site iterators. Each region's RegionFilter carries its own
    // `claim_after_1based`, so a site spanning across a region boundary is emitted exactly once.
    let mut site_iterators = Vec::with_capacity(regions.len());
    for (slice, filter) in regions {
        site_iterators.push(SiteMetaIter::open_filtered(
            input,
            slice.map(|s| s.site_rows),
            *filter,
        )?);
    }
    let arrays = accumulate_sites(site_iterators.into_iter().flatten(), variants_chunk)?;

    let schema = VczSchema {
        variant_count: arrays.position.len(),
        sample_count,
        max_alleles: arrays.max_alleles.max(1),
        contig_length: options.contig_length.unwrap_or(arrays.max_end),
        variants_chunk,
        samples_chunk,
        genotype_dtype: VczSchema::genotype_dtype_for(arrays.max_alleles.max(1)),
    };
    // `FieldBuffer::new` below allocates `variants_chunk * samples_chunk * width` per array, sized
    // directly off a user-controlled --variants-chunk-size; an allocation failure aborts the
    // process rather than propagating an error, so this must reject an oversized request before
    // that allocation is ever attempted. Not auto-clamped to variant_count: accumulate_sites
    // (above) already sized region_index's chunk grid off `variants_chunk` before variant_count
    // existed, so a post-Pass-1 clamp here would leave region_index describing a chunk grid the
    // store does not actually have.
    let chunk_buffer_ceiling = 4 * CHUNK_BUDGET_BYTES;
    anyhow::ensure!(
        schema.chunk_buffer_bytes() <= chunk_buffer_ceiling,
        "--variants-chunk-size {variants_chunk} would need a {:.2} GB in-flight chunk buffer for \
         {sample_count} samples, over the {:.0} GB hard ceiling (4x the {:.0} GB target); lower \
         --variants-chunk-size",
        schema.chunk_buffer_bytes() as f64 / 1e9,
        chunk_buffer_ceiling as f64 / 1e9,
        CHUNK_BUDGET_BYTES as f64 / 1e9,
    );
    if schema.chunk_buffer_bytes() > CHUNK_BUDGET_BYTES {
        eprintln!(
            "warning: {} samples x {} variants per chunk needs {:.2} GB in flight, over the \
             {:.0} GB target; pass --variants-chunk-size to lower it",
            sample_count,
            variants_chunk,
            schema.chunk_buffer_bytes() as f64 / 1e9,
            CHUNK_BUDGET_BYTES as f64 / 1e9,
        );
    }

    let start = std::time::Instant::now();
    let writer = ZarrWriter::new(store);
    // `vcf_meta_information` is the spec's home for header lines that are not INFO, FORMAT,
    // FILTER or contig. `writer::build_header` sets `FileFormat::new(4, 3)` and adds nothing
    // else of that kind, so without --enable-qc the list has exactly one pair; with it, a second
    // mirrors `##varoco_exportQC`. Keep it in step with build_header and `with_qc_record`.
    //
    // The [key, value] PAIR shape is required: a list of raw `##...` strings makes vcztools fail
    // with "too many values to unpack". The entry is nonetheless inert there — vcztools skips the
    // `fileformat` and `source` keys and prints `##fileformat` unconditionally — so a test
    // asserting that header line proves nothing about this attribute.
    let mut meta_information = vec![serde_json::json!(["fileformat", "VCFv4.3"])];
    if let Some(qc) = &options.qc {
        meta_information.push(serde_json::json!(["varoco_exportQC", qc.thresholds.header_value()]));
    }
    writer.write_root(&serde_json::json!({
        "vcf_zarr_version": "0.5",
        "source": concat!("varoco-", env!("VAROCO_BUILD_VERSION")),
        "vcf_meta_information": meta_information,
        "description": PASS_WARNING,
    }))?;
    write_site_arrays(&writer, &schema, &arrays, options.contig, options.sample_names,
                      options.clevel)?;
    // The only point where the store's ALT total is free: Pass 1 has just counted it, and Pass 2
    // sizes its AN/AC/AF accumulators off exactly that.
    let pass2_baseline_bytes = pass2_baseline_bytes(
        schema.variant_count,
        arrays.alleles.total_alleles().saturating_sub(schema.variant_count),
    );
    // Dead from here on -- `schema` already carries the variant count, `max_alleles` and
    // `max_end` that later code reads. Left to fall out of scope at the end of the function it
    // would sit resident through the whole of Pass 2, whose peak is the worker count times the
    // chunk buffer; the alleles alone are ~4.6 GB at 50M variants.
    drop(arrays);

    let specs = CallSpecs::new(&schema, options.clevel);
    for spec in specs.all() {
        writer.write_array_metadata(spec)?;
    }
    // Spec section 3.2: allele-array metadata is written here, before any genotype chunk, so an
    // interrupted Pass 2 leaves variant_AC/AN/AF fill-readable rather than entirely absent. Their
    // shapes are known from Pass 1 (schema.variant_count/max_alleles); only the values (recounted
    // over Pass 2's emitted genotypes) are written later, by `write_allele_arrays`.
    let (an_spec, ac_spec, af_spec) = allele_specs(&schema, options.clevel);
    writer.write_array_metadata(&an_spec)?;
    writer.write_array_metadata(&ac_spec)?;
    writer.write_array_metadata(&af_spec)?;

    // Sharding Pass 2 is sound only on the whole-store shape. A `--regions` export is also one
    // entry, but its `RegionFilter` drops rows inside the reader, so the emitted-variant index
    // stops equalling the physical genotype row index and a worker could not derive its row-group
    // span from its chunk range.
    let whole_store = matches!(regions, [(None, None)]);
    let chunk_count = schema.variant_count.div_ceil(schema.variants_chunk);
    // Only a whole-store export can run more than one worker, so only there can the footers change
    // how many it gets -- and on the 81k chr21 store those extra parses cost seconds over the network.
    let reader_footer_bytes = if whole_store {
        crate::decode::reader_footer_memory_bytes(input)?
    } else {
        0
    };
    let (pass2_fixed_bytes, per_worker_bytes) =
        pass2_memory_model(&schema, options.jobs, reader_footer_bytes);
    // A worker's companion ArrowWriter buffers its in-progress row group, at most ~8 bits a row.
    let per_worker_bytes =
        per_worker_bytes.saturating_add(options.qc.map_or(0, |qc| qc.rows_per_group));
    // Everything Pass 2 holds however many workers it runs: the AN/AC/AF accumulators, the shared
    // codec pool's in-flight blocks, and the process baseline.
    let reserved_bytes = pass2_fixed_bytes.saturating_add(pass2_baseline_bytes);
    let budget_bytes = memory_budget_bytes(options.mem_gbytes);
    if reserved_bytes >= budget_bytes {
        // `worker_count`'s floor would otherwise turn this into a silent one-worker run, which is
        // the shape most likely to OOM rather than the one least likely to.
        eprintln!(
            "warning: vcz: Pass 2 holds {:.1} GB outside its workers ({:.1} MB of AN/AC/AF for \
             {} variants, plus a {}-thread codec pool and the process baseline), already past \
             the {:.1} GB budget; the export runs on one worker and may exhaust it anyway -- \
             raise --mem-gbytes, or lower --jobs to narrow the pool",
            reserved_bytes as f64 / 1e9,
            pass2_baseline_bytes as f64 / 1e6,
            schema.variant_count,
            options.jobs.max(1),
            budget_bytes as f64 / 1e9,
        );
    }
    let (budget_workers, budget_bound) = worker_count(
        options.jobs,
        budget_bytes.saturating_sub(reserved_bytes),
        per_worker_bytes,
    );
    let mut workers = budget_workers;
    let row_group_rows = if whole_store {
        crate::decode::genotype_row_group_rows(input)?
    } else {
        Vec::new()
    };
    // Geometry CAPS the worker count; it must not collapse it to one. A worker owning fewer than
    // two row groups spends most of its span on the leading discard, but at 38 row groups and
    // --jobs 36 a collapse rule would silently run the whole export on a single reader.
    let geometry_cap = (row_group_rows.len() / 2).max(1);
    let geometry_capped = whole_store && workers > geometry_cap;
    if whole_store {
        workers = workers.min(geometry_cap);
    } else {
        if workers > 1 {
            eprintln!(
                "vcz: a region-filtered export cannot map chunks onto row groups; Pass 2 runs on \
                 1 worker instead of {workers}"
            );
        }
        workers = 1;
    }
    if budget_bound {
        eprintln!(
            "vcz: the {:.1} GB memory budget, less the {:.1} GB Pass 2 holds outside its workers \
             ({:.1} MB of AN/AC/AF plus a {}-thread codec pool), affords {budget_workers} Pass 2 \
             workers at {:.2} GB each ({:.2} GB of that in parsed Parquet footers), below the {} \
             --jobs asked for",
            budget_bytes as f64 / 1e9,
            reserved_bytes as f64 / 1e9,
            pass2_baseline_bytes as f64 / 1e6,
            options.jobs.max(1),
            per_worker_bytes as f64 / 1e9,
            with_memory_margin(held_footer_bytes(reader_footer_bytes)) as f64 / 1e9,
            options.jobs.max(1),
        );
    }
    if geometry_capped {
        eprintln!(
            "vcz: {} genotype row groups cap Pass 2 at {geometry_cap} workers, below the \
             {budget_workers} the budget and --jobs allowed",
            row_group_rows.len(),
        );
    }
    // A chunk range past the last chunk owns no row groups and is skipped, so without this a
    // 13-chunk store at --jobs 36 spawns 13 threads while the summary line -- which is how a gate
    // run attributes its measurement -- claims 36.
    workers = workers.min(chunk_count.max(1));

    // The codec pool stays, at the full --jobs width. One pool is SHARED by every worker rather
    // than one pool each, so its width is the TOTAL codec width: dividing it by the worker count
    // (which would be right only for per-worker pools) pinned it to a single thread whenever the
    // chunk count capped `workers` at `jobs`. MEASURED on t_base, `jobs - workers` vs full width:
    // --jobs 4 23.3s vs 15.7s, --jobs 8 21.3s vs 9.0s, --jobs 36 5.0s vs 4.9s.
    //
    // Full width does not oversubscribe, because a flushing worker is asleep: `install` injects
    // the job and parks the caller on a latch until it completes. It also CAPS in-flight codec
    // memory at `jobs` blocks no matter how many workers flush at once, which is why peak RSS
    // moved only 11.32 -> 11.90 GB across that --jobs 36 pair.
    let codec_threads = options.jobs.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(codec_threads)
        .build()
        .context("building the vcz codec thread pool")?;

    let context = Pass2Context {
        schema: &schema,
        specs: &specs,
        writer: &writer,
        pool: &pool,
        contig: options.contig,
        glnexus_af: options.glnexus_af,
        qc: options.qc,
    };

    let pass2 = if workers > 1 {
        run_sharded_pass2(
            &context,
            input,
            selection,
            &row_group_rows,
            &partition_chunks(chunk_count, workers),
        )
    } else {
        // Pass 2 chains the identical region list in the identical order, so its rows line up with
        // Pass 1's one for one. The `written == variant_count` check below proves it.
        let mut readers = Vec::with_capacity(regions.len());
        for (slice, filter) in regions {
            readers.push(match (slice, filter) {
                (Some(slice), Some(filter)) => {
                    PairedReader::open_filtered(input, *slice, *filter, CallFields::Liftover, selection)?
                }
                (None, None) => PairedReader::open_range(input, None, CallFields::Liftover, selection)?,
                _ => anyhow::bail!(
                    "a vcz region must carry both a slice and a filter, or neither"
                ),
            });
        }
        let qc_log = match &options.qc {
            Some(qc) => Some(QcLogWriter::create(
                qc.companion,
                options.contig,
                qc.thresholds,
                qc.rows_per_group,
            )?),
            None => None,
        };
        encode_variant_range(&context, readers, 0, 0, None, qc_log)
    };

    let finished = pass2.and_then(|output| {
        anyhow::ensure!(
            output.written == schema.variant_count,
            "genotype rows ({}) disagree with the sites pass ({}); the two passes applied \
             different filters",
            output.written,
            schema.variant_count,
        );
        write_allele_arrays(&writer, &an_spec, &ac_spec, &af_spec, &output.allele_number,
                            &output.allele_count, &output.allele_frequency)
    });
    if let (Err(_), Some(qc)) = (&finished, &options.qc) {
        // Pass 2 may already have finished the companion; a failed export must not leave one behind,
        // and a cleanup failure must not mask the export error.
        std::fs::remove_file(qc.companion).ok();
    }
    finished?;
    eprintln!(
        "vcz: {} variants x {} samples, {} arrays, chunks {}x{}, {} pass-2 workers x {} codec \
         threads, {:.2} GB written, {:.1}s wall",
        schema.variant_count,
        schema.sample_count,
        writer.array_count(),
        variants_chunk,
        samples_chunk,
        workers,
        codec_threads,
        writer.bytes_written() as f64 / 1e9,
        start.elapsed().as_secs_f64(),
    );
    Ok(())
}

/// Shapes for `variant_AN`/`variant_AC`/`variant_AF`, known from Pass 1 alone. Split out so their
/// metadata can be written before Pass 2 starts (spec section 3.2) while `write_allele_arrays`
/// fills in the values afterward.
fn allele_specs(schema: &VczSchema, clevel: i32) -> (ArraySpec, ArraySpec, ArraySpec) {
    let alt_alleles = schema.max_alleles.saturating_sub(1).max(1);
    let an = spec("variant_AN", vec![schema.variant_count], vec![schema.variants_chunk],
                  DType::Int32, &["variants"], clevel);
    let ac = spec("variant_AC", vec![schema.variant_count, alt_alleles],
                  vec![schema.variants_chunk, alt_alleles], DType::Int32,
                  &["variants", "alt_alleles"], clevel);
    let af = spec("variant_AF", vec![schema.variant_count, alt_alleles],
                  vec![schema.variants_chunk, alt_alleles], DType::Float32,
                  &["variants", "alt_alleles"], clevel);
    (an, ac, af)
}

fn write_allele_arrays(
    writer: &ZarrWriter,
    an_spec: &ArraySpec,
    ac_spec: &ArraySpec,
    af_spec: &ArraySpec,
    allele_number: &[i32],
    allele_count: &FlatRows<i32>,
    allele_frequency: &FlatRows<f32>,
) -> Result<()> {
    write_chunked(writer, an_spec, |cell, buffer| {
        let value = cell.and_then(|(row, _)| allele_number.get(row).copied()).unwrap_or(FILL);
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    write_chunked(writer, ac_spec, |cell, buffer| {
        let value = cell
            .and_then(|(row, column)| allele_count.get(row, column))
            .unwrap_or(FILL);
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;

    write_chunked(writer, af_spec, |cell, buffer| {
        // AN == 0 leaves AF undefined; recompute_allele_stats already yields NaN there, which
        // must land on the spec's float MISSING pattern rather than on FILL.
        let value = cell
            .and_then(|(row, column)| allele_frequency.get(row, column))
            .map(|value| if value.is_nan() { f32::from_bits(FLOAT_MISSING_BITS) } else { value })
            .unwrap_or_else(|| f32::from_bits(FLOAT_FILL_BITS));
        buffer.extend_from_slice(&value.to_le_bytes());
    })?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SiteMeta;
    use crate::decode::{absent_sidecar_row, sidecar_row_from};

    fn schema_for(variant_count: usize, sample_count: usize, max_alleles: usize) -> VczSchema {
        VczSchema {
            variant_count,
            sample_count,
            max_alleles,
            contig_length: 64_444_167,
            variants_chunk: 2,
            samples_chunk: 2,
            genotype_dtype: VczSchema::genotype_dtype_for(max_alleles),
        }
    }

    fn site_at(start: u64, reference: &str, alts: &[&str], monoallelic: bool) -> SiteMeta {
        SiteMeta {
            start,
            end: start + reference.len() as u64,
            ref_allele: reference.as_bytes().to_vec(),
            alt_alleles: alts.iter().map(|a| a.as_bytes().to_vec()).collect(),
            ac: alts.iter().enumerate().map(|(i, _)| i as u32 + 1).collect(),
            af: alts.iter().enumerate().map(|(i, _)| (i as f64 + 1.0) / 8.0).collect(),
            an: 8,
            monoallelic,
            qual: Some(30),
        }
    }

    #[test]
    fn chunk_ladder_shrinks_as_samples_grow() {
        assert_eq!(variants_chunk_default(5_000), 1000);
        assert_eq!(variants_chunk_default(25_000), 1000);
        assert_eq!(variants_chunk_default(80_000), 250);
        assert_eq!(variants_chunk_default(1), 1000);
    }

    #[test]
    fn chunk_ladder_bottoms_out_at_one_hundred() {
        // Past ~294k samples even the smallest rung exceeds the 2 GiB budget; the ladder is a
        // default, so it yields its floor and the caller warns rather than failing.
        assert_eq!(variants_chunk_default(290_000), 100);
        assert_eq!(variants_chunk_default(400_000), 100);
    }

    #[test]
    fn partition_covers_every_chunk_exactly_once_and_ascends() {
        for (chunks, workers) in [(142, 8), (142, 1), (7, 3), (1, 4), (100, 100)] {
            let ranges = partition_chunks(chunks, workers);
            let mut covered: Vec<usize> = ranges.iter().flat_map(|r| r.clone()).collect();
            covered.sort_unstable();
            assert_eq!(covered, (0..chunks).collect::<Vec<_>>(),
                       "chunks={chunks} workers={workers} must be a gap-free exact cover");
            let starts: Vec<usize> = ranges.iter().map(|r| r.start).collect();
            let mut sorted = starts.clone();
            sorted.sort_unstable();
            assert_eq!(starts, sorted, "ranges must ascend so output order is coordinate order");
        }
    }

    #[test]
    fn partition_with_more_workers_than_chunks_yields_empty_trailing_ranges() {
        let ranges = partition_chunks(2, 5);
        assert_eq!(ranges.len(), 5);
        assert!(ranges[2..].iter().all(|r| r.is_empty()), "trailing workers idle, not panicking");
    }

    #[test]
    fn partition_of_zero_chunks_is_all_empty() {
        assert!(partition_chunks(0, 4).iter().all(|r| r.is_empty()));
    }

    #[test]
    fn partition_sizes_differ_by_at_most_one() {
        let ranges = partition_chunks(142, 8);
        let sizes: Vec<usize> = ranges.iter().map(|r| r.len()).collect();
        let (min, max) = (sizes.iter().min().unwrap(), sizes.iter().max().unwrap());
        assert!(max - min <= 1, "balanced: {sizes:?}");
    }

    #[test]
    fn an_explicit_budget_wins_over_anything_inferred() {
        assert_eq!(resolve_budget(Some(16), Some("8589934592"), 128 << 30), 16 * 1024 * 1024 * 1024);
        assert_eq!(memory_budget_bytes(Some(16)), 16 * 1024 * 1024 * 1024);
    }

    #[test]
    fn a_cgroup_limit_below_host_ram_wins_over_host_ram() {
        // 8 GiB container on a 128 GiB host: 75% of the CONTAINER, not of the host.
        let budget = resolve_budget(None, Some("8589934592"), 128 << 30);
        assert_eq!(budget, (8u64 << 30) as usize * 3 / 4);
    }

    #[test]
    fn an_unlimited_or_absent_cgroup_falls_back_to_host_ram() {
        let expected = (128usize << 30) * 3 / 4;
        assert_eq!(resolve_budget(None, Some("max"), 128 << 30), expected);
        assert_eq!(resolve_budget(None, None, 128 << 30), expected);
        assert_eq!(resolve_budget(None, Some("not-a-number"), 128 << 30), expected);
        // A limit at or above host RAM means "unlimited" in practice.
        assert_eq!(resolve_budget(None, Some("137438953472"), 128 << 30), expected);
    }

    #[test]
    fn workers_are_capped_by_the_budget_and_report_it() {
        // 16 GiB budget, 5.9 GB per worker -> 2 workers, and the budget was the reason.
        let (workers, budget_bound) = worker_count(36, 16 << 30, 5_900_000_000);
        assert_eq!(workers, 2);
        assert!(budget_bound, "caller must be able to say WHY it capped");
    }

    #[test]
    fn jobs_caps_below_the_budget_without_claiming_the_budget_did() {
        let (workers, budget_bound) = worker_count(4, 512 << 30, 5_900_000_000);
        assert_eq!(workers, 4);
        assert!(!budget_bound);
    }

    #[test]
    fn a_budget_below_one_worker_still_yields_one() {
        // Never zero: one worker that may exceed the budget beats an export that cannot run.
        let (workers, budget_bound) = worker_count(8, 1 << 30, 5_900_000_000);
        assert_eq!(workers, 1);
        assert!(budget_bound);
    }

    #[test]
    fn the_pass2_baseline_charges_an_plus_two_ragged_arrays() {
        // 10 variants and 12 ALTs: AN is 10 i32, while AC and AF are each 11 offsets plus 12
        // values. They are charged separately because they keep separate offsets.
        assert_eq!(pass2_baseline_bytes(10, 12), 10 * 4 + 2 * (11 * 4 + 12 * 4));
        assert_eq!(pass2_baseline_bytes(0, 0), 8, "the lone leading offset, in AC and in AF");
    }

    #[test]
    fn reserving_the_baseline_costs_the_worker_it_would_have_overcommitted() {
        // 50M variants at the 1.1483 ALTs/variant measured on chr1.
        let baseline = pass2_baseline_bytes(50_000_000, 57_415_000);
        let per_worker = 4_800_000_000usize;
        // A budget holding 24 workers plus half a baseline: the half vanishes into the division
        // unless the baseline comes out first, and those 24 workers then leave the accumulators
        // nowhere to go.
        let budget = 24 * per_worker + baseline / 2;
        assert_eq!(worker_count(36, budget, per_worker).0, 24, "the unreserved overcommit");
        assert_eq!(worker_count(36, budget.saturating_sub(baseline), per_worker).0, 23);
    }

    /// Parquet's `memory_size()` for test_25k_liftover's three footers, as the footer probe read it.
    const FOOTER_ESTIMATE_25K: usize = 3_308_711;
    /// The same on the 81,134-sample chr21 store, whose 3,588 row groups make it 250x larger.
    const FOOTER_ESTIMATE_81K: usize = 827_021_973;

    fn schema_81k() -> VczSchema {
        VczSchema {
            variant_count: 8_553_086,
            sample_count: 81_134,
            max_alleles: 32,
            contig_length: 46_709_983,
            variants_chunk: 250,
            samples_chunk: 10_000,
            genotype_dtype: VczSchema::genotype_dtype_for(32),
        }
    }

    #[test]
    fn every_worker_is_charged_its_own_footers() {
        let schema = schema_81k();
        let (fixed_without, worker_without) = pass2_memory_model(&schema, 32, 0);
        let (fixed_with, worker_with) = pass2_memory_model(&schema, 32, FOOTER_ESTIMATE_81K);
        // Each worker parses and holds its own copy, so none of it may land in the shared term.
        assert_eq!(fixed_with, fixed_without);
        assert_eq!(
            worker_with - worker_without,
            with_memory_margin(held_footer_bytes(FOOTER_ESTIMATE_81K)),
        );
        assert!(worker_with - worker_without > 1_300_000_000, "~1.3 GB a worker at 81k");
    }

    #[test]
    fn the_81k_grant_leaves_headroom_over_the_measured_per_worker_floor() {
        // The shape that made the footer-blind model unsafe: 96 GiB of budget at --jobs 32 on the
        // real 81k store. It granted 32 workers whose buffers and footers ALONE -- a measured floor,
        // before any decode batch or fixed cost -- filled the budget.
        let schema = schema_81k();
        let budget = 96usize << 30;
        // The ALT total only moves the few-hundred-MB accumulator reserve; chr1's 1.1483/variant.
        let baseline = pass2_baseline_bytes(8_553_086, 9_821_690);
        let (fixed, per_worker) = pass2_memory_model(&schema, 32, FOOTER_ESTIMATE_81K);
        let (workers, _) = worker_count(32, budget.saturating_sub(fixed + baseline), per_worker);
        // Held per worker, measured: the resident buffer plus 1,067,729,920 B of footers. A quarter
        // of the budget is left for what that floor leaves out.
        let floor = workers * (schema.resident_buffer_bytes() + 1_067_729_920) + baseline;
        assert!(
            floor < budget / 4 * 3,
            "{workers} workers hold at least {floor} B against a {budget} B budget",
        );
    }

    /// test_25k_liftover at its defaults, the shape every figure in `PASS2_FIXED_BYTES`'s
    /// doc comment was measured on.
    fn schema_25k() -> VczSchema {
        VczSchema {
            variant_count: 141_873,
            sample_count: 25_000,
            max_alleles: 32,
            contig_length: 58_617_616,
            variants_chunk: 1000,
            samples_chunk: 10_000,
            genotype_dtype: VczSchema::genotype_dtype_for(32),
        }
    }

    #[test]
    fn the_resident_buffer_counts_the_sample_padding_chunk_buffer_bytes_does_not() {
        let mut schema = schema_25k();
        // 25,000 samples occupy three 10,000-sample blocks, so a worker allocates 30,000 slots.
        assert_eq!(schema.sample_chunks(), 3);
        assert_eq!(schema.resident_buffer_bytes(), schema.chunk_buffer_bytes() * 30 / 25);
        // 80,000 divides evenly and the two then agree. They disagree by 20% at 25k and by nothing
        // at 80k, which is why the per-worker ratio is calibrated against the resident figure: the
        // nominal one would carry that 20% into a sample count it does not apply to.
        schema.sample_count = 80_000;
        schema.variants_chunk = 250;
        assert_eq!(schema.sample_chunks(), 8);
        assert_eq!(schema.resident_buffer_bytes(), schema.chunk_buffer_bytes());
    }

    #[test]
    fn the_memory_model_bounds_every_measured_peak_from_above() {
        let schema = schema_25k();
        assert_eq!(schema.resident_buffer_bytes(), 2_190_000_000);
        assert_eq!(schema.codec_block_bytes(), 73_000_000);

        // (workers, --jobs, peak KiB as /usr/bin/time reports it): the 2026-09-11 --jobs sweep at
        // fixed W, its jobs-8 replicates averaged, and the 19-worker default-budget run -- all
        // whole-store 25k. The model takes the larger alpha and beta of two widths, so it must land
        // at or above every one of these, and within 15% or it wastes a 25k host covering an 81k one.
        let whole_store = [
            (8, 8, 28_117_024usize),
            (8, 12, 29_029_080),
            (8, 18, 30_342_704),
            (8, 24, 31_124_448),
            (8, 36, 31_830_060),
            (16, 16, 54_986_200),
            (16, 18, 55_367_836),
            (16, 24, 56_546_572),
            (16, 36, 57_333_360),
            (19, 36, 65_841_284),
        ];
        for (workers, jobs, peak_kib) in whole_store {
            let peak = peak_kib * 1024;
            let (fixed, per_worker) =
                pass2_memory_model_unguarded(&schema, jobs, FOOTER_ESTIMATE_25K);
            let predicted = fixed + per_worker * workers;
            assert!(
                predicted >= peak && predicted <= peak / 100 * 115,
                "W={workers} jobs={jobs}: predicted {predicted} B against a measured {peak} B",
            );
        }

        // Single-worker `--regions` exports from the 2026-09-12 chunk-size sweeps, the larger of any
        // replicates. A region export carries less fixed cost than the whole store, so the
        // whole-store form may over-charge one freely; charging LESS is what those sweeps hunted.
        let regions = [
            (schema_25k(), FOOTER_ESTIMATE_25K, 100, 1_904_476usize),
            (schema_25k(), FOOTER_ESTIMATE_25K, 250, 2_369_076),
            (schema_25k(), FOOTER_ESTIMATE_25K, 500, 3_097_868),
            (schema_25k(), FOOTER_ESTIMATE_25K, 1000, 4_962_536),
            (schema_81k(), FOOTER_ESTIMATE_81K, 100, 4_036_328),
            (schema_81k(), FOOTER_ESTIMATE_81K, 250, 5_294_404),
            (schema_81k(), FOOTER_ESTIMATE_81K, 500, 7_488_376),
            (schema_81k(), FOOTER_ESTIMATE_81K, 1000, 11_696_304),
        ];
        for (mut shape, footers, variants_chunk, peak_kib) in regions {
            shape.variants_chunk = variants_chunk;
            let (fixed, per_worker) = pass2_memory_model_unguarded(&shape, 8, footers);
            assert!(
                fixed + per_worker >= peak_kib * 1024,
                "{} samples at chunk {variants_chunk}: predicted {} B against a measured {} B",
                shape.sample_count,
                fixed + per_worker,
                peak_kib * 1024,
            );
        }
    }

    #[test]
    fn the_codec_pool_is_charged_once_rather_than_per_worker() {
        let schema = schema_25k();
        let (narrow, narrow_worker) = pass2_memory_model(&schema, 4, FOOTER_ESTIMATE_25K);
        let (wide, wide_worker) = pass2_memory_model(&schema, 36, FOOTER_ESTIMATE_25K);
        assert!(wide > narrow, "a wider pool holds more blocks in flight");
        // The whole correction: `--jobs` moves the SHARED term and must leave the per-worker term
        // alone. Folding the pool back into the per-worker charge is what over-provisioned 1.89x.
        assert_eq!(narrow_worker, wide_worker);
    }

    #[test]
    fn the_margin_charges_a_quarter_over_the_fit() {
        let schema = schema_25k();
        let (raw_fixed, raw_worker) = pass2_memory_model_unguarded(&schema, 36, FOOTER_ESTIMATE_25K);
        let (fixed, worker) = pass2_memory_model(&schema, 36, FOOTER_ESTIMATE_25K);
        assert_eq!(fixed, raw_fixed * 5 / 4);
        assert_eq!(worker, raw_worker * 5 / 4);
    }

    #[test]
    fn the_corrected_model_stops_the_budget_binding_the_25k_export() {
        let schema = schema_25k();
        // The default budget on the box the sweep ran on: 75% of 135 GB of host RAM.
        let budget = 101_200_000_000usize;
        let baseline = pass2_baseline_bytes(141_873, 163_000);
        let (fixed, per_worker) = pass2_memory_model(&schema, 36, FOOTER_ESTIMATE_25K);
        let (workers, budget_bound) =
            worker_count(36, budget.saturating_sub(fixed + baseline), per_worker);
        // The old ratio charged 6.02 GB a worker, stopped at 16, and those 16 measured 57.33 GB --
        // 43.9 GB of the budget never spent. Past 19 the 38 genotype row groups cap the export
        // instead, which is the cap that reflects the store rather than a mis-calibration.
        assert!(workers > 19, "the budget must stop being the binding cap at 25k, got {workers}");
        assert!(budget_bound, "36 --jobs still outruns what the budget affords");
    }

    #[test]
    fn total_alleles_counts_ref_and_alts_across_every_site() {
        let sites = vec![
            Ok(site_at(999, "A", &["T"], false)),
            Ok(site_at(1999, "CAG", &[], false)),
            Ok(site_at(2999, "G", &["A", "T", "C"], false)),
        ];
        let arrays = accumulate_sites(sites.into_iter(), 1000).unwrap();
        assert_eq!(arrays.alleles.total_alleles(), 2 + 1 + 4, "REF counts, ALT-less site included");
        assert_eq!(
            arrays.alleles.total_alleles() - arrays.position.len(),
            4,
            "less the site count is the ALT total Pass 2's AC and AF will hold",
        );
    }

    #[test]
    fn accumulate_records_positions_lengths_and_the_widest_site() {
        let sites = vec![
            Ok(site_at(999, "A", &["T"], false)),
            Ok(site_at(1999, "CAG", &["C"], true)),
            Ok(site_at(2999, "G", &["A", "T", "C"], false)),
        ];
        let arrays = accumulate_sites(sites.into_iter(), 1000).unwrap();
        assert_eq!(arrays.position, vec![1000, 2000, 3000], "0-based store, 1-based VCF-Zarr");
        assert_eq!(arrays.length, vec![1, 3, 1], "REF length, not the site span");
        assert_eq!(arrays.monoallelic, vec![false, true, false]);
        assert_eq!(arrays.max_alleles, 4, "REF plus the widest ALT list");
        assert_eq!(arrays.alleles.site(2), vec!["G", "A", "T", "C"]);
        assert_eq!(arrays.quality, vec![30.0, 30.0, 30.0]);
    }

    #[test]
    fn flat_alleles_round_trips_every_site_and_reads_empty_past_both_edges() {
        let sites = vec![
            Ok(site_at(999, "A", &["T"], false)),
            Ok(site_at(1999, "CAG", &[], false)),
            Ok(site_at(2999, "G", &["A", "T", "C"], false)),
        ];
        let arrays = accumulate_sites(sites.into_iter(), 1000).unwrap();
        assert_eq!(arrays.alleles.site(0), vec!["A", "T"]);
        assert_eq!(arrays.alleles.site(1), vec!["CAG"], "no ALT leaves REF alone");
        assert_eq!(arrays.alleles.site(2), vec!["G", "A", "T", "C"]);
        // `variant_allele` is rectangular out to max_alleles, so a read past a site's own allele
        // count has to come back empty rather than run on into the next site's REF.
        assert_eq!(arrays.alleles.get(0, 2), None, "past this site's alleles");
        assert_eq!(arrays.alleles.get(1, 1), None);
        assert_eq!(arrays.alleles.get(2, 4), None);
        assert_eq!(arrays.alleles.get(3, 0), None, "past the last site");
    }

    #[test]
    fn flat_alleles_converts_non_utf8_bytes_lossily() {
        let mut site = site_at(999, "A", &["T"], false);
        site.alt_alleles = vec![vec![0xFF]];
        let arrays = accumulate_sites(vec![Ok(site)].into_iter(), 1000).unwrap();
        assert_eq!(
            arrays.alleles.site(0),
            vec!["A", "\u{FFFD}"],
            "the nested form went through from_utf8_lossy too; the arena must not diverge",
        );
    }

    #[test]
    fn flat_rows_appends_with_rebased_offsets() {
        let mut first = FlatRows::with_capacity(2);
        first.push_row([1i32, 2]).unwrap();
        first.push_row(std::iter::empty()).unwrap();
        let mut second = FlatRows::with_capacity(1);
        second.push_row([7i32]).unwrap();
        first.append(second).unwrap();

        assert_eq!(first.get(0, 0), Some(1));
        assert_eq!(first.get(0, 1), Some(2));
        assert_eq!(first.get(0, 2), None, "past this row");
        assert_eq!(first.get(1, 0), None, "an empty row reads as fill at every column");
        assert_eq!(first.get(2, 0), Some(7), "the appended row, rebased past the first two");
        assert_eq!(first.get(3, 0), None, "past the last row");
    }

    /// `end` is independent of the REF string so a site's span and its REF length genuinely
    /// differ — `site_at` cannot express that, which is what let a span-vs-REF-length bug hide.
    fn site_spanning(start: u64, end: u64, reference: &str, alts: &[&str]) -> SiteMeta {
        SiteMeta { end, ..site_at(start, reference, alts, false) }
    }

    #[test]
    fn variant_length_is_ref_length_even_when_the_site_span_is_wider() {
        // start 33_000, end 33_010 => span 10, but REF "CAG" is 3. A span-derived length gives 10.
        let arrays = accumulate_sites(
            vec![Ok(site_spanning(33_000, 33_010, "CAG", &["C"]))].into_iter(),
            1000,
        )
        .unwrap();
        assert_eq!(arrays.length, vec![3], "REF byte length, never end - start");
        // region_index max end is POS + REF length - 1 = 33_001 + 3 - 1, not the site's end.
        assert_eq!(arrays.region_index[0][4], 33_003);
    }

    #[test]
    fn absent_qual_becomes_the_float_missing_sentinel() {
        let mut site = site_at(999, "A", &["T"], false);
        site.qual = None;
        let arrays = accumulate_sites(vec![Ok(site)].into_iter(), 1000).unwrap();
        assert_eq!(arrays.quality[0].to_bits(), 0x7F80_0001);
    }

    #[test]
    fn region_index_has_one_row_per_chunk_with_its_position_bounds() {
        // chunk size 2 over 3 sites: chunk 0 holds sites 0-1, chunk 1 holds site 2.
        let sites = vec![
            Ok(site_at(999, "A", &["T"], false)),
            Ok(site_at(1999, "CAG", &["C"], false)),
            Ok(site_at(2999, "G", &["A"], false)),
        ];
        let arrays = accumulate_sites(sites.into_iter(), 2).unwrap();
        assert_eq!(arrays.region_index.len(), 2);
        // [chunk, contig, first POS, last POS, max end, count]
        assert_eq!(arrays.region_index[0], [0, 0, 1000, 2000, 2002, 2]);
        assert_eq!(arrays.region_index[1], [1, 0, 3000, 3000, 3000, 1]);
        assert_eq!(arrays.max_end, 3000);
    }

    #[test]
    fn an_empty_site_stream_yields_no_chunks() {
        let arrays = accumulate_sites(std::iter::empty(), 1000).unwrap();
        assert!(arrays.region_index.is_empty());
        assert_eq!(arrays.max_alleles, 0);
    }

    #[test]
    fn a_site_error_propagates() {
        let sites = vec![Ok(site_at(999, "A", &["T"], false)), Err(anyhow::anyhow!("boom"))];
        assert!(accumulate_sites(sites.into_iter(), 1000).is_err());
    }

    /// AD and PL for a site with REF + 2 ALTs, as a one-sample sidecar row. PL is in VCF genotype
    /// order: (0,0) (0,1) (1,1) (0,2) (1,2) (2,2).
    fn sidecar_with(
        ad: Option<Vec<Option<i32>>>,
        pl: Option<Vec<Option<i32>>>,
    ) -> SidecarRow {
        sidecar_row_from(&[(ad, pl, Some(vec![Some(1), Some(2), Some(3), Some(4)]))])
    }

    /// The values `call_with` used to carry inside its `Call`, unchanged.
    fn three_allele_sidecar() -> SidecarRow {
        sidecar_with(
            Some(vec![Some(10), Some(5), Some(3)]),
            Some(vec![Some(0), Some(30), Some(60), Some(45), Some(70), Some(90)]),
        )
    }

    /// `derive_local_alleles` over the single sample of `three_allele_sidecar`.
    fn local_alleles_for(gt: (Option<u8>, Option<u8>), allele_count: usize) -> Result<LocalAlleles> {
        derive_local_alleles(&three_allele_sidecar(), 0, gt, allele_count)
    }

    #[test]
    fn hom_ref_keeps_only_the_reference() {
        let local = local_alleles_for((Some(0), Some(0)), 3).unwrap();
        assert_eq!(local.laa, [-2, -2]);
        assert_eq!(local.lad, [10, -2, -2]);
        assert_eq!(local.lpl, [0, -2, -2, -2, -2, -2]);
    }

    #[test]
    fn het_keeps_reference_and_one_alt() {
        let local = local_alleles_for((Some(0), Some(1)), 3).unwrap();
        assert_eq!(local.laa, [1, -2]);
        assert_eq!(local.lad, [10, 5, -2]);
        assert_eq!(local.lpl, [0, 30, 60, -2, -2, -2]);
    }

    // This is the only case in the suite where the local list is [0, 2] (REF plus a single
    // ALT that is not index 1): weakening or deleting it would let four independent mutation
    // classes through undetected at once — global-instead-of-local LPL slot indices,
    // local-instead-of-global PL lookup, REF dropped from the local list, and a dedup that
    // also removes non-duplicate entries. `a_three_allele_local_list_maps_slots_3_to_5_…`
    // covers some of the same ground for a 3-entry list, which is why this one still matters
    // even though it isn't the only non-identity case in the file.
    #[test]
    fn hom_alt_keeps_reference_depth_and_all_three_likelihoods() {
        // The deliberate divergence from bio2zarr 0.2.1, which drops AD[0] here.
        let local = local_alleles_for((Some(2), Some(2)), 3).unwrap();
        assert_eq!(local.laa, [2, -2]);
        assert_eq!(local.lad, [10, 3, -2], "REF depth survives a hom-alt call");
        assert_eq!(local.lpl, [0, 45, 90, -2, -2, -2], "PL(0/0), PL(0/2), PL(2/2)");
    }

    #[test]
    fn het_alt_fills_every_local_slot() {
        let local = local_alleles_for((Some(1), Some(2)), 3).unwrap();
        assert_eq!(local.laa, [1, 2]);
        assert_eq!(local.lad, [10, 5, 3]);
        assert_eq!(local.lpl, [0, 30, 60, 45, 70, 90]);
    }

    #[test]
    fn descending_gt_still_yields_an_ascending_local_list() {
        let descending = local_alleles_for((Some(2), Some(1)), 3).unwrap();
        let ascending = local_alleles_for((Some(1), Some(2)), 3).unwrap();
        // A literal assertion on one arm, not just symmetry between the two: a bug that
        // corrupts both invocations identically would otherwise pass this test undetected.
        assert_eq!(descending.laa, [1, 2]);
        assert_eq!(descending.laa, ascending.laa);
        assert_eq!(descending.lad, ascending.lad);
        assert_eq!(descending.lpl, ascending.lpl);
    }

    #[test]
    fn half_call_matches_the_het_of_its_called_allele() {
        let half = local_alleles_for((Some(1), None), 3).unwrap();
        assert_eq!(half.laa, [1, -2]);
        assert_eq!(half.lad, [10, 5, -2]);
        assert_eq!(half.lpl, [0, 30, 60, -2, -2, -2]);
    }

    #[test]
    fn fully_missing_gt_keeps_reference_depth_and_the_hom_ref_likelihood() {
        let missing = local_alleles_for((None, None), 3).unwrap();
        assert_eq!(missing.laa, [-2, -2]);
        assert_eq!(missing.lad, [10, -2, -2]);
        assert_eq!(missing.lpl, [0, -2, -2, -2, -2, -2]);
    }

    #[test]
    fn absent_ad_and_pl_become_missing_not_fill() {
        let sidecar = sidecar_with(None, None);
        let local = derive_local_alleles(&sidecar, 0, (Some(0), Some(1)), 3).unwrap();
        assert_eq!(local.lad, [-1, -1, -2], "-1 is missing; -2 means 'not a local allele'");
        assert_eq!(local.lpl, [-1, -1, -1, -2, -2, -2]);
    }

    #[test]
    fn an_absent_slot_within_ad_or_pl_is_missing() {
        let sidecar = sidecar_with(
            Some(vec![Some(10), None, Some(3)]),
            Some(vec![Some(0), None, Some(60), Some(45), Some(70), Some(90)]),
        );
        let local = derive_local_alleles(&sidecar, 0, (Some(0), Some(1)), 3).unwrap();
        assert_eq!(local.lad, [10, -1, -2]);
        assert_eq!(local.lpl, [0, -1, 60, -2, -2, -2]);
    }

    #[test]
    fn a_short_ad_or_pl_vector_is_missing_not_a_panic() {
        let sidecar = sidecar_with(Some(vec![Some(10)]), Some(vec![Some(0)]));
        let local = derive_local_alleles(&sidecar, 0, (Some(1), Some(2)), 3).unwrap();
        assert_eq!(local.lad, [10, -1, -1]);
        assert_eq!(local.lpl, [0, -1, -1, -1, -1, -1]);
    }

    #[test]
    fn a_gt_allele_beyond_the_sites_alleles_is_an_error() {
        let error = local_alleles_for((Some(0), Some(7)), 3).unwrap_err();
        assert!(error.to_string().contains('7'), "the message names the offending index");
    }

    #[test]
    fn a_gt_allele_equal_to_the_allele_count_is_an_error() {
        local_alleles_for((Some(0), Some(3)), 3).unwrap_err();
    }

    #[test]
    fn a_biallelic_site_still_fills_the_wider_local_arrays() {
        let sidecar = sidecar_with(
            Some(vec![Some(9), Some(4)]),
            Some(vec![Some(0), Some(20), Some(40)]),
        );
        let local = derive_local_alleles(&sidecar, 0, (Some(0), Some(1)), 2).unwrap();
        assert_eq!(local.laa, [1, -2]);
        assert_eq!(local.lad, [9, 4, -2]);
        assert_eq!(local.lpl, [0, 20, 40, -2, -2, -2]);
    }

    #[test]
    fn a_three_allele_local_list_maps_slots_3_to_5_through_global_indices() {
        let sidecar = sidecar_row_from(&[(
            Some(vec![Some(10), Some(5), Some(3), Some(7)]),
            Some((0..10).map(|value| Some(value * 10)).collect()),
            None,
        )]);
        let local = derive_local_alleles(&sidecar, 0, (Some(1), Some(3)), 4).unwrap();
        assert_eq!(local.laa, [1, 3]);
        assert_eq!(local.lad, [10, 5, 7]);
        // local slots 0..5 <- global (0,0)=0 (0,1)=1 (1,1)=2 (0,3)=6 (1,3)=7 (3,3)=9
        assert_eq!(local.lpl, [0, 10, 20, 60, 70, 90]);
    }

    #[test]
    fn call_specs_carry_the_local_allele_widths() {
        let specs = CallSpecs::new(&schema_for(3, 4, 4), 7);
        assert_eq!(specs.genotype.shape, vec![3, 4, 2]);
        assert_eq!(specs.laa.shape, vec![3, 4, 2]);
        assert_eq!(specs.lad.shape, vec![3, 4, 3]);
        assert_eq!(specs.lpl.shape, vec![3, 4, 6], "6, not 528 — see spec section 5");
        assert_eq!(specs.sb.shape, vec![3, 4, 4]);
        assert_eq!(specs.rnc.dtype, DType::Char);
        assert_eq!(specs.dp.dtype, DType::Int32, "Call.dp is u16; 65535 exceeds i2");
        assert_eq!(specs.gq.dtype, DType::Int16, "Call.gq is u8; 255 exceeds i1");
        // The trailing dimension is never chunked.
        assert_eq!(specs.lpl.chunks, vec![2, 2, 6]);
    }

    #[test]
    fn genotype_dtype_widens_only_past_128_alleles() {
        assert_eq!(VczSchema::genotype_dtype_for(32), DType::Int8);
        assert_eq!(VczSchema::genotype_dtype_for(128), DType::Int8);
        assert_eq!(VczSchema::genotype_dtype_for(129), DType::Int16);
    }

    #[test]
    fn site_arrays_are_written_with_the_faithful_all_false_pass_column() {
        let dir = tempfile::tempdir().unwrap();
        let store = LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        let sites = vec![
            Ok(site_at(999, "A", &["T"], false)),
            Ok(site_at(1999, "CAG", &["C"], true)),
            Ok(site_at(2999, "G", &["A", "T", "C"], false)),
        ];
        let arrays = accumulate_sites(sites.into_iter(), 2).unwrap();
        let schema = schema_for(3, 2, arrays.max_alleles);
        write_site_arrays(&writer, &schema, &arrays, "chr19", &["s0".into(), "s1".into()], 7)
            .unwrap();
        for key in [
            "variant_contig/.zarray", "variant_position/0", "variant_allele/0.0",
            "variant_id/0", "variant_id_mask/0", "variant_quality/0", "variant_filter/0.0",
            "variant_length/0", "region_index/0.0", "contig_id/0", "contig_length/0",
            "filter_id/0", "filter_description/0", "sample_id/0",
        ] {
            assert!(store.exists(key).unwrap(), "missing {key}");
        }
        // AC/AF/AN are call-derived and must NOT appear yet.
        assert!(!store.exists("variant_AC/.zarray").unwrap());
        assert!(!store.exists("variant_AF/.zarray").unwrap());
        assert!(!store.exists("variant_AN/.zarray").unwrap());

        // variant_filter is [3,2] in [2,2] chunks, bool (1 byte, no shuffle filter). Chunk "0.0"
        // holds sites 0-1 in C order: [site0.PASS, site0.MONO, site1.PASS, site1.MONO].
        let raw = std::fs::read(dir.path().join("variant_filter").join("0.0")).unwrap();
        let filter_bytes = zstd::bulk::decompress(&raw, 64).unwrap();
        assert_eq!(
            filter_bytes,
            vec![0u8, 0, 0, 1],
            "PASS is false for every site; only site 1 is monoallelic"
        );

        // variant_allele is [3,4] in [2,4] chunks, vlen-utf8 framed then zstd.
        let raw = std::fs::read(dir.path().join("variant_allele").join("0.0")).unwrap();
        let alleles = parse_vlen_utf8(&zstd::bulk::decompress(&raw, 4096).unwrap());
        assert_eq!(
            alleles,
            ["A", "T", "", "", "CAG", "C", "", ""],
            "unused allele slots pad with the EMPTY string; a \".\" pad would be emitted \
             downstream as a literal ALT allele"
        );
    }

    /// numcodecs VLenUTF8: u32 count, then per value a u32 byte length and its UTF-8 bytes.
    fn parse_vlen_utf8(bytes: &[u8]) -> Vec<String> {
        let mut values = Vec::new();
        let count = u32::from_le_bytes(bytes[0..4].try_into().unwrap()) as usize;
        let mut offset = 4;
        for _ in 0..count {
            let length = u32::from_le_bytes(bytes[offset..offset + 4].try_into().unwrap()) as usize;
            offset += 4;
            values.push(String::from_utf8(bytes[offset..offset + length].to_vec()).unwrap());
            offset += length;
        }
        values
    }

    fn filled_chunk() -> (VczSchema, CallSpecs, ChunkBuffers) {
        // 3 variants, 4 samples, chunked 2 x 2 => 2 variant chunks x 2 sample chunks.
        let schema = schema_for(3, 4, 3);
        let specs = CallSpecs::new(&schema, 7);
        let buffers = ChunkBuffers::new(&schema, &specs);
        (schema, specs, buffers)
    }

    #[test]
    fn a_reset_buffer_is_entirely_fill() {
        let (_schema, specs, mut buffers) = filled_chunk();
        buffers.reset();
        // call_LPL is i4 with width 6; every element of every block -- both sample chunks, not
        // just block 0 -- must be -2.
        for block_index in [0, 1] {
            let block = buffers.block_bytes(&specs, "call_LPL", block_index).unwrap();
            assert_eq!(block.len(), 2 * 2 * 6 * 4);
            for element in block.chunks_exact(4) {
                assert_eq!(i32::from_le_bytes(element.try_into().unwrap()), -2);
            }
        }
    }

    #[test]
    fn fill_row_places_each_sample_in_its_own_sample_chunk() {
        let (_schema, specs, mut buffers) = filled_chunk();
        buffers.reset();
        let calls: Vec<Call> = (0..4)
            .map(|sample| Call {
                gt: (Some(0), Some(if sample % 2 == 0 { 0 } else { 1 })),
                dp: Some(10 + sample as u16),
                gq: Some(40),
                rnc: ('.', '.'),
            })
            .collect();
        let sidecar = sidecar_row_from(
            &(0..4)
                .map(|_| {
                    (
                        Some(vec![Some(9), Some(4), Some(0)]),
                        Some(vec![Some(0), Some(20), Some(40), Some(60), Some(70), Some(80)]),
                        Some(vec![Some(1), Some(2), Some(3), Some(4)]),
                    )
                })
                .collect::<Vec<_>>(),
        );
        buffers.fill_row(0, &calls, &sidecar, 3, &[]).unwrap();

        // DP is i4, shape (2 variants, 2 samples) per block. Sample 2 lives at index 0 of
        // sample chunk 1, not at index 2 of a single flat block.
        let first = buffers.block_bytes(&specs, "call_DP", 0).unwrap();
        let second = buffers.block_bytes(&specs, "call_DP", 1).unwrap();
        let read = |block: &[u8], index: usize| {
            i32::from_le_bytes(block[index * 4..index * 4 + 4].try_into().unwrap())
        };
        assert_eq!(read(first, 0), 10);
        assert_eq!(read(first, 1), 11);
        assert_eq!(read(second, 0), 12);
        assert_eq!(read(second, 1), 13);
        // Row 1 of the chunk was never filled, so it is still fill.
        assert_eq!(read(first, 2), -2);
    }

    #[test]
    fn missing_dp_and_gq_are_missing_not_fill() {
        let (schema, specs, mut buffers) = filled_chunk();
        buffers.reset();
        // fill_row now requires exactly `sample_count` calls (item 3's `==` tightening), so pad
        // with copies; only sample 0's slot is asserted below.
        let calls = vec![
            Call {
                gt: (None, None),
                dp: None,
                gq: None,
                rnc: ('U', 'U'),
            };
            schema.sample_count
        ];
        buffers.fill_row(0, &calls, &absent_sidecar_row(), 3, &[]).unwrap();
        let dp = buffers.block_bytes(&specs, "call_DP", 0).unwrap();
        assert_eq!(i32::from_le_bytes(dp[0..4].try_into().unwrap()), -1);
        let gq = buffers.block_bytes(&specs, "call_GQ", 0).unwrap();
        assert_eq!(i16::from_le_bytes(gq[0..2].try_into().unwrap()), -1);
        let genotype = buffers.block_bytes(&specs, "call_genotype", 0).unwrap();
        assert_eq!(genotype[0] as i8, -1, "an uncalled slot is missing");
        let mask = buffers.block_bytes(&specs, "call_genotype_mask", 0).unwrap();
        assert_eq!(mask[0], 1, "the mask is true where the allele is negative");
    }

    #[test]
    fn rnc_characters_are_stored_as_ucs4_code_points() {
        let (schema, specs, mut buffers) = filled_chunk();
        buffers.reset();
        // fill_row now requires exactly `sample_count` calls (item 3's `==` tightening), so pad
        // with copies; only sample 0's slot is asserted below.
        let calls = vec![
            Call {
                gt: (Some(0), Some(0)), dp: Some(1), gq: Some(1), rnc: ('P', 'L'),
            };
            schema.sample_count
        ];
        buffers.fill_row(0, &calls, &absent_sidecar_row(), 3, &[]).unwrap();
        let rnc = buffers.block_bytes(&specs, "call_RNC", 0).unwrap();
        assert_eq!(u32::from_le_bytes(rnc[0..4].try_into().unwrap()), 'P' as u32);
        assert_eq!(u32::from_le_bytes(rnc[4..8].try_into().unwrap()), 'L' as u32);
    }

    #[test]
    fn fill_row_rejects_more_calls_than_the_schema_has_samples() {
        let (_schema, _specs, mut buffers) = filled_chunk();
        buffers.reset();
        let call = Call {
            gt: (Some(0), Some(0)), dp: None, gq: None, rnc: ('.', '.'),
        };
        let too_many = vec![call; 5];
        assert!(buffers.fill_row(0, &too_many, &absent_sidecar_row(), 3, &[]).is_err());
    }

    #[test]
    fn fill_row_rejects_a_sidecar_that_is_short_of_the_calls() {
        // `derive_local_alleles` and the SB loop index the sidecar by each call's position, so a
        // short row fills LAD/LPL/SB with MISSING for the samples past its end instead of failing.
        // The vcz gate cannot catch that: it compares against a BCF export from the same build.
        let (schema, _specs, mut buffers) = filled_chunk();
        buffers.reset();
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(9), gq: Some(20), rnc: ('.', '.') };
            schema.sample_count
        ];
        let short = sidecar_row_from(&[(Some(vec![Some(9), Some(4), Some(0)]), None, None)]);
        let error = buffers.fill_row(0, &calls, &short, 3, &[]).unwrap_err();
        assert!(
            error.to_string().contains("AD"),
            "the message must name the offending field: {error}"
        );

        // A wholly absent row is not a misalignment.
        buffers
            .fill_row(0, &calls, &absent_sidecar_row(), 3, &[])
            .expect("an absent sidecar is not a misalignment");
    }

    #[test]
    fn write_blocks_emits_one_object_per_array_and_sample_chunk() {
        let dir = tempfile::tempdir().unwrap();
        let store = LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        let (_schema, specs, mut buffers) = filled_chunk();
        buffers.reset();
        for spec in specs.all() {
            writer.write_array_metadata(spec).unwrap();
        }
        buffers.write_blocks(&writer, &specs, 1).unwrap();
        assert!(store.exists("call_LPL/1.0.0").unwrap());
        assert!(store.exists("call_LPL/1.1.0").unwrap());
        assert!(store.exists("call_genotype_phased/1.1").unwrap(), "a rank-2 array key");
        assert_eq!(store.list("").unwrap().iter().filter(|k| k.contains("/1.")).count(), 20);
    }

    /// Test-only inverse of `glnexus_zarr::shuffle`, mirroring the one in `glnexus-zarr`'s own
    /// test module (private there, so it is re-derived here rather than imported).
    fn unshuffle(source: &[u8], element_size: usize) -> Vec<u8> {
        if element_size <= 1 || !source.len().is_multiple_of(element_size) {
            return source.to_vec();
        }
        let count = source.len() / element_size;
        let mut out = vec![0u8; source.len()];
        for byte_index in 0..element_size {
            let offset = byte_index * count;
            for element in 0..count {
                out[element * element_size + byte_index] = source[offset + element];
            }
        }
        out
    }

    /// Pins the chunk-flush boundary: moving the flush after `fill_row` (rather than before)
    /// still passes every other test in this file — every key appears, no error fires, counts
    /// match — with only the CONTENTS silently wrong, landing in the wrong chunk. Drives
    /// `ChunkBuffers`/`write_blocks` directly rather than through a Parquet fixture; the point is
    /// to pin chunk placement, not to exercise the reader.
    #[test]
    fn write_blocks_pins_each_variant_to_its_own_variant_chunk() {
        let dir = tempfile::tempdir().unwrap();
        let store = LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        // 3 variants, 4 samples, chunked 2 x 2: chunk 0 holds variants 0-1, chunk 1 holds
        // variant 2 alone (row 1 of chunk 1 is never filled).
        let (schema, specs, mut buffers) = filled_chunk();
        for spec in specs.all() {
            writer.write_array_metadata(spec).unwrap();
        }

        let call_with_gq = |gq: u8| Call {
            gt: (Some(0), Some(0)), dp: None, gq: Some(gq), rnc: ('.', '.'),
        };

        buffers.reset();
        let mut current_chunk = 0usize;
        for variant in 0..schema.variant_count {
            let chunk = variant / schema.variants_chunk;
            if chunk != current_chunk {
                buffers.write_blocks(&writer, &specs, current_chunk).unwrap();
                buffers.reset();
                current_chunk = chunk;
            }
            let gq_base = (variant as u8 + 1) * 10;
            let calls: Vec<Call> =
                (0..schema.sample_count).map(|sample| call_with_gq(gq_base + sample as u8)).collect();
            buffers.fill_row(variant % schema.variants_chunk, &calls, &absent_sidecar_row(), 3, &[]).unwrap();
        }
        buffers.write_blocks(&writer, &specs, current_chunk).unwrap();

        // call_GQ is Int16 rank-2: a chunk is a flat (variants_chunk x samples_chunk) i16 array,
        // byte-shuffled then zstd'd.
        let read_gq_chunk = |key: &str| -> Vec<i16> {
            let raw = std::fs::read(dir.path().join("call_GQ").join(key)).unwrap();
            let element_size = 2;
            let expected = schema.variants_chunk * schema.samples_chunk * element_size;
            let decompressed = zstd::bulk::decompress(&raw, expected).unwrap();
            unshuffle(&decompressed, element_size)
                .chunks_exact(element_size)
                .map(|bytes| i16::from_le_bytes(bytes.try_into().unwrap()))
                .collect()
        };

        // Sample block 0.0 = samples 0-1. Row order is (variant-row-in-chunk, sample-in-block).
        let chunk0 = read_gq_chunk("0.0");
        assert_eq!(chunk0, vec![10, 11, 20, 21], "chunk 0 holds variants 0 and 1, not variant 2");

        let chunk1 = read_gq_chunk("1.0");
        assert_eq!(chunk1[0..2], [30, 31], "variant 2's values are in row 0 of chunk 1");
        assert_eq!(chunk1[2..4], [-2, -2], "row 1 of chunk 1 was never filled, so it stays FILL");
    }

    // 447.94s of the crate's ~7.6-minute test run, against every other test here at sub-second.
    // scripts/validate_vcz_5k.sh already runs the same export in release and checks it per-cell
    // against a BCF export of the same store, a strictly stronger check than this test's key-count
    // arithmetic. Run this one explicitly (`cargo test -p glnexus-export zarr_export -- --ignored
    // end_to_end_over_the_5k_store`) when touching the array set or chunk layout.
    #[test]
    #[ignore]
    fn end_to_end_over_the_5k_store() {
        // t_base, not test_5k: only t_base and t_shard carry format_fields.parquet, and without
        // it every LAD and LPL value is MISSING and the local-allele path is never exercised.
        let input = std::path::Path::new("../../t_base");
        if !input.join("format_fields.parquet").exists() {
            eprintln!("skipping: {} has no liftover sidecar", input.display());
            return;
        }
        let names = crate::read_sample_names(&StoreDir::local(input)).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let store = LocalStore::new(dir.path().to_path_buf());
        write_vcz(
            &store,
            &StoreDir::local(input),
            &[(None, None)],
            None,
            VczOptions {
                contig: "chr19",
                sample_names: &names,
                glnexus_af: false,
                variants_chunk: Some(1000),
                samples_chunk: Some(1000),
                clevel: 7,
                jobs: 2,
                contig_length: None,
                mem_gbytes: None,
                qc: None,
            },
        )
        .unwrap();
        for key in [".zgroup", ".zattrs", "call_genotype/.zarray", "call_LPL/0.0.0",
                    "variant_AC/.zarray", "variant_AN/0", "variant_AF/0.0"] {
            assert!(store.exists(key).unwrap(), "missing {key}");
        }

        // Full key-count check: 10 call arrays x (variant-chunks x sample-chunks + 2 metadata) +
        // 14 site-derived arrays (8 chunked over variants alone: variant-chunks + 2 metadata
        // each; 6 single-chunk: 1 chunk + 2 metadata each) + 3 allele arrays x (variant-chunks +
        // 2 metadata) + 2 root keys. t_base is 12,724 sites / 5,000 samples / 31 ALTs at its
        // widest site (`duckdb -c "SELECT count(*), max(len(alt_alleles)) FROM
        // 't_base/unified_sites.parquet'"`, `sample_map.parquet`), so at the 1000x1000 chunking
        // this test requests: variant chunks = ceil(12724/1000) = 13, sample chunks =
        // ceil(5000/1000) = 5.
        let variant_chunks = 13;
        let sample_chunks = 5;
        let call_arrays = 10 * (variant_chunks * sample_chunks + 2);
        let variant_chunked_site_arrays = 8 * (variant_chunks + 2);
        let single_chunk_site_arrays = 6 * 3;
        let allele_arrays = 3 * (variant_chunks + 2);
        let root_keys = 2;
        let expected_keys = call_arrays + variant_chunked_site_arrays + single_chunk_site_arrays
            + allele_arrays + root_keys;
        assert_eq!(store.list("").unwrap().len(), expected_keys);

        // variant_AC's trailing dimension name is load-bearing, not cosmetic: the reference
        // reader (vcztools) derives VCF Number purely from this name, with no fallback.
        let ac_zarray: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(dir.path().join("variant_AC").join(".zarray")).unwrap(),
        )
        .unwrap();
        assert_eq!(ac_zarray["dtype"], "<i4");

        let ac_zattrs: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(dir.path().join("variant_AC").join(".zattrs")).unwrap(),
        )
        .unwrap();
        assert_eq!(
            ac_zattrs["_ARRAY_DIMENSIONS"].as_array().and_then(|dims| dims.last()),
            Some(&serde_json::json!("alt_alleles")),
        );
    }

    #[test]
    fn vcz_rejects_a_missing_liftover_flag() {
        let message = validate_vcz_flags(false, None, &std::path::PathBuf::from("out.vcz"), 7, false)
            .unwrap_err()
            .to_string();
        assert!(message.contains("--liftover-fields"), "got: {message}");
    }

    #[test]
    fn vcz_rejects_sharding() {
        let message =
            validate_vcz_flags(true, Some((0, 4)), &std::path::PathBuf::from("out.vcz"), 7, false)
                .unwrap_err()
                .to_string();
        assert!(message.contains("shard"), "got: {message}");
    }

    #[test]
    fn vcz_rejects_an_out_of_range_clevel() {
        let dir = tempfile::tempdir().unwrap();
        for bad in [0, 23] {
            let message = validate_vcz_flags(true, None, dir.path(), bad, false).unwrap_err().to_string();
            assert!(message.contains("--zarr-clevel"), "got: {message}");
        }
    }

    #[test]
    fn vcz_rejects_a_non_empty_existing_store() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join(".zgroup"), b"{}").unwrap();
        assert!(validate_vcz_flags(true, None, dir.path(), 7, false).is_err());
    }

    #[test]
    fn vcz_accepts_an_absent_or_empty_output_path() {
        let dir = tempfile::tempdir().unwrap();
        assert!(validate_vcz_flags(true, None, dir.path(), 7, false).is_ok());
        assert!(validate_vcz_flags(true, None, &dir.path().join("new.vcz"), 7, false).is_ok());
    }

    #[test]
    fn a_later_worker_range_asks_for_pruned_row_groups() {
        // 6 row groups of 700 rows = 4,200 sites, chunked 1,000 at a time: 5 chunks, and no
        // worker boundary that lands on a row-group boundary.
        let row_group_rows = vec![700usize; 6];
        let ranges = partition_chunks(5, 2);
        assert_eq!(ranges, vec![0..3, 3..5]);

        let span = worker_span(&row_group_rows, &ranges[1], 1000, 4200)
            .expect("a non-empty chunk range maps onto row groups");
        // The point of the whole task: the second worker must be handed a span that SKIPS the
        // first worker's row groups. A `None` range (or a span starting at 0) would have it
        // decode the store from the top and throw the result away. `row_group_range` is the
        // argument `open_worker_reader` passes to `open_range` verbatim, so asserting it is
        // `Some` here asserts that pruning is REQUESTED and not merely available.
        let (first, count) = span.row_group_range.expect("the worker must request pruning");
        assert!(first > 0, "worker starting at chunk 3 must skip row groups, got {first}");
        assert!(
            count < row_group_rows.len(),
            "the span must prune: {count} of {} row groups",
            row_group_rows.len()
        );
        assert_eq!(
            (span.row_group_range, span.leading_rows_to_discard, span.site_count),
            (Some((4, 2)), 200, 1200)
        );
        assert!(
            span.leading_rows_to_discard < row_group_rows[first],
            "the leading discard is bounded by one row group"
        );

        let span = worker_span(&row_group_rows, &ranges[0], 1000, 4200)
            .expect("the first chunk range maps onto row groups");
        assert_eq!(
            (span.row_group_range, span.leading_rows_to_discard, span.site_count),
            (Some((0, 5)), 0, 3000)
        );

        assert!(
            worker_span(&row_group_rows, &(5..5), 1000, 4200).is_none(),
            "an empty chunk range owns no row groups"
        );
    }

    // The static assertion above pins what `worker_span` produces; this one pins what the reader
    // built from it actually reads. If `open_worker_reader` ever regressed to handing `open_range`
    // a `None` row-group range, the export would still be byte-correct and only a timing run would
    // notice -- so the check is that a later worker's reader does NOT start at the store's first
    // site.
    #[test]
    fn a_worker_reader_starts_past_the_row_groups_it_does_not_own() {
        let input = std::path::Path::new("../../t_base");
        // `open_worker_reader` opens the paired reader with liftover on, so the sidecar has to be
        // there as well as the genotype matrix.
        if !input.join("format_fields.parquet").exists() {
            eprintln!("skipping: {} has no liftover sidecar", input.display());
            return;
        }
        let row_group_rows = crate::decode::genotype_row_group_rows(&StoreDir::local(input)).unwrap();
        let variant_count: usize = row_group_rows.iter().sum();
        let variants_chunk = variant_count / 4;
        assert!(variants_chunk > 0 && row_group_rows.len() > 4, "t_base is too small to shard");

        let span = worker_span(&row_group_rows, &(2..3), variants_chunk, variant_count)
            .expect("the third chunk of four maps onto row groups");
        let mut worker = open_worker_reader(&StoreDir::local(input), &span, None).unwrap();
        let (worker_site, _) = worker.next_site().expect("the worker owns sites").unwrap();

        let mut whole = PairedReader::open_range(&StoreDir::local(input), None, CallFields::Liftover, None).unwrap();
        let (first_site, _) = whole.next_site().expect("the store has sites").unwrap();

        assert_ne!(
            worker_site.start, first_site.start,
            "the worker's reader started at the store's first site, so its span was not applied"
        );
    }

    // Two whole-store exports of t_base, so it is `#[ignore]`d exactly like
    // `end_to_end_over_the_5k_store` above. `scripts/validate_vcz_5k.sh`'s `diff -r` is the
    // release-mode counterpart of this check.
    #[test]
    #[ignore = "two whole-store exports; run explicitly with -- --ignored"]
    fn sharded_and_single_worker_stores_are_byte_identical() {
        let input = std::path::Path::new("../../t_base");
        if !input.join("format_fields.parquet").exists() {
            eprintln!("skipping: {} has no liftover sidecar", input.display());
            return;
        }
        let names = crate::read_sample_names(&StoreDir::local(input)).unwrap();
        let one = tempfile::tempdir().unwrap();
        let many = tempfile::tempdir().unwrap();
        for (dir, jobs) in [(&one, 1usize), (&many, 4usize)] {
            let store = LocalStore::new(dir.path().to_path_buf());
            write_vcz(
                &store,
                &StoreDir::local(input),
                &[(None, None)],
                None,
                VczOptions {
                    contig: "chr19",
                    sample_names: &names,
                    glnexus_af: false,
                    // Both legs go through variants_chunk_default: pinning an explicit size here
                    // would make the worker-independence assertion below trivially true.
                    variants_chunk: None,
                    samples_chunk: None,
                    clevel: 7,
                    jobs,
                    contig_length: None,
                    mem_gbytes: Some(64),
                    qc: None,
                },
            )
            .unwrap();
        }
        let mut one_keys = LocalStore::new(one.path().to_path_buf()).list("").unwrap();
        let mut many_keys = LocalStore::new(many.path().to_path_buf()).list("").unwrap();
        one_keys.sort();
        many_keys.sort();
        assert!(!one_keys.is_empty());
        assert_eq!(one_keys, many_keys, "the sharded run must write the same key SET");
        for key in &one_keys {
            let a = std::fs::read(one.path().join(key)).unwrap();
            let b = std::fs::read(many.path().join(key)).unwrap();
            assert_eq!(a, b, "{key} differs between --jobs 1 and --jobs 4");
        }
        // Chunk shape is part of the store's on-disk contract: it must come from the sample count
        // alone, never from how many workers happened to run.
        let zarray = std::fs::read_to_string(one.path().join("call_genotype/.zarray")).unwrap();
        let parsed: serde_json::Value = serde_json::from_str(&zarray).unwrap();
        assert_eq!(
            parsed["chunks"][0].as_u64().unwrap() as usize,
            variants_chunk_default(names.len()),
            "chunk shape must equal the sample-count-derived default"
        );
    }

    #[test]
    fn fill_row_keeps_local_alleles_of_a_masked_call() {
        let het = Call { gt: (Some(0), Some(1)), dp: Some(5), gq: Some(40), rnc: ('.', '.') };
        let sidecar = sidecar_row_from(&vec![(Some(vec![Some(7), Some(3)]), None, None); 4]);
        let (_schema, specs, mut unmasked) = filled_chunk();
        unmasked.reset();
        unmasked.fill_row(0, &vec![het.clone(); 4], &sidecar, 2, &[]).unwrap();

        let (_schema, _specs, mut masked) = filled_chunk();
        masked.reset();
        let mut calls = vec![het.clone(); 4];
        calls[0].gt = (None, None);
        let cells = [MaskedCell { position: 0, gt_before: het.gt, fail_dp: true, fail_gq: false }];
        masked.fill_row(0, &calls, &sidecar, 2, &cells).unwrap();

        let genotype = masked.block_bytes(&specs, "call_genotype", 0).unwrap();
        assert_eq!([genotype[0] as i8, genotype[1] as i8], [-1, -1], "the masked genotype is stored");
        let laa = masked.block_bytes(&specs, "call_LAA", 0).unwrap();
        assert_eq!([laa[0] as i8, laa[1] as i8], [1, -2]);
        let lad = masked.block_bytes(&specs, "call_LAD", 0).unwrap();
        let lad: Vec<i32> =
            lad[..12].as_chunks::<4>().0.iter().map(|bytes| i32::from_le_bytes(*bytes)).collect();
        assert_eq!(lad, [7, 3, -2]);
        for name in ["call_LAA", "call_LAD", "call_LPL"] {
            for block in [0, 1] {
                assert_eq!(
                    masked.block_bytes(&specs, name, block),
                    unmasked.block_bytes(&specs, name, block),
                    "{name} block {block}: a masked call keeps the local alleles of its original genotype"
                );
            }
        }
    }

    #[test]
    fn vcz_qc_rejects_s3_output() {
        let message = validate_vcz_flags(true, None, Path::new("s3://bucket/x.vcz"), 7, true)
            .unwrap_err()
            .to_string();
        assert!(message.contains("--enable-qc"), "got: {message}");
    }

    /// Every companion row as one batch, so a comparison covers all columns whatever the row-group layout.
    fn read_companion(path: &Path) -> arrow::record_batch::RecordBatch {
        let file = std::fs::File::open(path).unwrap();
        let builder = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let schema = builder.schema().clone();
        let batches: Vec<_> = builder.build().unwrap().map(|batch| batch.unwrap()).collect();
        arrow::compute::concat_batches(&schema, &batches).unwrap()
    }

    /// The first `count` elements of chunk `key`, which `write_blocks` shuffles and zstd-compresses.
    fn read_chunk_prefix(store: &Path, key: &str, element_size: usize, chunk_elements: usize, count: usize) -> Vec<i32> {
        let raw = std::fs::read(store.join(key)).unwrap();
        let decompressed = zstd::bulk::decompress(&raw, chunk_elements * element_size).unwrap();
        unshuffle(&decompressed, element_size)
            .chunks_exact(element_size)
            .take(count)
            .map(|bytes| match element_size {
                1 => i32::from(bytes[0] as i8),
                _ => i32::from_le_bytes(bytes.try_into().unwrap()),
            })
            .collect()
    }

    #[test]
    fn vcz_qc_records_thresholds_in_root_attrs() {
        let input = tempfile::tempdir().unwrap();
        crate::tests::write_liftover_fixture(input.path());
        let names = crate::read_sample_names(&StoreDir::local(input.path())).unwrap();
        let sample_ids = crate::read_sample_indices(&StoreDir::local(input.path())).unwrap();
        let output = tempfile::tempdir().unwrap();
        let companion = output.path().join("qc.vcz.qc.parquet");
        // The fixture's cells all carry DP 10, so a minimum of 11 masks every one of them.
        let thresholds = QcThresholds { min_dp: 11, min_gq: 20 };
        let export = |name: &str, qc: Option<VczQc<'_>>| {
            let store_path = output.path().join(name);
            write_vcz(
                &LocalStore::new(store_path.clone()),
                &StoreDir::local(input.path()),
                &[(None, None)],
                None,
                VczOptions {
                    contig: "chr22",
                    sample_names: &names,
                    glnexus_af: false,
                    variants_chunk: None,
                    samples_chunk: None,
                    clevel: 7,
                    jobs: 1,
                    contig_length: None,
                    mem_gbytes: None,
                    qc,
                },
            )
            .unwrap();
            store_path
        };
        let masked = export(
            "qc.vcz",
            Some(VczQc { thresholds, sample_ids: &sample_ids, companion: &companion, rows_per_group: 1_048_576 }),
        );
        let plain = export("plain.vcz", None);
        let meta_information = |store: &Path| {
            let text = std::fs::read_to_string(store.join(".zattrs")).unwrap();
            serde_json::from_str::<serde_json::Value>(&text).unwrap()["vcf_meta_information"].clone()
        };
        assert_eq!(
            meta_information(&masked),
            serde_json::json!([["fileformat", "VCFv4.3"], ["varoco_exportQC", "min_dp=11,min_gq=20"]])
        );
        assert_eq!(meta_information(&plain), serde_json::json!([["fileformat", "VCFv4.3"]]));

        assert_eq!(read_companion(&companion).num_rows(), 4);
        assert!(!output.path().join("plain.vcz.qc.parquet").exists(), "no companion without QC");
        // 2 variants x 2 samples x 2 alleles, inside a default-sized chunk.
        let variants_chunk = variants_chunk_default(names.len());
        let genotype_elements = variants_chunk * names.len() * 2;
        assert_eq!(read_chunk_prefix(&masked, "call_genotype/0.0.0", 1, genotype_elements, 8), [-1; 8]);
        assert_eq!(read_chunk_prefix(&plain, "call_genotype/0.0.0", 1, genotype_elements, 8), [0; 8]);
        assert_eq!(read_chunk_prefix(&masked, "variant_AN/0", 4, variants_chunk, 2), [0, 0]);
        assert_eq!(read_chunk_prefix(&plain, "variant_AN/0", 4, variants_chunk, 2), [4, 4]);
    }

    // Two whole-store exports of t_base, so it is `#[ignore]`d like the byte-identity test above.
    #[test]
    #[ignore = "two whole-store exports; run explicitly with -- --ignored"]
    fn vcz_qc_companion_is_worker_count_invariant() {
        let input = std::path::Path::new("../../t_base");
        if !input.join("format_fields.parquet").exists() {
            eprintln!("skipping: {} has no liftover sidecar", input.display());
            return;
        }
        // Not a multiple of t_base's 4-row row groups, so a later worker starts mid row group and
        // must discard rows its predecessor owns -- exactly the rows it must neither mask nor log.
        let variants_chunk = 999;
        let jobs = 4;
        let row_group_rows = crate::decode::genotype_row_group_rows(&StoreDir::local(input)).unwrap();
        let variant_count: usize = row_group_rows.iter().sum();
        let spans: Vec<WorkerSpan> = partition_chunks(variant_count.div_ceil(variants_chunk), jobs)
            .iter()
            .filter_map(|range| worker_span(&row_group_rows, range, variants_chunk, variant_count))
            .collect();
        assert!(
            spans.len() >= 2 && spans.iter().any(|span| span.leading_rows_to_discard > 0),
            "the fixture must give a sharded run a worker with a leading discard"
        );

        let names = crate::read_sample_names(&StoreDir::local(input)).unwrap();
        let sample_ids = crate::read_sample_indices(&StoreDir::local(input)).unwrap();
        let one = tempfile::tempdir().unwrap();
        let many = tempfile::tempdir().unwrap();
        for (dir, jobs) in [(&one, 1usize), (&many, jobs)] {
            let companion = dir.path().join("store.vcz.qc.parquet");
            write_vcz(
                &LocalStore::new(dir.path().join("store.vcz")),
                &StoreDir::local(input),
                &[(None, None)],
                None,
                VczOptions {
                    contig: "chr19",
                    sample_names: &names,
                    glnexus_af: false,
                    variants_chunk: Some(variants_chunk),
                    samples_chunk: None,
                    clevel: 7,
                    jobs,
                    contig_length: None,
                    mem_gbytes: Some(64),
                    qc: Some(VczQc {
                        thresholds: QcThresholds::default(),
                        sample_ids: &sample_ids,
                        companion: &companion,
                        rows_per_group: 1_048_576,
                    }),
                },
            )
            .unwrap();
        }

        let serial = read_companion(&one.path().join("store.vcz.qc.parquet"));
        assert!(serial.num_rows() > 0, "the default thresholds mask cells on t_base");
        assert_eq!(
            read_companion(&many.path().join("store.vcz.qc.parquet")),
            serial,
            "a sharded run must log every masked cell exactly once, in site order"
        );
        let mut leftovers: Vec<String> = std::fs::read_dir(many.path())
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        leftovers.sort();
        assert_eq!(leftovers, ["store.vcz", "store.vcz.qc.parquet"], "the companion parts are cleaned up");

        let one_store = one.path().join("store.vcz");
        let many_store = many.path().join("store.vcz");
        let mut keys = LocalStore::new(one_store.clone()).list("").unwrap();
        let mut many_keys = LocalStore::new(many_store.clone()).list("").unwrap();
        keys.sort();
        many_keys.sort();
        assert_eq!(keys, many_keys);
        assert!(keys.iter().any(|key| key.starts_with("call_genotype/")));
        for key in &keys {
            assert_eq!(
                std::fs::read(one_store.join(key)).unwrap(),
                std::fs::read(many_store.join(key)).unwrap(),
                "{key} differs between one worker and several under --enable-qc"
            );
        }
    }
}
