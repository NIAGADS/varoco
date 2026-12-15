//! Streaming discovery pipeline for memory-efficient processing.
//!
//! Unlike the standard `DiscoveryPipeline`, this version streams genotype
//! observations directly to Parquet during discovery. This enables processing
//! of massive cohorts (50k-100k samples) without running out of memory.
//!
//! # Memory Usage
//!
//! Standard pipeline: O(samples × alleles) - catastrophic for large cohorts
//! Streaming pipeline: O(threads + unique_alleles) - manageable
//!
//! # Architecture
//!
//! ```text
//! For each region:
//!   For every sample, in one par_iter (rayon bounds in-flight work to the
//!   pool size — deliberately NOT chunked; see process_region_streaming):
//!     ├── Read gVCF records (parallel)
//!     ├── Stream observations to Parquet (shared writer slots, one file each)
//!     ├── Aggregate statistics in LightweightAlleleMap (parallel)
//!     └── Stream ref coverage (thread-local collectors -> per-sample files)
//!   Unify alleles from LightweightAlleleMap
//! ```
//!
//! # Parallel Writes
//!
//! Observations go to a fixed set of writer slots (`--threads` of them), each its own file:
//! - observations_0000.parquet, observations_0001.parquet, ...
//! - A read thread takes its slot's lock once per sample; with the read pool oversubscribed
//!   past `--threads`, a few threads share a slot. Sized this way on purpose — the file count,
//!   not the read concurrency, is what Phase P pays for (see `WriterSlots`).
//! - DataFusion queries all files as one table

use crate::export::{write_discovered_alleles_tsv, write_unification_map_tsv, UnificationMapEntry};
use crate::lightweight_allele_map::LightweightAlleleMap;
use crate::unifier::Unifier;
use anyhow::{Context, Result};
use glnexus_core::config::UnifierConfig;
use glnexus_core::region::{Region, RegionSet};
use glnexus_core::types::{DiscoveryStats, UnifiedSite};
use glnexus_storage::{
    ParallelWriterPool, ProgressTracker, RefCoverageInterval, SparseObservation, ThreadLocalWriter,
    // Per-sample coverage types (no merge needed)
    CoverageCollector, CoverageCollectorPool,
    PerSampleCoverageInterval as CoverageInterval,
};
use glnexus_vcf::{calculate_aq, determine_zygosity, extract_allele_info, extract_ref_block_info, IndexedVcfReader, VcfReaderPool, VcfRecord};
use rayon::prelude::*;
use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::Instant;
use tracing::{debug, error, info};

// Coverage collectors stay thread-local: they buffer into PER-SAMPLE files, so their count
// never affects how many files downstream reads.
thread_local! {
    static THREAD_COVERAGE_COLLECTOR: RefCell<Option<CoverageCollector>> = const { RefCell::new(None) };
}

/// Observation writers, indexed by `rayon::current_thread_index() % len`.
///
/// Deliberately sized to `--threads`, NOT to the (possibly oversubscribed) ingest read pool.
/// The file count is what Phase P pays for: it partitions every `observations_*.parquet`
/// independently and emits one shard per (file × bucket), and its worker count is fd-bound at
/// `MAX_OPEN_BUCKETS / num_buckets` rather than scaling with the files. Measured at 80k: a
/// 512-thread read pool writing 512 files made Phase P 4.4x slower (21s -> 92s across 88
/// buckets) for byte-identical data, versus 128 files.
///
/// Slots are shared, so writers can no longer be thread-local — several read threads may map to
/// one slot and would otherwise open the same `observations_NNNN.parquet` concurrently. Each
/// thread takes its slot's lock once per sample for a buffered append (an occasional row-group
/// flush), which is negligible against the ~1s S3 round-trip that produced the batch.
type WriterSlots = Vec<std::sync::Mutex<Option<ThreadLocalWriter>>>;

/// Result of the streaming discovery pipeline
#[derive(Debug)]
pub struct StreamingDiscoveryResult {
    /// Unified sites (without sample genotypes - those are in Parquet)
    pub sites: Vec<UnifiedSite>,
    /// Statistics about the discovery process
    pub stats: DiscoveryStats,
    /// Output directory containing Parquet files
    pub output_dir: PathBuf,
    /// Glob pattern for observation files (observations_*.parquet)
    pub observations_glob: PathBuf,
    /// Glob pattern for ref coverage files (ref_coverage_*.parquet)
    /// Only populated if use_binary_coverage is false.
    pub ref_coverage_glob: Option<PathBuf>,
    /// Directory containing binary coverage files (coverage_chr*.bin)
    /// Only populated if use_binary_coverage is true.
    pub binary_coverage_dir: Option<PathBuf>,
    /// Total observations written
    pub total_observations: u64,
    /// Total ref intervals written
    pub total_ref_intervals: u64,
    /// Processing time in seconds
    pub elapsed_seconds: f64,
    /// Sample names read from each gVCF's own header (column 10), indexed by `sample_idx`
    /// (== the gvcf-list path index). Empty only when the BED yielded no regions.
    pub sample_names: Vec<Arc<str>>,
}

/// Configuration for streaming discovery
#[derive(Debug, Clone)]
pub struct StreamingConfig {
    /// ZSTD compression level (1-22, default 3)
    pub zstd_level: i32,
    /// Observations to buffer before writing (default 100k)
    pub buffer_size: usize,
    /// Use memory-mapped binary format for ref_coverage instead of Parquet.
    /// Benefits:
    /// - 50% smaller files (RLE encoding)
    /// - Instant load (memory-mapped, no materialization)
    /// - O(log n) queries (binary search vs full scan)
    pub use_binary_coverage: bool,
    /// Export discovered alleles to TSV for debugging (CLI-compatible format)
    pub export_discovered_alleles: bool,
    /// How many `observations_*.parquet` files discovery writes. Deliberately NOT the read
    /// concurrency: this is the count Phase P pays for, since it partitions every observations
    /// file independently and emits one shard per (file × bucket). Set it from `--threads`.
    pub writer_slots: usize,
    /// Extra bases read on each side of a region's window (the halo). Widens the gVCF query ONLY;
    /// ownership still comes from the window itself, so halo sites are dropped by
    /// `retain_owned_sites`. See `--region-read-pad`.
    pub region_read_pad: u64,
}

impl Default for StreamingConfig {
    fn default() -> Self {
        Self {
            zstd_level: 3,
            buffer_size: 100_000,
            use_binary_coverage: true, // Default to binary format
            export_discovered_alleles: false, // Off by default
            writer_slots: 0, // 0 => fall back to the current pool's thread count
            region_read_pad: 0, // no halo: correct for any single-region run
        }
    }
}

/// Streaming discovery pipeline for memory-efficient processing.
///
/// This pipeline streams genotype observations to Parquet during discovery,
/// allowing processing of arbitrarily large cohorts.
pub struct StreamingDiscoveryPipeline {
    /// VCF reader pool
    reader_pool: VcfReaderPool,
    /// Regions to process
    regions: RegionSet,
    /// Unifier configuration
    unifier_config: UnifierConfig,
    /// Streaming configuration
    streaming_config: StreamingConfig,
    /// Output directory for Parquet files
    output_dir: PathBuf,
}

impl StreamingDiscoveryPipeline {
    /// Create a new streaming discovery pipeline.
    pub fn new(
        vcf_paths: Vec<String>,
        regions: RegionSet,
        unifier_config: UnifierConfig,
        streaming_config: StreamingConfig,
        output_dir: impl AsRef<Path>,
    ) -> Self {
        Self {
            reader_pool: VcfReaderPool::new(vcf_paths),
            regions,
            unifier_config,
            streaming_config,
            output_dir: output_dir.as_ref().to_path_buf(),
        }
    }

    /// Run the streaming discovery pipeline.
    ///
    /// 1. Verify all indexes exist
    /// 2. Process samples in parallel batches
    /// 3. Stream observations to Parquet (parallel per-thread writers)
    /// 4. Aggregate statistics in LightweightAlleleMap
    /// 5. Unify and filter alleles
    pub fn run(&mut self) -> Result<StreamingDiscoveryResult> {
        let start = Instant::now();
        let total_samples = self.reader_pool.sample_count() as u64;

        info!(
            "Starting STREAMING discovery pipeline for {} samples, {} regions",
            total_samples,
            self.regions.regions.len()
        );
        info!(
            "Streaming config: zstd_level={}, buffer_size={}, binary_coverage={}",
            self.streaming_config.zstd_level,
            self.streaming_config.buffer_size,
            self.streaming_config.use_binary_coverage
        );

        // Step 1: Verify indexes
        self.reader_pool.verify_indexes()?;

        // Step 2: Create parallel writer pool and progress tracker
        let writer_pool = Arc::new(ParallelWriterPool::new(
            &self.output_dir,
            self.streaming_config.zstd_level,
            self.streaming_config.buffer_size,
        ));
        let progress = Arc::new(ProgressTracker::new(
            total_samples * self.regions.regions.len() as u64,
        ));

        // 0 => this pool's thread count (the historical one-file-per-thread behaviour).
        let slot_count = match self.streaming_config.writer_slots {
            0 => rayon::current_num_threads().max(1),
            n => n,
        };
        let writer_slots: Arc<WriterSlots> =
            Arc::new((0..slot_count).map(|_| std::sync::Mutex::new(None)).collect());
        info!(
            "Observation writers: {} slots (read concurrency {} shares them; slot count drives Phase P file count)",
            slot_count,
            rayon::current_num_threads(),
        );

        // Step 3b: Create coverage pool for per-sample binary writes (if enabled)
        // Uses per-sample files - no merge step needed!
        let coverage_pool = if self.streaming_config.use_binary_coverage {
            let coverage_dir = self.output_dir.join("coverage");
            Some(Arc::new(CoverageCollectorPool::new(&coverage_dir)?))
        } else {
            None
        };

        // Step 4: Process all regions
        let mut all_sites = Vec::new();
        let mut total_stats = DiscoveryStats::default();
        let mut sample_names: Vec<Arc<str>> = Vec::new();
        // Coverage is written directly to per-sample files (no merge needed)

        for (region_idx, region) in self.regions.regions.iter().enumerate() {
            info!(
                "Processing region {}/{}: {}",
                region_idx + 1,
                self.regions.regions.len(),
                region.to_region_string()
            );

            let (sites, stats, region_sample_names) = self.process_region_streaming(
                region,
                &writer_pool,
                &writer_slots,
                &progress,
                coverage_pool.as_ref(),
            )?;
            all_sites.extend(sites);
            total_stats.merge(&stats);
            // Every region reads every sample's header, so each pass yields the same vector;
            // keep the first and let later regions confirm rather than overwrite.
            if sample_names.is_empty() {
                sample_names = region_sample_names;
            } else if sample_names != region_sample_names {
                anyhow::bail!(
                    "region {} reported different sample names than the first region; the \
                     gvcf-list must resolve to the same samples in the same order for every region",
                    region.to_region_string()
                );
            }
        }

        // Report final progress
        progress.report_final();
        writer_pool.log_summary();

        // Step 5: Finalize coverage collectors (flush buffered intervals to per-sample files)
        let (ref_coverage_glob, binary_coverage_dir, total_ref_intervals) =
            if let Some(ref coverage_pool) = coverage_pool {
                // Finalize all thread-local coverage collectors
                info!("Finalizing coverage collectors via rayon::broadcast...");
                let pool_ref = Arc::clone(coverage_pool);
                // A collector still holds up to `flush_threshold` unwritten intervals, so a
                // failed finish drops real coverage while the run reports success — the
                // genotyper then ref-fills those (sample, site) cells as no-coverage, which
                // is indistinguishable from real no-calls. Mirrors the observation-writer
                // finalize policy below: collect per-thread failures and fail the region.
                let finalize_errors: Vec<String> = rayon::broadcast(move |ctx| {
                    let thread_idx = ctx.index();
                    THREAD_COVERAGE_COLLECTOR.with(|c| {
                        let Some(collector) = c.borrow_mut().take() else {
                            debug!("Thread {} had no coverage collector", thread_idx);
                            return None;
                        };
                        let buffer_size = collector.buffer_size();
                        debug!("Thread {} finalizing collector with {} intervals", thread_idx, buffer_size);
                        match collector.finish() {
                            Ok(count) => {
                                debug!("Thread {} wrote {} intervals", thread_idx, count);
                                pool_ref.record_written(count);
                                None
                            }
                            Err(e) => Some(format!("thread {thread_idx}: {e:#}")),
                        }
                    })
                })
                .into_iter()
                .flatten()
                .collect();
                if !finalize_errors.is_empty() {
                    for failure in &finalize_errors {
                        error!("Failed to finalize coverage collector: {}", failure);
                    }
                    anyhow::bail!(
                        "{} coverage collector(s) failed to finalize; per-sample coverage \
                         would be incomplete and genotyping would silently ref-fill the \
                         missing cells as no-coverage: {}",
                        finalize_errors.len(),
                        finalize_errors[0]
                    );
                }

                let total_intervals = coverage_pool.total_intervals();
                let binary_dir = coverage_pool.output_dir().to_path_buf();

                info!(
                    "Wrote {} ref coverage intervals to per-sample files in {}",
                    total_intervals,
                    binary_dir.display()
                );

                (None, Some(binary_dir), total_intervals)
            } else {
                (
                    Some(writer_pool.ref_coverage_glob()),
                    None,
                    writer_pool.total_ref_intervals(),
                )
            };

        let elapsed = start.elapsed().as_secs_f64();
        total_stats.total_time = elapsed;

        info!(
            "Streaming discovery complete: {} sites in {:.2}s",
            total_stats.sites_unified, elapsed
        );

        Ok(StreamingDiscoveryResult {
            sites: all_sites,
            stats: total_stats,
            output_dir: self.output_dir.clone(),
            observations_glob: writer_pool.observations_glob(),
            ref_coverage_glob,
            binary_coverage_dir,
            total_observations: writer_pool.total_observations(),
            total_ref_intervals,
            elapsed_seconds: elapsed,
            sample_names,
        })
    }

    /// Process a single region with true streaming - no in-memory coverage accumulation.
    ///
    /// When `coverage_pool` is Some, coverage is written directly to per-sample binary files
    /// during parallel processing. This eliminates both O(samples × intervals) memory usage
    /// AND the slow merge step.
    fn process_region_streaming(
        &self,
        region: &Region,
        writer_pool: &Arc<ParallelWriterPool>,
        writer_slots: &Arc<WriterSlots>,
        progress: &Arc<ProgressTracker>,
        coverage_pool: Option<&Arc<CoverageCollectorPool>>,
    ) -> Result<(Vec<UnifiedSite>, DiscoveryStats, Vec<Arc<str>>)> {
        let allele_map = Arc::new(LightweightAlleleMap::with_capacity(100_000));
        // chrom_to_id is built from the BED, so a miss here is an internal inconsistency,
        // not user error. Fail loud: silently defaulting to 0 would misfile this region's
        // coverage/observations under chrom_id 0, i.e. merged into another contig's data.
        let chrom_id = self
            .regions
            .chrom_to_id
            .get(&region.chrom)
            .copied()
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "region contig {:?} is missing from the RegionSet contig map",
                    region.chrom
                )
            })?;
        // Counters for this region
        let obs_count = Arc::new(AtomicU64::new(0));
        let ref_count = Arc::new(AtomicU64::new(0));

        let paths = self.reader_pool.paths();
        let read_start = Instant::now();

        // ONE continuous par_iter over every sample — deliberately NOT chunked. rayon already
        // bounds in-flight work to the pool's thread count, so chunking never bounded memory;
        // it only (a) capped concurrent sample reads at the chunk size and (b) imposed a
        // barrier per chunk, where the whole pool waits on that chunk's slowest S3 read. At
        // 80k samples the old 100-sample chunk meant 800 sequential waves and <=100 reads in
        // flight no matter how many threads existed, which is why raising the thread count
        // moved ingest throughput not at all (measured: 128 vs 256 threads, both ~2.2M
        // variants/s at ~30% CPU). Barrier cost scales as (samples/chunk_size) * straggler,
        // so the only safe chunk size is "all of them". Concurrency is tuned with --threads.
        // Halo (--region-read-pad): read wider than we own. This ONLY widens the per-sample gVCF
        // query; `region` still governs ownership below, so the halo's own sites are dropped by
        // retain_owned_sites and no duplicate reaches COLLECT. The extra records are those ENDING
        // before the window start (the ones an overlap query misses); they cannot overlap a site
        // this region owns, so they contribute no observations to owned sites and cannot change
        // their genotypes — they only restore the allele context unification needs at a boundary.
        let read_region = if self.streaming_config.region_read_pad > 0 {
            Region::new(
                region.chrom.clone(),
                region.start.saturating_sub(self.streaming_config.region_read_pad),
                region.end.saturating_add(self.streaming_config.region_read_pad),
            )
        } else {
            region.clone()
        };

        // rayon's indexed `map(..).collect::<Vec<_>>()` preserves input order, so slot i of
        // this vector is path i — which is what makes the returned names 1:1 with sample_idx
        // (`sample_idx = path_idx`) without a separate lookup.
        let read_results: Vec<Result<Arc<str>, String>> = paths
            .par_iter()
            .enumerate()
            .map(|(path_idx, path)| {
                let result = self.process_single_sample_streaming(
                    path,
                    path_idx as u32,
                    &read_region,
                    chrom_id,
                    &allele_map,
                    writer_pool,
                    writer_slots,
                    progress,
                    &obs_count,
                    &ref_count,
                    coverage_pool,
                );

                match result {
                    Ok(sample_name) => Ok(sample_name),
                    // `{:#}` prints anyhow's full cause chain, not just the
                    // outermost "Failed to open …" context — otherwise the
                    // real reason (e.g. "no .csi/.tbi index", or a transient
                    // "…(after 5 attempts)") is dropped and the abort is a
                    // useless tautology.
                    Err(e) => Err(format!("{}: {:#}", path.display(), e)),
                }
            })
            .collect();

        let read_errors: Vec<&String> = read_results.iter().filter_map(|r| r.as_ref().err()).collect();

        let vcf_read_time = read_start.elapsed().as_secs_f64();

        // Strict-abort: a joint callset must never silently omit a sample. A
        // sample that fails to read here — after remote-read retries are
        // exhausted, or a local file is missing/corrupt — would zero that
        // sample's genotypes for the whole region, which downstream is
        // indistinguishable from real no-calls (this is exactly how a single
        // transient S3 body-streaming error silently dropped one sample to
        // 100% no-call on the chr22 4021-run). Fail loudly instead of
        // warn-and-continue, mirroring the finalize-error policy below.
        if !read_errors.is_empty() {
            for failure in &read_errors {
                error!("Failed to read sample: {}", failure);
            }
            anyhow::bail!(
                "aborting: {} sample(s) failed to read in region {}; a joint callset \
                 must not silently omit samples. First failure: {}",
                read_errors.len(),
                region.chrom,
                read_errors[0]
            );
        }
        // Every path either produced a name or aborted the run above, so this is 1:1 with
        // the gvcf-list order and has no gaps.
        let sample_names: Vec<Arc<str>> = read_results
            .into_iter()
            .filter_map(|r| r.ok())
            .collect();

        // Finalize the observation writers. A plain loop over the shared slots — no
        // rayon::broadcast, so this no longer depends on which pool's threads happen to be
        // visited. A finalize failure (e.g. ENOSPC on the closing flush, or a quota error at
        // 50k–100k-sample scale) must NOT be discarded: the final buffered row group / Parquet
        // footer would be lost while the rows are still counted as written, leaving a truncated
        // observations file that downstream genotyping reads as if complete (silent wrong
        // genotypes). Collect per-slot failures and fail the region instead.
        let mut finalize_errors: Vec<anyhow::Error> = Vec::new();
        for (slot_index, slot) in writer_slots.iter().enumerate() {
            // A poisoned slot still owns a writer holding buffered rows; recover it rather than
            // leaking a truncated file.
            let taken = match slot.lock() {
                Ok(mut guard) => guard.take(),
                Err(poisoned) => poisoned.into_inner().take(),
            };
            let Some(mut writer) = taken else { continue };
            let obs = writer.observations_count();
            let refs = writer.ref_intervals_count();
            match writer.finalize() {
                // Only count rows as written once the writer is durably closed.
                Ok(()) => writer_pool.record_writer_stats(obs, refs),
                Err(e) => finalize_errors
                    .push(e.context(format!("finalizing observation writer slot {slot_index}"))),
            }
        }
        if !finalize_errors.is_empty() {
            anyhow::bail!(
                "{} observation writer(s) failed to finalize; the observations file would be \
                 incomplete and downstream genotyping would silently use truncated data: {}",
                finalize_errors.len(),
                finalize_errors[0]
            );
        }

        // Get stats before unification
        let mut stats = allele_map.stats();
        stats.vcf_read_time = vcf_read_time;

        // Unify alleles
        let unify_start = Instant::now();
        let total_samples = self.reader_pool.sample_count() as u32;
        let unifier = Unifier::new(self.unifier_config.clone(), total_samples);

        let sorted_alleles = allele_map.sorted_alleles();
        let discovered_alleles: Vec<_> = sorted_alleles
            .iter()
            .map(|a| a.to_discovered_allele())
            .collect();

        let merged_alleles: Vec<crate::MergedAllele> = discovered_alleles
            .iter()
            .map(crate::MergedAllele::new)
            .collect();

        // Export discovered alleles to TSV if enabled
        if self.streaming_config.export_discovered_alleles {
            let export_path = self.output_dir.join("discovered_alleles.tsv");
            if let Err(e) = write_discovered_alleles_tsv(
                &merged_alleles,
                &export_path,
                &region.chrom,
                region.start,
                region.end,
                self.unifier_config.min_gq,
            ) {
                tracing::warn!("Failed to export discovered alleles: {}", e);
            } else {
                info!(
                    "Exported {} discovered alleles to {}",
                    merged_alleles.len(),
                    export_path.display()
                );
            }
        }

        // Unify alleles and export unification map if enabled
        let sites = if self.streaming_config.export_discovered_alleles {
            let (sites, unification_entries) = unifier.unify_with_map(&merged_alleles)?;

            // Export unification map for CLI-compatible genotype lookups
            if !unification_entries.is_empty() {
                let map_entries: Vec<UnificationMapEntry> = unification_entries
                    .into_iter()
                    .map(|e| UnificationMapEntry {
                        chrom_id: e.chrom_id,
                        site_pos: e.site_pos,
                        site_end: e.site_end,
                        unified_idx: e.unified_idx,
                        original_pos: e.original_pos,
                        original_end: e.original_end,
                        original_alt: e.original_alt,
                    })
                    .collect();

                let export_path = self.output_dir.join("unification_map.tsv");
                if let Err(e) = write_unification_map_tsv(&map_entries, &export_path, &region.chrom) {
                    tracing::warn!("Failed to export unification map: {}", e);
                } else {
                    info!(
                        "Exported {} unification map entries to {}",
                        map_entries.len(),
                        export_path.display()
                    );
                }
            }

            sites
        } else {
            unifier.unify(&merged_alleles)?
        };

        // Keep only the sites this region OWNS. The index query is overlap-based, so a record
        // starting before `region.start` that spans into the window is read, discovered, and
        // unified here — but the adjacent region that contains its start reads the very same
        // record (its own query overlaps it too) and emits the site as well. Without this trim
        // the two regions emit a duplicate, which is exactly what sharded_region's COLLECT used
        // to spend a full decode/re-encode of the whole matrix removing.
        //
        // Dropping sites is safe here because nothing downstream addresses a site by index:
        // observations are keyed by (chrom_id, pos, alt_allele, ref_len) (`sparse_observation_schema`)
        // and matched to sites by position at genotyping time, and `unification`'s `unified_idx`
        // is an ALT index WITHIN a site, not a global one.
        //
        // The upper bound is a no-op the query already guarantees (an overlap query never returns
        // a record starting at or after `region.end`, so no allele can), but it is stated so the
        // kept set is exactly the half-open ownership window rather than relying on that.
        let sites = retain_owned_sites(sites, region, self.streaming_config.region_read_pad);

        stats.unification_time = unify_start.elapsed().as_secs_f64();

        // Update stats
        stats.alleles_after_filter = sites.iter().map(|s| s.alt_alleles.len() as u64).sum();
        stats.sites_unified = sites.len() as u64;

        Ok((sites, stats, sample_names))
    }

    /// Process a single sample with true streaming - writes coverage directly to per-sample files.
    #[allow(clippy::too_many_arguments)]
    fn process_single_sample_streaming(
        &self,
        path: &PathBuf,
        path_idx: u32,
        region: &Region,
        chrom_id: u32,
        allele_map: &Arc<LightweightAlleleMap>,
        writer_pool: &Arc<ParallelWriterPool>,
        writer_slots: &Arc<WriterSlots>,
        progress: &Arc<ProgressTracker>,
        obs_counter: &Arc<AtomicU64>,
        ref_counter: &Arc<AtomicU64>,
        coverage_pool: Option<&Arc<CoverageCollectorPool>>,
    ) -> Result<Arc<str>> {
        // Single reader lifetime: one index load + one header parse per sample (was two —
        // open() and query_region() each rebuilt the reader + re-read the header).
        let region_records = IndexedVcfReader::open_and_read_region(path, region)
            .with_context(|| format!("Failed to open {}", path.display()))?;

        let sample_name: Arc<str> = region_records.sample_name.as_str().into();
        let sample_idx = path_idx;  // Use path index directly instead of lookup
        let header = region_records.header.clone();
        let records = region_records.records;

        let mut alleles = Vec::new();
        let mut observations = Vec::new();
        let mut ref_intervals_parquet = Vec::new();
        // Coverage intervals for binary streaming (collected per-sample, then written)
        let mut coverage_intervals: Vec<CoverageInterval> = Vec::new();
        let record_count = records.len() as u64;

        // Debug: log record count for specific samples
        let debug_sample = sample_idx < 5 || sample_idx == 2;
        if debug_sample {
            debug!(
                "Sample {} ({}): query returned {} records",
                sample_idx, sample_name, record_count
            );
        }

        let use_binary_coverage = coverage_pool.is_some();
        let mut ref_block_count = 0u64;
        let mut variant_count = 0u64;

        for record in &records {
            let vcf_record = VcfRecord::from_noodles(record, &header, chrom_id)?;

            if let Some(ref_info) = extract_ref_block_info(record, &header, &vcf_record) {
                ref_block_count += 1;
                if use_binary_coverage {
                    // Collect for binary streaming (written at end of sample)
                    // Flag ref blocks with GT != 0/0 as InputNonCalled
                    coverage_intervals.push(CoverageInterval::new(
                        ref_info.start as u32,
                        ref_info.end as u32,
                        ref_info.min_dp.min(65535) as u16,
                        ref_info.gq.min(127) as u8, // Max 127 to leave room for flag bit
                        !ref_info.is_properly_called, // InputNonCalled flag
                    ));
                    // Debug: log first few ref blocks for debug samples
                    if debug_sample && ref_block_count <= 3 {
                        debug!(
                            "Sample {}: ref_block #{} pos={}-{} dp={} gq={} properly_called={}",
                            sample_idx, ref_block_count, ref_info.start, ref_info.end,
                            ref_info.min_dp, ref_info.gq, ref_info.is_properly_called
                        );
                    }
                } else {
                    // Collect for Parquet
                    ref_intervals_parquet.push(RefCoverageInterval {
                        chrom_id,
                        sample_idx,
                        start: ref_info.start,
                        end: ref_info.end,
                        min_dp: ref_info.min_dp.min(65535) as u16,
                        gq: ref_info.gq.min(255) as u8,
                    });
                }
            } else {
                // Extract alleles for statistics
                variant_count += 1;

                // Observations need ALL alleles (including uncalled) for genotype
                // revision - the genotyper checks all alleles in a record for
                // potential unification matches (genotyper.cc:66-77). Build each
                // SparseObservation straight from the record: the old DiscoveredAllele
                // courier existed only to feed this conversion, which reads pl/ad/pl_full
                // from vcf_record anyway, so its per-ALT clones of record-level pl/gt/ad
                // (and ref_seq/sequence) were dead weight.
                if let Some(genotype) = vcf_record.genotype.as_ref() {
                    let allele_zygosity = determine_zygosity(&genotype.allele_indices);
                    let gt_packed = pack_genotype(&genotype.allele_indices);
                    let dp = genotype.dp.map(|d| d.min(65535) as u16);
                    // A record without GQ adds nothing to C++'s FORMAT GQ minimum, unlike a GQ of 0.
                    let gq = genotype.gq.map(|g| g.min(255) as u8);
                    let pl = genotype.pl.as_deref().unwrap_or(&[]);
                    let ploidy = genotype.allele_indices.len();
                    // original_idx is the 1-based original VCF allele index; iterating
                    // alternates directly yields it (== include_zero_copies=true: all ALTs).
                    for (original_idx, sequence) in vcf_record.alternates.iter() {
                        let zygosity = allele_zygosity
                            .iter()
                            .find(|(idx, _)| *idx == *original_idx)
                            .map(|(_, z)| *z)
                            .unwrap_or(0);
                        let aq = if pl.is_empty() {
                            0
                        } else {
                            calculate_aq(pl, *original_idx, ploidy)
                        };
                        observations.push(self.build_sparse_observation(
                            &vcf_record,
                            chrom_id,
                            sample_idx,
                            *original_idx as u8,
                            sequence,
                            gt_packed,
                            dp,
                            gq,
                            aq,
                            zygosity,
                        ));
                    }
                }

                // Discovery only includes CALLED alleles (copy_number > 0), matching
                // CLI behavior (discovery.cc:80). This prevents spurious unification
                // map entries at record ranges where no sample calls the allele.
                let discovered = extract_allele_info(&vcf_record, chrom_id, Some(sample_name.clone()));
                // Only add non-'*' alleles to discovery - '*' is a spanning deletion marker,
                // not a real variant that should be unified with other alleles
                alleles.extend(discovered.into_iter().filter(|a| a.key.sequence != b"*"));

                // Record coverage for variant records with 0/0 genotype only.
                // GLnexus CLI (genotyper.cc:376-397) splits variant records into:
                // - records_00: genotype is 0/0 (include in min_ref_depth calculation)
                // - records_non00: genotype has any non-ref or missing allele (exclude)
                //
                // We only store coverage from 0/0 variant records because:
                // - 0/0 variants indicate reference-like coverage at that position
                // - non-0/0 variants (0/1, 1/1, ./., etc.) should NOT contribute to ref coverage
                //   because their AD[0] may be 0 even with non-zero MIN_DP
                if use_binary_coverage
                    && let Some(gt) = &vcf_record.genotype {
                        // Check if genotype is 0/0 (both alleles are Some(0))
                        let is_hom_ref = gt.allele_indices.len() >= 2
                            && gt.allele_indices.iter().all(|&idx| idx == Some(0));

                        let end = vcf_record.pos + vcf_record.reference.len() as u64;
                        if is_hom_ref {
                            let dp = gt.min_dp.or(gt.dp).unwrap_or(0);
                            let gq = gt.gq.unwrap_or(0);
                            coverage_intervals.push(CoverageInterval::new(
                                vcf_record.pos as u32,
                                end as u32,
                                dp.min(65535) as u16,
                                gq.min(127) as u8,
                                false, // 0/0 variants are properly called, not InputNonCalled
                            ));
                        } else {
                            // Non-0/0 variant record (het / hom-alt / ./.). C++ includes
                            // its range in record_rngs for spanned_by (genotyper.cc:286)
                            // but NOT in min_ref_depth. Emit a spanning-only interval so a
                            // hom-ref sample at a multi-base site whose span crosses this
                            // variant position is called 0/0 instead of MissingData.
                            coverage_intervals.push(CoverageInterval::new_spanning_only(
                                vcf_record.pos as u32,
                                end as u32,
                            ));
                        }
                    }
            }
        }

        // Debug: log summary after processing all records
        if debug_sample {
            let (min_pos, max_pos) = if coverage_intervals.is_empty() {
                (0, 0)
            } else {
                let min = coverage_intervals.iter().map(|i| i.start).min().unwrap_or(0);
                let max = coverage_intervals.iter().map(|i| i.end).max().unwrap_or(0);
                (min, max)
            };
            debug!(
                "Sample {}: processed {} records: {} ref_blocks, {} variants, {} coverage_intervals (range {}-{})",
                sample_idx, record_count, ref_block_count, variant_count,
                coverage_intervals.len(), min_pos, max_pos
            );
        }

        // Insert statistics into lightweight map
        allele_map.insert_sample_alleles(&alleles);
        allele_map.record_processed(record_count);

        let num_obs = observations.len() as u64;
        let num_refs = if use_binary_coverage {
            coverage_intervals.len() as u64
        } else {
            ref_intervals_parquet.len() as u64
        };

        // Write observations through this thread's writer slot. Slots are shared between read
        // threads (see WriterSlots), so the append takes the slot's lock.
        let slot_index = rayon::current_thread_index().unwrap_or(0) % writer_slots.len();
        {
            let mut slot = writer_slots[slot_index].lock().map_err(|_| {
                anyhow::anyhow!("observation writer slot {slot_index} mutex poisoned")
            })?;
            let writer = slot.get_or_insert_with(|| writer_pool.create_writer(slot_index));

            // Same strict policy as the read and finalize paths above: `add_observations`
            // buffers and flushes internally, so an error here (ENOSPC on a row-group
            // flush, a quota error at 50k-100k scale) means rows are already lost. Warning
            // and continuing would let the run report success on a callset missing this
            // sample's variants, which downstream is indistinguishable from real no-calls.
            writer
                .add_observations(observations)
                .with_context(|| format!("writing observations for sample {sample_idx}"))?;

            // Write Parquet ref coverage only if not using binary
            if !use_binary_coverage {
                writer
                    .add_ref_coverages(ref_intervals_parquet)
                    .with_context(|| format!("writing ref intervals for sample {sample_idx}"))?;
            }
        }

        // Add coverage to thread-local collector (if binary mode)
        // Intervals are buffered per sample and flushed at end of discovery
        if let Some(pool) = coverage_pool {
            let interval_count = coverage_intervals.len();
            // create_collector() is fallible; run it outside get_or_insert_with's FnOnce so its
            // error propagates via this fn's Result rather than panicking a rayon worker (which
            // would abort the whole discovery run).
            THREAD_COVERAGE_COLLECTOR.with(|c| -> Result<()> {
                let mut collector_ref = c.borrow_mut();
                if collector_ref.is_none() {
                    debug!("Creating new coverage collector for thread");
                    *collector_ref = Some(pool.create_collector()?);
                }
                if let Some(collector) = collector_ref.as_mut() {
                    collector
                        .add_intervals(chrom_id, sample_idx, coverage_intervals)
                        .with_context(|| {
                            format!("buffering coverage for sample {sample_idx}")
                        })?;
                }
                Ok(())
            })?;

            if interval_count > 0 && sample_idx.is_multiple_of(1000) {
                debug!("Sample {} added {} coverage intervals", sample_idx, interval_count);
            }
        }

        // Update counters
        obs_counter.fetch_add(num_obs, Ordering::Relaxed);
        ref_counter.fetch_add(num_refs, Ordering::Relaxed);

        // Update progress tracker
        progress.add_samples(1);
        progress.add_variants(record_count);
        progress.add_observations(num_obs);
        progress.add_ref_intervals(num_refs);

        Ok(sample_name)
    }

    /// Build a sparse observation for one ALT directly from its source VCF record
    /// (no DiscoveredAllele courier). `original_allele_idx` is the 1-based original VCF
    /// allele index; `gt_packed`/`dp`/`gq` are record-level (computed once by the caller);
    /// `sequence` is the ALT sequence, `aq`/`zygosity` are per-ALT.
    #[allow(clippy::too_many_arguments)]
    fn build_sparse_observation(
        &self,
        vcf_record: &VcfRecord,
        chrom_id: u32,
        sample_idx: u32,
        original_allele_idx: u8,
        sequence: &[u8],
        gt_packed: u16,
        dp: Option<u16>,
        gq: Option<u8>,
        aq: i32,
        zygosity: u8,
    ) -> SparseObservation {
        // Get ref allele depth (AD[0])
        let ref_ad = vcf_record.genotype.as_ref()
            .and_then(|gt| gt.ad.as_ref())
            .and_then(|ad| ad.first().copied())
            .map(|v| v.min(65535) as u16);

        // Get called ALT allele depth (AD[original_allele_idx])
        // This is needed for the C++ GLnexus two-level depth check:
        // Both AD[allele] >= required_dp AND min_ref_depth >= required_dp must pass
        let alt_ad = vcf_record.genotype.as_ref()
            .and_then(|gt| gt.ad.as_ref())
            .and_then(|ad| ad.get(original_allele_idx as usize).copied())
            .map(|v| v.min(65535) as u16);

        // Get biallelic PL values for the called allele
        // For multiallelic sites, we need to extract the PLs for this specific allele:
        // - PL[0/0]: always at index 0
        // - PL[0/A]: at index A*(A+1)/2 where A is the 1-based allele index
        // - PL[A/A]: at index A*(A+1)/2 + A
        let pl_biallelic = vcf_record.genotype.as_ref()
            .and_then(|gt| gt.pl.as_ref())
            .and_then(|pl| {
                let a = original_allele_idx as usize;
                if a == 0 {
                    return None; // REF allele, shouldn't happen for variant observations
                }

                // For biallelic sites (a=1), indices are 0, 1, 2 - the first 3 PLs
                if a == 1 && pl.len() >= 3 {
                    return Some([pl[0], pl[1], pl[2]]);
                }

                // For multiallelic sites, compute the correct indices
                // PL[0/0] = index 0
                // PL[0/A] = A*(A+1)/2
                // PL[A/A] = A*(A+1)/2 + A
                let idx_hom_ref = 0;
                let idx_het = a * (a + 1) / 2;
                let idx_hom_alt = idx_het + a;

                // Verify all indices are within bounds
                let max_idx = idx_hom_alt.max(idx_het).max(idx_hom_ref);
                if pl.len() > max_idx {
                    Some([pl[idx_hom_ref], pl[idx_het], pl[idx_hom_alt]])
                } else {
                    // Fallback to first 3 if multiallelic PLs not available
                    if pl.len() >= 3 {
                        Some([pl[0], pl[1], pl[2]])
                    } else {
                        None
                    }
                }
            });

        // Compute is_deletion: ALT is strictly shorter than REF and is a prefix of REF
        // Per C++ GLnexus genotyper.cc:17-32 is_deletion() function
        let is_deletion = glnexus_storage::streaming::is_deletion_allele(
            &vcf_record.reference,
            sequence,
        );

        // Check if ALT allele is '*' (spanning deletion)
        let calls_star = sequence == b"*";

        // Number of ALT alleles in the source record (needed to interpret pl_full)
        let n_alts = vcf_record.alternates.len().min(255) as u8;

        // Full PL array for multi-allelic records (n_alts > 1)
        // Only store when needed - biallelic records use the more efficient pl_biallelic.
        // Stored verbatim as i32: the CLI emits INT_MAX for impossible genotypes, and an i16
        // clamp to 32767 diverged the liftover PL sidecar at multiallelic hom-alt slots.
        let pl_full = if n_alts > 1 {
            vcf_record.genotype.as_ref()
                .and_then(|gt| gt.pl.as_ref())
                .cloned()
        } else {
            None
        };

        // Record-scalar SB, lifted verbatim (Number=4, no remap).
        let sb = vcf_record.genotype.as_ref().and_then(|gt| gt.sb);

        SparseObservation {
            chrom_id,
            pos: vcf_record.pos,
            alt_allele: sequence.to_vec(),
            ref_len: vcf_record.reference.len() as u32, // Original REF length; u32 so >255bp deletions are not truncated (reach all spanned sites in Phase P + spanning markers)
            sample_idx,
            gt_packed,
            original_allele_idx,
            dp,
            gq,
            aq,
            zygosity,
            ref_ad,
            alt_ad,
            is_deletion,
            pl_biallelic,
            calls_star,
            n_alts,
            pl_full,
            sb,
            qual: vcf_record.qual,
        }
    }
}

/// Pack genotype alleles into u16.
fn pack_genotype(alleles: &[Option<usize>]) -> u16 {
    let a1 = alleles.first()
        .and_then(|a| *a)
        .map(|i| i.min(254) as u8)
        .unwrap_or(255);

    let a2 = alleles.get(1)
        .and_then(|a| *a)
        .map(|i| i.min(254) as u8)
        .unwrap_or(255);

    (a2 as u16) << 8 | (a1 as u16)
}

/// Drop unified sites whose start falls outside `region`'s half-open window, so a region emits
/// exactly the sites it owns. See the call site in `process_region_streaming` for why the
/// out-of-window sites exist and why dropping them is safe.
///
/// Most drops are ordinary bookkeeping: a neighbour owns that start and emits the site itself.
/// Sites anchored past the window END belong to the region downstream, which reads those records
/// too. Sites anchored before the window START belong to the region upstream — UNLESS the dropped
/// site carries an original allele at a position this window owns. That case is the real hazard:
/// unification anchored an allele we own onto a start we do not, so we drop it, while the region
/// upstream never read that record at all (its query stops at our start). Nobody emits it and the
/// callset silently loses it. `--region-read-pad` is what prevents this, by giving unification the
/// same local allele context an unsharded run has; a non-zero `stranded` count means the halo was
/// absent or too narrow, so it is logged at WARN with the shortfall.
fn retain_owned_sites(mut sites: Vec<UnifiedSite>, region: &Region, read_pad: u64) -> Vec<UnifiedSite> {
    let before = sites.len();
    let (mut above, mut below, mut stranded, mut worst_reach) = (0usize, 0usize, 0usize, 0u64);
    sites.retain(|site| {
        if site.range.start >= region.end {
            above += 1;
            return false;
        }
        if site.range.start >= region.start {
            return true;
        }
        below += 1;
        // Original (pre-minimization) allele anchors: an entry at or past our window start is an
        // allele we own that has been folded into a site we do not.
        if let Some(reach) = site
            .unification
            .keys()
            .map(|&(orig_pos, _)| orig_pos)
            .filter(|&orig_pos| orig_pos >= region.start)
            .max()
        {
            stranded += 1;
            worst_reach = worst_reach.max(reach - site.range.start);
        }
        false
    });
    if below > 0 || above > 0 {
        info!(
            "Region {}:{}-{}: kept {} of {} unified sites ({} anchored before the window, {} at or past its end — neighbours own those)",
            region.chrom, region.start, region.end, sites.len(), before, below, above
        );
    }
    if stranded > 0 {
        tracing::warn!(
            "Region {}:{}-{}: {} dropped site(s) carry an allele this window OWNS, folded onto a \
             start it does not. The region upstream never read those records, so nobody emits \
             them and the callset loses them. Re-run with --region-read-pad >= {} (currently {})",
            region.chrom, region.start, region.end, stranded, worst_reach, read_pad
        );
    }
    sites
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::GenomicRange;

    /// The name a joint callset labels a sample with must come from that gVCF's own header
    /// column 10 (what the C++ CLI uses), never from its filename. The fixture is the
    /// discriminator: its header says `SYNTHETIC-SAMPLE-01` while its path stem is
    /// `tiny.chr19.g.vcf`, so a filename-derived name cannot pass this. Regression guard for
    /// production seeing `…_vcpa1.1_chr21.g.vcf` in every export's sample column — `file_stem()`
    /// strips only the final extension, leaving the `.g.vcf` of a `.g.vcf.gz`.
    #[test]
    fn discovery_names_samples_from_the_gvcf_header_not_the_filename() {
        let fixture = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../glnexus-vcf/tests/data/tiny.chr19.g.vcf.gz"
        );
        let stem = std::path::Path::new(fixture)
            .file_stem()
            .and_then(|s| s.to_str())
            .expect("fixture has a file stem");

        let mut regions = RegionSet::new();
        regions.regions.push(Region {
            chrom: "chr19".to_string(),
            start: 0,
            end: 200_000,
        });
        regions.chrom_to_id.insert("chr19".to_string(), 0);
        regions.id_to_chrom.insert(0, "chr19".to_string());

        let output_dir = tempfile::tempdir().expect("tempdir");
        let mut pipeline = StreamingDiscoveryPipeline::new(
            vec![fixture.to_string()],
            regions,
            UnifierConfig::default(),
            StreamingConfig::default(),
            output_dir.path(),
        );
        let result = pipeline.run().expect("discovery runs on the fixture");

        assert_eq!(
            result.sample_names.len(),
            1,
            "one name per gvcf-list entry, indexed by sample_idx"
        );
        assert_eq!(&*result.sample_names[0], "SYNTHETIC-SAMPLE-01");
        assert_ne!(
            &*result.sample_names[0], stem,
            "sample name must not be the path stem ({stem})"
        );
    }

    fn site_at(start: u64, end: u64) -> UnifiedSite {
        UnifiedSite::new(
            GenomicRange {
                chrom_id: 0,
                start,
                end,
            },
            b"A".to_vec(),
        )
    }

    #[test]
    fn retain_owned_sites_drops_the_span_in_prefix_only() {
        let region = Region {
            chrom: "chr19".to_string(),
            start: 245800,
            end: 283746,
        };
        // 245679 is a real 5k case: a deletion starting upstream whose span crosses 245800, so the
        // overlap query pulls it into this region even though the region upstream owns it.
        let sites = vec![
            site_at(245679, 245820),
            site_at(245729, 245819),
            site_at(245800, 245801),
            site_at(250000, 250001),
            site_at(283745, 283900), // starts inside, spans past the end: this region OWNS it
        ];

        let kept = retain_owned_sites(sites, &region, 0);

        let starts: Vec<u64> = kept.iter().map(|site| site.range.start).collect();
        assert_eq!(starts, vec![245800, 250000, 283745]);
    }

    #[test]
    fn retain_owned_sites_drops_a_site_whose_allele_this_window_owns() {
        // The 5k boundary case: unification folded the SNV at 298637 -- a position this window owns
        // -- onto a site anchored upstream at 298514. Dropping it loses the SNV outright, because
        // the region upstream stops reading at 298637 and never sees that record. The site is still
        // dropped (ownership is by start, and correctness of the partition depends on that); what
        // matters is that the condition is detectable here, which is what the WARN reports.
        let region = Region {
            chrom: "chr19".to_string(),
            start: 298637,
            end: 358200,
        };
        let mut folded = site_at(298514, 298761);
        folded
            .unification
            .insert((298637, 298638), vec![(b"T".to_vec(), 1)]);
        let mut ordinary = site_at(298548, 298713);
        ordinary
            .unification
            .insert((298548, 298713), vec![(b"C".to_vec(), 1)]);

        let kept = retain_owned_sites(vec![folded, ordinary, site_at(298640, 298641)], &region, 0);

        // Both upstream-anchored sites go; only the owned one survives.
        assert_eq!(
            kept.iter().map(|site| site.range.start).collect::<Vec<_>>(),
            vec![298640]
        );
    }

    #[test]
    fn retain_owned_sites_keeps_everything_when_no_record_spans_the_boundary() {
        let region = Region {
            chrom: "chr19".to_string(),
            start: 134838,
            end: 209292,
        };
        let sites = vec![site_at(136754, 136755), site_at(209264, 209265)];

        assert_eq!(retain_owned_sites(sites, &region, 0).len(), 2);
    }

    #[test]
    fn test_pack_genotype() {
        assert_eq!(pack_genotype(&[Some(0), Some(0)]), 0x0000); // 0/0
        assert_eq!(pack_genotype(&[Some(0), Some(1)]), 0x0100); // 0/1
        assert_eq!(pack_genotype(&[Some(1), Some(1)]), 0x0101); // 1/1
        assert_eq!(pack_genotype(&[None, None]), 0xFFFF);       // ./.
    }
}
