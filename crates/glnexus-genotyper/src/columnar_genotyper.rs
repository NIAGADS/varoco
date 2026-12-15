//! Columnar genotyper - writes directly to Arrow arrays for maximum performance.
//!
//! Instead of creating millions of SampleGenotype structs, this genotyper
//! writes directly to pre-allocated Arrow arrays in columnar format.
//!
//! Performance benefits:
//! - No intermediate allocations (26GB saved for 132M genotypes)
//! - Cache-friendly sequential writes
//! - Parallelizable at the site level
//! - Direct parquet output without conversion
//!
//! Storage optimizations:
//! - Sample blocks for efficient sample subsetting
//! - Packed DP+GQ (9-bit DP + 7-bit GQ) for 30% storage reduction
//! - No chrom_id (chromosome in filename)

use arrow::array::{
    ArrayRef, BooleanBufferBuilder, FixedSizeListArray, Int32Array, ListArray, UInt16Array,
    UInt64Builder, UInt8Array,
};
use arrow::buffer::{BooleanBuffer, NullBuffer, OffsetBuffer, ScalarBuffer};
use arrow::datatypes::{DataType, Field, FieldRef, Schema};
use arrow::record_batch::RecordBatch;
use glnexus_core::trace::GenotypeTrace;
use glnexus_core::translate::{CoverageQuery, TranslateConfig};
use glnexus_core::types::{gt, RegionRefCoverage, UnifiedSite};
use glnexus_storage::{
    dp_gq_packed, num_sample_blocks, provenance, rnc_packed, PerSampleCoverageStore,
    RefCov, DEFAULT_SAMPLES_PER_BLOCK,
};
use rayon::prelude::*;
use std::sync::Arc;
use tracing::{debug, info};

use crate::config::GenotyperConfig;

/// Coverage source for genotyping - either in-memory or binary (mmap).
// The `PerSample` variant is the production-hot one; boxing it (clippy's suggestion)
// would add heap indirection to the coverage-query path, so the size difference is
// accepted instead.
#[allow(clippy::large_enum_variant)]
pub enum CoverageSource {
    /// In-memory coverage (legacy, high memory usage). Carries its own sample_ids
    /// to recover each sample's Arc<str> from its index without a dead param on
    /// the hot scalar methods.
    InMemory {
        coverage: RegionRefCoverage,
        sample_ids: Vec<Arc<str>>,
    },
    /// Per-sample binary files with O(log n) binary search queries
    /// No merge step needed, best for large cohorts (25k+ samples)
    PerSample {
        store: PerSampleCoverageStore,
        /// Chromosome ID for lookups
        chrom_id: u32,
    },
}

impl CoverageSource {
    /// Query coverage for a sample at a range.
    ///
    /// Returns (min_dp, gq) if the sample has coverage across the entire range.
    pub fn query_range(&self, sample_idx: u32, start: u64, end: u64) -> Option<(u32, u32)> {
        match self {
            CoverageSource::InMemory { coverage, sample_ids } => {
                sample_ids.get(sample_idx as usize)
                    .and_then(|id| coverage.get(id))
                    .and_then(|cov| cov.query_range(start, end))
            }
            CoverageSource::PerSample { store, chrom_id } => {
                // Direct query with O(log n) binary search - most efficient
                store.query_range(*chrom_id, sample_idx, start as u32, end as u32)
            }
        }
    }

    /// Query coverage for a sample at a range, including InputNonCalled status.
    ///
    /// Returns (min_dp, gq, is_input_non_called) if the sample has coverage.
    /// The third element is true if any interval in the range had GT != 0/0 in the input gVCF.
    /// This is only available for PerSample coverage; other sources always return false.
    pub fn query_range_with_input_non_called(
        &self,
        sample_idx: u32,
        start: u64,
        end: u64,
    ) -> Option<(u32, u32, bool)> {
        match self {
            CoverageSource::InMemory { coverage, sample_ids } => {
                // In-memory coverage doesn't track InputNonCalled
                sample_ids.get(sample_idx as usize)
                    .and_then(|id| coverage.get(id))
                    .and_then(|cov| cov.query_range(start, end))
                    .map(|(dp, gq)| (dp, gq, false))
            }
            CoverageSource::PerSample { store, chrom_id } => {
                // Per-sample coverage tracks InputNonCalled via the gq high bit
                store.query_range_with_input_non_called(*chrom_id, sample_idx, start as u32, end as u32)
            }
        }
    }

    /// Minimum reference-band depth and GQ over bands overlapping [start, end), ignoring
    /// gaps. None when no band overlaps (C++ min_ref_depth unset / rd < 0). The depth is
    /// the across-span `rd` term of C++ fill_allele; unlike `query_range` it does not
    /// require contiguous coverage.
    pub fn min_dp_gq_in_range(
        &self,
        sample_idx: u32,
        start: u64,
        end: u64,
    ) -> Option<(u32, u32)> {
        match self {
            CoverageSource::InMemory { coverage, sample_ids } => {
                sample_ids.get(sample_idx as usize)
                    .and_then(|id| coverage.get(id))
                    .and_then(|cov| cov.min_dp_gq_in_range(start, end))
            }
            CoverageSource::PerSample { store, chrom_id } => {
                store.min_dp_gq_in_range(*chrom_id, sample_idx, start as u32, end as u32)
            }
        }
    }

    /// Forward-scan one sample's reference coverage across `ranges` (sorted by start) into `out`.
    /// The PerSample arm is the sequential-access replacement for per-cell binary search; the
    /// legacy InMemory arm loops the existing per-range query so it stays byte-identical.
    pub fn forward_scan_sample(&self, sample_idx: u32, ranges: &[(u32, u32)], out: &mut [RefCov]) {
        match self {
            CoverageSource::PerSample { store, chrom_id } => {
                store.forward_scan_sample(*chrom_id, sample_idx, ranges, out);
            }
            CoverageSource::InMemory { .. } => {
                for (slot, &(start, end)) in out.iter_mut().zip(ranges.iter()) {
                    *slot = match self.query_range_with_input_non_called(
                        sample_idx,
                        start as u64,
                        end as u64,
                    ) {
                        Some((dp, gq, inc)) => RefCov::some(dp, gq, inc),
                        None => RefCov::NONE,
                    };
                }
            }
        }
    }
}

/// Adapter that lets `core::finalize_call` query the genotyper's coverage store
/// through the index-only `CoverageQuery` trait. `min_ref_dp_gq` is backed by
/// `min_dp_gq_in_range`; `covers_range` by
/// `query_range(...).is_some()` (the PartialData gap-fill presence check).
/// The InMemory arm recovers each sample's Arc<str> id internally from its index.
struct CoverageAdapter<'a> {
    coverage: &'a CoverageSource,
}

impl CoverageQuery for CoverageAdapter<'_> {
    fn min_ref_dp_gq(&self, sample_idx: u32, start: u64, end: u64) -> Option<(u32, u32)> {
        self.coverage.min_dp_gq_in_range(sample_idx, start, end)
    }

    fn covers_range(&self, sample_idx: u32, start: u64, end: u64) -> bool {
        self.coverage.query_range(sample_idx, start, end).is_some()
    }
}

/// Columnar genotyper that outputs directly to Arrow format
pub struct ColumnarGenotyper {
    /// Sample IDs in order (index = column position in output)
    sample_ids: Vec<Arc<str>>,
    /// Coverage source (in-memory or per-sample binary files)
    coverage: CoverageSource,
    /// Configuration
    config: GenotyperConfig,
    /// Debug-only: emit per-sample provenance (prov_block_N) identifying which
    /// genotyper branch produced each call. Off by default (not production output).
    emit_provenance: bool,
    /// Debug-only: site starts (0-based) for which to emit a per-sample decision
    /// trace. Empty (default) = zero overhead, byte-identical to no-trace output.
    trace_positions: std::collections::HashSet<u64>,
}

impl ColumnarGenotyper {
    /// Create a new genotyper with in-memory coverage (legacy).
    pub fn new(
        ref_coverage: RegionRefCoverage,
        sample_ids: Vec<Arc<str>>,
        config: GenotyperConfig,
    ) -> Self {
        // coverage: must be constructed before sample_ids is moved (E0382: struct
        // field initializers evaluate in source order, so cloning here then moving
        // sample_ids in the next field is the only way to avoid a borrow-after-move).
        Self {
            coverage: CoverageSource::InMemory { coverage: ref_coverage, sample_ids: sample_ids.clone() },
            sample_ids,
            config,
            emit_provenance: false,
            trace_positions: std::collections::HashSet::new(),
        }
    }

    /// Create a new genotyper with per-sample coverage files.
    ///
    /// Uses one file per sample with O(log n) binary search queries.
    /// No merge step needed - best for large cohorts (25k+ samples).
    pub fn with_per_sample_coverage(
        coverage_store: PerSampleCoverageStore,
        chrom_id: u32,
        sample_ids: Vec<Arc<str>>,
        config: GenotyperConfig,
    ) -> Self {
        Self {
            sample_ids,
            coverage: CoverageSource::PerSample {
                store: coverage_store,
                chrom_id,
            },
            config,
            emit_provenance: false,
            trace_positions: std::collections::HashSet::new(),
        }
    }

    /// Enable debug-only per-sample provenance output (prov_block_N columns).
    pub fn with_provenance(mut self, emit: bool) -> Self {
        self.emit_provenance = emit;
        self
    }

    /// Debug-only: emit a per-sample decision trace for the given 0-based site
    /// starts. Empty set (default) keeps the genotyper byte-identical and
    /// allocation-free on the trace path.
    pub fn with_trace_positions(mut self, positions: std::collections::HashSet<u64>) -> Self {
        self.trace_positions = positions;
        self
    }

    /// Number of samples
    pub fn num_samples(&self) -> usize {
        self.sample_ids.len()
    }

    /// Get sample IDs in order
    pub fn sample_ids(&self) -> &[Arc<str>] {
        &self.sample_ids
    }

    /// Get the Arrow schema for genotype output (without processing any sites).
    ///
    /// This is useful for creating a Parquet writer before processing sites in batches.
    pub fn schema(&self) -> Arc<Schema> {
        self.schema_with_block_size(DEFAULT_SAMPLES_PER_BLOCK)
    }

    /// Get the Arrow schema with configurable sample block size.
    pub fn schema_with_block_size(&self, samples_per_block: usize) -> Arc<Schema> {
        let num_samples = self.sample_ids.len();
        let num_blocks = num_sample_blocks(num_samples, samples_per_block);

        let mut fields = vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ];

        for block_idx in 0..num_blocks {
            let block_start = block_idx * samples_per_block;
            let block_end = ((block_idx + 1) * samples_per_block).min(num_samples);
            let block_size = (block_end - block_start) as i32;

            fields.push(Field::new(
                format!("gt_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            fields.push(Field::new(
                format!("dp_gq_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            fields.push(Field::new(
                format!("rnc_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            if self.emit_provenance {
                fields.push(Field::new(
                    format!("prov_block_{}", block_idx),
                    DataType::FixedSizeList(
                        Arc::new(Field::new("item", DataType::UInt8, false)),
                        block_size,
                    ),
                    false,
                ));
            }
        }

        Arc::new(Schema::new(fields))
    }

    /// Genotype all sites in parallel, outputting directly to Arrow RecordBatch.
    ///
    /// This is the main entry point for high-performance genotyping.
    /// Uses sample blocks for efficient subsetting and packed DP+GQ for storage efficiency.
    pub fn genotype_sites_to_batch(&self, sites: &[UnifiedSite]) -> arrow::error::Result<RecordBatch> {
        self.genotype_sites_to_batch_with_block_size(sites, DEFAULT_SAMPLES_PER_BLOCK)
    }

    /// Genotype all sites with configurable sample block size.
    pub fn genotype_sites_to_batch_with_block_size(
        &self,
        sites: &[UnifiedSite],
        samples_per_block: usize,
    ) -> arrow::error::Result<RecordBatch> {
        let (batch, _traces) = self.genotype_sites_to_batch_with_traces(sites, samples_per_block)?;
        Ok(batch)
    }

    /// Genotype all sites and also return any per-sample decision traces collected
    /// for sites whose start is in `trace_positions`. The trace `Vec` is empty (and
    /// allocation-free) unless `with_trace_positions` was set with matching starts —
    /// the no-trace path is byte-identical to `genotype_sites_to_batch_with_block_size`.
    pub fn genotype_sites_to_batch_with_traces(
        &self,
        sites: &[UnifiedSite],
        samples_per_block: usize,
    ) -> arrow::error::Result<(RecordBatch, Vec<GenotypeTrace>)> {
        let (batch, _sidecar, traces) =
            self.genotype_sites_to_batch_with_sidecar(sites, samples_per_block)?;
        Ok((batch, traces))
    }

    /// Genotype all sites, also returning the optional AD+PL sidecar `RecordBatch`
    /// (Task 3 (AD) / Stage 2b Task 2 (PL): `start`/`end`/`ad: List<List<Int32>>`/
    /// `pl: List<List<Int32>>`, one row per site, row-group-aligned with the
    /// primary batch) built in the same serial per-site loop as the primary
    /// batch. `Some` iff this genotyper's config has `liftover` enabled; `None`
    /// (and zero sidecar-related work in the loop below) otherwise — the off path
    /// is identical to `genotype_sites_to_batch_with_traces`.
    pub fn genotype_sites_to_batch_with_sidecar(
        &self,
        sites: &[UnifiedSite],
        samples_per_block: usize,
    ) -> arrow::error::Result<(RecordBatch, Option<RecordBatch>, Vec<GenotypeTrace>)> {
        self.genotype_sites_to_batch_with_sidecar_capped(
            sites,
            samples_per_block,
            CHUNK_INTERMEDIATE_CAP_BYTES,
        )
    }

    /// Body of [`genotype_sites_to_batch_with_sidecar`] with the streaming-build chunk cap
    /// injectable. The genotype + Arrow-build run one chunk of sites at a time (each chunk's
    /// intermediate `SiteGenotypes` footprint kept <= `chunk_cap_bytes`), so the collect-then-
    /// build peak is bounded to a chunk instead of the whole bucket. Tests force many chunks
    /// (cap = 1) and assert the output equals a single chunk (cap = `u64::MAX`); production
    /// uses `CHUNK_INTERMEDIATE_CAP_BYTES`.
    pub(crate) fn genotype_sites_to_batch_with_sidecar_capped(
        &self,
        sites: &[UnifiedSite],
        samples_per_block: usize,
        chunk_cap_bytes: u64,
    ) -> arrow::error::Result<(RecordBatch, Option<RecordBatch>, Vec<GenotypeTrace>)> {
        let num_samples = self.sample_ids.len();
        let num_sites = sites.len();
        let num_blocks = num_sample_blocks(num_samples, samples_per_block);

        info!(
            "Columnar genotyping: {} sites × {} samples ({} blocks of {}) = {} genotypes",
            num_sites,
            num_samples,
            num_blocks,
            samples_per_block,
            num_sites * num_samples
        );

        // Pre-allocate output arrays
        let mut starts = Vec::with_capacity(num_sites);
        let mut ends = Vec::with_capacity(num_sites);

        // Precompute reference coverage per (sample, site) with a per-sample forward scan,
        // replacing the per-cell binary search in the ref-fill path. Sample-major grid:
        // grid[sample_idx * num_sites + site_idx]. par_chunks_mut hands each sample its own
        // contiguous row (no aliasing); the scan is sequential (cache-friendly) vs the random
        // binary search it replaces. Monoallelic sites are scanned exactly like non-mono
        // sites and their grid entries ARE read too -- by the mono-specific ref-fill
        // counterpart (Task 1 bug fix) instead of the non-mono Loop B.
        let site_ranges: Vec<(u32, u32)> = sites
            .iter()
            .map(|s| (s.range.start as u32, s.range.end as u32))
            .collect();
        let mut ref_cov_grid: Vec<RefCov> = vec![RefCov::NONE; num_sites * num_samples];
        // par_chunks_mut requires a non-zero chunk size; an empty bucket (num_sites == 0)
        // has nothing to scan and the per-site pass below is empty too. Guarding here keeps
        // the "no panic in non-test code" constraint (public entrypoints can pass [] sites).
        if num_sites > 0 {
            ref_cov_grid
                .par_chunks_mut(num_sites)
                .enumerate()
                .for_each(|(sample_idx, row)| {
                    self.coverage.forward_scan_sample(sample_idx as u32, &site_ranges, row);
                });
        }

        // Genotype + Arrow-build in chunks. Rather than collecting the whole bucket's
        // Vec<SiteGenotypes> and then building (which holds every site's PL/AD/SB Vecs
        // resident alongside the Arrow builders -- the collect-then-build peak that, on
        // wide-allele liftover sites at 80k, drove the single-mode tail OOM), each chunk
        // of sites is genotyped in parallel, appended to the builders, then freed before
        // the next. This bounds the resident intermediate to one chunk (see
        // `build_chunk_lens`). Output is byte-identical: chunks append in ascending site
        // order, exactly as the old single collect did. map_init still gives each rayon
        // worker one reused Scratch across the chunk's sites.
        // Instrumentation accumulates the parallel-genotype and serial-build fractions
        // across chunks so the single-core fraction stays visible.
        let mut par_elapsed = std::time::Duration::ZERO;
        let mut build_elapsed = std::time::Duration::ZERO;
        let mut merge_elapsed = std::time::Duration::ZERO;
        let mut drop_elapsed = std::time::Duration::ZERO;

        // One flat value buffer per sample block per column. These are plain `Vec`s rather than
        // `FixedSizeListBuilder`s so each chunk's rows can be appended block-parallel: the blocks
        // partition the samples, so block `b` only ever touches its own buffers and the fill is a
        // `copy_from_slice` of that block's contiguous sample range. Append order (site-major,
        // then sample within the block) is identical to the old per-value `append_value` loop, and
        // the arrays are non-nullable, so the finished `FixedSizeListArray`s are bit-identical.
        let mut block_buffers: Vec<BlockBuffers> = (0..num_blocks)
            .map(|block_idx| {
                let block_start = block_idx * samples_per_block;
                let block_end = ((block_idx + 1) * samples_per_block).min(num_samples);
                BlockBuffers::new(
                    block_start,
                    block_end,
                    num_sites,
                    self.emit_provenance,
                )
            })
            .collect();

        // Flatten per-site traces into one stream AFTER the parallel collect (the
        // parallel section never touches shared mutable trace state). Empty and
        // allocation-free unless trace_positions matched a site start.
        let mut traces: Vec<GenotypeTrace> = Vec::new();

        // Tasks 3/4 + Stage 2b Task 2: the AD/PL/SB sidecar columns, each `List<List<Int32>>`
        // (outer = per-sample entries, nullable; inner = that sample's per-slot value, nullable).
        // `None` when `liftover` is off, so no sidecar rows/allocations happen on the default
        // path. These accumulate raw Arrow buffers instead of driving nested `ListBuilder`s: the
        // per-value `append_value`/`append_null` walk is the single largest serial cost in Phase G
        // at production width, so it is moved into a per-site parallel pass (`SidecarPart`) whose
        // results are merged here by `extend_from_slice` + packed-bit copy. See `SidecarAccum`.
        // One accumulator per (sample block, field) — the sidecar is blocked on the same sample
        // boundaries as the primary so its Parquet encode fans out over the same column count
        // (see `sidecar_schema_with_block_size`). Indexed `[block][ad|pl|sb]`.
        let mut sidecar_accums: Vec<[SidecarAccum; 3]> = if self.config.liftover {
            (0..num_blocks)
                .map(|block_idx| {
                    let block_start = block_idx * samples_per_block;
                    let block_end = ((block_idx + 1) * samples_per_block).min(num_samples);
                    let block_size = block_end - block_start;
                    [
                        SidecarAccum::new(num_sites, block_size),
                        SidecarAccum::new(num_sites, block_size),
                        SidecarAccum::new(num_sites, block_size),
                    ]
                })
                .collect()
        } else {
            Vec::new()
        };

        // Process each site and distribute to sample blocks, genotyping one chunk of sites
        // at a time so the intermediate SiteGenotypes stay bounded to a chunk (see
        // build_chunk_lens) instead of the whole bucket. The inner append loop and its body
        // are unchanged; chunks are visited in ascending site order so the built arrays are
        // byte-identical to the old single-collect build.
        let chunk_lens = build_chunk_lens(sites, num_samples, self.config.liftover, chunk_cap_bytes);
        let mut site_base = 0usize;
        for &chunk_len in &chunk_lens {
            let par_start = std::time::Instant::now();
            let chunk = &sites[site_base..site_base + chunk_len];
            let mut chunk_genotypes: Vec<SiteGenotypes> = chunk
                .par_iter()
                .enumerate()
                .map_init(Scratch::new, |scratch, (local_idx, site)| {
                    self.genotype_site_columnar_into(
                        scratch,
                        site_base + local_idx,
                        site,
                        &ref_cov_grid,
                        num_sites,
                    )
                })
                .collect();
            par_elapsed += par_start.elapsed();
            let build_start = std::time::Instant::now();

            // Sidecar: the per-cell Option walk runs once per site in parallel, producing a
            // compact per-site part. `collect` into a Vec preserves site order, so the serial
            // merge below appends in exactly the order the nested ListBuilders used to.
            // `[site][block] -> [ad, pl, sb]`. Each block slices the site's per-sample vecs on the
            // schema's block boundaries, so a part only ever covers its own block's samples.
            let sidecar_parts: Vec<Vec<[SidecarPart; 3]>> = if self.config.liftover {
                chunk_genotypes
                    .par_iter()
                    .map(|genotypes| {
                        (0..num_blocks)
                            .map(|block_idx| {
                                let block_start = block_idx * samples_per_block;
                                let block_end =
                                    ((block_idx + 1) * samples_per_block).min(num_samples);
                                let range = block_start..block_end;
                                [
                                    SidecarPart::build(&genotypes.ad, range.clone()),
                                    SidecarPart::build(&genotypes.pl, range.clone()),
                                    SidecarPart::build(&genotypes.sb, range),
                                ]
                            })
                            .collect()
                    })
                    .collect()
            } else {
                Vec::new()
            };

            // Primary: each block owns a disjoint sample range, so the blocks fill in parallel.
            block_buffers.par_iter_mut().for_each(|buffers| {
                for genotypes in &chunk_genotypes {
                    buffers.push_site(genotypes);
                }
            });

            for (site, genotypes) in chunk.iter().zip(chunk_genotypes.iter_mut()) {
                if !genotypes.traces.is_empty() {
                    traces.append(&mut genotypes.traces);
                }
                starts.push(site.range.start);
                ends.push(site.range.end);
            }

            // The free used to be the dominant cost here: a chunk's `SiteGenotypes` held one
            // heap block per (site, sample, field), so freeing them one at a time cost MORE
            // than building them did. `SiteSidecarField` reduced that to a handful of blocks
            // per site, but keeping the free off the (serial) part merge's path still costs
            // nothing. Both timers are measured inside their own closure, so they overlap and
            // do not sum to the wall.
            let (drop_time, merge_time) = rayon::join(
                || {
                    let started = std::time::Instant::now();
                    chunk_genotypes.into_par_iter().for_each(drop);
                    started.elapsed()
                },
                || {
                    let started = std::time::Instant::now();
                    // `merge` is fallible (i32 offset bound), so carry the result out of the
                    // closure and propagate after the join rather than unwrapping inside it —
                    // a panic here would poison the rayon pool mid-bucket.
                    let mut merged = Ok(());
                    'outer: for site_parts in sidecar_parts {
                        for (block_idx, parts) in site_parts.into_iter().enumerate() {
                            let accums = &mut sidecar_accums[block_idx];
                            for (accum, part) in accums.iter_mut().zip(parts) {
                                merged = accum.merge(part);
                                if merged.is_err() {
                                    break 'outer;
                                }
                            }
                        }
                    }
                    (started.elapsed(), merged)
                },
            );
            let (merge_time, merged) = merge_time;
            merged?;
            drop_elapsed += drop_time;
            merge_elapsed += merge_time;
            build_elapsed += build_start.elapsed();
            site_base += chunk_len;
        }

        // Build schema with sample blocks
        let mut fields = vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ];

        for block_idx in 0..num_blocks {
            let block_start = block_idx * samples_per_block;
            let block_end = ((block_idx + 1) * samples_per_block).min(num_samples);
            let block_size = (block_end - block_start) as i32;

            fields.push(Field::new(
                format!("gt_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            fields.push(Field::new(
                format!("dp_gq_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            fields.push(Field::new(
                format!("rnc_block_{}", block_idx),
                DataType::FixedSizeList(
                    Arc::new(Field::new("item", DataType::UInt16, false)),
                    block_size,
                ),
                false,
            ));

            if self.emit_provenance {
                fields.push(Field::new(
                    format!("prov_block_{}", block_idx),
                    DataType::FixedSizeList(
                        Arc::new(Field::new("item", DataType::UInt8, false)),
                        block_size,
                    ),
                    false,
                ));
            }
        }

        let schema = Arc::new(Schema::new(fields));

        // Build primitive arrays
        let mut start_builder = UInt64Builder::with_capacity(num_sites);
        let mut end_builder = UInt64Builder::with_capacity(num_sites);

        for &start in &starts {
            start_builder.append_value(start);
        }
        for &end in &ends {
            end_builder.append_value(end);
        }

        // Collect all columns: start, end, then interleaved gt_block_N, dp_gq_block_N
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(start_builder.finish()),
            Arc::new(end_builder.finish()),
        ];

        for buffers in block_buffers {
            buffers.finish_into(&mut columns)?;
        }

        // Build the sidecar batch (if any) BEFORE `columns` is moved into the
        // primary batch below; `columns[0]`/`columns[1]` (start/end) are shared
        // between both batches via a cheap `Arc` clone, not rebuilt. `ad_accum`,
        // `pl_accum`, and `sb_accum` are all gated by the same `liftover`
        // flag, so they are always all `Some` or all `None` together -- the
        // nested `zip` combines them into one `Option` without a `liftover`
        // re-check here.
        let sidecar_batch = if sidecar_accums.is_empty() {
            None
        } else {
            // start/end are shared with the primary batch by Arc clone, then each block
            // contributes ad/pl/sb in the order `sidecar_schema_with_block_size` declares.
            let mut sidecar_columns: Vec<ArrayRef> =
                vec![columns[0].clone(), columns[1].clone()];
            for accums in sidecar_accums {
                let field_pairs =
                    [ad_sidecar_fields(), pl_sidecar_fields(), sb_sidecar_fields()];
                for (accum, (slot_field, sample_field)) in accums.into_iter().zip(field_pairs) {
                    sidecar_columns.push(accum.finish(slot_field, sample_field)?);
                }
            }
            Some(RecordBatch::try_new(
                sidecar_schema_with_block_size(num_samples, samples_per_block),
                sidecar_columns,
            )?)
        };

        let batch = RecordBatch::try_new(schema, columns)?;
        debug!(
            "  genotype split: par_iter(parallel) {:.2}s | arrow-build {:.2}s (merge(serial) {:.2}s || drop(parallel) {:.2}s, overlapped)",
            par_elapsed.as_secs_f64(),
            build_elapsed.as_secs_f64(),
            merge_elapsed.as_secs_f64(),
            drop_elapsed.as_secs_f64(),
        );
        Ok((batch, sidecar_batch, traces))
    }

    /// Genotype a single site into reused scratch buffers, returning arrays for all samples.
    /// `site_idx` is this site's bucket-local index (0-based); `ref_cov_grid` is the
    /// sample-major precomputed coverage grid (grid[sample_idx * num_sites + site_idx]).
    fn genotype_site_columnar_into(
        &self,
        scratch: &mut Scratch,
        site_idx: usize,
        site: &UnifiedSite,
        ref_cov_grid: &[RefCov],
        num_sites: usize,
    ) -> SiteGenotypes {
        let num_samples = self.sample_ids.len();

        // MANDATORY full reset (see Scratch doc): resize without clear would leave
        // prior-site values in samples the current site never writes.
        scratch.reset(num_samples, self.emit_provenance, self.config.liftover);
        let Scratch { gt, dp_gq, rnc, prov, has_observation, ad, pl, sb } = scratch;

        // Number of alleles (ref + ALTs) for revision, and the full width every
        // ref-fill AD vector below is built at (C++ `number: alleles` + `default_type:
        // zero` -- genotyper_utils.h:214-236 -- every sample's AD is full-R
        // zero-filled before any RNC-driven censoring, never ragged).
        let unified_ad_len = 1 + site.alt_alleles.len();

        // Build the coverage adapter once; finalize_call queries coverage by index
        // through it. The ref-fill loop below uses self.coverage directly.
        let coverage_adapter = CoverageAdapter {
            coverage: &self.coverage,
        };
        let translate_cfg = TranslateConfig {
            required_dp: self.config.required_dp,
            revise_genotypes: self.config.revise_genotypes,
            min_assumed_allele_frequency: self.config.min_assumed_allele_frequency,
            top_two_half_calls: self.config.top_two_half_calls,
            liftover: self.config.liftover,
        };

        // Pack a core SampleCall into the columnar arrays for one sample index.
        // DP cap: u32 -> u16 via min(65535) before passing to dp_gq_packed::pack
        // (which caps further at 510 for the 9-bit field). GQ cap: min(99) as u8
        // matches the old intermediate gq Vec and is re-applied inside pack too.
        // Provenance only written when emitted; prov buf is empty otherwise.
        let emit_provenance = self.emit_provenance;
        // Task 3 gating: `ad` is sized to `num_samples` only when `liftover` is on
        // (see `Scratch::reset`); when off it's length-0, so `ad[idx]` would panic
        // unless every write below is gated on the same flag.
        let liftover = self.config.liftover;
        let pack_call = |call: glnexus_core::translate::SampleCall,
                         idx: usize,
                         gt: &mut [u16],
                         rnc: &mut [u16],
                         dp_gq: &mut [u16],
                         prov: &mut [u8],
                         ad: &mut SiteSidecarField,
                         pl: &mut SiteSidecarField,
                         sb: &mut SiteSidecarField| {
            let o2u8 = |a: Option<usize>| a.map(|x| x as u8).unwrap_or(0xFF);
            gt[idx] = gt::pack(o2u8(call.gt.0), o2u8(call.gt.1));
            rnc[idx] = rnc_packed::pack(call.rnc[0], call.rnc[1]);
            dp_gq[idx] = dp_gq_packed::pack(
                call.dp.map(|d| d.min(65535) as u16),
                call.gq.map(|g| g.min(99) as u8),
            );
            if emit_provenance {
                prov[idx] = call.provenance;
            }
            if liftover {
                // A sample the censor rule withheld entirely (`None`) is simply never
                // `set`, leaving it at the `ABSENT` default -- the same null inner list
                // the old `field[idx] = None` produced.
                if let Some(slots) = call.ad {
                    ad.set_u32(idx, slots);
                }
                if let Some(slots) = call.pl {
                    pl.set(idx, slots);
                }
                if let Some(slots) = call.sb {
                    sb.set(idx, slots);
                }
            }
        };

        // Genotype every observed sample through core: the loader populates
        // record_views for each, and the entire WITH-observation decision (structural
        // split + pre-split revise + rd/PartialData/lost/total-DP/main/per-allele-gate/
        // normalize) lives in glnexus_core::translate, fed the RecordView bundles.
        // C++ genotype_site:779-785 dispatches monoallelic sites to the streamlined
        // translate_monoallelic instead of translate_genotypes; we mirror that here.
        // (The transition fallback over `sample_genotypes` was removed in Phase 2.)
        // Trace only target sites; the empty-set fast path keeps the no-trace
        // run allocation-free and byte-identical (the `None` arm below).
        let trace_this_site =
            !self.trace_positions.is_empty() && self.trace_positions.contains(&site.range.start);
        let mut site_traces: Vec<GenotypeTrace> = Vec::new();

        for &(sample_idx, ref views) in &site.record_views {
            let idx = sample_idx as usize;
            has_observation[idx] = true;
            let mut sample_trace =
                trace_this_site.then(|| GenotypeTrace::new(site.range.start, sample_idx));
            let trace_arg = sample_trace.as_mut();
            let call = if site.monoallelic {
                glnexus_core::translate::translate_monoallelic(
                    views,
                    site,
                    &coverage_adapter,
                    sample_idx,
                    &translate_cfg,
                    trace_arg,
                )
            } else {
                glnexus_core::translate::translate_genotypes(
                    views,
                    site,
                    &coverage_adapter,
                    sample_idx,
                    &translate_cfg,
                    trace_arg,
                )
            };
            pack_call(call, idx, gt, rnc, dp_gq, prov, ad, pl, sb);
            if let Some(t) = sample_trace {
                site_traces.push(t);
            }
        }

        // Fill in reference genotypes for samples without variant observations.
        // Monoallelic sites (het-only) can't assert REF presence from coverage
        // the way this arm does, so they take the `else` counterpart below
        // instead (Task 1 bug fix) -- it never writes `gt`, only the RNC
        // half-call reason (`I,I`/`1,1`).
        if !site.monoallelic {
            for idx in 0..num_samples {
                // Skip if sample has a variant observation
                if has_observation[idx] {
                    continue;
                }

                // Read the precomputed coverage cell for (sample idx, site site_idx).
                // Grid is sample-major: row = idx * num_sites, column = site_idx.
                // The value was filled by forward_scan_sample, which produces the same
                // result as query_range_with_input_non_called — just sequential vs random.
                if let Some((min_dp, sample_gq, is_input_non_called)) =
                    ref_cov_grid[idx * num_sites + site_idx].unpack()
                {
                    // InputNonCalled: ref coverage exists but came from a ./. block
                    // Per GLnexus algorithm: leave as MISSING (./.) instead of calling 0/0
                    if is_input_non_called {
                        // Still fill in DP to match GLnexus behavior; gq stays None, gt stays MISSING
                        dp_gq[idx] = dp_gq_packed::pack(Some(squeeze_dp(min_dp, self.config.squeeze)), None);
                        rnc[idx] = rnc_packed::pack('I', 'I');
                        if self.emit_provenance { prov[idx] = provenance::HOMREF_INPUT_NON_CALLED; }
                        // `ad` is empty when `liftover` is off (see `Scratch::reset`);
                        // an unconditional `ad[idx] = ...` would panic on that empty Vec.
                        // Pre-censor value is full-R zero-filled (C++ `default_type: zero`);
                        // 'I','I' is not a censoring RNC (censor_ad's P/M/U/O rule), so it
                        // passes through uncensored.
                        if liftover && let Some(slots) = ref_fill_ad(unified_ad_len, None, ['I', 'I'], false) {
                            ad.set_u32(idx, slots);
                        }
                        continue;
                    }

                    // Check depth requirement for calling HOM_REF
                    // Note: C++ GLnexus does NOT use min_gq for ref coverage inference,
                    // only required_dp (see genotyper.cc:410-426)
                    if self.config.required_dp == 0 || min_dp >= self.config.required_dp {
                        gt[idx] = gt::HOM_REF;
                        dp_gq[idx] = dp_gq_packed::pack(Some(squeeze_dp(min_dp, self.config.squeeze)), Some(sample_gq.min(99) as u8));
                        rnc[idx] = rnc_packed::pack('.', '.');
                        if self.emit_provenance { prov[idx] = provenance::HOMREF_CALLED; }
                        // Ref-fill AD is full-R zero-filled with the asserted REF depth at
                        // slot 0 (C++ `default_type: zero` -- genotyper_utils.h:214-236).
                        // Task 3: gated behind `liftover` -- off, no Vec is ever allocated here.
                        if liftover && let Some(slots) = ref_fill_ad(unified_ad_len, Some(min_dp), ['.', '.'], false) {
                            ad.set_u32(idx, slots);
                        }
                    }
                    // If depth insufficient, leave as MISSING; C++ still reports the bands' DP and GQ
                    else {
                        dp_gq[idx] = dp_gq_packed::pack(Some(squeeze_dp(min_dp, self.config.squeeze)), Some(sample_gq.min(99) as u8));
                        rnc[idx] = rnc_packed::pack('D', 'D');
                        if self.emit_provenance { prov[idx] = provenance::HOMREF_INSUFFICIENT_DEPTH; }
                        // `ad` is empty when `liftover` is off; see the input-non-called
                        // arm above for why this write must stay gated. Pre-censor value is
                        // full-R zero-filled (C++ zero-fills, it never had a real depth to
                        // report for this branch); 'D','D' is not a censoring RNC, so it
                        // passes through uncensored.
                        if liftover && let Some(slots) = ref_fill_ad(unified_ad_len, None, ['D', 'D'], false) {
                            ad.set_u32(idx, slots);
                        }
                    }
                }
                // No coverage at all: `ad[idx]` stays the `Scratch::reset` default of
                // `None`. This is provably identical to going through the same
                // zero-fill-then-censor path with the RNC this sample keeps (`rnc_packed::
                // MISSING` = `('M','M')`, `Scratch::reset`'s default): `censor_ad` always
                // maps `['M','M']` to `None` regardless of the pre-censor vector, so there
                // is nothing to build here.
            }
        } else {
            // Mono-specific ref-fill (Task 1 bug fix): the non-mono loop above
            // can assert HOM_REF because a full site's worth of ref-band coverage
            // implies the REF allele; a monoallelic (het-only) site can't make
            // that assertion, so this counterpart NEVER writes `gt` (it stays the
            // `Scratch::reset` MISSING default) and instead classifies the RNC
            // half-call reason the C++ `translate_monoallelic`/`genotype_site`
            // no-observation path (`genotyper.cc:791-819`) assigns from ref
            // coverage: `I,I` (InputNonCalled) or `1,1` (MonoallelicSite, no
            // `required_dp` gate -- C++ applies no rd term at mono, mirroring
            // `test_monoallelic_dispatch_half_call`'s rd-omission point above).
            for idx in 0..num_samples {
                if has_observation[idx] {
                    continue;
                }

                if let Some((min_dp, sample_gq, is_input_non_called)) =
                    ref_cov_grid[idx * num_sites + site_idx].unpack()
                {
                    let rnc_reason = if is_input_non_called { 'I' } else { '1' };
                    // Mono keeps GQ for InputNonCalled too (half_call whitelist at
                    // mono, genotyper.cc:813-819) -- unlike the non-mono arm above,
                    // which drops it because non-mono InputNonCalled is not a
                    // half-call.
                    dp_gq[idx] = dp_gq_packed::pack(
                        Some(squeeze_dp(min_dp, self.config.squeeze)),
                        Some(sample_gq.min(99) as u8),
                    );
                    rnc[idx] = rnc_packed::pack(rnc_reason, rnc_reason);
                    if self.emit_provenance {
                        prov[idx] = if is_input_non_called {
                            provenance::HOMREF_INPUT_NON_CALLED
                        } else {
                            provenance::HOMREF_MONOALLELIC
                        };
                    }
                    // Mono AD is REF-only-censored (half_call=true, mirroring
                    // `glnexus_core::translate::mono_no_call`): the pre-censor
                    // full-R zero-fill with `min_dp` at slot 0 always has slot 0
                    // wiped, producing the C++ mono shape `[None, Some(0)]` --
                    // NOT the non-mono `half_call=false` shape used above.
                    if liftover
                        && let Some(slots) =
                            ref_fill_ad(unified_ad_len, Some(min_dp), [rnc_reason, rnc_reason], true)
                    {
                        ad.set_u32(idx, slots);
                    }
                }
                // RefCov::NONE: `gt`/`dp_gq`/`rnc`/`ad` all stay at the
                // `Scratch::reset` MISSING default, matching C++ MissingData.
            }
        }

        // dp_gq is already fully populated: inline packs above for observed/ref samples,
        // and dp_gq_packed::MISSING (== pack(None, None)) from reset for untouched samples.
        // Clone the reused scratch buffers out into the owned per-site result.
        SiteGenotypes {
            gt: gt.clone(),
            dp_gq: dp_gq.clone(),
            rnc: rnc.clone(),
            prov: prov.clone(),
            traces: site_traces,
            // MOVED, not cloned: cloning the old nested shape re-allocated every cell a
            // second time. `Scratch::reset` rebuilds these for the next site.
            ad: std::mem::take(ad),
            pl: std::mem::take(pl),
            sb: std::mem::take(sb),
        }
    }

    /// Test-only wrapper: genotype one site with a fresh scratch. Keeps the existing
    /// unit tests (the byte-identical behavior guard) calling a single site.
    #[cfg(test)]
    fn genotype_site_columnar(&self, site: &UnifiedSite) -> SiteGenotypes {
        let mut scratch = Scratch::new();
        // Single-site grid (num_sites == 1) so the wrapper exercises the same
        // ref-fill-reads-grid path as the batch loop. grid[sample_idx * 1 + 0].
        let num_samples = self.sample_ids.len();
        let site_ranges = [(site.range.start as u32, site.range.end as u32)];
        let mut ref_cov_grid = vec![RefCov::NONE; num_samples];
        for sample_idx in 0..num_samples {
            self.coverage.forward_scan_sample(
                sample_idx as u32,
                &site_ranges,
                &mut ref_cov_grid[sample_idx..sample_idx + 1],
            );
        }
        self.genotype_site_columnar_into(&mut scratch, 0, site, &ref_cov_grid, 1)
    }
}

/// Genotype data for all samples at a single site
struct SiteGenotypes {
    /// Packed genotypes (u16): allele1 in low byte, allele2 in high byte
    gt: Vec<u16>,
    /// Packed DP+GQ (u16): DP in bits 7-15, GQ in bits 0-6
    dp_gq: Vec<u16>,
    /// Packed per-haplotype RNC (u16): reason for low-byte allele in low byte,
    /// reason for high-byte allele in high byte. See `rnc_packed`.
    rnc: Vec<u16>,
    /// Debug-only per-sample provenance tag (which branch produced the call).
    /// See `provenance`. Always computed; only serialized when enabled.
    prov: Vec<u8>,
    /// Debug-only per-sample decision traces for this site. Empty unless the
    /// site's start is in `trace_positions`; flattened into one stream after the
    /// parallel collect in the batch builder.
    traces: Vec<GenotypeTrace>,
    /// Per-slot-optional, unified-allele-indexed, C++-censored AD (Task 2), gated
    /// behind `liftover` (Task 3): sized for `num_samples` only when the genotyper's
    /// config has `liftover` enabled; when disabled it is empty (see `Scratch::reset`)
    /// — no per-site `num_samples`-length allocation on the default path. Consumed by
    /// the serial batch-builder's AD sidecar `RecordBatch`.
    ad: SiteSidecarField,
    /// Per-slot-optional, unified-allele-indexed, C++-censored PL (Stage 2b Task 2),
    /// gated behind `liftover` exactly like `ad`. Unlike `ad`, no no-observation branch
    /// (ref-fill hom-ref/insufficient-depth/no-coverage) ever populates a slot here —
    /// PL has no ref-band source, so those samples stay absent. Consumed by the serial
    /// batch-builder's sidecar `RecordBatch` alongside `ad`.
    pl: SiteSidecarField,
    /// Per-slot-optional SB (`Number=4`, positional) (Task 4), gated behind
    /// `liftover` exactly like `ad`/`pl`. Like `pl`, no no-observation branch
    /// (ref-fill hom-ref/insufficient-depth/no-coverage) ever populates a slot here —
    /// SB has no ref-band source, so those samples stay absent. Consumed by the serial
    /// batch-builder's sidecar `RecordBatch` alongside `ad`/`pl`.
    sb: SiteSidecarField,
}

/// One sample block's primary-column value buffers. The blocks partition the samples, so a
/// bucket's blocks fill in parallel — each one only ever touches its own buffers, and
/// `push_site` copies that block's contiguous sample range straight out of a site's
/// `SiteGenotypes`. Values land site-major, the same order the `FixedSizeListBuilder`s
/// appended them in, and the columns are non-nullable, so the finished arrays are identical
/// to the builder-produced ones.
struct BlockBuffers {
    block_start: usize,
    block_end: usize,
    gt: Vec<u16>,
    dp_gq: Vec<u16>,
    rnc: Vec<u16>,
    /// Empty, and never appended to, unless provenance is emitted.
    prov: Vec<u8>,
    emit_provenance: bool,
}

impl BlockBuffers {
    fn new(block_start: usize, block_end: usize, num_sites: usize, emit_provenance: bool) -> Self {
        let capacity = num_sites.saturating_mul(block_end - block_start);
        Self {
            block_start,
            block_end,
            gt: Vec::with_capacity(capacity),
            dp_gq: Vec::with_capacity(capacity),
            rnc: Vec::with_capacity(capacity),
            prov: if emit_provenance { Vec::with_capacity(capacity) } else { Vec::new() },
            emit_provenance,
        }
    }

    /// `block_end <= num_samples` holds by construction (the caller clamps it), and every
    /// `SiteGenotypes` scalar vec is `num_samples` long (`Scratch::reset`), so these slices
    /// are always in bounds.
    fn push_site(&mut self, genotypes: &SiteGenotypes) {
        let range = self.block_start..self.block_end;
        self.gt.extend_from_slice(&genotypes.gt[range.clone()]);
        self.dp_gq.extend_from_slice(&genotypes.dp_gq[range.clone()]);
        self.rnc.extend_from_slice(&genotypes.rnc[range.clone()]);
        if self.emit_provenance {
            self.prov.extend_from_slice(&genotypes.prov[range]);
        }
    }

    /// Append this block's `FixedSizeList` columns to `columns` in schema order
    /// (gt, dp_gq, rnc, then prov when emitted).
    fn finish_into(self, columns: &mut Vec<ArrayRef>) -> arrow::error::Result<()> {
        let block_size = (self.block_end - self.block_start) as i32;
        let u16_field = Arc::new(Field::new("item", DataType::UInt16, false));
        for values in [self.gt, self.dp_gq, self.rnc] {
            columns.push(Arc::new(FixedSizeListArray::try_new(
                u16_field.clone(),
                block_size,
                Arc::new(UInt16Array::from(values)),
                None,
            )?));
        }
        if self.emit_provenance {
            columns.push(Arc::new(FixedSizeListArray::try_new(
                Arc::new(Field::new("item", DataType::UInt8, false)),
                block_size,
                Arc::new(UInt8Array::from(self.prov)),
                None,
            )?));
        }
        Ok(())
    }
}

/// One site's per-sample values for one liftover sidecar field (AD, PL, or SB).
///
/// Every present sample's slots live in one shared `values` run. The shape this replaces
/// was `Vec<Option<Vec<Option<i32>>>>`, which cost 8 B per slot (`i32` has no invalid bit
/// pattern, so `Option<i32>` spends a whole word on the discriminant) plus a separate heap
/// block per (site, sample, field) cell — and paid for both twice, since building a site
/// into `Scratch` was followed by a deep `.clone()` into `SiteGenotypes`. Freeing those
/// blocks cost more than building them, which is why the batch builder drops a chunk across
/// the rayon pool. Flat, a slot is 4 B + 1 validity bit and a whole site-field is a handful
/// of allocations.
///
/// Runs are appended in producer order, not sample order: the observed-sample loop and the
/// ref-fill loop interleave over disjoint samples. `starts` is the indirection that lets a
/// sample be written whenever its producer runs and still be read back in sample order by
/// [`SidecarPart::build`].
#[derive(Debug)]
struct SiteSidecarField {
    values: Vec<i32>,
    /// One bit per entry in `values`. A null slot still occupies its `values` entry as a
    /// zero, matching `Int32Builder::append_null`.
    value_valid: BooleanBufferBuilder,
    /// Where each sample's run starts in `values`, or `ABSENT` when the sample has no data
    /// at all (the sidecar's null inner list).
    starts: Vec<usize>,
    lens: Vec<u32>,
    /// Whether each sample's run holds a null slot, so `SidecarPart::build` can report
    /// `value_has_null` for its own sample block. A block-inexact flag would materialize a
    /// null buffer arrow otherwise elides, changing the written bytes.
    run_has_null: Vec<bool>,
}

impl Default for SiteSidecarField {
    fn default() -> Self {
        Self::new(0)
    }
}

impl SiteSidecarField {
    const ABSENT: usize = usize::MAX;

    /// `BooleanBufferBuilder::new(0)` allocates nothing (`MutableBuffer` hands back a
    /// dangling pointer for a zero-size layout), so the non-liftover path — which resets to
    /// `new(0)` every site — stays allocation-free.
    fn new(num_samples: usize) -> Self {
        Self {
            values: Vec::new(),
            value_valid: BooleanBufferBuilder::new(0),
            starts: vec![Self::ABSENT; num_samples],
            lens: vec![0; num_samples],
            run_has_null: vec![false; num_samples],
        }
    }

    /// Whether the field was sized for no samples at all — the shape `Scratch::reset` leaves
    /// behind when `liftover` is off. Asserted by the gating tests.
    #[cfg(test)]
    fn is_empty(&self) -> bool {
        self.starts.is_empty()
    }

    /// Record `slots` as `sample_idx`'s run. Writing a sample twice appends a second run and
    /// repoints the sample at it, orphaning the first inside `values` — last-write-wins,
    /// matching the `field[idx] = ...` assignment this replaces. Each producer writes a
    /// given sample at most once, so nothing is orphaned in practice.
    fn set<I: IntoIterator<Item = Option<i32>>>(&mut self, sample_idx: usize, slots: I) {
        if sample_idx >= self.starts.len() {
            return;
        }
        let start = self.values.len();
        let mut len = 0u32;
        let mut has_null = false;
        for slot in slots {
            match slot {
                Some(value) => {
                    self.values.push(value);
                    self.value_valid.append(true);
                }
                None => {
                    self.values.push(0);
                    self.value_valid.append(false);
                    has_null = true;
                }
            }
            len += 1;
        }
        // The three Vecs are the same length by construction, so the bound check above
        // covers all of them.
        self.starts[sample_idx] = start;
        self.lens[sample_idx] = len;
        self.run_has_null[sample_idx] = has_null;
    }

    /// `set` for the `u32`-slot AD builders, casting per slot on the way in so no throwaway
    /// `Vec<Option<i32>>` is materialized first.
    fn set_u32(&mut self, sample_idx: usize, slots: Vec<Option<u32>>) {
        self.set(sample_idx, slots.into_iter().map(|s| s.map(|d| d as i32)));
    }

    /// `sample_idx`'s slot values plus the bit offset of its validity run (`value_valid` is
    /// parallel to `values`), or `None` when the sample has no data.
    fn run(&self, sample_idx: usize) -> Option<(&[i32], usize)> {
        let start = *self.starts.get(sample_idx)?;
        if start == Self::ABSENT {
            return None;
        }
        let len = *self.lens.get(sample_idx)? as usize;
        Some((self.values.get(start..start + len)?, start))
    }

    /// Reconstitute one sample's slots in the `Option<Vec<Option<i32>>>` shape this field
    /// replaced, for assertions. The production path reads runs directly.
    #[cfg(test)]
    fn get(&self, sample_idx: usize) -> Option<Vec<Option<i32>>> {
        let (slots, bit_offset) = self.run(sample_idx)?;
        Some(
            (0..slots.len())
                .map(|i| {
                    self.value_valid
                        .get_bit(bit_offset + i)
                        .then(|| slots.get(i).copied())
                        .flatten()
                })
                .collect(),
        )
    }
}

/// One site's contribution to a `List<List<Int32>>` sidecar column, built by the per-site
/// parallel pass. Holds exactly what the nested `ListBuilder` pair would have appended: the
/// flat slot values (a null slot contributes a `0`, matching `Int32Builder::append_null`,
/// which advances the values buffer by a zeroed element), their validity bits, one inner-list
/// length per sample, and the inner-list validity bits (a sample with no data at all is a
/// null inner list).
struct SidecarPart {
    values: Vec<i32>,
    value_valid: BooleanBuffer,
    value_has_null: bool,
    inner_lens: Vec<i32>,
    inner_valid: BooleanBuffer,
    inner_has_null: bool,
}

impl SidecarPart {
    /// Slice `field` down to the samples in `range` (one output sample block). Each present
    /// sample contributes an `extend_from_slice` and one packed-bit range copy rather than a
    /// per-slot `Option` walk.
    fn build(field: &SiteSidecarField, range: std::ops::Range<usize>) -> Self {
        let mut values = Vec::new();
        let mut value_valid = BooleanBufferBuilder::new(0);
        let mut value_has_null = false;
        let mut inner_lens = Vec::with_capacity(range.len());
        let mut inner_valid = BooleanBufferBuilder::new(range.len());
        let mut inner_has_null = false;
        let field_valid_bits = field.value_valid.as_slice();
        for sample_idx in range {
            match field.run(sample_idx) {
                Some((slots, bit_offset)) => {
                    values.extend_from_slice(slots);
                    value_valid
                        .append_packed_range(bit_offset..bit_offset + slots.len(), field_valid_bits);
                    value_has_null |= field.run_has_null.get(sample_idx).copied().unwrap_or(false);
                    inner_lens.push(slots.len() as i32);
                    inner_valid.append(true);
                }
                None => {
                    inner_lens.push(0);
                    inner_valid.append(false);
                    inner_has_null = true;
                }
            }
        }
        Self {
            values,
            value_valid: value_valid.finish(),
            value_has_null,
            inner_lens,
            inner_valid: inner_valid.finish(),
            inner_has_null,
        }
    }
}

/// A whole bucket's `List<List<Int32>>` sidecar column, accumulated across the build's chunks.
/// Merging one site's [`SidecarPart`] is an `extend_from_slice` plus two packed-bit range
/// copies, so what remains serial in the sidecar build is memcpy-bound rather than per-cell.
struct SidecarAccum {
    values: Vec<i32>,
    value_valid: BooleanBufferBuilder,
    value_has_null: bool,
    /// Starts at `[0]`, then one entry per (site, sample) inner list.
    inner_offsets: Vec<i32>,
    inner_valid: BooleanBufferBuilder,
    inner_has_null: bool,
    /// Inner-list count per site — the outer list's row lengths. Taken from each part rather
    /// than assumed to be `num_samples`, so a short per-site vec stays faithful.
    outer_lens: Vec<usize>,
}

impl SidecarAccum {
    fn new(num_sites: usize, num_samples: usize) -> Self {
        let inner_entries = num_sites.saturating_mul(num_samples);
        let mut inner_offsets = Vec::with_capacity(inner_entries + 1);
        inner_offsets.push(0);
        Self {
            values: Vec::new(),
            value_valid: BooleanBufferBuilder::new(0),
            value_has_null: false,
            inner_offsets,
            inner_valid: BooleanBufferBuilder::new(inner_entries),
            inner_has_null: false,
            outer_lens: Vec::with_capacity(num_sites),
        }
    }

    /// Fails rather than wrapping when the accumulated value count would exceed an `i32`
    /// offset. `List<Int32>` offsets are i32 and release builds do not check overflow
    /// (`[profile.release]` sets no `overflow-checks`), so an unguarded `running += len`
    /// silently wraps negative and `OffsetBuffer::new` in `finish` then panics on
    /// non-monotonic offsets — hours into a run, from inside arrow, with nothing pointing
    /// back at the bucket that caused it. A dense multiallelic bucket reaches this: PL is
    /// `num_genotypes(K)` slots per cell, so block_samples × sites × K²/2 grows fast.
    fn merge(&mut self, part: SidecarPart) -> arrow::error::Result<()> {
        self.values.extend_from_slice(&part.values);
        self.value_valid
            .append_packed_range(0..part.value_valid.len(), part.value_valid.values());
        self.value_has_null |= part.value_has_null;
        // Accumulate in i64 so the bound check itself cannot overflow.
        let mut running = self.inner_offsets.last().copied().unwrap_or(0) as i64;
        for len in &part.inner_lens {
            running += *len as i64;
            if running > i32::MAX as i64 {
                return Err(arrow::error::ArrowError::InvalidArgumentError(format!(
                    "liftover sidecar exceeds i32 list offsets ({running} values in one sample \
                     block); lower --mem-gbytes so width-aware bucketing packs fewer sites per \
                     bucket, or reduce the samples-per-block width"
                )));
            }
            self.inner_offsets.push(running as i32);
        }
        self.inner_valid
            .append_packed_range(0..part.inner_lens.len(), part.inner_valid.values());
        self.inner_has_null |= part.inner_has_null;
        self.outer_lens.push(part.inner_lens.len());
        Ok(())
    }

    /// `slot_field` wraps the Int32 values and `sample_field` the per-sample inner list; both
    /// must be the exact `Field`s `sidecar_schema()` declares or `RecordBatch::try_new` rejects
    /// the batch. A null buffer is materialized only when a null was actually appended,
    /// mirroring `NullBufferBuilder`'s laziness so the arrays match the builder-produced ones.
    fn finish(
        mut self,
        slot_field: FieldRef,
        sample_field: FieldRef,
    ) -> arrow::error::Result<ArrayRef> {
        let value_nulls = if self.value_has_null {
            Some(NullBuffer::new(self.value_valid.finish()))
        } else {
            None
        };
        let values = Int32Array::try_new(ScalarBuffer::from(self.values), value_nulls)?;
        let inner_nulls = if self.inner_has_null {
            Some(NullBuffer::new(self.inner_valid.finish()))
        } else {
            None
        };
        let inner = ListArray::try_new(
            slot_field,
            OffsetBuffer::new(ScalarBuffer::from(self.inner_offsets)),
            Arc::new(values),
            inner_nulls,
        )?;
        Ok(Arc::new(ListArray::try_new(
            sample_field,
            OffsetBuffer::from_lengths(self.outer_lens),
            Arc::new(inner),
            None,
        )?))
    }
}

/// Reusable per-site working buffers, threaded through `map_init` so the parallel
/// genotyping loop allocates them once per rayon worker instead of once per site.
/// `reset(num_samples, emit_provenance, liftover)` MUST be called at the top of
/// every site: a bare `clear()` would leak the previous site's values into samples
/// the current site never writes. After reset, every buffer holds its
/// MISSING/default for all `num_samples` entries — byte-identical to the old
/// `vec![DEFAULT; num_samples]` — EXCEPT `ad`, which is only sized to
/// `num_samples` when `liftover` is on; when off it stays length-0, so no
/// `num_samples`-length Vec is allocated/cloned per site on the default path
/// (Task 3 gating gap: this used to run unconditionally, an O(cells) allocation
/// at production scale).
struct Scratch {
    gt: Vec<u16>,
    dp_gq: Vec<u16>,
    rnc: Vec<u16>,
    /// Populated only when provenance is emitted; otherwise left empty.
    prov: Vec<u8>,
    has_observation: Vec<bool>,
    /// Per-slot-optional unified AD (Task 2); see `SiteGenotypes.ad`. Sized for
    /// `num_samples` only when `liftover` is on, else empty (see `reset`).
    ad: SiteSidecarField,
    /// Per-slot-optional unified PL (Stage 2b Task 2); see `SiteGenotypes.pl`.
    /// Sized for `num_samples` only when `liftover` is on, else empty (see `reset`).
    pl: SiteSidecarField,
    /// Per-slot-optional SB (Task 4); see `SiteGenotypes.sb`. Sized for
    /// `num_samples` only when `liftover` is on, else empty (see `reset`).
    sb: SiteSidecarField,
}

impl Scratch {
    fn new() -> Self {
        Self {
            gt: Vec::new(),
            dp_gq: Vec::new(),
            rnc: Vec::new(),
            prov: Vec::new(),
            has_observation: Vec::new(),
            ad: SiteSidecarField::default(),
            pl: SiteSidecarField::default(),
            sb: SiteSidecarField::default(),
        }
    }

    fn reset(&mut self, num_samples: usize, emit_provenance: bool, liftover: bool) {
        self.gt.clear();
        self.gt.resize(num_samples, gt::MISSING);
        self.dp_gq.clear();
        self.dp_gq.resize(num_samples, dp_gq_packed::MISSING);
        self.rnc.clear();
        self.rnc.resize(num_samples, rnc_packed::MISSING);
        self.has_observation.clear();
        self.has_observation.resize(num_samples, false);
        self.prov.clear();
        if emit_provenance {
            self.prov.resize(num_samples, provenance::MISSING);
        }
        // Rebuilt rather than cleared: `genotype_site_columnar_into` MOVES these into its
        // `SiteGenotypes` (the scalars above are cloned out, so they keep their capacity),
        // and `new(0)` on the non-liftover path allocates nothing.
        let sidecar_samples = if liftover { num_samples } else { 0 };
        self.ad = SiteSidecarField::new(sidecar_samples);
        self.pl = SiteSidecarField::new(sidecar_samples);
        self.sb = SiteSidecarField::new(sidecar_samples);
    }
}

/// The two nested `Field`s used by the AD sidecar's `List<List<Int32>>` column:
/// Cap on a single streaming-build chunk's intermediate `SiteGenotypes` footprint. The
/// genotype+build loop holds one chunk's PL/AD/SB Vecs resident at a time rather than the
/// whole bucket's (the collect-then-build peak). 1 GiB balances the memory bound against
/// per-chunk parallel efficiency; narrow/non-liftover buckets stay a single chunk.
const CHUNK_INTERMEDIATE_CAP_BYTES: u64 = 1024 * 1024 * 1024;
/// Fixed intermediate `SiteGenotypes` bytes per (site, sample) — the gt/dp_gq/rnc/prov
/// scalars plus `SiteSidecarField`'s per-sample `starts`/`lens`/`run_has_null` bookkeeping
/// (13 B × 3 fields). Only used to size streaming-build chunks; deliberately generous so the
/// cap is a true ceiling.
const SITEGENO_BASE_BYTES: u64 = 64;
/// Intermediate bytes per PL/AD slot in `SiteGenotypes`: 4 B of `i32` plus a validity bit,
/// rounded up. A liftover site adds `num_genotypes(K)` PL slots + `K` AD slots per sample.
/// This was 8 while slots were `Option<i32>`; the flat `SiteSidecarField` halved it, so the
/// same `CHUNK_INTERMEDIATE_CAP_BYTES` now holds about twice the sites per chunk.
const SITEGENO_SLOT_BYTES: u64 = 5;

/// Chunk lengths (in sites) for the streaming genotype-build: each chunk's intermediate
/// `SiteGenotypes` footprint (`num_samples` × the per-site slot cost) is kept ≤ `cap_bytes`,
/// so the build holds one chunk resident instead of the whole bucket. Every chunk has ≥ 1
/// site (a single site wider than the cap is its own chunk). With liftover off — or on
/// narrow sites — the whole bucket collapses to one chunk, matching the old single build.
/// The lengths sum to `sites.len()` and partition it in ascending order (byte-identical
/// output). An empty bucket yields an empty list (the caller runs zero chunk iterations).
pub(crate) fn build_chunk_lens(
    sites: &[UnifiedSite],
    num_samples: usize,
    liftover: bool,
    cap_bytes: u64,
) -> Vec<usize> {
    let samples = (num_samples.max(1)) as u64;
    let mut lens: Vec<usize> = Vec::new();
    let mut acc: u64 = 0;
    let mut len: usize = 0;
    for site in sites {
        let k = 1 + site.alt_alleles.len();
        let per_sample = if liftover {
            let slots =
                glnexus_core::types::diploid::num_genotypes(k) as u64 + k as u64;
            SITEGENO_BASE_BYTES + SITEGENO_SLOT_BYTES * slots
        } else {
            SITEGENO_BASE_BYTES
        };
        let site_bytes = per_sample.saturating_mul(samples);
        // Close the current chunk before adding a site that would push it over the cap, but
        // never emit a zero-length chunk (a lone over-cap site becomes its own chunk).
        if len > 0 && acc.saturating_add(site_bytes) > cap_bytes {
            lens.push(len);
            acc = 0;
            len = 0;
        }
        acc = acc.saturating_add(site_bytes);
        len += 1;
    }
    if len > 0 {
        lens.push(len);
    }
    lens
}

/// the per-slot Int32 field (nullable — a missing AD slot) and the per-sample
/// List field wrapping it (nullable — a sample with no AD data at all). Shared
/// by `sidecar_schema()` and the sidecar `ListBuilder` setup so the schema and
/// the builder-produced array types can never drift apart (`RecordBatch::try_new`
/// requires exact nested-field equality, including names and nullability).
fn ad_sidecar_fields() -> (Arc<Field>, Arc<Field>) {
    let slot_field = Arc::new(Field::new("item", DataType::Int32, true));
    let sample_field = Arc::new(Field::new("item", DataType::List(slot_field.clone()), true));
    (slot_field, sample_field)
}

/// The `pl` sidecar column's nested `Field`s (Stage 2b Task 2). Same
/// `List<List<Int32>>` shape and nullability as `ad_sidecar_fields()` -- PL just
/// reuses it under its own name so `sidecar_schema()`/the `pl_builder` setup stay
/// in lockstep the same way the AD pair does, without duplicating the literal
/// `Field` construction.
fn pl_sidecar_fields() -> (Arc<Field>, Arc<Field>) {
    ad_sidecar_fields()
}

/// The `sb` sidecar column's nested `Field`s (Task 4, Stage 2c). Same
/// `List<List<Int32>>` shape and nullability as `ad_sidecar_fields()` -- SB just
/// reuses it under its own name, same reasoning as `pl_sidecar_fields()` above.
fn sb_sidecar_fields() -> (Arc<Field>, Arc<Field>) {
    ad_sidecar_fields()
}

/// Arrow schema for the optional AD+PL+SB sidecar `RecordBatch` (`--liftover-fields`,
/// Task 3 (AD) / Stage 2b Task 2 (PL) / Task 4 (SB)): one row per site, row-group-aligned
/// with the primary genotype batch. `ad`, `pl`, and `sb` are all `List<List<Int32>>` —
/// outer = one entry per sample (nullable: a null entry means that sample has no
/// AD/PL/SB data at all), inner = that sample's per-slot unified-allele-indexed
/// value (nullable: a null slot is the BCF missing `.` sentinel, e.g. a
/// C++-censored REF depth for AD, or an unpushed unified-G slot for PL; SB is
/// positional rather than allele-indexed but shares the same nullable-inner shape).
pub fn sidecar_schema(num_samples: usize) -> Arc<Schema> {
    sidecar_schema_with_block_size(num_samples, DEFAULT_SAMPLES_PER_BLOCK)
}

/// The sidecar is split into per-sample blocks on the SAME boundaries as the primary
/// (`schema_with_block_size`), i.e. `ad_block_i`/`pl_block_i`/`sb_block_i` each covering
/// `[i*samples_per_block, ..)`.
///
/// Why blocked: Parquet's unit of encode parallelism is the leaf column. Unblocked, the sidecar
/// was 3 leaf columns against the primary's `2 + 3*blocks` (245 at 80k), and nested
/// `List<List<Int32>>` is far more expensive per value to encode than the primary's
/// `FixedSizeList<u16>` (it computes repetition/definition levels per slot) — so once the Arrow
/// build was parallelized the sidecar writer became the whole of Phase G's critical path
/// (write-stall 148s -> 388s = 54% at 80k, while the producer got 2.10x faster). Blocking gives
/// it the primary's column count, so its encode fans out the same way, and it lets the per-block
/// builds run in parallel too. It also matches the primary's sample-subsetting locality: reading
/// one block's samples no longer touches every other sample's slots.
pub fn sidecar_schema_with_block_size(
    num_samples: usize,
    samples_per_block: usize,
) -> Arc<Schema> {
    let num_blocks = num_sample_blocks(num_samples, samples_per_block);
    let mut fields = vec![
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
    ];
    for block_idx in 0..num_blocks {
        let (_slot_field, sample_field) = ad_sidecar_fields();
        let (_pl_slot_field, pl_sample_field) = pl_sidecar_fields();
        let (_sb_slot_field, sb_sample_field) = sb_sidecar_fields();
        fields.push(Field::new(
            format!("ad_block_{block_idx}"),
            DataType::List(sample_field),
            false,
        ));
        fields.push(Field::new(
            format!("pl_block_{block_idx}"),
            DataType::List(pl_sample_field),
            false,
        ));
        fields.push(Field::new(
            format!("sb_block_{block_idx}"),
            DataType::List(sb_sample_field),
            false,
        ));
    }
    Arc::new(Schema::new(fields))
}

/// Squeeze DP to power of 2 for storage efficiency
#[inline]
fn squeeze_dp(dp: u32, squeeze: bool) -> u16 {
    let dp = dp.min(65535) as u16;
    if !squeeze {
        return dp;
    }

    // Round down to nearest power of 2
    if dp == 0 {
        0
    } else {
        1u16 << (15 - dp.leading_zeros())
    }
}

/// Full-R zero-filled ref-fill AD (C++ `default_type: zero`, `genotyper_utils.h:
/// 214-236`) for a no-observation sample, censored by the shared C++-mirrored rule
/// (`glnexus_core::translate::censor_ad`) keyed on the RNC this ref-fill branch is
/// about to assign. `ref_depth` sets slot 0 (`Some(min_dp)` for a called hom-ref
/// fill; `None`/zero for InputNonCalled and insufficient-depth, which never had a
/// real depth to report at this layer); every other slot is zero. Every ref-fill
/// AD is built through this one function so the pre-censor shape (full-R,
/// zero-filled, never ragged or bare-per-slot-`None`) and the censor rule stay
/// identical across all no-observation branches.
///
/// `half_call` selects the censor shape: `false` (the non-mono Loop B call
/// sites) leaves slot 0 alone for non-censoring RNCs (`[Some(ref_depth), ...
/// zeros]`); `true` (the mono ref-fill branch below, mirroring `mono_no_call`
/// in `glnexus_core::translate`) always wipes slot 0, producing the C++ mono
/// half-call shape `[None, Some(0)]`. Never call this with `half_call: false`
/// expecting a REF-censored result -- that combination is the Task 1 AD trap.
fn ref_fill_ad(
    unified_len: usize,
    ref_depth: Option<u32>,
    rnc: [char; 2],
    half_call: bool,
) -> Option<Vec<Option<u32>>> {
    let mut raw: Vec<Option<u32>> = vec![Some(0); unified_len];
    if let Some(slot0) = raw.get_mut(0) {
        *slot0 = Some(ref_depth.unwrap_or(0));
    }
    glnexus_core::translate::censor_ad(Some(raw), rnc, half_call)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a `SiteSidecarField` from the per-sample `Option<Vec<Option<i32>>>` shape the
    /// sidecar tests express their expectations in, so those literals stay readable while
    /// the assertions run against the flat layout the genotyper actually fills.
    fn field_from_entries(entries: &[Option<Vec<Option<i32>>>]) -> SiteSidecarField {
        let mut field = SiteSidecarField::new(entries.len());
        for (sample_idx, entry) in entries.iter().enumerate() {
            if let Some(slots) = entry {
                field.set(sample_idx, slots.iter().copied());
            }
        }
        field
    }

    /// The whole reason `SiteSidecarField` indirects through `starts` instead of appending
    /// in sample order: the observed-sample loop walks `record_views` (arbitrary order) and
    /// the ref-fill loop walks `0..num_samples`, so runs land in `values` interleaved. A
    /// part must still read them back in sample order, with the untouched sample absent.
    #[test]
    fn sidecar_field_reads_back_in_sample_order_after_out_of_order_writes() {
        let mut field = SiteSidecarField::new(4);
        field.set(3, [Some(30), None]);
        field.set(0, [Some(10), Some(11)]);
        field.set(2, [None, Some(22)]);

        assert_eq!(field.get(0), Some(vec![Some(10), Some(11)]));
        assert_eq!(field.get(1), None, "never written -> absent");
        assert_eq!(field.get(2), Some(vec![None, Some(22)]));
        assert_eq!(field.get(3), Some(vec![Some(30), None]));

        let part = SidecarPart::build(&field, 0..4);
        assert_eq!(part.inner_lens, vec![2, 0, 2, 2], "absent sample contributes no slots");
        assert_eq!(
            part.values,
            vec![10, 11, 0, 22, 30, 0],
            "values are emitted in SAMPLE order, not the order they were written; a null \
             slot still occupies its entry as a zero"
        );
        assert!(part.inner_has_null, "sample 1 is a null inner list");
        assert!(part.value_has_null, "samples 2 and 3 each carry a null slot");

        // A block that spans only fully-populated, fully-valid samples must report no
        // nulls of its own -- a field-wide flag would materialize a null buffer here.
        let dense_block = SidecarPart::build(&field, 0..1);
        assert!(!dense_block.value_has_null, "block 0..1 has no null slot");
        assert!(!dense_block.inner_has_null, "block 0..1 has no absent sample");
    }

    /// Build a single-record `RecordView` bundle reproducing a one-record sample
    /// (gt 0/1, no PL). The loader's structural decision over one record yields the
    /// same `SampleGenotype` `finalize_call` used to receive directly via the (removed)
    /// fallback — so these tests now exercise the live `translate_genotypes` path.
    /// `lost_alt`: false = clean 0/1 (allele 1 -> unified 1); true = allele 1 is a
    /// same-position lost allele (unmapped + `lost`), reproducing rnc `['.','L']`.
    fn rv_bundle(
        sample_idx: u32,
        lost_alt: bool,
        ref_ad: u32,
        alt_ad: u32,
        dp: u32,
        gq: u32,
        range: (u64, u64),
    ) -> (u32, Vec<glnexus_core::translate::RecordView>) {
        let allele_map = if lost_alt { vec![0, -1] } else { vec![0, 1] };
        let view = glnexus_core::translate::RecordView {
            gt: (0, 1),
            allele_map,
            lost: vec![false, lost_alt],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: glnexus_core::translate::AlleleDepths {
                reference: Some(ref_ad),
                alt: vec![Some(alt_ad)],
            },
            primary_alt_ad: Some(alt_ad),
            dp: Some(dp),
            gq: Some(gq),
            qual: None,
            calls_star: false,
            sb: None,
            range,
        };
        (sample_idx, vec![view])
    }

    #[test]
    fn test_squeeze_dp() {
        assert_eq!(squeeze_dp(0, true), 0);
        assert_eq!(squeeze_dp(1, true), 1);
        assert_eq!(squeeze_dp(2, true), 2);
        assert_eq!(squeeze_dp(3, true), 2);
        assert_eq!(squeeze_dp(4, true), 4);
        assert_eq!(squeeze_dp(5, true), 4);
        assert_eq!(squeeze_dp(30, true), 16);
        assert_eq!(squeeze_dp(32, true), 32);
        assert_eq!(squeeze_dp(100, true), 64);

        // Without squeeze
        assert_eq!(squeeze_dp(30, false), 30);
        assert_eq!(squeeze_dp(100, false), 100);
    }

    #[test]
    fn test_rnc_population() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::rnc_packed;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        // s2 has reference coverage but with depth 0 over the site.
        let mut coverage = RegionRefCoverage::new();
        coverage
            .get_or_insert(samples[2].clone(), 0)
            .add_interval(100, 101, 0, 0);
        // s3 has no coverage at all.

        let config = GenotyperConfig::default(); // required_dp = 1
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: clean 0/1 with sufficient per-allele depth -> both haplotypes called.
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));
        // s1: 0/1 but ALT allele has depth 0 -> per-allele filter drops the ALT slot.
        site.record_views.push(rv_bundle(1, false, 5, 0, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);

        // s0: both haplotypes called -> N_A on both.
        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('.', '.'), "s0");

        // s1: one haplotype no-called for insufficient depth.
        let (a, b) = rnc_packed::unpack(result.rnc[1]);
        assert!(
            [a, b].contains(&'D') && [a, b].contains(&'.'),
            "s1 expected one 'D' and one '.', got {:?}",
            (a, b)
        );

        // s2: reference coverage depth (0) below required_dp -> InsufficientDepth.
        assert_eq!(rnc_packed::unpack(result.rnc[2]), ('D', 'D'), "s2");

        // s3: no coverage at all -> MissingData.
        assert_eq!(rnc_packed::unpack(result.rnc[3]), ('M', 'M'), "s3");
    }

    // C++ reports the band's GQ on a coverage-only InsufficientDepth no-call too
    // (update_format_fields over all_records; DD is not censored); we left it blank.
    #[test]
    fn coverage_only_insufficient_depth_keeps_the_band_gq() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::rnc_packed;

        let samples: Vec<Arc<str>> = vec!["s0".into()];
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[0].clone(), 0).add_interval(100, 101, 0, 7);
        let genotyper = ColumnarGenotyper::new(coverage, samples, GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        let result = genotyper.genotype_site_columnar(&site);

        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('D', 'D'));
        assert_eq!(dp_gq_packed::unpack(result.dp_gq[0]), (Some(0), Some(7)));
    }

    #[test]
    fn test_lost_halfcall_respects_depth_gate() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into()];
        let genotyper =
            ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        // Same-position lost allele on hap1; the REF hap has zero allele depth.
        // No PL -> revision skipped -> lost-allele half-call branch.
        site.record_views.push(rv_bundle(0, true, 0, 5, 5, 30, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);
        assert_eq!(
            result.gt[0],
            gt::MISSING,
            "REF half-call with AD[0]=0 must be no-called by the depth gate"
        );
    }

    #[test]
    fn test_provenance_population() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::provenance;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        let mut coverage = RegionRefCoverage::new();
        coverage
            .get_or_insert(samples[2].clone(), 0)
            .add_interval(100, 101, 0, 0); // depth 0 -> insufficient
        // s3 has no coverage.

        let genotyper =
            ColumnarGenotyper::new(coverage, samples.clone(), GenotyperConfig::default())
                .with_provenance(true);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: clean call via the main path.
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));
        // s1: one same-position lost allele, no PL -> lost-allele half-call branch.
        site.record_views.push(rv_bundle(1, true, 5, 0, 5, 30, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);
        assert_eq!(result.prov[0], provenance::MAIN_CALL, "s0 main path");
        assert_eq!(
            result.prov[1],
            provenance::LOST_HALFCALL,
            "s1 lost-allele half-call branch"
        );
        assert_eq!(
            result.prov[2],
            provenance::HOMREF_INSUFFICIENT_DEPTH,
            "s2 hom-ref fill depth-insufficient"
        );
        assert_eq!(result.prov[3], provenance::MISSING, "s3 no coverage");
    }

    /// Task 2: per-slot-optional unified AD carried index-major on `SiteGenotypes.ad`,
    /// exercised across the three genotyping paths a non-monoallelic site can take for
    /// a sample: observed-variant (pack_call), ref-fill hom-ref, ref-fill
    /// insufficient-depth, and no-coverage. Requires `liftover: true` (Task 3 gates
    /// AD computation behind it; off is covered by `test_ad_population_liftover_off`).
    #[test]
    fn test_ad_population() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        // s1: full ref-band coverage, dp=12 >= required_dp -> hom-ref ref-fill.
        // s2: ref-band coverage but dp=0 < required_dp -> insufficient depth.
        // s3: no coverage at all -> stays MISSING.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 101, 12, 40);
        coverage.get_or_insert(samples[2].clone(), 0).add_interval(100, 101, 0, 0);

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() }; // required_dp = 1
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: observed clean 0/1, ref_ad=5, alt_ad=3 -> unified AD [5,3], uncensored
        // (rnc ['.','.'], not a half-call).
        site.record_views.push(rv_bundle(0, false, 5, 3, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);

        assert_eq!(result.ad.get(0), Some(vec![Some(5), Some(3)]), "s0 observed unified AD");
        assert_eq!(
            result.ad.get(1),
            Some(vec![Some(12), Some(0)]),
            "s1 hom-ref ref-fill AD = [min_dp, 0]"
        );
        // s2: RNC 'D','D' is not a censoring RNC (censor_ad's P/M/U/O rule), so the
        // full-R zero-filled pre-censor AD (C++ `default_type: zero`) passes through.
        assert_eq!(
            result.ad.get(2),
            Some(vec![Some(0), Some(0)]),
            "s2 insufficient depth -> full-R zero-filled AD, uncensored"
        );
        // s3: no ref-band coverage at all -> RNC stays MissingData ('M','M'), which
        // censor_ad ALWAYS fully censors regardless of the pre-censor value -> None.
        assert_eq!(result.ad.get(3), None, "s3 no coverage -> AD None (MissingData censors)");
    }

    /// Task 2 (PL slice): per-slot-optional unified PL carried index-major on
    /// `SiteGenotypes.pl`, mirroring `test_ad_population`'s three no-observation
    /// paths -- but unlike AD, PL has no ref-band source at all, so every
    /// no-observation branch (hom-ref ref-fill, insufficient-depth ref-fill,
    /// no-coverage) leaves `pl` at its `Scratch::reset` default of `None`; only
    /// the observed-variant path (`pack_call`) ever populates it. Requires
    /// `liftover: true` (gated behind the same flag as AD).
    #[test]
    fn test_pl_population() {
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        // s1: full ref-band coverage, dp=12 >= required_dp -> hom-ref ref-fill.
        // s2: ref-band coverage but dp=0 < required_dp -> insufficient depth.
        // s3: no coverage at all -> stays MISSING.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 101, 12, 40);
        coverage.get_or_insert(samples[2].clone(), 0).add_interval(100, 101, 0, 0);

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() }; // required_dp = 1
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: observed clean 0/1 (biallelic record, PL [hom_ref, het, hom_alt] =
        // [100, 0, 255]) -> uncensored unified PL (rnc ['.','.'], not a half-call).
        let view0 = RecordView {
            gt: (0, 1),
            allele_map: vec![0, 1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: Some(vec![100, 0, 255]),
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(3)] },
            primary_alt_ad: Some(3),
            dp: Some(10),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 101),
        };
        site.record_views.push((0u32, vec![view0]));

        let result = genotyper.genotype_site_columnar(&site);

        assert_eq!(
            result.pl.get(0),
            Some(vec![Some(100), Some(0), Some(255)]),
            "s0 observed unified PL passes through uncensored"
        );
        assert_eq!(
            result.pl.get(1),
            None,
            "s1 hom-ref ref-fill -> PL stays None (no ref-band PL source, unlike AD)"
        );
        assert_eq!(result.pl.get(2), None, "s2 insufficient depth ref-fill -> PL stays None");
        assert_eq!(result.pl.get(3), None, "s3 no coverage -> PL None");
    }

    /// CRITICAL #1 regression coverage: the ref-fill loop's AD must be full-R
    /// (`1 + n_alts`), zero-filled, not the fixed length-2 `[min_dp, 0]` the old
    /// code hardcoded regardless of the site's actual allele count. Same fixture
    /// shape as `test_ad_population` but at a triallelic site (R=3).
    #[test]
    fn test_ad_population_triallelic_full_r_ref_fill() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s1".into(), "s2".into(), "s3".into()];

        // s1: full ref-band coverage, dp=12 >= required_dp -> hom-ref ref-fill.
        // s2: ref-band coverage but dp=0 < required_dp -> insufficient depth.
        // s3: no coverage at all -> stays MISSING.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[0].clone(), 0).add_interval(100, 101, 12, 40);
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 101, 0, 0);

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() }; // required_dp = 1
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec(), b"G".to_vec()];
        site.allele_frequencies = vec![0.1, 0.05];

        let result = genotyper.genotype_site_columnar(&site);

        assert_eq!(
            result.ad.get(0),
            Some(vec![Some(12), Some(0), Some(0)]),
            "s1 hom-ref ref-fill AD = [min_dp, 0, 0] (full R=3, not the old fixed length-2)"
        );
        assert_eq!(
            result.ad.get(1),
            Some(vec![Some(0), Some(0), Some(0)]),
            "s2 insufficient depth -> full-R (3) zero-filled AD, uncensored"
        );
        assert_eq!(result.ad.get(2), None, "s3 no coverage -> AD None (MissingData censors)");
    }

    /// Task 3: with `liftover` at its default (off), the exact `test_ad_population`
    /// fixture (observed, ref-fill hom-ref, ref-fill insufficient-depth, no-coverage)
    /// must yield an empty `ad` Vec (no `num_samples`-length allocation at all, per
    /// the alloc-gating fix -- not just `None` entries) -- and gt/dp_gq/rnc must be
    /// byte-identical to what they'd be with liftover on (proving the gate touches
    /// only `ad`).
    #[test]
    fn test_ad_population_liftover_off() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 101, 12, 40);
        coverage.get_or_insert(samples[2].clone(), 0).add_interval(100, 101, 0, 0);

        let genotyper =
            ColumnarGenotyper::new(coverage, samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 3, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);

        assert!(
            result.ad.is_empty(),
            "liftover=false: ad Vec must stay empty (no num_samples-length allocation)"
        );
        assert_eq!(gt::unpack(result.gt[0]), (0, 1), "s0 gt unaffected by the AD gate");
        assert_eq!(gt::unpack(result.gt[1]), (0, 0), "s1 ref-fill gt unaffected by the AD gate");
    }

    /// Task 2 (PL slice): with `liftover` at its default (off), `pl` must stay an
    /// empty Vec (no `num_samples`-length allocation), mirroring
    /// `test_ad_population_liftover_off` -- proving the gate touches `pl` the same
    /// way it touches `ad`.
    #[test]
    fn test_pl_population_liftover_off() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into()];
        let genotyper =
            ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 3, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);

        assert!(
            result.pl.is_empty(),
            "liftover=false: pl Vec must stay empty (no num_samples-length allocation)"
        );
    }

    #[test]
    fn test_provenance_block_gated() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into(), "s1".into()];
        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));

        // Default: provenance NOT emitted -> no prov_block column.
        let g_off =
            ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), GenotyperConfig::default());
        let batch_off = g_off.genotype_sites_to_batch(&[site.clone()]).unwrap();
        assert_eq!(batch_off.schema(), g_off.schema());
        assert!(batch_off.column_by_name("prov_block_0").is_none());

        // Enabled: prov_block column present and schema-consistent.
        let g_on = ColumnarGenotyper::new(
            RegionRefCoverage::new(),
            samples.clone(),
            GenotyperConfig::default(),
        )
        .with_provenance(true);
        let batch_on = g_on.genotype_sites_to_batch(&[site]).unwrap();
        assert_eq!(batch_on.schema(), g_on.schema());
        assert!(batch_on.column_by_name("prov_block_0").is_some());
    }

    #[test]
    fn test_rnc_block_in_batch() {
        use arrow::array::{FixedSizeListArray, UInt16Array};
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::rnc_packed;

        let samples: Vec<Arc<str>> = vec!["s0".into(), "s1".into()];
        let coverage = RegionRefCoverage::new(); // s1 has no coverage -> MissingData
        let genotyper =
            ColumnarGenotyper::new(coverage, samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));

        let batch = genotyper
            .genotype_sites_to_batch(&[site])
            .expect("batch build");

        // Schema exposes the genotyper schema and the batch must agree.
        assert_eq!(batch.schema(), genotyper.schema());

        let col = batch
            .column_by_name("rnc_block_0")
            .expect("rnc_block_0 column present");
        let list = col
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("rnc_block_0 is FixedSizeList");
        let row0 = list.value(0);
        let values = row0
            .as_any()
            .downcast_ref::<UInt16Array>()
            .expect("inner UInt16");
        assert_eq!(rnc_packed::unpack(values.value(0)), ('.', '.'), "s0 called");
        assert_eq!(rnc_packed::unpack(values.value(1)), ('M', 'M'), "s1 missing");
    }

    #[test]
    fn test_span_ref_dp_gate_no_calls_low_coverage_variant() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::{dp_gq_packed, provenance, rnc_packed};

        let samples: Vec<Arc<str>> = vec!["s0".into(), "s1".into(), "s2".into()];

        // All three carry a het with good per-allele AD. s0 has a dp=0 reference band
        // across the span (rd=0 -> gate fires); s1's band is dp=5 (rd>=1 -> kept);
        // s2 has NO reference band (min_dp_gq_in_range -> None -> gate passes through).
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[0].clone(), 0).add_interval(100, 110, 0, 0);
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 110, 5, 50);

        let config = GenotyperConfig::default(); // required_dp = 1
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config).with_provenance(true);

        // Multi-base site (span = 10), so the gate runs.
        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 110), b"ATATATATAT".to_vec());
        site.alt_alleles = vec![b"A".to_vec()];
        site.allele_frequencies = vec![0.1];

        // Observation spans the whole site so we reach a clean call (no PartialData).
        for (i, _s) in samples.iter().enumerate() {
            site.record_views.push(rv_bundle(i as u32, false, 5, 5, 10, 50, (100, 110)));
        }

        let result = genotyper.genotype_site_columnar(&site);

        // s0: rd (span min_ref_depth) = 0 < required_dp. The uniform two-term
        // fill_allele gate in the main per-allele filter no-calls both haps ('D').
        // C++ emits the sample's record DP (10) on this no-call, and the provenance
        // is the main call path.
        assert_eq!(result.gt[0], gt::MISSING, "s0 gated to ./.");
        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('D', 'D'), "s0 RNC D,D");
        assert_eq!(dp_gq_packed::unpack_dp(result.dp_gq[0]), Some(10), "s0 DP=record DP");
        assert_eq!(result.prov[0], provenance::MAIN_CALL, "s0 prov");

        // s1: span coverage dp=5 >= required_dp -> kept as the original het call,
        // with its observation DP (10) preserved (gate did not touch it).
        assert_eq!(rnc_packed::unpack(result.rnc[1]), ('.', '.'), "s1 kept");
        assert_eq!(gt::unpack(result.gt[1]), (0, 1), "s1 still 0/1");
        assert_eq!(dp_gq_packed::unpack_dp(result.dp_gq[1]), Some(10), "s1 DP unchanged");

        // s2: no reference band -> min_dp_gq_in_range None -> gate passes through.
        assert_eq!(rnc_packed::unpack(result.rnc[2]), ('.', '.'), "s2 kept (no coverage)");
        assert_eq!(gt::unpack(result.gt[2]), (0, 1), "s2 still 0/1");
    }

    #[test]
    fn test_rd_gate_applies_at_single_base_sites() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::rnc_packed;

        let samples: Vec<Arc<str>> = vec!["s0".into()];

        // dp=0 band overlapping a 1bp site. The uniform two-term fill_allele gate in
        // the main per-allele filter has NO span guard (C++ fill_allele applies
        // (rd < 0 || rd >= required_dp) unconditionally). With rd = 0 < required_dp
        // the called haps are no-called 'D'.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[0].clone(), 0).add_interval(100, 101, 0, 0);

        let genotyper =
            ColumnarGenotyper::new(coverage, samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);

        // rd = 0 < required_dp -> uniform gate no-calls both haps 'D'.
        assert_eq!(result.gt[0], gt::MISSING, "1bp site gated by rd term");
        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('D', 'D'), "both haps D");
    }

    /// Parity test for the ref-coverage grid path (Task 2).
    ///
    /// Builds a `PerSample` coverage store, prewarms it (exercising the snapshot
    /// fast-path that production uses), then genotypes two sites. Asserts that the
    /// grid-read ref-fill is byte-identical to what `query_range_with_input_non_called`
    /// returned for the same (sample, site) pairs before the grid was introduced.
    #[test]
    fn test_ref_cov_grid_parity_per_sample() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::{
            dp_gq_packed, rnc_packed, PerSampleCoverageStore, PerSampleCoverageWriter,
            PerSampleCoverageInterval,
        };

        let temp_dir = tempfile::TempDir::new().expect("temp dir");
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).expect("writer");

        // sample 0: covered 100-200 at dp=30, gq=50
        // sample 1: no coverage file (all MISSING)
        let chrom_id = 0u32;
        let num_samples = 2u32;
        writer
            .write_sample(
                chrom_id,
                0,
                vec![PerSampleCoverageInterval {
                    start: 100,
                    end: 200,
                    dp: 30,
                    gq: 50,
                    spanning_only: false,
                }],
            )
            .expect("write sample 0");

        let store = PerSampleCoverageStore::open(temp_dir.path()).expect("open store");
        // Prewarm so the snapshot fast-path is active — matches production usage.
        store.prewarm_cache(chrom_id, num_samples).expect("prewarm coverage");

        let sample_ids: Vec<Arc<str>> = vec!["s0".into(), "s1".into()];
        let config = GenotyperConfig::default(); // required_dp = 1
        let genotyper = ColumnarGenotyper::with_per_sample_coverage(
            store,
            chrom_id,
            sample_ids.clone(),
            config,
        );

        // Site A: 100-150 — s0 has full coverage (→ HOM_REF dp=30 gq=50), s1 has none.
        let mut site_a = UnifiedSite::new(GenomicRange::new(chrom_id, 100, 150), b"A".to_vec());
        site_a.alt_alleles = vec![b"C".to_vec()];
        site_a.allele_frequencies = vec![0.1];
        // No record_views — both samples have no variant observation; ref-fill decides.

        // Site B: 300-400 — s0 has no coverage (gap), s1 also has none.
        let mut site_b = UnifiedSite::new(GenomicRange::new(chrom_id, 300, 400), b"G".to_vec());
        site_b.alt_alleles = vec![b"T".to_vec()];
        site_b.allele_frequencies = vec![0.05];

        let batch = genotyper
            .genotype_sites_to_batch(&[site_a, site_b])
            .expect("batch");

        use arrow::array::{FixedSizeListArray, UInt16Array};
        let gt_col = batch.column_by_name("gt_block_0").expect("gt_block_0");
        let gt_list = gt_col.as_any().downcast_ref::<FixedSizeListArray>().unwrap();
        let dp_gq_col = batch.column_by_name("dp_gq_block_0").expect("dp_gq_block_0");
        let dp_gq_list = dp_gq_col.as_any().downcast_ref::<FixedSizeListArray>().unwrap();
        let rnc_col = batch.column_by_name("rnc_block_0").expect("rnc_block_0");
        let rnc_list = rnc_col.as_any().downcast_ref::<FixedSizeListArray>().unwrap();

        // Site A (row 0): s0 has coverage → HOM_REF; s1 has no coverage → MISSING.
        let gt_row0 = gt_list.value(0).as_any().downcast_ref::<UInt16Array>().unwrap().clone();
        let dp_gq_row0 = dp_gq_list.value(0).as_any().downcast_ref::<UInt16Array>().unwrap().clone();
        let rnc_row0 = rnc_list.value(0).as_any().downcast_ref::<UInt16Array>().unwrap().clone();

        assert_eq!(gt_row0.value(0), glnexus_core::types::gt::HOM_REF, "site A s0: HOM_REF");
        assert_eq!(
            dp_gq_packed::unpack(dp_gq_row0.value(0)),
            (Some(30u16), Some(50u8)),
            "site A s0: dp=30 gq=50"
        );
        assert_eq!(rnc_packed::unpack(rnc_row0.value(0)), ('.', '.'), "site A s0: called");
        assert_eq!(gt_row0.value(1), glnexus_core::types::gt::MISSING, "site A s1: MISSING");
        assert_eq!(rnc_packed::unpack(rnc_row0.value(1)), ('M', 'M'), "site A s1: MissingData");

        // Site B (row 1): s0 gap → MISSING; s1 no coverage → MISSING.
        let gt_row1 = gt_list.value(1).as_any().downcast_ref::<UInt16Array>().unwrap().clone();
        let rnc_row1 = rnc_list.value(1).as_any().downcast_ref::<UInt16Array>().unwrap().clone();
        assert_eq!(gt_row1.value(0), glnexus_core::types::gt::MISSING, "site B s0: MISSING (gap)");
        assert_eq!(rnc_packed::unpack(rnc_row1.value(0)), ('M', 'M'), "site B s0: MissingData");
        assert_eq!(gt_row1.value(1), glnexus_core::types::gt::MISSING, "site B s1: MISSING");
    }

    #[test]
    fn test_monoallelic_dispatch_half_call() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::rnc_packed;

        let samples: Vec<Arc<str>> = vec!["s0".into()];

        // dp=0 reference band over the 1bp site -> across-span rd = 0 < required_dp.
        // OLD path: finalize_call's fill_allele gate applies rd -> both haps no-called ->
        // mono mask -> '11' (gt MISSING). NEW translate_monoallelic: no rd term -> ALT
        // called -> '1.' (gt (0xFF, 1)). This is the cli='1.'->'11' bug and the rd-omission
        // faithfulness point; it FAILS before the dispatch and PASSES after.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[0].clone(), 0).add_interval(100, 101, 0, 0);

        let genotyper =
            ColumnarGenotyper::new(coverage, samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.monoallelic = true;
        // 0/1 carrier (allele 1 -> unified 1), ALT per-allele depth 5 >= required_dp.
        site.record_views.push(rv_bundle(0, false, 5, 5, 10, 50, (100, 101)));

        let result = genotyper.genotype_site_columnar(&site);
        // REF hap -> MonoallelicSite '1', ALT hap -> called '.' (rd NOT applied at mono).
        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('1', '.'), "REF masked to '1', ALT called");
        // pack_call packs gt.0/gt.1 directly (no reorder): REF slot missing, ALT slot = 1.
        assert_eq!(gt::unpack(result.gt[0]), (0xFF, 1), "ALT allele called on one hap");
    }

    /// Task 1 (bug fix): no-observation samples at a monoallelic site must be
    /// classified from `ref_cov_grid` instead of left at the `Scratch::reset`
    /// `M,M`/all-missing default -- the old `if !site.monoallelic` gate skipped
    /// the entire ref-fill loop for mono sites, silently dropping this
    /// classification. Three no-obs samples, one per sub-case:
    /// - s0: no coverage at all -> stays at the `M,M` default (RefCov::NONE).
    /// - s1: covered but input-non-called (ref band `./.`) -> `I,I`, DP+GQ from
    ///   coverage (mono keeps GQ here, unlike the non-mono InputNonCalled arm),
    ///   AD `[None, Some(0)]`.
    /// - s2: covered, called-0/0 -> `1,1` (MonoallelicSite), DP+GQ from coverage,
    ///   AD `[None, Some(0)]`, and critically GT stays `./.` (never HOM_REF) with
    ///   `required_dp` set far above s2's depth to prove this branch has no
    ///   depth gate (unlike the non-mono HOM_REF ref-fill arm).
    #[test]
    fn mono_noobs_samples_classified_monoallelic_with_coverage() {
        use glnexus_core::types::GenomicRange;
        use glnexus_storage::{
            dp_gq_packed, provenance, rnc_packed, PerSampleCoverageInterval,
            PerSampleCoverageStore, PerSampleCoverageWriter,
        };

        let temp_dir = tempfile::TempDir::new().expect("temp dir");
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).expect("writer");
        let chrom_id = 0u32;

        // s0 (idx 0): no coverage file at all -> RefCov::NONE.
        // s1 (idx 1): input-non-called ref band, dp=7 gq=42.
        writer
            .write_sample(
                chrom_id,
                1,
                vec![PerSampleCoverageInterval::new(100, 101, 7, 42, true)],
            )
            .expect("write sample 1");
        // s2 (idx 2): normal called-0/0 coverage, dp=3 gq=55 -- deliberately below
        // `required_dp` (set to 100 below) to prove the MonoallelicSite branch
        // applies no depth gate.
        writer
            .write_sample(
                chrom_id,
                2,
                vec![PerSampleCoverageInterval::new(100, 101, 3, 55, false)],
            )
            .expect("write sample 2");

        let store = PerSampleCoverageStore::open(temp_dir.path()).expect("open store");
        store.prewarm_cache(chrom_id, 3).expect("prewarm coverage");

        let sample_ids: Vec<Arc<str>> = vec!["s0".into(), "s1".into(), "s2".into()];
        let config = GenotyperConfig { liftover: true, required_dp: 100, ..GenotyperConfig::default() };
        let genotyper = ColumnarGenotyper::with_per_sample_coverage(
            store,
            chrom_id,
            sample_ids.clone(),
            config,
        )
        .with_provenance(true);

        let mut site = UnifiedSite::new(GenomicRange::new(chrom_id, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.monoallelic = true;
        // No record_views -- all three samples are no-observation; ref-fill decides.

        let result = genotyper.genotype_site_columnar(&site);

        // s0: no coverage -> untouched Scratch::reset default.
        assert_eq!(rnc_packed::unpack(result.rnc[0]), ('M', 'M'), "s0 rnc");
        assert_eq!(gt::unpack(result.gt[0]), (0xFF, 0xFF), "s0 gt stays MISSING");
        assert_eq!(dp_gq_packed::unpack(result.dp_gq[0]), (None, None), "s0 dp/gq missing");
        assert_eq!(result.ad.get(0), None, "s0 ad None");
        assert_eq!(result.prov[0], provenance::MISSING, "s0 prov");

        // s1: input-non-called -> I,I, DP+GQ from coverage, AD [None, Some(0)].
        assert_eq!(rnc_packed::unpack(result.rnc[1]), ('I', 'I'), "s1 rnc");
        assert_eq!(gt::unpack(result.gt[1]), (0xFF, 0xFF), "s1 gt stays MISSING");
        assert_eq!(
            dp_gq_packed::unpack(result.dp_gq[1]),
            (Some(7u16), Some(42u8)),
            "s1 dp/gq from coverage (mono keeps GQ for InputNonCalled)"
        );
        assert_eq!(result.ad.get(1), Some(vec![None, Some(0)]), "s1 ad censored to [None, Some(0)]");
        assert_eq!(result.prov[1], provenance::HOMREF_INPUT_NON_CALLED, "s1 prov");

        // s2: covered, called-0/0 -> 1,1 (MonoallelicSite), DP+GQ from coverage
        // despite dp=3 < required_dp=100 (no depth gate on this branch), AD
        // [None, Some(0)], GT stays ./. (never HOM_REF).
        assert_eq!(rnc_packed::unpack(result.rnc[2]), ('1', '1'), "s2 rnc");
        assert_eq!(gt::unpack(result.gt[2]), (0xFF, 0xFF), "s2 gt stays MISSING, not HOM_REF");
        assert_eq!(
            dp_gq_packed::unpack(result.dp_gq[2]),
            (Some(3u16), Some(55u8)),
            "s2 dp/gq from coverage, no required_dp gate"
        );
        assert_eq!(result.ad.get(2), Some(vec![None, Some(0)]), "s2 ad censored to [None, Some(0)]");
        assert_eq!(result.prov[2], provenance::HOMREF_MONOALLELIC, "s2 prov");
    }

    /// The parallel sidecar path (`SidecarPart` per site + `SidecarAccum::merge`) must
    /// reproduce, exactly, what the nested `ListBuilder<ListBuilder<Int32Builder>>` walk it
    /// replaced produced -- including *where the null buffers are*, not just the logical
    /// values: a column that never saw a null must finish with no null buffer at all (arrow's
    /// `NullBufferBuilder` is lazy), because that is what reaches the Parquet encoder.
    #[test]
    fn sidecar_accum_matches_nested_list_builder() {
        use arrow::array::{Array, Int32Builder, ListBuilder};

        // Per-site, per-sample slot vectors covering every shape the real data produces:
        // present-with-values, a null slot inside a present sample, a sample with no data at
        // all, an empty-but-present slot vector, and a site with no nulls anywhere.
        let sites: Vec<Vec<Option<Vec<Option<i32>>>>> = vec![
            vec![
                Some(vec![Some(5), Some(3)]),
                Some(vec![None, Some(7)]),
                None,
                Some(vec![]),
            ],
            vec![None, None, None, None],
            vec![
                Some(vec![Some(1)]),
                Some(vec![Some(2), Some(3), Some(4)]),
                Some(vec![Some(0), Some(0)]),
                Some(vec![Some(9)]),
            ],
        ];
        let num_samples = sites[0].len();

        let (slot_field, sample_field) = ad_sidecar_fields();
        let mut outer =
            ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()))
                .with_field(sample_field.clone());
        for site in &sites {
            let inner = outer.values();
            for entry in site {
                match entry {
                    Some(slots) => {
                        for slot in slots {
                            match slot {
                                Some(value) => inner.values().append_value(*value),
                                None => inner.values().append_null(),
                            }
                        }
                        inner.append(true);
                    }
                    None => inner.append(false),
                }
            }
            outer.append(true);
        }
        let expected: ArrayRef = Arc::new(outer.finish());

        let mut accum = SidecarAccum::new(sites.len(), num_samples);
        for site in &sites {
            accum.merge(SidecarPart::build(&field_from_entries(site), 0..site.len())).expect("merge within i32 offsets");
        }
        let actual = accum
            .finish(slot_field, sample_field)
            .expect("sidecar accumulator finishes");

        assert_eq!(&expected, &actual, "logical sidecar contents must match the builder");
        assert_eq!(expected.to_data(), actual.to_data(), "null buffers must match too");

        // The all-present column must carry NO null buffer at either nesting level.
        let dense: Vec<Vec<Option<Vec<Option<i32>>>>> =
            vec![vec![Some(vec![Some(1), Some(2)]), Some(vec![Some(3), Some(4)])]];
        let (slot_field, sample_field) = ad_sidecar_fields();
        let mut accum = SidecarAccum::new(dense.len(), 2);
        for site in &dense {
            accum.merge(SidecarPart::build(&field_from_entries(site), 0..site.len())).expect("merge within i32 offsets");
        }
        let array = accum.finish(slot_field, sample_field).expect("dense finishes");
        let outer_list =
            array.as_any().downcast_ref::<ListArray>().expect("outer is a ListArray");
        assert!(outer_list.nulls().is_none(), "outer list has no nulls");
        let inner_list = outer_list
            .values()
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("inner is a ListArray");
        assert!(inner_list.nulls().is_none(), "no sample was absent => no inner null buffer");
        assert!(inner_list.values().nulls().is_none(), "no slot was null => no value null buffer");
    }

    /// The i32 offset ceiling is a real bound at production width (dense multiallelic PL is
    /// ~K²/2 slots per cell), but reaching it honestly would need 2^31 values. Park the
    /// running offset just under the ceiling instead and check both sides of the boundary:
    /// landing exactly on `i32::MAX` is representable and must be accepted; one past it must
    /// be a clean error, not a silent wrap into a negative offset that panics later inside
    /// `OffsetBuffer::new`.
    #[test]
    fn sidecar_merge_guards_the_i32_offset_boundary() {
        // inner_lens = [2] — two slots for one sample.
        let site: Vec<Option<Vec<Option<i32>>>> = vec![Some(vec![Some(1), Some(2)])];

        let mut at_ceiling = SidecarAccum::new(1, 1);
        at_ceiling.inner_offsets.clear();
        at_ceiling.inner_offsets.push(i32::MAX - 2);
        at_ceiling
            .merge(SidecarPart::build(&field_from_entries(&site), 0..site.len()))
            .expect("landing exactly on i32::MAX is still a valid offset");
        assert_eq!(
            *at_ceiling.inner_offsets.last().expect("offset pushed"),
            i32::MAX,
            "the boundary value itself must be reachable"
        );

        let mut past_ceiling = SidecarAccum::new(1, 1);
        past_ceiling.inner_offsets.clear();
        past_ceiling.inner_offsets.push(i32::MAX - 1);
        let err = past_ceiling
            .merge(SidecarPart::build(&field_from_entries(&site), 0..site.len()))
            .expect_err("one past i32::MAX must fail rather than wrap");
        let rendered = err.to_string();
        assert!(
            rendered.contains("i32 list offsets"),
            "error must name the cause, got: {rendered}"
        );
    }

    // ==================================================================
    // Task 3: the AD sidecar RecordBatch built in the serial batch-builder loop.
    // ==================================================================

    /// `liftover=true`: the sidecar batch has `num_rows == geno.num_rows()`, its
    /// schema matches `sidecar_schema()`, and `ad` decodes to the expected
    /// per-sample per-slot values -- including a fully-null SAMPLE entry (s2, no
    /// AD data at all) and a null SLOT within an otherwise-present sample (s3,
    /// REF-only-censored half-call).
    #[test]
    fn test_ad_sidecar_liftover_on() {
        use arrow::array::{Array, Int32Array, ListArray, UInt64Array};
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> =
            vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()];

        // s1: full ref-band coverage, dp=12 -> hom-ref ref-fill AD [12,0].
        // s2: no coverage at all -> stays MISSING, AD entirely absent.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 102, 12, 40);

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() };
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 102), b"AT".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: observed clean 0/1, ref_ad=5, alt_ad=3 -> uncensored unified AD [5,3].
        site.record_views.push(rv_bundle(0, false, 5, 3, 10, 50, (100, 102)));

        // s3: 2-record overlap (one usable ALT + one same-position lost ALT) -> the
        // C++ one-usable half-call (rnc ['O','.'], half_call=true) -> REF slot
        // censored, ALT depth kept. Exact fixture as
        // `translate.rs::translate_genotypes_one_usable_halfcall_ad_ref_only`.
        let usable = RecordView {
            gt: (0, 1),
            allele_map: vec![0, 1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(3)] },
            primary_alt_ad: Some(3),
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 102),
        };
        let lost = RecordView {
            gt: (0, 1),
            allele_map: vec![0, -1],
            lost: vec![false, true],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: AlleleDepths { reference: Some(4), alt: vec![None] },
            primary_alt_ad: None,
            dp: Some(8),
            gq: Some(30),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 102),
        };
        site.record_views.push((3u32, vec![usable, lost]));

        let (geno_batch, sidecar, _traces) = genotyper
            .genotype_sites_to_batch_with_sidecar(&[site], glnexus_storage::DEFAULT_SAMPLES_PER_BLOCK)
            .expect("batch build");
        let sidecar = sidecar.expect("sidecar batch present when liftover=true");

        assert_eq!(sidecar.num_rows(), geno_batch.num_rows());
        assert_eq!(sidecar.schema(), sidecar_schema(samples.len()));

        let starts = sidecar
            .column(0)
            .as_any()
            .downcast_ref::<UInt64Array>()
            .expect("start is UInt64Array");
        assert_eq!(starts.value(0), 100);

        let ad_col = sidecar
            .column(2)
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("ad column is ListArray");
        let row0 = ad_col.value(0);
        let row0 = row0
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("per-site entry is a ListArray of per-sample AD");
        assert_eq!(row0.len(), 4, "one entry per sample");

        // s0: uncensored observed AD [5,3].
        assert!(!row0.is_null(0));
        let s0 = row0.value(0);
        let s0 = s0.as_any().downcast_ref::<Int32Array>().expect("s0 AD Int32Array");
        assert_eq!(s0.len(), 2);
        assert!(!s0.is_null(0));
        assert_eq!(s0.value(0), 5);
        assert!(!s0.is_null(1));
        assert_eq!(s0.value(1), 3);

        // s1: ref-fill hom-ref AD [min_dp, 0].
        assert!(!row0.is_null(1));
        let s1 = row0.value(1);
        let s1 = s1.as_any().downcast_ref::<Int32Array>().expect("s1 AD Int32Array");
        assert_eq!(s1.value(0), 12);
        assert_eq!(s1.value(1), 0);

        // s2: no coverage at all -> whole sample entry is null (the "None sample").
        assert!(row0.is_null(2), "s2 has no AD data at all");

        // s3: REF-only-censored half-call -> [None, Some(3)] (the "None slot").
        assert!(!row0.is_null(3));
        let s3 = row0.value(3);
        let s3 = s3.as_any().downcast_ref::<Int32Array>().expect("s3 AD Int32Array");
        assert_eq!(s3.len(), 2);
        assert!(s3.is_null(0), "REF slot censored");
        assert!(!s3.is_null(1));
        assert_eq!(s3.value(1), 3, "ALT depth kept");
    }

    // ==================================================================
    // Task 2 (PL slice): the pl column in the same sidecar RecordBatch.
    // ==================================================================

    /// `liftover=true`: the sidecar batch has BOTH `ad` and `pl` columns,
    /// `pl.num_rows() == geno.num_rows()`, and `pl` decodes to the expected
    /// unified-G per-slot values -- exercised at a triallelic (2-ALT) site so a
    /// single-ALT observed record naturally produces both a known cell (the
    /// biallelic PL values it does carry) and a per-slot `None` (the unified
    /// slots touching the site's second ALT, which this record never observed).
    /// s1 (ref-fill hom-ref) is a whole-sample `None`: unlike AD, PL has no
    /// ref-band source at all, so ref-fill never populates it.
    #[test]
    fn test_pl_sidecar_liftover_on() {
        use arrow::array::{Array, Int32Array, ListArray};
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into(), "s1".into(), "s2".into()];

        // s1: full ref-band coverage, dp=12 -> hom-ref ref-fill (AD gets [12,0,0];
        // PL stays None). s2: no coverage at all -> stays MISSING, PL absent.
        let mut coverage = RegionRefCoverage::new();
        coverage.get_or_insert(samples[1].clone(), 0).add_interval(100, 101, 12, 40);

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() };
        let genotyper = ColumnarGenotyper::new(coverage, samples.clone(), config);

        // Triallelic unified site (REF + 2 ALTs) -> unified-G has 6 slots.
        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec(), b"G".to_vec()];
        site.allele_frequencies = vec![0.1, 0.05];

        // s0: observed clean 0/1 on a biallelic record (allele_map only touches
        // unified alleles 0 and 1) with PL [100, 0, 255]. combine_pl pushes these
        // onto unified slots (0,0)=0, (0,1)=1, (1,1)=2; slots (0,2)=3, (1,2)=4,
        // (2,2)=5 never receive a push and decode to `None`.
        let view0 = RecordView {
            gt: (0, 1),
            allele_map: vec![0, 1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: Some(vec![100, 0, 255]),
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(3)] },
            primary_alt_ad: Some(3),
            dp: Some(10),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 101),
        };
        site.record_views.push((0u32, vec![view0]));

        let (geno_batch, sidecar, _traces) = genotyper
            .genotype_sites_to_batch_with_sidecar(&[site], glnexus_storage::DEFAULT_SAMPLES_PER_BLOCK)
            .expect("batch build");
        let sidecar = sidecar.expect("sidecar batch present when liftover=true");

        assert_eq!(sidecar.num_rows(), geno_batch.num_rows());
        assert_eq!(sidecar.schema(), sidecar_schema(samples.len()));
        assert!(sidecar.column_by_name("ad_block_0").is_some(), "ad_block_0 column present");
        assert!(sidecar.column_by_name("pl_block_0").is_some(), "pl_block_0 column present");

        let pl_col = sidecar
            .column(3)
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("pl column is ListArray");
        assert_eq!(pl_col.len(), geno_batch.num_rows());
        let row0 = pl_col.value(0);
        let row0 = row0
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("per-site entry is a ListArray of per-sample PL");
        assert_eq!(row0.len(), 3, "one entry per sample");

        // s0: known cell -- unified PL [Some(100), Some(0), Some(255), None, None, None].
        assert!(!row0.is_null(0));
        let s0 = row0.value(0);
        let s0 = s0.as_any().downcast_ref::<Int32Array>().expect("s0 PL Int32Array");
        assert_eq!(s0.len(), 6);
        assert!(!s0.is_null(0));
        assert_eq!(s0.value(0), 100);
        assert!(!s0.is_null(1));
        assert_eq!(s0.value(1), 0);
        assert!(!s0.is_null(2));
        assert_eq!(s0.value(2), 255);
        assert!(s0.is_null(3), "slot (0,2) never pushed -> None");
        assert!(s0.is_null(4), "slot (1,2) never pushed -> None");
        assert!(s0.is_null(5), "slot (2,2) never pushed -> None");

        // s1: ref-fill hom-ref -> whole-sample None (no ref-band PL source).
        assert!(row0.is_null(1), "s1 hom-ref ref-fill has no PL data at all");

        // s2: no coverage at all -> whole-sample None.
        assert!(row0.is_null(2), "s2 has no PL data at all");
    }

    // ==================================================================
    // Task 4 (SB slice): the sb column in the same sidecar RecordBatch.
    // ==================================================================

    /// `liftover=true`: the sidecar batch gains an `sb` column alongside `ad`/`pl`,
    /// `sb.num_rows() == geno.num_rows()`, and `sb` decodes to the expected 4-int
    /// per-sample values -- a clean single-record 0/1 call passes its SB through
    /// whole (s0), while a 2-record overlap half-call (s1, same fixture shape as
    /// `test_ad_sidecar_liftover_on`'s usable/lost pair) is a whole-sample `None`:
    /// SB is unconditionally censored on any half-call (`gated_sb`, mirrors `pl`),
    /// even though the "usable" record here carries its own SB.
    #[test]
    fn sidecar_sb_column_written() {
        use arrow::array::{Array, Int32Array, ListArray};
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into(), "s1".into()];

        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() };
        let genotyper = ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), config);

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 102), b"AT".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];

        // s0: observed clean 0/1 with SB [1,5,1,4] -> uncensored passthrough.
        let view0 = RecordView {
            gt: (0, 1),
            allele_map: vec![0, 1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(3)] },
            primary_alt_ad: Some(3),
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: Some([1, 5, 1, 4]),
            range: (100, 102),
        };
        site.record_views.push((0u32, vec![view0]));

        // s1: 2-record overlap (one usable ALT + one same-position lost ALT) -> the
        // C++ one-usable half-call (half_call=true) -> SB unconditionally censored,
        // even though the usable record carries SB [2,2,2,2]. Exact fixture shape as
        // `test_ad_sidecar_liftover_on`'s usable/lost pair.
        let usable = RecordView {
            gt: (0, 1),
            allele_map: vec![0, 1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(3)] },
            primary_alt_ad: Some(3),
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: Some([2, 2, 2, 2]),
            range: (100, 102),
        };
        let lost = RecordView {
            gt: (0, 1),
            allele_map: vec![0, -1],
            lost: vec![false, true],
            is_deletion: vec![false, false],
            pl_full: vec![],
            pl: None,
            ad: AlleleDepths { reference: Some(4), alt: vec![None] },
            primary_alt_ad: None,
            dp: Some(8),
            gq: Some(30),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 102),
        };
        site.record_views.push((1u32, vec![usable, lost]));

        let (geno_batch, sidecar, _traces) = genotyper
            .genotype_sites_to_batch_with_sidecar(&[site], glnexus_storage::DEFAULT_SAMPLES_PER_BLOCK)
            .expect("batch build");
        let sidecar = sidecar.expect("sidecar batch present when liftover=true");

        assert_eq!(sidecar.num_rows(), geno_batch.num_rows());
        assert_eq!(sidecar.schema(), sidecar_schema(samples.len()));
        assert!(sidecar.column_by_name("ad_block_0").is_some(), "ad_block_0 column present");
        assert!(sidecar.column_by_name("pl_block_0").is_some(), "pl_block_0 column present");
        assert!(sidecar.column_by_name("sb_block_0").is_some(), "sb_block_0 column present");

        let sb_col = sidecar
            .column(4)
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("sb column is ListArray");
        assert_eq!(sb_col.len(), geno_batch.num_rows());
        let row0 = sb_col.value(0);
        let row0 = row0
            .as_any()
            .downcast_ref::<ListArray>()
            .expect("per-site entry is a ListArray of per-sample SB");
        assert_eq!(row0.len(), 2, "one entry per sample");

        // s0: uncensored passthrough SB [1,5,1,4].
        assert!(!row0.is_null(0));
        let s0 = row0.value(0);
        let s0 = s0.as_any().downcast_ref::<Int32Array>().expect("s0 SB Int32Array");
        assert_eq!(s0.len(), 4);
        assert!(!s0.is_null(0));
        assert_eq!(s0.value(0), 1);
        assert!(!s0.is_null(1));
        assert_eq!(s0.value(1), 5);
        assert!(!s0.is_null(2));
        assert_eq!(s0.value(2), 1);
        assert!(!s0.is_null(3));
        assert_eq!(s0.value(3), 4);

        // s1: half-call -> SB unconditionally censored -> whole-sample None.
        assert!(row0.is_null(1), "half-call sample has SB fully censored");
    }

    /// `liftover=false` (the default): the sidecar entrypoint returns `None`, and
    /// the geno batch it produces is byte-identical to calling the plain
    /// `genotype_sites_to_batch` entrypoint -- proving the sidecar plumbing does
    /// not perturb the primary output when off. `ad`, `pl`, and `sb` are gated by
    /// the same `liftover` flag into one `Option<RecordBatch>`, so this single
    /// `None` check covers all three columns (Task 4, SB slice).
    #[test]
    fn test_ad_sidecar_liftover_off_is_none() {
        use glnexus_core::types::GenomicRange;

        let samples: Vec<Arc<str>> = vec!["s0".into()];
        let genotyper =
            ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), GenotyperConfig::default());

        let mut site = UnifiedSite::new(GenomicRange::new(0, 100, 101), b"A".to_vec());
        site.alt_alleles = vec![b"C".to_vec()];
        site.allele_frequencies = vec![0.1];
        site.record_views.push(rv_bundle(0, false, 5, 3, 10, 50, (100, 101)));

        let (geno_via_sidecar, sidecar, _traces) = genotyper
            .genotype_sites_to_batch_with_sidecar(
                std::slice::from_ref(&site),
                glnexus_storage::DEFAULT_SAMPLES_PER_BLOCK,
            )
            .expect("batch build");
        assert!(sidecar.is_none(), "liftover=false must not build a sidecar batch");

        let geno_direct = genotyper
            .genotype_sites_to_batch(std::slice::from_ref(&site))
            .expect("batch build");
        assert_eq!(
            geno_via_sidecar, geno_direct,
            "sidecar entrypoint must not perturb the geno batch when liftover=false"
        );
    }

    /// REPRODUCTION — root-cause confirmation for the 80k single-mode Phase-G tail
    /// OOM (32c) / reclaim-stall (124c). The streaming bucket memory model
    /// (`derive_bucket_size`, observation_buckets.rs) sizes every bucket to a UNIFORM
    /// site count using a flat ~260 B/cell average and takes NO allele-width or
    /// liftover parameter. But with `--liftover-fields`, each cell carries a PL vector
    /// of width `num_genotypes(K) = K(K+1)/2`, so a bucket of high-allele STR sites is
    /// many times denser than the model assumes. This drives the real production
    /// `genotype_sites_to_batch_with_sidecar` over wide-allele buckets, measures the
    /// Arrow output bytes/cell, and shows (a) per-cell cost grows ~K^2 and dwarfs the
    /// 260 B the sizer budgets for, and (b) a bucket the sizer deems to "fit budget"
    /// actually needs several× budget at 80k. `--nocapture` prints the table.
    #[test]
    fn repro_liftover_bucket_memory_blowup() {
        use arrow::array::Array;
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::{diploid, GenomicRange};

        // The flat per-(site,sample) byte estimate the bucket sizer budgets with
        // (observation_buckets.rs `BYTES_PER_SITE_SAMPLE`); width-blind by construction.
        const MODEL_BYTES_PER_CELL: usize = 260;

        // Per-cell cost is sample-invariant, so a modest sample count gives numbers that
        // extrapolate exactly to 80k. num_sites is small — the measurement is per-cell.
        let num_samples = 2000usize;
        let num_sites = 8usize;
        let samples: Vec<Arc<str>> =
            (0..num_samples).map(|i| Arc::from(format!("s{i}").as_str())).collect();

        println!(
            "\n  K | PL_slots | arrow B/cell | x model(260) | SiteGenotypes.pl resident B/cell"
        );
        println!(
            "  ---+----------+--------------+--------------+---------------------------------"
        );

        let mut measured: Vec<(usize, usize)> = Vec::new(); // (K, arrow_bytes_per_cell)
        for &k in &[2usize, 4, 8, 16, 30, 50] {
            let pl_slots = diploid::num_genotypes(k); // K(K+1)/2
            let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() };
            // Every sample carries an observed variant record, so the with-observation
            // path (pack_call) populates the full-width unified PL; no ref coverage needed
            // (the ref-fill loop, which would query coverage, is skipped when all samples
            // are observed).
            let genotyper =
                ColumnarGenotyper::new(RegionRefCoverage::new(), samples.clone(), config);

            // allele_map identity over all K record alleles (len > 2 => pl_full path in
            // push_record_pl); pl_full at full diploid width.
            let allele_map: Vec<i32> = (0..k as i32).collect();
            let pl_full: Vec<i32> = (0..pl_slots as i32).collect();

            let mut sites: Vec<UnifiedSite> = Vec::with_capacity(num_sites);
            for s in 0..num_sites {
                let start = 100 + s as u64 * 10;
                let mut site =
                    UnifiedSite::new(GenomicRange::new(0, start, start + 1), b"A".to_vec());
                site.alt_alleles = (1..k).map(|a| vec![b'A' + (a as u8 % 20) + 1]).collect();
                site.allele_frequencies = vec![0.01; k - 1];
                for sample_idx in 0..num_samples as u32 {
                    let view = RecordView {
                        gt: (0, 1),
                        allele_map: allele_map.clone(),
                        lost: vec![false; k],
                        is_deletion: vec![false; k],
                        pl_full: pl_full.clone(),
                        // Biallelic representative [hom_ref, het, hom_alt] for the K=2 path
                        // (allele_map.len()==2 uses `pl`, not `pl_full`); K>2 uses pl_full.
                        pl: Some(vec![0, 1, 2]),
                        ad: AlleleDepths { reference: Some(10), alt: vec![Some(1); k - 1] },
                        primary_alt_ad: Some(1),
                        dp: Some(30),
                        gq: Some(50),
                        qual: None,
                        calls_star: false,
                        sb: None,
                        range: (start, start + 1),
                    };
                    site.record_views.push((sample_idx, vec![view]));
                }
                sites.push(site);
            }

            // Sanity: the fixture must actually populate a full-width PL, else the
            // measurement is meaningless (a censored None cell would understate cost).
            let one = genotyper.genotype_site_columnar(&sites[0]);
            assert_eq!(
                one.pl.get(0).map(|v| v.len()),
                Some(pl_slots),
                "K={k}: fixture should yield a full-width unified PL (num_genotypes={pl_slots})"
            );

            let (batch, sidecar, _traces) = genotyper
                .genotype_sites_to_batch_with_sidecar(&sites, DEFAULT_SAMPLES_PER_BLOCK)
                .expect("genotype wide bucket");
            let sidecar = sidecar.expect("liftover on => sidecar present");
            let arrow_bytes: usize = batch
                .columns()
                .iter()
                .map(|c| c.get_array_memory_size())
                .sum::<usize>()
                + sidecar
                    .columns()
                    .iter()
                    .map(|c| c.get_array_memory_size())
                    .sum::<usize>();
            let cells = num_sites * num_samples;
            let per_cell = arrow_bytes / cells;
            // Intermediate resident cost of just SiteGenotypes.pl: collect-then-build keeps
            // the whole Vec<SiteGenotypes> live WHILE the Arrow builders allocate (~2x peak).
            // Per populated cell `SiteSidecarField` costs 4 B + 1 validity bit per slot, plus
            // the per-sample `starts`/`lens`/`run_has_null` bookkeeping. The nested
            // `Vec<Option<Vec<Option<i32>>>>` this replaced cost `24 + pl_slots * 8`: a `Vec`
            // header per cell, and a whole word per `Option<i32>` because `i32` has no niche.
            let sitegeno_pl_per_cell = 13 + pl_slots * 4 + pl_slots.div_ceil(8);
            println!(
                "  {:>2} | {:>7}  | {:>10}   |    {:>5.1}x    | {:>10}",
                k,
                pl_slots,
                per_cell,
                per_cell as f64 / MODEL_BYTES_PER_CELL as f64,
                sitegeno_pl_per_cell,
            );
            measured.push((k, per_cell));
        }

        // The sizer blowup at 80k: a bucket the model deems to fit `budget` actually needs
        // several× budget once the liftover PL width is real. Budget = the tested single-mode
        // `--mem-gbytes 48`; total_sites ~ a 10 Mb chr21 region's order of magnitude.
        let budget_bytes: u64 = 48 * 1024 * 1024 * 1024;
        let n80k = 80_000usize;
        let total_sites = 5_000_000usize;
        let bucket_sites =
            glnexus_storage::derive_bucket_size(budget_bytes, total_sites, n80k, 2);
        let (k30, per_cell_30) = *measured.iter().find(|(k, _)| *k == 30).unwrap();
        let projected = bucket_sites as u128 * n80k as u128 * per_cell_30 as u128;
        let ratio = projected as f64 / budget_bytes as f64;
        let gib = |b: f64| b / (1024.0 * 1024.0 * 1024.0);
        println!(
            "\n  derive_bucket_size(budget=48GiB, {total_sites} sites, {n80k} samples, resident=2) \
             = {bucket_sites} sites/bucket"
        );
        println!(
            "  At K={k30} ({per_cell_30} arrow B/cell) that bucket's Arrow output ALONE = {:.1} GiB \
             = {:.1}x the 48 GiB budget",
            gib(projected as f64),
            ratio,
        );
        println!(
            "  (+ collect-then-build keeps SiteGenotypes resident => ~2x this. 32c/80GB run OOM'd; \
             124c/176GB run reclaim-stalled.)\n"
        );

        // Root-cause assertions: the model is width-blind and drastically under-budgets
        // wide-allele liftover buckets.
        assert!(
            per_cell_30 as f64 > 5.0 * MODEL_BYTES_PER_CELL as f64,
            "K=30 liftover cell should dwarf the 260 B model; measured {per_cell_30} B/cell",
        );
        assert!(
            ratio > 3.0,
            "a budget-sized bucket of K=30 liftover sites should exceed budget several-fold; \
             got {ratio:.1}x",
        );

        // THE FIX: width-aware boundaries size a K=30 bucket so its projected Arrow footprint
        // stays within budget, where the old uniform sizing above was ~3.9x over.
        let wide_sites: Vec<UnifiedSite> = (0..5_000)
            .map(|_| {
                let mut s = UnifiedSite::new(GenomicRange::new(0, 10, 11), b"A".to_vec());
                s.alt_alleles = vec![b"C".to_vec(); 29]; // K=30
                s
            })
            .collect();
        let starts =
            glnexus_storage::derive_bucket_boundaries(budget_bytes, &wide_sites, n80k, 2, true);
        let max_bucket = starts.windows(2).map(|w| w[1] - w[0]).max().unwrap();
        let fixed = max_bucket as u128 * n80k as u128 * per_cell_30 as u128;
        let fixed_ratio = fixed as f64 / budget_bytes as f64;
        println!(
            "  FIX: width-aware bucket = {max_bucket} K=30 sites -> Arrow output {:.1} GiB = {:.2}x budget\n",
            gib(fixed as f64),
            fixed_ratio,
        );
        assert!(
            fixed_ratio <= 1.0,
            "width-aware sizing must keep a K=30 bucket's output within budget (was {ratio:.1}x); \
             got {fixed_ratio:.2}x",
        );
    }

    fn site_with_k_alleles(k: usize) -> UnifiedSite {
        use glnexus_core::types::GenomicRange;
        let mut s = UnifiedSite::new(GenomicRange::new(0, 10, 11), b"A".to_vec());
        s.alt_alleles = vec![b"C".to_vec(); k - 1];
        s
    }

    #[test]
    fn build_chunk_lens_single_chunk_when_narrow_or_liftover_off() {
        let sites: Vec<UnifiedSite> = (0..50).map(|_| site_with_k_alleles(2)).collect();
        // liftover off: base cost only -> one chunk at 80k even with the production cap.
        assert_eq!(build_chunk_lens(&sites, 80_000, false, CHUNK_INTERMEDIATE_CAP_BYTES), vec![50]);
        // narrow (K=2) liftover on: still one chunk (per-site cost tiny).
        assert_eq!(build_chunk_lens(&sites, 2_000, true, CHUNK_INTERMEDIATE_CAP_BYTES), vec![50]);
    }

    #[test]
    fn build_chunk_lens_splits_wide_liftover_and_covers_all_sites() {
        let sites: Vec<UnifiedSite> = (0..40).map(|_| site_with_k_alleles(30)).collect();
        let lens = build_chunk_lens(&sites, 80_000, true, CHUNK_INTERMEDIATE_CAP_BYTES);
        assert!(lens.len() > 1, "wide liftover bucket at 80k should split: {lens:?}");
        assert_eq!(lens.iter().sum::<usize>(), sites.len(), "chunks cover every site exactly once");
        assert!(lens.iter().all(|&l| l >= 1), "no empty chunk");
    }

    #[test]
    fn build_chunk_lens_lone_oversized_site_is_own_chunk() {
        let sites = vec![site_with_k_alleles(50)];
        // cap of 1 byte forces splitting, but a lone site still forms exactly one chunk.
        assert_eq!(build_chunk_lens(&sites, 80_000, true, 1), vec![1]);
        // empty bucket -> empty list (caller runs zero chunk iterations).
        assert_eq!(build_chunk_lens(&[], 80_000, true, 1), Vec::<usize>::new());
    }

    /// The streaming build must be chunk-invariant: one chunk per site (cap = 1) produces
    /// byte-identical primary + sidecar batches to a single whole-bucket chunk (cap = MAX).
    /// Guards the collect-then-build -> chunked refactor against any per-chunk state leak.
    #[test]
    fn chunked_build_matches_whole_bucket() {
        use arrow::array::Array;
        use glnexus_core::translate::{AlleleDepths, RecordView};
        use glnexus_core::types::{diploid, GenomicRange};

        let num_samples = 24usize;
        let samples: Vec<Arc<str>> =
            (0..num_samples).map(|i| Arc::from(format!("s{i}").as_str())).collect();
        let config = GenotyperConfig { liftover: true, ..GenotyperConfig::default() };
        let genotyper = ColumnarGenotyper::new(RegionRefCoverage::new(), samples, config);

        // Mixed-width sites so chunk boundaries fall at varied allele widths.
        let mut sites = Vec::new();
        for (s, &k) in [3usize, 8, 2, 16, 5, 30].iter().enumerate() {
            let pl_slots = diploid::num_genotypes(k);
            let start = 100 + s as u64 * 10;
            let mut site =
                UnifiedSite::new(GenomicRange::new(0, start, start + 1), b"A".to_vec());
            site.alt_alleles = (1..k).map(|a| vec![b'A' + (a as u8 % 20) + 1]).collect();
            site.allele_frequencies = vec![0.01; k - 1];
            let allele_map: Vec<i32> = (0..k as i32).collect();
            let pl_full: Vec<i32> = (0..pl_slots as i32).collect();
            for sample_idx in 0..num_samples as u32 {
                site.record_views.push((
                    sample_idx,
                    vec![RecordView {
                        gt: (0, 1),
                        allele_map: allele_map.clone(),
                        lost: vec![false; k],
                        is_deletion: vec![false; k],
                        pl_full: pl_full.clone(),
                        pl: Some(vec![0, 1, 2]),
                        ad: AlleleDepths { reference: Some(10), alt: vec![Some(1); k - 1] },
                        primary_alt_ad: Some(1),
                        dp: Some(30),
                        gq: Some(50),
                        qual: None,
                        calls_star: false,
                        sb: None,
                        range: (start, start + 1),
                    }],
                ));
            }
            sites.push(site);
        }

        let (whole, whole_sc, _) = genotyper
            .genotype_sites_to_batch_with_sidecar_capped(
                &sites,
                DEFAULT_SAMPLES_PER_BLOCK,
                u64::MAX,
            )
            .expect("whole-bucket build");
        let (chunked, chunked_sc, _) = genotyper
            .genotype_sites_to_batch_with_sidecar_capped(&sites, DEFAULT_SAMPLES_PER_BLOCK, 1)
            .expect("per-site chunked build");

        assert_eq!(whole.schema(), chunked.schema(), "primary schema stable under chunking");
        for (i, (a, b)) in whole.columns().iter().zip(chunked.columns()).enumerate() {
            assert_eq!(a.to_data(), b.to_data(), "primary column {i} differs under chunking");
        }
        let whole_sc = whole_sc.expect("sidecar present (liftover on)");
        let chunked_sc = chunked_sc.expect("sidecar present (liftover on)");
        for (i, (a, b)) in whole_sc.columns().iter().zip(chunked_sc.columns()).enumerate() {
            assert_eq!(a.to_data(), b.to_data(), "sidecar column {i} differs under chunking");
        }
    }
}
