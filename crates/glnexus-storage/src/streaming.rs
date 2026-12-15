//! Streaming writer for memory-efficient discovery.
//!
//! # Sparse Storage Strategy
//!
//! Most samples at most sites are 0/0 (reference). We only store the exceptions:
//! - Samples WITH variants: stored in observations Parquet
//! - Samples WITHOUT variants: derived from ref_coverage during genotyping
//!
//! For 10M sites × 50k samples with 1% variant rate:
//! - Dense storage: 10M × 50k × 50 bytes = 25 TB
//! - Sparse storage: 10M × 500 × 50 bytes = 250 GB (100x smaller!)
//!
//! # Parallel Writes (Option 2)
//!
//! Each thread writes to its own Parquet file:
//! - observations_0000.parquet, observations_0001.parquet, ...
//! - Zero lock contention during writes
//! - DataFusion queries all files as one table (essentially free)
//!
//! # Architecture
//!
//! ```text
//! Thread 0 ──► observations_0000.parquet ─┐
//! Thread 1 ──► observations_0001.parquet ─┼──► DataFusion UNION ALL (free)
//! Thread N ──► observations_000N.parquet ─┘
//!
//! Genotyping:
//!   ctx.register_parquet("obs", "output/observations_*.parquet")
//!   SELECT * FROM obs WHERE pos = 12345  // Parallel read across files
//! ```

use anyhow::Result;
use arrow::array::{
    ArrayRef, BinaryBuilder, BooleanBuilder, FixedSizeListBuilder, Float32Builder, Int32Builder,
    ListBuilder, RecordBatch, UInt16Builder, UInt32Builder, UInt64Builder, UInt8Builder,
};
use arrow::datatypes::{DataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};
use tracing::{debug, info};

// =============================================================================
// SPARSE OBSERVATION SCHEMA
// =============================================================================

/// Schema for sparse variant observations.
///
/// Only stores samples that have variants at each position (not 0/0 samples).
/// This is typically 1-5% of all samples, giving 20-100x storage reduction.
///
/// Key design decisions:
/// - Minimal allele key: (chrom_id, pos, alt_allele) - ref derived from unified site
/// - No end position: derived from ref + alt lengths during genotyping
/// - Packed fields where possible
/// - original_allele_idx enables proper multiallelic genotype remapping
pub fn sparse_observation_schema() -> Schema {
    Schema::new(vec![
        // Position key (minimal - no redundant ref/end)
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("pos", DataType::UInt64, false),
        Field::new("alt_allele", DataType::Binary, false), // For matching to unified site
        Field::new("ref_len", DataType::UInt32, false),   // Original REF length for ALT padding (u32: no 255 cap, so >255bp deletions reach all spanned sites)
        // Sample identification
        Field::new("sample_idx", DataType::UInt32, false),
        // Genotype data
        Field::new("gt_packed", DataType::UInt16, false), // Packed genotype (original VCF indices)
        Field::new("original_allele_idx", DataType::UInt8, false), // Original VCF allele index (1-based)
        Field::new("dp", DataType::UInt16, true),         // Read depth
        Field::new("gq", DataType::UInt8, true),          // Genotype quality (0-99 fits in u8)
        // For allele quality filtering during unification
        Field::new("aq", DataType::Int32, false),
        Field::new("zygosity", DataType::UInt8, false), // 1=het, 2=hom
        // For half-call detection and depth filtering (per C++ GLnexus two-level depth check)
        Field::new("ref_ad", DataType::UInt16, true), // AD[0], reference allele depth
        Field::new("alt_ad", DataType::UInt16, true), // AD[original_allele_idx], called ALT allele depth
        // For distinguishing LostDeletion (`-`) from LostAllele (`L`) RNC codes
        Field::new("is_deletion", DataType::Boolean, false), // True if ALT is proper prefix of REF
        // Biallelic PL for genotype revision (optional)
        Field::new("pl_hom_ref", DataType::Int32, true),
        Field::new("pl_het", DataType::Int32, true),
        Field::new("pl_hom_alt", DataType::Int32, true),
        // For OverlappingVariants detection when * record overlaps with confident non-* record
        Field::new("calls_star", DataType::Boolean, false),
        // Number of ALT alleles in source record (needed to interpret pl_full)
        Field::new("n_alts", DataType::UInt8, false),
        // Full PL array for multi-allelic records (nullable, only populated when n_alts > 1)
        // Int32 preserves the CLI's INT_MAX "impossible genotype" PL values verbatim; an
        // i16 clamp to 32767 diverged the liftover PL sidecar at multiallelic hom-alt slots.
        Field::new(
            "pl_full",
            DataType::List(Arc::new(Field::new("item", DataType::Int32, true))),
            true,
        ),
        // Record-scalar SB 4-tuple, lifted verbatim from the source FORMAT field
        // (Number=4, no remap). Whole-field null when the source record had no SB.
        Field::new(
            "sb",
            DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int32, true)), 4),
            true,
        ),
        // Record QUAL, the half-call ranking key. Last, so the loader's positional indices hold.
        Field::new("qual", DataType::Float32, true),
    ])
}

/// Schema for reference coverage blocks.
///
/// Stores intervals where samples have reference coverage.
/// Used to determine 0/0 calls during genotyping.
pub fn ref_coverage_schema() -> Schema {
    Schema::new(vec![
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
        Field::new("min_dp", DataType::UInt16, false), // Capped to u16
        Field::new("gq", DataType::UInt8, false),      // 0-99 fits in u8
    ])
}

// =============================================================================
// DATA STRUCTURES
// =============================================================================

/// A sparse variant observation from a single sample.
///
/// Only created for samples that have actual variants (not 0/0).
#[derive(Debug, Clone)]
pub struct SparseObservation {
    pub chrom_id: u32,
    pub pos: u64,
    pub alt_allele: Vec<u8>,
    /// Original REF allele length - needed for padding ALT during genotyping lookup.
    pub ref_len: u32,
    pub sample_idx: u32,
    pub gt_packed: u16,
    /// Original VCF allele index (1-based) for this observation's ALT allele.
    /// Used to remap gt_packed indices to unified site indices during loading.
    pub original_allele_idx: u8,
    pub dp: Option<u16>,
    pub gq: Option<u8>,
    pub aq: i32,
    pub zygosity: u8,
    pub ref_ad: Option<u16>,
    /// ALT allele depth (AD[original_allele_idx]) for two-level depth check
    pub alt_ad: Option<u16>,
    /// True if this is a deletion (ALT is a proper prefix of REF).
    /// Used to distinguish LostDeletion (`-`) from LostAllele (`L`) RNC codes.
    pub is_deletion: bool,
    pub pl_biallelic: Option<[i32; 3]>,
    /// True if this observation calls the '*' (spanning deletion) allele.
    /// Used to detect OverlappingVariants when confident non-* overlaps with *.
    pub calls_star: bool,
    /// Number of ALT alleles in the source VCF record.
    /// Used to interpret pl_full array (n_genotypes = (n_alts+1)*(n_alts+2)/2).
    pub n_alts: u8,
    /// Full PL array for multi-allelic records (n_alts > 1).
    /// Only populated when needed for accurate genotype revision.
    /// i32 preserves the source record's INT_MAX PL values verbatim (no i16 clamp).
    pub pl_full: Option<Vec<i32>>,
    /// Record-scalar SB 4-tuple lifted verbatim from the source FORMAT field
    /// (Number=4, no remap). `None` when the source record carried no SB.
    pub sb: Option<[i32; 4]>,
    /// The source record's QUAL, which ranks overlapping half-calls. `None` when missing.
    pub qual: Option<f32>,
}

/// A reference coverage interval from a single sample.
#[derive(Debug, Clone)]
pub struct RefCoverageInterval {
    pub chrom_id: u32,
    pub sample_idx: u32,
    pub start: u64,
    pub end: u64,
    pub min_dp: u16,
    pub gq: u8,
}

// =============================================================================
// PARALLEL STREAMING WRITER
// =============================================================================

/// Thread-local streaming writer for parallel Parquet output.
///
/// Each thread gets its own writer instance, writing to a unique file.
/// No synchronization needed - maximum throughput.
pub struct ThreadLocalWriter {
    /// Thread/worker ID for file naming
    worker_id: usize,
    /// Directory for output files
    output_dir: PathBuf,
    /// ZSTD compression level
    zstd_level: i32,
    /// Batch size for buffering
    batch_size: usize,
    /// Observation buffer
    obs_buffer: Vec<SparseObservation>,
    /// Ref coverage buffer
    ref_buffer: Vec<RefCoverageInterval>,
    /// Observation writer (lazy init)
    obs_writer: Option<ArrowWriter<File>>,
    /// Ref coverage writer (lazy init)
    ref_writer: Option<ArrowWriter<File>>,
    /// Counts
    obs_written: u64,
    ref_written: u64,
}

impl ThreadLocalWriter {
    /// Create a new thread-local writer.
    pub fn new(
        worker_id: usize,
        output_dir: impl AsRef<Path>,
        zstd_level: i32,
        batch_size: usize,
    ) -> Self {
        Self {
            worker_id,
            output_dir: output_dir.as_ref().to_path_buf(),
            zstd_level,
            batch_size,
            obs_buffer: Vec::with_capacity(batch_size),
            ref_buffer: Vec::with_capacity(batch_size / 10),
            obs_writer: None,
            ref_writer: None,
            obs_written: 0,
            ref_written: 0,
        }
    }

    /// Get the path to this worker's observations file.
    pub fn observations_path(&self) -> PathBuf {
        self.output_dir
            .join(format!("observations_{:04}.parquet", self.worker_id))
    }

    /// Get the path to this worker's ref coverage file.
    pub fn ref_coverage_path(&self) -> PathBuf {
        self.output_dir
            .join(format!("ref_coverage_{:04}.parquet", self.worker_id))
    }

    /// Add a sparse observation.
    pub fn add_observation(&mut self, obs: SparseObservation) -> Result<()> {
        self.obs_buffer.push(obs);
        if self.obs_buffer.len() >= self.batch_size {
            self.flush_observations()?;
        }
        Ok(())
    }

    /// Add multiple observations.
    pub fn add_observations(&mut self, observations: impl IntoIterator<Item = SparseObservation>) -> Result<()> {
        for obs in observations {
            self.add_observation(obs)?;
        }
        Ok(())
    }

    /// Add a ref coverage interval.
    pub fn add_ref_coverage(&mut self, interval: RefCoverageInterval) -> Result<()> {
        self.ref_buffer.push(interval);
        if self.ref_buffer.len() >= self.batch_size / 10 {
            self.flush_ref_coverage()?;
        }
        Ok(())
    }

    /// Add multiple ref coverage intervals.
    pub fn add_ref_coverages(&mut self, intervals: impl IntoIterator<Item = RefCoverageInterval>) -> Result<()> {
        for interval in intervals {
            self.add_ref_coverage(interval)?;
        }
        Ok(())
    }

    fn writer_props(&self) -> WriterProperties {
        WriterProperties::builder()
            .set_compression(Compression::ZSTD(
                parquet::basic::ZstdLevel::try_new(self.zstd_level).unwrap_or_default(),
            ))
            .set_max_row_group_row_count(Some(100_000))
            .build()
    }

    fn flush_observations(&mut self) -> Result<()> {
        if self.obs_buffer.is_empty() {
            return Ok(());
        }

        if self.obs_writer.is_none() {
            std::fs::create_dir_all(&self.output_dir)?;
            let file = File::create(self.observations_path())?;
            let schema = Arc::new(sparse_observation_schema());
            self.obs_writer = Some(ArrowWriter::try_new(file, schema, Some(self.writer_props()))?);
        }

        let batch = self.build_observation_batch()?;
        let count = batch.num_rows() as u64;
        self.obs_writer.as_mut().unwrap().write(&batch)?;
        self.obs_written += count;
        self.obs_buffer.clear();
        Ok(())
    }

    fn flush_ref_coverage(&mut self) -> Result<()> {
        if self.ref_buffer.is_empty() {
            return Ok(());
        }

        if self.ref_writer.is_none() {
            std::fs::create_dir_all(&self.output_dir)?;
            let file = File::create(self.ref_coverage_path())?;
            let schema = Arc::new(ref_coverage_schema());
            self.ref_writer = Some(ArrowWriter::try_new(file, schema, Some(self.writer_props()))?);
        }

        let batch = self.build_ref_coverage_batch()?;
        let count = batch.num_rows() as u64;
        self.ref_writer.as_mut().unwrap().write(&batch)?;
        self.ref_written += count;
        self.ref_buffer.clear();
        Ok(())
    }

    fn build_observation_batch(&self) -> Result<RecordBatch> {
        let len = self.obs_buffer.len();
        let schema = Arc::new(sparse_observation_schema());

        let mut chrom_id = UInt32Builder::with_capacity(len);
        let mut pos = UInt64Builder::with_capacity(len);
        let mut alt_allele = BinaryBuilder::with_capacity(len, len * 4);
        let mut ref_len = UInt32Builder::with_capacity(len);
        let mut sample_idx = UInt32Builder::with_capacity(len);
        let mut gt_packed = UInt16Builder::with_capacity(len);
        let mut original_allele_idx = UInt8Builder::with_capacity(len);
        let mut dp = UInt16Builder::with_capacity(len);
        let mut gq = UInt8Builder::with_capacity(len);
        let mut aq = Int32Builder::with_capacity(len);
        let mut zygosity = UInt8Builder::with_capacity(len);
        let mut ref_ad = UInt16Builder::with_capacity(len);
        let mut alt_ad = UInt16Builder::with_capacity(len);
        let mut is_deletion = BooleanBuilder::with_capacity(len);
        let mut pl_hom_ref = Int32Builder::with_capacity(len);
        let mut pl_het = Int32Builder::with_capacity(len);
        let mut pl_hom_alt = Int32Builder::with_capacity(len);
        let mut calls_star = BooleanBuilder::with_capacity(len);
        let mut n_alts = UInt8Builder::with_capacity(len);
        let mut pl_full = ListBuilder::new(Int32Builder::with_capacity(len * 3));
        let mut sb_builder = FixedSizeListBuilder::new(Int32Builder::with_capacity(len * 4), 4);
        let mut qual = Float32Builder::with_capacity(len);

        for obs in &self.obs_buffer {
            chrom_id.append_value(obs.chrom_id);
            pos.append_value(obs.pos);
            alt_allele.append_value(&obs.alt_allele);
            ref_len.append_value(obs.ref_len);
            sample_idx.append_value(obs.sample_idx);
            gt_packed.append_value(obs.gt_packed);
            original_allele_idx.append_value(obs.original_allele_idx);
            match obs.dp {
                Some(d) => dp.append_value(d),
                None => dp.append_null(),
            }
            match obs.gq {
                Some(g) => gq.append_value(g),
                None => gq.append_null(),
            }
            aq.append_value(obs.aq);
            zygosity.append_value(obs.zygosity);
            match obs.ref_ad {
                Some(r) => ref_ad.append_value(r),
                None => ref_ad.append_null(),
            }
            match obs.alt_ad {
                Some(a) => alt_ad.append_value(a),
                None => alt_ad.append_null(),
            }
            is_deletion.append_value(obs.is_deletion);
            match &obs.pl_biallelic {
                Some(pl) => {
                    pl_hom_ref.append_value(pl[0]);
                    pl_het.append_value(pl[1]);
                    pl_hom_alt.append_value(pl[2]);
                }
                None => {
                    pl_hom_ref.append_null();
                    pl_het.append_null();
                    pl_hom_alt.append_null();
                }
            }
            calls_star.append_value(obs.calls_star);
            n_alts.append_value(obs.n_alts);
            match &obs.pl_full {
                Some(pl) => {
                    pl_full.values().append_slice(pl);
                    pl_full.append(true);
                }
                None => {
                    pl_full.append(false); // null list
                }
            }
            match &obs.sb {
                Some(sb) => {
                    let values = sb_builder.values();
                    for &component in sb {
                        values.append_value(component);
                    }
                    sb_builder.append(true);
                }
                None => {
                    // 4 null components, then a null fixed-size list entry (whole-field missing).
                    for _ in 0..4 {
                        sb_builder.values().append_null();
                    }
                    sb_builder.append(false);
                }
            }
            qual.append_option(obs.qual);
        }

        let columns: Vec<ArrayRef> = vec![
            Arc::new(chrom_id.finish()),
            Arc::new(pos.finish()),
            Arc::new(alt_allele.finish()),
            Arc::new(ref_len.finish()),
            Arc::new(sample_idx.finish()),
            Arc::new(gt_packed.finish()),
            Arc::new(original_allele_idx.finish()),
            Arc::new(dp.finish()),
            Arc::new(gq.finish()),
            Arc::new(aq.finish()),
            Arc::new(zygosity.finish()),
            Arc::new(ref_ad.finish()),
            Arc::new(alt_ad.finish()),
            Arc::new(is_deletion.finish()),
            Arc::new(pl_hom_ref.finish()),
            Arc::new(pl_het.finish()),
            Arc::new(pl_hom_alt.finish()),
            Arc::new(calls_star.finish()),
            Arc::new(n_alts.finish()),
            Arc::new(pl_full.finish()),
            Arc::new(sb_builder.finish()),
            Arc::new(qual.finish()),
        ];

        Ok(RecordBatch::try_new(schema, columns)?)
    }

    fn build_ref_coverage_batch(&self) -> Result<RecordBatch> {
        let len = self.ref_buffer.len();
        let schema = Arc::new(ref_coverage_schema());

        let mut chrom_id = UInt32Builder::with_capacity(len);
        let mut sample_idx = UInt32Builder::with_capacity(len);
        let mut start = UInt64Builder::with_capacity(len);
        let mut end = UInt64Builder::with_capacity(len);
        let mut min_dp = UInt16Builder::with_capacity(len);
        let mut gq = UInt8Builder::with_capacity(len);

        for interval in &self.ref_buffer {
            chrom_id.append_value(interval.chrom_id);
            sample_idx.append_value(interval.sample_idx);
            start.append_value(interval.start);
            end.append_value(interval.end);
            min_dp.append_value(interval.min_dp);
            gq.append_value(interval.gq);
        }

        let columns: Vec<ArrayRef> = vec![
            Arc::new(chrom_id.finish()),
            Arc::new(sample_idx.finish()),
            Arc::new(start.finish()),
            Arc::new(end.finish()),
            Arc::new(min_dp.finish()),
            Arc::new(gq.finish()),
        ];

        Ok(RecordBatch::try_new(schema, columns)?)
    }

    /// Finalize and close this writer.
    pub fn finalize(&mut self) -> Result<()> {
        self.flush_observations()?;
        self.flush_ref_coverage()?;

        if let Some(writer) = self.obs_writer.take() {
            writer.close()?;
        }
        if let Some(writer) = self.ref_writer.take() {
            writer.close()?;
        }

        if self.obs_written > 0 || self.ref_written > 0 {
            debug!(
                "Worker {} finalized: {} observations, {} ref intervals",
                self.worker_id, self.obs_written, self.ref_written
            );
        }

        Ok(())
    }

    /// Get observation count.
    pub fn observations_count(&self) -> u64 {
        self.obs_written + self.obs_buffer.len() as u64
    }

    /// Get ref coverage count.
    pub fn ref_intervals_count(&self) -> u64 {
        self.ref_written + self.ref_buffer.len() as u64
    }
}

impl Drop for ThreadLocalWriter {
    fn drop(&mut self) {
        let _ = self.finalize();
    }
}

// =============================================================================
// PARALLEL WRITER POOL
// =============================================================================

/// Pool of parallel writers for multi-threaded streaming.
///
/// Manages multiple ThreadLocalWriters and provides aggregate statistics.
pub struct ParallelWriterPool {
    output_dir: PathBuf,
    zstd_level: i32,
    batch_size: usize,
    total_observations: AtomicU64,
    total_ref_intervals: AtomicU64,
    num_workers: AtomicU64,
}

impl ParallelWriterPool {
    /// Create a new parallel writer pool.
    pub fn new(output_dir: impl AsRef<Path>, zstd_level: i32, batch_size: usize) -> Self {
        Self {
            output_dir: output_dir.as_ref().to_path_buf(),
            zstd_level,
            batch_size,
            total_observations: AtomicU64::new(0),
            total_ref_intervals: AtomicU64::new(0),
            num_workers: AtomicU64::new(0),
        }
    }

    /// Create a new thread-local writer for the given worker ID.
    pub fn create_writer(&self, worker_id: usize) -> ThreadLocalWriter {
        self.num_workers.fetch_max(worker_id as u64 + 1, Ordering::Relaxed);
        ThreadLocalWriter::new(worker_id, &self.output_dir, self.zstd_level, self.batch_size)
    }

    /// Record completed writer statistics.
    pub fn record_writer_stats(&self, obs_count: u64, ref_count: u64) {
        self.total_observations.fetch_add(obs_count, Ordering::Relaxed);
        self.total_ref_intervals.fetch_add(ref_count, Ordering::Relaxed);
    }

    /// Get total observations across all workers.
    pub fn total_observations(&self) -> u64 {
        self.total_observations.load(Ordering::Relaxed)
    }

    /// Get total ref intervals across all workers.
    pub fn total_ref_intervals(&self) -> u64 {
        self.total_ref_intervals.load(Ordering::Relaxed)
    }

    /// Get the glob pattern for all observation files.
    pub fn observations_glob(&self) -> PathBuf {
        self.output_dir.join("observations_*.parquet")
    }

    /// Get the glob pattern for all ref coverage files.
    pub fn ref_coverage_glob(&self) -> PathBuf {
        self.output_dir.join("ref_coverage_*.parquet")
    }

    /// Get output directory.
    pub fn output_dir(&self) -> &Path {
        &self.output_dir
    }

    /// Log summary statistics.
    pub fn log_summary(&self) {
        info!(
            "Parallel streaming complete: {} observations, {} ref intervals across {} workers",
            self.total_observations(),
            self.total_ref_intervals(),
            self.num_workers.load(Ordering::Relaxed)
        );
    }
}

impl std::fmt::Debug for ParallelWriterPool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ParallelWriterPool")
            .field("output_dir", &self.output_dir)
            .field("zstd_level", &self.zstd_level)
            .field("batch_size", &self.batch_size)
            .field("total_observations", &self.total_observations())
            .field("total_ref_intervals", &self.total_ref_intervals())
            .finish()
    }
}

// =============================================================================
// PROGRESS TRACKING
// =============================================================================

/// Progress tracker for streaming ingestion.
///
/// Tracks samples processed, variants/records processed, observations written,
/// and provides ETA estimates with throughput metrics.
pub struct ProgressTracker {
    /// Start time
    start_time: Instant,
    /// Total samples to process
    total_samples: u64,
    /// Samples processed
    samples_processed: AtomicU64,
    /// Total variants/records processed
    variants_processed: AtomicU64,
    /// Total observations written
    observations_written: AtomicU64,
    /// Total ref intervals written
    ref_intervals_written: AtomicU64,
    /// Last report time
    last_report: parking_lot::Mutex<Instant>,
    /// Report interval
    report_interval: Duration,
}

impl ProgressTracker {
    /// Create a new progress tracker.
    pub fn new(total_samples: u64) -> Self {
        let now = Instant::now();
        Self {
            start_time: now,
            total_samples,
            samples_processed: AtomicU64::new(0),
            variants_processed: AtomicU64::new(0),
            observations_written: AtomicU64::new(0),
            ref_intervals_written: AtomicU64::new(0),
            last_report: parking_lot::Mutex::new(now),
            report_interval: Duration::from_secs(5),
        }
    }

    /// Record samples processed.
    pub fn add_samples(&self, count: u64) {
        self.samples_processed.fetch_add(count, Ordering::Relaxed);
        self.maybe_report();
    }

    /// Record observations written.
    pub fn add_observations(&self, count: u64) {
        self.observations_written.fetch_add(count, Ordering::Relaxed);
    }

    /// Record ref intervals written.
    pub fn add_ref_intervals(&self, count: u64) {
        self.ref_intervals_written.fetch_add(count, Ordering::Relaxed);
    }

    /// Record variants/records processed.
    pub fn add_variants(&self, count: u64) {
        self.variants_processed.fetch_add(count, Ordering::Relaxed);
    }

    /// Get elapsed time.
    pub fn elapsed(&self) -> Duration {
        self.start_time.elapsed()
    }

    /// Get samples processed.
    pub fn samples_processed(&self) -> u64 {
        self.samples_processed.load(Ordering::Relaxed)
    }

    /// Get observations written.
    pub fn observations_written(&self) -> u64 {
        self.observations_written.load(Ordering::Relaxed)
    }

    /// Get ref intervals written.
    pub fn ref_intervals_written(&self) -> u64 {
        self.ref_intervals_written.load(Ordering::Relaxed)
    }

    /// Get variants/records processed.
    pub fn variants_processed(&self) -> u64 {
        self.variants_processed.load(Ordering::Relaxed)
    }

    /// Get samples per second rate.
    pub fn samples_per_second(&self) -> f64 {
        let elapsed = self.elapsed().as_secs_f64();
        if elapsed > 0.0 {
            self.samples_processed() as f64 / elapsed
        } else {
            0.0
        }
    }

    /// Get variants per second rate.
    pub fn variants_per_second(&self) -> f64 {
        let elapsed = self.elapsed().as_secs_f64();
        if elapsed > 0.0 {
            self.variants_processed() as f64 / elapsed
        } else {
            0.0
        }
    }

    /// Get estimated time remaining.
    pub fn eta(&self) -> Option<Duration> {
        let processed = self.samples_processed();
        let rate = self.samples_per_second();

        if processed == 0 || rate <= 0.0 {
            return None;
        }

        let remaining = self.total_samples.saturating_sub(processed);
        let seconds_remaining = remaining as f64 / rate;
        Some(Duration::from_secs_f64(seconds_remaining))
    }

    /// Format duration as human-readable string.
    pub fn format_duration(d: Duration) -> String {
        let secs = d.as_secs();
        if secs < 60 {
            format!("{}s", secs)
        } else if secs < 3600 {
            format!("{}m {}s", secs / 60, secs % 60)
        } else {
            format!("{}h {}m", secs / 3600, (secs % 3600) / 60)
        }
    }

    /// Format a rate as human-readable string (e.g., "2.4M", "150K", "500").
    fn format_rate(rate: f64) -> String {
        if rate >= 1_000_000.0 {
            format!("{:.1}M", rate / 1_000_000.0)
        } else if rate >= 1_000.0 {
            format!("{:.1}K", rate / 1_000.0)
        } else {
            format!("{:.0}", rate)
        }
    }

    /// Check if we should report progress and do so if needed.
    fn maybe_report(&self) {
        let now = Instant::now();
        let should_report = {
            let last = self.last_report.lock();
            now.duration_since(*last) >= self.report_interval
        };

        if should_report {
            *self.last_report.lock() = now;
            self.report();
        }
    }

    /// Report current progress.
    pub fn report(&self) {
        let processed = self.samples_processed();
        let pct = if self.total_samples > 0 {
            processed as f64 / self.total_samples as f64 * 100.0
        } else {
            0.0
        };

        let sample_rate = self.samples_per_second();
        let variant_rate = self.variants_per_second();
        let elapsed = Self::format_duration(self.elapsed());
        let eta_str = self.eta()
            .map(Self::format_duration)
            .unwrap_or_else(|| "calculating...".to_string());

        info!(
            "Progress: {}/{} samples ({:.1}%) | {} variants/s | {:.1} samples/s | elapsed: {} | ETA: {}",
            processed, self.total_samples, pct, Self::format_rate(variant_rate), sample_rate, elapsed, eta_str
        );
    }

    /// Report final summary.
    pub fn report_final(&self) {
        let elapsed = self.elapsed();
        let sample_rate = self.samples_per_second();
        let variant_rate = self.variants_per_second();
        let variants = self.variants_processed();
        let obs = self.observations_written();
        let refs = self.ref_intervals_written();

        info!(
            "File ingest complete: {} samples, {} variants in {} ({} variants/s, {:.1} samples/s)",
            self.samples_processed(),
            variants,
            Self::format_duration(elapsed),
            Self::format_rate(variant_rate),
            sample_rate
        );
        info!(
            "Written: {} observations, {} ref intervals",
            obs, refs
        );
    }
}

impl std::fmt::Debug for ProgressTracker {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ProgressTracker")
            .field("total_samples", &self.total_samples)
            .field("samples_processed", &self.samples_processed())
            .field("variants_processed", &self.variants_processed())
            .field("observations_written", &self.observations_written())
            .field("elapsed", &self.elapsed())
            .finish()
    }
}

/// Determine if an ALT allele is a deletion (ALT is a proper prefix of REF).
///
/// Per C++ GLnexus `is_deletion()` in genotyper.cc:17-32:
/// - ALT must be strictly shorter than REF
/// - ALT must be a case-insensitive prefix of REF
///
/// This is used to distinguish LostDeletion (`-`) from LostAllele (`L`) RNC codes.
pub fn is_deletion_allele(ref_allele: &[u8], alt_allele: &[u8]) -> bool {
    // ALT must be strictly shorter than REF
    if alt_allele.len() >= ref_allele.len() {
        return false;
    }
    // ALT must match REF as a prefix (case-insensitive)
    for (a, r) in alt_allele.iter().zip(ref_allele.iter()) {
        if !a.eq_ignore_ascii_case(r) {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    #[test]
    fn test_thread_local_writer() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let mut writer = ThreadLocalWriter::new(0, temp_dir.path(), 1, 10);

        for i in 0..25 {
            writer.add_observation(SparseObservation {
                chrom_id: 1,
                pos: 100 + i,
                alt_allele: b"G".to_vec(),
                ref_len: 1, // Single-base REF (e.g., A)
                sample_idx: i as u32 % 5,
                gt_packed: 0x0100,
                original_allele_idx: 1,
                dp: Some(20),
                gq: Some(40),
                qual: None,
                aq: 30,
                zygosity: 1,
                ref_ad: Some(10),
                alt_ad: Some(10),
                is_deletion: false, // SNV, not a deletion
                pl_biallelic: Some([0, 30, 60]),
                calls_star: false, // Not a spanning deletion
                n_alts: 1,
                pl_full: None,
                sb: None,
            })?;
        }

        writer.finalize()?;
        assert_eq!(writer.observations_count(), 25);
        assert!(writer.observations_path().exists());

        Ok(())
    }

    #[test]
    fn test_parallel_writer_pool() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let pool = ParallelWriterPool::new(temp_dir.path(), 1, 10);

        // Simulate 3 workers
        for worker_id in 0..3 {
            let mut writer = pool.create_writer(worker_id);
            for i in 0..10 {
                writer.add_observation(SparseObservation {
                    chrom_id: 1,
                    pos: 100 + i,
                    alt_allele: b"G".to_vec(),
                    ref_len: 1, // Single-base REF
                    sample_idx: worker_id as u32,
                    gt_packed: 0x0100,
                    original_allele_idx: 1,
                    dp: Some(20),
                    gq: Some(40),
                    qual: None,
                    aq: 30,
                    zygosity: 1,
                    ref_ad: None,
                    alt_ad: None,
                    is_deletion: false, // SNV, not a deletion
                    pl_biallelic: None,
                    calls_star: false, // Not a spanning deletion
                    n_alts: 1,
                    pl_full: None,
                    sb: None,
                })?;
            }
            let obs_count = writer.observations_count();
            writer.finalize()?;
            pool.record_writer_stats(obs_count, 0);
        }

        assert_eq!(pool.total_observations(), 30);

        // Verify files exist
        for i in 0..3 {
            let path = temp_dir.path().join(format!("observations_{:04}.parquet", i));
            assert!(path.exists(), "File {:?} should exist", path);
        }

        Ok(())
    }

    #[test]
    fn sb_observation_round_trips() -> Result<()> {
        use arrow::array::{Array, FixedSizeListArray, Int32Array};

        let temp_dir = TempDir::new()?;
        let mut writer = ThreadLocalWriter::new(0, temp_dir.path(), 1, 10);

        writer.add_observation(SparseObservation {
            chrom_id: 1,
            pos: 100,
            alt_allele: b"G".to_vec(),
            ref_len: 1,
            sample_idx: 0,
            gt_packed: 0x0100,
            original_allele_idx: 1,
            dp: Some(20),
            gq: Some(40),
            qual: None,
            aq: 30,
            zygosity: 1,
            ref_ad: Some(10),
            alt_ad: Some(10),
            is_deletion: false,
            pl_biallelic: Some([0, 30, 60]),
            calls_star: false,
            n_alts: 1,
            pl_full: None,
            sb: Some([1, 5, 1, 4]),
        })?;
        writer.add_observation(SparseObservation {
            chrom_id: 1,
            pos: 101,
            alt_allele: b"T".to_vec(),
            ref_len: 1,
            sample_idx: 1,
            gt_packed: 0x0100,
            original_allele_idx: 1,
            dp: Some(15),
            gq: Some(30),
            qual: None,
            aq: 25,
            zygosity: 1,
            ref_ad: Some(8),
            alt_ad: Some(7),
            is_deletion: false,
            pl_biallelic: None,
            calls_star: false,
            n_alts: 1,
            pl_full: None,
            sb: None,
        })?;

        let batch = writer.build_observation_batch()?;
        let sb_col = batch
            .column(20)
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("sb column should be FixedSizeListArray");

        assert!(!sb_col.is_null(0));
        let row0 = sb_col.value(0);
        let row0 = row0
            .as_any()
            .downcast_ref::<Int32Array>()
            .expect("sb row values should be Int32Array");
        assert_eq!(row0.values(), &[1, 5, 1, 4]);

        assert!(sb_col.is_null(1));

        Ok(())
    }

    #[test]
    fn observation_batch_carries_record_qual() -> Result<()> {
        use arrow::array::Array;
        let temp_dir = TempDir::new()?;
        let mut writer = ThreadLocalWriter::new(0, temp_dir.path(), 1, 10);
        for (pos, qual) in [(100, Some(65.6)), (101, None)] {
            writer.add_observation(SparseObservation {
                chrom_id: 1,
                pos,
                alt_allele: b"G".to_vec(),
                ref_len: 1,
                sample_idx: 0,
                gt_packed: 0x0100,
                original_allele_idx: 1,
                dp: Some(20),
                gq: Some(40),
                aq: 30,
                zygosity: 1,
                ref_ad: Some(10),
                alt_ad: Some(10),
                is_deletion: false,
                pl_biallelic: None,
                calls_star: false,
                n_alts: 1,
                pl_full: None,
                sb: None,
                qual,
            })?;
        }

        let batch = writer.build_observation_batch()?;
        let qual_col = batch
            .column_by_name("qual")
            .expect("observation batch has a qual column")
            .as_any()
            .downcast_ref::<arrow::array::Float32Array>()
            .expect("qual column should be Float32Array");
        assert_eq!(qual_col.value(0), 65.6);
        assert!(qual_col.is_null(1));
        Ok(())
    }
}
