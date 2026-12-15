//! Storage layer using DataFusion and Arrow.
//!
//! This crate is isolated from the rest of the project to minimize recompilation
//! when making changes to other parts of the codebase. DataFusion and Arrow have
//! significant compile times, so keeping them in a separate crate means they only
//! need to be recompiled when this crate's code changes.
//!
//! # Genotype Storage Format
//!
//! Columnar: one row per site with FixedSizeList arrays for all samples. Enables:
//! - SIMD vectorized operations (process 8+ genotypes per CPU instruction)
//! - 20,000x fewer rows for better query performance
//! - Native DataFusion UDF support
//!
//! Use `ColumnarGenotyper::genotype_sites_to_batch()` for new code.
//!
//! # DataFusion UDFs
//!
//! Register genotype UDFs with `register_genotype_udfs()`:
//! - `count_het(gt)` - Count heterozygous samples
//! - `count_hom_alt(gt)` - Count homozygous alt samples
//! - `count_missing(gt)` - Count missing genotypes
//! - `allele_frequency(gt, allele)` - Calculate allele frequency
//! - `is_het_at(gt, sample_idx)` - Check if sample is het at site
//! - `get_gt_at(gt, sample_idx)` - Get packed GT for sample

mod arrow_store;
mod config;
mod observation_buckets;
pub mod shard_manifest;
mod parquet_loader;
pub mod region_split;
pub mod per_sample_coverage;
mod schema;
pub mod streaming;
pub mod udf;

pub use arrow_store::{load_unified_sites_sync, SummaryStats, UnifiedAlleleStore};
pub use config::{CompressionCodec, StorageConfig, StorageMetrics};
pub use schema::{
    allele_schema, columnar_genotypes_schema, columnar_genotypes_schema_legacy,
    create_unified_site_batch,
    dp_gq_packed, gt_packed, num_sample_blocks, provenance, rnc_packed,
    unified_site_schema, DEFAULT_SAMPLES_PER_BLOCK,
};
pub use streaming::{
    ref_coverage_schema, sparse_observation_schema, ParallelWriterPool,
    ProgressTracker, RefCoverageInterval, SparseObservation, ThreadLocalWriter,
};
pub use parquet_loader::{load_observations_into_sites, load_observations_into_sites_from_files, load_ref_coverage_from_parquet, load_sample_names_from_parquet};
pub use observation_buckets::{
    available_system_memory_bytes, check_memory_budget, derive_bucket_boundaries,
    derive_bucket_size, partition_observations, total_system_memory_bytes, BucketSet,
};
pub use shard_manifest::{ShardManifest, ShardEntry};
pub use per_sample_coverage::{
    CoverageCollector, CoverageCollectorPool, PerSampleCoverageStore, PerSampleCoverageWriter,
    CoverageInterval as PerSampleCoverageInterval, RefCov,
};
pub use udf::register_genotype_udfs;

/// Parquet footer key naming the varoco build that wrote a store file.
pub const PRODUCER_KEY: &str = "varoco.version";

static PRODUCER_VERSION: std::sync::OnceLock<String> = std::sync::OnceLock::new();

/// Called once at startup by the binary, which alone knows its build; the first call wins.
pub fn set_producer_version(version: &str) {
    PRODUCER_VERSION.get_or_init(|| version.to_string());
}

pub fn producer_version() -> Option<&'static str> {
    PRODUCER_VERSION.get().map(String::as_str)
}

/// Footer metadata for a store file's `WriterProperties`; `None` before `set_producer_version`.
pub fn producer_metadata() -> Option<Vec<parquet::file::metadata::KeyValue>> {
    producer_version()
        .map(|version| vec![parquet::file::metadata::KeyValue::new(PRODUCER_KEY.to_string(), version.to_string())])
}
