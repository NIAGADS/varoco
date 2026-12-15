//! GLnexus-Rust: High-performance gVCF joint calling with unified allele discovery.
//!
//! This library provides tools for:
//! - Reading indexed VCF/gVCF files in parallel
//! - Discovering alleles across samples with AQ and zGQ metrics
//! - Merging alleles across samples using concurrent data structures
//! - Unifying alleles into sites with configurable filters
//! - Storing results in Arrow/Parquet format via DataFusion
//!
//! # Architecture
//!
//! The pipeline consists of three main phases:
//!
//! 1. **Discovery Phase**: Extract alleles from each sample, computing quality metrics
//! 2. **Merge Phase**: Combine alleles across samples using DashMap
//! 3. **Unification Phase**: Group alleles into sites and apply filters
//!
//! # Crate Structure (for fast compilation)
//!
//! The library is split into workspace crates to minimize recompilation:
//!
//! - `glnexus-core`: Core types with minimal dependencies
//! - `glnexus-vcf`: VCF reading (depends on noodles)
//! - `glnexus-discovery`: Pipeline logic (depends on core, vcf)
//! - `glnexus-storage`: Arrow/DataFusion storage (heavy deps isolated)
//!
//! # Example
//!
//! ```ignore
//! use varoco::prelude::*;
//!
//! #[tokio::main]
//! async fn main() -> anyhow::Result<()> {
//!     // Load configuration
//!     let regions = RegionSet::from_bed("regions.bed")?;
//!     let vcf_paths = load_gvcf_list("samples.txt")?;
//!
//!     // Discovery + unification run via the streaming pipeline (the only
//!     // discovery path); see `StreamingDiscoveryPipeline` and the `varoco`
//!     // binary. Results are written to `output/unified_sites.parquet`.
//!
//!     Ok(())
//! }
//! ```

// Re-export workspace crates
pub use glnexus_core as core;
pub use glnexus_discovery as discovery;
pub use glnexus_storage as storage;
pub use glnexus_vcf as vcf;

// Re-export commonly used modules at the top level for convenience
pub mod config {
    pub use glnexus_core::config::*;
}

pub mod region {
    pub use glnexus_core::region::*;
}

pub mod types {
    pub use glnexus_core::types::*;
}

/// Prelude module for convenient imports
pub mod prelude {
    // Core types
    pub use glnexus_core::prelude::*;

    // Discovery
    pub use glnexus_discovery::{AlleleMap, Unifier};

    // Storage
    pub use glnexus_storage::UnifiedAlleleStore;

    // VCF
    pub use glnexus_vcf::{IndexedVcfReader, VcfReaderPool};
}
