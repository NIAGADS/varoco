//! GLnexus-Rust Core: Core types and configuration with minimal dependencies.
//!
//! This crate provides the foundational types used throughout glnexus-rust
//! without bringing in heavy dependencies like DataFusion or Arrow.

pub mod config;
pub mod genotype_factory;
pub mod provenance;
pub mod region;
pub mod revise;
pub mod trace;
pub mod translate;
pub mod types;

/// Prelude module for convenient imports
pub mod prelude {
    pub use crate::config::{AllelePreference, DatabaseMode, RuntimeConfig, UnifierConfig};
    pub use crate::genotype_factory::{
        normalize_diploid_alleles, gt_from_zygosity, GenotypeBuilder, hom_ref, no_call,
    };
    pub use crate::region::{load_gvcf_list, Region, RegionSet};
    pub use crate::types::{
        AlleleKey, DiscoveredAllele, DiscoveryStats, GenomicRange, MinimizedAllele,
        RefBlockInterval, RegionRefCoverage, SampleAlleleObservation, SampleGenotype,
        SampleRefCoverage, TopAQ, UnifiedAllele, UnifiedSite, ZygosityGQ, GQ_BAND_COUNT, MAX_AQ,
        TOP_AQ_COUNT,
    };
}
