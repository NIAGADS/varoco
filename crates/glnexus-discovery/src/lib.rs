//! Allele discovery and merging across samples.

mod allele_map;
mod export;
mod lightweight_allele_map;
mod streaming_pipeline;
pub mod unifier;

pub use allele_map::{AlleleHashKey, AlleleMap, MergedAllele, OriginalAlleleForm};
pub use export::{write_discovered_alleles_tsv, write_unification_map_tsv, UnificationMapEntry};
pub use lightweight_allele_map::{LightweightAlleleMap, LightweightMergedAllele};
pub use streaming_pipeline::{StreamingConfig, StreamingDiscoveryPipeline, StreamingDiscoveryResult};
pub use unifier::{Unifier, UnificationEntry};
