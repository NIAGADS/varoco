//! Stage 3: Genotype Calling
//!
//! This module translates input gVCF genotypes to unified output genotypes via
//! the columnar genotyper: parallel processing with direct Arrow output.
//!
//! Process:
//! 1. For each unified site:
//!    - Look up variant observations from discovery
//!    - Look up reference coverage for remaining samples
//!    - Emit genotype calls for all samples

pub mod columnar_genotyper;
mod config;

pub use columnar_genotyper::{ColumnarGenotyper, CoverageSource};
pub use config::GenotyperConfig;
