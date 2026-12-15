//! Configuration for unified allele discovery.
//!
//! This module contains configuration types that don't require CLI parsing.
//! CLI argument parsing (CliArgs) is in the main binary crate.

use serde::{Deserialize, Serialize};

/// Database mode for handling the internal storage
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum DatabaseMode {
    /// Truncate existing database and create fresh (default)
    #[default]
    Truncate,
    /// Reuse existing database without modifications (read-only)
    Reuse,
}

impl std::fmt::Display for DatabaseMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DatabaseMode::Truncate => write!(f, "truncate"),
            DatabaseMode::Reuse => write!(f, "reuse"),
        }
    }
}

/// Preference for allele selection when pruning to max_alleles_per_site
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum AllelePreference {
    /// Prefer common alleles (higher copy count) - GLnexus default
    #[default]
    Common,
    /// Prefer smaller alleles (shorter sequence length)
    Small,
}

impl std::fmt::Display for AllelePreference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            AllelePreference::Common => write!(f, "common"),
            AllelePreference::Small => write!(f, "small"),
        }
    }
}

/// Unifier configuration (thresholds for allele filtering)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UnifierConfig {
    /// Minimum AQ for single strong observation
    pub min_aq1: i32,
    /// Minimum AQ for alleles with multiple observations
    pub min_aq2: i32,
    /// Minimum GQ for genotype calls
    pub min_gq: u32,
    /// Minimum total allele copy number
    pub min_copy_number: u64,
    /// Drop alleles where all occurrences were filtered
    pub drop_filtered: bool,
    /// Maximum alleles per unified site (0 = unlimited)
    pub max_alleles_per_site: usize,
    /// Preference for allele selection when pruning
    pub preference: AllelePreference,
    /// Create separate monoallelic sites for alleles that pass quality
    /// filters but are pruned due to max_alleles_per_site limit
    pub monoallelic_sites_for_lost_alleles: bool,
}

impl Default for UnifierConfig {
    fn default() -> Self {
        Self {
            min_aq1: 10,
            min_aq2: 0,
            min_gq: 0,
            min_copy_number: 1,
            drop_filtered: false,
            max_alleles_per_site: 32,
            preference: AllelePreference::default(),
            monoallelic_sites_for_lost_alleles: false,
        }
    }
}

/// Runtime configuration
#[derive(Debug, Clone)]
pub struct RuntimeConfig {
    /// Number of worker threads
    pub threads: usize,
    /// Memory limit in bytes
    pub memory_limit: usize,
    /// Database mode
    pub db_mode: DatabaseMode,
}

impl Default for RuntimeConfig {
    fn default() -> Self {
        Self {
            threads: num_cpus::get(),
            memory_limit: 8 * 1024 * 1024 * 1024, // 8 GB
            db_mode: DatabaseMode::default(),
        }
    }
}

// Helper function to get CPU count (used in default)
mod num_cpus {
    pub fn get() -> usize {
        std::thread::available_parallelism()
            .map(|p| p.get())
            .unwrap_or(1)
    }
}
