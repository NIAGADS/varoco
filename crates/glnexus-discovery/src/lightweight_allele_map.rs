//! Lightweight allele map for streaming discovery.
//!
//! Unlike `AlleleMap`, this version does NOT store per-sample observations.
//! Instead, it only aggregates statistics needed for unification:
//! - TopAQ (top 10 AQ scores)
//! - ZygosityGQ (GQ distribution by zygosity)
//! - Sample count and filtered status
//!
//! Sample observations are streamed to Parquet during discovery, not accumulated.

use dashmap::DashMap;
use glnexus_core::types::{AlleleKey, DiscoveredAllele, DiscoveryStats, GenomicRange, TopAQ, ZygosityGQ};
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;
use std::sync::atomic::{AtomicU64, Ordering};

/// Hash key for alleles: (chrom_id, start, end, sequence)
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct AlleleHashKey {
    pub chrom_id: u32,
    pub start: u64,
    pub end: u64,
    pub sequence: Vec<u8>,
}

impl AlleleHashKey {
    pub fn from_allele_key(key: &AlleleKey) -> Self {
        Self {
            chrom_id: key.range.chrom_id,
            start: key.range.start,
            end: key.range.end,
            sequence: key.sequence.clone(),
        }
    }
}

/// Lightweight merged allele - no sample observations.
///
/// This stores only the aggregated statistics needed for unification,
/// without the per-sample data that causes memory explosion.
#[derive(Debug, Clone)]
pub struct LightweightMergedAllele {
    /// Genomic range
    pub range: GenomicRange,
    /// Allele sequence (ALT)
    pub sequence: Vec<u8>,
    /// Reference sequence at this position
    pub ref_seq: Vec<u8>,
    /// Whether this is a reference allele
    pub is_ref: bool,
    /// Top AQ scores across all samples (aggregated)
    pub top_aq: TopAQ,
    /// Zygosity by GQ histogram (aggregated)
    pub zygosity_gq: ZygosityGQ,
    /// Whether all occurrences were filtered
    pub all_filtered: bool,
    /// Number of samples observing this allele
    pub sample_count: u32,
    // NOTE: No sample_observations field - that's the memory savings!
}

impl LightweightMergedAllele {
    pub fn new(allele: &DiscoveredAllele) -> Self {
        Self {
            range: allele.key.range,
            sequence: allele.key.sequence.clone(),
            ref_seq: allele.ref_seq.clone(),
            is_ref: allele.key.is_ref,
            top_aq: allele.top_aq.clone(),
            zygosity_gq: allele.zygosity_gq.clone(),
            all_filtered: allele.all_filtered,
            sample_count: allele.sample_count,
        }
    }

    /// Merge another observation of the same allele.
    ///
    /// Only aggregates statistics - sample observations are streamed separately.
    pub fn merge(&mut self, other: &DiscoveredAllele) {
        debug_assert_eq!(self.sequence, other.key.sequence);
        debug_assert_eq!(self.range, other.key.range);

        // Merge quality scores
        self.top_aq.merge(&other.top_aq);
        self.zygosity_gq.merge(&other.zygosity_gq);

        // all_filtered only true if ALL occurrences filtered
        self.all_filtered = self.all_filtered && other.all_filtered;

        // Increment sample count
        self.sample_count = self.sample_count.saturating_add(other.sample_count);
    }

    /// Convert to a DiscoveredAllele (without sample observations).
    ///
    /// Used for compatibility with the existing unifier.
    pub fn to_discovered_allele(&self) -> DiscoveredAllele {
        let key = AlleleKey::new(self.range, self.sequence.clone(), self.is_ref);
        DiscoveredAllele {
            key,
            ref_seq: self.ref_seq.clone(),
            top_aq: self.top_aq.clone(),
            zygosity_gq: self.zygosity_gq.clone(),
            all_filtered: self.all_filtered,
            sample_count: self.sample_count,
            sample_observations: Vec::new(), // Empty! This is the key difference.
        }
    }
}

/// Lightweight concurrent allele map for streaming discovery.
///
/// Uses DashMap for lock-free concurrent access but does NOT store
/// per-sample observations. Those are streamed to Parquet separately.
pub struct LightweightAlleleMap {
    /// The underlying concurrent map
    map: DashMap<AlleleHashKey, LightweightMergedAllele, BuildHasherDefault<FxHasher>>,
    /// Statistics
    samples_processed: AtomicU64,
    records_processed: AtomicU64,
    alleles_discovered: AtomicU64,
}

impl LightweightAlleleMap {
    /// Create a new empty allele map
    pub fn new() -> Self {
        Self {
            map: DashMap::with_hasher(BuildHasherDefault::<FxHasher>::default()),
            samples_processed: AtomicU64::new(0),
            records_processed: AtomicU64::new(0),
            alleles_discovered: AtomicU64::new(0),
        }
    }

    /// Create with initial capacity
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            map: DashMap::with_capacity_and_hasher(
                capacity,
                BuildHasherDefault::<FxHasher>::default(),
            ),
            samples_processed: AtomicU64::new(0),
            records_processed: AtomicU64::new(0),
            alleles_discovered: AtomicU64::new(0),
        }
    }

    /// Insert or merge an allele (statistics only, no observations).
    pub fn insert_or_merge(&self, allele: &DiscoveredAllele) {
        let key = AlleleHashKey::from_allele_key(&allele.key);

        self.map
            .entry(key)
            .and_modify(|existing| {
                existing.merge(allele);
            })
            .or_insert_with(|| {
                self.alleles_discovered.fetch_add(1, Ordering::Relaxed);
                LightweightMergedAllele::new(allele)
            });
    }

    /// Insert multiple alleles from a sample (statistics only).
    pub fn insert_sample_alleles(&self, alleles: &[DiscoveredAllele]) {
        for allele in alleles {
            self.insert_or_merge(allele);
        }
        self.samples_processed.fetch_add(1, Ordering::Relaxed);
    }

    /// Record that a batch of records was processed
    pub fn record_processed(&self, count: u64) {
        self.records_processed.fetch_add(count, Ordering::Relaxed);
    }

    /// Get the number of unique alleles
    pub fn len(&self) -> usize {
        self.map.len()
    }

    /// Check if empty
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    /// Get statistics
    pub fn stats(&self) -> DiscoveryStats {
        DiscoveryStats {
            samples_processed: self.samples_processed.load(Ordering::Relaxed),
            records_processed: self.records_processed.load(Ordering::Relaxed),
            alleles_discovered: self.alleles_discovered.load(Ordering::Relaxed),
            alleles_after_merge: self.map.len() as u64,
            alleles_after_filter: 0,
            sites_unified: 0,
            vcf_read_time: 0.0,
            allele_merge_time: 0.0,
            unification_time: 0.0,
            total_time: 0.0,
        }
    }

    /// Get all alleles sorted by position.
    ///
    /// Returns LightweightMergedAllele which can be converted to DiscoveredAllele
    /// for compatibility with the existing unifier.
    pub fn sorted_alleles(&self) -> Vec<LightweightMergedAllele> {
        let mut alleles: Vec<LightweightMergedAllele> = self
            .map
            .iter()
            .map(|entry| entry.value().clone())
            .collect();

        alleles.sort_by(|a, b| {
            a.range
                .chrom_id
                .cmp(&b.range.chrom_id)
                .then(a.range.start.cmp(&b.range.start))
                .then(a.range.end.cmp(&b.range.end))
                .then(a.sequence.cmp(&b.sequence))
        });

        alleles
    }

    /// Clear the map
    pub fn clear(&self) {
        self.map.clear();
        self.samples_processed.store(0, Ordering::Relaxed);
        self.records_processed.store(0, Ordering::Relaxed);
        self.alleles_discovered.store(0, Ordering::Relaxed);
    }
}

impl Default for LightweightAlleleMap {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lightweight_allele_map_insert_merge() {
        let map = LightweightAlleleMap::new();

        let range = GenomicRange::new(1, 100, 101);
        let key = AlleleKey::new(range, b"G".to_vec(), false);
        let ref_seq = b"A".to_vec();
        let allele1 = DiscoveredAllele::new(key.clone(), ref_seq.clone(), 50, 30, 1, false);

        map.insert_or_merge(&allele1);
        assert_eq!(map.len(), 1);

        // Add same allele from another sample
        let allele2 = DiscoveredAllele::new(key, ref_seq, 60, 40, 2, false);
        map.insert_or_merge(&allele2);
        assert_eq!(map.len(), 1); // Still 1 allele, but merged

        let alleles = map.sorted_alleles();
        assert_eq!(alleles.len(), 1);
        assert_eq!(alleles[0].sample_count, 2);
        assert_eq!(alleles[0].top_aq.best(), 60);
        assert_eq!(alleles[0].top_aq.second_best(), 50);
    }

    #[test]
    fn test_to_discovered_allele_has_empty_observations() {
        let map = LightweightAlleleMap::new();

        let range = GenomicRange::new(1, 100, 101);
        let key = AlleleKey::new(range, b"G".to_vec(), false);
        let allele = DiscoveredAllele::new(key, b"A".to_vec(), 50, 30, 1, false);
        map.insert_or_merge(&allele);

        let alleles = map.sorted_alleles();
        let discovered = alleles[0].to_discovered_allele();

        // Key property: sample_observations is empty
        assert!(discovered.sample_observations.is_empty());
        // But statistics are preserved
        assert_eq!(discovered.sample_count, 1);
        assert_eq!(discovered.top_aq.best(), 50);
    }
}
