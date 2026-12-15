//! Concurrent allele map using DashMap for lock-free merging.

use dashmap::DashMap;
use glnexus_core::types::{
    AlleleKey, DiscoveredAllele, DiscoveryStats, GenomicRange, SampleAlleleObservation, TopAQ,
    ZygosityGQ,
};
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;
use std::sync::atomic::{AtomicU64, Ordering};

/// Hash key for alleles: (chrom_id, start, sequence_hash)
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

/// Original allele form before minimization.
/// Used to build CLI-compatible unification map for genotype lookup.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct OriginalAlleleForm {
    /// Original start position (0-based)
    pub start: u64,
    /// Original end position
    pub end: u64,
    /// Original ALT sequence
    pub alt_seq: Vec<u8>,
}

impl OriginalAlleleForm {
    pub fn new(start: u64, end: u64, alt_seq: Vec<u8>) -> Self {
        Self { start, end, alt_seq }
    }
}

/// Merged allele data stored in the map
#[derive(Debug, Clone)]
pub struct MergedAllele {
    /// Genomic range
    pub range: GenomicRange,
    /// Allele sequence (ALT)
    pub sequence: Vec<u8>,
    /// Reference sequence at this position
    pub ref_seq: Vec<u8>,
    /// Whether this is a reference allele
    pub is_ref: bool,
    /// Top AQ scores across all samples
    pub top_aq: TopAQ,
    /// Zygosity by GQ histogram
    pub zygosity_gq: ZygosityGQ,
    /// Whether all occurrences were filtered
    pub all_filtered: bool,
    /// Number of samples observing this allele
    pub sample_count: u32,
    /// Per-sample observations (for genotype passthrough)
    pub sample_observations: Vec<SampleAlleleObservation>,
    /// Original allele forms before minimization (CLI compatibility).
    /// After minimization, this contains all distinct (start, end, alt_seq) forms
    /// that minimized to this allele's normalized form.
    /// Used to build unification map: original form -> unified allele index.
    pub originals: Vec<OriginalAlleleForm>,
}

impl MergedAllele {
    pub fn new(allele: &DiscoveredAllele) -> Self {
        // Initialize with current form as the first "original"
        // This will be updated during minimization
        let original = OriginalAlleleForm::new(
            allele.key.range.start,
            allele.key.range.end,
            allele.key.sequence.clone(),
        );
        Self {
            range: allele.key.range,
            sequence: allele.key.sequence.clone(),
            ref_seq: allele.ref_seq.clone(),
            is_ref: allele.key.is_ref,
            top_aq: allele.top_aq.clone(),
            zygosity_gq: allele.zygosity_gq.clone(),
            all_filtered: allele.all_filtered,
            sample_count: allele.sample_count,
            sample_observations: allele.sample_observations.clone(),
            originals: vec![original],
        }
    }

    /// Merge another observation of the same allele
    pub fn merge(&mut self, other: &DiscoveredAllele) {
        debug_assert_eq!(self.sequence, other.key.sequence);
        debug_assert_eq!(self.range, other.key.range);

        // Check ref/alt consistency - can't be both ref and alt
        if self.is_ref != other.key.is_ref {
            // This is unusual - log warning but keep the data
            // In practice, an allele is either always REF or always ALT
            tracing::warn!(
                "Allele ref/alt inconsistency at {:?}: was_ref={}, new_is_ref={}",
                self.range,
                self.is_ref,
                other.key.is_ref
            );
        }

        // Merge quality scores
        self.top_aq.merge(&other.top_aq);
        self.zygosity_gq.merge(&other.zygosity_gq);

        // all_filtered only true if ALL occurrences filtered
        self.all_filtered = self.all_filtered && other.all_filtered;

        // Increment sample count
        self.sample_count = self.sample_count.saturating_add(other.sample_count);

        // Merge sample observations
        self.sample_observations
            .extend(other.sample_observations.iter().cloned());
    }

    /// Convert to DiscoveredAllele
    pub fn to_discovered_allele(&self) -> DiscoveredAllele {
        let key = AlleleKey::new(self.range, self.sequence.clone(), self.is_ref);
        DiscoveredAllele {
            key,
            ref_seq: self.ref_seq.clone(),
            top_aq: self.top_aq.clone(),
            zygosity_gq: self.zygosity_gq.clone(),
            all_filtered: self.all_filtered,
            sample_count: self.sample_count,
            sample_observations: self.sample_observations.clone(),
        }
    }
}

/// Concurrent allele map for cross-sample merging.
///
/// Uses DashMap for lock-free concurrent access from multiple worker threads.
pub struct AlleleMap {
    /// The underlying concurrent map
    map: DashMap<AlleleHashKey, MergedAllele, BuildHasherDefault<FxHasher>>,
    /// Statistics
    samples_processed: AtomicU64,
    records_processed: AtomicU64,
    alleles_discovered: AtomicU64,
}

impl AlleleMap {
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

    /// Insert or merge an allele.
    ///
    /// If the allele already exists, merges the new data.
    /// If new, inserts it.
    pub fn insert_or_merge(&self, allele: DiscoveredAllele) {
        let key = AlleleHashKey::from_allele_key(&allele.key);

        self.map
            .entry(key)
            .and_modify(|existing| {
                existing.merge(&allele);
            })
            .or_insert_with(|| {
                self.alleles_discovered.fetch_add(1, Ordering::Relaxed);
                MergedAllele::new(&allele)
            });
    }

    /// Insert multiple alleles from a sample
    pub fn insert_sample_alleles(&self, alleles: Vec<DiscoveredAllele>) {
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
            alleles_after_filter: 0, // Set during unification
            sites_unified: 0,
            // Timing fields - set by pipeline
            vcf_read_time: 0.0,
            allele_merge_time: 0.0,
            unification_time: 0.0,
            total_time: 0.0,
        }
    }

    /// Drain all alleles from the map
    pub fn drain(&self) -> Vec<MergedAllele> {
        // Note: This is not truly concurrent-safe for ongoing insertions
        // Should only be called when all workers are done
        let mut alleles = Vec::with_capacity(self.map.len());
        for entry in self.map.iter() {
            alleles.push(entry.value().clone());
        }
        alleles
    }

    /// Get an iterator over all alleles
    pub fn iter(&self) -> impl Iterator<Item = MergedAllele> + '_ {
        self.map.iter().map(|entry| entry.value().clone())
    }

    /// Get all alleles sorted by position
    pub fn sorted_alleles(&self) -> Vec<MergedAllele> {
        let mut alleles = self.drain();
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

impl Default for AlleleMap {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_allele_map_insert_merge() {
        let map = AlleleMap::new();

        let range = GenomicRange::new(1, 100, 101);
        let key = AlleleKey::new(range, b"G".to_vec(), false);
        let ref_seq = b"A".to_vec();
        let allele1 = DiscoveredAllele::new(key.clone(), ref_seq.clone(), 50, 30, 1, false);

        map.insert_or_merge(allele1);
        assert_eq!(map.len(), 1);

        // Add same allele from another sample
        let allele2 = DiscoveredAllele::new(key, ref_seq, 60, 40, 2, false);
        map.insert_or_merge(allele2);
        assert_eq!(map.len(), 1); // Still 1 allele, but merged

        let alleles = map.drain();
        assert_eq!(alleles.len(), 1);
        assert_eq!(alleles[0].sample_count, 2);
        assert_eq!(alleles[0].top_aq.best(), 60);
        assert_eq!(alleles[0].top_aq.second_best(), 50);
    }

    #[test]
    fn test_allele_map_multiple_positions() {
        let map = AlleleMap::new();

        // Two different alleles at different positions
        let range1 = GenomicRange::new(1, 100, 101);
        let range2 = GenomicRange::new(1, 200, 201);

        let key1 = AlleleKey::new(range1, b"G".to_vec(), false);
        let key2 = AlleleKey::new(range2, b"T".to_vec(), false);

        map.insert_or_merge(DiscoveredAllele::new(key1, b"A".to_vec(), 50, 30, 1, false));
        map.insert_or_merge(DiscoveredAllele::new(key2, b"C".to_vec(), 40, 20, 2, false));

        assert_eq!(map.len(), 2);
    }
}
