//! Allele unification module.
//!
//! This module implements Stage 2 of the GLnexus algorithm: allele unification.
//!
//! ## Components
//!
//! - **minimizer**: Allele normalization by trimming common prefix/suffix
//! - **dynamic_sites**: GLnexus-style dynamic site grouping
//!
//! ## Process Flow
//!
//! 1. Normalize alleles (minimize REF/ALT representations)
//! 2. Build sites dynamically (GLnexus algorithm: reject bridging alleles)
//! 3. Remap sample genotypes to unified allele indices

pub mod active_region_collapse;
pub mod dynamic_sites;
pub mod genotype_remapper;
pub mod minimizer;
mod site_index;

pub use dynamic_sites::{build_sites_dynamically, DynamicSiteResult, UnificationEntry};
pub use minimizer::{minimize_allele, minimize_merged_alleles};

use crate::allele_map::MergedAllele;
use glnexus_core::config::UnifierConfig;
use glnexus_core::types::UnifiedSite;
use rayon::prelude::*;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;
use tracing::info;

/// Apply copy_number fix-up pass for alleles with low GQ but passing AQ.
///
/// This handles the rare case when all individuals carrying an allele have
/// weak genotype calls (GQ < min_GQ), resulting in copy_number(min_GQ) = 0,
/// but the allele quality (AQ) is still high enough to pass filters.
///
/// Following GLnexus C++ behavior: if an allele passes AQ thresholds,
/// ensure its copy_number is at least 1 (if top AQ >= min_AQ1) or
/// at least 2 (if second-best AQ >= min_AQ2).
///
/// Returns the number of alleles that were fixed up.
fn apply_copy_number_fixup(alleles: &mut [MergedAllele], config: &UnifierConfig) -> usize {
    let fixup_count = AtomicUsize::new(0);

    alleles.par_iter_mut().for_each(|allele| {
        let original_copy_number = allele.zygosity_gq.copy_number(config.min_gq);
        let best_aq = allele.top_aq.best();
        let second_aq = allele.top_aq.second_best();

        // Calculate minimum copy_number based on AQ thresholds
        // C++ uses two SEPARATE if statements (not if-else), so both conditions can apply.
        // If best_aq >= min_aq1: copy_number should be at least 1
        // If second_aq >= min_aq2: copy_number should be at least 2
        let mut min_copy_number = 0u64;
        if best_aq >= config.min_aq1 {
            min_copy_number = 1;
        }
        if second_aq >= 0 && second_aq >= config.min_aq2 {
            min_copy_number = 2; // This can UPGRADE min_copy_number from 1 to 2
        }

        // If the allele passes AQ filters but has copy_number = 0 due to low GQ,
        // boost it to the minimum required by the AQ threshold it passed
        if min_copy_number > original_copy_number {
            // We need to artificially boost the copy_number
            // Since we can't modify the internal zygosity_gq matrix directly,
            // we'll add observations to the highest GQ band to meet the requirement
            let needed_copies = min_copy_number - original_copy_number;
            for _ in 0..needed_copies {
                // Add het observations (zygosity=1) in the highest GQ band (90-99)
                allele.zygosity_gq.add(90, 1);
            }
            fixup_count.fetch_add(1, Ordering::Relaxed);
        }
    });

    fixup_count.load(Ordering::Relaxed)
}

/// Unified allele unifier (Stage 2 of GLnexus algorithm).
///
/// Takes merged alleles from discovery and produces unified sites.
pub struct Unifier {
    config: UnifierConfig,
    total_samples: u32,
}

impl Unifier {
    /// Create a new unifier with the given configuration.
    pub fn new(config: UnifierConfig, total_samples: u32) -> Self {
        Self { config, total_samples }
    }

    /// Unify alleles into sites using GLnexus-style dynamic site grouping.
    ///
    /// # Process
    /// 1. Normalize alleles (minimize REF/ALT representations)
    /// 2. Apply copy_number fix-up for alleles with low GQ but passing AQ
    /// 3. Build sites dynamically (GLnexus algorithm):
    ///    - Sort alleles by priority (copy count or range size)
    ///    - For each allele: add to existing site or create new site
    ///    - Reject alleles that would bridge multiple sites
    /// 4. Optionally create monoallelic sites for pruned alleles
    ///
    /// # Arguments
    /// * `alleles` - Merged alleles from discovery (should be sorted by position)
    ///
    /// # Returns
    /// Vector of unified sites
    pub fn unify(&self, alleles: &[MergedAllele]) -> anyhow::Result<Vec<UnifiedSite>> {
        if alleles.is_empty() {
            return Ok(Vec::new());
        }

        info!(
            "Unifying {} alleles with {} samples (monoallelic_lost={})",
            alleles.len(),
            self.total_samples,
            self.config.monoallelic_sites_for_lost_alleles
        );

        // Partition alleles into REF and ALT in a single pass (one clone total)
        // REF alleles are needed for building unified REF, ALT alleles for minimization
        let (ref_alleles, alt_alleles): (Vec<MergedAllele>, Vec<MergedAllele>) = alleles
            .iter()
            .cloned()
            .partition(|a| a.is_ref);

        if alt_alleles.is_empty() {
            info!("No ALT alleles to unify");
            return Ok(Vec::new());
        }

        // Apply minimization and re-merge ALT alleles
        info!("Minimizing {} ALT alleles", alt_alleles.len());
        let mut minimized_alleles = minimize_merged_alleles(alt_alleles);
        info!("After minimization and re-merge: {} unique ALT alleles", minimized_alleles.len());

        minimized_alleles =
            active_region_collapse::collapse_nonaligned_alts(minimized_alleles, &ref_alleles);

        // Apply fix-up pass for alleles with low GQ but passing AQ
        // This handles the rare case when all individuals carrying an allele have
        // weak genotype calls (GQ < min_GQ), but the allele quality is still high.
        // See GLnexus C++ unifier.cc prune_alleles() fix-up pass.
        if self.config.min_copy_number > 0 {
            let fixup_count = apply_copy_number_fixup(&mut minimized_alleles, &self.config);
            if fixup_count > 0 {
                info!("Fix-up pass boosted copy_number for {} alleles with low GQ but passing AQ", fixup_count);
            }
        }

        // Combine reference and minimized ALT alleles for dynamic site building
        let mut combined_alleles = minimized_alleles;
        combined_alleles.extend(ref_alleles);

        // Build sites using GLnexus-style dynamic grouping
        // This prevents over-grouping by rejecting alleles that bridge multiple sites
        let num_alleles = combined_alleles.len();
        let site_build_start = Instant::now();
        let result = build_sites_dynamically(combined_alleles, &self.config, self.total_samples)?;
        let site_build_elapsed = site_build_start.elapsed();

        let monoallelic_count = result.sites.iter().filter(|s| s.monoallelic).count();
        info!(
            "Dynamic site building: {} alleles -> {} sites in {:.2}s ({:.0} alleles/sec)",
            num_alleles,
            result.sites.len(),
            site_build_elapsed.as_secs_f64(),
            num_alleles as f64 / site_build_elapsed.as_secs_f64().max(0.001)
        );
        info!(
            "Unified into {} sites ({} monoallelic, {} pruned bridging alleles) with {} total ALT alleles",
            result.sites.len(),
            monoallelic_count,
            result.pruned_alleles.len(),
            result.sites.iter().map(|s| s.alt_alleles.len()).sum::<usize>()
        );

        Ok(result.sites)
    }

    /// Unify alleles and return both sites and unification map entries.
    ///
    /// The unification map entries enable exact lookups during genotyping,
    /// matching CLI behavior (unifier.cc:556) where original discovery forms
    /// are mapped to unified allele indices.
    pub fn unify_with_map(
        &self,
        alleles: &[MergedAllele],
    ) -> anyhow::Result<(Vec<UnifiedSite>, Vec<UnificationEntry>)> {
        if alleles.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }

        info!(
            "Unifying {} alleles with {} samples (with unification map)",
            alleles.len(),
            self.total_samples
        );

        // Same processing as unify()
        let (ref_alleles, alt_alleles): (Vec<MergedAllele>, Vec<MergedAllele>) = alleles
            .iter()
            .cloned()
            .partition(|a| a.is_ref);

        if alt_alleles.is_empty() {
            info!("No ALT alleles to unify");
            return Ok((Vec::new(), Vec::new()));
        }

        info!("Minimizing {} ALT alleles", alt_alleles.len());
        let mut minimized_alleles = minimize_merged_alleles(alt_alleles);
        info!("After minimization and re-merge: {} unique ALT alleles", minimized_alleles.len());

        minimized_alleles =
            active_region_collapse::collapse_nonaligned_alts(minimized_alleles, &ref_alleles);

        if self.config.min_copy_number > 0 {
            let fixup_count = apply_copy_number_fixup(&mut minimized_alleles, &self.config);
            if fixup_count > 0 {
                info!("Fix-up pass boosted copy_number for {} alleles", fixup_count);
            }
        }

        let mut combined_alleles = minimized_alleles;
        combined_alleles.extend(ref_alleles);

        let result = build_sites_dynamically(combined_alleles, &self.config, self.total_samples)?;

        info!(
            "Unified into {} sites with {} unification map entries",
            result.sites.len(),
            result.unification_entries.len()
        );

        Ok((result.sites, result.unification_entries))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::{GenomicRange, TopAQ, ZygosityGQ};

    fn make_allele(chrom: u32, start: u64, seq: &[u8], copies: u32, aq: i32) -> MergedAllele {
        let mut top_aq = TopAQ::new();
        top_aq.add(aq);

        let mut zgq = ZygosityGQ::new();
        for _ in 0..copies {
            zgq.add(30, 1);
        }

        MergedAllele {
            range: GenomicRange::new(chrom, start, start + 1),
            sequence: seq.to_vec(),
            ref_seq: b"A".to_vec(),
            is_ref: false,
            top_aq,
            zygosity_gq: zgq,
            all_filtered: false,
            sample_count: copies,
            sample_observations: Vec::new(),
            originals: vec![],
        }
    }

    #[test]
    fn test_unifier_basic() {
        let config = UnifierConfig::default();
        let unifier = Unifier::new(config, 10);

        let alleles = vec![
            make_allele(1, 100, b"G", 5, 50),
            make_allele(1, 100, b"T", 3, 40),
            make_allele(1, 200, b"A", 2, 30),
        ];

        let sites = unifier.unify(&alleles).unwrap();

        // Should have 2 sites (positions 100 and 200)
        assert_eq!(sites.len(), 2);

        // First site should have 2 ALTs
        let site1 = sites.iter().find(|s| s.range.start == 100).unwrap();
        assert_eq!(site1.alt_alleles.len(), 2);
        assert_eq!(site1.alt_alleles[0], b"G"); // More copies first

        // Second site should have 1 ALT
        let site2 = sites.iter().find(|s| s.range.start == 200).unwrap();
        assert_eq!(site2.alt_alleles.len(), 1);
    }

    #[test]
    fn test_unifier_empty() {
        let config = UnifierConfig::default();
        let unifier = Unifier::new(config, 10);

        let sites = unifier.unify(&[]).unwrap();
        assert!(sites.is_empty());
    }

    #[test]
    fn collapses_equivalent_alts_into_one_unified_index() {
        use crate::allele_map::{MergedAllele, OriginalAlleleForm};
        use glnexus_core::types::{GenomicRange, TopAQ, ZygosityGQ};

        fn mk(start: u64, end: u64, seq: &[u8], ref_seq: &[u8], is_ref: bool) -> MergedAllele {
            let mut zygosity_gq = ZygosityGQ::new();
            zygosity_gq.add(50, 1);
            let mut top_aq = TopAQ::new();
            top_aq.add(80);
            MergedAllele {
                range: GenomicRange::new(1, start, end),
                sequence: seq.to_vec(),
                ref_seq: ref_seq.to_vec(),
                is_ref,
                top_aq,
                zygosity_gq,
                all_filtered: false,
                sample_count: 1,
                sample_observations: Vec::new(),
                originals: vec![OriginalAlleleForm::new(start, end, seq.to_vec())],
            }
        }

        // Two pad-equal deletions in a poly-A run, plus a covering REF allele.
        let input = vec![
            mk(100, 103, b"", b"AAA", false),
            mk(102, 105, b"", b"AAA", false),
            mk(100, 110, b"AAAAAAAAAA", b"AAAAAAAAAA", true),
        ];

        // Collapse is now unconditional (the former --collapse-nonaligned-alts flag).
        let (_, entries) = Unifier::new(UnifierConfig::default(), 100)
            .unify_with_map(&input)
            .unwrap();

        let e1 = entries
            .iter()
            .find(|e| e.original_pos == 100 && e.original_end == 103)
            .expect("entry for [100,103)");
        let e2 = entries
            .iter()
            .find(|e| e.original_pos == 102 && e.original_end == 105)
            .expect("entry for [102,105)");
        // Collapsed: both raw forms resolve to the SAME site + unified allele index.
        assert_eq!(e1.site_pos, e2.site_pos);
        assert_eq!(e1.unified_idx, e2.unified_idx);
    }

    #[test]
    fn test_unifier_overlapping_alleles() {
        let config = UnifierConfig::default();
        let unifier = Unifier::new(config, 10);

        // Overlapping alleles should be grouped into one site
        let alleles = vec![
            MergedAllele {
                range: GenomicRange::new(1, 100, 110),
                sequence: b"GGGGGGGGG".to_vec(),
                ref_seq: b"AAAAAAAAAA".to_vec(),
                is_ref: false,
                top_aq: {
                    let mut t = TopAQ::new();
                    t.add(50);
                    t
                },
                zygosity_gq: {
                    let mut z = ZygosityGQ::new();
                    z.add(30, 1);
                    z
                },
                all_filtered: false,
                sample_count: 5,
                sample_observations: Vec::new(),
                originals: vec![],
            },
            MergedAllele {
                range: GenomicRange::new(1, 105, 115),
                sequence: b"TTTTTTTTT".to_vec(),
                ref_seq: b"AAAAAAAAAA".to_vec(),
                is_ref: false,
                top_aq: {
                    let mut t = TopAQ::new();
                    t.add(40);
                    t
                },
                zygosity_gq: {
                    let mut z = ZygosityGQ::new();
                    z.add(30, 1);
                    z
                },
                all_filtered: false,
                sample_count: 3,
                sample_observations: Vec::new(),
                originals: vec![],
            },
        ];

        let sites = unifier.unify(&alleles).unwrap();

        // Should group into 1 site due to overlap
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].alt_alleles.len(), 2);
    }
}
