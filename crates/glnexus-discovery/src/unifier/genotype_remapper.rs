//! Shared genotype remapping utilities for unified site building.
//!
//! This module contains the common implementation of sample genotype remapping
//! that was previously duplicated in `site_builder.rs` and `dynamic_sites.rs`.
//!
//! ## Key Functions
//!
//! - `remap_sample_genotypes` - Main remapping function
//! - `recalculate_pl` - Recalculate PL array for unified allele set
//! - PL index conversion utilities
//!
//! ## NOT the production genotyper — read before editing `build_sample_genotype`
//!
//! These functions materialize `UnifiedSite.sample_genotypes` at *unification* time from each
//! allele's `sample_observations`. Under the streaming discovery path (the only production
//! discovery path) the alleles are [`LightweightMergedAllele`]s whose `sample_observations` is
//! **empty**, so `build_sample_genotype` produces nothing and this whole path is inert. Real
//! production calls are made later by the columnar genotyper in `glnexus-core::translate`,
//! reading `record_views` — not `sample_genotypes`.
//!
//! `sample_genotypes` is only materialized here when observations are present (the in-memory
//! `load-all` / divergence-oracle / unit-test paths). The half-call/RNC heuristic in
//! `build_sample_genotype` is an approximation that does **not** faithfully match C++
//! `translate_genotypes`; the 5k concordance gate does not exercise it. Do not "fix" logic here
//! expecting production output to change — change `glnexus-core::translate` instead.
//!
//! [`LightweightMergedAllele`]: crate::LightweightMergedAllele

use std::collections::HashMap;
use std::sync::Arc;

use glnexus_core::genotype_factory::GenotypeBuilder;
use glnexus_core::types::SampleGenotype;
use glnexus_vcf::{genotype_count_to_allele_count, genotype_to_index, index_to_genotype};
use rayon::prelude::*;

use crate::allele_map::MergedAllele;

/// Remap sample genotypes from original allele indices to unified indices.
///
/// This is the core implementation shared between `site_builder` and `dynamic_sites`.
/// The caller provides a padding function to compute the padded allele sequence for lookup.
///
/// This implementation uses parallel processing:
/// 1. Groups observations by sample using parallel fold-reduce
/// 2. Builds genotypes for each sample in parallel
/// 3. Processes lost alleles to create entries for lost-only samples
///
/// # Type Parameters
/// * `F` - Padding function type: `Fn(&MergedAllele) -> Vec<u8> + Sync`
///
/// # Arguments
/// * `kept_alleles` - Alleles kept in the unified site
/// * `lost_alleles` - Alleles pruned from the site (exceeded max_alleles_per_site or overlapped multiple sites)
/// * `allele_seq_to_idx` - Map from padded allele sequence to unified index
/// * `pad_allele_fn` - Function to compute padded sequence for an allele
///
/// # Returns
/// Vector of remapped sample genotypes
pub fn remap_sample_genotypes<F>(
    kept_alleles: &[&MergedAllele],
    lost_alleles: &[&MergedAllele],
    allele_seq_to_idx: &HashMap<Vec<u8>, usize>,
    pad_allele_fn: F,
) -> Vec<SampleGenotype>
where
    F: Fn(&MergedAllele) -> Vec<u8> + Sync,
{
    if kept_alleles.is_empty() && lost_alleles.is_empty() {
        return Vec::new();
    }

    // Step 1: Create flat list of (sample_id, allele_idx, zygosity) for parallel grouping
    // Use indices into kept_alleles instead of raw pointers for Send safety
    let observations: Vec<(Arc<str>, usize, u8)> = kept_alleles
        .iter()
        .enumerate()
        .flat_map(|(allele_idx, &allele)| {
            allele.sample_observations.iter().map(move |obs| {
                (obs.sample_id.clone(), allele_idx, obs.zygosity)
            })
        })
        .collect();

    // Step 2: Group observations by sample using parallel fold-reduce
    let sample_obs_map: HashMap<Arc<str>, Vec<(usize, u8)>> = observations
        .into_par_iter()
        .fold(
            HashMap::new,
            |mut map: HashMap<Arc<str>, Vec<(usize, u8)>>, (sample_id, allele_idx, zygosity)| {
                map.entry(sample_id).or_default().push((allele_idx, zygosity));
                map
            },
        )
        .reduce(
            HashMap::new,
            |mut map1, map2| {
                for (sample_id, obs_list) in map2 {
                    map1.entry(sample_id).or_default().extend(obs_list);
                }
                map1
            },
        );

    // Step 3: Build genotypes for each sample in parallel
    let unified_allele_count = kept_alleles.len() + 1; // +1 for REF

    let mut genotypes: Vec<SampleGenotype> = sample_obs_map
        .into_par_iter()
        .filter_map(|(sample_id, observations)| {
            build_sample_genotype(
                sample_id,
                &observations,
                kept_alleles,
                allele_seq_to_idx,
                &pad_allele_fn,
                unified_allele_count,
            )
        })
        .collect();

    // Step 4: Process lost alleles — create entries for samples only seen in lost alleles
    if !lost_alleles.is_empty() {
        add_lost_allele_genotypes(&mut genotypes, lost_alleles, allele_seq_to_idx, unified_allele_count);
    }

    genotypes
}

/// Build a single sample's genotype from its observations.
///
/// Runs only when `observations` is non-empty — i.e. the in-memory `load-all` / oracle / test
/// path. Inert under streaming discovery (empty `sample_observations`). See the module note:
/// this is NOT the production genotyper and the half-call/RNC heuristic below is not a faithful
/// port of C++ `translate_genotypes`.
fn build_sample_genotype<F>(
    sample_id: Arc<str>,
    observations: &[(usize, u8)],
    kept_alleles: &[&MergedAllele],
    allele_seq_to_idx: &HashMap<Vec<u8>, usize>,
    pad_allele_fn: &F,
    unified_allele_count: usize,
) -> Option<SampleGenotype>
where
    F: Fn(&MergedAllele) -> Vec<u8>,
{
    let ploidy = 2; // Assume diploid

    // Build unified GT based on observed alleles
    let mut gt: [Option<usize>; 2] = [None, None];
    let mut best_dp: Option<u32> = None;
    let mut best_gq: u32 = 0;
    let mut slot_idx = 0;

    // Build allele index mapping for this sample: original_idx -> unified_idx
    let mut allele_idx_map: HashMap<usize, usize> = HashMap::new();
    allele_idx_map.insert(0, 0); // REF always maps to 0

    // Track whether original GT had REF (index 0) - needed to decide if we
    // should fill empty slots with REF or leave as None (lost allele half-call)
    let mut has_ref_in_original_gt = false;

    for &(allele_idx, zygosity) in observations {
        let allele = kept_alleles[allele_idx];

        // Pad the allele before lookup - the map uses padded sequences as keys
        let padded_seq = pad_allele_fn(allele);
        if let Some(&unified_idx) = allele_seq_to_idx.get(&padded_seq) {
            // Fill GT slots based on zygosity
            match zygosity {
                1 => {
                    // Heterozygous: one copy of this allele
                    if slot_idx < ploidy {
                        gt[slot_idx] = Some(unified_idx);
                        slot_idx += 1;
                    }
                }
                2 => {
                    // Homozygous: both copies are this allele
                    for slot in gt.iter_mut() {
                        *slot = Some(unified_idx);
                    }
                    slot_idx = ploidy;
                }
                _ => {}
            }
        }

        // Track best quality metrics and build allele mapping
        for obs in &allele.sample_observations {
            if Arc::ptr_eq(&obs.sample_id, &sample_id) {
                best_gq = best_gq.max(obs.gq);
                if best_dp.is_none() && obs.dp.is_some() {
                    best_dp = obs.dp;
                }

                // Check if original GT had REF (index 0)
                // This determines whether empty slots should be filled with REF
                // or left as None (lost allele producing half-call)
                if obs.gt.contains(&Some(0)) {
                    has_ref_in_original_gt = true;
                }

                // Map original allele indices to unified indices
                // Use the same padded_seq computed above
                if let Some(&unified_idx) = allele_seq_to_idx.get(&padded_seq) {
                    for &orig_idx in obs.gt.iter().flatten() {
                        if orig_idx > 0 {
                            allele_idx_map.insert(orig_idx, unified_idx);
                        }
                    }
                }
            }
        }
    }

    // RNC codes for lost alleles - will be set if we have a half-call situation
    let mut rnc = ['.', '.'];

    // Fill remaining slots based on original GT:
    // - If original had REF (0/1, 0/2, etc.): fill empty slot with REF
    // - If original had two ALTs (1/2): leave empty slot as None (half-call with lost allele)
    //
    // This is a legacy approximation of the "one allele maps, one doesn't -> half-call" rule; the
    // faithful, gate-covered production version lives in `glnexus-core::translate`. Under streaming
    // this loop never runs (observations empty). See the module note before trusting/editing it.
    for (i, slot) in gt.iter_mut().enumerate() {
        if slot.is_none() && slot_idx > 0 {
            if has_ref_in_original_gt {
                // Original was 0/X - fill with REF
                *slot = Some(0);
            } else {
                // Original was X/Y with no REF - this is a lost allele situation
                // Leave as None to produce half-call, set RNC to 'L' (LostAllele)
                rnc[i] = 'L';
            }
        }
    }

    // Only add if we have at least one called allele
    if !gt.iter().any(|x| x.is_some()) {
        return None;
    }

    // Try to get original observation data (PL and AD)
    let first_allele_idx = observations.first().map(|(idx, _)| *idx)?;
    let first_allele = kept_alleles[first_allele_idx];

    let original_obs = first_allele
        .sample_observations
        .iter()
        .find(|obs| Arc::ptr_eq(&obs.sample_id, &sample_id));

    // Recalculate PL if we have original data
    let recalculated_pl = original_obs.and_then(|obs| {
        obs.pl.as_ref().map(|original_pl| {
            let original_allele_count = genotype_count_to_allele_count(original_pl.len());
            recalculate_pl(
                original_pl,
                original_allele_count,
                unified_allele_count,
                &allele_idx_map,
            )
        })
    });

    // Get AD from original observation (for ref depth checking)
    let ad = original_obs.and_then(|obs| obs.ad.clone());

    Some(
        GenotypeBuilder::new(sample_id)
            .gt(gt)
            .dp_opt(best_dp)
            .gq(best_gq)
            .pl(recalculated_pl)
            .ad(ad)
            .rnc(rnc) // RNC set to 'L' for lost alleles, '.' otherwise
            .skip_normalize() // GT is already built correctly from zygosity
            .build(),
    )
}

/// Process lost alleles and add SampleGenotype entries for samples that only appear
/// in lost alleles (not in any kept allele). Also updates existing half-call entries
/// with PL data from lost allele observations.
///
/// Per C++ GLnexus genotyper.cc, samples with observations only for lost alleles get:
/// - GT = ./. (no-call)
/// - RNC = 'L' (LostAllele) or '-' (LostDeletion) based on allele type
/// - pl_full = original PL from the gVCF record
/// - allele_mapping = mapping from original allele indices to unified (-1 for lost)
///
/// The columnar genotyper then applies Bayesian revision using pl_full + allele_mapping
/// to produce a revised call (revise_lost_allele_full_pl).
fn add_lost_allele_genotypes(
    genotypes: &mut Vec<SampleGenotype>,
    lost_alleles: &[&MergedAllele],
    allele_seq_to_idx: &HashMap<Vec<u8>, usize>,
    unified_allele_count: usize,
) {
    use std::collections::HashSet;

    // Collect sample IDs that already have a genotype from kept alleles
    let existing_samples: HashSet<Arc<str>> = genotypes
        .iter()
        .map(|g| g.sample_id.clone())
        .collect();

    // Index existing genotypes by sample_id for half-call updates
    let mut existing_by_sample: HashMap<Arc<str>, usize> = HashMap::new();
    for (i, g) in genotypes.iter().enumerate() {
        existing_by_sample.insert(g.sample_id.clone(), i);
    }

    // Process each lost allele's observations
    for lost_allele in lost_alleles {
        let is_deletion = is_deletion_allele(lost_allele);

        for obs in &lost_allele.sample_observations {
            if existing_samples.contains(&obs.sample_id) {
                // Sample already has a kept-allele genotype
                // If it has a half-call (a None GT slot), update with lost allele PL data
                if let Some(&idx) = existing_by_sample.get(&obs.sample_id) {
                    let existing = &mut genotypes[idx];
                    let has_none_slot = existing.gt.iter().any(|x| x.is_none());
                    if has_none_slot && existing.pl_full.is_none() {
                        // Set pl_full from the lost allele observation for Bayesian revision
                        if let Some(ref pl) = obs.pl {
                            existing.pl_full = Some(pl.clone());
                            existing.allele_mapping = Some(build_allele_mapping(
                                pl.len(),
                                allele_seq_to_idx,
                                unified_allele_count,
                            ));
                        }
                    }
                }
                continue;
            }

            // New sample only seen in lost alleles — create a no-call entry
            // with pl_full and allele_mapping for Bayesian revision
            let rnc_code = if is_deletion { '-' } else { 'L' };
            let rnc = match obs.zygosity {
                2 => [rnc_code, rnc_code],   // hom-lost: both alleles lost
                _ => ['.', rnc_code],         // het-lost or unknown: one allele lost
            };

            let pl_full = obs.pl.clone();
            let allele_mapping = pl_full.as_ref().map(|pl| {
                build_allele_mapping(pl.len(), allele_seq_to_idx, unified_allele_count)
            });

            let mut sg = GenotypeBuilder::new(obs.sample_id.clone())
                .gt([None, None])  // no-call
                .dp_opt(obs.dp)
                .gq(obs.gq)
                .rnc(rnc)
                .skip_normalize()
                .build();
            sg.pl_full = pl_full;
            sg.allele_mapping = allele_mapping;

            genotypes.push(sg);
        }
    }
}

/// Check if an allele is a deletion (ALT shorter than REF and is a prefix).
/// Matches C++ genotyper.cc:17-32 definition.
fn is_deletion_allele(allele: &MergedAllele) -> bool {
    allele.sequence.len() < allele.ref_seq.len()
        && allele.ref_seq.starts_with(&allele.sequence)
}

/// Build allele_mapping vector from PL array size and known unified allele indices.
///
/// The mapping is: index 0 = REF (always 0), other indices = -1 (lost/unmapped).
/// The columnar genotyper uses this to know which original alleles map to unified alleles
/// and which are lost, enabling Bayesian revision via revise_lost_allele_full_pl().
fn build_allele_mapping(
    pl_len: usize,
    _allele_seq_to_idx: &HashMap<Vec<u8>, usize>,
    _unified_allele_count: usize,
) -> Vec<i32> {
    let original_allele_count = genotype_count_to_allele_count(pl_len);
    let mut mapping = vec![-1i32; original_allele_count];
    if !mapping.is_empty() {
        mapping[0] = 0; // REF always maps to REF
    }
    mapping
}

/// Recalculate PL for a unified allele set by remapping original genotype likelihoods.
///
/// # Arguments
/// * `original_pl` - Original PL array from gVCF
/// * `original_allele_count` - Number of alleles in original record (including REF)
/// * `unified_allele_count` - Number of alleles in unified site (including REF)
/// * `allele_mapping` - Map from original allele index to unified allele index
///
/// # Returns
/// New PL array sized for unified allele count, with remapped values
pub fn recalculate_pl(
    original_pl: &[i32],
    original_allele_count: usize,
    unified_allele_count: usize,
    allele_mapping: &HashMap<usize, usize>,
) -> Vec<i32> {
    // Calculate PL array size for unified alleles
    let unified_pl_size = unified_allele_count * (unified_allele_count + 1) / 2;

    // Initialize with maximum value (uninformative)
    let mut new_pl = vec![9999; unified_pl_size];

    // Special case: if REF is mapped (always 0->0), set PL[0/0] from original
    if !original_pl.is_empty() && allele_mapping.contains_key(&0) {
        new_pl[0] = original_pl[0]; // Copy 0/0 genotype likelihood
    }

    // Map each original genotype to unified genotype
    for (orig_gt_idx, &orig_pl_value) in original_pl.iter().enumerate() {
        // Convert genotype index to allele indices
        let orig_alleles = index_to_genotype(orig_gt_idx, original_allele_count, 2);

        // Map both allele indices to unified space
        let mapped_a = allele_mapping.get(&orig_alleles[0]);
        let mapped_b = allele_mapping.get(&orig_alleles[1]);

        if let (Some(&a_unified), Some(&b_unified)) = (mapped_a, mapped_b) {
            // Calculate unified genotype index
            let unified_gt_idx = genotype_to_index(&[a_unified, b_unified]);

            // Copy PL value (use minimum if multiple original genotypes map to same unified)
            if unified_gt_idx < new_pl.len() {
                new_pl[unified_gt_idx] = new_pl[unified_gt_idx].min(orig_pl_value);
            }
        }
    }

    new_pl
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_recalculate_pl_basic() {
        // Simple biallelic case: 0/0, 0/1, 1/1
        let original_pl = vec![0, 30, 60];
        let original_allele_count = 2;
        let unified_allele_count = 2;
        let mut mapping = HashMap::new();
        mapping.insert(0, 0);
        mapping.insert(1, 1);

        let result = recalculate_pl(&original_pl, original_allele_count, unified_allele_count, &mapping);

        assert_eq!(result, vec![0, 30, 60]);
    }

    #[test]
    fn test_recalculate_pl_expand_alleles() {
        // Original biallelic -> unified triallelic
        let original_pl = vec![0, 30, 60]; // 0/0, 0/1, 1/1
        let original_allele_count = 2;
        let unified_allele_count = 3;
        let mut mapping = HashMap::new();
        mapping.insert(0, 0);
        mapping.insert(1, 1);

        let result = recalculate_pl(&original_pl, original_allele_count, unified_allele_count, &mapping);

        // Triallelic PL: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2
        // Should have original values at indices 0, 1, 2 and 9999 for new allele
        assert_eq!(result.len(), 6);
        assert_eq!(result[0], 0);  // 0/0
        assert_eq!(result[1], 30); // 0/1
        assert_eq!(result[2], 60); // 1/1
        assert_eq!(result[3], 9999); // 0/2 (no data)
        assert_eq!(result[4], 9999); // 1/2 (no data)
        assert_eq!(result[5], 9999); // 2/2 (no data)
    }

    #[test]
    fn test_recalculate_pl_remap_allele() {
        // Original allele 1 maps to unified allele 2
        let original_pl = vec![0, 30, 60]; // 0/0, 0/1, 1/1
        let original_allele_count = 2;
        let unified_allele_count = 3;
        let mut mapping = HashMap::new();
        mapping.insert(0, 0);
        mapping.insert(1, 2); // ALT1 -> ALT2 in unified

        let result = recalculate_pl(&original_pl, original_allele_count, unified_allele_count, &mapping);

        // Triallelic PL indices: 0/0=0, 0/1=1, 1/1=2, 0/2=3, 1/2=4, 2/2=5
        assert_eq!(result.len(), 6);
        assert_eq!(result[0], 0);  // 0/0
        assert_eq!(result[1], 9999); // 0/1 (no mapping to ALT1)
        assert_eq!(result[2], 9999); // 1/1 (no mapping)
        assert_eq!(result[3], 30); // 0/2 (was 0/1)
        assert_eq!(result[4], 9999); // 1/2 (no data)
        assert_eq!(result[5], 60); // 2/2 (was 1/1)
    }
}
