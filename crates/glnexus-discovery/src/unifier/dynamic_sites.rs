//! Dynamic site grouping using GLnexus-style algorithm.
//!
//! Instead of pre-partitioning alleles into fixed active regions (transitive grouping),
//! this module builds sites dynamically by considering alleles one-by-one:
//!
//! 1. Sort alleles by priority (copy count for Common, range size for Small)
//! 2. For each allele in order:
//!    - If it overlaps 0 existing sites: create new site
//!    - If it overlaps exactly 1 site: add to that site
//!    - If it overlaps 2+ sites: reject/prune the allele
//!
//! This prevents over-grouping in complex repeat regions where alleles would
//! transitively connect multiple distinct sites.

use std::collections::HashMap;

use anyhow::{bail, Result};
use crate::allele_map::MergedAllele;
use crate::unifier::genotype_remapper;
use crate::unifier::site_index::SiteIndex;
use glnexus_core::config::{AllelePreference, UnifierConfig};
use glnexus_core::genotype_factory::gt_from_zygosity;
use glnexus_core::types::{GenomicRange, SampleGenotype, UnificationMap, UnifiedSite};
use tracing::debug;

/// Coordinate-bin width for the site overlap index. Sites are short (SNVs/small indels)
/// so most occupy a single bin; 256 bp keeps candidate lists short even in dense regions.
/// A pathologically long site/allele fans out across many bins (correctness is preserved by
/// the exact overlaps() filter regardless), but in practice this stays cheap: measured at
/// 4.68s for 1.16M alleles -> 692k sites on the chr19:0-5Mb xlarge-variants region (was 3140s).
const SITE_BIN_WIDTH: u64 = 256;

/// A site being built dynamically.
#[derive(Debug, Clone)]
struct DynamicSite {
    /// Chromosome ID
    chrom_id: u32,
    /// Start of the site (minimum start across all alleles)
    start: u64,
    /// End of the site (maximum end across all alleles)
    end: u64,
    /// ALT alleles in this site (references to avoid cloning)
    alleles: Vec<MergedAllele>,
    /// Reference alleles that cover this site
    ref_alleles: Vec<MergedAllele>,
}

impl DynamicSite {
    fn new(allele: MergedAllele) -> Self {
        Self {
            chrom_id: allele.range.chrom_id,
            start: allele.range.start,
            end: allele.range.end,
            alleles: vec![allele],
            ref_alleles: Vec::new(),
        }
    }

    fn overlaps(&self, range: &GenomicRange) -> bool {
        self.chrom_id == range.chrom_id && range.start < self.end && range.end > self.start
    }

    fn extend(&mut self, allele: MergedAllele) {
        self.start = self.start.min(allele.range.start);
        self.end = self.end.max(allele.range.end);
        self.alleles.push(allele);
    }

    fn add_ref_allele(&mut self, allele: MergedAllele) {
        self.ref_alleles.push(allele);
    }

    fn range(&self) -> GenomicRange {
        GenomicRange::new(self.chrom_id, self.start, self.end)
    }
}

/// Entry mapping original allele form to unified index.
#[derive(Debug, Clone)]
pub struct UnificationEntry {
    /// Chromosome ID
    pub chrom_id: u32,
    /// Site position (0-based)
    pub site_pos: u64,
    /// Site end position
    pub site_end: u64,
    /// Unified allele index (1-based, 0=REF)
    pub unified_idx: u32,
    /// Original discovery position (0-based)
    pub original_pos: u64,
    /// Original discovery end position
    pub original_end: u64,
    /// Original ALT sequence
    pub original_alt: Vec<u8>,
}

/// Port of C++ `unified_site::fill_implicit_unification` (types.cc:402-407), which C++ calls
/// right after seeding `unification` with the raw discovery originals (unifier.cc:559).
///
/// For every allele -- REF at index 0 included -- it records two more key forms: the allele
/// padded to the site range, and its minimized ("normalized") form. Without these, an
/// observation whose exact (range, dna) IS the padded form misses the map and is dropped.
///
/// C++ overwrites on key collision (`operator[]=`); Rust's map is a multimap whose lookup takes
/// the FIRST matching dna (parquet_loader.rs), so a colliding original left in place would
/// shadow the implicit form -- the opposite of C++. Hence replace-in-place, never append.
fn fill_implicit_unification(
    entries: &mut Vec<UnificationEntry>,
    chrom_id: u32,
    site_start: u64,
    site_end: u64,
    unified_ref: &[u8],
    alt_alleles: &[Vec<u8>],
    kept_alleles: &[&MergedAllele],
) {
    #[allow(clippy::too_many_arguments)]
    fn put(
        entries: &mut Vec<UnificationEntry>,
        chrom_id: u32,
        site_start: u64,
        site_end: u64,
        pos: u64,
        end: u64,
        dna: Vec<u8>,
        unified_idx: u32,
    ) {
        // `position` (not `iter_mut().find()`) keeps the borrow scoped so the miss arm can push.
        match entries
            .iter()
            .position(|e| e.original_pos == pos && e.original_end == end && e.original_alt == dna)
        {
            Some(i) => entries[i].unified_idx = unified_idx,
            None => entries.push(UnificationEntry {
                chrom_id,
                site_pos: site_start,
                site_end,
                unified_idx,
                original_pos: pos,
                original_end: end,
                original_alt: dna,
            }),
        }
    }

    // i=0 is the REF. C++'s unified_allele ctor defaults `normalized` to allele(pos, dna)
    // (types.h:440), so the REF's padded and normalized forms coincide at the site range.
    put(entries, chrom_id, site_start, site_end, site_start, site_end, unified_ref.to_vec(), 0);

    for (i, padded_alt) in alt_alleles.iter().enumerate() {
        let unified_idx = (i + 1) as u32;
        put(entries, chrom_id, site_start, site_end, site_start, site_end, padded_alt.clone(), unified_idx);
        // kept_alleles[i] carries the minimized form: minimize_merged_alleles (unifier/mod.rs:139)
        // runs before site building, and build_padded_alts pushes one padded ALT per kept allele
        // in order, so the indices align.
        let normalized = kept_alleles[i];
        put(
            entries,
            chrom_id,
            site_start,
            site_end,
            normalized.range.start,
            normalized.range.end,
            normalized.sequence.clone(),
            unified_idx,
        );
    }
}

/// Group unification entries into the per-site lookup map carried on UnifiedSite:
/// (original_pos, original_end) -> [(original_alt_dna, unified_1based_idx)].
fn entries_to_unification_map(entries: &[UnificationEntry]) -> UnificationMap {
    let mut map: UnificationMap = std::collections::HashMap::new();
    for e in entries {
        map.entry((e.original_pos, e.original_end))
            .or_default()
            .push((e.original_alt.clone(), e.unified_idx));
    }
    map
}

/// Result of dynamic site grouping.
pub struct DynamicSiteResult {
    /// Successfully grouped sites
    pub sites: Vec<UnifiedSite>,
    /// Alleles that were pruned because they overlapped multiple sites
    pub pruned_alleles: Vec<MergedAllele>,
    /// Unification map: original allele forms -> unified indices
    pub unification_entries: Vec<UnificationEntry>,
}

/// Build unified sites using dynamic grouping algorithm.
///
/// This is the main entry point that replaces the partitioner + site_builder workflow.
pub fn build_sites_dynamically(
    alleles: Vec<MergedAllele>,
    config: &UnifierConfig,
    total_samples: u32,
) -> Result<DynamicSiteResult> {
    if alleles.is_empty() {
        return Ok(DynamicSiteResult {
            sites: Vec::new(),
            pruned_alleles: Vec::new(),
            unification_entries: Vec::new(),
        });
    }

    // Separate reference and ALT alleles
    let (ref_alleles, alt_alleles): (Vec<_>, Vec<_>) = alleles
        .into_iter()
        .partition(|a| a.is_ref);

    // Partition ALT alleles by quality thresholds. Failures are NOT dropped: C++
    // counts them in lost_allele_frequency (unifier.cc:567). They go in a separate
    // vec (not pruned_alleles) so they never mint monoallelic sites (unifier.cc:631
    // re-checks quality and excludes failures from mono sites).
    let mut passing_alleles: Vec<MergedAllele> = Vec::new();
    let mut quality_failed: Vec<MergedAllele> = Vec::new();
    for a in alt_alleles {
        if allele_passes_filters(&a, config) {
            passing_alleles.push(a);
        } else {
            quality_failed.push(a);
        }
    }

    if passing_alleles.is_empty() {
        return Ok(DynamicSiteResult {
            sites: Vec::new(),
            pruned_alleles: Vec::new(),
            unification_entries: Vec::new(),
        });
    }

    // Sort alleles by preference (this determines processing order)
    // Each comparator includes sequence as final tie-breaker for deterministic results
    //
    // IMPORTANT: Must match C++ GLnexus sorting exactly for parity:
    // - Common: copy_number desc, topAQ desc, delta asc (where delta = |alt_len - ref_len|)
    // - Small: ref_span asc, copy_number desc, topAQ desc
    match config.preference {
        AllelePreference::Common => {
            // C++ minimized_allele_common_lt:
            // 1. Higher copy count first (descending)
            // 2. Higher topAQ first (descending)
            // 3. Smaller delta first (ascending), where delta = |alt_len - ref_len|
            passing_alleles.sort_by(|a, b| {
                let a_copies = a.zygosity_gq.copy_number(config.min_gq);
                let b_copies = b.zygosity_gq.copy_number(config.min_gq);
                let a_aq = a.top_aq.best();
                let b_aq = b.top_aq.best();
                // delta = |alt_len - ref_len| = size difference from reference
                let a_delta = (a.sequence.len() as i64 - a.ref_seq.len() as i64).unsigned_abs();
                let b_delta = (b.sequence.len() as i64 - b.ref_seq.len() as i64).unsigned_abs();
                b_copies
                    .cmp(&a_copies)           // copy_number descending
                    .then(b_aq.cmp(&a_aq))    // topAQ descending
                    .then(a_delta.cmp(&b_delta))  // delta ascending
                    .then(a.range.start.cmp(&b.range.start))  // position for determinism
                    .then(a.sequence.cmp(&b.sequence))  // sequence for determinism
            });
        }
        AllelePreference::Small => {
            // C++ minimized_allele_small_lt:
            // 1. Smaller reference span first (ascending)
            // 2. Higher copy count first (descending)
            // 3. Higher topAQ first (descending)
            passing_alleles.sort_by(|a, b| {
                let a_span = a.range.end - a.range.start;
                let b_span = b.range.end - b.range.start;
                let a_copies = a.zygosity_gq.copy_number(config.min_gq);
                let b_copies = b.zygosity_gq.copy_number(config.min_gq);
                let a_aq = a.top_aq.best();
                let b_aq = b.top_aq.best();
                a_span
                    .cmp(&b_span)              // ref span ascending
                    .then(b_copies.cmp(&a_copies))  // copy_number descending
                    .then(b_aq.cmp(&a_aq))    // topAQ descending
                    .then(a.range.start.cmp(&b.range.start))  // position for determinism
                    .then(a.sequence.cmp(&b.sequence))  // sequence for determinism
            });
        }
    }

    // DEBUG (VAROCO_UNIFY_DEBUG_POS): dump the sorted-allele processing order + site
    // decision for alleles near comma-separated 0-based positions. Sort inputs are NOT
    // persisted, so this is the only way to see copy_number/topAQ/delta feeding the greedy
    // builder. Logging-only; env-gated so production is untouched. Mirrors C++ [ALLELEDBG].
    let dbg_positions: Vec<u64> = std::env::var("VAROCO_UNIFY_DEBUG_POS")
        .ok()
        .map(|s| s.split(',').filter_map(|t| t.trim().parse::<u64>().ok()).collect())
        .unwrap_or_default();
    let dbg_hit = |start: u64, end: u64| -> bool {
        dbg_positions
            .iter()
            .any(|&p| start < p + 200 && end + 200 > p)
    };

    // Build sites dynamically
    let mut dynamic_sites: Vec<DynamicSite> = Vec::new();
    let mut pruned_alleles: Vec<MergedAllele> = Vec::new();
    let mut index = SiteIndex::new(SITE_BIN_WIDTH);

    for (sort_idx, allele) in passing_alleles.into_iter().enumerate() {
        // Candidate sites sharing a bin, then the exact overlap test -> identical result
        // set to a full scan, in ~O(1) amortized instead of O(sites). candidates() already
        // returns ascending, de-duplicated indices and filter preserves order, so the list
        // is sorted as-is -- no re-sort needed (the len==1 arm relies on [0] being the
        // lowest index, matching the old full-scan order).
        let overlapping_indices: Vec<usize> = index
            .candidates(allele.range.chrom_id, allele.range.start, allele.range.end)
            .into_iter()
            .filter(|&i| dynamic_sites[i].overlaps(&allele.range))
            .collect();

        if dbg_hit(allele.range.start, allele.range.end) {
            let cn = allele.zygosity_gq.copy_number(config.min_gq);
            let aq0 = allele.top_aq.best();
            let aq1 = allele.top_aq.second_best();
            let delta = (allele.sequence.len() as i64 - allele.ref_seq.len() as i64).unsigned_abs();
            let seq: String = allele.sequence.iter().take(10).map(|&b| b as char).collect();
            // Replicate the match arms' TRUE outcome: a single-overlap allele can still be
            // pruned by the Small-preference overlaps_all check or the max_alleles_per_site cap,
            // so reporting the bare overlap count would mislabel a cap-prune as a fold.
            let decision = match overlapping_indices.len() {
                0 => "NEW-SITE".to_string(),
                1 => {
                    let s = &dynamic_sites[overlapping_indices[0]];
                    let n_alts = s.alleles.len();
                    let overlaps_all = config.preference != AllelePreference::Small
                        || s.alleles.iter().all(|existing| {
                            allele.range.start < existing.range.end
                                && allele.range.end > existing.range.start
                        });
                    if !overlaps_all {
                        format!("PRUNE(overlaps_all fails at [{},{}))", s.start, s.end)
                    } else if config.max_alleles_per_site > 1
                        && n_alts + 1 >= config.max_alleles_per_site
                    {
                        format!(
                            "PRUNE(max_alleles: [{},{}) full at {} alts)",
                            s.start, s.end, n_alts
                        )
                    } else {
                        format!("FOLD-into[{},{}) ({}->{} alts)", s.start, s.end, n_alts, n_alts + 1)
                    }
                }
                n => format!("PRUNE(overlaps {n} sites)"),
            };
            let cand: Vec<String> = overlapping_indices
                .iter()
                .map(|&i| format!("[{},{})", dynamic_sites[i].start, dynamic_sites[i].end))
                .collect();
            eprintln!(
                "[UNIFYDBG] sort#{sort_idx:<4} [{},{}) span={} delta={} cn={} aq=({},{}) seq={} -> {decision}  existing_overlap={:?}",
                allele.range.start,
                allele.range.end,
                allele.range.end - allele.range.start,
                delta,
                cn,
                aq0,
                aq1,
                seq,
                cand,
            );
        }

        match overlapping_indices.len() {
            0 => {
                // No overlap: create a new site (capture coords before the move).
                let new_idx = dynamic_sites.len();
                let (chrom_id, start, end) =
                    (allele.range.chrom_id, allele.range.start, allele.range.end);
                dynamic_sites.push(DynamicSite::new(allele));
                index.insert(new_idx, chrom_id, start, end);
            }
            1 => {
                // Exactly one overlap: extend that site, then re-register it if its range grew.
                let site_idx = overlapping_indices[0];

                // For Small preference, also require overlap with ALL existing alleles at site
                if config.preference == AllelePreference::Small {
                    let overlaps_all = dynamic_sites[site_idx].alleles.iter().all(|existing| {
                        allele.range.start < existing.range.end
                            && allele.range.end > existing.range.start
                    });
                    if !overlaps_all {
                        pruned_alleles.push(allele);
                        continue;
                    }
                }

                // C++ counts REF toward this limit: size()+1 >= limit
                if config.max_alleles_per_site > 1
                    && dynamic_sites[site_idx].alleles.len() + 1 >= config.max_alleles_per_site
                {
                    pruned_alleles.push(allele);
                    continue;
                }

                let (chrom_id, old_start, old_end) = {
                    let site = &dynamic_sites[site_idx];
                    (site.chrom_id, site.start, site.end)
                };
                dynamic_sites[site_idx].extend(allele);
                let (new_start, new_end) = {
                    let site = &dynamic_sites[site_idx];
                    (site.start, site.end)
                };
                if new_start < old_start || new_end > old_end {
                    index.widen(site_idx, chrom_id, old_start, old_end, new_start, new_end);
                }
            }
            _ => {
                // Overlaps multiple sites: reject this allele
                debug!(
                    "Pruning allele at {}:{}-{} - overlaps {} sites",
                    allele.range.chrom_id, allele.range.start, allele.range.end,
                    overlapping_indices.len()
                );
                pruned_alleles.push(allele);
            }
        }
    }

    // Assign reference alleles to sites. A ref allele can cover several sites, so attach
    // it to every overlapping candidate (add_ref_allele does not change a site's range,
    // so the index stays valid). site_idx is always in bounds: every index in the spatial
    // index was inserted as a valid dynamic_sites position.
    for ref_allele in ref_alleles {
        for site_idx in index.candidates(
            ref_allele.range.chrom_id,
            ref_allele.range.start,
            ref_allele.range.end,
        ) {
            if dynamic_sites[site_idx].overlaps(&ref_allele.range) {
                dynamic_sites[site_idx].add_ref_allele(ref_allele.clone());
            }
        }
    }

    // Index the lost (pruned) and quality-failed alleles by coordinate bin so each site gathers
    // only the alleles that could overlap it, instead of rescanning both full vectors per site
    // (O(sites x pruned) + O(sites x failed)). candidates() is a superset; the exact overlaps()
    // test below restores the identical per-site set.
    let mut lost_index = SiteIndex::new(SITE_BIN_WIDTH);
    for (lost_idx, lost_allele) in pruned_alleles.iter().enumerate() {
        lost_index.insert(
            lost_idx,
            lost_allele.range.chrom_id,
            lost_allele.range.start,
            lost_allele.range.end,
        );
    }
    let mut failed_index = SiteIndex::new(SITE_BIN_WIDTH);
    for (failed_idx, failed_allele) in quality_failed.iter().enumerate() {
        failed_index.insert(
            failed_idx,
            failed_allele.range.chrom_id,
            failed_allele.range.start,
            failed_allele.range.end,
        );
    }

    // Convert dynamic sites to UnifiedSites and collect unification entries
    let mut unified_sites = Vec::with_capacity(dynamic_sites.len());
    let mut unification_entries = Vec::new();

    for site in &dynamic_sites {
        let overlapping_lost: Vec<&MergedAllele> = lost_index
            .candidates(site.chrom_id, site.start, site.end)
            .into_iter()
            .map(|lost_idx| &pruned_alleles[lost_idx])
            .filter(|a| site.overlaps(&a.range))
            .collect();
        let overlapping_failed: Vec<&MergedAllele> = failed_index
            .candidates(site.chrom_id, site.start, site.end)
            .into_iter()
            .map(|failed_idx| &quality_failed[failed_idx])
            .filter(|a| site.overlaps(&a.range))
            .collect();
        let (unified_opt, entries) = build_unified_site_from_dynamic(
            site,
            &overlapping_lost,
            &overlapping_failed,
            config,
            total_samples,
        )?;
        if let Some(unified) = unified_opt {
            unified_sites.push(unified);
        }
        unification_entries.extend(entries);
    }

    // Add monoallelic sites for pruned alleles if configured
    if config.monoallelic_sites_for_lost_alleles {
        for allele in &pruned_alleles {
            let (mono_site, mono_entries) = build_monoallelic_site(allele, config, total_samples);
            unified_sites.push(mono_site);
            unification_entries.extend(mono_entries);
        }
    }

    // Sort sites by position for consistent output
    unified_sites.sort_by_key(|s| (s.range.chrom_id, s.range.start, s.range.end));

    Ok(DynamicSiteResult {
        sites: unified_sites,
        pruned_alleles,
        unification_entries,
    })
}

/// Build a UnifiedSite from a DynamicSite, including unification map entries.
///
/// Returns (site, unification_entries) where unification_entries maps
/// all original discovery forms to their unified allele indices.
fn build_unified_site_from_dynamic(
    site: &DynamicSite,
    lost_alleles: &[&MergedAllele],
    overlapping_failed: &[&MergedAllele],
    config: &UnifierConfig,
    total_samples: u32,
) -> Result<(Option<UnifiedSite>, Vec<UnificationEntry>)> {
    if site.alleles.is_empty() {
        return Ok((None, Vec::new()));
    }

    // Build unified REF using both ref_alleles and ALT alleles' ref_seq
    let unified_ref = build_unified_ref(site)?;

    // A genuinely-uncovered position (byte-0 sentinel survives) is a "this should not happen"
    // invariant violation: the ref alleles and every ALT's ref_seq must tile the site exactly.
    // C++ unify_ref returns Status::Invalid here (unifier.cc:369) rather than emitting a site;
    // we propagate the same hard error. A real 'N' REF base does not trip this (sentinel is 0).
    if unified_ref.contains(&0) {
        bail!(
            "Incomplete REF coverage at {}:{}-{} (uncovered position in unified reference)",
            site.chrom_id,
            site.start,
            site.end
        );
    }

    // Sort alleles for final output ordering (matches GLnexus minimized_allele_common_lt)
    // 1. By copy_number descending (most common first)
    // 2. By topAQ descending (highest quality first)
    // 3. By delta = |dna.size() - pos.size()| ascending (SNPs before indels)
    //    where dna.size() = minimized ALT length, pos.size() = minimized range span
    //    (NOT the unified site REF length - that was a bug)
    let mut kept_alleles: Vec<&MergedAllele> = site.alleles.iter().collect();
    kept_alleles.sort_by(|a, b| {
        let a_copies = a.zygosity_gq.copy_number(config.min_gq);
        let b_copies = b.zygosity_gq.copy_number(config.min_gq);
        let a_aq = a.top_aq.best();
        let b_aq = b.top_aq.best();
        // Delta: |alt_seq_len - minimized_range_len| per C++ unifier.cc:77-85
        let a_delta = a.sequence.len().abs_diff(a.range.len() as usize);
        let b_delta = b.sequence.len().abs_diff(b.range.len() as usize);

        b_copies.cmp(&a_copies)  // descending copy number
            .then(b_aq.cmp(&a_aq))  // descending AQ
            .then(a_delta.cmp(&b_delta))  // ascending delta
            .then(a.sequence.cmp(&b.sequence))  // deterministic tie-breaker
    });

    // Build unification entries: map each original form to its unified index
    // This matches CLI behavior (unifier.cc:556) where us.unification[original] = i
    let mut unification_entries = Vec::new();
    for (idx, allele) in kept_alleles.iter().enumerate() {
        let unified_idx = (idx + 1) as u32; // 1-based ALT indices
        for orig in &allele.originals {
            unification_entries.push(UnificationEntry {
                chrom_id: site.chrom_id,
                site_pos: site.start,
                site_end: site.end,
                unified_idx,
                original_pos: orig.start,
                original_end: orig.end,
                original_alt: orig.alt_seq.clone(),
            });
        }
    }

    // Build padded ALT alleles
    let (alt_alleles, allele_seq_to_idx, allele_frequencies, allele_qualities, allele_copy_counts) =
        build_padded_alts(&kept_alleles, &unified_ref, site.start, config, total_samples)?;

    // Must follow build_padded_alts: the padded key family is built from its output.
    fill_implicit_unification(
        &mut unification_entries,
        site.chrom_id,
        site.start,
        site.end,
        &unified_ref,
        &alt_alleles,
        &kept_alleles,
    );

    // Build sample genotypes (use padded sequences for lookup)
    let site_start = site.start;
    let sample_genotypes = genotype_remapper::remap_sample_genotypes(
        &kept_alleles,
        lost_alleles,
        &allele_seq_to_idx,
        // A non-contained allele yields None -> empty key, which fails the padded-seq map
        // lookup and contributes no unified index (a lost/no-match). Unreachable in practice:
        // build_padded_alts above already hard-errors on any non-contained kept ALT.
        |allele| pad_alt_allele(allele, &unified_ref, site_start).unwrap_or_default(),
    );

    // Compute lost allele frequency from pruned (placement-rejected) AND quality-failed
    // alleles overlapping this site. C++ sums copy_number over the full per-site pruned
    // set (unifier.cc:567), which includes AQ/copy/FILTER failures.
    let lost_copy_count: u64 = lost_alleles
        .iter()
        .chain(overlapping_failed.iter())
        .map(|a| a.zygosity_gq.copy_number(config.min_gq))
        .sum();
    // C++ unifier.cc:570-572 computes laf in float32 then `ceilf(laf*1e6)/1e6` and caps at 1.0.
    // The ceiling is load-bearing: float32 division leaves a sub-ULP excess (e.g. 10/10000 =
    // 0.0010000000475f32) that ceilf rounds UP to the next 1e-6 (-> 0.001001). That bumped value
    // lands the lost-allele revise prior exactly on the C++ keep/round tie boundary (a marginal
    // lost half-call with PL(0/0)=30 has gll == ln(1e-3)); computing laf in f64 without the
    // ceiling lands on the un-bumped 0.001, an exact tie that silently rounds half-calls C++ keeps.
    let lost_allele_frequency = if total_samples > 0 {
        let raw = lost_copy_count as f32 / (2 * total_samples) as f32;
        ((raw * 1e6_f32).ceil() / 1e6_f32).min(1.0_f32) as f64
    } else {
        0.0
    };

    // Compute site quality
    let qual = allele_qualities.iter().copied().max().unwrap_or(0);

    Ok((Some(UnifiedSite {
        range: site.range(),
        ref_allele: unified_ref,
        alt_alleles,
        sample_genotypes,
        record_views: Vec::new(),
        allele_frequencies,
        allele_qualities,
        allele_copy_counts,
        lost_allele_frequency,
        total_samples,
        qual,
        monoallelic: false,
        unification: entries_to_unification_map(&unification_entries),
    }), unification_entries))
}

/// Build unified REF allele covering the entire site.
fn build_unified_ref(site: &DynamicSite) -> Result<Vec<u8>> {
    let region_len = (site.end - site.start) as usize;
    // Byte 0 is the "not yet covered" sentinel (ref bases are ACGTN, never 0), matching
    // C++ unify_ref's `char(0)` (unifier.cc:352). A real IUPAC 'N' is a legal base and must
    // NOT double as the sentinel, or a site adjacent to an assembly-gap N is wrongly dropped.
    let mut unified_ref = vec![0u8; region_len];

    // Fill from reference alleles first. C++ unify_ref (unifier.cc:361) hard-errors on
    // overlapping reference alleles that disagree at a position; we do the same rather than
    // silently last-write-wins. There is no 'N' tie-break: char(0) is the only "unset" state,
    // and a concrete base (including a legal 'N') conflicting with a DIFFERENT concrete base
    // is exactly the "inconsistent REF alleles" case C++ rejects.
    for ref_allele in &site.ref_alleles {
        let offset = ref_allele.range.start.saturating_sub(site.start) as usize;
        let ref_len = ref_allele.ref_seq.len().min(region_len - offset);

        for (i, &base) in ref_allele.ref_seq.iter().take(ref_len).enumerate() {
            let pos = offset + i;
            if pos >= unified_ref.len() {
                continue;
            }
            if unified_ref[pos] != 0 && unified_ref[pos] != base {
                bail!(
                    "detected inconsistent REF alleles at {}:{} ({} vs {})",
                    site.chrom_id,
                    site.start + pos as u64,
                    unified_ref[pos] as char,
                    base as char
                );
            }
            unified_ref[pos] = base;
        }
    }

    // Fill remaining gaps from ALT alleles' ref_seq. This has no C++ analog (unify_ref
    // reconstructs from reference alleles only); it fills empty slots only and never
    // overwrites, so it cannot silently resolve a conflict against an already-set base.
    for allele in &site.alleles {
        let offset = allele.range.start.saturating_sub(site.start) as usize;
        let ref_len = allele.ref_seq.len().min(region_len - offset);

        for (i, &base) in allele.ref_seq.iter().take(ref_len).enumerate() {
            let pos = offset + i;
            if pos < unified_ref.len() && unified_ref[pos] == 0 {
                unified_ref[pos] = base;
            }
        }
    }

    Ok(unified_ref)
}

/// Check if an allele passes quality filters.
fn allele_passes_filters(allele: &MergedAllele, config: &UnifierConfig) -> bool {
    if allele.is_ref {
        return false;
    }

    if config.drop_filtered && allele.all_filtered {
        return false;
    }

    let best_aq = allele.top_aq.best();
    let second_aq = allele.top_aq.second_best();
    let passes_aq = (best_aq >= config.min_aq1) || (second_aq >= 0 && second_aq >= config.min_aq2);
    if !passes_aq {
        return false;
    }

    let copies = allele.zygosity_gq.copy_number(config.min_gq);
    copies >= config.min_copy_number
}

/// Build a monoallelic site for a pruned allele.
///
/// Returns (site, unification_entries) where unification_entries maps
/// all original discovery forms to the monoallelic site's single ALT (index 1).
fn build_monoallelic_site(
    allele: &MergedAllele,
    config: &UnifierConfig,
    total_samples: u32,
) -> (UnifiedSite, Vec<UnificationEntry>) {
    let copy_count = allele.zygosity_gq.copy_number(config.min_gq);
    let frequency = if total_samples > 0 {
        copy_count as f64 / (2 * total_samples) as f64
    } else {
        0.0
    };
    let quality = allele.top_aq.best();

    // Build sample genotypes from observations
    // For monoallelic sites, there's only one ALT allele (index 1)
    let sample_genotypes: Vec<SampleGenotype> = allele
        .sample_observations
        .iter()
        .map(|obs| {
            SampleGenotype::with_ad_rnc(
                obs.sample_id.clone(),
                gt_from_zygosity(obs.zygosity, 1), // ALT index 1 for monoallelic
                obs.dp,
                Some(obs.gq),
                obs.pl.clone(),
                obs.ad.clone(),
                ['.', '.'], // RNC will be set by genotyper
            )
        })
        .collect();

    // Build unification entries: map each original form to unified index 1 (the single ALT)
    // This matches CLI behavior where unify_alleles() populates unification map for monoallelic sites
    let mut unification_entries = Vec::new();
    for orig in &allele.originals {
        unification_entries.push(UnificationEntry {
            chrom_id: allele.range.chrom_id,
            site_pos: allele.range.start,
            site_end: allele.range.end,
            unified_idx: 1, // Monoallelic sites have only one ALT at index 1
            original_pos: orig.start,
            original_end: orig.end,
            original_alt: orig.alt_seq.clone(),
        });
    }

    // A monoallelic site's range IS the allele's minimized range, so C++'s padded and
    // normalized forms coincide with the allele's own form and replace it in place; only
    // the REF (index 0) is genuinely new here.
    fill_implicit_unification(
        &mut unification_entries,
        allele.range.chrom_id,
        allele.range.start,
        allele.range.end,
        &allele.ref_seq,
        std::slice::from_ref(&allele.sequence),
        &[allele],
    );

    let mut site = UnifiedSite::monoallelic(
        allele.range,
        allele.ref_seq.clone(),
        allele.sequence.clone(),
        sample_genotypes,
        frequency,
        quality,
        copy_count,
        total_samples,
    );
    site.unification = entries_to_unification_map(&unification_entries);

    (site, unification_entries)
}

/// Padded ALT alleles plus their per-allele lookup/statistics, as produced by
/// [`build_padded_alts`]: `(alt_alleles, alt_index_by_dna, frequencies, qualities, copy_counts)`.
type PaddedAlts = (Vec<Vec<u8>>, HashMap<Vec<u8>, usize>, Vec<f64>, Vec<i32>, Vec<u64>);

/// Build padded ALT alleles that match the unified REF length.
fn build_padded_alts(
    kept_alleles: &[&MergedAllele],
    unified_ref: &[u8],
    site_start: u64,
    config: &UnifierConfig,
    total_samples: u32,
) -> Result<PaddedAlts> {
    let mut alt_alleles: Vec<Vec<u8>> = Vec::with_capacity(kept_alleles.len());
    let mut allele_frequencies: Vec<f64> = Vec::with_capacity(kept_alleles.len());
    let mut allele_qualities: Vec<i32> = Vec::with_capacity(kept_alleles.len());
    let mut allele_copy_counts: Vec<u64> = Vec::with_capacity(kept_alleles.len());
    let mut allele_seq_to_idx: HashMap<Vec<u8>, usize> = HashMap::new();

    for (i, allele) in kept_alleles.iter().enumerate() {
        let unified_idx = i + 1; // 1-based for ALTs

        // The unified REF must contain every kept ALT (C++ pad_alt_allele, unifier.cc:379,
        // returns Status::Invalid otherwise). A None here is that invariant violation.
        let padded_alt = pad_alt_allele(allele, unified_ref, site_start).ok_or_else(|| {
            anyhow::anyhow!(
                "unified REF allele doesn't contain ALT at {}:{}-{}",
                allele.range.chrom_id,
                allele.range.start,
                allele.range.end
            )
        })?;
        // Use PADDED sequence as key to correctly distinguish alleles with same original
        // sequence but different REF contexts
        allele_seq_to_idx.insert(padded_alt.clone(), unified_idx);

        alt_alleles.push(padded_alt);

        let copy_count = allele.zygosity_gq.copy_number(config.min_gq);
        let frequency = if total_samples > 0 {
            copy_count as f64 / (2 * total_samples) as f64
        } else {
            0.0
        };
        allele_frequencies.push(frequency);
        allele_qualities.push(allele.top_aq.best());
        allele_copy_counts.push(copy_count);
    }

    Ok((alt_alleles, allele_seq_to_idx, allele_frequencies, allele_qualities, allele_copy_counts))
}

/// Pad an ALT allele to match the unified REF allele.
///
/// When an allele doesn't start at the site's start position, we need to
/// prepend the reference bases before it. Similarly, if the allele ends
/// before the site ends, we append reference bases after it.
///
/// Example:
/// - Site: 93577-93581 (0-based), unified_ref = "GGAC"
/// - SNP at 93580: ref_seq = "C", sequence = "T"
/// - offset = 93580 - 93577 = 3
/// - prefix = unified_ref[0..3] = "GGA"
/// - suffix = unified_ref[4..] = "" (empty, allele ends at site end)
/// - padded = "GGA" + "T" = "GGAT"
fn pad_alt_allele(allele: &MergedAllele, unified_ref: &[u8], site_start: u64) -> Option<Vec<u8>> {
    // The unified REF must contain the allele on both flanks (C++ pad_alt_allele's
    // `ref.pos.contains(alt.pos)` guard, unifier.cc:379). A left-overhang underflows the
    // offset; a right-overhang would silently truncate the suffix. Either → None (not contained).
    let offset = (allele.range.start.checked_sub(site_start)?) as usize;
    if offset + allele.ref_seq.len() > unified_ref.len() {
        return None;
    }

    // If allele starts at site start and has same length, no padding needed
    if offset == 0 && allele.ref_seq.len() == unified_ref.len() {
        return Some(allele.sequence.clone());
    }

    let mut padded = Vec::with_capacity(unified_ref.len());

    // 1. Prepend prefix from unified_ref (bases before the allele starts)
    if offset > 0 && offset <= unified_ref.len() {
        padded.extend_from_slice(&unified_ref[..offset]);
    }

    // 2. Add the ALT sequence
    padded.extend_from_slice(&allele.sequence);

    // 3. Append suffix from unified_ref (bases after the allele ends)
    let allele_ref_end = offset + allele.ref_seq.len();
    if allele_ref_end < unified_ref.len() {
        padded.extend_from_slice(&unified_ref[allele_ref_end..]);
    }

    Some(padded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::{TopAQ, ZygosityGQ};

    fn make_allele(chrom: u32, start: u64, end: u64, seq: &[u8], ref_seq: &[u8], copies: u32, aq: i32) -> MergedAllele {
        let mut top_aq = TopAQ::new();
        top_aq.add(aq);

        let mut zgq = ZygosityGQ::new();
        for _ in 0..copies {
            zgq.add(30, 1);
        }

        MergedAllele {
            range: GenomicRange::new(chrom, start, end),
            sequence: seq.to_vec(),
            ref_seq: ref_seq.to_vec(),
            is_ref: false,
            top_aq,
            zygosity_gq: zgq,
            all_filtered: false,
            sample_count: copies,
            sample_observations: Vec::new(),
            originals: vec![],
        }
    }

    fn make_ref_allele(chrom: u32, start: u64, end: u64, ref_seq: &[u8]) -> MergedAllele {
        MergedAllele {
            range: GenomicRange::new(chrom, start, end),
            sequence: ref_seq.to_vec(),
            ref_seq: ref_seq.to_vec(),
            is_ref: true,
            top_aq: TopAQ::new(),
            zygosity_gq: ZygosityGQ::new(),
            all_filtered: false,
            sample_count: 0,
            sample_observations: Vec::new(),
            originals: vec![],
        }
    }

    #[test]
    fn entries_to_unification_map_groups_by_range() {
        let entries = vec![
            UnificationEntry { chrom_id: 0, site_pos: 91092, site_end: 91093, unified_idx: 1,
                original_pos: 91092, original_end: 91094, original_alt: b"GT".to_vec() },
            UnificationEntry { chrom_id: 0, site_pos: 91092, site_end: 91093, unified_idx: 1,
                original_pos: 91092, original_end: 91093, original_alt: b"G".to_vec() },
        ];
        let map = entries_to_unification_map(&entries);
        // Two forms of the same unified ALT (idx 1) anchored at different ranges.
        assert_eq!(map.get(&(91092, 91094)), Some(&vec![(b"GT".to_vec(), 1u32)]));
        assert_eq!(map.get(&(91092, 91093)), Some(&vec![(b"G".to_vec(), 1u32)]));
    }

    #[test]
    fn build_monoallelic_site_populates_unification() {
        // Only OriginalAlleleForm is new here; MergedAllele + GenomicRange come in via
        // `use super::*`, and TopAQ/ZygosityGQ via the test module's existing `use`
        // (avoids unused_import warnings).
        use crate::allele_map::OriginalAlleleForm;
        let allele = MergedAllele {
            range: GenomicRange::new(0, 100, 109),
            sequence: b"A".to_vec(),
            ref_seq: b"AAAAGAAAG".to_vec(),
            is_ref: false,
            top_aq: { let mut a = TopAQ::new(); a.add(50); a },
            zygosity_gq: ZygosityGQ::new(),
            all_filtered: false,
            sample_count: 1,
            sample_observations: Vec::new(),
            originals: vec![OriginalAlleleForm::new(100, 109, b"A".to_vec())],
        };
        let cfg = UnifierConfig::default();
        let (site, _entries) = build_monoallelic_site(&allele, &cfg, 1);
        // The single original form maps to the mono ALT (index 1), plus the implicit REF key at
        // index 0 (C++ types.cc:404, i=0). The padded and normalized ALT forms coincide with the
        // original here -- a mono site's range IS the allele's minimized range -- so they replace
        // it rather than duplicating.
        assert_eq!(
            site.unification.get(&(100, 109)),
            Some(&vec![(b"A".to_vec(), 1u32), (b"AAAAGAAAG".to_vec(), 0u32)])
        );
    }

    #[test]
    fn fill_implicit_unification_adds_padded_normalized_and_ref() {
        // SNP A->G at 101 inside site [100,102) REF "TA": the padded form ("TG" at the site
        // range) and the normalized form ("G" at [101,102)) are DISTINCT, so a missing family
        // is detectable -- a deletion would collapse them and hide the bug.
        let alt = make_allele(0, 101, 102, b"G", b"A", 4, 50);
        let kept: Vec<&MergedAllele> = vec![&alt];
        let mut entries = Vec::new();

        fill_implicit_unification(&mut entries, 0, 100, 102, b"TA", &[b"TG".to_vec()], &kept);
        let map = entries_to_unification_map(&entries);

        // REF at the site range -> index 0.
        assert!(map.get(&(100, 102)).unwrap().contains(&(b"TA".to_vec(), 0u32)));
        // Padded ALT at the site range -> index 1.
        assert!(map.get(&(100, 102)).unwrap().contains(&(b"TG".to_vec(), 1u32)));
        // Normalized ALT at its own minimized range -> index 1.
        assert!(map.get(&(101, 102)).unwrap().contains(&(b"G".to_vec(), 1u32)));
    }

    #[test]
    fn fill_implicit_unification_overwrites_colliding_original() {
        // C++ seeds originals first, then fill_implicit_unification OVERWRITES via operator[]=.
        // An original claiming the same (range,dna) as the padded REF must end up at index 0 and
        // must not survive as a duplicate -- the loader's lookup takes the FIRST match, so a
        // stale duplicate would shadow the implicit form.
        let alt = make_allele(0, 101, 102, b"G", b"A", 4, 50);
        let kept: Vec<&MergedAllele> = vec![&alt];

        let mut entries = vec![UnificationEntry {
            chrom_id: 0,
            site_pos: 100,
            site_end: 102,
            unified_idx: 1,
            original_pos: 100,
            original_end: 102,
            original_alt: b"TA".to_vec(),
        }];

        fill_implicit_unification(&mut entries, 0, 100, 102, b"TA", &[b"TG".to_vec()], &kept);

        let forms: Vec<_> = entries
            .iter()
            .filter(|e| (e.original_pos, e.original_end) == (100, 102) && e.original_alt == b"TA")
            .collect();
        assert_eq!(forms.len(), 1, "collision must replace in place, not duplicate");
        assert_eq!(forms[0].unified_idx, 0, "implicit REF must overwrite the original");
    }

    #[test]
    fn quality_failed_alleles_counted_in_lost_allele_frequency() {
        // A passing SNP creates a site; a quality-failing ALT overlapping it (best_aq below
        // min_aq1=10) is DROPPED from grouping today, so it never reaches lost_allele_frequency.
        // C++ counts such failures in laf (unifier.cc:567). Expect: the site's laf reflects the
        // failing allele's copy_number/(2N), and NO extra site is created for it.
        let config = UnifierConfig::default(); // min_aq1=10, min_aq2=0, min_gq=0, min_copy_number=1
        let alleles = vec![
            make_allele(1, 100, 101, b"T", b"A", 5, 80), // best_aq 80 >= 10 -> passing SNP, site 100-101
            make_allele(1, 100, 101, b"G", b"A", 4, 5),  // best_aq 5 < 10 -> quality-fail, copy_number 4
        ];
        let result = build_sites_dynamically(alleles, &config, 10).unwrap();
        assert_eq!(result.sites.len(), 1, "only the passing site; no site for the failure");
        // laf = failing copy_number (4) / (2 * 10 samples) = 0.2, computed in float32 with the
        // C++ ceilf(·*1e6)/1e6 step (a no-op at this magnitude) then widened to f64 (~0.2 + 3e-9).
        assert!(
            (result.sites[0].lost_allele_frequency - 0.2).abs() < 1e-6,
            "laf was {}",
            result.sites[0].lost_allele_frequency
        );
    }

    #[test]
    fn real_n_ref_base_survives_site_construction() {
        // A genuine IUPAC 'N' at a reference position is a legal REF base (assembly gaps,
        // masked regions); C++ unify_ref (unifier.cc:364) writes it like any other base and
        // its only "uncovered" sentinel is char(0). The reconstructed REF must therefore NOT
        // treat an 'N' base as uncovered and drop the whole site.
        let config = UnifierConfig::default();
        let alleles = vec![make_allele(1, 100, 101, b"T", b"N", 5, 80)];
        let result = build_sites_dynamically(alleles, &config, 10).unwrap();
        assert_eq!(result.sites.len(), 1, "site with a real N REF base must survive");
        assert_eq!(
            result.sites[0].ref_allele,
            b"N".to_vec(),
            "the real N REF base must be preserved in the unified reference"
        );
    }

    #[test]
    fn uncovered_ref_position_is_hard_error() {
        // A genuinely-uncovered position in the reconstructed REF is a "should not happen"
        // invariant violation. C++ unify_ref returns Status::Invalid (unifier.cc:369); we
        // propagate an Err rather than silently dropping the site. Here the site spans
        // 100..103 but the only allele covers 100..101, leaving 101 and 102 uncovered.
        let config = UnifierConfig::default();
        let site = DynamicSite {
            chrom_id: 1,
            start: 100,
            end: 103,
            alleles: vec![make_allele(1, 100, 101, b"T", b"A", 5, 80)],
            ref_alleles: vec![],
        };
        let outcome = build_unified_site_from_dynamic(&site, &[], &[], &config, 10);
        assert!(
            outcome.is_err(),
            "an uncovered REF position must be a hard error, not a silent drop"
        );
    }

    #[test]
    fn inconsistent_ref_alleles_are_hard_error() {
        // C++ unify_ref (unifier.cc:361-362) returns Status::Invalid "detected inconsistent
        // REF alleles" when two overlapping reference alleles disagree at a position. That is
        // a hard error, NOT a silent last-write-wins. Here two ref alleles cover 100 with
        // different bases (A vs C).
        let config = UnifierConfig::default();
        let site = DynamicSite {
            chrom_id: 1,
            start: 100,
            end: 101,
            alleles: vec![make_allele(1, 100, 101, b"G", b"A", 5, 80)],
            ref_alleles: vec![
                make_ref_allele(1, 100, 101, b"A"),
                make_ref_allele(1, 100, 101, b"C"),
            ],
        };
        let outcome = build_unified_site_from_dynamic(&site, &[], &[], &config, 10);
        assert!(
            outcome.is_err(),
            "two REF alleles disagreeing at a position must be a hard error, not silent resolution"
        );
    }

    #[test]
    fn agreeing_ref_alleles_build_normally() {
        // Boundary guard for the conflict check: overlapping reference alleles that AGREE at
        // shared positions are consistent (C++ only errors on a DIFFERING base at an
        // already-set slot), so the site must still build.
        let config = UnifierConfig::default();
        let site = DynamicSite {
            chrom_id: 1,
            start: 100,
            end: 101,
            alleles: vec![make_allele(1, 100, 101, b"G", b"A", 5, 80)],
            ref_alleles: vec![
                make_ref_allele(1, 100, 101, b"A"),
                make_ref_allele(1, 100, 101, b"A"),
            ],
        };
        let outcome = build_unified_site_from_dynamic(&site, &[], &[], &config, 10);
        assert!(
            outcome.is_ok(),
            "agreeing REF alleles must build without error"
        );
    }

    #[test]
    fn lost_allele_frequency_applies_cpp_ceilf_float32() {
        // Regression guard for the floor-15 lost-half-call slice. C++ unifier.cc:571 applies
        // ceilf(laf*1e6)/1e6 in float32: 10 lost copies / (2*5000) = 0.0010000000475f32, which the
        // ceiling bumps to 0.001001 -- NOT the f64-exact 0.001. That 1e-6 is the C++ keep-vs-round
        // tie boundary for a marginal lost half-call (PL(0/0)=30 -> gll == ln(1e-3)); the old f64
        // path produced exactly 0.001, an exact tie that rounded half-calls C++ keeps.
        let config = UnifierConfig::default();
        let alleles = vec![
            make_allele(1, 100, 101, b"T", b"A", 5, 80), // passing SNP -> site 100-101
            make_allele(1, 100, 101, b"G", b"A", 10, 5), // quality-fail, copy_number 10 -> laf
        ];
        let result = build_sites_dynamically(alleles, &config, 5000).unwrap();
        assert_eq!(result.sites.len(), 1, "only the passing site");
        let laf = result.sites[0].lost_allele_frequency;
        assert!(laf > 0.001, "ceiling must bump above the un-ceiled 0.001 (laf was {laf})");
        assert!(
            (laf - 0.001001).abs() < 5e-7,
            "laf was {laf} (expected ~0.001001 via the C++ float32 ceilf)"
        );
    }

    #[test]
    fn test_dynamic_sites_non_overlapping() {
        // Three non-overlapping alleles -> three sites
        let alleles = vec![
            make_allele(1, 100, 101, b"G", b"A", 5, 50),
            make_allele(1, 200, 201, b"T", b"A", 3, 40),
            make_allele(1, 300, 301, b"C", b"A", 2, 30),
        ];
        let config = UnifierConfig::default();

        let result = build_sites_dynamically(alleles, &config, 10).unwrap();

        assert_eq!(result.sites.len(), 3);
        assert!(result.pruned_alleles.is_empty());
    }

    #[test]
    fn test_dynamic_sites_simple_overlap() {
        // Two overlapping alleles -> one site
        let alleles = vec![
            make_allele(1, 100, 110, b"G", b"AAAAAAAAAA", 5, 50),
            make_allele(1, 105, 115, b"T", b"AAAAAAAAAA", 3, 40),
        ];
        let config = UnifierConfig::default();

        let result = build_sites_dynamically(alleles, &config, 10).unwrap();

        assert_eq!(result.sites.len(), 1);
        assert_eq!(result.sites[0].alt_alleles.len(), 2);
        assert!(result.pruned_alleles.is_empty());
    }

    #[test]
    fn test_dynamic_sites_bridging_allele_pruned() {
        // Setup: A and C don't overlap, but B overlaps both
        // A: 100-110, C: 120-130, B: 105-125 (bridges A and C)
        // With current algorithm: A creates site, C creates site, B overlaps both -> pruned
        let alleles = vec![
            make_allele(1, 100, 110, b"G", b"AAAAAAAAAA", 10, 50),  // A: highest priority
            make_allele(1, 120, 130, b"C", b"AAAAAAAAAA", 8, 45),   // C: second priority
            make_allele(1, 105, 125, b"T", b"AAAAAAAAAAAAAAAAAAAA", 5, 40), // B: bridges both
        ];
        let config = UnifierConfig::default();

        let result = build_sites_dynamically(alleles, &config, 10).unwrap();

        // Should have 2 sites (A and C), with B pruned
        assert_eq!(result.sites.len(), 2);
        assert_eq!(result.pruned_alleles.len(), 1);
        assert_eq!(result.pruned_alleles[0].range.start, 105);
    }

    #[test]
    fn test_dynamic_sites_with_ref_alleles() {
        let alleles = vec![
            make_ref_allele(1, 100, 110, b"AAAAAAAAAA"),
            make_allele(1, 100, 105, b"G", b"AAAAA", 5, 50),
        ];
        let config = UnifierConfig::default();

        let result = build_sites_dynamically(alleles, &config, 10).unwrap();

        assert_eq!(result.sites.len(), 1);
        // REF should be properly constructed using both ref and alt allele info
    }

    #[test]
    fn test_dynamic_sites_max_alleles_limit() {
        let alleles = vec![
            make_allele(1, 100, 110, b"G", b"AAAAAAAAAA", 10, 50),
            make_allele(1, 105, 115, b"T", b"AAAAAAAAAA", 8, 45),
            make_allele(1, 107, 117, b"C", b"AAAAAAAAAA", 6, 40),
        ];
        // The REF allele counts toward the limit (C++ unifier.cc:325:
        // `size()+1 >= max_alleles_per_site`), so a limit of 3 admits 2 ALTs + 1 REF.
        let config = UnifierConfig { max_alleles_per_site: 3, ..Default::default() };

        let result = build_sites_dynamically(alleles, &config, 10).unwrap();

        // First two alleles create/join the site (2 ALTs + 1 REF = 3 = limit); the
        // third is pruned because adding it would exceed the limit.
        assert_eq!(result.sites.len(), 1);
        assert_eq!(result.sites[0].alt_alleles.len(), 2);
        assert_eq!(result.pruned_alleles.len(), 1);
    }

    #[test]
    fn test_dynamic_sites_empty() {
        let result = build_sites_dynamically(vec![], &UnifierConfig::default(), 10).unwrap();
        assert!(result.sites.is_empty());
        assert!(result.pruned_alleles.is_empty());
    }

    #[test]
    fn bridging_allele_across_bins_still_pruned() {
        // Two SNVs in DIFFERENT 256 bp bins (1000 -> bin 3, 1400 -> bin 5), then a long allele
        // spanning bins 3..=5 that overlaps both. Lowest copy_number (5) sorts it LAST, so both
        // sites already exist when it is processed: it overlaps 2 -> pruned, exactly as the full
        // scan did. This exercises the index's cross-bin candidate lookup (the long allele must
        // pull BOTH earlier sites out of bins 3 and 5).
        let config = UnifierConfig::default();
        let alleles = vec![
            make_allele(1, 1000, 1001, b"G", b"A", 10, 50),          // site A, bin 3
            make_allele(1, 1400, 1401, b"T", b"A", 8, 45),           // site C, bin 5
            make_allele(1, 1000, 1401, b"C", &vec![b'A'; 401], 5, 40), // bridges A and C, sorted last
        ];
        let result = build_sites_dynamically(alleles, &config, 10).unwrap();
        assert_eq!(result.sites.len(), 2, "bridging allele must be pruned, not merged or added");
        assert_eq!(result.pruned_alleles.len(), 1);
        assert_eq!(result.pruned_alleles[0].range.start, 1000);
    }

    #[test]
    fn widened_site_is_discoverable_in_grown_bins() {
        // A1 creates a site in bin 3. A2 single-overlaps it and EXTENDS the site to span bins 3..=5.
        // A3 sits in bin 5 (where the site only exists if widen re-registered it). Correct widen ->
        // A3 finds the grown site -> 1 site. Broken widen -> A3's bin-5 query misses it -> 2 sites.
        // This is the integration regression test for SiteIndex::widen.
        let config = UnifierConfig::default();
        let alleles = vec![
            make_allele(1, 1000, 1010, b"G", b"AAAAAAAAAA", 10, 50),  // A1: site, bin 3
            make_allele(1, 1005, 1300, b"T", &vec![b'A'; 295], 8, 45),// A2: extends site to [1000,1300), bins 3..=5
            make_allele(1, 1290, 1295, b"C", b"AAAAA", 5, 40),        // A3: bin 5, only reachable via widen
        ];
        let result = build_sites_dynamically(alleles, &config, 10).unwrap();
        assert_eq!(result.sites.len(), 1, "extend must re-register the grown site so A3 finds it in bin 5");
        assert!(result.pruned_alleles.is_empty());
    }

    #[test]
    fn pruned_allele_copy_counts_into_overlapping_site_laf() {
        // B bridges A and C (overlaps both) -> pruned. The conversion loop must still attach B to
        // BOTH sites' lost-allele set, so each site's laf reflects B's copy_number. Pins that the
        // indexed gather finds the pruned allele for every site it overlaps.
        let config = UnifierConfig::default();
        let alleles = vec![
            make_allele(1, 100, 110, b"G", b"AAAAAAAAAA", 10, 50),           // site A
            make_allele(1, 120, 130, b"C", b"AAAAAAAAAA", 8, 45),            // site C
            make_allele(1, 105, 125, b"T", b"AAAAAAAAAAAAAAAAAAAA", 5, 40),  // B bridges -> pruned, 5 copies
        ];
        let result = build_sites_dynamically(alleles, &config, 10).unwrap();
        assert_eq!(result.sites.len(), 2);
        // Both sites overlap B; laf = B copies (5) / (2 * 10 samples) = 0.25.
        for site in &result.sites {
            assert!(
                (site.lost_allele_frequency - 0.25).abs() < 1e-6,
                "laf was {}", site.lost_allele_frequency
            );
        }
    }

    #[test]
    fn pad_alt_allele_pads_contained_allele() {
        // Boundary guard: a normally-contained SNP pads correctly (doc example).
        // Site 93577..93581, unified_ref "GGAC", SNP at 93580 ref "C" alt "T" -> "GGAT".
        let allele = make_allele(1, 93580, 93581, b"T", b"C", 5, 80);
        let padded = pad_alt_allele(&allele, b"GGAC", 93577);
        assert_eq!(padded, Some(b"GGAT".to_vec()));
    }

    #[test]
    fn pad_alt_allele_rejects_left_overhang() {
        // An allele starting before the site (range.start < site_start) is not contained by
        // the unified REF. C++ pad_alt_allele (unifier.cc:379) rejects this via ref.pos.contains;
        // checked_sub must yield None rather than underflow-panic (debug) / corrupt (release).
        let allele = make_allele(1, 99, 100, b"A", b"A", 5, 80);
        assert_eq!(pad_alt_allele(&allele, b"AA", 100), None);
    }

    #[test]
    fn pad_alt_allele_rejects_right_overhang() {
        // An allele whose REF span extends past the site end is likewise not contained
        // (the other half of C++ ref.pos.contains) and must yield None, not a silently
        // truncated padding.
        let allele = make_allele(1, 100, 103, b"A", b"AAA", 5, 80);
        assert_eq!(pad_alt_allele(&allele, b"AA", 100), None);
    }

    #[test]
    fn overhanging_kept_allele_is_hard_error() {
        // The unified REF must contain every kept ALT. If site geometry ever feeds a
        // non-contained allele into assembly, C++ returns Status::Invalid "BUG: unified REF
        // allele doesn't contain all ALT alleles" (unifier.cc:379); we propagate an Err rather
        // than panic/corrupt. Here the kept allele starts at 99, left of the site start 100.
        let config = UnifierConfig::default();
        let site = DynamicSite {
            chrom_id: 1,
            start: 100,
            end: 102,
            alleles: vec![make_allele(1, 99, 101, b"G", b"AA", 5, 80)],
            ref_alleles: vec![],
        };
        let outcome = build_unified_site_from_dynamic(&site, &[], &[], &config, 10);
        assert!(
            outcome.is_err(),
            "a kept ALT not contained by the unified REF must be a hard error"
        );
    }
}
