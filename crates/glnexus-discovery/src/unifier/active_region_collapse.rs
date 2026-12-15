//! Active-region pre-pass that collapses repeat-equivalent indels before the
//! greedy site-builder prunes. Faithful port of C++ unify_nonaligned_alts
//! (unifier.cc:388-417) and its surrounding partition/unify_ref/pad machinery.
//! Always invoked from the unifier (formerly the --collapse-nonaligned-alts flag).

use std::collections::HashMap;

use crate::allele_map::MergedAllele;

/// Pad each alt to the region reference (unifier.cc:378 pad_alt_allele) and merge
/// alts whose padded sequence is identical (unify_nonaligned_alts, unifier.cc:395).
/// The region is sorted first so the smallest `(start,end,seq)` is the representative
/// (matches C++'s set-ordered "first inserted wins"). Output is sorted for
/// determinism; downstream re-sorts by preference regardless.
pub(crate) fn collapse_region(
    mut region: Vec<MergedAllele>,
    region_ref: &[u8],
    region_start: u64,
) -> Vec<MergedAllele> {
    if region.len() <= 1 {
        return region;
    }
    region.sort_by(|a, b| {
        a.range
            .start
            .cmp(&b.range.start)
            .then(a.range.end.cmp(&b.range.end))
            .then(a.sequence.cmp(&b.sequence))
    });

    let mut by_padded: HashMap<Vec<u8>, MergedAllele> = HashMap::new();
    let mut unpadded: Vec<MergedAllele> = Vec::new();
    for alt in region {
        match pad_to_region(&alt, region_ref, region_start) {
            Some(padded) => match by_padded.get_mut(&padded) {
                Some(rep) => merge_into(rep, alt),
                None => {
                    by_padded.insert(padded, alt);
                }
            },
            None => unpadded.push(alt),
        }
    }

    let mut out: Vec<MergedAllele> = by_padded.into_values().collect();
    out.append(&mut unpadded);
    out.sort_by(|a, b| {
        a.range
            .chrom_id
            .cmp(&b.range.chrom_id)
            .then(a.range.start.cmp(&b.range.start))
            .then(a.range.end.cmp(&b.range.end))
            .then(a.sequence.cmp(&b.sequence))
    });
    out
}

/// Pad `alt` with region-reference bases on both flanks so it spans the whole
/// region. Returns `None` if offsets fall outside the region ref (defensive; should
/// not happen since the region spans all its alts).
fn pad_to_region(alt: &MergedAllele, region_ref: &[u8], region_start: u64) -> Option<Vec<u8>> {
    let left = alt.range.start.checked_sub(region_start)? as usize;
    let right_start = alt.range.end.checked_sub(region_start)? as usize;
    if left > right_start || right_start > region_ref.len() {
        return None;
    }
    let mut padded =
        Vec::with_capacity(left + alt.sequence.len() + (region_ref.len() - right_start));
    padded.extend_from_slice(&region_ref[..left]);
    padded.extend_from_slice(&alt.sequence);
    padded.extend_from_slice(&region_ref[right_start..]);
    Some(padded)
}

/// Merge `other` into the representative, reusing the established allele-merge
/// pattern (minimizer.rs:168-180): sum copy_number, max topAQ, AND all_filtered,
/// add sample_count, extend observations, and dedup-union `originals` (load-bearing
/// for the unification map — both raw forms must resolve to the unified index).
fn merge_into(rep: &mut MergedAllele, other: MergedAllele) {
    rep.top_aq.merge(&other.top_aq);
    rep.zygosity_gq.merge(&other.zygosity_gq);
    rep.all_filtered = rep.all_filtered && other.all_filtered;
    rep.sample_count = rep.sample_count.saturating_add(other.sample_count);
    rep.sample_observations.extend(other.sample_observations);
    for orig in other.originals {
        if !rep.originals.contains(&orig) {
            rep.originals.push(orig);
        }
    }
}

/// Group alts into active regions: maximal runs connected by overlap OR adjacency.
/// A new region begins only on a true gap (`start > region_end`), so touching
/// alleles (`start == region_end`) share a region. Faithful to C++ partition
/// (unifier.cc:213, `rng.end < it.first.pos.beg`). Input need not be sorted.
pub(crate) fn partition_active_regions(mut alts: Vec<MergedAllele>) -> Vec<Vec<MergedAllele>> {
    alts.sort_by(|a, b| {
        a.range
            .chrom_id
            .cmp(&b.range.chrom_id)
            .then(a.range.start.cmp(&b.range.start))
            .then(a.range.end.cmp(&b.range.end))
            .then(a.sequence.cmp(&b.sequence))
    });

    let mut regions: Vec<Vec<MergedAllele>> = Vec::new();
    let mut current: Vec<MergedAllele> = Vec::new();
    let mut region_end: u64 = 0;
    let mut region_chrom: u32 = 0;

    for alt in alts {
        let connected = !current.is_empty()
            && alt.range.chrom_id == region_chrom
            && alt.range.start <= region_end;
        if connected {
            region_end = region_end.max(alt.range.end);
            current.push(alt);
        } else {
            if !current.is_empty() {
                regions.push(std::mem::take(&mut current));
            }
            region_chrom = alt.range.chrom_id;
            region_end = alt.range.end;
            current.push(alt);
        }
    }
    if !current.is_empty() {
        regions.push(current);
    }
    regions
}

/// Reconstruct the reference spanning `[region_start, region_end)` on `chrom_id`.
/// REF alleles fill first (faithful to unify_ref, unifier.cc:350); then the ALT
/// `ref_seq` fills any remaining gaps. Returns `None` if any base stays uncovered
/// — the caller then leaves that region uncollapsed (C++ errors here; we choose
/// safe flag-off behaviour). Byte 0 is the "uncovered" marker (ref bases are ACGTN).
pub(crate) fn reconstruct_region_ref(
    region: &[MergedAllele],
    ref_alleles: &[MergedAllele],
    chrom_id: u32,
    region_start: u64,
    region_end: u64,
) -> Option<Vec<u8>> {
    let len = region_end.checked_sub(region_start)? as usize;
    if len == 0 {
        return None;
    }
    let mut buf = vec![0u8; len];
    fill_from(&mut buf, region_start, ref_alleles, chrom_id);
    fill_from(&mut buf, region_start, region, chrom_id);
    if buf.contains(&0) {
        None
    } else {
        Some(buf)
    }
}

/// Collapse repeat-equivalent ALT alleles across all active regions. Faithful port
/// of the per-active-region C++ flow (unifier.cc:439-469) limited to the collapse:
/// partition -> reconstruct region ref -> pad+collapse. Regions whose reference
/// cannot be fully reconstructed are returned unchanged (safe fallback). Pure and
/// total: never panics.
pub fn collapse_nonaligned_alts(
    minimized_alts: Vec<MergedAllele>,
    ref_alleles: &[MergedAllele],
) -> Vec<MergedAllele> {
    let mut out: Vec<MergedAllele> = Vec::with_capacity(minimized_alts.len());
    for region in partition_active_regions(minimized_alts) {
        if region.len() <= 1 {
            out.extend(region);
            continue;
        }
        let chrom_id = match region.first() {
            Some(a) => a.range.chrom_id,
            None => continue,
        };
        let region_start = region.iter().map(|a| a.range.start).min().unwrap_or(0);
        let region_end = region.iter().map(|a| a.range.end).max().unwrap_or(0);
        match reconstruct_region_ref(&region, ref_alleles, chrom_id, region_start, region_end) {
            Some(region_ref) => out.extend(collapse_region(region, &region_ref, region_start)),
            None => {
                tracing::debug!(
                    "nonaligned-collapse: incomplete region ref at {}:{}-{}, leaving {} alts uncollapsed",
                    chrom_id,
                    region_start,
                    region_end,
                    region.len()
                );
                out.extend(region);
            }
        }
    }
    out
}

/// Copy each allele's `ref_seq` (which covers `[range.start, range.end)`) into the
/// still-empty offsets of `buf`. Already-filled bytes are never overwritten, so an
/// earlier pass (REF alleles) wins over a later one (ALT ref_seq).
fn fill_from(buf: &mut [u8], region_start: u64, alleles: &[MergedAllele], chrom_id: u32) {
    for a in alleles {
        if a.range.chrom_id != chrom_id {
            continue;
        }
        for (i, &base) in a.ref_seq.iter().enumerate() {
            let pos = a.range.start + i as u64;
            if pos < region_start {
                continue;
            }
            let off = (pos - region_start) as usize;
            if off < buf.len() && buf[off] == 0 {
                buf[off] = base;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele_map::OriginalAlleleForm;
    use glnexus_core::types::{GenomicRange, TopAQ, ZygosityGQ};

    /// Build an ALT MergedAllele with `copies` het observations at GQ 50.
    fn alt(start: u64, end: u64, seq: &[u8], ref_seq: &[u8], copies: u8) -> MergedAllele {
        let mut zygosity_gq = ZygosityGQ::new();
        for _ in 0..copies {
            zygosity_gq.add(50, 1);
        }
        let mut top_aq = TopAQ::new();
        top_aq.add(50);
        MergedAllele {
            range: GenomicRange::new(1, start, end),
            sequence: seq.to_vec(),
            ref_seq: ref_seq.to_vec(),
            is_ref: false,
            top_aq,
            zygosity_gq,
            all_filtered: false,
            sample_count: copies as u32,
            sample_observations: Vec::new(),
            originals: vec![OriginalAlleleForm::new(start, end, seq.to_vec())],
        }
    }

    fn ref_allele(start: u64, end: u64, ref_seq: &[u8]) -> MergedAllele {
        let mut a = alt(start, end, ref_seq, ref_seq, 0);
        a.is_ref = true;
        a
    }

    #[test]
    fn region_ref_from_ref_allele_then_alt_gaps_else_none() {
        let region = vec![alt(100, 103, b"", b"AAA", 1), alt(102, 105, b"", b"AAA", 1)];

        // (a) a covering REF allele yields the full sequence.
        let refs = vec![ref_allele(100, 110, b"AAAAAAAAAA")];
        let got = reconstruct_region_ref(&region, &refs, 1, 100, 110);
        assert_eq!(got.as_deref(), Some(b"AAAAAAAAAA".as_ref()));

        // (b) no REF allele, but the ALT ref_seq covers every base -> Some.
        let region_full = vec![alt(100, 105, b"", b"AAAAA", 1), alt(105, 110, b"", b"AAAAA", 1)];
        let got2 = reconstruct_region_ref(&region_full, &[], 1, 100, 110);
        assert_eq!(got2.as_deref(), Some(b"AAAAAAAAAA".as_ref()));

        // (c) a hole at [103,107) with no coverage -> None.
        let region_holed = vec![alt(100, 103, b"", b"AAA", 1), alt(107, 110, b"", b"AAA", 1)];
        let got3 = reconstruct_region_ref(&region_holed, &[], 1, 100, 110);
        assert_eq!(got3, None);
    }

    #[test]
    fn overlapping_and_adjacent_share_a_region_gap_splits() {
        // [100,103) overlaps [102,105); [105,107) is adjacent to [102,105) (start==end);
        // [110,112) is past a gap -> its own region.
        let input = vec![
            alt(110, 112, b"C", b"A", 1),
            alt(100, 103, b"", b"AAA", 1),
            alt(102, 105, b"", b"AAA", 1),
            alt(105, 107, b"", b"AA", 1),
        ];
        let regions = partition_active_regions(input);
        assert_eq!(regions.len(), 2);
        assert_eq!(regions[0].len(), 3); // 100-103, 102-105, 105-107
        assert_eq!(regions[1].len(), 1); // 110-112
        assert_eq!(regions[0][0].range.start, 100); // sorted within region
    }

    #[test]
    fn collapses_pad_equal_alts_and_unions_originals() {
        // region ref = 10 A's at [100,110). A 3bp deletion at [100,103) and at
        // [102,105) both pad to "AAAAAAA" (7 A's) -> collapse into one allele.
        let region_ref = b"AAAAAAAAAA";
        let region = vec![alt(100, 103, b"", b"AAA", 3), alt(102, 105, b"", b"AAA", 2)];
        let out = collapse_region(region, region_ref, 100);
        assert_eq!(out.len(), 1);
        // representative = smallest (start,end,seq) = [100,103)
        assert_eq!(out[0].range.start, 100);
        assert_eq!(out[0].range.end, 103);
        // copy_number summed: 3 + 2 = 5
        assert_eq!(out[0].zygosity_gq.copy_number(0), 5);
        // both original forms preserved for the unification map
        assert_eq!(out[0].originals.len(), 2);
        assert!(out[0]
            .originals
            .contains(&OriginalAlleleForm::new(100, 103, b"".to_vec())));
        assert!(out[0]
            .originals
            .contains(&OriginalAlleleForm::new(102, 105, b"".to_vec())));
    }

    #[test]
    fn distinct_padded_forms_do_not_collapse() {
        // A 3bp deletion vs an A>C SNV at the region start pad differently.
        let region_ref = b"AAAAAAAAAA";
        let region = vec![alt(100, 103, b"", b"AAA", 1), alt(100, 101, b"C", b"A", 1)];
        let out = collapse_region(region, region_ref, 100);
        assert_eq!(out.len(), 2);
    }

    #[test]
    fn orchestrates_collapse_across_regions_with_fallback() {
        // Region 1 (collapsible, covered by a REF allele): two pad-equal deletions.
        // Region 2 (gap away, no ref coverage): a lone deletion -> passthrough.
        let input = vec![
            alt(100, 103, b"", b"AAA", 3),
            alt(102, 105, b"", b"AAA", 2),
            alt(200, 203, b"", b"AAA", 1), // isolated -> singleton region, passthrough
        ];
        let refs = vec![ref_allele(100, 110, b"AAAAAAAAAA")];
        let out = collapse_nonaligned_alts(input, &refs);
        // region1 collapses 2 -> 1; region2 stays 1. Total = 2.
        assert_eq!(out.len(), 2);
        let collapsed = out.iter().find(|a| a.range.start == 100).expect("region1 rep");
        assert_eq!(collapsed.zygosity_gq.copy_number(0), 5);
        assert_eq!(collapsed.originals.len(), 2);
        assert!(out.iter().any(|a| a.range.start == 200)); // region2 preserved
    }
}
