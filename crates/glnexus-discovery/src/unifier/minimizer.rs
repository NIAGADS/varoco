//! Allele minimization/normalization.
//!
//! Implements left-aligned allele normalization by trimming common prefix/suffix
//! from REF/ALT pairs while maintaining VCF validity (at least 1 base each).

use crate::allele_map::MergedAllele;
use glnexus_core::types::MinimizedAllele;
use rayon::prelude::*;
use std::collections::HashMap;

/// Minimize an allele by removing common prefix and suffix.
///
/// VCF specification requires left-alignment, so we:
/// 1. Right-trim matching suffix bases first (preserves left-alignment)
/// 2. Left-trim matching prefix bases
/// 3. Adjust position accordingly
///
/// Both REF and ALT must have at least 1 base after minimization.
///
/// # Arguments
/// * `ref_seq` - Reference allele sequence
/// * `alt_seq` - Alternate allele sequence
/// * `original_start` - 0-based start position of the original allele
///
/// # Returns
/// A `MinimizedAllele` with adjusted coordinates and trimmed sequences.
///
/// # Examples
/// ```
/// use glnexus_discovery::unifier::minimizer::minimize_allele;
///
/// // Padded SNP: POS=100, REF=ACGT, ALT=ACGA -> POS=103, REF=T, ALT=A
/// let min = minimize_allele(b"ACGT", b"ACGA", 100);
/// assert_eq!(min.start, 103);
/// assert_eq!(min.ref_seq, b"T");
/// assert_eq!(min.alt_seq, b"A");
/// ```
pub fn minimize_allele(ref_seq: &[u8], alt_seq: &[u8], original_start: u64) -> MinimizedAllele {
    // Handle empty sequences - no minimization possible
    if ref_seq.is_empty() || alt_seq.is_empty() {
        return MinimizedAllele::new(
            original_start,
            original_start + ref_seq.len() as u64,
            ref_seq.to_vec(),
            alt_seq.to_vec(),
        );
    }

    // Step 1: Right-trim matching suffix (preserves left-alignment per VCF spec)
    // Keep at least 1 base in each sequence
    let mut right_trim = 0;
    let max_right_trim = ref_seq.len().min(alt_seq.len()) - 1; // -1 to keep at least 1 base

    while right_trim < max_right_trim {
        let ref_idx = ref_seq.len() - 1 - right_trim;
        let alt_idx = alt_seq.len() - 1 - right_trim;
        if ref_seq[ref_idx] == alt_seq[alt_idx] {
            right_trim += 1;
        } else {
            break;
        }
    }

    let ref_after_right = &ref_seq[..ref_seq.len() - right_trim];
    let alt_after_right = &alt_seq[..alt_seq.len() - right_trim];

    // Step 2: Left-trim matching prefix
    // Keep at least 1 base in each sequence
    let mut left_trim = 0;
    let max_left_trim = ref_after_right.len().min(alt_after_right.len()) - 1;

    while left_trim < max_left_trim {
        if ref_after_right[left_trim] == alt_after_right[left_trim] {
            left_trim += 1;
        } else {
            break;
        }
    }

    let final_ref = &ref_after_right[left_trim..];
    let final_alt = &alt_after_right[left_trim..];

    // Step 3: Adjust position
    let new_start = original_start + left_trim as u64;
    let new_end = new_start + final_ref.len() as u64;

    MinimizedAllele::new(new_start, new_end, final_ref.to_vec(), final_alt.to_vec())
}

/// Check if an allele pair is already minimal (no common prefix/suffix).
pub fn is_minimal(ref_seq: &[u8], alt_seq: &[u8]) -> bool {
    if ref_seq.is_empty() || alt_seq.is_empty() {
        return true;
    }

    // If both are length 1, cannot trim further (need at least 1 base)
    if ref_seq.len() == 1 && alt_seq.len() == 1 {
        return true;
    }

    // Check if first bases differ (no left-trim possible)
    let no_left = ref_seq[0] != alt_seq[0];

    // Check if last bases differ (no right-trim possible)
    let no_right = ref_seq[ref_seq.len() - 1] != alt_seq[alt_seq.len() - 1];

    // Minimal only if we cannot trim from either end
    no_left && no_right
}

/// Minimize merged alleles and re-merge alleles that normalize to the same representation.
///
/// Multiple alleles (e.g., from different samples) may minimize to identical (chrom, pos, ref, alt).
/// These must be re-merged to combine their statistics and sample observations.
///
/// IMPORTANT: This function preserves all original allele forms in the `originals` field.
/// This matches CLI behavior (unifier.cc:556) where all original discovery forms are stored
/// to enable exact lookups during genotyping.
///
/// This implementation uses parallel processing:
/// 1. Minimize all alleles in parallel
/// 2. Use parallel fold-reduce to group by key
/// 3. Merge groups with the same key (including their originals lists)
pub fn minimize_merged_alleles(alleles: Vec<MergedAllele>) -> Vec<MergedAllele> {
    if alleles.is_empty() {
        return Vec::new();
    }

    // Type alias for the key
    type AlleleKey = (u32, u64, Vec<u8>, Vec<u8>);

    // Step 1: Minimize all alleles in parallel and create (key, minimized) pairs
    // The allele.originals field already contains the original form from MergedAllele::new()
    let minimized_pairs: Vec<(AlleleKey, MergedAllele)> = alleles
        .into_par_iter()
        .map(|allele| {
            // Minimize the allele
            let min = minimize_allele(&allele.ref_seq, &allele.sequence, allele.range.start);

            // Create unique key: (chrom_id, start, ref, alt)
            let key = (
                allele.range.chrom_id,
                min.start,
                min.ref_seq.clone(),
                min.alt_seq.clone(),
            );

            // Update allele with minimized coordinates
            // The originals field preserves the pre-minimization form
            let mut minimized = allele;
            minimized.range.start = min.start;
            minimized.range.end = min.end;
            minimized.ref_seq = min.ref_seq;
            minimized.sequence = min.alt_seq;

            (key, minimized)
        })
        .collect();

    // Step 2: Use parallel fold-reduce to group and merge alleles by key
    // When merging, combine originals lists to track all forms that minimized to this allele
    let minimized_map: HashMap<AlleleKey, MergedAllele> = minimized_pairs
        .into_par_iter()
        .fold(
            HashMap::new,
            |mut map: HashMap<AlleleKey, MergedAllele>, (key, minimized)| {
                match map.get_mut(&key) {
                    Some(existing) => {
                        existing.top_aq.merge(&minimized.top_aq);
                        existing.zygosity_gq.merge(&minimized.zygosity_gq);
                        existing.all_filtered = existing.all_filtered && minimized.all_filtered;
                        existing.sample_count =
                            existing.sample_count.saturating_add(minimized.sample_count);
                        existing.sample_observations.extend(minimized.sample_observations);
                        // Merge originals: add any new forms not already present
                        for orig in minimized.originals {
                            if !existing.originals.contains(&orig) {
                                existing.originals.push(orig);
                            }
                        }
                    }
                    None => {
                        map.insert(key, minimized);
                    }
                }
                map
            },
        )
        .reduce(
            HashMap::new,
            |mut map1, map2| {
                for (key, allele) in map2 {
                    match map1.get_mut(&key) {
                        Some(existing) => {
                            existing.top_aq.merge(&allele.top_aq);
                            existing.zygosity_gq.merge(&allele.zygosity_gq);
                            existing.all_filtered = existing.all_filtered && allele.all_filtered;
                            existing.sample_count =
                                existing.sample_count.saturating_add(allele.sample_count);
                            existing.sample_observations.extend(allele.sample_observations);
                            // Merge originals from parallel reduce
                            for orig in allele.originals {
                                if !existing.originals.contains(&orig) {
                                    existing.originals.push(orig);
                                }
                            }
                        }
                        None => {
                            map1.insert(key, allele);
                        }
                    }
                }
                map1
            },
        );

    // Sort for deterministic output - HashMap iteration order is random
    let mut result: Vec<_> = minimized_map.into_values().collect();
    result.par_sort_by(|a, b| {
        a.range.chrom_id
            .cmp(&b.range.chrom_id)
            .then(a.range.start.cmp(&b.range.start))
            .then(a.range.end.cmp(&b.range.end))
            .then(a.sequence.cmp(&b.sequence))
    });
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_minimize_snp_no_padding() {
        // Simple SNP: REF=A, ALT=G (already minimal)
        let min = minimize_allele(b"A", b"G", 100);
        assert_eq!(min.start, 100);
        assert_eq!(min.end, 101);
        assert_eq!(min.ref_seq, b"A");
        assert_eq!(min.alt_seq, b"G");
        assert!(min.is_snp());
    }

    #[test]
    fn test_minimize_padded_snp() {
        // Padded SNP: POS=100, REF=ACGT, ALT=ACGA -> POS=103, REF=T, ALT=A
        let min = minimize_allele(b"ACGT", b"ACGA", 100);
        assert_eq!(min.start, 103);
        assert_eq!(min.end, 104);
        assert_eq!(min.ref_seq, b"T");
        assert_eq!(min.alt_seq, b"A");
        assert!(min.is_snp());
    }

    #[test]
    fn test_minimize_deletion() {
        // Deletion: POS=100, REF=ACG, ALT=A (already left-aligned)
        let min = minimize_allele(b"ACG", b"A", 100);
        assert_eq!(min.start, 100);
        assert_eq!(min.end, 103);
        assert_eq!(min.ref_seq, b"ACG");
        assert_eq!(min.alt_seq, b"A");
        assert!(min.is_deletion());
    }

    #[test]
    fn test_minimize_insertion() {
        // Insertion: POS=100, REF=A, ALT=ACGT (already left-aligned)
        let min = minimize_allele(b"A", b"ACGT", 100);
        assert_eq!(min.start, 100);
        assert_eq!(min.end, 101);
        assert_eq!(min.ref_seq, b"A");
        assert_eq!(min.alt_seq, b"ACGT");
        assert!(min.is_insertion());
    }

    #[test]
    fn test_minimize_suffix_trim() {
        // Input: POS=100, REF=ACGTAA, ALT=AGTAA
        // Common suffix from right: "GTAA" (4 chars match)
        // After right-trim (4): REF=AC, ALT=A
        // Left-trim: max_left_trim = min(2,1)-1 = 0 (need 1 base in ALT)
        // Result: start=100, REF=AC, ALT=A
        let min = minimize_allele(b"ACGTAA", b"AGTAA", 100);
        assert_eq!(min.start, 100);
        assert_eq!(min.ref_seq, b"AC");
        assert_eq!(min.alt_seq, b"A");
    }

    #[test]
    fn test_minimize_complex_indel() {
        // Input: POS=100, REF=ACGTACGT, ALT=ACGACGT
        // This is a 1bp deletion in the middle
        // Right-trim: compare from end
        //   REF[7]=T, ALT[6]=T (match)
        //   REF[6]=G, ALT[5]=G (match)
        //   REF[5]=C, ALT[4]=C (match)
        //   REF[4]=A, ALT[3]=A (match)
        //   REF[3]=T, ALT[2]=G (no match, stop)
        // Right-trim 4: REF=ACGT, ALT=ACG
        // Left-trim: max = min(4,3)-1 = 2
        //   A=A (match), C=C (match), stop at max
        // Left-trim 2: REF=GT, ALT=G
        // Result: start=102, REF=GT, ALT=G
        let min = minimize_allele(b"ACGTACGT", b"ACGACGT", 100);
        assert_eq!(min.start, 102);
        assert_eq!(min.ref_seq, b"GT");
        assert_eq!(min.alt_seq, b"G");
    }

    #[test]
    fn test_minimize_empty_unchanged() {
        // Empty ref (shouldn't happen in practice)
        let min = minimize_allele(b"", b"A", 100);
        assert_eq!(min.ref_seq, b"");
        assert_eq!(min.alt_seq, b"A");

        // Empty alt (shouldn't happen in practice)
        let min = minimize_allele(b"A", b"", 100);
        assert_eq!(min.ref_seq, b"A");
        assert_eq!(min.alt_seq, b"");
    }

    #[test]
    fn test_is_minimal() {
        assert!(is_minimal(b"A", b"G")); // Different first and last
        assert!(is_minimal(b"AC", b"GT")); // Different first base
        assert!(!is_minimal(b"AC", b"AT")); // Same first base, different last
        assert!(!is_minimal(b"ACT", b"AGT")); // Same first and last, can trim
    }

    #[test]
    fn test_minimize_preserves_left_alignment() {
        // GATK-style left-aligned deletion
        // Original: chr1:100 REF=ATATATAT ALT=ATAT
        // Should stay left-aligned, not become chr1:104 REF=ATAT ALT=empty
        let min = minimize_allele(b"ATATATAT", b"ATAT", 100);

        // After right-trim: "ATAT" matches -> REF=ATAT, ALT=empty
        // But we need 1 base, so right-trim only 3 -> REF=ATATA, ALT=A
        // Then left-trim "A" -> REF=TATA, ALT=empty, need 1 base
        // So left-trim 0 -> REF=ATATA, ALT=A

        // Actually the logic keeps at least 1 base, so:
        // Right-trim max = min(8,4) - 1 = 3
        // "TAT" at end matches -> right-trim 3 -> REF=ATATA, ALT=A
        // Left-trim max = min(5,1) - 1 = 0
        // No left-trim possible
        assert_eq!(min.start, 100);
        assert_eq!(min.ref_seq, b"ATATA");
        assert_eq!(min.alt_seq, b"A");
    }

    #[test]
    fn test_minimize_merged_alleles_with_remerge() {
        use crate::allele_map::{MergedAllele, OriginalAlleleForm};
        use glnexus_core::types::{GenomicRange, TopAQ, ZygosityGQ};

        // Two alleles that should minimize to the same representation
        let allele1 = MergedAllele {
            range: GenomicRange::new(1, 100, 104),
            sequence: b"ACGA".to_vec(),  // POS=100, ALT=ACGA
            ref_seq: b"ACGT".to_vec(),   // REF=ACGT
            is_ref: false,
            top_aq: {
                let mut aq = TopAQ::new();
                aq.add(50);
                aq
            },
            zygosity_gq: ZygosityGQ::new(),
            all_filtered: false,
            sample_count: 5,
            sample_observations: Vec::new(),
            originals: vec![OriginalAlleleForm::new(100, 104, b"ACGA".to_vec())],
        };

        let allele2 = MergedAllele {
            range: GenomicRange::new(1, 103, 104),
            sequence: b"A".to_vec(),     // POS=103, ALT=A
            ref_seq: b"T".to_vec(),      // REF=T
            is_ref: false,
            top_aq: {
                let mut aq = TopAQ::new();
                aq.add(40);
                aq
            },
            zygosity_gq: ZygosityGQ::new(),
            all_filtered: false,
            sample_count: 3,
            sample_observations: Vec::new(),
            originals: vec![OriginalAlleleForm::new(103, 104, b"A".to_vec())],
        };

        let result = minimize_merged_alleles(vec![allele1, allele2]);

        // Should merge to single allele: POS=103, REF=T, ALT=A
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].range.start, 103);
        assert_eq!(result[0].ref_seq, b"T");
        assert_eq!(result[0].sequence, b"A");
        // Statistics should be merged
        assert_eq!(result[0].sample_count, 8); // 5 + 3
        // Originals should preserve BOTH forms (CLI compatibility)
        assert_eq!(result[0].originals.len(), 2);
        assert!(result[0].originals.contains(&OriginalAlleleForm::new(100, 104, b"ACGA".to_vec())));
        assert!(result[0].originals.contains(&OriginalAlleleForm::new(103, 104, b"A".to_vec())));
    }
}
