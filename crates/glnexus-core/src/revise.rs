//! PL-based genotype revision for lost alleles.
//!
//! Ports GLnexus's `revise_genotypes()` Bayesian revision for the lost-allele
//! cases (a sample's variant overlaps a unified site but doesn't match its ALT).

use crate::types::{diploid, gt};

// C++ diploid.cc:108,121 compute gll = PL / (-10 * LOG10_E), LOG10_E = log10(e). We match
// the DIVISION (not -PL*ln10/10) bit-for-bit so revise MAP ties resolve identically to C++
// (dig-48 FP tie-break). std::f64::consts::LOG10_E == C++ log10(exp(1.0)) bit-for-bit, so
// 40.0 / NEG_TEN_LOG10_E == ln(1e-4) == -9.210340371976182 exactly.
const NEG_TEN_LOG10_E: f64 = -10.0 * std::f64::consts::LOG10_E;

/// Revise a genotype with lost alleles using Bayesian inference.
///
/// This implements GLnexus's `revise_genotypes()` for lost allele cases:
/// - Genotypes containing the lost allele get a prior penalty of ln(lost_allele_frequency)
/// - If MAP genotype is 0/0, revise to 0/0 (the lost allele evidence was weak)
/// - Otherwise the call is kept, but its GQ is still recomputed, as C++ writes it back
///   either way (genotyper.cc:248-251)
///
/// This is critical for cases where a sample has a variant at a different position
/// (e.g., a deletion) that overlaps the unified site but doesn't match its ALT.
/// If the variant's evidence is weak (low PL difference), the sample should be
/// called as hom-ref for this unified site.
///
/// # Arguments
/// * `pl` - PL values [hom_ref, het, hom_alt] for biallelic
/// * `min_assumed_frequency` - Minimum allele frequency for prior (typically 0.0001)
/// * `lost_allele_frequency` - Frequency of lost alleles at this site (typically 0)
///
/// # Returns
/// * `Some((rounds_to_hom_ref, gq))`: whether the MAP genotype is 0/0, and the revised GQ
/// * `None` if `pl` has fewer than 3 values
#[inline]
pub fn revise_lost_allele_genotype(
    pl: &[i32],
    min_assumed_frequency: f64,
    lost_allele_frequency: f64,
) -> Option<(bool, u8)> {
    // Need at least 3 PL values for biallelic
    if pl.len() < 3 {
        return None;
    }

    // Lost allele prior = ln(max(lost_allele_frequency, min_assumed_frequency)). C++
    // genotyper.cc:154 stores this in a `float`, so we round through f32 to match bit-for-bit.
    let lost_prior = (lost_allele_frequency
        .max(min_assumed_frequency)
        .ln() as f32) as f64;

    // Compute posteriors (gll = PL / NEG_TEN_LOG10_E, the C++ diploid.cc:121 DIVISION):
    // GT 0 (0/0): prior = 0.0 (no lost allele)
    // GT 1 (0/1): prior = lost_prior (allele 1 is lost)
    // GT 2 (1/1): prior = lost_prior (allele 1 is lost)
    let post_0 = (pl[0] as f64) / NEG_TEN_LOG10_E;               // 0/0
    let post_1 = (pl[1] as f64) / NEG_TEN_LOG10_E + lost_prior;  // 0/1 with prior penalty
    let post_2 = (pl[2] as f64) / NEG_TEN_LOG10_E + lost_prior;  // 1/1 with prior penalty

    // Find MAP and second-best genotype
    let (map_gt, map_ll, silver_ll) = if post_0 >= post_1 && post_0 >= post_2 {
        // 0/0 is best
        let silver = if post_1 >= post_2 { post_1 } else { post_2 };
        (0, post_0, silver)
    } else if post_1 >= post_0 && post_1 >= post_2 {
        // 0/1 is best
        let silver = if post_0 >= post_2 { post_0 } else { post_2 };
        (1, post_1, silver)
    } else {
        // 1/1 is best
        let silver = if post_0 >= post_1 { post_0 } else { post_1 };
        (2, post_2, silver)
    };

    // Recalculate GQ from revised posteriors. Unlike hom-alt revision, a lost allele may
    // round 0/1 -> 0/0.
    let gq_raw = 10.0 * (map_ll - silver_ll) / std::f64::consts::LN_10;
    let gq = (gq_raw.round() as i32).clamp(0, 99) as u8;

    Some((map_gt == 0, gq))
}

/// Full multiallelic genotype revision for lost alleles.
///
/// Matches C++ `revise_genotypes()` in genotyper.cc:100-225.
/// Uses the full PL array and per-allele mapping to find the MAP genotype
/// across ALL genotype combinations, not just biallelic.
///
/// This is critical when the input record has >2 alleles (e.g., REF + deletion + * + <NON_REF>).
/// The biallelic revision uses PL for allele 1 only, but the sample's GT may call allele 2.
/// The full revision correctly considers PL for all allele combinations.
///
/// # Returns
/// * `Some((gt, record_gt, gq))` - revised GT in unified allele space; the same
///   genotype's allele pair in INPUT (record) allele space (the C++ `rp->gt`-after-
///   revise equivalent the multi-record overlap loop reads); and GQ
/// * `None` - if revision can't be performed (missing data)
#[inline]
pub fn revise_lost_allele_full_pl(
    pl_full: &[i32],
    allele_mapping: &[i32],
    min_assumed_frequency: f64,
    lost_allele_frequency: f64,
    unified_allele_frequencies: &[f64],
    is_monoallelic: bool,
    is_hom_alt: bool,
) -> Option<(u16, (u8, u8), u8)> {
    let n_alleles = allele_mapping.len();
    if n_alleles < 2 {
        return None;
    }

    let n_genotypes = diploid::num_genotypes(n_alleles);
    if pl_full.len() < n_genotypes {
        return None;
    }

    // Build log priors matching C++ genotyper.cc:157-175. The lost prior is a `float` in C++
    // (genotyper.cc:154), so we round through f32 to match bit-for-bit.
    let lost_log_prior = (lost_allele_frequency
        .max(min_assumed_frequency)
        .ln() as f32) as f64;

    // Find MAP and silver genotype across all combinations
    let mut map_ll = f64::NEG_INFINITY;
    let mut silver_ll = f64::NEG_INFINITY;
    let mut map_gt: i32 = -1;
    let mut silver_gt: i32 = -1;

    for (g, &pl_value) in pl_full.iter().enumerate().take(n_genotypes) {
        let (a, b) = diploid::gt_alleles(g);
        if a >= n_alleles || b >= n_alleles {
            continue;
        }

        let gll = (pl_value as f64) / NEG_TEN_LOG10_E;

        // Build gt_log_prior per C++ genotyper.cc:159-165
        let gt_prior = if allele_mapping[a] == -1 || allele_mapping[b] == -1 {
            // Any unmapped allele → lost allele prior (unless monoallelic)
            if !is_monoallelic { lost_log_prior } else { 0.0 }
        } else if a > 0 && a == b {
            // Hom-alt with both alleles mapped → allele frequency prior
            let unified_idx = allele_mapping[a] as usize;
            if unified_idx > 0 {
                unified_allele_frequencies
                    .get(unified_idx - 1)
                    .copied()
                    .unwrap_or(min_assumed_frequency)
                    .max(min_assumed_frequency)
                    .ln()
            } else {
                0.0
            }
        } else {
            0.0
        };

        let posterior = gll + gt_prior;

        if posterior > map_ll {
            silver_ll = map_ll;
            silver_gt = map_gt;
            map_ll = posterior;
            map_gt = g as i32;
        } else if posterior > silver_ll {
            silver_ll = posterior;
            silver_gt = g as i32;
        }
    }

    if map_gt < 0 || silver_gt < 0 {
        return None;
    }

    // Hom-alt protection: prevent 1/1 → 0/0 (C++ genotyper.cc:203-206)
    let final_gt = if is_hom_alt && map_gt == 0 {
        silver_gt
    } else {
        map_gt
    };

    if final_gt < 0 {
        return None;
    }

    // Convert MAP genotype index to allele pair (in INPUT allele space)
    let (a1, a2) = diploid::gt_alleles(final_gt as usize);

    // Map through allele_mapping to unified allele space
    let map_to_unified = |a: usize| -> u8 {
        if a < n_alleles && allele_mapping[a] >= 0 {
            allele_mapping[a] as u8
        } else {
            0xFF // missing/lost
        }
    };

    let revised_gt = gt::pack(map_to_unified(a1), map_to_unified(a2));

    // Recalculate GQ
    let gq_raw = 10.0 * (map_ll - silver_ll) / std::f64::consts::LN_10;
    let gq = (gq_raw.round() as i32).clamp(0, 99) as u8;

    Some((revised_gt, (a1 as u8, a2 as u8), gq))
}

/// Result of genotype revision
pub struct RevisionResult {
    /// Revised packed genotype
    pub gt: u16,
    /// Revised GQ (Phred-scaled)
    pub gq: u8,
}

/// Revise a hom-alt genotype using Bayesian inference with population frequency priors.
///
/// This implements GLnexus's `revise_genotypes()` algorithm:
/// 1. Convert PL to log likelihoods
/// 2. Add log priors (penalize hom-alt by allele frequency)
/// 3. Find MAP genotype and second-best
/// 4. Prevent 1/1 → 0/0 revision (use second-best instead)
/// 5. Recompute GQ from revised posteriors
///
/// IMPORTANT: Caller must verify genotype is hom-alt before calling.
/// Returns None if revision cannot be performed (insufficient PL data, etc.)
#[inline]
pub fn revise_genotype(
    _original_gt: u16,  // Kept for API consistency, caller already verified hom-alt
    pl: &[i32],
    allele_frequencies: &[f64],
    min_assumed_frequency: f64,
    n_alleles: usize,
) -> Option<RevisionResult> {
    // Need at least 2 alleles (ref + 1 alt) and valid PL
    if n_alleles < 2 {
        return None;
    }

    // Fast path for biallelic sites (95%+ of all sites)
    // Avoids vector allocation and dynamic index calculations
    if n_alleles == 2 {
        return revise_genotype_biallelic(pl, allele_frequencies, min_assumed_frequency);
    }

    // General path for multiallelic sites
    revise_genotype_multiallelic(pl, allele_frequencies, min_assumed_frequency, n_alleles)
}

/// Fast path for biallelic sites - no allocations, direct computation
/// Genotypes: 0/0 (idx 0), 0/1 (idx 1), 1/1 (idx 2)
#[inline]
pub fn revise_genotype_biallelic(
    pl: &[i32],
    allele_frequencies: &[f64],
    min_assumed_frequency: f64,
) -> Option<RevisionResult> {
    // Need exactly 3 PL values for biallelic
    if pl.len() < 3 {
        return None;
    }

    // Get allele frequency for ALT (index 0 in frequencies array). C++ keeps the hom-alt/af
    // prior a `double` (genotyper.cc:164), so no f32 rounding here.
    let freq = allele_frequencies
        .first()
        .copied()
        .unwrap_or(min_assumed_frequency)
        .max(min_assumed_frequency);
    let hom_alt_prior = freq.ln();

    // Compute posteriors directly (gll = PL / NEG_TEN_LOG10_E, the C++ diploid.cc:121 DIVISION)
    // GT 0 (0/0): prior = 0.0
    // GT 1 (0/1): prior = 0.0
    // GT 2 (1/1): prior = ln(freq)
    let post_0 = (pl[0] as f64) / NEG_TEN_LOG10_E;           // 0/0
    let post_1 = (pl[1] as f64) / NEG_TEN_LOG10_E;           // 0/1
    let post_2 = (pl[2] as f64) / NEG_TEN_LOG10_E + hom_alt_prior; // 1/1 with prior penalty

    // Find MAP and second-best genotype
    // We need to track: map_gt, map_ll, silver_gt, silver_ll
    let (map_gt, map_ll, silver_gt, silver_ll) = if post_0 >= post_1 && post_0 >= post_2 {
        // 0/0 is best
        if post_1 >= post_2 {
            (0, post_0, 1, post_1)
        } else {
            (0, post_0, 2, post_2)
        }
    } else if post_1 >= post_0 && post_1 >= post_2 {
        // 0/1 is best
        if post_0 >= post_2 {
            (1, post_1, 0, post_0)
        } else {
            (1, post_1, 2, post_2)
        }
    } else {
        // 1/1 is best
        if post_0 >= post_1 {
            (2, post_2, 0, post_0)
        } else {
            (2, post_2, 1, post_1)
        }
    };

    // Prevent revision of hom-alt to hom-ref (1/1 → 0/0)
    // Use second-best genotype instead
    let final_gt = if map_gt == 0 { silver_gt } else { map_gt };

    // Convert genotype index to packed format
    // 0 -> 0/0, 1 -> 0/1, 2 -> 1/1
    let revised_gt = match final_gt {
        0 => gt::HOM_REF,
        1 => gt::het(1),
        2 => gt::hom_alt(1),
        // Unreachable: final_gt is one of {0,1,2} above. Fall back to hom-ref
        // (the source `unreachable!()` would panic; core stays panic-free).
        _ => gt::HOM_REF,
    };

    // Recalculate GQ from revised posteriors
    let gq_raw = 10.0 * (map_ll - silver_ll) / std::f64::consts::LN_10;
    let gq = (gq_raw.round() as i32).clamp(0, 99) as u8;

    Some(RevisionResult { gt: revised_gt, gq })
}

/// General path for multiallelic sites
#[inline]
pub fn revise_genotype_multiallelic(
    pl: &[i32],
    allele_frequencies: &[f64],
    min_assumed_frequency: f64,
    n_alleles: usize,
) -> Option<RevisionResult> {
    let n_genotypes = diploid::num_genotypes(n_alleles);
    if pl.len() < n_genotypes {
        return None;
    }

    // Build log priors for each genotype
    // - Flat (0.0) for hom-ref and het
    // - log(allele_frequency) for hom-alt
    let mut gt_log_prior = vec![0.0f64; n_genotypes];

    for (g, prior) in gt_log_prior.iter_mut().enumerate().take(n_genotypes) {
        let (a, b) = diploid::gt_alleles(g);
        // Check if hom-alt (both alleles same, both > 0)
        if a > 0 && a == b {
            // a is 1-indexed ALT allele, frequencies are 0-indexed
            let freq = allele_frequencies
                .get(a - 1)
                .copied()
                .unwrap_or(min_assumed_frequency);
            *prior = freq.max(min_assumed_frequency).ln();
        }
    }

    let mut map_ll = f64::NEG_INFINITY;
    let mut silver_ll = f64::NEG_INFINITY;
    let mut map_gt: i32 = -1;
    let mut silver_gt: i32 = -1;

    for g in 0..n_genotypes {
        let pl_val = pl[g];
        // Convert PL to log likelihood (gll = PL / NEG_TEN_LOG10_E, the C++ diploid.cc:121
        // DIVISION) and add the log prior
        let log_likelihood = (pl_val as f64) / NEG_TEN_LOG10_E;
        let posterior = log_likelihood + gt_log_prior[g];

        if posterior > map_ll {
            silver_ll = map_ll;
            silver_gt = map_gt;
            map_ll = posterior;
            map_gt = g as i32;
        } else if posterior > silver_ll {
            silver_ll = posterior;
            silver_gt = g as i32;
        }
    }

    if map_gt < 0 || silver_gt < 0 {
        return None;
    }

    // Prevent revision of hom-alt to hom-ref (1/1 → 0/0)
    // Use second-best genotype instead (caller guarantees this was hom-alt)
    let final_gt = if map_gt == 0 {
        silver_gt as usize
    } else {
        map_gt as usize
    };

    // Convert genotype index back to alleles
    let (a1, a2) = diploid::gt_alleles(final_gt);
    let revised_gt = gt::pack(a1 as u8, a2 as u8);

    // Recalculate GQ from revised posteriors
    // GQ = Phred-scaled probability that call is wrong
    // GQ = 10 * (map_ll - silver_ll) / ln(10)
    let gq_raw = 10.0 * (map_ll - silver_ll) / std::f64::consts::LN_10;
    let gq = (gq_raw.round() as i32).clamp(0, 99) as u8;

    Some(RevisionResult { gt: revised_gt, gq })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_revise_lost_allele_genotype_rounds_low_conf_het_to_homref() {
        // small pl_hom_ref -> MAP is 0/0 -> revise to HOM_REF; GQ = 40 (the lost prior) - 12
        assert_eq!(revise_lost_allele_genotype(&[12, 0, 40], 1e-4, 0.0), Some((true, 28)));
    }

    #[test]
    fn test_revise_lost_allele_genotype_keeps_high_conf_het_with_revised_gq() {
        // large pl_hom_ref -> MAP stays 0/1, but C++ still rewrites GQ (genotyper.cc:248-251)
        assert_eq!(revise_lost_allele_genotype(&[135, 0, 200], 1e-4, 0.0), Some((false, 95)));
    }

    #[test]
    fn revise_lost_allele_full_pl_returns_record_allele_map() {
        // 3 record alleles: REF(0), `*`(1, LOST: allele_mapping[1]=-1), A(2 -> unified 1).
        // PL (6 genotypes, order 0/0,0/1,1/1,0/2,1/2,2/2): the called 1/2 = 0, REF/A 0/2 = 5.
        // laf=0.0 -> max(.,1e-4) -> strong lost penalty -> MAP rounds the `*` away to 0/2.
        let pl_full = [20, 30, 99, 5, 0, 40];
        let allele_mapping = [0, -1, 1];
        let af = [0.0];
        let (unified_gt, record_gt, _gq) =
            revise_lost_allele_full_pl(&pl_full, &allele_mapping, 1e-4, 0.0, &af, false, false)
                .expect("revise should fire");
        // Record-allele MAP pair is REF/A = (0,2) — the `*` (record-allele 1) was rounded away.
        assert_eq!(record_gt, (0u8, 2u8), "record-allele MAP pair");
        // Unified GT maps A(record 2) -> unified 1: 0/1.
        assert_eq!(unified_gt, gt::pack(0, 1), "unified gt");
    }

    #[test]
    fn test_revise_genotype_caller_checks_hom_alt() {
        // The caller is responsible for checking is_hom_alt() before calling
        // revise_genotype(). This test verifies the fast-path check works.
        let het_gt = gt::het(1); // 0/1
        assert!(!gt::is_hom_alt(het_gt), "het should not be hom-alt");

        let hom_ref_gt = gt::HOM_REF; // 0/0
        assert!(!gt::is_hom_alt(hom_ref_gt), "hom-ref should not be hom-alt");

        let hom_alt_gt = gt::hom_alt(1); // 1/1
        assert!(gt::is_hom_alt(hom_alt_gt), "1/1 should be hom-alt");

        let hom_alt_2 = gt::hom_alt(2); // 2/2
        assert!(gt::is_hom_alt(hom_alt_2), "2/2 should be hom-alt");
    }

    #[test]
    fn test_revise_genotype_hom_alt_revision() {
        // Hom-alt with low frequency should get revised to het
        let hom_alt_gt = gt::hom_alt(1); // 1/1
        // PL values: 0/0=100, 0/1=10, 1/1=0 (hom-alt is original best)
        // With low allele frequency, prior penalizes hom-alt
        let pl = vec![100, 10, 0];
        let freqs = vec![0.001]; // 0.1% allele frequency

        let result = revise_genotype(hom_alt_gt, &pl, &freqs, 0.0001, 2);
        assert!(result.is_some());
        let revised = result.expect("revision produced a result");
        // Should revise to 0/1 (het) since hom-alt prior is penalized
        let (a1, a2) = gt::unpack(revised.gt);
        assert!(a1 != a2, "Expected het genotype, got {}/{}", a1, a2);
    }

    #[test]
    fn test_revise_genotype_strong_evidence_keeps_hom_alt() {
        // Hom-alt with strong evidence should NOT be revised
        let hom_alt_gt = gt::hom_alt(1); // 1/1
        // PL values: 0/0=200, 0/1=100, 1/1=0 (very strong evidence for hom-alt)
        let pl = vec![200, 100, 0];
        let freqs = vec![0.01]; // 1% allele frequency

        let result = revise_genotype(hom_alt_gt, &pl, &freqs, 0.0001, 2);
        // With strong evidence, even with frequency penalty, hom-alt should remain
        if let Some(revised) = result {
            let (a1, a2) = gt::unpack(revised.gt);
            assert_eq!((a1, a2), (1, 1), "Expected 1/1 to remain with strong evidence");
        }
    }

    #[test]
    fn test_revise_genotype_prevents_hom_ref() {
        // Even if hom-ref becomes MAP, should fall back to second-best (het)
        let hom_alt_gt = gt::hom_alt(1); // 1/1
        // PL values designed so that with frequency penalty, hom-ref might win
        // 0/0=5, 0/1=10, 1/1=0
        let pl = vec![5, 10, 0];
        let freqs = vec![0.0001]; // Very rare allele

        let result = revise_genotype(hom_alt_gt, &pl, &freqs, 0.0001, 2);
        if let Some(revised) = result {
            let (a1, a2) = gt::unpack(revised.gt);
            // Should NOT be 0/0 even if it becomes MAP
            assert!(!(a1 == 0 && a2 == 0), "Should not revise to 0/0");
        }
    }

    #[test]
    fn test_biallelic_fast_path_matches_multiallelic() {
        // Verify the biallelic fast path produces identical results to multiallelic path
        let test_cases = vec![
            // (PL, freqs, min_freq) - various scenarios
            (vec![100, 10, 0], vec![0.001], 0.0001),   // Low freq, should revise to het
            (vec![200, 100, 0], vec![0.01], 0.0001),   // Strong evidence, keep hom-alt
            (vec![5, 10, 0], vec![0.0001], 0.0001),    // Very rare, hom-ref becomes MAP
            (vec![0, 50, 100], vec![0.1], 0.0001),     // Hom-ref is best
            (vec![50, 0, 50], vec![0.05], 0.0001),     // Het is best
            (vec![100, 100, 0], vec![0.001], 0.0001),  // Both ref/het tied, hom-alt wins
            (vec![0, 0, 0], vec![0.5], 0.0001),        // All equal PL
        ];

        for (pl, freqs, min_freq) in test_cases {
            let biallelic = revise_genotype_biallelic(&pl, &freqs, min_freq);
            let multiallelic = revise_genotype_multiallelic(&pl, &freqs, min_freq, 2);

            match (biallelic, multiallelic) {
                (Some(bi), Some(multi)) => {
                    assert_eq!(bi.gt, multi.gt,
                        "GT mismatch for PL={:?}, freqs={:?}: biallelic={}, multiallelic={}",
                        pl, freqs, bi.gt, multi.gt);
                    assert_eq!(bi.gq, multi.gq,
                        "GQ mismatch for PL={:?}, freqs={:?}: biallelic={}, multiallelic={}",
                        pl, freqs, bi.gq, multi.gq);
                }
                (None, None) => {} // Both returned None, OK
                _ => panic!("Mismatch in Some/None for PL={:?}, freqs={:?}", pl, freqs),
            }
        }
    }

    #[test]
    fn revise_lost_allele_full_pl_rounds_pl40_tie_to_homref() {
        // dig-48: a het lost record with PL(0/0)=40 EXACTLY and laf at the 1e-4 floor is an
        // EXACT revise tie (gll(0/0) == ln(1e-4)). C++ rounds it to 0/0 (diploid.cc:121 gll
        // DIVISION lands on ln(1e-4); genotyper.cc:154 float prior). Before the FP fix Rust's
        // gll = -PL*(LN_10/10) is 2 ULPs more negative -> posterior(0/1) > posterior(0/0) by
        // 1.78e-15 -> MAP 0/1 -> pack(0,0xFF). Ground truth sample 3123 @ 199789.
        let pl_full = [40, 0, 38, 43, 42, 85];
        let allele_mapping = [0, -1, -1]; // REF -> 0; deletion + NON_REF both LOST
        let af = [0.0036];
        let (unified_gt, _record_gt, _gq) =
            revise_lost_allele_full_pl(&pl_full, &allele_mapping, 1e-4, 0.0, &af, false, false)
                .expect("revise should fire");
        assert_eq!(unified_gt, gt::HOM_REF, "PL(0/0)=40 exact tie must round to 0/0");
    }

    #[test]
    fn neg_ten_log10e_gll_lands_on_lost_prior() {
        // The C++ DIVISION (diploid.cc:121) makes gll(PL=40) land EXACTLY on ln(1e-4) -- that
        // exact equality is why the tie resolves to 0/0 (genotype 0 seen first). The old
        // -PL*(LN_10/10) multiplication misses it by 2 ULPs.
        assert_eq!(NEG_TEN_LOG10_E, -10.0 * std::f64::consts::LOG10_E);
        assert_eq!(40.0 / NEG_TEN_LOG10_E, (1e-4_f64).ln(),
            "division gll(PL=40) must equal ln(1e-4) bit-for-bit");
    }

    #[test]
    fn revise_lost_allele_full_pl_non_tie_margins_unchanged() {
        // Guard (passes before AND after the fix): clear-margin cases are unaffected by the
        // 2-ULP gll shift. PL(0/0)=39 -> gll -8.98 > prior -> rounds to 0/0; PL(0/0)=41 -> gll
        // -9.44 < prior -> keeps the lost het.
        let map = [0, -1, -1];
        let af = [0.0036];
        let round = revise_lost_allele_full_pl(&[39, 0, 38, 43, 42, 85], &map, 1e-4, 0.0, &af, false, false)
            .expect("revise fires").0;
        assert_eq!(round, gt::HOM_REF, "PL(0/0)=39 clear round -> 0/0");
        let keep = revise_lost_allele_full_pl(&[41, 0, 38, 43, 42, 85], &map, 1e-4, 0.0, &af, false, false)
            .expect("revise fires").0;
        assert_ne!(keep, gt::HOM_REF, "PL(0/0)=41 clear keep -> lost het, not 0/0");
    }
}
