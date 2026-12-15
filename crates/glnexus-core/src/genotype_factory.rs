//! Genotype construction utilities and builder pattern.
//!
//! This module provides centralized genotype construction logic to eliminate
//! duplicate code paths across the codebase.
//!
//! ## Key Components
//!
//! - `normalize_diploid_alleles()` - Normalize allele slots for consistent ordering
//! - `gt_from_zygosity()` - Convert zygosity value to GT vector
//! - `GenotypeBuilder` - Builder pattern for `SampleGenotype`
//!
//! ## Usage
//!
//! ```ignore
//! use glnexus_core::genotype_factory::{GenotypeBuilder, gt_from_zygosity};
//!
//! // Build a genotype from zygosity
//! let gt = gt_from_zygosity(1, 1); // Het: 0/1
//!
//! // Use builder for complex construction
//! let genotype = GenotypeBuilder::new(sample_id)
//!     .gt(gt)
//!     .dp(30)
//!     .gq(45)
//!     .build();
//! ```

use std::sync::Arc;

use crate::types::SampleGenotype;

/// Normalize diploid allele slots to ensure consistent ordering.
///
/// This matches C++ GLnexus behavior where allele slots are ordered
/// such that `slot[0] <= slot[1]` using `Option<usize>` natural ordering
/// where `None < Some(0) < Some(1) < ...`.
///
/// # Arguments
/// * `gt` - Mutable reference to genotype allele vector
///
/// # Example
/// ```ignore
/// let mut gt = vec![Some(1), Some(0)]; // 1/0
/// normalize_diploid_alleles(&mut gt);
/// assert_eq!(gt, vec![Some(0), Some(1)]); // 0/1 (normalized)
/// ```
#[inline]
pub fn normalize_diploid_alleles(gt: &mut [Option<usize>]) {
    if gt.len() >= 2 && gt[0] > gt[1] {
        gt.swap(0, 1);
    }
}

/// Convert zygosity value to genotype allele indices.
///
/// Maps:
/// - zygosity=2 → [Some(allele_idx), Some(allele_idx)] (Hom-alt)
/// - zygosity=1 → [Some(0), Some(allele_idx)] (Het with REF)
/// - zygosity=0 or other → [None, None] (No-call)
///
/// # Arguments
/// * `zygosity` - Zygosity value (1=het, 2=hom-alt, other=no-call)
/// * `allele_idx` - The ALT allele index (typically 1 for monoallelic sites)
///
/// # Returns
/// Diploid genotype vector
#[inline]
pub fn gt_from_zygosity(zygosity: u8, allele_idx: usize) -> [Option<usize>; 2] {
    match zygosity {
        2 => [Some(allele_idx), Some(allele_idx)], // Hom-alt: allele_idx/allele_idx
        1 => [Some(0), Some(allele_idx)],          // Het: 0/allele_idx (already normalized)
        _ => [None, None],                         // Unknown/missing
    }
}

/// Builder for `SampleGenotype` with fluent API.
///
/// Provides a centralized, ergonomic way to construct genotypes
/// with default values and optional field setting.
///
/// # Example
/// ```ignore
/// let genotype = GenotypeBuilder::new(sample_id.clone())
///     .gt([Some(0), Some(1)])
///     .dp(30)
///     .gq(45)
///     .pl(Some(vec![0, 30, 90]))
///     .build();
/// ```
pub struct GenotypeBuilder {
    sample_id: Arc<str>,
    gt: [Option<usize>; 2],
    dp: Option<u32>,
    gq: Option<u32>,
    pl: Option<Vec<i32>>,
    ad: Option<Vec<u32>>,
    rnc: [char; 2],
    normalize: bool,
}

impl GenotypeBuilder {
    /// Create a new builder with default values.
    ///
    /// Defaults:
    /// - gt: [None, None] (no-call)
    /// - dp, gq, pl, ad: None
    /// - rnc: ['.', '.']
    /// - normalize: true (will normalize allele order on build)
    pub fn new(sample_id: Arc<str>) -> Self {
        Self {
            sample_id,
            gt: [None, None],
            dp: None,
            gq: None,
            pl: None,
            ad: None,
            rnc: ['.', '.'],
            normalize: true,
        }
    }

    /// Set the genotype allele indices.
    #[inline]
    pub fn gt(mut self, gt: [Option<usize>; 2]) -> Self {
        self.gt = gt;
        self
    }

    /// Set genotype from zygosity value.
    ///
    /// Convenience method that converts zygosity to GT vector.
    #[inline]
    pub fn from_zygosity(mut self, zygosity: u8, allele_idx: usize) -> Self {
        self.gt = gt_from_zygosity(zygosity, allele_idx);
        self
    }

    /// Set read depth (DP).
    #[inline]
    pub fn dp(mut self, dp: u32) -> Self {
        self.dp = Some(dp);
        self
    }

    /// Set optional read depth (DP).
    #[inline]
    pub fn dp_opt(mut self, dp: Option<u32>) -> Self {
        self.dp = dp;
        self
    }

    /// Set genotype quality (GQ).
    #[inline]
    pub fn gq(mut self, gq: u32) -> Self {
        self.gq = Some(gq);
        self
    }

    /// Set Phred-scaled likelihoods (PL).
    #[inline]
    pub fn pl(mut self, pl: Option<Vec<i32>>) -> Self {
        self.pl = pl;
        self
    }

    /// Set allele depths (AD).
    #[inline]
    pub fn ad(mut self, ad: Option<Vec<u32>>) -> Self {
        self.ad = ad;
        self
    }

    /// Set reason for no-call codes (RNC).
    #[inline]
    pub fn rnc(mut self, rnc: [char; 2]) -> Self {
        self.rnc = rnc;
        self
    }

    /// Set RNC from a single code (applies to both alleles).
    #[inline]
    pub fn rnc_code(mut self, code: char) -> Self {
        self.rnc = [code, code];
        self
    }

    /// Disable automatic allele normalization on build.
    ///
    /// By default, the builder normalizes allele order (swaps if slot[0] > slot[1]).
    /// Call this to disable that behavior.
    #[inline]
    pub fn skip_normalize(mut self) -> Self {
        self.normalize = false;
        self
    }

    /// Build the `SampleGenotype`.
    ///
    /// If `normalize` is enabled (default), allele slots will be
    /// reordered to ensure `gt[0] <= gt[1]`.
    pub fn build(mut self) -> SampleGenotype {
        if self.normalize {
            normalize_diploid_alleles(&mut self.gt);
        }

        SampleGenotype {
            sample_id: self.sample_id,
            gt: self.gt,
            dp: self.dp,
            gq: self.gq,
            pl: self.pl,
            ad: self.ad,
            rnc: self.rnc,
            obs_range: None,
            pl_full: None,
            allele_mapping: None,
            pl_combined: None,
            sb_combined: None,
            ad_combined: None,
            force_half_call: false,
        }
    }
}

/// Create a homozygous reference genotype (0/0).
///
/// Convenience function for common case of hom-ref calls.
#[inline]
pub fn hom_ref(sample_id: Arc<str>, dp: Option<u32>, gq: Option<u32>) -> SampleGenotype {
    SampleGenotype {
        sample_id,
        gt: [Some(0), Some(0)],
        dp,
        gq,
        pl: None,
        ad: None,
        rnc: ['.', '.'],
        obs_range: None,
        pl_full: None,
        allele_mapping: None,
        pl_combined: None,
        sb_combined: None,
        ad_combined: None,
        force_half_call: false,
    }
}

/// Create a no-call genotype (./.).
///
/// Convenience function for missing/no-call genotypes.
#[inline]
pub fn no_call(sample_id: Arc<str>, rnc_code: char, dp: Option<u32>) -> SampleGenotype {
    SampleGenotype {
        sample_id,
        gt: [None, None],
        dp,
        gq: None,
        pl: None,
        ad: None,
        rnc: [rnc_code, rnc_code],
        obs_range: None,
        pl_full: None,
        allele_mapping: None,
        pl_combined: None,
        sb_combined: None,
        ad_combined: None,
        force_half_call: false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_normalize_diploid_alleles() {
        // Already normalized
        let mut gt = vec![Some(0), Some(1)];
        normalize_diploid_alleles(&mut gt);
        assert_eq!(gt, vec![Some(0), Some(1)]);

        // Needs swap
        let mut gt = vec![Some(1), Some(0)];
        normalize_diploid_alleles(&mut gt);
        assert_eq!(gt, vec![Some(0), Some(1)]);

        // With None (None < Some(_))
        let mut gt = vec![Some(0), None];
        normalize_diploid_alleles(&mut gt);
        assert_eq!(gt, vec![None, Some(0)]);

        // Both None (no swap needed)
        let mut gt = vec![None, None];
        normalize_diploid_alleles(&mut gt);
        assert_eq!(gt, vec![None, None]);

        // Higher alleles
        let mut gt = vec![Some(2), Some(1)];
        normalize_diploid_alleles(&mut gt);
        assert_eq!(gt, vec![Some(1), Some(2)]);
    }

    #[test]
    fn test_gt_from_zygosity() {
        assert_eq!(gt_from_zygosity(2, 1), [Some(1), Some(1)]); // Hom-alt
        assert_eq!(gt_from_zygosity(1, 1), [Some(0), Some(1)]); // Het
        assert_eq!(gt_from_zygosity(0, 1), [None, None]);       // No-call
        assert_eq!(gt_from_zygosity(1, 2), [Some(0), Some(2)]); // Het with ALT2
        assert_eq!(gt_from_zygosity(2, 2), [Some(2), Some(2)]); // Hom ALT2
    }

    #[test]
    fn test_genotype_builder_basic() {
        let sample_id: Arc<str> = Arc::from("sample1");

        let gt = GenotypeBuilder::new(sample_id.clone())
            .gt([Some(0), Some(1)])
            .dp(30)
            .gq(45)
            .build();

        assert_eq!(&*gt.sample_id, "sample1");
        assert_eq!(gt.gt, [Some(0), Some(1)]);
        assert_eq!(gt.dp, Some(30));
        assert_eq!(gt.gq, Some(45));
        assert_eq!(gt.rnc, ['.', '.']);
    }

    #[test]
    fn test_genotype_builder_normalization() {
        let sample_id: Arc<str> = Arc::from("sample1");

        // Should normalize 1/0 to 0/1
        let gt = GenotypeBuilder::new(sample_id.clone())
            .gt([Some(1), Some(0)])
            .build();
        assert_eq!(gt.gt, [Some(0), Some(1)]);

        // Skip normalization
        let gt = GenotypeBuilder::new(sample_id)
            .gt([Some(1), Some(0)])
            .skip_normalize()
            .build();
        assert_eq!(gt.gt, [Some(1), Some(0)]);
    }

    #[test]
    fn test_genotype_builder_from_zygosity() {
        let sample_id: Arc<str> = Arc::from("sample1");

        let gt = GenotypeBuilder::new(sample_id.clone())
            .from_zygosity(1, 1)
            .dp(25)
            .gq(30)
            .build();

        assert_eq!(gt.gt, [Some(0), Some(1)]);
        assert_eq!(gt.dp, Some(25));
        assert_eq!(gt.gq, Some(30));
    }

    #[test]
    fn test_hom_ref_helper() {
        let sample_id: Arc<str> = Arc::from("sample1");
        let gt = hom_ref(sample_id.clone(), Some(50), Some(99));

        assert_eq!(gt.gt, [Some(0), Some(0)]);
        assert_eq!(gt.dp, Some(50));
        assert_eq!(gt.gq, Some(99));
        assert_eq!(gt.rnc, ['.', '.']);
    }

    #[test]
    fn test_no_call_helper() {
        let sample_id: Arc<str> = Arc::from("sample1");
        let gt = no_call(sample_id.clone(), 'M', Some(10));

        assert_eq!(gt.gt, [None, None]);
        assert_eq!(gt.dp, Some(10));
        assert_eq!(gt.gq, None);
        assert_eq!(gt.rnc, ['M', 'M']);
    }
}
