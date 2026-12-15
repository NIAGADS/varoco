//! Genotyper configuration options

/// Configuration for genotype calling
#[derive(Debug, Clone)]
pub struct GenotyperConfig {
    /// Refine calls using population frequency priors
    ///
    /// When enabled, this refines genotype calls using population frequency priors
    /// derived from the unified allele frequencies. The C++ GLnexus implementation
    /// (`src/genotyper.cc:560`) does the following:
    ///
    /// 1. **Extract genotype likelihoods** from input PL/GL fields and convert to
    ///    natural log scale using `bcf_get_genotype_log_likelihoods()`
    ///
    /// 2. **Compute population priors** from unified allele frequencies:
    ///    - Prior(hom_ref) = (1-AF)^2
    ///    - Prior(het) = 2 * AF * (1-AF)
    ///    - Prior(hom_alt) = AF^2
    ///    - Use `min_assumed_allele_frequency` as floor for rare alleles
    ///
    /// 3. **Calibrate priors by variant type**:
    ///    - `snv_prior_calibration`: scaling factor for SNV priors (default 1.0)
    ///    - `indel_prior_calibration`: scaling factor for indel priors (default 1.0)
    ///
    /// 4. **Apply Bayesian revision**:
    ///    - Posterior = Likelihood * Prior (in log space: add)
    ///    - Select genotype with maximum posterior
    ///
    /// 5. **Prevent rare homozygous inflation**:
    ///    - Don't call hom-alt if prior is extremely low and evidence is marginal
    ///    - This prevents false hom-alt calls for very rare alleles
    ///
    /// 6. **Recompute GQ** from revised posteriors:
    ///    - GQ = Phred-scaled probability that the call is wrong
    ///
    /// This feature improves accuracy for population-scale calling by leveraging
    /// cohort-wide allele frequency information. It's particularly valuable for:
    /// - Reducing false positive rare variant calls
    /// - Improving genotype accuracy at common variant sites
    /// - Better calibration of GQ scores
    ///
    /// Reference: C++ GLnexus `revise_genotypes()` in `src/genotyper.cc`
    pub revise_genotypes: bool,

    /// Floor for rare allele frequency in revision
    pub min_assumed_allele_frequency: f64,

    /// Minimum depth for calls (0 = no filter)
    pub required_dp: u32,

    /// Minimum GQ for coverage-based HOM_REF inference (0 = no filter)
    /// Coverage intervals with GQ below this threshold won't trigger HOM_REF calls
    pub min_gq: u32,

    /// FORMAT field name for allele depths (default: "AD")
    pub allele_dp_format: String,

    /// FORMAT field name for reference depth (default: "MIN_DP")
    pub ref_dp_format: String,

    /// Remove alleles not called in any sample
    pub trim_uncalled_alleles: bool,

    /// Compact DP values; omit AD if no ALT reads
    pub squeeze: bool,

    /// Create het from two non-overlapping variants
    pub top_two_half_calls: bool,

    /// `--liftover-fields`: emit the per-slot-optional AD sidecar (Stage 2a).
    /// Off by default: AD is never computed (no per-cell `Vec` allocation) and
    /// no sidecar `RecordBatch` is built, so the genotype output stays
    /// byte-identical to the pre-liftover path. See
    /// `glnexus_core::translate::TranslateConfig::liftover` and
    /// `columnar_genotyper::sidecar_schema`.
    pub liftover: bool,
}

impl Default for GenotyperConfig {
    fn default() -> Self {
        Self {
            revise_genotypes: true,
            min_assumed_allele_frequency: 0.0001,
            required_dp: 1,
            min_gq: 0,
            allele_dp_format: "AD".to_string(),
            ref_dp_format: "MIN_DP".to_string(),
            trim_uncalled_alleles: false,
            squeeze: false,
            top_two_half_calls: true,
            liftover: false,
        }
    }
}
