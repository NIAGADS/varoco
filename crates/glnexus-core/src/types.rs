//! Core data types for unified allele discovery.

use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

/// Maps each ORIGINAL (pre-minimization) allele RANGE `(start, end)` to the list of
/// `(alt_dna, 1-based unified ALT index)` forms anchored there (mirrors C++
/// `us.unification`). See [`UnifiedSite::unification`] for the full rationale.
pub type UnificationMap = HashMap<(u64, u64), Vec<(Vec<u8>, u32)>>;

/// Number of top AQ scores to track per allele
pub const TOP_AQ_COUNT: usize = 10;

/// Number of GQ bands (0-9, 10-19, ..., 90+)
pub const GQ_BAND_COUNT: usize = 10;

/// Maximum AQ value (Phred scale cap)
pub const MAX_AQ: i32 = 9999;

/// Packed genotype constants
pub mod gt {
    pub const MISSING: u16 = 0xFFFF;  // ./.
    pub const HOM_REF: u16 = 0x0000;  // 0/0

    #[inline]
    pub fn hom_alt(allele: u8) -> u16 {
        let a = allele as u16;
        a | (a << 8)
    }

    #[inline]
    pub fn het(allele: u8) -> u16 {
        (allele as u16) << 8  // 0/allele
    }

    /// Check if genotype is heterozygous (two different non-missing alleles)
    #[inline]
    pub fn is_het(g: u16) -> bool {
        let a1 = g & 0xFF;
        let a2 = (g >> 8) & 0xFF;
        a1 != 0xFF && a2 != 0xFF && a1 != a2
    }

    /// Check if genotype is homozygous alt (same non-ref, non-missing allele)
    #[inline]
    pub fn is_hom_alt(g: u16) -> bool {
        let a1 = g & 0xFF;
        let a2 = (g >> 8) & 0xFF;
        a1 != 0xFF && a1 == a2 && a1 != 0
    }

    /// Unpack genotype to (allele1, allele2) where 255 = missing
    #[inline]
    pub fn unpack(g: u16) -> (u8, u8) {
        ((g & 0xFF) as u8, ((g >> 8) & 0xFF) as u8)
    }

    /// Pack two alleles into genotype
    #[inline]
    pub fn pack(a1: u8, a2: u8) -> u16 {
        (a1 as u16) | ((a2 as u16) << 8)
    }
}

/// Diploid genotype utilities for PL indexing
pub mod diploid {
    /// Get the PL index for a diploid genotype (a, b) where a <= b
    /// Standard VCF ordering: 0/0=0, 0/1=1, 1/1=2, 0/2=3, 1/2=4, 2/2=5, ...
    #[inline]
    pub fn gt_index(a: usize, b: usize) -> usize {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        hi * (hi + 1) / 2 + lo
    }

    /// Get alleles (a, b) from a genotype index, where a <= b
    #[inline]
    pub fn gt_alleles(idx: usize) -> (usize, usize) {
        // b = floor((sqrt(8*idx + 1) - 1) / 2)
        let b = ((((8 * idx + 1) as f64).sqrt() - 1.0) / 2.0).floor() as usize;
        let a = idx - b * (b + 1) / 2;
        (a, b)
    }

    /// Number of genotypes for n alleles
    #[inline]
    pub fn num_genotypes(n_alleles: usize) -> usize {
        n_alleles * (n_alleles + 1) / 2
    }
}

/// Genomic range (0-based, half-open)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct GenomicRange {
    pub chrom_id: u32,
    pub start: u64,
    pub end: u64,
}

impl GenomicRange {
    pub fn new(chrom_id: u32, start: u64, end: u64) -> Self {
        Self { chrom_id, start, end }
    }

    pub fn len(&self) -> u64 {
        self.end.saturating_sub(self.start)
    }

    pub fn is_empty(&self) -> bool {
        self.end <= self.start
    }

    /// Check if two ranges overlap
    pub fn overlaps(&self, other: &GenomicRange) -> bool {
        self.chrom_id == other.chrom_id && self.start < other.end && other.start < self.end
    }
}

/// Unique identifier for an allele at a specific position
#[derive(Debug, Clone)]
pub struct AlleleKey {
    /// Genomic range of the allele
    pub range: GenomicRange,
    /// Allele sequence (DNA bases)
    pub sequence: Vec<u8>,
    /// Whether this is the reference allele
    pub is_ref: bool,
}

impl AlleleKey {
    pub fn new(range: GenomicRange, sequence: Vec<u8>, is_ref: bool) -> Self {
        Self { range, sequence, is_ref }
    }
}

impl PartialEq for AlleleKey {
    fn eq(&self, other: &Self) -> bool {
        self.range == other.range && self.sequence == other.sequence
    }
}

impl Eq for AlleleKey {}

impl Hash for AlleleKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.range.hash(state);
        self.sequence.hash(state);
    }
}

/// Top-K AQ (Allele Quality) scores across samples.
///
/// Stores the highest K AQ scores observed for an allele across all samples.
/// Used to determine if an allele has sufficient quality evidence.
///
/// -1 indicates no observation at that position.
#[derive(Debug, Clone)]
pub struct TopAQ {
    /// Top AQ scores, sorted descending. -1 = no observation.
    scores: [i32; TOP_AQ_COUNT],
}

impl Default for TopAQ {
    fn default() -> Self {
        Self::new()
    }
}

impl TopAQ {
    pub fn new() -> Self {
        Self {
            scores: [-1; TOP_AQ_COUNT],
        }
    }

    /// Add a new AQ observation, maintaining sorted order
    pub fn add(&mut self, aq: i32) {
        // Find insertion point (descending order)
        let mut insert_pos = TOP_AQ_COUNT;
        for (i, &score) in self.scores.iter().enumerate() {
            if aq > score || score == -1 {
                insert_pos = i;
                break;
            }
        }

        if insert_pos < TOP_AQ_COUNT {
            // Shift elements down and insert
            for i in (insert_pos + 1..TOP_AQ_COUNT).rev() {
                self.scores[i] = self.scores[i - 1];
            }
            self.scores[insert_pos] = aq;
        }
    }

    /// Merge another TopAQ into this one
    pub fn merge(&mut self, other: &TopAQ) {
        for &score in &other.scores {
            if score >= 0 {
                self.add(score);
            }
        }
    }

    /// Get the best (highest) AQ score, or -1 if none
    #[inline]
    pub fn best(&self) -> i32 {
        self.scores[0]
    }

    /// Get the second-best AQ score, or -1 if none
    #[inline]
    pub fn second_best(&self) -> i32 {
        self.scores[1]
    }

    /// Get score at index, or -1 if out of bounds or no observation
    #[inline]
    pub fn get(&self, index: usize) -> i32 {
        self.scores.get(index).copied().unwrap_or(-1)
    }

    /// Check if there are any observations
    pub fn has_observations(&self) -> bool {
        self.scores[0] >= 0
    }

    /// Get all scores as a slice
    pub fn scores(&self) -> &[i32; TOP_AQ_COUNT] {
        &self.scores
    }
}

/// Zygosity by Genotype Quality histogram.
///
/// A 2D histogram tracking allele copy counts across GQ bands:
/// - 10 GQ bands (0-9, 10-19, ..., 90+)
/// - 2 ploidy values (1=heterozygous/haploid, 2=homozygous/diploid)
#[derive(Debug, Clone)]
pub struct ZygosityGQ {
    /// M[gq_band][zygosity-1]: count of calls
    /// zygosity 1 = one copy (het), zygosity 2 = two copies (hom)
    matrix: [[u32; 2]; GQ_BAND_COUNT],
}

impl Default for ZygosityGQ {
    fn default() -> Self {
        Self::new()
    }
}

impl ZygosityGQ {
    pub fn new() -> Self {
        Self {
            matrix: [[0; 2]; GQ_BAND_COUNT],
        }
    }

    /// Add an observation with given GQ and zygosity (allele copy count).
    ///
    /// The histogram has two columns: 1 copy (het) and >=2 copies (hom). A genotype carrying
    /// more than two copies of one allele (polyploid, CNV, mitochondrial, or malformed input)
    /// is bucketed as hom rather than panicking on an out-of-bounds index — one bad record
    /// must not abort a whole-cohort run. Zygosity 0 (no copies) is a no-op.
    #[inline]
    pub fn add(&mut self, gq: u32, zygosity: u8) {
        let zyg_idx = match zygosity {
            0 => return,
            1 => 0,
            _ => 1,
        };
        let band = std::cmp::min(gq / 10, 9) as usize;
        self.matrix[band][zyg_idx] = self.matrix[band][zyg_idx].saturating_add(1);
    }

    /// Merge another ZygosityGQ into this one
    pub fn merge(&mut self, other: &ZygosityGQ) {
        for band in 0..GQ_BAND_COUNT {
            self.matrix[band][0] = self.matrix[band][0].saturating_add(other.matrix[band][0]);
            self.matrix[band][1] = self.matrix[band][1].saturating_add(other.matrix[band][1]);
        }
    }

    /// Estimate total allele copy number with GQ >= min_gq
    ///
    /// Returns sum of:
    /// - haploid/het calls × 1
    /// - diploid/hom calls × 2
    pub fn copy_number(&self, min_gq: u32) -> u64 {
        let min_band = std::cmp::min(min_gq / 10, 9) as usize;
        let mut copies: u64 = 0;

        for band in min_band..GQ_BAND_COUNT {
            copies += self.matrix[band][0] as u64; // het = 1 copy
            copies += (self.matrix[band][1] as u64) * 2; // hom = 2 copies
        }

        copies
    }

    /// Get total observation count (all GQ bands)
    pub fn total_observations(&self) -> u64 {
        self.matrix
            .iter()
            .map(|band| band[0] as u64 + band[1] as u64)
            .sum()
    }

    /// Check if there are any observations
    pub fn has_observations(&self) -> bool {
        self.matrix.iter().any(|band| band[0] > 0 || band[1] > 0)
    }

    /// Get the raw matrix for serialization
    pub fn matrix(&self) -> &[[u32; 2]; GQ_BAND_COUNT] {
        &self.matrix
    }
}

/// Per-sample genotype data (GT:DP:GQ:PL passthrough).
///
/// Stores the original genotype fields from a VCF sample for output.
#[derive(Debug, Clone)]
pub struct SampleGenotype {
    /// Sample name/ID
    pub sample_id: Arc<str>,
    /// Genotype allele indices (e.g., [0, 1] for 0/1, [1, 1] for 1/1)
    /// Uses unified allele indices (0=REF, 1+=ALT in order). Always diploid:
    /// two slots, each `Some(unified_idx)` or `None` (missing/no-call).
    pub gt: [Option<usize>; 2],
    /// Read depth (DP)
    pub dp: Option<u32>,
    /// Genotype quality (GQ)
    pub gq: Option<u32>,
    /// Phred-scaled likelihoods (PL)
    pub pl: Option<Vec<i32>>,
    /// Allele depths (AD) - one per allele
    pub ad: Option<Vec<u32>>,
    /// Reason for No Call per allele (RNC) - [allele1_rnc, allele2_rnc]
    pub rnc: [char; 2],
    /// Observation range (start, end) - for PartialData detection.
    /// Set when this genotype comes from a variant observation.
    /// If the observation doesn't span the full site range and coverage
    /// doesn't fill the gaps, the sample should get PartialData.
    pub obs_range: Option<(u64, u64)>,
    /// Full multiallelic PL array from input gVCF record.
    /// Used for genotype revision when the input record has >2 alleles.
    /// Contains n_alleles*(n_alleles+1)/2 values indexed by diploid::gt_index().
    pub pl_full: Option<Vec<i32>>,
    /// Per-allele mapping from input record allele indices to unified site allele indices.
    /// Index 0 is REF (always 0). Values: >=0 = unified allele idx, -1 = lost/unmapped.
    /// Used with pl_full for full multiallelic genotype revision.
    pub allele_mapping: Option<Vec<i32>>,
    /// Pre-censor unified-G-order combined PL (`translate::combine_pl`'s result).
    /// `None` when liftover is off, when the branch has no PL source, or when
    /// `resolve_pl_combine`'s whole-sample gate withholds the array. Consumed
    /// (censor-only) by `translate::finalize_call`'s `gated_pl`, mirroring how
    /// `ad` is precomputed here and only censored there.
    pub pl_combined: Option<Vec<Option<i32>>>,
    /// Pre-censor combined SB (`translate::combine_sb`'s result), length 4 when `Some`.
    /// `None` when liftover is off, when the branch has no SB source, or when more than
    /// one contributing record made the combine ambiguous. Consumed (censor-only) by
    /// `translate::finalize_call`'s `gated_sb`, mirroring `pl_combined`.
    pub sb_combined: Option<Vec<i32>>,
    /// Pre-censor AD combined per-slot `min` over ALL the sample's overlapping
    /// records (`translate::combine_ad`; C++ `ADFieldHelper` combi:min over
    /// all_records). Output-only: `finalize_call`'s `gated_ad` emits this in
    /// preference to raw `ad`, while the genotype depth gate keeps reading `ad`,
    /// so ALT-slot sibling depths land in the FORMAT field without moving GT.
    /// `None` when liftover is off or the branch has no base AD.
    pub ad_combined: Option<Vec<u32>>,
    /// Force this call to be treated as a half-call by `finalize_call`, ORed into
    /// its own per-branch `half_call` value. Set only by the 2-usable compound-het
    /// arm in `translate_genotypes` (mirrors C++ genotyper.cc:566/579, which
    /// unconditionally sets `half_call = true` on both slots of a multi-record-
    /// derived call). Feeds AD/PL censoring only -- never GT/RNC.
    pub force_half_call: bool,
}

impl SampleGenotype {
    /// Create a new sample genotype
    pub fn new(
        sample_id: Arc<str>,
        gt: [Option<usize>; 2],
        dp: Option<u32>,
        gq: Option<u32>,
        pl: Option<Vec<i32>>,
    ) -> Self {
        Self {
            sample_id,
            gt,
            dp,
            gq,
            pl,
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

    /// Create a new sample genotype with all fields
    pub fn with_ad_rnc(
        sample_id: Arc<str>,
        gt: [Option<usize>; 2],
        dp: Option<u32>,
        gq: Option<u32>,
        pl: Option<Vec<i32>>,
        ad: Option<Vec<u32>>,
        rnc: [char; 2],
    ) -> Self {
        Self {
            sample_id, gt, dp, gq, pl, ad, rnc, obs_range: None, pl_full: None, allele_mapping: None,
            pl_combined: None, sb_combined: None, ad_combined: None, force_half_call: false,
        }
    }

    /// Create a new sample genotype with observation range for PartialData detection
    #[allow(clippy::too_many_arguments)]
    pub fn with_obs_range(
        sample_id: Arc<str>,
        gt: [Option<usize>; 2],
        dp: Option<u32>,
        gq: Option<u32>,
        pl: Option<Vec<i32>>,
        ad: Option<Vec<u32>>,
        rnc: [char; 2],
        obs_range: Option<(u64, u64)>,
    ) -> Self {
        Self {
            sample_id, gt, dp, gq, pl, ad, rnc, obs_range, pl_full: None, allele_mapping: None,
            pl_combined: None, sb_combined: None, ad_combined: None, force_half_call: false,
        }
    }

    /// Check if this genotype is homozygous reference (0/0)
    pub fn is_hom_ref(&self) -> bool {
        self.gt.iter().all(|a| *a == Some(0))
    }

    /// Get allele count for a specific allele index
    pub fn allele_count(&self, allele_idx: usize) -> u32 {
        self.gt.iter().filter(|a| *a == &Some(allele_idx)).count() as u32
    }
}

/// Per-sample allele observation for tracking individual sample contributions.
#[derive(Debug, Clone)]
pub struct SampleAlleleObservation {
    /// Sample name/ID
    pub sample_id: Arc<str>,
    /// Allele quality (AQ) calculated from PL
    pub aq: i32,
    /// Genotype quality (GQ)
    pub gq: u32,
    /// Number of copies of this allele in the genotype (1=het, 2=hom)
    pub zygosity: u8,
    /// Whether the original record was filtered
    pub is_filtered: bool,
    /// Read depth (DP)
    pub dp: Option<u32>,
    /// Original PL values (for passthrough)
    pub pl: Option<Vec<i32>>,
    /// Original GT indices
    pub gt: Vec<Option<usize>>,
    /// Allele depths (AD) - for ref depth checking
    pub ad: Option<Vec<u32>>,
}

impl SampleAlleleObservation {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        sample_id: Arc<str>,
        aq: i32,
        gq: u32,
        zygosity: u8,
        is_filtered: bool,
        dp: Option<u32>,
        pl: Option<Vec<i32>>,
        gt: Vec<Option<usize>>,
        ad: Option<Vec<u32>>,
    ) -> Self {
        Self { sample_id, aq, gq, zygosity, is_filtered, dp, pl, gt, ad }
    }
}

/// Discovered allele information from a single sample or merged across samples.
#[derive(Debug, Clone)]
pub struct DiscoveredAllele {
    /// Unique allele identifier
    pub key: AlleleKey,
    /// Reference sequence at this position (for minimization/padding)
    pub ref_seq: Vec<u8>,
    /// Top AQ scores across samples
    pub top_aq: TopAQ,
    /// Zygosity by GQ histogram
    pub zygosity_gq: ZygosityGQ,
    /// Whether ALL occurrences were filtered (non-PASS)
    pub all_filtered: bool,
    /// Number of samples this allele was observed in
    pub sample_count: u32,
    /// Per-sample observations (for genotype passthrough)
    pub sample_observations: Vec<SampleAlleleObservation>,
}

impl DiscoveredAllele {
    /// Create a new discovered allele with sample observation
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_sample(
        key: AlleleKey,
        ref_seq: Vec<u8>,
        sample_id: Arc<str>,
        aq: i32,
        gq: u32,
        zygosity: u8,
        is_filtered: bool,
        dp: Option<u32>,
        pl: Option<Vec<i32>>,
        gt: Vec<Option<usize>>,
        ad: Option<Vec<u32>>,
    ) -> Self {
        let mut top_aq = TopAQ::new();
        top_aq.add(aq);

        let mut zygosity_gq = ZygosityGQ::new();
        // Only add to zygosity tracking for called alleles (zygosity > 0)
        // Uncalled alleles (zygosity=0) are stored for allele mapping but don't contribute to zygosity stats
        if zygosity > 0 {
            zygosity_gq.add(gq, zygosity);
        }

        let observation = SampleAlleleObservation::new(
            sample_id,
            aq,
            gq,
            zygosity,
            is_filtered,
            dp,
            pl,
            gt,
            ad,
        );

        Self {
            key,
            ref_seq,
            top_aq,
            zygosity_gq,
            all_filtered: is_filtered,
            sample_count: 1,
            sample_observations: vec![observation],
        }
    }

    /// Create without sample tracking (legacy compatibility)
    pub fn new(key: AlleleKey, ref_seq: Vec<u8>, aq: i32, gq: u32, zygosity: u8, is_filtered: bool) -> Self {
        let mut top_aq = TopAQ::new();
        top_aq.add(aq);

        let mut zygosity_gq = ZygosityGQ::new();
        // Only add to zygosity tracking for called alleles (zygosity > 0)
        if zygosity > 0 {
            zygosity_gq.add(gq, zygosity);
        }

        Self {
            key,
            ref_seq,
            top_aq,
            zygosity_gq,
            all_filtered: is_filtered,
            sample_count: 1,
            sample_observations: Vec::new(),
        }
    }

    /// Merge another discovered allele into this one (same allele from different sample)
    pub fn merge(&mut self, other: &DiscoveredAllele) {
        debug_assert_eq!(self.key, other.key, "Cannot merge different alleles");

        self.top_aq.merge(&other.top_aq);
        self.zygosity_gq.merge(&other.zygosity_gq);
        // all_filtered only true if filtered in ALL occurrences
        self.all_filtered = self.all_filtered && other.all_filtered;
        self.sample_count = self.sample_count.saturating_add(other.sample_count);
        // Merge sample observations
        self.sample_observations.extend(other.sample_observations.iter().cloned());
    }
}

/// Result of allele minimization (trimming common prefix/suffix).
///
/// Represents an allele after removing redundant reference padding,
/// with adjusted genomic coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MinimizedAllele {
    /// Adjusted start position after trimming (0-based)
    pub start: u64,
    /// Adjusted end position after trimming
    pub end: u64,
    /// Minimized reference sequence
    pub ref_seq: Vec<u8>,
    /// Minimized alternate sequence
    pub alt_seq: Vec<u8>,
}

impl MinimizedAllele {
    pub fn new(start: u64, end: u64, ref_seq: Vec<u8>, alt_seq: Vec<u8>) -> Self {
        Self { start, end, ref_seq, alt_seq }
    }

    /// Length of the reference allele
    pub fn ref_len(&self) -> usize {
        self.ref_seq.len()
    }

    /// Check if this is a deletion (ALT shorter than REF)
    pub fn is_deletion(&self) -> bool {
        self.alt_seq.len() < self.ref_seq.len()
    }

    /// Check if this is an insertion (ALT longer than REF)
    pub fn is_insertion(&self) -> bool {
        self.alt_seq.len() > self.ref_seq.len()
    }

    /// Check if this is a SNP (same length, single base)
    pub fn is_snp(&self) -> bool {
        self.ref_seq.len() == 1 && self.alt_seq.len() == 1
    }
}

/// Enhanced unified allele with quality and frequency metrics.
///
/// Stores the allele sequence along with computed quality scores
/// and population frequency information.
#[derive(Debug, Clone)]
pub struct UnifiedAllele {
    /// Allele DNA sequence
    pub sequence: Vec<u8>,
    /// Maximum AQ score from discovery
    pub quality: i32,
    /// Allele frequency (copies / (2 * total_samples))
    pub frequency: f64,
    /// Total copy count from zygosity data
    pub copy_count: u64,
}

impl UnifiedAllele {
    pub fn new(sequence: Vec<u8>, quality: i32, frequency: f64, copy_count: u64) -> Self {
        Self { sequence, quality, frequency, copy_count }
    }
}

/// A unified site containing all alleles at a genomic position
#[derive(Debug, Clone)]
pub struct UnifiedSite {
    /// Genomic range of this site
    pub range: GenomicRange,
    /// Reference allele sequence
    pub ref_allele: Vec<u8>,
    /// ALT alleles that passed filters (sequence only, not including REF)
    pub alt_alleles: Vec<Vec<u8>>,
    /// Per-sample genotypes at this site (sample_id -> genotype)
    pub sample_genotypes: Vec<SampleGenotype>,
    /// Per-sample RecordView bundles, the input to core::translate_genotypes.
    /// Populated by the loader; consumed by the genotyper. Keyed by the u32 sample
    /// index (column position in output) — the loader already holds it, saving a
    /// per-(site,sample) Arc clone on push and a HashMap probe in the hot loop.
    pub record_views: Vec<(u32, Vec<crate::translate::RecordView>)>,
    /// Frequencies for each ALT allele
    pub allele_frequencies: Vec<f64>,
    /// Quality scores for each ALT allele (max AQ)
    pub allele_qualities: Vec<i32>,
    /// Copy counts for each ALT allele
    pub allele_copy_counts: Vec<u64>,
    /// Frequency of alleles that passed quality but were pruned due to max_alleles limit
    pub lost_allele_frequency: f64,
    /// Total number of samples in the cohort
    pub total_samples: u32,
    /// Site quality score (maximum AQ across all alleles)
    pub qual: i32,
    /// Whether this is a monoallelic site (single ALT, no REF assertion)
    pub monoallelic: bool,
    /// Maps each ORIGINAL (pre-minimization) allele RANGE (start, end) to the list of
    /// (alt_dna, 1-based unified ALT index) forms anchored there — mirrors C++
    /// us.unification (unifier.cc:556). Consulted by match_observation_to_site so a raw
    /// record allele whose REF was padded by a sibling ALT (AT→GT) maps to the minimized
    /// site ALT (A→G) instead of being lost. Keyed by (pos,end) — both Copy — so the
    /// per-observation lookup hashes without allocating; the few forms per range are scanned.
    pub unification: UnificationMap,
}

impl UnifiedSite {
    pub fn new(range: GenomicRange, ref_allele: Vec<u8>) -> Self {
        Self {
            range,
            ref_allele,
            alt_alleles: Vec::new(),
            sample_genotypes: Vec::new(),
            record_views: Vec::new(),
            allele_frequencies: Vec::new(),
            allele_qualities: Vec::new(),
            allele_copy_counts: Vec::new(),
            lost_allele_frequency: 0.0,
            total_samples: 0,
            qual: 0,
            monoallelic: false,
            unification: std::collections::HashMap::new(),
        }
    }

    /// Create a unified site with full metadata
    #[allow(clippy::too_many_arguments)]
    pub fn with_metadata(
        range: GenomicRange,
        ref_allele: Vec<u8>,
        alt_alleles: Vec<Vec<u8>>,
        allele_frequencies: Vec<f64>,
        allele_qualities: Vec<i32>,
        allele_copy_counts: Vec<u64>,
        lost_allele_frequency: f64,
        total_samples: u32,
    ) -> Self {
        let qual = allele_qualities.iter().copied().max().unwrap_or(0);
        Self {
            range,
            ref_allele,
            alt_alleles,
            sample_genotypes: Vec::new(),
            record_views: Vec::new(),
            allele_frequencies,
            allele_qualities,
            allele_copy_counts,
            lost_allele_frequency,
            total_samples,
            qual,
            monoallelic: false,
            unification: std::collections::HashMap::new(),
        }
    }

    /// Create a monoallelic site for a single ALT allele (no REF assertion)
    #[allow(clippy::too_many_arguments)]
    pub fn monoallelic(
        range: GenomicRange,
        ref_allele: Vec<u8>,
        alt_allele: Vec<u8>,
        sample_genotypes: Vec<SampleGenotype>,
        frequency: f64,
        quality: i32,
        copy_count: u64,
        total_samples: u32,
    ) -> Self {
        Self {
            range,
            ref_allele,
            alt_alleles: vec![alt_allele],
            sample_genotypes,
            record_views: Vec::new(),
            allele_frequencies: vec![frequency],
            allele_qualities: vec![quality],
            allele_copy_counts: vec![copy_count],
            lost_allele_frequency: 0.0,
            total_samples,
            qual: quality,
            monoallelic: true,
            unification: std::collections::HashMap::new(),
        }
    }

    /// Test-only constructor: a biallelic-or-multiallelic site at `[start, end)`
    /// with the given REF and ALT sequences (chrom_id 0), all metadata defaulted
    /// (monoallelic=false, frequencies/qualities/copy-counts/lost-frequency=0,
    /// total_samples=0). Set `monoallelic`/`allele_frequencies` on the result to
    /// exercise those branches.
    pub fn test_site(start: u64, end: u64, ref_allele: &[u8], alts: &[Vec<u8>]) -> Self {
        Self {
            range: GenomicRange::new(0, start, end),
            ref_allele: ref_allele.to_vec(),
            alt_alleles: alts.to_vec(),
            sample_genotypes: Vec::new(),
            record_views: Vec::new(),
            allele_frequencies: vec![0.0; alts.len()],
            allele_qualities: vec![0; alts.len()],
            allele_copy_counts: vec![0; alts.len()],
            lost_allele_frequency: 0.0,
            total_samples: 0,
            qual: 0,
            monoallelic: false,
            unification: std::collections::HashMap::new(),
        }
    }

    /// Total number of alleles (REF + ALTs)
    pub fn allele_count(&self) -> usize {
        1 + self.alt_alleles.len()
    }

    /// Calculate AN (total number of called alleles across all samples)
    pub fn an(&self) -> u32 {
        self.sample_genotypes
            .iter()
            .map(|gt| gt.gt.iter().filter(|a| a.is_some()).count() as u32)
            .sum()
    }

    /// Calculate AC (allele counts) for each allele [REF, ALT1, ALT2, ...]
    pub fn ac(&self) -> Vec<u32> {
        let num_alleles = self.allele_count();
        let mut counts = vec![0u32; num_alleles];

        for sample_gt in &self.sample_genotypes {
            for allele in &sample_gt.gt {
                if let Some(idx) = allele
                    && *idx < num_alleles {
                        counts[*idx] += 1;
                    }
            }
        }

        counts
    }

    /// Calculate AF (allele frequencies) for each allele
    pub fn af(&self) -> Vec<f64> {
        let an = self.an();
        if an == 0 {
            return vec![0.0; self.allele_count()];
        }

        self.ac()
            .iter()
            .map(|&count| count as f64 / an as f64)
            .collect()
    }

    /// Get sample count (number of samples with genotypes at this site)
    pub fn sample_count(&self) -> usize {
        self.sample_genotypes.len()
    }
}

/// Statistics about the discovery process
#[derive(Debug, Default, Clone)]
pub struct DiscoveryStats {
    pub samples_processed: u64,
    pub records_processed: u64,
    pub alleles_discovered: u64,
    pub alleles_after_merge: u64,
    pub alleles_after_filter: u64,
    pub sites_unified: u64,
    // Performance timing (in seconds)
    pub vcf_read_time: f64,
    pub allele_merge_time: f64,
    pub unification_time: f64,
    pub total_time: f64,
}

impl DiscoveryStats {
    /// Calculate throughput metrics
    pub fn records_per_second(&self) -> f64 {
        if self.vcf_read_time > 0.0 {
            self.records_processed as f64 / self.vcf_read_time
        } else {
            0.0
        }
    }

    /// Calculate samples per second
    pub fn samples_per_second(&self) -> f64 {
        if self.total_time > 0.0 {
            self.samples_processed as f64 / self.total_time
        } else {
            0.0
        }
    }

    /// Merge stats from another instance
    pub fn merge(&mut self, other: &Self) {
        self.samples_processed += other.samples_processed;
        self.records_processed += other.records_processed;
        self.alleles_discovered += other.alleles_discovered;
        self.alleles_after_merge += other.alleles_after_merge;
        self.alleles_after_filter += other.alleles_after_filter;
        self.sites_unified += other.sites_unified;
        self.vcf_read_time += other.vcf_read_time;
        self.allele_merge_time += other.allele_merge_time;
        self.unification_time += other.unification_time;
        // Total time is not summed - it's set at the end
    }
}

/// A single reference block coverage interval
#[derive(Debug, Clone, Copy)]
pub struct RefBlockInterval {
    /// Start position (0-based, inclusive)
    pub start: u64,
    /// End position (0-based, exclusive)
    pub end: u64,
    /// Minimum depth across this interval (from MIN_DP)
    pub min_dp: u32,
    /// Genotype quality for this interval
    pub gq: u32,
}

impl RefBlockInterval {
    pub fn new(start: u64, end: u64, min_dp: u32, gq: u32) -> Self {
        Self { start, end, min_dp, gq }
    }

    /// Check if this interval contains a position
    #[inline]
    pub fn contains(&self, pos: u64) -> bool {
        pos >= self.start && pos < self.end
    }

    /// Check if this interval overlaps with a range
    #[inline]
    pub fn overlaps(&self, start: u64, end: u64) -> bool {
        self.start < end && start < self.end
    }
}

/// Reference block coverage for a single sample.
///
/// Stores sorted, non-overlapping intervals of reference coverage
/// with associated depth and quality information.
#[derive(Debug, Clone)]
pub struct SampleRefCoverage {
    /// Sample identifier
    pub sample_id: Arc<str>,
    /// Chromosome ID this coverage applies to
    pub chrom_id: u32,
    /// Sorted intervals of reference coverage (by start position)
    intervals: Vec<RefBlockInterval>,
}

impl SampleRefCoverage {
    pub fn new(sample_id: Arc<str>, chrom_id: u32) -> Self {
        Self {
            sample_id,
            chrom_id,
            intervals: Vec::new(),
        }
    }

    /// Add a reference block interval
    ///
    /// Intervals should be added in sorted order for best performance.
    /// Overlapping intervals will be merged.
    pub fn add_interval(&mut self, start: u64, end: u64, min_dp: u32, gq: u32) {
        let interval = RefBlockInterval::new(start, end, min_dp, gq);

        // Fast path: append if this interval is after all existing ones
        if self.intervals.is_empty() || self.intervals.last().unwrap().end <= start {
            self.intervals.push(interval);
            return;
        }

        // Find insertion point and merge overlapping intervals
        let insert_pos = self.intervals.partition_point(|i| i.start < start);

        // Check for overlap with previous interval
        if insert_pos > 0 {
            let prev = &mut self.intervals[insert_pos - 1];
            if prev.end >= start {
                // Merge with previous - extend end, use min of min_dp, min of gq
                prev.end = prev.end.max(end);
                prev.min_dp = prev.min_dp.min(min_dp);
                prev.gq = prev.gq.min(gq);
                return;
            }
        }

        self.intervals.insert(insert_pos, interval);
    }

    /// Check if a range is fully covered by reference blocks
    ///
    /// Returns Some((min_dp, min_gq)) if fully covered, None if any gap exists.
    pub fn query_range(&self, start: u64, end: u64) -> Option<(u32, u32)> {
        if self.intervals.is_empty() {
            return None;
        }

        // Find first interval that might overlap
        let mut idx = self.intervals.partition_point(|i| i.end <= start);

        if idx >= self.intervals.len() {
            return None;
        }

        let mut current_pos = start;
        let mut min_dp = u32::MAX;
        let mut min_gq = u32::MAX;

        while current_pos < end && idx < self.intervals.len() {
            let interval = &self.intervals[idx];

            // Gap before this interval?
            if interval.start > current_pos {
                return None;
            }

            // This interval covers from current_pos
            min_dp = min_dp.min(interval.min_dp);
            min_gq = min_gq.min(interval.gq);
            current_pos = interval.end;
            idx += 1;
        }

        if current_pos >= end {
            Some((min_dp, min_gq))
        } else {
            None
        }
    }

    /// Minimum reference depth and minimum GQ over blocks *overlapping* [start, end),
    /// ignoring gaps. None when no block overlaps (mirrors C++ min_ref_depth, rd < 0).
    pub fn min_dp_gq_in_range(&self, start: u64, end: u64) -> Option<(u32, u32)> {
        self.intervals
            .iter()
            .filter(|iv| iv.end > start && iv.start < end)
            .map(|iv| (iv.min_dp, iv.gq))
            .reduce(|(dp, gq), (other_dp, other_gq)| (dp.min(other_dp), gq.min(other_gq)))
    }

    /// Get the number of intervals
    pub fn interval_count(&self) -> usize {
        self.intervals.len()
    }

    /// Get read-only access to the intervals
    pub fn intervals(&self) -> &[RefBlockInterval] {
        &self.intervals
    }
}

/// Collection of reference block coverage for all samples in a region.
///
/// Provides efficient lookup of coverage by sample ID.
#[derive(Debug, Clone, Default)]
pub struct RegionRefCoverage {
    /// Coverage indexed by sample ID
    coverage: HashMap<Arc<str>, SampleRefCoverage>,
}

impl RegionRefCoverage {
    pub fn new() -> Self {
        Self {
            coverage: HashMap::new(),
        }
    }

    /// Add or get mutable reference to sample coverage
    pub fn get_or_insert(&mut self, sample_id: Arc<str>, chrom_id: u32) -> &mut SampleRefCoverage {
        self.coverage
            .entry(sample_id.clone())
            .or_insert_with(|| SampleRefCoverage::new(sample_id, chrom_id))
    }

    /// Get coverage for a sample
    pub fn get(&self, sample_id: &str) -> Option<&SampleRefCoverage> {
        self.coverage.get(sample_id)
    }

    /// Iterate over all sample coverages
    pub fn iter(&self) -> impl Iterator<Item = (&Arc<str>, &SampleRefCoverage)> {
        self.coverage.iter()
    }

    /// Number of samples with coverage data
    pub fn sample_count(&self) -> usize {
        self.coverage.len()
    }

    /// Merge another RegionRefCoverage into this one
    pub fn merge(&mut self, other: RegionRefCoverage) {
        for (sample_id, coverage) in other.coverage {
            if let Some(existing) = self.coverage.get_mut(&sample_id) {
                // Merge intervals
                for interval in coverage.intervals {
                    existing.add_interval(
                        interval.start,
                        interval.end,
                        interval.min_dp,
                        interval.gq,
                    );
                }
            } else {
                self.coverage.insert(sample_id, coverage);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zygosity_gq_add_polyploid_does_not_panic() {
        // A genotype with >2 copies of one allele (e.g. GT=1/1/1 from a polyploid, CNV,
        // mitochondrial, or malformed record) must be bucketed as hom rather than panic on
        // an out-of-bounds matrix index and abort the whole run.
        let mut z = ZygosityGQ::new();
        z.add(50, 3);
        assert_eq!(z.copy_number(0), 2);
    }

    #[test]
    fn zygosity_gq_add_het_and_hom_copy_number() {
        let mut z = ZygosityGQ::new();
        z.add(50, 1);
        z.add(50, 2);
        assert_eq!(z.copy_number(0), 3);
    }

    #[test]
    fn test_top_aq() {
        let mut top_aq = TopAQ::new();
        assert_eq!(top_aq.best(), -1);
        assert!(!top_aq.has_observations());

        top_aq.add(50);
        assert_eq!(top_aq.best(), 50);
        assert_eq!(top_aq.second_best(), -1);

        top_aq.add(30);
        assert_eq!(top_aq.best(), 50);
        assert_eq!(top_aq.second_best(), 30);

        top_aq.add(70);
        assert_eq!(top_aq.best(), 70);
        assert_eq!(top_aq.second_best(), 50);
        assert_eq!(top_aq.get(2), 30);
    }

    #[test]
    fn test_zygosity_gq() {
        let mut zgq = ZygosityGQ::new();
        assert_eq!(zgq.copy_number(0), 0);

        // Add het call with GQ=45 (band 4)
        zgq.add(45, 1);
        assert_eq!(zgq.copy_number(0), 1);
        assert_eq!(zgq.copy_number(40), 1);
        assert_eq!(zgq.copy_number(50), 0);

        // Add hom call with GQ=30 (band 3)
        zgq.add(30, 2);
        assert_eq!(zgq.copy_number(0), 3); // 1 + 2
        assert_eq!(zgq.copy_number(30), 3);
        assert_eq!(zgq.copy_number(40), 1);
    }

    #[test]
    fn test_sample_ref_coverage_min_dp_gq_in_range() {
        let mut cov = SampleRefCoverage::new("s0".into(), 0);
        cov.add_interval(0, 10, 5, 50);
        cov.add_interval(10, 20, 9, 7);
        cov.add_interval(30, 40, 0, 80);

        // Each minimum over the overlapping blocks, from different blocks (gap [20,30) ignored).
        assert_eq!(cov.min_dp_gq_in_range(5, 35), Some((0, 7)));
        // Only the first block overlaps.
        assert_eq!(cov.min_dp_gq_in_range(0, 8), Some((5, 50)));
        // No block overlaps -> None.
        assert_eq!(cov.min_dp_gq_in_range(100, 110), None);
    }

    #[test]
    fn test_genomic_range_overlap() {
        let r1 = GenomicRange::new(1, 100, 200);
        let r2 = GenomicRange::new(1, 150, 250);
        let r3 = GenomicRange::new(1, 200, 300);
        let r4 = GenomicRange::new(2, 100, 200);

        assert!(r1.overlaps(&r2));
        assert!(!r1.overlaps(&r3)); // Adjacent, not overlapping
        assert!(!r1.overlaps(&r4)); // Different chromosome
    }
}
