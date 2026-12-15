//! VCF record parsing for allele discovery.

use anyhow::{Context, Result};
use glnexus_core::types::{AlleleKey, DiscoveredAllele, GenomicRange, MAX_AQ};
use noodles::vcf::variant::record::samples::series::value::Array;
use noodles::vcf::variant::record::samples::series::Value;
use noodles::vcf::variant::record::AlternateBases;
use noodles::vcf::{self as vcf, Header};
use std::collections::HashMap;
use std::sync::Arc;

/// IUPAC degenerate base codes to exclude
const IUPAC_DEGENERATE: &[u8] = b"RYSWKMBDHVN";

/// Symbolic allele markers to exclude
/// Note: `*` (spanning deletion) is NOT filtered - it's preserved for half-call detection
const SYMBOLIC_MARKERS: &[&[u8]] = &[b"<NON_REF>", b"<*>", b"<DEL>", b"<INS>", b"<DUP>", b"<INV>", b"<CNV>"];

/// Extracted genotype data from a VCF record
#[derive(Debug, Clone)]
pub struct GenotypeData {
    /// Genotype allele indices (e.g., [0, 1] for 0/1)
    pub allele_indices: Vec<Option<usize>>,
    /// Read Depth (DP)
    pub dp: Option<u32>,
    /// Genotype Quality (GQ)
    pub gq: Option<u32>,
    /// Phred-scaled Likelihoods (PL) - one per possible genotype
    pub pl: Option<Vec<i32>>,
    /// Allele Depths (AD) - one per allele (including ref)
    pub ad: Option<Vec<u32>>,
    /// Strand Bias (SB) - fixed 4-tuple, all-or-nothing per sample
    pub sb: Option<[i32; 4]>,
    /// Minimum depth in gVCF reference blocks (MIN_DP)
    pub min_dp: Option<u32>,
    /// Whether the record has a non-PASS filter
    pub is_filtered: bool,
}

/// Parsed VCF record with extracted allele information
#[derive(Debug, Clone)]
pub struct VcfRecord {
    /// Position (0-based)
    pub pos: u64,
    /// Reference allele
    pub reference: Vec<u8>,
    /// Alternate alleles (excluding symbolic) with their original VCF indices
    /// Each tuple is (original_allele_index, sequence)
    pub alternates: Vec<(usize, Vec<u8>)>,
    /// Genotype data for the sample
    pub genotype: Option<GenotypeData>,
    /// Genomic range of the record
    pub range: GenomicRange,
    /// QUAL; `None` when missing (`.`), as on reference blocks.
    pub qual: Option<f32>,
}

impl VcfRecord {
    /// Parse a noodles VCF record
    pub fn from_noodles(record: &vcf::Record, header: &Header, chrom_id: u32) -> Result<Self> {
        // Get position
        let pos = record
            .variant_start()
            .transpose()
            .context("Missing position")?
            .context("Invalid position")?
            .get() as u64
            - 1; // Convert to 0-based

        // Get reference allele
        let ref_bases = record.reference_bases();
        let ref_str: &str = ref_bases;
        let reference: Vec<u8> = ref_str.as_bytes().to_vec();

        // Get alternate alleles, filtering out symbolic/IUPAC but keeping original indices
        let alt_bases = record.alternate_bases();
        let mut alternates = Vec::new();

        for (idx, alt_result) in alt_bases.iter().enumerate() {
            if let Ok(alt) = alt_result {
                let alt_str: &str = alt;
                let alt_bytes = alt_str.as_bytes();

                // Skip symbolic alleles
                if is_symbolic_allele(alt_bytes) {
                    continue;
                }

                // Skip alleles with IUPAC degenerate codes
                if contains_iupac_degenerate(alt_bytes) {
                    continue;
                }

                // Store original 1-based allele index (ALT alleles start at index 1)
                alternates.push((idx + 1, alt_bytes.to_vec()));
            }
        }

        // Calculate range (end position based on ref length)
        let end = pos + reference.len() as u64;
        let range = GenomicRange::new(chrom_id, pos, end);

        // Parse genotype data
        let genotype = parse_genotype_data(record, header)?;

        let qual = record.quality_score().transpose().context("Invalid QUAL")?;

        Ok(Self {
            pos,
            reference,
            alternates,
            genotype,
            range,
            qual,
        })
    }
}

/// Parse genotype data from a VCF record
fn parse_genotype_data(record: &vcf::Record, header: &Header) -> Result<Option<GenotypeData>> {
    let samples = record.samples();

    // Get first sample (gVCFs typically have one sample)
    let sample_names = header.sample_names();
    if sample_names.is_empty() {
        return Ok(None);
    }

    // Check if record is filtered (has non-PASS filter)
    let is_filtered = check_filter_status(record, header);

    // Single pass over sample 0's FORMAT fields. The previous six parse_*_series calls
    // each re-`select`ed the FORMAT column (re-scanning keys) and re-tokenized the sample
    // buffer (noodles `Series::get`/`Sample::get` re-split per call), so FORMAT was parsed
    // ~6x per record. One walk of `sample.iter(header)` dispatches each field by key.
    // A whole missing field is treated as absent; within AD/PL a missing (`.`) sub-value is
    // kept in place (see fill_ad/fill_pl) so per-allele indexing stays aligned, while a
    // genuine element parse error propagates as a malformed record.
    let mut allele_indices: Vec<Option<usize>> = Vec::new();
    let mut dp: Option<u32> = None;
    let mut gq: Option<u32> = None;
    let mut pl: Option<Vec<i32>> = None;
    let mut ad: Option<Vec<u32>> = None;
    let mut sb: Option<[i32; 4]> = None;
    let mut min_dp: Option<u32> = None;

    if let Some(sample) = samples.iter().next() {
        for field in sample.iter(header) {
            let Ok((key, Some(value))) = field else { continue };
            match key {
                "GT" => {
                    if let Value::Genotype(gt) = value {
                        for allele in gt.iter() {
                            match allele {
                                Ok((Some(idx), _)) => allele_indices.push(Some(idx)),
                                _ => allele_indices.push(None),
                            }
                        }
                    }
                }
                "DP" => {
                    if let Value::Integer(v) = value {
                        // A malformed negative integer must not wrap to ~4e9 (which would
                        // read as extreme coverage and defeat depth gating); treat as absent.
                        dp = u32::try_from(v).ok();
                    }
                }
                "GQ" => {
                    if let Value::Integer(v) = value {
                        gq = u32::try_from(v).ok();
                    }
                }
                "MIN_DP" => {
                    if let Value::Integer(v) = value {
                        min_dp = u32::try_from(v).ok();
                    }
                }
                "PL" => {
                    if let Value::Array(Array::Integer(values)) = value {
                        // Preserve position: a missing (`.`) sub-value must keep its slot so
                        // genotype-ordinal indexing stays aligned. A genuine element parse
                        // error is a malformed record -> propagate (do not silently repair).
                        let raw: Vec<Option<i32>> = values.iter().collect::<Result<_, _>>()?;
                        pl = fill_pl(&raw);
                    }
                }
                "AD" => {
                    if let Value::Array(Array::Integer(values)) = value {
                        let raw: Vec<Option<i32>> = values.iter().collect::<Result<_, _>>()?;
                        ad = fill_ad(&raw);
                    }
                }
                "SB" => {
                    if let Value::Array(Array::Integer(values)) = value {
                        let raw: Vec<Option<i32>> = values.iter().collect::<Result<_, _>>()?;
                        sb = fill_sb(&raw);
                    }
                }
                _ => {}
            }
        }
    }

    if allele_indices.is_empty() {
        return Ok(None);
    }

    Ok(Some(GenotypeData {
        allele_indices,
        dp,
        gq,
        pl,
        ad,
        sb,
        min_dp,
        is_filtered,
    }))
}

/// Check if the record has a non-PASS filter status.
///
/// Returns true if the record is filtered (has any filter other than PASS or "."),
/// false otherwise.
fn check_filter_status(record: &vcf::Record, header: &Header) -> bool {
    use noodles::vcf::variant::record::Filters;

    let filters = record.filters();

    // If filters field is missing, treat as not filtered
    if filters.is_empty() {
        return false;
    }

    // Iterate through filters
    let mut has_non_pass = false;
    for filter_str in filters.iter(header).flatten() {
        let filter: &str = filter_str;
        // Check for non-PASS/non-missing filters
        if filter != "PASS" && filter != "." {
            has_non_pass = true;
            break;
        }
    }

    has_non_pass
}

/// Check if allele is a symbolic allele (e.g., <NON_REF>, <DEL>, etc.)
/// NOTE: '*' (spanning deletion) is NOT filtered - it's kept for OverlappingVariants detection
fn is_symbolic_allele(allele: &[u8]) -> bool {
    // Keep '*' (spanning deletion) - needed for overlap detection per C++ GLnexus
    // The '*' represents a spanning deletion and must be tracked for accurate genotyping
    if allele == b"*" {
        return false;  // Not symbolic - keep this allele
    }
    // Check for angle-bracket symbolic alleles
    if allele.starts_with(b"<") && allele.ends_with(b">") {
        return true;
    }
    SYMBOLIC_MARKERS.contains(&allele)
}

/// Check if allele contains IUPAC degenerate codes
fn contains_iupac_degenerate(allele: &[u8]) -> bool {
    allele.iter().any(|&b| {
        let upper = b.to_ascii_uppercase();
        IUPAC_DEGENERATE.contains(&upper)
    })
}

/// Calculate AQ (Allele Quality) from PL field.
///
/// AQ is computed using a likelihood ratio test:
/// - Find max likelihood WITH the allele
/// - Find max likelihood WITHOUT the allele
/// - AQ = 10 * log10(ratio), capped at MAX_AQ
pub fn calculate_aq(pl: &[i32], allele_index: usize, ploidy: usize) -> i32 {
    if pl.is_empty() || allele_index == 0 {
        // Reference allele or no PL data
        return 0;
    }

    // Convert PL to log-likelihood (LL = -PL / (10 * log10(e)))
    let pl_to_ll = |pl: i32| -> f64 {
        if pl == i32::MAX || pl < 0 {
            f64::NEG_INFINITY
        } else {
            -(pl as f64) / (10.0 * std::f64::consts::LOG10_E)
        }
    };

    // Generate all possible genotypes and find max LL with/without allele
    let mut max_ll_with = f64::NEG_INFINITY;
    let mut max_ll_without = f64::NEG_INFINITY;

    let num_alleles = genotype_count_to_allele_count_ploidy(pl.len(), ploidy);

    // Iterate through all genotypes
    for (gt_idx, &pl_val) in pl.iter().enumerate() {
        let ll = pl_to_ll(pl_val);
        if ll == f64::NEG_INFINITY {
            continue;
        }

        let gt_alleles = index_to_genotype(gt_idx, num_alleles, ploidy);
        let contains_allele = gt_alleles.contains(&allele_index);

        if contains_allele {
            max_ll_with = max_ll_with.max(ll);
        } else {
            max_ll_without = max_ll_without.max(ll);
        }
    }

    // Compute likelihood ratio
    if max_ll_with == f64::NEG_INFINITY {
        return 0; // No genotype with allele
    }
    if max_ll_without == f64::NEG_INFINITY {
        return MAX_AQ; // No genotype without allele
    }

    let aq_llr = (max_ll_with - max_ll_without).max(0.0);
    let aq = (10.0 * aq_llr / std::f64::consts::LN_10).round() as i32;

    aq.min(MAX_AQ)
}

/// Convert number of PL values to number of alleles (assuming diploid)
pub fn genotype_count_to_allele_count(pl_count: usize) -> usize {
    genotype_count_to_allele_count_ploidy(pl_count, 2)
}

/// Convert number of PL values to number of alleles with specified ploidy
pub(crate) fn genotype_count_to_allele_count_ploidy(pl_count: usize, ploidy: usize) -> usize {
    // For diploid: n_genotypes = (n_alleles * (n_alleles + 1)) / 2
    // Solve: n_alleles = (-1 + sqrt(1 + 8*n_genotypes)) / 2
    if ploidy == 2 {
        
        ((((1 + 8 * pl_count) as f64).sqrt() - 1.0) / 2.0).round() as usize
    } else {
        // For haploid, n_genotypes = n_alleles
        pl_count
    }
}

/// Build the AD (allele depth) vector from parsed sub-values, preserving position so each
/// entry stays aligned to its allele index. A missing (`.`) or negative sub-value becomes 0
/// (no observed support -> fails the required_dp gate) rather than being dropped — dropping
/// would shift every later allele's depth onto the wrong allele. Returns None when no
/// sub-value is present, matching the absent-AD semantics the downstream depth gate already
/// handles (None -> -1 -> fails the gate, equivalent to C++ treating absent AD as zeros).
fn fill_ad(raw: &[Option<i32>]) -> Option<Vec<u32>> {
    let mut any_present = false;
    let v: Vec<u32> = raw
        .iter()
        .map(|x| match x {
            Some(val) if *val >= 0 => {
                any_present = true;
                *val as u32
            }
            _ => 0,
        })
        .collect();
    any_present.then_some(v)
}

/// Build the PL vector from parsed sub-values, preserving position so genotype-ordinal
/// indexing (and the `pl.len()`-derived allele count in `calculate_aq`) stays correct. A
/// missing (`.`) sub-value becomes i32::MAX, which `pl_to_ll` already maps to -inf (that
/// genotype is skipped) while the array length stays intact. Returns None when nothing is
/// present (all-`.` -> no PL info), matching the prior empty-vector-to-None behavior.
fn fill_pl(raw: &[Option<i32>]) -> Option<Vec<i32>> {
    let mut any_present = false;
    let v: Vec<i32> = raw
        .iter()
        .map(|x| match x {
            Some(val) => {
                any_present = true;
                *val
            }
            None => i32::MAX,
        })
        .collect();
    any_present.then_some(v)
}

/// SB is a fixed positional 4-tuple (`Number=4`), all-or-nothing per sample. Unlike AD/PL's
/// per-slot-optional fillers, GLnexus treats SB as one opaque strand-bias tuple copied
/// positionally with no allele remap. Returns `Some` only when exactly 4 present integers are
/// read; an absent field, wrong arity, or any missing sub-value yields `None` (matching C++'s
/// all-or-nothing SB liftover, `cli_utils.cc:499-505`).
fn fill_sb(raw: &[Option<i32>]) -> Option<[i32; 4]> {
    if raw.len() != 4 {
        return None;
    }
    let mut out = [0i32; 4];
    for (slot, value) in out.iter_mut().zip(raw) {
        *slot = (*value)?;
    }
    Some(out)
}

/// Convert genotype index to allele indices (diploid)
pub fn index_to_genotype(idx: usize, num_alleles: usize, ploidy: usize) -> Vec<usize> {
    if ploidy == 1 {
        return vec![idx];
    }

    // Diploid genotype index formula: idx = a*(a+1)/2 + b where a >= b
    // We iterate to find the genotype
    let mut gt_idx = 0;
    for a in 0..num_alleles {
        for b in 0..=a {
            if gt_idx == idx {
                return vec![b, a];
            }
            gt_idx += 1;
        }
    }

    vec![0, 0] // Fallback
}

/// Convert allele indices to genotype index (diploid)
///
/// Formula for diploid: idx = a*(a+1)/2 + b where a >= b
pub fn genotype_to_index(alleles: &[usize]) -> usize {
    assert_eq!(alleles.len(), 2, "Only diploid genotypes supported");
    let a = alleles[0].max(alleles[1]);
    let b = alleles[0].min(alleles[1]);
    a * (a + 1) / 2 + b
}

/// Determine zygosity from genotype allele indices.
///
/// Returns (allele_index, zygosity) pairs where:
/// - zygosity = 1 for heterozygous (one copy)
/// - zygosity = 2 for homozygous (two copies)
pub fn determine_zygosity(gt_indices: &[Option<usize>]) -> Vec<(usize, u8)> {
    let mut allele_counts: HashMap<usize, u8> = HashMap::new();

    for &idx_opt in gt_indices {
        if let Some(idx) = idx_opt {
            *allele_counts.entry(idx).or_insert(0) += 1;
        }
    }

    allele_counts.into_iter().collect()
}

/// Information about a reference confidence block
#[derive(Debug, Clone)]
pub struct RefBlockInfo {
    /// Start position (0-based, inclusive)
    pub start: u64,
    /// End position (0-based, exclusive)
    pub end: u64,
    /// Minimum depth across the block (from MIN_DP or DP)
    pub min_dp: u32,
    /// Genotype quality
    pub gq: u32,
    /// Whether the ref block has a properly called 0/0 genotype.
    /// If false, this coverage should trigger InputNonCalled at genotyping time
    /// when trying to call 0/0 (no variant observations).
    pub is_properly_called: bool,
}

/// Check if a genotype is homozygous reference (0/0).
///
/// Returns true if all allele indices are Some(0).
pub fn is_hom_ref(genotype: &GenotypeData) -> bool {
    if genotype.allele_indices.is_empty() {
        return false;
    }
    genotype.allele_indices.iter().all(|&idx| idx == Some(0))
}

/// Check if a VCF record is a reference confidence block (gVCF ref block).
///
/// A reference block typically has:
/// - Only symbolic ALT alleles (<NON_REF>, <*>, etc.)
/// - Homozygous reference or compatible genotype (0/0, ./., ./0)
///
/// Note: GLnexus accepts all ref blocks for coverage collection, but at genotyping
/// time applies InputNonCalled logic for blocks with GT != 0/0.
pub fn is_reference_block(record: &VcfRecord) -> bool {
    // Check that all alternates are symbolic (empty after filtering)
    // Our VcfRecord already filters out symbolic alleles, so if alternates is empty
    // and there was at least one ALT in the original record, it's a ref block
    if !record.alternates.is_empty() {
        return false;
    }

    // Check genotype is ref-compatible (0/0, ./., ./0, 0/.)
    if let Some(ref gt) = record.genotype {
        let is_ref_genotype = gt.allele_indices.iter().all(|&idx| {
            match idx {
                Some(0) => true,  // Reference allele
                None => true,     // No-call (acceptable in ref blocks for coverage)
                _ => false,       // Non-reference allele
            }
        });
        return is_ref_genotype;
    }

    false
}

/// Extract reference block information from a VCF record.
///
/// Returns None if the record is not a reference block.
pub fn extract_ref_block_info(
    record: &vcf::Record,
    header: &Header,
    parsed_record: &VcfRecord,
) -> Option<RefBlockInfo> {
    if !is_reference_block(parsed_record) {
        return None;
    }

    let genotype = parsed_record.genotype.as_ref()?;

    // Get start position (already 0-based in parsed_record)
    let start = parsed_record.pos;

    // Get END position from INFO field, or use ref length
    let end = get_end_position(record, header).unwrap_or(start + parsed_record.reference.len() as u64);

    // Get MIN_DP (preferred) or DP
    let min_dp = genotype.min_dp
        .or(genotype.dp)
        .unwrap_or(0);

    // Get GQ
    let gq = genotype.gq.unwrap_or(0);

    // Check if the ref block has a properly called 0/0 genotype (not ./. or ./0)
    // GLnexus InputNonCalled logic: ref blocks with GT != 0/0 trigger no-calls
    let is_properly_called = genotype.allele_indices.iter().all(|&idx| idx == Some(0));

    Some(RefBlockInfo {
        start,
        end,
        min_dp,
        gq,
        is_properly_called,
    })
}

/// Get END position from INFO field
fn get_end_position(record: &vcf::Record, header: &Header) -> Option<u64> {
    let info = record.info();

    // Try to get END field
    if let Some(Ok(Some(value))) = info.get(header, "END")
        && let noodles::vcf::variant::record::info::field::Value::Integer(end_pos) = value {
            // VCF END is 1-based inclusive, convert to 0-based exclusive
            return Some(end_pos as u64);
        }

    None
}

/// Extract discovered allele information from a VCF record.
///
/// When `include_zero_copies` is false (default for discovery), only alleles with
/// at least one copy in the genotype are included, matching CLI behavior
/// (discovery.cc:80: `zGQ[i].copy_number(0) > 0`).
///
/// When `include_zero_copies` is true (for observation extraction), ALL alleles
/// are included because the genotyper needs to check all alleles in a record
/// for potential unification matches and genotype revision.
pub fn extract_allele_info(
    record: &VcfRecord,
    chrom_id: u32,
    sample_id: Option<Arc<str>>,
) -> Vec<DiscoveredAllele> {
    extract_allele_info_filtered(record, chrom_id, sample_id, false)
}

/// Extract allele information with explicit control over zero-copy filtering.
pub fn extract_allele_info_filtered(
    record: &VcfRecord,
    chrom_id: u32,
    sample_id: Option<Arc<str>>,
    include_zero_copies: bool,
) -> Vec<DiscoveredAllele> {
    let mut discovered = Vec::new();

    let genotype = match &record.genotype {
        Some(gt) => gt,
        None => return discovered,
    };

    // Get zygosity for each allele
    let allele_zygosity = determine_zygosity(&genotype.allele_indices);

    // Get DP and GQ (default to 0 if missing)
    let dp = genotype.dp;
    let gq = genotype.gq.unwrap_or(0);

    // Get PL for AQ calculation
    let pl = genotype.pl.as_deref().unwrap_or(&[]);
    let ploidy = genotype.allele_indices.len();

    // Process each ALT allele
    // Each alternate is (original_vcf_index, sequence) where original_vcf_index is 1-based
    for (original_idx, sequence) in record.alternates.iter() {
        // Check if this allele has any copies using the original VCF index
        let zygosity = allele_zygosity
            .iter()
            .find(|(idx, _)| *idx == *original_idx)
            .map(|(_, zyg)| *zyg);

        // Match CLI behavior (discovery.cc:80): during discovery, only include alleles
        // with at least one copy called in the genotype (zGQ[i].copy_number(0) > 0).
        // Uncalled alleles in multiallelic records should NOT be discovered, as they
        // would create spurious unification map entries at record ranges where no
        // sample actually calls the allele.
        //
        // For observation extraction (include_zero_copies=true), include ALL alleles
        // because the genotyper needs them for allele mapping and revision.
        let zygosity = match zygosity {
            Some(z) if z > 0 => z,
            _ if include_zero_copies => 0,
            _ => continue, // Skip uncalled alleles during discovery
        };

        // Calculate AQ using original index
        let aq = if pl.is_empty() {
            0
        } else {
            calculate_aq(pl, *original_idx, ploidy)
        };

        // Create AlleleKey
        let range = GenomicRange::new(
            chrom_id,
            record.pos,
            record.pos + record.reference.len() as u64,
        );
        let key = AlleleKey::new(range, sequence.clone(), false);
        let ref_seq = record.reference.clone();

        // Create DiscoveredAllele - with or without sample tracking
        let allele = if let Some(ref sid) = sample_id {
            DiscoveredAllele::new_with_sample(
                key,
                ref_seq,
                sid.clone(),
                aq,
                gq,
                zygosity,
                genotype.is_filtered,
                dp,
                genotype.pl.clone(),
                genotype.allele_indices.clone(),
                genotype.ad.clone(),
            )
        } else {
            DiscoveredAllele::new(key, ref_seq, aq, gq, zygosity, genotype.is_filtered)
        };
        discovered.push(allele);
    }

    discovered
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse_single_record(data_line: &str) -> VcfRecord {
        let text = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr21>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{data_line}\n"
        );
        let mut reader = vcf::io::Reader::new(text.as_bytes());
        let header = reader.read_header().expect("valid header");
        let mut record = vcf::Record::default();
        reader.read_record(&mut record).expect("valid record");
        VcfRecord::from_noodles(&record, &header, 0).expect("parsable record")
    }

    #[test]
    fn from_noodles_keeps_record_qual() {
        let variant = parse_single_record("chr21\t101\t.\tA\tC,<NON_REF>\t65.6\t.\t.\tGT\t0/1");
        assert_eq!(variant.qual, Some(65.6));
        let reference_block = parse_single_record("chr21\t101\t.\tA\t<NON_REF>\t.\t.\t.\tGT\t0/0");
        assert_eq!(reference_block.qual, None);
    }

    #[test]
    fn fill_ad_preserves_position_for_missing_subvalue() {
        // AD=30,.,5 must stay index-aligned: allele 2's depth is 5, not shifted onto allele 1.
        assert_eq!(fill_ad(&[Some(30), None, Some(5)]), Some(vec![30, 0, 5]));
    }

    #[test]
    fn fill_ad_all_present_including_real_zero() {
        assert_eq!(fill_ad(&[Some(10), Some(0), Some(5)]), Some(vec![10, 0, 5]));
    }

    #[test]
    fn fill_ad_negative_becomes_zero() {
        assert_eq!(fill_ad(&[Some(-1), Some(5)]), Some(vec![0, 5]));
    }

    #[test]
    fn fill_ad_all_missing_is_none() {
        assert_eq!(fill_ad(&[None, None]), None);
        assert_eq!(fill_ad(&[]), None);
    }

    #[test]
    fn fill_pl_preserves_length_for_missing_subvalue() {
        // A triallelic PL (6 genotypes) with one '.' keeps length 6 so calculate_aq infers
        // the correct allele count; the missing genotype is sentinel i32::MAX (skipped).
        let pl = fill_pl(&[Some(0), Some(10), Some(20), None, Some(30), Some(40)]).unwrap();
        assert_eq!(pl.len(), 6);
        assert_eq!(pl[3], i32::MAX);
        assert_eq!(genotype_count_to_allele_count_ploidy(pl.len(), 2), 3);
    }

    #[test]
    fn fill_pl_all_missing_is_none() {
        assert_eq!(fill_pl(&[None, None, None]), None);
        assert_eq!(fill_pl(&[]), None);
    }

    #[test]
    fn fill_sb_requires_all_four_present() {
        // Full 4-tuple -> Some, positional, unchanged.
        assert_eq!(fill_sb(&[Some(1), Some(5), Some(1), Some(4)]), Some([1, 5, 1, 4]));
        // Any missing sub-value -> whole field None (SB is all-or-nothing per sample).
        assert_eq!(fill_sb(&[Some(1), None, Some(1), Some(4)]), None);
        // Wrong arity -> None.
        assert_eq!(fill_sb(&[Some(1), Some(2), Some(3)]), None);
        assert_eq!(fill_sb(&[]), None);
    }

    #[test]
    fn test_calculate_aq_biallelic() {
        // PL for 0/0, 0/1, 1/1 = [30, 0, 20] (0/1 is best genotype)
        // This means allele 1 is called in a het genotype, so AQ should be positive
        let pl = vec![30, 0, 20];
        let aq = calculate_aq(&pl, 1, 2);
        assert!(aq > 0, "AQ should be positive for called allele");
    }

    #[test]
    fn test_determine_zygosity() {
        // 0/1 heterozygous
        let gt = vec![Some(0), Some(1)];
        let zyg = determine_zygosity(&gt);
        assert!(zyg.contains(&(0, 1)));
        assert!(zyg.contains(&(1, 1)));

        // 1/1 homozygous
        let gt = vec![Some(1), Some(1)];
        let zyg = determine_zygosity(&gt);
        assert!(zyg.contains(&(1, 2)));
    }

    #[test]
    fn test_is_symbolic() {
        assert!(is_symbolic_allele(b"<NON_REF>"));
        assert!(is_symbolic_allele(b"<*>"));
        assert!(is_symbolic_allele(b"<DEL>"));
        assert!(!is_symbolic_allele(b"ACGT"));
    }

    #[test]
    fn test_iupac_degenerate() {
        assert!(contains_iupac_degenerate(b"ACGN"));
        assert!(contains_iupac_degenerate(b"RYAC"));
        assert!(!contains_iupac_degenerate(b"ACGT"));
    }

    #[test]
    fn test_genotype_index_conversion() {
        // Diploid: 0/0=0, 0/1=1, 1/1=2, 0/2=3, 1/2=4, 2/2=5
        assert_eq!(index_to_genotype(0, 3, 2), vec![0, 0]);
        assert_eq!(index_to_genotype(1, 3, 2), vec![0, 1]);
        assert_eq!(index_to_genotype(2, 3, 2), vec![1, 1]);
        assert_eq!(index_to_genotype(3, 3, 2), vec![0, 2]);
    }

    #[test]
    fn test_genotype_data_has_min_dp() {
        // Test that GenotypeData struct has min_dp field
        let gd = GenotypeData {
            allele_indices: vec![Some(0), Some(1)],
            dp: Some(30),
            gq: Some(50),
            pl: Some(vec![30, 0, 20]),
            ad: Some(vec![15, 15]),
            sb: None,
            min_dp: Some(25),
            is_filtered: false,
        };
        assert_eq!(gd.min_dp, Some(25));
    }

    #[test]
    fn test_genotype_data_is_filtered() {
        // Test that is_filtered is properly set
        let gd = GenotypeData {
            allele_indices: vec![Some(0), Some(1)],
            dp: Some(30),
            gq: Some(50),
            pl: None,
            ad: None,
            sb: None,
            min_dp: None,
            is_filtered: true,
        };
        assert!(gd.is_filtered);
    }

    #[test]
    fn test_calculate_aq_no_pl() {
        // No PL data should return 0
        let pl: Vec<i32> = vec![];
        let aq = calculate_aq(&pl, 1, 2);
        assert_eq!(aq, 0);
    }

    #[test]
    fn test_calculate_aq_ref_allele() {
        // Reference allele (index 0) should return 0
        let pl = vec![0, 30, 60];
        let aq = calculate_aq(&pl, 0, 2);
        assert_eq!(aq, 0);
    }

    #[test]
    fn test_calculate_aq_homozygous_alt() {
        // PL for 0/0, 0/1, 1/1 = [60, 30, 0] (1/1 is best genotype)
        // Allele 1 should have high AQ
        let pl = vec![60, 30, 0];
        let aq = calculate_aq(&pl, 1, 2);
        assert!(aq > 0, "AQ should be positive for hom-alt allele");
    }

    #[test]
    fn test_genotype_count_to_allele_count() {
        // Diploid: 3 PL values -> 2 alleles
        assert_eq!(genotype_count_to_allele_count(3), 2);
        // Diploid: 6 PL values -> 3 alleles
        assert_eq!(genotype_count_to_allele_count(6), 3);
        // Diploid: 10 PL values -> 4 alleles
        assert_eq!(genotype_count_to_allele_count(10), 4);
        // Haploid: 3 PL values -> 3 alleles
        assert_eq!(genotype_count_to_allele_count_ploidy(3, 1), 3);
    }
}
