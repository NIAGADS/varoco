//! Arrow schema definitions for unified allele storage.
//!
//! Genotypes use the columnar/nested format (`columnar_genotypes_schema`): one row per
//! site with FixedSizeList arrays for all samples, which enables vectorized SIMD
//! operations and is 10-100x more efficient for whole-cohort analysis.

use arrow::array::{
    ArrayRef, BinaryBuilder, Float64Builder, Int32Builder, ListBuilder,
    RecordBatch, StringBuilder, UInt32Builder, UInt64Builder,
};
use arrow::datatypes::{DataType, Field, Schema};
use glnexus_core::types::UnifiedSite;
use std::sync::Arc;

/// Create the Arrow schema for unified sites
pub fn unified_site_schema() -> Schema {
    Schema::new(vec![
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
        Field::new("ref_allele", DataType::Binary, false),
        Field::new(
            "alt_alleles",
            DataType::List(Arc::new(Field::new("item", DataType::Binary, false))),
            false,
        ),
        Field::new("allele_count", DataType::UInt32, false),
        // Population genetics fields
        Field::new("an", DataType::UInt32, false), // Allele Number (total called alleles)
        Field::new(
            "ac",
            DataType::List(Arc::new(Field::new("item", DataType::UInt32, false))),
            false,
        ), // Allele Counts (per ALT allele)
        Field::new(
            "af",
            DataType::List(Arc::new(Field::new("item", DataType::Float64, false))),
            false,
        ), // Allele Frequencies (per ALT allele)
        Field::new("sample_count", DataType::UInt32, false), // Number of samples with genotypes
        Field::new("monoallelic", DataType::Boolean, false), // Whether this is a monoallelic (het-only) site
        Field::new("lost_allele_frequency", DataType::Float64, false),
        // Per-site unification map (C++ us.unification): four parallel lists, one entry
        // per (orig_pos, orig_end, orig_alt, unified_idx) tuple, same length row-for-row.
        Field::new(
            "unif_orig_pos",
            DataType::List(Arc::new(Field::new("item", DataType::UInt64, false))),
            false,
        ),
        Field::new(
            "unif_orig_end",
            DataType::List(Arc::new(Field::new("item", DataType::UInt64, false))),
            false,
        ),
        Field::new(
            "unif_orig_alt",
            DataType::List(Arc::new(Field::new("item", DataType::Binary, false))),
            false,
        ),
        Field::new(
            "unif_unified_idx",
            DataType::List(Arc::new(Field::new("item", DataType::UInt32, false))),
            false,
        ),
        Field::new("qual", DataType::Int32, false),
    ])
}

/// Create the Arrow schema for individual alleles (for detailed analysis)
pub fn allele_schema() -> Schema {
    Schema::new(vec![
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
        Field::new("sequence", DataType::Binary, false),
        Field::new("is_ref", DataType::Boolean, false),
        Field::new("sample_count", DataType::UInt32, false),
        Field::new("best_aq", DataType::Int32, false),
        Field::new("second_aq", DataType::Int32, false),
        Field::new("copy_number", DataType::UInt64, false),
        Field::new("all_filtered", DataType::Boolean, false),
    ])
}

/// Create a RecordBatch from unified sites
pub fn create_unified_site_batch(sites: &[UnifiedSite]) -> arrow::error::Result<RecordBatch> {
    create_unified_site_batch_with_cache(sites, None)
}

/// As `create_unified_site_batch`, but when `cached_stats = Some((an, sample_count))`
/// the per-site AN and sample_count are read from those slices (indexed by site
/// position) instead of recomputed via `site.an()` / `site.sample_count()`. The
/// streaming genotyper clears `sample_genotypes` per bucket, so it MUST pass the
/// cache (computed while that bucket was resident); the load-all path passes `None`.
///
/// Precondition: when `Some`, both slices MUST have length `== sites.len()`
/// (they are indexed by site position); a shorter slice panics. The in-tree
/// caller `UnifiedAlleleStore::save_parquet` enforces this with a length filter.
pub fn create_unified_site_batch_with_cache(
    sites: &[UnifiedSite],
    cached_stats: Option<(&[u32], &[u32])>,
) -> arrow::error::Result<RecordBatch> {
    let schema = Arc::new(unified_site_schema());

    let mut chrom_id_builder = UInt32Builder::with_capacity(sites.len());
    let mut start_builder = UInt64Builder::with_capacity(sites.len());
    let mut end_builder = UInt64Builder::with_capacity(sites.len());
    let mut ref_allele_builder = BinaryBuilder::with_capacity(sites.len(), sites.len() * 10);

    // List builder for alt alleles - must match schema with non-nullable inner field
    let alt_alleles_field = Arc::new(Field::new("item", DataType::Binary, false));
    let mut alt_alleles_builder =
        ListBuilder::new(BinaryBuilder::new()).with_field(alt_alleles_field);

    let mut allele_count_builder = UInt32Builder::with_capacity(sites.len());
    let mut an_builder = UInt32Builder::with_capacity(sites.len());

    // List builder for AC (allele counts)
    let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
    let mut ac_builder = ListBuilder::new(UInt32Builder::new()).with_field(ac_field);

    // List builder for AF (allele frequencies)
    let af_field = Arc::new(Field::new("item", DataType::Float64, false));
    let mut af_builder = ListBuilder::new(Float64Builder::new()).with_field(af_field);

    let mut sample_count_builder = UInt32Builder::with_capacity(sites.len());
    let mut monoallelic_builder = arrow::array::BooleanBuilder::with_capacity(sites.len());
    let mut lost_allele_frequency_builder = Float64Builder::with_capacity(sites.len());
    let mut qual_builder = Int32Builder::with_capacity(sites.len());

    let unif_pos_field = Arc::new(Field::new("item", DataType::UInt64, false));
    let mut unif_orig_pos_builder = ListBuilder::new(UInt64Builder::new()).with_field(unif_pos_field);
    let unif_end_field = Arc::new(Field::new("item", DataType::UInt64, false));
    let mut unif_orig_end_builder = ListBuilder::new(UInt64Builder::new()).with_field(unif_end_field);
    let unif_alt_field = Arc::new(Field::new("item", DataType::Binary, false));
    let mut unif_orig_alt_builder = ListBuilder::new(BinaryBuilder::new()).with_field(unif_alt_field);
    let unif_idx_field = Arc::new(Field::new("item", DataType::UInt32, false));
    let mut unif_unified_idx_builder = ListBuilder::new(UInt32Builder::new()).with_field(unif_idx_field);

    for (i, site) in sites.iter().enumerate() {
        chrom_id_builder.append_value(site.range.chrom_id);
        start_builder.append_value(site.range.start);
        end_builder.append_value(site.range.end);
        ref_allele_builder.append_value(&site.ref_allele);

        // Add alt alleles as a list
        for alt in &site.alt_alleles {
            alt_alleles_builder.values().append_value(alt);
        }
        alt_alleles_builder.append(true);

        allele_count_builder.append_value(site.allele_count() as u32);

        // Add AN (allele number)
        let an = match cached_stats {
            Some((an_cache, _)) => an_cache[i],
            None => site.an(),
        };
        an_builder.append_value(an);

        // Add AC (allele counts for ALT alleles only) - use stored copy counts
        for count in &site.allele_copy_counts {
            ac_builder.values().append_value(*count as u32);
        }
        ac_builder.append(true);

        // Add AF (allele frequencies for ALT alleles only) - use stored frequencies
        for freq in &site.allele_frequencies {
            af_builder.values().append_value(*freq);
        }
        af_builder.append(true);

        // Add sample count
        let sc = match cached_stats {
            Some((_, sc_cache)) => sc_cache[i],
            None => site.sample_count() as u32,
        };
        sample_count_builder.append_value(sc);

        // Add monoallelic flag
        monoallelic_builder.append_value(site.monoallelic);

        // Add lost allele frequency (C++ us.lost_allele_frequency)
        lost_allele_frequency_builder.append_value(site.lost_allele_frequency);

        qual_builder.append_value(site.qual);

        // Flatten the map to (orig_pos, orig_end, orig_alt, unified_idx) tuples and sort
        // so output is deterministic regardless of HashMap iteration order. The four lists
        // stay length-aligned row-for-row.
        let mut unif_entries: Vec<(u64, u64, &[u8], u32)> = Vec::new();
        for ((orig_pos, orig_end), forms) in &site.unification {
            for (orig_alt, unified_idx) in forms {
                unif_entries.push((*orig_pos, *orig_end, orig_alt.as_slice(), *unified_idx));
            }
        }
        unif_entries.sort_by(|a, b| (a.0, a.1, a.2, a.3).cmp(&(b.0, b.1, b.2, b.3)));
        for (orig_pos, orig_end, orig_alt, unified_idx) in unif_entries {
            unif_orig_pos_builder.values().append_value(orig_pos);
            unif_orig_end_builder.values().append_value(orig_end);
            unif_orig_alt_builder.values().append_value(orig_alt);
            unif_unified_idx_builder.values().append_value(unified_idx);
        }
        unif_orig_pos_builder.append(true);
        unif_orig_end_builder.append(true);
        unif_orig_alt_builder.append(true);
        unif_unified_idx_builder.append(true);
    }

    let columns: Vec<ArrayRef> = vec![
        Arc::new(chrom_id_builder.finish()),
        Arc::new(start_builder.finish()),
        Arc::new(end_builder.finish()),
        Arc::new(ref_allele_builder.finish()),
        Arc::new(alt_alleles_builder.finish()),
        Arc::new(allele_count_builder.finish()),
        Arc::new(an_builder.finish()),
        Arc::new(ac_builder.finish()),
        Arc::new(af_builder.finish()),
        Arc::new(sample_count_builder.finish()),
        Arc::new(monoallelic_builder.finish()),
        Arc::new(lost_allele_frequency_builder.finish()),
        Arc::new(unif_orig_pos_builder.finish()),
        Arc::new(unif_orig_end_builder.finish()),
        Arc::new(unif_orig_alt_builder.finish()),
        Arc::new(unif_unified_idx_builder.finish()),
        Arc::new(qual_builder.finish()),
    ];

    RecordBatch::try_new(schema, columns)
}

/// Schema for chromosome mapping table
pub fn chrom_map_schema() -> Schema {
    Schema::new(vec![
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("chrom_name", DataType::Utf8, false),
    ])
}

/// Create a chromosome mapping batch
pub fn create_chrom_map_batch(
    chrom_map: &std::collections::HashMap<u32, String>,
) -> arrow::error::Result<RecordBatch> {
    let schema = Arc::new(chrom_map_schema());

    let mut id_builder = UInt32Builder::with_capacity(chrom_map.len());
    let mut name_builder = StringBuilder::with_capacity(chrom_map.len(), chrom_map.len() * 10);

    // Sort by ID for consistent ordering
    let mut entries: Vec<_> = chrom_map.iter().collect();
    entries.sort_by_key(|(id, _)| *id);

    for (id, name) in entries {
        id_builder.append_value(*id);
        name_builder.append_value(name);
    }

    let columns: Vec<ArrayRef> = vec![
        Arc::new(id_builder.finish()),
        Arc::new(name_builder.finish()),
    ];

    RecordBatch::try_new(schema, columns)
}

// =============================================================================
// COLUMNAR GENOTYPE SCHEMA (FixedSizeList for vectorized operations)
// =============================================================================

/// Schema for columnar genotypes - one row per site with sample block arrays.
///
/// This format is optimized for both analytics AND extraction:
/// - Sample blocks enable efficient sample subsetting (read only needed blocks)
/// - FixedSizeList enables SIMD vectorized operations
/// - Packed dp_gq reduces storage by ~30%
/// - No chrom_id (chromosome identified by parquet filename)
/// - Row groups by genomic region enable efficient region queries
///
/// Storage per site (with N samples, B blocks):
/// - start: 8 bytes
/// - end: 8 bytes
/// - gt_block_0..B: N × 2 bytes (packed u16 genotypes)
/// - dp_gq_block_0..B: N × 2 bytes (packed dp+gq)
/// - rnc_block_0..B: N × 2 bytes (packed per-haplotype RNC)
///
/// Total: ~16 + 6N bytes per site
///
/// For 100k samples: ~600KB per site
pub fn columnar_genotypes_schema(num_samples: usize, samples_per_block: usize) -> Schema {
    let num_blocks = num_sample_blocks(num_samples, samples_per_block);
    let mut fields = vec![
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
    ];

    // Add sample blocks
    for block_idx in 0..num_blocks {
        let block_start = block_idx * samples_per_block;
        let block_end = ((block_idx + 1) * samples_per_block).min(num_samples);
        let block_size = (block_end - block_start) as i32;

        // GT block: packed genotypes (u16)
        fields.push(Field::new(
            format!("gt_block_{}", block_idx),
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt16, false)),
                block_size,
            ),
            false,
        ));

        // DP+GQ block: packed depth+quality (u16)
        fields.push(Field::new(
            format!("dp_gq_block_{}", block_idx),
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt16, false)),
                block_size,
            ),
            false,
        ));

        // RNC block: packed per-haplotype reason-for-no-call (u16)
        fields.push(Field::new(
            format!("rnc_block_{}", block_idx),
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt16, false)),
                block_size,
            ),
            false,
        ));
    }

    Schema::new(fields)
}

/// Legacy schema for backward compatibility (single array per field).
/// Use columnar_genotypes_schema for new code.
pub fn columnar_genotypes_schema_legacy(num_samples: i32) -> Schema {
    Schema::new(vec![
        Field::new("chrom_id", DataType::UInt32, false),
        Field::new("start", DataType::UInt64, false),
        Field::new("end", DataType::UInt64, false),
        // FixedSizeList of packed genotypes (u16) - one per sample
        Field::new(
            "gt",
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt16, false)),
                num_samples,
            ),
            false,
        ),
        // FixedSizeList of read depths (u16) - one per sample
        Field::new(
            "dp",
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt16, true)),
                num_samples,
            ),
            false,
        ),
        // FixedSizeList of genotype qualities (u8) - one per sample
        Field::new(
            "gq",
            DataType::FixedSizeList(
                Arc::new(Field::new("item", DataType::UInt8, true)),
                num_samples,
            ),
            false,
        ),
    ])
}

// =============================================================================
// PACKED DP+GQ FORMAT
// =============================================================================

/// Constants and utilities for packed DP+GQ format.
///
/// Packs depth (DP) and genotype quality (GQ) into a single u16:
/// - Bits 0-6 (7 bits): GQ (0-99, 127 = missing)
/// - Bits 7-15 (9 bits): DP (0-511, 511 = missing)
///
/// This reduces storage by ~30% compared to separate u16+u8 fields.
pub mod dp_gq_packed {
    /// Missing DP marker (9-bit max)
    pub const MISSING_DP: u16 = 0x1FF; // 511
    /// Missing GQ marker (7-bit max)
    pub const MISSING_GQ: u8 = 0x7F; // 127
    /// Fully missing DP+GQ packed value
    pub const MISSING: u16 = (MISSING_DP << 7) | (MISSING_GQ as u16);

    /// Pack DP and GQ into a single u16.
    ///
    /// DP is capped at 510 (511 = missing), GQ at 99 (127 = missing).
    #[inline]
    pub fn pack(dp: Option<u16>, gq: Option<u8>) -> u16 {
        let dp_val = match dp {
            Some(d) => d.min(510),
            None => MISSING_DP,
        };
        let gq_val = match gq {
            Some(g) => g.min(99),
            None => MISSING_GQ,
        };
        (dp_val << 7) | (gq_val as u16 & 0x7F)
    }

    /// Unpack DP from packed DP+GQ value.
    #[inline]
    pub fn unpack_dp(packed: u16) -> Option<u16> {
        let dp = packed >> 7;
        if dp == MISSING_DP { None } else { Some(dp) }
    }

    /// Unpack GQ from packed DP+GQ value.
    #[inline]
    pub fn unpack_gq(packed: u16) -> Option<u8> {
        let gq = (packed & 0x7F) as u8;
        if gq == MISSING_GQ { None } else { Some(gq) }
    }

    /// Unpack both DP and GQ from packed value.
    #[inline]
    pub fn unpack(packed: u16) -> (Option<u16>, Option<u8>) {
        (unpack_dp(packed), unpack_gq(packed))
    }

    /// Check if DP is missing.
    #[inline]
    pub fn has_missing_dp(packed: u16) -> bool {
        (packed >> 7) == MISSING_DP
    }

    /// Check if GQ is missing.
    #[inline]
    pub fn has_missing_gq(packed: u16) -> bool {
        (packed & 0x7F) as u8 == MISSING_GQ
    }
}

/// Packed per-haplotype "Reason for No Call" (RNC), mirroring the C++ GLnexus
/// FORMAT/RNC field (Number=2). Each diploid sample carries two reason
/// characters, one per haplotype, packed into a single u16.
///
/// Byte layout matches the genotype packing in the columnar genotyper: the
/// reason for the low-byte allele is stored in the low byte, and the reason for
/// the high-byte allele in the high byte. Reason characters follow the GLnexus
/// convention: `.`=called (N_A), `M`=MissingData, `P`=PartialData,
/// `D`=InsufficientDepth, `-`=LostDeletion, `L`=LostAllele, `U`=UnphasedVariants,
/// `O`=OverlappingVariants, `1`=MonoallelicSite, `I`=InputNonCalled.
pub mod rnc_packed {
    /// Default packed value: both haplotypes MissingData ('M','M'), matching the
    /// C++ `one_call` default RNC of `NoCallReason::MissingData`.
    pub const MISSING: u16 = (b'M' as u16) << 8 | (b'M' as u16);

    /// Pack two reason characters (one per haplotype) into a u16.
    #[inline]
    pub fn pack(r0: char, r1: char) -> u16 {
        (r0 as u8 as u16) | ((r1 as u8 as u16) << 8)
    }

    /// Unpack a packed RNC value into its two reason characters.
    #[inline]
    pub fn unpack(packed: u16) -> (char, char) {
        ((packed & 0xFF) as u8 as char, ((packed >> 8) & 0xFF) as u8 as char)
    }
}

/// Debug-only per-sample provenance: which branch of the columnar genotyper
/// produced a sample's call. RNC records the *reason* a haplotype was no-called,
/// but for an emitted call RNC is just N_A and carries no branch information;
/// provenance fills that gap for debugging algorithm divergences. Only emitted
/// when provenance is explicitly enabled (it is not part of production output).
///
/// Constants live in `glnexus-core`; re-exported here so existing
/// `schema::provenance::*` references keep resolving unchanged.
pub use glnexus_core::provenance;

// =============================================================================
// SAMPLE BLOCK CONFIGURATION
// =============================================================================

/// Default number of samples per block for columnar storage.
///
/// Sample blocks enable efficient sample subsetting - only the needed blocks
/// are read from parquet. 1000 samples per block provides good balance between
/// granularity and overhead.
pub const DEFAULT_SAMPLES_PER_BLOCK: usize = 1000;

/// Calculate the number of sample blocks needed for a given sample count.
#[inline]
pub fn num_sample_blocks(num_samples: usize, samples_per_block: usize) -> usize {
    num_samples.div_ceil(samples_per_block)
}

// =============================================================================
// DATAFUSION UDF HELPERS FOR GENOTYPE ANALYSIS
// =============================================================================

/// Constants for packed genotype format
pub mod gt_packed {
    /// Missing allele marker
    pub const MISSING_ALLELE: u8 = 255;
    /// Completely missing genotype (./.)
    pub const MISSING_GT: u16 = 0xFFFF;
    /// Homozygous reference (0/0)
    pub const HOM_REF: u16 = 0x0000;

    /// Check if packed GT is heterozygous
    #[inline]
    pub fn is_het(gt: u16) -> bool {
        let a1 = (gt & 0xFF) as u8;
        let a2 = ((gt >> 8) & 0xFF) as u8;
        a1 != MISSING_ALLELE && a2 != MISSING_ALLELE && a1 != a2
    }

    /// Check if packed GT is homozygous alt
    #[inline]
    pub fn is_hom_alt(gt: u16) -> bool {
        let a1 = (gt & 0xFF) as u8;
        let a2 = ((gt >> 8) & 0xFF) as u8;
        a1 != MISSING_ALLELE && a1 == a2 && a1 > 0
    }

    /// Check if packed GT is homozygous ref
    #[inline]
    pub fn is_hom_ref(gt: u16) -> bool {
        gt == HOM_REF
    }

    /// Check if packed GT has any missing allele
    #[inline]
    pub fn has_missing(gt: u16) -> bool {
        (gt & 0xFF) == MISSING_ALLELE as u16 || ((gt >> 8) & 0xFF) == MISSING_ALLELE as u16
    }

    /// Count copies of a specific allele in packed GT
    #[inline]
    pub fn allele_dosage(gt: u16, allele: u8) -> u8 {
        let a1 = (gt & 0xFF) as u8;
        let a2 = ((gt >> 8) & 0xFF) as u8;
        let mut count = 0u8;
        if a1 == allele { count += 1; }
        if a2 == allele { count += 1; }
        count
    }

    /// Get allele 1 from packed GT (returns None if missing)
    #[inline]
    pub fn allele1(gt: u16) -> Option<u8> {
        let a = (gt & 0xFF) as u8;
        if a == MISSING_ALLELE { None } else { Some(a) }
    }

    /// Get allele 2 from packed GT (returns None if missing)
    #[inline]
    pub fn allele2(gt: u16) -> Option<u8> {
        let a = ((gt >> 8) & 0xFF) as u8;
        if a == MISSING_ALLELE { None } else { Some(a) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::GenomicRange;

    #[test]
    fn test_rnc_packed_roundtrip() {
        for (r0, r1) in [('.', '.'), ('D', '.'), ('.', 'D'), ('L', '-'), ('M', 'M'), ('O', '1')]
        {
            assert_eq!(rnc_packed::unpack(rnc_packed::pack(r0, r1)), (r0, r1));
        }
        // Default matches the C++ one_call default of MissingData on both haplotypes.
        assert_eq!(rnc_packed::unpack(rnc_packed::MISSING), ('M', 'M'));
    }

    #[test]
    fn test_create_unified_site_batch() {
        let sites = vec![
            UnifiedSite {
                range: GenomicRange::new(1, 100, 101),
                ref_allele: b"A".to_vec(),
                alt_alleles: vec![b"G".to_vec(), b"T".to_vec()],
                allele_frequencies: vec![0.1, 0.05],
                allele_qualities: vec![30, 25],
                allele_copy_counts: vec![10, 5],
                lost_allele_frequency: 0.0,
                total_samples: 50,
                qual: 30,
                sample_genotypes: Vec::new(),
                record_views: Vec::new(),
                monoallelic: false,
                unification: std::collections::HashMap::new(),
            },
            UnifiedSite {
                range: GenomicRange::new(1, 200, 201),
                ref_allele: b"C".to_vec(),
                alt_alleles: vec![b"A".to_vec()],
                allele_frequencies: vec![0.2],
                allele_qualities: vec![40],
                allele_copy_counts: vec![20],
                lost_allele_frequency: 0.0,
                total_samples: 50,
                qual: 40,
                sample_genotypes: Vec::new(),
                record_views: Vec::new(),
                monoallelic: false,
                unification: std::collections::HashMap::new(),
            },
        ];

        let batch = create_unified_site_batch(&sites).unwrap();

        assert_eq!(batch.num_rows(), 2);
        // 17 columns: chrom_id, start, end, ref_allele, alt_alleles, allele_count, an, ac,
        // af, sample_count, monoallelic, lost_allele_frequency, the 4 unification lists
        // (unif_orig_pos, unif_orig_end, unif_orig_alt, unif_unified_idx), then qual.
        assert_eq!(batch.num_columns(), 17);
    }

    #[test]
    fn unified_site_batch_uses_cached_stats_when_present() {
        use glnexus_core::types::{GenomicRange, UnifiedSite};
        use arrow::array::UInt32Array;

        let site = UnifiedSite::new(GenomicRange { chrom_id: 0, start: 100, end: 101 }, b"A".to_vec());

        // Fallback: no cache → AN column == site.an() (0 for a fresh site).
        let batch = create_unified_site_batch_with_cache(std::slice::from_ref(&site), None).unwrap();
        let an = batch.column(6).as_any().downcast_ref::<UInt32Array>().unwrap();
        assert_eq!(an.value(0), site.an(), "fallback path must call site.an()");

        // Cache present → AN/sample_count columns read the override.
        let batch = create_unified_site_batch_with_cache(&[site], Some((&[42u32], &[7u32]))).unwrap();
        let an = batch.column(6).as_any().downcast_ref::<UInt32Array>().unwrap();
        let sc = batch.column(9).as_any().downcast_ref::<UInt32Array>().unwrap();
        assert_eq!(an.value(0), 42, "cached AN must override");
        assert_eq!(sc.value(0), 7, "cached sample_count must override");
    }

    #[test]
    fn laf_written_to_unified_site_batch() {
        // lost_allele_frequency must round out to the parquet batch (column index 11).
        let site = UnifiedSite::with_metadata(
            GenomicRange::new(1, 100, 101),
            b"A".to_vec(),
            vec![b"G".to_vec()],
            vec![0.1],   // allele_frequencies
            vec![30],    // allele_qualities
            vec![5],     // allele_copy_counts
            0.3,         // lost_allele_frequency
            50,          // total_samples
        );
        let batch = create_unified_site_batch(&[site]).unwrap();
        assert_eq!(batch.num_columns(), 17, "lost_allele_frequency + qual columns");
        let laf = batch
            .column(11)
            .as_any()
            .downcast_ref::<arrow::array::Float64Array>()
            .expect("col 11 is Float64");
        assert!((laf.value(0) - 0.3).abs() < 1e-9, "laf was {}", laf.value(0));
    }

    #[test]
    fn unification_map_written_to_unified_site_batch() {
        use glnexus_core::types::{GenomicRange, UnificationMap, UnifiedSite};
        use arrow::array::{Array, AsArray};
        use std::collections::HashMap;

        // Two ranges; one range carries two forms. Flattened+sorted by
        // (orig_pos, orig_end, orig_alt, unified_idx): (100,101,"A",1) <
        // (100,101,"AT",2) < (200,205,"G",3).
        let mut unification: UnificationMap = HashMap::new();
        unification.insert((100, 101), vec![(b"A".to_vec(), 1), (b"AT".to_vec(), 2)]);
        unification.insert((200, 205), vec![(b"G".to_vec(), 3)]);
        let mut site =
            UnifiedSite::new(GenomicRange { chrom_id: 0, start: 100, end: 101 }, b"A".to_vec());
        site.unification = unification;

        let batch = create_unified_site_batch(&[site]).unwrap();
        assert_eq!(batch.num_columns(), 17, "4 unification columns (12-15) + qual (16)");

        let pos = batch.column(12).as_list::<i32>();
        let end = batch.column(13).as_list::<i32>();
        let alt = batch.column(14).as_list::<i32>();
        let idx = batch.column(15).as_list::<i32>();

        let pos_arr = pos.value(0);
        let pos_vals = pos_arr.as_primitive::<arrow::datatypes::UInt64Type>();
        let end_arr = end.value(0);
        let end_vals = end_arr.as_primitive::<arrow::datatypes::UInt64Type>();
        let alt_arr = alt.value(0);
        let alt_vals = alt_arr.as_binary::<i32>();
        let idx_arr = idx.value(0);
        let idx_vals = idx_arr.as_primitive::<arrow::datatypes::UInt32Type>();

        assert_eq!((0..pos_vals.len()).map(|k| pos_vals.value(k)).collect::<Vec<_>>(), vec![100, 100, 200]);
        assert_eq!((0..end_vals.len()).map(|k| end_vals.value(k)).collect::<Vec<_>>(), vec![101, 101, 205]);
        assert_eq!(
            (0..alt_vals.len()).map(|k| alt_vals.value(k).to_vec()).collect::<Vec<_>>(),
            vec![b"A".to_vec(), b"AT".to_vec(), b"G".to_vec()]
        );
        assert_eq!((0..idx_vals.len()).map(|k| idx_vals.value(k)).collect::<Vec<_>>(), vec![1, 2, 3]);
    }

    #[test]
    fn qual_written_to_unified_site_batch() {
        // site.qual (max AQ across ALTs) must round out to the parquet batch as the last
        // column (index 16), Int32. C++ genotyper.cc:908 emits this as VCF QUAL.
        let site = UnifiedSite {
            range: GenomicRange::new(1, 100, 101),
            ref_allele: b"A".to_vec(),
            alt_alleles: vec![b"G".to_vec()],
            allele_frequencies: vec![0.1],
            allele_qualities: vec![142],
            allele_copy_counts: vec![5],
            lost_allele_frequency: 0.0,
            total_samples: 50,
            qual: 142,
            sample_genotypes: Vec::new(),
            record_views: Vec::new(),
            monoallelic: false,
            unification: std::collections::HashMap::new(),
        };
        let batch = create_unified_site_batch(&[site]).unwrap();
        assert_eq!(batch.num_columns(), 17, "qual column appended (16 -> 17)");
        let qual = batch
            .column(16)
            .as_any()
            .downcast_ref::<arrow::array::Int32Array>()
            .expect("col 16 is Int32");
        assert_eq!(qual.value(0), 142);
    }
}
