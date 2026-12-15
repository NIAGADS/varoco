//! Export utilities for discovered alleles.
//!
//! Provides CLI-compatible TSV export for debugging.

use crate::allele_map::MergedAllele;
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Write discovered alleles to TSV format compatible with GLnexus CLI output.
///
/// Format matches CLI's discovered_alleles.tsv:
/// chrom, pos, ref_allele, alt_allele, is_ref, all_filtered, top_AQ_count, max_AQ, top_AQ_values, copy_number, in_target_chrom, in_target_start, in_target_end
///
/// Note: CLI uses 0-based positions in TSV output.
pub fn write_discovered_alleles_tsv<P: AsRef<Path>>(
    alleles: &[MergedAllele],
    path: P,
    chrom_name: &str,
    region_start: u64,
    region_end: u64,
    min_gq: u32,
) -> Result<()> {
    let path = path.as_ref();
    let file = File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut writer = BufWriter::new(file);

    // Write header
    writeln!(
        writer,
        "chrom\tpos\tref_len\tref_allele\talt_allele\tis_ref\tall_filtered\ttop_AQ_count\tmax_AQ\ttop_AQ_values\tcopy_number\tin_target_chrom\tin_target_start\tin_target_end"
    )?;

    for allele in alleles {
        // Position (0-based, matching CLI TSV output)
        let pos = allele.range.start;

        // Reference length (end - start)
        let ref_len = allele.range.end - allele.range.start;

        // REF or ALT allele
        let (ref_str, alt_str) = if allele.is_ref {
            // REF allele: ref_allele = sequence, alt_allele = sequence (same)
            let seq = String::from_utf8_lossy(&allele.ref_seq);
            (seq.to_string(), seq.to_string())
        } else {
            // ALT allele: ref_allele = "?", alt_allele = sequence
            ("?".to_string(), String::from_utf8_lossy(&allele.sequence).to_string())
        };

        // is_ref flag
        let is_ref = if allele.is_ref { "Y" } else { "N" };

        // all_filtered flag
        let all_filtered = if allele.all_filtered { "Y" } else { "N" };

        // Top AQ values
        let top_aq_values: Vec<i32> = allele.top_aq.scores().iter()
            .filter(|&&v| v >= 0)
            .copied()
            .collect();
        let top_aq_count = top_aq_values.len();
        let max_aq = top_aq_values.first().copied().unwrap_or(0);
        let top_aq_str = top_aq_values
            .iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(",");

        // Copy number from zygosity_gq matrix
        let copy_number = allele.zygosity_gq.copy_number(min_gq);

        // Write row
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            chrom_name,
            pos,
            ref_len,
            ref_str,
            alt_str,
            is_ref,
            all_filtered,
            top_aq_count,
            max_aq,
            if top_aq_str.is_empty() { "0".to_string() } else { top_aq_str },
            copy_number,
            chrom_name,
            region_start,
            region_end
        )?;
    }

    writer.flush()?;
    Ok(())
}

/// Entry in the unification map: original allele form -> unified index.
#[derive(Debug, Clone)]
pub struct UnificationMapEntry {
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

/// Write unification map to TSV format.
///
/// Format (CLI-compatible for genotype lookup):
/// chrom_id, site_pos, site_end, unified_idx, original_pos, original_end, original_alt
///
/// This enables the simulator to do exact lookups matching CLI behavior.
/// For each unified allele at a site, lists all original discovery forms
/// that minimized to that allele.
pub fn write_unification_map_tsv<P: AsRef<Path>>(
    entries: &[UnificationMapEntry],
    path: P,
    chrom_name: &str,
) -> Result<()> {
    let path = path.as_ref();
    let file = File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut writer = BufWriter::new(file);

    // Write header
    writeln!(
        writer,
        "chrom\tsite_pos\tsite_end\tunified_idx\toriginal_pos\toriginal_end\toriginal_alt"
    )?;

    for entry in entries {
        let alt_str = String::from_utf8_lossy(&entry.original_alt);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            chrom_name,
            entry.site_pos,
            entry.site_end,
            entry.unified_idx,
            entry.original_pos,
            entry.original_end,
            alt_str
        )?;
    }

    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::{GenomicRange, TopAQ, ZygosityGQ};
    use tempfile::tempdir;

    #[test]
    fn test_write_discovered_alleles_tsv() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("test_alleles.tsv");

        // Create test alleles
        let mut top_aq = TopAQ::new();
        top_aq.add(100);
        top_aq.add(50);

        let mut zygosity_gq = ZygosityGQ::new();
        zygosity_gq.add(30, 1); // het at GQ 30

        let alleles = vec![
            MergedAllele {
                range: GenomicRange::new(0, 100, 101),
                sequence: b"G".to_vec(),
                ref_seq: b"A".to_vec(),
                is_ref: false,
                top_aq: top_aq.clone(),
                zygosity_gq: zygosity_gq.clone(),
                all_filtered: false,
                sample_count: 2,
                sample_observations: vec![],
                originals: vec![],
            },
            MergedAllele {
                range: GenomicRange::new(0, 100, 101),
                sequence: b"A".to_vec(),
                ref_seq: b"A".to_vec(),
                is_ref: true,
                top_aq: TopAQ::new(),
                zygosity_gq: ZygosityGQ::new(),
                all_filtered: false,
                sample_count: 10,
                sample_observations: vec![],
                originals: vec![],
            },
        ];

        write_discovered_alleles_tsv(&alleles, &path, "chr1", 0, 1000, 0).unwrap();

        // Verify file exists and has content
        let content = std::fs::read_to_string(&path).unwrap();
        assert!(content.contains("chrom\tpos\tref_len\tref_allele"));
        assert!(content.contains("chr1\t100\t1\t?\tG\tN")); // ALT allele with ref_len=1
        assert!(content.contains("chr1\t100\t1\tA\tA\tY")); // REF allele with ref_len=1
    }
}
