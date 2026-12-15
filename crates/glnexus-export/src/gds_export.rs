//! Adapter: two independent parquet passes over the store -> glnexus_gds streaming SeqArray writer.
//! Pass 1 streams `unified_sites.parquet` into the O(variants) metadata columns; Pass 2 opens a
//! second, independent scan of `genotypes_columnar.parquet` and streams the bit2 genotype elements
//! site-by-site. Peak RAM is O(variants), never the site x sample matrix.
//!
//! `annotation/format/GQ` rides Pass 2 rather than adding a pass of its own: `Call.gq` is already
//! decoded there and used to be discarded, so the pass spills the GQ column through the output
//! codec into scratch and the leaf copies those bytes verbatim. `annotation/format/AD` (only under
//! `--liftover-fields`) scans `format_fields.parquet` alone. The genotype matrix is therefore still
//! read exactly ONCE, as before either field existed.
use anyhow::Result;
use glnexus_gds::{
    Codec, FormatFieldSource, FormatOutputs, GdsCall, GdsSiteMeta, GenotypePass, GenotypeSource,
    encode_genotype_layers, write_seqarray,
};
use std::path::Path;

use crate::SiteMeta;
use crate::decode::RegionSlice;
use crate::decode::{
    SiteMetaIter, decode_ad_row_projected, decode_calls, decode_calls_projected, open_ad_sidecar,
    open_genotypes, read_geno_start_end, read_start_end,
};
use crate::region::RegionFilter;
use crate::samples::SampleSelection;
use crate::store_dir::StoreDir;

fn site_to_meta(site: SiteMeta) -> GdsSiteMeta {
    GdsSiteMeta {
        position_1based: (site.start + 1) as i32,
        ref_allele: site.ref_allele,
        alt_alleles: site.alt_alleles,
        af: site.af,
        monoallelic: site.monoallelic,
        qual: site.qual,
    }
}

/// Stream a SeqArray GDS from the two positionally-paired parquet files with peak RAM O(variants).
///
/// Pass 1 (`sites`) drains `unified_sites.parquet` into the metadata columns. Pass 2 (the
/// `GenotypeSource`, run lazily inside `write_seqarray`) opens `genotypes_columnar.parquet` as a
/// second independent scan and emits each site's bit2 genotype elements. The two passes read
/// different files through separate handles; the per-row `start + 1 == positions[idx]` check catches
/// any pairing drift between them, and the final `idx == layer_counts.len()` guards against a
/// genotype/site row-count disagreement.
///
/// `slice`/`filter` are `None` for a whole-store export. For a region export (both `Some`), `slice`
/// prunes both passes to the region's rows (Pass 1 by `site_rows` offset/limit, Pass 2 by
/// `geno_row_groups`) and `filter` drops the boundary rows over-included by the coarse slice; both
/// passes apply the identical predicate so they stay in lockstep.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_gds(
    store: &StoreDir,
    contig: &str,
    output: &Path,
    sample_names: &[String],
    compression: Codec,
    slice: Option<RegionSlice>,
    filter: Option<RegionFilter>,
    selection: Option<&SampleSelection>,
    glnexus_af: bool,
    liftover_fields: bool,
) -> Result<()> {
    // Pass 2's producers must own their store, and S3 input is verified only for bcf/vcf/vcf-compact.
    let input_dir = store.local_path()?;
    let site_rows = slice.map(|s| s.site_rows);
    let geno_row_groups = slice.map(|s| s.geno_row_groups);

    // Pass 1 reads sites ONLY — never genotypes — for both whole-cohort and subset exports. AC/AN
    // are counted by Pass 2 into the EmittedAlleleTally (and AF derived from it under a selection),
    // so the subset path no longer needs a PairedReader here; dropping it removes a second full
    // scan of genotypes_columnar.parquet that a subset export used to pay.
    let sites = SiteMetaIter::open_filtered(store, site_rows, filter)?
        .map(|site| site.map(site_to_meta));

    let geno_store = StoreDir::local(input_dir);
    let geno_selection = selection.cloned();
    let source: GenotypeSource = Box::new(move |writer, pass| {
        let GenotypePass { layer_counts, n_samples, positions, tally, spill } = pass;
        let (reader, layout) = open_genotypes(&geno_store, geno_row_groups, geno_selection.as_ref())?;
        let projection = geno_selection
            .as_ref()
            .map(|selection| crate::samples::BlockProjection::new(selection, &layout.block_sizes))
            .transpose()?;
        let mut idx = 0usize;
        let mut elems: Vec<u8> = Vec::new();
        for batch in reader {
            let batch = batch?;
            for row in 0..batch.num_rows() {
                let (start, end) = read_geno_start_end(&batch, row)?;
                // Pass 2 must skip exactly the rows Pass 1 skipped, so `idx` stays aligned with the
                // filtered `layer_counts`/`positions`. Same slice + same predicate on the same
                // globally-paired rows => identical selection; the position check below verifies it.
                if let Some(filter) = &filter
                    && !filter.overlaps_coords(start, end)
                {
                    continue;
                }
                let &layers = layer_counts.get(idx).ok_or_else(|| {
                    anyhow::anyhow!("genotype rows exceed site count {}", layer_counts.len())
                })?;
                let &position = positions
                    .get(idx)
                    .ok_or_else(|| anyhow::anyhow!("positions shorter than variant count"))?;
                anyhow::ensure!(
                    start + 1 == position as u64,
                    "geno/site position mismatch at {idx}: geno start+1={} site position={position}",
                    start + 1
                );
                // This pass never touches the AD/PL/SB sidecar: AD is emitted later from its own
                // standalone sidecar scan, so nothing here needs a PairedReader.
                let calls = match &projection {
                    Some(projection) => decode_calls_projected(&batch, row, projection)?,
                    None => decode_calls(&batch, row, &layout)?,
                };
                let gcalls: Vec<GdsCall> =
                    calls.iter().map(|c| GdsCall { a0: c.gt.0, a1: c.gt.1 }).collect();
                anyhow::ensure!(
                    gcalls.len() == n_samples,
                    "sample count mismatch at {idx}: {} calls, expected {n_samples}",
                    gcalls.len()
                );
                // Tally and spill BEFORE emitting so a mid-stream write failure can never leave the
                // info or format leaves describing more sites than genotype/data actually holds.
                // GQ comes off the very same decoded `calls`, so it cannot drift from the genotypes
                // the way a second filtered traversal of the matrix could.
                tally.push_site(&gcalls)?;
                spill.push_gq(calls.iter().map(|call| call.gq))?;
                elems.clear();
                encode_genotype_layers(&gcalls, layers, &mut elems);
                writer.write_all(&elems)?;
                idx += 1;
            }
        }
        anyhow::ensure!(
            idx == layer_counts.len(),
            "genotype rows {idx} != sites {}",
            layer_counts.len()
        );
        Ok(())
    });

    // AD's own scan of format_fields.parquet. It re-applies the SAME coarse slice and exact
    // predicate the genotype pass used -- the sidecar is globally row-aligned with the genotype
    // matrix and carries its own start/end -- and cross-checks each row's position against Pass 1,
    // so a drift between the two files fails loudly instead of shifting every sample's depths.
    if liftover_fields {
        // Open the sidecar once up front purely for its gates -- presence, schema, and the
        // total-row-count staleness check. The AD leaf's producer does not run until after
        // genotype/data is on disk, so without this a stale sidecar would fail only once a
        // partial GDS existed. Metadata-only: no data page is read until the reader is iterated.
        open_ad_sidecar(store, site_rows, selection)?;
    }

    let allelic_depths: Option<FormatFieldSource> = liftover_fields.then(|| {
        let sidecar_store = StoreDir::local(input_dir);
        let sidecar_selection = selection.cloned();
        let source: FormatFieldSource =
            Box::new(move |writer, widths, n_samples, positions| {
                let (reader, projection) =
                    open_ad_sidecar(&sidecar_store, site_rows, sidecar_selection.as_ref())?;
                let mut idx = 0usize;
                let mut column: Vec<u8> = Vec::new();
                for batch in reader {
                    let batch = batch?;
                    for row in 0..batch.num_rows() {
                        let (start, end) = read_start_end(&batch, row, "format_fields")?;
                        if let Some(filter) = &filter
                            && !filter.overlaps_coords(start, end)
                        {
                            continue;
                        }
                        let &width = widths.get(idx).ok_or_else(|| {
                            anyhow::anyhow!("AD sidecar rows exceed site count {}", widths.len())
                        })?;
                        let &position = positions.get(idx).ok_or_else(|| {
                            anyhow::anyhow!("positions shorter than variant count")
                        })?;
                        anyhow::ensure!(
                            start + 1 == position as u64,
                            "AD sidecar/site position mismatch at {idx}: sidecar start+1={} site \
                             position={position}",
                            start + 1
                        );
                        let ad = decode_ad_row_projected(&batch, row, projection.as_ref())?;
                        anyhow::ensure!(
                            ad.len() == n_samples,
                            "AD sidecar sample count mismatch at {idx}: {} rows, expected \
                             {n_samples}",
                            ad.len()
                        );
                        let width = width.max(0) as usize;
                        // Checked once per sample rather than once per cell: `@data` declares this
                        // site's column count, so a sample whose sidecar row disagrees would shift
                        // every later variant's depths, not just its own.
                        for slots in ad.iter().flatten() {
                            anyhow::ensure!(
                                slots.len() == width,
                                "AD width {} at site {idx} does not match the site's {width} \
                                 alleles",
                                slots.len()
                            );
                        }
                        // Number=R is stored allele-major within the site: the leaf is an
                        // n_samples x total_columns matrix, so a site's `width` columns are
                        // consecutive and each holds every sample's depth for one allele.
                        column.clear();
                        column.reserve(width * n_samples * 4);
                        for allele in 0..width {
                            for sample in &ad {
                                // A sample with no AD at all (a ref-fill has no ref band to draw
                                // from) renders full-width missing, not a short column.
                                let depth = sample
                                    .as_ref()
                                    .and_then(|slots| slots.get(allele).copied().flatten());
                                column.extend_from_slice(
                                    &depth.unwrap_or(i32::MIN).to_le_bytes(),
                                );
                            }
                        }
                        writer.write_all(&column)?;
                        idx += 1;
                    }
                }
                anyhow::ensure!(
                    idx == widths.len(),
                    "AD sidecar rows {idx} != sites {}",
                    widths.len()
                );
                Ok(())
            });
        source
    });

    // Scratch for the GQ column the genotype pass spills. Placed beside the output rather than in
    // /tmp so it lands on whatever volume the caller chose for the GDS itself (on AWS Batch that is
    // the large NVMe scratch, while /tmp is small); NamedTempFile removes it on every exit path.
    let scratch_dir = output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let gq_scratch = tempfile::Builder::new()
        .prefix("varoco-gds-gq-")
        .tempfile_in(scratch_dir)?;

    // AF is AC/AN off the emitted calls unless --glnexus-af asks for the stored discovery estimate,
    // exactly as on the BCF/VCF path.
    write_seqarray(
        output,
        contig,
        sample_names,
        compression,
        sites,
        !glnexus_af,
        source,
        FormatOutputs { gq_spill: gq_scratch.reopen()?, allelic_depths },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Call;

    #[test]
    fn maps_site_fields_to_gds_site_meta() {
        let site = SiteMeta {
            start: 99,
            end: 100,
            ref_allele: b"A".to_vec(),
            alt_alleles: vec![b"T".to_vec()],
            ac: vec![1],
            af: vec![0.5],
            an: 2,
            monoallelic: false,
            qual: None,
        };
        let meta = site_to_meta(site);
        assert_eq!(meta.position_1based, 100);
        assert_eq!(meta.alt_alleles, vec![b"T".to_vec()]);
        // AF crosses over from the store; AC/AN deliberately do not exist on GdsSiteMeta at all,
        // so there is no path by which the stored discovery AC could reach the file.
        assert_eq!(meta.af, vec![0.5]);
        assert!(!meta.monoallelic);
    }

    #[test]
    fn site_qual_reaches_gds_site_meta() {
        assert_eq!(site_to_meta(crate::encoder_fixtures::biallelic_site()).qual, Some(30));
        assert_eq!(site_to_meta(crate::encoder_fixtures::legacy_site_without_qual()).qual, None);
    }

    #[test]
    fn genotype_source_maps_calls_to_expected_elements() {
        // Mirrors the mapping inside the GenotypeSource closure: Call.gt -> GdsCall -> bit2 elements.
        // Two biallelic (1-layer) samples: 0/1 and ./1 -> missing renders as 3.
        let calls = [
            Call { gt: (Some(0), Some(1)), dp: None, gq: None, rnc: ('.', '.') },
            Call { gt: (None, Some(1)), dp: None, gq: None, rnc: ('.', '.') },
        ];
        let gcalls: Vec<GdsCall> =
            calls.iter().map(|c| GdsCall { a0: c.gt.0, a1: c.gt.1 }).collect();
        let mut elems = Vec::new();
        encode_genotype_layers(&gcalls, 1, &mut elems);
        // layer0: s0.p0=0, s0.p1=1, s1.p0=3(missing), s1.p1=1
        assert_eq!(elems, [0, 1, 3, 1]);
    }
}
