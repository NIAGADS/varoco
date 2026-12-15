//! PLINK 1 binary fileset (.bed/.bim/.fam) export.
//!
//! Byte-level format facts here were verified against `plink2 --make-bed` output.

use crate::{Call, SiteMeta};
use anyhow::{Context, Result};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

/// `.bed` 2-bit codes. Values ARE the on-disk bit patterns, so they can be shifted directly.
/// A1 is the ALT allele and A2 the REF (plink2's own convention), so `BED_HOM_A1` means `1/1`.
pub(crate) const BED_HOM_A1: u8 = 0b00;
pub(crate) const BED_MISSING: u8 = 0b01;
pub(crate) const BED_HET: u8 = 0b10;
pub(crate) const BED_HOM_A2: u8 = 0b11;

/// Trailing `0x01` selects SNP-major ordering, which is what makes shards byte-concatenable.
pub(crate) const BED_MAGIC: [u8; 3] = [0x6c, 0x1b, 0x01];

/// Pack per-sample 2-bit codes into one SNP-major `.bed` row, overwriting `out`.
///
/// `out` is caller-owned so the writer can reuse one buffer across every variant — at 80k
/// samples a row is 20 kB, and reallocating per variant would dominate the write path.
pub(crate) fn pack_row(codes: impl Iterator<Item = u8>, out: &mut Vec<u8>) {
    out.clear();
    let mut byte = 0u8;
    let mut slot = 0u32;
    for code in codes {
        byte |= (code & 0b11) << (2 * slot);
        slot += 1;
        if slot == 4 {
            out.push(byte);
            byte = 0;
            slot = 0;
        }
    }
    // A partial final byte still gets written; its unused high bits stay zero, matching plink2.
    if slot != 0 {
        out.push(byte);
    }
}

/// Map one sample's genotype to a 2-bit code for the biallelic row of ALT `alt_index`.
///
/// Slots referencing a different ALT become missing rather than reference: a `1/2` sample is
/// genuinely not hom-ref for ALT 1, and coding it as such would inflate the reference count at
/// exactly the multiallelic sites where allele frequency matters most.
pub(crate) fn bed_code(gt: (Option<u8>, Option<u8>), alt_index: u8) -> u8 {
    let (Some(first), Some(second)) = gt else {
        return BED_MISSING;
    };
    let references_other_alt = |allele: u8| allele != 0 && allele != alt_index;
    if references_other_alt(first) || references_other_alt(second) {
        return BED_MISSING;
    }
    match (first == alt_index, second == alt_index) {
        (false, false) => BED_HOM_A2,
        (true, true) => BED_HOM_A1,
        _ => BED_HET,
    }
}

/// Append `extension` to the WHOLE prefix.
///
/// `Path::with_extension` REPLACES a trailing extension, so a prefix like `run.chr21` would
/// silently become `run.bim` — wrong filenames, and a clobber hazard if `run.bed` exists.
pub(crate) fn fileset_path(prefix: &Path, extension: &str) -> PathBuf {
    let mut path = prefix.as_os_str().to_os_string();
    path.push(".");
    path.push(extension);
    PathBuf::from(path)
}

/// Derive the fileset prefix from `--output`. PLINK writes three files, so the CLI value is a
/// prefix; a `.bed` suffix is accepted and stripped for convenience.
pub(crate) fn plink_prefix(output: &Path) -> PathBuf {
    if output.extension().is_some_and(|extension| extension == "bed") {
        output.with_extension("")
    } else {
        output.to_path_buf()
    }
}

fn create_buffered(path: &Path) -> Result<std::io::BufWriter<std::fs::File>> {
    let file = std::fs::File::create(path)
        .with_context(|| format!("creating {}", path.display()))?;
    Ok(std::io::BufWriter::new(file))
}

/// Reject inputs that would corrupt the whitespace-delimited PLINK text output formats or
/// defeat the duplicate-sample guard. Runs entirely before any file is created, so a caller's
/// error cleanup is never reached (and can never delete a prior good export) for one of these
/// bails. Shared by `write_plink` (`.bim`/`.fam`) and `write_pgen` (`.pvar`/`.psam`).
///
/// A name containing whitespace also slips past the duplicate check below: a whitespace-split
/// text format reads `"A B"` and `"A C"` back as IID `A` either way — two DIFFERENT input
/// strings silently colliding on the exact hazard the duplicate-name check exists to catch.
/// Rejecting whitespace up front closes that gap rather than trying to detect the post-split
/// collision.
pub(crate) fn validate_plink_inputs(contig: &str, sample_names: &[String]) -> Result<()> {
    anyhow::ensure!(!sample_names.is_empty(), "cannot write a PLINK fileset with no samples");
    for name in sample_names {
        anyhow::ensure!(
            !name.is_empty() && !name.chars().any(|character| character.is_ascii_whitespace()),
            "sample name is empty or contains whitespace, which the whitespace-delimited \
             PLINK text files cannot represent: {name:?}",
        );
    }
    // The .fam/.psam use a constant FID of 0, so the IID column alone must be unique. plink 1.9
    // accepts duplicates silently, which would break joins against other varoco outputs.
    let mut sorted_names: Vec<&String> = sample_names.iter().collect();
    sorted_names.sort_unstable();
    if let Some(window) = sorted_names.windows(2).find(|pair| pair[0] == pair[1]) {
        anyhow::bail!("duplicate sample name in the exported set: {}", window[0]);
    }
    // Checked once here rather than per row: contig is constant for the whole fileset, and
    // a bad value (e.g. "chr 19") shifts every downstream column the same way.
    anyhow::ensure!(
        !contig.is_empty() && !contig.chars().any(|character| character.is_ascii_whitespace()),
        "--contig is empty or contains whitespace, which the whitespace-delimited PLINK text \
         files cannot represent: {contig:?}",
    );
    Ok(())
}

/// Write a PLINK 1 fileset, streaming one variant row at a time. Returns the number of SITES
/// consumed — not variant rows written, which is larger wherever a site was split.
pub(crate) fn write_plink(
    prefix: &Path,
    contig: &str,
    sample_names: &[String],
    paired: impl IntoIterator<Item = Result<(SiteMeta, Vec<Call>)>>,
) -> Result<usize> {
    validate_plink_inputs(contig, sample_names)?;
    let mut created = false;
    match write_plink_inner(prefix, contig, sample_names, paired, &mut created) {
        Ok(sites) => Ok(sites),
        Err(error) => {
            // Cleanup runs only when this call actually created output: `created` is set the
            // instant write_plink_inner's first file write succeeds, so a failure before that
            // (e.g. EACCES on a read-only prior .fam, or ENOSPC before anything is touched) is a
            // no-op here and leaves a pre-existing good export at `prefix` untouched. A failure
            // at or after that point still removes everything, so a downstream step testing only
            // for existence never consumes a truncated fileset as a completed export. Cleanup
            // failures must not mask the real error, hence `.ok()` here and only here.
            if created {
                for extension in ["bed", "bim", "fam"] {
                    std::fs::remove_file(fileset_path(prefix, extension)).ok();
                }
            }
            Err(error)
        }
    }
}

fn write_plink_inner(
    prefix: &Path,
    contig: &str,
    sample_names: &[String],
    paired: impl IntoIterator<Item = Result<(SiteMeta, Vec<Call>)>>,
    created: &mut bool,
) -> Result<usize> {
    let mut fam = create_buffered(&fileset_path(prefix, "fam"))?;
    // The .fam is the first file this call creates; from here on a failure must trigger cleanup
    // in the wrapper above, since on-disk state now belongs to this call rather than a caller.
    *created = true;
    for name in sample_names {
        // const-FID 0, unknown sex, missing phenotype: byte-identical to plink2's VCF import.
        writeln!(fam, "0\t{name}\t0\t0\t0\t-9")?;
    }
    fam.flush()?;

    let mut bim = create_buffered(&fileset_path(prefix, "bim"))?;
    let mut bed = create_buffered(&fileset_path(prefix, "bed"))?;
    // concat_plink_shards strips EVERY shard's magic (this one included, not just shards after
    // the first) and writes exactly one fresh magic of its own — it never keeps a shard's magic
    // bytes verbatim, so this write is only ever the final on-disk magic for a standalone
    // (non-shard) fileset.
    bed.write_all(&BED_MAGIC)?;

    let mut row = Vec::new();
    let mut sites_consumed = 0usize;
    // Sites arrive coordinate-sorted, so within ONE writer an ID can only collide at the same
    // position; a global set would be gigabytes at 45M variants. This does NOT catch a collision
    // straddling a shard boundary — see concat_plink_shards, which has no cross-shard view either.
    let mut seen_at_position: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut current_position = u64::MAX;

    for entry in paired {
        let (site, calls) = entry?;
        anyhow::ensure!(
            calls.len() == sample_names.len(),
            "sample count mismatch at position {}: {} calls but {} sample names",
            site.start + 1, calls.len(), sample_names.len(),
        );
        let position_1based = site.start + 1;
        if position_1based != current_position {
            seen_at_position.clear();
            current_position = position_1based;
        }
        // Checked once per site, before the per-ALT loop below: allele index 255 IS
        // gt_packed::MISSING_ALLELE, so an index that high can never arrive from decode — such a
        // row would silently be all-missing instead of erroring. This must run before the
        // duplicate-ID check inside the loop, or a pathological site with 255+ identical ALTs
        // (all the same bytes) would report a duplicate-ID error at offset 1 instead of ever
        // reaching the real problem: too many ALTs to represent.
        anyhow::ensure!(
            site.alt_alleles.len() <= 254,
            "site at {position_1based} has more than 254 ALT alleles; allele index 255 is the \
             store's missing sentinel and cannot be represented",
        );
        for (alt_offset, alt_allele) in site.alt_alleles.iter().enumerate() {
            let key = (site.ref_allele.clone(), alt_allele.clone());
            anyhow::ensure!(
                !seen_at_position.contains(&key),
                "duplicate variant ID {}:{}:{}:{} — .bim IDs must be unique",
                contig, position_1based,
                String::from_utf8_lossy(&site.ref_allele),
                String::from_utf8_lossy(alt_allele),
            );
            seen_at_position.push(key);

            let alt_index = (alt_offset + 1) as u8;

            write!(bim, "{contig}\t{contig}:{position_1based}:")?;
            bim.write_all(&site.ref_allele)?;
            write!(bim, ":")?;
            bim.write_all(alt_allele)?;
            write!(bim, "\t0\t{position_1based}\t")?;
            bim.write_all(alt_allele)?;
            write!(bim, "\t")?;
            bim.write_all(&site.ref_allele)?;
            writeln!(bim)?;

            pack_row(calls.iter().map(|call| bed_code(call.gt, alt_index)), &mut row);
            bed.write_all(&row)?;
        }
        sites_consumed += 1;
    }

    bim.flush()?;
    bed.flush()?;
    Ok(sites_consumed)
}

/// Read every shard's `.fam` and confirm they agree, returning the shared bytes. Pure
/// validation, no output file touched: runs entirely before `concat_plink_shards_inner` creates
/// anything at `out_prefix`, so a caller error here (no shards, or a shard-mismatch — e.g. two
/// shards exported with different `--samples-file` values) cannot trigger `concat_plink_shards`'s
/// error cleanup and destroy a prior good fileset at `out_prefix`.
///
/// The .fam is one line per sample, so reading it whole is bounded by the cohort, not the
/// variant count.
fn validate_shard_fam_agreement(shard_prefixes: &[PathBuf]) -> Result<Vec<u8>> {
    let Some((first, rest)) = shard_prefixes.split_first() else {
        anyhow::bail!("no shards to concatenate");
    };
    let first_fam = fileset_path(first, "fam");
    let fam_bytes = std::fs::read(&first_fam)
        .with_context(|| format!("reading {}", first_fam.display()))?;
    for shard in rest {
        let other = fileset_path(shard, "fam");
        let other_bytes = std::fs::read(&other)
            .with_context(|| format!("reading {}", other.display()))?;
        anyhow::ensure!(
            other_bytes == fam_bytes,
            "shard .fam files disagree: {} differs from {}",
            other.display(), first_fam.display(),
        );
    }
    Ok(fam_bytes)
}

/// Join per-shard filesets into one. SNP-major `.bed` rows are fixed-width and self-delimiting,
/// so the genotype bytes concatenate directly once each shard's 3-byte magic is dropped — no
/// bcftools, unlike the BCF/VCF path.
///
/// Shard files are STREAMED, never read whole: a chromosome-scale shard is tens of GB at 80k
/// samples, and buffering one would reintroduce exactly the peak-RSS regression this exporter
/// exists to avoid.
pub(crate) fn concat_plink_shards(shard_prefixes: &[PathBuf], out_prefix: &Path) -> Result<()> {
    let fam_bytes = validate_shard_fam_agreement(shard_prefixes)?;
    let mut created = false;
    match concat_plink_shards_inner(shard_prefixes, out_prefix, &fam_bytes, &mut created) {
        Ok(()) => Ok(()),
        Err(error) => {
            // Cleanup runs only when this call actually created output: `created` is set the
            // instant concat_plink_shards_inner's first file write succeeds, so a failure before
            // that (e.g. EACCES on a read-only prior .fam, or ENOSPC before anything is touched)
            // is a no-op here and leaves a pre-existing good fileset at `out_prefix` untouched.
            // At 80k samples the .bed is ~1 TB, so ENOSPC mid-copy is the realistic failure once
            // writing has begun; a failure at or after that point still removes everything, so a
            // downstream existence-only check never consumes a truncated .bed/.bim beside a
            // valid .fam as a completed export. Cleanup failures must not mask the real error,
            // hence `.ok()` here and only here.
            if created {
                for extension in ["bed", "bim", "fam"] {
                    std::fs::remove_file(fileset_path(out_prefix, extension)).ok();
                }
            }
            Err(error)
        }
    }
}

fn concat_plink_shards_inner(
    shard_prefixes: &[PathBuf],
    out_prefix: &Path,
    fam_bytes: &[u8],
    created: &mut bool,
) -> Result<()> {
    let out_fam = fileset_path(out_prefix, "fam");
    std::fs::write(&out_fam, fam_bytes)
        .with_context(|| format!("writing {}", out_fam.display()))?;
    // The .fam is the first file this call creates; from here on a failure must trigger cleanup
    // in the wrapper above, since on-disk state now belongs to this call rather than a caller.
    *created = true;

    let out_bed_path = fileset_path(out_prefix, "bed");
    let out_bim_path = fileset_path(out_prefix, "bim");
    let mut bed = create_buffered(&out_bed_path)?;
    let mut bim = create_buffered(&out_bim_path)?;
    bed.write_all(&BED_MAGIC)?;
    for shard in shard_prefixes {
        let bed_path = fileset_path(shard, "bed");
        let mut shard_bed = std::fs::File::open(&bed_path)
            .with_context(|| format!("opening {}", bed_path.display()))?;
        let mut magic = [0u8; BED_MAGIC.len()];
        shard_bed.read_exact(&mut magic)
            .with_context(|| format!("reading .bed magic from {}", bed_path.display()))?;
        anyhow::ensure!(
            magic == BED_MAGIC,
            "{} is not a SNP-major PLINK .bed file", bed_path.display(),
        );
        // The magic was written once above; every shard contributes genotype bytes only.
        std::io::copy(&mut shard_bed, &mut bed)
            .with_context(|| format!("copying {} into {}", bed_path.display(), out_bed_path.display()))?;

        let bim_path = fileset_path(shard, "bim");
        let mut shard_bim = std::fs::File::open(&bim_path)
            .with_context(|| format!("opening {}", bim_path.display()))?;
        std::io::copy(&mut shard_bim, &mut bim)
            .with_context(|| format!("copying {} into {}", bim_path.display(), out_bim_path.display()))?;
    }
    bed.flush()?;
    bim.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_row_matches_plink2_reference_bytes() {
        let mut out = Vec::new();

        // chr21 100 A G: S0=0/0 S1=0/1 S2=1/1 S3=./. S4=0/0
        let variant1 = [BED_HOM_A2, BED_HET, BED_HOM_A1, BED_MISSING, BED_HOM_A2];
        pack_row(variant1.into_iter(), &mut out);
        assert_eq!(out, vec![0x4b, 0x03], "variant 1 must match plink2 output");

        // chr21 200 C T: S0=1/1 S1=./. S2=0/1 S3=0/0 S4=0/1
        let variant2 = [BED_HOM_A1, BED_MISSING, BED_HET, BED_HOM_A2, BED_HET];
        pack_row(variant2.into_iter(), &mut out);
        assert_eq!(out, vec![0xe4, 0x02], "variant 2 must match plink2 output");
    }

    #[test]
    fn pack_row_zero_fills_tail_bits() {
        let mut out = Vec::new();
        // Use non-zero codes so payload and padding are distinguishable: an all-BED_HOM_A1 case
        // would assert 0x00 == 0x00 and could not catch a bit-order or shift error.
        pack_row([BED_HOM_A2].into_iter(), &mut out);
        assert_eq!(out, vec![0b00_00_00_11], "one sample in the LOW pair, upper 6 bits zero");

        // 5 samples: byte 1 carries one real code and 6 bits of pure padding.
        pack_row([BED_HET; 5].into_iter(), &mut out);
        assert_eq!(out, vec![0b10_10_10_10, 0b00_00_00_10]);
    }

    #[test]
    fn pack_row_width_is_ceil_samples_over_four() {
        let mut out = Vec::new();
        for num_samples in [1usize, 3, 4, 5, 8, 9] {
            pack_row(std::iter::repeat(BED_MISSING).take(num_samples), &mut out);
            assert_eq!(out.len(), num_samples.div_ceil(4), "width for {num_samples} samples");
        }
    }

    #[test]
    fn pack_row_clears_previous_contents() {
        let mut out = vec![0xAA, 0xBB, 0xCC];
        pack_row([BED_HET].into_iter(), &mut out);
        assert_eq!(out, vec![0b10]);
    }

    // The table from the design spec. Site REF=A ALT=[G,T]; alt_index 1 = G, 2 = T.
    #[test]
    fn bed_code_maps_the_spec_table() {
        // ALT index 1 (the G row)
        assert_eq!(bed_code((Some(0), Some(0)), 1), BED_HOM_A2, "0/0 is hom-ref");
        assert_eq!(bed_code((Some(0), Some(1)), 1), BED_HET, "0/1 is het");
        assert_eq!(bed_code((Some(1), Some(0)), 1), BED_HET, "1/0 is het");
        assert_eq!(bed_code((Some(1), Some(1)), 1), BED_HOM_A1, "1/1 is hom-alt");
        assert_eq!(bed_code((Some(0), Some(2)), 1), BED_MISSING, "other-ALT is masked");
        assert_eq!(bed_code((Some(1), Some(2)), 1), BED_MISSING, "other-ALT is masked");

        // ALT index 2 (the T row) over the SAME genotypes
        assert_eq!(bed_code((Some(0), Some(0)), 2), BED_HOM_A2, "0/0 stays hom-ref in every row");
        assert_eq!(bed_code((Some(0), Some(1)), 2), BED_MISSING);
        assert_eq!(bed_code((Some(0), Some(2)), 2), BED_HET);
        assert_eq!(bed_code((Some(1), Some(2)), 2), BED_MISSING);
        assert_eq!(bed_code((Some(2), Some(2)), 2), BED_HOM_A1);
        assert_eq!(bed_code((Some(1), Some(1)), 2), BED_MISSING);
    }

    #[test]
    fn bed_code_treats_half_calls_as_missing() {
        // PLINK 1 has no half-call code. Mapping these to a homozygous call would fabricate
        // data; plink2's own default is to refuse the input entirely.
        assert_eq!(bed_code((Some(0), None), 1), BED_MISSING);
        assert_eq!(bed_code((None, Some(0)), 1), BED_MISSING);
        assert_eq!(bed_code((Some(1), None), 1), BED_MISSING);
        assert_eq!(bed_code((None, Some(1)), 1), BED_MISSING);
        assert_eq!(bed_code((None, None), 1), BED_MISSING);
    }

    #[test]
    fn bed_code_preserves_hom_ref_across_every_split_row() {
        // Distinguishes this mapping from `bcftools norm --multi-overlaps .`, which nulls the
        // reference slots of every row after the first (see the spec's side-by-side table).
        for alt_index in 1u8..=6 {
            assert_eq!(bed_code((Some(0), Some(0)), alt_index), BED_HOM_A2);
        }
    }

    fn call(first: Option<u8>, second: Option<u8>) -> Call {
        Call { gt: (first, second), dp: Some(10), gq: Some(30), rnc: ('.', '.') }
    }

    fn site(start: u64, ref_allele: &[u8], alts: &[&[u8]]) -> SiteMeta {
        SiteMeta {
            start, end: start + ref_allele.len() as u64,
            ref_allele: ref_allele.to_vec(),
            alt_alleles: alts.iter().map(|a| a.to_vec()).collect(),
            ac: vec![1; alts.len()], af: vec![0.1; alts.len()], an: 2,
            monoallelic: false, qual: Some(30),
        }
    }

    #[test]
    fn fileset_path_appends_rather_than_replaces() {
        // Path::with_extension REPLACES, which would turn the prefix `run.chr21` into `run.bim`.
        assert_eq!(fileset_path(Path::new("run.chr21"), "bim"), PathBuf::from("run.chr21.bim"));
        assert_eq!(fileset_path(Path::new("out"), "bed"), PathBuf::from("out.bed"));
        assert_eq!(fileset_path(Path::new("a/b.c/out"), "fam"), PathBuf::from("a/b.c/out.fam"));
    }

    #[test]
    fn plink_prefix_strips_only_a_bed_extension() {
        assert_eq!(plink_prefix(Path::new("out.bed")), PathBuf::from("out"));
        assert_eq!(plink_prefix(Path::new("out")), PathBuf::from("out"));
        assert_eq!(plink_prefix(Path::new("run.chr21.bed")), PathBuf::from("run.chr21"));
        // A non-.bed extension is part of the prefix, not something to strip.
        assert_eq!(plink_prefix(Path::new("out.chr21")), PathBuf::from("out.chr21"));
    }

    #[test]
    fn write_plink_emits_three_files_with_split_multiallelic() {
        let dir = tempfile::tempdir().unwrap();
        // Dotted prefix on purpose: pins the fileset_path fix end to end.
        let prefix = dir.path().join("out.chr21");
        let names: Vec<String> = ["S0", "S1", "S2", "S3"].iter().map(|s| s.to_string()).collect();

        // One biallelic site and one multiallelic site (REF=A ALT=G,T).
        let rows = vec![
            Ok((site(99, b"A", &[b"G"]),
                vec![call(Some(0), Some(0)), call(Some(0), Some(1)),
                     call(Some(1), Some(1)), call(None, None)])),
            Ok((site(199, b"A", &[b"G", b"T"]),
                vec![call(Some(0), Some(0)), call(Some(0), Some(1)),
                     call(Some(0), Some(2)), call(Some(1), Some(2))])),
        ];

        let sites_consumed = write_plink(&prefix, "chr21", &names, rows).unwrap();
        assert_eq!(sites_consumed, 2, "must count SITES, not the 3 variant rows");

        let fam = std::fs::read_to_string(fileset_path(&prefix, "fam")).unwrap();
        assert_eq!(fam, "0\tS0\t0\t0\t0\t-9\n0\tS1\t0\t0\t0\t-9\n\
                         0\tS2\t0\t0\t0\t-9\n0\tS3\t0\t0\t0\t-9\n");

        // Literal contig in column 1; 1-based position; A1=ALT, A2=REF.
        let bim = std::fs::read_to_string(fileset_path(&prefix, "bim")).unwrap();
        assert_eq!(bim, "chr21\tchr21:100:A:G\t0\t100\tG\tA\n\
                         chr21\tchr21:200:A:G\t0\t200\tG\tA\n\
                         chr21\tchr21:200:A:T\t0\t200\tT\tA\n");

        let bed = std::fs::read(fileset_path(&prefix, "bed")).unwrap();
        // 4 samples -> 1 byte per row; 3 variant rows.
        assert_eq!(bed.len(), 3 + 3);
        assert_eq!(&bed[0..3], &BED_MAGIC);
        // site 1: 0/0, 0/1, 1/1, ./.  -> 11 10 00 01
        assert_eq!(bed[3], 0b01_00_10_11);
        // site 2 ALT=G: 0/0, 0/1, 0/2, 1/2 -> 11 10 01 01
        assert_eq!(bed[4], 0b01_01_10_11);
        // site 2 ALT=T: 0/0, 0/1, 0/2, 1/2 -> 11 01 10 01
        assert_eq!(bed[5], 0b01_10_01_11);
    }

    #[test]
    fn write_plink_rejects_duplicate_variant_ids() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("dup");
        let names = vec!["S0".to_string()];
        // Same position, same REF, same ALT twice -> identical IDs.
        let rows = vec![
            Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))])),
            Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))])),
        ];
        let error = write_plink(&prefix, "chr21", &names, rows).unwrap_err();
        assert!(error.to_string().contains("duplicate"), "got: {error}");

        // The duplicate-ID bail fires from inside write_plink_inner's site loop, AFTER the .fam
        // (and .bim/.bed) were already created -- exactly the partial-fileset case the wrapper's
        // cleanup exists for.
        for extension in ["bed", "bim", "fam"] {
            assert!(
                !fileset_path(&prefix, extension).exists(),
                "{extension} must be cleaned up after a genuine mid-write failure",
            );
        }
    }

    #[cfg(unix)]
    #[test]
    fn write_plink_does_not_delete_a_prior_export_on_a_readonly_fam() {
        use std::os::unix::fs::PermissionsExt;

        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("existing");
        let names = vec!["S0".to_string()];
        let good_rows = vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))];
        write_plink(&prefix, "chr21", &names, good_rows).unwrap();

        let fam_path = fileset_path(&prefix, "fam");
        let bim_path = fileset_path(&prefix, "bim");
        let bed_path = fileset_path(&prefix, "bed");
        let fam_before = std::fs::read(&fam_path).unwrap();
        let bim_before = std::fs::read(&bim_path).unwrap();
        let bed_before = std::fs::read(&bed_path).unwrap();

        // Read-only .fam: File::create's O_TRUNC open needs write permission on the FILE (unlike
        // remove_file, which only needs write permission on the DIRECTORY), so this reproduces
        // the ENOSPC-mid-write case without needing to actually fill the disk.
        let mut permissions = std::fs::metadata(&fam_path).unwrap().permissions();
        permissions.set_mode(0o444);
        std::fs::set_permissions(&fam_path, permissions).unwrap();

        let more_rows = vec![Ok((site(199, b"A", &[b"C"]), vec![call(Some(0), Some(0))]))];
        let result = write_plink(&prefix, "chr21", &names, more_rows);

        // Restore write permission before asserting so tempdir's Drop can remove the file
        // regardless of assertion outcome.
        let mut permissions = std::fs::metadata(&fam_path).unwrap().permissions();
        permissions.set_mode(0o644);
        std::fs::set_permissions(&fam_path, permissions).unwrap();

        assert!(result.is_err(), "File::create on a read-only .fam must fail");
        assert_eq!(std::fs::read(&fam_path).unwrap(), fam_before, ".fam must survive untouched");
        assert_eq!(std::fs::read(&bim_path).unwrap(), bim_before, ".bim must survive untouched");
        assert_eq!(std::fs::read(&bed_path).unwrap(), bed_before, ".bed must survive untouched");
    }

    #[test]
    fn write_plink_rejects_sample_count_mismatch() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("mismatch");
        let names = vec!["S0".to_string(), "S1".to_string()];
        let rows = vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))];
        let error = write_plink(&prefix, "chr21", &names, rows).unwrap_err();
        assert!(error.to_string().contains("sample count"), "got: {error}");
    }

    #[test]
    fn write_plink_rejects_duplicate_and_empty_sample_names() {
        let dir = tempfile::tempdir().unwrap();
        let rows = || -> Vec<Result<(SiteMeta, Vec<Call>)>> { Vec::new() };

        // plink 1.9 SILENTLY accepts duplicate FID+IID rows, so a duplicate would mis-join
        // against every other varoco output with no warning anywhere.
        let duplicated = vec!["S0".to_string(), "S0".to_string()];
        let error = write_plink(&dir.path().join("d"), "chr21", &duplicated, rows()).unwrap_err();
        assert!(error.to_string().contains("duplicate sample"), "got: {error}");

        // plink refuses an empty .fam ("Nobody in .fam file"); fail with our message instead.
        let error = write_plink(&dir.path().join("e"), "chr21", &[], rows()).unwrap_err();
        assert!(error.to_string().contains("no samples"), "got: {error}");
    }

    #[test]
    fn write_plink_rejects_whitespace_and_empty_sample_names() {
        let dir = tempfile::tempdir().unwrap();
        let rows = || -> Vec<Result<(SiteMeta, Vec<Call>)>> { Vec::new() };

        // ".fam"/".bim" are whitespace-delimited: "A B" writes as "0\tA B\t0\t0\t0\t-9", which
        // plink parses as IID="A" PAT="B" -- and worse, "A B" and "A C" BOTH collapse to IID "A"
        // without tripping the duplicate-name guard above, defeating the exact hazard it exists
        // to catch.
        let names = vec!["A B".to_string()];
        let error = write_plink(&dir.path().join("space"), "chr21", &names, rows()).unwrap_err();
        assert!(error.to_string().contains("whitespace"), "got: {error}");

        let names = vec!["A\tB".to_string()];
        let error = write_plink(&dir.path().join("tab"), "chr21", &names, rows()).unwrap_err();
        assert!(error.to_string().contains("whitespace"), "got: {error}");

        // An empty NAME (as opposed to an empty sample SET, covered above) is not caught by the
        // duplicate check unless it repeats, so it needs its own guard.
        let names = vec!["S0".to_string(), String::new()];
        let error = write_plink(&dir.path().join("empty-name"), "chr21", &names, rows()).unwrap_err();
        assert!(error.to_string().contains("empty"), "got: {error}");
    }

    #[test]
    fn write_plink_rejects_whitespace_contig() {
        let dir = tempfile::tempdir().unwrap();
        let names = vec!["S0".to_string()];
        let rows: Vec<Result<(SiteMeta, Vec<Call>)>> = Vec::new();

        // "--contig 'chr 19'" would shift every downstream .bim column, e.g. plink --freq would
        // report CHR=chr SNP=19 instead of erroring.
        let error = write_plink(&dir.path().join("c"), "chr 19", &names, rows).unwrap_err();
        assert!(error.to_string().contains("whitespace"), "got: {error}");
    }

    #[test]
    fn write_plink_validation_failure_does_not_delete_a_prior_export() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("existing");
        let names = vec!["S0".to_string()];
        let good_rows = vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))];
        write_plink(&prefix, "chr21", &names, good_rows).unwrap();
        for extension in ["bed", "bim", "fam"] {
            assert!(fileset_path(&prefix, extension).exists());
        }

        // A duplicate-name bail fires inside validate_plink_inputs, before write_plink_inner
        // creates anything, so the error cleanup path must not run at all here.
        let duplicated = vec!["A".to_string(), "A".to_string()];
        let empty_rows: Vec<Result<(SiteMeta, Vec<Call>)>> = Vec::new();
        write_plink(&prefix, "chr21", &duplicated, empty_rows).unwrap_err();

        for extension in ["bed", "bim", "fam"] {
            assert!(
                fileset_path(&prefix, extension).exists(),
                "{extension} from the prior good export must survive a validation-only failure",
            );
        }
    }

    #[test]
    fn write_plink_rejects_alt_index_reaching_the_missing_sentinel() {
        let dir = tempfile::tempdir().unwrap();
        let names = vec!["S0".to_string()];
        // 255 ALTs would need allele index 255, which IS gt_packed::MISSING_ALLELE — such a row
        // would silently decode as all-missing rather than erroring.
        let many: Vec<&[u8]> = (0..255).map(|_| b"G".as_slice()).collect();
        let rows = vec![Ok((site(99, b"A", &many), vec![call(Some(0), Some(1))]))];
        let error = write_plink(&dir.path().join("many"), "chr21", &names, rows).unwrap_err();
        assert!(error.to_string().contains("254"), "got: {error}");
    }

    #[test]
    fn concat_shards_matches_single_process_output() {
        let dir = tempfile::tempdir().unwrap();
        let names: Vec<String> = ["S0", "S1", "S2"].iter().map(|s| s.to_string()).collect();

        let make_rows = |starts: &[u64]| -> Vec<Result<(SiteMeta, Vec<Call>)>> {
            starts.iter().map(|start| Ok((
                site(*start, b"A", &[b"G"]),
                vec![call(Some(0), Some(0)), call(Some(0), Some(1)), call(None, None)],
            ))).collect()
        };

        let whole = dir.path().join("whole");
        write_plink(&whole, "chr21", &names, make_rows(&[99, 199, 299, 399])).unwrap();

        let shard0 = dir.path().join("s0");
        let shard1 = dir.path().join("s1");
        write_plink(&shard0, "chr21", &names, make_rows(&[99, 199])).unwrap();
        write_plink(&shard1, "chr21", &names, make_rows(&[299, 399])).unwrap();

        let joined = dir.path().join("joined");
        concat_plink_shards(&[shard0, shard1], &joined).unwrap();

        for extension in ["bed", "bim", "fam"] {
            assert_eq!(
                std::fs::read(fileset_path(&whole, extension)).unwrap(),
                std::fs::read(fileset_path(&joined, extension)).unwrap(),
                "{extension} must be byte-identical to the single-process export",
            );
        }
    }

    #[test]
    fn concat_shards_rejects_disagreeing_fam() {
        let dir = tempfile::tempdir().unwrap();
        let rows = || -> Vec<Result<(SiteMeta, Vec<Call>)>> {
            vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))]
        };
        let shard0 = dir.path().join("a");
        let shard1 = dir.path().join("b");
        write_plink(&shard0, "chr21", &["S0".to_string()], rows()).unwrap();
        write_plink(&shard1, "chr21", &["DIFFERENT".to_string()], rows()).unwrap();

        let joined = dir.path().join("j");
        let error = concat_plink_shards(&[shard0, shard1], &joined).unwrap_err();
        assert!(error.to_string().contains(".fam"), "got: {error}");
    }

    #[test]
    fn concat_shards_disagreeing_fam_does_not_delete_a_prior_join() {
        let dir = tempfile::tempdir().unwrap();
        let rows = || -> Vec<Result<(SiteMeta, Vec<Call>)>> {
            vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))]
        };
        let shard0 = dir.path().join("a");
        write_plink(&shard0, "chr21", &["S0".to_string()], rows()).unwrap();

        // Seed the output prefix with a prior good join before attempting a failing one.
        let joined = dir.path().join("j");
        concat_plink_shards(std::slice::from_ref(&shard0), &joined).unwrap();
        for extension in ["bed", "bim", "fam"] {
            assert!(fileset_path(&joined, extension).exists());
        }

        // The .fam-disagreement bail fires inside validate_shard_fam_agreement, before
        // concat_plink_shards_inner writes anything at `joined`, so cleanup must not run.
        let shard1 = dir.path().join("b");
        write_plink(&shard1, "chr21", &["DIFFERENT".to_string()], rows()).unwrap();
        concat_plink_shards(&[shard0, shard1], &joined).unwrap_err();

        for extension in ["bed", "bim", "fam"] {
            assert!(
                fileset_path(&joined, extension).exists(),
                "{extension} from the prior good join must survive a validation-only failure",
            );
        }
    }

    #[cfg(unix)]
    #[test]
    fn concat_shards_does_not_delete_a_prior_join_on_a_readonly_fam() {
        use std::os::unix::fs::PermissionsExt;

        let dir = tempfile::tempdir().unwrap();
        let rows = || -> Vec<Result<(SiteMeta, Vec<Call>)>> {
            vec![Ok((site(99, b"A", &[b"G"]), vec![call(Some(0), Some(1))]))]
        };
        let shard0 = dir.path().join("a");
        write_plink(&shard0, "chr21", &["S0".to_string()], rows()).unwrap();

        // Seed the output prefix with a prior good join before attempting a failing one.
        let joined = dir.path().join("j");
        concat_plink_shards(std::slice::from_ref(&shard0), &joined).unwrap();
        let fam_path = fileset_path(&joined, "fam");
        let bim_path = fileset_path(&joined, "bim");
        let bed_path = fileset_path(&joined, "bed");
        let fam_before = std::fs::read(&fam_path).unwrap();
        let bim_before = std::fs::read(&bim_path).unwrap();
        let bed_before = std::fs::read(&bed_path).unwrap();

        // A single shard so validate_shard_fam_agreement has nothing to disagree with; the
        // failure this test wants comes from concat_plink_shards_inner's own first write instead.
        let mut permissions = std::fs::metadata(&fam_path).unwrap().permissions();
        permissions.set_mode(0o444);
        std::fs::set_permissions(&fam_path, permissions).unwrap();

        let result = concat_plink_shards(std::slice::from_ref(&shard0), &joined);

        // Restore write permission before asserting so tempdir's Drop can remove the file
        // regardless of assertion outcome.
        let mut permissions = std::fs::metadata(&fam_path).unwrap().permissions();
        permissions.set_mode(0o644);
        std::fs::set_permissions(&fam_path, permissions).unwrap();

        assert!(result.is_err(), "std::fs::write on a read-only .fam must fail");
        assert_eq!(std::fs::read(&fam_path).unwrap(), fam_before, ".fam must survive untouched");
        assert_eq!(std::fs::read(&bim_path).unwrap(), bim_before, ".bim must survive untouched");
        assert_eq!(std::fs::read(&bed_path).unwrap(), bed_before, ".bed must survive untouched");
    }

    #[test]
    fn concat_shards_rejects_a_non_bed_input() {
        let dir = tempfile::tempdir().unwrap();
        let shard = dir.path().join("bogus");
        // Exactly 3 bytes (the magic's full width) so read_exact succeeds and the test actually
        // exercises the `ensure!(magic == BED_MAGIC)` branch. A 2-byte fixture would instead hit
        // read_exact's EOF error, whose own context string contains "magic" and would satisfy a
        // loose assertion without ever reaching the check this test claims to cover.
        std::fs::write(fileset_path(&shard, "bed"), b"XXX").unwrap();
        std::fs::write(fileset_path(&shard, "bim"), b"").unwrap();
        std::fs::write(fileset_path(&shard, "fam"), b"0\tS0\t0\t0\t0\t-9\n").unwrap();

        let joined = dir.path().join("j");
        let error = concat_plink_shards(&[shard], &joined).unwrap_err();
        assert!(error.to_string().contains("SNP-major"), "got: {error}");

        // The magic mismatch fails inside concat_plink_shards_inner, AFTER out.fam has already
        // been written -- exactly the partial-fileset case the wrapper's cleanup exists for.
        for extension in ["bed", "bim", "fam"] {
            assert!(
                !fileset_path(&joined, extension).exists(),
                "{extension} must be cleaned up after a genuine mid-write failure",
            );
        }
    }
}
