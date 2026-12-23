//! Variant record builder and indexed writers: Call + SiteMeta -> BCF / VCF records.

use anyhow::{Context, Result};
use noodles::bcf;
use noodles::core::Position;
use noodles::csi;
use noodles::vcf;
use noodles::csi::binning_index::Indexer;
use crate::csi_index::{self, LinearIndex};
use noodles::csi::binning_index::index::reference_sequence::index::BinnedIndex;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::csi::binning_index::index::Header as CsiHeader;
use noodles::vcf::Header;
use noodles::vcf::header::FileFormat;
use noodles::vcf::header::record::value::{Collection, Map, map::{Contig, Info, Format, Filter}};
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::header::record::value::map::format::{Number as FmtNumber, Type as FmtType};
use noodles::vcf::variant::record::info::field::key as info_key;
use noodles::vcf::variant::record::samples::keys::key as fmt_key;
use noodles::vcf::variant::io::Write as _;
// The `RecordBuf` vocabulary is reached only from `build_record` and the tests it serves as the
// oracle for: production writes BCF and VCF bytes directly from `SiteMeta` + `[Call]`.
#[cfg(test)]
use noodles::vcf::variant::RecordBuf;
#[cfg(test)]
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
#[cfg(test)]
use noodles::vcf::variant::record_buf::samples::sample::value::{Array, Genotype, genotype::Allele};
#[cfg(test)]
use noodles::vcf::variant::record_buf::{AlternateBases, Filters as RecordFilters, Info as RecordInfo, Samples,
    samples::Keys, samples::sample::Value as SampleValue, info::field::Value as InfoValue};

use crate::{SiteMeta, Call, QcThresholds};
use crate::bcf_encoder;
use crate::bgzf_writer::{BlockPosition, ParallelBgzfWriter};
use std::collections::VecDeque;
use std::fs::File;
use std::io::BufWriter;
use crate::decode::{SidecarRow, SiteSource};
use crate::vcf_encoder;

/// FILTER applied to a site the unifier could not fold into a non-overlapping multi-allelic site,
/// so it carries one ALT with no assertion about REF/ALT presence (RNC `1`). The id and wording are
/// GLnexus's verbatim: consumers exclude these sites by filtering on this exact id.
pub(crate) const FILTER_MONOALLELIC: &str = "MONOALLELIC";
pub(crate) const FILTER_MONOALLELIC_DESCRIPTION: &str =
    "Site represents one ALT allele in a region with multiple variants that could not be unified \
into non-overlapping multi-allelic sites";

/// Every header line up to and including `FORMAT=<ID=GT>`, shared by the standard and the
/// genotype-only (`--format vcf-compact`) headers so the two cannot disagree on a site line.
fn header_through_genotype(contig: &str, contig_length: usize, glnexus_af: bool) -> vcf::header::Builder {
    // The AF description MUST track which provenance was written, or the header documents a field
    // the records do not contain. Under --glnexus-af that is the spec's own wording for a
    // primary-data estimate; by default AF is a plain AC/AN recount like bcftools +fill-tags.
    let af_description = if glnexus_af {
        "Allele frequency estimated from primary data, not called genotypes"
    } else {
        "Allele frequency computed from called genotypes (AC/AN)"
    };
    let mut contig_map = Map::<Contig>::new();
    *contig_map.length_mut() = Some(contig_length);

    Header::builder()
        .set_file_format(FileFormat::new(4, 3))
        .add_contig(contig, contig_map)
        .add_filter(FILTER_MONOALLELIC, Map::<Filter>::new(FILTER_MONOALLELIC_DESCRIPTION))
        .add_info(info_key::ALLELE_COUNT,
            Map::<Info>::new(InfoNumber::A, InfoType::Integer, "Allele count in genotypes"))
        .add_info(info_key::ALLELE_FREQUENCIES,
            Map::<Info>::new(InfoNumber::A, InfoType::Float, af_description))
        .add_info(info_key::TOTAL_ALLELE_COUNT,
            Map::<Info>::new(InfoNumber::Count(1), InfoType::Integer, "Total number of alleles in called genotypes"))
        .add_format(fmt_key::GENOTYPE,
            Map::<Format>::new(FmtNumber::Count(1), FmtType::String, "Genotype"))
}

/// The `--format vcf-compact` header: `GT` is the only FORMAT field declared.
pub(crate) fn build_genotype_only_header(contig: &str, contig_length: usize, sample_names: &[String],
    glnexus_af: bool) -> Header {
    let mut builder = header_through_genotype(contig, contig_length, glnexus_af);
    for name in sample_names {
        builder = builder.add_sample_name(name.clone());
    }
    builder.build()
}

/// `emit_liftover` gates the `AD`, `SB`, and `PL` FORMAT header lines together (all ride
/// `--liftover-fields`): off by default so today's output stays byte-identical `GT:DP:GQ:RNC`.
pub fn build_header(contig: &str, contig_length: usize, sample_names: &[String], emit_liftover: bool,
    glnexus_af: bool) -> Header {
    let mut builder = header_through_genotype(contig, contig_length, glnexus_af)
        .add_format(fmt_key::READ_DEPTH,
            Map::<Format>::new(FmtNumber::Count(1), FmtType::Integer, "Read depth"));
    if emit_liftover {
        builder = builder.add_format(fmt_key::READ_DEPTHS,
            Map::<Format>::new(FmtNumber::ReferenceAlternateBases, FmtType::Integer,
                "Allelic depths for the ref and alt alleles in the order listed"));
    }
    if emit_liftover {
        builder = builder.add_format("SB",
            Map::<Format>::new(FmtNumber::Count(4), FmtType::Integer,
                "Per-sample component statistics which comprise the Fishers Exact Test to detect strand bias."));
    }
    builder = builder
        .add_format(fmt_key::CONDITIONAL_GENOTYPE_QUALITY,
            Map::<Format>::new(FmtNumber::Count(1), FmtType::Integer, "Conditional genotype quality"));
    if emit_liftover {
        // ROUNDED_GENOTYPE_LIKELIHOODS == "PL" (Number=G, Type=Integer) — NOT
        // GENOTYPE_LIKELIHOODS == "GL" (Number=G, Type=Float), which is the wrong field.
        builder = builder.add_format(fmt_key::ROUNDED_GENOTYPE_LIKELIHOODS,
            Map::<Format>::new(FmtNumber::Samples, FmtType::Integer, "Phred-scaled genotype Likelihoods"));
    }
    builder = builder.add_format("RNC",
        Map::<Format>::new(FmtNumber::Count(2), FmtType::Character, "Reason for no call (per haplotype)"));
    for name in sample_names {
        builder = builder.add_sample_name(name.clone());
    }
    builder.build()
}

/// noodles' BCF encoder derives a multi-value FORMAT field's per-sample width as the max array
/// length across samples (`noodles-bcf` `record/codec/encoder/samples/values.rs::write_integer_array_values`,
/// where the whole-`None` arm is `None => {}`, contributing nothing to `max_len`). When EVERY sample
/// of a `Number=R`/`Number=G` field is whole-`None` — e.g. AD and PL at a no-observation monoallelic
/// site (`./.:.:.:.,.,.,.:.:.:M,M`) — that max is 0, so noodles emits a `Type::Int8(0)` descriptor
/// (0 values/sample) yet still writes one missing byte per sample, more data than the descriptor
/// declares; htslib's individuals-section walk then desyncs ("individuals section malformed or too
/// short"). htslib's own encoder never produces width 0: an all-missing collapsed field is written
/// width-1 (one missing sentinel per sample). Mirror that by widening an all-`None` column to a
/// width-1 all-missing array. This is decode/value-identical to the GLnexus CLI's BCF — NOT
/// raw-byte-identical: htslib (`bcf_update_format_int32`) instead keeps the FULL declared
/// per-sample width (e.g. 2 for biallelic AD, 3 for biallelic PL) and marks it missing with a
/// `bcf_int32_vector_end` sentinel at slot 1, while this fix writes a literal width-1 array. Both
/// encodings decode/render as a single `.` (via cyvcf2, bcftools, and this crate's own VCF writer:
/// a 1-element missing integer array and a whole-`None` value both serialize to `.`), so VCF text
/// is unaffected. A mixed column (any sample present) already has max ≥ its width, so it is left
/// untouched and its whole-`None` samples keep collapsing to a single `.`.
#[cfg(test)]
fn widen_all_missing_int_array_column(values: &mut [Vec<Option<SampleValue>>], col: usize) {
    let all_missing = values.iter().all(|row| row.get(col).is_some_and(Option::is_none));
    if all_missing {
        for row in values.iter_mut() {
            if let Some(slot) = row.get_mut(col) {
                *slot = Some(SampleValue::Array(Array::Integer(vec![None])));
            }
        }
    }
}

/// Build one variant record. NOTHING IN PRODUCTION CALLS THIS: both the BCF and the VCF arms now
/// serialise directly from `SiteMeta` + `[Call]` (`bcf_encoder.rs`, `vcf_encoder.rs`). It survives
/// as the reference implementation those two encoders are gated against, which is why it keeps
/// `rnc_dot_as_missing` — it must still be able to produce both encodings.
///
/// `rnc_dot_as_missing` selects the RNC encoding: GLnexus stores the literal '.' character (N_A)
/// for a called genotype, which the BCF path preserves (`false`). noodles percent-encodes a
/// literal '.' to `%2E` in VCF *text*, so the VCF path (`true`) renders the '.' code as the VCF
/// missing value instead — yielding bare `.` to match GLnexus's own VCF. Non-'.' RNC codes (e.g.
/// 'D', 'L', 'O') are unaffected in both modes.
///
/// FORMAT column layout: `emit_liftover` gates `AD`, `SB`, and `PL` together (all ride
/// `--liftover-fields`), off by default so output stays byte-identical `GT:DP:GQ:RNC`. When on,
/// `AD` is inserted right after `DP`, `SB` right after `AD`, and `PL` right after `GQ` (before
/// `RNC`), in both `keys` and each sample's `values`, matching index-for-index:
/// `GT:DP:AD:SB:GQ:PL:RNC`. `SB` is a BASIC field (Number=4): unlike `AD`/`PL`, a censored/absent
/// `SB` renders full-width `.,.,.,.` (GLnexus skips the all-missing collapse for BASIC fields,
/// `genotyper_utils.h:374`), so `None` is expanded to 4 explicit missing ints rather than pushed
/// through as a whole-field `None`.
///
/// AD/PL/SB come from `sidecar`, indexed by sample position, not from `Call` -- the reader keeps
/// one flat buffer per row instead of a `Vec` per sample per field. `RecordBuf` needs owned
/// values, so this copies each present slot vector out; that is one allocation per sample on a
/// path nothing in production takes, and it must NOT be propagated into `bcf_encoder`/
/// `vcf_encoder`, which read the sidecar's slices directly.
#[cfg(test)]
pub(crate) fn build_record(contig: &str, site: &SiteMeta, calls: Vec<Call>, sidecar: &SidecarRow, rnc_dot_as_missing: bool, emit_liftover: bool) -> Result<RecordBuf> {
    let alts: Vec<String> = site.alt_alleles.iter()
        .map(|a| String::from_utf8(a.clone()))
        .collect::<std::result::Result<_, _>>()?;

    // Keys/Info are FromIterator<String> — map the &'static str key constants through String::from.
    let info: RecordInfo = [
        (String::from(info_key::TOTAL_ALLELE_COUNT), Some(InfoValue::Integer(site.an as i32))),
        (String::from(info_key::ALLELE_COUNT),
            Some(InfoValue::from(site.ac.iter().map(|&c| Some(c as i32)).collect::<Vec<_>>()))),
        (String::from(info_key::ALLELE_FREQUENCIES),
            // BCF AF is IEEE-754 32-bit; the f64->f32 narrowing is intentional
            Some(InfoValue::from(site.af.iter().map(|&f| Some(f as f32)).collect::<Vec<_>>()))),
    ].into_iter().collect();

    let mut key_list = vec![fmt_key::GENOTYPE, fmt_key::READ_DEPTH];
    if emit_liftover {
        key_list.push(fmt_key::READ_DEPTHS);
    }
    if emit_liftover {
        key_list.push("SB");
    }
    key_list.push(fmt_key::CONDITIONAL_GENOTYPE_QUALITY);
    if emit_liftover {
        key_list.push(fmt_key::ROUNDED_GENOTYPE_LIKELIHOODS);
    }
    key_list.push("RNC");
    // Column indices of the collapsible multi-value integer fields (AD `Number=R`, PL `Number=G`),
    // needed for the whole-`None` BCF-width fixup below. `None` when emit_liftover is off.
    let ad_index = key_list.iter().position(|&k| k == fmt_key::READ_DEPTHS);
    let pl_index = key_list.iter().position(|&k| k == fmt_key::ROUNDED_GENOTYPE_LIKELIHOODS);
    let keys: Keys = key_list.into_iter().map(String::from).collect();

    // RNC = Number=2, Character: a 2-char array [r0, r1] (NOT a String). See build_record's doc
    // comment for why the '.' code is mapped to missing in the VCF path.
    let rnc_char = |code: char| -> Option<char> {
        if rnc_dot_as_missing && code == '.' { None } else { Some(code) }
    };
    let mut values: Vec<Vec<Option<SampleValue>>> = calls.into_iter().enumerate().map(|(sample_index, c)| {
        let mut v = vec![
            Some(SampleValue::Genotype(genotype_from(c.gt))),
            c.dp.map(|d| SampleValue::from(d as i32)),
        ];
        if emit_liftover {
            v.push(sidecar.ad.get(sample_index).map(|slots| SampleValue::from(slots.to_vec())));
        }
        if emit_liftover {
            // BASIC field (Number=4): a censored/absent SB renders full-width `.,.,.,.`,
            // NOT a single `.` — so expand None to 4 explicit missing ints here.
            let sb_values = sidecar.sb.get(sample_index)
                .map(<[Option<i32>]>::to_vec)
                .unwrap_or_else(|| vec![None; 4]);
            v.push(Some(SampleValue::from(sb_values)));
        }
        v.push(c.gq.map(|g| SampleValue::from(g as i32)));
        if emit_liftover {
            v.push(sidecar.pl.get(sample_index).map(|slots| SampleValue::from(slots.to_vec())));
        }
        v.push(Some(SampleValue::from(vec![rnc_char(c.rnc.0), rnc_char(c.rnc.1)])));
        v
    }).collect();

    // AD/PL are collapsible multi-value integer fields; a whole-`None` column must be encoded
    // width-1 (single missing per sample), not width-0, for a valid BCF individuals section.
    if let Some(col) = ad_index {
        widen_all_missing_int_array_column(&mut values, col);
    }
    if let Some(col) = pl_index {
        widen_all_missing_int_array_column(&mut values, col);
    }

    let start = Position::new((site.start + 1) as usize).context("variant start + 1 == 0")?;
    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(contig.to_string())
        .set_variant_start(start)
        .set_reference_bases(String::from_utf8(site.ref_allele.clone())?)
        .set_alternate_bases(AlternateBases::from(alts))
        .set_info(info)
        .set_samples(Samples::new(keys, values));
    // QUAL = site.qual (max AQ across ALTs, C++ genotyper.cc:908). i32 -> f32 is exact for
    // all realistic AQ magnitudes. None (legacy stores) leaves QUAL missing -> renders '.'.
    if let Some(q) = site.qual {
        builder = builder.set_quality_score(q as f32);
    }
    // A non-monoallelic site is left with NO filter (renders '.'), not PASS -- GLnexus emits '.'
    // there, and Filters::default() is empty rather than PASS.
    if site.monoallelic {
        builder = builder.set_filters(
            [String::from(FILTER_MONOALLELIC)].into_iter().collect::<RecordFilters>());
    }
    Ok(builder.build())
}

const CSI_MIN_SHIFT: u8 = 14;
const CSI_DEPTH: u8 = 5;
const REFERENCE_SEQUENCE_ID: usize = 0;

/// BGZF frames average ~5 KB at 82k samples. Unbuffered, that was ~1.2M writes per shard straight
/// to a network filesystem (14 per frame before frames were assembled in memory).
const OUTPUT_BUFFER_BYTES: usize = 1 << 20;

type BgzfOutput = ParallelBgzfWriter<BufWriter<File>>;

fn create_bgzf_output(output: &std::path::Path, compress_workers: usize) -> Result<BgzfOutput> {
    let file = File::create(output).with_context(|| format!("creating {}", output.display()))?;
    ParallelBgzfWriter::new(BufWriter::with_capacity(OUTPUT_BUFFER_BYTES, file), compress_workers)
        .context("starting the BGZF compression workers")
}

/// A BGZF-backed variant writer the CSI-indexing loop can drive: write a header, encode+write each
/// site's calls, and expose the BGZF stream so the loop can take positions between records (for
/// the index chunks) and finalize it. Implemented for both the BCF and the VCF writer so the loop
/// is written once.
///
/// `State` is per-implementor state the caller builds once before the record loop, threaded `&mut`
/// into every `write_calls`. Being an associated type is what lets the two implementors carry
/// different per-export data behind one uniform signature: BCF holds the direct encoder's resolved
/// string-map key indices and scratch buffers (`bcf_encoder::BcfEncodeState`) so they are not
/// rebuilt per record, while VCF holds `vcf_encoder::VcfEncodeState`, its resolved contig bytes
/// and precomputed FORMAT keys, symmetrically with the BCF arm. Everything loop-invariant lives
/// there, so `write_calls` takes only what genuinely varies per record. The caller builds it, not
/// the writer, because one VCF writer serves both the standard and the genotype-only encoder.
trait IndexedVariantWriter {
    type State;
    fn write_header(&mut self, header: &Header) -> Result<()>;
    fn write_calls(
        &mut self,
        state: &mut Self::State,
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
    ) -> Result<()>;
    fn bgzf(&self) -> &BgzfOutput;
    fn bgzf_mut(&mut self) -> &mut BgzfOutput;
}

impl IndexedVariantWriter for bcf::io::Writer<BgzfOutput> {
    type State = bcf_encoder::BcfEncodeState;

    fn write_header(&mut self, header: &Header) -> Result<()> {
        self.write_variant_header(header)?;
        Ok(())
    }
    fn write_calls(
        &mut self,
        state: &mut Self::State,
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
    ) -> Result<()> {
        let bytes = state.encode(bcf_encoder::RecordData { site, calls, sidecar })?;
        std::io::Write::write_all(self.get_mut(), bytes)?;
        Ok(())
    }
    fn bgzf(&self) -> &BgzfOutput {
        self.get_ref()
    }
    fn bgzf_mut(&mut self) -> &mut BgzfOutput {
        self.get_mut()
    }
}

/// Names the build that wrote the file, like bcftools' `##bcftools_viewVersion`.
fn with_exporter_version(header: &Header) -> Result<Header> {
    let mut header = header.clone();
    let key = "varoco_exportVersion".parse().context("parsing the version header key")?;
    header.other_records_mut().insert(
        key,
        Collection::Unstructured(vec![env!("VAROCO_BUILD_VERSION").to_string()]),
    );
    Ok(header)
}

/// Records that `--enable-qc` masked the genotypes, and with which thresholds.
pub(crate) fn with_qc_record(header: &Header, thresholds: QcThresholds) -> Result<Header> {
    let mut header = header.clone();
    let key = "varoco_exportQC".parse().context("parsing the QC header key")?;
    header
        .other_records_mut()
        .insert(key, Collection::Unstructured(vec![thresholds.header_value()]));
    Ok(header)
}

/// A written record whose index chunk may still refer to blocks that are being compressed.
#[derive(Clone, Copy)]
struct PendingRecord {
    start: Position,
    end: Position,
    chunk_start: BlockPosition,
    chunk_end: BlockPosition,
}

/// Feeds the indexer, in write order, every pending record whose chunk bounds have become virtual
/// positions, then lets the writer forget block offsets that no pending record can still need.
fn index_resolved_records(
    indexer: &mut Indexer<BinnedIndex>,
    linear: &mut LinearIndex,
    pending: &mut VecDeque<PendingRecord>,
    bgzf: &mut BgzfOutput,
) -> Result<()> {
    while let Some(&record) = pending.front() {
        let (Some(chunk_start), Some(chunk_end)) =
            (bgzf.resolve(record.chunk_start)?, bgzf.resolve(record.chunk_end)?)
        else {
            break;
        };
        indexer.add_record(
            Some((REFERENCE_SEQUENCE_ID, record.start, record.end, true)),
            Chunk::new(chunk_start, chunk_end),
        )?;
        linear.add(usize::from(record.start) as u64 - 1, usize::from(record.end) as u64, chunk_start)?;
        pending.pop_front();
    }
    let oldest_needed = pending.front().map_or(bgzf.position().block, |record| record.chunk_start.block);
    bgzf.release_before(oldest_needed);
    Ok(())
}

/// Stream `(SiteMeta, Vec<Call>)` into `writer`, building a CSI index over the BGZF virtual
/// positions and writing it to `<output>.csi`. Records must be coordinate-sorted (guaranteed by
/// the single-contig unifier output ordering). `csi_header` is `None` for self-describing BCF and
/// `Some(..)` for text VCF, which needs a tabix-style header to be region-queryable.
#[allow(clippy::too_many_arguments)]
fn write_indexed<Wr: IndexedVariantWriter>(
    mut writer: Wr,
    mut state: Wr::State,
    output: &std::path::Path,
    header: &Header,
    contig: &str,
    csi_header: Option<CsiHeader>,
    glnexus_af: bool,
    header_on_own_block: bool,
    mut paired: impl SiteSource,
) -> Result<usize> {
    writer.write_header(&with_exporter_version(header)?)?;
    // The join byte-copies each shard's body without its header, so the header must end its own BGZF block.
    if header_on_own_block {
        std::io::Write::flush(writer.bgzf_mut()).context("ending the header's BGZF block")?;
    }

    let mut indexer = Indexer::<BinnedIndex>::new(CSI_MIN_SHIFT, CSI_DEPTH);
    if let Some(csi_header) = csi_header {
        indexer = indexer.set_header(csi_header);
    }
    let mut linear = LinearIndex::new(CSI_MIN_SHIFT, CSI_DEPTH);
    let mut pending = VecDeque::new();

    let mut written = 0usize;
    // `while let`, not `for`: a `for` loop holds the mutable borrow across its body, so
    // `paired.sidecar()` inside it would not borrow-check. The owned item ends that borrow.
    while let Some(item) = paired.next_site() {
        let (site, calls) = item?;
        let sidecar = paired.sidecar();
        // AN/AC always come from the calls being written; AF too, unless --glnexus-af. QUAL is
        // deliberately left alone (see recompute_allele_stats).
        let site = crate::apply_emitted_allele_stats(site, &calls, glnexus_af);
        let site_start_plus_one = site.start.checked_add(1).context("variant start + 1 overflowed")?;
        let start = Position::new(site_start_plus_one as usize).context("variant start + 1 == 0")?;
        let end = Position::new(site.end as usize).context("variant end == 0")?;

        let chunk_start = writer.bgzf().position();
        writer
            .write_calls(&mut state, &site, &calls, sidecar)
            .with_context(|| format!("writing the record at {contig}:{site_start_plus_one}"))?;
        let chunk_end = writer.bgzf().position();

        pending.push_back(PendingRecord { start, end, chunk_start, chunk_end });
        index_resolved_records(&mut indexer, &mut linear, &mut pending, writer.bgzf_mut())?;
        written += 1;
    }

    writer.bgzf_mut().try_finish()?;
    index_resolved_records(&mut indexer, &mut linear, &mut pending, writer.bgzf_mut())?;
    anyhow::ensure!(pending.is_empty(), "{} records were never indexed", pending.len());

    let index: csi::Index = csi_index::with_linear_offsets(&indexer.build(1), &[linear])?;
    let mut csi_path = output.as_os_str().to_owned();
    csi_path.push(".csi");
    csi_index::write(std::path::Path::new(&csi_path), &index)?;
    Ok(written)
}

/// Write a BGZF-compressed BCF to `output` plus a native CSI sidecar at `<output>.csi`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_bcf_indexed(
    output: &std::path::Path,
    header: &Header,
    contig: &str,
    emit_liftover: bool,
    glnexus_af: bool,
    header_on_own_block: bool,
    compress_workers: usize,
    paired: impl SiteSource,
) -> Result<usize> {
    let state = bcf_encoder::BcfEncodeState::new(header, contig, emit_liftover)?;
    let writer = bcf::io::Writer::from(create_bgzf_output(output, compress_workers)?);
    write_indexed(writer, state, output, header, contig, None, glnexus_af, header_on_own_block, paired)
}

impl IndexedVariantWriter for vcf::io::Writer<BgzfOutput> {
    type State = vcf_encoder::VcfEncodeState;

    fn write_header(&mut self, header: &Header) -> Result<()> {
        self.write_variant_header(header)?;
        Ok(())
    }
    fn write_calls(
        &mut self,
        state: &mut Self::State,
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
    ) -> Result<()> {
        // One write_all per record, as before. A BufWriter ABOVE the BGZF writer does NOT work
        // here and was measured: `flush` propagates to the inner writer, and the position must
        // flush to stay exact for CSI, so every record would close a BGZF block. That changes
        // block boundaries (so the bytes change) and adds enough deflate calls to erase the gain.
        // The BufWriter in `create_bgzf_output` sits BELOW it, where block boundaries are fixed.
        let bytes = state.encode(site, calls, sidecar)?;
        std::io::Write::write_all(self.get_mut(), bytes)?;
        Ok(())
    }
    fn bgzf(&self) -> &BgzfOutput {
        self.get_ref()
    }
    fn bgzf_mut(&mut self) -> &mut BgzfOutput {
        self.get_mut()
    }
}

/// Build the tabix-style CSI header a bgzipped text VCF needs for htslib region queries: the VCF
/// column layout (CHROM col 1, POS col 2, '#' comments) from `Builder::vcf()`, plus the single
/// exported contig name so region strings resolve to reference-sequence id 0.
fn vcf_tabix_header(contig: &str) -> CsiHeader {
    use noodles::csi::binning_index::index::header::{Builder as CsiHeaderBuilder, ReferenceSequenceNames};
    let names: ReferenceSequenceNames = std::iter::once(contig.as_bytes().to_vec().into()).collect();
    CsiHeaderBuilder::vcf().set_reference_sequence_names(names).build()
}

/// Write a BGZF-compressed VCF to `output` plus a native CSI sidecar at `<output>.csi`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_vcf_indexed(
    output: &std::path::Path,
    header: &Header,
    contig: &str,
    emit_liftover: bool,
    glnexus_af: bool,
    header_on_own_block: bool,
    compress_workers: usize,
    paired: impl SiteSource,
) -> Result<usize> {
    let state = vcf_encoder::VcfEncodeState::new(header, contig, emit_liftover)?;
    write_vcf_with_state(output, header, contig, state, glnexus_af, header_on_own_block, compress_workers, paired)
}

/// [`write_vcf_indexed`] for `--format vcf-compact`: every sample column is the bare `GT`. `header`
/// must come from [`build_genotype_only_header`].
pub(crate) fn write_genotype_only_vcf_indexed(
    output: &std::path::Path,
    header: &Header,
    contig: &str,
    glnexus_af: bool,
    header_on_own_block: bool,
    compress_workers: usize,
    paired: impl SiteSource,
) -> Result<usize> {
    let state = vcf_encoder::VcfEncodeState::genotype_only(header, contig)?;
    write_vcf_with_state(output, header, contig, state, glnexus_af, header_on_own_block, compress_workers, paired)
}

#[allow(clippy::too_many_arguments)]
fn write_vcf_with_state(
    output: &std::path::Path,
    header: &Header,
    contig: &str,
    state: vcf_encoder::VcfEncodeState,
    glnexus_af: bool,
    header_on_own_block: bool,
    compress_workers: usize,
    paired: impl SiteSource,
) -> Result<usize> {
    let writer = vcf::io::Writer::new(create_bgzf_output(output, compress_workers)?);
    write_indexed(writer, state, output, header, contig, Some(vcf_tabix_header(contig)), glnexus_af, header_on_own_block, paired)
}

// Infallible — Allele fields are private; use Allele::new and collect via FromIterator.
#[cfg(test)]
fn genotype_from(gt: (Option<u8>, Option<u8>)) -> Genotype {
    [gt.0, gt.1].into_iter()
        .map(|a| Allele::new(a.map(usize::from), Phasing::Unphased))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::decode::{VecSiteSource, absent_sidecar_row, sidecar_row_from};

    #[test]
    fn header_has_contig_info_format_samples() {
        let h = build_header("chr22", 50_818_468, &["S0".into(), "S1".into()], false, false);
        assert!(h.contigs().contains_key("chr22"));
        assert!(h.infos().contains_key("AC") && h.infos().contains_key("AF") && h.infos().contains_key("AN"));
        assert!(h.formats().contains_key("GT") && h.formats().contains_key("DP")
            && h.formats().contains_key("GQ") && h.formats().contains_key("RNC"));
        assert_eq!(h.sample_names().len(), 2);
        // emit_liftover = false (the default, off unless --liftover-fields): no AD/PL header line.
        assert!(!h.formats().contains_key("AD"), "AD must not be in header when emit_liftover is off");
        assert!(!h.formats().contains_key("PL"), "PL must not be in header when emit_liftover is off");
    }

    #[test]
    fn genotype_only_header_declares_only_gt_and_keeps_every_site_line() {
        let names: Vec<String> = vec!["S0".into(), "S1".into()];
        for glnexus_af in [false, true] {
            let genotype_only = build_genotype_only_header("chr22", 50_818_468, &names, glnexus_af);
            let standard = build_header("chr22", 50_818_468, &names, false, glnexus_af);
            let formats: Vec<&str> = genotype_only.formats().keys().map(String::as_str).collect();
            assert_eq!(formats, ["GT"]);
            assert_eq!(genotype_only.formats().get("GT"), standard.formats().get("GT"));
            assert_eq!(genotype_only.file_format(), standard.file_format());
            assert_eq!(genotype_only.contigs(), standard.contigs());
            assert_eq!(genotype_only.filters(), standard.filters());
            assert_eq!(genotype_only.infos(), standard.infos(), "glnexus_af={glnexus_af}");
            assert_eq!(genotype_only.sample_names(), standard.sample_names());
        }
    }

    #[test]
    fn header_emits_ad_format_when_requested() {
        use noodles::vcf::header::record::value::map::format::{Number as FmtNumber, Type as FmtType};

        let h = build_header("chr22", 50_818_468, &["S0".into()], true, false);
        let ad = h.formats().get("AD").expect("AD must be in header when emit_liftover is on");
        assert_eq!(ad.number(), FmtNumber::ReferenceAlternateBases);
        assert_eq!(ad.ty(), FmtType::Integer);
    }

    #[test]
    fn header_emits_pl_format_when_requested() {
        use noodles::vcf::header::record::value::map::format::{Number as FmtNumber, Type as FmtType};

        let h = build_header("chr22", 50_818_468, &["S0".into()], true, false);
        let pl = h.formats().get("PL").expect("PL must be in header when emit_liftover is on");
        assert_eq!(pl.number(), FmtNumber::Samples, "PL Number must be G (Samples)");
        assert_eq!(pl.ty(), FmtType::Integer);
    }

    #[test]
    fn build_record_encodes_site_and_genotypes() {
        let site = SiteMeta {
            start: 99,
            end: 100,
            ref_allele: b"A".to_vec(),
            alt_alleles: vec![b"T".to_vec(), b"AT".to_vec()],
            ac: vec![3, 1],
            af: vec![0.3, 0.1],
            an: 10,
            monoallelic: false,
            qual: None,
        };

        let calls = vec![
            // 0/1 with dp+gq present; rnc = ".."
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            // ./2 half-call; dp missing
            Call { gt: (None, Some(2)), dp: None, gq: Some(10), rnc: ('L', '.') },
            // ./.  no-call; dp+gq missing
            Call { gt: (None, None), dp: None, gq: None, rnc: ('.', '.') },
            // 1/1 hom-alt; gq missing
            Call { gt: (Some(1), Some(1)), dp: Some(20), gq: None, rnc: ('.', '.') },
        ];

        // rnc_dot_as_missing = false: BCF-mode literal RNC, so '.' stays Some('.').
        // emit_liftover = false: the default output (no liftover fields), keys stay GT:DP:GQ:RNC.
        let record = build_record("chr19", &site, calls, &absent_sidecar_row(), false, false).unwrap();

        // POS = start + 1 = 100
        assert_eq!(record.variant_start(), Some(Position::new(100).unwrap()));

        // REF and ALT alleles
        assert_eq!(record.reference_bases(), "A");
        let alt_strings: Vec<&str> = record.alternate_bases().as_ref().iter().map(String::as_str).collect();
        assert_eq!(alt_strings, vec!["T", "AT"]);

        // INFO AN, AC
        let info = record.info();
        assert_eq!(info.get(info_key::TOTAL_ALLELE_COUNT), Some(Some(&InfoValue::Integer(10))));
        assert_eq!(
            info.get(info_key::ALLELE_COUNT),
            Some(Some(&InfoValue::from(vec![Some(3i32), Some(1i32)]))),
        );

        // Per-sample GT, DP, GQ, RNC via direct value comparison
        let samples = record.samples();

        // Expected genotypes built via the same helper
        let expected_gts = [
            SampleValue::Genotype(genotype_from((Some(0), Some(1)))),
            SampleValue::Genotype(genotype_from((None, Some(2)))),
            SampleValue::Genotype(genotype_from((None, None))),
            SampleValue::Genotype(genotype_from((Some(1), Some(1)))),
        ];

        for (i, expected_gt) in expected_gts.iter().enumerate() {
            let sample = samples.get_index(i).unwrap();
            assert_eq!(sample.values().first().unwrap().as_ref().unwrap(), expected_gt,
                "GT mismatch at sample {i}");
        }

        // Rendering assertions: verify genotype_from produces the correct VCF string
        // representation, catching any noodles rendering bug for missing-position alleles.
        // Genotype has FromStr but not Display; use FromStr round-trip as the independent check.
        assert_eq!(genotype_from((Some(0), Some(1))), "0/1".parse::<Genotype>().unwrap());
        assert_eq!(genotype_from((None, Some(2))), "./2".parse::<Genotype>().unwrap());
        assert_eq!(genotype_from((None, None)), "./.".parse::<Genotype>().unwrap());
        assert_eq!(genotype_from((Some(1), Some(1))), "1/1".parse::<Genotype>().unwrap());

        // DP: present for samples 0 and 3; absent for 1 and 2
        {
            let sample0 = samples.get_index(0).unwrap();
            assert_eq!(sample0.values()[1], Some(SampleValue::Integer(30)));
            let sample1 = samples.get_index(1).unwrap();
            assert_eq!(sample1.values()[1], None);
            let sample2 = samples.get_index(2).unwrap();
            assert_eq!(sample2.values()[1], None);
            let sample3 = samples.get_index(3).unwrap();
            assert_eq!(sample3.values()[1], Some(SampleValue::Integer(20)));
        }

        // GQ: present for samples 0 and 1; absent for 2 and 3
        {
            let sample0 = samples.get_index(0).unwrap();
            assert_eq!(sample0.values()[2], Some(SampleValue::Integer(99)));
            let sample1 = samples.get_index(1).unwrap();
            assert_eq!(sample1.values()[2], Some(SampleValue::Integer(10)));
            let sample2 = samples.get_index(2).unwrap();
            assert_eq!(sample2.values()[2], None);
            let sample3 = samples.get_index(3).unwrap();
            assert_eq!(sample3.values()[2], None);
        }

        // RNC: Character array [r0, r1]
        {
            // sample1 has ('L', '.') — the one interesting case
            let sample1 = samples.get_index(1).unwrap();
            assert_eq!(
                sample1.values()[3],
                Some(SampleValue::Array(Array::Character(vec![Some('L'), Some('.')]))),
            );
            // sample0 has ('.', '.')
            let sample0 = samples.get_index(0).unwrap();
            assert_eq!(
                sample0.values()[3],
                Some(SampleValue::Array(Array::Character(vec![Some('.'), Some('.')]))),
            );
        }
    }

    #[test]
    fn build_record_sets_quality_score_when_present() {
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: Some(142),
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let record = build_record("chr19", &site, calls, &absent_sidecar_row(), false, false).unwrap();
        assert_eq!(record.quality_score(), Some(142.0), "QUAL = site.qual as f32");
    }

    #[test]
    fn build_record_leaves_quality_missing_when_none() {
        // Legacy stores (no qual column) -> SiteMeta.qual None -> QUAL missing ('.').
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let record = build_record("chr19", &site, calls, &absent_sidecar_row(), false, false).unwrap();
        assert_eq!(record.quality_score(), None, "no qual -> missing QUAL");
    }

    #[test]
    fn build_record_emits_present_zero_quality() {
        // Spec: a literal QUAL of 0 (max AQ == 0) must render present as `0`, NOT missing `.`.
        // noodles distinguishes Some(0.0) from None, so this pins Some(0) staying present.
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: Some(0),
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let record = build_record("chr19", &site, calls, &absent_sidecar_row(), false, false).unwrap();
        assert_eq!(record.quality_score(), Some(0.0), "qual 0 must render present as 0, not missing");
    }

    #[test]
    fn vcf_csi_offsets_actually_resolve_to_the_right_record() {
        // The line buffer in VcfEncodeState exists because writing each FORMAT field straight
        // into BGZF is slow. The tempting alternative -- a BufWriter around the BGZF writer -- was
        // tried and is WRONG: `flush` propagates to the inner writer, and `virtual_position` has to
        // flush to stay exact, so every record would close a BGZF block and the recorded chunk
        // offsets would shift. The sibling test above only checks that a .csi EXISTS and carries a
        // tabix header; it would pass with completely bogus offsets inside. This one makes the
        // index do its job: a region query must return exactly the record covering that position.
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("indexed.vcf.gz");
        let header = build_header("chr22", 50_818_468, &["S0".into(), "S1".into()], false, false);

        // Two sites far enough apart to land in different CSI bins.
        let site0 = SiteMeta {
            start: 999, end: 1000, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.25], an: 4, monoallelic: false, qual: None,
        };
        let site1 = SiteMeta {
            start: 4_000_999, end: 4_001_000, ref_allele: b"G".to_vec(), alt_alleles: vec![b"C".to_vec()],
            ac: vec![2], af: vec![0.5], an: 4, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('.', '.') },
        ];
        write_vcf_indexed(
            &out_vcf, &header, "chr22", false, false, false, 2,
            VecSiteSource::plain(vec![Ok((site0, calls.clone())), Ok((site1, calls))]),
        )
        .unwrap();

        // Query the SECOND site by region. This only succeeds if the chunk offset recorded for it
        // points at where that record really starts in the BGZF stream.
        let output = std::process::Command::new("bcftools")
            .args(["view", "-H", "-r", "chr22:4001000-4001000"])
            .arg(&out_vcf)
            .output()
            .expect("bcftools must be on PATH to run this test");
        assert!(
            output.status.success(),
            "bcftools region query failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let rows: Vec<&str> = std::str::from_utf8(&output.stdout)
            .unwrap()
            .lines()
            .filter(|l| !l.is_empty())
            .collect();
        assert_eq!(rows.len(), 1, "region query must return exactly the one site there");
        let fields: Vec<&str> = rows[0].split('\t').collect();
        assert_eq!(fields[1], "4001000", "wrong record: CSI offsets do not resolve");
        assert_eq!(fields[3], "G");
        assert_eq!(fields[4], "C");
    }

    #[test]
    fn write_vcf_indexed_roundtrips_and_writes_vcf_csi_header() {
        use noodles::bgzf;
        use noodles::csi::BinningIndex;
        use noodles::csi::binning_index::index::header::Format as CsiFormat;
        use std::fs::File;

        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out.vcf.gz");

        let header = build_header("chr22", 50_818_468, &["S0".into(), "S1".into()], false, false);

        // Two coordinate-sorted sites, two samples each.
        let site0 = SiteMeta {
            start: 999, end: 1000, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.25], an: 4, monoallelic: false, qual: None,
        };
        let site1 = SiteMeta {
            start: 1999, end: 2001, ref_allele: b"AC".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![2], af: vec![0.5], an: 4, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('.', '.') },
        ];
        let paired = VecSiteSource::plain(vec![
            Ok((site0, calls.clone())),
            Ok((site1, calls.clone())),
        ]);

        let written = write_vcf_indexed(&out_vcf, &header, "chr22", false, false, false, 2, paired).unwrap();
        assert_eq!(written, 2);

        // .csi sidecar exists and is non-empty.
        let mut csi_os = out_vcf.as_os_str().to_owned();
        csi_os.push(".csi");
        let csi_path = std::path::PathBuf::from(csi_os);
        assert!(csi_path.exists(), ".csi sidecar missing");
        assert!(csi_path.metadata().unwrap().len() > 0, ".csi sidecar is empty");

        // The CSI carries a tabix-style header with VCF format (required for text-VCF region queries).
        let index = noodles::csi::fs::read(&csi_path).unwrap();
        let idx_header = index.header().expect("CSI missing tabix header");
        assert!(matches!(idx_header.format(), CsiFormat::Vcf), "CSI format is not Vcf");

        // The bgzipped VCF re-reads: header (contig, samples, RNC) + 2 records.
        let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&out_vcf).unwrap()));
        let read_header = reader.read_header().unwrap();
        assert!(read_header.contigs().contains_key("chr22"));
        assert_eq!(read_header.sample_names().len(), 2);
        assert!(read_header.formats().contains_key("RNC"));
        let records: Vec<_> = reader.records().collect::<std::result::Result<_, _>>().unwrap();
        assert_eq!(records.len(), 2, "expected 2 VCF records");
    }

    #[test]
    fn build_record_vcf_maps_rnc_dot_to_missing() {
        // VCF mode (rnc_dot_as_missing = true): the '.' RNC code becomes the missing value (renders
        // bare '.'), while a non-'.' code like 'L' is unchanged. BCF mode keeps the literal '.'
        // (covered by build_record_encodes_site_and_genotypes).
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(0)), dp: Some(5), gq: Some(15), rnc: ('.', '.') },
            Call { gt: (None, Some(1)), dp: None, gq: Some(10), rnc: ('L', '.') },
        ];
        let record = build_record("chr19", &site, calls, &absent_sidecar_row(), true, false).unwrap();
        let samples = record.samples();
        // sample 0 RNC ('.','.') -> [missing, missing]
        let s0 = samples.get_index(0).unwrap();
        assert_eq!(s0.values()[3], Some(SampleValue::Array(Array::Character(vec![None, None]))));
        // sample 1 RNC ('L','.') -> [Some('L'), missing]
        let s1 = samples.get_index(1).unwrap();
        assert_eq!(s1.values()[3], Some(SampleValue::Array(Array::Character(vec![Some('L'), None]))));
    }

    #[test]
    fn write_vcf_indexed_renders_bare_gt_and_rnc() {
        // Regression for two bugs a bcftools parse caught: the VCF text must declare file format 4.3
        // so genotypes render without a leading separator (`0/0`, not `/0/0`), and the RNC '.' must
        // render as bare '.' (not the spec-2024 percent-encoding `%2E`) to match GLnexus's own VCF.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out.vcf.gz");
        let header = build_header("chr19", 58_617_616, &["S0".into()], false, false);
        let site = SiteMeta {
            start: 999, end: 1000, ref_allele: b"G".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![0], af: vec![0.0], an: 2, monoallelic: false, qual: None,
        };
        // Called hom-ref: gt 0/0, rnc ('.','.') — the exact case that rendered `/0/0` and `%2E,%2E`.
        let calls = vec![Call { gt: (Some(0), Some(0)), dp: Some(6), gq: Some(18), rnc: ('.', '.') }];
        write_vcf_indexed(&out_vcf, &header, "chr19", false, false, false, 2,
            VecSiteSource::plain(vec![Ok((site, calls))])).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap())
            .read_to_string(&mut text)
            .unwrap();

        assert!(text.contains("##fileformat=VCFv4.3"), "expected VCFv4.3 in header");
        let data_line = text.lines().find(|l| !l.starts_with('#')).expect("no data record");
        let cols: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(cols[8], "GT:DP:GQ:RNC", "FORMAT column");
        // Bare GT (no leading '/') and bare RNC (no %2E).
        assert_eq!(cols[9], "0/0:6:18:.,.", "sample field must have bare GT and bare RNC");
    }

    #[test]
    fn build_record_emits_ad_after_dp_when_requested() {
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (Some(vec![Some(7), Some(3)]), None, None),
            (Some(vec![None, Some(3)]), None, None),
            (None, None, None),
        ]);
        let record = build_record("chr19", &site, calls, &sidecar, false, true).unwrap();
        let samples = record.samples();

        let key_strs: Vec<&str> = samples.keys().as_ref().iter().map(String::as_str).collect();
        assert_eq!(key_strs, vec!["GT", "DP", "AD", "SB", "GQ", "PL", "RNC"], "AD must sit right after DP");

        // AD is index 2 (GT=0, DP=1, AD=2, SB=3, GQ=4, PL=5, RNC=6).
        let s0 = samples.get_index(0).unwrap();
        assert_eq!(s0.values()[2], Some(SampleValue::Array(Array::Integer(vec![Some(7), Some(3)]))));
        let s1 = samples.get_index(1).unwrap();
        assert_eq!(s1.values()[2], Some(SampleValue::Array(Array::Integer(vec![None, Some(3)]))), "per-slot missing");
        let s2 = samples.get_index(2).unwrap();
        assert_eq!(s2.values()[2], None, "an absent AD with emit_liftover=true is a whole-field missing value");
    }

    #[test]
    fn build_record_emits_pl_after_gq_when_requested() {
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (Some(vec![Some(7), Some(3)]), Some(vec![Some(58), Some(0), Some(174)]), None),
            (Some(vec![Some(7), Some(3)]), Some(vec![Some(58), None, Some(174)]), None),
            (None, None, None),
        ]);
        let record = build_record("chr19", &site, calls, &sidecar, false, true).unwrap();
        let samples = record.samples();

        let key_strs: Vec<&str> = samples.keys().as_ref().iter().map(String::as_str).collect();
        assert_eq!(key_strs, vec!["GT", "DP", "AD", "SB", "GQ", "PL", "RNC"], "PL must sit right after GQ");

        // PL is index 5 (GT=0, DP=1, AD=2, SB=3, GQ=4, PL=5, RNC=6).
        let s0 = samples.get_index(0).unwrap();
        assert_eq!(
            s0.values()[5],
            Some(SampleValue::Array(Array::Integer(vec![Some(58), Some(0), Some(174)]))),
        );
        let s1 = samples.get_index(1).unwrap();
        assert_eq!(
            s1.values()[5],
            Some(SampleValue::Array(Array::Integer(vec![Some(58), None, Some(174)]))),
            "per-slot missing",
        );
        let s2 = samples.get_index(2).unwrap();
        assert_eq!(s2.values()[5], None, "an absent PL with emit_liftover=true is a whole-field missing value");
    }

    // Write one record's calls to a real BCF via write_bcf_indexed and read it back with
    // `bcftools view -H`. Returns the data lines on a clean read, or the bcftools stderr if
    // bcf_record_check rejects the individuals section. Guards the whole-`None` AD/PL width fix:
    // htslib is the arbiter of BCF validity, so the regression must exercise the real binary path.
    fn roundtrip_bcf_through_bcftools(
        calls: Vec<Call>,
        sidecar: SidecarRow,
        n_alt: usize,
    ) -> std::result::Result<String, String> {
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("iso.bcf");
        let names: Vec<String> = (0..calls.len()).map(|i| format!("S{i}")).collect();
        let header = build_header("chr19", 58_617_616, &names, true, false);
        let alts: Vec<Vec<u8>> = (0..n_alt).map(|_| b"A".to_vec()).collect();
        let site = SiteMeta {
            start: 71318, end: 71319, ref_allele: b"G".to_vec(), alt_alleles: alts,
            ac: vec![0; n_alt], af: vec![0.0; n_alt], an: 4, monoallelic: true, qual: None,
        };
        write_bcf_indexed(&out_bcf, &header, "chr19", true, false, false, 2,
            VecSiteSource::new(vec![Ok((site, calls))], sidecar)).unwrap();
        let output = std::process::Command::new("bcftools")
            .args(["view", "-H"]).arg(&out_bcf).output().unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr).to_string();
        if stderr.contains("bcf_record_check") || !output.status.success() {
            Err(stderr)
        } else {
            Ok(String::from_utf8_lossy(&output.stdout).to_string())
        }
    }

    // Extract the colon-delimited sample fields (sample columns start at index 9) of the first
    // data line, for asserting the round-tripped per-sample values.
    fn sample_fields(line: &str) -> Vec<Vec<String>> {
        line.trim_end().split('\t').skip(9)
            .map(|s| s.split(':').map(str::to_string).collect())
            .collect()
    }

    // Runs `bcftools query -f <fmt> <path>` and splits stdout into per-line, tab-delimited fields
    // -- one line per sample-iteration of the format string's `[...]` block. Used by the direct
    // encoder's htslib round-trip test below, which reads each FORMAT key back by name rather than
    // by positional `:`-split index (sample_fields), so it is unaffected by FORMAT column order.
    fn bcftools_query(path: &std::path::Path, fmt: &str) -> Vec<Vec<String>> {
        let output = std::process::Command::new("bcftools")
            .args(["query", "-f", fmt])
            .arg(path)
            .output()
            .expect("bcftools must be on PATH to run this test");
        assert!(
            output.status.success(),
            "bcftools query failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8_lossy(&output.stdout)
            .lines()
            .map(|line| line.split('\t').map(str::to_string).collect())
            .collect()
    }

    /// The MONOALLELIC FILTER must actually reach the bytes, in BOTH formats, and must be ABSENT
    /// on an ordinary site. The cross-encoder matrix only proves the direct and reference arms
    /// AGREE -- they would agree just as happily if both emitted no filter at all -- so this
    /// asserts the rendered FILTER column itself, through htslib for BCF and as text for VCF.
    #[test]
    fn monoallelic_filter_is_emitted_for_monoallelic_sites_only() {
        let calls = vec![Call {
            gt: (Some(0), Some(1)), dp: Some(10), gq: Some(40), rnc: ('.', '.'),
        }];
        let mono = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"CAG".to_vec(), alt_alleles: vec![b"C".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: true, qual: Some(90),
        };
        let plain = SiteMeta {
            start: 2000, end: 2001, ref_allele: b"G".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: Some(90),
        };
        let header = build_header("chr21", 46_709_983, &["S0".to_string()], false, false);
        let dir = tempfile::tempdir().unwrap();

        let out_bcf = dir.path().join("mono.bcf");
        write_bcf_indexed(&out_bcf, &header, "chr21", false, false, false, 2,
            VecSiteSource::plain(vec![Ok((mono.clone(), calls.clone())), Ok((plain.clone(), calls.clone()))])).unwrap();
        // A record may only cite a FILTER the header declares, so assert the header line too.
        let hdr_out = std::process::Command::new("bcftools")
            .args(["view", "-h"]).arg(&out_bcf).output()
            .expect("bcftools must be on PATH to run this test");
        assert!(
            String::from_utf8_lossy(&hdr_out.stdout).contains("##FILTER=<ID=MONOALLELIC"),
            "header must declare the FILTER the records cite"
        );

        let rows = bcftools_query(&out_bcf, "%POS\t%FILTER\n");
        assert_eq!(rows, vec![vec!["1001", "MONOALLELIC"], vec!["2001", "."]],
            "htslib must read back MONOALLELIC on the mono site and no filter on the plain one");

        let out_vcf = dir.path().join("mono.vcf.gz");
        write_vcf_indexed(&out_vcf, &header, "chr21", false, false, false, 2,
            VecSiteSource::plain(vec![Ok((mono, calls.clone())), Ok((plain, calls))])).unwrap();
        let vrows = bcftools_query(&out_vcf, "%POS\t%FILTER\n");
        assert_eq!(vrows, vec![vec!["1001", "MONOALLELIC"], vec!["2001", "."]],
            "the VCF text arm must render the same FILTER column as the BCF arm");
    }

    #[test]
    fn bcf_written_by_the_direct_encoder_round_trips_through_htslib() {
        // After this task the BCF path no longer shares code with the VCF path, so this is the
        // only end-to-end check that the bytes we now emit are readable by htslib at all. It must
        // assert VALUES, not just that bcftools exits 0 -- a desynced individuals section can
        // still parse into wrong-but-present fields.
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.25], an: 4, monoallelic: false, qual: Some(30),
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(12), gq: Some(40), rnc: ('.', '.') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
        ];
        let names = vec!["s0".to_string(), "s1".to_string()];
        let header = build_header("chr19", 1_000_000, &names, true, false);

        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bcf");
        let sidecar = sidecar_row_from(&[
            (
                Some(vec![Some(7), Some(5)]),
                Some(vec![Some(0), Some(3), Some(9)]),
                Some(vec![Some(1), Some(2), Some(3), Some(4)]),
            ),
            (None, None, None),
        ]);
        write_bcf_indexed(&out, &header, "chr19", true, false, false, 2,
            VecSiteSource::new(vec![Ok((site, calls))], sidecar)).unwrap();

        let fields = bcftools_query(&out, "[%GT\t%DP\t%AD\t%SB\t%GQ\t%PL\t%RNC\n]");
        assert_eq!(fields[0][0], "0/1");
        assert_eq!(fields[0][1], "12");
        assert_eq!(fields[0][2], "7,5");
        assert_eq!(fields[0][3], "1,2,3,4");
        assert_eq!(fields[0][4], "40");
        assert_eq!(fields[0][5], "0,3,9");
        assert_eq!(fields[0][6], ".,.", "RNC round-trips -- the existing tests never assert it");
        assert_eq!(fields[1][0], "./.");
        assert_eq!(fields[1][3], ".,.,.,.", "absent SB is full-width, not a single dot");
        assert_eq!(fields[1][6], "M,M");
    }

    #[test]
    fn bcf_all_missing_pl_column_roundtrips() {
        // Regression for "individuals section malformed or too short": a whole-`None` PL column
        // (Number=G) at a no-observation monoallelic site was encoded width-0 by noodles, which
        // htslib rejects. AD is present 2-wide here (like passing site chr19:60419), isolating PL.
        let calls = vec![
            Call { gt: (Some(0), Some(0)), dp: Some(6), gq: Some(18), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(0)), dp: Some(1), gq: Some(3), rnc: ('.', '.') },
            Call { gt: (None, None), dp: Some(0), gq: None, rnc: ('D', 'D') },
        ];
        let sidecar = sidecar_row_from(&[
            (Some(vec![Some(6), Some(0)]), None, Some(vec![None; 4])),
            (Some(vec![Some(1), Some(0)]), None, Some(vec![None; 4])),
            (Some(vec![Some(0), Some(0)]), None, Some(vec![None; 4])),
        ]);
        let out = roundtrip_bcf_through_bcftools(calls, sidecar, 1)
            .expect("all-missing PL column must produce a valid BCF");
        let line = out.lines().next().expect("one data record");
        let fields = sample_fields(line);
        // FORMAT GT:DP:AD:SB:GQ:PL:RNC — AD (index 2) present and preserved, PL (index 5) reads
        // back as a single `.` for every sample. RNC (index 6) is the direct encoder's only
        // htslib-arbitrated coverage after Task 9, so pin it alongside AD/PL here.
        let expected_ad = ["6,0", "1,0", "0,0"];
        let expected_rnc = [".,.", ".,.", "D,D"];
        for ((s, ad), rnc) in fields.iter().zip(expected_ad).zip(expected_rnc) {
            assert_eq!(s[2], ad, "AD preserved");
            assert_eq!(s[5], ".", "whole-missing PL must read back as single `.`");
            assert_eq!(s[6], rnc, "RNC round-trips");
        }
    }

    #[test]
    fn bcf_gt_reads_back_every_allele_index_through_htslib() {
        // 253 ALTs is the most --max-alleles-per-site 254 allows. Index 63 is the first whose
        // GT encoding overflows a signed Int8.
        let gts = [
            (Some(0), Some(62)),
            (Some(0), Some(63)),
            (Some(0), Some(64)),
            (Some(63), Some(126)),
            (Some(127), Some(253)),
            (None, Some(253)),
        ];
        let calls: Vec<Call> = gts
            .iter()
            .map(|&gt| Call { gt, dp: Some(10), gq: Some(30), rnc: ('.', '.') })
            .collect();
        let sidecar = sidecar_row_from(&vec![(None, None, Some(vec![None; 4])); gts.len()]);
        let out = roundtrip_bcf_through_bcftools(calls, sidecar, 253)
            .expect("a 253-ALT record must produce a valid BCF");
        let line = out.lines().next().expect("one data record");
        let read_back: Vec<String> = sample_fields(line).into_iter().map(|s| s[0].clone()).collect();
        assert_eq!(read_back, ["0/62", "0/63", "0/64", "63/126", "127/253", "./253"]);
    }

    #[test]
    fn bcf_mono_noobs_ad_and_pl_whole_missing_roundtrips() {
        // The exact failing shape at chr19:71319: no-observation `M,M` samples with whole-`None`
        // AD (Number=R) AND whole-`None` PL, mixed with a couple of samples that do carry a 2-wide
        // AD. Both the all-`None` AD column *would* be width-0 (all no-obs) and the all-`None` PL
        // column trigger the bug; the fix must make the whole record valid.
        let calls = vec![
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (None, Some(0)), dp: Some(1), gq: Some(3), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (None, None, Some(vec![None; 4])),
            (None, None, Some(vec![None; 4])),
            (Some(vec![None, Some(0)]), None, Some(vec![None; 4])),
        ]);
        let out = roundtrip_bcf_through_bcftools(calls, sidecar, 1)
            .expect("mono no-obs record with whole-missing AD+PL must produce a valid BCF");
        let line = out.lines().next().expect("one data record");
        let fields = sample_fields(line);
        // Mixed AD column (sample S2 has a 2-wide AD) -> whole-`None` AD samples still collapse
        // to a single `.` (not widened), while the present sample keeps its per-slot missing.
        assert_eq!(fields[0][2], ".", "no-obs sample AD collapses to `.` in a mixed column");
        assert_eq!(fields[2][2], ".,0", "present AD per-slot missing preserved");
        let expected_rnc = ["M,M", "M,M", ".,."];
        for (s, rnc) in fields.iter().zip(expected_rnc) {
            assert_eq!(s[5], ".", "whole-missing PL reads back as `.`");
            assert_eq!(s[6], rnc, "RNC round-trips");
        }
    }

    #[test]
    fn bcf_all_noobs_ad_and_pl_all_whole_missing_roundtrips() {
        // Every sample is a no-observation `M,M`: BOTH the AD and PL columns are entirely
        // whole-`None` (the width-0 case for both). The widened width-1 encoding must still read.
        let calls = vec![
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
        ];
        let sidecar = sidecar_row_from(&[
            (None, None, Some(vec![None; 4])),
            (None, None, Some(vec![None; 4])),
        ]);
        let out = roundtrip_bcf_through_bcftools(calls, sidecar, 1)
            .expect("all-no-obs record with fully-missing AD and PL must produce a valid BCF");
        let line = out.lines().next().expect("one data record");
        for s in sample_fields(line) {
            assert_eq!(s[2], ".", "fully-missing AD column reads back as `.`");
            assert_eq!(s[5], ".", "fully-missing PL column reads back as `.`");
            assert_eq!(s[6], "M,M", "RNC round-trips");
        }
    }

    #[test]
    fn build_record_widens_all_missing_pl_column_to_width_one() {
        // Unit-level check of the fix: an all-`None` PL column becomes a width-1 all-missing array
        // (renders `.`), while an all-`None` AD column in the same record does too. A mixed AD
        // column (below) is left as whole-`None`.
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
        ];
        let record = build_record(
            "chr19", &site, calls, &sidecar_row_from(&[(None, None, None), (None, None, None)]), false, true,
        ).unwrap();
        let samples = record.samples();
        let widened = Some(SampleValue::Array(Array::Integer(vec![None])));
        for i in 0..2 {
            let s = samples.get_index(i).unwrap();
            // AD index 2, PL index 5.
            assert_eq!(s.values()[2], widened, "all-missing AD column widened to width-1 missing");
            assert_eq!(s.values()[5], widened, "all-missing PL column widened to width-1 missing");
        }
    }

    #[test]
    fn build_record_emits_sb_four_wide_no_collapse() {
        // SB is a BASIC field (Number=4): GLnexus skips the all-missing collapse for BASIC fields
        // (genotyper_utils.h:374), so a censored/absent SB must render as a present 4-element
        // array of all-missing ints, NOT a whole-field `None` (which would render a single `.`).
        let site = SiteMeta {
            start: 99, end: 100, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.1], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(30), gq: Some(99), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (None, None, Some(vec![Some(1), Some(5), Some(1), Some(4)])),
            (None, None, None),
        ]);
        let record = build_record("chr19", &site, calls, &sidecar, false, true).unwrap();
        let samples = record.samples();

        let key_strs: Vec<&str> = samples.keys().as_ref().iter().map(String::as_str).collect();
        assert_eq!(key_strs, vec!["GT", "DP", "AD", "SB", "GQ", "PL", "RNC"]);

        // SB is index 3 (GT=0, DP=1, AD=2, SB=3, GQ=4, PL=5, RNC=6).
        let s0 = samples.get_index(0).unwrap();
        assert_eq!(
            s0.values()[3],
            Some(SampleValue::Array(Array::Integer(vec![Some(1), Some(5), Some(1), Some(4)]))),
        );
        let s1 = samples.get_index(1).unwrap();
        assert_eq!(
            s1.values()[3],
            Some(SampleValue::Array(Array::Integer(vec![None, None, None, None]))),
            "censored SB must render as a present 4-wide all-missing array, not a whole-field None",
        );
    }

    #[test]
    fn write_vcf_indexed_renders_ad_per_slot_and_whole_field_missing() {
        // Text-level check that AD renders `7,3` / `.,3` (per-slot missing) / `.` (whole-field
        // missing, from an absent AD) exactly like RNC's Array::Character already does, and that the
        // FORMAT column becomes GT:DP:AD:SB:GQ:PL:RNC (AD inserted right after DP; SB right after
        // AD; PL — absent for every sample here, so whole-field missing throughout — inserted right
        // after GQ). Also covers SB's BASIC-field no-collapse: a censored/absent SB
        // must render full-width `.,.,.,.`, not a single whole-field `.` like AD/PL do.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out_ad.vcf.gz");
        let header = build_header("chr19", 58_617_616, &["S0".into(), "S1".into(), "S2".into()], true, false);
        let site = SiteMeta {
            start: 999, end: 1000, ref_allele: b"G".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (Some(vec![Some(7), Some(3)]), None, Some(vec![Some(1), Some(5), Some(1), Some(4)])),
            (Some(vec![None, Some(3)]), None, None),
            (None, None, None),
        ]);
        write_vcf_indexed(&out_vcf, &header, "chr19", true, false, false, 2,
            VecSiteSource::new(vec![Ok((site, calls))], sidecar)).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap())
            .read_to_string(&mut text)
            .unwrap();

        let ad_header_line = text.lines().find(|l| l.starts_with("##FORMAT=<ID=AD,"))
            .expect("expected an AD FORMAT header line");
        assert!(ad_header_line.contains("Number=R"), "AD header line: {ad_header_line}");
        assert!(ad_header_line.contains("Type=Integer"), "AD header line: {ad_header_line}");

        let sb_header_line = text.lines().find(|l| l.starts_with("##FORMAT=<ID=SB,"))
            .expect("expected an SB FORMAT header line");
        assert!(sb_header_line.contains("Number=4"), "SB header line: {sb_header_line}");
        assert!(sb_header_line.contains("Type=Integer"), "SB header line: {sb_header_line}");
        assert!(
            sb_header_line.contains("Per-sample component statistics which comprise the Fishers Exact Test to detect strand bias."),
            "SB header Description must match C++ verbatim: {sb_header_line}"
        );

        let data_line = text.lines().find(|l| !l.starts_with('#')).expect("no data record");
        let cols: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(cols[8], "GT:DP:AD:SB:GQ:PL:RNC", "FORMAT column with AD after DP, SB after AD, PL after GQ");
        assert_eq!(cols[9], "0/1:10:7,3:1,5,1,4:30:.:.,.", "sample0 AD = 7,3, SB = 1,5,1,4, PL whole-field missing");
        assert_eq!(cols[10], "0/1:10:.,3:.,.,.,.:30:.:.,.", "sample1 AD per-slot missing, SB whole-field missing (no-collapse), PL whole-field missing");
        assert_eq!(cols[11], "0/1:10:.:.,.,.,.:30:.:.,.", "sample2 AD whole-field missing, SB whole-field missing (no-collapse), PL whole-field missing");
    }

    #[test]
    fn write_vcf_indexed_renders_pl_per_slot_and_whole_field_missing() {
        // Text-level check that PL renders `58,0,174` / `58,.,174` (per-slot missing) / `.`
        // (whole-field missing, from an absent PL), and that the FORMAT column becomes
        // GT:DP:AD:SB:GQ:PL:RNC (PL inserted right after GQ, before RNC). All calls here carry
        // an absent SB, so SB also exercises the BASIC-field no-collapse rendering `.,.,.,.`.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out_pl.vcf.gz");
        let header = build_header("chr19", 58_617_616, &["S0".into(), "S1".into(), "S2".into()], true, false);
        let site = SiteMeta {
            start: 999, end: 1000, ref_allele: b"G".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
            Call { gt: (Some(0), Some(1)), dp: Some(10), gq: Some(30), rnc: ('.', '.') },
        ];
        let sidecar = sidecar_row_from(&[
            (Some(vec![Some(7), Some(3)]), Some(vec![Some(58), Some(0), Some(174)]), None),
            (Some(vec![Some(7), Some(3)]), Some(vec![Some(58), None, Some(174)]), None),
            (Some(vec![Some(7), Some(3)]), None, None),
        ]);
        write_vcf_indexed(&out_vcf, &header, "chr19", true, false, false, 2,
            VecSiteSource::new(vec![Ok((site, calls))], sidecar)).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap())
            .read_to_string(&mut text)
            .unwrap();

        let pl_header_line = text.lines().find(|l| l.starts_with("##FORMAT=<ID=PL,"))
            .expect("expected a PL FORMAT header line");
        assert!(pl_header_line.contains("Number=G"), "PL header line: {pl_header_line}");
        assert!(pl_header_line.contains("Type=Integer"), "PL header line: {pl_header_line}");

        let data_line = text.lines().find(|l| !l.starts_with('#')).expect("no data record");
        let cols: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(cols[8], "GT:DP:AD:SB:GQ:PL:RNC", "FORMAT column with SB after AD, PL after GQ");
        assert_eq!(cols[9], "0/1:10:7,3:.,.,.,.:30:58,0,174:.,.", "sample0 PL = 58,0,174, SB whole-field missing (no-collapse)");
        assert_eq!(cols[10], "0/1:10:7,3:.,.,.,.:30:58,.,174:.,.", "sample1 PL per-slot missing, SB whole-field missing (no-collapse)");
        assert_eq!(cols[11], "0/1:10:7,3:.,.,.,.:30:.:.,.", "sample2 PL whole-field missing, SB whole-field missing (no-collapse)");
    }

    #[test]
    fn write_vcf_indexed_all_missing_ad_column_renders_single_dot() {
        // Regression for the widen_all_missing_int_array_column path through the real VCF text
        // write entry point: the existing AD/PL write_vcf_indexed_* tests above always mix in at
        // least one present sample, so they never drive an entire-column-`None` AD through
        // write_vcf_indexed. Every sample's AD is absent here, so the whole AD column is
        // whole-`None` and must be widened to width-1 and render as a bare `.` per sample — not
        // `.,.` (the per-slot-missing rendering) and not a malformed field.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out_ad_all_missing.vcf.gz");
        let header = build_header("chr19", 58_617_616, &["S0".into(), "S1".into()], true, false);
        let site = SiteMeta {
            start: 999, end: 1000, ref_allele: b"G".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![0], af: vec![0.0], an: 4, monoallelic: true, qual: None,
        };
        let calls = vec![
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
        ];
        write_vcf_indexed(&out_vcf, &header, "chr19", true, false, false, 2,
            VecSiteSource::new(
                vec![Ok((site, calls))],
                sidecar_row_from(&[(None, None, None), (None, None, None)]),
            )).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap())
            .read_to_string(&mut text)
            .unwrap();

        let data_line = text.lines().find(|l| !l.starts_with('#')).expect("no data record");
        let cols: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(cols[8], "GT:DP:AD:SB:GQ:PL:RNC", "FORMAT column");
        let ad_field = |sample: &str| sample.split(':').nth(2).expect("AD is FORMAT slot 2").to_string();
        assert_eq!(ad_field(cols[9]), ".", "sample0 whole-missing AD must render as a bare `.`, not `.,.`");
        assert_eq!(ad_field(cols[10]), ".", "sample1 whole-missing AD must render as a bare `.`, not `.,.`");
    }

    /// (samples, sites). NARROW records are far smaller than a BGZF block. WIDE VCF records span
    /// ~8 blocks, as every 82k-sample record does (~2.4 MB, ~36 blocks), so a chunk can start in a
    /// block already written and end in one still compressing.
    const NARROW: (u64, u64) = (300, 1_500);
    const WIDE: (u64, u64) = (40_000, 40);

    type SiteFixture = (Header, Vec<Result<(SiteMeta, Vec<Call>)>>);

    fn block_spanning_fixture((sample_count, site_count): (u64, u64)) -> SiteFixture {
        let names: Vec<String> = (0..sample_count).map(|sample| format!("S{sample}")).collect();
        let header = build_header("chr22", 50_818_468, &names, false, false);
        let sites = (0..site_count)
            .map(|index| {
                let site = SiteMeta {
                    start: 999 + index * 1_000, end: 1_000 + index * 1_000,
                    ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
                    ac: vec![1], af: vec![0.25], an: 4, monoallelic: false, qual: None,
                };
                let calls = (0..sample_count)
                    .map(|sample| Call {
                        gt: (Some(0), Some(((index + sample) % 2) as u8)),
                        dp: Some(((index * 7 + sample) % 60) as u16),
                        gq: Some(((index + sample * 3) % 99) as u8),
                        rnc: ('.', '.'),
                    })
                    .collect();
                Ok((site, calls))
            })
            .collect();
        (header, sites)
    }

    fn region_positions(path: &std::path::Path, region: &str) -> Vec<u64> {
        let output = std::process::Command::new("bcftools")
            .args(["query", "-f", "%POS\n", "-r", region])
            .arg(path)
            .output()
            .expect("bcftools must be on PATH to run this test");
        assert!(output.status.success(), "bcftools region query failed: {}",
            String::from_utf8_lossy(&output.stderr));
        String::from_utf8_lossy(&output.stdout)
            .lines()
            .map(|line| line.parse().expect("POS is an integer"))
            .collect()
    }

    /// A region query only returns the right records if every CSI chunk was resolved to where its
    /// record really starts and ends once the parallel blocks were written.
    fn assert_index_resolves_every_record(path: &std::path::Path, site_count: u64) {
        let position_of = |index: u64| 1_000 + index * 1_000;
        for index in [0, 1, site_count / 2, site_count - 2, site_count - 1] {
            let position = position_of(index);
            assert_eq!(region_positions(path, &format!("chr22:{position}-{position}")), vec![position],
                "single-site query for record {index} of {site_count}");
        }
        let (first, last) = (site_count / 10, site_count * 9 / 10);
        let expected: Vec<u64> = (first..=last).map(position_of).collect();
        assert_eq!(region_positions(path, &format!("chr22:{}-{}", position_of(first), position_of(last))),
            expected, "range query over records {first}..={last} of {site_count}");
    }

    #[test]
    fn vcf_index_resolves_across_blocks_compressed_in_parallel() {
        for (shape, workers) in [(NARROW, 0), (NARROW, 3), (WIDE, 0), (WIDE, 1), (WIDE, 3)] {
            let (header, sites) = block_spanning_fixture(shape);
            let dir = tempfile::tempdir().unwrap();
            let out_vcf = dir.path().join("spanning.vcf.gz");
            let written = write_vcf_indexed(&out_vcf, &header, "chr22", false, false, false, workers,
                VecSiteSource::plain(sites)).unwrap();
            assert_eq!(written as u64, shape.1);
            assert_index_resolves_every_record(&out_vcf, shape.1);
        }
    }

    #[test]
    fn bcf_index_resolves_across_blocks_compressed_in_parallel() {
        for (shape, workers) in [(NARROW, 0), (NARROW, 3), (WIDE, 0), (WIDE, 1), (WIDE, 3)] {
            let (header, sites) = block_spanning_fixture(shape);
            let dir = tempfile::tempdir().unwrap();
            let out_bcf = dir.path().join("spanning.bcf");
            let written = write_bcf_indexed(&out_bcf, &header, "chr22", false, false, false, workers,
                VecSiteSource::plain(sites)).unwrap();
            assert_eq!(written as u64, shape.1);
            assert_index_resolves_every_record(&out_bcf, shape.1);
        }
    }

    #[test]
    fn vcf_index_resolves_when_records_outrun_a_shallow_compression_queue() {
        // With 2 blocks allowed in flight, every 8-block WIDE record has its first blocks written
        // while its last is still compressing, deterministically -- the case in which releasing
        // block offsets too early loses a pending record's chunk start. The production queue is
        // deep enough that this only happens when compression falls behind.
        let (header, sites) = block_spanning_fixture(WIDE);
        let dir = tempfile::tempdir().unwrap();
        let out_vcf = dir.path().join("shallow.vcf.gz");
        let file = File::create(&out_vcf).unwrap();
        let bgzf = ParallelBgzfWriter::with_queue_depth(BufWriter::new(file), 1, 2).unwrap();
        let state = vcf_encoder::VcfEncodeState::new(&header, "chr22", false).unwrap();
        let written = write_indexed(vcf::io::Writer::new(bgzf), state, &out_vcf, &header, "chr22",
            Some(vcf_tabix_header("chr22")), false, false, VecSiteSource::plain(sites)).unwrap();
        assert_eq!(written as u64, WIDE.1);
        assert_index_resolves_every_record(&out_vcf, WIDE.1);
    }

    #[test]
    fn output_and_index_bytes_do_not_depend_on_the_worker_count() {
        let dir = tempfile::tempdir().unwrap();
        for shape in [NARROW, WIDE] {
            let mut outputs = Vec::new();
            for workers in [0, 1, 4] {
                let (header, sites) = block_spanning_fixture(shape);
                let out_vcf = dir.path().join(format!("workers{workers}.vcf.gz"));
                write_vcf_indexed(&out_vcf, &header, "chr22", false, false, false, workers,
                    VecSiteSource::plain(sites)).unwrap();
                let mut csi = out_vcf.clone().into_os_string();
                csi.push(".csi");
                outputs.push((std::fs::read(&out_vcf).unwrap(), std::fs::read(csi).unwrap()));
            }
            assert!(outputs.iter().all(|output| *output == outputs[0]),
                "{shape:?}: VCF or CSI bytes differ between 0, 1 and 4 compression workers");
        }
    }

    #[test]
    fn every_bgzf_format_names_the_exporter_build_in_its_header() {
        let dir = tempfile::tempdir().unwrap();
        let names = vec!["S0".to_string()];
        let site = SiteMeta {
            start: 999, end: 1000, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![Call { gt: (Some(0), Some(1)), dp: Some(9), gq: Some(30), rnc: ('.', '.') }];
        let sites = || VecSiteSource::plain(vec![Ok((site.clone(), calls.clone()))]);
        let header = build_header("chr22", 50_818_468, &names, false, false);
        let compact_header = build_genotype_only_header("chr22", 50_818_468, &names, false);
        let bcf = dir.path().join("out.bcf");
        let vcf = dir.path().join("out.vcf.gz");
        let compact = dir.path().join("compact.vcf.gz");
        write_bcf_indexed(&bcf, &header, "chr22", false, false, false, 0, sites()).unwrap();
        write_vcf_indexed(&vcf, &header, "chr22", false, false, false, 0, sites()).unwrap();
        write_genotype_only_vcf_indexed(&compact, &compact_header, "chr22", false, false, 0, sites()).unwrap();
        let expected = format!("##varoco_exportVersion={}", env!("VAROCO_BUILD_VERSION"));
        for path in [&bcf, &vcf, &compact] {
            let output = std::process::Command::new("bcftools").args(["view", "-h"]).arg(path)
                .output().expect("bcftools must be on PATH to run this test");
            let header_text = String::from_utf8_lossy(&output.stdout);
            assert!(header_text.lines().any(|line| line == expected),
                "{}: no `{expected}` in\n{header_text}", path.display());
        }
    }

    #[derive(Clone, Copy, Debug)]
    enum BgzfKind {
        Bcf,
        Vcf,
        VcfCompact,
    }

    const BGZF_KINDS: [BgzfKind; 3] = [BgzfKind::Bcf, BgzfKind::Vcf, BgzfKind::VcfCompact];

    fn shard_fixture() -> SiteFixture {
        block_spanning_fixture((300, 50))
    }

    fn write_kind(kind: BgzfKind, path: &std::path::Path, header_on_own_block: bool) {
        let (header, sites) = shard_fixture();
        let paired = VecSiteSource::plain(sites);
        match kind {
            BgzfKind::Bcf => write_bcf_indexed(path, &header, "chr22", false, false, header_on_own_block, 0, paired),
            BgzfKind::Vcf => write_vcf_indexed(path, &header, "chr22", false, false, header_on_own_block, 0, paired),
            BgzfKind::VcfCompact => {
                let names: Vec<String> = (0..300).map(|sample| format!("S{sample}")).collect();
                let compact_header = build_genotype_only_header("chr22", 50_818_468, &names, false);
                write_genotype_only_vcf_indexed(path, &compact_header, "chr22", false, header_on_own_block, 0, paired)
            }
        }
        .unwrap();
    }

    fn first_record_start(path: &std::path::Path) -> noodles::bgzf::VirtualPosition {
        use noodles::csi::BinningIndex;
        let mut csi_path = path.as_os_str().to_owned();
        csi_path.push(".csi");
        let index = csi::fs::read(std::path::PathBuf::from(csi_path)).unwrap();
        let chunks = index.query(0, noodles::core::region::Interval::from(..)).unwrap();
        chunks.iter().map(|chunk| chunk.start()).min().expect("the index has a chunk")
    }

    fn decompress(bytes: &[u8]) -> Vec<u8> {
        let mut text = Vec::new();
        std::io::Read::read_to_end(&mut noodles::bgzf::io::Reader::new(bytes), &mut text).unwrap();
        text
    }

    /// The header bytes `write_indexed` hands the BGZF writer: BCF magic + l_text + text, or VCF text.
    fn expected_header_bytes(kind: BgzfKind) -> Vec<u8> {
        let (header, _) = shard_fixture();
        let header = match kind {
            BgzfKind::VcfCompact => {
                let names: Vec<String> = (0..300).map(|sample| format!("S{sample}")).collect();
                build_genotype_only_header("chr22", 50_818_468, &names, false)
            }
            _ => header,
        };
        let header = with_exporter_version(&header).unwrap();
        match kind {
            BgzfKind::Bcf => {
                let mut writer = bcf::io::Writer::from(Vec::new());
                writer.write_variant_header(&header).unwrap();
                writer.into_inner()
            }
            _ => {
                let mut writer = vcf::io::Writer::new(Vec::new());
                writer.write_variant_header(&header).unwrap();
                writer.into_inner()
            }
        }
    }

    #[test]
    fn a_shard_body_starts_on_a_block_boundary() {
        let dir = tempfile::tempdir().unwrap();
        for kind in BGZF_KINDS {
            let shard = dir.path().join(format!("{kind:?}.shard"));
            write_kind(kind, &shard, true);
            let start = first_record_start(&shard);
            assert_eq!(start.uncompressed(), 0, "{kind:?}: the first record must start a block");
            assert!(start.compressed() > 0, "{kind:?}: the header must occupy blocks before it");

            let whole = dir.path().join(format!("{kind:?}.whole"));
            write_kind(kind, &whole, false);
            assert_ne!(first_record_start(&whole).uncompressed(), 0,
                "{kind:?}: without the flag the first record shares the header's block, so this test would pass vacuously");
        }
    }

    #[test]
    fn shard_header_blocks_decompress_to_the_header() {
        let dir = tempfile::tempdir().unwrap();
        for kind in BGZF_KINDS {
            let shard = dir.path().join(format!("{kind:?}.shard"));
            write_kind(kind, &shard, true);
            let bytes = std::fs::read(&shard).unwrap();
            let boundary = usize::try_from(first_record_start(&shard).compressed()).unwrap();
            let header_bytes = decompress(&bytes[..boundary]);
            assert!(header_bytes == expected_header_bytes(kind), "{kind:?}: [0, start) is not exactly the header");

            let parsed = match kind {
                BgzfKind::Bcf => bcf::io::Reader::new(&bytes[..boundary]).read_header().unwrap(),
                _ => vcf::io::Reader::new(noodles::bgzf::io::Reader::new(&bytes[..boundary])).read_header().unwrap(),
            };
            assert_eq!(parsed.sample_names().len(), 300, "{kind:?}");
        }
    }

    /// Hand-rolled with no header flush, so it pins the v0.3.1 bytes independently of `write_indexed`.
    fn unflushed_baseline(kind: BgzfKind, path: &std::path::Path) -> Vec<u8> {
        let (header, sites) = shard_fixture();
        let header = with_exporter_version(&header).unwrap();
        let mut bgzf = create_bgzf_output(path, 0).unwrap();
        let sidecar = absent_sidecar_row();
        match kind {
            BgzfKind::Bcf => {
                let mut state = bcf_encoder::BcfEncodeState::new(&header, "chr22", false).unwrap();
                let mut writer = bcf::io::Writer::from(&mut bgzf);
                writer.write_variant_header(&header).unwrap();
                for item in sites {
                    let (site, calls) = item.unwrap();
                    let site = crate::apply_emitted_allele_stats(site, &calls, false);
                    let bytes = state.encode(bcf_encoder::RecordData { site: &site, calls: &calls, sidecar: &sidecar }).unwrap();
                    std::io::Write::write_all(&mut bgzf, bytes).unwrap();
                }
            }
            _ => {
                let mut state = vcf_encoder::VcfEncodeState::new(&header, "chr22", false).unwrap();
                let mut writer = vcf::io::Writer::new(&mut bgzf);
                writer.write_variant_header(&header).unwrap();
                for item in sites {
                    let (site, calls) = item.unwrap();
                    let site = crate::apply_emitted_allele_stats(site, &calls, false);
                    let bytes = state.encode(&site, &calls, &sidecar).unwrap();
                    std::io::Write::write_all(&mut bgzf, bytes).unwrap();
                }
            }
        }
        bgzf.try_finish().unwrap();
        drop(bgzf);
        std::fs::read(path).unwrap()
    }

    #[test]
    fn non_shard_exports_are_unchanged() {
        let dir = tempfile::tempdir().unwrap();
        for kind in [BgzfKind::Bcf, BgzfKind::Vcf] {
            let exported = dir.path().join(format!("{kind:?}.out"));
            write_kind(kind, &exported, false);
            let baseline = unflushed_baseline(kind, &dir.path().join(format!("{kind:?}.baseline")));
            assert!(std::fs::read(&exported).unwrap() == baseline, "{kind:?}: bytes differ from the unflushed writer");
        }
    }

    #[test]
    fn shard_text_is_unchanged() {
        let dir = tempfile::tempdir().unwrap();
        for kind in BGZF_KINDS {
            let (shard, whole) = (dir.path().join(format!("{kind:?}.shard")), dir.path().join(format!("{kind:?}.whole")));
            write_kind(kind, &shard, true);
            write_kind(kind, &whole, false);
            assert!(decompress(&std::fs::read(&shard).unwrap()) == decompress(&std::fs::read(&whole).unwrap()),
                "{kind:?}: decompressed text differs");
        }
    }

    #[test]
    fn shard_header_flush_keeps_the_index_resolving_under_a_shallow_queue() {
        let (header, sites) = block_spanning_fixture(WIDE);
        let dir = tempfile::tempdir().unwrap();
        let out_vcf = dir.path().join("shallow_shard.vcf.gz");
        let bgzf = ParallelBgzfWriter::with_queue_depth(BufWriter::new(File::create(&out_vcf).unwrap()), 1, 2).unwrap();
        let state = vcf_encoder::VcfEncodeState::new(&header, "chr22", false).unwrap();
        let written = write_indexed(vcf::io::Writer::new(bgzf), state, &out_vcf, &header, "chr22",
            Some(vcf_tabix_header("chr22")), false, true, VecSiteSource::plain(sites)).unwrap();
        assert_eq!(written as u64, WIDE.1);
        assert_index_resolves_every_record(&out_vcf, WIDE.1);
        assert_eq!(first_record_start(&out_vcf).uncompressed(), 0);
    }
}
