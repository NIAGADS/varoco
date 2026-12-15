//! SeqArray v1.0 schema builder over the CoreArray container writer.

use std::path::Path;
use anyhow::Result;
use crate::corearray::{self as ca, GdsFile, FolderNode, LeafNode, Child, Storage, Attr, AttrValue,
    Codec, LeafData, PreEncodedStats, StreamedWriter, BitPackWriter};
use crate::lz4ra::Lz4RaWriter;

pub struct GdsCall {
    pub a0: Option<u8>,
    pub a1: Option<u8>,
}

/// Per-site metadata WITHOUT calls: the O(variants) input to the streaming [`write_seqarray`].
/// Calls are produced separately by a [`GenotypeSource`] during the emit pass.
///
/// Carries no AC/AN: both are VCF reserved keys defined over called genotypes, so they are counted
/// in Pass 2 from the genotypes actually emitted (see [`EmittedAlleleTally`]) rather than taken
/// from a store column. `af` IS carried, because the spec reserves AF for a frequency estimated
/// from primary data rather than from called genotypes.
pub struct GdsSiteMeta {
    pub position_1based: i32,
    pub ref_allele: Vec<u8>,
    pub alt_alleles: Vec<Vec<u8>>,
    pub af: Vec<f64>,
    pub monoallelic: bool,
    /// `None` only for legacy stores without a `qual` column.
    pub qual: Option<i32>,
}

/// AN and AC counted over the genotypes a [`GenotypeSource`] actually emitted, filled during Pass 2
/// and drained by the `annotation/info/{AC,AN}` leaves.
///
/// This works only because those leaves sit AFTER `genotype/data` in the root child order and
/// `GdsFile::write` walks children in order, running each streamed producer inline — so the tally
/// is complete before the AC/AN producers read it. The length guards in [`write_seqarray`] are what
/// turn a future reordering into a loud failure instead of silently zeroed INFO columns.
pub struct EmittedAlleleTally {
    /// Pass-1 per-variant ALT counts. AC is pre-zeroed against these rather than grown per site, so
    /// an ALT no sample carries still emits its `0` slot and `Number=A` stays well-formed.
    alt_counts: Vec<i32>,
    ac: Vec<i32>,
    an: Vec<i32>,
    ac_offset: usize,
}

impl EmittedAlleleTally {
    pub fn with_shape(alt_counts: Vec<i32>) -> Self {
        let total: usize = alt_counts.iter().map(|&count| count.max(0) as usize).sum();
        Self { alt_counts, ac: vec![0; total], an: Vec::new(), ac_offset: 0 }
    }

    /// Tally one site's emitted calls, in the order the producer emits them. An allele index past
    /// the site's declared ALT count still counts toward AN (the slot IS called) but lands in no AC
    /// bin — matching `recompute_allele_stats` on the BCF/VCF path.
    pub fn push_site(&mut self, calls: &[GdsCall]) -> Result<()> {
        let site = self.an.len();
        let num_alts = *self.alt_counts.get(site).ok_or_else(|| anyhow::anyhow!(
            "genotype pass emitted site {site} but Pass 1 saw only {} variants",
            self.alt_counts.len()))? as usize;
        let base = self.ac_offset;
        let mut an = 0i32;
        for call in calls {
            for allele in [call.a0, call.a1] {
                let Some(index) = allele else { continue };
                an += 1;
                let alt_slot = (index as usize).wrapping_sub(1);
                if index >= 1 && alt_slot < num_alts {
                    self.ac[base + alt_slot] += 1;
                }
            }
        }
        self.an.push(an);
        self.ac_offset += num_alts;
        Ok(())
    }

    /// Sites tallied so far. This — not `ac.len()`, which is pre-sized and therefore full even
    /// before the producer runs — is the completeness signal the info leaves guard on.
    pub fn sites_tallied(&self) -> usize {
        self.an.len()
    }

    pub fn an(&self) -> &[i32] {
        &self.an
    }

    pub fn ac(&self) -> &[i32] {
        &self.ac
    }
}

/// SeqArray's missing Integer. `gdsfmt` hands a `dInt32` leaf to R as a raw integer vector, and R's
/// `NA_integer_` IS `i32::MIN`, so this is what reads back as `NA` -- verified against a
/// `seqVCF2GDS` reference file.
const NA_INTEGER: i32 = i32::MIN;

/// Everything a [`GenotypeSource`] writes into besides its own genotype byte sink.
///
/// Bundled rather than passed as loose arguments because Pass 2 now feeds three consumers, and a
/// six-argument boxed closure is both unreadable and a clippy type-complexity failure.
pub struct GenotypePass<'a> {
    /// Per-site bit2 layer counts, indexed by emitted site.
    pub layer_counts: &'a [u8],
    pub n_samples: usize,
    /// Pass-1 positions, for a caller-side cross-check that Pass 2 walks the same rows.
    pub positions: &'a [i32],
    pub tally: &'a mut EmittedAlleleTally,
    pub spill: &'a mut FormatSpill,
}

/// Caller-provided genotype producer, run once during Pass 2 (inside `GdsFile::write`). It emits the
/// UNPACKED bit2 element bytes (values 0..3, one per byte, in disk order) for every site to the
/// given sink; the streaming genotype leaf wraps that sink so the elements are bit2-packed on disk.
/// It must also record every site it emits into the [`EmittedAlleleTally`] and push that site's GQ
/// column into the [`FormatSpill`], both in the same order.
pub type GenotypeSource =
    Box<dyn FnOnce(&mut dyn std::io::Write, GenotypePass<'_>) -> Result<()>>;

/// Emits one `annotation/format/<KEY>` leaf's Int32 element bytes at leaf-write time, for a field
/// whose source is NOT the genotype matrix (so it costs that matrix no extra read and needs no
/// spill). Args: sink, per-variant column counts (the field's `@data`), `n_samples`, `positions`.
pub type FormatFieldSource =
    Box<dyn FnOnce(&mut dyn std::io::Write, &[i32], usize, &[i32]) -> Result<()>>;

/// The per-sample FORMAT columns written alongside `genotype/data`.
pub struct FormatOutputs {
    /// Seekable scratch file the GQ column is encoded into DURING the genotype pass, then copied
    /// verbatim into `annotation/format/GQ/data`.
    ///
    /// GQ rides the genotype pass because `Call.gq` is decoded there anyway (`dp_gq_block_*` is read
    /// to build every call) and was previously discarded; spilling it costs zero extra reads of
    /// `genotypes_columnar.parquet`, where re-deriving it in its own producer would cost a whole
    /// extra scan that GDS -- single-process by construction, with no `--jobs`/shard path -- could
    /// never parallelize away. The caller owns the file's lifetime (typically a `NamedTempFile`) so
    /// it is removed even on an error path.
    pub gq_spill: std::fs::File,
    /// Emits `annotation/format/AD`; `None` unless the AD sidecar is in play. Not spilled: its
    /// source is a different file entirely, so its own scan costs the genotype matrix nothing.
    pub allelic_depths: Option<FormatFieldSource>,
}

/// A FORMAT payload encoded during the genotype pass into scratch storage, to be copied verbatim
/// into its leaf later (see [`crate::corearray::LeafData::PreEncoded`]).
enum SpillEncoder {
    Lz4(Lz4RaWriter<std::fs::File>),
    /// `Codec::None`: bytes pass through, so the encoder is just the file plus a length counter.
    Raw { file: std::fs::File, bytes: u64 },
}

/// The scratch sinks Pass 2 encodes into as a side effect of decoding calls it must decode anyway.
///
/// Each field's bytes go through the SAME codec its leaf will declare, so the finished stream is
/// the leaf's payload byte-for-byte.
pub struct FormatSpill {
    gq: SpillEncoder,
    gq_stats: PreEncodedStats,
    sites: usize,
}

impl FormatSpill {
    fn new(gq_spill: std::fs::File, codec: Codec) -> Result<Self> {
        let gq = match codec {
            Codec::None => SpillEncoder::Raw { file: gq_spill, bytes: 0 },
            Codec::Lz4Ra { level, block_size_code } => {
                SpillEncoder::Lz4(Lz4RaWriter::new(gq_spill, level, block_size_code)?)
            }
        };
        Ok(Self { gq, gq_stats: PreEncodedStats::default(), sites: 0 })
    }

    /// Append one site's GQ column, in the same sample order the site's calls were emitted.
    ///
    /// GQ is `Number=1`, so a site's column block is exactly the sample vector -- unlike a
    /// `Number=R` field, no within-site transposition is needed.
    pub fn push_gq(&mut self, gq: impl ExactSizeIterator<Item = Option<u8>>) -> Result<()> {
        use std::io::Write as _;
        let mut bytes: Vec<u8> = Vec::with_capacity(gq.len() * 4);
        for value in gq {
            let value = value.map_or(NA_INTEGER, i32::from);
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        match &mut self.gq {
            SpillEncoder::Lz4(writer) => writer.write_all(&bytes)?,
            SpillEncoder::Raw { file, bytes: count } => {
                file.write_all(&bytes)?;
                *count += bytes.len() as u64;
            }
        }
        self.sites += 1;
        Ok(())
    }

    /// Close the stream, publish its stats to the leaf's late-bound cell, and rewind the scratch
    /// file so the leaf's producer can copy it from byte 0.
    fn finish(self) -> Result<(std::fs::File, PreEncodedStats, usize)> {
        use std::io::Seek as _;
        let (mut file, total_in, total_out) = match self.gq {
            SpillEncoder::Lz4(writer) => {
                let (file, stats) = writer.finish()?;
                (file, stats.total_in, stats.total_out)
            }
            SpillEncoder::Raw { file, bytes } => (file, bytes, bytes),
        };
        self.gq_stats.set(Some((total_in, total_out)));
        file.rewind()?;
        Ok((file, self.gq_stats, self.sites))
    }
}

fn leaf(name: &str, storage: Storage, dims: Vec<i32>, data: Vec<u8>, attrs: Vec<Attr>,
    hidden: bool, codec: Codec) -> Child {
    Child::Leaf(LeafNode { name: name.into(), storage, dims,
        data: LeafData::Owned(data), codec, attrs, hidden })
}

fn streamed_leaf(name: &str, storage: Storage, dims: Vec<i32>, producer: StreamedWriter,
    attrs: Vec<Attr>, codec: Codec, hidden: bool) -> Child {
    Child::Leaf(LeafNode { name: name.into(), storage, dims,
        data: LeafData::Streamed(producer), codec, attrs, hidden })
}

/// Two-pass streaming SeqArray v1.0 writer with peak RAM O(variants), not O(samples*variants).
///
/// Pass 1 drains `sites` into the O(variants) metadata columns (positions, alleles, AC/AF/AN,
/// per-site bit2 `layer_counts`). Pass 2 runs inside `GdsFile::write`: the caller-provided
/// `genotype_calls` producer and a phase zero-producer stream their (compressed) bytes straight to
/// the file, so the full genotype/phase matrices are never materialized in memory. The tree SHAPE
/// and every metadata-leaf byte match the prior in-memory writer; only how genotype/phase get their
/// bytes changed. Metadata leaves are `Owned` (compressed in-memory per `compression`); genotype and
/// phase are `Streamed` (compressed through the codec as they are produced) — as are `info/AC` and
/// `info/AN`, which Pass 2 counts off the emitted calls.
///
/// `recompute_af` derives INFO/AF from those same calls as `AC/AN`, matching `bcftools +fill-tags`;
/// this is the default. Clearing it carries each site's stored discovery estimate through instead,
/// which is bit-identical to the C++ CLI's AF and is what `--glnexus-af` selects.
///
/// `formats` adds the per-sample `annotation/format` columns. GQ always rides Pass 2 itself (the
/// genotype producer spills it), so it adds no input read; AD, when present, is emitted from its own
/// source at leaf-write time. Both keep peak RAM O(variants): only their O(variants) `@data` vectors
/// are resident, never a site x sample matrix.
#[allow(clippy::too_many_arguments)]
pub fn write_seqarray(
    output: &Path,
    contig: &str,
    sample_names: &[String],
    compression: Codec,
    sites: impl Iterator<Item = Result<GdsSiteMeta>>,
    recompute_af: bool,
    genotype_calls: GenotypeSource,
    formats: FormatOutputs,
) -> Result<()> {
    let n_samples = sample_names.len();
    let FormatOutputs { gq_spill, allelic_depths } = formats;

    // ---- Pass 1: drain sites into O(variants) columns (no per-site calls) ----
    let mut positions: Vec<i32> = Vec::new();
    let mut alleles: Vec<String> = Vec::new();
    let mut layer_counts: Vec<u8> = Vec::new();
    let mut filters: Vec<i32> = Vec::new();
    let mut quals: Vec<f32> = Vec::new();
    let mut af_flat: Vec<f32> = Vec::new();
    let mut at_ac: Vec<i32> = Vec::new();
    // Shape only: AC's element count is Pass-1 knowable even though its VALUES come from Pass 2.
    let mut total_alt_slots: i32 = 0;
    let mut total_layers: i64 = 0;
    let mut n_variants: i32 = 0;

    for site in sites {
        let s = site?;
        anyhow::ensure!(
            s.af.len() == s.alt_alleles.len(),
            "site AF length {} must match alt count {}",
            s.af.len(), s.alt_alleles.len()
        );
        n_variants += 1;
        positions.push(s.position_1based);
        let mut allele_str = String::from_utf8(s.ref_allele.clone())?;
        for alt in &s.alt_alleles { allele_str.push(','); allele_str.push_str(&String::from_utf8(alt.clone())?); }
        alleles.push(allele_str);
        let layers = bit2_layer_count(s.alt_alleles.len() + 1);
        layer_counts.push(layers);
        total_layers += layers as i64;
        filters.push(if s.monoallelic { 2 } else { 1 });
        quals.push(s.qual.map_or(f32::NAN, |qual| qual as f32));
        for &f in &s.af { af_flat.push(f as f32); }
        at_ac.push(s.alt_alleles.len() as i32);
        total_alt_slots += s.alt_alleles.len() as i32;
    }
    let variant_ids: Vec<i32> = (1..=n_variants).collect();
    let chroms: Vec<&str> = std::iter::repeat_n(contig, n_variants as usize).collect();
    let allele_refs: Vec<&str> = alleles.iter().map(|s| s.as_str()).collect();
    let id_dot: Vec<&str> = std::iter::repeat_n(".", n_variants as usize).collect();

    // Materialize the columns that also feed the genotype producer BEFORE the producer moves them.
    let at_data_bytes = ca::uint8_data(&layer_counts);
    let position_bytes = ca::int32_data(&positions);

    // AN/AC are counted by the genotype producer and read back by the info leaves below. Rc/RefCell
    // rather than a plain &mut because the two live in separate 'static producer closures; the
    // borrows never overlap, since GdsFile::write runs producers one at a time in child order.
    let tally = std::rc::Rc::new(std::cell::RefCell::new(
        EmittedAlleleTally::with_shape(at_ac.clone())));

    // A producer that fires before the genotype pass has filled the tally would silently write a
    // zeroed INFO column, so each one asserts the tally is complete first. `total_alt_slots` and
    // `n_variants` are the Pass-1 shapes the leaves already declare as dims.
    let tally_guard = move |tallied: usize, field: &str| -> Result<()> {
        anyhow::ensure!(
            tallied == n_variants as usize,
            "INFO/{field} producer saw {tallied} of {n_variants} tallied sites: annotation/info must \
             stay AFTER genotype/data in the root child order, since the genotype pass fills the tally"
        );
        Ok(())
    };
    let tally_ac = std::rc::Rc::clone(&tally);
    let ac_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
        let tally = tally_ac.borrow();
        tally_guard(tally.sites_tallied(), "AC")?;
        w.write_all(&ca::int32_data(tally.ac()))?;
        Ok(())
    });
    let tally_an = std::rc::Rc::clone(&tally);
    let an_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
        let tally = tally_an.borrow();
        tally_guard(tally.sites_tallied(), "AN")?;
        w.write_all(&ca::int32_data(tally.an()))?;
        Ok(())
    });

    let number_a = |t: &str| vec![
        Attr { name: "Number".into(), value: AttrValue::Str("A".into()) },
        Attr { name: "Type".into(), value: AttrValue::Str(t.into()) },
    ];

    let af_child = if recompute_af {
        let tally_af = std::rc::Rc::clone(&tally);
        let af_alt_counts = at_ac.clone();
        let af_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
            let tally = tally_af.borrow();
            tally_guard(tally.sites_tallied(), "AF")?;
            // AC is Number=A (flat, one slot per ALT) while AN is one per variant, so the per-site
            // ALT counts are what walks the AC cursor in step with the AN index. AN == 0 yields NaN
            // -- SeqArray's missing float, as the qual leaf above already uses -- matching the `.`
            // the BCF/VCF path emits there rather than asserting a frequency of zero.
            let mut af: Vec<f32> = Vec::with_capacity(tally.ac().len());
            let mut cursor = 0usize;
            for (site, &alts) in af_alt_counts.iter().enumerate() {
                let an = tally.an()[site];
                for _ in 0..alts.max(0) {
                    let count = tally.ac()[cursor];
                    af.push(if an > 0 { count as f32 / an as f32 } else { f32::NAN });
                    cursor += 1;
                }
            }
            w.write_all(&ca::float32_data(&af))?;
            Ok(())
        });
        streamed_leaf("AF", Storage::Float32, vec![total_alt_slots], af_producer,
            number_a("Float"), compression, false)
    } else {
        leaf("AF", Storage::Float32, vec![total_alt_slots], ca::float32_data(&af_flat),
            number_a("Float"), false, compression)
    };

    // ---- Pass 2 producers (run lazily inside GdsFile::write) ----
    // genotype/data: the caller emits UNPACKED bit2 elements; wrap the codec sink in a bit2 packer
    // so the on-disk payload equals the whole-array `pack_bit2` of the prior writer.
    //
    // The pass also encodes the GQ column into `spill`; `spill_out` carries the finished scratch
    // file, its stats cell, and the site count back out to the GQ leaf below. Rc/RefCell for the
    // same reason as the tally: the two live in separate 'static closures that GdsFile::write runs
    // one at a time, so the borrows never overlap.
    // `positions` is moved into the genotype producer below; the format sources cross-check against
    // the same Pass-1 values, so keep a copy for them first.
    let positions_for_formats = positions.clone();
    let spill = FormatSpill::new(gq_spill, compression)?;
    let gq_stats = std::rc::Rc::clone(&spill.gq_stats);
    let spill_out: std::rc::Rc<std::cell::RefCell<Option<(std::fs::File, usize)>>> =
        std::rc::Rc::new(std::cell::RefCell::new(None));
    let spill_geno = std::rc::Rc::clone(&spill_out);
    let tally_geno = std::rc::Rc::clone(&tally);
    let geno_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
        let mut packer = BitPackWriter::new(&mut *w, 2);
        let mut tally = tally_geno.borrow_mut();
        let mut spill = spill;
        genotype_calls(&mut packer, GenotypePass {
            layer_counts: &layer_counts,
            n_samples,
            positions: &positions,
            tally: &mut tally,
            spill: &mut spill,
        })?;
        packer.finish()?;
        // Closing here (not in the GQ leaf) is what publishes the stats cell, and it must happen
        // while the pass's own block is still the one being written -- the GQ leaf's metadata reads
        // that cell the moment the writer reaches it.
        let (file, _stats, sites) = spill.finish()?;
        *spill_geno.borrow_mut() = Some((file, sites));
        Ok(())
    });
    // phase/data: all-unphased => n_variants*n_samples zero bit1 elements, packed; emitted in blocks
    // so the full element stream is never allocated.
    let phase_element_count = n_variants as usize * n_samples;
    let phase_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
        use std::io::Write as _;
        let mut packer = BitPackWriter::new(&mut *w, 1);
        let zeros = [0u8; 65536];
        let mut remaining = phase_element_count;
        while remaining > 0 {
            let chunk = remaining.min(zeros.len());
            packer.write_all(&zeros[..chunk])?;
            remaining -= chunk;
        }
        packer.finish()?;
        Ok(())
    });

    // ---- annotation/format ----
    // Node shape is `seqVCF2GDS`'s, checked against a reference file: a per-key FOLDER carrying the
    // VCF header's Number/Type/Description, holding an Int32 `data` of R-dim (n_samples x total
    // columns) plus a HIDDEN Int32 `@data` giving each variant's column count. SeqArray's own writer
    // uses dVL_Int there; dInt32 reads back identically through `seqGetData` (verified), and it is
    // the storage this container writer already supports.
    let format_field = |key: &str, number: &str, description: &str, at_data: Vec<i32>,
        data: LeafData| -> Child {
        let total_columns: i64 = at_data.iter().map(|&count| count.max(0) as i64).sum();
        Child::Folder(FolderNode { name: key.into(), attrs: vec![
            Attr { name: "Number".into(), value: AttrValue::Str(number.into()) },
            Attr { name: "Type".into(), value: AttrValue::Str("Integer".into()) },
            Attr { name: "Description".into(), value: AttrValue::Str(description.into()) },
        ], children: vec![
            Child::Leaf(LeafNode { name: "data".into(), storage: Storage::Int32,
                dims: vec![total_columns as i32, n_samples as i32], data, codec: compression,
                attrs: vec![], hidden: false }),
            leaf("@data", Storage::Int32, vec![n_variants], ca::int32_data(&at_data), vec![], true,
                compression),
        ], hidden: false })
    };

    let gq_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
        let (mut file, sites) = spill_out.borrow_mut().take().ok_or_else(|| anyhow::anyhow!(
            "annotation/format/GQ was reached before the genotype pass spilled it: the format \
             leaves must stay AFTER genotype/data in the root child order"
        ))?;
        anyhow::ensure!(
            sites == n_variants as usize,
            "annotation/format/GQ: the genotype pass spilled {sites} of {n_variants} sites"
        );
        std::io::copy(&mut file, w)?;
        Ok(())
    });
    // Number=1 => exactly one column per variant.
    let mut format_children = vec![format_field("GQ", "1", "Conditional genotype quality",
        vec![1; n_variants as usize],
        LeafData::PreEncoded { producer: gq_producer, stats: gq_stats })];
    if let Some(source) = allelic_depths {
        // Number=R => ref + every declared ALT, so `at_ac` (ALT counts) plus one.
        let at_ad: Vec<i32> = at_ac.iter().map(|&alts| alts + 1).collect();
        let ad_widths = at_ad.clone();
        let ad_positions = positions_for_formats.clone();
        let ad_producer: StreamedWriter = Box::new(move |w: &mut dyn std::io::Write| {
            source(w, &ad_widths, n_samples, &ad_positions)
        });
        format_children.push(format_field("AD", "R",
            "Allelic depths for the ref and alt alleles in the order listed", at_ad,
            LeafData::Streamed(ad_producer)));
    }

    let root_children = vec![
        Child::Folder(FolderNode { name: "description".into(),
            attrs: vec![Attr { name: "vcf.fileformat".into(), value: AttrValue::Str("VCFv4.3".into()) }],
            children: vec![], hidden: false }),
        leaf("sample.id", Storage::Str8, vec![n_samples as i32],
            ca::str8_data(&sample_names.iter().map(|s| s.as_str()).collect::<Vec<_>>()), vec![], false, compression),
        leaf("variant.id", Storage::Int32, vec![n_variants], ca::int32_data(&variant_ids), vec![], false, compression),
        leaf("position", Storage::Int32, vec![n_variants], position_bytes, vec![], false, compression),
        leaf("chromosome", Storage::Str8, vec![n_variants], ca::str8_data(&chroms), vec![], false, compression),
        leaf("allele", Storage::Str8, vec![n_variants], ca::str8_data(&allele_refs), vec![], false, compression),
        Child::Folder(FolderNode { name: "genotype".into(),
            attrs: vec![
                Attr { name: "VariableName".into(), value: AttrValue::Str("GT".into()) },
                Attr { name: "Description".into(), value: AttrValue::Str("Genotype".into()) }],
            children: vec![
                streamed_leaf("data", Storage::Bit2, vec![total_layers as i32, n_samples as i32, 2],
                    geno_producer, vec![], compression, false),
                leaf("@data", Storage::UInt8, vec![n_variants], at_data_bytes, vec![], true, compression),
                leaf("extra.index", Storage::Int32, vec![0, 3], vec![], vec![], false, Codec::None),
                leaf("extra", Storage::Int16, vec![0], vec![], vec![], false, Codec::None),
            ], hidden: false }),
        Child::Folder(FolderNode { name: "phase".into(), attrs: vec![], children: vec![
            streamed_leaf("data", Storage::Bit1, vec![n_variants, n_samples as i32], phase_producer, vec![], compression, false),
            leaf("extra.index", Storage::Int32, vec![0, 3], vec![], vec![], false, Codec::None),
            leaf("extra", Storage::Bit1, vec![0], vec![], vec![], false, Codec::None),
        ], hidden: false }),
        Child::Folder(FolderNode { name: "annotation".into(), attrs: vec![], children: vec![
            leaf("id", Storage::Str8, vec![n_variants], ca::str8_data(&id_dot), vec![], false, compression),
            leaf("qual", Storage::Float32, vec![n_variants], ca::float32_data(&quals), vec![], false, compression),
            leaf("filter", Storage::Int32, vec![n_variants], ca::int32_data(&filters), vec![
                Attr { name: "R.class".into(), value: AttrValue::Str("factor".into()) },
                Attr { name: "R.levels".into(),
                    value: AttrValue::Str8Array(vec!["PASS".into(), "MONOALLELIC".into()]) },
            ], false, compression),
            Child::Folder(FolderNode { name: "info".into(), attrs: vec![], children: vec![
                streamed_leaf("AC", Storage::Int32, vec![total_alt_slots], ac_producer,
                    number_a("Integer"), compression, false),
                leaf("@AC", Storage::Int32, vec![n_variants], ca::int32_data(&at_ac), vec![], true, compression),
                af_child,
                // reuses at_ac: AC's slots are allocated per declared ALT (EmittedAlleleTally::
                // push_site) and the per-site ensure! above pins AF to that same alt count, so AC
                // and AF share one Number=A shape and @AF == @AC.
                leaf("@AF", Storage::Int32, vec![n_variants], ca::int32_data(&at_ac), vec![], true, compression),
                streamed_leaf("AN", Storage::Int32, vec![n_variants], an_producer, vec![
                    Attr { name: "Number".into(), value: AttrValue::Str("1".into()) },
                    Attr { name: "Type".into(), value: AttrValue::Str("Integer".into()) }], compression, false),
            ], hidden: false }),
            Child::Folder(FolderNode { name: "format".into(), attrs: vec![],
                children: format_children, hidden: false }),
        ], hidden: false }),
        Child::Folder(FolderNode { name: "sample.annotation".into(), attrs: vec![], children: vec![], hidden: false }),
    ];

    let file = GdsFile {
        root_attrs: vec![
            Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) },
            Attr { name: "FileVersion".into(), value: AttrValue::Str("v1.0".into()) },
        ],
        root_children,
    };
    file.write(output)
}

pub(crate) fn bit2_layer_count(num_alleles: usize) -> u8 {
    let mut num_bits = 2u32;
    while (num_alleles + 1) > (1usize << num_bits) { num_bits += 2; }
    (num_bits >> 1) as u8
}

pub(crate) fn raw_allele_byte(a: Option<u8>) -> u8 {
    a.unwrap_or(255)
}

/// Append this variant's bit2 elements (values 0..3) in layer-major, sample-major,
/// ploidy-fastest order. Packing to bytes is done once over the full array by the caller.
/// `pub` so a [`GenotypeSource`] in another crate can emit disk-order genotype elements.
pub fn encode_genotype_layers(calls: &[GdsCall], layers: u8, out: &mut Vec<u8>) {
    for layer in 0..layers {
        for call in calls {
            for raw in [raw_allele_byte(call.a0), raw_allele_byte(call.a1)] {
                let v = if raw == 255 { 3 } else { (raw >> (2 * layer)) & 0x3 };
                out.push(v);
            }
        }
    }
}

#[cfg(test)]
mod tree_tests {
    use super::*;

    fn two_site_stream() -> Vec<anyhow::Result<GdsSiteMeta>> {
        vec![
            Ok(GdsSiteMeta { position_1based: 100, ref_allele: b"A".to_vec(),
                alt_alleles: vec![b"T".to_vec()], af: vec![0.25], monoallelic: false,
                qual: Some(182) }),
            Ok(GdsSiteMeta { position_1based: 200, ref_allele: b"AC".to_vec(),
                alt_alleles: vec![b"A".to_vec(), b"AT".to_vec()], af: vec![0.5,0.0],
                monoallelic: true, qual: None }),
        ]
    }

    fn two_site_source() -> GenotypeSource {
        let calls_per_variant: Vec<Vec<GdsCall>> = vec![
            vec![GdsCall{a0:Some(0),a1:Some(1)}, GdsCall{a0:Some(1),a1:Some(1)}],
            vec![GdsCall{a0:None,a1:None}, GdsCall{a0:Some(2),a1:Some(0)}],
        ];
        Box::new(move |w, pass| {
            for (i, calls) in calls_per_variant.iter().enumerate() {
                pass.tally.push_site(calls)?;
                pass.spill.push_gq([Some(30u8), None].into_iter())?;
                let mut elems = Vec::new();
                encode_genotype_layers(calls, pass.layer_counts[i], &mut elems);
                w.write_all(&elems)?;
            }
            Ok(())
        })
    }

    /// A `FormatOutputs` with no AD and an unnamed scratch file for the GQ spill.
    pub(super) fn gq_only() -> FormatOutputs {
        FormatOutputs { gq_spill: tempfile::tempfile().unwrap(), allelic_depths: None }
    }

    #[test]
    fn writes_a_file_with_seqarray_root() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("s.gds");
        let names = vec!["S0".to_string(), "S1".to_string()];
        write_seqarray(&path, "chr19", &names, Codec::None, two_site_stream().into_iter(),
            false, two_site_source(), gq_only()).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(&bytes[..12], b"COREARRAYx0A");
        assert!(bytes.len() > 100);
    }

    #[test]
    fn writes_empty_site_stream() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("empty.gds");
        let names = vec!["S0".to_string(), "S1".to_string()];
        let sites: Vec<anyhow::Result<GdsSiteMeta>> = vec![];
        let source: GenotypeSource = Box::new(|_w, _pass| Ok(()));
        write_seqarray(&path, "chr19", &names, Codec::None, sites.into_iter(), false, source,
            gq_only()).unwrap();
        assert!(path.exists() && std::fs::metadata(&path).unwrap().len() > 0);
    }

    #[test]
    fn qual_leaf_carries_site_qual_and_nan_for_a_legacy_site() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("q.gds");
        let names = vec!["S0".to_string(), "S1".to_string()];
        write_seqarray(&path, "chr19", &names, Codec::None, two_site_stream().into_iter(),
            false, two_site_source(), gq_only()).unwrap();
        // Under Codec::None the qual leaf is its raw f32 array: site 1 = 182.0, site 2 = NaN.
        let mut expected = 182.0f32.to_le_bytes().to_vec();
        expected.extend_from_slice(&f32::NAN.to_le_bytes());
        let bytes = std::fs::read(&path).unwrap();
        assert!(bytes.windows(8).any(|window| window == expected.as_slice()),
            "annotation/qual must hold [182.0, NaN]");
    }
}

#[cfg(test)]
mod stream_tests {
    use super::*;

    #[test]
    fn writes_streaming_seqarray() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("s.gds");
        let names = vec!["S0".into(), "S1".into(), "S2".into(), "S3".into()];
        let sites = vec![
            Ok(GdsSiteMeta { position_1based: 100, ref_allele: b"A".to_vec(),
                alt_alleles: vec![b"T".to_vec()], af: vec![0.125], monoallelic: false,
                qual: Some(30) }),
            Ok(GdsSiteMeta { position_1based: 200, ref_allele: b"AC".to_vec(),
                alt_alleles: vec![b"A".to_vec(), b"AT".to_vec(), b"ACG".to_vec()],
                af: vec![0.25,0.25,0.125], monoallelic: true, qual: Some(97) }),
        ];
        // genotype source: emits calls for the two sites via encode_genotype_layers
        let calls_per_variant: Vec<Vec<GdsCall>> = vec![
            vec![GdsCall{a0:Some(0),a1:Some(1)}, GdsCall{a0:Some(0),a1:Some(0)},
                 GdsCall{a0:Some(0),a1:Some(0)}, GdsCall{a0:Some(0),a1:Some(0)}],
            vec![GdsCall{a0:Some(0),a1:Some(1)}, GdsCall{a0:Some(2),a1:Some(3)},
                 GdsCall{a0:Some(0),a1:Some(0)}, GdsCall{a0:Some(1),a1:Some(2)}],
        ];
        let source: GenotypeSource = Box::new(move |w, pass| {
            for (i, calls) in calls_per_variant.iter().enumerate() {
                assert_eq!(calls.len(), pass.n_samples);
                pass.tally.push_site(calls)?;
                pass.spill.push_gq([Some(10u8), Some(20), None, Some(40)].into_iter())?;
                let mut elems = Vec::new();
                encode_genotype_layers(calls, pass.layer_counts[i], &mut elems);
                w.write_all(&elems)?;
            }
            Ok(())
        });
        write_seqarray(&path, "chr19", &names, Codec::lz4(), sites.into_iter(), false, source,
            super::tree_tests::gq_only()).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(&bytes[..12], b"COREARRAYx0A");
    }
}

#[cfg(test)]
mod spill_tests {
    use super::*;

    #[test]
    fn gq_spill_encodes_le_i32_with_na_for_missing() {
        use std::io::Read as _;
        // Number=1: each site contributes exactly one column, so the stream is just the sample
        // vectors back to back -- the layout the GQ leaf's dims declare.
        let mut spill = FormatSpill::new(tempfile::tempfile().unwrap(), Codec::None).unwrap();
        spill.push_gq([Some(30u8), None, Some(0)].into_iter()).unwrap();
        spill.push_gq([Some(99u8), Some(1), None].into_iter()).unwrap();
        let (mut file, stats, sites) = spill.finish().unwrap();

        assert_eq!(sites, 2);
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes).unwrap(); // finish() rewound it for the leaf's producer
        assert_eq!(bytes, ca::int32_data(&[30, NA_INTEGER, 0, 99, 1, NA_INTEGER]));
        // Codec::None passes bytes through, so in and out are both the raw length.
        let len = bytes.len() as u64;
        assert_eq!(stats.get(), Some((len, len)));
    }

    #[test]
    fn gq_spill_under_lz4_reports_the_encoded_length() {
        use std::io::Read as _;
        let mut spill = FormatSpill::new(tempfile::tempfile().unwrap(), Codec::lz4()).unwrap();
        for _ in 0..500 {
            spill.push_gq((0..64).map(|i| Some(i as u8))).unwrap();
        }
        let (mut file, stats, sites) = spill.finish().unwrap();
        assert_eq!(sites, 500);

        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes).unwrap();
        let (total_in, total_out) = stats.get().expect("finish publishes the stats");
        // total_out is what the leaf's block length is checked against, so it must be the file's
        // real length; total_in is the raw element bytes that went in.
        assert_eq!(total_out, bytes.len() as u64);
        assert_eq!(total_in, 500 * 64 * 4);
        assert!(total_out < total_in, "low-entropy GQ should compress");
    }
}

#[cfg(test)]
mod geno_tests {
    use super::*;

    #[test]
    fn layer_count_thresholds() {
        assert_eq!(bit2_layer_count(2), 1); // biallelic (ref+1alt)
        assert_eq!(bit2_layer_count(3), 1); // ref+2alt
        assert_eq!(bit2_layer_count(4), 2); // ref+3alt needs 2 layers
        assert_eq!(bit2_layer_count(16), 3);
    }

    #[test]
    fn one_layer_biallelic_elements() {
        // 2 diploid samples: (0,1) and (missing,1); 1 layer
        let calls = vec![
            GdsCall { a0: Some(0), a1: Some(1) },
            GdsCall { a0: None,    a1: Some(1) },
        ];
        let mut elems = Vec::new();
        encode_genotype_layers(&calls, 1, &mut elems);
        // layer0: s0.p0=0, s0.p1=1, s1.p0=3(missing), s1.p1=1
        assert_eq!(elems, [0, 1, 3, 1]);
    }

    #[test]
    fn two_layer_multiallelic_elements() {
        // allele value 3 (ref+3alt) over 1 sample: layer0 = 3&3 =3? no: raw=3 -> l0=(3>>0)&3=3, l1=(3>>2)&3=0
        let calls = vec![ GdsCall { a0: Some(3), a1: Some(0) } ];
        let mut elems = Vec::new();
        encode_genotype_layers(&calls, 2, &mut elems);
        // layer0: s0.p0=(3&3)=3, s0.p1=(0&3)=0 ; layer1: s0.p0=(3>>2)&3=0, s0.p1=0
        assert_eq!(elems, [3, 0, 0, 0]);
    }
}
