//! Direct BCF record serialisation from `SiteMeta` + `[Call]`.
//!
//! Mirrors noodles-bcf 0.81's `record::codec::encoder`, which is `pub(crate)` and so cannot be
//! called. Going through `RecordBuf` instead costs three allocation layers per record that this
//! module avoids: a `Vec<Option<SampleValue>>` per sample, a `Vec<Option<Value>>` per FORMAT field
//! (rebuilt once per field by `write_samples`), and a `Box<dyn Values>` per array value.
//! Every function here is gated on byte-identity with that path -- see `bcf_identity` tests.

use anyhow::Result;

// § 6.3.3 Type encoding. Codes 4 and 6 are reserved and unused.
pub(crate) const RAW_TYPE_INT8: u8 = 1;
pub(crate) const RAW_TYPE_INT16: u8 = 2;
pub(crate) const RAW_TYPE_INT32: u8 = 3;
pub(crate) const RAW_TYPE_FLOAT: u8 = 5;
pub(crate) const RAW_TYPE_STRING: u8 = 7;

// § 6.3.3: the lowest value of each integer width is the missing sentinel and the next is
// end-of-vector.
pub(crate) const INT8_MISSING: i8 = i8::MIN;
pub(crate) const INT8_END_OF_VECTOR: i8 = i8::MIN + 1;
pub(crate) const INT16_MISSING: i16 = i16::MIN;
pub(crate) const INT16_END_OF_VECTOR: i16 = i16::MIN + 1;
pub(crate) const INT32_MISSING: i32 = i32::MIN;
pub(crate) const INT32_END_OF_VECTOR: i32 = i32::MIN + 1;

// § 6.3.3 reserves the low EIGHT values of each width, so the smallest REPRESENTABLE value is
// MIN + 8 -- wider than the two sentinels above. Getting this wrong silently picks Int8 for a
// column containing e.g. -121 and writes a byte htslib will read back as reserved.
pub(crate) const INT8_MIN_VALUE: i8 = i8::MIN + 8;
pub(crate) const INT16_MIN_VALUE: i16 = i16::MIN + 8;

const MAX_TYPE_LEN: usize = 0x0f;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IntWidth {
    Int8,
    Int16,
    Int32,
}

pub(crate) fn write_type_descriptor(out: &mut Vec<u8>, raw_type: u8, len: usize) {
    let nibble = len.min(MAX_TYPE_LEN) as u8;
    out.push((nibble << 4) | raw_type);
    if len >= MAX_TYPE_LEN {
        // The nibble saturates at 15, so the true length follows as its own typed scalar.
        if let Ok(n) = i8::try_from(len) {
            write_type_descriptor(out, RAW_TYPE_INT8, 1);
            out.push(n as u8);
        } else if let Ok(n) = i16::try_from(len) {
            write_type_descriptor(out, RAW_TYPE_INT16, 1);
            out.extend_from_slice(&n.to_le_bytes());
        } else {
            // `unwrap_or` rather than propagating `Result` (as write_string_map_index does for the
            // identical conversion): `len` here is always a Vec/slice length for one record's
            // samples or alleles, which on a 64-bit target cannot approach i32::MAX at any sample
            // or allele count this pipeline handles, so the fallback arm is unreachable. Making
            // write_type_descriptor fallible would ripple into every caller (including its own
            // recursive calls) for a value it can never actually observe.
            let n = i32::try_from(len).unwrap_or(i32::MAX);
            write_type_descriptor(out, RAW_TYPE_INT32, 1);
            out.extend_from_slice(&n.to_le_bytes());
        }
    }
}

pub(crate) fn int_width_for(min: i32, max: i32) -> IntWidth {
    if min >= i32::from(INT8_MIN_VALUE) && max <= i32::from(i8::MAX) {
        IntWidth::Int8
    } else if min >= i32::from(INT16_MIN_VALUE) && max <= i32::from(i16::MAX) {
        IntWidth::Int16
    } else {
        IntWidth::Int32
    }
}

/// FORMAT keys and FILTER/INFO ids are written as an index into the header's string map, itself
/// encoded as a typed integer scalar.
pub(crate) fn write_string_map_index(out: &mut Vec<u8>, index: usize) -> Result<()> {
    let index = i32::try_from(index)?;
    match int_width_for(index, index) {
        IntWidth::Int8 => {
            write_type_descriptor(out, RAW_TYPE_INT8, 1);
            out.push(index as i8 as u8);
        }
        IntWidth::Int16 => {
            write_type_descriptor(out, RAW_TYPE_INT16, 1);
            out.extend_from_slice(&(index as i16).to_le_bytes());
        }
        IntWidth::Int32 => {
            write_type_descriptor(out, RAW_TYPE_INT32, 1);
            out.extend_from_slice(&index.to_le_bytes());
        }
    }
    Ok(())
}

use crate::decode::SidecarRow;
use crate::{Call, SiteMeta};
use noodles::vcf::Header;
use noodles::vcf::header::StringMaps;
use noodles::vcf::header::string_maps::StringStringMap;

#[derive(Debug, Clone, Copy)]
pub(crate) struct FormatKeyIndices {
    pub(crate) gt: usize,
    pub(crate) dp: usize,
    pub(crate) ad: Option<usize>,
    pub(crate) sb: Option<usize>,
    pub(crate) gq: usize,
    pub(crate) pl: Option<usize>,
    pub(crate) rnc: usize,
}

pub(crate) fn resolve_format_keys(
    string_map: &StringStringMap,
    emit_liftover: bool,
) -> Result<FormatKeyIndices> {
    let index_of = |key: &str| -> Result<usize> {
        string_map
            .get_index_of(key)
            .ok_or_else(|| anyhow::anyhow!("FORMAT key {key} missing from the header string map"))
    };
    Ok(FormatKeyIndices {
        gt: index_of("GT")?,
        dp: index_of("DP")?,
        ad: emit_liftover.then(|| index_of("AD")).transpose()?,
        sb: emit_liftover.then(|| index_of("SB")).transpose()?,
        gq: index_of("GQ")?,
        pl: emit_liftover.then(|| index_of("PL")).transpose()?,
        rnc: index_of("RNC")?,
    })
}

/// The per-record inputs `write_record` carries down to `write_individuals`: a site, its calls,
/// and the liftover sidecar row indexed by the same sample positions as `calls`.
///
/// Bundled for the same reason as [`RecordKeyIndices`] -- it keeps `write_record` at six
/// parameters rather than eight, and it keeps `calls` and `sidecar` travelling together, which is
/// the pairing `SidecarRow::ensure_aligned` then checks.
#[derive(Clone, Copy)]
pub(crate) struct RecordData<'a> {
    pub(crate) site: &'a SiteMeta,
    pub(crate) calls: &'a [Call],
    pub(crate) sidecar: &'a SidecarRow,
}

pub(crate) fn write_individuals(
    out: &mut Vec<u8>,
    calls: &[Call],
    sidecar: &SidecarRow,
    keys: &FormatKeyIndices,
) -> Result<usize> {
    // Where the calls and the sidecar MEET: every array column below is sized from `calls.len()`
    // but read from `sidecar`, so a short or foreign row would silently render MISSING.
    sidecar.ensure_aligned(calls.len(), "BCF individuals section")?;
    let mut n_fmt = 0;

    write_string_map_index(out, keys.gt)?;
    write_gt_column(out, calls)?;
    n_fmt += 1;

    write_string_map_index(out, keys.dp)?;
    write_scalar_int_column(out, calls.iter().map(|c| c.dp.map(i32::from)));
    n_fmt += 1;

    if let Some(ad) = keys.ad {
        write_string_map_index(out, ad)?;
        write_array_int_column(out, (0..calls.len()).map(|sample| sidecar.ad.get(sample)));
        n_fmt += 1;
    }

    if let Some(sb) = keys.sb {
        write_string_map_index(out, sb)?;
        // A censored/absent SB renders full-width `.,.,.,.` rather than a single `.` (GLnexus
        // skips the all-missing collapse for BASIC fields, genotyper_utils.h:374), so a None row
        // must become four explicit missing slots, not one.
        const ABSENT_SB: [Option<i32>; 4] = [None; 4];
        write_array_int_column(
            out,
            (0..calls.len()).map(|sample| Some(sidecar.sb.get(sample).unwrap_or(&ABSENT_SB))),
        );
        n_fmt += 1;
    }

    write_string_map_index(out, keys.gq)?;
    write_scalar_int_column(out, calls.iter().map(|c| c.gq.map(i32::from)));
    n_fmt += 1;

    if let Some(pl) = keys.pl {
        write_string_map_index(out, pl)?;
        write_array_int_column(out, (0..calls.len()).map(|sample| sidecar.pl.get(sample)));
        n_fmt += 1;
    }

    write_string_map_index(out, keys.rnc)?;
    write_rnc_column(out, calls);
    n_fmt += 1;

    Ok(n_fmt)
}

/// GT is always exactly 2 alleles per sample in this pipeline (diploid, never phased).
pub(crate) fn write_gt_column(out: &mut Vec<u8>, calls: &[Call]) -> Result<()> {
    write_type_descriptor(out, RAW_TYPE_INT8, 2);
    for call in calls {
        out.push(encode_allele(call.gt.0)?);
        out.push(encode_allele(call.gt.1)?);
    }
    Ok(())
}

/// DP and GQ. `values` is iterated twice -- once to size the integer width, once to write -- so it
/// must be `Clone`; the callers pass cheap borrowing iterators over `[Call]`.
pub(crate) fn write_scalar_int_column(
    out: &mut Vec<u8>,
    values: impl Iterator<Item = Option<i32>> + Clone,
) {
    let (mut min, mut max) = (i32::MAX, i32::MIN);
    for value in values.clone().flatten() {
        min = min.min(value);
        max = max.max(value);
    }
    // noodles folds each missing entry as 0 (samples/values.rs:65-68), converging on (0,0);
    // resetting to (0,0) reproduces that. Both select Int8.
    if min > max {
        min = 0;
        max = 0;
    }

    match int_width_for(min, max) {
        IntWidth::Int8 => {
            write_type_descriptor(out, RAW_TYPE_INT8, 1);
            for value in values {
                out.push(value.map_or(INT8_MISSING, |v| v as i8) as u8);
            }
        }
        IntWidth::Int16 => {
            write_type_descriptor(out, RAW_TYPE_INT16, 1);
            for value in values {
                out.extend_from_slice(&value.map_or(INT16_MISSING, |v| v as i16).to_le_bytes());
            }
        }
        IntWidth::Int32 => {
            write_type_descriptor(out, RAW_TYPE_INT32, 1);
            for value in values {
                out.extend_from_slice(&value.unwrap_or(INT32_MISSING).to_le_bytes());
            }
        }
    }
}

/// AD (`Number=R`), SB (`Number=4`) and PL (`Number=G`). Every sample is padded to the widest row
/// with end-of-vector, which is what makes the column a fixed-stride matrix on disk.
pub(crate) fn write_array_int_column<'a>(
    out: &mut Vec<u8>,
    rows: impl Iterator<Item = Option<&'a [Option<i32>]>> + Clone,
) {
    let (mut min, mut max) = (i32::MAX, i32::MIN);
    let mut width = 0usize;
    for row in rows.clone().flatten() {
        width = width.max(row.len());
        for value in row.iter().flatten() {
            min = min.min(*value);
            max = max.max(*value);
        }
    }
    // Unlike the scalar path above, the array path's whole-row arm is `None => {}`
    // (samples/values.rs:197) -- noodles never folds a missing row to 0, so its own min/max really
    // do survive at (i32::MAX, i32::MIN) when every row is absent. Resetting to (0,0) here selects
    // the same Int8 either way: `int_width_for`'s `min >= ..` / `max <= ..` checks hold at both
    // (i32::MAX, i32::MIN) and (0, 0), so this reset changes nothing about the chosen width -- it
    // only avoids carrying the sentinel-looking extremes through the rest of this function.
    if min > max {
        min = 0;
        max = 0;
    }
    // Never emit width 0: a whole-row None still costs one missing value per sample, so a 0-wide
    // descriptor would under-declare the bytes actually written and desync htslib's reader.
    let width = width.max(1);

    macro_rules! write_column {
        ($ty:ty, $raw:expr, $missing:expr, $eov:expr) => {{
            write_type_descriptor(out, $raw, width);
            for row in rows {
                let len = match row {
                    Some(values) => {
                        for value in values {
                            let n = value.map_or($missing, |v| v as $ty);
                            out.extend_from_slice(&n.to_le_bytes());
                        }
                        values.len()
                    }
                    None => {
                        out.extend_from_slice(&$missing.to_le_bytes());
                        1
                    }
                };
                for _ in len..width {
                    out.extend_from_slice(&$eov.to_le_bytes());
                }
            }
        }};
    }

    match int_width_for(min, max) {
        IntWidth::Int8 => write_column!(i8, RAW_TYPE_INT8, INT8_MISSING, INT8_END_OF_VECTOR),
        IntWidth::Int16 => write_column!(i16, RAW_TYPE_INT16, INT16_MISSING, INT16_END_OF_VECTOR),
        IntWidth::Int32 => write_column!(i32, RAW_TYPE_INT32, INT32_MISSING, INT32_END_OF_VECTOR),
    }
}

/// RNC is `Number=2, Type=Character`, which BCF encodes as a string column whose characters are
/// COMMA-DELIMITED -- so two characters occupy three bytes and the descriptor width is 3, not 2
/// (noodles `samples/values.rs:473`). `Call.rnc` is always exactly two non-optional chars, so the
/// width is constant and no NUL padding is ever needed. All RNC codes GLnexus emits are ASCII.
pub(crate) fn write_rnc_column(out: &mut Vec<u8>, calls: &[Call]) {
    write_type_descriptor(out, RAW_TYPE_STRING, 3);
    for call in calls {
        out.push(call.rnc.0 as u8);
        out.push(b',');
        out.push(call.rnc.1 as u8);
    }
}

/// Site-section string-map indices. BCF keeps ONE dictionary for INFO/FORMAT keys and FILTER ids
/// alike, so the MONOALLELIC filter is resolved from the same map as AN/AC/AF and rides along here.
#[derive(Debug, Clone, Copy)]
pub(crate) struct InfoKeyIndices {
    pub(crate) an: usize,
    pub(crate) ac: usize,
    pub(crate) af: usize,
    pub(crate) monoallelic_filter: usize,
}

pub(crate) fn resolve_info_keys(string_map: &StringStringMap) -> Result<InfoKeyIndices> {
    let index_of = |key: &str| -> Result<usize> {
        string_map
            .get_index_of(key)
            .ok_or_else(|| anyhow::anyhow!("INFO key {key} missing from the header string map"))
    };
    // Order here is irrelevant; the WRITE order (AN, AC, AF) is what must match build_record.
    Ok(InfoKeyIndices {
        an: index_of("AN")?,
        ac: index_of("AC")?,
        af: index_of("AF")?,
        monoallelic_filter: index_of(crate::writer::FILTER_MONOALLELIC)?,
    })
}

/// INFO scalar integer (AN).
fn write_info_scalar_int(out: &mut Vec<u8>, n: i32) {
    match int_width_for(n, n) {
        IntWidth::Int8 => {
            write_type_descriptor(out, RAW_TYPE_INT8, 1);
            out.push(n as i8 as u8);
        }
        IntWidth::Int16 => {
            write_type_descriptor(out, RAW_TYPE_INT16, 1);
            out.extend_from_slice(&(n as i16).to_le_bytes());
        }
        IntWidth::Int32 => {
            write_type_descriptor(out, RAW_TYPE_INT32, 1);
            out.extend_from_slice(&n.to_le_bytes());
        }
    }
}

/// INFO integer array (AC). Unlike a FORMAT array this has only ONE row, so there is no
/// end-of-vector padding -- just a descriptor carrying the element count, then the values.
fn write_info_int_array(out: &mut Vec<u8>, values: &[i32]) {
    let (mut min, mut max) = (i32::MAX, i32::MIN);
    for &value in values {
        min = min.min(value);
        max = max.max(value);
    }
    if min > max {
        min = 0;
        max = 0;
    }
    match int_width_for(min, max) {
        IntWidth::Int8 => {
            write_type_descriptor(out, RAW_TYPE_INT8, values.len());
            for &value in values {
                out.push(value as i8 as u8);
            }
        }
        IntWidth::Int16 => {
            write_type_descriptor(out, RAW_TYPE_INT16, values.len());
            for &value in values {
                out.extend_from_slice(&(value as i16).to_le_bytes());
            }
        }
        IntWidth::Int32 => {
            write_type_descriptor(out, RAW_TYPE_INT32, values.len());
            for &value in values {
                out.extend_from_slice(&value.to_le_bytes());
            }
        }
    }
}

/// INFO float array (AF). BCF AF is IEEE-754 32-bit, so this f64 -> f32 narrowing is the same
/// deliberate one `build_record`'s `ALLELE_FREQUENCIES` INFO entry performs (writer.rs), not a
/// precision bug.
fn write_info_float_array(out: &mut Vec<u8>, values: &[f64]) {
    write_type_descriptor(out, RAW_TYPE_FLOAT, values.len());
    for &value in values {
        // NaN is recompute_allele_stats' marker for an AN == 0 site. It must go out as the missing
        // sentinel, not as a literal NaN payload: htslib treats only this bit pattern as absent,
        // and a raw NaN would read back as a present-but-nonsensical frequency.
        if value.is_nan() {
            out.extend_from_slice(&FLOAT_MISSING_BITS.to_le_bytes());
        } else {
            out.extend_from_slice(&(value as f32).to_le_bytes());
        }
    }
}

/// REF, each ALT, and the (always empty) ID. An empty slice yields the single byte 0x07.
fn write_typed_string(out: &mut Vec<u8>, bytes: &[u8]) {
    write_type_descriptor(out, RAW_TYPE_STRING, bytes.len());
    out.extend_from_slice(bytes);
}

/// BCF § 6.3.3 missing-float sentinel bit pattern, used for a `None` QUAL and for an AF slot at a
/// site where AN == 0.
const FLOAT_MISSING_BITS: u32 = 0x7f80_0001;

/// Shared (site-level) section, mirroring noodles-bcf's
/// `record/codec/encoder/site.rs::write_site` field-for-field. `n_fmt`/`n_sample` come from the
/// individuals section, which must therefore be built before this is called.
fn write_shared(
    out: &mut Vec<u8>,
    contig_id: usize,
    site: &SiteMeta,
    n_fmt: usize,
    n_sample: usize,
    info_keys: &InfoKeyIndices,
) -> Result<()> {
    out.extend_from_slice(&i32::try_from(contig_id)?.to_le_bytes());
    out.extend_from_slice(&i32::try_from(site.start)?.to_le_bytes());
    // rlen is the REF length, NOT end - start: with no END INFO field (ours has only AN/AC/AF),
    // variant_end is start + ref.len() - 1, so the span collapses to the REF length. These agree
    // for SNPs and diverge for indels.
    out.extend_from_slice(&i32::try_from(site.ref_allele.len())?.to_le_bytes());
    match site.qual {
        Some(qual) => out.extend_from_slice(&(qual as f32).to_le_bytes()),
        None => out.extend_from_slice(&FLOAT_MISSING_BITS.to_le_bytes()),
    }
    out.extend_from_slice(&3u16.to_le_bytes()); // n_info: always AN, AC, AF
    out.extend_from_slice(&u16::try_from(site.alt_alleles.len() + 1)?.to_le_bytes());
    // noodles-bcf checks this bound before packing (site.rs:103-111, MAX_SAMPLE_NAME_COUNT ==
    // (1 << 24) - 1) because n_sample shares the low 24 bits of n_fmt_sample with n_fmt in the
    // high 8; above the bound n_sample would overflow into n_fmt's bits unnoticed.
    anyhow::ensure!(
        n_sample < (1 << 24),
        "n_sample {n_sample} exceeds the BCF n_fmt_sample packing bound of (1 << 24) - 1"
    );
    out.extend_from_slice(&(((n_fmt as u32) << 24) | (n_sample as u32)).to_le_bytes());

    write_typed_string(out, &[]); // id: always empty
    write_typed_string(out, &site.ref_allele);
    for alt in &site.alt_alleles {
        write_typed_string(out, alt);
    }
    // FILTER is a typed vector of dictionary indices. A monoallelic site carries exactly one
    // (MONOALLELIC); everything else carries NONE -- an empty vector, which renders '.' like
    // GLnexus, not PASS. write_string_map_index emits a 1-element typed int vector, which is
    // precisely the encoding a single filter needs.
    if site.monoallelic {
        write_string_map_index(out, info_keys.monoallelic_filter)?;
    } else {
        out.push(0x00);
    }

    write_string_map_index(out, info_keys.an)?;
    write_info_scalar_int(out, i32::try_from(site.an)?);
    write_string_map_index(out, info_keys.ac)?;
    let ac = site
        .ac
        .iter()
        .map(|&count| i32::try_from(count))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    write_info_int_array(out, &ac);
    write_string_map_index(out, info_keys.af)?;
    write_info_float_array(out, &site.af);

    Ok(())
}

/// `FormatKeyIndices` and `InfoKeyIndices` are always resolved together and always passed together
/// -- Task 9's `BcfEncodeState` is the only caller and holds both from the same header. Bundling
/// them keeps `write_record` at 7 parameters instead of reaching for a lint suppression.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RecordKeyIndices {
    pub(crate) format: FormatKeyIndices,
    pub(crate) info: InfoKeyIndices,
}

/// Fills `indiv_buf` first -- its length feeds the shared section's `n_fmt_sample` -- then
/// `shared_buf`, then frames both behind their `u32` LE byte lengths into `out`. `shared_buf` and
/// `indiv_buf` are cleared on entry so a caller can reuse the same two allocations across records;
/// `out` is left alone, since it is the caller's growing per-file (or per-shard) output buffer.
pub(crate) fn write_record(
    out: &mut Vec<u8>,
    shared_buf: &mut Vec<u8>,
    indiv_buf: &mut Vec<u8>,
    contig_id: usize,
    record: RecordData<'_>,
    keys: &RecordKeyIndices,
) -> Result<()> {
    indiv_buf.clear();
    shared_buf.clear();

    let RecordData { site, calls, sidecar } = record;
    let n_fmt = write_individuals(indiv_buf, calls, sidecar, &keys.format)?;
    write_shared(shared_buf, contig_id, site, n_fmt, calls.len(), &keys.info)?;

    out.extend_from_slice(&u32::try_from(shared_buf.len())?.to_le_bytes());
    out.extend_from_slice(&u32::try_from(indiv_buf.len())?.to_le_bytes());
    out.extend_from_slice(shared_buf);
    out.extend_from_slice(indiv_buf);
    Ok(())
}

/// Everything `write_record` needs that is constant across an entire export: the resolved key
/// indices, the contig id, the header's declared sample count (to guard against a caller passing
/// a mismatched `calls` slice), and the three scratch buffers `write_record` fills per call.
/// `writer::write_indexed` builds one of these via `new` before its record loop and threads `&mut`
/// into each call, so `StringMaps::try_from(header)` -- an O(header size) walk, including every
/// sample name -- and the three `Vec` allocations happen once per export rather than once per
/// record.
pub(crate) struct BcfEncodeState {
    keys: RecordKeyIndices,
    contig_id: usize,
    sample_count: usize,
    record_buf: Vec<u8>,
    shared_buf: Vec<u8>,
    indiv_buf: Vec<u8>,
}

impl BcfEncodeState {
    pub(crate) fn new(header: &Header, contig: &str, emit_liftover: bool) -> Result<Self> {
        let string_maps = StringMaps::try_from(header)?;
        let keys = RecordKeyIndices {
            format: resolve_format_keys(string_maps.strings(), emit_liftover)?,
            info: resolve_info_keys(string_maps.strings())?,
        };
        // `.contigs()` is the ContigStringMap; FORMAT/INFO keys resolve from `.strings()`, the
        // StringStringMap -- a DIFFERENT map. Both are the same underlying `StringMap` type, so
        // swapping them compiles cleanly and silently names the wrong contig.
        let contig_id = string_maps.contigs().get_index_of(contig).ok_or_else(|| {
            anyhow::anyhow!("contig {contig} missing from the header contig string map")
        })?;
        Ok(Self {
            keys,
            contig_id,
            sample_count: header.sample_names().len(),
            record_buf: Vec::new(),
            shared_buf: Vec::new(),
            indiv_buf: Vec::new(),
        })
    }

    /// Encodes one record into the reused `record_buf` and returns it. The borrow returned ties
    /// the buffer's lifetime to `&mut self`, so callers must consume or copy the bytes before the
    /// next `encode` call clears and overwrites it.
    pub(crate) fn encode(&mut self, record: RecordData<'_>) -> Result<&[u8]> {
        let calls = record.calls;
        // noodles takes n_sample from header.sample_names().len() (site.rs:55-58 in noodles-bcf
        // 0.81.0), not from the calls it is given; write_shared below writes calls.len() instead.
        // The two agree today because build_header and the selection that produced `calls` share
        // the same sample list, but nothing in this module's types enforces that -- a mismatch
        // would produce a record that is internally self-consistent yet silently disagrees with
        // its own header, which htslib will not catch the way it catches a header/data length
        // clash. Catch it here instead, the only place both counts are in scope.
        anyhow::ensure!(
            calls.len() == self.sample_count,
            "record has {} calls but the header declares {} samples",
            calls.len(),
            self.sample_count,
        );
        self.record_buf.clear();
        write_record(
            &mut self.record_buf,
            &mut self.shared_buf,
            &mut self.indiv_buf,
            self.contig_id,
            record,
            &self.keys,
        )?;
        Ok(&self.record_buf)
    }
}

fn encode_allele(allele: Option<u8>) -> Result<u8> {
    match allele {
        // A missing allele is 0; a present allele i is (i + 1) << 1, phasing bit clear.
        None => Ok(0),
        // 126 is the last index whose encoding fits a u8: (126 + 1) << 1 == 254. At 127 the shift
        // would wrap to 0x00 -- which is the MISSING-allele byte -- silently turning a called
        // allele into a no-call, so refuse instead of truncating.
        //
        // This deliberately diverges from the RecordBuf reference over 63..=126. noodles computes
        // (i + 1) << 1 in i8 and then u8::try_from's the result, so it errors from index 63 up;
        // we emit correct bytes there instead. Chosen knowingly: better output beats bug-for-bug
        // fidelity in a range the reference cannot represent at all. Unreachable under the default
        // --max-alleles-per-site 32 (measured max on the 80k chr21 store: 31 ALTs over 7.3M sites),
        // and reachable only via --max-alleles-per-site 0/unlimited.
        Some(index) if index >= 127 => {
            anyhow::bail!("allele index {index} exceeds the BCF GT u8 range (max 126)")
        }
        Some(index) => Ok((index + 1) << 1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Call;
    use crate::encoder_fixtures::*;

    use crate::decode::{SidecarRow, absent_sidecar_row, sidecar_row_from};

    fn call_with_gt(gt: (Option<u8>, Option<u8>)) -> Call {
        Call { gt, dp: None, gq: None, rnc: ('.', '.') }
    }

    #[test]
    fn gt_column_encodes_allele_plus_one_shifted_left() {
        // § 6.3.3: each allele is (index + 1) << 1, with bit 0 set when phased; 0 means a missing
        // allele. varoco never emits phased genotypes, so bit 0 is always clear.
        let calls = vec![
            call_with_gt((Some(0), Some(0))),
            call_with_gt((Some(0), Some(1))),
            call_with_gt((Some(1), Some(1))),
            call_with_gt((None, None)),
            call_with_gt((Some(0), None)),
        ];
        let mut out = Vec::new();
        write_gt_column(&mut out, &calls).unwrap();
        assert_eq!(
            out,
            vec![
                0x21, // Int8, 2 values per sample
                0x02, 0x02, // 0/0
                0x02, 0x04, // 0/1
                0x04, 0x04, // 1/1
                0x00, 0x00, // ./.
                0x02, 0x00, // 0/. half-call
            ]
        );
    }

    #[test]
    fn gt_column_rejects_an_allele_index_that_would_truncate() {
        // The existing test only reaches indices 0 and 1, so it gives zero coverage of the
        // truncation boundary -- which is where the only reachable defect in this column lives.
        let mut out = Vec::new();
        write_gt_column(&mut out, &[call_with_gt((Some(126), Some(0)))]).unwrap();
        assert_eq!(out, vec![0x21, 254, 0x02], "126 is the last index that fits: (126+1)<<1 == 254");

        out.clear();
        assert!(
            write_gt_column(&mut out, &[call_with_gt((Some(127), Some(0)))]).is_err(),
            "127 would shift to 0x00, the missing-allele byte -- must refuse, not truncate"
        );
    }

    #[test]
    fn type_descriptor_packs_length_in_the_high_nibble() {
        // Vectors lifted from noodles-bcf's own encoder/value/ty.rs tests, so a divergence from
        // the library we are replacing shows up here rather than in a 400 GB export.
        let mut out = Vec::new();
        write_type_descriptor(&mut out, 0, 0);
        assert_eq!(out, [0x00], "missing type");

        out.clear();
        write_type_descriptor(&mut out, RAW_TYPE_INT8, 1);
        assert_eq!(out, [0x11]);

        out.clear();
        write_type_descriptor(&mut out, RAW_TYPE_INT8, 3);
        assert_eq!(out, [0x31]);

        out.clear();
        write_type_descriptor(&mut out, RAW_TYPE_INT16, 3);
        assert_eq!(out, [0x32]);

        out.clear();
        write_type_descriptor(&mut out, RAW_TYPE_INT32, 1);
        assert_eq!(out, [0x13]);
    }

    #[test]
    fn type_descriptor_overflows_length_into_a_trailing_typed_int() {
        // BCF 2.2 § 6.3.3: a length of 15 or more sets the nibble to 15 and appends the true
        // length as its own typed value. PL at a 5-allele site has 15 values, so this is a real
        // case in this pipeline, not a theoretical one.
        let mut out = Vec::new();
        write_type_descriptor(&mut out, RAW_TYPE_INT8, 15);
        assert_eq!(out, [0xf1, 0x11, 0x0f], "nibble 15, then Int8(1) descriptor, then 15");

        out.clear();
        write_type_descriptor(&mut out, RAW_TYPE_INT8, 200);
        assert_eq!(out, [0xf1, 0x12, 0xc8, 0x00], "200 needs an Int16 length");
    }

    #[test]
    fn int_width_selection_matches_bcf_reserved_range() {
        // BCF 2.2 § 6.3.3 reserves the low EIGHT values of each integer width, not just the two
        // used for missing and end-of-vector. noodles encodes that as Int8::MIN_VALUE == -120
        // (i8::MIN + 8), so -121 must widen to Int16 even though it is not a sentinel.
        assert_eq!(int_width_for(0, 127), IntWidth::Int8);
        assert_eq!(int_width_for(-120, 127), IntWidth::Int8);
        assert_eq!(int_width_for(-121, 127), IntWidth::Int16);
        assert_eq!(int_width_for(0, 128), IntWidth::Int16);
        assert_eq!(int_width_for(-32760, 32767), IntWidth::Int16);
        assert_eq!(int_width_for(-32761, 0), IntWidth::Int32);
        assert_eq!(int_width_for(0, 32768), IntWidth::Int32);
    }

    #[test]
    fn scalar_int_column_picks_the_narrowest_width_and_marks_missing() {
        let mut out = Vec::new();
        write_scalar_int_column(&mut out, [Some(30), None, Some(7)].into_iter());
        assert_eq!(out, vec![0x11, 30, 0x80, 7], "Int8(1); missing is -128 == 0x80");

        // A value above i8::MAX widens the WHOLE column, including the missing sentinel.
        out.clear();
        write_scalar_int_column(&mut out, [Some(30), None, Some(300)].into_iter());
        assert_eq!(
            out,
            vec![0x12, 30, 0, 0x00, 0x80, 44, 1],
            "Int16(1); missing is i16::MIN little-endian"
        );
    }

    #[test]
    fn scalar_int_column_widens_to_int32() {
        // Call.dp is Option<u16> (the `dp` field on `struct Call` in glnexus-export.rs), so DP
        // reaches 65535 -- past i16::MAX.
        // The Int32 arm is production-reachable and would otherwise ship with zero coverage.
        let mut out = Vec::new();
        write_scalar_int_column(&mut out, [Some(65535), None].into_iter());
        assert_eq!(
            out,
            vec![0x13, 0xff, 0xff, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80],
            "Int32(1); missing is i32::MIN little-endian"
        );
    }

    #[test]
    fn scalar_int_column_all_missing_selects_int8() {
        // noodles seeds min/max at i32::MAX/i32::MIN and an all-None column leaves them there, so
        // BOTH Int8 bounds hold and it picks the narrowest width. A reset to a wider default would
        // silently emit Int16 here and diverge on every no-observation monoallelic site.
        let mut out = Vec::new();
        write_scalar_int_column(&mut out, [None, None].into_iter());
        assert_eq!(out, vec![0x11, 0x80, 0x80], "Int8(1), missing per sample");
    }

    #[test]
    fn array_int_column_pads_short_rows_with_end_of_vector() {
        let a = [Some(5), Some(3)];
        let b = [Some(1), Some(0), Some(9)];
        let mut out = Vec::new();
        write_array_int_column(&mut out, [Some(&a[..]), Some(&b[..])].into_iter());
        assert_eq!(
            out,
            vec![0x31, 5, 3, 0x81, 1, 0, 9],
            "Int8(3) = max row width; the 2-wide row pads with end-of-vector (-127 == 0x81)"
        );
    }

    #[test]
    fn array_int_column_writes_per_slot_missing_and_whole_row_missing() {
        let a = [None, Some(2)];
        let mut out = Vec::new();
        write_array_int_column(&mut out, [Some(&a[..]), None].into_iter());
        assert_eq!(
            out,
            vec![0x21, 0x80, 2, 0x80, 0x81],
            "per-slot missing is -128; a whole-row None is one missing then end-of-vector padding"
        );
    }

    #[test]
    fn array_int_column_widens_all_three_macro_arms() {
        // The three tests above all land in Int8, so the Int16 and Int32 expansions of the
        // write_column! macro never execute -- a wrong sentinel or byte-order slip in either would
        // ship silently. PL above 32767 occurs at high-confidence sites.
        let int16 = [Some(300), Some(1)];
        let mut out = Vec::new();
        write_array_int_column(&mut out, [Some(&int16[..]), None].into_iter());
        assert_eq!(
            out,
            vec![0x22, 44, 1, 1, 0, 0x00, 0x80, 0x01, 0x80],
            "Int16(2); whole-row None is missing (i16::MIN) then end-of-vector (i16::MIN+1)"
        );

        let int32 = [Some(70000), Some(1)];
        out.clear();
        write_array_int_column(&mut out, [Some(&int32[..]), None].into_iter());
        assert_eq!(
            out,
            vec![0x23, 0x70, 0x11, 0x01, 0x00, 1, 0, 0, 0,
                 0x00, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80],
            "Int32(2); same missing/end-of-vector structure at 32-bit width"
        );
    }

    #[test]
    fn array_int_column_all_missing_is_width_one_not_width_zero() {
        // THE LANDMINE. noodles derives per-sample width from the max row length across samples,
        // which is 0 when every row is None -- it then emits an Int8(0) descriptor yet still writes
        // one missing byte per sample, and htslib's individuals-section walk desyncs
        // ("individuals section malformed or too short"). writer.rs works around that after the
        // fact with widen_all_missing_int_array_column; here we simply never emit width 0.
        let mut out = Vec::new();
        write_array_int_column(&mut out, [None, None, None].into_iter());
        assert_eq!(out, vec![0x11, 0x80, 0x80, 0x80], "Int8(1), one missing per sample");
    }

    #[test]
    fn individuals_section_writes_keys_and_columns_in_schema_order() {
        // Field order must match build_record exactly: GT:DP:AD:SB:GQ:PL:RNC. Each column is a
        // string-map index followed by that column's typed values.
        let keys = FormatKeyIndices {
            gt: 1, dp: 2, ad: Some(3), sb: Some(4), gq: 5, pl: Some(6), rnc: 7,
        };
        let calls = vec![Call {
            gt: (Some(0), Some(1)), dp: Some(12), gq: Some(40), rnc: ('.', '.'),
        }];
        let sidecar = sidecar_row_from(&[(
            Some(vec![Some(7), Some(5)]),
            Some(vec![Some(0), Some(3), Some(9)]),
            Some(vec![Some(1), Some(2), Some(3), Some(4)]),
        )]);
        let mut out = Vec::new();
        let n_fmt = write_individuals(&mut out, &calls, &sidecar, &keys).unwrap();
        assert_eq!(n_fmt, 7);
        assert_eq!(
            out,
            vec![
                0x11, 1, 0x21, 0x02, 0x04,             // GT
                0x11, 2, 0x11, 12,                     // DP
                0x11, 3, 0x21, 7, 5,                   // AD
                0x11, 4, 0x41, 1, 2, 3, 4,             // SB
                0x11, 5, 0x11, 40,                     // GQ
                0x11, 6, 0x31, 0, 3, 9,                // PL
                0x11, 7, 0x37, b'.', b',', b'.',       // RNC (comma-delimited, width 3)
            ]
        );
    }

    #[test]
    fn individuals_section_expands_an_absent_sb_to_four_missing_slots() {
        // The ABSENT_SB branch is the trickiest line in write_individuals and carries a three-line
        // justification, yet neither test above reaches it: the first has sb: Some(..), the second
        // has liftover OFF so SB is not emitted at all. build_record's SB sample-value push (the
        // `if emit_liftover { ... }` block building `sb_values` in writer.rs) expands None to
        // vec![None; 4], so an absent SB must render full-width `.,.,.,.`, NOT a single `.`.
        let keys = FormatKeyIndices {
            gt: 1, dp: 2, ad: Some(3), sb: Some(4), gq: 5, pl: Some(6), rnc: 7,
        };
        let calls = vec![Call {
            gt: (Some(0), Some(0)), dp: None, gq: None, rnc: ('M', 'M'),
        }];
        let sidecar = sidecar_row_from(&[(None, None, None)]);
        let mut out = Vec::new();
        write_individuals(&mut out, &calls, &sidecar, &keys).unwrap();
        // SB is the 4th column: key index 4, then a width-4 Int8 array of missing.
        let sb_start = out.windows(2).position(|w| w == [0x11, 4]).expect("SB key not found");
        assert_eq!(
            &out[sb_start..sb_start + 7],
            &[0x11, 4, 0x41, 0x80, 0x80, 0x80, 0x80][..],
            "absent SB is four explicit missing slots at width 4, not a whole-field None"
        );
    }

    #[test]
    fn individuals_section_rejects_a_sidecar_that_is_short_of_the_calls() {
        // The invariant AD/PL/SB used to get for free by living inside `Call`. Every array column
        // here is sized from `calls.len()` but read from the sidecar, so a short row would render
        // MISSING for the samples past its end -- silently, and identically to a legitimately
        // absent field. It must be an error instead.
        let keys = FormatKeyIndices {
            gt: 1, dp: 2, ad: Some(3), sb: Some(4), gq: 5, pl: Some(6), rnc: 7,
        };
        let calls = vec![call_with_gt((Some(0), Some(1))), call_with_gt((Some(1), Some(1)))];
        let short = sidecar_row_from(&[(Some(vec![Some(7), Some(5)]), None, None)]);
        let mut out = Vec::new();
        let error = write_individuals(&mut out, &calls, &short, &keys).unwrap_err();
        assert!(
            error.to_string().contains("AD") && error.to_string().contains("2 calls"),
            "the message must name the field and both counts: {error}"
        );

        // A WHOLLY ABSENT row carries no samples at all and must still be accepted -- that is the
        // shape every non-`--liftover-fields` export produces.
        out.clear();
        write_individuals(&mut out, &calls, &absent_sidecar_row(), &keys)
            .expect("an absent sidecar is not a misalignment");
    }

    #[test]
    fn resolve_format_keys_gates_liftover_keys_and_rejects_a_missing_key() {
        let header = crate::writer::build_header("chr21", 1000, &["s0".to_string()], true, false);
        let maps = noodles::vcf::header::StringMaps::try_from(&header).unwrap();

        let on = resolve_format_keys(maps.strings(), true).unwrap();
        assert!(on.ad.is_some() && on.sb.is_some() && on.pl.is_some(), "liftover keys resolved");

        let off = resolve_format_keys(maps.strings(), false).unwrap();
        assert!(off.ad.is_none() && off.sb.is_none() && off.pl.is_none(), "liftover keys gated off");
        // GT/DP/GQ/RNC resolve either way, and to the SAME indices -- the flag must not shift them.
        assert_eq!((on.gt, on.dp, on.gq, on.rnc), (off.gt, off.dp, off.gq, off.rnc));

        // A header lacking the liftover FORMAT lines must be an error, not a silent wrong index.
        let bare = crate::writer::build_header("chr21", 1000, &["s0".to_string()], false, false);
        let bare_maps = noodles::vcf::header::StringMaps::try_from(&bare).unwrap();
        assert!(resolve_format_keys(bare_maps.strings(), true).is_err(), "AD absent -> Err");
    }

    #[test]
    fn individuals_section_omits_liftover_columns_when_off() {
        let keys = FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 };
        let calls = vec![Call {
            gt: (Some(0), Some(0)), dp: Some(12), gq: Some(40), rnc: ('.', '.'),
        }];
        let sidecar = sidecar_row_from(&[(Some(vec![Some(7), Some(5)]), None, None)]);
        let mut out = Vec::new();
        let n_fmt = write_individuals(&mut out, &calls, &sidecar, &keys).unwrap();
        assert_eq!(n_fmt, 4, "GT:DP:GQ:RNC");
        // AD is present on the Call but must NOT be emitted -- the flag governs, not the data.
        assert_eq!(out, vec![0x11, 1, 0x21, 0x02, 0x02, 0x11, 2, 0x11, 12,
                             0x11, 5, 0x11, 40, 0x11, 7, 0x37, b'.', b',', b'.']);
    }

    #[test]
    fn info_key_indices_are_1_2_3_by_build_headers_current_insertion_order() {
        // write_record takes InfoKeyIndices as a real parameter (resolved once per export by
        // Task 9's BcfEncodeState, not hardcoded here), so this is no longer a safety net -- it's
        // documentation of *why* the indices come out as 1/2/3 today: build_header adds INFO AC,
        // AF, AN (in that order) right after the contig and before any FORMAT key, and StringMaps
        // seeds "PASS" at index 0 before consuming any header record at all. Adding one FILTER or
        // INFO line to build_header would shift these, which is exactly why resolve_info_keys
        // exists instead of a hardcoded constant.
        let header = crate::writer::build_header("chr21", 1000, &["s0".to_string()], true, false);
        let maps = noodles::vcf::header::StringMaps::try_from(&header).unwrap();
        let keys = resolve_info_keys(maps.strings()).unwrap();
        assert_eq!((keys.an, keys.ac, keys.af), (3, 1, 2));
        // MONOALLELIC lands at 4, AFTER the three INFO keys -- adding the FILTER line did NOT
        // shift AC/AF/AN, because StringMaps seeds PASS at 0 and then takes the INFO records
        // before the filter. Verified, not assumed: resolve_info_keys looks it up either way.
        assert_eq!(keys.monoallelic_filter, 4);

        let header2 = crate::writer::build_header("chr1", 5, &["a".into(), "b".into()], false, false);
        let maps2 = noodles::vcf::header::StringMaps::try_from(&header2).unwrap();
        let keys2 = resolve_info_keys(maps2.strings()).unwrap();
        assert_eq!((keys2.an, keys2.ac, keys2.af), (3, 1, 2));
        assert_eq!(keys2.monoallelic_filter, 4);
    }

    /// The AF slot at an AN == 0 site must go out as BCF's §6.3.3 missing-float sentinel
    /// (0x7f800001), not as a raw NaN payload -- htslib treats only that bit pattern as absent, so
    /// a literal NaN would read back as a present-but-nonsensical frequency.
    #[test]
    fn an_zero_writes_the_bcf_missing_float_sentinel_for_af() {
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![0], af: vec![f64::NAN], an: 0, monoallelic: false, qual: Some(30),
        };
        let calls = vec![call_with_gt((None, None))];
        let keys = RecordKeyIndices {
            format: FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 },
            info: InfoKeyIndices { an: 3, ac: 1, af: 2, monoallelic_filter: 4 },
        };

        let (mut out, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut out, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();

        let sentinel = FLOAT_MISSING_BITS.to_le_bytes();
        assert!(
            out.windows(4).any(|window| window == sentinel),
            "AF must be encoded as the missing-float sentinel"
        );
        assert!(
            !out.windows(4).any(|window| {
                let bits = u32::from_le_bytes(window.try_into().unwrap());
                f32::from_bits(bits).is_nan() && bits != FLOAT_MISSING_BITS
            }),
            "no raw NaN payload may appear in the record"
        );
    }

    #[test]
    fn record_framing_prefixes_both_section_lengths() {
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: Some(30),
        };
        let calls = vec![call_with_gt((Some(0), Some(1)))];
        let keys = RecordKeyIndices {
            format: FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 },
            info: InfoKeyIndices { an: 3, ac: 1, af: 2, monoallelic_filter: 4 },
        };

        let (mut out, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut out, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();

        let l_shared = u32::from_le_bytes(out[0..4].try_into().unwrap()) as usize;
        let l_indiv = u32::from_le_bytes(out[4..8].try_into().unwrap()) as usize;
        assert_eq!(out.len(), 8 + l_shared + l_indiv, "lengths must cover the payload exactly");

        // The length check above is nearly tautological -- it holds for ANY implementation that
        // derives l_shared/l_indiv from its own buffers, including a completely wrong encoder. The
        // byte-exact prefix below is what actually pins the shared section down.
        assert_eq!(
            &out[8..38],
            &[
                0x00, 0x00, 0x00, 0x00,             // chrom = contig id 0
                0xe8, 0x03, 0x00, 0x00,             // pos = 1000, 0-based
                0x01, 0x00, 0x00, 0x00,             // rlen = REF length 1
                0x00, 0x00, 0xf0, 0x41,             // qual = 30.0f32
                0x03, 0x00,                         // n_info = 3
                0x02, 0x00,                         // n_allele = 1 ALT + REF
                0x01, 0x00, 0x00, 0x04,             // n_fmt_sample: n_sample=1, n_fmt=4 (GT:DP:GQ:RNC)
                0x07,                               // id: empty string
                0x17, b'A',                         // REF "A"
                0x17, b'T',                         // ALT "T"
                0x00,                               // filters: empty
            ][..],
            "shared-section prefix (INFO follows at byte 38)"
        );

        // INFO: AN, AC, AF in build_record's insertion order, AF narrowed to f32. Nothing above
        // this point exercises write_info_scalar_int/write_info_int_array/write_info_float_array,
        // so a swapped write order or an un-narrowed f64 AF would pass every assertion but this one.
        assert_eq!(
            &out[38..53],
            &[
                0x11, 0x03, 0x11, 0x02,             // key AN (idx 3), value AN = 2
                0x11, 0x01, 0x11, 0x01,             // key AC (idx 1), value AC = [1]
                0x11, 0x02, 0x15, 0x00, 0x00, 0x00, 0x3f, // key AF (idx 2), value AF = [0.5] as f32
            ][..],
            "INFO: AN, AC, AF in build_record's insertion order, AF narrowed to f32"
        );
    }

    #[test]
    fn qual_missing_writes_the_bcf_missing_float_sentinel_not_nan() {
        // Every other test uses qual: Some(30); a "simplification" to f32::NAN.to_le_bytes() would
        // pass all of them, since Rust's NaN and the BCF missing-float sentinel are both "not a
        // number" but not the same bit pattern.
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: None,
        };
        let calls = vec![call_with_gt((Some(0), Some(1)))];
        let keys = RecordKeyIndices {
            format: FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 },
            info: InfoKeyIndices { an: 3, ac: 1, af: 2, monoallelic_filter: 4 },
        };

        let (mut out, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut out, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();

        // shared starts at byte 8; qual is the 4th field: chrom(4) pos(4) rlen(4) -> qual at 20..24
        assert_eq!(
            &out[20..24], &[0x01, 0x00, 0x80, 0x7f][..],
            "BCF missing float, not an arbitrary NaN"
        );
    }

    #[test]
    fn shared_section_rlen_is_the_ref_length_and_n_allele_counts_ref() {
        // A deletion with a REF of 3 and a site span that does NOT equal it -- the only shape that
        // separates rlen == ref.len() from rlen == end - start. Two ALTs separate
        // n_allele == alts + 1 from n_allele == alts. A SNP fixture cannot catch either bug.
        let site = SiteMeta {
            start: 5000, end: 5010, ref_allele: b"AAT".to_vec(),
            alt_alleles: vec![b"A".to_vec(), b"AT".to_vec()],
            ac: vec![1, 1], af: vec![0.25, 0.25], an: 4, monoallelic: false, qual: Some(30),
        };
        let calls = vec![call_with_gt((Some(0), Some(1)))];
        let keys = RecordKeyIndices {
            format: FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 },
            info: InfoKeyIndices { an: 3, ac: 1, af: 2, monoallelic_filter: 4 },
        };

        let (mut out, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut out, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();

        // shared starts at byte 8: chrom(4) pos(4) rlen(4) qual(4) n_info(2) n_allele(2)
        assert_eq!(&out[16..20], &3i32.to_le_bytes(), "rlen == REF length (3), not end-start (10)");
        assert_eq!(&out[24..26], &3u16.to_le_bytes(), "n_info == 3 (AN, AC, AF)");
        assert_eq!(&out[26..28], &3u16.to_le_bytes(), "n_allele == 2 ALTs + REF");
    }

    #[test]
    fn record_framing_reuses_the_scratch_buffers() {
        // The buffers are the whole point: they must be cleared per record, never grown per record.
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"A".to_vec(), alt_alleles: vec![b"T".to_vec()],
            ac: vec![1], af: vec![0.5], an: 2, monoallelic: false, qual: Some(30),
        };
        let calls = vec![call_with_gt((Some(0), Some(1)))];
        let keys = RecordKeyIndices {
            format: FormatKeyIndices { gt: 1, dp: 2, ad: None, sb: None, gq: 5, pl: None, rnc: 7 },
            info: InfoKeyIndices { an: 3, ac: 1, af: 2, monoallelic_filter: 4 },
        };

        let (mut first, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut first, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();
        let mut second = Vec::new();
        write_record(&mut second, &mut shared, &mut indiv, 0,
            RecordData { site: &site, calls: &calls, sidecar: &absent_sidecar_row() }, &keys).unwrap();
        assert_eq!(first, second, "a reused buffer must not leak the previous record's bytes");
    }

    #[test]
    fn rnc_column_writes_two_characters_per_sample() {
        // The BCF path keeps the literal '.' RNC code (N_A) rather than mapping it to missing --
        // that mapping is VCF-text-only (see build_record's rnc_dot_as_missing).
        let calls = vec![
            Call { gt: (Some(0), Some(0)), dp: None, gq: None, rnc: ('.', '.') },
            Call { gt: (None, None), dp: None, gq: None, rnc: ('M', 'M') },
            Call { gt: (Some(0), None), dp: None, gq: None, rnc: ('.', 'L') },
        ];
        let mut out = Vec::new();
        write_rnc_column(&mut out, &calls);
        assert_eq!(
            out,
            vec![
                0x37, // String type, width 3 -- the COMMA is part of the payload
                b'.', b',', b'.',
                b'M', b',', b'M',
                b'.', b',', b'L',
            ],
            "characters are comma-delimited, so 2 chars occupy 3 bytes"
        );
    }

    /// Encode `(site, calls)` both ways and return the two byte streams.
    ///
    /// TWO CONSTRAINTS MAKE THIS HARNESS WORK -- violate either and it silently stops testing
    /// anything:
    ///
    /// 1. The reference arm MUST build its own `bcf::io::Writer` and call `write_variant_record`
    ///    with a `build_record` result. It must NOT call `write_bcf_indexed`. That function is the
    ///    only BCF entry point in the crate, and Task 9 rewires it to the direct encoder -- so
    ///    routing arm A through it would make both arms the SAME code from Task 9 onward and every
    ///    case in the matrix would pass vacuously, forever, including at Task 9 Step 4.
    ///
    /// 2. Use `bcf::io::Writer::from(Vec::new())`, NOT `bcf::io::Writer::new(..)`. `new` wraps the
    ///    sink in BGZF; one differing byte then relocates every subsequent deflate byte and the
    ///    first-difference offset becomes meaningless. `from` writes raw uncompressed BCF, so a
    ///    mismatch points straight at the offending field.
    ///
    /// `write_variant_header` both emits the header bytes and populates the writer's internal
    /// string maps, so it must be called before any record on BOTH arms.
    fn encode_both_ways(
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
        emit_liftover: bool,
    ) -> Result<(Vec<u8>, Vec<u8>)> {
        use noodles::bcf;
        use noodles::vcf::variant::io::Write as _;

        let names: Vec<String> = (0..calls.len()).map(|i| format!("s{i}")).collect();
        let header = crate::writer::build_header("chr21", 1_000_000, &names, emit_liftover, false);

        // Arm A: the RecordBuf path, reached directly -- deliberately NOT via write_bcf_indexed.
        let mut reference = bcf::io::Writer::from(Vec::new());
        reference.write_variant_header(&header)?;
        let record = crate::writer::build_record(
            "chr21", site, calls.to_vec(), sidecar, false, emit_liftover,
        )?;
        reference.write_variant_record(&header, &record)?;

        // Arm B: the direct encoder, framed by the same header bytes.
        let mut direct = bcf::io::Writer::from(Vec::new());
        direct.write_variant_header(&header)?;
        let string_maps = noodles::vcf::header::StringMaps::try_from(&header)?;
        let keys = RecordKeyIndices {
            format: resolve_format_keys(string_maps.strings(), emit_liftover)?,
            info: resolve_info_keys(string_maps.strings())?,
        };
        let contig_id = string_maps
            .contigs()
            .get_index_of("chr21")
            .ok_or_else(|| anyhow::anyhow!("chr21 missing from the contig string map"))?;
        let (mut out, mut shared, mut indiv) = (Vec::new(), Vec::new(), Vec::new());
        write_record(&mut out, &mut shared, &mut indiv, contig_id,
            RecordData { site, calls, sidecar }, &keys)?;
        std::io::Write::write_all(direct.get_mut(), &out)?;

        Ok((reference.into_inner(), direct.into_inner()))
    }

    fn assert_encoders_agree(
        site: &SiteMeta,
        fixture: &crate::encoder_fixtures::CallFixture,
        emit_liftover: bool,
        label: &str,
    ) {
        let (reference, direct) =
            encode_both_ways(site, &fixture.calls, &fixture.sidecar(), emit_liftover).unwrap();
        if reference != direct {
            let at = reference
                .iter()
                .zip(&direct)
                .position(|(a, b)| a != b)
                .unwrap_or_else(|| reference.len().min(direct.len()));
            panic!(
                "direct encoder diverged from RecordBuf on {label} (liftover={emit_liftover})\n\
                 first difference at byte {at}\n\
                 reference len {} vs direct len {}\n\
                 reference[{at}..]: {:02x?}\n\
                 direct   [{at}..]: {:02x?}",
                reference.len(),
                direct.len(),
                &reference[at..reference.len().min(at + 24)],
                &direct[at..direct.len().min(at + 24)],
            );
        }
    }

    // CEILING ON THIS MATRIX: no fixture may carry an allele index >= 63. The reference arm goes
    // through build_record -> noodles, which computes (i+1)<<1 in i8 and then u8::try_from's it, so
    // it ERRORS from index 63 up. The direct encoder deliberately succeeds there instead (approved
    // divergence, see encode_allele), which means arm A cannot produce bytes to compare against and
    // a >=63-allele fixture would fail in the reference, not the code under test. The largest
    // fixture below is 16 ALTs; the default --max-alleles-per-site is 32 and the measured maximum
    // on the 80k chr21 store is 31 ALTs, so this ceiling costs no realistic coverage.
    #[test]
    fn direct_encoder_matches_recordbuf_across_the_fixture_matrix() {
        for emit_liftover in [false, true] {
            assert_encoders_agree(&biallelic_site(), &typical_calls(), emit_liftover, "biallelic");
            assert_encoders_agree(&multiallelic_site(3), &calls_for_alts(3), emit_liftover, "3 alts");
            assert_encoders_agree(&multiallelic_site(10), &calls_for_alts(10), emit_liftover, "10 alts");
            // PL width crosses the 15-value type-descriptor overflow at 5 alleles (G = 15).
            assert_encoders_agree(&multiallelic_site(4), &calls_for_alts(4), emit_liftover, "PL width 15");
            assert_encoders_agree(&biallelic_site(), &all_no_call_calls(), emit_liftover, "all no-call");
            assert_encoders_agree(&biallelic_site(), &all_ad_missing_calls(), emit_liftover, "all-AD-missing");
            assert_encoders_agree(&biallelic_site(), &all_pl_missing_calls(), emit_liftover, "all-PL-missing");
            // MIXED is a distinct shape from all-missing, and the more dangerous one: with any
            // present row, widen_all_missing_int_array_column does NOT fire, so the reference emits
            // "one missing then end-of-vector padding" for the absent rows (samples/values.rs
            // whole-row-None arm). This is the historically-failing chr19:71319 shape already
            // regression-tested by writer.rs's `bcf_mono_noobs_ad_and_pl_whole_missing_roundtrips`.
            assert_encoders_agree(&biallelic_site(), &mixed_ad_missing_calls(), emit_liftover, "mixed-AD-missing");
            assert_encoders_agree(&biallelic_site(), &mixed_pl_missing_calls(), emit_liftover, "mixed-PL-missing");
            // 15+ ALTs pushes the AC/AF INFO arrays past the type-descriptor length nibble, so the
            // SHARED section exercises the >=15 overflow that Task 1 only covers for FORMAT.
            assert_encoders_agree(&multiallelic_site(16), &calls_for_alts(16), emit_liftover, "INFO array overflow");
            assert_encoders_agree(&biallelic_site(), &half_call_calls(), emit_liftover, "half-calls");
            assert_encoders_agree(&biallelic_site(), &int16_width_calls(), emit_liftover, "DP > i8::MAX");
            assert_encoders_agree(&biallelic_site(), &int32_width_calls(), emit_liftover, "PL > i16::MAX");
            assert_encoders_agree(&biallelic_site(), &negative_one_calls(), emit_liftover, "-1 values");
            assert_encoders_agree(&monoallelic_site(), &no_observation_calls(), emit_liftover, "monoallelic");
            assert_encoders_agree(&legacy_site_without_qual(), &typical_calls(), emit_liftover, "QUAL None");
            assert_encoders_agree(&biallelic_site(), &mixed_rnc_calls(), emit_liftover, "RNC codes");
            assert_encoders_agree(&biallelic_site(), &sb_absent_calls(), emit_liftover, "SB absent");
        }
    }
}
