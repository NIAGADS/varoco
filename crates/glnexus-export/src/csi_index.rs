//! CSI bin offsets as htslib computes them, written as given.
//!
//! Readers skip every chunk ending before the loffset of the bin a query starts in (or of a left sibling or ancestor
//! when that bin is absent), so it must not pass records filed in the bin's children; noodles' `Indexer` ignores them.

use anyhow::{ensure, Context, Result};
use noodles::bgzf::{self, VirtualPosition};
use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::BinnedIndex, Bin, Metadata};
use noodles::csi::binning_index::index::{Header, ReferenceSequence};
use noodles::csi::binning_index::ReferenceSequence as _;
use noodles::csi::{self, BinningIndex};
use std::io::{Read, Write};
use std::ops::Range;
use crate::s3_join::BGZF_EOF;

const BLOCK_MAGIC: [u8; 4] = [0x1f, 0x8b, 0x08, 0x04];
const BLOCK_EXTRA: [u8; 6] = [0x06, 0x00, b'B', b'C', 0x02, 0x00];
pub(crate) const MAX_BLOCK_BYTES: u64 = 65_536;

/// htslib's linear index: per `1 << min_shift` window, the first record in file order that overlaps it.
pub(crate) struct LinearIndex {
    min_shift: u8,
    depth: u8,
    windows: Vec<Option<VirtualPosition>>,
}

impl LinearIndex {
    pub(crate) fn new(min_shift: u8, depth: u8) -> Self {
        Self { min_shift, depth, windows: Vec::new() }
    }

    /// `[start, end)` is 0-based and end-exclusive.
    pub(crate) fn add(&mut self, start: u64, end: u64, offset: VirtualPosition) -> Result<()> {
        ensure!(start < end, "a record spans [{start}, {end}), which is empty");
        let reach = 1u64 << (u32::from(self.min_shift) + 3 * u32::from(self.depth));
        ensure!(end <= reach, "a record ends at {end}, past the {reach} bases a CSI of depth {} covers", self.depth);
        let first = usize::try_from(start >> self.min_shift)?;
        let last = usize::try_from((end - 1) >> self.min_shift)?;
        if self.windows.len() <= last {
            self.windows.resize(last + 1, None);
        }
        for window in &mut self.windows[first..=last] {
            *window = Some(window.map_or(offset, |current| current.min(offset)));
        }
        Ok(())
    }

    /// A leaf's records all lie in its one window, so its first chunk starts that window's first leaf record.
    fn add_leaf(&mut self, bin: usize, first_chunk: Chunk) -> Result<()> {
        let window = first_window(bin, self.depth).context("a leaf bin past the deepest level")? as u64;
        let start = window << self.min_shift;
        self.add(start, start + 1, first_chunk.start())
    }

    /// htslib's `update_loff`: an empty window takes the previous window's offset, or the first record's before any.
    fn bin_offsets(&self, bins: impl IntoIterator<Item = usize>, first_record: VirtualPosition) -> BinnedIndex {
        let mut filled = Vec::with_capacity(self.windows.len());
        let mut previous = first_record;
        for window in &self.windows {
            previous = window.unwrap_or(previous);
            filled.push(previous);
        }
        bins.into_iter()
            .map(|bin| (bin, first_window(bin, self.depth).and_then(|window| filled.get(window)).copied().unwrap_or_default()))
            .collect()
    }
}

fn level_first_id(level: u32) -> usize {
    ((1usize << (3 * level)) - 1) / 7
}

/// `None` past the leaves: the metadata pseudo-bin.
fn first_window(bin: usize, depth: u8) -> Option<usize> {
    let depth = u32::from(depth);
    (0..=depth).find(|&level| bin < level_first_id(level + 1)).map(|level| (bin - level_first_id(level)) << (3 * (depth - level)))
}

fn is_leaf(bin: usize, depth: u8) -> bool {
    (level_first_id(u32::from(depth))..level_first_id(u32::from(depth) + 1)).contains(&bin)
}

pub(crate) fn with_linear_offsets(index: &csi::Index, linear: &[LinearIndex]) -> Result<csi::Index> {
    let mut reference_sequences = Vec::with_capacity(index.reference_sequences().len());
    for (id, reference) in index.reference_sequences().iter().enumerate() {
        let first_record = reference.metadata().map(Metadata::start_position).unwrap_or_default();
        let offsets = match linear.get(id) {
            Some(linear) => linear.bin_offsets(reference.bins().keys().copied(), first_record),
            None => {
                ensure!(reference.bins().is_empty(), "reference sequence {id} has bins but no linear index");
                BinnedIndex::default()
            }
        };
        reference_sequences.push(ReferenceSequence::new(reference.bins().clone(), offsets, reference.metadata().cloned()));
    }
    let mut builder = csi::Index::builder()
        .set_min_shift(index.min_shift())
        .set_depth(index.depth())
        .set_reference_sequences(reference_sequences);
    if let Some(header) = index.header() {
        builder = builder.set_header(header.clone());
    }
    if let Some(count) = index.unplaced_unmapped_record_count() {
        builder = builder.set_unplaced_unmapped_record_count(count);
    }
    Ok(builder.build())
}

/// A record filed above the leaves may reach any window of its bin, so only `straddlers`, read from the data, place it.
pub(crate) fn linear_indexes(index: &csi::Index, straddlers: &[RecordSpan]) -> Result<Vec<LinearIndex>> {
    let mut linear: Vec<LinearIndex> = index
        .reference_sequences()
        .iter()
        .map(|_| LinearIndex::new(index.min_shift(), index.depth()))
        .collect();
    for (reference, target) in index.reference_sequences().iter().zip(linear.iter_mut()) {
        for (&bin, contents) in reference.bins() {
            if let (true, Some(first_chunk)) = (is_leaf(bin, index.depth()), contents.chunks().first()) {
                target.add_leaf(bin, *first_chunk)?;
            }
        }
    }
    for straddler in straddlers {
        let target = linear.get_mut(straddler.reference).context("a straddling record on a reference sequence the index lacks")?;
        target.add(straddler.start, straddler.end, straddler.offset)?;
    }
    Ok(linear)
}

/// Writes loffsets as stored; noodles' writer lowers each to its ancestors' minimum, sending queries far back.
pub(crate) fn encode(index: &csi::Index) -> Result<Vec<u8>> {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"CSI\x01");
    put_i32(&mut raw, i32::from(index.min_shift()));
    put_i32(&mut raw, i32::from(index.depth()));
    let aux = match index.header() {
        Some(header) => encode_aux(header)?,
        None => Vec::new(),
    };
    put_i32(&mut raw, i32::try_from(aux.len())?);
    raw.extend_from_slice(&aux);
    put_i32(&mut raw, i32::try_from(index.reference_sequences().len())?);
    for reference in index.reference_sequences() {
        let metadata = reference.metadata();
        put_i32(&mut raw, i32::try_from(reference.bins().len() + usize::from(metadata.is_some()))?);
        for (&id, bin) in reference.bins() {
            let offset = reference.index().get(&id).copied().with_context(|| format!("bin {id} has no loffset"))?;
            put_u32(&mut raw, u32::try_from(id)?);
            put_u64(&mut raw, u64::from(offset));
            put_i32(&mut raw, i32::try_from(bin.chunks().len())?);
            for chunk in bin.chunks() {
                put_u64(&mut raw, u64::from(chunk.start()));
                put_u64(&mut raw, u64::from(chunk.end()));
            }
        }
        if let Some(metadata) = metadata {
            put_u32(&mut raw, u32::try_from(Bin::metadata_id(index.depth()))?);
            put_u64(&mut raw, 0);
            put_i32(&mut raw, 2);
            put_u64(&mut raw, u64::from(metadata.start_position()));
            put_u64(&mut raw, u64::from(metadata.end_position()));
            put_u64(&mut raw, metadata.mapped_record_count());
            put_u64(&mut raw, metadata.unmapped_record_count());
        }
    }
    if let Some(count) = index.unplaced_unmapped_record_count() {
        put_u64(&mut raw, count);
    }
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(&raw).context("compressing the index")?;
    writer.finish().context("finishing the index")
}

pub(crate) fn write(path: &std::path::Path, index: &csi::Index) -> Result<()> {
    std::fs::write(path, encode(index)?).with_context(|| format!("writing {}", path.display()))
}

/// Laid out as noodles' writer lays it out.
fn encode_aux(header: &Header) -> Result<Vec<u8>> {
    let column = |index: usize| -> Result<i32> { Ok(i32::try_from(index.checked_add(1).context("column overflow")?)?) };
    let mut aux = Vec::new();
    put_i32(&mut aux, i32::from(header.format()));
    put_i32(&mut aux, column(header.reference_sequence_name_index())?);
    put_i32(&mut aux, column(header.start_position_index())?);
    put_i32(&mut aux, header.end_position_index().map_or(Ok(0), column)?);
    put_i32(&mut aux, i32::from(header.line_comment_prefix()));
    put_i32(&mut aux, i32::try_from(header.line_skip_count())?);
    let names = header.reference_sequence_names();
    ensure!(names.iter().all(|name| !name.contains(&0)), "a reference sequence name holds a NUL byte");
    put_i32(&mut aux, i32::try_from(names.iter().map(|name| name.len() + 1).sum::<usize>())?);
    for name in names {
        aux.extend_from_slice(name);
        aux.push(0);
    }
    Ok(aux)
}

fn put_i32(out: &mut Vec<u8>, value: i32) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn put_u32(out: &mut Vec<u8>, value: u32) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn put_u64(out: &mut Vec<u8>, value: u64) {
    out.extend_from_slice(&value.to_le_bytes());
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RecordFormat {
    Bcf,
    Vcf,
}

/// A record filed above the leaves; `[start, end)` is 0-based and end-exclusive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RecordSpan {
    pub(crate) reference: usize,
    pub(crate) offset: VirtualPosition,
    pub(crate) start: u64,
    pub(crate) end: u64,
}

/// `(reference sequence, chunk)` of the bins above the leaves, whose records only the data can place in windows.
pub(crate) fn straddling_chunks(index: &csi::Index) -> Vec<(usize, Chunk)> {
    let mut chunks = Vec::new();
    for (reference_id, reference) in index.reference_sequences().iter().enumerate() {
        for (&bin, contents) in reference.bins() {
            if first_window(bin, index.depth()).is_some() && !is_leaf(bin, index.depth()) {
                chunks.extend(contents.chunks().iter().map(|chunk| (reference_id, *chunk)));
            }
        }
    }
    chunks
}

/// Through the block the chunk's end points into.
pub(crate) fn chunk_byte_range(chunk: Chunk) -> Range<u64> {
    let end = chunk.end();
    let tail = if end.uncompressed() > 0 { MAX_BLOCK_BYTES } else { 0 };
    chunk.start().compressed()..end.compressed() + tail
}

/// From the BGZF `BC` subfield.
pub(crate) fn block_length(bytes: &[u8]) -> Option<usize> {
    if bytes.get(..4)? != BLOCK_MAGIC || bytes.get(10..16)? != BLOCK_EXTRA {
        return None;
    }
    let size = u16::from_le_bytes([*bytes.get(16)?, *bytes.get(17)?]);
    Some(usize::from(size) + 1)
}

/// Appends the text of whole BGZF blocks to `text`. Until noodles-bgzf 0.52 (zaeleus/noodles#435), a reader whose input
/// ends without an EOF block gives its last block again to every read of 64 KiB or more, so one is chained on.
pub(crate) fn inflate_blocks(blocks: &[u8], text: &mut Vec<u8>) -> std::io::Result<()> {
    bgzf::io::Reader::new(blocks.chain(&BGZF_EOF[..])).read_to_end(text)?;
    Ok(())
}

/// `bytes` start at `chunk.start().compressed()` and reach at least the end of [`chunk_byte_range`].
pub(crate) fn chunk_record_spans(bytes: &[u8], chunk: Chunk, reference: usize, format: RecordFormat) -> Result<Vec<RecordSpan>> {
    let base = chunk.start().compressed();
    let end = chunk.end();
    // (address, start in `text`) of each decompressed block.
    let mut blocks: Vec<(u64, usize)> = Vec::new();
    let mut text = Vec::new();
    let mut position = 0usize;
    let mut end_in_text = None;
    while end_in_text.is_none() {
        let address = base + position as u64;
        if address == end.compressed() && end.uncompressed() == 0 {
            end_in_text = Some(text.len());
            break;
        }
        ensure!(address <= end.compressed(), "the chunk ending at {end:?} does not end on a block at or after {address}");
        let length = bytes
            .get(position..)
            .and_then(block_length)
            .with_context(|| format!("no whole BGZF block at byte {address}, inside the chunk ending at {end:?}"))?;
        let block = bytes.get(position..position + length).with_context(|| format!("the BGZF block at byte {address} is cut short"))?;
        blocks.push((address, text.len()));
        inflate_blocks(block, &mut text).with_context(|| format!("decompressing the BGZF block at byte {address}"))?;
        if address == end.compressed() {
            end_in_text = Some(blocks.last().map_or(0, |&(_, start)| start) + usize::from(end.uncompressed()));
        }
        position += length;
    }
    let end_in_text = end_in_text.context("the chunk end was never reached")?;
    ensure!(end_in_text <= text.len(), "the chunk ends past its last block");

    let mut spans = Vec::new();
    let mut cursor = usize::from(chunk.start().uncompressed());
    while cursor < end_in_text {
        let offset = if spans.is_empty() {
            chunk.start()
        } else {
            let &(address, block_start) = blocks
                .iter()
                .rev()
                .find(|&&(_, block_start)| block_start <= cursor)
                .context("a record before the chunk's first block")?;
            VirtualPosition::new(address, u16::try_from(cursor - block_start)?).context("a record past a block's 64 KiB")?
        };
        let rest = &text[cursor..end_in_text];
        let (start, stop, length) = match format {
            RecordFormat::Bcf => bcf_record_span(rest),
            RecordFormat::Vcf => vcf_record_span(rest),
        }
        .with_context(|| format!("decoding the record at {offset:?}"))?;
        spans.push(RecordSpan { reference, offset, start, end: stop });
        cursor += length;
    }
    ensure!(cursor == end_in_text, "the records in the chunk ending at {end:?} run past it");
    Ok(spans)
}

/// `(start, end, length)` from the fixed fields POS and rlen, as htslib reads them.
fn bcf_record_span(bytes: &[u8]) -> Result<(u64, u64, usize)> {
    let field = |offset: usize| -> Result<[u8; 4]> {
        bytes.get(offset..offset + 4).and_then(|slice| slice.try_into().ok()).context("a BCF record cut short")
    };
    let shared = u32::from_le_bytes(field(0)?) as usize;
    let individual = u32::from_le_bytes(field(4)?) as usize;
    let start = u64::try_from(i32::from_le_bytes(field(12)?)).context("a negative POS")?;
    let length = u64::try_from(i32::from_le_bytes(field(16)?)).context("a negative rlen")?;
    ensure!(length > 0, "a BCF record with rlen 0");
    let record_length = 8 + shared + individual;
    ensure!(record_length <= bytes.len(), "a BCF record of {record_length} bytes runs past its chunk");
    Ok((start, start + length, record_length))
}

/// `(start, end, length)`; our exports carry no INFO/END, so REF gives the span.
fn vcf_record_span(bytes: &[u8]) -> Result<(u64, u64, usize)> {
    let newline = bytes.iter().position(|&byte| byte == b'\n').context("a VCF line without its newline")?;
    let mut fields = bytes[..newline].splitn(5, |&byte| byte == b'\t');
    let (_chrom, position, _id, reference) = (fields.next(), fields.next(), fields.next(), fields.next());
    let position: u64 = position
        .and_then(|text| std::str::from_utf8(text).ok())
        .and_then(|text| text.parse().ok())
        .context("a VCF line without a numeric POS")?;
    let reference = reference.filter(|reference| !reference.is_empty()).context("a VCF line without REF")?;
    let start = position.checked_sub(1).context("POS 0")?;
    Ok((start, start + reference.len() as u64, newline + 1))
}

#[cfg(test)]
pub(crate) mod tests {
    use crate::tests::write_multiblock_store_with_references;
    use crate::{export, ExportFormat, ExportOptions, StoreDir};
    use glnexus_gds::Codec;
    use super::{Chunk, RecordFormat, RecordSpan};
    use noodles::bgzf::{self, VirtualPosition};
    use noodles::csi::{self, BinningIndex};
    use noodles::{bcf, vcf};
    use std::collections::{BTreeMap, BTreeSet};
    use std::io::{Cursor, Write};
    use std::path::{Path, PathBuf};

    pub(crate) const FORMATS: [ExportFormat; 2] = [ExportFormat::Bcf, ExportFormat::Vcf];

    /// 0-based starts and REFs. The deletions at 65,530 and 65,532 straddle the 16 kb edge at 65,536, so the CSI files
    /// them together in the 128 kb bin 585, above the leaves holding 40,000-60,000, and the second runs on into the
    /// window at 81,920; the one at 131,070 straddles 131,072 into the 1 Mb bin 73.
    pub(crate) fn straddling_sites() -> Vec<(u64, Vec<u8>)> {
        vec![
            (40_000, b"A".to_vec()),
            (50_000, b"A".to_vec()),
            (60_000, b"A".to_vec()),
            (65_530, b"A".repeat(10)),
            (65_532, b"A".repeat(20_000)),
            (70_000, b"A".to_vec()),
            (90_000, b"A".to_vec()),
            (131_070, b"A".repeat(5)),
            (140_000, b"A".to_vec()),
        ]
    }

    pub(crate) fn write_straddling_store(dir: &Path) {
        let sites = straddling_sites();
        let borrowed: Vec<(u64, &[u8])> = sites.iter().map(|(start, reference)| (*start, reference.as_slice())).collect();
        write_multiblock_store_with_references(dir, &[64, 64], &borrowed, |site, global| ((site * 131 + global * 7) % 500) as u16);
    }

    /// 1-based inclusive regions: one starting at each 16 kb window edge, the leading region whose first leaf is empty,
    /// and one starting in the window the long deletion reaches only by straddling.
    pub(crate) fn straddling_regions() -> Vec<(u64, u64)> {
        let mut regions: Vec<(u64, u64)> = (0..10u64).flat_map(|window| {
            let edge = window * 16_384 + 1;
            [(edge, edge), (edge, edge + 16_383), (edge, 200_000)]
        }).collect();
        regions.extend([(1, 70_001), (81_921, 90_001), (65_540, 65_541), (131_075, 131_075)]);
        regions
    }

    /// The 1-based POS of every site overlapping `[low, high]`.
    pub(crate) fn overlapping_positions(low: u64, high: u64) -> Vec<u64> {
        straddling_sites()
            .iter()
            .filter(|(start, reference)| *start < high && start + reference.len() as u64 >= low)
            .map(|(start, _)| start + 1)
            .collect()
    }

    pub(crate) fn extension(format: ExportFormat) -> &'static str {
        if matches!(format, ExportFormat::Bcf) { "bcf" } else { "vcf.gz" }
    }

    pub(crate) fn read_index(bytes: &[u8]) -> csi::Index {
        csi::io::Reader::new(bytes).read_index().expect("csi")
    }

    pub(crate) fn noodles_positions(format: ExportFormat, data: &[u8], index: &csi::Index, low: u64, high: u64) -> Vec<u64> {
        let region: noodles::core::Region = format!("chr22:{low}-{high}").parse().expect("region");
        let start = |position: Option<std::io::Result<noodles::core::Position>>| {
            usize::from(position.expect("a start").expect("a valid start")) as u64
        };
        let cursor = Cursor::new(data.to_vec());
        if matches!(format, ExportFormat::Bcf) {
            let mut reader = bcf::io::IndexedReader::new(cursor, index.clone());
            let header = reader.read_header().expect("header");
            let query = reader.query(&header, &region).expect("query");
            query.records().map(|record| start(record.expect("record").variant_start())).collect()
        } else {
            let mut reader = vcf::io::IndexedReader::new(cursor, index.clone());
            let header = reader.read_header().expect("header");
            let query = reader.query(&header, &region).expect("query");
            query.records().map(|record| start(record.expect("record").variant_start())).collect()
        }
    }

    pub(crate) fn bcftools_available() -> bool {
        std::process::Command::new("bcftools").arg("--version").output().is_ok_and(|output| output.status.success())
    }

    pub(crate) fn bcftools_positions(path: &Path, low: u64, high: u64) -> Vec<u64> {
        let output = std::process::Command::new("bcftools")
            .args(["query", "-f", "%POS\n", "--regions-overlap", "1", "-r", &format!("chr22:{low}-{high}")])
            .arg(path)
            .output()
            .expect("bcftools");
        assert!(output.status.success(), "{}: {}", path.display(), String::from_utf8_lossy(&output.stderr));
        String::from_utf8_lossy(&output.stdout).lines().map(|line| line.parse().expect("POS")).collect()
    }

    /// `bcftools index -c` of a copy of `data`, so the two indexes describe the same bytes.
    pub(crate) fn htslib_index(dir: &Path, name: &str, data: &[u8]) -> csi::Index {
        let path = dir.join(name);
        std::fs::write(&path, data).expect("copy");
        let output = std::process::Command::new("bcftools").args(["index", "-c", "-f"]).arg(&path).output().expect("bcftools");
        assert!(output.status.success(), "bcftools index: {}", String::from_utf8_lossy(&output.stderr));
        let mut index_path = path.into_os_string();
        index_path.push(".csi");
        read_index(&std::fs::read(PathBuf::from(index_path)).expect("htslib index"))
    }

    /// Each bin's loffset keyed by the 16 kb window its range starts at; htslib gives every bin starting at a window that
    /// window's linear-index entry, so bins of either geometry that share a window must agree.
    pub(crate) fn offsets_by_first_window(index: &csi::Index) -> BTreeMap<u64, BTreeSet<VirtualPosition>> {
        let depth = u32::from(index.depth());
        let mut by_window: BTreeMap<u64, BTreeSet<VirtualPosition>> = BTreeMap::new();
        for reference in index.reference_sequences() {
            for (&bin, &offset) in reference.index() {
                let mut level_first = 0u64;
                for level in 0..=depth {
                    let count = 1u64 << (3 * level);
                    if (bin as u64) < level_first + count {
                        let window = (bin as u64 - level_first) << (3 * (depth - level));
                        by_window.entry(window).or_default().insert(offset);
                        break;
                    }
                    level_first += count;
                }
            }
        }
        by_window
    }

    pub(crate) fn assert_offsets_match_htslib(label: &str, ours: &csi::Index, htslib: &csi::Index) {
        let (ours, htslib) = (offsets_by_first_window(ours), offsets_by_first_window(htslib));
        let shared: Vec<u64> = ours.keys().filter(|window| htslib.contains_key(window)).copied().collect();
        assert!(!shared.is_empty(), "{label}: no window has a bin in both indexes");
        for window in shared {
            assert_eq!(ours[&window], htslib[&window], "{label}: bins starting at window {window}");
        }
    }

    fn export_whole(format: ExportFormat, store: &Path, out_dir: &Path) -> (Vec<u8>, Vec<u8>) {
        let output = out_dir.join(format!("whole.{}", extension(format)));
        let store = StoreDir::local(store);
        let options = ExportOptions {
            store: &store, format, contig: "chr22", output: &output, fai: None,
            compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1,
            mem_gbytes: None, compress_threads: Some(0), qc: None, shard_output: false,
        };
        export(options, None, None).expect("export");
        let mut index_path = output.clone().into_os_string();
        index_path.push(".csi");
        (std::fs::read(&output).expect("data"), std::fs::read(PathBuf::from(index_path)).expect("index"))
    }

    fn position(compressed: u64) -> VirtualPosition {
        VirtualPosition::new(compressed, 0).expect("virtual position")
    }

    /// A record of about ten BGZF blocks; one of 82k samples fills dozens. Samples vary so that no two blocks are equal.
    fn long_record(format: RecordFormat, start: u64, reference_length: usize) -> Vec<u8> {
        let samples: String = (0..80_000u64).map(|sample| format!("\t0/{}:{}", sample % 2, (sample * 7 + start) % 509)).collect();
        match format {
            RecordFormat::Vcf => {
                format!("chr22\t{}\t.\t{}\tC\t.\t.\t.\tGT:DP{samples}\n", start + 1, "A".repeat(reference_length)).into_bytes()
            }
            RecordFormat::Bcf => {
                let mut record = Vec::new();
                for field in [12, samples.len() as i32, 0, start as i32, reference_length as i32] {
                    record.extend_from_slice(&field.to_le_bytes());
                }
                record.extend_from_slice(samples.as_bytes());
                record
            }
        }
    }

    #[test]
    fn record_spans_are_exact_when_records_fill_many_blocks() {
        for format in [RecordFormat::Bcf, RecordFormat::Vcf] {
            let mut writer = bgzf::io::Writer::new(Vec::new());
            let mut expected = Vec::new();
            for (start, length) in [(65_530, 10), (65_532, 20_000), (131_070, 5)] {
                expected.push(RecordSpan { reference: 0, offset: writer.virtual_position(), start, end: start + length as u64 });
                writer.write_all(&long_record(format, start, length)).expect("record");
            }
            writer.flush().expect("last block");
            let data_end = writer.virtual_position();
            let data = writer.finish().expect("bgzf");
            assert!(expected[1].offset.compressed() > 0 && expected[2].offset.uncompressed() > 0, "{format:?}: a chunk ends in a block");

            for (chunk_end, records) in [(expected[1].offset, 1), (expected[2].offset, 2), (data_end, 3)] {
                let chunk = Chunk::new(expected[0].offset, chunk_end);
                let range = super::chunk_byte_range(chunk);
                let bytes = &data[range.start as usize..data.len().min(range.end as usize)];
                let spans = super::chunk_record_spans(bytes, chunk, 0, format).unwrap_or_else(|error| panic!("{format:?}, {records}: {error:#}"));
                assert_eq!(spans, expected[..records], "{format:?}: a chunk of {records} records");
            }
        }
    }

    #[test]
    fn empty_windows_take_the_first_record_before_any_record_and_the_previous_window_after() {
        let mut linear = super::LinearIndex::new(14, 5);
        linear.add(32_773, 32_774, position(10)).expect("window 2");
        linear.add(65_530, 65_540, position(20)).expect("windows 3 and 4");
        linear.add(70_000, 70_001, position(30)).expect("window 4");
        linear.add(114_688, 114_689, position(40)).expect("window 7");
        let leaf = |window: usize| 4_681 + window;
        let offsets = linear.bin_offsets([leaf(0), leaf(3), leaf(4), leaf(5), leaf(7), 585, 586, 73], position(10));
        assert_eq!(offsets[&leaf(0)], position(10), "before the first record: the first record");
        assert_eq!(offsets[&leaf(3)], position(20), "the straddler is the first record reaching window 3");
        assert_eq!(offsets[&leaf(4)], position(20), "and window 4, ahead of the record filed there");
        assert_eq!(offsets[&leaf(5)], position(20), "an empty window after a record: the previous window's");
        assert_eq!(offsets[&leaf(7)], position(40));
        assert_eq!(offsets[&585], position(10), "a big bin: the window its range starts at");
        assert_eq!(offsets[&586], position(0), "a bin past the last window: 0, as htslib");
        assert_eq!(offsets[&73], position(10));
    }

    #[test]
    fn the_encoder_writes_what_noodles_writes_once_its_offsets_are_final() {
        use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::BinnedIndex};
        use noodles::csi::binning_index::Indexer;
        let names = std::iter::once(b"chr22".to_vec().into()).collect();
        let header = csi::binning_index::index::Header::builder().set_reference_sequence_names(names).build();
        let mut indexer = Indexer::<BinnedIndex>::new(14, 5).set_header(header);
        for (start, end, chunk_start, chunk_end) in [(40_001, 40_001, 10, 20), (65_531, 65_540, 20, 30), (131_071, 131_075, 30, 40)] {
            let (start, end) = (noodles::core::Position::try_from(start).expect("start"), noodles::core::Position::try_from(end).expect("end"));
            indexer.add_record(Some((0, start, end, true)), Chunk::new(position(chunk_start), position(chunk_end))).expect("record");
        }
        let mut writer = csi::io::Writer::new(Vec::new());
        writer.write_index(&indexer.build(1)).expect("noodles write");
        let noodles_bytes = writer.into_inner().finish().expect("finish");
        assert_eq!(super::encode(&read_index(&noodles_bytes)).expect("encode"), noodles_bytes);
    }

    #[test]
    fn region_queries_find_records_filed_below_a_straddling_deletion() {
        let (store, out_dir) = (tempfile::tempdir().expect("tempdir"), tempfile::tempdir().expect("tempdir"));
        write_straddling_store(store.path());
        for format in FORMATS {
            let (data, index) = export_whole(format, store.path(), out_dir.path());
            let index = read_index(&index);
            for (low, high) in straddling_regions() {
                assert_eq!(
                    noodles_positions(format, &data, &index, low, high),
                    overlapping_positions(low, high),
                    "{format:?}: chr22:{low}-{high}"
                );
            }
        }
    }

    #[test]
    fn bin_offsets_equal_htslibs_index_of_the_same_bytes() {
        if !bcftools_available() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let (store, out_dir) = (tempfile::tempdir().expect("tempdir"), tempfile::tempdir().expect("tempdir"));
        write_straddling_store(store.path());
        for format in FORMATS {
            let (data, index) = export_whole(format, store.path(), out_dir.path());
            let path = out_dir.path().join(format!("whole.{}", extension(format)));
            for (low, high) in straddling_regions() {
                assert_eq!(bcftools_positions(&path, low, high), overlapping_positions(low, high), "{format:?}: chr22:{low}-{high}");
            }
            let htslib = htslib_index(out_dir.path(), &format!("copy.{}", extension(format)), &data);
            assert_offsets_match_htslib(&format!("{format:?}"), &read_index(&index), &htslib);
        }
    }
}
