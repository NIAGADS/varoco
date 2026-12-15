//! `varoco-export --join-shards`: `--shard-id` BCF/VCF exports already in S3 become one object by
//! server-side copy, so a multi-TB chromosome never passes through the joining host.

use anyhow::{bail, ensure, Context, Result};
use bytes::Bytes;
use noodles::bgzf::{self, VirtualPosition};
use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::BinnedIndex, Bin, Metadata};
use noodles::csi::binning_index::index::ReferenceSequence;
use noodles::csi::binning_index::ReferenceSequence as _;
use noodles::csi::{self, BinningIndex};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Read;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;
use rayon::prelude::*;
use crate::csi_index::{self, block_length, RecordFormat, RecordSpan, MAX_BLOCK_BYTES};
use varoco_s3::{
    ObjectMetadata, ObjectRef, ObjectStore, OpenUploads, PartAssembler, PartLimits, PartSpec, PartUploader, PendingUpload, GIB,
};

pub struct JoinOptions {
    pub keep_shards: bool,
    pub allow_overwrite: bool,
    pub workers: usize,
}

#[derive(Debug)]
pub struct JoinReport {
    pub records: u64,
    pub bytes: u64,
    pub copy_parts: usize,
    pub upload_parts: usize,
    pub shards_deleted: usize,
    pub shards_left: Vec<String>,
}

/// The empty block that ends every BGZF file.
pub(crate) const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];
const EOF_LENGTH: u64 = BGZF_EOF.len() as u64;
/// A BGZF block starts with gzip's magic and FEXTRA flag, then (after MTIME, XFL, OS) XLEN 6 and the `BC` subfield.
/// A BGZF block, header and trailer included, is at most 64 KiB.
/// The same budget COLLECT on S3 uses; only shard ranges shorter than a part are downloaded.
const UPLOAD_BUDGET_BYTES: u64 = GIB;
const STORE_MARKER: &str = "genotypes_columnar.parquet";

/// A shard as step 2 found it. Every later read of it is pinned to `etag`.
struct Shard {
    object: ObjectRef,
    etag: String,
    length: u64,
    /// The block holding the first record, or the EOF block when there are no records.
    body_start: u64,
}

/// Everything decided and checked before anything is published.
pub(crate) struct JoinPlan {
    shards: Vec<Shard>,
    pub(crate) planned_bytes: u64,
    pub(crate) parts: Vec<PartSpec>,
    limits: PartLimits,
    index: csi::Index,
    records: u64,
}

/// One shard URL per line, in join order; blank lines and surrounding whitespace are ignored.
pub fn read_shard_list(path: &Path) -> Result<Vec<ObjectRef>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let shards = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(ObjectRef::parse)
        .collect::<Result<Vec<_>>>()
        .with_context(|| format!("reading the shard list {}", path.display()))?;
    ensure!(!shards.is_empty(), "{} lists no shards", path.display());
    Ok(shards)
}

pub fn join_shards(
    store: Arc<dyn ObjectStore>,
    shards: &[ObjectRef],
    output: &ObjectRef,
    options: &JoinOptions,
) -> Result<JoinReport> {
    join_shards_with_limits(store, shards, output, options, PartLimits::S3)
}

pub(crate) fn join_shards_with_limits(
    store: Arc<dyn ObjectStore>,
    shards: &[ObjectRef],
    output: &ObjectRef,
    options: &JoinOptions,
    limits: PartLimits,
) -> Result<JoinReport> {
    let plan = plan_join(store.as_ref(), shards, output, options, limits)?;
    abort_orphan_uploads(store.as_ref(), output);
    let output_index = index_object(output);
    upload_single_part(store.as_ref(), &output_index, Bytes::from(csi_index::encode(&plan.index)?))?;
    let upload = match upload_join(&store, &plan, output, options.workers) {
        Ok(upload) => upload,
        Err(error) => {
            remove_after_failure(store.as_ref(), &output_index);
            return Err(error);
        }
    };
    let published_length = store.head(output);
    if !matches!(published_length, Ok(Some(length)) if length == plan.planned_bytes) {
        remove_after_failure(store.as_ref(), output);
        remove_after_failure(store.as_ref(), &output_index);
        let found = match published_length {
            Ok(Some(length)) => format!("is {length} bytes"),
            Ok(None) => "is missing".to_string(),
            Err(error) => format!("could not be checked: {error:#}"),
        };
        bail!("{} {found} after its upload completed; the join planned {} bytes, so it was removed", output.url(), plan.planned_bytes);
    }
    let (shards_deleted, shards_left) =
        if options.keep_shards { (0, Vec::new()) } else { delete_shards(store.as_ref(), &plan.shards) };
    Ok(JoinReport {
        records: plan.records,
        bytes: plan.planned_bytes,
        copy_parts: upload.copy_parts,
        upload_parts: upload.upload_parts,
        shards_deleted,
        shards_left,
    })
}

pub(crate) fn plan_join(
    store: &dyn ObjectStore,
    shards: &[ObjectRef],
    output: &ObjectRef,
    options: &JoinOptions,
    limits: PartLimits,
) -> Result<JoinPlan> {
    check_guards(store, shards, output, options)?;
    let (inspected, indexes, format) = inspect_shards(store, shards)?;
    let Layout { ranges, final_starts, planned_bytes } = plan_ranges(&inspected)?;

    let limits = limits.scaled_for(planned_bytes)?;
    let mut assembler = PartAssembler::new(limits)?;
    let mut parts = Vec::new();
    for (input, range) in &ranges {
        assembler.push_copy(*input, range.clone(), &mut parts);
    }
    assembler.finish(&mut parts);
    ensure!(
        parts.len() <= limits.max_parts,
        "{} bytes need {} parts, more than S3's {}",
        planned_bytes,
        parts.len(),
        limits.max_parts
    );

    let starts = inspected.iter().map(|shard| first_body_record(store, shard, format)).collect::<Result<Vec<_>>>()?;
    check_record_order(&inspected, &starts)?;
    let straddlers = read_straddlers(store, &inspected, &indexes, format, options.workers)?;
    let shard_records: u64 = indexes.iter().map(mapped_records).sum();
    let placed: Vec<(csi::Index, u64, u64)> = indexes
        .into_iter()
        .zip(&inspected)
        .zip(&final_starts)
        .map(|((index, shard), &final_start)| (index, shard.body_start, final_start))
        .collect();
    let index = merge_shard_indexes(&placed, &straddlers)?;
    let records = mapped_records(&index);
    ensure!(records == shard_records, "the merged index counts {records} records; the shard indexes count {shard_records}");
    Ok(JoinPlan { shards: inspected, planned_bytes, parts, limits, index, records })
}

/// `<object>.csi`, where a shard export and the joined output keep their index.
pub(crate) fn index_object(object: &ObjectRef) -> ObjectRef {
    ObjectRef { bucket: object.bucket.clone(), key: format!("{}.csi", object.key) }
}

/// The object's directory, its parent, and so on up to the bucket root.
fn ancestor_prefixes(object: &ObjectRef) -> Vec<ObjectRef> {
    let mut prefixes = Vec::new();
    let mut key = object.key.as_str();
    while !key.is_empty() {
        key = key.rsplit_once('/').map_or("", |(parent, _)| parent);
        prefixes.push(ObjectRef { bucket: object.bucket.clone(), key: key.to_string() });
    }
    prefixes
}

/// A join killed mid-upload leaves its upload open and billed until a rerun to the same output aborts it.
fn abort_orphan_uploads(store: &dyn ObjectStore, output: &ObjectRef) {
    let output_index = index_object(output);
    let open = match store.list_uploads(output) {
        Ok(open) => open,
        Err(error) => {
            eprintln!(
                "warning: could not list the open uploads of {}: {error:#}; the job role may lack \
                 s3:ListBucketMultipartUploads, so a killed earlier join's upload is left to the bucket's lifecycle rule",
                output.url()
            );
            return;
        }
    };
    for (object, upload_id) in open.into_iter().filter(|(object, _)| *object == *output || *object == output_index) {
        match store.abort_upload(&object, &upload_id) {
            Ok(()) => eprintln!("join: aborted upload {upload_id} of {}, left open by an earlier join", object.url()),
            Err(error) => eprintln!(
                "warning: could not abort upload {upload_id} of {}: {error:#}; the job role may lack s3:AbortMultipartUpload",
                object.url()
            ),
        }
    }
}

fn check_guards(store: &dyn ObjectStore, shards: &[ObjectRef], output: &ObjectRef, options: &JoinOptions) -> Result<()> {
    ensure!(!shards.is_empty(), "no shards to join");
    ensure!(!output.key.is_empty(), "the output {} names no object", output.url());
    let output_index = index_object(output);
    let mut listed = HashSet::new();
    for shard in shards {
        ensure!(listed.insert(shard), "{} is listed twice", shard.url());
        for input in [shard.clone(), index_object(shard)] {
            ensure!(
                input != *output && input != output_index,
                "the output {} would overwrite the shard input {}",
                output.url(),
                input.url()
            );
        }
    }
    // A pipeline output sits a directory or more below its bucket prefix, which may itself be a store.
    for prefix in ancestor_prefixes(output) {
        let marker = prefix.child(STORE_MARKER);
        ensure!(
            store.head(&marker)?.is_none(),
            "{} is a varoco store ({} exists), so {} would land inside it; write the joined file elsewhere",
            prefix.url(),
            marker.url(),
            output.url()
        );
    }
    // Only the output: a `.csi` without it is the orphan of a join killed after its index upload, and is replaced.
    if !options.allow_overwrite {
        ensure!(store.head(output)?.is_none(), "{} already exists; pass --allow-overwrite to replace it", output.url());
    }
    Ok(())
}

fn head_readable(store: &dyn ObjectStore, object: &ObjectRef) -> Result<ObjectMetadata> {
    let metadata = store.head_metadata(object)?.with_context(|| format!("{} does not exist", object.url()))?;
    metadata.ensure_readable(object)?;
    Ok(metadata)
}

fn decompress(bytes: &[u8]) -> Result<Vec<u8>> {
    let mut text = Vec::new();
    bgzf::io::Reader::new(bytes).read_to_end(&mut text)?;
    Ok(text)
}

fn first_record_start(index: &csi::Index) -> Option<VirtualPosition> {
    index
        .reference_sequences()
        .iter()
        .flat_map(|reference| reference.bins().values())
        .flat_map(Bin::chunks)
        .map(Chunk::start)
        .min()
}

fn mapped_records(index: &csi::Index) -> u64 {
    index
        .reference_sequences()
        .iter()
        .filter_map(|reference| reference.metadata())
        .map(Metadata::mapped_record_count)
        .sum()
}

fn inspect_shards(store: &dyn ObjectStore, shards: &[ObjectRef]) -> Result<(Vec<Shard>, Vec<csi::Index>, RecordFormat)> {
    let mut inspected = Vec::with_capacity(shards.len());
    let mut indexes = Vec::with_capacity(shards.len());
    let mut first_header: Option<Vec<u8>> = None;
    for object in shards {
        let (shard, index) = inspect_shard(store, object)?;
        let compressed = store.get_range_matching(object, 0..shard.body_start, &shard.etag)?;
        let header = decompress(&compressed)
            .with_context(|| format!("{}: bytes [0, {}) are not whole BGZF blocks", object.url(), shard.body_start))?;
        match &first_header {
            None => first_header = Some(header),
            Some(first) => ensure!(
                header == *first,
                "{}'s header differs from {}'s; only shards of one export can be joined",
                object.url(),
                shards[0].url()
            ),
        }
        inspected.push(shard);
        indexes.push(index);
    }
    let bcf = first_header.as_deref().is_some_and(|header| header.starts_with(b"BCF\x02"));
    Ok((inspected, indexes, if bcf { RecordFormat::Bcf } else { RecordFormat::Vcf }))
}

fn inspect_shard(store: &dyn ObjectStore, object: &ObjectRef) -> Result<(Shard, csi::Index)> {
    let metadata = head_readable(store, object)?;
    let index_ref = index_object(object);
    let index_metadata = head_readable(store, &index_ref)?;
    let index_bytes = store.get_range_matching(&index_ref, 0..index_metadata.length, &index_metadata.etag)?;
    let index = csi::io::Reader::new(&index_bytes[..])
        .read_index()
        .with_context(|| format!("reading {}", index_ref.url()))?;

    let length = metadata.length;
    ensure!(length > EOF_LENGTH, "{} is {length} bytes, too short for a BGZF file", object.url());
    let eof_start = length - EOF_LENGTH;
    let tail = store.get_range_matching(object, eof_start..length, &metadata.etag)?;
    ensure!(
        tail[..] == BGZF_EOF,
        "{} does not end with the BGZF EOF block; it is truncated or still being written",
        object.url()
    );
    let body_start = match first_record_start(&index) {
        Some(start) => {
            ensure!(
                start.uncompressed() == 0,
                "{}'s first record starts {} bytes into the BGZF block at {}, so its body cannot be copied \
                 apart from its header; only --shard-id exports can be joined",
                object.url(),
                start.uncompressed(),
                start.compressed()
            );
            start.compressed()
        }
        None => eof_start,
    };
    ensure!(
        body_start > 0 && body_start <= eof_start,
        "{}'s index puts its first record at byte {body_start} of {length}",
        object.url()
    );
    Ok((Shard { object: object.clone(), etag: metadata.etag, length, body_start }, index))
}

struct Layout {
    /// `(shard, byte range)` in output order.
    ranges: Vec<(usize, Range<u64>)>,
    /// Per shard, where its `body_start` lands in the joined file.
    final_starts: Vec<u64>,
    planned_bytes: u64,
}

/// Shard 0 keeps its header and only the last shard its EOF block.
fn plan_ranges(shards: &[Shard]) -> Result<Layout> {
    let last = shards.len().checked_sub(1).context("no shards to join")?;
    let mut ranges = Vec::new();
    let mut final_starts = Vec::with_capacity(shards.len());
    let mut cursor = 0u64;
    for (input, shard) in shards.iter().enumerate() {
        let start = if input == 0 { 0 } else { shard.body_start };
        let end = if input == last { shard.length } else { shard.length - EOF_LENGTH };
        final_starts.push(cursor + (shard.body_start - start));
        if end > start {
            ranges.push((input, start..end));
            cursor += end - start;
        }
    }
    Ok(Layout { ranges, final_starts, planned_bytes: cursor })
}

/// A record's CHROM (BCF's contig id, or VCF's text) and its 1-based POS.
#[derive(Debug, PartialEq, Eq)]
struct RecordStart {
    chrom: String,
    position: u64,
}

/// A copied body must begin with a whole BGZF block; `None` is a shard with no records, whose body is the EOF block.
fn first_body_record(store: &dyn ObjectStore, shard: &Shard, format: RecordFormat) -> Result<Option<RecordStart>> {
    let end = shard.length.min(shard.body_start + MAX_BLOCK_BYTES);
    let head = store.get_range_matching(&shard.object, shard.body_start..end, &shard.etag)?;
    let block = block_length(&head)
        .and_then(|length| head.get(..length))
        .with_context(|| format!("{} has no BGZF block at byte {}, where its body starts", shard.object.url(), shard.body_start))?;
    let text = decompress(block).with_context(|| {
        format!("the BGZF block at byte {} of {} does not decompress", shard.body_start, shard.object.url())
    })?;
    if text.is_empty() {
        return Ok(None);
    }
    let unreadable = || format!("{}: no record CHROM and POS in the BGZF block at byte {}", shard.object.url(), shard.body_start);
    let start = match format {
        // l_shared and l_indiv, then CHROM and the 0-based POS as little-endian i32s.
        RecordFormat::Bcf => {
            let field = |offset: usize| text.get(offset..offset + 4).and_then(|bytes| bytes.try_into().ok()).map(i32::from_le_bytes);
            let (chrom, position) = field(8).zip(field(12)).with_context(unreadable)?;
            let position = u64::try_from(position).ok().and_then(|position| position.checked_add(1)).with_context(unreadable)?;
            RecordStart { chrom: format!("contig #{chrom}"), position }
        }
        RecordFormat::Vcf => {
            let mut fields = text.splitn(3, |&byte| byte == b'\t');
            let (chrom, position, _) = (fields.next(), fields.next(), fields.next().with_context(unreadable)?);
            let (chrom, position) = chrom.zip(position).with_context(unreadable)?;
            let position = std::str::from_utf8(position).ok().and_then(|text| text.parse().ok()).with_context(unreadable)?;
            RecordStart { chrom: String::from_utf8_lossy(chrom).into_owned(), position }
        }
    };
    Ok(Some(start))
}

/// Stores are single-chromosome, so a join's records must stay on one CHROM with POS never decreasing.
fn check_record_order(shards: &[Shard], starts: &[Option<RecordStart>]) -> Result<()> {
    let mut previous: Option<(&Shard, &RecordStart)> = None;
    for (shard, start) in shards.iter().zip(starts) {
        let Some(start) = start else { continue };
        if let Some((earlier, earlier_start)) = previous {
            ensure!(
                start.chrom == earlier_start.chrom,
                "{}'s first record is on {} but {}'s is on {}; a join is one chromosome",
                shard.object.url(),
                start.chrom,
                earlier.object.url(),
                earlier_start.chrom
            );
            ensure!(
                start.position >= earlier_start.position,
                "{}'s first record is at POS {}, before POS {} where {}, listed ahead of it, starts; \
                 the list must be in numeric shard order",
                shard.object.url(),
                start.position,
                earlier_start.position,
                earlier.object.url()
            );
        }
        previous = Some((shard, start));
    }
    Ok(())
}

/// Where a shard's virtual position lands in the joined file: its block moves by `final_start - body_start`.
fn shifted(position: VirtualPosition, body_start: u64, final_start: u64) -> Result<VirtualPosition> {
    ensure!(
        position.compressed() >= body_start,
        "an index chunk at byte {} lies in the header, before the body at {body_start}",
        position.compressed()
    );
    let compressed = position.compressed() - body_start + final_start;
    VirtualPosition::new(compressed, position.uncompressed())
        .with_context(|| format!("byte {compressed} is past BGZF's 48-bit offset limit"))
}

#[derive(Default)]
struct MergedReference {
    bins: BTreeMap<usize, Vec<Chunk>>,
    metadata: Option<Metadata>,
}

/// Shard loffsets cannot be merged: a later shard's big bin would pass an earlier shard's records in its children.
fn read_straddlers(
    store: &dyn ObjectStore,
    shards: &[Shard],
    indexes: &[csi::Index],
    format: RecordFormat,
    workers: usize,
) -> Result<Vec<Vec<RecordSpan>>> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(workers.max(1)).build().context("starting the index readers")?;
    pool.install(|| {
        shards
            .par_iter()
            .zip(indexes.par_iter())
            .map(|(shard, index)| {
                let per_chunk = csi_index::straddling_chunks(index)
                    .into_par_iter()
                    .map(|(reference, chunk)| {
                        let range = csi_index::chunk_byte_range(chunk);
                        let range = range.start..range.end.min(shard.length);
                        let bytes = store.get_range_matching(&shard.object, range, &shard.etag)?;
                        csi_index::chunk_record_spans(&bytes, chunk, reference, format)
                            .with_context(|| format!("{}: reading the records its index files at {:?}", shard.object.url(), chunk.start()))
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(per_chunk.into_iter().flatten().collect())
            })
            .collect()
    })
}

/// Each shard is `(index, body_start, final_start)` in join order; its chunks and `straddlers` move with their blocks.
pub(crate) fn merge_shard_indexes(shards: &[(csi::Index, u64, u64)], straddlers: &[Vec<RecordSpan>]) -> Result<csi::Index> {
    ensure!(straddlers.len() == shards.len(), "{} straddler lists for {} shards", straddlers.len(), shards.len());
    let (first, _, _) = shards.first().context("no shard indexes to merge")?;
    let reference_count = shards.iter().map(|(index, _, _)| index.reference_sequences().len()).max().unwrap_or(0);
    let mut merged: Vec<MergedReference> = (0..reference_count).map(|_| MergedReference::default()).collect();
    let mut unplaced: Option<u64> = None;
    for (index, body_start, final_start) in shards {
        ensure!(
            (index.min_shift(), index.depth()) == (first.min_shift(), first.depth()),
            "the shard indexes use different bin geometries"
        );
        ensure!(index.header() == first.header(), "the shard indexes have different auxiliary headers");
        let shift = |position: VirtualPosition| shifted(position, *body_start, *final_start);
        for (reference, target) in index.reference_sequences().iter().zip(merged.iter_mut()) {
            for (id, bin) in reference.bins() {
                let chunks = target.bins.entry(*id).or_default();
                for chunk in bin.chunks() {
                    chunks.push(Chunk::new(shift(chunk.start())?, shift(chunk.end())?));
                }
            }
            if let Some(metadata) = reference.metadata() {
                let (start, end) = (shift(metadata.start_position())?, shift(metadata.end_position())?);
                let (mapped, unmapped) = (metadata.mapped_record_count(), metadata.unmapped_record_count());
                target.metadata = Some(match &target.metadata {
                    None => Metadata::new(start, end, mapped, unmapped),
                    Some(sum) => Metadata::new(
                        sum.start_position().min(start),
                        sum.end_position().max(end),
                        sum.mapped_record_count() + mapped,
                        sum.unmapped_record_count() + unmapped,
                    ),
                });
            }
        }
        if let Some(count) = index.unplaced_unmapped_record_count() {
            unplaced = Some(unplaced.unwrap_or(0) + count);
        }
    }
    let reference_sequences = merged
        .into_iter()
        .map(|reference| {
            let bins = reference
                .bins
                .into_iter()
                .map(|(id, chunks)| {
                    // add_chunk joins a shard's last chunk to the next shard's first where the seam makes them touch.
                    let mut bin = Bin::new(Vec::new());
                    chunks.into_iter().for_each(|chunk| bin.add_chunk(chunk));
                    (id, bin)
                })
                .collect();
            ReferenceSequence::new(bins, BinnedIndex::default(), reference.metadata)
        })
        .collect();
    let mut builder =
        csi::Index::builder().set_min_shift(first.min_shift()).set_depth(first.depth()).set_reference_sequences(reference_sequences);
    if let Some(header) = first.header() {
        builder = builder.set_header(header.clone());
    }
    if let Some(count) = unplaced {
        builder = builder.set_unplaced_unmapped_record_count(count);
    }
    let merged = builder.build();
    let mut placed_straddlers = Vec::new();
    for ((_, body_start, final_start), spans) in shards.iter().zip(straddlers) {
        for span in spans {
            placed_straddlers.push(RecordSpan { offset: shifted(span.offset, *body_start, *final_start)?, ..*span });
        }
    }
    csi_index::with_linear_offsets(&merged, &csi_index::linear_indexes(&merged, &placed_straddlers)?)
}

/// The merged index is small, so it is one part, which S3 lets be shorter than its minimum.
fn upload_single_part(store: &dyn ObjectStore, object: &ObjectRef, body: Bytes) -> Result<()> {
    let upload_id = store.create_upload(object).with_context(|| format!("starting the upload of {}", object.url()))?;
    let etag = match store.upload_part(object, &upload_id, 1, body) {
        Ok(etag) => etag,
        Err(error) => {
            abort_after_failure(store, object, &upload_id);
            return Err(error.context(format!("uploading {}", object.url())));
        }
    };
    if let Err(error) = store.complete_upload(object, &upload_id, &[(1, etag)]) {
        abort_after_failure(store, object, &upload_id);
        // The completion may have taken effect with its response lost.
        remove_after_failure(store, object);
        return Err(error.context(format!("completing {}", object.url())));
    }
    Ok(())
}

/// Any failure aborts the upload, so no part of it is ever published.
fn upload_join(store: &Arc<dyn ObjectStore>, plan: &JoinPlan, output: &ObjectRef, workers: usize) -> Result<PendingUpload> {
    let open_uploads = OpenUploads::default();
    let result = upload_parts(store, plan, output, workers, &open_uploads);
    if result.is_err() {
        open_uploads.abort_all(store.as_ref());
    }
    result
}

fn upload_parts(
    store: &Arc<dyn ObjectStore>,
    plan: &JoinPlan,
    output: &ObjectRef,
    workers: usize,
    open_uploads: &OpenUploads,
) -> Result<PendingUpload> {
    let etags = plan.shards.iter().map(|shard| (shard.object.clone(), shard.etag.clone())).collect();
    let pinned = Arc::new(PinnedReads { store: Arc::clone(store), etags });
    let sources = Arc::new(plan.shards.iter().map(|shard| shard.object.clone()).collect::<Vec<_>>());
    let mut uploader =
        PartUploader::start(pinned, output.clone(), sources, plan.limits, workers, UPLOAD_BUDGET_BYTES, open_uploads)?;
    for part in &plan.parts {
        uploader.submit(part.clone())?;
    }
    let upload = uploader.finish()?;
    ensure!(
        upload.bytes == plan.planned_bytes,
        "{}: {} bytes uploaded, {} planned",
        output.url(),
        upload.bytes,
        plan.planned_bytes
    );
    open_uploads.complete(store.as_ref(), &upload)?;
    Ok(upload)
}

/// A shard that cannot be deleted is reported, not an error: the join itself is already published.
fn delete_shards(store: &dyn ObjectStore, shards: &[Shard]) -> (usize, Vec<String>) {
    let mut deleted = 0;
    let mut left = Vec::new();
    for shard in shards {
        let mut whole = true;
        for object in [shard.object.clone(), index_object(&shard.object)] {
            if let Err(error) = store.delete(&object) {
                eprintln!("warning: could not delete {} after the join: {error:#}", object.url());
                left.push(object.url());
                whole = false;
            }
        }
        deleted += usize::from(whole);
    }
    (deleted, left)
}

fn remove_after_failure(store: &dyn ObjectStore, object: &ObjectRef) {
    if let Err(error) = store.delete(object) {
        eprintln!("warning: could not remove {} after the join failed: {error:#}", object.url());
    }
}

fn abort_after_failure(store: &dyn ObjectStore, object: &ObjectRef, upload_id: &str) {
    if let Err(error) = store.abort_upload(object, upload_id) {
        eprintln!("warning: could not abort the upload of {}: {error:#}; the bucket's lifecycle rule will", object.url());
    }
}

/// The uploader's store: a range it downloads instead of copying is read at the ETag step 2 pinned.
struct PinnedReads {
    store: Arc<dyn ObjectStore>,
    etags: HashMap<ObjectRef, String>,
}

impl ObjectStore for PinnedReads {
    fn head(&self, object: &ObjectRef) -> Result<Option<u64>> {
        self.store.head(object)
    }
    fn head_metadata(&self, object: &ObjectRef) -> Result<Option<ObjectMetadata>> {
        self.store.head_metadata(object)
    }
    fn get_range(&self, object: &ObjectRef, range: Range<u64>) -> Result<Bytes> {
        let etag = self.etags.get(object).with_context(|| format!("{} was read without a pinned ETag", object.url()))?;
        self.store.get_range_matching(object, range, etag)
    }
    fn get_range_matching(&self, object: &ObjectRef, range: Range<u64>, etag: &str) -> Result<Bytes> {
        self.store.get_range_matching(object, range, etag)
    }
    fn create_upload(&self, object: &ObjectRef) -> Result<String> {
        self.store.create_upload(object)
    }
    fn upload_part(&self, object: &ObjectRef, upload_id: &str, part_number: i32, body: Bytes) -> Result<String> {
        self.store.upload_part(object, upload_id, part_number, body)
    }
    fn upload_part_copy(
        &self,
        object: &ObjectRef,
        upload_id: &str,
        part_number: i32,
        source: &ObjectRef,
        range: Range<u64>,
    ) -> Result<String> {
        self.store.upload_part_copy(object, upload_id, part_number, source, range)
    }
    fn complete_upload(&self, object: &ObjectRef, upload_id: &str, parts: &[(i32, String)]) -> Result<()> {
        self.store.complete_upload(object, upload_id, parts)
    }
    fn abort_upload(&self, object: &ObjectRef, upload_id: &str) -> Result<()> {
        self.store.abort_upload(object, upload_id)
    }
    fn list_uploads(&self, prefix: &ObjectRef) -> Result<Vec<(ObjectRef, String)>> {
        self.store.list_uploads(prefix)
    }
    fn copy_object(&self, source: &ObjectRef, destination: &ObjectRef) -> Result<()> {
        self.store.copy_object(source, destination)
    }
    fn delete(&self, object: &ObjectRef) -> Result<()> {
        self.store.delete(object)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::write_multiblock_store_with;
    use crate::{export, ExportFormat, ExportOptions, StoreDir};
    use glnexus_gds::Codec;
    use noodles::{bcf, vcf};
    use std::io::Cursor;
    use std::path::PathBuf;
    use varoco_s3::MemoryStore;

    const TEST_LIMITS: PartLimits =
        PartLimits { min_part: 1024, copy_part_target: 16 * 1024, upload_part_target: 4 * 1024, max_part: 5 * GIB, max_parts: 10_000 };
    const SITE_COUNT: usize = 48;
    /// Sites sit at POS 1001, 2001, ..., 48001, so the 16,384 bp CSI bin edge falls inside the second
    /// region and the third region holds one record.
    const REGIONS: [&str; 4] = ["chr22:1-9001", "chr22:9002-20001", "chr22:20002-21001", "chr22:21002-48001"];
    const EMPTY_REGION: &str = "chr22:9500-9600";
    const FORMATS: [ExportFormat; 2] = [ExportFormat::Bcf, ExportFormat::Vcf];

    fn options() -> JoinOptions {
        JoinOptions { keep_shards: true, allow_overwrite: false, workers: 4 }
    }

    fn positions() -> Vec<usize> {
        (1..=SITE_COUNT).map(|site| site * 1_000 + 1).collect()
    }

    fn extension(format: ExportFormat) -> &'static str {
        if matches!(format, ExportFormat::Bcf) { "bcf" } else { "vcf.gz" }
    }

    fn text(bytes: &[u8]) -> Vec<u8> {
        decompress(bytes).expect("decompress")
    }

    fn read_index(bytes: &[u8]) -> csi::Index {
        csi::io::Reader::new(bytes).read_index().expect("csi")
    }

    struct Fixture {
        store_dir: tempfile::TempDir,
        out_dir: tempfile::TempDir,
        format: ExportFormat,
        store: Arc<MemoryStore>,
        shards: Vec<ObjectRef>,
        output: ObjectRef,
    }

    impl Fixture {
        fn empty(format: ExportFormat) -> Self {
            Self::empty_with(format, |dir| {
                let starts: Vec<u64> = positions().iter().map(|&position| position as u64 - 1).collect();
                // Hashed DP (the store saturates it at 510) keeps records from compressing to back-references of each other.
                write_multiblock_store_with(dir, &[128, 128], &starts, |site, global| {
                    let mut mixed = ((site as u64) << 32 | global as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
                    mixed ^= mixed >> 29;
                    (mixed.wrapping_mul(0xbf58_476d_1ce4_e5b9) >> 40) as u16 % 509
                });
            })
        }

        fn empty_with(format: ExportFormat, write_store: impl FnOnce(&std::path::Path)) -> Self {
            let store_dir = tempfile::tempdir().expect("tempdir");
            write_store(store_dir.path());
            let output = ObjectRef::parse(&format!("s3://bucket/run/chr22.{}", extension(format))).expect("output");
            Self {
                store_dir,
                out_dir: tempfile::tempdir().expect("tempdir"),
                format,
                store: Arc::new(MemoryStore::new(TEST_LIMITS.min_part)),
                shards: Vec::new(),
                output,
            }
        }

        fn new(format: ExportFormat, regions: &[&str]) -> Self {
            Self::with_shards(Self::empty(format), regions)
        }

        /// Shards of [`crate::csi_index::tests::straddling_sites`]: the first holds leaf records only, and the second
        /// holds the two deletions bin 585 files above them, adjacent so they share one chunk. `--regions` takes every
        /// record overlapping it, so no shard edge falls inside a deletion.
        fn straddling(format: ExportFormat) -> Self {
            let shards = ["chr22:1-55000", "chr22:55001-85540", "chr22:85541-200000"];
            Self::with_shards(Self::empty_with(format, crate::csi_index::tests::write_straddling_store), &shards)
        }

        fn with_shards(mut fixture: Self, regions: &[&str]) -> Self {
            for region in regions {
                let (data, index) = fixture.export(Some(region), true, None);
                fixture.add_shard(data, index);
            }
            fixture
        }

        /// The exported file and its `.csi`.
        fn export(&self, region: Option<&str>, shard_output: bool, samples_file: Option<&str>) -> (Bytes, Bytes) {
            let count = std::fs::read_dir(self.out_dir.path()).expect("out dir").count();
            let output = self.out_dir.path().join(format!("export{count}.{}", extension(self.format)));
            let store = StoreDir::local(self.store_dir.path());
            let options = ExportOptions {
                store: &store, format: self.format, contig: "chr22", output: &output, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1,
                mem_gbytes: None, compress_threads: Some(0), qc: None, shard_output,
            };
            export(options, None, region).expect("export");
            let mut index_path = output.clone().into_os_string();
            index_path.push(".csi");
            let data = std::fs::read(&output).expect("data");
            let index = std::fs::read(PathBuf::from(index_path)).expect("index");
            (Bytes::from(data), Bytes::from(index))
        }

        /// The joined output and its index, also written to `joined.<ext>` and its `.csi` for bcftools.
        fn joined_on_disk(&self) -> (PathBuf, Bytes, csi::Index) {
            let path = self.out_dir.path().join(format!("joined.{}", extension(self.format)));
            let data = self.output_data();
            std::fs::write(&path, &data).expect("output");
            let mut index_path = path.clone().into_os_string();
            index_path.push(".csi");
            std::fs::write(PathBuf::from(index_path), self.object(&index_object(&self.output))).expect("index");
            (path, data, self.output_index())
        }

        fn add_shard(&mut self, data: Bytes, index: Bytes) {
            let name = format!("s3://bucket/run/shards/shard_{:03}.{}", self.shards.len(), extension(self.format));
            let shard = ObjectRef::parse(&name).expect("shard");
            self.store.put(shard.clone(), data);
            self.store.put(index_object(&shard), index);
            self.shards.push(shard);
        }

        fn join_with(&self, options: &JoinOptions, limits: PartLimits) -> Result<JoinReport> {
            let store: Arc<dyn ObjectStore> = Arc::clone(&self.store) as Arc<dyn ObjectStore>;
            join_shards_with_limits(store, &self.shards, &self.output, options, limits)
        }

        fn join(&self) -> Result<JoinReport> {
            self.join_with(&options(), TEST_LIMITS)
        }

        fn object(&self, object: &ObjectRef) -> Bytes {
            self.store.object(object).unwrap_or_else(|| panic!("{} is missing", object.url()))
        }

        fn output_data(&self) -> Bytes {
            self.object(&self.output)
        }

        fn output_index(&self) -> csi::Index {
            read_index(&self.object(&index_object(&self.output)))
        }

        /// Shard 0's header text, then every shard's decompressed body in order.
        fn naive_concatenation(&self) -> Vec<u8> {
            let first = self.object(&self.shards[0]);
            let first_index = read_index(&self.object(&index_object(&self.shards[0])));
            let header_start = first_record_start(&first_index).expect("shard 0 has records").compressed();
            let mut expected = text(&first[..header_start as usize]);
            let header_length = expected.len();
            for shard in &self.shards {
                let shard_text = text(&self.object(shard));
                assert_eq!(shard_text[..header_length], expected[..header_length], "{} has another header", shard.url());
                expected.extend_from_slice(&shard_text[header_length..]);
            }
            expected
        }

        fn assert_nothing_published(&self) {
            assert_eq!(self.store.head(&self.output).expect("head"), None, "the output was published");
            assert_eq!(self.store.head(&index_object(&self.output)).expect("head"), None, "the index was published");
            assert_eq!(self.store.open_uploads(), 0, "an upload was left open");
            self.assert_shards_present();
        }

        fn assert_shards_present(&self) {
            for shard in &self.shards {
                assert!(self.store.object(shard).is_some(), "{} was deleted", shard.url());
                assert!(self.store.object(&index_object(shard)).is_some(), "{}.csi was deleted", shard.url());
            }
        }
    }

    fn indexed_positions(format: ExportFormat, data: &Bytes, index: &csi::Index, region: &str) -> Vec<usize> {
        let region: noodles::core::Region = region.parse().expect("region");
        let start = |position: Option<std::io::Result<noodles::core::Position>>| {
            usize::from(position.expect("a start").expect("a valid start"))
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

    fn streamed_positions(format: ExportFormat, data: &Bytes) -> Vec<usize> {
        let start = |position: Option<std::io::Result<noodles::core::Position>>| {
            usize::from(position.expect("a start").expect("a valid start"))
        };
        let cursor = Cursor::new(data.to_vec());
        if matches!(format, ExportFormat::Bcf) {
            let mut reader = bcf::io::Reader::new(cursor);
            reader.read_header().expect("header");
            reader.records().map(|record| start(record.expect("record").variant_start())).collect()
        } else {
            let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(cursor));
            reader.read_header().expect("header");
            reader.records().map(|record| start(record.expect("record").variant_start())).collect()
        }
    }

    #[test]
    fn joined_text_equals_naive_concatenation() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            let report = fixture.join().expect("join");
            let joined = fixture.output_data();
            assert!(text(&joined) == fixture.naive_concatenation(), "{format:?}: the joined text differs");
            let (whole, _) = fixture.export(None, false, None);
            assert!(text(&joined) == text(&whole), "{format:?}: the join differs from a whole-store export");
            assert_eq!(report.records, SITE_COUNT as u64, "{format:?}");
            assert_eq!(report.bytes, joined.len() as u64, "{format:?}");
            assert_eq!(report.copy_parts as u64, fixture.store.copy_parts(), "{format:?}");
            assert!(report.copy_parts > 0, "{format:?}: the fixture must copy server-side");
            assert_eq!(fixture.store.open_uploads(), 0);
        }
    }

    #[test]
    fn every_record_is_found_through_the_merged_index() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            fixture.join().expect("join");
            let (data, index) = (fixture.output_data(), fixture.output_index());
            for position in positions() {
                assert_eq!(
                    indexed_positions(format, &data, &index, &format!("chr22:{position}-{position}")),
                    vec![position],
                    "{format:?}: the record at {position}"
                );
            }
            assert_eq!(indexed_positions(format, &data, &index, "chr22"), positions(), "{format:?}: the whole contig");
        }
    }

    #[test]
    fn queries_across_each_seam_match_a_streaming_filter() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            fixture.join().expect("join");
            let (data, index) = (fixture.output_data(), fixture.output_index());
            let streamed = streamed_positions(format, &data);
            assert_eq!(streamed, positions(), "{format:?}");
            // The last record of each shard and the first of the next.
            for (last, first) in [(9_001, 10_001), (20_001, 21_001), (21_001, 22_001)] {
                for (low, high) in [(last, first), (last - 2_500, first + 2_500), (last + 1, first - 1), (last, last), (first, first), (1, 50_000)] {
                    let expected: Vec<usize> = streamed.iter().copied().filter(|&position| (low..=high).contains(&position)).collect();
                    assert_eq!(
                        indexed_positions(format, &data, &index, &format!("chr22:{low}-{high}")),
                        expected,
                        "{format:?}: chr22:{low}-{high}"
                    );
                }
            }
        }
    }

    #[test]
    fn htslib_finds_every_record_through_the_merged_index() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        for format in FORMATS {
            let fixture = Fixture::new(format, &[REGIONS[0], EMPTY_REGION, REGIONS[1], REGIONS[2], REGIONS[3]]);
            fixture.join().expect("join");
            let path = fixture.out_dir.path().join(format!("joined.{}", extension(format)));
            std::fs::write(&path, fixture.output_data()).expect("output");
            let mut index_path = path.clone().into_os_string();
            index_path.push(".csi");
            std::fs::write(PathBuf::from(index_path), fixture.object(&index_object(&fixture.output))).expect("index");
            let query = |region: &str| -> Vec<usize> {
                let output = std::process::Command::new("bcftools")
                    .args(["query", "-f", "%POS\n", "-r", region])
                    .arg(&path)
                    .output()
                    .expect("bcftools");
                assert!(output.status.success(), "{format:?} {region}: {}", String::from_utf8_lossy(&output.stderr));
                String::from_utf8_lossy(&output.stdout).lines().map(|line| line.parse().expect("POS")).collect()
            };
            for position in positions() {
                assert_eq!(query(&format!("chr22:{position}-{position}")), vec![position], "{format:?}");
            }
            assert_eq!(query("chr22"), positions(), "{format:?}");
            assert_eq!(query("chr22:9001-22001"), positions()[8..22].to_vec(), "{format:?}: across three seams");
        }
    }

    #[test]
    fn the_merged_index_finds_records_filed_below_a_straddling_deletion() {
        use crate::csi_index::tests::{noodles_positions, overlapping_positions, straddling_regions, straddling_sites};
        for format in FORMATS {
            let fixture = Fixture::straddling(format);
            let report = fixture.join().expect("join");
            assert_eq!(report.records, straddling_sites().len() as u64, "{format:?}: every site in exactly one shard");
            let (_, data, index) = fixture.joined_on_disk();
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
    fn merged_bin_offsets_equal_htslibs_index_of_the_joined_bytes() {
        use crate::csi_index::tests::{
            assert_offsets_match_htslib, bcftools_available, bcftools_positions, htslib_index, overlapping_positions,
            straddling_regions,
        };
        if !bcftools_available() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        for format in FORMATS {
            let fixture = Fixture::straddling(format);
            fixture.join().expect("join");
            let (path, data, index) = fixture.joined_on_disk();
            for (low, high) in straddling_regions() {
                assert_eq!(bcftools_positions(&path, low, high), overlapping_positions(low, high), "{format:?}: chr22:{low}-{high}");
            }
            let htslib = htslib_index(fixture.out_dir.path(), &format!("copy.{}", extension(format)), &data);
            assert_offsets_match_htslib(&format!("{format:?} joined"), &index, &htslib);
        }
    }

    #[test]
    fn join_skips_an_empty_shard_body() {
        for format in FORMATS {
            let regions = [REGIONS[0], EMPTY_REGION, REGIONS[1], REGIONS[2], REGIONS[3], EMPTY_REGION];
            let fixture = Fixture::new(format, &regions);
            let empty = fixture.object(&fixture.shards[1]);
            assert!(read_index(&fixture.object(&index_object(&fixture.shards[1]))).reference_sequences()[0].bins().is_empty());
            assert!(empty.len() > 28, "{format:?}: an empty shard is a header and the EOF block");
            let report = fixture.join().expect("join");
            assert!(text(&fixture.output_data()) == fixture.naive_concatenation(), "{format:?}: the joined text differs");
            assert_eq!(report.records, SITE_COUNT as u64);
            let (data, index) = (fixture.output_data(), fixture.output_index());
            assert_eq!(indexed_positions(format, &data, &index, "chr22"), positions(), "{format:?}");
            assert!(data.ends_with(&BGZF_EOF), "{format:?}: the output must end with one EOF block");
            assert!(!data[..data.len() - 28].ends_with(&BGZF_EOF), "{format:?}: a second EOF block");
        }
    }

    #[test]
    fn a_single_shard_joins_to_itself() {
        for format in FORMATS {
            let mut fixture = Fixture::empty(format);
            let (data, index) = fixture.export(None, true, None);
            fixture.add_shard(data.clone(), index.clone());
            let report = fixture.join().expect("join");
            assert!(fixture.output_data() == data, "{format:?}: a one-shard join must copy the shard byte for byte");
            assert_eq!(fixture.output_index(), read_index(&index), "{format:?}");
            assert_eq!(report.records, SITE_COUNT as u64);
        }
    }

    #[test]
    fn tiny_and_oversized_ranges_respect_part_limits() {
        let limits = PartLimits { min_part: 1024, copy_part_target: 4 * 1024, upload_part_target: 2 * 1024, max_part: 4 * 1024, max_parts: 10_000 };
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            let plan = plan_join(fixture.store.as_ref(), &fixture.shards, &fixture.output, &options(), limits).expect("plan");
            let layout = plan_ranges(&plan.shards).expect("layout");
            let lengths: Vec<u64> = layout.ranges.iter().map(|(_, range)| range.end - range.start).collect();
            assert!(lengths.iter().any(|&length| length < limits.min_part), "{format:?}: no range below min_part: {lengths:?}");
            assert!(lengths.iter().any(|&length| length > limits.max_part), "{format:?}: no range above max_part: {lengths:?}");
            assert_eq!(plan.planned_bytes, lengths.iter().sum::<u64>());
            let last = plan.parts.len() - 1;
            for (number, part) in plan.parts.iter().enumerate() {
                assert!(part.length() <= limits.max_part, "{format:?}: part {number} is {} bytes", part.length());
                assert!(number == last || part.length() >= limits.min_part, "{format:?}: part {number} is {} bytes", part.length());
            }
            let split_input = plan.parts.iter().filter_map(|part| match part {
                PartSpec::Copy { input, .. } => Some(*input),
                PartSpec::Upload(_) => None,
            });
            let mut copies_per_input = std::collections::HashMap::new();
            for input in split_input {
                *copies_per_input.entry(input).or_insert(0) += 1;
            }
            assert!(copies_per_input.values().any(|&count| count > 1), "{format:?}: no range was split: {:?}", plan.parts);

            let report = fixture.join_with(&options(), limits).expect("join");
            assert!(report.upload_parts > 0, "{format:?}");
            assert_eq!(report.copy_parts + report.upload_parts, plan.parts.len());
            assert!(text(&fixture.output_data()) == fixture.naive_concatenation(), "{format:?}");
        }
    }

    #[test]
    fn a_header_mismatch_publishes_nothing() {
        for format in FORMATS {
            let mut fixture = Fixture::new(format, &REGIONS[..2]);
            let samples = fixture.store_dir.path().join("keep.txt");
            std::fs::write(&samples, "S0\nS1\nS2\n").expect("samples file");
            let (data, index) = fixture.export(Some(REGIONS[2]), true, Some(samples.to_str().expect("utf-8")));
            fixture.add_shard(data, index);
            let error = format!("{:#}", fixture.join().expect_err("the third shard's header differs"));
            assert!(error.contains("header") && error.contains(&fixture.shards[2].url()), "{error}");
            fixture.assert_nothing_published();
        }
    }

    #[test]
    fn a_missing_eof_publishes_nothing() {
        for format in FORMATS {
            let mut fixture = Fixture::new(format, &REGIONS[..1]);
            let (data, index) = fixture.export(Some(REGIONS[1]), true, None);
            fixture.add_shard(data.slice(..data.len() - 28), index);
            let error = format!("{:#}", fixture.join().expect_err("the second shard has no EOF block"));
            assert!(error.contains("EOF") && error.contains(&fixture.shards[1].url()), "{error}");
            fixture.assert_nothing_published();
        }
    }

    #[test]
    fn a_non_aligned_body_publishes_nothing() {
        for format in FORMATS {
            let mut fixture = Fixture::new(format, &REGIONS[..1]);
            let (data, index) = fixture.export(Some(REGIONS[1]), false, None);
            fixture.add_shard(data, index);
            let error = format!("{:#}", fixture.join().expect_err("the second shard's body shares the header's block"));
            assert!(error.contains("block") && error.contains(&fixture.shards[1].url()), "{error}");
            fixture.assert_nothing_published();
        }
    }

    #[test]
    fn join_refuses_an_output_beside_a_store() {
        let mut fixture = Fixture::new(ExportFormat::Bcf, &REGIONS);
        let marker = ObjectRef::parse("s3://bucket/run/genotypes_columnar.parquet").expect("marker");
        fixture.store.put(marker.clone(), Bytes::from_static(b"PAR1"));
        let error = format!("{:#}", fixture.join().expect_err("the output sits beside a store"));
        assert!(error.contains(&marker.url()), "{error}");
        fixture.assert_nothing_published();

        let nested = ObjectRef::parse("s3://bucket/x/store/genotypes_columnar.parquet").expect("nested marker");
        fixture.store.put(nested.clone(), Bytes::from_static(b"PAR1"));
        fixture.output = ObjectRef::parse("s3://bucket/x/store/chr21/chr21.vcf.gz").expect("output");
        let error = format!("{:#}", fixture.join().expect_err("the output sits inside a store"));
        assert!(error.contains("s3://bucket/x/store is a varoco store") && error.contains(&nested.url()), "{error}");
        fixture.assert_nothing_published();
        assert_eq!(fixture.store.uploads_created(), 0);
    }

    #[test]
    fn join_refuses_an_existing_output_unless_allowed() {
        let fixture = Fixture::new(ExportFormat::Vcf, &REGIONS);
        fixture.store.put(fixture.output.clone(), Bytes::from_static(b"an earlier join"));
        let error = format!("{:#}", fixture.join().expect_err("the output exists"));
        assert!(error.contains(&fixture.output.url()) && error.contains("--allow-overwrite"), "{error}");
        assert_eq!(fixture.output_data(), Bytes::from_static(b"an earlier join"));
        assert_eq!(fixture.store.uploads_created(), 0);

        let allowed = JoinOptions { allow_overwrite: true, ..options() };
        fixture.join_with(&allowed, TEST_LIMITS).expect("an allowed overwrite");
        assert!(text(&fixture.output_data()) == fixture.naive_concatenation());
    }

    #[test]
    fn join_refuses_duplicate_shards_and_an_output_among_its_inputs() {
        let mut fixture = Fixture::new(ExportFormat::Bcf, &REGIONS[..2]);
        let first = fixture.shards[0].clone();
        fixture.shards.push(first.clone());
        let error = format!("{:#}", fixture.join().expect_err("a duplicate shard"));
        assert!(error.contains("twice") && error.contains(&first.url()), "{error}");
        fixture.shards.pop();
        fixture.assert_nothing_published();

        for output in [first.clone(), index_object(&first)] {
            let store: Arc<dyn ObjectStore> = Arc::clone(&fixture.store) as Arc<dyn ObjectStore>;
            let allowed = JoinOptions { allow_overwrite: true, ..options() };
            let error = format!("{:#}", join_shards_with_limits(store, &fixture.shards, &output, &allowed, TEST_LIMITS).expect_err("an input as output"));
            assert!(error.contains(&output.url()), "{error}");
        }
        assert_eq!(fixture.store.uploads_created(), 0);
        fixture.assert_shards_present();
    }

    #[test]
    fn a_failed_part_publishes_nothing_and_a_retry_succeeds() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            fixture.store.fail_part(2);
            let error = format!("{:#}", fixture.join().expect_err("part 2 fails"));
            assert!(error.contains("part 2"), "{error}");
            fixture.assert_nothing_published();

            fixture.store.clear_failed_parts();
            fixture.join().expect("the retry");
            assert!(text(&fixture.output_data()) == fixture.naive_concatenation(), "{format:?}");
            assert_eq!(fixture.output_index().reference_sequences().len(), 1);
            assert_eq!(fixture.store.open_uploads(), 0, "{format:?}");
        }
    }

    #[test]
    fn a_retry_after_a_crash_replaces_the_orphan_index_and_aborts_its_uploads() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            // A join killed after its `.csi` upload and before completing the output's.
            let stale = Bytes::from_static(b"the index of a killed join");
            fixture.store.put(index_object(&fixture.output), stale.clone());
            fixture.store.create_upload(&fixture.output).expect("the killed join's upload");
            fixture.store.create_upload(&index_object(&fixture.output)).expect("the killed join's index upload");
            let unrelated = ObjectRef { bucket: fixture.output.bucket.clone(), key: format!("{}.tmp", fixture.output.key) };
            let unrelated_id = fixture.store.create_upload(&unrelated).expect("an unrelated upload under the same prefix");

            let report = fixture.join().expect("a retry without --allow-overwrite");
            assert_eq!(report.records, SITE_COUNT as u64);
            assert!(fixture.object(&index_object(&fixture.output)) != stale, "{format:?}: the orphan index survived");
            let (data, index) = (fixture.output_data(), fixture.output_index());
            assert_eq!(mapped_records(&index), SITE_COUNT as u64, "{format:?}");
            assert_eq!(indexed_positions(format, &data, &index, "chr22"), positions(), "{format:?}");
            let open = fixture.store.list_uploads(&fixture.output).expect("list");
            assert_eq!(open, vec![(unrelated, unrelated_id)], "{format:?}: only the unrelated upload may stay open");
        }
    }

    #[test]
    fn a_join_without_upload_listing_still_succeeds() {
        let fixture = Fixture::new(ExportFormat::Vcf, &REGIONS);
        fixture.store.create_upload(&fixture.output).expect("the killed join's upload");
        fixture.store.fail_upload_listing();
        fixture.join().expect("a listing failure is only a warning");
        assert!(text(&fixture.output_data()) == fixture.naive_concatenation());
        assert_eq!(fixture.store.open_uploads(), 1, "an orphan that cannot be listed stays open");
    }

    #[test]
    fn shards_listed_out_of_order_publish_nothing() {
        for format in FORMATS {
            let mut fixture = Fixture::new(format, &REGIONS);
            fixture.shards.swap(1, 2);
            let error = format!("{:#}", fixture.join().expect_err("shard 2 is listed before shard 1"));
            assert!(error.contains(&fixture.shards[1].url()) && error.contains(&fixture.shards[2].url()), "{error}");
            assert!(error.contains("21001") && error.contains("10001") && error.contains("numeric shard order"), "{error}");
            fixture.assert_nothing_published();
            assert_eq!(fixture.store.uploads_created(), 0, "{format:?}");
        }
    }

    #[test]
    fn record_order_allows_equal_positions_and_refuses_a_decrease_or_another_chromosome() {
        let shard = |name: &str| Shard {
            object: ObjectRef::parse(&format!("s3://bucket/run/shards/{name}")).expect("shard"),
            etag: String::new(),
            length: 0,
            body_start: 0,
        };
        let start = |chrom: &str, position: u64| Some(RecordStart { chrom: chrom.to_string(), position });
        let shards = [shard("s0"), shard("s1"), shard("s2")];
        check_record_order(&shards, &[start("chr22", 100), None, start("chr22", 100)]).expect("an equal POS across a seam");
        let error = format!("{:#}", check_record_order(&shards, &[start("chr22", 100), None, start("chr22", 99)]).expect_err("a decrease"));
        assert!(error.contains("s3://bucket/run/shards/s0") && error.contains("s3://bucket/run/shards/s2"), "{error}");
        let error = format!("{:#}", check_record_order(&shards, &[None, start("chr22", 1), start("chr21", 5)]).expect_err("a chromosome change"));
        assert!(error.contains("chr21") && error.contains("chr22"), "{error}");
    }

    #[test]
    fn a_length_mismatch_after_completion_removes_the_output_and_keeps_the_shards() {
        let fixture = Fixture::new(ExportFormat::Bcf, &REGIONS);
        fixture.store.truncate_on_complete(fixture.output.clone());
        let deleting = JoinOptions { keep_shards: false, ..options() };
        let error = format!("{:#}", fixture.join_with(&deleting, TEST_LIMITS).expect_err("the output is one byte short"));
        assert!(error.contains(&fixture.output.url()) && error.contains("planned"), "{error}");
        fixture.assert_nothing_published();
    }

    #[test]
    fn a_failed_index_upload_publishes_nothing() {
        for format in FORMATS {
            let fixture = Fixture::new(format, &REGIONS);
            // The `.csi` is the first upload, so its single part is the first part 1 sent.
            fixture.store.fail_part(1);
            let error = format!("{:#}", fixture.join().expect_err("the index upload fails"));
            assert!(error.contains(&index_object(&fixture.output).url()), "{error}");
            fixture.assert_nothing_published();
            assert_eq!(fixture.store.uploads_created(), 1, "{format:?}: the output's upload must not start");
        }
    }

    #[test]
    fn an_empty_first_shard_joins_with_a_valid_index() {
        for format in FORMATS {
            let regions = [EMPTY_REGION, REGIONS[0], REGIONS[1], REGIONS[2], REGIONS[3]];
            let fixture = Fixture::new(format, &regions);
            assert!(first_record_start(&read_index(&fixture.object(&index_object(&fixture.shards[0])))).is_none());
            let report = fixture.join().expect("join");
            assert_eq!(report.records, SITE_COUNT as u64, "{format:?}");
            let (whole, _) = fixture.export(None, false, None);
            let (data, index) = (fixture.output_data(), fixture.output_index());
            assert!(text(&data) == text(&whole), "{format:?}: the join differs from a whole-store export");
            assert_eq!(mapped_records(&index), SITE_COUNT as u64, "{format:?}");
            assert_eq!(indexed_positions(format, &data, &index, "chr22"), positions(), "{format:?}");
            for position in [positions()[0], positions()[SITE_COUNT - 1]] {
                assert_eq!(indexed_positions(format, &data, &index, &format!("chr22:{position}-{position}")), vec![position], "{format:?}");
            }
            assert!(data.ends_with(&BGZF_EOF) && !data[..data.len() - 28].ends_with(&BGZF_EOF), "{format:?}: one EOF block");
        }
    }

    #[test]
    fn shards_are_deleted_only_after_success_and_kept_on_request() {
        let mut fixture = Fixture::new(ExportFormat::Vcf, &REGIONS);
        let neighbour = ObjectRef::parse("s3://bucket/run/shards/notes.txt").expect("neighbour");
        fixture.store.put(neighbour.clone(), Bytes::from_static(b"not a shard"));
        let deleting = JoinOptions { keep_shards: false, ..options() };

        fixture.store.fail_part(2);
        fixture.join_with(&deleting, TEST_LIMITS).expect_err("part 2 fails");
        fixture.assert_nothing_published();
        fixture.store.clear_failed_parts();

        let kept = fixture.join().expect("keep_shards");
        assert_eq!((kept.shards_deleted, kept.shards_left.len()), (0, 0));
        fixture.assert_shards_present();

        fixture.output = ObjectRef::parse("s3://bucket/run/chr22.second.vcf.gz").expect("output");
        let stuck = index_object(&fixture.shards[3]);
        fixture.store.fail_deletes_for(&stuck);
        let report = fixture.join_with(&deleting, TEST_LIMITS).expect("a failed delete is not an error");
        assert_eq!(report.shards_deleted, REGIONS.len() - 1);
        assert_eq!(report.shards_left, vec![stuck.url()]);
        for shard in &fixture.shards {
            assert!(fixture.store.object(shard).is_none(), "{} survived", shard.url());
        }
        for (index, shard) in fixture.shards.iter().enumerate() {
            assert_eq!(fixture.store.object(&index_object(shard)).is_some(), index == 3, "{}.csi", shard.url());
        }
        assert!(fixture.store.object(&neighbour).is_some(), "only shards and their indexes may be deleted");
        assert!(fixture.store.object(&fixture.output).is_some() && fixture.store.object(&index_object(&fixture.output)).is_some());
    }

    #[test]
    fn merge_shifts_chunks_and_keeps_each_bins_chunks_in_shard_order() {
        let position = |compressed: u64, uncompressed: u16| {
            bgzf::VirtualPosition::new(compressed, uncompressed).expect("virtual position")
        };
        let shard = |chunks: Vec<(usize, Chunk)>, count: u64| {
            let mut bins: Vec<(usize, Bin)> = Vec::new();
            let mut offsets: Vec<(usize, bgzf::VirtualPosition)> = Vec::new();
            for (id, chunk) in &chunks {
                bins.push((*id, Bin::new(vec![*chunk])));
                offsets.push((*id, chunk.start()));
            }
            let start = chunks.iter().map(|(_, chunk)| chunk.start()).min().expect("chunks");
            let end = chunks.iter().map(|(_, chunk)| chunk.end()).max().expect("chunks");
            let reference = ReferenceSequence::new(
                bins.into_iter().collect(),
                offsets.into_iter().collect(),
                Some(Metadata::new(start, end, count, 0)),
            );
            csi::Index::builder().set_reference_sequences(vec![reference]).set_unplaced_unmapped_record_count(0).build()
        };
        let first = shard(vec![(4681, Chunk::new(position(100, 0), position(300, 12)))], 3);
        let second = shard(
            vec![
                (4681, Chunk::new(position(50, 0), position(80, 7))),
                (4682, Chunk::new(position(80, 7), position(120, 0))),
            ],
            4,
        );
        let merged = merge_shard_indexes(&[(first, 100, 100), (second, 50, 1_000)], &[Vec::new(), Vec::new()]).expect("merge");
        let reference = &merged.reference_sequences()[0];
        let shifted = |compressed: u64, uncompressed: u16| position(compressed + 950, uncompressed);
        assert_eq!(
            reference.bins()[&4681].chunks(),
            &[Chunk::new(position(100, 0), position(300, 12)), Chunk::new(shifted(50, 0), shifted(80, 7))]
        );
        assert_eq!(reference.bins()[&4682].chunks(), &[Chunk::new(shifted(80, 7), shifted(120, 0))]);
        assert_eq!(reference.index()[&4681], position(100, 0));
        assert_eq!(reference.index()[&4682], shifted(80, 7));
        let metadata = noodles::csi::binning_index::ReferenceSequence::metadata(reference).expect("metadata");
        assert_eq!(metadata.mapped_record_count(), 7);
        assert_eq!((metadata.start_position(), metadata.end_position()), (position(100, 0), shifted(120, 0)));
        assert_eq!(merged.unplaced_unmapped_record_count(), Some(0));
        assert_eq!((merged.min_shift(), merged.depth()), (14, 5));
    }

    #[test]
    fn pinned_reads_refuse_a_replaced_or_unpinned_object() {
        let store = Arc::new(MemoryStore::new(TEST_LIMITS.min_part));
        let shard = ObjectRef::parse("s3://bucket/run/shards/shard_000.bcf").expect("shard");
        let other = ObjectRef::parse("s3://bucket/run/other").expect("other");
        store.put(shard.clone(), Bytes::from_static(b"version 1"));
        store.put(other.clone(), Bytes::from_static(b"unpinned"));
        let etag = store.head_metadata(&shard).expect("head").expect("present").etag;
        let pinned = PinnedReads { store: Arc::clone(&store) as Arc<dyn ObjectStore>, etags: HashMap::from([(shard.clone(), etag)]) };
        assert_eq!(pinned.get_range(&shard, 0..7).expect("a pinned read").as_ref(), b"version");
        assert!(pinned.get_range(&other, 0..1).is_err(), "an object without a pinned ETag must not be read");
        store.put(shard.clone(), Bytes::from_static(b"version 2"));
        let error = format!("{:#}", pinned.get_range(&shard, 0..7).expect_err("the shard was replaced"));
        assert!(error.contains("precondition"), "{error}");
    }

    #[test]
    fn the_shard_list_is_one_url_per_line_in_order() {
        let dir = tempfile::tempdir().expect("tempdir");
        let list = dir.path().join("shards.txt");
        std::fs::write(&list, "s3://b/x/s1.bcf\n\n  s3://b/x/s0.bcf  \n").expect("list");
        let shards = read_shard_list(&list).expect("list");
        assert_eq!(shards.iter().map(ObjectRef::url).collect::<Vec<_>>(), ["s3://b/x/s1.bcf", "s3://b/x/s0.bcf"]);
        std::fs::write(&list, "/local/s0.bcf\n").expect("list");
        assert!(read_shard_list(&list).is_err());
        std::fs::write(&list, "\n").expect("list");
        assert!(read_shard_list(&list).is_err());
    }
}
