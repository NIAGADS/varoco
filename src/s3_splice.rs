//! COLLECT straight into S3. The splice in `sharding.rs` lays the output file out exactly as it
//! does on EFS; this module turns every byte it would copy from a region file into a server-side
//! `UploadPartCopy`, so a chromosome's store never passes through the COLLECT host.

use crate::sharding::{
    check_row_group_limit, chunk_span, plan_runs_for_inputs, plan_store_inputs, read_site_bounds, report_region_halo, row_group_layout_of, splice_inputs,
    window_start, ExpectedCopy, RunOpener, SpliceInput, SplicePlan, SpliceSink,
};
use anyhow::anyhow;
use anyhow::{bail, Context, Result};
use bytes::{Buf, Bytes};
use varoco_s3::{
    ObjectRef, ObjectStore, OpenUploads, PartAssembler, PartLimits, PartSpec, PartUploader, PendingUpload, AwsStore, GIB,
};
use parquet::errors::ParquetError;
use parquet::file::metadata::{PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
use parquet::file::reader::{ChunkReader, Length};
use rayon::prelude::*;
use std::collections::{HashMap, VecDeque};
use std::io::{self, Read, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::{Arc, Mutex, PoisonError};
use tracing::{info, warn};

/// The tail fetched for the footer's 8-byte length, so the footer itself usually comes in the same GET.
const TAIL_FETCH_BYTES: u64 = 64 * 1024;

fn parquet_error(error: anyhow::Error) -> ParquetError {
    ParquetError::External(error.into())
}

/// A parquet file in S3. Read only for its footer and page index, whose raw bytes are cached so
/// the plan's parse and the splice's parse cost one round of GETs.
pub(crate) struct S3Input<S: ObjectStore> {
    store: Arc<S>,
    object: ObjectRef,
    length: u64,
    cache: Mutex<Vec<(u64, Bytes)>>,
}

impl<S: ObjectStore> S3Input<S> {
    /// `None` when the object does not exist.
    pub(crate) fn open(store: Arc<S>, object: ObjectRef) -> Result<Option<Self>> {
        let length = store.head(&object).with_context(|| format!("HEAD {}", object.url()))?;
        Ok(length.map(|length| Self { store, object, length, cache: Mutex::new(Vec::new()) }))
    }

    pub(crate) fn object(&self) -> &ObjectRef {
        &self.object
    }

    pub(crate) fn length(&self) -> u64 {
        self.length
    }

    fn parse_metadata(&self, page_index: PageIndexPolicy) -> Result<ParquetMetaData> {
        ParquetMetaDataReader::new()
            .with_page_index_policy(page_index)
            .parse_and_finish(self)
            .with_context(|| format!("reading parquet metadata of {}", self.object.url()))
    }

    /// Row groups from the footer alone; the page index of a finished output is never needed.
    fn footer_layout(&self) -> Result<Vec<(i64, u64)>> {
        Ok(row_group_layout_of(&self.parse_metadata(PageIndexPolicy::Skip)?))
    }

    fn fetch(&self, start: u64, length: u64) -> Result<Bytes> {
        let end = start.checked_add(length).context("range overflow")?;
        if end > self.length {
            bail!("bytes {start}..{end} are past the end of {} ({} bytes)", self.object.url(), self.length);
        }
        let cache = self.cache.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((cached_start, bytes)) =
            cache.iter().find(|(cached_start, bytes)| *cached_start <= start && end <= cached_start + bytes.len() as u64)
        {
            return Ok(bytes.slice((start - cached_start) as usize..(end - cached_start) as usize));
        }
        drop(cache);
        let bytes = self.store.get_range(&self.object, start..end)?;
        self.cache.lock().unwrap_or_else(PoisonError::into_inner).push((start, bytes.clone()));
        Ok(bytes)
    }
}

impl<S: ObjectStore> Length for S3Input<S> {
    fn len(&self) -> u64 {
        self.length
    }
}

impl<S: ObjectStore> ChunkReader for S3Input<S> {
    type T = bytes::buf::Reader<Bytes>;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        if start > self.length || self.length - start > TAIL_FETCH_BYTES {
            return Err(ParquetError::General(format!(
                "{}: streaming reads are only for the footer tail (asked for offset {start})",
                self.object.url()
            )));
        }
        let tail_start = self.length.saturating_sub(TAIL_FETCH_BYTES).min(start);
        let tail = self.fetch(tail_start, self.length - tail_start).map_err(parquet_error)?;
        Ok(tail.slice((start - tail_start) as usize..).reader())
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        self.fetch(start, length as u64).map_err(parquet_error)
    }
}

impl<S: ObjectStore> SpliceInput for S3Input<S> {
    type CopyReader = CopyPlaceholder;
    type Run = OffsetBytes;

    fn label(&self) -> String {
        self.object.url()
    }

    // Parses the page index too, only so it lands in the cache with the footer.
    fn layout(&self) -> Result<Vec<(i64, u64)>> {
        Ok(row_group_layout_of(&self.metadata()?))
    }

    fn metadata(&self) -> Result<ParquetMetaData> {
        self.parse_metadata(PageIndexPolicy::Optional)
    }

    fn copy_reader(&self) -> Result<CopyPlaceholder> {
        Ok(CopyPlaceholder { length: self.length })
    }

    fn run(&self, byte_range: Range<u64>) -> Result<OffsetBytes> {
        let bytes = self.store.get_range(&self.object, byte_range.clone())?;
        Ok(OffsetBytes::new(byte_range.start, bytes, self.length))
    }

    fn release(&self) {
        self.cache.lock().unwrap_or_else(PoisonError::into_inner).clear();
    }
}

/// What `append_column` reads a byte-copied chunk from on S3: placeholder zeros, which the
/// upload sink drops because S3 copies the real bytes server-side.
pub(crate) struct CopyPlaceholder {
    length: u64,
}

pub(crate) struct PlaceholderRead;

impl Read for PlaceholderRead {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        buffer.fill(0);
        Ok(buffer.len())
    }
}

impl Length for CopyPlaceholder {
    fn len(&self) -> u64 {
        self.length
    }
}

impl ChunkReader for CopyPlaceholder {
    type T = PlaceholderRead;

    fn get_read(&self, _start: u64) -> parquet::errors::Result<PlaceholderRead> {
        Ok(PlaceholderRead)
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        Err(ParquetError::General(format!("copied chunks are never read ({length} bytes at {start})")))
    }
}

/// One downloaded byte range of a file, addressed by its offsets in the whole file.
#[derive(Clone)]
pub(crate) struct OffsetBytes {
    start: u64,
    bytes: Bytes,
    file_length: u64,
}

impl OffsetBytes {
    pub(crate) fn new(start: u64, bytes: Bytes, file_length: u64) -> Self {
        Self { start, bytes, file_length }
    }

    fn slice(&self, start: u64, end: u64) -> parquet::errors::Result<Bytes> {
        let held_end = self.start + self.bytes.len() as u64;
        if start < self.start || end > held_end || start > end {
            return Err(ParquetError::General(format!(
                "bytes {start}..{end} are outside the downloaded run {}..{held_end}",
                self.start
            )));
        }
        Ok(self.bytes.slice((start - self.start) as usize..(end - self.start) as usize))
    }
}

impl Length for OffsetBytes {
    fn len(&self) -> u64 {
        self.file_length
    }
}

impl ChunkReader for OffsetBytes {
    type T = bytes::buf::Reader<Bytes>;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        Ok(self.slice(start, self.start + self.bytes.len() as u64)?.reader())
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        self.slice(start, start + length as u64)
    }
}

impl RunOpener for OffsetBytes {
    type Reader = OffsetBytes;

    fn open(&self) -> Result<OffsetBytes> {
        Ok(self.clone())
    }
}

/// Literal bytes are handed to the assembler in batches this size, not per 8 KiB write.
const LITERAL_BATCH_BYTES: usize = 1 << 20;

/// The parquet writer's output on S3. Registered copy ranges become copy parts and their
/// placeholder bytes are dropped; every other byte is uploaded.
pub(crate) struct UploadSink {
    assembler: Option<PartAssembler>,
    uploader: Option<PartUploader>,
    expected: VecDeque<ExpectedCopy>,
    copies: Vec<ExpectedCopy>,
    active_copy_end: Option<u64>,
    position: u64,
    literal: Vec<u8>,
    parts: Vec<PartSpec>,
}

#[derive(Debug)]
pub(crate) struct FinishedSink {
    pub(crate) upload: PendingUpload,
    pub(crate) copies: Vec<ExpectedCopy>,
}

impl UploadSink {
    pub(crate) fn new(assembler: PartAssembler, uploader: PartUploader) -> Self {
        Self {
            assembler: Some(assembler),
            uploader: Some(uploader),
            expected: VecDeque::new(),
            copies: Vec::new(),
            active_copy_end: None,
            position: 0,
            literal: Vec::new(),
            parts: Vec::new(),
        }
    }

    fn submit_parts(&mut self) -> Result<()> {
        let uploader = self.uploader.as_mut().context("the upload already finished")?;
        for part in self.parts.drain(..) {
            uploader.submit(part)?;
        }
        Ok(())
    }

    fn flush_literal(&mut self) -> Result<()> {
        if self.literal.is_empty() {
            return Ok(());
        }
        let bytes = Bytes::from(std::mem::take(&mut self.literal));
        self.assembler.as_mut().context("the upload already finished")?.push_bytes(bytes, &mut self.parts);
        self.submit_parts()
    }

    fn begin_copy(&mut self, copy: ExpectedCopy) -> Result<()> {
        self.flush_literal()?;
        self.assembler
            .as_mut()
            .context("the upload already finished")?
            .push_copy(copy.input, copy.source_offset..copy.source_offset + copy.length, &mut self.parts);
        self.submit_parts()?;
        self.active_copy_end = Some(copy.output_offset + copy.length);
        Ok(())
    }

    /// Takes bytes from the front of `buffer`; returns how many it used.
    fn consume(&mut self, buffer: &[u8]) -> Result<usize> {
        if let Some(end) = self.active_copy_end {
            let used = (end - self.position).min(buffer.len() as u64);
            self.position += used;
            if self.position == end {
                self.active_copy_end = None;
            }
            return Ok(used as usize);
        }
        match self.expected.front().copied() {
            Some(copy) if copy.output_offset == self.position => {
                self.expected.pop_front();
                self.begin_copy(copy)?;
                Ok(0)
            }
            Some(copy) if copy.output_offset < self.position => bail!(
                "a copy registered at output byte {} arrived at byte {}",
                copy.output_offset,
                self.position
            ),
            next => {
                let room = next.map_or(buffer.len() as u64, |copy| copy.output_offset - self.position);
                let used = room.min(buffer.len() as u64) as usize;
                self.literal.extend_from_slice(buffer.get(..used).context("literal slice")?);
                self.position += used as u64;
                if self.literal.len() >= LITERAL_BATCH_BYTES {
                    self.flush_literal()?;
                }
                Ok(used)
            }
        }
    }

    /// Called once the writer has written its footer and flushed.
    pub(crate) fn finish(&mut self) -> Result<FinishedSink> {
        if let Some(copy) = self.expected.front() {
            bail!("the copy registered at output byte {} never arrived (the writer stopped at {})", copy.output_offset, self.position);
        }
        if self.active_copy_end.is_some() {
            bail!("the writer stopped inside a copied chunk, at byte {}", self.position);
        }
        self.flush_literal()?;
        self.assembler.take().context("the upload already finished")?.finish(&mut self.parts);
        self.submit_parts()?;
        let upload = self.uploader.take().context("the upload already finished")?.finish()?;
        Ok(FinishedSink { upload, copies: std::mem::take(&mut self.copies) })
    }
}

impl Write for UploadSink {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        let mut rest = buffer;
        while !rest.is_empty() {
            let used = self.consume(rest).map_err(io::Error::other)?;
            rest = rest.get(used..).unwrap_or_default();
        }
        Ok(buffer.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl SpliceSink for UploadSink {
    fn expect_copy(&mut self, copy: ExpectedCopy) -> io::Result<()> {
        let accounted = self
            .expected
            .back()
            .map_or(self.position, |last| last.output_offset + last.length)
            .max(self.active_copy_end.unwrap_or(0));
        if copy.output_offset < accounted {
            return Err(io::Error::other(format!(
                "a copy registered at output byte {} overlaps bytes already accounted for (to {accounted})",
                copy.output_offset
            )));
        }
        self.expected.push_back(copy);
        self.copies.push(copy);
        Ok(())
    }
}

/// Both ways: a registration with no chunk would copy into the wrong place, and a byte-copied
/// chunk with no registration would upload its placeholder zeros as real data.
pub(crate) fn verify_copied_chunks(
    output: &ParquetMetaData,
    copies: &[ExpectedCopy],
    copied_row_groups: &[usize],
) -> Result<()> {
    let mut unmatched = HashMap::new();
    for &index in copied_row_groups {
        let row_group = output
            .row_groups()
            .get(index)
            .with_context(|| format!("the footer has no output row group {index}"))?;
        for column in row_group.columns() {
            unmatched.insert(chunk_span(column)?, index);
        }
    }
    for copy in copies {
        if unmatched.remove(&(copy.output_offset, copy.length)).is_none() {
            bail!(
                "the footer has no column chunk at output bytes {}..{}, where input {} was copied",
                copy.output_offset,
                copy.output_offset + copy.length,
                copy.input
            );
        }
    }
    if let Some(((offset, length), index)) = unmatched.into_iter().min() {
        bail!(
            "output row group {index} has a byte-copied chunk at {offset}..{} that no copy was registered for",
            offset + length
        );
    }
    Ok(())
}

pub(crate) struct S3SpliceSettings {
    pub(crate) regions: Vec<ObjectRef>,
    pub(crate) output: ObjectRef,
    pub(crate) row_group_bytes: u64,
    pub(crate) zstd_level: i32,
    pub(crate) region_read_pad: u64,
    pub(crate) limits: PartLimits,
    pub(crate) copy_concurrency: usize,
    pub(crate) upload_budget_bytes: u64,
    pub(crate) metadata_concurrency: usize,
}

pub(crate) struct SplicedFile {
    pub(crate) upload: PendingUpload,
    pub(crate) rows: usize,
    pub(crate) row_groups: usize,
}

/// Splice one store file into a multipart upload, left uncompleted.
pub(crate) fn splice_file<S: ObjectStore>(
    store: &Arc<S>,
    inputs: &[S3Input<S>],
    plan: &SplicePlan,
    destination: ObjectRef,
    settings: &S3SpliceSettings,
    open_uploads: &OpenUploads,
) -> Result<SplicedFile> {
    let planned_bytes: u64 = inputs.iter().map(S3Input::length).sum();
    let limits = settings.limits.scaled_for(planned_bytes)?;
    let sources = Arc::new(inputs.iter().map(|input| input.object().clone()).collect::<Vec<_>>());
    let uploader = PartUploader::start(
        Arc::clone(store),
        destination.clone(),
        sources,
        limits,
        settings.copy_concurrency,
        settings.upload_budget_bytes,
        open_uploads,
    )?;
    let sink = UploadSink::new(PartAssembler::new(limits)?, uploader);
    let mut output = splice_inputs(inputs, plan, sink, settings.zstd_level)
        .with_context(|| format!("splicing {}", destination.url()))?;
    let written = output.writer.bytes_written() as u64;
    let finished = output.writer.inner_mut().finish()?;
    if finished.upload.bytes != written {
        bail!("{}: {} bytes uploaded but the writer wrote {}", destination.url(), finished.upload.bytes, written);
    }
    let copied_row_groups: Vec<usize> = plan
        .iter()
        .flatten()
        .enumerate()
        .filter(|(_, run)| run.len() == 1)
        .map(|(index, _)| index)
        .collect();
    verify_copied_chunks(&output.metadata, &finished.copies, &copied_row_groups)
        .with_context(|| format!("refusing to publish {}", destination.url()))?;
    info!(
        "{}: {} rows in {} row groups, {} bytes in {} parts ({} copied server-side, {} uploaded)",
        destination.url(),
        output.rows,
        output.metadata.num_row_groups(),
        written,
        finished.upload.parts.len(),
        finished.upload.copy_parts,
        finished.upload.upload_parts
    );
    Ok(SplicedFile { upload: finished.upload, rows: output.rows, row_groups: output.metadata.num_row_groups() })
}

pub(crate) const STORE_FILES: [&str; 3] = ["genotypes_columnar.parquet", "unified_sites.parquet", "format_fields.parquet"];

/// One region location per line; blank lines and surrounding whitespace are ignored.
pub(crate) fn read_region_list(path: &Path) -> Result<Vec<ObjectRef>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    text.lines().map(str::trim).filter(|line| !line.is_empty()).map(ObjectRef::parse).collect()
}

/// Regions in genomic order, by the `win_<start>` name each location ends in.
pub(crate) fn order_regions(regions: &[ObjectRef]) -> Result<Vec<(u64, ObjectRef)>> {
    if regions.is_empty() {
        bail!("no regions listed");
    }
    let mut ordered = regions
        .iter()
        .map(|region| Ok((window_start(region.name())?, region.clone())))
        .collect::<Result<Vec<_>>>()?;
    ordered.sort_by_key(|(start, _)| *start);
    for pair in ordered.windows(2) {
        if let [(first_start, first), (second_start, second)] = pair
            && first_start == second_start
        {
            bail!("two regions start at {first_start}: {} and {}", first.url(), second.url());
        }
    }
    Ok(ordered)
}

/// sharded_region COLLECT on S3: the store `--splice-regions` would write, published straight
/// into `settings.output`. Any failure aborts every upload this run started.
pub(crate) fn splice_regions_s3<S: ObjectStore>(store: Arc<S>, settings: &S3SpliceSettings) -> Result<()> {
    let open_uploads = OpenUploads::default();
    let result = collect_and_publish(&store, settings, &open_uploads);
    if result.is_err() {
        open_uploads.abort_all(store.as_ref());
    }
    result
}

fn collect_and_publish<S: ObjectStore>(
    store: &Arc<S>,
    settings: &S3SpliceSettings,
    open_uploads: &OpenUploads,
) -> Result<()> {
    let regions = order_regions(&settings.regions)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(settings.metadata_concurrency.max(1))
        .build()
        .context("building the metadata pool")?;
    let open = |name: &str| -> Result<Vec<Option<S3Input<S>>>> {
        pool.install(|| {
            regions
                .par_iter()
                .map(|(_, region)| S3Input::open(Arc::clone(store), region.child(name)))
                .collect()
        })
    };
    let genotypes = required(open(STORE_FILES[0])?, &regions, STORE_FILES[0])?;
    let sites = required(open(STORE_FILES[1])?, &regions, STORE_FILES[1])?;
    let sidecars = all_or_none(open(STORE_FILES[2])?)?;
    let (_, first_region) = regions.first().context("no regions")?;
    let first_sample_map = first_region.child("sample_map.parquet");
    // Checked before any upload: a rerun over an old store would otherwise replace it and then delete the new one.
    if store.head(&first_sample_map)?.is_none() {
        bail!("{} is missing", first_sample_map.url());
    }

    // Every footer and page index is fetched now, in parallel, so planning and splicing never wait on one GET at a time.
    let mut all_inputs: Vec<&S3Input<S>> = genotypes.iter().chain(&sites).collect();
    all_inputs.extend(sidecars.iter().flatten());
    pool.install(|| all_inputs.par_iter().try_for_each(|input| input.layout().map(drop)))?;

    let genotype_plan = plan_store_inputs(&genotypes, sidecars.as_deref(), settings.row_group_bytes)?;
    let sites_plan = plan_runs_for_inputs(&sites, 0)?;
    check_row_group_limit(&sites_plan, STORE_FILES[1])?;

    let mut spliced = Vec::new();
    let genotype_file = splice_file(store, &genotypes, &genotype_plan, settings.output.child(STORE_FILES[0]), settings, open_uploads)?;
    let sites_file = splice_file(store, &sites, &sites_plan, settings.output.child(STORE_FILES[1]), settings, open_uploads)?;
    if genotype_file.rows != sites_file.rows {
        bail!("row mismatch after splice: genotypes={} unified_sites={}", genotype_file.rows, sites_file.rows);
    }
    let rows = genotype_file.rows;
    let sites_length = sites_file.upload.bytes;
    spliced.push(genotype_file);
    spliced.push(sites_file);
    if let Some(sidecars) = &sidecars {
        let sidecar_file = splice_file(store, sidecars, &genotype_plan, settings.output.child(STORE_FILES[2]), settings, open_uploads)?;
        if sidecar_file.rows != rows {
            bail!("sidecar row mismatch after splice: sidecar={} genotypes={}", sidecar_file.rows, rows);
        }
        spliced.push(sidecar_file);
    }

    let sample_map = settings.output.child("sample_map.parquet");
    let mut published: Vec<ObjectRef> = Vec::new();
    let outcome = publish(store, &regions, &spliced, &sample_map, open_uploads, &mut published);
    if let Err(error) = outcome {
        // A store that fails its read-back must not stay published, even partly.
        for object in &published {
            if let Err(delete_error) = store.delete(object) {
                warn!("could not delete {} after a failed publish: {delete_error:#}", object.url());
            }
        }
        return Err(error);
    }

    let boundaries: Vec<u64> = regions.iter().skip(1).map(|(start, _)| *start).collect();
    if !boundaries.is_empty() {
        let sites_object = settings.output.child(STORE_FILES[1]);
        let sites_bytes = store.get_range(&sites_object, 0..sites_length)?;
        let (starts, ends) = read_site_bounds(sites_bytes)?;
        report_region_halo(settings.region_read_pad, &boundaries, &starts, &ends);
    }
    info!("COLLECT on S3: {} sites from {} regions -> {}", rows, regions.len(), settings.output.url());
    Ok(())
}

/// Completes every spliced upload, copies the sample map, and reads the result back. Every
/// object it may create is recorded in `published` before the call, so the caller can remove them on failure.
fn publish<S: ObjectStore>(
    store: &Arc<S>,
    regions: &[(u64, ObjectRef)],
    spliced: &[SplicedFile],
    sample_map: &ObjectRef,
    open_uploads: &OpenUploads,
    published: &mut Vec<ObjectRef>,
) -> Result<()> {
    for file in spliced {
        // Recorded first: a call that succeeded on S3 but lost its response must still be deleted.
        published.push(file.upload.object.clone());
        open_uploads.complete(store.as_ref(), &file.upload)?;
    }
    let (_, first_region) = regions.first().context("no regions")?;
    published.push(sample_map.clone());
    store.copy_object(&first_region.child("sample_map.parquet"), sample_map)?;
    for file in spliced {
        let object = &file.upload.object;
        let length = store
            .head(object)?
            .with_context(|| format!("{} is missing after its upload completed", object.url()))?;
        if length != file.upload.bytes {
            bail!("{} is {} bytes; the splice wrote {}", object.url(), length, file.upload.bytes);
        }
        let reread = S3Input::open(Arc::clone(store), object.clone())?
            .with_context(|| format!("{} vanished", object.url()))?
            .footer_layout()?;
        let rows: i64 = reread.iter().map(|&(rows, _)| rows).sum();
        if reread.len() != file.row_groups || usize::try_from(rows)? != file.rows {
            bail!(
                "{} reads back as {} row groups / {} rows; the splice wrote {} / {}",
                object.url(),
                reread.len(),
                rows,
                file.row_groups,
                file.rows
            );
        }
    }
    Ok(())
}

fn required<S: ObjectStore>(
    inputs: Vec<Option<S3Input<S>>>,
    regions: &[(u64, ObjectRef)],
    name: &str,
) -> Result<Vec<S3Input<S>>> {
    inputs
        .into_iter()
        .zip(regions)
        .map(|(input, (_, region))| input.with_context(|| format!("{} has no {name}", region.url())))
        .collect()
}

/// The liftover sidecar is all-or-none: a partial set would misalign it against the genotypes.
fn all_or_none<S: ObjectStore>(inputs: Vec<Option<S3Input<S>>>) -> Result<Option<Vec<S3Input<S>>>> {
    let total = inputs.len();
    let present: Vec<S3Input<S>> = inputs.into_iter().flatten().collect();
    match present.len() {
        0 => Ok(None),
        count if count == total => Ok(Some(present)),
        count => bail!("partial sidecar set: {count}/{total} regions have format_fields.parquet"),
    }
}

#[cfg(test)]
mod input_tests {
    use super::*;
    use varoco_s3::MemoryStore;
    use crate::sharding::splice_tests::write_store;
    use crate::sharding::SpliceInput;
    use parquet::file::metadata::{PageIndexPolicy, ParquetMetaDataReader};
    use parquet::file::reader::ChunkReader;
    use std::io::Read;
    use std::sync::Arc;

    fn stored_fixture(store: &MemoryStore) -> (tempfile::TempDir, std::path::PathBuf, ObjectRef) {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("store.parquet");
        write_store(&path, 0, &[7, 5, 9]);
        let object = ObjectRef::parse("s3://bench/regions/win_000000000000/genotypes_columnar.parquet").expect("parse");
        store.put(object.clone(), Bytes::from(std::fs::read(&path).expect("read")));
        (dir, path, object)
    }

    #[test]
    fn s3_input_parses_the_same_footer_as_the_file() {
        let store = Arc::new(MemoryStore::new(256));
        let (_dir, path, object) = stored_fixture(&store);
        let input = S3Input::open(Arc::clone(&store), object).expect("head").expect("exists");
        let remote = input.metadata().expect("remote metadata");
        let local = ParquetMetaDataReader::new()
            .with_page_index_policy(PageIndexPolicy::Optional)
            .parse_and_finish(&std::fs::File::open(&path).expect("open"))
            .expect("local metadata");
        assert_eq!(remote.num_row_groups(), local.num_row_groups());
        assert_eq!(remote.offset_index().is_some(), local.offset_index().is_some());
        for (remote_group, local_group) in remote.row_groups().iter().zip(local.row_groups()) {
            for (remote_column, local_column) in remote_group.columns().iter().zip(local_group.columns()) {
                assert_eq!(remote_column.data_page_offset(), local_column.data_page_offset());
                assert_eq!(remote_column.compressed_size(), local_column.compressed_size());
            }
        }
    }

    #[test]
    fn the_second_parse_is_served_from_the_cache_until_released() {
        let store = Arc::new(MemoryStore::new(256));
        let (_dir, _path, object) = stored_fixture(&store);
        let input = S3Input::open(Arc::clone(&store), object).expect("head").expect("exists");
        input.layout().expect("layout");
        let after_layout = store.range_gets();
        input.metadata().expect("metadata");
        assert_eq!(store.range_gets(), after_layout, "metadata must not GET again");
        input.release();
        input.metadata().expect("metadata after release");
        assert!(store.range_gets() > after_layout);
    }

    #[test]
    fn a_missing_object_opens_as_none() {
        let store = Arc::new(MemoryStore::new(256));
        let object = ObjectRef::parse("s3://bench/regions/win_1/format_fields.parquet").expect("parse");
        assert!(S3Input::open(store, object).expect("head").is_none());
    }

    #[test]
    fn offset_bytes_serves_only_its_range() {
        let bytes = OffsetBytes::new(100, Bytes::from((0u8..50).collect::<Vec<u8>>()), 1_000);
        assert_eq!(bytes.get_bytes(110, 10).expect("inside").to_vec(), (10u8..20).collect::<Vec<u8>>());
        assert!(bytes.get_bytes(90, 20).is_err());
        assert!(bytes.get_bytes(140, 20).is_err());
        let mut head = [0u8; 5];
        bytes.get_read(145).expect("read").read_exact(&mut head).expect("5 bytes");
        assert_eq!(head, [45, 46, 47, 48, 49]);
    }

    #[test]
    fn the_copy_placeholder_never_reads_real_bytes() {
        let placeholder = CopyPlaceholder { length: 1_000 };
        assert!(placeholder.get_bytes(0, 10).is_err());
        let mut buffer = [7u8; 16];
        assert_eq!(placeholder.get_read(10).expect("read").read(&mut buffer).expect("fill"), 16);
        assert_eq!(buffer, [0u8; 16]);
    }
}

#[cfg(test)]
mod sink_tests {
    use super::*;
    use varoco_s3::{MemoryStore, MIB};
    use crate::sharding::splice_tests::write_store;
    use crate::sharding::{plan_store_inputs, ExpectedCopy, SpliceSink};
    use parquet::file::metadata::{PageIndexPolicy, ParquetMetaDataReader};
    use std::io::Write;
    use std::sync::Arc;

    pub(crate) const TINY: PartLimits = PartLimits {
        min_part: 256,
        copy_part_target: 1_024,
        upload_part_target: 512,
        max_part: 1 << 30,
        max_parts: 10_000,
    };

    fn settings(limits: PartLimits) -> S3SpliceSettings {
        S3SpliceSettings {
            regions: Vec::new(),
            output: ObjectRef::parse("s3://bench/out").expect("parse"),
            row_group_bytes: 0,
            zstd_level: 3,
            region_read_pad: 0,
            limits,
            copy_concurrency: 4,
            upload_budget_bytes: MIB,
            metadata_concurrency: 4,
        }
    }

    fn sink(store: &Arc<MemoryStore>, open: &OpenUploads) -> UploadSink {
        let sources = Arc::new(vec![ObjectRef::parse("s3://bench/in/a").expect("parse")]);
        let uploader = PartUploader::start(
            Arc::clone(store),
            ObjectRef::parse("s3://bench/out/file").expect("parse"),
            sources,
            TINY,
            2,
            MIB,
            open,
        )
        .expect("start");
        UploadSink::new(PartAssembler::new(TINY).expect("limits"), uploader)
    }

    #[test]
    fn a_copy_registered_behind_the_writer_is_refused() {
        let store = Arc::new(MemoryStore::new(256));
        let open = OpenUploads::default();
        let mut sink = sink(&store, &open);
        sink.write_all(&[1u8; 20]).expect("literal");
        let error = sink
            .expect_copy(ExpectedCopy { input: 0, output_offset: 10, source_offset: 0, length: 5 })
            .expect_err("behind the writer");
        assert!(error.to_string().contains("output byte 10"), "{error}");
    }

    #[test]
    fn a_copy_that_never_arrives_fails_the_finish() {
        let store = Arc::new(MemoryStore::new(256));
        let open = OpenUploads::default();
        let mut sink = sink(&store, &open);
        sink.expect_copy(ExpectedCopy { input: 0, output_offset: 30, source_offset: 0, length: 10 }).expect("register");
        sink.write_all(&[1u8; 25]).expect("literal");
        let error = sink.finish().expect_err("copy never arrived");
        assert!(format!("{error:#}").contains("never arrived"), "{error:#}");
    }

    #[test]
    fn copied_chunks_must_sit_exactly_where_registered() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("store.parquet");
        write_store(&path, 0, &[7, 5]);
        let metadata = ParquetMetaDataReader::new()
            .with_page_index_policy(PageIndexPolicy::Skip)
            .parse_and_finish(&std::fs::File::open(&path).expect("open"))
            .expect("metadata");
        let exact: Vec<ExpectedCopy> = metadata
            .row_group(1)
            .columns()
            .iter()
            .map(|column| {
                let (start, length) = crate::sharding::chunk_span(column).expect("span");
                ExpectedCopy { input: 0, output_offset: start, source_offset: 0, length }
            })
            .collect();
        assert!(exact.len() > 1, "the check needs several chunks to be meaningful");
        verify_copied_chunks(&metadata, &exact, &[1]).expect("exact match");

        let mut shifted = exact.clone();
        shifted[0].output_offset += 1;
        assert!(verify_copied_chunks(&metadata, &shifted, &[1]).is_err());

        let error = verify_copied_chunks(&metadata, &exact[1..], &[1]).expect_err("one chunk unregistered");
        assert!(error.to_string().contains("no copy was registered"), "{error}");
    }

    fn file_matches_local(target_of_first_two_groups: bool) {
        let dir = tempfile::tempdir().expect("tempdir");
        let store = Arc::new(MemoryStore::new(TINY.min_part));
        let mut paths = Vec::new();
        let mut inputs = Vec::new();
        for (index, (first_row, groups)) in [(0u64, vec![7u64, 5, 9, 3, 6]), (30, vec![4, 8, 2])].into_iter().enumerate() {
            let path = dir.path().join(format!("part{index}.parquet"));
            write_store(&path, first_row, &groups);
            let object = ObjectRef::parse(&format!("s3://bench/in/part{index}.parquet")).expect("parse");
            store.put(object.clone(), Bytes::from(std::fs::read(&path).expect("read")));
            inputs.push(S3Input::open(Arc::clone(&store), object).expect("head").expect("exists"));
            paths.push(path);
        }
        let target = if target_of_first_two_groups {
            2 * inputs[0].layout().expect("layout").iter().take(2).map(|&(_, bytes)| bytes).sum::<u64>()
        } else {
            0
        };
        let plan = plan_store_inputs(&inputs, None, target).expect("plan");
        let local = dir.path().join("local.parquet");
        crate::sharding::splice_paths_for_tests(&paths, &plan, &local).expect("local splice");

        let open = OpenUploads::default();
        let destination = ObjectRef::parse("s3://bench/out/genotypes_columnar.parquet").expect("parse");
        let spliced = splice_file(&store, &inputs, &plan, destination.clone(), &settings(TINY), &open).expect("s3 splice");
        open.complete(store.as_ref(), &spliced.upload).expect("complete");
        assert_eq!(store.object(&destination).expect("published").to_vec(), std::fs::read(&local).expect("read"));
        assert_eq!(spliced.rows, 44);
        if !target_of_first_two_groups {
            assert!(store.copy_parts() > 0, "no part was copied server-side");
        }
    }

    #[test]
    fn a_copy_only_file_matches_the_local_splice() {
        file_matches_local(false);
    }

    #[test]
    fn a_merged_file_matches_the_local_splice() {
        file_matches_local(true);
    }
}

#[cfg(test)]
mod collect_tests {
    use super::*;
    use varoco_s3::{MemoryStore, MIB};
    use crate::sharding::splice_tests::{write_sites, write_store};
    use clap::Parser;
    use std::path::{Path, PathBuf};
    use std::sync::Arc;

    const TINY: PartLimits = PartLimits {
        min_part: 256,
        copy_part_target: 1_024,
        upload_part_target: 512,
        max_part: 1 << 30,
        max_parts: 10_000,
    };
    const REGIONS: &[(u64, u64, &[u64])] = &[(0, 0, &[7, 5, 9]), (210, 21, &[4, 8]), (330, 33, &[6, 3, 2])];

    struct Fixture {
        _dir: tempfile::TempDir,
        windows: Vec<PathBuf>,
        reference: PathBuf,
        store: Arc<MemoryStore>,
        settings: S3SpliceSettings,
    }

    fn write_region(root: &Path, start: u64, first_row: u64, groups: &[u64], sidecar: bool) -> PathBuf {
        let window = root.join(format!("win_{start:012}"));
        std::fs::create_dir_all(&window).expect("mkdir");
        write_store(&window.join("genotypes_columnar.parquet"), first_row, groups);
        write_sites(&window.join("unified_sites.parquet"), first_row, groups);
        if sidecar {
            write_store(&window.join("format_fields.parquet"), first_row + 1_000, groups);
        }
        std::fs::write(window.join("sample_map.parquet"), format!("sample map of {start}")).expect("sample map");
        window
    }

    fn fixture(regions: &[(u64, u64, &[u64])], sidecar: bool, row_group_mib: u64, limits: PartLimits) -> Fixture {
        let dir = tempfile::tempdir().expect("tempdir");
        let root = dir.path().join("regions");
        let windows: Vec<PathBuf> = regions
            .iter()
            .map(|&(start, first_row, groups)| write_region(&root, start, first_row, groups, sidecar))
            .collect();
        let reference = dir.path().join("reference");
        std::fs::create_dir_all(&reference).expect("mkdir");
        let args = crate::CliArgs::try_parse_from([
            "varoco",
            "--bed",
            "unused.bed",
            "--gvcf-list",
            "unused.txt",
            "--output-dir",
            reference.to_str().expect("utf-8"),
            "--row-group-mib",
            &row_group_mib.to_string(),
        ])
        .expect("args");
        crate::sharding::run_splice_regions(&args, &root).expect("local COLLECT");

        let store = Arc::new(MemoryStore::new(limits.min_part));
        let prefix = ObjectRef::parse("s3://bench/region-stores/chr19").expect("parse");
        let mut listed = Vec::new();
        for window in windows.iter().rev() {
            let name = window.file_name().and_then(|name| name.to_str()).expect("name");
            let region = prefix.child(name);
            for entry in std::fs::read_dir(window).expect("read_dir") {
                let path = entry.expect("entry").path();
                let file = path.file_name().and_then(|name| name.to_str()).expect("name");
                store.put(region.child(file), Bytes::from(std::fs::read(&path).expect("read")));
            }
            listed.push(region);
        }
        let settings = S3SpliceSettings {
            regions: listed,
            output: ObjectRef::parse("s3://bench/out/chr19").expect("parse"),
            row_group_bytes: row_group_mib * MIB,
            zstd_level: args.zstd_level,
            region_read_pad: 0,
            limits,
            copy_concurrency: 4,
            upload_budget_bytes: MIB,
            metadata_concurrency: 4,
        };
        Fixture { _dir: dir, windows, reference, store, settings }
    }

    fn assert_identical(fixture: &Fixture) {
        for name in STORE_FILES {
            let local = fixture.reference.join(name);
            let remote = fixture.store.object(&fixture.settings.output.child(name));
            if local.exists() {
                assert_eq!(remote.expect(name).to_vec(), std::fs::read(&local).expect("read"), "{name} differs");
            } else {
                assert!(remote.is_none(), "{name} published without a local counterpart");
            }
        }
        let first_map = std::fs::read(fixture.windows[0].join("sample_map.parquet")).expect("read");
        let published_map = fixture.store.object(&fixture.settings.output.child("sample_map.parquet")).expect("sample map");
        assert_eq!(published_map.to_vec(), first_map);
        assert_eq!(fixture.store.open_uploads(), 0);
    }

    #[test]
    fn a_copy_only_collect_matches_the_local_one() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect("s3 collect");
        assert_identical(&fixture);
        assert!(fixture.store.copy_parts() > 0, "nothing was copied server-side");
    }

    #[test]
    fn a_merging_collect_matches_the_local_one() {
        let fixture = fixture(REGIONS, true, 512, TINY);
        splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect("s3 collect");
        assert_identical(&fixture);
    }

    #[test]
    fn files_below_the_minimum_part_are_uploaded_whole() {
        let fixture = fixture(REGIONS, false, 0, PartLimits::S3);
        splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect("s3 collect");
        assert_identical(&fixture);
        assert_eq!(fixture.store.copy_parts(), 0);
    }

    #[test]
    fn a_tiny_region_among_large_ones_is_spliced_identically() {
        let regions: &[(u64, u64, &[u64])] = &[(0, 0, &[40, 40]), (800, 80, &[1]), (810, 81, &[40, 40])];
        let fixture = fixture(regions, true, 0, TINY);
        splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect("s3 collect");
        assert_identical(&fixture);
    }

    #[test]
    fn rerun_over_an_old_store_replaces_it() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        for name in STORE_FILES {
            fixture.store.put(fixture.settings.output.child(name), Bytes::from_static(b"old store"));
        }
        splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect("s3 collect");
        assert_identical(&fixture);
    }

    #[test]
    fn a_failed_part_aborts_and_publishes_nothing() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        fixture.store.fail_part(2);
        assert!(splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).is_err());
        assert!(fixture.store.keys_under(&fixture.settings.output).is_empty());
        assert_eq!(fixture.store.open_uploads(), 0);
    }

    #[test]
    fn a_failed_read_back_deletes_the_published_store() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        fixture.store.truncate_on_complete(fixture.settings.output.child("unified_sites.parquet"));
        let error = splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect_err("truncated");
        assert!(format!("{error:#}").contains("bytes"), "{error:#}");
        assert!(fixture.store.keys_under(&fixture.settings.output).is_empty());
        let regions = ObjectRef::parse("s3://bench/region-stores/chr19").expect("parse");
        assert!(!fixture.store.keys_under(&regions).is_empty(), "region stores must survive");
    }

    #[test]
    fn partial_sidecar_is_refused_before_any_upload() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        let first = fixture.settings.regions.last().expect("region");
        fixture.store.delete(&first.child("format_fields.parquet")).expect("delete");
        let error = splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect_err("partial");
        assert!(format!("{error:#}").contains("partial sidecar"), "{error:#}");
        assert_eq!(fixture.store.uploads_created(), 0);
    }

    #[test]
    fn a_missing_sample_map_is_refused_before_any_upload() {
        let fixture = fixture(REGIONS, true, 0, TINY);
        let first = fixture.settings.regions.last().expect("region");
        fixture.store.delete(&first.child("sample_map.parquet")).expect("delete");
        let error = splice_regions_s3(Arc::clone(&fixture.store), &fixture.settings).expect_err("no sample map");
        assert!(format!("{error:#}").contains("sample_map"), "{error:#}");
        assert_eq!(fixture.store.uploads_created(), 0);
        assert!(fixture.store.keys_under(&fixture.settings.output).is_empty());
    }

    #[test]
    fn region_list_is_normalized_and_duplicates_refused() {
        let dir = tempfile::tempdir().expect("tempdir");
        let list = dir.path().join("regions.txt");
        std::fs::write(&list, "\ns3://b/region-stores/r/win_000000000300/\n  s3://b/region-stores/r/win_000000000000\n\n")
            .expect("write");
        let regions = read_region_list(&list).expect("list");
        let ordered = order_regions(&regions).expect("order");
        assert_eq!(ordered.iter().map(|(start, _)| *start).collect::<Vec<_>>(), vec![0, 300]);
        assert_eq!(ordered[1].1.key, "region-stores/r/win_000000000300");
        let duplicate = vec![regions[0].clone(), regions[0].clone()];
        let error = order_regions(&duplicate).expect_err("duplicate");
        assert!(format!("{error:#}").contains("two regions start at 300"), "{error:#}");
        assert!(order_regions(&[]).is_err());
    }
}

const COPY_CONCURRENCY: usize = 128;
const UPLOAD_BUDGET_BYTES: u64 = GIB;
const METADATA_CONCURRENCY: usize = 64;

/// `--splice-regions-s3`: COLLECT with region stores and the output in S3.
pub fn run_splice_regions_s3(args: &crate::CliArgs, region_list: &Path) -> Result<()> {
    let output = ObjectRef::parse(args.output_s3.as_deref().context("--splice-regions-s3 needs --output-s3")?)?;
    let settings = S3SpliceSettings {
        regions: read_region_list(region_list)?,
        output,
        row_group_bytes: args.row_group_bytes(),
        zstd_level: args.zstd_level,
        region_read_pad: args.region_read_pad,
        limits: PartLimits::S3,
        copy_concurrency: COPY_CONCURRENCY,
        upload_budget_bytes: UPLOAD_BUDGET_BYTES,
        metadata_concurrency: METADATA_CONCURRENCY,
    };
    // main runs inside #[tokio::main], where the store's own runtime cannot block; a plain thread can.
    std::thread::scope(|scope| {
        scope
            .spawn(|| -> Result<()> {
                let store = Arc::new(AwsStore::new()?);
                splice_regions_s3(store, &settings)
            })
            .join()
            .map_err(|_| anyhow!("the S3 COLLECT thread panicked"))?
    })
}
