use crate::object_store::{ObjectRef, ReadOnlyStore, MIB};
use anyhow::{anyhow, bail, Context, Result};
use bytes::{Buf, Bytes};
use parquet::errors::ParquetError;
use parquet::file::metadata::{PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
use parquet::file::reader::{ChunkReader, Length};
use std::collections::{HashMap, VecDeque};
use std::ops::Range;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;
use tracing::warn;

/// Column chunks larger than this are fetched as several concurrent ranged GETs.
pub const FETCH_PIECE_BYTES: u64 = 16 * MIB;
/// Fetch threads per open file, shared by reads that miss the cache and by prefetch.
pub const FETCH_CONCURRENCY: usize = 8;
const TAIL_BYTES: u64 = 64 * 1024;

/// A Parquet object in S3, fetched a whole column chunk at a time with every GET pinned to its first ETag.
pub struct S3ParquetFile {
    shared: Arc<Shared>,
    length: u64,
    tail_start: u64,
    /// The end of the object, covering at least the footer.
    tail: Bytes,
    column_count: usize,
    row_group_count: usize,
    /// Byte ranges in row-group-major order: chunk `(r, c)` is at `r * column_count + c`.
    chunks: Vec<Range<u64>>,
    /// Indexes into `chunks`, sorted by start offset.
    chunks_by_start: Vec<usize>,
    workers: Mutex<Vec<JoinHandle<()>>>,
    piece_bytes: u64,
}

struct Shared {
    store: ReadOnlyStore,
    object: ObjectRef,
    etag: String,
    state: Mutex<State>,
    work_queued: Condvar,
    chunk_settled: Condvar,
    get_count: AtomicU64,
    fetched_bytes: AtomicU64,
}

#[derive(Default)]
struct State {
    slots: HashMap<usize, Slot>,
    queue: VecDeque<Piece>,
    /// The row group each column was last read in.
    column_row_groups: HashMap<usize, usize>,
    cached_bytes: u64,
    peak_cached_bytes: u64,
    closed: bool,
}

enum Slot {
    Fetching(Arc<Fill>),
    Ready(Bytes),
    Failed(String),
}

/// Compared by `Arc` identity, so a fetch whose slot was evicted and recreated cannot complete the new one.
struct Fill {
    chunk: usize,
    start: u64,
    piece_count: u64,
    cancelled: AtomicBool,
    assembly: Mutex<Assembly>,
}

struct Assembly {
    bytes: Vec<u8>,
    missing_pieces: u64,
}

struct Piece {
    fill: Arc<Fill>,
    range: Range<u64>,
}

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

fn slice(bytes: &Bytes, range: Range<u64>) -> Result<Bytes> {
    let start = usize::try_from(range.start)?;
    let end = usize::try_from(range.end)?;
    if start > end || end > bytes.len() {
        bail!("range {range:?} lies outside {} cached bytes", bytes.len());
    }
    Ok(bytes.slice(start..end))
}

impl S3ParquetFile {
    /// Refuses an archived object, or one whose ETag is not `expected_etag`.
    pub fn open(store: ReadOnlyStore, object: ObjectRef, expected_etag: Option<&str>) -> Result<Self> {
        let metadata = store.head_metadata(&object)?.with_context(|| format!("{} does not exist", object.url()))?;
        metadata.ensure_readable(&object)?;
        if let Some(expected) = expected_etag
            && expected != metadata.etag
        {
            bail!("{} has ETag {} but ETag {expected} was expected: the object was replaced", object.url(), metadata.etag);
        }
        let length = metadata.length;
        let shared = Arc::new(Shared {
            store,
            object,
            etag: metadata.etag,
            state: Mutex::default(),
            work_queued: Condvar::new(),
            chunk_settled: Condvar::new(),
            get_count: AtomicU64::new(0),
            fetched_bytes: AtomicU64::new(0),
        });
        let (tail_start, tail, footer) = read_footer(&shared, length)
            .with_context(|| format!("reading the Parquet footer of {}", shared.object.url()))?;
        let (column_count, chunks) = chunk_ranges(&footer, length)
            .with_context(|| format!("locating the column chunks of {}", shared.object.url()))?;
        let mut chunks_by_start: Vec<usize> = (0..chunks.len()).collect();
        chunks_by_start.sort_by_key(|&index| chunks.get(index).map(|chunk| chunk.start));
        {
            let mut state = lock(&shared.state);
            state.cached_bytes = tail.len() as u64;
            state.peak_cached_bytes = state.cached_bytes;
        }
        Ok(Self {
            shared,
            length,
            tail_start,
            tail,
            column_count,
            row_group_count: footer.num_row_groups(),
            chunks,
            chunks_by_start,
            workers: Mutex::default(),
            piece_bytes: FETCH_PIECE_BYTES,
        })
    }

    pub fn object(&self) -> &ObjectRef {
        &self.shared.object
    }

    /// The bare ETag every GET is pinned to.
    pub fn etag(&self) -> &str {
        &self.shared.etag
    }

    /// The most bytes held at once: the footer tail plus cached and in-flight column chunks.
    pub fn peak_cached_bytes(&self) -> u64 {
        lock(&self.shared.state).peak_cached_bytes
    }

    pub fn get_count(&self) -> u64 {
        self.shared.get_count.load(Ordering::Relaxed)
    }

    pub fn fetched_bytes(&self) -> u64 {
        self.shared.fetched_bytes.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    fn with_piece_bytes(mut self, piece_bytes: u64) -> Self {
        self.piece_bytes = piece_bytes;
        self
    }

    /// The chunk whose range contains `offset`.
    fn chunk_at(&self, offset: u64) -> Option<usize> {
        let position = self
            .chunks_by_start
            .partition_point(|&index| self.chunks.get(index).is_some_and(|chunk| chunk.start <= offset));
        let index = *self.chunks_by_start.get(position.checked_sub(1)?)?;
        self.chunks.get(index).is_some_and(|chunk| offset < chunk.end).then_some(index)
    }

    /// Where the bytes after `offset` stop being unknown: the next chunk or the tail.
    fn next_known_offset(&self, offset: u64) -> u64 {
        let position = self
            .chunks_by_start
            .partition_point(|&index| self.chunks.get(index).is_some_and(|chunk| chunk.start <= offset));
        let next_chunk = self.chunks_by_start.get(position).and_then(|&index| self.chunks.get(index)).map(|chunk| chunk.start);
        next_chunk.map_or(self.tail_start, |start| start.min(self.tail_start))
    }

    fn read_range(&self, start: u64, length: usize) -> Result<Bytes> {
        let end = start
            .checked_add(length as u64)
            .filter(|end| *end <= self.length)
            .with_context(|| format!("{length} bytes at {start} run past the end of {} ({} bytes)", self.shared.object.url(), self.length))?;
        if start >= self.tail_start {
            return slice(&self.tail, start - self.tail_start..end - self.tail_start);
        }
        if let Some(index) = self.chunk_at(start)
            && let Some(chunk) = self.chunks.get(index).filter(|chunk| end <= chunk.end)
        {
            return slice(&self.chunk_bytes(index)?, start - chunk.start..end - chunk.start);
        }
        self.shared.get(start..end)
    }

    fn read_from(&self, start: u64) -> Result<Bytes> {
        if start > self.length {
            bail!("offset {start} lies past the end of {} ({} bytes)", self.shared.object.url(), self.length);
        }
        if start >= self.tail_start {
            return slice(&self.tail, start - self.tail_start..self.tail.len() as u64);
        }
        if let Some(index) = self.chunk_at(start)
            && let Some(chunk) = self.chunks.get(index)
        {
            return slice(&self.chunk_bytes(index)?, start - chunk.start..chunk.end - chunk.start);
        }
        self.shared.get(start..self.next_known_offset(start))
    }

    fn chunk_bytes(&self, index: usize) -> Result<Bytes> {
        self.start_workers()?;
        let mut state = lock(&self.shared.state);
        self.note_access(&mut state, index)?;
        let mut promoted = false;
        loop {
            let fill = match state.slots.get(&index) {
                Some(Slot::Ready(bytes)) => return Ok(bytes.clone()),
                Some(Slot::Failed(message)) => return Err(anyhow!("{message}")),
                Some(Slot::Fetching(fill)) => Some(Arc::clone(fill)),
                None => None,
            };
            match fill {
                Some(fill) => {
                    if !promoted {
                        promote(&mut state.queue, &fill);
                        promoted = true;
                    }
                    state = self.shared.chunk_settled.wait(state).unwrap_or_else(PoisonError::into_inner);
                }
                None => {
                    self.start_fill(&mut state, index, true)?;
                    promoted = true;
                }
            }
        }
    }

    /// Per column, since a batch crossing a row-group boundary reads one column's next chunk before another's last pages.
    fn note_access(&self, state: &mut State, index: usize) -> Result<()> {
        let (Some(row_group), Some(column)) = (index.checked_div(self.column_count), index.checked_rem(self.column_count))
        else {
            return Ok(());
        };
        if state.column_row_groups.insert(column, row_group) == Some(row_group) {
            return Ok(());
        }
        let stale: Vec<usize> = state
            .slots
            .keys()
            .copied()
            .filter(|other| other % self.column_count == column && !(row_group..=row_group + 1).contains(&(other / self.column_count)))
            .collect();
        for other in stale {
            self.evict(state, other);
        }
        let next = index + self.column_count;
        if row_group + 1 < self.row_group_count && !state.slots.contains_key(&next) {
            self.start_fill(state, next, false)?;
        }
        Ok(())
    }

    /// Assumes one sequential reader per file; a read waiting on the chunk anyway is woken to refetch it.
    fn evict(&self, state: &mut State, index: usize) {
        let Some(slot) = state.slots.remove(&index) else {
            return;
        };
        self.shared.chunk_settled.notify_all();
        if let Slot::Fetching(fill) = &slot {
            fill.cancelled.store(true, Ordering::Release);
            state.queue.retain(|piece| !Arc::ptr_eq(&piece.fill, fill));
        }
        let length = self.chunks.get(index).map_or(0, |chunk| chunk.end - chunk.start);
        state.cached_bytes = state.cached_bytes.saturating_sub(length);
    }

    /// Queues the chunk's pieces, ahead of everything else when a read is waiting for it.
    fn start_fill(&self, state: &mut State, index: usize, urgent: bool) -> Result<()> {
        let chunk = self.chunks.get(index).with_context(|| format!("no column chunk {index}"))?.clone();
        let length = chunk.end - chunk.start;
        let piece_count = length.div_ceil(self.piece_bytes).max(1);
        // A single piece is published as fetched, so only a split chunk needs a buffer to assemble into.
        let bytes = if piece_count > 1 { vec![0; usize::try_from(length)?] } else { Vec::new() };
        let fill = Arc::new(Fill {
            chunk: index,
            start: chunk.start,
            piece_count,
            cancelled: AtomicBool::new(false),
            assembly: Mutex::new(Assembly { bytes, missing_pieces: piece_count }),
        });
        let pieces = (0..piece_count).map(|number| {
            let start = chunk.start + number * self.piece_bytes;
            Piece { fill: Arc::clone(&fill), range: start..(start + self.piece_bytes).min(chunk.end) }
        });
        if urgent {
            for piece in pieces.rev() {
                state.queue.push_front(piece);
            }
        } else {
            state.queue.extend(pieces);
        }
        state.slots.insert(index, Slot::Fetching(fill));
        state.cached_bytes += length;
        state.peak_cached_bytes = state.peak_cached_bytes.max(state.cached_bytes);
        self.shared.work_queued.notify_all();
        Ok(())
    }

    fn start_workers(&self) -> Result<()> {
        let mut workers = lock(&self.workers);
        if !workers.is_empty() {
            return Ok(());
        }
        for number in 0..FETCH_CONCURRENCY {
            let shared = Arc::clone(&self.shared);
            let worker = std::thread::Builder::new()
                .name(format!("s3-parquet-fetch-{number}"))
                .spawn(move || shared.fetch_pieces())
                .context("starting an S3 fetch thread")?;
            workers.push(worker);
        }
        Ok(())
    }
}

/// Moves `fill`'s queued pieces to the front, for a read that is now waiting on a prefetch.
fn promote(queue: &mut VecDeque<Piece>, fill: &Arc<Fill>) {
    let (waited_on, rest): (VecDeque<Piece>, VecDeque<Piece>) =
        queue.drain(..).partition(|piece| Arc::ptr_eq(&piece.fill, fill));
    queue.extend(waited_on);
    queue.extend(rest);
}

/// Fetches the last `TAIL_BYTES`, or more when the footer is larger, and parses the footer from them.
fn read_footer(shared: &Shared, length: u64) -> Result<(u64, Bytes, ParquetMetaData)> {
    let mut tail_start = length.saturating_sub(TAIL_BYTES);
    let mut tail = shared.get(tail_start..length)?;
    let mut reader = ParquetMetaDataReader::new().with_page_index_policy(PageIndexPolicy::Skip);
    match reader.try_parse_sized(&tail, length) {
        Err(ParquetError::NeedMoreData(needed)) => {
            tail_start = length.saturating_sub(needed as u64);
            tail = shared.get(tail_start..length)?;
            reader.try_parse_sized(&tail, length)?;
        }
        parsed => parsed?,
    }
    Ok((tail_start, tail, reader.finish()?))
}

/// Every column chunk's byte range, row-group-major, and the column count per row group.
fn chunk_ranges(footer: &ParquetMetaData, length: u64) -> Result<(usize, Vec<Range<u64>>)> {
    let column_count = footer.file_metadata().schema_descr().num_columns();
    let mut chunks = Vec::with_capacity(footer.num_row_groups() * column_count);
    for (row_group_index, row_group) in footer.row_groups().iter().enumerate() {
        if row_group.num_columns() != column_count {
            bail!("row group {row_group_index} has {} columns, not {column_count}", row_group.num_columns());
        }
        for column in row_group.columns() {
            let start = u64::try_from(column.dictionary_page_offset().unwrap_or(column.data_page_offset()))?;
            let size = u64::try_from(column.compressed_size())?;
            let end = start
                .checked_add(size)
                .filter(|end| *end <= length)
                .with_context(|| format!("row group {row_group_index}'s chunk at {start} of {size} bytes runs past the end"))?;
            chunks.push(start..end);
        }
    }
    Ok((column_count, chunks))
}

impl Shared {
    fn get(&self, range: Range<u64>) -> Result<Bytes> {
        self.get_count.fetch_add(1, Ordering::Relaxed);
        let bytes = self
            .store
            .get_range_matching(&self.object, range.clone(), &self.etag)
            .with_context(|| format!("reading bytes {range:?} of {}", self.object.url()))?;
        if bytes.len() as u64 != range.end - range.start {
            bail!("reading bytes {range:?} of {} returned {} bytes", self.object.url(), bytes.len());
        }
        self.fetched_bytes.fetch_add(bytes.len() as u64, Ordering::Relaxed);
        Ok(bytes)
    }

    fn next_piece(&self) -> Option<Piece> {
        let mut state = lock(&self.state);
        loop {
            if state.closed {
                return None;
            }
            if let Some(piece) = state.queue.pop_front() {
                return Some(piece);
            }
            state = self.work_queued.wait(state).unwrap_or_else(PoisonError::into_inner);
        }
    }

    fn fetch_pieces(&self) {
        while let Some(piece) = self.next_piece() {
            if piece.fill.cancelled.load(Ordering::Acquire) {
                continue;
            }
            // A panicking store must fail the waiting read, not leave its chunk fetching forever.
            let fetched = catch_unwind(AssertUnwindSafe(|| self.get(piece.range.clone())))
                .unwrap_or_else(|_| Err(anyhow!("a fetch thread panicked reading bytes {:?} of {}", piece.range, self.object.url())));
            let settled = match fetched {
                Err(error) => {
                    piece.fill.cancelled.store(true, Ordering::Release);
                    Some(Slot::Failed(format!("{error:#}")))
                }
                Ok(bytes) if piece.fill.piece_count == 1 => Some(Slot::Ready(bytes)),
                Ok(bytes) => piece.fill.add_piece(piece.range.start, &bytes),
            };
            if let Some(settled) = settled {
                self.settle(&piece.fill, settled);
            }
        }
    }

    fn settle(&self, fill: &Arc<Fill>, settled: Slot) {
        let mut state = lock(&self.state);
        if let Some(slot) = state.slots.get_mut(&fill.chunk)
            && matches!(slot, Slot::Fetching(owner) if Arc::ptr_eq(owner, fill))
        {
            *slot = settled;
        }
        drop(state);
        self.chunk_settled.notify_all();
    }
}

impl Fill {
    /// Copies a fetched piece into place; returns the settled slot once every piece has arrived.
    fn add_piece(&self, start: u64, bytes: &[u8]) -> Option<Slot> {
        let mut assembly = lock(&self.assembly);
        let target = start
            .checked_sub(self.start)
            .and_then(|offset| usize::try_from(offset).ok())
            .and_then(|offset| assembly.bytes.get_mut(offset..offset.checked_add(bytes.len())?));
        let Some(target) = target else {
            return Some(Slot::Failed(format!("a piece at {start} lies outside the chunk at {}", self.start)));
        };
        target.copy_from_slice(bytes);
        assembly.missing_pieces = assembly.missing_pieces.saturating_sub(1);
        (assembly.missing_pieces == 0).then(|| Slot::Ready(Bytes::from(std::mem::take(&mut assembly.bytes))))
    }
}

impl Drop for S3ParquetFile {
    fn drop(&mut self) {
        {
            let mut state = lock(&self.shared.state);
            state.closed = true;
            state.queue.clear();
        }
        self.shared.work_queued.notify_all();
        let workers = std::mem::take(self.workers.get_mut().unwrap_or_else(PoisonError::into_inner));
        for worker in workers {
            if worker.join().is_err() {
                warn!("an S3 fetch thread for {} panicked", self.shared.object.url());
            }
        }
    }
}

impl Length for S3ParquetFile {
    fn len(&self) -> u64 {
        self.length
    }
}

fn parquet_error(error: anyhow::Error) -> ParquetError {
    ParquetError::External(format!("{error:#}").into())
}

impl ChunkReader for S3ParquetFile {
    type T = bytes::buf::Reader<Bytes>;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        self.read_from(start).map(Buf::reader).map_err(parquet_error)
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        self.read_range(start, length).map_err(parquet_error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::memory::MemoryStore;
    use crate::object_store::{ObjectRef, ObjectStore, ReadOnlyStore, MIB};
    use arrow::array::{ArrayRef, Int32Array, RecordBatch};
    use arrow::datatypes::{DataType, Field, Schema};
    use bytes::Bytes;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    use parquet::arrow::{ArrowWriter, ProjectionMask};
    use parquet::file::metadata::{PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
    use parquet::file::properties::WriterProperties;
    use parquet::file::reader::{ChunkReader, Length};
    use std::sync::Arc;

    const ROW_GROUPS: usize = 6;
    const ROWS_PER_ROW_GROUP: usize = 20_000;
    const COLUMNS: usize = 12;
    const BATCH_ROWS: usize = 5_000;

    fn object() -> ObjectRef {
        ObjectRef { bucket: "bucket".into(), key: "store/genotypes_columnar.parquet".into() }
    }

    fn fixture(seed: u32) -> Bytes {
        let fields: Vec<Field> = (0..COLUMNS).map(|column| Field::new(format!("c{column}"), DataType::Int32, false)).collect();
        let schema = Arc::new(Schema::new(fields));
        let rows = (ROW_GROUPS * ROWS_PER_ROW_GROUP) as u32;
        let columns: Vec<ArrayRef> = (0..COLUMNS as u32)
            .map(|column| {
                let values = (0..rows).map(|row| (row.wrapping_mul(2_654_435_761) ^ column.wrapping_mul(0x9E37_79B9) ^ seed) as i32);
                Arc::new(Int32Array::from_iter_values(values)) as ArrayRef
            })
            .collect();
        let batch = RecordBatch::try_new(Arc::clone(&schema), columns).expect("batch");
        let properties = WriterProperties::builder()
            .set_max_row_group_row_count(Some(ROWS_PER_ROW_GROUP))
            .set_data_page_size_limit(64 * 1024)
            .set_data_page_row_count_limit(2_000)
            .set_dictionary_enabled(false)
            .build();
        let mut buffer = Vec::new();
        let mut writer = ArrowWriter::try_new(&mut buffer, schema, Some(properties)).expect("writer");
        writer.write(&batch).expect("write");
        writer.close().expect("close");
        Bytes::from(buffer)
    }

    fn footer(bytes: &Bytes) -> ParquetMetaData {
        ParquetMetaDataReader::new()
            .with_page_index_policy(PageIndexPolicy::Required)
            .parse_and_finish(bytes)
            .expect("footer")
    }

    fn stored(bytes: Bytes) -> (Arc<MemoryStore>, ReadOnlyStore) {
        let memory = Arc::new(MemoryStore::new(MIB));
        memory.put(object(), bytes);
        let store = ReadOnlyStore::new(Arc::clone(&memory) as Arc<dyn ObjectStore>);
        (memory, store)
    }

    /// Lets a test keep its own handle on the file the reader consumes.
    struct SharedFile(Arc<S3ParquetFile>);

    impl Length for SharedFile {
        fn len(&self) -> u64 {
            self.0.len()
        }
    }

    impl ChunkReader for SharedFile {
        type T = bytes::buf::Reader<Bytes>;

        fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
            self.0.get_read(start)
        }

        fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
            self.0.get_bytes(start, length)
        }
    }

    fn batches<R: ChunkReader + 'static>(reader: R, column: Option<usize>) -> Vec<RecordBatch> {
        let builder = ParquetRecordBatchReaderBuilder::try_new(reader).expect("builder").with_batch_size(BATCH_ROWS);
        let builder = match column {
            Some(column) => {
                let mask = ProjectionMask::leaves(builder.parquet_schema(), [column]);
                builder.with_projection(mask)
            }
            None => builder,
        };
        builder.build().expect("reader").collect::<Result<Vec<_>, _>>().expect("batches")
    }

    fn opened(bytes: Bytes) -> (Arc<MemoryStore>, Arc<S3ParquetFile>) {
        let (memory, store) = stored(bytes);
        let file = S3ParquetFile::open(store, object(), None).expect("open");
        (memory, Arc::new(file))
    }

    #[test]
    fn reads_back_the_same_batches_as_a_local_file() {
        let bytes = fixture(0);
        let (_memory, file) = opened(bytes.clone());
        let remote = batches(SharedFile(Arc::clone(&file)), None);
        assert_eq!(remote.len(), ROW_GROUPS * ROWS_PER_ROW_GROUP / BATCH_ROWS);
        assert_eq!(file.object(), &object());
        assert_eq!(file.len(), bytes.len() as u64);
        assert_eq!(remote, batches(bytes, None));
    }

    #[test]
    fn gets_scale_with_column_chunks_not_pages() {
        let bytes = fixture(0);
        let chunks = (ROW_GROUPS * COLUMNS) as u64;
        let data_pages: u64 = footer(&bytes)
            .offset_index()
            .expect("offset index")
            .iter()
            .flatten()
            .map(|index| index.page_locations().len() as u64)
            .sum();
        assert!(data_pages > chunks + 2, "the fixture has only {data_pages} data pages");
        assert!(bytes.len() as u64 / chunks < FETCH_PIECE_BYTES);
        let (_memory, file) = opened(bytes);
        batches(SharedFile(Arc::clone(&file)), None);
        assert!(file.get_count() <= chunks + 2, "{} GETs for {chunks} chunks", file.get_count());
        assert!(file.get_count() < data_pages);
    }

    #[test]
    fn a_projection_fetches_only_its_columns() {
        let bytes = fixture(0);
        let (_memory, file) = opened(bytes.clone());
        let projected = batches(SharedFile(Arc::clone(&file)), Some(3));
        assert_eq!(projected, batches(bytes.clone(), Some(3)));
        assert!(file.fetched_bytes() < bytes.len() as u64 / 6, "{} of {} bytes", file.fetched_bytes(), bytes.len());
    }

    #[test]
    fn cached_bytes_stay_within_two_row_groups() {
        let bytes = fixture(0);
        let largest_row_group: u64 = footer(&bytes)
            .row_groups()
            .iter()
            .map(|row_group| row_group.columns().iter().map(|column| column.byte_range().1).sum::<u64>())
            .max()
            .expect("row groups");
        let (_memory, file) = opened(bytes);
        batches(SharedFile(Arc::clone(&file)), None);
        let limit = 2 * largest_row_group + 64 * 1024;
        assert!(file.peak_cached_bytes() > largest_row_group, "{}", file.peak_cached_bytes());
        assert!(file.peak_cached_bytes() <= limit, "{} > {limit}", file.peak_cached_bytes());
    }

    #[test]
    fn a_chunk_split_into_pieces_reassembles_in_order() {
        let bytes = fixture(0);
        let piece_bytes = 7_001;
        let pieces: u64 = footer(&bytes)
            .row_groups()
            .iter()
            .flat_map(|row_group| row_group.columns())
            .map(|column| column.byte_range().1.div_ceil(piece_bytes))
            .sum();
        assert!(pieces > 4 * (ROW_GROUPS * COLUMNS) as u64, "only {pieces} pieces");
        let (_memory, store) = stored(bytes.clone());
        let file = S3ParquetFile::open(store, object(), None).expect("open").with_piece_bytes(piece_bytes);
        let file = Arc::new(file);
        assert_eq!(batches(SharedFile(Arc::clone(&file)), None), batches(bytes, None));
        // The tail overlaps the last chunks, so their pieces after its start are never fetched.
        assert!(file.get_count() <= pieces + 1, "{} GETs for {pieces} pieces", file.get_count());
        assert!(file.get_count() > pieces - 16, "{} GETs for {pieces} pieces", file.get_count());
    }

    #[test]
    fn a_footer_larger_than_the_tail_fetch_is_read_whole() {
        let schema = Arc::new(Schema::new(vec![Field::new("value", DataType::Int32, false)]));
        let values: Vec<i32> = (0..8_000).collect();
        let batch = RecordBatch::try_new(Arc::clone(&schema), vec![Arc::new(Int32Array::from(values)) as ArrayRef])
            .expect("batch");
        let properties = WriterProperties::builder().set_max_row_group_row_count(Some(10)).build();
        let mut buffer = Vec::new();
        let mut writer = ArrowWriter::try_new(&mut buffer, schema, Some(properties)).expect("writer");
        writer.write(&batch).expect("write");
        writer.close().expect("close");
        let bytes = Bytes::from(buffer);
        let footer_length = u32::from_le_bytes(bytes[bytes.len() - 8..bytes.len() - 4].try_into().expect("footer"));
        assert!(u64::from(footer_length) > 64 * 1024, "the footer is only {footer_length} bytes");
        let (_memory, file) = opened(bytes.clone());
        assert_eq!(file.get_count(), 2);
        let builder = ParquetRecordBatchReaderBuilder::try_new(SharedFile(Arc::clone(&file))).expect("builder");
        assert_eq!(file.get_count(), 2, "the builder refetched the footer");
        let remote = builder.with_batch_size(BATCH_ROWS).build().expect("reader").collect::<Result<Vec<_>, _>>();
        let remote = remote.expect("batches");
        assert_eq!(remote, batches(bytes, None));
    }

    #[test]
    fn a_replaced_object_fails_mid_read() {
        let original = fixture(0);
        let expected = batches(original.clone(), None);
        let (memory, file) = opened(original);
        let mut reader = ParquetRecordBatchReaderBuilder::try_new(SharedFile(file))
            .expect("builder")
            .with_batch_size(BATCH_ROWS)
            .build()
            .expect("reader");
        let first_row_group = ROWS_PER_ROW_GROUP / BATCH_ROWS;
        for batch in expected.iter().take(first_row_group) {
            assert_eq!(&reader.next().expect("batch").expect("read"), batch);
        }
        memory.put(object(), fixture(1));
        let mut index = first_row_group;
        let failure = loop {
            match reader.next() {
                None => panic!("the read finished from a replaced object"),
                Some(Err(error)) => break error,
                Some(Ok(batch)) => {
                    assert_eq!(batch, expected[index], "batch {index} differs from the original");
                    index += 1;
                }
            }
        };
        let message = format!("{failure:#}");
        assert!(message.contains("precondition") && message.contains(&object().url()), "{message}");
    }

    #[test]
    fn a_failing_get_fails_the_read() {
        let (memory, file) = opened(fixture(0));
        memory.fail_gets_for(&object());
        let builder = ParquetRecordBatchReaderBuilder::try_new(SharedFile(file)).expect("the footer is cached");
        // The reader keeps returning the same error after a failure, so only the first one is taken.
        let error = builder.with_batch_size(BATCH_ROWS).build().expect("reader").find_map(Result::err).expect("a read error");
        let message = format!("{error:#}");
        assert!(message.contains(&object().url()), "{message}");
    }

    #[test]
    fn an_expected_etag_mismatch_fails_at_open() {
        let (memory, store) = stored(fixture(0));
        let current = memory.head_metadata(&object()).expect("head").expect("present").etag;
        let error = S3ParquetFile::open(store.clone(), object(), Some("etag-from-before")).err().expect("mismatch");
        let message = format!("{error:#}");
        assert!(message.contains("etag-from-before") && message.contains(&current), "{message}");
        assert_eq!(memory.range_gets(), 0);
        let file = S3ParquetFile::open(store, object(), Some(&current)).expect("matching ETag");
        assert_eq!(file.etag(), current);
    }
}
