use crate::object_store::{ObjectRef, ObjectStore, GIB, MIB};
use anyhow::{anyhow, bail, Context, Result};
use bytes::Bytes;
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, SyncSender};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::thread::JoinHandle;
use tracing::warn;

/// S3's multipart rules, plus the part sizes this module aims for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PartLimits {
    /// Every part but the last must be at least this long.
    pub min_part: u64,
    /// Measured 2026-10-12: 64-89 MB/s per copy part whatever its size, so smaller parts shorten the tail.
    pub copy_part_target: u64,
    pub upload_part_target: u64,
    pub max_part: u64,
    pub max_parts: usize,
}

impl PartLimits {
    pub const S3: Self = Self {
        min_part: 5 * MIB,
        copy_part_target: GIB,
        upload_part_target: 64 * MIB,
        max_part: 5 * GIB,
        max_parts: 10_000,
    };

    fn validate(&self) -> Result<()> {
        if self.min_part == 0
            || self.upload_part_target < self.min_part
            || self.copy_part_target < 2 * self.min_part
            || self.copy_part_target > self.max_part
            || self.upload_part_target > self.max_part
        {
            bail!("inconsistent part limits {self:?}");
        }
        Ok(())
    }

    /// Copy parts are at least half their target, so these bounds give at most ~4,000 copy and
    /// 4,000 upload parts, leaving room under 10,000 for one short part per region boundary.
    /// Past ~10.7 TB the targets stop at `max_part`; whether the parts then fit is decided where
    /// they are counted, against `max_parts`.
    pub fn scaled_for(self, planned_bytes: u64) -> Result<Self> {
        let scaled = Self {
            copy_part_target: self.copy_part_target.max(planned_bytes.div_ceil(2_000)).min(self.max_part),
            upload_part_target: self.upload_part_target.max(planned_bytes.div_ceil(4_000)).min(self.max_part),
            ..self
        };
        scaled
            .validate()
            .with_context(|| format!("{planned_bytes} bytes do not fit S3's part limits"))?;
        Ok(scaled)
    }
}

/// What an upload part carries: bytes the writer produced, or a range of an input that is too
/// short to be its own copy part and is downloaded instead.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Segment {
    Bytes(Bytes),
    Fetch { input: usize, range: Range<u64> },
}

impl Segment {
    pub fn length(&self) -> u64 {
        match self {
            Segment::Bytes(bytes) => bytes.len() as u64,
            Segment::Fetch { range, .. } => range.end - range.start,
        }
    }

    /// Removes and returns the first `at` bytes; `at` is below `length()`.
    fn split_to(&mut self, at: u64) -> Segment {
        match self {
            Segment::Bytes(bytes) => Segment::Bytes(bytes.split_to(at as usize)),
            Segment::Fetch { input, range } => {
                let head = range.start..range.start + at;
                range.start += at;
                Segment::Fetch { input: *input, range: head }
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PartSpec {
    Upload(Vec<Segment>),
    Copy { input: usize, range: Range<u64> },
}

impl PartSpec {
    pub fn length(&self) -> u64 {
        match self {
            PartSpec::Upload(segments) => segments.iter().map(Segment::length).sum(),
            PartSpec::Copy { range, .. } => range.end - range.start,
        }
    }
}

/// Cuts the output stream into parts S3 accepts. A copy is held back until the next piece shows
/// whether it continues the same input range, so a region's back-to-back row groups become one
/// copy range.
pub struct PartAssembler {
    limits: PartLimits,
    pending: VecDeque<Segment>,
    pending_length: u64,
    held_copy: Option<(usize, Range<u64>)>,
}

impl PartAssembler {
    pub fn new(limits: PartLimits) -> Result<Self> {
        limits.validate()?;
        Ok(Self { limits, pending: VecDeque::new(), pending_length: 0, held_copy: None })
    }

    pub fn push_bytes(&mut self, bytes: Bytes, out: &mut Vec<PartSpec>) {
        if bytes.is_empty() {
            return;
        }
        self.release_held_copy(out);
        self.pending_length += bytes.len() as u64;
        self.pending.push_back(Segment::Bytes(bytes));
        self.emit_full_upload_parts(out);
    }

    pub fn push_copy(&mut self, input: usize, range: Range<u64>, out: &mut Vec<PartSpec>) {
        if range.is_empty() {
            return;
        }
        if let Some((held_input, held_range)) = &mut self.held_copy
            && *held_input == input
            && held_range.end == range.start
        {
            held_range.end = range.end;
            return;
        }
        self.release_held_copy(out);
        self.held_copy = Some((input, range));
    }

    pub fn finish(mut self, out: &mut Vec<PartSpec>) {
        self.release_held_copy(out);
        if self.pending_length > 0 {
            let segments = self.take_pending(self.pending_length);
            out.push(PartSpec::Upload(segments));
        }
    }

    fn emit_full_upload_parts(&mut self, out: &mut Vec<PartSpec>) {
        while self.pending_length >= self.limits.upload_part_target {
            let segments = self.take_pending(self.limits.upload_part_target);
            out.push(PartSpec::Upload(segments));
        }
    }

    fn take_pending(&mut self, length: u64) -> Vec<Segment> {
        let mut taken = Vec::new();
        let mut remaining = length.min(self.pending_length);
        while remaining > 0 {
            let Some(mut segment) = self.pending.pop_front() else { break };
            if segment.length() > remaining {
                let head = segment.split_to(remaining);
                self.pending.push_front(segment);
                segment = head;
            }
            remaining -= segment.length();
            self.pending_length -= segment.length();
            taken.push(segment);
        }
        taken
    }

    fn append_fetch(&mut self, input: usize, range: Range<u64>) {
        if !range.is_empty() {
            self.pending_length += range.end - range.start;
            self.pending.push_back(Segment::Fetch { input, range });
        }
    }

    fn release_held_copy(&mut self, out: &mut Vec<PartSpec>) {
        let Some((input, mut range)) = self.held_copy.take() else { return };
        let limits = self.limits;
        if self.pending_length > 0 && self.pending_length < limits.min_part {
            let borrowed = (limits.min_part - self.pending_length).min(range.end - range.start);
            self.append_fetch(input, range.start..range.start + borrowed);
            range.start += borrowed;
        }
        let remaining = range.end - range.start;
        if remaining < limits.min_part {
            self.append_fetch(input, range);
            self.emit_full_upload_parts(out);
            return;
        }
        if self.pending_length > 0 {
            let segments = self.take_pending(self.pending_length);
            out.push(PartSpec::Upload(segments));
        }
        let pieces = remaining.div_ceil(limits.copy_part_target);
        let mut start = range.start;
        for piece in 0..pieces {
            let length = remaining / pieces + u64::from(piece < remaining % pieces);
            out.push(PartSpec::Copy { input, range: start..start + length });
            start += length;
        }
    }
}

/// A multipart upload whose parts are all in S3, waiting to be completed.
#[derive(Debug)]
pub struct PendingUpload {
    pub object: ObjectRef,
    pub upload_id: String,
    pub parts: Vec<(i32, String)>,
    pub bytes: u64,
    pub copy_parts: usize,
    pub upload_parts: usize,
}

/// Every upload this run started and has not completed, so a failure can abort them all.
#[derive(Default)]
pub struct OpenUploads(Mutex<Vec<(ObjectRef, String)>>);

impl OpenUploads {
    fn add(&self, object: &ObjectRef, upload_id: &str) {
        self.0.lock().unwrap_or_else(PoisonError::into_inner).push((object.clone(), upload_id.to_string()));
    }

    pub fn complete<S: ObjectStore + ?Sized>(&self, store: &S, upload: &PendingUpload) -> Result<()> {
        store
            .complete_upload(&upload.object, &upload.upload_id, &upload.parts)
            .with_context(|| format!("completing {}", upload.object.url()))?;
        self.0.lock().unwrap_or_else(PoisonError::into_inner).retain(|(_, id)| *id != upload.upload_id);
        Ok(())
    }

    pub fn abort_all<S: ObjectStore + ?Sized>(&self, store: &S) {
        let open = std::mem::take(&mut *self.0.lock().unwrap_or_else(PoisonError::into_inner));
        for (object, upload_id) in open {
            if let Err(error) = store.abort_upload(&object, &upload_id) {
                warn!("could not abort the upload of {}: {error:#}; the bucket's lifecycle rule will", object.url());
            }
        }
    }
}

/// Bytes of upload parts in memory at once. A part larger than the whole budget waits until
/// the budget is empty instead of forever.
struct ByteBudget {
    capacity: u64,
    used: Mutex<u64>,
    released: Condvar,
}

impl ByteBudget {
    fn acquire(&self, bytes: u64) {
        let mut used = self.used.lock().unwrap_or_else(PoisonError::into_inner);
        while *used > 0 && *used + bytes > self.capacity {
            used = self.released.wait(used).unwrap_or_else(PoisonError::into_inner);
        }
        *used += bytes;
    }

    fn release(&self, bytes: u64) {
        let mut used = self.used.lock().unwrap_or_else(PoisonError::into_inner);
        *used = used.saturating_sub(bytes);
        self.released.notify_all();
    }
}

struct UploadJob {
    part_number: i32,
    spec: PartSpec,
    budget_bytes: u64,
}

struct UploadState {
    etags: Mutex<Vec<(i32, String)>>,
    failure: Mutex<Option<String>>,
    cancelled: AtomicBool,
    budget: ByteBudget,
}

impl UploadState {
    fn failure(&self) -> Option<String> {
        self.failure.lock().unwrap_or_else(PoisonError::into_inner).clone()
    }

    fn fail(&self, message: String) {
        self.failure.lock().unwrap_or_else(PoisonError::into_inner).get_or_insert(message);
    }
}

/// Runs one file's parts on a pool of threads: copy parts cost S3 time, not memory, so many run
/// at once, while upload parts hold their bytes and are bounded by a byte budget.
pub struct PartUploader {
    object: ObjectRef,
    upload_id: String,
    limits: PartLimits,
    parts_submitted: usize,
    copy_parts: usize,
    upload_parts: usize,
    bytes: u64,
    jobs: Option<SyncSender<UploadJob>>,
    workers: Vec<JoinHandle<()>>,
    state: Arc<UploadState>,
}

impl PartUploader {
    pub fn start<S: ObjectStore + ?Sized>(
        store: Arc<S>,
        object: ObjectRef,
        sources: Arc<Vec<ObjectRef>>,
        limits: PartLimits,
        workers: usize,
        budget_bytes: u64,
        open_uploads: &OpenUploads,
    ) -> Result<Self> {
        let upload_id = store
            .create_upload(&object)
            .with_context(|| format!("starting the upload of {}", object.url()))?;
        open_uploads.add(&object, &upload_id);
        let state = Arc::new(UploadState {
            etags: Mutex::new(Vec::new()),
            failure: Mutex::new(None),
            cancelled: AtomicBool::new(false),
            budget: ByteBudget { capacity: budget_bytes.max(1), used: Mutex::new(0), released: Condvar::new() },
        });
        let (sender, receiver) = std::sync::mpsc::sync_channel::<UploadJob>(workers.max(1));
        let receiver = Arc::new(Mutex::new(receiver));
        let mut handles = Vec::with_capacity(workers.max(1));
        for worker in 0..workers.max(1) {
            let (store, object, upload_id, sources, state, receiver) = (
                Arc::clone(&store),
                object.clone(),
                upload_id.clone(),
                Arc::clone(&sources),
                Arc::clone(&state),
                Arc::clone(&receiver),
            );
            let handle = std::thread::Builder::new()
                .name(format!("s3-part-{worker}"))
                .spawn(move || upload_worker(store.as_ref(), &object, &upload_id, &sources, &state, &receiver))
                .context("spawning an upload worker")?;
            handles.push(handle);
        }
        Ok(Self { object, upload_id, limits, parts_submitted: 0, copy_parts: 0, upload_parts: 0, bytes: 0, jobs: Some(sender), workers: handles, state })
    }

    pub fn submit(&mut self, spec: PartSpec) -> Result<()> {
        if let Some(failure) = self.state.failure() {
            bail!("{failure}");
        }
        if self.parts_submitted >= self.limits.max_parts {
            bail!("{} needs more than {} parts", self.object.url(), self.limits.max_parts);
        }
        self.parts_submitted += 1;
        let part_number = i32::try_from(self.parts_submitted).context("part number overflow")?;
        self.bytes += spec.length();
        let budget_bytes = match &spec {
            PartSpec::Upload(_) => {
                self.upload_parts += 1;
                spec.length().min(self.state.budget.capacity)
            }
            PartSpec::Copy { .. } => {
                self.copy_parts += 1;
                0
            }
        };
        self.state.budget.acquire(budget_bytes);
        self.jobs
            .as_ref()
            .context("the uploader already finished")?
            .send(UploadJob { part_number, spec, budget_bytes })
            .map_err(|_| anyhow!("the upload workers for {} stopped", self.object.url()))
    }

    pub fn finish(mut self) -> Result<PendingUpload> {
        self.jobs = None;
        for worker in std::mem::take(&mut self.workers) {
            worker.join().map_err(|_| anyhow!("an upload worker panicked"))?;
        }
        if let Some(failure) = self.state.failure() {
            bail!("{failure}");
        }
        let mut parts = std::mem::take(&mut *self.state.etags.lock().unwrap_or_else(PoisonError::into_inner));
        parts.sort_unstable_by_key(|(number, _)| *number);
        if parts.len() != self.parts_submitted {
            bail!("{} of {} parts of {} uploaded", parts.len(), self.parts_submitted, self.object.url());
        }
        Ok(PendingUpload {
            object: self.object.clone(),
            upload_id: self.upload_id.clone(),
            parts,
            bytes: self.bytes,
            copy_parts: self.copy_parts,
            upload_parts: self.upload_parts,
        })
    }
}

impl Drop for PartUploader {
    fn drop(&mut self) {
        self.state.cancelled.store(true, Ordering::Relaxed);
        self.jobs = None;
        for worker in std::mem::take(&mut self.workers) {
            if worker.join().is_err() {
                warn!("an upload worker panicked");
            }
        }
    }
}

fn upload_worker<S: ObjectStore + ?Sized>(
    store: &S,
    object: &ObjectRef,
    upload_id: &str,
    sources: &[ObjectRef],
    state: &UploadState,
    jobs: &Mutex<Receiver<UploadJob>>,
) {
    loop {
        let job = match jobs.lock().unwrap_or_else(PoisonError::into_inner).recv() {
            Ok(job) => job,
            Err(_) => return,
        };
        if !state.cancelled.load(Ordering::Relaxed) && state.failure().is_none() {
            match upload_part(store, object, upload_id, sources, &job) {
                Ok(etag) => state.etags.lock().unwrap_or_else(PoisonError::into_inner).push((job.part_number, etag)),
                Err(error) => state.fail(format!("part {} of {}: {error:#}", job.part_number, object.url())),
            }
        }
        state.budget.release(job.budget_bytes);
    }
}

fn upload_part<S: ObjectStore + ?Sized>(
    store: &S,
    object: &ObjectRef,
    upload_id: &str,
    sources: &[ObjectRef],
    job: &UploadJob,
) -> Result<String> {
    let source = |input: usize| sources.get(input).with_context(|| format!("no input {input}"));
    match &job.spec {
        PartSpec::Copy { input, range } => {
            store.upload_part_copy(object, upload_id, job.part_number, source(*input)?, range.clone())
        }
        PartSpec::Upload(segments) => {
            let mut body = Vec::with_capacity(usize::try_from(job.spec.length())?);
            for segment in segments {
                match segment {
                    Segment::Bytes(bytes) => body.extend_from_slice(bytes),
                    Segment::Fetch { input, range } => {
                        body.extend_from_slice(&store.get_range(source(*input)?, range.clone())?)
                    }
                }
            }
            store.upload_part(object, upload_id, job.part_number, Bytes::from(body))
        }
    }
}

#[cfg(test)]
mod assembler_tests {
    use super::*;

    const LIMITS: PartLimits = PartLimits {
        min_part: 100,
        copy_part_target: 1_000,
        upload_part_target: 300,
        max_part: 10_000,
        max_parts: 10_000,
    };

    fn assemble(pieces: Vec<Piece>, limits: PartLimits) -> Vec<PartSpec> {
        let mut assembler = PartAssembler::new(limits).expect("limits");
        let mut parts = Vec::new();
        for piece in pieces {
            match piece {
                Piece::Bytes(bytes) => assembler.push_bytes(bytes, &mut parts),
                Piece::Copy(input, range) => assembler.push_copy(input, range, &mut parts),
            }
        }
        assembler.finish(&mut parts);
        parts
    }

    #[derive(Clone, Debug)]
    enum Piece {
        Bytes(Bytes),
        Copy(usize, Range<u64>),
    }

    fn source_byte(input: usize, offset: u64) -> u8 {
        ((input as u64 * 131 + offset * 7) % 251) as u8
    }

    fn piece_bytes(piece: &Piece) -> Vec<u8> {
        match piece {
            Piece::Bytes(bytes) => bytes.to_vec(),
            Piece::Copy(input, range) => range.clone().map(|offset| source_byte(*input, offset)).collect(),
        }
    }

    fn part_bytes(part: &PartSpec) -> Vec<u8> {
        match part {
            PartSpec::Copy { input, range } => range.clone().map(|offset| source_byte(*input, offset)).collect(),
            PartSpec::Upload(segments) => segments
                .iter()
                .flat_map(|segment| match segment {
                    Segment::Bytes(bytes) => bytes.to_vec(),
                    Segment::Fetch { input, range } => {
                        range.clone().map(|offset| source_byte(*input, offset)).collect()
                    }
                })
                .collect(),
        }
    }

    fn assert_valid(parts: &[PartSpec], limits: PartLimits) {
        let last = parts.len().saturating_sub(1);
        for (index, part) in parts.iter().enumerate() {
            if index < last {
                assert!(part.length() >= limits.min_part, "part {index} is {} bytes: {parts:?}", part.length());
            }
            assert!(part.length() > 0, "empty part {index}");
            match part {
                PartSpec::Copy { .. } => assert!(part.length() <= limits.copy_part_target),
                PartSpec::Upload(_) => assert!(part.length() <= limits.upload_part_target),
            }
        }
    }

    #[test]
    fn a_short_header_borrows_the_head_of_the_next_copy() {
        let parts = assemble(
            vec![
                Piece::Bytes(Bytes::from_static(b"PAR1")),
                Piece::Copy(0, 0..2_500),
                Piece::Bytes(Bytes::from(vec![9u8; 10])),
            ],
            LIMITS,
        );
        assert_eq!(
            parts,
            vec![
                PartSpec::Upload(vec![
                    Segment::Bytes(Bytes::from_static(b"PAR1")),
                    Segment::Fetch { input: 0, range: 0..96 },
                ]),
                PartSpec::Copy { input: 0, range: 96..898 },
                PartSpec::Copy { input: 0, range: 898..1_699 },
                PartSpec::Copy { input: 0, range: 1_699..2_500 },
                PartSpec::Upload(vec![Segment::Bytes(Bytes::from(vec![9u8; 10]))]),
            ]
        );
    }

    #[test]
    fn contiguous_copies_from_one_input_merge() {
        let parts = assemble(vec![Piece::Copy(0, 0..400), Piece::Copy(0, 400..900)], LIMITS);
        assert_eq!(parts, vec![PartSpec::Copy { input: 0, range: 0..900 }]);
    }

    #[test]
    fn copies_shorter_than_the_minimum_are_fetched() {
        let parts = assemble(vec![Piece::Copy(0, 0..50), Piece::Copy(1, 0..30)], LIMITS);
        assert_eq!(
            parts,
            vec![PartSpec::Upload(vec![
                Segment::Fetch { input: 0, range: 0..50 },
                Segment::Fetch { input: 1, range: 0..30 },
            ])]
        );
    }

    #[test]
    fn long_literal_runs_stream_in_upload_target_parts() {
        let parts = assemble(vec![Piece::Bytes(Bytes::from(vec![1u8; 1_000]))], LIMITS);
        let lengths: Vec<u64> = parts.iter().map(PartSpec::length).collect();
        assert_eq!(lengths, vec![300, 300, 300, 100]);
    }

    #[test]
    fn random_streams_reassemble_exactly_within_the_limits() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move |bound: u64| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % bound.max(1)
        };
        for _ in 0..300 {
            let limits = PartLimits {
                min_part: 64,
                copy_part_target: 128 + next(512),
                upload_part_target: 64 + next(256),
                max_part: 1 << 20,
                max_parts: 10_000,
            };
            let mut pieces = Vec::new();
            let mut last_copy: Option<(usize, u64)> = None;
            for _ in 0..40 {
                if next(10) < 4 {
                    pieces.push(Piece::Bytes(Bytes::from(vec![next(256) as u8; next(400) as usize])));
                    last_copy = None;
                } else {
                    let (input, start) = match last_copy {
                        Some((input, end)) if next(10) < 3 => (input, end),
                        _ => (next(3) as usize, next(5_000)),
                    };
                    let length = next(1_200);
                    pieces.push(Piece::Copy(input, start..start + length));
                    last_copy = Some((input, start + length));
                }
            }
            let expected: Vec<u8> = pieces.iter().flat_map(piece_bytes).collect();
            let parts = assemble(pieces, limits);
            assert_valid(&parts, limits);
            let actual: Vec<u8> = parts.iter().flat_map(part_bytes).collect();
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn part_targets_scale_with_the_planned_size() {
        assert_eq!(PartLimits::S3.scaled_for(GIB).expect("1 GiB"), PartLimits::S3);
        let eight_tib = PartLimits::S3.scaled_for(8 * 1024 * GIB).expect("8 TiB fits");
        assert_eq!(eight_tib.copy_part_target, (8 * 1024 * GIB).div_ceil(2_000));
        assert_eq!(eight_tib.upload_part_target, (8 * 1024 * GIB).div_ceil(4_000));
        let fifty_tib = PartLimits::S3.scaled_for(50 * 1024 * GIB).expect("targets clamp instead of failing");
        assert_eq!((fifty_tib.copy_part_target, fifty_tib.upload_part_target), (5 * GIB, 5 * GIB));
    }

    #[test]
    fn scaled_for_clamps_copy_parts_at_five_gib() {
        let scaled = PartLimits::S3.scaled_for(12 * 10u64.pow(12)).expect("12 TB clamps instead of failing");
        assert_eq!(scaled.copy_part_target, 5 * GIB);
        assert_eq!(scaled.upload_part_target, (12 * 10u64.pow(12)).div_ceil(4_000));
    }
}

#[cfg(test)]
mod uploader_tests {
    use crate::memory::MemoryStore;
    use super::*;
    use std::sync::Arc;

    const LIMITS: PartLimits = PartLimits {
        min_part: 100,
        copy_part_target: 1_000,
        upload_part_target: 300,
        max_part: 10_000,
        max_parts: 10_000,
    };

    fn source(store: &MemoryStore, name: &str, length: usize) -> ObjectRef {
        let object = ObjectRef::parse(&format!("s3://bench/in/{name}")).expect("parse");
        store.put(object.clone(), Bytes::from((0..length).map(|i| (i * 7 % 251) as u8).collect::<Vec<u8>>()));
        object
    }

    fn upload(store: &Arc<MemoryStore>, parts: Vec<PartSpec>, limits: PartLimits) -> Result<PendingUpload> {
        let open = OpenUploads::default();
        let sources = Arc::new(vec![ObjectRef::parse("s3://bench/in/a").expect("parse")]);
        let destination = ObjectRef::parse("s3://bench/out/file").expect("parse");
        let mut uploader = PartUploader::start(Arc::clone(store), destination, sources, limits, 4, 1_000, &open)?;
        for part in parts {
            uploader.submit(part)?;
        }
        let pending = uploader.finish()?;
        open.complete(store.as_ref(), &pending)?;
        Ok(pending)
    }

    #[test]
    fn uploaded_parts_reassemble_the_stream() {
        let store = Arc::new(MemoryStore::new(100));
        let input = source(&store, "a", 5_000);
        let mut assembler = PartAssembler::new(LIMITS).expect("limits");
        let mut parts = Vec::new();
        assembler.push_bytes(Bytes::from_static(b"PAR1"), &mut parts);
        assembler.push_copy(0, 10..3_000, &mut parts);
        assembler.push_bytes(Bytes::from(vec![42u8; 700]), &mut parts);
        assembler.push_copy(0, 4_000..4_050, &mut parts);
        assembler.finish(&mut parts);
        let pending = upload(&store, parts, LIMITS).expect("upload");

        let mut expected = b"PAR1".to_vec();
        let source_bytes = store.object(&input).expect("source");
        expected.extend_from_slice(&source_bytes[10..3_000]);
        expected.extend_from_slice(&[42u8; 700]);
        expected.extend_from_slice(&source_bytes[4_000..4_050]);
        assert_eq!(store.object(&pending.object).expect("output").to_vec(), expected);
        assert_eq!(pending.bytes, expected.len() as u64);
        assert!(store.copy_parts() >= 3);
        assert_eq!(store.open_uploads(), 0);
    }

    #[test]
    fn a_failing_part_fails_the_upload() {
        let store = Arc::new(MemoryStore::new(100));
        source(&store, "a", 5_000);
        store.fail_part(2);
        let parts = vec![
            PartSpec::Copy { input: 0, range: 0..1_000 },
            PartSpec::Copy { input: 0, range: 1_000..2_000 },
            PartSpec::Copy { input: 0, range: 2_000..3_000 },
        ];
        let error = upload(&store, parts, LIMITS).expect_err("part 2 fails");
        assert!(format!("{error:#}").contains("part 2"), "{error:#}");
    }

    #[test]
    fn more_parts_than_allowed_is_refused() {
        let store = Arc::new(MemoryStore::new(100));
        source(&store, "a", 5_000);
        let limits = PartLimits { max_parts: 2, ..LIMITS };
        let parts = (0..3).map(|i| PartSpec::Copy { input: 0, range: i * 1_000..(i + 1) * 1_000 }).collect();
        let error = upload(&store, parts, limits).expect_err("3 parts > 2");
        assert!(format!("{error:#}").contains("more than 2 parts"), "{error:#}");
    }

    #[test]
    fn abort_all_cancels_every_open_upload() {
        let store = Arc::new(MemoryStore::new(100));
        source(&store, "a", 5_000);
        let open = OpenUploads::default();
        let sources = Arc::new(vec![ObjectRef::parse("s3://bench/in/a").expect("parse")]);
        let destination = ObjectRef::parse("s3://bench/out/file").expect("parse");
        let mut uploader =
            PartUploader::start(Arc::clone(&store), destination, sources, LIMITS, 2, 1_000, &open).expect("start");
        uploader.submit(PartSpec::Copy { input: 0, range: 0..1_000 }).expect("submit");
        drop(uploader);
        assert_eq!(store.open_uploads(), 1);
        open.abort_all(store.as_ref());
        assert_eq!(store.open_uploads(), 0);
    }
}
