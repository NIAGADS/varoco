//! BGZF output for the BCF/VCF exporters, with block compression spread over worker threads.
//!
//! Compression is ~43% of a single-threaded 82k-sample VCF export. Each staged block is compressed
//! by noodles' own `bgzf::io::Writer` on a worker and written back in block order, so the bytes
//! are exactly those the single-threaded writer produces. A virtual position needs the compressed
//! offset of its block, which is unknown while earlier blocks are still compressing; `position`
//! therefore returns a [`BlockPosition`] that `resolve` turns into a virtual position once every
//! earlier block has been written.

use noodles::bgzf;
use std::collections::VecDeque;
use std::io::{self, Write};
use std::sync::mpsc::{self, Receiver, Sender, TryRecvError};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

/// Uncompressed bytes per BGZF block. Must equal noodles-bgzf's private `MAX_BUF_SIZE` (65536 less
/// the 18-byte header, 8-byte trailer and 15 bytes of level-0 overhead): block boundaries decide
/// both the output bytes and every CSI offset, and the tests pin them against noodles' own writer.
pub(crate) const BLOCK_SIZE: usize = 65_495;

/// Blocks queued for compression before the encoding thread waits. An 82k-sample VCF record is
/// ~2.4 MB, ~36 blocks written in one burst; with only 2 per worker queued, the encoder stalled on
/// every record and 1 worker sped nothing up (13:23 vs 13:26 inline on PARCC). 256 blocks is
/// 16 MiB of staged input, several whole records.
const MAX_IN_FLIGHT_BLOCKS: usize = 256;

/// The empty block that terminates every BGZF file.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// A point in the uncompressed stream: the block it falls in and the offset within that block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BlockPosition {
    pub(crate) block: u64,
    offset: u16,
}

type Frame = io::Result<Vec<u8>>;
type Job = (Vec<u8>, Sender<Frame>);

pub(crate) struct ParallelBgzfWriter<W: Write> {
    inner: W,
    staging: Vec<u8>,
    staged_block: u64,
    written_blocks: u64,
    written_bytes: u64,
    /// Compressed start offset of each block from `first_retained_block` through
    /// `written_blocks`, the next block to be written.
    block_starts: VecDeque<u64>,
    first_retained_block: u64,
    workers: Option<Workers>,
    in_flight: VecDeque<Receiver<Frame>>,
    max_in_flight: usize,
}

impl<W: Write> ParallelBgzfWriter<W> {
    /// `worker_count` 0 compresses each block inline on the calling thread.
    pub(crate) fn new(inner: W, worker_count: usize) -> io::Result<Self> {
        Self::with_queue_depth(inner, worker_count, MAX_IN_FLIGHT_BLOCKS)
    }

    /// `max_in_flight` blocks may wait for compression before the caller blocks. Tests shrink it to
    /// make records outrun compression deterministically.
    pub(crate) fn with_queue_depth(inner: W, worker_count: usize, max_in_flight: usize) -> io::Result<Self> {
        let workers = match worker_count {
            0 => None,
            count => Some(Workers::spawn(count)?),
        };
        Ok(Self {
            inner,
            staging: Vec::with_capacity(BLOCK_SIZE),
            staged_block: 0,
            written_blocks: 0,
            written_bytes: 0,
            block_starts: VecDeque::from([0]),
            first_retained_block: 0,
            workers,
            in_flight: VecDeque::new(),
            max_in_flight,
        })
    }

    #[cfg(test)]
    pub(crate) fn get_ref(&self) -> &W {
        &self.inner
    }

    pub(crate) fn position(&self) -> BlockPosition {
        // `write` submits a block the moment it fills, so the staged length is always below
        // BLOCK_SIZE and fits the 16-bit uncompressed half of a virtual position.
        BlockPosition { block: self.staged_block, offset: self.staging.len() as u16 }
    }

    /// The virtual position of `position`, or `None` while a block before it is still in flight.
    pub(crate) fn resolve(&self, position: BlockPosition) -> io::Result<Option<bgzf::VirtualPosition>> {
        if position.block > self.written_blocks {
            return Ok(None);
        }
        let start = position
            .block
            .checked_sub(self.first_retained_block)
            .and_then(|index| usize::try_from(index).ok())
            .and_then(|index| self.block_starts.get(index))
            .copied()
            .ok_or_else(|| {
                io::Error::other(format!(
                    "BGZF block {} was released before its position was resolved",
                    position.block
                ))
            })?;
        bgzf::VirtualPosition::try_from((start, position.offset))
            .map(Some)
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
    }

    /// Forgets the start offsets of blocks before `block`; no position in them can be resolved
    /// afterwards.
    pub(crate) fn release_before(&mut self, block: u64) {
        let block = block.min(self.written_blocks);
        while self.first_retained_block < block && self.block_starts.pop_front().is_some() {
            self.first_retained_block += 1;
        }
    }

    /// Writes every staged and in-flight block, appends the BGZF EOF block, flushes the inner
    /// writer and stops the workers.
    pub(crate) fn try_finish(&mut self) -> io::Result<()> {
        self.flush()?;
        self.write_finished_frames(0)?;
        self.inner.write_all(&BGZF_EOF)?;
        self.inner.flush()?;
        if let Some(workers) = self.workers.take() {
            workers.join()?;
        }
        Ok(())
    }

    fn submit_staged_block(&mut self) -> io::Result<()> {
        let block = std::mem::replace(&mut self.staging, Vec::with_capacity(BLOCK_SIZE));
        self.staged_block += 1;
        let Some(workers) = &self.workers else {
            let frame = compress_block(&block)?;
            return self.write_frame(&frame);
        };
        let (reply, frame) = mpsc::channel();
        workers.submit((block, reply))?;
        self.in_flight.push_back(frame);
        self.write_finished_frames(self.max_in_flight)
    }

    /// Writes completed frames in block order, waiting on the oldest only while more than
    /// `keep_at_most` blocks are in flight.
    fn write_finished_frames(&mut self, keep_at_most: usize) -> io::Result<()> {
        while let Some(oldest) = self.in_flight.front() {
            let frame = if self.in_flight.len() > keep_at_most {
                oldest.recv().map_err(|_| worker_lost())?
            } else {
                match oldest.try_recv() {
                    Ok(frame) => frame,
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => return Err(worker_lost()),
                }
            };
            self.in_flight.pop_front();
            self.write_frame(&frame?)?;
        }
        Ok(())
    }

    fn write_frame(&mut self, frame: &[u8]) -> io::Result<()> {
        self.inner.write_all(frame)?;
        self.written_bytes += frame.len() as u64;
        self.written_blocks += 1;
        self.block_starts.push_back(self.written_bytes);
        Ok(())
    }
}

impl<W: Write> Write for ParallelBgzfWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let amount = (BLOCK_SIZE - self.staging.len()).min(buf.len());
        self.staging.extend_from_slice(&buf[..amount]);
        if self.staging.len() == BLOCK_SIZE {
            self.submit_staged_block()?;
        }
        Ok(amount)
    }

    /// Closes the staged block, as noodles' `flush` does. The inner writer is flushed only by
    /// `try_finish`.
    fn flush(&mut self) -> io::Result<()> {
        if self.staging.is_empty() {
            Ok(())
        } else {
            self.submit_staged_block()
        }
    }
}

fn worker_lost() -> io::Error {
    io::Error::other("a BGZF compression worker exited without returning its block")
}

struct Workers {
    jobs: Option<Sender<Job>>,
    handles: Vec<JoinHandle<()>>,
}

impl Workers {
    fn spawn(count: usize) -> io::Result<Self> {
        let (jobs, queue) = mpsc::channel::<Job>();
        let queue = Arc::new(Mutex::new(queue));
        let mut handles = Vec::with_capacity(count);
        for index in 0..count {
            let queue = Arc::clone(&queue);
            let handle = std::thread::Builder::new()
                .name(format!("bgzf-deflate-{index}"))
                .spawn(move || compress_jobs(&queue))?;
            handles.push(handle);
        }
        Ok(Self { jobs: Some(jobs), handles })
    }

    fn submit(&self, job: Job) -> io::Result<()> {
        let Some(jobs) = &self.jobs else {
            return Err(io::Error::other("the BGZF writer has already finished"));
        };
        jobs.send(job)
            .map_err(|_| io::Error::other("every BGZF compression worker has exited"))
    }

    fn join(mut self) -> io::Result<()> {
        self.jobs = None;
        for handle in self.handles {
            handle.join().map_err(|_| io::Error::other("a BGZF compression worker panicked"))?;
        }
        Ok(())
    }
}

fn compress_jobs(queue: &Mutex<Receiver<Job>>) {
    loop {
        // The guard drops at the end of this statement, so workers contend only for the next job,
        // never across a compression.
        let job = match queue.lock() {
            Ok(receiver) => receiver.recv(),
            Err(_) => return,
        };
        let Ok((block, reply)) = job else {
            return;
        };
        if reply.send(compress_block(&block)).is_err() {
            // The writer was dropped mid-stream on an error path; nothing waits for this frame.
            return;
        }
    }
}

fn compress_block(block: &[u8]) -> io::Result<Vec<u8>> {
    let mut writer = bgzf::io::Writer::new(Vec::with_capacity(block.len()));
    writer.write_all(block)?;
    writer.flush()?;
    // into_inner, not finish: finish would append an EOF block to every frame.
    let frame = writer.into_inner();
    ensure_single_frame(&frame, block.len())?;
    Ok(frame)
}

/// If noodles ever cut blocks at a size other than BLOCK_SIZE, a staged block would come back as
/// several frames and every CSI offset after it would point at the wrong record.
fn ensure_single_frame(frame: &[u8], uncompressed_len: usize) -> io::Result<()> {
    let block_size = frame
        .get(16..18)
        .and_then(|bytes| <[u8; 2]>::try_from(bytes).ok())
        .map(|bytes| usize::from(u16::from_le_bytes(bytes)) + 1);
    let isize = frame
        .len()
        .checked_sub(4)
        .and_then(|start| frame.get(start..))
        .and_then(|bytes| <[u8; 4]>::try_from(bytes).ok())
        .map(u32::from_le_bytes);
    if block_size == Some(frame.len()) && isize.map(|size| size as usize) == Some(uncompressed_len) {
        Ok(())
    } else {
        Err(io::Error::other(format!(
            "noodles-bgzf did not compress a {uncompressed_len}-byte block into exactly one BGZF \
             frame; BLOCK_SIZE no longer matches its block size"
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tab-separated, VCF-shaped text: compressible like real export output, but varied enough
    /// that every block compresses to a different size, so a block-offset mix-up cannot cancel out.
    fn vcf_like_text(target_len: usize) -> Vec<u8> {
        let mut text = Vec::with_capacity(target_len + 256);
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut position = 10_000u64;
        while text.len() < target_len {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            position += state >> 54;
            text.extend_from_slice(format!("chr22\t{position}\t.\tA\tT\t.\t.\tAC=1\tGT:DP").as_bytes());
            for sample in 0..40u64 {
                let draw = (state >> (sample % 48)) & 0xff;
                let genotype = if draw < 200 { "0/0" } else if draw < 240 { "0/1" } else { "1/1" };
                text.extend_from_slice(format!("\t{genotype}:{}", draw % 37).as_bytes());
            }
            text.push(b'\n');
        }
        text
    }

    /// Write sizes that land a write exactly on a block boundary first, then straddle, overshoot
    /// and undershoot later boundaries.
    const CHUNK_SIZES: [usize; 8] = [BLOCK_SIZE, 1, 7, 333, 4096, 70_000, BLOCK_SIZE - 1, 2];

    fn chunks(text: &[u8]) -> Vec<&[u8]> {
        let mut out = Vec::new();
        let mut offset = 0;
        for size in CHUNK_SIZES.iter().cycle() {
            if offset >= text.len() {
                break;
            }
            let end = (offset + size).min(text.len());
            out.push(&text[offset..end]);
            offset = end;
        }
        out
    }

    /// The single-threaded noodles writer the export used before: its bytes and its virtual
    /// position after every write are the contract.
    fn noodles_reference(pieces: &[&[u8]]) -> (Vec<u8>, Vec<bgzf::VirtualPosition>) {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        let mut positions = Vec::new();
        for piece in pieces {
            writer.write_all(piece).unwrap();
            positions.push(writer.virtual_position());
        }
        (writer.finish().unwrap(), positions)
    }

    fn parallel(pieces: &[&[u8]], workers: usize) -> (Vec<u8>, Vec<bgzf::VirtualPosition>) {
        let mut writer = ParallelBgzfWriter::new(Vec::new(), workers).unwrap();
        let mut positions = Vec::new();
        for piece in pieces {
            writer.write_all(piece).unwrap();
            positions.push(writer.position());
        }
        writer.try_finish().unwrap();
        let resolved = positions
            .into_iter()
            .map(|position| writer.resolve(position).unwrap().expect("every block is written after finish"))
            .collect();
        (writer.get_ref().clone(), resolved)
    }

    #[test]
    fn bytes_match_the_noodles_writer_for_every_worker_count() {
        let text = vcf_like_text(700_000);
        let pieces = chunks(&text);
        let (expected, _) = noodles_reference(&pieces);
        for workers in [0, 1, 3] {
            let (actual, _) = parallel(&pieces, workers);
            assert!(actual == expected, "{workers} workers: output differs from noodles ({} vs {} bytes)",
                actual.len(), expected.len());
        }
    }

    #[test]
    fn positions_resolve_to_the_noodles_virtual_positions() {
        let text = vcf_like_text(700_000);
        let pieces = chunks(&text);
        let (_, expected) = noodles_reference(&pieces);
        assert!(expected.iter().any(|position| position.uncompressed() == 0),
            "fixture must end a write exactly on a block boundary");
        for workers in [0, 1, 3] {
            let (_, actual) = parallel(&pieces, workers);
            assert_eq!(actual, expected, "{workers} workers");
        }
    }

    #[test]
    fn empty_stream_is_only_the_eof_block() {
        let (expected, _) = noodles_reference(&[]);
        for workers in [0, 2] {
            let (actual, _) = parallel(&[], workers);
            assert_eq!(actual, expected, "{workers} workers");
        }
    }

    #[test]
    fn a_position_is_unresolved_until_the_blocks_before_it_are_written() {
        let text = vcf_like_text(3 * BLOCK_SIZE);
        let mut writer = ParallelBgzfWriter::new(Vec::new(), 0).unwrap();
        writer.write_all(&text[..BLOCK_SIZE + 10]).unwrap();
        let in_second_block = writer.position();
        writer.write_all(&text[BLOCK_SIZE + 10..2 * BLOCK_SIZE + 10]).unwrap();
        let in_third_block = writer.position();
        assert!(writer.resolve(in_second_block).unwrap().is_some(), "block 0 is written inline");
        assert!(writer.resolve(in_third_block).unwrap().is_some(), "block 1 is written inline");
        let mut later = writer.position();
        later.block += 1;
        assert_eq!(writer.resolve(later).unwrap(), None, "block 2 is still staging");
    }

    struct FailAfter {
        remaining: usize,
    }

    impl Write for FailAfter {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if buf.len() > self.remaining {
                return Err(io::Error::other("disk full (injected)"));
            }
            self.remaining -= buf.len();
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn an_output_error_is_returned_rather_than_lost_on_a_worker() {
        let text = vcf_like_text(1_000_000);
        for workers in [0, 2] {
            let mut writer = ParallelBgzfWriter::new(FailAfter { remaining: 20_000 }, workers).unwrap();
            let result = writer.write_all(&text).and_then(|()| writer.try_finish());
            let error = result.expect_err("the injected write failure must surface");
            assert!(error.to_string().contains("disk full (injected)"), "{workers} workers: got {error}");
        }
    }
}
