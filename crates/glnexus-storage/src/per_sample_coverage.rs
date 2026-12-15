//! Per-sample binary coverage format.
//!
//! Each sample gets its own small file per chromosome, eliminating the need
//! for a merge step and enabling O(log n) queries via binary search.
//!
//! # Benefits over merged RLE format
//!
//! 1. **No merge step**: Each thread writes directly to sample files
//! 2. **O(log n) queries**: Binary search instead of full decode
//! 3. **Parallel writes**: No contention (different files per sample)
//! 4. **Low memory**: Only current sample's intervals in memory
//!
//! # File Format
//!
//! ```text
//! Header (24 bytes):
//!   magic: [u8; 8] = "GLXSMP01"
//!   chrom_id: u32
//!   sample_idx: u32
//!   interval_count: u32
//!   reserved: u32
//!
//! Intervals (12 bytes each, sorted by start):
//!   start: u32
//!   end: u32
//!   dp: u16
//!   gq: u8
//!   flags: u8
//! ```
//!
//! # Versions
//!
//! The magic selects the interval layout; older files stay readable:
//!   - `GLXSMP01` v1: 10B — start(4) end(4) dp(1) gq(1)
//!   - `GLXSMP02` v2: 11B — + flags(1)
//!   - `GLXSMP03` v3: 12B — dp widened to u16
//!   - `GLXSMP04` v4: v3 intervals + metadata trailer (current writer)
//!
//! v3 exists because real ref bands exceed 255 on deep data; the u8 `dp` saturated them,
//! corrupting AD[0] on hom-ref cells and DP. The cost is +1 byte/interval (~9%) on what is
//! ~97% of discovery write I/O — accepted deliberately for depth fidelity.
//!
//! v4 adds a trailer after the intervals:
//!
//! ```text
//!   max_width:        u32
//!   narrow_max_width: u32
//!   wide_count:       u32
//!   flags:            u32   (bit0: ends_monotonic)
//!   wide_indices:     [u32; wide_count]
//! ```
//!
//! Opening a v1-v3 file has to derive that metadata by reading every interval, which faults
//! in the whole file — a cold 25k-sample prewarm measured 369.71s of pure open cost, before
//! any genotyping. v4 reads it in O(wide_count) instead, so the mmap stays genuinely
//! demand-paged. Only the wide intervals' INDICES are stored, never copies of the intervals,
//! so the trailer cannot drift from the data it describes.
//!
//! This is a new magic rather than a reuse of the header's `reserved` u32 on purpose: a v3
//! file's zeroed `reserved` would otherwise decode as `max_width == 0`, which silently
//! under-scans every non-monotonic query instead of failing. v1-v3 files keep the scan path.
//!
//! # Directory Structure
//!
//! ```text
//! coverage/
//!   chr0/
//!     sample_00000.bin
//!     sample_00001.bin
//!     ...
//!   chr1/
//!     ...
//! ```

use anyhow::{bail, Context, Result};
use memmap2::{Mmap, MmapOptions};
use parking_lot::{Mutex, RwLock};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Intervals wider than this threshold are treated as "wide" and handled separately
/// from the binary-searchable narrow set. A value of 1024 means any gap or ref band
/// spanning more than ~1 kbp is pulled out; genomic dp=0 gap intervals can be
/// 10+ Mbp wide, which would otherwise force the non-monotonic scan to back up
/// millions of narrow intervals on every high-coordinate query.
const WIDE_THRESHOLD: u32 = 1024;

const MAGIC: &[u8; 8] = b"GLXSMP01"; // v1: 10-byte intervals (read-compat)
const MAGIC_V2: &[u8; 8] = b"GLXSMP02"; // v2: + flags(1) (read-compat)
const MAGIC_V3: &[u8; 8] = b"GLXSMP03"; // v3: dp widened u8 -> u16 (read-compat)
const MAGIC_V4: &[u8; 8] = b"GLXSMP04"; // v4: v3 intervals + metadata trailer (current writer)
const HEADER_SIZE: usize = 24;
const INTERVAL_SIZE: usize = 10; // v1: start(4) + end(4) + dp(1) + gq(1)
const INTERVAL_SIZE_V2: usize = 11; // v2: + flags(1)
const INTERVAL_SIZE_V3: usize = 12; // v3: start(4) + end(4) + dp(2) + gq(1) + flags(1)
/// Fixed part of the v4 metadata trailer: max_width(4) + narrow_max_width(4) +
/// wide_count(4) + flags(4). Followed by `wide_count` u32 interval indices.
const TRAILER_FIXED_SIZE: usize = 16;
/// v4 trailer flag bit0: interval `end`s are non-decreasing in start-order.
const TRAILER_FLAG_ENDS_MONOTONIC: u32 = 0x01;
/// flags bit0: spanning-only (a non-0/0 variant record span — counts for
/// contiguity/spanning, excluded from min_dp/min_gq, mirrors C++ spanned_by vs
/// min_ref_depth).
const SPANNING_ONLY_FLAG: u8 = 0x01;

/// On-disk interval layout for a given file magic. `dp16` selects the v3 encoding, in which
/// `dp` occupies 2 bytes and `gq`/`flags` shift right by one; v1/v2 keep a 1-byte `dp`.
/// `has_trailer` marks v4, whose overlap-safety metadata is stored after the intervals
/// instead of being recomputed by scanning them.
#[derive(Clone, Copy)]
struct IntervalLayout {
    stride: usize,
    has_flags: bool,
    dp16: bool,
    has_trailer: bool,
}

impl IntervalLayout {
    /// Decode one interval from `bytes` (at least `self.stride` long).
    fn decode(&self, bytes: &[u8]) -> Option<CoverageInterval> {
        let (dp, rest) = if self.dp16 {
            (u16::from_le_bytes(bytes.get(8..10)?.try_into().ok()?), 10)
        } else {
            (*bytes.get(8)? as u16, 9)
        };
        Some(CoverageInterval {
            start: u32::from_le_bytes(bytes.get(0..4)?.try_into().ok()?),
            end: u32::from_le_bytes(bytes.get(4..8)?.try_into().ok()?),
            dp,
            gq: *bytes.get(rest)?,
            spanning_only: self.has_flags
                && (*bytes.get(rest + 1)? & SPANNING_ONLY_FLAG) != 0,
        })
    }
}

/// Map a file magic to its interval layout, or None if unrecognized.
///
/// The magic — not a reused `reserved` field — is what gates the v4 trailer. Reading v4
/// metadata out of a v3 file would take its zeroed bytes as real values (`max_width == 0`),
/// under-scanning every non-monotonic query and silently returning wrong coverage, so the
/// two versions must never be confusable.
fn interval_layout(magic: &[u8]) -> Option<IntervalLayout> {
    if magic == MAGIC_V4 {
        Some(IntervalLayout { stride: INTERVAL_SIZE_V3, has_flags: true, dp16: true, has_trailer: true })
    } else if magic == MAGIC_V3 {
        Some(IntervalLayout { stride: INTERVAL_SIZE_V3, has_flags: true, dp16: true, has_trailer: false })
    } else if magic == MAGIC_V2 {
        Some(IntervalLayout { stride: INTERVAL_SIZE_V2, has_flags: true, dp16: false, has_trailer: false })
    } else if magic == MAGIC {
        Some(IntervalLayout { stride: INTERVAL_SIZE, has_flags: false, dp16: false, has_trailer: false })
    } else {
        None
    }
}

/// Overlap-safety metadata a reader needs before it can answer any query. Derived from the
/// intervals themselves; v4 persists it in a trailer, v1-v3 recompute it by scanning.
#[derive(Debug, Clone, PartialEq, Eq)]
struct CoverageMetadata {
    ends_monotonic: bool,
    max_width: u32,
    narrow_max_width: u32,
    wide_intervals: Vec<(u32, CoverageInterval)>,
}

/// Derive the metadata from in-memory intervals, which is what the v4 writer persists.
/// `intervals` MUST already be in on-disk (start-sorted) order — the recorded indices are
/// positions in this slice, and `ends_monotonic` is order-dependent.
///
/// This and `scan_metadata` are two implementations of one definition; the round-trip test
/// `v4_trailer_matches_the_scan_it_replaces` pins them together.
fn derive_metadata(intervals: &[CoverageInterval]) -> CoverageMetadata {
    let mut meta = CoverageMetadata {
        ends_monotonic: true,
        max_width: 0,
        narrow_max_width: 0,
        wide_intervals: Vec::new(),
    };
    let mut prev_end = 0u32;
    for (idx, iv) in intervals.iter().enumerate() {
        if idx > 0 && iv.end < prev_end {
            meta.ends_monotonic = false;
        }
        prev_end = iv.end;
        let width = iv.end.saturating_sub(iv.start);
        meta.max_width = meta.max_width.max(width);
        if width > WIDE_THRESHOLD {
            meta.wide_intervals.push((idx as u32, *iv));
        } else {
            meta.narrow_max_width = meta.narrow_max_width.max(width);
        }
    }
    meta
}

/// Flag bit used in the gq field to indicate InputNonCalled coverage.
/// When set, the ref block had GT != 0/0 (e.g., ./.) and should trigger
/// InputNonCalled no-calls at genotyping time when making 0/0 calls.
pub const INPUT_NON_CALLED_FLAG: u8 = 0x80;

/// Mask for extracting the actual GQ value (bits 0-6).
const GQ_VALUE_MASK: u8 = 0x7F;

/// Packed per-(sample,site) reference-coverage answer for the precompute grid.
/// Mirrors `query_range_with_input_non_called`'s `Option<(min_dp, gq, input_non_called)>`.
///
/// Layout (bit positions, little-end first):
///   bits  0-15: `dp`              (≤65535; the InMemory/Binary fallback carries `u32` dp,
///                                  which can exceed 255 on deep data — 16 bits prevents
///                                  silent truncation on that production-reachable path)
///   bits 16-23: `gq`              (≤255; on-disk gq is a 7-bit value after flag stripping)
///   bit     24: `input_non_called` flag
///
/// The maximum real packed value is `0x01FF_FFFF`, which is always less than the
/// `u32::MAX` sentinel — no real value can ever collide with `NONE`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct RefCov(u32);

impl RefCov {
    pub const NONE: RefCov = RefCov(u32::MAX);

    pub fn some(min_dp: u32, gq: u32, input_non_called: bool) -> RefCov {
        // dp in bits 0-15, gq in bits 16-23, input_non_called in bit 24.
        // The maximum real packed value (0x01FF_FFFF) can never reach u32::MAX,
        // so the sentinel is always collision-free.
        let dp_field = min_dp & 0xFFFF;
        let gq_field = (gq & 0xFF) << 16;
        let flag_field = (input_non_called as u32) << 24;
        RefCov(dp_field | gq_field | flag_field)
    }

    pub fn unpack(self) -> Option<(u32, u32, bool)> {
        if self.0 == u32::MAX {
            return None;
        }
        let dp = self.0 & 0xFFFF;
        let gq = (self.0 >> 16) & 0xFF;
        let inc = (self.0 >> 24) & 1 != 0;
        Some((dp, gq, inc))
    }
}

/// Coverage interval with position and quality.
///
/// The gq field uses the high bit (0x80) as an InputNonCalled flag:
/// - If (gq & 0x80) != 0: The coverage came from a ref block with GT != 0/0
/// - Actual GQ value: gq & 0x7F
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoverageInterval {
    pub start: u32,
    pub end: u32,
    /// Read depth. u16, not u8: real ref bands exceed 255 on deep data, and a u8 silently
    /// saturated them (chr19 5k: Rust emitted 255 against real CLI depths of 258-291),
    /// corrupting AD[0] on hom-ref cells and DP alike.
    pub dp: u16,
    /// GQ value with InputNonCalled flag in high bit.
    /// Use `gq_value()` to get the actual GQ, `is_input_non_called()` to check the flag.
    pub gq: u8,
    /// True for a non-0/0 variant record span: counts for the contiguity/spanning
    /// check but is excluded from min_dp/min_gq (= C++ spanned_by uses all records,
    /// min_ref_depth uses only ref-bands + 0/0-variants). dp/gq are unused (0).
    pub spanning_only: bool,
}

impl CoverageInterval {
    /// Create a new coverage interval.
    ///
    /// If `is_input_non_called` is true, the high bit of gq will be set.
    pub fn new(start: u32, end: u32, dp: u16, gq: u8, is_input_non_called: bool) -> Self {
        let encoded_gq = if is_input_non_called {
            (gq & GQ_VALUE_MASK) | INPUT_NON_CALLED_FLAG
        } else {
            gq & GQ_VALUE_MASK
        };
        Self { start, end, dp, gq: encoded_gq, spanning_only: false }
    }

    /// A spanning-only interval from a non-0/0 variant record range. dp/gq are
    /// unused (0); it fills coverage contiguity but never contributes depth.
    pub fn new_spanning_only(start: u32, end: u32) -> Self {
        Self { start, end, dp: 0, gq: 0, spanning_only: true }
    }

    /// Get the actual GQ value (0-127).
    pub fn gq_value(&self) -> u8 {
        self.gq & GQ_VALUE_MASK
    }

    /// Check if this coverage came from a ref block with GT != 0/0.
    pub fn is_input_non_called(&self) -> bool {
        (self.gq & INPUT_NON_CALLED_FLAG) != 0
    }

    /// True for a non-0/0 variant record span (contiguity-only, no depth).
    pub fn is_spanning_only(&self) -> bool {
        self.spanning_only
    }
}

// ============================================================================
// PER-SAMPLE WRITE SERIALIZATION
// ============================================================================

/// Number of write-lock shards (power of 2). A sample file is written under the
/// shard its (chrom, sample) hashes to; same file -> same shard, always.
const NUM_WRITE_LOCKS: usize = 4096;

/// Global sharded locks serializing writers to the SAME per-sample coverage file.
///
/// A sample is processed once per BED region (the region loop is sequential, samples
/// within a region run on a rayon `par_iter`), and work-stealing spreads a single
/// sample's per-region writes across different threads. Two threads can then call
/// `write_sample` for the same `sample_NNNNN.bin` at once: one mmaps the file inside
/// `read_existing_intervals` while the other `File::create`-truncates it, so the live
/// mapping's backing vanishes and the read faults with SIGBUS (signal 7) — the
/// disjoint-BED crash. Holding this lock across the read-merge-create-write critical
/// section makes same-file writes mutually exclusive (and also closes a latent
/// last-writer-wins lost-update: without it the second writer's merge would drop the
/// first's intervals). Uncontended on a contiguous/single-region BED (one writer per
/// file), so behavior there is unchanged.
static SAMPLE_WRITE_LOCKS: [Mutex<()>; NUM_WRITE_LOCKS] =
    [const { Mutex::new(()) }; NUM_WRITE_LOCKS];

/// The write lock guarding a given sample file. Same `(chrom_id, sample_idx)` always
/// maps to the same shard; distinct samples spread across shards to keep contention low.
fn sample_write_lock(chrom_id: u32, sample_idx: u32) -> &'static Mutex<()> {
    let mixed = (chrom_id as u64)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (sample_idx as u64).wrapping_mul(0xD1B5_4A32_D192_ED03);
    &SAMPLE_WRITE_LOCKS[(mixed as usize) & (NUM_WRITE_LOCKS - 1)]
}

// ============================================================================
// WRITER
// ============================================================================

/// Writer for per-sample coverage files.
///
/// Collects intervals for a single sample, sorts them, and writes to a file.
pub struct PerSampleCoverageWriter {
    output_dir: PathBuf,
}

impl PerSampleCoverageWriter {
    /// Create a new writer with the given output directory.
    pub fn new<P: AsRef<Path>>(output_dir: P) -> Result<Self> {
        let output_dir = output_dir.as_ref().to_path_buf();
        fs::create_dir_all(&output_dir)?;
        Ok(Self { output_dir })
    }

    /// Get the path for a sample's coverage file.
    fn sample_path(&self, chrom_id: u32, sample_idx: u32) -> PathBuf {
        let chrom_dir = self.output_dir.join(format!("chr{}", chrom_id));
        chrom_dir.join(format!("sample_{:05}.bin", sample_idx))
    }

    /// Read existing intervals from a coverage file.
    ///
    /// Returns empty vec if file doesn't exist or is invalid.
    fn read_existing_intervals(&self, path: &Path) -> Vec<CoverageInterval> {
        if !path.exists() {
            return Vec::new();
        }

        let file = match File::open(path) {
            Ok(f) => f,
            Err(_) => return Vec::new(),
        };

        let mmap = match unsafe { MmapOptions::new().map(&file) } {
            Ok(m) => m,
            Err(_) => return Vec::new(),
        };

        if mmap.len() < HEADER_SIZE {
            return Vec::new();
        }

        // Validate magic + resolve per-version interval layout
        let Some(layout) = interval_layout(&mmap[0..8]) else {
            return Vec::new();
        };

        let interval_count = u32::from_le_bytes(
            mmap[16..20].try_into().unwrap_or([0; 4])
        ) as usize;

        let expected_size = HEADER_SIZE + interval_count * layout.stride;
        if mmap.len() < expected_size {
            return Vec::new();
        }

        // Read all intervals
        let mut intervals = Vec::with_capacity(interval_count);
        for i in 0..interval_count {
            let offset = HEADER_SIZE + i * layout.stride;
            let Some(iv) = layout.decode(&mmap[offset..offset + layout.stride]) else {
                return Vec::new();
            };
            intervals.push(iv);
        }

        intervals
    }

    /// Write intervals for a single sample.
    ///
    /// If the file already exists, reads existing intervals and merges them
    /// with the new intervals to prevent data loss during auto-flush.
    /// Intervals are sorted by start position before writing.
    pub fn write_sample(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        mut intervals: Vec<CoverageInterval>,
    ) -> Result<u64> {
        if intervals.is_empty() {
            return Ok(0);
        }

        // Track count of NEW intervals before merging
        let new_interval_count = intervals.len() as u64;

        // Ensure chromosome directory exists
        let chrom_dir = self.output_dir.join(format!("chr{}", chrom_id));
        fs::create_dir_all(&chrom_dir)?;

        let path = self.sample_path(chrom_id, sample_idx);

        // Serialize all writers to THIS sample file for the whole read-merge-create-write
        // section. Without it, a concurrent writer's File::create truncates the file this
        // one has mmap'd in read_existing_intervals -> SIGBUS (see SAMPLE_WRITE_LOCKS).
        let _write_guard = sample_write_lock(chrom_id, sample_idx).lock();

        // If file exists, merge with existing intervals (fixes auto-flush overwrite bug)
        if path.exists() {
            let existing = self.read_existing_intervals(&path);
            if !existing.is_empty() {
                tracing::debug!(
                    "Merging {} new intervals with {} existing for sample {}",
                    intervals.len(), existing.len(), sample_idx
                );
                intervals.extend(existing);
            }
        }

        // Sort by start position
        intervals.sort_unstable_by_key(|iv| iv.start);

        let file = File::create(&path)
            .with_context(|| format!("Failed to create {}", path.display()))?;
        let mut writer = BufWriter::with_capacity(64 * 1024, file);

        // Write header (v4: v3's 12-byte intervals plus a metadata trailer)
        writer.write_all(MAGIC_V4)?;
        writer.write_all(&chrom_id.to_le_bytes())?;
        writer.write_all(&sample_idx.to_le_bytes())?;
        writer.write_all(&(intervals.len() as u32).to_le_bytes())?;
        writer.write_all(&0u32.to_le_bytes())?; // reserved

        // Write intervals (v3 encoding: dp is 2 bytes, then gq + flags)
        for iv in &intervals {
            writer.write_all(&iv.start.to_le_bytes())?;
            writer.write_all(&iv.end.to_le_bytes())?;
            writer.write_all(&iv.dp.to_le_bytes())?;
            let flags = if iv.spanning_only { SPANNING_ONLY_FLAG } else { 0 };
            writer.write_all(&[iv.gq, flags])?;
        }

        // Metadata trailer: derived here, once, from the sorted intervals so the reader does
        // not have to fault in the entire file to recompute it on every open.
        let metadata = derive_metadata(&intervals);
        writer.write_all(&metadata.max_width.to_le_bytes())?;
        writer.write_all(&metadata.narrow_max_width.to_le_bytes())?;
        writer.write_all(&(metadata.wide_intervals.len() as u32).to_le_bytes())?;
        let trailer_flags = if metadata.ends_monotonic { TRAILER_FLAG_ENDS_MONOTONIC } else { 0 };
        writer.write_all(&trailer_flags.to_le_bytes())?;
        for (idx, _) in &metadata.wide_intervals {
            writer.write_all(&idx.to_le_bytes())?;
        }

        writer.flush()?;
        // Return only the count of NEW intervals added, not the total after merge
        // This prevents inflated counts when auto-flushing causes multiple writes
        Ok(new_interval_count)
    }
}

// ============================================================================
// THREAD-LOCAL COLLECTOR
// ============================================================================

/// Collects coverage intervals during parallel discovery.
///
/// Each thread accumulates intervals in memory, then flushes to per-sample files.
/// Automatically flushes when buffer exceeds threshold to limit memory usage.
pub struct CoverageCollector {
    output_dir: PathBuf,
    /// Buffered intervals: (chrom_id, sample_idx) -> intervals
    buffers: HashMap<(u32, u32), Vec<CoverageInterval>>,
    /// Total intervals written
    total_written: u64,
    /// Current buffer size (cached for efficiency)
    current_buffer_size: usize,
    /// Flush threshold (number of intervals before auto-flush)
    flush_threshold: usize,
}

/// Default flush threshold: 100k intervals (~1MB of interval data)
const DEFAULT_FLUSH_THRESHOLD: usize = 100_000;

impl CoverageCollector {
    /// Create a new collector.
    pub fn new<P: AsRef<Path>>(output_dir: P) -> Result<Self> {
        Self::with_flush_threshold(output_dir, DEFAULT_FLUSH_THRESHOLD)
    }

    /// Create a new collector with custom flush threshold.
    pub fn with_flush_threshold<P: AsRef<Path>>(output_dir: P, flush_threshold: usize) -> Result<Self> {
        let output_dir = output_dir.as_ref().to_path_buf();
        fs::create_dir_all(&output_dir)?;
        Ok(Self {
            output_dir,
            buffers: HashMap::new(),
            total_written: 0,
            current_buffer_size: 0,
            flush_threshold,
        })
    }

    /// Add an interval for a sample. Auto-flushes when threshold is reached.
    ///
    /// A failed auto-flush is returned, not warned about: the buffered intervals are gone
    /// either way, and coverage lost here becomes missing ref-fill (no-calls) that the
    /// genotyper cannot tell apart from real no-calls — the same silent-wrong-callset
    /// failure the observation-writer finalize check exists to prevent.
    #[inline]
    pub fn add_interval(
        &mut self,
        chrom_id: u32,
        sample_idx: u32,
        interval: CoverageInterval,
    ) -> Result<()> {
        self.buffers
            .entry((chrom_id, sample_idx))
            .or_default()
            .push(interval);
        self.current_buffer_size += 1;

        // Auto-flush when threshold reached
        if self.current_buffer_size >= self.flush_threshold {
            self.flush().context("auto-flushing buffered coverage")?;
        }
        Ok(())
    }

    /// Add all of one sample's intervals in a single buffer lookup. The per-sample
    /// discovery loop pushes thousands of intervals for one (chrom_id, sample_idx);
    /// resolving the buffer once and `extend`-ing avoids re-hashing that constant key
    /// per interval. The flush threshold is checked once after the whole batch rather
    /// than per interval; `write_sample` re-reads and re-sorts whatever the file already
    /// holds, so a flush boundary changes only how many times that merge runs, not which
    /// intervals end up on disk.
    ///
    /// Returns the auto-flush error rather than warning about it — see `add_interval`.
    pub fn add_intervals(
        &mut self,
        chrom_id: u32,
        sample_idx: u32,
        intervals: impl IntoIterator<Item = CoverageInterval>,
    ) -> Result<()> {
        let buf = self.buffers.entry((chrom_id, sample_idx)).or_default();
        let before = buf.len();
        buf.extend(intervals);
        self.current_buffer_size += buf.len() - before;

        if self.current_buffer_size >= self.flush_threshold {
            self.flush().context("auto-flushing buffered coverage")?;
        }
        Ok(())
    }

    /// Flush all buffered intervals to disk and clear buffers.
    pub fn flush(&mut self) -> Result<u64> {
        if self.buffers.is_empty() {
            return Ok(0);
        }

        let writer = PerSampleCoverageWriter::new(&self.output_dir)?;
        let mut flushed = 0u64;

        // Debug: log flush details
        let num_samples = self.buffers.len();
        tracing::debug!(
            "CoverageCollector::flush: flushing {} intervals for {} samples",
            self.current_buffer_size, num_samples
        );

        for ((chrom_id, sample_idx), intervals) in self.buffers.drain() {
            let interval_count = intervals.len();
            let (min_pos, max_pos) = if intervals.is_empty() {
                (0, 0)
            } else {
                let min = intervals.iter().map(|i| i.start).min().unwrap_or(0);
                let max = intervals.iter().map(|i| i.end).max().unwrap_or(0);
                (min, max)
            };

            // Debug: log per-sample details for early samples
            if sample_idx < 5 {
                tracing::debug!(
                    "CoverageCollector::flush: sample {} writing {} intervals (range {}-{})",
                    sample_idx, interval_count, min_pos, max_pos
                );
            }

            flushed += writer.write_sample(chrom_id, sample_idx, intervals)?;
        }

        self.total_written += flushed;
        self.current_buffer_size = 0;
        Ok(flushed)
    }

    /// Finish and return total intervals written.
    pub fn finish(mut self) -> Result<u64> {
        self.flush()?;
        Ok(self.total_written)
    }

    /// Get current buffer size (number of intervals in memory).
    pub fn buffer_size(&self) -> usize {
        self.current_buffer_size
    }
}

impl Drop for CoverageCollector {
    fn drop(&mut self) {
        // Safety net: flush any remaining intervals on drop
        if self.current_buffer_size > 0 {
            tracing::warn!(
                "CoverageCollector dropped with {} unflushed intervals - flushing now",
                self.current_buffer_size
            );
            if let Err(e) = self.flush() {
                tracing::error!("Failed to flush coverage collector on drop: {}", e);
            }
        }
    }
}

// ============================================================================
// THREAD-SAFE POOL
// ============================================================================

/// Thread-safe pool of coverage collectors for parallel discovery.
///
/// Uses thread-local storage to avoid contention.
pub struct CoverageCollectorPool {
    output_dir: PathBuf,
    /// Track all collector stats
    total_intervals: std::sync::atomic::AtomicU64,
}

impl CoverageCollectorPool {
    /// Create a new pool.
    pub fn new<P: AsRef<Path>>(output_dir: P) -> Result<Self> {
        let output_dir = output_dir.as_ref().to_path_buf();
        fs::create_dir_all(&output_dir)?;
        Ok(Self {
            output_dir,
            total_intervals: std::sync::atomic::AtomicU64::new(0),
        })
    }

    /// Get the output directory.
    pub fn output_dir(&self) -> &Path {
        &self.output_dir
    }

    /// Record intervals written by a collector.
    pub fn record_written(&self, count: u64) {
        self.total_intervals
            .fetch_add(count, std::sync::atomic::Ordering::Relaxed);
    }

    /// Get total intervals written.
    pub fn total_intervals(&self) -> u64 {
        self.total_intervals.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Create a new collector for a thread.
    pub fn create_collector(&self) -> Result<CoverageCollector> {
        CoverageCollector::new(&self.output_dir)
    }
}

// ============================================================================
// READER
// ============================================================================

/// Reader for a single sample's coverage file.
struct SampleCoverageReader {
    mmap: Mmap,
    interval_count: u32,
    /// Per-file on-disk layout (v1 10B / v2 11B / v3 12B with 16-bit dp).
    layout: IntervalLayout,
    /// True when interval `end`s are non-decreasing in start-order (the common,
    /// non-overlapping case). When false, overlapping bands require a wider scan.
    ends_monotonic: bool,
    /// Max `(end - start)` over ALL bands; used to bound the scan start when ends
    /// are not monotonic (any band overlapping `qs` has `start > qs - max_width`).
    max_width: u32,
    /// Intervals whose width exceeds WIDE_THRESHOLD, stored as (on-disk index, interval).
    /// A small number of huge gap/ref intervals can inflate max_width to 10+ Mbp, causing
    /// every non-monotonic scan to back up millions of narrow intervals. We handle wide
    /// intervals separately via a tiny linear scan so that narrow_max_width stays tight.
    wide_intervals: Vec<(u32, CoverageInterval)>,
    /// Max `(end - start)` over NON-wide intervals only. Used by scan_start_for_narrow
    /// so that huge gap intervals don't force the binary search far back.
    narrow_max_width: u32,
}

impl SampleCoverageReader {
    fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path.as_ref())?;
        let mmap = unsafe { MmapOptions::new().map(&file)? };

        if mmap.len() < HEADER_SIZE {
            bail!("File too small: {}", path.as_ref().display());
        }

        // Validate magic + resolve per-version interval layout
        let layout = interval_layout(&mmap[0..8])
            .with_context(|| format!("Invalid magic in {}", path.as_ref().display()))?;

        let interval_count = u32::from_le_bytes(mmap[16..20].try_into()?);

        let expected_size = HEADER_SIZE + (interval_count as usize) * layout.stride;
        if mmap.len() < expected_size {
            bail!(
                "File truncated: expected {} bytes, got {}",
                expected_size,
                mmap.len()
            );
        }

        // v4 reads the metadata straight out of the trailer; v1-v3 have to derive it, which
        // means touching every interval — i.e. faulting in the whole file just to open it.
        // That scan is why a cold 25k prewarm measured 369.71s, and it is what the trailer
        // exists to eliminate.
        let metadata = if layout.has_trailer {
            Self::read_metadata_trailer(&mmap, &layout, interval_count, path.as_ref())?
        } else {
            Self::scan_metadata(&mmap, &layout, interval_count, path.as_ref())?
        };

        Ok(Self {
            mmap,
            interval_count,
            layout,
            ends_monotonic: metadata.ends_monotonic,
            max_width: metadata.max_width,
            wide_intervals: metadata.wide_intervals,
            narrow_max_width: metadata.narrow_max_width,
        })
    }

    /// Derive the metadata by walking every interval — the v1-v3 path, and the definition
    /// `derive_metadata` (writer side) must agree with.
    fn scan_metadata(
        mmap: &Mmap,
        layout: &IntervalLayout,
        interval_count: u32,
        path: &Path,
    ) -> Result<CoverageMetadata> {
        let mut meta = CoverageMetadata {
            ends_monotonic: true,
            max_width: 0,
            narrow_max_width: 0,
            wide_intervals: Vec::new(),
        };
        let mut prev_end = 0u32;
        for idx in 0..interval_count {
            let offset = HEADER_SIZE + (idx as usize) * layout.stride;
            let s = u32::from_le_bytes(mmap[offset..offset + 4].try_into()?);
            let e = u32::from_le_bytes(mmap[offset + 4..offset + 8].try_into()?);
            if idx > 0 && e < prev_end {
                meta.ends_monotonic = false;
            }
            prev_end = e;
            let width = e.saturating_sub(s);
            meta.max_width = meta.max_width.max(width);
            if width > WIDE_THRESHOLD {
                let iv = layout
                    .decode(&mmap[offset..offset + layout.stride])
                    .with_context(|| format!("Truncated interval {} in {}", idx, path.display()))?;
                meta.wide_intervals.push((idx, iv));
            } else {
                meta.narrow_max_width = meta.narrow_max_width.max(width);
            }
        }
        Ok(meta)
    }

    /// Read the v4 trailer: four u32 scalars followed by `wide_count` interval indices. The
    /// wide intervals themselves are NOT duplicated in the trailer — only their indices are,
    /// and each is decoded from the interval array, so the trailer cannot disagree with the
    /// data it describes. Cost is O(wide_count), not O(interval_count).
    fn read_metadata_trailer(
        mmap: &Mmap,
        layout: &IntervalLayout,
        interval_count: u32,
        path: &Path,
    ) -> Result<CoverageMetadata> {
        let trailer_start = HEADER_SIZE + (interval_count as usize) * layout.stride;
        if mmap.len() < trailer_start + TRAILER_FIXED_SIZE {
            bail!(
                "v4 coverage file {} is missing its {}-byte metadata trailer (len {}, intervals end at {})",
                path.display(),
                TRAILER_FIXED_SIZE,
                mmap.len(),
                trailer_start
            );
        }
        let u32_at = |offset: usize| -> Result<u32> {
            Ok(u32::from_le_bytes(mmap[offset..offset + 4].try_into()?))
        };
        let max_width = u32_at(trailer_start)?;
        let narrow_max_width = u32_at(trailer_start + 4)?;
        let wide_count = u32_at(trailer_start + 8)? as usize;
        let flags = u32_at(trailer_start + 12)?;

        let indices_start = trailer_start + TRAILER_FIXED_SIZE;
        let expected_len = indices_start + wide_count * 4;
        if mmap.len() < expected_len {
            bail!(
                "v4 coverage file {} declares {} wide intervals but is only {} bytes (needs {})",
                path.display(),
                wide_count,
                mmap.len(),
                expected_len
            );
        }

        let mut wide_intervals = Vec::with_capacity(wide_count);
        for slot in 0..wide_count {
            let idx = u32_at(indices_start + slot * 4)?;
            if idx >= interval_count {
                bail!(
                    "v4 coverage file {} has wide-interval index {} out of range ({} intervals)",
                    path.display(),
                    idx,
                    interval_count
                );
            }
            let offset = HEADER_SIZE + (idx as usize) * layout.stride;
            let iv = layout
                .decode(&mmap[offset..offset + layout.stride])
                .with_context(|| format!("Truncated interval {} in {}", idx, path.display()))?;
            wide_intervals.push((idx, iv));
        }

        Ok(CoverageMetadata {
            ends_monotonic: (flags & TRAILER_FLAG_ENDS_MONOTONIC) != 0,
            max_width,
            narrow_max_width,
            wide_intervals,
        })
    }

    /// Read only an interval's `start` (4 bytes) without materializing the whole
    /// CoverageInterval. The binary searches probe ~log2(interval_count) indices per
    /// query and use a single coordinate; at ~1M intervals/sample the genotype path is
    /// memory-latency-bound, so skipping the dp/gq/flags decode trims the cache-hot
    /// upper search levels. The fixed-length subslice makes the inner index bounds
    /// provable, so this lowers to a plain load with one range check.
    #[inline]
    fn start_at(&self, idx: u32) -> u32 {
        let offset = HEADER_SIZE + (idx as usize) * self.layout.stride;
        let b = &self.mmap[offset..offset + 4];
        u32::from_le_bytes([b[0], b[1], b[2], b[3]])
    }

    /// Read only an interval's `end` (4 bytes); see `start_at`.
    #[inline]
    fn end_at(&self, idx: u32) -> u32 {
        let offset = HEADER_SIZE + (idx as usize) * self.layout.stride + 4;
        let b = &self.mmap[offset..offset + 4];
        u32::from_le_bytes([b[0], b[1], b[2], b[3]])
    }

    /// Read interval at index.
    #[inline]
    fn read_interval(&self, idx: u32) -> Option<CoverageInterval> {
        if idx >= self.interval_count {
            return None;
        }

        let offset = HEADER_SIZE + (idx as usize) * self.layout.stride;
        self.layout.decode(&self.mmap[offset..offset + self.layout.stride])
    }

    /// Binary-search index of the first interval to consider when scanning for
    /// overlaps with [start, end). Factored from `get_intervals_in_range` so the
    /// scalar fold methods can call it directly without allocating a Vec.
    fn scan_start_for(&self, start: u32) -> u32 {
        if self.interval_count == 0 {
            return 0;
        }
        if self.ends_monotonic {
            // First interval with end > start.
            let mut left = 0u32;
            let mut right = self.interval_count;
            while left < right {
                let mid = left + (right - left) / 2;
                // mid < right <= interval_count, so the index is always in range; probe
                // only the 4 `end` bytes rather than decoding the whole interval.
                if self.end_at(mid) <= start {
                    left = mid + 1;
                } else {
                    right = mid;
                }
            }
            left
        } else {
            // First interval with start >= (query start - max_width). Bands
            // starting earlier than that cannot reach `start` (their end is at
            // most start + max_width). Intervals are sorted by start.
            let lower = start.saturating_sub(self.max_width);
            let mut left = 0u32;
            let mut right = self.interval_count;
            while left < right {
                let mid = left + (right - left) / 2;
                // mid is always in range; probe only the 4 `start` bytes.
                if self.start_at(mid) < lower {
                    left = mid + 1;
                } else {
                    right = mid;
                }
            }
            left
        }
    }

    /// Like `scan_start_for` but uses `narrow_max_width` instead of `max_width` in the
    /// non-monotonic fallback. Wide intervals (width > WIDE_THRESHOLD) are excluded from
    /// narrow_max_width, so this search starts much closer to the query coordinate when
    /// a few huge gap intervals would otherwise inflate the scan range by millions.
    ///
    /// Callers MUST also check `wide_intervals` separately to avoid missing overlaps with
    /// those huge bands. The narrow scan then skips any interval with width > WIDE_THRESHOLD
    /// to avoid double-processing.
    pub(crate) fn scan_start_for_narrow(&self, start: u32) -> u32 {
        if self.interval_count == 0 {
            return 0;
        }
        if self.ends_monotonic {
            // When ends are monotonic there are no overlapping bands, so wide intervals
            // cannot be skipped by the end-based search — use the same monotonic path.
            self.scan_start_for(start)
        } else {
            let lower = start.saturating_sub(self.narrow_max_width);
            let mut left = 0u32;
            let mut right = self.interval_count;
            while left < right {
                let mid = left + (right - left) / 2;
                // mid is always in range; probe only the 4 `start` bytes.
                if self.start_at(mid) < lower {
                    left = mid + 1;
                } else {
                    right = mid;
                }
            }
            left
        }
    }

    /// Intervals overlapping [start, end). Correct even when bands overlap
    /// (non-monotonic ends): the monotonic common case keeps the fast end-based
    /// binary search; otherwise the scan starts from the first band whose start
    /// is within `max_width` of the query so no overlapping band is skipped.
    fn get_intervals_in_range(&self, start: u32, end: u32) -> Vec<CoverageInterval> {
        if self.interval_count == 0 {
            return Vec::new();
        }

        // When there are no wide intervals the fast path is identical to before.
        if self.wide_intervals.is_empty() {
            let scan_start = self.scan_start_for(start);
            let mut results = Vec::new();
            for idx in scan_start..self.interval_count {
                let iv = match self.read_interval(idx) {
                    Some(iv) => iv,
                    None => break,
                };
                if iv.start >= end {
                    break;
                }
                if iv.end > start && iv.start < end {
                    results.push(iv);
                }
            }
            return results;
        }

        // Split into wide overlaps (tiny Vec scan) + narrow overlaps (binary search).
        // Merge by on-disk index to preserve the original sorted-by-start order.
        let mut wide_hits: Vec<(u32, CoverageInterval)> = self
            .wide_intervals
            .iter()
            .filter(|(_, iv)| iv.end > start && iv.start < end)
            .copied()
            .collect();

        let narrow_scan_start = self.scan_start_for_narrow(start);
        let mut narrow_hits: Vec<(u32, CoverageInterval)> = Vec::new();
        for idx in narrow_scan_start..self.interval_count {
            let iv = match self.read_interval(idx) {
                Some(iv) => iv,
                None => break,
            };
            if iv.start >= end {
                break;
            }
            if iv.end > start && iv.start < end && iv.end.saturating_sub(iv.start) <= WIDE_THRESHOLD {
                narrow_hits.push((idx, iv));
            }
        }

        // Merge both lists by index to restore on-disk (start-sorted) order.
        wide_hits.extend(narrow_hits);
        wide_hits.sort_unstable_by_key(|(idx, _)| *idx);
        wide_hits.into_iter().map(|(_, iv)| iv).collect()
    }

    /// Minimum depth and minimum GQ over the reference bands *overlapping* [start, end),
    /// ignoring gaps. Returns None when no band overlaps (mirrors C++ min_ref_depth
    /// being unset, i.e. rd < 0). Unlike `query_range`, this does NOT require
    /// contiguous coverage — a variant position (a hole between bands) does not
    /// force None as long as some band overlaps.
    fn min_dp_gq_in_range(&self, start: u32, end: u32) -> Option<(u32, u32)> {
        if self.interval_count == 0 {
            return None;
        }

        let mut min_dp_gq: Option<(u32, u32)> = None;

        // Inline min over wide overlaps first (allocation-free).
        for (_, iv) in &self.wide_intervals {
            if iv.end > start && iv.start < end && !iv.spanning_only {
                let (dp, gq) = (iv.dp as u32, iv.gq_value() as u32);
                min_dp_gq = Some(min_dp_gq.map_or((dp, gq), |(m_dp, m_gq)| (m_dp.min(dp), m_gq.min(gq))));
            }
        }

        // Narrow scan, skipping wide intervals to avoid double-processing.
        let narrow_scan_start = if self.wide_intervals.is_empty() {
            self.scan_start_for(start)
        } else {
            self.scan_start_for_narrow(start)
        };
        for idx in narrow_scan_start..self.interval_count {
            let iv = match self.read_interval(idx) {
                Some(iv) => iv,
                None => break,
            };
            if iv.start >= end {
                break;
            }
            if iv.end > start && iv.start < end && !iv.spanning_only
                && iv.end.saturating_sub(iv.start) <= WIDE_THRESHOLD
            {
                let (dp, gq) = (iv.dp as u32, iv.gq_value() as u32);
                min_dp_gq = Some(min_dp_gq.map_or((dp, gq), |(m_dp, m_gq)| (m_dp.min(dp), m_gq.min(gq))));
            }
        }
        min_dp_gq
    }

    /// Check if sample has full coverage over a range.
    /// Returns (min_dp, min_gq) if fully covered, None otherwise.
    fn query_range(&self, start: u32, end: u32) -> Option<(u32, u32)> {
        self.query_range_with_input_non_called(start, end)
            .map(|(dp, gq, _)| (dp, gq))
    }

    /// Check if sample has full coverage over a range, also returning InputNonCalled status.
    /// Returns (min_dp, min_gq, has_input_non_called) if fully covered, None otherwise.
    /// The third element is true if ANY interval in the range has the InputNonCalled flag.
    fn query_range_with_input_non_called(&self, start: u32, end: u32) -> Option<(u32, u32, bool)> {
        if self.interval_count == 0 {
            return None;
        }

        // When no wide intervals exist, use the original single-pass logic (no allocation).
        if self.wide_intervals.is_empty() {
            return self.query_range_with_input_non_called_narrow_only(start, end);
        }

        // Check whether any wide interval overlaps this query. The common case for
        // typical genomic queries (inside the dense region) is that none do, and we
        // can take the narrow-only allocation-free path. If one does overlap, we fall
        // back to collecting all overlapping intervals and re-running the two-pass logic
        // on the merged, index-sorted set (same semantics as get_intervals_in_range).
        let has_overlapping_wide = self
            .wide_intervals
            .iter()
            .any(|(_, iv)| iv.end > start && iv.start < end);

        if !has_overlapping_wide {
            // Fast path: allocation-free narrow-only scan.
            self.query_range_with_input_non_called_narrow_only(start, end)
        } else {
            // Slow path: merge wide + narrow, then run the two-pass logic on the merged set.
            let all_overlapping = self.get_intervals_in_range(start, end);
            Self::two_pass_query_on_intervals(&all_overlapping, start, end)
        }
    }

    /// The original two-pass contiguity-check logic applied to an already-collected,
    /// sorted slice of overlapping intervals.
    fn two_pass_query_on_intervals(
        intervals: &[CoverageInterval],
        start: u32,
        end: u32,
    ) -> Option<(u32, u32, bool)> {
        if intervals.is_empty() {
            return None;
        }
        // Pass 1: single depth-bearing interval covering the full range.
        for iv in intervals {
            if iv.start >= end {
                break;
            }
            if iv.end > start && iv.start < end && !iv.spanning_only && iv.start <= start && iv.end >= end {
                return Some((iv.dp as u32, iv.gq_value() as u32, iv.is_input_non_called()));
            }
        }
        // Pass 2: contiguous coverage walk.
        let mut current_end = start;
        let mut min_dp = u32::MAX;
        let mut min_gq = u32::MAX;
        let mut has_input_non_called = false;
        for iv in intervals {
            if iv.start >= end {
                break;
            }
            if !(iv.end > start && iv.start < end) {
                continue;
            }
            if iv.start > current_end {
                return None;
            }
            if !iv.spanning_only {
                min_dp = min_dp.min(iv.dp as u32);
                min_gq = min_gq.min(iv.gq_value() as u32);
                has_input_non_called = has_input_non_called || iv.is_input_non_called();
            }
            current_end = current_end.max(iv.end);
            if current_end >= end {
                if min_dp == u32::MAX {
                    return None;
                }
                return Some((min_dp, min_gq, has_input_non_called));
            }
        }
        None
    }

    /// Allocation-free two-pass query over the narrow scan only (no wide intervals).
    /// Used when there are no wide intervals at all, or when none overlap the query range.
    fn query_range_with_input_non_called_narrow_only(
        &self,
        start: u32,
        end: u32,
    ) -> Option<(u32, u32, bool)> {
        let narrow_scan_start = if self.wide_intervals.is_empty() {
            self.scan_start_for(start)
        } else {
            self.scan_start_for_narrow(start)
        };
        self.query_from_scan_start(narrow_scan_start, start, end)
    }

    /// The two-pass narrow query (Pass 1: single depth-bearing band covering the range;
    /// Pass 2: contiguity walk) starting from an explicit scan index. Factored so the
    /// forward cursor can supply the SAME `narrow_scan_start` that `scan_start_for[_narrow]`
    /// returns, guaranteeing identical results without a per-query binary search.
    fn query_from_scan_start(
        &self,
        narrow_scan_start: u32,
        start: u32,
        end: u32,
    ) -> Option<(u32, u32, bool)> {
        // Pass 1: single depth-bearing interval covering the full range. Spanning-only
        // intervals (non-0/0 variant spans) carry no depth, so they cannot satisfy
        // this fast-path.
        for idx in narrow_scan_start..self.interval_count {
            let iv = match self.read_interval(idx) {
                Some(iv) => iv,
                None => break,
            };
            if iv.start >= end {
                break;
            }
            // Skip wide intervals — they are handled via the wide_intervals Vec.
            if iv.end.saturating_sub(iv.start) > WIDE_THRESHOLD {
                continue;
            }
            if iv.end > start && iv.start < end && !iv.spanning_only && iv.start <= start && iv.end >= end {
                return Some((iv.dp as u32, iv.gq_value() as u32, iv.is_input_non_called()));
            }
        }

        // Pass 2: contiguous coverage. Spanning-only intervals fill the contiguity scan
        // (= C++ spanned_by over ALL overlapping records) but do NOT contribute
        // depth/gq/InputNonCalled (= C++ min_ref_depth over ref-bands + 0/0-variants).
        let mut current_end = start;
        let mut min_dp = u32::MAX;
        let mut min_gq = u32::MAX;
        let mut has_input_non_called = false;

        for idx in narrow_scan_start..self.interval_count {
            let iv = match self.read_interval(idx) {
                Some(iv) => iv,
                None => break,
            };
            if iv.start >= end {
                break;
            }
            // Skip wide intervals — they are handled via the wide_intervals Vec.
            if iv.end.saturating_sub(iv.start) > WIDE_THRESHOLD {
                continue;
            }
            if !(iv.end > start && iv.start < end) {
                continue;
            }
            // Genuine gap in coverage (no record — ref band or variant — reaches here)
            if iv.start > current_end {
                return None;
            }
            if !iv.spanning_only {
                min_dp = min_dp.min(iv.dp as u32);
                min_gq = min_gq.min(iv.gq_value() as u32);
                has_input_non_called = has_input_non_called || iv.is_input_non_called();
            }
            current_end = current_end.max(iv.end);

            if current_end >= end {
                // Span filled entirely by spanning-only intervals -> no ref evidence.
                if min_dp == u32::MAX {
                    return None;
                }
                return Some((min_dp, min_gq, has_input_non_called));
            }
        }

        None
    }

    /// Forward-scan this sample's coverage across `ranges` (sorted by start), writing the
    /// packed `query_range_with_input_non_called` answer per range into `out`. `cursor` is
    /// the running narrow scan-start index; it advances monotonically because the target
    /// (`scan_start_for[_narrow](start)`) is non-decreasing in `start`, so we reach the SAME
    /// index a binary search would — identical results, sequential instead of random access.
    pub(crate) fn forward_scan_ranges(&self, ranges: &[(u32, u32)], cursor: &mut u32, out: &mut [RefCov]) {
        // The cursor only moves forward (advance_cursor), which is correct for the common
        // coordinate-sorted range list. Rather than leave that a release-silent precondition
        // (an unsorted list would strand the cursor ahead and return wrong coverage), self-heal:
        // on a backward step reset the cursor to the exact binary-search scan-start.
        if self.interval_count == 0 {
            for slot in out.iter_mut() {
                *slot = RefCov::NONE;
            }
            return;
        }
        let use_narrow_width = !self.wide_intervals.is_empty();
        let mut prev_start = 0u32;
        for (slot, &(start, end)) in out.iter_mut().zip(ranges.iter()) {
            if start < prev_start {
                // Non-monotonic query: the forward-only cursor may be stranded past this
                // start's scan-start. Reset to the same index advance_cursor would reach from 0
                // (scan_start_for_narrow / scan_start_for mirror its width choice exactly).
                *cursor = if use_narrow_width {
                    self.scan_start_for_narrow(start)
                } else {
                    self.scan_start_for(start)
                };
            }
            prev_start = start;
            // Advance the cursor to the scan-start the binary search would compute.
            self.advance_cursor(cursor, start, use_narrow_width);
            // Wide intervals (if any) are handled exactly as query_range_with_input_non_called:
            // when one overlaps, fall back to the merge + two-pass over the collected set.
            let packed = if use_narrow_width
                && self.wide_intervals.iter().any(|(_, iv)| iv.end > start && iv.start < end)
            {
                let all = self.get_intervals_in_range(start, end);
                Self::two_pass_query_on_intervals(&all, start, end)
            } else {
                self.query_from_scan_start(*cursor, start, end)
            };
            *slot = match packed {
                Some((dp, gq, inc)) => RefCov::some(dp, gq, inc),
                None => RefCov::NONE,
            };
        }
    }

    /// Advance `cursor` to the first index whose `scan_start_for`/`scan_start_for_narrow`
    /// predicate holds for `start` (forward-only; the target is monotonic in `start`).
    fn advance_cursor(&self, cursor: &mut u32, start: u32, use_narrow_width: bool) {
        if self.ends_monotonic {
            // scan_start_for (monotonic): first interval with end > start.
            while *cursor < self.interval_count && self.end_at(*cursor) <= start {
                *cursor += 1;
            }
        } else {
            // scan_start_for[_narrow] (non-monotonic): first interval with start >= (query start - width).
            // use_narrow_width selects narrow_max_width (when wide intervals exist, matching
            // scan_start_for_narrow) vs max_width (no wide intervals, matching scan_start_for).
            let width = if use_narrow_width { self.narrow_max_width } else { self.max_width };
            let lower = start.saturating_sub(width);
            while *cursor < self.interval_count && self.start_at(*cursor) < lower {
                *cursor += 1;
            }
        }
    }
}

// ============================================================================
// COVERAGE STORE
// ============================================================================

/// Number of cache shards (must be power of 2 for efficient modulo).
const NUM_CACHE_SHARDS: usize = 16;

/// One shard of the reader cache: `(chrom_id, sample_idx)` -> open coverage reader.
type CoverageReaderCacheShard = HashMap<(u32, u32), Arc<SampleCoverageReader>>;

/// Store for reading per-sample coverage files.
///
/// Uses sharded caching to minimize lock contention in parallel genotyping.
/// Each shard handles a subset of samples (sample_idx % NUM_SHARDS).
pub struct PerSampleCoverageStore {
    base_dir: PathBuf,
    /// Grow-only sharded cache (one reader per sample, never evicted). Shards reduce
    /// write-lock contention while readers are first opened; once warmed, all access is
    /// concurrent read-locks. See `get_reader` for why eviction was removed.
    cache_shards: [RwLock<CoverageReaderCacheShard>; NUM_CACHE_SHARDS],
    /// Lock-free per-sample reader snapshot for the genotyped chromosome, published by
    /// `prewarm_cache` as `(chrom_id, readers-indexed-by-sample_idx)`. When present and
    /// the query's chrom matches, `query_*` index this directly — no shard `RwLock`, no
    /// key hash, and no `Arc` clone per cell (the per-cell ref-fill path runs ~once per
    /// (sample, site)). Falls back to `get_reader` when absent or for a different chrom.
    snapshot: std::sync::OnceLock<(u32, Vec<Option<Arc<SampleCoverageReader>>>)>,
}

impl PerSampleCoverageStore {
    /// Open a coverage store from a directory.
    pub fn open<P: AsRef<Path>>(base_dir: P) -> Result<Self> {
        let base_dir = base_dir.as_ref().to_path_buf();
        if !base_dir.exists() {
            bail!("Coverage directory does not exist: {}", base_dir.display());
        }

        // Initialize shards - use array::from_fn for clean initialization
        let cache_shards = std::array::from_fn(|_| RwLock::new(HashMap::new()));

        Ok(Self {
            base_dir,
            cache_shards,
            snapshot: std::sync::OnceLock::new(),
        })
    }

    /// Get the path for a sample's coverage file.
    fn sample_path(&self, chrom_id: u32, sample_idx: u32) -> PathBuf {
        self.base_dir
            .join(format!("chr{}", chrom_id))
            .join(format!("sample_{:05}.bin", sample_idx))
    }

    /// Get shard index for a sample (uses bitwise AND since NUM_CACHE_SHARDS is power of 2).
    #[inline]
    fn shard_idx(&self, sample_idx: u32) -> usize {
        (sample_idx as usize) & (NUM_CACHE_SHARDS - 1)
    }

    /// Get or open a sample reader, distinguishing "this sample has no coverage file"
    /// from "the file is there but unusable".
    ///
    /// `Ok(None)` means no file exists, which is legitimate: a sample that contributed no
    /// intervals in this region is never written (`write_sample` returns early on an empty
    /// interval list). `Err` means the file EXISTS but could not be mapped or decoded —
    /// truncated, bad magic, or an mmap failure from an exhausted `vm.max_map_count`. That
    /// distinction matters because every query path collapses a missing reader into "no
    /// coverage", which downstream is indistinguishable from real no-calls: silently
    /// swallowing the open error zeroes that sample's ref-fill calls for the whole
    /// chromosome (the same failure shape as the chr22 single-sample S3 drop).
    fn open_reader(
        &self,
        chrom_id: u32,
        sample_idx: u32,
    ) -> Result<Option<Arc<SampleCoverageReader>>> {
        let key = (chrom_id, sample_idx);
        let shard_idx = self.shard_idx(sample_idx);
        let shard = &self.cache_shards[shard_idx];

        // Check cache first (read lock - allows parallel reads)
        {
            let cache = shard.read();
            if let Some(reader) = cache.get(&key) {
                return Ok(Some(Arc::clone(reader)));
            }
        }

        // Not in cache, try to open
        let path = self.sample_path(chrom_id, sample_idx);
        if !path.exists() {
            return Ok(None);
        }

        let reader = Arc::new(
            SampleCoverageReader::open(&path)
                .with_context(|| format!("opening coverage file {}", path.display()))?,
        );

        // Add to cache (write lock - only contends with same shard)
        {
            let mut cache = shard.write();

            // Double-check: another thread may have added it while we were opening
            if let Some(existing) = cache.get(&key) {
                return Ok(Some(Arc::clone(existing)));
            }

            // Grow-only per-sample mmap cache: one reader per sample, never evicted.
            // The old "clear half the shard when it hit the cap" eviction re-opened
            // (re-mmapped) readers under THIS write lock on every miss past ~64k samples
            // (16 shards × 4000), serializing all workers hashing to the shard — a hard
            // throughput cliff above 64k. mmap pages are demand-paged and reclaimable by
            // the kernel page cache, and the backing File is dropped after mapping (no fd
            // held), so holding one mapping per sample is cheap. The only requirement is
            // vm.max_map_count >= num_samples, checked + warned in prewarm_cache.
            cache.insert(key, Arc::clone(&reader));
        }

        Ok(Some(reader))
    }

    /// Cache-or-open for the lazy query paths, whose signatures are infallible because they
    /// run once per (sample, site) cell. A real open failure cannot be propagated from here,
    /// so it is logged at ERROR rather than discarded; `prewarm_cache` is the enforcement
    /// point, and on the production path it opens every sample before any genotyping starts.
    fn get_reader(&self, chrom_id: u32, sample_idx: u32) -> Option<Arc<SampleCoverageReader>> {
        match self.open_reader(chrom_id, sample_idx) {
            Ok(reader) => reader,
            Err(e) => {
                tracing::error!(
                    "coverage file for sample {} on chrom {} exists but could not be opened \
                     ({:#}); this sample's calls in the affected range will fall back to \
                     no-coverage",
                    sample_idx,
                    chrom_id,
                    e
                );
                None
            }
        }
    }

    /// Expose scan_start_for_narrow for test verification.
    /// Returns None if the sample file does not exist.
    #[cfg(test)]
    pub(crate) fn scan_start_narrow_for_sample(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        start: u32,
    ) -> Option<u32> {
        self.get_reader(chrom_id, sample_idx)
            .map(|r| r.scan_start_for_narrow(start))
    }

    /// Get intervals in a range for a sample.
    pub fn get_intervals_in_range(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        start: u32,
        end: u32,
    ) -> Vec<CoverageInterval> {
        self.get_reader(chrom_id, sample_idx)
            .map(|r| r.get_intervals_in_range(start, end))
            .unwrap_or_default()
    }

    /// Query coverage for a sample at a range.
    ///
    /// Returns (min_dp, min_gq) if the sample has full coverage, None otherwise.
    pub fn query_range(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        start: u32,
        end: u32,
    ) -> Option<(u32, u32)> {
        if let Some((snap_chrom, readers)) = self.snapshot.get()
            && *snap_chrom == chrom_id
        {
            return readers.get(sample_idx as usize)?.as_ref()?.query_range(start, end);
        }
        self.get_reader(chrom_id, sample_idx)
            .and_then(|r| r.query_range(start, end))
    }

    /// Minimum reference-band depth and GQ over bands overlapping [start, end), ignoring
    /// gaps. None when no band overlaps. See `SampleCoverageReader::min_dp_gq_in_range`.
    pub fn min_dp_gq_in_range(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        start: u32,
        end: u32,
    ) -> Option<(u32, u32)> {
        if let Some((snap_chrom, readers)) = self.snapshot.get()
            && *snap_chrom == chrom_id
        {
            return readers.get(sample_idx as usize)?.as_ref()?.min_dp_gq_in_range(start, end);
        }
        self.get_reader(chrom_id, sample_idx)
            .and_then(|r| r.min_dp_gq_in_range(start, end))
    }

    /// Query coverage for a sample at a range, including InputNonCalled status.
    ///
    /// Returns (min_dp, min_gq, has_input_non_called) if the sample has full coverage.
    /// The third element is true if ANY interval in the range had GT != 0/0 in the input gVCF.
    /// This is used to implement GLnexus InputNonCalled logic: when making 0/0 calls,
    /// if any ref coverage came from a ./. block, the call should be ./. instead.
    pub fn query_range_with_input_non_called(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        start: u32,
        end: u32,
    ) -> Option<(u32, u32, bool)> {
        if let Some((snap_chrom, readers)) = self.snapshot.get()
            && *snap_chrom == chrom_id
        {
            return readers
                .get(sample_idx as usize)?
                .as_ref()?
                .query_range_with_input_non_called(start, end);
        }
        self.get_reader(chrom_id, sample_idx)
            .and_then(|r| r.query_range_with_input_non_called(start, end))
    }

    /// Forward-scan one sample's coverage across `ranges` (sorted by start) into `out`,
    /// the sequential-access counterpart of per-(site,sample) `query_range_with_input_non_called`.
    /// Resolves the reader the SAME way the per-cell query does (snapshot fast-path, else
    /// `get_reader`) so both paths see the identical reader for a given (chrom_id, sample_idx).
    pub fn forward_scan_sample(
        &self,
        chrom_id: u32,
        sample_idx: u32,
        ranges: &[(u32, u32)],
        out: &mut [RefCov],
    ) {
        // Snapshot fast-path (published by prewarm_cache for the genotyped chrom).
        if let Some((snap_chrom, readers)) = self.snapshot.get()
            && *snap_chrom == chrom_id
        {
            match readers.get(sample_idx as usize).and_then(|slot| slot.as_ref()) {
                Some(reader) => {
                    let mut cursor = 0u32;
                    reader.forward_scan_ranges(ranges, &mut cursor, out);
                }
                None => out.iter_mut().for_each(|slot| *slot = RefCov::NONE),
            }
            return;
        }
        // Snapshot absent / different chrom: the same fallback the per-cell path uses.
        match self.get_reader(chrom_id, sample_idx) {
            Some(reader) => {
                let mut cursor = 0u32;
                reader.forward_scan_ranges(ranges, &mut cursor, out);
            }
            None => out.iter_mut().for_each(|slot| *slot = RefCov::NONE),
        }
    }

    /// Pre-warm the cache by loading all sample readers for a chromosome.
    ///
    /// This eliminates cache misses during parallel genotyping, which can cause
    /// significant slowdowns due to lock contention and repeated file opens.
    ///
    /// Returns the number of readers loaded — samples with no coverage file at all are
    /// counted out but are not an error (see `open_reader`). A file that exists but cannot
    /// be opened IS an error and aborts here, because this is the one place on the
    /// production path that touches every sample before genotyping begins; letting it
    /// through would silently no-call that sample for the whole chromosome.
    pub fn prewarm_cache(&self, chrom_id: u32, num_samples: u32) -> Result<usize> {
        // One mmap is held per sample (grow-only cache, no eviction). If the kernel's
        // vm.max_map_count is below the sample count, later mmaps fail and those samples
        // would silently get no coverage (→ wrong genotypes), so warn loudly here.
        if let Ok(contents) = std::fs::read_to_string("/proc/sys/vm/max_map_count")
            && let Ok(limit) = contents.trim().parse::<u64>()
                && limit < num_samples as u64 + 4096 {
                    tracing::warn!(
                        "vm.max_map_count={} is below num_samples={} (+headroom); per-sample \
                         coverage mmaps may fail and yield missing coverage. Raise it, e.g. \
                         `sysctl -w vm.max_map_count={}`",
                        limit,
                        num_samples,
                        num_samples as u64 + 65536
                    );
                }
        // Opening a reader linearly scans every interval in the file to derive its
        // overlap-safety metadata (see `SampleCoverageReader::open`), so this loop reads the
        // whole coverage dataset — hundreds of GB at 80k samples. Serially it measured
        // 369.71 s for 25k samples on a cold page cache, all of it ahead of any genotyping.
        // The opens are independent, so fan them out; `collect::<Result<Vec<_>>>` over an
        // indexed parallel iterator preserves sample order, which the snapshot indexes by.
        let readers: Vec<Option<Arc<SampleCoverageReader>>> = (0..num_samples)
            .into_par_iter()
            .map(|sample_idx| self.open_reader(chrom_id, sample_idx))
            .collect::<Result<Vec<_>>>()
            .with_context(|| {
                format!(
                    "pre-warming per-sample coverage for chrom {chrom_id} ({num_samples} samples)"
                )
            })?;
        let loaded = readers.iter().filter(|reader| reader.is_some()).count();
        // Publish the lock-free snapshot for the per-cell query fast path. `set` fails
        // only if already initialized (single-chromosome store); the existing snapshot
        // stays valid, so ignoring the error is correct.
        let _ = self.snapshot.set((chrom_id, readers));
        Ok(loaded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    #[test]
    fn depth_above_255_round_trips() -> Result<()> {
        // Deep ref bands really do exceed 255 (chr19 5k: real CLI depths of 258/267/268/269/291
        // against a Rust-emitted 255 on every one). A u8 dp silently saturates them, corrupting
        // both AD[0] on hom-ref cells and DP.
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
        writer.write_sample(
            0,
            0,
            vec![
                CoverageInterval { start: 100, end: 200, dp: 291, gq: 99, spanning_only: false },
                CoverageInterval { start: 200, end: 300, dp: 65535, gq: 99, spanning_only: false },
                CoverageInterval { start: 300, end: 400, dp: 30, gq: 99, spanning_only: false },
            ],
        )?;

        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        let ivs = store.get_intervals_in_range(0, 0, 100, 400);
        assert_eq!(ivs.len(), 3);
        assert_eq!(ivs[0].dp, 291, "dp must not saturate at 255");
        assert_eq!(ivs[1].dp, 65535, "u16 max must survive");

        // The min-fold across the range must also carry the >255 value through.
        let (dp, _gq) = store.query_range(0, 0, 100, 300).unwrap();
        assert_eq!(dp, 291, "min_dp over [291, 65535] must be 291, not 255");
        Ok(())
    }

    /// Interval corpora exercising every branch the metadata derivation has: monotonic vs
    /// overlapping ends, no/one/many/all wide intervals, and a lone interval.
    fn metadata_corpora() -> Vec<(&'static str, Vec<CoverageInterval>)> {
        let w = WIDE_THRESHOLD;
        vec![
            (
                "monotonic narrow",
                vec![
                    CoverageInterval::new(100, 200, 30, 99, false),
                    CoverageInterval::new(200, 300, 25, 95, false),
                    CoverageInterval::new(400, 500, 40, 99, false),
                ],
            ),
            (
                "overlapping ends (non-monotonic)",
                vec![
                    CoverageInterval::new(100, 900, 30, 99, false),
                    CoverageInterval::new(150, 200, 25, 95, false),
                    CoverageInterval::new(160, 400, 40, 99, false),
                ],
            ),
            (
                "one wide interval among narrow",
                vec![
                    CoverageInterval::new(100, 200, 30, 99, false),
                    CoverageInterval::new(300, 300 + w + 50, 0, 0, false),
                    CoverageInterval::new(9000, 9100, 22, 88, false),
                ],
            ),
            (
                "several wide intervals",
                vec![
                    CoverageInterval::new(0, w + 1, 0, 0, false),
                    CoverageInterval::new(100, 200, 30, 99, false),
                    CoverageInterval::new(5_000, 5_000 + w * 4, 0, 0, true),
                    CoverageInterval::new(60_000, 60_000 + w * 10, 1, 2, false),
                ],
            ),
            (
                "all wide",
                vec![
                    CoverageInterval::new(0, w * 2, 0, 0, false),
                    CoverageInterval::new(w * 3, w * 9, 5, 40, false),
                ],
            ),
            ("single interval", vec![CoverageInterval::new(7, 9, 3, 30, false)]),
            (
                "exactly at the wide threshold (must count as narrow)",
                vec![CoverageInterval::new(0, w, 4, 40, false)],
            ),
        ]
    }

    /// The v4 trailer must reproduce EXACTLY what the v1-v3 open-time scan computes — it is
    /// a cache of that scan, so any disagreement is a silently wrong query. Checks all three
    /// implementations against each other: the writer-side `derive_metadata`, the trailer
    /// read back off disk, and the scan re-run over the same bytes.
    #[test]
    fn v4_trailer_matches_the_scan_it_replaces() -> Result<()> {
        for (name, intervals) in metadata_corpora() {
            let temp_dir = TempDir::new()?;
            let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
            writer.write_sample(0, 0, intervals.clone())?;

            let path = temp_dir.path().join("chr0").join("sample_00000.bin");
            let file = File::open(&path)?;
            let mmap = unsafe { MmapOptions::new().map(&file)? };
            let layout = interval_layout(&mmap[0..8]).expect("v4 magic");
            assert!(layout.has_trailer, "{name}: writer must emit v4");
            let count = u32::from_le_bytes(mmap[16..20].try_into()?);

            let from_trailer =
                SampleCoverageReader::read_metadata_trailer(&mmap, &layout, count, &path)?;
            let from_scan = SampleCoverageReader::scan_metadata(&mmap, &layout, count, &path)?;

            // write_sample sorts before writing, so derive from the same order it wrote.
            let mut sorted = intervals.clone();
            sorted.sort_unstable_by_key(|iv| iv.start);
            let from_derive = derive_metadata(&sorted);

            assert_eq!(from_trailer, from_scan, "{name}: trailer must equal the scan");
            assert_eq!(from_derive, from_scan, "{name}: writer must equal the scan");
        }
        Ok(())
    }

    /// Write the same intervals in the pre-trailer v3 layout, byte for byte as the old writer
    /// did, so back-compat is tested against a real v3 file rather than a v4 file in disguise.
    fn write_v3_sample(dir: &Path, chrom_id: u32, sample_idx: u32, intervals: &[CoverageInterval]) {
        let mut sorted = intervals.to_vec();
        sorted.sort_unstable_by_key(|iv| iv.start);
        let chrom_dir = dir.join(format!("chr{chrom_id}"));
        fs::create_dir_all(&chrom_dir).expect("chrom dir");
        let mut bytes = Vec::new();
        bytes.extend_from_slice(MAGIC_V3);
        bytes.extend_from_slice(&chrom_id.to_le_bytes());
        bytes.extend_from_slice(&sample_idx.to_le_bytes());
        bytes.extend_from_slice(&(sorted.len() as u32).to_le_bytes());
        bytes.extend_from_slice(&0u32.to_le_bytes()); // reserved
        for iv in &sorted {
            bytes.extend_from_slice(&iv.start.to_le_bytes());
            bytes.extend_from_slice(&iv.end.to_le_bytes());
            bytes.extend_from_slice(&iv.dp.to_le_bytes());
            bytes.push(iv.gq);
            bytes.push(if iv.spanning_only { SPANNING_ONLY_FLAG } else { 0 });
        }
        fs::write(chrom_dir.join(format!("sample_{sample_idx:05}.bin")), bytes).expect("write v3");
    }

    /// A coverage directory written by an older binary (v3, no trailer) must keep answering
    /// every query path identically to the v4 file the current writer produces. This is the
    /// mixed-version case: a resumed run, or a hand-assembled shard directory.
    #[test]
    fn v3_files_stay_readable_and_answer_identically_to_v4() -> Result<()> {
        for (name, intervals) in metadata_corpora() {
            let v3_dir = TempDir::new()?;
            let v4_dir = TempDir::new()?;
            write_v3_sample(v3_dir.path(), 0, 0, &intervals);
            PerSampleCoverageWriter::new(v4_dir.path())?.write_sample(0, 0, intervals.clone())?;

            let v3 = PerSampleCoverageStore::open(v3_dir.path())?;
            let v4 = PerSampleCoverageStore::open(v4_dir.path())?;

            let max_end = intervals.iter().map(|iv| iv.end).max().unwrap_or(0);
            let step = (max_end / 40).max(1);
            let mut probes = 0;
            for start in (0..=max_end + 2 * step).step_by(step as usize) {
                for width in [1u32, 7, step, step * 3] {
                    let end = start + width;
                    assert_eq!(
                        v3.query_range(0, 0, start, end),
                        v4.query_range(0, 0, start, end),
                        "{name}: query_range disagreed on [{start}, {end})"
                    );
                    assert_eq!(
                        v3.min_dp_gq_in_range(0, 0, start, end),
                        v4.min_dp_gq_in_range(0, 0, start, end),
                        "{name}: min_dp_gq_in_range disagreed on [{start}, {end})"
                    );
                    assert_eq!(
                        v3.query_range_with_input_non_called(0, 0, start, end),
                        v4.query_range_with_input_non_called(0, 0, start, end),
                        "{name}: input_non_called query disagreed on [{start}, {end})"
                    );
                    assert_eq!(
                        v3.get_intervals_in_range(0, 0, start, end),
                        v4.get_intervals_in_range(0, 0, start, end),
                        "{name}: get_intervals_in_range disagreed on [{start}, {end})"
                    );
                    probes += 1;
                }
            }
            assert!(probes > 0, "{name}: corpus produced no probes");
        }
        Ok(())
    }

    /// A v4 file whose trailer was lost (truncated write, partial copy) must be rejected, not
    /// read as if the intervals were all narrow and monotonic — that would silently
    /// under-scan every overlapping query.
    #[test]
    fn v4_file_missing_its_trailer_is_rejected() -> Result<()> {
        let temp_dir = TempDir::new()?;
        PerSampleCoverageWriter::new(temp_dir.path())?.write_sample(
            0,
            0,
            vec![CoverageInterval::new(100, 200, 30, 99, false)],
        )?;
        let path = temp_dir.path().join("chr0").join("sample_00000.bin");
        let full = fs::read(&path)?;
        // Keep header + intervals, drop the trailer entirely.
        fs::write(&path, &full[..HEADER_SIZE + INTERVAL_SIZE_V3])?;

        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        let err = store
            .prewarm_cache(0, 1)
            .expect_err("a v4 file without its trailer must not open");
        assert!(
            format!("{err:#}").contains("trailer"),
            "error must name the missing trailer, got: {err:#}"
        );
        Ok(())
    }

    /// A sample that contributed no intervals in this region is never written at all
    /// (`write_sample` returns early on an empty list), so an absent file is legitimate:
    /// prewarm must succeed and simply not count it.
    #[test]
    fn prewarm_treats_absent_sample_file_as_no_coverage() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
        writer.write_sample(
            0,
            0,
            vec![CoverageInterval::new(100, 200, 30, 99, false)],
        )?;
        // sample 1 is deliberately never written.

        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        let loaded = store.prewarm_cache(0, 2)?;

        assert_eq!(loaded, 1, "only the written sample has a reader");
        assert!(store.query_range(0, 0, 100, 200).is_some());
        assert!(
            store.query_range(0, 1, 100, 200).is_none(),
            "absent file reads as no coverage"
        );
        Ok(())
    }

    /// A file that EXISTS but cannot be decoded is data loss, not "no coverage": every
    /// query path collapses a missing reader into no-coverage, which the genotyper cannot
    /// tell apart from real no-calls. Prewarm must abort rather than silently no-call the
    /// sample for the whole chromosome.
    #[test]
    fn prewarm_fails_on_unreadable_sample_file() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
        writer.write_sample(
            0,
            0,
            vec![CoverageInterval::new(100, 200, 30, 99, false)],
        )?;
        writer.write_sample(
            0,
            1,
            vec![CoverageInterval::new(100, 200, 30, 99, false)],
        )?;

        // Truncate sample 1 mid-interval: header claims one interval, the bytes are gone.
        let victim = temp_dir.path().join("chr0").join("sample_00001.bin");
        let truncated = fs::read(&victim)?[..HEADER_SIZE + 2].to_vec();
        fs::write(&victim, truncated)?;

        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        let err = store
            .prewarm_cache(0, 2)
            .expect_err("a truncated coverage file must abort the prewarm");
        let rendered = format!("{err:#}");
        assert!(
            rendered.contains("sample_00001.bin"),
            "error must name the offending file, got: {rendered}"
        );
        Ok(())
    }

    #[test]
    fn test_write_and_read_sample() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        let intervals = vec![
            CoverageInterval { start: 100, end: 200, dp: 30, gq: 99, spanning_only: false },
            CoverageInterval { start: 200, end: 300, dp: 25, gq: 95, spanning_only: false },
            CoverageInterval { start: 500, end: 600, dp: 40, gq: 99, spanning_only: false },
        ];

        writer.write_sample(1, 42, intervals.clone())?;

        // Read back
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // Query overlapping range
        let result = store.get_intervals_in_range(1, 42, 150, 250);
        assert_eq!(result.len(), 2);
        assert_eq!(result[0].start, 100);
        assert_eq!(result[1].start, 200);

        // Query full coverage
        let (dp, gq) = store.query_range(1, 42, 100, 300).unwrap();
        assert_eq!(dp, 25); // min of 30, 25
        assert_eq!(gq, 95); // min of 99, 95

        // Query gap (should return None)
        assert!(store.query_range(1, 42, 300, 500).is_none());

        Ok(())
    }

    #[test]
    fn spanning_only_flag_round_trips() {
        let temp_dir = TempDir::new().unwrap();
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).unwrap();
        let intervals = vec![
            CoverageInterval::new(100, 103, 12, 30, false), // normal ref band
            CoverageInterval::new_spanning_only(103, 104),   // non-0/0 variant span
        ];
        writer.write_sample(0, 0, intervals).unwrap();

        let store = PerSampleCoverageStore::open(temp_dir.path()).unwrap();
        let got = store.get_intervals_in_range(0, 0, 100, 104);
        assert_eq!(got.len(), 2);
        let normal = got.iter().find(|iv| iv.start == 100).unwrap();
        let span = got.iter().find(|iv| iv.start == 103).unwrap();
        assert!(!normal.is_spanning_only(), "ref band is not spanning-only");
        assert!(span.is_spanning_only(), "variant span must round-trip as spanning-only");
    }

    #[test]
    fn spanning_only_fills_gap_but_not_depth() {
        // Ref band [100,103) dp12 + a non-0/0 variant span [103,104). C++ spans the
        // site (ref band + adjacent variant), depth = ref band only (12).
        let temp_dir = TempDir::new().unwrap();
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).unwrap();
        writer.write_sample(0, 0, vec![
            CoverageInterval::new(100, 103, 12, 30, false),
            CoverageInterval::new_spanning_only(103, 104),
        ]).unwrap();
        let store = PerSampleCoverageStore::open(temp_dir.path()).unwrap();

        // Contiguity is filled by the spanning-only interval; depth is the ref band's.
        let (dp, gq) = store.query_range(0, 0, 100, 104).expect("spanned via variant span");
        assert_eq!(dp, 12, "min_dp excludes the spanning-only interval");
        assert_eq!(gq, 30);
    }

    #[test]
    fn spanning_only_excluded_from_min_even_if_lower() {
        // A spanning-only interval with an artificially LOW dp (3) must be excluded
        // from min_dp — proving exclusion is by flag, not because dp happens to be 0.
        let temp_dir = TempDir::new().unwrap();
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).unwrap();
        writer.write_sample(0, 0, vec![
            CoverageInterval { start: 100, end: 103, dp: 12, gq: 30, spanning_only: false },
            CoverageInterval { start: 103, end: 106, dp: 3, gq: 9, spanning_only: true },
        ]).unwrap();
        let store = PerSampleCoverageStore::open(temp_dir.path()).unwrap();

        assert_eq!(store.query_range(0, 0, 100, 106).map(|(dp, _)| dp), Some(12));
        assert_eq!(store.min_dp_gq_in_range(0, 0, 100, 106).map(|(dp, _)| dp), Some(12));
    }

    #[test]
    fn all_spanning_only_span_has_no_depth() {
        // A span covered ONLY by spanning-only intervals has no ref evidence -> None
        // (= C++ min_ref_depth = -1 FAIL), so the genotyper leaves it MISSING.
        let temp_dir = TempDir::new().unwrap();
        let writer = PerSampleCoverageWriter::new(temp_dir.path()).unwrap();
        writer.write_sample(0, 0, vec![
            CoverageInterval::new_spanning_only(100, 104),
        ]).unwrap();
        let store = PerSampleCoverageStore::open(temp_dir.path()).unwrap();

        assert!(store.query_range(0, 0, 100, 104).is_none());
        assert_eq!(store.min_dp_gq_in_range(0, 0, 100, 104).map(|(dp, _)| dp), None);
    }

    #[test]
    fn test_min_dp_gq_in_range_ignores_gaps_takes_min() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        // dp=0 band between higher bands; a true gap [20,30) has no band.
        let intervals = vec![
            CoverageInterval { start: 0, end: 10, dp: 5, gq: 50, spanning_only: false },
            CoverageInterval { start: 10, end: 20, dp: 0, gq: 0, spanning_only: false },
            CoverageInterval { start: 30, end: 40, dp: 8, gq: 80, spanning_only: false },
        ];
        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // Spans the zero band -> min over overlapping bands = 0; gap [20,30) ignored.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 5, 35).map(|(dp, _)| dp), Some(0));
        // Only the first band overlaps -> 5.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 0, 8).map(|(dp, _)| dp), Some(5));
        // No band overlaps -> None (mirrors C++ rd < 0, gate passes).
        assert_eq!(store.min_dp_gq_in_range(0, 0, 100, 110).map(|(dp, _)| dp), None);
        Ok(())
    }

    // FORMAT GQ at a site with no variant record is the MIN GQ over every overlapping band
    // (genotyper_utils.h:951-958), which need not be the band holding the min depth.
    #[test]
    fn test_min_dp_gq_in_range_takes_each_minimum_independently() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
        let intervals = vec![
            CoverageInterval::new(0, 10, 5, 80, false),
            CoverageInterval::new(10, 20, 9, 12, false),
            CoverageInterval::new(20, 30, 7, 40, true),
            CoverageInterval::new_spanning_only(30, 40),
        ];
        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        assert_eq!(store.min_dp_gq_in_range(0, 0, 0, 20), Some((5, 12)));
        // The InputNonCalled flag bit is not part of the GQ; spanning-only spans carry neither.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 25, 40), Some((7, 40)));
        assert_eq!(store.min_dp_gq_in_range(0, 0, 32, 38), None);
        Ok(())
    }

    #[test]
    fn test_min_dp_gq_in_range_overlapping_bands_non_monotonic() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        // A wide low band whose end (200) is greater than the next band's end
        // (130) -> ends NOT monotonic. A later dp=5 band (250,270) starts well
        // past the wide band's end. The pre-fix end-based binary search can land
        // past the wide dp=0 band and wrongly skip it.
        let intervals = vec![
            CoverageInterval { start: 100, end: 200, dp: 0, gq: 0, spanning_only: false },
            CoverageInterval { start: 110, end: 130, dp: 5, gq: 50, spanning_only: false },
            CoverageInterval { start: 250, end: 270, dp: 5, gq: 50, spanning_only: false },
        ];
        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // [120,125) overlaps the wide dp=0 band and the first dp=5 band -> min = 0.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 120, 125).map(|(dp, _)| dp), Some(0));
        // get_intervals_in_range must include the wide band that starts at 100.
        let ivs = store.get_intervals_in_range(0, 0, 120, 125);
        assert!(ivs.iter().any(|iv| iv.start == 100 && iv.dp == 0));

        // Reverse direction: the widened scan must not over-collect. A window
        // overlapping ONLY the later dp=5 band (250,270) must exclude the wide
        // dp=0 band (which ends at 200) -> min = 5.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 255, 265).map(|(dp, _)| dp), Some(5));
        let high_only = store.get_intervals_in_range(0, 0, 255, 265);
        assert!(!high_only.iter().any(|iv| iv.start == 100));
        // A window past every band overlaps nothing -> None.
        assert_eq!(store.min_dp_gq_in_range(0, 0, 305, 310).map(|(dp, _)| dp), None);
        Ok(())
    }

    #[test]
    fn test_query_range_overlapping_bands_takes_correct_min() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        // Long dp=0 band fully covering the query, plus short higher bands -> ends
        // non-monotonic (300,120,140). query_range must report the dp=0 minimum;
        // pre-fix it skipped the long band and wrongly reported 5.
        let intervals = vec![
            CoverageInterval { start: 100, end: 300, dp: 0, gq: 0, spanning_only: false },
            CoverageInterval { start: 110, end: 120, dp: 5, gq: 50, spanning_only: false },
            CoverageInterval { start: 130, end: 140, dp: 5, gq: 50, spanning_only: false },
        ];
        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // [135,138) is fully covered (by the long band) -> Some; min dp = 0
        // -> hom-ref would no-call 'D' rather than 0/0.
        let (dp, _gq) = store.query_range(0, 0, 135, 138).expect("covered");
        assert_eq!(dp, 0);
        Ok(())
    }

    #[test]
    fn test_binary_search() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        // Create many intervals to test binary search
        let intervals: Vec<_> = (0..1000)
            .map(|i| CoverageInterval {
                start: i * 100,
                end: i * 100 + 50,
                dp: 30,
                gq: 99,
                spanning_only: false,
            })
            .collect();

        writer.write_sample(0, 0, intervals)?;

        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // Query near the end
        let result = store.get_intervals_in_range(0, 0, 99000, 99100);
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].start, 99000);

        // Query at the beginning
        let result = store.get_intervals_in_range(0, 0, 0, 100);
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].start, 0);

        Ok(())
    }

    /// T2-4: the in-place scan-and-fold scalar methods must return EXACTLY what
    /// folding over `get_intervals_in_range` produced. Pins the Vec-based behavior
    /// before the refactor; must keep passing after it.
    #[test]
    fn fold_in_place_matches_get_intervals() -> Result<()> {
        fn ref_min_dp(ivs: &[CoverageInterval]) -> Option<u32> {
            ivs.iter().filter(|iv| !iv.spanning_only).map(|iv| iv.dp as u32).min()
        }
        fn ref_query_inc(intervals: &[CoverageInterval], start: u32, end: u32) -> Option<(u32, u32, bool)> {
            if intervals.is_empty() { return None; }
            for iv in intervals {
                if !iv.spanning_only && iv.start <= start && iv.end >= end {
                    return Some((iv.dp as u32, iv.gq_value() as u32, iv.is_input_non_called()));
                }
            }
            let mut current_end = start;
            let mut min_dp = u32::MAX;
            let mut min_gq = u32::MAX;
            let mut has_input_non_called = false;
            for iv in intervals {
                if iv.start > current_end { return None; }
                if !iv.spanning_only {
                    min_dp = min_dp.min(iv.dp as u32);
                    min_gq = min_gq.min(iv.gq_value() as u32);
                    has_input_non_called = has_input_non_called || iv.is_input_non_called();
                }
                current_end = current_end.max(iv.end);
                if current_end >= end {
                    if min_dp == u32::MAX { return None; }
                    return Some((min_dp, min_gq, has_input_non_called));
                }
            }
            None
        }

        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;
        // Sample 0: monotonic ends (103,106,108,110,210) -> ends_monotonic == true.
        writer.write_sample(0, 0, vec![
            CoverageInterval::new(100, 103, 12, 30, false),
            CoverageInterval::new(103, 106, 8, 40, false),
            CoverageInterval::new_spanning_only(106, 108),
            CoverageInterval::new(108, 110, 20, 50, true), // InputNonCalled
            CoverageInterval::new(200, 210, 5, 25, false),
        ])?;
        // Sample 1: NON-monotonic ends. Sorted by start the on-disk end sequence is
        // 115,130,125,160 (125 < 130) -> ends_monotonic == false, so the reader's
        // start-based scan engages and begins at index 0. scan_start_for then visits
        // [110,115) (which ends BEFORE the query start 118) mid-scan, exercising the
        // pass-2 `if !(iv.end > start && iv.start < end) { continue; }` guard before
        // folding the stitched cover — the load-bearing path absent from the
        // monotonic set. No single band covers (118,150), so pass-1 fails and the
        // contiguity fold across [112,130)+[118,125)+[128,160) is required.
        writer.write_sample(0, 1, vec![
            CoverageInterval::new(110, 115, 7, 30, false),
            CoverageInterval::new(112, 130, 10, 40, false),
            CoverageInterval::new(118, 125, 5, 35, false),
            CoverageInterval::new(128, 160, 3, 25, false),
        ])?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        let ranges = [
            (100u32, 103u32), (100, 106), (100, 108), (106, 110), (108, 110),
            (100, 110), (100, 210), (104, 109), (300, 310), (106, 108),
        ];
        for (start, end) in ranges {
            let ivs = store.get_intervals_in_range(0, 0, start, end);
            assert_eq!(store.min_dp_gq_in_range(0, 0, start, end).map(|(dp, _)| dp), ref_min_dp(&ivs), "min_dp [{start},{end})");
            let expect_inc = ref_query_inc(&ivs, start, end);
            assert_eq!(store.query_range_with_input_non_called(0, 0, start, end), expect_inc, "qr_inc [{start},{end})");
            assert_eq!(store.query_range(0, 0, start, end), expect_inc.map(|(dp, gq, _)| (dp, gq)), "qr [{start},{end})");
        }

        // Sample 1 (non-monotonic): (118,150) -> pass-1 fails (no single covering
        // band), pass-2 must `continue` past [110,115) (ends at 115 <= 118) then fold
        // [112,130)+[118,125)+[128,160). (118,250) -> pass-2 folds the contiguous
        // cover but runs off the end past 160 -> None (genuine gap). Both ranges drive
        // the `continue` guard in the reader's start-based (non-monotonic) scan.
        let ranges_non_monotonic = [(118u32, 150u32), (118, 250)];
        for (start, end) in ranges_non_monotonic {
            let ivs = store.get_intervals_in_range(0, 1, start, end);
            assert_eq!(store.min_dp_gq_in_range(0, 1, start, end).map(|(dp, _)| dp), ref_min_dp(&ivs), "min_dp s1 [{start},{end})");
            let expect_inc = ref_query_inc(&ivs, start, end);
            assert_eq!(store.query_range_with_input_non_called(0, 1, start, end), expect_inc, "qr_inc s1 [{start},{end})");
            assert_eq!(store.query_range(0, 1, start, end), expect_inc.map(|(dp, gq, _)| (dp, gq)), "qr s1 [{start},{end})");
        }
        Ok(())
    }

    /// Reproduces the disjoint-BED SIGBUS: the same per-sample file is written
    /// concurrently by multiple threads (a sample is processed once per BED region,
    /// and rayon work-stealing spreads those per-region writes across threads). One
    /// thread mmaps the file in `read_existing_intervals` while another `File::create`-
    /// truncates the SAME path -> the live mapping's backing vanishes -> SIGBUS (signal
    /// 7), NOT a Rust panic. The large interval set widens the read-vs-truncate window
    /// so the race is hit reliably. Before the per-sample write lock this aborts the
    /// test binary with a bus error; after, it completes and the file stays readable.
    #[test]
    fn concurrent_write_same_sample_no_sigbus() -> Result<()> {
        use std::sync::Arc;
        use std::thread;

        let temp_dir = TempDir::new()?;
        let writer = Arc::new(PerSampleCoverageWriter::new(temp_dir.path())?);

        // Seed a large (~1.1 MB) stable file so each writer's read_existing mmaps many
        // pages while a concurrent File::create truncates the same path — the wide
        // mmap-vs-truncate window that faults with SIGBUS without the per-sample lock.
        let seed: Vec<CoverageInterval> = (0..100_000u32)
            .map(|i| CoverageInterval::new(i * 4, i * 4 + 2, 30, 50, false))
            .collect();
        writer.write_sample(0, 7, seed)?;

        // Each thread appends only a few NEW intervals per write, so the merged file
        // stays ~stable (no O(n^2) accumulation) while the race window stays wide.
        let mut handles = Vec::new();
        for t in 0..8u32 {
            let writer = Arc::clone(&writer);
            handles.push(thread::spawn(move || {
                for _ in 0..60 {
                    let new: Vec<CoverageInterval> = (0..8u32)
                        .map(|i| CoverageInterval::new(i * 4 + t + 1, i * 4 + t + 3, 20, 40, false))
                        .collect();
                    // Every thread hammers the SAME sample file (chrom 0, sample 7).
                    let _ = writer.write_sample(0, 7, new);
                }
            }));
        }
        for h in handles {
            h.join().expect("writer thread panicked");
        }

        // Survived the race -> the file must still be a valid, readable mapping.
        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        let ivs = store.get_intervals_in_range(0, 7, 0, 1_000_000);
        assert!(!ivs.is_empty(), "sample file readable after concurrent writes");
        Ok(())
    }

    /// PERF: a huge dp=0 gap interval [0, 10_000_000) must not inflate
    /// scan_start_for_narrow — the narrow fallback should land near the
    /// query start (10_150_000), not back near 0.
    #[test]
    fn wide_interval_does_not_pollute_narrow_scan_start() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        let mut intervals: Vec<CoverageInterval> = Vec::new();
        // One huge dp=0 gap interval (the wide one)
        intervals.push(CoverageInterval { start: 0, end: 10_000_000, dp: 0, gq: 0, spanning_only: false });
        // Many narrow intervals at high coordinates
        for i in 0u32..2000 {
            let start = 10_000_000 + i * 100;
            let end = 10_000_000 + i * 100 + 30 + (i % 10);
            intervals.push(CoverageInterval { start, end, dp: ((i % 20 + 1) as u16), gq: 50, spanning_only: false });
        }
        // Non-monotonic cluster: a few overlapping intervals around 10_050_000
        intervals.push(CoverageInterval { start: 10_050_000, end: 10_050_100, dp: 5, gq: 40, spanning_only: false });
        intervals.push(CoverageInterval { start: 10_050_010, end: 10_050_080, dp: 3, gq: 35, spanning_only: false });
        intervals.push(CoverageInterval { start: 10_050_020, end: 10_050_060, dp: 7, gq: 45, spanning_only: false });
        // A couple spanning-only intervals
        intervals.push(CoverageInterval::new_spanning_only(10_100_000, 10_100_050));
        intervals.push(CoverageInterval::new_spanning_only(10_150_000, 10_150_030));

        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // scan_start_for_narrow at 10_150_000 must land near the query, not at 0.
        // With the fix, narrow_max_width is the max over the ~2000 narrow intervals
        // (width ~39), so the scan starts within a few hundred of index ~1500.
        // Without the fix this call doesn't exist; the test exercises the new method.
        let scan_idx = store
            .scan_start_narrow_for_sample(0, 0, 10_150_000)
            .expect("sample exists");
        // The narrow intervals begin at array index 1 (after the wide one).
        // scan_start_for_narrow(10_150_000) must yield index >> 1 (much higher).
        // We assert it's at least 1400 (well inside the narrow region, near the query).
        assert!(
            scan_idx >= 1400,
            "scan_start_for_narrow({}) returned {} — should be near the query (>=1400), \
             not near 0 (wide interval inflating max_width)",
            10_150_000u32, scan_idx
        );

        Ok(())
    }

    /// CORRECTNESS ORACLE: all three query methods on a mixed wide+narrow+spanning
    /// reader must return identical results to a brute-force reference across ~200
    /// query ranges. This must pass BEFORE and AFTER the perf fix.
    #[test]
    fn wide_interval_correctness_oracle() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let writer = PerSampleCoverageWriter::new(temp_dir.path())?;

        let mut intervals: Vec<CoverageInterval> = Vec::new();
        intervals.push(CoverageInterval { start: 0, end: 10_000_000, dp: 0, gq: 0, spanning_only: false });
        for i in 0u32..2000 {
            let start = 10_000_000 + i * 100;
            let end = 10_000_000 + i * 100 + 30 + (i % 10);
            intervals.push(CoverageInterval { start, end, dp: ((i % 20 + 1) as u16), gq: 50, spanning_only: false });
        }
        intervals.push(CoverageInterval { start: 10_050_000, end: 10_050_100, dp: 5, gq: 40, spanning_only: false });
        intervals.push(CoverageInterval { start: 10_050_010, end: 10_050_080, dp: 3, gq: 35, spanning_only: false });
        intervals.push(CoverageInterval { start: 10_050_020, end: 10_050_060, dp: 7, gq: 45, spanning_only: false });
        intervals.push(CoverageInterval::new_spanning_only(10_100_000, 10_100_050));
        intervals.push(CoverageInterval::new_spanning_only(10_150_000, 10_150_030));

        writer.write_sample(0, 0, intervals)?;
        let store = PerSampleCoverageStore::open(temp_dir.path())?;

        // Collect all intervals for brute-force reference
        let all_intervals = store.get_intervals_in_range(0, 0, 0, u32::MAX);
        let total = all_intervals.len();

        // Brute-force implementations
        let brute_get_intervals = |start: u32, end: u32| -> Vec<CoverageInterval> {
            all_intervals
                .iter()
                .copied()
                .filter(|iv| iv.end > start && iv.start < end)
                .collect()
        };

        let brute_min_dp = |start: u32, end: u32| -> Option<u32> {
            all_intervals
                .iter()
                .filter(|iv| iv.end > start && iv.start < end && !iv.spanning_only)
                .map(|iv| iv.dp as u32)
                .min()
        };

        // Brute-force query_range_with_input_non_called — mirrors the two-pass logic exactly.
        let brute_query_inc = |start: u32, end: u32| -> Option<(u32, u32, bool)> {
            let overlapping: Vec<CoverageInterval> = all_intervals
                .iter()
                .copied()
                .filter(|iv| iv.end > start && iv.start < end)
                .collect();
            if overlapping.is_empty() {
                return None;
            }
            // Pass 1: single non-spanning covering interval
            for iv in &overlapping {
                if !iv.spanning_only && iv.start <= start && iv.end >= end {
                    return Some((iv.dp as u32, iv.gq_value() as u32, iv.is_input_non_called()));
                }
            }
            // Pass 2: contiguous coverage walk (sorted by start — overlapping is from
            // get_intervals_in_range which preserves on-disk order = sorted by start)
            let mut current_end = start;
            let mut min_dp = u32::MAX;
            let mut min_gq = u32::MAX;
            let mut has_input_non_called = false;
            for iv in &overlapping {
                if iv.start >= end {
                    break;
                }
                if !(iv.end > start && iv.start < end) {
                    continue;
                }
                if iv.start > current_end {
                    return None;
                }
                if !iv.spanning_only {
                    min_dp = min_dp.min(iv.dp as u32);
                    min_gq = min_gq.min(iv.gq_value() as u32);
                    has_input_non_called = has_input_non_called || iv.is_input_non_called();
                }
                current_end = current_end.max(iv.end);
                if current_end >= end {
                    if min_dp == u32::MAX {
                        return None;
                    }
                    return Some((min_dp, min_gq, has_input_non_called));
                }
            }
            None
        };

        // Build ~200 query ranges
        let mut query_ranges: Vec<(u32, u32)> = Vec::new();
        // Low / straddling / inside-gap
        query_ranges.extend_from_slice(&[
            (0, 100),
            (0, 10_000_000),
            (5_000_000, 5_000_010),
            (9_999_990, 10_000_010),
            (9_999_990, 10_000_100),
            (5_000_000, 5_000_005),
        ]);
        // High (dense region)
        for k in 0u32..150 {
            query_ranges.push((10_000_000 + k * 100, 10_000_000 + k * 100 + 50));
        }
        // Large spanning ranges
        query_ranges.extend_from_slice(&[
            (10_000_000, 10_200_000),
            (10_100_000, 10_150_000),
        ]);

        for (start, end) in query_ranges {
            let expected_intervals = brute_get_intervals(start, end);
            let actual_intervals = store.get_intervals_in_range(0, 0, start, end);
            // Sort both by (start, end) for comparison since index order is the same
            assert_eq!(
                actual_intervals, expected_intervals,
                "get_intervals_in_range mismatch at [{start},{end}), total={total}"
            );

            let expected_min_dp = brute_min_dp(start, end);
            let actual_min_dp = store.min_dp_gq_in_range(0, 0, start, end).map(|(dp, _)| dp);
            assert_eq!(
                actual_min_dp, expected_min_dp,
                "min_dp_gq_in_range mismatch at [{start},{end})"
            );

            let expected_qr = brute_query_inc(start, end);
            let actual_qr = store.query_range_with_input_non_called(0, 0, start, end);
            assert_eq!(
                actual_qr, expected_qr,
                "query_range_with_input_non_called mismatch at [{start},{end})"
            );

            let actual_qr_simple = store.query_range(0, 0, start, end);
            assert_eq!(
                actual_qr_simple,
                expected_qr.map(|(dp, gq, _)| (dp, gq)),
                "query_range mismatch at [{start},{end})"
            );
        }

        Ok(())
    }

    /// Build one `SampleCoverageReader` per fixture scenario, each written via the same
    /// on-disk path that the production writer uses (matches `test_binary_search` pattern).
    /// Covers: (a) monotonic non-overlapping bands; (b) overlapping bands with non-monotonic
    /// ends; (c) a wide band (width > WIDE_THRESHOLD) so `wide_intervals` is non-empty;
    /// (d) v2-layout bands with `input_non_called` / `spanning_only` flags.
    fn build_coverage_fixtures() -> Vec<SampleCoverageReader> {
        let mut readers: Vec<SampleCoverageReader> = Vec::new();

        // Fixture (a): monotonic non-overlapping bands.
        // ends: 200, 300, 600 — strictly increasing → ends_monotonic=true, no wide intervals.
        {
            let dir = TempDir::new().unwrap();
            let writer = PerSampleCoverageWriter::new(dir.path()).unwrap();
            writer.write_sample(0, 0, vec![
                CoverageInterval { start: 100, end: 200, dp: 30, gq: 99, spanning_only: false },
                CoverageInterval { start: 200, end: 300, dp: 25, gq: 95, spanning_only: false },
                CoverageInterval { start: 500, end: 600, dp: 40, gq: 99, spanning_only: false },
            ]).unwrap();
            let path = dir.path().join("chr0/sample_00000.bin");
            // TempDir drop is fine: mmap keeps the inode alive on Linux.
            readers.push(SampleCoverageReader::open(&path).unwrap());
        }

        // Fixture (b): overlapping bands — non-monotonic ends.
        // A long dp=0 band [100,300) is followed by shorter bands whose ends are less than
        // 300 (ends: 300, 120, 140) → ends_monotonic=false.  No band exceeds WIDE_THRESHOLD.
        {
            let dir = TempDir::new().unwrap();
            let writer = PerSampleCoverageWriter::new(dir.path()).unwrap();
            writer.write_sample(0, 0, vec![
                CoverageInterval { start: 100, end: 300, dp: 0, gq: 0, spanning_only: false },
                CoverageInterval { start: 110, end: 120, dp: 5, gq: 50, spanning_only: false },
                CoverageInterval { start: 130, end: 140, dp: 5, gq: 50, spanning_only: false },
            ]).unwrap();
            let path = dir.path().join("chr0/sample_00000.bin");
            readers.push(SampleCoverageReader::open(&path).unwrap());
        }

        // Fixture (c): one wide band (width = 10 000 000 > WIDE_THRESHOLD=1024) so
        // `wide_intervals` is non-empty; two narrow bands at higher coordinates.
        {
            let dir = TempDir::new().unwrap();
            let writer = PerSampleCoverageWriter::new(dir.path()).unwrap();
            writer.write_sample(0, 0, vec![
                CoverageInterval { start: 0, end: 10_000_000, dp: 0, gq: 0, spanning_only: false },
                CoverageInterval { start: 10_000_000, end: 10_001_000, dp: 30, gq: 99, spanning_only: false },
                CoverageInterval { start: 10_001_000, end: 10_002_000, dp: 25, gq: 95, spanning_only: false },
            ]).unwrap();
            let path = dir.path().join("chr0/sample_00000.bin");
            readers.push(SampleCoverageReader::open(&path).unwrap());
        }

        // Fixture (d): v2-layout bands with `input_non_called` (gq high-bit) and
        // `spanning_only` flags.  ends monotonic; no wide intervals.
        {
            let dir = TempDir::new().unwrap();
            let writer = PerSampleCoverageWriter::new(dir.path()).unwrap();
            writer.write_sample(0, 0, vec![
                CoverageInterval::new(100, 103, 12, 30, false),
                CoverageInterval::new(103, 106, 8,  40, true),   // input_non_called
                CoverageInterval::new_spanning_only(106, 108),    // counts contiguity, not depth
                CoverageInterval::new(108, 110, 20, 50, true),   // input_non_called
                CoverageInterval { start: 200, end: 210, dp: 5, gq: 25, spanning_only: false },
            ]).unwrap();
            let path = dir.path().join("chr0/sample_00000.bin");
            readers.push(SampleCoverageReader::open(&path).unwrap());
        }

        // Fixture (e): non-monotonic ends AND a wide band — the combination previously
        // absent from the oracle test (ends_monotonic==false && !wide_intervals.is_empty()).
        // After the writer sorts by start the on-disk order is:
        //   [0, 10_000_000) width=10M  → wide (> WIDE_THRESHOLD=1024), wide_intervals non-empty
        //   [100, 200)      width=100  → narrow, end=200 < prev_end=10_000_000 → ends_monotonic=false
        //   [10_000_000, 10_000_500)   → narrow
        //   [10_000_500, 10_001_000)   → narrow
        // So this fixture exercises the one combination the original three fixtures missed.
        {
            let dir = TempDir::new().unwrap();
            let writer = PerSampleCoverageWriter::new(dir.path()).unwrap();
            writer.write_sample(0, 0, vec![
                CoverageInterval { start: 0, end: 10_000_000, dp: 0, gq: 0, spanning_only: false },
                CoverageInterval { start: 100, end: 200, dp: 15, gq: 60, spanning_only: false },
                CoverageInterval { start: 10_000_000, end: 10_000_500, dp: 30, gq: 99, spanning_only: false },
                CoverageInterval { start: 10_000_500, end: 10_001_000, dp: 25, gq: 95, spanning_only: false },
            ]).unwrap();
            let path = dir.path().join("chr0/sample_00000.bin");
            readers.push(SampleCoverageReader::open(&path).unwrap());
        }

        readers
    }

    /// Query ranges sorted by start, covering: ranges inside a single band, ranges spanning
    /// a gap (→ None), boundary ranges, and ranges past the last band (→ None). Also covers
    /// coordinates meaningful for the wide-band fixture (fixture c).
    fn sample_ranges_sorted() -> Vec<(u32, u32)> {
        let mut ranges = vec![
            (0u32,   100u32),           // before all small-fixture bands; inside wide-fixture gap-band
            (100,    103),              // exact first band in fixtures (a) and (d)
            (100,    200),              // full first band of (a); overlapping long band of (b)
            (110,    120),              // inside overlapping cluster in (b)
            (130,    145),              // inside non-monotonic cluster in (b)
            (150,    160),              // mid-band in (a)
            (198,    205),              // straddles boundary [200,300) in (a)
            (200,    300),              // second band in (a)
            (299,    301),              // boundary at end of second band in (a)
            (300,    400),              // pure gap in (a) → None
            (500,    600),              // third band in (a)
            (600,    700),              // past all bands in (a), (b), (d) → None
            (9_999_990, 10_000_010),   // straddles end of wide band in (c)
            (10_000_000, 10_000_500),  // first narrow band in (c), no wide overlap
            (10_001_500, 10_002_500),  // past narrow bands in (c) → None
        ];
        // Ensure sorted by start (stable: equal starts preserve insertion order).
        ranges.sort_by_key(|&(s, _)| s);
        ranges
    }

    #[test]
    fn forward_scan_matches_per_query_oracle() {
        for reader in build_coverage_fixtures() {
            let ranges = sample_ranges_sorted();
            let mut out = vec![RefCov::NONE; ranges.len()];
            let mut cursor = 0u32;
            reader.forward_scan_ranges(&ranges, &mut cursor, &mut out);
            for (i, &(s, e)) in ranges.iter().enumerate() {
                let oracle = reader.query_range_with_input_non_called(s, e);
                assert_eq!(out[i].unpack(), oracle, "range {:?} (#{i}) mismatch", (s, e));
            }
        }
    }

    #[test]
    fn forward_scan_matches_oracle_for_unsorted_ranges() {
        // The forward cursor must self-heal on a backward step: an unsorted range list must
        // still yield each range's correct coverage. Previously the monotonic precondition was
        // only a debug_assert, so a stranded cursor gave silently wrong coverage in release.
        for reader in build_coverage_fixtures() {
            let mut ranges = sample_ranges_sorted();
            ranges.reverse(); // descending starts — fully non-monotonic
            let mut out = vec![RefCov::NONE; ranges.len()];
            let mut cursor = 0u32;
            reader.forward_scan_ranges(&ranges, &mut cursor, &mut out);
            for (i, &(s, e)) in ranges.iter().enumerate() {
                let oracle = reader.query_range_with_input_non_called(s, e);
                assert_eq!(out[i].unpack(), oracle, "unsorted range {:?} (#{i}) mismatch", (s, e));
            }
        }
    }

    #[test]
    fn refcov_packs_and_unpacks() {
        assert_eq!(RefCov::NONE.unpack(), None);
        assert_eq!(RefCov::some(0, 0, false).unpack(), Some((0, 0, false)));
        assert_eq!(RefCov::some(255, 99, true).unpack(), Some((255, 99, true)));
        assert_eq!(RefCov::some(37, 40, false).unpack(), Some((37, 40, false)));
        // is_input_non_called bit is independent of the dp/gq fields.
        assert_eq!(RefCov::some(12, 12, true).unpack(), Some((12, 12, true)));
        // These cases prove the dp field is 16 bits wide: both would silently truncate
        // under the old 8-bit layout (300 & 0xFF == 44; 65535 & 0xFF == 255 which
        // happens to match but only by coincidence — gq would still be wrong).
        assert_eq!(RefCov::some(300, 99, false).unpack(), Some((300, 99, false)));
        assert_eq!(RefCov::some(65535, 255, true).unpack(), Some((65535, 255, true)));
    }

    #[test]
    fn test_collector() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let mut collector = CoverageCollector::new(temp_dir.path())?;

        // Add intervals for multiple samples
        collector.add_interval(0, 0, CoverageInterval { start: 100, end: 200, dp: 30, gq: 99, spanning_only: false })?;
        collector.add_interval(0, 0, CoverageInterval { start: 200, end: 300, dp: 25, gq: 95, spanning_only: false })?;
        collector.add_interval(0, 1, CoverageInterval { start: 100, end: 200, dp: 35, gq: 99, spanning_only: false })?;

        let written = collector.finish()?;
        assert_eq!(written, 3);

        // Verify files were created
        let store = PerSampleCoverageStore::open(temp_dir.path())?;
        assert!(store.query_range(0, 0, 100, 300).is_some());
        assert!(store.query_range(0, 1, 100, 200).is_some());

        Ok(())
    }
}
