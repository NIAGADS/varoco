//! CoreArray LZ4_RA random-access compressed-block writer.
//! Consumed by corearray's leaf-writing path (`lz4ra_compress_owned`) for `Owned` leaves whose
//! codec is `Codec::Lz4Ra`; the `#[cfg(test)]` decoder below is the in-crate self-consistency check.
use std::io::{Write, Seek, SeekFrom};
#[cfg(test)]
use std::io::Cursor;
use anyhow::Result;
use rayon::prelude::*;

const MAGIC: [u8; 7] = *b"LZ4_RA\x10";
const RAW_CHUNK: usize = 0xFE00; // 65024
const RA_BLOCK_SIZE_LIST: [usize; 10] =
    [16<<10, 32<<10, 64<<10, 128<<10, 256<<10, 512<<10, 1<<20, 2<<20, 4<<20, 8<<20];
// chunks buffered before a parallel compress batch; k=4 keeps a few batches worth of
// work queued per thread so rayon doesn't stall waiting for the next chunk.
const BATCH_CHUNKS_PER_THREAD: usize = 4;

pub(crate) struct Lz4RaStats { pub total_in: u64, pub total_out: u64 }

pub(crate) struct Lz4RaWriter<W: Write + Seek> {
    inner: W,
    start: u64,               // file offset of the header (magic byte 0)
    raw_buf: Vec<u8>,         // accumulates up to RAW_CHUNK raw bytes
    pending_chunks: Vec<Vec<u8>>, // full/final raw chunks awaiting a batched compress
    batch_size: usize,        // pending_chunks length that triggers a flush_batch
    total_in: u64,
    block_threshold: usize,   // RA_BLOCK_SIZE_LIST[code]
    cur_block_cmp: usize,     // compressed bytes accumulated in the current RA block
    cur_block_raw: usize,     // raw bytes in the current RA block
    index: Vec<(u32, u32)>,   // per closed RA block: (cmpLen, rawLen)
    payload_bytes: u64,       // compressed payload written after the 20-byte header
}

/// Pure per-chunk compressor: a function of `raw` alone, with zero cross-chunk state.
/// This independence is what makes both `flush_batch`'s parallelism and R's
/// `LZ4_decompress_safe_continue` random-access decode sound (see lz4ra.rs module docs).
fn compress_one(raw: &[u8]) -> Result<Vec<u8>> {
    let mut out = vec![0u8; lz4_flex::block::get_maximum_output_size(raw.len())];
    let n = lz4_flex::block::compress_into(raw, &mut out)
        .map_err(|e| anyhow::anyhow!("lz4 compress: {e:?}"))?;
    anyhow::ensure!(n <= u16::MAX as usize, "chunk compressed len {n} exceeds u16");
    out.truncate(n);
    Ok(out)
}

impl<W: Write + Seek> Lz4RaWriter<W> {
    pub(crate) fn new(inner: W, level: u8, block_size_code: u8) -> Result<Self> {
        let batch_size = (rayon::current_num_threads() * BATCH_CHUNKS_PER_THREAD).max(1);
        Self::with_batch_size(inner, level, block_size_code, batch_size)
    }

    /// Test-only entry point: lets the determinism test pin the batch size to compare
    /// batch_size=1 (effectively serial) against a large batch (parallel) on the same input.
    #[cfg(test)]
    pub(crate) fn new_with_batch_size(inner: W, level: u8, block_size_code: u8, batch_size: usize) -> Result<Self> {
        Self::with_batch_size(inner, level, block_size_code, batch_size.max(1))
    }

    fn with_batch_size(mut inner: W, level: u8, block_size_code: u8, batch_size: usize) -> Result<Self> {
        // guard the RA_BLOCK_SIZE_LIST index below; block_size_code is caller-controlled.
        anyhow::ensure!(
            (block_size_code as usize) < RA_BLOCK_SIZE_LIST.len(),
            "block_size_code {block_size_code} out of range 0..{}",
            RA_BLOCK_SIZE_LIST.len()
        );
        let start = inner.stream_position()?;
        inner.write_all(&MAGIC)?;
        inner.write_all(&[level, 0x11, block_size_code])?;
        inner.write_all(&(-1i32).to_le_bytes())?;      // blockNum placeholder
        inner.write_all(&[0u8; 6])?;                    // dataLen placeholder (TdGDSPos)
        let threshold = RA_BLOCK_SIZE_LIST[block_size_code as usize];
        Ok(Self { inner, start, raw_buf: Vec::with_capacity(RAW_CHUNK),
            pending_chunks: Vec::with_capacity(batch_size), batch_size, total_in: 0,
            block_threshold: threshold, cur_block_cmp: 0, cur_block_raw: 0,
            index: Vec::new(), payload_bytes: 0 })
    }

    /// Compresses all buffered `pending_chunks` in parallel (order-preserving), then
    /// writes `[u16 cmpLen][block]` and folds each into the RA-block grouping SERIALLY
    /// and in input order — so the output bytes never depend on thread scheduling or
    /// on how the caller chose to batch chunks (see the determinism test below).
    fn flush_batch(&mut self) -> Result<()> {
        if self.pending_chunks.is_empty() { return Ok(()); }
        let chunks = std::mem::take(&mut self.pending_chunks);
        let compressed: Vec<Vec<u8>> = chunks.par_iter()
            .map(|raw| compress_one(raw))
            .collect::<Result<Vec<Vec<u8>>>>()?;
        for (raw, out) in chunks.iter().zip(compressed.iter()) {
            let n = out.len();
            self.inner.write_all(&(n as u16).to_le_bytes())?;
            self.inner.write_all(out)?;
            let written = 2 + n;
            self.payload_bytes += written as u64;
            self.cur_block_cmp += written;
            self.cur_block_raw += raw.len();
            // close the RA block once compressed size STRICTLY exceeds the threshold
            // (C++ `dStream.cpp:1919-1924`: counter starts at T, subtracts each chunk's
            //  `size`, closes when it goes < 0 — i.e. cumulative > T, NOT >=).
            if self.cur_block_cmp > self.block_threshold {
                self.index.push((self.cur_block_cmp as u32, self.cur_block_raw as u32));
                self.cur_block_cmp = 0;
                self.cur_block_raw = 0;
            }
        }
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<(W, Lz4RaStats)> {
        if !self.raw_buf.is_empty() {               // final partial chunk joins the last batch
            let chunk = std::mem::take(&mut self.raw_buf);
            self.pending_chunks.push(chunk);
        }
        self.flush_batch()?;
        if self.cur_block_raw > 0 {                // close the last (partial) RA block
            self.index.push((self.cur_block_cmp as u32, self.cur_block_raw as u32));
        }
        // append the trailing index: per block [u24 cmpLen][u32 rawLen]
        for (cmp, raw) in &self.index {
            self.inner.write_all(&cmp.to_le_bytes()[..3])?;
            self.inner.write_all(&raw.to_le_bytes())?;
        }
        // back-patch blockNum (off 10) and dataLen (off 14)
        self.inner.seek(SeekFrom::Start(self.start + 10))?;
        self.inner.write_all(&(self.index.len() as i32).to_le_bytes())?;
        self.inner.write_all(&self.payload_bytes.to_le_bytes()[..6])?; // TdGDSPos
        self.inner.seek(SeekFrom::End(0))?;
        let total_out = 20 + self.payload_bytes + (self.index.len() as u64) * 7;
        Ok((self.inner, Lz4RaStats { total_in: self.total_in, total_out }))
    }
}

impl<W: Write + Seek> Write for Lz4RaWriter<W> {
    fn write(&mut self, mut data: &[u8]) -> std::io::Result<usize> {
        let total = data.len();
        while !data.is_empty() {
            let space = RAW_CHUNK - self.raw_buf.len();
            let take = space.min(data.len());
            self.raw_buf.extend_from_slice(&data[..take]);
            self.total_in += take as u64;
            data = &data[take..];
            if self.raw_buf.len() == RAW_CHUNK {
                let chunk = std::mem::take(&mut self.raw_buf);
                self.pending_chunks.push(chunk);
                if self.pending_chunks.len() >= self.batch_size {
                    self.flush_batch().map_err(|e| std::io::Error::other(e.to_string()))?;
                }
            }
        }
        Ok(total)
    }
    fn flush(&mut self) -> std::io::Result<()> { Ok(()) }
}

#[cfg(test)]
impl Lz4RaWriter<Cursor<Vec<u8>>> {
    pub(crate) fn into_inner_for_test(self) -> Cursor<Vec<u8>> { self.inner }

    pub(crate) fn finish_for_test(self) -> (Vec<u8>, Lz4RaStats) {
        let (inner, stats) = self.finish().expect("finish should succeed in test");
        (inner.into_inner(), stats)
    }
}

#[cfg(test)]
fn read_u48_le(bytes: &[u8]) -> Result<u64> {
    anyhow::ensure!(bytes.len() >= 6, "u48 slice too short: {} bytes", bytes.len());
    let mut buf = [0u8; 8];
    buf[..6].copy_from_slice(&bytes[..6]);
    Ok(u64::from_le_bytes(buf))
}

/// Test-only in-crate decoder: parses the LZ4_RA header + trailing per-block index,
/// then walks `[u16 cmpLen][block]` chunks over the compressed payload, decompressing
/// each with `lz4_flex::block::decompress_into` using a raw size of
/// `min(RAW_CHUNK, remaining)` where `remaining` is tracked against the total raw size
/// recovered by summing the trailing index's `rawLen` entries. This only proves the
/// framing is internally self-consistent; R (via SeqArray/gdsfmt) is the cross-impl
/// gate for this byte layout in Task 4.
#[cfg(test)]
pub(crate) fn decode_all_for_test(bytes: &[u8]) -> Result<Vec<u8>> {
    anyhow::ensure!(bytes.len() >= 20, "file too short for LZ4_RA header");
    anyhow::ensure!(bytes.get(0..7) == Some(&MAGIC[..]), "bad LZ4_RA magic");
    anyhow::ensure!(bytes.get(8) == Some(&0x11u8), "unexpected LZ4_RA version byte");
    let block_num = i32::from_le_bytes(bytes[10..14].try_into()?);
    anyhow::ensure!(block_num >= 0, "unpatched blockNum placeholder");
    let data_len = read_u48_le(&bytes[14..20])?;
    let index_start = 20usize
        .checked_add(usize::try_from(data_len)?)
        .ok_or_else(|| anyhow::anyhow!("dataLen overflow"))?;
    anyhow::ensure!(bytes.len() >= index_start, "file truncated before trailing index");

    // Read the trailing index as (cmpLen, rawLen) per RA block. `cmpLen` (u24) is what a random-
    // access reader uses to seek to a block, so decode block-by-block and assert that each block's
    // summed chunk bytes (INCLUDING the 2-byte `[u16 cmpLen]` prefixes) equal the index cmpLen —
    // otherwise the seek offsets a real reader would compute from the index are silently wrong.
    let mut index_entries: Vec<(u32, u32)> = Vec::with_capacity(block_num as usize);
    for i in 0..block_num as usize {
        let entry_start = index_start + i * 7;
        let entry = bytes.get(entry_start..entry_start + 7)
            .ok_or_else(|| anyhow::anyhow!("truncated index entry {i}"))?;
        let cmp_len = u32::from_le_bytes([entry[0], entry[1], entry[2], 0]);
        let raw_len = u32::from_le_bytes(entry[3..7].try_into()?);
        index_entries.push((cmp_len, raw_len));
    }
    let total_raw: u64 = index_entries.iter().map(|(_, raw_len)| *raw_len as u64).sum();

    let mut decoded = Vec::with_capacity(total_raw as usize);
    let mut pos = 20usize;
    for (block_idx, (idx_cmp, idx_raw)) in index_entries.iter().enumerate() {
        let mut block_cmp: u64 = 0; // compressed bytes incl. 2-byte chunk prefixes
        let mut block_raw: u64 = 0; // raw bytes decoded in this block
        while block_raw < *idx_raw as u64 {
            let len_bytes = bytes.get(pos..pos + 2)
                .ok_or_else(|| anyhow::anyhow!("truncated chunk length at {pos}"))?;
            let cmp_len = u16::from_le_bytes(len_bytes.try_into()?) as usize;
            pos += 2;
            let block = bytes.get(pos..pos + cmp_len)
                .ok_or_else(|| anyhow::anyhow!("truncated chunk body at {pos}"))?;
            pos += cmp_len;
            // Only the final chunk of the final block is ever partial; every other chunk is RAW_CHUNK.
            let raw_size = std::cmp::min(RAW_CHUNK as u64, *idx_raw as u64 - block_raw) as usize;
            let mut out = vec![0u8; raw_size];
            lz4_flex::block::decompress_into(block, &mut out)
                .map_err(|e| anyhow::anyhow!("lz4 decompress: {e:?}"))?;
            decoded.extend_from_slice(&out);
            block_raw += raw_size as u64;
            block_cmp += (2 + cmp_len) as u64;
        }
        anyhow::ensure!(block_cmp == *idx_cmp as u64,
            "block {block_idx}: index cmpLen {idx_cmp} != summed chunk bytes {block_cmp}");
    }
    anyhow::ensure!(pos == index_start, "chunk payload did not end at the trailing index");
    Ok(decoded)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_layout() {
        let buf = Cursor::new(Vec::new());
        let w = Lz4RaWriter::new(buf, 1, 4).unwrap();
        let inner = w.into_inner_for_test(); // test-only accessor returning the Cursor's Vec
        let bytes = inner.into_inner();
        assert_eq!(&bytes[0..7], b"LZ4_RA\x10");
        assert_eq!(bytes[7], 1);            // level
        assert_eq!(bytes[8], 0x11);         // version
        assert_eq!(bytes[9], 4);            // block size code
        // blockNum placeholder -1, dataLen placeholder 0
        assert_eq!(&bytes[10..14], &(-1i32).to_le_bytes());
        assert_eq!(&bytes[14..20], &[0u8;6]);
    }

    #[test]
    fn roundtrip_via_lz4flex_decode() {
        // Compress a payload spanning multiple chunks + multiple RA blocks, then
        // decode each chunk with lz4_flex to prove our framing is self-consistent.
        // A low-entropy pattern (e.g. `i % 251`) compresses the whole 200KB payload
        // to ~2KB, well under the 16K RA_BLOCK_SIZE_LIST[0] threshold, and would
        // only ever exercise a single RA block; xorshift32 output is incompressible
        // enough that each 65024-byte raw chunk's compressed size alone exceeds the
        // threshold, forcing a block boundary after (almost) every chunk.
        let mut state: u32 = 0x2545_F491;
        let payload: Vec<u8> = (0..200_000u32).map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            (state & 0xFF) as u8
        }).collect();
        let mut w = Lz4RaWriter::new(Cursor::new(Vec::new()), 1, 0 /*16K blocks -> force many blocks*/).unwrap();
        w.write_all(&payload).unwrap();
        let stats = w.finish_for_test(); // returns (bytes, Lz4RaStats)
        let (bytes, st) = stats;
        assert_eq!(st.total_in, payload.len() as u64);
        // Parse header, walk chunks up to dataLen, lz4_flex-decompress each, concatenate.
        let decoded = super::decode_all_for_test(&bytes).unwrap();
        assert_eq!(decoded, payload);
        // blockNum back-patched; must exceed 1 to prove the RA-block-closing logic
        // (not just the chunk-framing logic) round-trips correctly.
        let block_num = i32::from_le_bytes(bytes[10..14].try_into().unwrap());
        assert!(block_num > 1, "expected multiple RA blocks, got {block_num}");
    }

    fn compress_with_batch_size(payload: &[u8], batch_size: usize) -> Vec<u8> {
        let mut w = Lz4RaWriter::new_with_batch_size(Cursor::new(Vec::new()), 1, 0 /*16K blocks*/, batch_size)
            .unwrap();
        w.write_all(payload).unwrap();
        let (bytes, _stats) = w.finish_for_test();
        bytes
    }

    #[test]
    fn parallel_batch_compression_is_byte_identical_to_serial() {
        // Highly compressible payload (`i % 251`, same low-entropy pattern as
        // roundtrip_via_lz4flex_decode): scaled up to 6MB / ~92 raw chunks so that even
        // at ~100:1 compression the cumulative compressed bytes still cross the 16K
        // RA_BLOCK_SIZE_LIST[0] threshold several times, exercising the RA-block
        // grouping logic across multiple blocks (not just multiple chunks in one block).
        let compressible: Vec<u8> = (0..6_000_000u32).map(|i| (i % 251) as u8).collect();

        // Incompressible payload (xorshift32): each 65024-byte chunk's compressed size
        // alone exceeds the 16K threshold, forcing a block boundary after ~every chunk.
        let mut state: u32 = 0x2545_F491;
        let incompressible: Vec<u8> = (0..5_000_000u32).map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            (state & 0xFF) as u8
        }).collect();

        for payload in [&compressible, &incompressible] {
            // batch_size=1 processes (and rayon-parallelizes) one chunk at a time —
            // effectively serial; batch_size=7 straddles chunk-count boundaries
            // unevenly; batch_size=1000 exceeds the whole chunk count, compressing the
            // entire payload as a single parallel batch. All three must be identical.
            let serial = compress_with_batch_size(payload, 1);
            let uneven_batch = compress_with_batch_size(payload, 7);
            let full_batch = compress_with_batch_size(payload, 1000);
            assert_eq!(serial, uneven_batch, "batch_size=7 diverged from serial (batch_size=1)");
            assert_eq!(serial, full_batch, "batch_size=1000 diverged from serial (batch_size=1)");

            // sanity: the payload actually spans several RA blocks, so the grouping
            // logic (not just per-chunk framing) is under test.
            let block_num = i32::from_le_bytes(serial[10..14].try_into().unwrap());
            assert!(block_num > 2, "expected several RA blocks, got {block_num}");

            // sanity: framing is still self-consistent and round-trips to the input.
            let decoded = super::decode_all_for_test(&serial).unwrap();
            assert_eq!(&decoded, payload);
        }
    }
}
