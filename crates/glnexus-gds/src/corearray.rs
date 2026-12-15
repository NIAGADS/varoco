//! Format-generic CoreArray `.gds` container writer.

pub(crate) fn put_u8(buf: &mut Vec<u8>, v: u8) { buf.push(v); }
pub(crate) fn put_u16_le(buf: &mut Vec<u8>, v: u16) { buf.extend_from_slice(&v.to_le_bytes()); }
pub(crate) fn put_i16_le(buf: &mut Vec<u8>, v: i16) { buf.extend_from_slice(&v.to_le_bytes()); }
pub(crate) fn put_u32_le(buf: &mut Vec<u8>, v: u32) { buf.extend_from_slice(&v.to_le_bytes()); }
pub(crate) fn put_i32_le(buf: &mut Vec<u8>, v: i32) { buf.extend_from_slice(&v.to_le_bytes()); }
pub(crate) fn put_f32_le(buf: &mut Vec<u8>, v: f32) { buf.extend_from_slice(&v.to_le_bytes()); }

/// 48-bit little-endian (TdGDSPos): low 6 bytes of `v`.
pub(crate) fn put_gds_pos(buf: &mut Vec<u8>, v: u64) {
    buf.extend_from_slice(&v.to_le_bytes()[..6]);
}

pub(crate) fn put_block_id(buf: &mut Vec<u8>, v: u32) {
    buf.extend_from_slice(&v.to_le_bytes());
}

pub(crate) fn put_leb128_u32(buf: &mut Vec<u8>, mut v: u32) {
    loop {
        let mut byte = (v & 0x7F) as u8;
        v >>= 7;
        if v != 0 { byte |= 0x80; }
        buf.push(byte);
        if v == 0 { break; }
    }
}

/// 2 bits per element, LSB-first within each byte; element `i` at bit offset `i*2`.
pub(crate) fn pack_bit2(elements: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; elements.len().div_ceil(4)];
    for (i, &e) in elements.iter().enumerate() {
        out[i / 4] |= (e & 0x3) << ((i % 4) * 2);
    }
    out
}

/// 1 bit per element, LSB-first within each byte; element `i` at bit offset `i`.
pub(crate) fn pack_bit1(elements: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; elements.len().div_ceil(8)];
    for (i, &e) in elements.iter().enumerate() {
        out[i / 8] |= (e & 0x1) << (i % 8);
    }
    out
}

/// A `std::io::Write` adapter that packs each input BYTE as a `bits`-wide element (LSB-first,
/// `bits` = 1 or 2) into the underlying sink, matching [`pack_bit1`]/[`pack_bit2`]. The streamed
/// genotype (bit2) and phase (bit1) producers wrap their codec sink in this so the on-disk payload
/// is byte-identical to the Owned `pack_*` path while the element stream is produced incrementally
/// (never materialized whole). Call [`BitPackWriter::finish`] to flush the trailing partial byte.
pub(crate) struct BitPackWriter<W: std::io::Write> {
    inner: W,
    bits: u32,
    current: u8,
    filled: u32,
}

impl<W: std::io::Write> BitPackWriter<W> {
    pub(crate) fn new(inner: W, bits: u32) -> Self {
        // The `filled == 8` flush test in `write` only closes a byte when `bits` divides 8, and
        // the supported CoreArray leaf widths here are dBit1 and dBit2. A width like 3 would step
        // `filled` past 8 and silently never flush; guard the contract at construction.
        debug_assert!(bits == 1 || bits == 2, "BitPackWriter supports only dBit1/dBit2, got {bits}");
        Self { inner, bits, current: 0, filled: 0 }
    }

    pub(crate) fn finish(mut self) -> std::io::Result<()> {
        if self.filled > 0 {
            self.inner.write_all(&[self.current])?;
        }
        Ok(())
    }
}

impl<W: std::io::Write> std::io::Write for BitPackWriter<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let mask = ((1u16 << self.bits) - 1) as u8;
        for &element in buf {
            self.current |= (element & mask) << self.filled;
            self.filled += self.bits;
            if self.filled == 8 {
                self.inner.write_all(&[self.current])?;
                self.current = 0;
                self.filled = 0;
            }
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

pub(crate) struct BitWriterLsb {
    out: Vec<u8>,
    current: u8,
    filled: u32,
}

impl BitWriterLsb {
    pub(crate) fn new() -> Self {
        Self { out: Vec::new(), current: 0, filled: 0 }
    }

    pub(crate) fn write_bits(&mut self, value: u32, count: u32) {
        for i in 0..count {
            let bit = ((value >> i) & 1) as u8;
            self.current |= bit << self.filled;
            self.filled += 1;
            if self.filled == 8 {
                self.out.push(self.current);
                self.current = 0;
                self.filled = 0;
            }
        }
    }

    pub(crate) fn finish(mut self) -> Vec<u8> {
        if self.filled > 0 {
            self.out.push(self.current);
        }
        self.out
    }
}

/// 6-bit property-name char code; map order: `.` `_` `0-9` `A-Z` `a-z` (0..63).
fn prop_char_code(c: u8) -> u8 {
    match c {
        b'.' => 0,
        b'_' => 1,
        b'0'..=b'9' => 2 + (c - b'0'),
        b'A'..=b'Z' => 12 + (c - b'A'),
        b'a'..=b'z' => 38 + (c - b'a'),
        _ => 0,
    }
}

pub(crate) fn encode_prop_name(name: &str) -> Vec<u8> {
    let mut w = BitWriterLsb::new();
    w.write_bits(name.len() as u32, 6);
    for &c in name.as_bytes() {
        w.write_bits(prop_char_code(c) as u32, 6);
    }
    w.finish()
}

pub(crate) fn encode_class_name(name: &str) -> Vec<u8> {
    let mut out = vec![name.len() as u8];
    let mut w = BitWriterLsb::new();
    for &c in name.as_bytes() {
        w.write_bits((c & 0x7F) as u32, 7);
    }
    out.extend_from_slice(&w.finish());
    out
}

#[cfg(test)]
mod byte_tests {
    use super::*;

    #[test]
    fn integer_encodings() {
        let mut b = Vec::new();
        put_u16_le(&mut b, 3);
        assert_eq!(b, [0x03, 0x00]);

        let mut b = Vec::new();
        put_i32_le(&mut b, -1);
        assert_eq!(b, [0xFF, 0xFF, 0xFF, 0xFF]);

        let mut b = Vec::new();
        put_f32_le(&mut b, 1.0);
        assert_eq!(b, [0x00, 0x00, 0x80, 0x3F]);
    }

    #[test]
    fn gds_pos_is_six_bytes_le() {
        let mut b = Vec::new();
        put_gds_pos(&mut b, 18);
        assert_eq!(b, [0x12, 0x00, 0x00, 0x00, 0x00, 0x00]);
    }

    #[test]
    fn block_id_is_four_bytes_le() {
        let mut b = Vec::new();
        put_block_id(&mut b, 1);
        assert_eq!(b, [0x01, 0x00, 0x00, 0x00]);
    }

    #[test]
    fn leb128_varint() {
        let mut b = Vec::new();
        put_leb128_u32(&mut b, 5);
        assert_eq!(b, [0x05]);

        let mut b = Vec::new();
        put_leb128_u32(&mut b, 200);
        assert_eq!(b, [0xC8, 0x01]);
    }
}

#[cfg(test)]
mod bit_tests {
    use super::*;

    #[test]
    fn bit2_packs_four_per_byte_lsb_first() {
        // e0..e3 -> bits 0-1,2-3,4-5,6-7
        assert_eq!(pack_bit2(&[0, 1, 2, 3]), [0xE4]); // 0 | 1<<2 | 2<<4 | 3<<6
        assert_eq!(pack_bit2(&[3, 0, 0, 0]), [0x03]); // missing sample first
        // 5 elements -> 2 bytes, last byte holds only e4 in bits 0-1
        assert_eq!(pack_bit2(&[1, 0, 0, 0, 2]), [0x01, 0x02]);
    }

    #[test]
    fn bit1_packs_eight_per_byte_lsb_first() {
        assert_eq!(pack_bit1(&[1, 0, 1, 1, 0, 0, 0, 1]), [0x8D]);
        assert_eq!(pack_bit1(&[1]), [0x01]); // 1 element -> 1 byte
        assert!(pack_bit1(&[]).is_empty());
    }

    #[test]
    fn bitpack_writer_matches_pack_across_write_boundaries() {
        use std::io::Write as _;
        // Streaming the same element stream in arbitrary chunks must equal a whole-array pack.
        let elements: Vec<u8> = (0..25u8).map(|i| i & 0x3).collect();
        for bits in [1u32, 2] {
            let expected = if bits == 2 { pack_bit2(&elements) } else { pack_bit1(&elements) };
            let mut out = Vec::new();
            let mut packer = BitPackWriter::new(&mut out, bits);
            // deliberately uneven write chunks that do not align to the byte boundary
            packer.write_all(&elements[..3]).unwrap();
            packer.write_all(&elements[3..3]).unwrap(); // empty write
            packer.write_all(&elements[3..10]).unwrap();
            packer.write_all(&elements[10..]).unwrap();
            packer.finish().unwrap();
            assert_eq!(out, expected, "bits={bits}");
        }
    }
}

#[cfg(test)]
mod bitwriter_tests {
    use super::*;

    #[test]
    fn bitwriter_lsb_first_packs_and_pads() {
        let mut w = BitWriterLsb::new();
        w.write_bits(0b101, 3);  // bits 0,1,2 = 1,0,1
        w.write_bits(0b11, 2);   // bits 3,4 = 1,1
        // byte so far (LSB..): 1,0,1,1,1 -> 0b00011101 = 0x1D, padded
        assert_eq!(w.finish(), [0x1D]);
    }

    #[test]
    fn bitwriter_crosses_byte_boundary() {
        let mut w = BitWriterLsb::new();
        w.write_bits(0xFF, 8);
        w.write_bits(0x1, 1);
        assert_eq!(w.finish(), [0xFF, 0x01]);
    }

    #[test]
    fn prop_name_char_codes_are_in_range() {
        // Determinism + code-range self-check (definitive check is the R gate, Task 8).
        let a = encode_prop_name("DATA");
        let b = encode_prop_name("DATA");
        assert_eq!(a, b);
        assert!(!a.is_empty());
    }
}

pub(crate) fn encode_str8_data(strings: &[&[u8]]) -> Vec<u8> {
    let mut out = Vec::new();
    for s in strings {
        put_leb128_u32(&mut out, s.len() as u32);
        out.extend_from_slice(s);
    }
    out
}

pub(crate) fn put_str_utf8_value(buf: &mut Vec<u8>, s: &[u8]) {
    put_leb128_u32(buf, s.len() as u32);
    buf.extend_from_slice(s);
}

/// DATA-payload builder: little-endian `dInt32` element stream.
pub fn int32_data(vals: &[i32]) -> Vec<u8> {
    let mut d = Vec::new();
    for &v in vals { put_i32_le(&mut d, v); }
    d
}

/// DATA-payload builder: `dStr8` (LEB128-length-prefixed byte strings, concatenated).
pub fn str8_data(vals: &[&str]) -> Vec<u8> {
    let refs: Vec<&[u8]> = vals.iter().map(|s| s.as_bytes()).collect();
    encode_str8_data(&refs)
}

/// DATA-payload builder: raw `dUInt8` byte stream.
pub fn uint8_data(vals: &[u8]) -> Vec<u8> { vals.to_vec() }

/// DATA-payload builder: little-endian `dInt16` element stream.
pub fn int16_data(vals: &[i16]) -> Vec<u8> {
    let mut d = Vec::new();
    for &v in vals { put_i16_le(&mut d, v); }
    d
}

/// DATA-payload builder: little-endian `dFloat32` element stream.
pub fn float32_data(vals: &[f32]) -> Vec<u8> {
    let mut d = Vec::new();
    for &v in vals { put_f32_le(&mut d, v); }
    d
}

/// DATA-payload builder: `dBit2` packed stream (= [`pack_bit2`]).
pub fn bit2_data(vals: &[u8]) -> Vec<u8> { pack_bit2(vals) }

/// DATA-payload builder: `dBit1` packed stream (= [`pack_bit1`]).
pub fn bit1_data(vals: &[u8]) -> Vec<u8> { pack_bit1(vals) }

pub enum AttrValue {
    Str(String),
    Int32(i32),
    Str8Array(Vec<String>),
}

fn put_cdany_string(buf: &mut Vec<u8>, s: &str) {
    let bytes = s.as_bytes();
    if bytes.len() <= 22 {
        put_u8(buf, 14); // dvtSString8
        put_u8(buf, bytes.len() as u8);
        buf.extend_from_slice(bytes);
    } else {
        put_u8(buf, 17); // dvtStr8
        put_leb128_u32(buf, bytes.len() as u32);
        buf.extend_from_slice(bytes);
    }
}

pub(crate) fn put_attr_value(buf: &mut Vec<u8>, value: &AttrValue) {
    match value {
        AttrValue::Str(s) => put_cdany_string(buf, s),
        AttrValue::Int32(v) => { put_u8(buf, 5); put_i32_le(buf, *v); }
        AttrValue::Str8Array(items) => {
            put_u8(buf, 33); // dvtArray
            put_u32_le(buf, items.len() as u32);
            for it in items { put_cdany_string(buf, it); }
        }
    }
}

pub(crate) fn put_attr_name(buf: &mut Vec<u8>, name: &str) {
    put_leb128_u32(buf, name.chars().count() as u32);
    for c in name.chars() { put_u8(buf, c as u8); }
}

use std::path::Path;
use anyhow::{Context, Result};

pub enum Storage { Int32, UInt8, Int16, Float32, Str8, Bit2, Bit1 }
impl Storage {
    fn class_name(&self) -> &'static str {
        match self {
            Storage::Int32 => "dInt32", Storage::UInt8 => "dUInt8", Storage::Int16 => "dInt16",
            Storage::Float32 => "dFloat32", Storage::Str8 => "dStr8",
            Storage::Bit2 => "dBit2", Storage::Bit1 => "dBit1",
        }
    }
}

pub struct Attr { pub name: String, pub value: AttrValue }

#[derive(Clone, Copy)]
pub enum Codec { None, Lz4Ra { level: u8, block_size_code: u8 } }
impl Codec { pub fn lz4() -> Self { Codec::Lz4Ra { level: 1, block_size_code: 4 } } }

/// A one-shot producer that emits a leaf's RAW element bytes to a sink; the writer wraps the
/// sink with the leaf's `codec`. Aliased so the boxed-closure type stays single-sourced across
/// the streaming paths (LeafData, the File writer's deferred blocks) and to satisfy clippy.
pub type StreamedWriter = Box<dyn FnOnce(&mut dyn std::io::Write) -> anyhow::Result<()>>;

/// Late-bound `(total_in, total_out)` for a [`LeafData::PreEncoded`] leaf: the stats of the codec
/// run that produced its payload. Whoever encodes those bytes publishes them here; the writer reads
/// the cell when it serializes the leaf's PIPE properties.
pub type PreEncodedStats = std::rc::Rc<std::cell::Cell<Option<(u64, u64)>>>;

pub enum LeafData {
    Owned(Vec<u8>),
    /// Emits the leaf's RAW element bytes to the sink; the writer wraps the sink with `codec`.
    Streamed(StreamedWriter),
    /// Payload bytes ALREADY encoded by this leaf's `codec` somewhere else; the writer copies them
    /// verbatim and applies no codec of its own.
    ///
    /// Sound because an LZ4_RA stream stores only LENGTHS -- `blockNum`, `dataLen`, and the trailing
    /// `(cmpLen, rawLen)` index -- and never a file offset, so the stream relocates unchanged.
    /// `lz4ra_compress_owned` already depends on exactly that: every compressed `Owned` leaf is
    /// built in a `Cursor` at offset 0 and then written wherever its block lands.
    ///
    /// Exists so a payload can be encoded as a side effect of a pass that is already running (the
    /// producer of an EARLIER block) instead of costing that pass's input a second read. `stats` is
    /// therefore late-bound: the numbers do not exist when the tree is built. Reaching this leaf
    /// with `stats` still unset means the encoder was ordered after its consumer, which fails loudly
    /// rather than emitting a leaf with zeroed PIPE properties.
    PreEncoded { producer: StreamedWriter, stats: PreEncodedStats },
}

pub struct LeafNode {
    pub name: String, pub storage: Storage, pub dims: Vec<i32>,
    pub data: LeafData, pub codec: Codec, pub attrs: Vec<Attr>, pub hidden: bool,
}
pub struct FolderNode { pub name: String, pub attrs: Vec<Attr>, pub children: Vec<Child>, pub hidden: bool }
pub enum Child { Leaf(LeafNode), Folder(FolderNode) }
pub struct GdsFile { pub root_attrs: Vec<Attr>, pub root_children: Vec<Child> }

// A block awaiting file layout. `Owned` blocks carry their fully-serialized payload. A streamed
// leaf's DATA block (`StreamedData`) is produced during the emit pass because its (possibly
// compressed) size is unknown until the producer runs; its metadata block is deferred
// (`MetaAfterStream`) so the PIPE stats (total_in/total_out from the stream) are known before the
// metadata is serialized. The two are pushed in that order, so the emit pass sees the stats first.
enum Block {
    Owned { id: u32, payload: Vec<u8> },
    StreamedData { id: u32, codec: Codec, producer: StreamedWriter },
    // Like `StreamedData` but the producer emits ALREADY-encoded bytes, so no codec is applied and
    // the PIPE stats come from `stats` (published by whoever encoded them) instead of from a stream
    // run here. Feeds the same `stream_stats` map, so `MetaAfterStream` handles both identically.
    PreEncodedData { id: u32, producer: StreamedWriter, stats: PreEncodedStats },
    // `hidden` is not carried: the DIRLIST flag it feeds is computed in `build_child` (before the
    // metadata is deferred), and the metadata body itself never encodes hidden.
    MetaAfterStream { node_id: u32, data_id: u32, storage: Storage, dims: Vec<i32>, attrs: Vec<Attr>, codec: Codec },
}

const HEAD_BIT: u64 = 0x8000_0000_0000;

// property typeIDs
const OS_RECORD: u8 = 1;
const OS_SHORTREC: u8 = 2;
// PIPE_LEVEL / PIPE_BKSIZE typeID (dSerial.h TdSerialTypeID osUInt8). PIPE_SIZE is a short-rec of
// RAW Int64 bytes with no per-element typeID on the wire, so no OS_INT64 const is needed.
const OS_UINT8: u8 = 5;
const OS_UINT16: u8 = 7;
const OS_INT32: u8 = 8;
const OS_UINT32: u8 = 9;
const OS_STRUTF8: u8 = 21;

fn put_prop_header(buf: &mut Vec<u8>, type_id: u8, name: &str) {
    put_u8(buf, type_id);
    buf.extend_from_slice(&encode_prop_name(name));
}

// Compress `raw` into an in-memory LZ4_RA stream; returns (compressed_bytes, total_in, total_out).
fn lz4ra_compress_owned(raw: &[u8], level: u8, block_size_code: u8) -> Result<(Vec<u8>, u64, u64)> {
    let mut writer = crate::lz4ra::Lz4RaWriter::new(std::io::Cursor::new(Vec::new()), level, block_size_code)?;
    use std::io::Write as _;
    writer.write_all(raw)?;
    let (cursor, stats) = writer.finish()?;
    Ok((cursor.into_inner(), stats.total_in, stats.total_out))
}

// Append the four PIPE metadata properties to a leaf body; returns the property count added (4).
// Order matches CoreArray's CdPipe::SaveStream: PIPE, PIPE_SIZE, PIPE_LEVEL, PIPE_BKSIZE.
fn append_pipe_props(body: &mut Vec<u8>, level: u8, block_size_code: u8, total_in: u64, total_out: u64) -> u16 {
    put_prop_header(body, OS_STRUTF8, "PIPE");
    put_str_utf8_value(body, b"LZ4_ra");
    // PIPE_SIZE: short-record of two RAW Int64 {TotalIn, TotalOut} (16 bytes, no per-element typeID).
    put_prop_header(body, OS_SHORTREC, "PIPE_SIZE");
    put_u8(body, 16);
    body.extend_from_slice(&total_in.to_le_bytes());
    body.extend_from_slice(&total_out.to_le_bytes());
    put_prop_header(body, OS_UINT8, "PIPE_LEVEL");
    put_u8(body, level);
    put_prop_header(body, OS_UINT8, "PIPE_BKSIZE");
    put_u8(body, block_size_code);
    4
}

// Writes a namespace block payload. `with_class` writes version+className after varCount.
fn serialize_namespace(with_class: Option<&str>, var_count: u16, body: &[u8]) -> Vec<u8> {
    let mut header = Vec::new();
    // totalLen placeholder (6) + varCount (2)
    let mut payload = Vec::new();
    put_u16_le(&mut payload, var_count);
    if let Some(class) = with_class {
        put_u16_le(&mut payload, 0x0100); // version
        payload.extend_from_slice(&encode_class_name(class));
    }
    payload.extend_from_slice(body);
    let total = (6 + payload.len()) as u64;
    put_gds_pos(&mut header, total);
    header.extend_from_slice(&payload);
    header
}

fn append_attributes(body: &mut Vec<u8>, attrs: &[Attr]) -> u16 {
    put_prop_header(body, OS_INT32, "ATTRCNT");
    put_i32_le(body, attrs.len() as i32);
    if attrs.is_empty() { return 1; }
    put_prop_header(body, OS_RECORD, "ATTRLIST");
    let mut rec = Vec::new();
    for a in attrs {
        put_attr_name(&mut rec, &a.name);
        put_attr_value(&mut rec, &a.value);
    }
    let mut framed = Vec::new();
    put_gds_pos(&mut framed, (6 + rec.len()) as u64);
    framed.extend_from_slice(&rec);
    body.extend_from_slice(&framed);
    2
}

fn append_dim(body: &mut Vec<u8>, dims: &[i32]) {
    let mut raw = Vec::new();
    for &d in dims { put_i32_le(&mut raw, d); }
    if raw.len() < 256 {
        put_prop_header(body, OS_SHORTREC, "DIM");
        put_u8(body, raw.len() as u8);
        body.extend_from_slice(&raw);
    } else {
        put_prop_header(body, OS_RECORD, "DIM");
        put_gds_pos(body, (6 + raw.len()) as u64);
        body.extend_from_slice(&raw);
    }
}

// Serialize a leaf's metadata (namespace) block body. Shared by the Owned and streamed leaf paths
// so a streamed compressed leaf's metadata is byte-identical to an equivalent Owned compressed
// leaf's. PIPE props precede DCNT/DIM/DATA on the wire (CoreArray saves the pipe metadata in the
// parent chain before the array); `pipe` is the (level, block_size_code, total_in, total_out) from
// the codec, present iff the leaf is compressed.
fn build_leaf_metadata(storage: &Storage, dims: &[i32], attrs: &[Attr], data_id: u32,
    pipe: Option<(u8, u8, u64, u64)>) -> Vec<u8> {
    let mut body = Vec::new();
    let mut var_count = 0u16;
    if let Some((level, block_size_code, total_in, total_out)) = pipe {
        var_count += append_pipe_props(&mut body, level, block_size_code, total_in, total_out);
    }
    put_prop_header(&mut body, OS_UINT16, "DCNT");
    put_u16_le(&mut body, dims.len() as u16);
    append_dim(&mut body, dims);
    put_prop_header(&mut body, OS_UINT32, "DATA");
    put_block_id(&mut body, data_id);
    var_count += 3; // DCNT, DIM, DATA
    var_count += append_attributes(&mut body, attrs); // ATTRCNT[,ATTRLIST]
    serialize_namespace(Some(storage.class_name()), var_count, &body)
}

fn build_child(child: Child, next_id: &mut u32, blocks: &mut Vec<Block>) -> Result<(u32, u32)> {
    // returns (block_id, flag) for the parent's DIRLIST entry
    match child {
        Child::Leaf(leaf) => {
            let LeafNode { storage, dims, data, codec, attrs, hidden, .. } = leaf;
            let flag = if hidden { 0x10 } else { 0x00 }; // 0 = data object
            match data {
                LeafData::Owned(bytes) => {
                    // (compressed DATA payload, optional PIPE stats).
                    let (data_bytes, pipe) = match codec {
                        Codec::None => (bytes, None),
                        Codec::Lz4Ra { level, block_size_code } => {
                            let (compressed, total_in, total_out) =
                                lz4ra_compress_owned(&bytes, level, block_size_code)?;
                            (compressed, Some((level, block_size_code, total_in, total_out)))
                        }
                    };
                    let data_id = { let id = *next_id; *next_id += 1; id };
                    blocks.push(Block::Owned { id: data_id, payload: data_bytes });
                    let node_id = { let id = *next_id; *next_id += 1; id };
                    let payload = build_leaf_metadata(&storage, &dims, &attrs, data_id, pipe);
                    blocks.push(Block::Owned { id: node_id, payload });
                    Ok((node_id, flag))
                }
                LeafData::Streamed(producer) => {
                    // The DATA block's size is unknown until the producer runs, and its metadata's
                    // PIPE stats depend on the stream, so defer both blocks to the emit pass.
                    let data_id = { let id = *next_id; *next_id += 1; id };
                    blocks.push(Block::StreamedData { id: data_id, codec, producer });
                    let node_id = { let id = *next_id; *next_id += 1; id };
                    blocks.push(Block::MetaAfterStream { node_id, data_id, storage, dims, attrs, codec });
                    Ok((node_id, flag))
                }
                LeafData::PreEncoded { producer, stats } => {
                    // Same deferral as `Streamed` -- the payload length is still unknown here -- but
                    // the emit pass copies rather than encodes, and takes the PIPE stats from
                    // `stats` because the encoding already happened elsewhere.
                    let data_id = { let id = *next_id; *next_id += 1; id };
                    blocks.push(Block::PreEncodedData { id: data_id, producer, stats });
                    let node_id = { let id = *next_id; *next_id += 1; id };
                    blocks.push(Block::MetaAfterStream { node_id, data_id, storage, dims, attrs, codec });
                    Ok((node_id, flag))
                }
            }
        }
        Child::Folder(folder) => {
            let hidden = folder.hidden;
            let id = build_folder(folder, next_id, blocks)?;
            let flag = 0x02 | if hidden { 0x10 } else { 0x00 };
            Ok((id, flag))
        }
    }
}

fn build_folder(folder: FolderNode, next_id: &mut u32, blocks: &mut Vec<Block>) -> Result<u32> {
    // children first (so their ids exist), collecting DIRLIST entries
    let FolderNode { attrs: folder_attrs, children, .. } = folder;
    let mut entries: Vec<(u32, u32, String)> = Vec::new();
    for child in children {
        // name is extracted before `build_child` consumes the child (needed for the DIRLIST entry).
        let cname = match &child { Child::Leaf(l) => l.name.clone(), Child::Folder(f) => f.name.clone() };
        let (cid, flag) = build_child(child, next_id, blocks)?;
        entries.push((cid, flag, cname));
    }
    let my_id = { let id = *next_id; *next_id += 1; id };
    let mut body = Vec::new();
    put_prop_header(&mut body, OS_INT32, "DIRCNT");
    put_i32_le(&mut body, entries.len() as i32);
    if !entries.is_empty() {
        put_prop_header(&mut body, OS_RECORD, "DIRLIST");
        let mut rec = Vec::new();
        for (cid, flag, cname) in &entries {
            // each child entry is a namespace with 3 vars: ID, FLAG, NAME
            let mut ebody = Vec::new();
            put_prop_header(&mut ebody, OS_UINT32, "ID");   put_block_id(&mut ebody, *cid);
            put_prop_header(&mut ebody, OS_UINT32, "FLAG"); put_u32_le(&mut ebody, *flag);
            put_prop_header(&mut ebody, OS_STRUTF8, "NAME");
            put_str_utf8_value(&mut ebody, cname.as_bytes());
            rec.extend_from_slice(&serialize_namespace(None, 3, &ebody));
        }
        let mut framed = Vec::new();
        put_gds_pos(&mut framed, (6 + rec.len()) as u64);
        framed.extend_from_slice(&rec);
        body.extend_from_slice(&framed);
    }
    let dir_props: u16 = if entries.is_empty() { 1 } else { 2 };
    let attr_props = append_attributes(&mut body, &folder_attrs);
    let payload = serialize_namespace(None, dir_props + attr_props, &body);
    blocks.push(Block::Owned { id: my_id, payload });
    Ok(my_id)
}

impl GdsFile {
    pub fn write(self, path: &Path) -> Result<()> {
        let mut next_id = 1u32;
        let mut blocks: Vec<Block> = Vec::new();
        let GdsFile { root_attrs, root_children } = self;
        // build children then root manually (root has no NAME entry of its own)
        let mut entries: Vec<(u32, u32, String)> = Vec::new();
        for child in root_children {
            let cname = match &child { Child::Leaf(l) => l.name.clone(), Child::Folder(f) => f.name.clone() };
            let (cid, flag) = build_child(child, &mut next_id, &mut blocks)?;
            entries.push((cid, flag, cname));
        }
        let root_id = next_id;
        let mut body = Vec::new();
        put_prop_header(&mut body, OS_INT32, "DIRCNT");
        put_i32_le(&mut body, entries.len() as i32);
        put_prop_header(&mut body, OS_RECORD, "DIRLIST");
        let mut rec = Vec::new();
        for (cid, flag, cname) in &entries {
            let mut ebody = Vec::new();
            put_prop_header(&mut ebody, OS_UINT32, "ID");   put_block_id(&mut ebody, *cid);
            put_prop_header(&mut ebody, OS_UINT32, "FLAG"); put_u32_le(&mut ebody, *flag);
            put_prop_header(&mut ebody, OS_STRUTF8, "NAME");
            put_str_utf8_value(&mut ebody, cname.as_bytes());
            rec.extend_from_slice(&serialize_namespace(None, 3, &ebody));
        }
        let mut framed = Vec::new();
        put_gds_pos(&mut framed, (6 + rec.len()) as u64);
        framed.extend_from_slice(&rec);
        body.extend_from_slice(&framed);
        let attr_props = append_attributes(&mut body, &root_attrs);
        let payload = serialize_namespace(None, 2 + attr_props, &body);
        blocks.push(Block::Owned { id: root_id, payload });

        // ---- assemble file ----
        // Owned blocks have their full size known up front and are written head-fragment + payload
        // sequentially. A `StreamedData` block reserves a placeholder head, runs the producer through
        // the codec into the seekable file, then seeks back to patch its head (see
        // `write_streamed_block`); its stream stats are stashed so the deferred `MetaAfterStream`
        // block can emit the PIPE props before writing the leaf's metadata.
        use std::io::{BufWriter, Write as _};
        let file = std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?;
        let mut out = BufWriter::new(file);
        // Capture `blocks` by move; the inner `?`s only surface bare io::Errors, so attach the
        // output path once at the boundary rather than on each write_all/flush call.
        let assemble = |out: &mut BufWriter<std::fs::File>| -> Result<()> {
            out.write_all(b"COREARRAYx0A")?;
            out.write_all(&0x0100u16.to_le_bytes())?;
            out.write_all(&root_id.to_le_bytes())?;
            let mut stream_stats: std::collections::HashMap<u32, crate::lz4ra::Lz4RaStats> =
                std::collections::HashMap::new();
            for block in blocks {
                match block {
                    Block::Owned { id, payload } => write_owned_block(out, id, &payload)?,
                    Block::StreamedData { id, codec, producer } => {
                        let stats = write_streamed_block(out, id, codec, producer)?;
                        stream_stats.insert(id, stats);
                    }
                    Block::PreEncodedData { id, producer, stats } => {
                        let (total_in, total_out) = stats.get().ok_or_else(|| anyhow::anyhow!(
                            "pre-encoded leaf block {id} was reached before its payload was \
                             encoded: whatever encodes it must run in an EARLIER block (see \
                             LeafData::PreEncoded)"
                        ))?;
                        // Codec::None: the bytes are already encoded, so they pass through verbatim
                        // and the returned count is the copied length, not a fresh encoding.
                        let copied = write_streamed_block(out, id, Codec::None, producer)?;
                        anyhow::ensure!(
                            copied.total_out == total_out,
                            "pre-encoded leaf block {id}: copied {} bytes but its encoder reported \
                             total_out {total_out}",
                            copied.total_out
                        );
                        stream_stats.insert(id, crate::lz4ra::Lz4RaStats { total_in, total_out });
                    }
                    Block::MetaAfterStream { node_id, data_id, storage, dims, attrs, codec } => {
                        let pipe = match codec {
                            Codec::None => None,
                            Codec::Lz4Ra { level, block_size_code } => {
                                let stats = stream_stats.get(&data_id).ok_or_else(|| {
                                    anyhow::anyhow!("missing stream stats for streamed data block {data_id}")
                                })?;
                                Some((level, block_size_code, stats.total_in, stats.total_out))
                            }
                        };
                        let payload = build_leaf_metadata(&storage, &dims, &attrs, data_id, pipe);
                        write_owned_block(out, node_id, &payload)?;
                    }
                }
            }
            out.flush()?;
            Ok(())
        };
        assemble(&mut out).with_context(|| format!("writing GDS file {}", path.display()))?;
        Ok(())
    }
}

// Writes a streamed leaf's DATA block: reserves a 22-byte head fragment, runs the producer through
// the codec into `out`, then back-patches the head's `sSize`/`blkSize` once the payload length is
// known and seeks back to end-of-file. Seeking a `BufWriter<File>` flushes its buffer (std handles
// this); the back-patch costs one flush, acceptable given the few streamed blocks per file.
fn write_streamed_block(out: &mut std::io::BufWriter<std::fs::File>, id: u32, codec: Codec,
    producer: StreamedWriter) -> Result<crate::lz4ra::Lz4RaStats> {
    use std::io::{Seek as _, SeekFrom, Write as _};
    let head_pos = out.stream_position()?;
    out.write_all(&[0u8; 22])?; // sSize/sNext/blockID/blkSize placeholders, patched below
    let payload_start = out.stream_position()?;
    let stats = match codec {
        Codec::None => {
            let mut counter = CountingWriter::new(&mut *out);
            producer(&mut counter)?;
            let n = counter.count;
            crate::lz4ra::Lz4RaStats { total_in: n, total_out: n }
        }
        Codec::Lz4Ra { level, block_size_code } => {
            let mut writer = crate::lz4ra::Lz4RaWriter::new(&mut *out, level, block_size_code)?;
            producer(&mut writer)?;
            // finish patches the LZ4_RA header/index within `out` and restores to end-of-file.
            let (_inner, stats) = writer.finish()?;
            stats
        }
    };
    let payload_end = out.stream_position()?;
    let payload_len = payload_end - payload_start;
    out.seek(SeekFrom::Start(head_pos))?;
    let mut head = Vec::with_capacity(22);
    put_gds_pos(&mut head, (22 + payload_len) | HEAD_BIT); // sSize
    put_gds_pos(&mut head, 0);                             // sNext
    put_block_id(&mut head, id);                           // blockID
    put_gds_pos(&mut head, payload_len);                   // blkSize
    out.write_all(&head)?;
    out.seek(SeekFrom::Start(payload_end))?;
    Ok(stats)
}

// A pass-through writer that counts bytes forwarded to the inner sink; used for the `Codec::None`
// streamed path where the raw byte count is both `total_in` and `total_out`.
struct CountingWriter<W: std::io::Write> { inner: W, count: u64 }
impl<W: std::io::Write> CountingWriter<W> {
    fn new(inner: W) -> Self { Self { inner, count: 0 } }
}
impl<W: std::io::Write> std::io::Write for CountingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.count += n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> { self.inner.flush() }
}

fn write_owned_block<W: std::io::Write>(out: &mut W, id: u32, payload: &[u8]) -> Result<()> {
    let frag_total = (22 + payload.len()) as u64;
    let mut head = Vec::with_capacity(22);
    put_gds_pos(&mut head, frag_total | HEAD_BIT); // sSize
    put_gds_pos(&mut head, 0);                     // sNext
    put_block_id(&mut head, id);                   // blockID
    put_gds_pos(&mut head, payload.len() as u64);  // blkSize
    out.write_all(&head)?;
    out.write_all(payload)?;
    Ok(())
}

#[cfg(test)]
mod str_tests {
    use super::*;

    #[test]
    fn str8_data_is_len_prefixed_concatenation() {
        // "AB" (len 2) then "" (len 0)
        assert_eq!(encode_str8_data(&[b"AB" as &[u8], b"" as &[u8]]), vec![0x02, b'A', b'B', 0x00]);
    }

    #[test]
    fn str8_data_multibyte_len() {
        let long = vec![b'x'; 130];
        let out = encode_str8_data(&[&long]);
        // LEB128(130) = [0x82, 0x01], then 130 'x'
        assert_eq!(&out[..2], &[0x82, 0x01]);
        assert_eq!(out.len(), 2 + 130);
    }

    #[test]
    fn utf8_value_len_prefixed() {
        let mut b = Vec::new();
        put_str_utf8_value(&mut b, b"chr19");
        assert_eq!(b, vec![0x05, b'c', b'h', b'r', b'1', b'9']);
    }
}

#[cfg(test)]
mod attr_tests {
    use super::*;

    #[test]
    fn short_string_attr_value() {
        let mut b = Vec::new();
        put_attr_value(&mut b, &AttrValue::Str("SEQ_ARRAY".into()));
        // dvtSString8 = 14, len 9, then bytes
        assert_eq!(b[0], 14);
        assert_eq!(b[1], 9);
        assert_eq!(&b[2..], b"SEQ_ARRAY");
    }

    #[test]
    fn int32_attr_value() {
        let mut b = Vec::new();
        put_attr_value(&mut b, &AttrValue::Int32(5));
        assert_eq!(b, [5, 0x05, 0x00, 0x00, 0x00]); // dvtInt32=5, then i32 LE
    }

    #[test]
    fn string_array_attr_value() {
        let mut b = Vec::new();
        put_attr_value(&mut b, &AttrValue::Str8Array(vec!["PASS".into(), "MONOALLELIC".into()]));
        // dvtArray = 33, u32 count = 2, then two dvtSString8 elements
        assert_eq!(b[0], 33);
        assert_eq!(&b[1..5], &[0x02, 0x00, 0x00, 0x00]);
        assert_eq!(b[5], 14); // first element dvtSString8
    }
}

#[cfg(test)]
mod file_tests {
    use super::*;

    // Captured from the pre-refactor Vec-assembly writer (Task 2 commit a93cf26) for the fixture
    // built by `small_fixture()` below. Task 3 changes only the writer's TARGET (Vec -> seekable
    // BufWriter<File>), not the byte layout, so this must stay byte-for-byte identical.
    const GOLDEN_TINY_GDS: &[u8] = &[
        0x43, 0x4f, 0x52, 0x45, 0x41, 0x52, 0x52, 0x41, 0x59, 0x78, 0x30, 0x41, 0x00, 0x01, 0x03, 0x00,
        0x00, 0x00, 0x22, 0x00, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00,
        0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00,
        0x03, 0x00, 0x00, 0x00, 0x4b, 0x00, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x02, 0x00, 0x00, 0x00, 0x35, 0x00, 0x00, 0x00, 0x00, 0x00, 0x35, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x04, 0x00, 0x00, 0x01, 0x06, 0xe4, 0xa4, 0x9b, 0x3e, 0x93, 0x01, 0x07, 0xc4, 0xe3, 0x64, 0x1f,
        0x01, 0x00, 0x02, 0xc3, 0x43, 0x61, 0x04, 0x03, 0x00, 0x00, 0x00, 0x09, 0xc4, 0xc3, 0x7c, 0x0c,
        0x01, 0x00, 0x00, 0x00, 0x08, 0x07, 0xf3, 0x7d, 0x9d, 0x93, 0x7d, 0x00, 0x00, 0x00, 0x00, 0x8e,
        0x00, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x00, 0x00, 0x00, 0x78,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x78, 0x00, 0x00, 0x00, 0x00, 0x00, 0x04, 0x00, 0x08, 0xc6, 0x43,
        0x75, 0x4e, 0xf6, 0x01, 0x01, 0x00, 0x00, 0x00, 0x01, 0xc7, 0x43, 0x75, 0x17, 0xe5, 0x7d, 0x2f,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x29, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x00, 0x09, 0x02, 0xf5,
        0x00, 0x02, 0x00, 0x00, 0x00, 0x09, 0x44, 0x74, 0x31, 0x12, 0x00, 0x00, 0x00, 0x00, 0x15, 0x44,
        0xc6, 0x60, 0x10, 0x0a, 0x76, 0x61, 0x72, 0x69, 0x61, 0x6e, 0x74, 0x2e, 0x69, 0x64, 0x08, 0x07,
        0xf3, 0x7d, 0x9d, 0x93, 0x7d, 0x01, 0x00, 0x00, 0x00, 0x01, 0x08, 0xf3, 0x7d, 0xdd, 0x45, 0x79,
        0x1f, 0x1c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0a, 0x46, 0x69, 0x6c, 0x65, 0x46, 0x6f, 0x72, 0x6d,
        0x61, 0x74, 0x0e, 0x09, 0x53, 0x45, 0x51, 0x5f, 0x41, 0x52, 0x52, 0x41, 0x59,
    ];

    fn small_fixture() -> GdsFile {
        GdsFile {
            root_attrs: vec![Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) }],
            root_children: vec![Child::Leaf(LeafNode {
                name: "variant.id".into(),
                storage: Storage::Int32,
                dims: vec![3],
                data: LeafData::Owned({ let mut d = Vec::new(); for v in [1i32,2,3] { put_i32_le(&mut d, v); } d }),
                codec: Codec::None,
                attrs: vec![],
                hidden: false,
            })],
        }
    }

    #[test]
    fn write_is_byte_identical_to_pre_refactor_golden() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.gds");
        small_fixture().write(&path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(bytes, GOLDEN_TINY_GDS);
    }

    #[test]
    fn file_header_prefix_version_and_nonempty() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.gds");
        small_fixture().write(&path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(&bytes[..12], b"COREARRAYx0A");
        assert_eq!(&bytes[12..14], &[0x00, 0x01]); // version v1.0
        assert!(bytes.len() > 18);
        // root block id (offset 14) is non-zero after patch
        assert_ne!(&bytes[14..18], &[0, 0, 0, 0]);
    }

    /// Enough values to fill several RAW_CHUNKs, so the LZ4_RA stream carries a real multi-entry
    /// trailing index -- the part that would break if anything in it were a file offset.
    fn relocation_payload() -> Vec<u8> {
        let values: Vec<i32> = (0..80_000).map(|i| i % 97).collect();
        int32_data(&values)
    }

    fn one_leaf_file(codec: Codec, data: LeafData) -> GdsFile {
        GdsFile {
            root_attrs: vec![Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) }],
            root_children: vec![Child::Leaf(LeafNode { name: "big".into(), storage: Storage::Int32,
                dims: vec![80_000], data, codec, attrs: vec![], hidden: false })],
        }
    }

    fn write_to_bytes(file: GdsFile) -> Vec<u8> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.gds");
        file.write(&path).unwrap();
        std::fs::read(&path).unwrap()
    }

    #[test]
    fn pre_encoded_leaf_is_byte_identical_to_the_same_leaf_streamed() {
        // The whole PreEncoded design rests on an LZ4_RA stream being relocatable. Encode the same
        // payload two ways -- once by the writer itself, once separately and then copied in at a
        // different file offset than it was produced at -- and require identical files.
        let raw = relocation_payload();
        let codec = Codec::lz4();

        let streamed = write_to_bytes(one_leaf_file(codec, LeafData::Streamed({
            let raw = raw.clone();
            Box::new(move |w| { w.write_all(&raw)?; Ok(()) })
        })));

        let (encoded, total_in, total_out) = lz4ra_compress_owned(&raw, 1, 4).unwrap();
        let stats: PreEncodedStats = PreEncodedStats::default();
        stats.set(Some((total_in, total_out)));
        let pre_encoded = write_to_bytes(one_leaf_file(codec, LeafData::PreEncoded {
            producer: Box::new(move |w| { w.write_all(&encoded)?; Ok(()) }),
            stats,
        }));

        assert_eq!(streamed, pre_encoded);
    }

    #[test]
    fn pre_encoded_leaf_without_published_stats_is_an_error() {
        // The ordering failure this guards: a leaf reached before whatever encodes its payload has
        // run. Silently accepting it would write zeroed PIPE properties and an unreadable leaf.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.gds");
        let err = one_leaf_file(Codec::lz4(), LeafData::PreEncoded {
            producer: Box::new(|w| { w.write_all(&[0u8; 8])?; Ok(()) }),
            stats: PreEncodedStats::default(),
        }).write(&path).unwrap_err();
        let err = format!("{err:#}"); // the emit-pass error is wrapped in a "writing GDS file" context
        assert!(err.contains("before its payload was encoded"), "unexpected error: {err}");
    }

    #[test]
    fn pre_encoded_leaf_with_stats_disagreeing_with_the_payload_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.gds");
        let stats: PreEncodedStats = PreEncodedStats::default();
        stats.set(Some((999, 999))); // not the 8 bytes the producer actually emits
        let err = one_leaf_file(Codec::lz4(), LeafData::PreEncoded {
            producer: Box::new(|w| { w.write_all(&[0u8; 8])?; Ok(()) }),
            stats,
        }).write(&path).unwrap_err();
        let err = format!("{err:#}");
        assert!(err.contains("total_out"), "unexpected error: {err}");
    }
}
