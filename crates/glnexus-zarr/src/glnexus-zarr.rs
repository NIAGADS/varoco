//! Zarr v2 store writing: metadata, chunk framing and codecs. Knows nothing about genomics.
//!
//! Zarr v2 rather than v3 because the VCF-Zarr specification version 0.5 is written against
//! "Zarr storage specification version 2" and defines no sharding.

use anyhow::{Context, Result};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

pub mod store;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DType {
    Int8,
    Int16,
    Int32,
    Int64,
    Float32,
    Bool,
    /// numpy `<U1`: one UCS-4 code point, four bytes little-endian.
    Char,
    VlenUtf8,
}

impl DType {
    pub fn zarr_str(self) -> &'static str {
        match self {
            DType::Int8 => "|i1",
            DType::Int16 => "<i2",
            DType::Int32 => "<i4",
            DType::Int64 => "<i8",
            DType::Float32 => "<f4",
            DType::Bool => "|b1",
            DType::Char => "<U1",
            DType::VlenUtf8 => "|O",
        }
    }

    /// Bytes per element in the uncompressed buffer, or `None` for the variable-width string
    /// dtype, whose buffer is framed by `vlen_utf8_frame` instead.
    pub fn fixed_size(self) -> Option<usize> {
        match self {
            DType::Int8 | DType::Bool => Some(1),
            DType::Int16 => Some(2),
            DType::Int32 | DType::Float32 | DType::Char => Some(4),
            DType::Int64 => Some(8),
            DType::VlenUtf8 => None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ArraySpec {
    pub name: String,
    pub shape: Vec<usize>,
    pub chunks: Vec<usize>,
    pub dtype: DType,
    pub dimension_names: Vec<String>,
    pub description: Option<String>,
    pub clevel: i32,
}

impl ArraySpec {
    pub fn zarray_json(&self) -> Result<String> {
        // A 1-byte dtype makes byte shuffle an identity transform; emitting the filter anyway
        // would cost a numcodecs round trip on every chunk for nothing.
        let filters = match self.dtype {
            DType::VlenUtf8 => serde_json::json!([{"id": "vlen-utf8"}]),
            other => match other.fixed_size() {
                Some(size) if size > 1 => {
                    serde_json::json!([{"id": "shuffle", "elementsize": size}])
                }
                _ => serde_json::Value::Null,
            },
        };
        // Numeric and bool arrays take a null fill: an absent chunk then reads as zeros, and
        // `<U1` zeros are the empty string, which is exactly the spec's string fill.
        let fill_value = match self.dtype {
            DType::VlenUtf8 => serde_json::json!(""),
            _ => serde_json::Value::Null,
        };
        let value = serde_json::json!({
            "chunks": self.chunks,
            "compressor": {"id": "zstd", "level": self.clevel},
            "dimension_separator": ".",
            "dtype": self.dtype.zarr_str(),
            "fill_value": fill_value,
            "filters": filters,
            "order": "C",
            "shape": self.shape,
            "zarr_format": 2,
        });
        serde_json::to_string(&value).context("serialising .zarray")
    }

    pub fn zattrs_json(&self) -> Result<String> {
        let mut map = serde_json::Map::new();
        map.insert(
            "_ARRAY_DIMENSIONS".to_string(),
            serde_json::json!(self.dimension_names),
        );
        if let Some(description) = &self.description {
            map.insert("description".to_string(), serde_json::json!(description));
        }
        serde_json::to_string(&serde_json::Value::Object(map)).context("serialising .zattrs")
    }

    pub fn chunk_grid(&self) -> Vec<usize> {
        self.shape
            .iter()
            .zip(&self.chunks)
            .map(|(&dim, &chunk)| if chunk == 0 { 0 } else { dim.div_ceil(chunk) })
            .collect()
    }

    /// Callers on a data path (`write_chunk`, `write_string_chunk`) must check `indices.len() ==
    /// self.shape.len()` themselves before calling this -- unlike every sibling check in this
    /// crate, a mismatch here has no natural `Result` to report through, so this function stays
    /// a pure formatter rather than a second place that must decide how to fail.
    pub fn chunk_key(&self, indices: &[usize]) -> String {
        indices.iter().map(|index| index.to_string()).collect::<Vec<_>>().join(".")
    }

    /// Elements in one chunk. Always the full chunk shape: Zarr v2 pads the trailing chunk of
    /// each dimension and readers trim it with `shape`, so a short buffer is unreadable.
    pub fn chunk_element_count(&self, _indices: &[usize]) -> usize {
        self.chunks.iter().product()
    }
}

pub fn zgroup_json() -> &'static str {
    r#"{"zarr_format":2}"#
}

/// numcodecs `Shuffle`: regroup a buffer so all byte-0s of each element come first, then all
/// byte-1s, and so on. zstd then sees runs of a near-constant high byte instead of interleaved
/// noise.
///
/// Callers guarantee `source.len() % element_size == 0` (`encode_chunk` enforces it). numcodecs
/// REJECTS a ragged buffer on decode, so shuffling one would yield an undecodable chunk; this
/// returns it untouched instead.
pub fn shuffle(source: &[u8], element_size: usize) -> Vec<u8> {
    if element_size <= 1 || !source.len().is_multiple_of(element_size) {
        return source.to_vec();
    }
    let count = source.len() / element_size;
    let mut out = vec![0u8; source.len()];
    for byte_index in 0..element_size {
        let offset = byte_index * count;
        for element in 0..count {
            out[offset + element] = source[element * element_size + byte_index];
        }
    }
    out
}

/// numcodecs `VLenUTF8`: a u32 element count, then each value as a u32 byte length followed by
/// its UTF-8 bytes. All little-endian.
pub fn vlen_utf8_frame(values: &[&str]) -> Vec<u8> {
    let payload: usize = values.iter().map(|value| value.len() + 4).sum();
    let mut out = Vec::with_capacity(payload + 4);
    out.extend_from_slice(&(values.len() as u32).to_le_bytes());
    for value in values {
        out.extend_from_slice(&(value.len() as u32).to_le_bytes());
        out.extend_from_slice(value.as_bytes());
    }
    out
}

pub fn compress(payload: &[u8], clevel: i32) -> Result<Vec<u8>> {
    zstd::bulk::compress(payload, clevel).context("zstd-compressing a chunk")
}

/// Apply the array's filter chain then its compressor, in Zarr v2 order.
pub fn encode_chunk(spec: &ArraySpec, raw: &[u8]) -> Result<Vec<u8>> {
    let element_size = spec.dtype.fixed_size().with_context(|| {
        format!("{} holds strings; use encode_string_chunk", spec.name)
    })?;
    anyhow::ensure!(
        raw.len().is_multiple_of(element_size),
        "{}: chunk buffer of {} bytes is not a whole number of {}-byte elements",
        spec.name,
        raw.len(),
        element_size,
    );
    // Borrow rather than copy when byte shuffle is an identity transform; `raw.to_vec()` here
    // would duplicate every 1-byte chunk (GT, both masks, phased) for nothing.
    let filtered: std::borrow::Cow<[u8]> = if element_size > 1 {
        std::borrow::Cow::Owned(shuffle(raw, element_size))
    } else {
        std::borrow::Cow::Borrowed(raw)
    };
    compress(&filtered, spec.clevel)
}

pub fn encode_string_chunk(spec: &ArraySpec, values: &[&str]) -> Result<Vec<u8>> {
    anyhow::ensure!(
        spec.dtype == DType::VlenUtf8,
        "{}: encode_string_chunk on a non-string dtype {}",
        spec.name,
        spec.dtype.zarr_str(),
    );
    compress(&vlen_utf8_frame(values), spec.clevel)
}

pub struct ZarrWriter<'a> {
    store: &'a dyn store::Store,
    /// Total bytes handed to the store, across every key (metadata and chunks alike). `Relaxed`
    /// is fine: this is a monotonic counter read only after the writer's pool has joined, not a
    /// synchronization point between puts.
    bytes_written: AtomicU64,
    /// Count of `.zarray` keys written, i.e. the number of distinct arrays in the store. Reported
    /// instead of hand-maintained so a caller printing a summary line cannot drift from reality
    /// when an array is added.
    array_count: AtomicUsize,
}

impl<'a> ZarrWriter<'a> {
    pub fn new(store: &'a dyn store::Store) -> Self {
        Self { store, bytes_written: AtomicU64::new(0), array_count: AtomicUsize::new(0) }
    }

    pub fn bytes_written(&self) -> u64 {
        self.bytes_written.load(Ordering::Relaxed)
    }

    pub fn array_count(&self) -> usize {
        self.array_count.load(Ordering::Relaxed)
    }

    /// Every store write funnels through here so `bytes_written` never misses a key.
    fn put(&self, key: &str, bytes: &[u8]) -> Result<()> {
        self.store.put(key, bytes)?;
        self.bytes_written.fetch_add(bytes.len() as u64, Ordering::Relaxed);
        Ok(())
    }

    pub fn write_root(&self, attributes: &serde_json::Value) -> Result<()> {
        self.put(".zgroup", zgroup_json().as_bytes())?;
        let attributes = serde_json::to_string(attributes).context("serialising root .zattrs")?;
        self.put(".zattrs", attributes.as_bytes())
    }

    pub fn write_array_metadata(&self, spec: &ArraySpec) -> Result<()> {
        self.put(&format!("{}/.zarray", spec.name), spec.zarray_json()?.as_bytes())?;
        self.array_count.fetch_add(1, Ordering::Relaxed);
        self.put(&format!("{}/.zattrs", spec.name), spec.zattrs_json()?.as_bytes())
    }

    pub fn write_chunk(&self, spec: &ArraySpec, indices: &[usize], raw: &[u8]) -> Result<()> {
        anyhow::ensure!(
            indices.len() == spec.shape.len(),
            "{}: chunk index rank {} does not match array rank {}",
            spec.name,
            indices.len(),
            spec.shape.len(),
        );
        let element_size = spec.dtype.fixed_size().with_context(|| {
            format!("{} holds strings; use write_string_chunk", spec.name)
        })?;
        let expected = spec.chunk_element_count(indices) * element_size;
        anyhow::ensure!(
            raw.len() == expected,
            "{}: chunk {} is {} bytes, expected {} — Zarr v2 pads trailing chunks to full size",
            spec.name,
            spec.chunk_key(indices),
            raw.len(),
            expected,
        );
        let encoded = encode_chunk(spec, raw)?;
        self.put(&format!("{}/{}", spec.name, spec.chunk_key(indices)), &encoded)
    }

    pub fn write_string_chunk(
        &self,
        spec: &ArraySpec,
        indices: &[usize],
        values: &[&str],
    ) -> Result<()> {
        anyhow::ensure!(
            indices.len() == spec.shape.len(),
            "{}: chunk index rank {} does not match array rank {}",
            spec.name,
            indices.len(),
            spec.shape.len(),
        );
        let expected = spec.chunk_element_count(indices);
        anyhow::ensure!(
            values.len() == expected,
            "{}: chunk {} has {} values, expected {}",
            spec.name,
            spec.chunk_key(indices),
            values.len(),
            expected,
        );
        let encoded = encode_string_chunk(spec, values)?;
        self.put(&format!("{}/{}", spec.name, spec.chunk_key(indices)), &encoded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use store::Store;

    fn genotype_spec() -> ArraySpec {
        ArraySpec {
            name: "call_genotype".to_string(),
            shape: vec![141_873, 25_000, 2],
            chunks: vec![1000, 10_000, 2],
            dtype: DType::Int8,
            dimension_names: vec!["variants".into(), "samples".into(), "ploidy".into()],
            description: None,
            clevel: 7,
        }
    }

    #[test]
    fn one_byte_dtype_gets_no_shuffle_filter() {
        let json = genotype_spec().zarray_json().unwrap();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(value["dtype"], "|i1");
        assert_eq!(value["zarr_format"], 2);
        assert_eq!(value["order"], "C");
        assert!(value["filters"].is_null(), "byte shuffle on a 1-byte dtype is a no-op");
        assert_eq!(value["compressor"]["id"], "zstd");
        assert_eq!(value["compressor"]["level"], 7);
        assert!(value["fill_value"].is_null());
        assert_eq!(value["chunks"], serde_json::json!([1000, 10_000, 2]));
    }

    #[test]
    fn wide_dtype_gets_shuffle_with_its_element_size() {
        let spec = ArraySpec { dtype: DType::Int32, ..genotype_spec() };
        let value: serde_json::Value = serde_json::from_str(&spec.zarray_json().unwrap()).unwrap();
        assert_eq!(value["dtype"], "<i4");
        assert_eq!(value["filters"], serde_json::json!([{"id": "shuffle", "elementsize": 4}]));
    }

    #[test]
    fn string_dtype_is_object_with_vlen_filter_and_empty_fill() {
        let spec = ArraySpec {
            name: "sample_id".into(),
            shape: vec![3],
            chunks: vec![3],
            dtype: DType::VlenUtf8,
            dimension_names: vec!["samples".into()],
            ..genotype_spec()
        };
        let value: serde_json::Value = serde_json::from_str(&spec.zarray_json().unwrap()).unwrap();
        assert_eq!(value["dtype"], "|O");
        assert_eq!(value["filters"], serde_json::json!([{"id": "vlen-utf8"}]));
        assert_eq!(value["fill_value"], "");
    }

    #[test]
    fn char_dtype_is_ucs4() {
        assert_eq!(DType::Char.zarr_str(), "<U1");
        assert_eq!(DType::Char.fixed_size(), Some(4));
        assert_eq!(DType::VlenUtf8.fixed_size(), None);
    }

    #[test]
    fn zattrs_carries_dimensions_and_optional_description() {
        let bare: serde_json::Value =
            serde_json::from_str(&genotype_spec().zattrs_json().unwrap()).unwrap();
        assert_eq!(bare["_ARRAY_DIMENSIONS"], serde_json::json!(["variants", "samples", "ploidy"]));
        assert!(bare.get("description").is_none());

        let described = ArraySpec { description: Some("why".into()), ..genotype_spec() };
        let value: serde_json::Value =
            serde_json::from_str(&described.zattrs_json().unwrap()).unwrap();
        assert_eq!(value["description"], "why");
    }

    #[test]
    fn chunk_grid_rounds_up_and_keys_join_on_dot() {
        let spec = genotype_spec();
        assert_eq!(spec.chunk_grid(), vec![142, 3, 1]);
        assert_eq!(spec.chunk_key(&[141, 2, 0]), "141.2.0");
        assert_eq!(zgroup_json(), r#"{"zarr_format":2}"#);
    }

    #[test]
    fn edge_chunks_are_full_size_not_truncated() {
        // Zarr v2 pads the trailing chunk; a reader trims it using `shape`. Writing a short
        // buffer would make the last chunk unreadable.
        let spec = genotype_spec();
        assert_eq!(spec.chunk_element_count(&[141, 2, 0]), 1000 * 10_000 * 2);
    }

    #[test]
    fn chunk_key_rejects_wrong_rank() {
        // chunk_key itself is a pure formatter with no Result to fail through; the rank check
        // lives in write_chunk/write_string_chunk instead, so it can report an Err on a data
        // path rather than panic like every other rank mismatch in this crate used to.
        let dir = tempfile::tempdir().unwrap();
        let store = store::LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        assert!(writer.write_chunk(&genotype_spec(), &[0, 0], &[0u8; 8]).is_err());
    }

    /// Test-only inverse of `shuffle`, mirroring numcodecs' `_unshuffle`.
    fn unshuffle(source: &[u8], element_size: usize) -> Vec<u8> {
        if element_size <= 1 || !source.len().is_multiple_of(element_size) {
            return source.to_vec();
        }
        let count = source.len() / element_size;
        let mut out = vec![0u8; source.len()];
        for byte_index in 0..element_size {
            let offset = byte_index * count;
            for element in 0..count {
                out[element * element_size + byte_index] = source[offset + element];
            }
        }
        out
    }

    #[test]
    fn shuffle_groups_bytes_by_position() {
        // numcodecs Shuffle: all first bytes, then all second bytes, ...
        let source: Vec<u8> = vec![0x01, 0x02, 0x11, 0x12, 0x21, 0x22];
        assert_eq!(shuffle(&source, 2), vec![0x01, 0x11, 0x21, 0x02, 0x12, 0x22]);
    }

    #[test]
    fn shuffle_round_trips() {
        let source: Vec<u8> = (0..64u8).collect();
        for element_size in [1usize, 2, 4, 8] {
            assert_eq!(unshuffle(&shuffle(&source, element_size), element_size), source);
        }
    }

    #[test]
    fn a_ragged_buffer_never_reaches_the_shuffle() {
        // numcodecs RAISES on a ragged buffer ("Shuffle buffer is not an integer multiple of
        // elementsize"), so a store holding one would be undecodable. `encode_chunk` is the
        // guard; `shuffle` returns such a buffer untouched rather than corrupting it.
        let spec = ArraySpec { dtype: DType::Int32, ..genotype_spec() };
        assert!(encode_chunk(&spec, &[1u8, 2, 3]).is_err());
        assert_eq!(shuffle(&[1u8, 2, 3], 2), vec![1, 2, 3]);
    }

    #[test]
    fn vlen_utf8_frames_count_then_length_prefixed_values() {
        let framed = vlen_utf8_frame(&["A", "", "TG"]);
        let mut expected = Vec::new();
        expected.extend_from_slice(&3u32.to_le_bytes());
        expected.extend_from_slice(&1u32.to_le_bytes());
        expected.extend_from_slice(b"A");
        expected.extend_from_slice(&0u32.to_le_bytes());
        expected.extend_from_slice(&2u32.to_le_bytes());
        expected.extend_from_slice(b"TG");
        assert_eq!(framed, expected);
    }

    #[test]
    fn encode_chunk_shuffles_then_compresses_and_zstd_round_trips() {
        let spec = ArraySpec { dtype: DType::Int32, ..genotype_spec() };
        let raw: Vec<u8> = (0..4096u32).flat_map(|v| v.to_le_bytes()).collect();
        let encoded = encode_chunk(&spec, &raw).unwrap();
        assert!(encoded.len() < raw.len(), "counting integers must compress");
        let decompressed = zstd::bulk::decompress(&encoded, raw.len()).unwrap();
        assert_eq!(unshuffle(&decompressed, 4), raw);
    }

    #[test]
    fn encode_chunk_skips_shuffle_for_one_byte_dtypes() {
        let spec = genotype_spec();
        let raw: Vec<u8> = (0..1024u32).map(|v| (v % 3) as u8).collect();
        let encoded = encode_chunk(&spec, &raw).unwrap();
        assert_eq!(zstd::bulk::decompress(&encoded, raw.len()).unwrap(), raw);
    }

    #[test]
    fn encode_chunk_rejects_a_buffer_that_is_not_whole_elements() {
        let spec = ArraySpec { dtype: DType::Int32, ..genotype_spec() };
        assert!(encode_chunk(&spec, &[1u8, 2, 3]).is_err());
    }

    #[test]
    fn local_store_writes_nested_keys_and_reports_existence() {
        let dir = tempfile::tempdir().unwrap();
        let store = store::LocalStore::new(dir.path().to_path_buf());
        assert!(!store.exists("call_genotype/0.0.0").unwrap());
        store.put("call_genotype/0.0.0", b"payload").unwrap();
        assert!(store.exists("call_genotype/0.0.0").unwrap());
        assert_eq!(
            std::fs::read(dir.path().join("call_genotype").join("0.0.0")).unwrap(),
            b"payload"
        );
        assert_eq!(store.list("").unwrap().len(), 1);
    }

    #[test]
    fn s3_urls_split_into_bucket_and_prefix() {
        assert_eq!(
            store::parse_s3_url("s3://bucket/path/to/store.vcz"),
            Some(("bucket".to_string(), "path/to/store.vcz".to_string()))
        );
        assert_eq!(
            store::parse_s3_url("s3://bucket"),
            Some(("bucket".to_string(), String::new()))
        );
        assert_eq!(store::parse_s3_url("/local/path"), None);
        assert_eq!(store::parse_s3_url("s3://"), None);
        assert_eq!(
            store::parse_s3_url("s3://bucket/path/"),
            Some(("bucket".to_string(), "path".to_string()))
        );
    }

    #[test]
    fn writer_lays_out_metadata_at_the_expected_keys() {
        let dir = tempfile::tempdir().unwrap();
        let store = store::LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        writer.write_root(&serde_json::json!({"vcf_zarr_version": "0.5"})).unwrap();
        let spec = ArraySpec {
            name: "call_genotype".into(),
            shape: vec![4, 2, 2],
            chunks: vec![2, 2, 2],
            dtype: DType::Int8,
            dimension_names: vec!["variants".into(), "samples".into(), "ploidy".into()],
            description: None,
            clevel: 7,
        };
        writer.write_array_metadata(&spec).unwrap();
        writer.write_chunk(&spec, &[0, 0, 0], &[0i8 as u8; 8]).unwrap();
        for key in [".zgroup", ".zattrs", "call_genotype/.zarray", "call_genotype/.zattrs",
                    "call_genotype/0.0.0"] {
            assert!(store.exists(key).unwrap(), "missing {key}");
        }
    }

    #[test]
    fn writer_rejects_a_chunk_of_the_wrong_element_count() {
        let dir = tempfile::tempdir().unwrap();
        let store = store::LocalStore::new(dir.path().to_path_buf());
        let writer = ZarrWriter::new(&store);
        let spec = ArraySpec {
            name: "call_genotype".into(),
            shape: vec![4, 2, 2],
            chunks: vec![2, 2, 2],
            dtype: DType::Int8,
            dimension_names: vec!["variants".into(), "samples".into(), "ploidy".into()],
            description: None,
            clevel: 7,
        };
        // 8 elements expected, 7 given: Zarr v2 pads trailing chunks, so a short buffer is a bug.
        assert!(writer.write_chunk(&spec, &[0, 0, 0], &[0u8; 7]).is_err());
    }
}
