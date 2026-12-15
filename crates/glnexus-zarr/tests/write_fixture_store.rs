//! Writes a small store exercising every dtype to `target/vcz_fixture_store`, for
//! `tests/python/test_zarr_fixture.py` to read back with zarr-python and numcodecs. Run
//! `cargo test -p glnexus-zarr --test write_fixture_store` before the pytest.

use glnexus_zarr::{ArraySpec, DType, ZarrWriter, store::LocalStore};

fn spec(name: &str, shape: Vec<usize>, chunks: Vec<usize>, dtype: DType, dims: &[&str]) -> ArraySpec {
    ArraySpec {
        name: name.to_string(),
        shape,
        chunks,
        dtype,
        dimension_names: dims.iter().map(|d| d.to_string()).collect(),
        description: None,
        clevel: 7,
    }
}

#[test]
fn write_fixture_store() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../target/vcz_fixture_store");
    if root.exists() {
        std::fs::remove_dir_all(&root).unwrap();
    }
    let store = LocalStore::new(root.clone());
    let writer = ZarrWriter::new(&store);
    writer
        .write_root(&serde_json::json!({"vcf_zarr_version": "0.5", "source": "fixture"}))
        .unwrap();

    // (4, 3) int32 counting up, in 2x2 chunks: the trailing chunks are padded, which is what
    // the Python side must see trimmed back to the declared shape.
    let counts = spec("counts", vec![4, 3], vec![2, 2], DType::Int32, &["variants", "samples"]);
    writer.write_array_metadata(&counts).unwrap();
    for (chunk_row, chunk_col) in [(0usize, 0usize), (0, 1), (1, 0), (1, 1)] {
        let mut raw = Vec::new();
        for row in 0..2 {
            for col in 0..2 {
                let (r, c) = (chunk_row * 2 + row, chunk_col * 2 + col);
                let value: i32 = if r < 4 && c < 3 { (r * 3 + c) as i32 } else { -2 };
                raw.extend_from_slice(&value.to_le_bytes());
            }
        }
        writer.write_chunk(&counts, &[chunk_row, chunk_col], &raw).unwrap();
    }

    let flags = spec("flags", vec![4], vec![4], DType::Bool, &["variants"]);
    writer.write_array_metadata(&flags).unwrap();
    writer.write_chunk(&flags, &[0], &[1u8, 0, 1, 0]).unwrap();

    let quality = spec("quality", vec![2], vec![2], DType::Float32, &["variants"]);
    writer.write_array_metadata(&quality).unwrap();
    let mut raw = Vec::new();
    raw.extend_from_slice(&12.5f32.to_le_bytes());
    raw.extend_from_slice(&f32::from_bits(0x7F80_0001).to_le_bytes());
    writer.write_chunk(&quality, &[0], &raw).unwrap();

    let letters = spec("letters", vec![3], vec![3], DType::Char, &["variants"]);
    writer.write_array_metadata(&letters).unwrap();
    let raw: Vec<u8> = ['A', '.', 'Z'].iter().flat_map(|c| (*c as u32).to_le_bytes()).collect();
    writer.write_chunk(&letters, &[0], &raw).unwrap();

    let names = spec("names", vec![3], vec![3], DType::VlenUtf8, &["samples"]);
    writer.write_array_metadata(&names).unwrap();
    writer.write_string_chunk(&names, &[0], &["alpha", "", "gamma"]).unwrap();

    let lengths = spec("lengths", vec![2], vec![2], DType::Int64, &["contigs"]);
    writer.write_array_metadata(&lengths).unwrap();
    let raw: Vec<u8> = [64_444_167i64, 1].iter().flat_map(|v| v.to_le_bytes()).collect();
    writer.write_chunk(&lengths, &[0], &raw).unwrap();

    assert!(root.join(".zgroup").exists());
}
