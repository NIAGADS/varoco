use glnexus_gds::*;

/// Writes a tiny GDS: root with FileFormat attr + sample.id (dStr8) + variant.id (dInt32).
fn write_tiny(path: &std::path::Path) {
    let file = GdsFile {
        root_attrs: vec![
            Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) },
            Attr { name: "FileVersion".into(), value: AttrValue::Str("v1.0".into()) },
        ],
        root_children: vec![
            Child::Leaf(LeafNode { name: "sample.id".into(), storage: Storage::Str8,
                dims: vec![2], data: LeafData::Owned(str8_data(&["S0", "S1"])), codec: Codec::None,
                attrs: vec![], hidden: false }),
            Child::Leaf(LeafNode { name: "variant.id".into(), storage: Storage::Int32,
                dims: vec![3], data: LeafData::Owned(int32_data(&[1, 2, 3])), codec: Codec::None,
                attrs: vec![], hidden: false }),
        ],
    };
    file.write(path).unwrap();
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn r_reads_tiny_gds() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("tiny.gds");
    write_tiny(&path);
    // manual verification step follows in the plan (Step 4)
    assert!(path.exists());
}

/// Writes a fuller GDS: everything in `write_tiny` plus a `genotype/` folder
/// (Bit2 `data`, hidden UInt8 `@data`, empty `extra.index`/`extra`) and an
/// `annotation/qual` Float32 leaf.
fn write_tiny_full(path: &std::path::Path) {
    let file = GdsFile {
        root_attrs: vec![
            Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) },
            Attr { name: "FileVersion".into(), value: AttrValue::Str("v1.0".into()) },
        ],
        root_children: vec![
            Child::Leaf(LeafNode { name: "sample.id".into(), storage: Storage::Str8,
                dims: vec![2], data: LeafData::Owned(str8_data(&["S0", "S1"])), codec: Codec::None,
                attrs: vec![], hidden: false }),
            Child::Leaf(LeafNode { name: "variant.id".into(), storage: Storage::Int32,
                dims: vec![3], data: LeafData::Owned(int32_data(&[1, 2, 3])), codec: Codec::None,
                attrs: vec![], hidden: false }),
            Child::Folder(FolderNode { name: "genotype".into(),
                attrs: vec![Attr { name: "VariableName".into(), value: AttrValue::Str("GT".into()) }],
                children: vec![
                    Child::Leaf(LeafNode { name: "data".into(), storage: Storage::Bit2,
                        dims: vec![1, 2, 2], data: LeafData::Owned(bit2_data(&[0, 1, 1, 0])), codec: Codec::None,
                        attrs: vec![], hidden: false }),
                    Child::Leaf(LeafNode { name: "@data".into(), storage: Storage::UInt8,
                        dims: vec![1], data: LeafData::Owned(uint8_data(&[1])), codec: Codec::None,
                        attrs: vec![], hidden: true }),
                    Child::Leaf(LeafNode { name: "extra.index".into(), storage: Storage::Int32,
                        dims: vec![0, 3], data: LeafData::Owned(vec![]), codec: Codec::None,
                        attrs: vec![], hidden: false }),
                    Child::Leaf(LeafNode { name: "extra".into(), storage: Storage::Int16,
                        dims: vec![0], data: LeafData::Owned(vec![]), codec: Codec::None,
                        attrs: vec![], hidden: false }),
                ], hidden: false }),
            Child::Folder(FolderNode { name: "annotation".into(), attrs: vec![], children: vec![
                Child::Leaf(LeafNode { name: "qual".into(), storage: Storage::Float32,
                    dims: vec![1], data: LeafData::Owned(float32_data(&[30.5])), codec: Codec::None,
                    attrs: vec![], hidden: false }),
            ], hidden: false }),
        ],
    };
    file.write(path).unwrap();
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn r_reads_tiny_full_gds() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("tiny_full.gds");
    write_tiny_full(&path);
    // manual verification step follows in the plan (Step 4)
    assert!(path.exists());
}

/// Asymmetric fixture (4 samples, 2 sites) where site B has 3 ALT alleles: total_layers
/// (1 + 2 = 3), n_samples (4), and ploidy (2) are all distinct, so a reversed-dims bug in
/// `write_seqarray`'s genotype/phase `data` shapes cannot pass R's `seqOpen()`.
fn write_seqarray_asymmetric(path: &std::path::Path) {
    let names = vec!["S0".to_string(), "S1".to_string(), "S2".to_string(), "S3".to_string()];
    let sites = vec![
        Ok(GdsSiteMeta {
            position_1based: 100,
            ref_allele: b"A".to_vec(),
            alt_alleles: vec![b"T".to_vec()],
            af: vec![0.125], monoallelic: false, qual: Some(30),
        }),
        Ok(GdsSiteMeta {
            position_1based: 200,
            ref_allele: b"AC".to_vec(),
            alt_alleles: vec![b"A".to_vec(), b"AT".to_vec(), b"ACG".to_vec()],
            af: vec![0.25, 0.25, 0.125], monoallelic: false, qual: Some(97),
        }),
    ];
    let calls_per_variant: Vec<Vec<GdsCall>> = vec![
        vec![
            GdsCall { a0: Some(0), a1: Some(1) },
            GdsCall { a0: Some(0), a1: Some(0) },
            GdsCall { a0: Some(0), a1: Some(0) },
            GdsCall { a0: Some(0), a1: Some(0) },
        ],
        vec![
            GdsCall { a0: Some(0), a1: Some(1) },
            GdsCall { a0: Some(2), a1: Some(3) }, // ALT index 3 (ACG) needs the 2nd bit2 layer
            GdsCall { a0: Some(0), a1: Some(0) },
            GdsCall { a0: Some(1), a1: Some(2) },
        ],
    ];
    let source: GenotypeSource = Box::new(move |w, pass| {
        let mut elems = Vec::new();
        for (i, calls) in calls_per_variant.iter().enumerate() {
            pass.tally.push_site(calls)?;
            // one GQ per sample per site, with a missing to check it reads back as R's NA
            pass.spill.push_gq([Some(99u8), Some(50), None, Some(7)].into_iter())?;
            elems.clear();
            encode_genotype_layers(calls, pass.layer_counts[i], &mut elems);
            w.write_all(&elems)?;
        }
        Ok(())
    });
    write_seqarray(path, "chr19", &names, Codec::None, sites.into_iter(), false, source,
        FormatOutputs { gq_spill: tempfile::tempfile().unwrap(), allelic_depths: None }).unwrap();
}

/// Writes a GDS whose leaves are LZ4_RA compressed: the tiny single-chunk sanity leaves
/// (`variant.id`, `sample.id`) plus a `big` dInt32 leaf of 400_000 low-entropy values that
/// compress to many chunks inside a SINGLE 256K-threshold RA block — the only configuration
/// that exercises the multi-chunk-per-block decode path under R's LZ4_decompress_safe_continue.
fn write_compressed(path: &std::path::Path) {
    let big: Vec<i32> = (0..400_000i32).map(|i| i / 1000).collect();
    let file = GdsFile {
        root_attrs: vec![
            Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) },
            Attr { name: "FileVersion".into(), value: AttrValue::Str("v1.0".into()) },
        ],
        root_children: vec![
            Child::Leaf(LeafNode { name: "sample.id".into(), storage: Storage::Str8,
                dims: vec![2], data: LeafData::Owned(str8_data(&["S0", "S1"])), codec: Codec::lz4(),
                attrs: vec![], hidden: false }),
            Child::Leaf(LeafNode { name: "variant.id".into(), storage: Storage::Int32,
                dims: vec![3], data: LeafData::Owned(int32_data(&[1, 2, 3])), codec: Codec::lz4(),
                attrs: vec![], hidden: false }),
            Child::Leaf(LeafNode { name: "big".into(), storage: Storage::Int32,
                dims: vec![400_000], data: LeafData::Owned(int32_data(&big)), codec: Codec::lz4(),
                attrs: vec![], hidden: false }),
        ],
    };
    file.write(path).unwrap();
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn r_reads_compressed_gds() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("comp.gds");
    write_compressed(&path);
    // R validation (Step 4): scripts/gds_r_read.sh for the tiny leaves + a full-read stopifnot
    // on `big` — see the task brief. R is the cross-impl gate for the LZ4_RA byte layout.
    assert!(path.exists());
}

/// Writes a GDS with a single root leaf `x` (dInt32, dims [1000]) whose DATA is produced by a
/// STREAMING producer (bytes emitted one i32 at a time, never materialized as a Vec) run through
/// the given `codec`. Exercises `write_streamed_block`'s reserve-head / codec / seek-back-patch
/// path; R must read back `1..1000`.
fn write_streamed(path: &std::path::Path, codec: Codec) {
    let file = GdsFile {
        root_attrs: vec![
            Attr { name: "FileFormat".into(), value: AttrValue::Str("SEQ_ARRAY".into()) },
        ],
        root_children: vec![
            Child::Leaf(LeafNode { name: "x".into(), storage: Storage::Int32, dims: vec![1000],
                data: LeafData::Streamed(Box::new(|w: &mut dyn std::io::Write| {
                    for i in 1..=1000i32 { w.write_all(&i.to_le_bytes())?; }
                    Ok(())
                })),
                codec, attrs: vec![], hidden: false }),
        ],
    };
    file.write(path).unwrap();
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn r_reads_streamed_compressed_gds() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("streamed.gds");
    write_streamed(&path, Codec::lz4());
    // R validation (Step 4): scripts/gds_r_read.sh /tmp/gds_test/streamed.gds x -> 1..1000
    assert!(path.exists());
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn r_reads_streamed_none_gds() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("streamed_none.gds");
    write_streamed(&path, Codec::None);
    // R validation (Step 4): scripts/gds_r_read.sh /tmp/gds_test/streamed_none.gds x -> 1..1000
    assert!(path.exists());
}

#[test]
#[ignore] // requires the Singularity R container; run with --ignored
fn seqarray_asymmetric() {
    let dir = std::path::Path::new("/tmp/gds_test");
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("seq.gds");
    write_seqarray_asymmetric(&path);
    // R validation: singularity exec .../r-base-gds-fuse-digest.4.5.1.sif Rscript
    // .../validate_gds.R /tmp/gds_test/seq.gds  (Section 5 seqOpen is the gate)
    assert!(path.exists());
}
