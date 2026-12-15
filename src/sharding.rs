//! Region-sharded genotyping drivers (Phases 2-4). Phase 2 (`run_partition`) runs discovery
//! + global Phase P with the buckets PERSISTED to disk, writes a pre-genotyping
//!   `unified_sites.parquet` (AN unpopulated — shards don't read AN, Phase 4 fills it) and a
//!   `shard_manifest.json`, then exits without genotyping. Phases 3/4 are wired in later tasks.

use crate::{CliArgs, DiscoveryArtifacts};
use anyhow::{bail, Context, Result};
use glnexus_core::region::RegionSet;
use glnexus_genotyper::ColumnarGenotyper;
use glnexus_storage::shard_manifest::{bucket_files_in_range, group_buckets_into_shards, ShardManifest};
use glnexus_storage::{
    available_system_memory_bytes, derive_bucket_boundaries, load_unified_sites_sync,
    partition_observations, UnifiedAlleleStore,
};
use parquet::arrow::arrow_reader::{
    ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReaderBuilder,
};
use parquet::arrow::arrow_writer::{
    compute_leaves, ArrowColumnChunk, ArrowColumnWriter, ArrowRowGroupWriterFactory,
};
use parquet::arrow::{ArrowWriter, ProjectionMask};
use parquet::basic::{Compression, ZstdLevel};
use parquet::column::writer::ColumnCloseResult;
use parquet::file::metadata::{ColumnChunkMetaData, PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
use parquet::file::reader::ChunkReader;
use parquet::file::properties::WriterProperties;
use parquet::file::writer::SerializedFileWriter;
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use tracing::info;

/// Phase 2: discovery + global Phase P (persisted) + pre-genotyping unified_sites + manifest.
pub fn run_partition(args: &CliArgs, n_shards: usize) -> Result<()> {
    if args.cleanup_intermediates {
        info!("--cleanup-intermediates is a no-op in shard mode; intermediates remain until --assemble");
    }
    let DiscoveryArtifacts {
        store,
        sample_ids,
        ..
    } = crate::discover_streaming(args)?;

    // Pre-genotyping unified_sites (AN/sample_count unpopulated — no set_site_stats_cache call;
    // shards don't read AN, Phase 4 rewrites it).
    let unified_path = args.output_dir.join("unified_sites.parquet");
    store.save_parquet(&unified_path)?;
    info!(
        "Phase 2: wrote pre-genotyping unified_sites.parquet ({} sites)",
        store.sites().len()
    );

    // Write the global sample_map (so Phase 4 has it); same call main() makes.
    crate::save_sample_map(&args.output_dir.join("sample_map.parquet"), &sample_ids)?;

    let total_sites = store.sites().len();
    let num_samples = sample_ids.len();
    // resident_buckets=2: the shard now drives its buckets through the shared Phase-G pipeline,
    // whose prefetch keeps bucket b's record_views resident (being genotyped) while bucket b+1's
    // load builds its own — two buckets live. Memory-neutral: n_shards is operator-chosen and
    // unchanged, so halving bucket_size doubles num_buckets and the buckets-per-shard count while
    // each is half the size; two resident half-buckets == one old full bucket of record_views.
    let budget_bytes = match args.mem_gbytes {
        Some(gb) => gb.saturating_mul(1024 * 1024 * 1024),
        None => available_system_memory_bytes(),
    };
    // Width-aware boundaries so dense multiallelic buckets stay within budget when liftover is
    // on (the sharded genotyper emits the same wide PL/AD/SB sidecar as single mode); with
    // liftover off this is the exact old uniform stride, keeping the region-shard byte-identity
    // gate intact. Frozen into the manifest so every shard reconstructs identical site ranges.
    let bucket_starts =
        derive_bucket_boundaries(budget_bytes, store.sites(), num_samples, 2, args.liftover_fields);

    let bucket_dir = args.output_dir.join("obs_buckets");
    let buckets =
        partition_observations(&args.output_dir, store.sites(), &bucket_starts, &bucket_dir)?;
    let num_buckets = buckets.num_buckets();
    info!(
        "Phase 2: partitioned into {} width-aware buckets (liftover={})",
        num_buckets, args.liftover_fields
    );

    let manifest =
        group_buckets_into_shards(num_buckets, n_shards, &bucket_starts, total_sites, num_samples);
    let manifest_path = args.output_dir.join("shard_manifest.json");
    manifest.write(&manifest_path)?;
    info!(
        "Phase 2: wrote {} ({} shards)",
        manifest_path.display(),
        manifest.shards.len()
    );

    buckets.persist(); // keep obs_buckets/ on disk for the shard processes
    Ok(())
}

/// Phase 3: genotype ONE contiguous bucket-range from the shared Phase-1/2 outputs.
/// Operationally `--db-mode reuse` scoped to a manifest shard: reads the global
/// `unified_sites.parquet`, addresses the shard's bucket parquet files from disk, runs the
/// EXACT main() Phase-G loop over them (slice math, `record_views.clear()`,
/// `build_sample_genotypes=false`), and writes a genotype slice + a per-shard AN/sample_count
/// slice for Phase 4 to concat. AN is NOT cached here — Phase 4 fills it.
pub fn run_shard_genotyping(args: &CliArgs, shard_id: usize) -> Result<()> {
    if args.cleanup_intermediates {
        info!("--cleanup-intermediates is a no-op in shard mode; intermediates remain until --assemble");
    }
    let manifest_path = args
        .manifest
        .as_ref()
        .context("--shard-id requires --manifest")?;
    let manifest = ShardManifest::read(manifest_path)?;
    let entry = manifest
        .shards
        .get(shard_id)
        .with_context(|| {
            format!(
                "shard_id {} not in manifest ({} shards)",
                shard_id,
                manifest.shards.len()
            )
        })?
        .clone();

    // Load ALL sites then slice — unified_sites carries the per-site genotyping inputs
    // (allele freqs, unification map, monoallelic). AN is ignored (Phase 4 fills it).
    let mut all_sites = load_unified_sites_sync(args.output_dir.join("unified_sites.parquet"))?;
    if all_sites.len() != manifest.num_sites {
        bail!(
            "unified_sites has {} sites; manifest expects {}",
            all_sites.len(),
            manifest.num_sites
        );
    }

    let bucket_dir = args.output_dir.join("obs_buckets");
    let groups = bucket_files_in_range(&bucket_dir, entry.bucket_lo, entry.bucket_hi)?;

    let (sample_ids, genotyper) = build_shard_genotyper(args, &manifest)?;

    let out_path = args
        .output_dir
        .join(format!("genotypes_columnar.shard_{:04}.parquet", shard_id));
    let zstd_level = ZstdLevel::try_new(args.zstd_level)
        .unwrap_or_else(|_| ZstdLevel::try_new(3).expect("zstd level 3 is valid"));
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(zstd_level))
        .set_key_value_metadata(glnexus_storage::producer_metadata())
        .build();

    // The per-shard AD/PL/SB sidecar mirrors the non-sharded construction (main.rs:736-750):
    // same schema, and `props.clone()` taken BEFORE `props` is moved into the genotype writer
    // below, so both writers share identical compression + row-group sizing — the sidecar's row
    // groups line up 1:1 with `genotypes_columnar.shard_NNNN.parquet`'s, which Task 2's assembly
    // depends on.
    let sidecar_path = args
        .output_dir
        .join(format!("format_fields.shard_{:04}.parquet", shard_id));
    let sidecar_writer = if args.liftover_fields {
        let sidecar_file = File::create(&sidecar_path)
            .with_context(|| format!("Failed to create {}", sidecar_path.display()))?;
        let writer = ArrowWriter::try_new(
            sidecar_file,
            glnexus_genotyper::columnar_genotyper::sidecar_schema(sample_ids.len()),
            Some(props.clone()),
        )
        .context("Failed to create sidecar parquet writer")?;
        Some(writer)
    } else {
        // Stale-sidecar guard: the genotype shard is truncated via File::create below regardless
        // of --liftover-fields, but a skipped sidecar has no such truncation path — delete any
        // sidecar left behind by an earlier --liftover-fields run of this shard so assemble never
        // splices stale AD/PL/SB values into a fresh non-liftover genotype output.
        if sidecar_path.exists() {
            std::fs::remove_file(&sidecar_path)
                .with_context(|| format!("Failed to remove stale {}", sidecar_path.display()))?;
        }
        None
    };

    let file = File::create(&out_path)
        .with_context(|| format!("Failed to create {}", out_path.display()))?;
    let writer = ArrowWriter::try_new(file, genotyper.schema(), Some(props))
        .context("Failed to create parquet writer")?;
    // Build contiguous bucket descriptors over the GLOBAL site array. The shard genotypes a
    // contiguous sub-range; the core's split_at_mut(lo) skips the sites before the shard's first
    // bucket (present in all_sites but unloaded). Site ranges come from the frozen manifest
    // boundaries (`bucket_starts[b]..bucket_starts[b+1]`) — identical to BucketSet::site_range on
    // the single host — so the genotyped slices are byte-identical to a single-host Phase-G run.
    let bucket_starts = &manifest.bucket_starts;
    let descriptors: Vec<crate::phaseg_loop::BucketRange> = groups
        .iter()
        .enumerate()
        .map(|(i, files)| {
            let b = entry.bucket_lo + i;
            let lo = bucket_starts[b];
            let hi = bucket_starts[b + 1];
            crate::phaseg_loop::BucketRange { lo, hi, paths: files }
        })
        .collect();

    // Drive the shard's buckets through the shared Phase-G pipeline — the shard gains the
    // obs-load prefetch + record_views reclaimer it previously lacked. No trace sink (the
    // production shard path never traces). The returned per-shard AN/sample_count slice is
    // written for Phase 4 to concat; AN is NOT cached here (Phase 4 fills it).
    let (an_slice, sc_slice) = crate::phaseg_loop::run_phaseg_pipeline(
        &mut all_sites,
        &descriptors,
        &sample_ids,
        &genotyper,
        writer,
        sidecar_writer,
        args.row_group_bytes(),
        None,
    )?;

    write_an_sc_slice(
        &args
            .output_dir
            .join(format!("an_sc.shard_{:04}.parquet", shard_id)),
        &an_slice,
        &sc_slice,
    )?;
    info!(
        "Phase 3 shard {}: genotyped sites [{},{}) ({} buckets)",
        shard_id,
        entry.start_site_idx,
        entry.end_site_idx,
        groups.len()
    );
    Ok(())
}

/// Build the shard's genotyper exactly as main() does for the binary-coverage streaming path:
/// `sample_ids` from the Phase-2 `sample_map.parquet` (gVCF header names, in file order),
/// `chrom_id` from the BED via `RegionSet`, and the per-sample (binary) coverage store at
/// `output_dir/coverage`.
pub(crate) fn build_shard_genotyper(
    args: &CliArgs,
    manifest: &ShardManifest,
) -> Result<(Vec<Arc<str>>, ColumnarGenotyper)> {
    // A shard process does not run discovery, so it cannot read the gVCF headers itself.
    // Phase 2 already wrote them to sample_map.parquet in gvcf-list order; read that so a
    // shard labels its samples identically to the run that produced its coverage store.
    // The file-stem fallback (one extension stripped, so `.g.vcf` survives a `.g.vcf.gz`)
    // only covers a store written before sample_map.parquet existed.
    let sample_map_path = args.output_dir.join("sample_map.parquet");
    let sample_ids: Vec<Arc<str>> = if sample_map_path.exists() {
        glnexus_storage::load_sample_names_from_parquet(&sample_map_path)?
    } else {
        glnexus_core::region::load_sample_ids(args.gvcf_list()?)?
    };

    // chrom_id from the BED (single-region processing) — same derivation main() uses.
    let regions = RegionSet::from_bed(&args.bed)
        .with_context(|| format!("Failed to load BED file: {}", args.bed.display()))?;
    let chrom_id = regions.chrom_to_id.values().next().copied().unwrap_or(0);

    let genotyper_config = args.to_genotyper_config();

    // Binary-coverage path: the per-sample coverage store lives at output_dir/coverage.
    let genotyper = crate::build_columnar_genotyper(
        &Some(args.output_dir.join("coverage")),
        glnexus_core::types::RegionRefCoverage::new(),
        &sample_ids,
        genotyper_config,
        chrom_id,
        manifest.num_samples,
        args.debug_provenance,
        std::collections::HashSet::new(),
    )?;
    Ok((sample_ids, genotyper))
}

/// Write a per-shard AN/sample_count slice (one row per site in the shard) as a 2-column
/// parquet. Phase 4 reads these back with `read_an_sc_slice` and concatenates in shard order.
pub(crate) fn write_an_sc_slice(path: &std::path::Path, an: &[u32], sc: &[u32]) -> Result<()> {
    use arrow::array::{ArrayRef, UInt32Array};
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;

    let schema = Arc::new(Schema::new(vec![
        Field::new("an", DataType::UInt32, false),
        Field::new("sample_count", DataType::UInt32, false),
    ]));
    let columns: Vec<ArrayRef> = vec![
        Arc::new(UInt32Array::from(an.to_vec())),
        Arc::new(UInt32Array::from(sc.to_vec())),
    ];
    let batch = RecordBatch::try_new(schema.clone(), columns)
        .context("Failed to create an/sc slice batch")?;

    let file =
        File::create(path).with_context(|| format!("Failed to create {}", path.display()))?;
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(Default::default()))
        .build();
    let mut writer = ArrowWriter::try_new(file, schema, Some(props))
        .context("Failed to create parquet writer")?;
    writer.write(&batch).context("Failed to write an/sc slice")?;
    writer.close().context("Failed to close writer")?;
    Ok(())
}

/// Inverse of `write_an_sc_slice`: read the `(an, sample_count)` columns back in row order.
/// Consumed by Phase 4 (`run_assemble`).
pub(crate) fn read_an_sc_slice(path: &std::path::Path) -> Result<(Vec<u32>, Vec<u32>)> {
    use arrow::array::UInt32Array;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let file = File::open(path).with_context(|| format!("Failed to open {}", path.display()))?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)?.build()?;

    let mut an: Vec<u32> = Vec::new();
    let mut sc: Vec<u32> = Vec::new();
    for batch_result in reader {
        let batch = batch_result?;
        let an_col = batch
            .column(0)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .context("an_sc slice: column 0 is not UInt32")?;
        let sc_col = batch
            .column(1)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .context("an_sc slice: column 1 is not UInt32")?;
        an.extend(an_col.values().iter().copied());
        sc.extend(sc_col.values().iter().copied());
    }
    Ok((an, sc))
}

/// sharded_region COLLECT: row-group-splice the per-window stores (`win_*/`, which the nf process
/// symlinks to the region output dirs) into a single chromosome-wide store. Reuses
/// `splice_row_groups` (a compressed byte-copy, re-encoding only runs of small row groups) — the
/// whole of COLLECT, since there is nothing to filter: each region trims itself to the sites it owns at unification
/// (`retain_owned_sites`), so the windows arrive already disjoint and gapless. Each region also
/// self-discovered (its AN is correct for the sites it owns), so — unlike `run_assemble` — there is
/// no manifest and no cross-region AN assembly: `unified_sites` is spliced as-is.
/// `sample_map.parquet` is not handled here (the COLLECT nf process copies it from a region dir,
/// as it always has).
pub fn run_splice_regions(args: &CliArgs, filtered_dir: &Path) -> Result<()> {
    // `win_<zero-padded-start>/` dirs sort lexically into genomic order (same ordering
    // concat_regions.py relied on via its sorted glob).
    let mut windows: Vec<PathBuf> = std::fs::read_dir(filtered_dir)
        .with_context(|| format!("reading filtered dir {}", filtered_dir.display()))?
        .filter_map(|entry| entry.ok().map(|entry| entry.path()))
        .filter(|path| {
            path.is_dir()
                && path
                    .file_name()
                    .and_then(|name| name.to_str())
                    .is_some_and(|name| name.starts_with("win_"))
        })
        .collect();
    windows.sort();
    if windows.is_empty() {
        bail!("no win_* windows found under {}", filtered_dir.display());
    }

    let geno_parts: Vec<PathBuf> = windows
        .iter()
        .map(|window| window.join("genotypes_columnar.parquet"))
        .collect();
    let sites_parts: Vec<PathBuf> = windows
        .iter()
        .map(|window| window.join("unified_sites.parquet"))
        .collect();
    // The liftover FORMAT-field sidecar is all-or-none across windows: a partial set would
    // misalign the sidecar against the genotype store.
    let sidecar_parts: Vec<PathBuf> = windows
        .iter()
        .map(|window| window.join("format_fields.parquet"))
        .collect();
    let present = sidecar_parts.iter().filter(|path| path.exists()).count();
    if present > 0 && present != sidecar_parts.len() {
        bail!(
            "partial sidecar set: {}/{} windows have format_fields.parquet",
            present,
            sidecar_parts.len()
        );
    }
    let sidecar_parts = (present > 0).then_some(sidecar_parts);

    // Every plan is checked against the row-group limit before any output is written: a
    // chromosome over the limit used to fail only after hours of copying.
    let geno_plan = plan_store_splice(&geno_parts, sidecar_parts.as_deref(), args.row_group_bytes())?;
    let sites_plan = plan_row_group_runs_for(&sites_parts, 0)?;
    check_row_group_limit(&sites_plan, "unified_sites.parquet")?;

    let geno_rows = splice_row_groups(
        &geno_parts,
        &geno_plan,
        &args.output_dir.join("genotypes_columnar.parquet"),
        args.zstd_level,
    )?;
    // Per-region AN is already correct, so a plain ordered splice reassembles unified_sites (no
    // AN rewrite, unlike --assemble).
    let sites_rows = splice_row_groups(
        &sites_parts,
        &sites_plan,
        &args.output_dir.join("unified_sites.parquet"),
        args.zstd_level,
    )?;
    if geno_rows != sites_rows {
        bail!(
            "row mismatch after splice: genotypes={} unified_sites={}",
            geno_rows,
            sites_rows
        );
    }
    if let Some(sidecar_parts) = &sidecar_parts {
        let sidecar_rows = splice_row_groups(
            sidecar_parts,
            &geno_plan,
            &args.output_dir.join("format_fields.parquet"),
            args.zstd_level,
        )?;
        if sidecar_rows != geno_rows {
            bail!(
                "sidecar row mismatch after splice: sidecar={} genotypes={}",
                sidecar_rows,
                geno_rows
            );
        }
    }

    info!(
        "COLLECT splice: {} sites from {} regions",
        geno_rows,
        windows.len()
    );

    check_region_halo(args, &windows, &args.output_dir.join("unified_sites.parquet"))?;
    Ok(())
}

/// Verify `--region-read-pad` was wide enough for the boundaries this run actually used.
///
/// A region's unification only reproduces an unsharded run's near a boundary `b` if the region
/// after `b` read back far enough to see every allele of the overlapping run of sites straddling
/// `b`. So the pad each boundary REQUIRED is `b - start of the merged block containing b`, and the
/// run is safe when the configured pad covers the largest such requirement. Everything needed is
/// in the store just spliced: reading only `start`/`end` (parquet column pruning) never touches a
/// per-sample block, so this stays cheap at 80k.
///
/// Reported, not enforced, when the pad is 0: that is the default and correct for a single-region
/// run, and telling an operator the number they would need is more useful than failing a run whose
/// output is already written.
fn check_region_halo(args: &CliArgs, windows: &[PathBuf], sites_path: &Path) -> Result<()> {
    // Interior boundaries only: the first window's start is the BED start, which no region reads
    // across, and the last window's end is the BED end. The window start comes from the dir NAME
    // (`win_<zero-padded start>`), which every COLLECT path constructs — the on-prem one links
    // region output dirs that carry no region.bed, so the name is the only common source.
    let mut boundaries: Vec<u64> = Vec::new();
    for window in windows.iter().skip(1) {
        let name = window
            .file_name()
            .and_then(|name| name.to_str())
            .context("window dir has no readable name")?;
        boundaries.push(window_start(name)?);
    }
    if boundaries.is_empty() {
        return Ok(());
    }
    let sites = File::open(sites_path).with_context(|| format!("Failed to open {}", sites_path.display()))?;
    let (starts, ends) = read_site_bounds(sites)?;
    report_region_halo(args.region_read_pad, &boundaries, &starts, &ends);
    Ok(())
}

/// The window start a `win_<zero-padded start>` name encodes.
pub(crate) fn window_start(name: &str) -> Result<u64> {
    name.strip_prefix("win_")
        .and_then(|digits| digits.parse::<u64>().ok())
        .with_context(|| format!("window {} is not win_<start>", name))
}

pub(crate) fn report_region_halo(region_read_pad: u64, boundaries: &[u64], starts: &[u64], ends: &[u64]) {
    let (required, worst_boundary) = widest_boundary_requirement(starts, ends, boundaries);
    if required == 0 {
        info!(
            "COLLECT halo check: no boundary of {} falls inside an overlapping site block; \
             --region-read-pad was not needed",
            boundaries.len()
        );
    } else if region_read_pad >= required {
        info!(
            "COLLECT halo check: widest boundary requirement {} bp (at {}), --region-read-pad {} — OK",
            required, worst_boundary, region_read_pad
        );
    } else {
        tracing::warn!(
            "COLLECT halo check: boundary {} sits {} bp inside an overlapping site block but \
             --region-read-pad was {}. The region after that boundary unified without the alleles \
             ending before it, so a site anchored below the boundary may have been dropped by both \
             neighbours. Re-run with --region-read-pad >= {}",
            worst_boundary, required, region_read_pad, required
        );
    }
}

/// Merge the site spans into maximal runs of overlapping sites, and return the largest
/// `boundary - run.start` over boundaries falling strictly inside a run (with the boundary that
/// produced it). That is the halo each boundary needed: read back to the run's start and the
/// region after the boundary sees every allele of the run, so it unifies as an unsharded run does.
/// `starts`/`ends` are in genomic order (the splice preserves it); `boundaries` is small.
fn widest_boundary_requirement(
    starts: &[u64],
    ends: &[u64],
    boundaries: &[u64],
) -> (u64, u64) {
    let (mut required, mut worst) = (0u64, 0u64);
    let mut close_run = |run_start: u64, run_end: u64| {
        for &boundary in boundaries {
            if boundary > run_start && boundary < run_end && boundary - run_start > required {
                required = boundary - run_start;
                worst = boundary;
            }
        }
    };

    let mut run: Option<(u64, u64)> = None;
    for (&start, &end) in starts.iter().zip(ends.iter()) {
        run = Some(match run {
            Some((run_start, run_end)) if start <= run_end => (run_start, run_end.max(end)),
            Some((run_start, run_end)) => {
                close_run(run_start, run_end);
                (start, end)
            }
            None => (start, end),
        });
    }
    if let Some((run_start, run_end)) = run {
        close_run(run_start, run_end);
    }
    (required, worst)
}

/// Read just the `start`/`end` columns of a unified_sites parquet, in row order.
pub(crate) fn read_site_bounds<R: ChunkReader + 'static>(reader: R) -> Result<(Vec<u64>, Vec<u64>)> {
    use arrow::array::UInt64Array;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    use parquet::arrow::ProjectionMask;

    let builder = ParquetRecordBatchReaderBuilder::try_new(reader)?;
    let schema = builder.parquet_schema();
    let start_idx = leaf_index(schema, "start")?;
    let end_idx = leaf_index(schema, "end")?;
    let mask = ProjectionMask::leaves(schema, [start_idx, end_idx]);
    let reader = builder.with_projection(mask).build()?;

    let (mut starts, mut ends) = (Vec::new(), Vec::new());
    for batch_result in reader {
        let batch = batch_result?;
        let start_col = batch
            .column(0)
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("unified_sites: start is not UInt64")?;
        let end_col = batch
            .column(1)
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("unified_sites: end is not UInt64")?;
        starts.extend(start_col.values().iter().copied());
        ends.extend(end_col.values().iter().copied());
    }
    Ok((starts, ends))
}

fn leaf_index(schema: &parquet::schema::types::SchemaDescriptor, name: &str) -> Result<usize> {
    (0..schema.num_columns())
        .find(|&i| schema.column(i).path().string() == name)
        .with_context(|| format!("unified_sites has no `{}` column", name))
}

/// Parquet stores a row group's position as an i16 ordinal, so parquet-rs refuses to open a row
/// group past index `i16::MAX`.
const MAX_ROW_GROUPS_PER_FILE: usize = i16::MAX as usize + 1;

/// For each input file, its output row groups as runs of consecutive input row-group indices.
pub(crate) type SplicePlan = Vec<Vec<Range<usize>>>;

/// Group consecutive row groups into runs, closing a run once its compressed size reaches
/// `close_at_bytes` (`0` keeps every row group on its own).
pub(crate) fn plan_row_group_runs(compressed_sizes: &[u64], close_at_bytes: u64) -> Vec<Range<usize>> {
    let mut runs = Vec::new();
    let mut start = 0;
    let mut accumulated = 0u64;
    for (index, &size) in compressed_sizes.iter().enumerate() {
        accumulated = accumulated.saturating_add(size);
        if accumulated >= close_at_bytes {
            runs.push(start..index + 1);
            start = index + 1;
            accumulated = 0;
        }
    }
    if start < compressed_sizes.len() {
        runs.push(start..compressed_sizes.len());
    }
    runs
}

/// `(rows, compressed bytes)` of each row group, from the footer alone.
fn row_group_layout(path: &Path) -> Result<Vec<(i64, u64)>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let metadata = ParquetMetaDataReader::new()
        .with_page_index_policy(PageIndexPolicy::Skip)
        .parse_and_finish(&file)
        .with_context(|| format!("reading parquet metadata of {}", path.display()))?;
    Ok(row_group_layout_of(&metadata))
}

pub(crate) fn row_group_layout_of(metadata: &ParquetMetaData) -> Vec<(i64, u64)> {
    metadata
        .row_groups()
        .iter()
        .map(|row_group| (row_group.num_rows(), row_group.compressed_size().max(0) as u64))
        .collect()
}

/// Registered by the splice before it byte-copies a column chunk: output bytes
/// `output_offset..+length` are input `input`'s bytes `source_offset..+length`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ExpectedCopy {
    pub(crate) input: usize,
    pub(crate) output_offset: u64,
    pub(crate) source_offset: u64,
    pub(crate) length: u64,
}

/// Where a splice writes. A local file ignores copy registrations; the S3 sink turns them into
/// server-side copies and drops the placeholder bytes the writer pushes through for them.
pub(crate) trait SpliceSink: Write + Send {
    fn expect_copy(&mut self, copy: ExpectedCopy) -> std::io::Result<()>;
}

impl SpliceSink for File {
    fn expect_copy(&mut self, _copy: ExpectedCopy) -> std::io::Result<()> {
        Ok(())
    }
}

/// One parquet file a splice reads.
pub(crate) trait SpliceInput: Sync {
    type CopyReader: ChunkReader;
    type Run: RunOpener;
    fn label(&self) -> String;
    /// `(rows, compressed bytes)` of each row group.
    fn layout(&self) -> Result<Vec<(i64, u64)>>;
    /// Footer and page index.
    fn metadata(&self) -> Result<ParquetMetaData>;
    /// What `append_column` reads byte-copied chunks from.
    fn copy_reader(&self) -> Result<Self::CopyReader>;
    /// What a re-encoded run decodes; `byte_range` spans its column chunks.
    fn run(&self, byte_range: Range<u64>) -> Result<Self::Run>;
    /// Called once this input is fully spliced.
    fn release(&self) {}
}

/// Opens one reader per decoding task of a re-encoded run.
pub(crate) trait RunOpener: Sync {
    type Reader: ChunkReader + 'static;
    fn open(&self) -> Result<Self::Reader>;
}

pub(crate) struct LocalInput(PathBuf);
pub(crate) struct LocalRun(PathBuf);

impl SpliceInput for LocalInput {
    type CopyReader = File;
    type Run = LocalRun;

    fn label(&self) -> String {
        self.0.display().to_string()
    }
    fn layout(&self) -> Result<Vec<(i64, u64)>> {
        row_group_layout(&self.0)
    }
    fn metadata(&self) -> Result<ParquetMetaData> {
        let file = File::open(&self.0).with_context(|| format!("opening {}", self.0.display()))?;
        ParquetMetaDataReader::new()
            .with_page_index_policy(PageIndexPolicy::Optional)
            .parse_and_finish(&file)
            .with_context(|| format!("reading parquet metadata of {}", self.0.display()))
    }
    fn copy_reader(&self) -> Result<File> {
        File::open(&self.0).with_context(|| format!("opening {}", self.0.display()))
    }
    fn run(&self, _byte_range: Range<u64>) -> Result<LocalRun> {
        Ok(LocalRun(self.0.clone()))
    }
}

impl RunOpener for LocalRun {
    type Reader = File;

    // A fresh handle per task: `try_clone`d handles share one file offset across threads.
    fn open(&self) -> Result<File> {
        File::open(&self.0).with_context(|| format!("opening {}", self.0.display()))
    }
}

fn local_inputs(paths: &[PathBuf]) -> Vec<LocalInput> {
    paths.iter().cloned().map(LocalInput).collect()
}

fn plan_row_group_runs_for(paths: &[PathBuf], target_bytes: u64) -> Result<SplicePlan> {
    plan_runs_for_inputs(&local_inputs(paths), target_bytes)
}

pub(crate) fn plan_runs_for_inputs<I: SpliceInput>(inputs: &[I], target_bytes: u64) -> Result<SplicePlan> {
    inputs
        .iter()
        .map(|input| {
            let sizes: Vec<u64> = input.layout()?.into_iter().map(|(_, bytes)| bytes).collect();
            Ok(plan_row_group_runs(&sizes, target_bytes))
        })
        .collect()
}

pub(crate) fn check_row_group_limit(plan: &SplicePlan, name: &str) -> Result<()> {
    let total: usize = plan.iter().map(Vec::len).sum();
    if total > MAX_ROW_GROUPS_PER_FILE {
        bail!(
            "{} would get {} row groups; Parquet allows at most {}. Raise --row-group-mib so that \
             more input row groups merge into each output row group",
            name,
            total,
            MAX_ROW_GROUPS_PER_FILE
        );
    }
    Ok(())
}

/// Phase G closes a row group once an encoded-size ESTIMATE reaches the target, so its row
/// groups can land slightly under it. Closing splice runs at half the target means every row
/// group Phase G wrote is copied, never decoded and merged again.
pub(crate) fn splice_close_at(target_bytes: u64) -> u64 {
    target_bytes / 2
}

fn plan_store_splice(
    genotype_paths: &[PathBuf],
    sidecar_paths: Option<&[PathBuf]>,
    target_bytes: u64,
) -> Result<SplicePlan> {
    let sidecars = sidecar_paths.map(local_inputs);
    plan_store_inputs(&local_inputs(genotype_paths), sidecars.as_deref(), target_bytes)
}

/// Plan the genotype store's splice. The sidecar is spliced with the SAME plan, which keeps it
/// aligned 1:1 with the genotype store only if each input sidecar has its genotype file's
/// row-group row counts, so that is checked here, before anything is written.
pub(crate) fn plan_store_inputs<I: SpliceInput>(
    genotype_inputs: &[I],
    sidecar_inputs: Option<&[I]>,
    target_bytes: u64,
) -> Result<SplicePlan> {
    if let Some(sidecar_inputs) = sidecar_inputs
        && sidecar_inputs.len() != genotype_inputs.len()
    {
        bail!("{} sidecar files for {} genotype files", sidecar_inputs.len(), genotype_inputs.len());
    }
    let mut plan = Vec::with_capacity(genotype_inputs.len());
    let (mut input_row_groups, mut merged_runs) = (0usize, 0usize);
    for (index, genotype_input) in genotype_inputs.iter().enumerate() {
        let layout = genotype_input.layout()?;
        if let Some(sidecar_input) = sidecar_inputs.and_then(|inputs| inputs.get(index)) {
            let sidecar_rows: Vec<i64> = sidecar_input.layout()?.into_iter().map(|(rows, _)| rows).collect();
            let genotype_rows: Vec<i64> = layout.iter().map(|&(rows, _)| rows).collect();
            if sidecar_rows != genotype_rows {
                bail!("{} row groups do not line up with {}", sidecar_input.label(), genotype_input.label());
            }
        }
        let sizes: Vec<u64> = layout.iter().map(|&(_, bytes)| bytes).collect();
        let runs = plan_row_group_runs(&sizes, splice_close_at(target_bytes));
        input_row_groups += sizes.len();
        merged_runs += runs.iter().filter(|run| run.len() > 1).count();
        plan.push(runs);
    }
    let output_row_groups: usize = plan.iter().map(Vec::len).sum();
    info!(
        "splice plan: {} input row groups -> {} output row groups ({} merged by re-encoding, \
         target {} MiB)",
        input_row_groups,
        output_row_groups,
        merged_runs,
        target_bytes / (1024 * 1024)
    );
    check_row_group_limit(&plan, "genotypes_columnar.parquet")?;
    Ok(plan)
}

/// The local splice: `shard_paths` into one file at `out_path`. Returns the rows written.
fn splice_row_groups(
    shard_paths: &[PathBuf],
    plan: &SplicePlan,
    out_path: &Path,
    zstd_level: i32,
) -> Result<usize> {
    let out = File::create(out_path).with_context(|| format!("creating {}", out_path.display()))?;
    Ok(splice_inputs(&local_inputs(shard_paths), plan, out, zstd_level)?.rows)
}

#[cfg(test)]
pub(crate) fn splice_paths_for_tests(paths: &[PathBuf], plan: &SplicePlan, out_path: &Path) -> Result<usize> {
    splice_row_groups(paths, plan, out_path, 3)
}

/// A finished splice: its rows, its footer, and the finished writer that still owns the sink.
pub(crate) struct SpliceOutput<W: SpliceSink> {
    pub(crate) rows: usize,
    pub(crate) metadata: ParquetMetaData,
    pub(crate) writer: SerializedFileWriter<W>,
}

/// Write `inputs` into `sink`, in order, following `plan`. A run of one row group is
/// byte-copied: its already-compressed column chunks and page indexes are appended verbatim (the
/// parquet-concat idiom), so its decoded values are bit-for-bit unchanged. A longer run is
/// decoded and re-encoded as one row group with Phase G's writer settings; that is the only way
/// to merge row groups, because every column chunk carries its own dictionary page. The writer
/// takes the FIRST file's schema and key-value metadata (incl. ARROW:schema and the producing
/// build).
pub(crate) fn splice_inputs<I: SpliceInput, W: SpliceSink>(
    inputs: &[I],
    plan: &SplicePlan,
    sink: W,
    zstd_level: i32,
) -> Result<SpliceOutput<W>> {
    if plan.len() != inputs.len() {
        bail!("splice plan covers {} files, not {}", plan.len(), inputs.len());
    }
    let zstd_level = ZstdLevel::try_new(zstd_level).context("invalid --zstd-level")?;
    let mut sink = Some(sink);
    let mut writer: Option<(SerializedFileWriter<W>, ArrowRowGroupWriterFactory)> = None;
    let mut total_rows = 0usize;
    let mut output_row_groups = 0usize;
    for (input_index, (input, runs)) in inputs.iter().zip(plan).enumerate() {
        let metadata = Arc::new(input.metadata()?);
        let reader_metadata =
            ArrowReaderMetadata::try_new(Arc::clone(&metadata), ArrowReaderOptions::new())
                .with_context(|| format!("reading the arrow schema of {}", input.label()))?;
        let copy_reader = input.copy_reader()?;

        let (file_writer, factory) = match writer.as_mut() {
            Some(pair) => pair,
            None => {
                let props = WriterProperties::builder()
                    .set_compression(Compression::ZSTD(zstd_level))
                    .set_dictionary_enabled(true)
                    .set_key_value_metadata(metadata.file_metadata().key_value_metadata().cloned())
                    .build();
                let schema = metadata.file_metadata().schema_descr().root_schema_ptr();
                let file_writer = SerializedFileWriter::new(
                    sink.take().context("the splice sink was already used")?,
                    schema,
                    Arc::new(props),
                )?;
                let factory =
                    ArrowRowGroupWriterFactory::new(&file_writer, Arc::clone(reader_metadata.schema()));
                writer.insert((file_writer, factory))
            }
        };

        for run in runs {
            if run.is_empty() || run.end > metadata.num_row_groups() {
                bail!(
                    "{} has {} row groups; the splice plan asks for {:?}",
                    input.label(),
                    metadata.num_row_groups(),
                    run
                );
            }
            if run.len() == 1 {
                copy_row_group(file_writer, input_index, &copy_reader, &metadata, run.start)?;
            } else {
                let opener = input.run(run_byte_range(&metadata, run.clone())?)?;
                reencode_row_groups(
                    file_writer,
                    factory,
                    &opener,
                    &input.label(),
                    &reader_metadata,
                    run.clone(),
                    output_row_groups,
                )
                .with_context(|| format!("merging row groups {:?} of {}", run, input.label()))?;
            }
            total_rows += run
                .clone()
                .map(|index| metadata.row_group(index).num_rows() as usize)
                .sum::<usize>();
            output_row_groups += 1;
        }
        input.release();
    }
    let (mut file_writer, _) = writer.context("the splice had no inputs")?;
    let metadata = file_writer.finish()?;
    Ok(SpliceOutput { rows: total_rows, metadata, writer: file_writer })
}

/// The bytes `append_column` copies for a column chunk: from its dictionary page, if it has
/// one, for `compressed_size` bytes.
pub(crate) fn chunk_span(column: &ColumnChunkMetaData) -> Result<(u64, u64)> {
    let start = column.dictionary_page_offset().unwrap_or_else(|| column.data_page_offset());
    Ok((
        u64::try_from(start).context("negative column chunk offset")?,
        u64::try_from(column.compressed_size()).context("negative column chunk size")?,
    ))
}

/// The bytes a run's column chunks span in its file.
fn run_byte_range(metadata: &ParquetMetaData, run: Range<usize>) -> Result<Range<u64>> {
    let mut span: Option<Range<u64>> = None;
    for index in run {
        for column in metadata.row_group(index).columns() {
            let (start, length) = chunk_span(column)?;
            span = Some(match span {
                Some(span) => span.start.min(start)..span.end.max(start + length),
                None => start..start + length,
            });
        }
    }
    span.context("a run with no column chunks")
}

fn copy_row_group<W: SpliceSink, R: ChunkReader>(
    writer: &mut SerializedFileWriter<W>,
    input_index: usize,
    input: &R,
    metadata: &ParquetMetaData,
    index: usize,
) -> Result<()> {
    let row_group = metadata.row_group(index);
    let mut output_offset = writer.bytes_written() as u64;
    for column in row_group.columns() {
        let (source_offset, length) = chunk_span(column)?;
        writer.inner_mut().expect_copy(ExpectedCopy { input: input_index, output_offset, source_offset, length })?;
        output_offset += length;
    }
    let column_indexes = metadata.column_index().and_then(|indexes| indexes.get(index));
    let offset_indexes = metadata.offset_index().and_then(|indexes| indexes.get(index));
    let mut row_group_out = writer.next_row_group()?;
    for (column_index, column) in row_group.columns().iter().enumerate() {
        let close = ColumnCloseResult {
            bytes_written: column.compressed_size() as u64,
            rows_written: row_group.num_rows() as u64,
            metadata: column.clone(),
            bloom_filter: None,
            column_index: column_indexes.and_then(|row| row.get(column_index)).cloned(),
            offset_index: offset_indexes.and_then(|row| row.get(column_index)).cloned(),
        };
        row_group_out.append_column(input, close)?;
    }
    row_group_out.close()?;
    Ok(())
}

/// Decode `run` and encode it as one row group, one root column per task: the genotype store has
/// hundreds of independent columns at biobank scale, and a single reader would decode them all on
/// one core.
fn reencode_row_groups<W: SpliceSink, O: RunOpener>(
    writer: &mut SerializedFileWriter<W>,
    factory: &ArrowRowGroupWriterFactory,
    opener: &O,
    label: &str,
    reader_metadata: &ArrowReaderMetadata,
    run: Range<usize>,
    output_row_group_index: usize,
) -> Result<()> {
    let schema_descr = reader_metadata.metadata().file_metadata().schema_descr_ptr();
    let column_writers = factory.create_column_writers(output_row_group_index)?;
    if column_writers.len() != schema_descr.num_columns() {
        bail!(
            "{} has {} leaf columns; the output schema has {}",
            label,
            schema_descr.num_columns(),
            column_writers.len()
        );
    }
    let mut writers_by_root: Vec<(usize, Vec<ArrowColumnWriter>)> = Vec::new();
    for (leaf, column_writer) in column_writers.into_iter().enumerate() {
        let root = schema_descr.get_column_root_idx(leaf);
        match writers_by_root.last_mut() {
            Some((last_root, writers)) if *last_root == root => writers.push(column_writer),
            _ => writers_by_root.push((root, vec![column_writer])),
        }
    }

    let arrow_schema = Arc::clone(reader_metadata.schema());
    let row_groups: Vec<usize> = run.collect();
    let chunks: Vec<Vec<ArrowColumnChunk>> = writers_by_root
        .into_par_iter()
        .map(|(root, mut writers)| -> Result<Vec<ArrowColumnChunk>> {
            let field = arrow_schema
                .fields()
                .get(root)
                .with_context(|| format!("no arrow field for root column {}", root))?;
            let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(opener.open()?, reader_metadata.clone())
                .with_projection(ProjectionMask::roots(&schema_descr, [root]))
                .with_row_groups(row_groups.clone())
                .build()?;
            for batch in reader {
                let batch = batch?;
                let column = batch.columns().first().context("projected batch has no column")?;
                let leaves = compute_leaves(field, column)?;
                if leaves.len() != writers.len() {
                    bail!(
                        "column {} has {} leaves but {} writers",
                        field.name(),
                        leaves.len(),
                        writers.len()
                    );
                }
                for (column_writer, leaf) in writers.iter_mut().zip(leaves) {
                    column_writer.write(&leaf)?;
                }
            }
            writers
                .into_iter()
                .map(|column_writer| column_writer.close().map_err(anyhow::Error::from))
                .collect()
        })
        .collect::<Result<_>>()?;

    let mut row_group = writer.next_row_group()?;
    for chunk in chunks.into_iter().flatten() {
        chunk.append_to_row_group(&mut row_group)?;
    }
    row_group.close()?;
    Ok(())
}

/// Phase 4: stitch the per-shard outputs into the final result. Ordered-concat the
/// `genotypes_columnar.shard_NNNN.parquet` slices (in shard_id == site order) into one
/// `genotypes_columnar.parquet` via `splice_row_groups` (row-group byte splice — the sharding
/// cell-diff gate, validate_sharding_5k.sh GATE A, still passes 0/0/0), concat the per-shard
/// AN/sample_count slices into the global cache, and rewrite `unified_sites.parquet` WITH that
/// cache so it is byte-identical to a single-host run's unified_sites (Phase 2 wrote it with AN
/// unpopulated). If every shard also has a `format_fields.shard_NNNN.parquet` liftover sidecar
/// (`--liftover-fields`), splice those too, in the identical shard order, into one
/// `format_fields.parquet` — row-group-aligned with the assembled genotype store for free, since
/// Task 1 gives each shard's sidecar the same `set_max_row_group_row_count` as its genotype twin.
pub fn run_assemble(args: &CliArgs) -> Result<()> {
    let manifest = ShardManifest::read(
        args.manifest
            .as_ref()
            .context("--assemble requires --manifest")?,
    )?;

    // (A) Ordered concat of genotype slices -> genotypes_columnar.parquet.
    let out_gt = args.output_dir.join("genotypes_columnar.parquet");
    let genotype_shard_paths: Vec<PathBuf> = manifest
        .shards
        .iter()
        .map(|s| {
            args.output_dir
                .join(format!("genotypes_columnar.shard_{:04}.parquet", s.shard_id))
        })
        .collect();
    let sidecar_shard_paths: Vec<PathBuf> = manifest
        .shards
        .iter()
        .map(|s| {
            args.output_dir
                .join(format!("format_fields.shard_{:04}.parquet", s.shard_id))
        })
        .collect();
    // A 0-count is a non-liftover run (no format_fields.parquet produced); a partial set would
    // silently misalign the sidecar's row groups against the assembled genotype store, which
    // export's row-count staleness guard may not catch, so it is a hard error rather than a
    // best-effort splice.
    let present_sidecars = sidecar_shard_paths.iter().filter(|path| path.is_file()).count();
    if present_sidecars != 0 && present_sidecars != sidecar_shard_paths.len() {
        bail!(
            "partial liftover sidecar shard set: {}/{} shards have a format_fields.shard_NNNN.parquet — expected all shards or none",
            present_sidecars,
            sidecar_shard_paths.len()
        );
    }
    let sidecar_shard_paths = (present_sidecars != 0).then_some(sidecar_shard_paths);
    let plan = plan_store_splice(
        &genotype_shard_paths,
        sidecar_shard_paths.as_deref(),
        args.row_group_bytes(),
    )?;
    let total_rows = splice_row_groups(&genotype_shard_paths, &plan, &out_gt, args.zstd_level)?;

    // (B) concat each shard's AN/sample_count slice, in the same shard order.
    let mut an_all: Vec<u32> = Vec::with_capacity(manifest.num_sites);
    let mut sc_all: Vec<u32> = Vec::with_capacity(manifest.num_sites);
    for s in &manifest.shards {
        let (an, sc) = read_an_sc_slice(
            &args
                .output_dir
                .join(format!("an_sc.shard_{:04}.parquet", s.shard_id)),
        )?;
        an_all.extend(an);
        sc_all.extend(sc);
    }

    // (C) assertions.
    if total_rows != manifest.num_sites {
        bail!(
            "assembled {} genotype rows; manifest expects {}",
            total_rows,
            manifest.num_sites
        );
    }
    if an_all.len() != manifest.num_sites || sc_all.len() != manifest.num_sites {
        bail!(
            "assembled AN slices ({}/{}) != num_sites {}",
            an_all.len(),
            sc_all.len(),
            manifest.num_sites
        );
    }

    // (D) rewrite unified_sites.parquet WITH the assembled AN cache (byte-identical to
    // single-host). Phase 2 wrote it with AN unpopulated; this fills the cache.
    let mut store = UnifiedAlleleStore::from_sites(load_unified_sites_sync(
        args.output_dir.join("unified_sites.parquet"),
    )?);
    store.set_site_stats_cache(an_all, sc_all);
    store.save_parquet(args.output_dir.join("unified_sites.parquet"))?;
    info!(
        "Phase 4: assembled {} sites; rewrote unified_sites.parquet with AN cache",
        total_rows
    );

    if let Some(sidecar_shard_paths) = &sidecar_shard_paths {
        let out_sidecar = args.output_dir.join("format_fields.parquet");
        let sidecar_rows =
            splice_row_groups(sidecar_shard_paths, &plan, &out_sidecar, args.zstd_level)?;
        if sidecar_rows != total_rows {
            bail!(
                "assembled format_fields.parquet has {} rows; genotype store has {} — row-group misalignment",
                sidecar_rows,
                total_rows
            );
        }
        info!(
            "Phase 4: assembled {} format_fields.parquet sidecar rows",
            sidecar_rows
        );
    }

    if args.cleanup_intermediates {
        crate::cleanup::cleanup_intermediates(&args.output_dir, crate::cleanup::CleanupScope::Sharded)?;
    }
    Ok(())
}

#[cfg(test)]
mod halo_tests {
    use super::widest_boundary_requirement;

    #[test]
    fn boundary_outside_every_overlapping_run_needs_no_halo() {
        // Two isolated sites; the boundary sits in the gap between them.
        let (required, _) = widest_boundary_requirement(&[100, 500], &[110, 510], &[300]);
        assert_eq!(required, 0);
    }

    #[test]
    fn boundary_inside_a_run_needs_the_distance_back_to_its_start() {
        // Minimal reproduction of the real 5k case: boundary 298637 lands inside a run that reaches
        // back to 298321 (measured on test_5k: the run is [298321, 298804), so 316 bp). The point
        // is that the requirement is set by the run's START, not by the nearest site to the
        // boundary -- the chain of overlaps carries it much further back than any single span.
        let starts = [298321, 298514, 298548, 298637];
        let ends = [298520, 298638, 298761, 298638];
        let (required, worst) = widest_boundary_requirement(&starts, &ends, &[298637]);
        assert_eq!(required, 316);
        assert_eq!(worst, 298637);
    }

    #[test]
    fn reports_the_widest_requirement_across_boundaries() {
        // Two runs, two boundaries: [0,50) with a boundary at 10 (needs 10) and [100,300) with a
        // boundary at 250 (needs 150). The larger wins, and names its own boundary.
        let (required, worst) =
            widest_boundary_requirement(&[0, 20, 100, 180], &[30, 50, 200, 300], &[10, 250]);
        assert_eq!(required, 150);
        assert_eq!(worst, 250);
    }

    #[test]
    fn a_boundary_exactly_on_a_run_start_is_not_inside_it() {
        // Ownership is half-open: a site starting exactly at the boundary is owned by the region
        // after it, which reads that record already. No halo needed for that.
        let (required, _) = widest_boundary_requirement(&[300], &[400], &[300]);
        assert_eq!(required, 0);
    }
}

#[cfg(test)]
pub(crate) mod splice_tests {
    use super::*;
    use arrow::array::{ArrayRef, ListBuilder, UInt64Array, UInt8Builder};
    use arrow::compute::concat_batches;
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;
    use parquet::file::metadata::KeyValue;

    fn store_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new(
                "gt_block_0",
                DataType::List(Arc::new(Field::new("item", DataType::UInt8, true))),
                false,
            ),
            Field::new(
                "gt_block_1",
                DataType::List(Arc::new(Field::new("item", DataType::UInt8, true))),
                false,
            ),
        ]))
    }

    fn batch(first_row: u64, rows: u64) -> RecordBatch {
        let starts: ArrayRef = Arc::new(UInt64Array::from_iter_values(first_row..first_row + rows));
        let mut blocks: Vec<ArrayRef> = Vec::new();
        for block in 0..2u64 {
            let mut builder = ListBuilder::new(UInt8Builder::new());
            for row in first_row..first_row + rows {
                for sample in 0..16u64 {
                    let value = (row * 31 + sample * 7 + block) % 5;
                    builder.values().append_option((value != 4).then_some(value as u8));
                }
                builder.append(true);
            }
            blocks.push(Arc::new(builder.finish()));
        }
        let mut columns = vec![starts];
        columns.extend(blocks);
        RecordBatch::try_new(store_schema(), columns).expect("valid batch")
    }

    /// A store file with one row group per `rows_per_group` entry, starting at `first_row`.
    pub(crate) fn write_store(path: &Path, first_row: u64, rows_per_group: &[u64]) {
        let props = WriterProperties::builder()
            .set_compression(Compression::ZSTD(ZstdLevel::try_new(3).expect("level 3")))
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "varoco.version".to_string(),
                "test-build".to_string(),
            )]))
            .build();
        let file = File::create(path).expect("create store");
        let mut writer = ArrowWriter::try_new(file, store_schema(), Some(props)).expect("writer");
        let mut row = first_row;
        for &rows in rows_per_group {
            writer.write(&batch(row, rows)).expect("write");
            writer.flush().expect("flush row group");
            row += rows;
        }
        writer.close().expect("close");
    }

    /// A unified_sites-shaped file (`start`, `end`), one row group per `rows_per_group` entry.
    pub(crate) fn write_sites(path: &Path, first_row: u64, rows_per_group: &[u64]) {
        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ]));
        let file = File::create(path).expect("create sites");
        let mut writer = ArrowWriter::try_new(file, Arc::clone(&schema), None).expect("writer");
        let mut row = first_row;
        for &rows in rows_per_group {
            let starts: ArrayRef = Arc::new(UInt64Array::from_iter_values((row..row + rows).map(|r| r * 10)));
            let ends: ArrayRef = Arc::new(UInt64Array::from_iter_values((row..row + rows).map(|r| r * 10 + 5)));
            let batch = RecordBatch::try_new(Arc::clone(&schema), vec![starts, ends]).expect("batch");
            writer.write(&batch).expect("write");
            writer.flush().expect("flush row group");
            row += rows;
        }
        writer.close().expect("close");
    }

    fn read_all(path: &Path) -> (RecordBatch, usize) {
        let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(path).expect("open"))
            .expect("reader");
        let row_groups = builder.metadata().num_row_groups();
        let schema = Arc::clone(builder.schema());
        let batches: Vec<RecordBatch> =
            builder.build().expect("build").collect::<std::result::Result<_, _>>().expect("read");
        (concat_batches(&schema, &batches).expect("concat"), row_groups)
    }

    #[test]
    fn runs_close_once_they_reach_the_byte_target() {
        let sizes = [100, 100, 100, 300, 50];
        assert_eq!(plan_row_group_runs(&sizes, 250), vec![0..3, 3..4, 4..5]);
        assert_eq!(plan_row_group_runs(&sizes, 0), vec![0..1, 1..2, 2..3, 3..4, 4..5]);
        assert_eq!(plan_row_group_runs(&sizes, u64::MAX), vec![0..5]);
        assert!(plan_row_group_runs(&[], 250).is_empty());
    }

    #[test]
    fn row_group_limit_is_parquets_i16_ordinal() {
        let at_limit: SplicePlan = vec![(0..MAX_ROW_GROUPS_PER_FILE).map(|i| i..i + 1).collect()];
        check_row_group_limit(&at_limit, "store").expect("32,768 row groups fit");
        let over: SplicePlan = vec![at_limit[0].clone(), vec![0..1]];
        let error = check_row_group_limit(&over, "store").expect_err("32,769 must be refused");
        assert!(error.to_string().contains("32769 row groups"), "{error}");
    }

    #[test]
    fn merged_splice_decodes_to_the_same_rows_as_a_plain_copy() {
        let dir = tempfile::tempdir().expect("tempdir");
        let first = dir.path().join("first.parquet");
        let second = dir.path().join("second.parquet");
        write_store(&first, 0, &[7, 5, 9, 3, 6]);
        write_store(&second, 30, &[4, 8, 2]);
        let inputs = vec![first, second];

        let copied = dir.path().join("copied.parquet");
        let copy_plan = plan_store_splice(&inputs, None, 0).expect("copy plan");
        let copied_rows = splice_row_groups(&inputs, &copy_plan, &copied, 3).expect("copy splice");

        // Runs close at half the target, so a target of about four input row groups forces
        // multi-row-group runs in both files.
        let layout = row_group_layout(&inputs[0]).expect("layout");
        let target = 2 * layout.iter().take(2).map(|&(_, bytes)| bytes).sum::<u64>();
        let merged = dir.path().join("merged.parquet");
        let merge_plan = plan_store_splice(&inputs, None, target).expect("merge plan");
        assert!(merge_plan.iter().flatten().any(|run| run.len() > 1), "plan must merge: {merge_plan:?}");
        let merged_rows = splice_row_groups(&inputs, &merge_plan, &merged, 3).expect("merge splice");

        assert_eq!(copied_rows, 44);
        assert_eq!(merged_rows, 44);
        let (copied_data, copied_groups) = read_all(&copied);
        let (merged_data, merged_groups) = read_all(&merged);
        assert_eq!(copied_groups, 8);
        assert_eq!(merged_groups, merge_plan.iter().map(Vec::len).sum::<usize>());
        assert!(merged_groups < copied_groups);
        assert_eq!(merged_data, copied_data);

        let footer = ParquetRecordBatchReaderBuilder::try_new(File::open(&merged).expect("open"))
            .expect("reader")
            .metadata()
            .file_metadata()
            .key_value_metadata()
            .cloned()
            .unwrap_or_default();
        assert!(
            footer.iter().any(|kv| kv.key == "varoco.version" && kv.value.as_deref() == Some("test-build")),
            "the producing build must survive the splice"
        );

    }

    #[test]
    fn sidecar_with_different_row_groups_is_refused_before_writing() {
        let dir = tempfile::tempdir().expect("tempdir");
        let genotypes = dir.path().join("genotypes.parquet");
        let sidecar = dir.path().join("sidecar.parquet");
        write_store(&genotypes, 0, &[4, 4]);
        write_store(&sidecar, 0, &[8]);
        let error = plan_store_splice(&[genotypes], Some(&[sidecar]), 0)
            .expect_err("misaligned sidecar must be refused");
        assert!(error.to_string().contains("do not line up"), "{error}");
    }

    /// FNV-1a, for pinning output bytes.
    fn fingerprint(bytes: &[u8]) -> u64 {
        bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3))
    }

    const PINNED_COPY: u64 = 0x30a6_c34d_c44d_ad07;
    const PINNED_MERGE: u64 = 0x161a_844b_dabc_0b7a;

    #[test]
    fn local_splice_output_bytes_are_pinned() {
        let dir = tempfile::tempdir().expect("tempdir");
        let first = dir.path().join("first.parquet");
        let second = dir.path().join("second.parquet");
        write_store(&first, 0, &[7, 5, 9, 3, 6]);
        write_store(&second, 30, &[4, 8, 2]);
        let inputs = vec![first, second];
        let copied = dir.path().join("copied.parquet");
        splice_row_groups(&inputs, &plan_store_splice(&inputs, None, 0).expect("plan"), &copied, 3).expect("copy");
        let target = 2 * row_group_layout(&inputs[0]).expect("layout").iter().take(2).map(|&(_, bytes)| bytes).sum::<u64>();
        let merged = dir.path().join("merged.parquet");
        splice_row_groups(&inputs, &plan_store_splice(&inputs, None, target).expect("plan"), &merged, 3).expect("merge");
        let prints = (
            fingerprint(&std::fs::read(&copied).expect("read")),
            fingerprint(&std::fs::read(&merged).expect("read")),
        );
        assert_eq!(prints, (PINNED_COPY, PINNED_MERGE), "pinned on 9d4a874: {:#x} {:#x}", prints.0, prints.1);
    }
}
