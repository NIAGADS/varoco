//! BCF exporter: columnar genotype store -> BCF (full dump).

use anyhow::{Context, Result};
use arrow::array::{StringArray, UInt32Array};
use glnexus_gds::Codec;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use std::path::{Path, PathBuf};

pub mod decode;
pub mod gds_export;
pub mod writer;
mod bcf_encoder;
mod bgzf_writer;
mod csi_index;
#[cfg(test)]
mod encoder_fixtures;
mod vcf_encoder;
mod plink_encoder;
mod pgen_encoder;
mod zarr_export;
mod qc;
mod region;
mod samples;
pub mod s3_join;
pub mod store_dir;

pub use qc::QcThresholds;
pub use store_dir::{StoreDir, StoreFile};

/// Output formats supported by the export pipeline.
#[derive(Debug, Clone, Copy, clap::ValueEnum)]
pub enum ExportFormat {
    Bcf,
    Vcf,
    /// `vcf` with `GT` as the only FORMAT field.
    VcfCompact,
    Gds,
    Plink,
    Pgen,
    Vcz,
}

/// The inputs every export entry point shares. Grouping them keeps each entry point to two or
/// three arguments and makes call sites self-labelling: the store and `output` were once adjacent
/// `&Path` positionals, so transposing them compiled cleanly and would have written output over an
/// input path.
// Not `Debug`: `glnexus_gds::Codec` (the `compression` field) does not implement it, and adding
// that derive there is out of scope for this crate's refactor.
#[derive(Clone, Copy)]
pub struct ExportOptions<'a> {
    /// The store to read: a local run directory or an `s3://` prefix.
    pub store: &'a StoreDir,
    pub format: ExportFormat,
    pub contig: &'a str,
    pub output: &'a Path,
    /// Reference `.fai` supplying the header contig length. Required for a sharded export.
    pub fai: Option<&'a Path>,
    /// On-disk compression for `--format gds`; inert for BCF/VCF.
    pub compression: Codec,
    pub liftover_fields: bool,
    /// Emit INFO/AF as the store's discovery-time estimate — the value the C++ GLnexus CLI emits —
    /// instead of the default `AC/AN` recount over the written genotypes.
    pub glnexus_af: bool,
    /// `--samples-file` spec: a path, optionally `^`-prefixed to mean exclude.
    pub samples_file: Option<&'a str>,
    /// `--variants-chunk-size`; `None` takes the adaptive ladder in `zarr_export`.
    pub variants_chunk_size: Option<usize>,
    /// `--samples-chunk-size`; `None` means 10,000 or the selected sample count.
    pub samples_chunk_size: Option<usize>,
    /// `--zarr-clevel`, the zstd level for every Zarr array.
    pub zarr_clevel: i32,
    /// For `--format vcz` only, the codec thread count. Every other format reaches parallelism
    /// through `run_jobs_export`, which shards and concatenates; a Zarr store needs neither,
    /// so the value is carried in rather than intercepted in `main`.
    pub jobs: usize,
    /// `--mem-gbytes`, for `--format vcz` only: caps how many Pass 2 workers may run, since each
    /// holds its own chunk buffer. `None` defers to the container's cgroup limit or host RAM.
    /// Ignored by every other format.
    pub mem_gbytes: Option<usize>,
    /// `--compress-threads`: BGZF compression workers per BCF/VCF/vcf-compact output file.
    /// `None` takes [`resolve_compress_workers`]'s default; rejected for every other format.
    pub compress_threads: Option<usize>,
    /// `--enable-qc` thresholds; `None` when the flag is off.
    pub qc: Option<QcThresholds>,
    /// `--shard-id` output: the header ends its own BGZF block, so `--join-shards` can byte-copy each later shard's body.
    pub shard_output: bool,
}

/// Each concurrent export (`jobs`) keeps one thread for reading and encoding records; the CPUs left
/// over compress. `cpus` is what this process may use (`available_parallelism` honours a Slurm
/// allocation or container limit), not the host's count.
fn resolve_compress_workers(requested: Option<usize>, cpus: usize, jobs: usize) -> usize {
    requested.unwrap_or_else(|| (cpus / jobs.max(1)).saturating_sub(1))
}

/// Resolve the contig length.  If an `fai` path is given, find the line
/// `contig\t<len>\t...` and return `len` (ignoring `site_ends`).  Otherwise
/// return `max(site_ends)` (0 when the iterator is empty).
pub fn resolve_contig_length(fai: Option<&Path>, contig: &str, site_ends: impl Iterator<Item = u64>) -> Result<usize> {
    if let Some(fai_path) = fai {
        let contents = std::fs::read_to_string(fai_path)
            .with_context(|| format!("reading {}", fai_path.display()))?;
        for line in contents.lines() {
            let mut cols = line.split('\t');
            let name = cols.next().unwrap_or("");
            if name == contig {
                let len_str = cols.next()
                    .with_context(|| format!("fai line for {contig} missing length column"))?;
                let len: usize = len_str.parse()
                    .with_context(|| format!("fai length for {contig} not a valid usize: {len_str}"))?;
                return Ok(len);
            }
        }
        anyhow::bail!("contig {contig} not found in {}", fai_path.display());
    }
    Ok(site_ends.max().unwrap_or(0) as usize)
}

/// Split `total_row_groups` into `shards` contiguous, balanced ranges and return the
/// `(start, count)` for `shard_id`. Ranges are gap-free, cover `[0, total_row_groups)` exactly,
/// differ in size by at most 1, and ascend with `shard_id` — so concatenating per-shard exports
/// in shard-id order preserves coordinate order. When `shards > total_row_groups` the trailing
/// shards get `count == 0` (a valid header-only export). Caller guarantees `shards >= 1` and
/// `shard_id < shards`.
pub fn shard_row_group_range(total_row_groups: usize, shards: usize, shard_id: usize) -> (usize, usize) {
    debug_assert!(shards >= 1 && shard_id < shards, "caller must ensure shards >= 1 and shard_id < shards");
    let base = total_row_groups / shards;
    let rem = total_row_groups % shards;
    let count = base + if shard_id < rem { 1 } else { 0 };
    let start = shard_id * base + shard_id.min(rem);
    (start, count)
}

/// Orchestrate a full BCF export from the columnar genotype store.
/// A sharded export (`row_group_range` set) must be given an explicit `--fai`. Without it,
/// `resolve_contig_length` falls back to this shard's max site end, so concatenated shards
/// would carry disagreeing `##contig` lengths (strict validators reject). Enforce it up front
/// rather than only documenting "pair with --fai" on the flags.
fn require_fai_for_shard(
    fai: Option<&Path>,
    row_group_range: Option<(usize, usize)>,
    format: ExportFormat,
) -> Result<()> {
    // PLINK is exempt: neither .bed nor .pgen carries a contig length, so shards cannot
    // disagree about one.
    if matches!(format, ExportFormat::Plink | ExportFormat::Pgen) {
        return Ok(());
    }
    if row_group_range.is_some() && fai.is_none() {
        anyhow::bail!(
            "sharded export (--row-group-start/--row-group-count) requires --fai so every shard \
             shares an identical contig length; without it each shard's ##contig would differ and \
             the concatenated BCF is invalid"
        );
    }
    Ok(())
}

/// Shared by the single-region Vcz arm of `export_with_filter` and the `--regions-file` Vcz arm
/// of `run_regions_file_export`: verify the genotype block's sample count against `sample_map`,
/// resolve the contig length, open the store and write it. Folding both call sites through here
/// means the regions-file arm can no longer silently skip the sample-count check the
/// single-region arm makes. `jobs` is a separate argument rather than `options.jobs` so a
/// regions-file caller can keep passing a literal 1 (see its call site) instead of trusting that
/// `--regions-file` and `--jobs` stay mutually exclusive two files away, in `main.rs`'s clap
/// definitions.
fn run_vcz_export(
    options: &ExportOptions<'_>,
    jobs: usize,
    regions: &[zarr_export::VczRegion],
    all_sample_names: &[String],
    selection: Option<&samples::SampleSelection>,
    sample_names: &[String],
) -> Result<()> {
    let (_reader, layout) = decode::open_genotypes(options.store, None, selection)?;
    // BlockLayout always describes the WHOLE store (block sizes are never pruned by projection),
    // so this must compare against the full name count, not the selected subset — comparing
    // against sample_names.len() would fail every subset export.
    anyhow::ensure!(
        layout.num_samples == all_sample_names.len(),
        "sample count mismatch: sample_map has {} samples but genotypes_columnar has {} blocks",
        all_sample_names.len(),
        layout.num_samples,
    );
    // Without --fai this falls back to the widest site end SEEN, so a region export stamps the
    // region's own extent, not the whole store's. BCF/VCF deliberately use the whole-store max so
    // separately-written shards agree on ##contig; a Zarr store is never concatenated with
    // another, so there is nothing to disagree with. Pass --fai for a true contig length.
    let contig_length = match options.fai {
        Some(path) => Some(resolve_contig_length(Some(path), options.contig, std::iter::empty())? as u64),
        None => None,
    };
    let qc_inputs = match options.qc {
        Some(thresholds) => {
            let sample_ids = emitted_sample_indices(options.store, selection)?;
            let rows_per_group =
                qc::rows_per_group(sample_ids.len(), decode::store_site_count(options.store)?);
            let companion = qc::qc_companion_path(ExportFormat::Vcz, options.output);
            Some((thresholds, sample_ids, companion, rows_per_group))
        }
        None => None,
    };
    let store = zarr_export::open_store(options.output)?;
    zarr_export::write_vcz(
        store.as_ref(),
        options.store,
        regions,
        selection,
        zarr_export::VczOptions {
            contig: options.contig,
            sample_names,
            glnexus_af: options.glnexus_af,
            variants_chunk: options.variants_chunk_size,
            samples_chunk: options.samples_chunk_size,
            clevel: options.zarr_clevel,
            jobs,
            contig_length,
            mem_gbytes: options.mem_gbytes,
            qc: qc_inputs.as_ref().map(|(thresholds, sample_ids, companion, rows_per_group)| {
                zarr_export::VczQc {
                    thresholds: *thresholds,
                    sample_ids,
                    companion,
                    rows_per_group: *rows_per_group,
                }
            }),
        },
    )
}

/// `None` when `qc` is off, or when the caller lends its own state (a `--regions-file` run logs
/// every region to one companion).
fn open_qc_state(
    qc: Option<QcThresholds>,
    lent: bool,
    format: ExportFormat,
    output: &Path,
    contig: &str,
    store: &StoreDir,
    selection: Option<&samples::SampleSelection>,
) -> Result<Option<qc::QcState>> {
    let Some(thresholds) = qc.filter(|_| !lent) else {
        return Ok(None);
    };
    let companion = qc::qc_companion_path(format, output);
    qc::remove_stale_companion(&companion)?;
    let sample_ids = emitted_sample_indices(store, selection)?;
    let rows_per_group = qc::rows_per_group(sample_ids.len(), decode::store_site_count(store)?);
    Ok(Some(qc::QcState::create(&companion, contig, thresholds, sample_ids, rows_per_group)?))
}

/// `lent_qc` is the caller's QC state, used instead of opening one for this export; the caller
/// finishes it.
fn export_with_filter(
    options: ExportOptions<'_>,
    row_group_range: Option<(usize, usize)>,
    region_filter: Option<region::RegionFilter>,
    variant_offset: usize,
    region_shard: Option<(usize, usize)>,
    lent_qc: Option<&mut qc::QcState>,
) -> Result<()> {
    let ExportOptions {
        store, format, contig, output, fai, compression, liftover_fields, glnexus_af,
        samples_file, zarr_clevel, jobs, compress_threads, qc, shard_output, ..
    } = options;
    if qc.is_some() && matches!(format, ExportFormat::Gds) {
        anyhow::bail!("--enable-qc is not supported for --format gds");
    }
    if compress_threads.is_some()
        && !matches!(format, ExportFormat::Bcf | ExportFormat::Vcf | ExportFormat::VcfCompact)
    {
        anyhow::bail!(
            "--compress-threads sets BGZF compression for BCF, VCF and vcf-compact output; \
             GDS, PLINK, PGEN and VCF-Zarr are not BGZF-compressed"
        );
    }
    // Ahead of `require_fai_for_shard`: that guard bails with a missing-`--fai` message for ANY
    // sharded, fai-less export regardless of format, which would misreport a vcz sharding attempt
    // as an --fai problem instead of the "vcz does not support sharding" problem that actually
    // applies.
    if matches!(format, ExportFormat::Vcz) {
        zarr_export::validate_vcz_flags(liftover_fields, row_group_range, output, zarr_clevel, qc.is_some())?;
    }
    require_fai_for_shard(fai, row_group_range, format)?;
    if matches!(format, ExportFormat::Gds) && row_group_range.is_some() {
        anyhow::bail!("--format gds does not support sharded export (--row-group-*); GDS files are not concatenable");
    }
    if glnexus_af && matches!(format, ExportFormat::Plink | ExportFormat::Pgen) {
        anyhow::bail!(
            "--glnexus-af selects an INFO/AF provenance, but PLINK and PGEN filesets carry no INFO \
             fields at all"
        );
    }
    // GDS is not in this list: it consumes the sidecar's AD as `annotation/format/AD`. PLINK and
    // PGEN still are -- their filesets carry no per-sample FORMAT fields beyond the genotype -- and
    // so is vcf-compact, which writes the genotype alone by definition.
    if liftover_fields && matches!(format, ExportFormat::Plink | ExportFormat::Pgen | ExportFormat::VcfCompact) {
        anyhow::bail!(
            "liftover FORMAT fields are not supported for PLINK, PGEN or vcf-compact export \
             (--liftover-fields is BCF/VCF/GDS only)"
        );
    }
    if liftover_fields {
        anyhow::ensure!(
            store.exists("format_fields.parquet")?,
            "--liftover-fields requires format_fields.parquet in {}, not found (produced by \
             `varoco --liftover-fields`)",
            store.describe(),
        );
    }
    anyhow::ensure!(
        !(region_filter.is_some() && row_group_range.is_some()),
        "--regions cannot be combined with --row-group-start/--row-group-count"
    );
    let region_slice = match &region_filter {
        Some(filter) => Some(decode::region_slice_sharded(store, filter, region_shard)?),
        None => None,
    };
    // pgen only. A region-filtered reader reports variant_offset 0, and the regions-file loop
    // supplies its own cumulative offset -- so this applies strictly to a region SHARD, whose
    // predecessors' record count is otherwise unknowable from metadata. Every other format
    // ignores variant_offset entirely and pays nothing for this.
    let region_shard_variant_offset = match (&region_filter, &region_slice, format) {
        (Some(filter), Some(slice), ExportFormat::Pgen) if region_shard.is_some() => {
            decode::count_filtered_sites_before(store, filter, slice.site_rows.0)?
        }
        _ => 0,
    };
    let all_sample_names = read_sample_names(store)?;
    let selection = samples_file
        .map(|spec| samples::load_selection(spec, &all_sample_names))
        .transpose()?;
    let sample_names = match &selection {
        Some(selection) => selection.selected_names(&all_sample_names),
        None => all_sample_names.clone(),
    };
    // One decision, not three: a region-filtered open prunes to the slice's row groups and then
    // exact-filters each row, while an unfiltered open takes the plain row-group window. Keeping
    // three copies of this in the format arms is how a region shard ends up honoured in one
    // format and silently ignored in another.
    let open_reader = |fields: CallFields| -> Result<decode::PairedReader> {
        match (region_slice, region_filter) {
            (Some(slice), Some(filter)) => decode::PairedReader::open_filtered(
                store, slice, filter, fields, selection.as_ref(),
            ),
            _ => decode::PairedReader::open_range(
                store, row_group_range, fields, selection.as_ref(),
            ),
        }
    };
    match format {
        ExportFormat::Gds => {
            // GDS makes its own two independent parquet passes over the store and needs neither
            // the paired reader nor a BCF/VCF header. Validate the sample count up front against the
            // genotype block layout (a metadata-only open) so a mismatch fails before any write —
            // WITHOUT dragging along a full PairedReader + max(site end) scan that GDS would discard.
            let (_reader, layout) = decode::open_genotypes(store, None, selection.as_ref())?;
            // BlockLayout always describes the WHOLE store (block sizes are never pruned by
            // projection), so this must compare against the full name count, not the selected
            // subset — comparing against sample_names.len() would fail every subset export.
            anyhow::ensure!(
                layout.num_samples == all_sample_names.len(),
                "sample count mismatch: sample_map has {} samples but genotypes_columnar has {} blocks",
                all_sample_names.len(),
                layout.num_samples,
            );
            gds_export::write_gds(
                store, contig, output, &sample_names, compression, region_slice, region_filter,
                selection.as_ref(), glnexus_af, liftover_fields,
            )?;
            Ok(())
        }
        ExportFormat::Vcz => {
            let regions: Vec<zarr_export::VczRegion> = match (region_slice, region_filter) {
                (Some(slice), Some(filter)) => vec![(Some(slice), Some(filter))],
                _ => vec![(None, None)],
            };
            run_vcz_export(&options, jobs, &regions, &all_sample_names, selection.as_ref(), &sample_names)
        }
        // PLINK and PGEN encode GT alone, so neither reads the DP/GQ and RNC columns: at 81k
        // samples those are 388 of the 392 GB of genotype columns a full read would fetch.
        // --enable-qc needs DP and GQ to decide the mask, so it reads them.
        ExportFormat::Plink => {
            let fields = if qc.is_some() { CallFields::Standard } else { CallFields::GenotypeOnly };
            let reader = open_reader(fields)?;
            anyhow::ensure!(
                reader.layout().num_samples == all_sample_names.len(),
                "sample count mismatch: sample_map has {} samples but genotypes_columnar has {} blocks",
                all_sample_names.len(),
                reader.layout().num_samples,
            );
            let expected_sites = reader.expected_site_count();
            let prefix = plink_encoder::plink_prefix(output);
            let mut own_qc =
                open_qc_state(qc, lent_qc.is_some(), format, output, contig, store, selection.as_ref())?;
            let mut source = qc::QcSource::new(reader, lent_qc.or(own_qc.as_mut()));
            let consumed = plink_encoder::write_plink(&prefix, contig, &sample_names, &mut source)?;
            drop(source);
            // Same guard as the BCF/VCF arm. write_plink returns SITES, so this still compares
            // like with like despite per-ALT splitting inflating the .bim row count.
            if region_filter.is_none() {
                anyhow::ensure!(
                    consumed == expected_sites,
                    "row count mismatch: {} sites vs {} genotype rows",
                    expected_sites,
                    consumed
                );
            }
            // After the guard: a failed export must not leave a finished-looking companion.
            if let Some(state) = own_qc {
                state.finish()?;
            }
            Ok(())
        }
        ExportFormat::Pgen => {
            let fields = if qc.is_some() { CallFields::Standard } else { CallFields::GenotypeOnly };
            let reader = open_reader(fields)?;
            anyhow::ensure!(
                reader.layout().num_samples == all_sample_names.len(),
                "sample count mismatch: sample_map has {} samples but genotypes_columnar has {} blocks",
                all_sample_names.len(),
                reader.layout().num_samples,
            );
            let expected_sites = reader.expected_site_count();
            // Three sources, at most one ever non-zero: the reader's own row-group shard offset,
            // the regions-file loop's cumulative offset, and a region shard's filtered prefix count.
            let variant_offset =
                reader.variant_offset() + variant_offset + region_shard_variant_offset;
            let row_group_boundaries = reader.row_group_boundaries();
            let contig_length = match fai {
                Some(_) => Some(resolve_contig_length(fai, contig, std::iter::empty())? as u64),
                None => None,
            };
            let prefix = pgen_encoder::pgen_prefix(output);
            let mut own_qc =
                open_qc_state(qc, lent_qc.is_some(), format, output, contig, store, selection.as_ref())?;
            let mut source = qc::QcSource::new(reader, lent_qc.or(own_qc.as_mut()));
            let written = pgen_encoder::write_pgen(
                pgen_encoder::PgenWriteOptions {
                    prefix: &prefix, contig, sample_names: &sample_names, contig_length,
                    variant_offset, row_group_boundaries: &row_group_boundaries,
                    max_variants: expected_sites, qc,
                },
                &mut source,
            )?;
            drop(source);
            // A region export prunes at row-group granularity then exact-filters, so `written`
            // is only <= expected_sites there; the equality guard applies elsewhere.
            if region_filter.is_none() {
                anyhow::ensure!(
                    written == expected_sites,
                    "row count mismatch: {} sites vs {} genotype rows", expected_sites, written,
                );
            }
            // After the guard: a failed export must not leave a finished-looking companion.
            if let Some(state) = own_qc {
                state.finish()?;
            }
            Ok(())
        }
        ExportFormat::Bcf | ExportFormat::Vcf | ExportFormat::VcfCompact => {
            // Stream genotype batches (PairedReader) rather than materializing the whole
            // site x sample Call matrix. `row_group_range` (Some when sharding) restricts both the
            // genotype row groups read and the sites slice. `fields` drives BOTH this decode-side
            // open and the writer-side `emit_liftover` below, so AD never
            // decodes-without-emitting or emits-always-`.`, and vcf-compact reads the DP/GQ and
            // RNC columns it does not write only when --enable-qc needs DP/GQ. `liftover_fields`
            // was validated above: a present sidecar is required when set, and vcf-compact rejects it.
            let fields = match (format, liftover_fields) {
                (ExportFormat::VcfCompact, _) if qc.is_some() => CallFields::Standard,
                (ExportFormat::VcfCompact, _) => CallFields::GenotypeOnly,
                (_, true) => CallFields::Liftover,
                (_, false) => CallFields::Standard,
            };
            let reader = open_reader(fields)?;
            // Same full-count-vs-selected-subset distinction as the GDS arm above.
            anyhow::ensure!(
                reader.layout().num_samples == all_sample_names.len(),
                "sample count mismatch: sample_map has {} samples but genotypes_columnar has {} blocks",
                all_sample_names.len(),
                reader.layout().num_samples,
            );
            let expected_sites = reader.expected_site_count();
            // Contig length: from --fai when given, else stream max(site end) without materializing
            // SiteMeta. fai can ALSO be None on a region shard (require_fai_for_shard keys on
            // row_group_range, which run_region_shard_export leaves None, so it does not fire here).
            // That is sound only because max_site_end scans the WHOLE unified_sites.parquet, ignoring
            // both region and row-group window -- every shard of the same store independently derives
            // the identical length. Narrowing this to the region or shard would silently break that:
            // shards would emit disagreeing ##contig lines and the concatenated BCF would be invalid.
            let length = if fai.is_some() {
                resolve_contig_length(fai, contig, std::iter::empty())?
            } else {
                resolve_contig_length(None, contig, std::iter::once(decode::max_site_end(store)?))?
            };
            // Same `fields` as the PairedReader open above: on, the AD and PL FORMAT header lines
            // and per-record values are emitted together; off (the default), output stays
            // byte-identical to the pre-liftover exporter (GT:DP:GQ:RNC).
            let emit_liftover = fields == CallFields::Liftover;
            let header = match format {
                ExportFormat::VcfCompact => {
                    writer::build_genotype_only_header(contig, length, &sample_names, glnexus_af)
                }
                _ => writer::build_header(contig, length, &sample_names, emit_liftover, glnexus_af),
            };
            let header = match qc {
                Some(thresholds) => writer::with_qc_record(&header, thresholds)?,
                None => header,
            };
            // The header's sample axis and the per-record sample columns are derived independently
            // (selected_names vs BlockProjection), and noodles' header is an IndexSet that silently
            // collapses duplicate names while records still carry every column. Catch the divergence here
            // rather than emitting a BCF whose declared and actual sample counts disagree.
            anyhow::ensure!(
                header.sample_names().len() == sample_names.len(),
                "duplicate sample names in the exported set ({} names collapse to {}); BCF/VCF sample \
                 names must be unique",
                sample_names.len(),
                header.sample_names().len(),
            );
            let mut own_qc =
                open_qc_state(qc, lent_qc.is_some(), format, output, contig, store, selection.as_ref())?;
            let mut source = qc::QcSource::new(reader, lent_qc.or(own_qc.as_mut()));
            let cpus = std::thread::available_parallelism().map_or(1, |count| count.get());
            let compress_workers = resolve_compress_workers(compress_threads, cpus, jobs);
            let written = match format {
                ExportFormat::Bcf => writer::write_bcf_indexed(
                    output, &header, contig, emit_liftover, glnexus_af, shard_output, compress_workers, &mut source,
                )?,
                ExportFormat::Vcf => writer::write_vcf_indexed(
                    output, &header, contig, emit_liftover, glnexus_af, shard_output, compress_workers, &mut source,
                )?,
                ExportFormat::VcfCompact => writer::write_genotype_only_vcf_indexed(
                    output, &header, contig, glnexus_af, shard_output, compress_workers, &mut source,
                )?,
                _ => unreachable!("outer match guarantees Bcf, Vcf or VcfCompact here"),
            };
            drop(source);
            // A region export prunes at row-group granularity then exact-filters, so `written` is
            // <= `expected_sites` (the pruned row count) by the number of trimmed boundary rows;
            // the per-row (start,end) pairing guard in PairedReader carries correctness instead.
            if region_filter.is_none() {
                anyhow::ensure!(
                    written == expected_sites,
                    "row count mismatch: {} sites vs {} genotype rows",
                    expected_sites,
                    written
                );
            }
            if let Some(state) = own_qc {
                state.finish()?;
            }
            Ok(())
        }
    }
}

/// Parse a region string and export. The string form is the CLI surface; the multi-region path
/// builds `RegionFilter`s directly (it needs `claim_after_1based`, which has no string spelling).
pub fn export(
    options: ExportOptions<'_>,
    row_group_range: Option<(usize, usize)>,
    region: Option<&str>,
) -> Result<()> {
    let region_filter = region.map(|spec| region::parse_region(spec, options.contig)).transpose()?;
    export_with_filter(options, row_group_range, region_filter, 0, None, None)
}

/// Export one shard of a region. The shard's row-group window is computed against the REGION's
/// own span, not the whole store, so the shards partition exactly the records the region selects
/// and `bcftools concat -n` over them in shard order reproduces the unsharded region export.
pub fn run_region_shard_export(
    options: ExportOptions<'_>,
    region: &str,
    shards: usize,
    shard_id: usize,
) -> Result<()> {
    anyhow::ensure!(shards >= 1, "--shards must be >= 1");
    anyhow::ensure!(shard_id < shards, "--shard-id {shard_id} out of range for --shards {shards}");
    // The existing GDS shard guard keys on `row_group_range`, which a region shard leaves None,
    // so it does NOT fire here. Without this the relaxed clap rules in Task 4 would let
    // `--format gds --regions R --shards N` through and write N silently truncated .gds files.
    // vcz joins the same guard for the same reason: `validate_vcz_flags` also keys on
    // `row_group_range`, which is None here, so it would never catch a vcz region-shard export
    // and N silently truncated Zarr stores would result.
    if matches!(options.format, ExportFormat::Vcz | ExportFormat::Gds) {
        anyhow::bail!(
            "--format {} does not support a sharded region export; {} is not \
             concatenable. Use --regions without --shards for a single-region export.",
            if matches!(options.format, ExportFormat::Gds) { "gds" } else { "vcz" },
            if matches!(options.format, ExportFormat::Gds) { "GDS" } else { "a Zarr store" },
        );
    }
    let filter = region::parse_region(region, options.contig)?;
    export_with_filter(options, None, Some(filter), 0, Some((shards, shard_id)), None)
}

/// Single-node parallel export: run `jobs` shard exports concurrently to temp files, then
/// concatenate them. BCF/VCF go through `bcftools concat -n` and index; PLINK and PGEN filesets
/// concatenate natively (`concat_plink_shards`, `concat_pgen_shards`) and skip indexing. Under
/// `--enable-qc` each shard writes its own companion part and `join_shard_outputs` joins the parts
/// in shard order. GDS is rejected below (not concatenable). One process controls every shard, so
/// for BCF/VCF it resolves the contig length once (from `fai` if given, else the store's max site
/// end) and stamps every shard identically — `fai` is NOT required here, and PLINK ignores it.
/// With `region` set, each shard's index is resolved against the region's own span (via
/// `run_region_shard_export`) rather than against the whole store's row-group count.
pub fn run_jobs_export(options: ExportOptions<'_>, jobs: usize, region: Option<&str>) -> Result<()> {
    // `options.compression` is not destructured here: GDS is rejected below and the BCF/VCF write
    // path never reads it (export_with_filter only consults `compression` in its Gds arm), so it
    // cannot affect this function's output.
    let ExportOptions { store, format, contig, fai, output, samples_file, .. } = options;
    anyhow::ensure!(jobs >= 1, "--jobs must be >= 1");
    if matches!(format, ExportFormat::Gds) {
        anyhow::bail!("--jobs does not support --format gds; GDS is written single-process");
    }
    if matches!(format, ExportFormat::Vcz) {
        anyhow::bail!(
            "--jobs shard-and-concatenate does not support --format vcz; a Zarr store is written \
             in one process, with --jobs setting its in-process reader workers and codec threads \
             (main's guard routes --format vcz there directly instead of through this function)"
        );
    }
    // Fail fast on a bad selection: otherwise the first report of a typo'd sample name comes only
    // after max_site_end() has scanned the whole sites file.
    if let Some(spec) = samples_file {
        samples::load_selection(spec, &read_sample_names(store)?)?;
    }
    if jobs == 1 {
        // Plain single-process export; reuse `options` as-is (compression is BCF/VCF-irrelevant).
        return export(options, None, region);
    }
    // PLINK and PGEN both concatenate natively; only the BCF/VCF path shells out to bcftools.
    if !matches!(format, ExportFormat::Plink | ExportFormat::Pgen) {
        ensure_bcftools_available("--jobs")?;
    }
    if options.qc.is_some() {
        qc::remove_stale_companion(&qc::qc_companion_path(format, output))?;
    }

    let total = decode::num_genotype_row_groups(store)?;
    let ext = match format {
        ExportFormat::Bcf => "bcf",
        ExportFormat::Vcf | ExportFormat::VcfCompact => "vcf.gz",
        ExportFormat::Gds => unreachable!("gds rejected above"),
        ExportFormat::Vcz => unreachable!("vcz rejected above"),
        ExportFormat::Plink => "bed",
        ExportFormat::Pgen => "pgen",
    };
    let parent = output.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let tmp = tempfile::Builder::new().prefix("varoco-export-jobs-").tempdir_in(parent)?;

    // PLINK ignores fai entirely; synthesizing one would pay for a full max_site_end scan of
    // unified_sites.parquet for a value that is never read.
    let shard_fai: Option<PathBuf> = match (fai, format) {
        (Some(path), _) => Some(path.to_path_buf()),
        (None, ExportFormat::Plink) => None,
        (None, ExportFormat::Pgen) => None,
        (None, _) => {
            let length = decode::max_site_end(store)?;
            let fai_path = tmp.path().join("contig.fai");
            std::fs::write(&fai_path, format!("{contig}\t{length}\n"))
                .with_context(|| "writing temp fai for --jobs")?;
            Some(fai_path)
        }
    };

    let shard_paths: Vec<PathBuf> = (0..jobs).map(|i| tmp.path().join(format!("shard_{i}.{ext}"))).collect();
    std::thread::scope(|scope| -> Result<()> {
        let mut handles = Vec::new();
        for (i, out) in shard_paths.iter().enumerate() {
            let shard_fai = shard_fai.as_deref();
            handles.push(scope.spawn(move || {
                // Every shard applies the SAME selection: sample selection is orthogonal to
                // row-group sharding, so each shard's export must decode the identical subset.
                let shard_options = ExportOptions { output: out, fai: shard_fai, ..options };
                match region {
                    // The region narrows the span first, so the shard index is resolved against
                    // the region -- not against `total`, which counts the whole store.
                    Some(region) => run_region_shard_export(shard_options, region, jobs, i),
                    None => export(shard_options, Some(shard_row_group_range(total, jobs, i)), None),
                }
            }));
        }
        for h in handles {
            h.join().map_err(|_| anyhow::anyhow!("export shard thread panicked"))??;
        }
        Ok(())
    })?;

    join_shard_outputs(format, options.qc.is_some(), &shard_paths, output)
}

/// Multi-region export: run one single-region export per region, in order, then concatenate the
/// results. BCF/VCF go through `bcftools concat -n` and index; PLINK and PGEN filesets concatenate
/// natively (`concat_plink_shards`, `concat_pgen_shards`) and skip indexing. Under `--enable-qc`
/// every region logs to one companion writer, finished only once the main output is joined. GDS is
/// rejected above (not concatenable).
///
/// Regions are validated sorted and non-overlapping by `parse_regions_file`, so concatenating in
/// file order preserves genome order and no site can appear twice. This reuses the already-tested
/// single-region path rather than building a scattered-row-group reader, which would have to
/// preserve `PairedReader`'s per-row site/genotype lockstep across disjoint spans.
pub fn run_regions_file_export(options: ExportOptions<'_>, regions_file: &Path) -> Result<()> {
    // `options.compression` is not destructured here: GDS is rejected below and BCF/VCF
    // concat/index never reads it (export_with_filter only consults `compression` in its Gds
    // arm), so it cannot affect this function's output.
    let ExportOptions { store, format, contig, fai, output, samples_file, .. } = options;
    if matches!(format, ExportFormat::Gds) {
        anyhow::bail!(
            "--regions-file does not support --format gds; GDS files are not concatenable. Use \
             --regions for a single-region GDS export."
        );
    }
    // Fail fast on a bad selection: otherwise the first report of a typo'd sample name comes only
    // after max_site_end() has scanned the whole sites file.
    let selection = match samples_file {
        Some(spec) => Some(samples::load_selection(spec, &read_sample_names(store)?)?),
        None => None,
    };
    let regions = region::parse_regions_file(regions_file, contig)?;
    if matches!(format, ExportFormat::Vcz) {
        // A Zarr store needs no concatenation: several regions become one store holding their
        // union in order, because a chunk index is simply an output ordinal. Each region's
        // RegionFilter carries its own claim_after_1based, so a site spanning a boundary is
        // emitted exactly once.
        let all_sample_names = read_sample_names(store)?;
        let selection = samples_file
            .map(|spec| samples::load_selection(spec, &all_sample_names))
            .transpose()?;
        let sample_names = match &selection {
            Some(selection) => selection.selected_names(&all_sample_names),
            None => all_sample_names.clone(),
        };
        zarr_export::validate_vcz_flags(options.liftover_fields, None, output, options.zarr_clevel, options.qc.is_some())?;
        let mut vcz_regions = Vec::with_capacity(regions.len());
        for region in &regions {
            // `region_slice` does not exist; the only entry point is the sharded one, and
            // `None` means "the whole region, unsharded".
            vcz_regions.push((
                Some(decode::region_slice_sharded(store, region, None)?),
                Some(*region),
            ));
        }
        // `--regions-file` and `--jobs` are mutually exclusive at the clap level in both
        // directions, so `options.jobs` can only ever be the default 1 on this path; pass a
        // literal 1 rather than `options.jobs` so that invariant stays local to this call
        // instead of an assumption about a flag parsed two files away.
        return run_vcz_export(&options, 1, &vcz_regions, &all_sample_names, selection.as_ref(), &sample_names);
    }
    // One region needs no concat: skip the tempdir, the throwaway index, and the bcftools
    // dependency entirely, matching run_jobs_export's jobs == 1 short-circuit.
    if let [region] = regions.as_slice() {
        return export_with_filter(options, None, Some(*region), 0, None, None);
    }
    // A single region already returned above; PLINK and PGEN both concatenate natively below, so
    // only BCF/VCF need bcftools here.
    if !matches!(format, ExportFormat::Plink | ExportFormat::Pgen) {
        ensure_bcftools_available("--regions-file")?;
    }

    let extension = match format {
        ExportFormat::Bcf => "bcf",
        ExportFormat::Vcf | ExportFormat::VcfCompact => "vcf.gz",
        ExportFormat::Gds => unreachable!("gds rejected above"),
        ExportFormat::Vcz => unreachable!("vcz returned above"),
        ExportFormat::Plink => "bed",
        ExportFormat::Pgen => "pgen",
    };
    let parent = output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let tmp = tempfile::Builder::new()
        .prefix("varoco-export-regions-")
        .tempdir_in(parent)?;

    // Resolve the contig length ONCE. Without this each per-region export takes the fai-less
    // branch and re-runs max_site_end -- a full scan of unified_sites.parquet per region for a
    // value that is region-independent. PLINK ignores fai entirely, so it stays None and skips
    // the scan altogether.
    let shard_fai: Option<PathBuf> = match (fai, format) {
        (Some(path), _) => Some(path.to_path_buf()),
        (None, ExportFormat::Plink) => None,
        (None, ExportFormat::Pgen) => None,
        (None, _) => {
            let length = decode::max_site_end(store)?;
            let fai_path = tmp.path().join("contig.fai");
            std::fs::write(&fai_path, format!("{contig}\t{length}\n"))
                .with_context(|| "writing temp fai for --regions-file")?;
            Some(fai_path)
        }
    };

    // Pass the RegionFilter straight through rather than re-formatting a region string: the
    // string form cannot carry `claim_after_1based`, which is what stops a site spanning in from
    // an earlier region being emitted a second time here.
    let mut region_paths: Vec<PathBuf> = Vec::with_capacity(regions.len());
    // Only PGEN reads this parameter (see export_with_filter's Pgen arm), but tracking it
    // unconditionally is simpler than special-casing the loop for one format.
    let mut variant_offset = 0usize;
    // One writer, not a part per region: an exome BED's regions would outnumber Parquet's row-group cap.
    let mut qc_state =
        open_qc_state(options.qc, false, format, output, contig, store, selection.as_ref())?;
    for (index, region) in regions.iter().enumerate() {
        let region_output = tmp.path().join(format!("region_{index}.{extension}"));
        export_with_filter(
            ExportOptions { output: &region_output, fai: shard_fai.as_deref(), ..options },
            None,
            Some(*region),
            variant_offset,
            None,
            qc_state.as_mut(),
        )?;
        if matches!(format, ExportFormat::Pgen) {
            variant_offset += pgen_encoder::read_pgen_variant_count(&pgen_encoder::pgen_prefix(&region_output))?;
        }
        region_paths.push(region_output);
    }

    concat_main_outputs(format, &region_paths, output)?;
    // After the main join: a failed export must not leave a finished-looking companion.
    if let Some(state) = qc_state {
        state.finish()?;
    }
    Ok(())
}

/// Joins the per-shard outputs in shard order. The companion is joined first and removed again if
/// the main join fails, so a failed export never leaves a finished-looking companion.
fn join_shard_outputs(format: ExportFormat, qc_enabled: bool, shard_paths: &[PathBuf], output: &Path) -> Result<()> {
    let companion = qc_enabled.then(|| qc::qc_companion_path(format, output));
    if let Some(companion) = &companion {
        let parts: Vec<PathBuf> = shard_paths.iter().map(|path| qc::qc_companion_path(format, path)).collect();
        qc::concat_qc_parts(&parts, companion)?;
    }
    let joined = concat_main_outputs(format, shard_paths, output);
    if let (Err(_), Some(companion)) = (&joined, &companion) {
        // A cleanup failure must not mask the join error.
        std::fs::remove_file(companion).ok();
    }
    joined
}

fn concat_main_outputs(format: ExportFormat, shard_paths: &[PathBuf], output: &Path) -> Result<()> {
    if matches!(format, ExportFormat::Plink) {
        let shard_prefixes: Vec<PathBuf> =
            shard_paths.iter().map(|path| plink_encoder::plink_prefix(path)).collect();
        plink_encoder::concat_plink_shards(&shard_prefixes, &plink_encoder::plink_prefix(output))?;
        return Ok(());
    }
    if matches!(format, ExportFormat::Pgen) {
        let shard_prefixes: Vec<PathBuf> =
            shard_paths.iter().map(|path| pgen_encoder::pgen_prefix(path)).collect();
        pgen_encoder::concat_pgen_shards(&shard_prefixes, &pgen_encoder::pgen_prefix(output))?;
        return Ok(());
    }

    // `concat -n` copies compressed blocks in shard order (no re-encode); shards are contiguous and
    // ascending, so the output stays coordinate-sorted.
    let status = std::process::Command::new("bcftools")
        .arg("concat").arg("-n")
        .args(shard_paths)
        .arg("-o").arg(output)
        .status().with_context(|| "running `bcftools concat`")?;
    if !status.success() {
        // Don't leave a truncated file at the user's --output path: a downstream step testing only
        // for existence would consume it as if the export had succeeded. `.ok()` is correct here
        // specifically because we are already on the error path and a cleanup failure must not
        // mask the real (concat) error.
        std::fs::remove_file(output).ok();
        anyhow::bail!("bcftools concat failed ({status})");
    }
    let status = std::process::Command::new("bcftools")
        .arg("index").arg("-f").arg(output)
        .status().with_context(|| "running `bcftools index`")?;
    if !status.success() {
        // Same rationale as above: a failed index still leaves a file at --output; remove it so a
        // downstream step can't mistake an unindexed/partial export for a completed one.
        std::fs::remove_file(output).ok();
        anyhow::bail!("bcftools index failed ({status})");
    }
    Ok(())
}

/// Fail early if bcftools (the concat/index backend) is not on PATH. `flag` names the caller's
/// CLI flag so the error message points at the right one.
fn ensure_bcftools_available(flag: &str) -> Result<()> {
    std::process::Command::new("bcftools").arg("--version").output()
        .map(|_| ())
        .map_err(|error| anyhow::anyhow!(
            "`{flag}` requires bcftools on PATH for concat+index, but invoking it failed: {error}"
        ))
}

/// Which per-sample fields are read from the store and, for VCF, written per record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CallFields {
    /// `GT` alone (`--format vcf-compact`). The `dp_gq_block_*` and `rnc_block_*` columns are never
    /// read, so a decoded `Call` carries missing DP/GQ and a `.` RNC.
    GenotypeOnly,
    /// `GT:DP:GQ:RNC`.
    Standard,
    /// `GT:DP:AD:SB:GQ:PL:RNC`: AD/SB/PL come from the `format_fields.parquet` sidecar.
    Liftover,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Call {
    pub gt: (Option<u8>, Option<u8>),
    pub dp: Option<u16>,
    pub gq: Option<u8>,
    pub rnc: (char, char),
}

#[derive(Debug, Clone, PartialEq)]
pub struct SiteMeta {
    pub start: u64,
    pub end: u64,
    pub ref_allele: Vec<u8>,
    pub alt_alleles: Vec<Vec<u8>>,
    pub ac: Vec<u32>,
    pub af: Vec<f64>,
    pub an: u32,
    pub monoallelic: bool,
    /// Per-site QUAL (VCF column 6) = max AQ across ALT alleles (C++ unifier.cc:586).
    /// `Some` for current-schema stores; `None` only for legacy stores lacking the column.
    pub qual: Option<i32>,
}

/// Population stats counted over the emitted calls. `ac`/`af` are ALT-only (`Number=A`), one
/// entry per ALT.
#[derive(Debug, Clone, PartialEq)]
pub struct AlleleStats {
    pub an: u32,
    pub ac: Vec<u32>,
    pub af: Vec<f64>,
}

/// Count AC/AN/AF over exactly `calls`.
///
/// AN and AC mirror `glnexus_core::types::UnifiedSite::{an, ac}` (not reused directly: that type is
/// built around `sample_genotypes`, a shape `Call` does not have). AN counts non-missing GT slots,
/// so a half-call contributes 1. Counting is REF-inclusive internally and the REF entry is dropped
/// on the way out, since VCF AC/AF are ALT-only.
///
/// AF is `AC / AN`, which is what `bcftools +fill-tags` computes ("Allele frequency from FMT/GT or
/// AC,AN if FMT/GT is not present" — verified against bcftools on 2,987/2,987 records). This is
/// deliberately NOT the store's denominator: the store's AF is `copy_number / (2 * total_samples)`
/// over the whole cohort including uncalled samples, which `--glnexus-af` selects instead — see
/// [`apply_emitted_allele_stats`].
///
/// When `AN == 0` every sample is no-called and AF is undefined, so each slot is `f64::NAN`, the
/// in-band marker the encoders render as this format's missing value (`.` in VCF text, the §6.3.3
/// float sentinel in BCF, NaN in GDS). Emitting `0.0` there would assert a frequency of zero for a
/// site nothing was called at. `+fill-tags` drops the AF key outright; we keep it present-but-
/// missing, which reads back as absent (cyvcf2 gives `None` / `(None, None)`) and, unlike dropping
/// a key, leaves the BCF record's fixed `n_info = 3` layout untouched.
///
/// QUAL is deliberately NOT recomputed: it derives from AQ, a top-10 likelihood merge over every
/// sample's PL performed at genotyping time, and bcftools does not recompute it on `-s`/`-S` either.
pub fn recompute_allele_stats(calls: &[Call], num_alt_alleles: usize) -> AlleleStats {
    let mut counts = vec![0u32; num_alt_alleles + 1];
    let mut an = 0u32;
    for call in calls {
        for allele in [call.gt.0, call.gt.1] {
            let Some(index) = allele else { continue };
            an += 1;
            // An index past the declared ALT count cannot be attributed to any emitted allele;
            // it still counted toward AN above (the slot IS called), matching UnifiedSite::an.
            if let Some(slot) = counts.get_mut(index as usize) {
                *slot += 1;
            }
        }
    }
    let ac: Vec<u32> = counts[1..].to_vec();
    let af: Vec<f64> = if an == 0 {
        vec![f64::NAN; num_alt_alleles]
    } else {
        ac.iter().map(|&count| count as f64 / an as f64).collect()
    };
    AlleleStats { an, ac, af }
}

/// Replace `site`'s AN/AC with counts over the emitted `calls`, and its AF unless `glnexus_af`.
///
/// AN and AC are VCF reserved keys defined over called genotypes, so they are ALWAYS recounted:
/// neither stored value describes the record being written. The store's AN is scoped to samples
/// that had a variant observation record at the site (parquet_loader accumulates it while loading
/// observations, so the ref-filled `0/0` majority never reaches it), and the store's AC is a
/// discovery-time `copy_number(min_gq)` tally over raw gVCF observations, taken before genotyping
/// revises or no-calls anything. Measured on an 80,647-sample chr21 store, one site carried
/// `AN=6;AC=5` where its own genotypes held 135,502 called alleles of which 2 were ALT — and 2,060
/// sites emitted `AC > AN`, which is unrepresentable in the spec.
///
/// AF defaults to `AC/AN` over those same calls, matching `bcftools +fill-tags` and what nearly
/// every consumer assumes AF means. `glnexus_af` (`--glnexus-af`) instead carries the store's
/// discovery estimate through untouched, which is bit-identical in float32 to the C++ CLI's AF
/// (`genotyper.cc` is the only place C++ populates INFO, and it emits AF and AQ only — never
/// AC/AN). The two differ by more than 2x at 16% of sites, so this is a real choice, not a rounding
/// detail; the flag exists because only a caller comparing against GLnexus output needs the latter.
///
/// The flag is orthogonal to `--samples-file`: `AC/AN` is inherently scoped to whatever samples
/// were written, so a subset needs no special case. `--glnexus-af` under a subset necessarily emits
/// the FULL cohort's estimate, since the discovery tally is not decomposable per-sample — which is
/// precisely what "the AF GLnexus would have emitted" means.
pub fn apply_emitted_allele_stats(site: SiteMeta, calls: &[Call], glnexus_af: bool) -> SiteMeta {
    let stats = recompute_allele_stats(calls, site.alt_alleles.len());
    let af = if glnexus_af { site.af } else { stats.af };
    SiteMeta { an: stats.an, ac: stats.ac, af, ..site }
}

/// Read sample names ordered by ascending `sample_idx`.
pub fn read_sample_names(store: &StoreDir) -> Result<Vec<String>> {
    Ok(read_sample_map_pairs(store)?.into_iter().map(|(_, name)| name).collect())
}

/// `sample_map.parquet`'s `sample_idx` values, in the order [`read_sample_names`] returns names.
pub fn read_sample_indices(store: &StoreDir) -> Result<Vec<u32>> {
    Ok(read_sample_map_pairs(store)?.into_iter().map(|(index, _)| index).collect())
}

/// The store `sample_idx` of each exported sample, in export order.
fn emitted_sample_indices(store: &StoreDir, selection: Option<&samples::SampleSelection>) -> Result<Vec<u32>> {
    let all_indices = read_sample_indices(store)?;
    let Some(selection) = selection else {
        return Ok(all_indices);
    };
    selection
        .keep_indices
        .iter()
        .map(|&position| {
            all_indices.get(position).copied().with_context(|| {
                format!("selected sample {position} is past the {} samples in sample_map", all_indices.len())
            })
        })
        .collect()
}

fn read_sample_map_pairs(store: &StoreDir) -> Result<Vec<(u32, String)>> {
    let file = store.open("sample_map.parquet")?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)?.build()?;
    let mut pairs: Vec<(u32, String)> = Vec::new();
    for batch in reader {
        let batch = batch?;
        let idx = batch.column_by_name("sample_idx")
            .context("sample_map missing sample_idx")?
            .as_any().downcast_ref::<UInt32Array>()
            .context("sample_idx not UInt32")?;
        let names = batch.column_by_name("sample_name")
            .context("sample_map missing sample_name")?
            .as_any().downcast_ref::<StringArray>()
            .context("sample_name not Utf8")?;
        for row in 0..batch.num_rows() {
            pairs.push((idx.value(row), names.value(row).to_string()));
        }
    }
    pairs.sort_by_key(|(i, _)| *i);
    Ok(pairs)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `(start, end, ref, alts)` fixture row fed to `write_unified_sites`.
    type SiteSpec<'a> = (u64, u64, &'a [u8], &'a [&'a [u8]]);
    use arrow::array::{
        BinaryBuilder, BooleanArray, Float64Builder, ListBuilder, StringArray, UInt16Array,
        UInt32Array, UInt32Builder, UInt64Array,
    };
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;
    use glnexus_storage::{dp_gq_packed, rnc_packed};
    use noodles::vcf;
    use parquet::arrow::ArrowWriter;
    use parquet::file::properties::WriterProperties;
    use std::sync::Arc;

    fn write_parquet(dir: &std::path::Path, name: &str, batch: RecordBatch) {
        let file = std::fs::File::create(dir.join(name)).unwrap();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
    }

    fn write_sample_map(dir: &std::path::Path, names: &[&str]) {
        let schema = Arc::new(Schema::new(vec![
            Field::new("sample_idx", DataType::UInt32, false),
            Field::new("sample_name", DataType::Utf8, false),
        ]));
        let idxs: Vec<u32> = (0..names.len() as u32).collect();
        let batch = RecordBatch::try_new(schema, vec![
            Arc::new(UInt32Array::from(idxs)),
            Arc::new(StringArray::from(names.to_vec())),
        ]).unwrap();
        write_parquet(dir, "sample_map.parquet", batch);
    }

    fn write_unified_sites(dir: &std::path::Path, sites: &[SiteSpec]) {
        let alt_alleles_field = Arc::new(Field::new("item", DataType::Binary, false));
        let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
        let af_field = Arc::new(Field::new("item", DataType::Float64, false));

        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ref_allele", DataType::Binary, false),
            Field::new("alt_alleles", DataType::List(Arc::clone(&alt_alleles_field)), false),
            Field::new("ac", DataType::List(Arc::clone(&ac_field)), false),
            Field::new("af", DataType::List(Arc::clone(&af_field)), false),
            Field::new("an", DataType::UInt32, false),
            Field::new("monoallelic", DataType::Boolean, false),
        ]));

        let starts: Vec<u64> = sites.iter().map(|(s, _, _, _)| *s).collect();
        let ends: Vec<u64> = sites.iter().map(|(_, e, _, _)| *e).collect();

        let mut ref_builder = BinaryBuilder::new();
        let mut alt_builder = ListBuilder::new(BinaryBuilder::new()).with_field(Arc::clone(&alt_alleles_field));
        let mut ac_builder = ListBuilder::new(UInt32Builder::new()).with_field(Arc::clone(&ac_field));
        let mut af_builder = ListBuilder::new(Float64Builder::new()).with_field(Arc::clone(&af_field));
        let mut an_vals: Vec<u32> = Vec::new();
        let mut mono_vals: Vec<bool> = Vec::new();

        for (_, _, ref_allele, alts) in sites {
            ref_builder.append_value(ref_allele);
            for alt in *alts {
                alt_builder.values().append_value(alt);
                ac_builder.values().append_value(1u32);
                af_builder.values().append_value(0.1f64);
            }
            alt_builder.append(true);
            ac_builder.append(true);
            af_builder.append(true);
            an_vals.push(2u32);
            mono_vals.push(false);
        }

        let batch = RecordBatch::try_new(schema, vec![
            Arc::new(UInt64Array::from(starts)),
            Arc::new(UInt64Array::from(ends)),
            Arc::new(ref_builder.finish()),
            Arc::new(alt_builder.finish()),
            Arc::new(ac_builder.finish()),
            Arc::new(af_builder.finish()),
            Arc::new(UInt32Array::from(an_vals)),
            Arc::new(BooleanArray::from(mono_vals)),
        ]).unwrap();
        write_parquet(dir, "unified_sites.parquet", batch);
    }

    fn write_genotypes_columnar(dir: &std::path::Path, starts: &[u64], ends: &[u64], num_samples: usize) {
        let batch = genotypes_columnar_batch(starts, ends, num_samples);
        write_parquet(dir, "genotypes_columnar.parquet", batch);
    }

    // Like `write_genotypes_columnar` but caps rows per row group at `rg_rows`, so the store's
    // genotypes_columnar.parquet has multiple genotype row groups — needed to exercise a TRUE
    // multi-(non-empty)-shard split (`--shards`/`--jobs`), not the degenerate 1-real+empty case.
    fn write_genotypes_columnar_rg(dir: &std::path::Path, starts: &[u64], ends: &[u64], num_samples: usize, rg_rows: usize) {
        let batch = genotypes_columnar_batch(starts, ends, num_samples);
        let props = WriterProperties::builder().set_max_row_group_row_count(Some(rg_rows)).build();
        let file = std::fs::File::create(dir.join("genotypes_columnar.parquet")).unwrap();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props)).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
    }

    // Every other fixture packs gt = 0 (hom-ref) for all samples, so multiallelic calls (1/2,
    // 2/2, ...) need this explicit-genotype sibling. `gts[site][sample]` is a `gt_packed` u16:
    // low byte = first allele, high byte = second (schema.rs `mod gt_packed`).
    fn write_genotypes_columnar_with_gts(
        dir: &std::path::Path, starts: &[u64], ends: &[u64], num_samples: usize, gts: &[&[u16]],
    ) {
        assert_eq!(gts.len(), starts.len(), "one genotype row per site");
        let mut flat_gt: Vec<u16> = Vec::with_capacity(starts.len() * num_samples);
        for site_gts in gts {
            assert_eq!(site_gts.len(), num_samples, "one packed genotype per sample");
            flat_gt.extend_from_slice(site_gts);
        }
        let batch = genotypes_columnar_batch_with_gt(starts, ends, num_samples, flat_gt);
        write_parquet(dir, "genotypes_columnar.parquet", batch);
    }

    fn genotypes_columnar_batch(starts: &[u64], ends: &[u64], num_samples: usize) -> RecordBatch {
        let flat_zeros_gt: Vec<u16> = vec![0u16; starts.len() * num_samples];
        genotypes_columnar_batch_with_gt(starts, ends, num_samples, flat_zeros_gt)
    }

    fn genotypes_columnar_batch_with_gt(starts: &[u64], ends: &[u64], num_samples: usize, flat_gt: Vec<u16>) -> RecordBatch {
        let flat_dpgq = vec![dp_gq_packed::pack(Some(10), Some(30)); starts.len() * num_samples];
        genotypes_columnar_batch_with_dp_gq(starts, ends, num_samples, flat_gt, flat_dpgq)
    }

    fn genotypes_columnar_batch_with_dp_gq(
        starts: &[u64], ends: &[u64], num_samples: usize, flat_gt: Vec<u16>, flat_dpgq: Vec<u16>,
    ) -> RecordBatch {
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let n = starts.len();

        let flat_rnc: Vec<u16> = {
            let packed = rnc_packed::pack('.', '.');
            vec![packed; n * num_samples]
        };

        let make_fsl = |vals: Vec<u16>| -> Arc<dyn arrow::array::Array> {
            Arc::new(arrow::array::FixedSizeListArray::new(
                Arc::clone(&item_field),
                num_samples as i32,
                Arc::new(UInt16Array::from(vals)),
                None,
            ))
        };

        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("gt_block_0", DataType::FixedSizeList(Arc::clone(&item_field), num_samples as i32), false),
            Field::new("dp_gq_block_0", DataType::FixedSizeList(Arc::clone(&item_field), num_samples as i32), false),
            Field::new("rnc_block_0", DataType::FixedSizeList(Arc::clone(&item_field), num_samples as i32), false),
        ]));

        RecordBatch::try_new(schema, vec![
            Arc::new(UInt64Array::from(starts.to_vec())),
            Arc::new(UInt64Array::from(ends.to_vec())),
            make_fsl(flat_gt),
            make_fsl(flat_dpgq),
            make_fsl(flat_rnc),
        ]).unwrap()
    }

    #[test]
    fn sample_names_ordered_by_idx() {
        let dir = tempfile::tempdir().unwrap();
        let schema = Arc::new(Schema::new(vec![
            Field::new("sample_idx", DataType::UInt32, false),
            Field::new("sample_name", DataType::Utf8, false),
        ]));
        // deliberately out of order to prove we sort by idx
        let batch = RecordBatch::try_new(schema, vec![
            Arc::new(UInt32Array::from(vec![1u32, 0u32])),
            Arc::new(StringArray::from(vec!["S1", "S0"])),
        ]).unwrap();
        write_parquet(dir.path(), "sample_map.parquet", batch);

        let names = read_sample_names(&StoreDir::local(dir.path())).unwrap();
        assert_eq!(names, vec!["S0".to_string(), "S1".to_string()]);
    }

    // ---- resolve_contig_length tests ------------------------------------------------

    #[test]
    fn resolve_contig_length_no_fai_uses_max_end() {
        let len = resolve_contig_length(None, "chr22", [100u64, 500, 200].into_iter()).unwrap();
        assert_eq!(len, 500);
    }

    #[test]
    fn resolve_contig_length_no_fai_empty_sites() {
        let len = resolve_contig_length(None, "chr22", std::iter::empty::<u64>()).unwrap();
        assert_eq!(len, 0);
    }

    #[test]
    fn resolve_contig_length_fai_parses_length() {
        let dir = tempfile::tempdir().unwrap();
        let fai_path = dir.path().join("genome.fa.fai");
        std::fs::write(&fai_path,
            "chr1\t248956422\t52\t60\t61\nchr22\t50818468\t249541\t60\t61\nchr23\t100\t999\t60\t61\n"
        ).unwrap();
        // fai=Some: site_ends iterator is ignored
        let len = resolve_contig_length(Some(&fai_path), "chr22", std::iter::empty::<u64>()).unwrap();
        assert_eq!(len, 50818468);
    }

    #[test]
    fn resolve_contig_length_fai_missing_contig_is_err() {
        let dir = tempfile::tempdir().unwrap();
        let fai_path = dir.path().join("genome.fa.fai");
        std::fs::write(&fai_path, "chr1\t248956422\t52\t60\t61\n").unwrap();
        let result = resolve_contig_length(Some(&fai_path), "chr99", std::iter::empty::<u64>());
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("chr99"));
    }

    // ---- shard-header input validation (M6) -----------------------------------------

    #[test]
    fn sharded_export_without_fai_is_error() {
        // Without --fai, resolve_contig_length falls back to THIS shard's max site end, so
        // concatenated shards get disagreeing ##contig lengths. A sharded export must require fai.
        assert!(require_fai_for_shard(None, Some((0, 4)), ExportFormat::Bcf).is_err());
    }

    #[test]
    fn sharded_export_with_fai_is_ok() {
        assert!(require_fai_for_shard(Some(Path::new("genome.fa.fai")), Some((0, 4)), ExportFormat::Bcf).is_ok());
    }

    #[test]
    fn whole_export_without_fai_is_ok() {
        // A non-sharded (whole-contig) export derives the length from all sites; no fai needed.
        assert!(require_fai_for_shard(None, None, ExportFormat::Bcf).is_ok());
    }

    // validate_vcz_flags itself (the liftover/sharding/clevel/emptiness checks) is tested in
    // zarr_export.rs, where it now lives. Its emptiness check goes through Store::exists, which
    // for an s3:// output makes a real HEAD request -- there is no fast, network-free unit test
    // of that path here, the same limitation store.rs's own s3_key_tests documents for S3Store.

    // These three dispatch guards are the only thing between a user and N silently truncated
    // Zarr stores; all three bail before touching the filesystem, so each test below is I/O-free.

    #[test]
    fn run_jobs_export_rejects_vcz() {
        let options = ExportOptions {
            shard_output: false,
            store: &StoreDir::local("/nonexistent"), format: ExportFormat::Vcz, contig: "chr22",
            output: Path::new("/nonexistent/out.vcz"), fai: None, compression: Codec::lz4(),
            liftover_fields: true, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };
        let error = run_jobs_export(options, 4, None).unwrap_err().to_string();
        assert!(error.contains("vcz"), "got: {error}");
    }

    #[test]
    fn compress_threads_is_rejected_for_formats_without_bgzf_output() {
        for format in [ExportFormat::Gds, ExportFormat::Plink, ExportFormat::Pgen, ExportFormat::Vcz] {
            let options = ExportOptions {
                shard_output: false,
                store: &StoreDir::local("/nonexistent"), format, contig: "chr19",
                output: Path::new("/nonexistent/out"), fai: None, compression: Codec::lz4(),
                liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None,
                compress_threads: Some(2), qc: None,
            };
            let error = export(options, None, None).unwrap_err().to_string();
            assert!(error.contains("--compress-threads"), "{format:?}: got {error}");
        }
    }

    #[test]
    fn compress_workers_default_to_the_cpus_left_after_one_encoding_thread_per_export() {
        assert_eq!(resolve_compress_workers(None, 3, 1), 2, "a 3-CPU Slurm task");
        assert_eq!(resolve_compress_workers(None, 1, 1), 0, "a single CPU compresses inline");
        assert_eq!(resolve_compress_workers(None, 36, 4), 8, "--jobs 4 splits the CPUs first");
        assert_eq!(resolve_compress_workers(None, 4, 8), 0, "more exports than CPUs");
        assert_eq!(resolve_compress_workers(Some(5), 3, 1), 5, "an explicit count wins");
        assert_eq!(resolve_compress_workers(Some(0), 36, 1), 0, "explicit 0 compresses inline");
    }

    #[test]
    fn run_region_shard_export_rejects_vcz() {
        let options = ExportOptions {
            shard_output: false,
            store: &StoreDir::local("/nonexistent"), format: ExportFormat::Vcz, contig: "chr19",
            output: Path::new("/nonexistent/out.vcz"), fai: None, compression: Codec::lz4(),
            liftover_fields: true, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };
        let error = run_region_shard_export(options, "chr19:1-100", 4, 0).unwrap_err().to_string();
        assert!(error.contains("sharded region"), "got: {error}");
    }

    #[test]
    fn vcz_shard_rejection_runs_before_the_missing_fai_check() {
        // export_with_filter calls validate_vcz_flags before require_fai_for_shard. That ORDER
        // is the point of this test, not just that both eventually error: without --fai, a vcz
        // shard export must report "vcz does not support sharding", not misreport itself as an
        // --fai problem -- a refactor that swaps the two calls would regress this silently.
        let options = ExportOptions {
            shard_output: false,
            store: &StoreDir::local("/nonexistent"), format: ExportFormat::Vcz, contig: "chr22",
            output: Path::new("/nonexistent/out.vcz"), fai: None, compression: Codec::lz4(),
            liftover_fields: true, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };
        let error = export(options, Some((0, 4)), None).unwrap_err().to_string();
        assert!(error.contains("shard"), "got: {error}");
        assert!(!error.contains("--fai"), "shard rejection leaked the --fai message: {error}");
    }

    // ---- end-to-end export tests ----------------------------------------------------

    #[test]
    fn export_bcf_produces_indexed_output() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("out.bcf");

        // 2 sites, 2 samples — use named bindings to give the inner arrays sufficient lifetime.
        let alts0: &[&[u8]] = &[b"T"];
        let alts1: &[&[u8]] = &[b"A"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts0),
            (2000u64, 2002u64, b"AC", alts1),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64], &[1001u64, 2002u64], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        // Sidecar .csi must exist and be non-empty.
        let mut csi_path = out_bcf.as_os_str().to_owned();
        csi_path.push(".csi");
        let csi_path = std::path::PathBuf::from(csi_path);
        assert!(csi_path.exists(), ".csi sidecar missing at {}", csi_path.display());
        assert!(csi_path.metadata().unwrap().len() > 0, ".csi sidecar is empty");

        // Re-open the BCF and check header + record count.
        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let header = reader.read_header().unwrap();

        // Header round-trips: contig present, 2 samples, RNC format present.
        assert!(header.contigs().contains_key("chr22"), "contig chr22 missing from header");
        assert_eq!(header.sample_names().len(), 2, "expected 2 samples in header");
        assert!(header.formats().contains_key("RNC"), "RNC format missing from header");
        // File format is pinned to VCFv4.3 (build_header sets it so VCF-text genotypes render
        // without a leading separator); lock it here so the BCF header version stays intentional.
        assert_eq!(header.file_format(), noodles::vcf::header::FileFormat::new(4, 3),
            "BCF header ##fileformat must be VCFv4.3");

        // Record count must equal site count (2).
        let records: Vec<_> = reader.records().collect::<Result<_, _>>().unwrap();
        assert_eq!(records.len(), 2, "expected 2 BCF records");

        // First record POS = site.start + 1 = 1001.
        // bcf::Record::variant_start() takes no header argument (unlike the VCF trait method).
        let first_pos = records[0].variant_start().unwrap().unwrap();
        assert_eq!(usize::from(first_pos), 1001, "first record POS mismatch");
    }

    #[test]
    fn shard_output_ends_the_header_on_its_own_block_for_every_bgzf_format() {
        use noodles::csi::BinningIndex;
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), &[(1000u64, 1001u64, b"A", alts)]);
        write_genotypes_columnar(dir.path(), &[1000u64], &[1001u64], 2);
        let store = StoreDir::local(dir.path());
        for (format, name) in [
            (ExportFormat::Bcf, "out.bcf"), (ExportFormat::Vcf, "out.vcf.gz"),
            (ExportFormat::VcfCompact, "compact.vcf.gz"),
        ] {
            for shard_output in [false, true] {
                let output = out_dir.path().join(format!("{shard_output}.{name}"));
                export(
                    ExportOptions {
                        store: &store, format, contig: "chr22", output: &output, fai: None,
                        compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                        variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1,
                        mem_gbytes: None, compress_threads: None, qc: None, shard_output,
                    },
                    None,
                    None,
                ).unwrap();
                let mut csi_path = output.as_os_str().to_owned();
                csi_path.push(".csi");
                let index = noodles::csi::fs::read(std::path::PathBuf::from(csi_path)).unwrap();
                let first_start = index
                    .query(0, noodles::core::region::Interval::from(..)).unwrap()
                    .iter().map(|chunk| chunk.start()).min().unwrap();
                assert_eq!(first_start.uncompressed() == 0, shard_output, "{format:?} shard_output={shard_output}");
            }
        }
    }

    #[test]
    fn export_bcf_regions_filters_to_overlapping_sites() {
        use noodles::bcf;
        use std::fs::File;
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("region.bcf");

        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", a),
            (2000, 2001, b"A", a),
            (3000, 3001, b"A", a),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 2000, 3000], &[1001, 2001, 3001], 2);

        // Region chr22:2001-2001 (1-based) selects only the middle site (POS 2001).
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2001"),
        ).unwrap();

        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let _ = reader.read_header().unwrap();
        let records: Vec<_> = reader.records().collect::<Result<_, _>>().unwrap();
        assert_eq!(records.len(), 1, "only the middle site overlaps");
        let pos = records[0].variant_start().unwrap().unwrap();
        assert_eq!(usize::from(pos), 2001);
    }

    #[test]
    fn export_bcf_regions_empty_is_header_only() {
        use noodles::bcf;
        use std::fs::File;
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("empty.bcf");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:9000000-9000100"),
        ).unwrap();

        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let header = reader.read_header().unwrap();
        assert!(header.contigs().contains_key("chr22"));
        let records: Vec<_> = reader.records().collect::<Result<_, _>>().unwrap();
        assert_eq!(records.len(), 0, "region outside data -> header only");
    }

    #[test]
    fn export_gds_regions_empty_writes_valid_file() {
        // An empty region must not error for GDS (zero-variant SeqArray).
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_gds = out_dir.path().join("empty.gds");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out_gds, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:9000000-9000100"),
        ).unwrap();
        assert!(out_gds.exists() && std::fs::metadata(&out_gds).unwrap().len() > 0);
    }

    /// `--format gds --liftover-fields` across the three row-selection shapes.
    ///
    /// The AD leaf scans `format_fields.parquet` on its own while GQ rides the genotype pass, so
    /// nothing but the shared slice and predicate keeps the two in step. Every way of narrowing the
    /// rows -- none, a region, a sample subset -- is a way for them to diverge, and each divergence
    /// trips a position or count `ensure!` rather than silently shifting a column. The values
    /// themselves are gated at real scale by `scripts/validate_gds_format_fields.sh`.
    #[test]
    fn export_gds_with_liftover_fields_across_row_selections() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let biallelic: &[&[u8]] = &[b"T"];
        let triallelic: &[&[u8]] = &[b"T", b"TG"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", biallelic),
            (2000, 2001, b"C", triallelic),
            (3000, 3001, b"G", biallelic),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 2000, 3000], &[1001, 2001, 3001], 2);
        // AD widths are 1+n_alts per site, and S1 at the middle site has no AD at all -- the
        // ref-fill shape, which must render full-width missing rather than a short column.
        write_format_fields_sidecar(
            dir.path(),
            &[1000, 2000, 3000],
            &[1001, 2001, 3001],
            &[
                vec![Some(vec![Some(5), Some(3)]), Some(vec![Some(4), None])],
                vec![Some(vec![Some(6), Some(2), Some(1)]), None],
                vec![Some(vec![Some(7), Some(0)]), Some(vec![Some(8), Some(9)])],
            ],
        );

        let keep = out_dir.path().join("keep.txt");
        std::fs::write(&keep, "S1\n").unwrap();
        let cases: [(&str, Option<&str>, Option<&str>); 3] = [
            ("whole", None, None),
            ("region", Some("chr22:2001-2001"), None),
            ("subset", None, Some(keep.to_str().unwrap())),
        ];
        for (name, regions, samples_file) in cases {
            let out_gds = out_dir.path().join(format!("{name}.gds"));
            export(
                ExportOptions {
                    shard_output: false,
                    store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22",
                    output: &out_gds, fai: None, compression: Codec::None, liftover_fields: true,
                    glnexus_af: false, samples_file,
                    variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
                },
                None,
                regions,
            )
            .unwrap_or_else(|e| panic!("{name} export failed: {e:#}"));
            assert!(
                std::fs::metadata(&out_gds).unwrap().len() > 0,
                "{name} export wrote an empty file"
            );
        }
    }

    /// A sidecar left over from an earlier run has a different row count, which would pair every
    /// sample's depths with the wrong site. The staleness gate must fire instead.
    #[test]
    fn export_gds_with_stale_ad_sidecar_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("x.gds");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a), (2000, 2001, b"C", a)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 2000], &[1001, 2001], 1);
        write_format_fields_sidecar(dir.path(), &[1000], &[1001],
            &[vec![Some(vec![Some(5), Some(3)])]]);

        let err = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out,
                fai: None, compression: Codec::None, liftover_fields: true, glnexus_af: false,
                samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        )
        .unwrap_err();
        let err = format!("{err:#}");
        assert!(err.contains("stale AD sidecar"), "unexpected error: {err}");
    }

    #[test]
    fn export_regions_contig_mismatch_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap().path().join("x.bcf");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);
        let err = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr19:1-2"),
        )
            .unwrap_err().to_string();
        assert!(err.contains("does not match"), "unexpected: {err}");
    }

    #[test]
    fn export_vcf_produces_indexed_output() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("out.vcf.gz");

        let alts0: &[&[u8]] = &[b"T"];
        let alts1: &[&[u8]] = &[b"A"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts0),
            (2000u64, 2002u64, b"AC", alts1),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64], &[1001u64, 2002u64], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        // .csi sidecar exists and is non-empty.
        let mut csi_os = out_vcf.as_os_str().to_owned();
        csi_os.push(".csi");
        let csi_path = std::path::PathBuf::from(csi_os);
        assert!(csi_path.exists(), ".csi sidecar missing at {}", csi_path.display());
        assert!(csi_path.metadata().unwrap().len() > 0, ".csi sidecar is empty");

        // Re-open the bgzipped VCF: header round-trips and record count == site count.
        use noodles::bgzf;
        use std::fs::File;
        let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&out_vcf).unwrap()));
        let header = reader.read_header().unwrap();
        assert!(header.contigs().contains_key("chr22"), "contig chr22 missing from header");
        assert_eq!(header.sample_names().len(), 2, "expected 2 samples in header");
        assert!(header.formats().contains_key("RNC"), "RNC format missing from header");
        let records: Vec<_> = reader.records().collect::<std::result::Result<_, _>>().unwrap();
        assert_eq!(records.len(), 2, "expected 2 VCF records");
    }

    // ---- --liftover-fields end-to-end (Task 8) ---------------------------------------

    /// Build a `format_fields.parquet` AD sidecar fixture, mirroring
    /// `decode::tests::write_format_fields_sidecar`: one row per `starts`/`ends` entry, `ad` =
    /// `per_site_ad[site][sample]` (`None` = that sample has no AD data at all). Field shapes are
    /// pulled off `glnexus_genotyper::columnar_genotyper::sidecar_schema()` so the fixture can
    /// never drift from the schema the real genotyper sidecar writer produces. `pl` and `sb` are
    /// filled with all-whole-sample-None columns of the same per-site sample count as `ad` --
    /// these AD-only tests don't exercise `pl`/`sb` decoding (later tasks wire those up on the
    /// read side), but the sidecar schema now has 5 fields, so `RecordBatch::try_new` requires
    /// `pl` and `sb` columns present.
    fn write_format_fields_sidecar(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
    ) {
        use arrow::array::Int32Builder;

        let schema = glnexus_genotyper::columnar_genotyper::sidecar_schema(
            // one block per <=1000 samples; these fixtures are single-block
            per_site_ad.first().map_or(0, |row| row.len()),
        );
        let ad_idx = schema.index_of("ad_block_0").unwrap();
        let sample_field = match schema.field(ad_idx).data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad column to be List, got {other:?}"),
        };
        let slot_field = match sample_field.data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad sample entry to be List, got {other:?}"),
        };

        let mut ad_builder =
            ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()))
                .with_field(sample_field.clone());
        let mut pl_builder =
            ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()))
                .with_field(sample_field.clone());
        let mut sb_builder =
            ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field))
                .with_field(sample_field);
        for site_ad in per_site_ad {
            let inner = ad_builder.values();
            for sample_ad in site_ad {
                match sample_ad {
                    Some(slots) => {
                        for slot in slots {
                            match slot {
                                Some(v) => inner.values().append_value(*v),
                                None => inner.values().append_null(),
                            }
                        }
                        inner.append(true);
                    }
                    None => inner.append(false),
                }
            }
            ad_builder.append(true);

            let pl_inner = pl_builder.values();
            for _ in site_ad {
                pl_inner.append(false);
            }
            pl_builder.append(true);

            let sb_inner = sb_builder.values();
            for _ in site_ad {
                sb_inner.append(false);
            }
            sb_builder.append(true);
        }
        let ad_array = ad_builder.finish();
        let pl_array = pl_builder.finish();
        let sb_array = sb_builder.finish();

        let batch = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(UInt64Array::from(starts.to_vec())),
                Arc::new(UInt64Array::from(ends.to_vec())),
                Arc::new(ad_array),
                Arc::new(pl_array),
                Arc::new(sb_array),
            ],
        )
        .unwrap();

        write_parquet(dir, "format_fields.parquet", batch);
    }

    /// Shared 2-site, 2-sample store (same shape as `export_vcf_produces_indexed_output`) plus a
    /// `format_fields.parquet` sidecar with distinct AD per (site, sample), used by both the
    /// on/off liftover-fields tests below.
    pub(crate) fn write_liftover_fixture(dir: &std::path::Path) {
        let alts0: &[&[u8]] = &[b"T"];
        let alts1: &[&[u8]] = &[b"A"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts0),
            (2000u64, 2002u64, b"AC", alts1),
        ];
        write_sample_map(dir, &["S0", "S1"]);
        write_unified_sites(dir, sites);
        write_genotypes_columnar(dir, &[1000u64, 2000u64], &[1001u64, 2002u64], 2);
        write_format_fields_sidecar(
            dir,
            &[1000u64, 2000u64],
            &[1001u64, 2002u64],
            &[
                vec![Some(vec![Some(7), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
        );
    }

    #[test]
    fn export_vcf_emits_ad_from_liftover_sidecar_when_flag_on() {
        // Flag ON + sidecar present: AD FORMAT header line + per-cell AD values must round-trip
        // through the full export() path (decode-side PairedReader open + writer-side emit_liftover),
        // both driven by the SAME resolved --liftover-fields value.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("ad_on.vcf.gz");
        write_liftover_fixture(dir.path());

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();

        assert!(
            text.lines().any(|l| l.starts_with("##FORMAT=<ID=AD,")),
            "AD FORMAT header line missing when --liftover-fields is on"
        );
        let data_lines: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 2, "expected 2 VCF records");

        // write_liftover_fixture's sidecar has no non-null `pl`/`sb` entries, so every sample's PL
        // is whole-field missing (`.`) and every sample's SB is BASIC-field no-collapse missing
        // (`.,.,.,.`) here — this test's job is AD; PL/SB decode are gated separately in
        // decode.rs's own tests (write_format_fields_sidecar_with_pl / _with_sb).
        let cols0: Vec<&str> = data_lines[0].split('\t').collect();
        assert_eq!(cols0[8], "GT:DP:AD:SB:GQ:PL:RNC", "FORMAT column must include AD, SB, and PL when flag is on");
        assert_eq!(cols0[9], "0/0:10:7,3:.,.,.,.:30:.:.,.", "site0 sample0 AD");
        assert_eq!(cols0[10], "0/0:10:.,2:.,.,.,.:30:.:.,.", "site0 sample1 per-slot-missing AD");

        let cols1: Vec<&str> = data_lines[1].split('\t').collect();
        assert_eq!(cols1[9], "0/0:10:.:.,.,.,.:30:.:.,.", "site1 sample0 whole-field-missing AD (no AD data)");
        assert_eq!(cols1[10], "0/0:10:1,0:.,.,.,.:30:.:.,.", "site1 sample1 AD");
    }

    #[test]
    fn export_vcf_no_ad_when_liftover_fields_off_even_with_sidecar_present() {
        // Flag OFF must stay byte-identical to pre-liftover output even when a
        // format_fields.parquet sidecar exists in --input-dir: the flag gates both the decode-side
        // sidecar open and the writer-side AD emission, not just file presence.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("ad_off.vcf.gz");
        write_liftover_fixture(dir.path());

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();

        assert!(
            !text.lines().any(|l| l.starts_with("##FORMAT=<ID=AD,")),
            "AD FORMAT header line must be absent when --liftover-fields is off"
        );
        let data_line = text.lines().find(|l| !l.starts_with('#')).expect("no data record");
        let cols: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(cols[8], "GT:DP:GQ:RNC", "FORMAT column must not include AD when flag is off");
        assert_eq!(cols[9], "0/0:10:30:.,.", "sample field must have no AD");
    }

    #[test]
    fn export_liftover_fields_with_fileset_format_is_error() {
        // PLINK and PGEN filesets carry no per-sample FORMAT field beyond the genotype, so
        // --liftover-fields must fail fast for them, before any write. GDS is deliberately NOT in
        // this list any more: it consumes the sidecar's AD as annotation/format/AD.
        for format in [ExportFormat::Plink, ExportFormat::Pgen] {
            let dir = tempfile::tempdir().unwrap();
            let out = tempfile::tempdir().unwrap().path().join("x");
            let a: &[&[u8]] = &[b"T"];
            let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
            write_sample_map(dir.path(), &["S0"]);
            write_unified_sites(dir.path(), sites);
            write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);

            let err = export(
                ExportOptions {
                    shard_output: false,
                    store: &StoreDir::local(dir.path()), format, contig: "chr22", output: &out, fai: None,
                    compression: Codec::None, liftover_fields: true, glnexus_af: false,
                    samples_file: None,
                    variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
                },
                None,
                None,
            )
                .unwrap_err().to_string();
            assert!(err.contains("--liftover-fields"), "unexpected error: {err}");
            assert!(!out.exists(), "no write once --liftover-fields is rejected for {format:?}");
        }
    }

    #[test]
    fn export_gds_with_liftover_fields_missing_sidecar_is_error() {
        // GDS now accepts the flag, so it must still hit the same up-front sidecar-presence check
        // every other format does rather than failing deep inside the AD leaf's producer.
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap().path().join("x.gds");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);

        let err = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out, fai: None,
                compression: Codec::None, liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        )
            .unwrap_err().to_string();
        assert!(err.contains("format_fields.parquet"), "unexpected error: {err}");
        assert!(!out.exists(), "GDS write must not start without the sidecar it was asked for");
    }

    #[test]
    fn export_liftover_fields_missing_sidecar_is_error() {
        // Flag on but format_fields.parquet absent: error early with a clear message rather than
        // silently emitting an all-`.` AD column.
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap().path().join("x.bcf");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);

        let err = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        )
            .unwrap_err().to_string();
        assert!(err.contains("format_fields.parquet"), "unexpected error: {err}");
        assert!(!out.exists(), "BCF write must not happen once the missing-sidecar guard fires");
    }

    // ---- shard_row_group_range tests ------------------------------------------------

    #[test]
    fn shard_range_balanced_and_gapfree() {
        // 10 row groups over 4 shards: sizes 3,3,2,2 (differ by <=1), contiguous, cover [0,10).
        let ranges: Vec<(usize, usize)> = (0..4).map(|i| shard_row_group_range(10, 4, i)).collect();
        assert_eq!(ranges, vec![(0, 3), (3, 3), (6, 2), (8, 2)]);
        // Reconstruct coverage: contiguous with no gap/overlap, total == 10.
        let mut cursor = 0;
        let mut total = 0;
        for (start, count) in &ranges {
            assert_eq!(*start, cursor, "range not contiguous");
            cursor += count;
            total += count;
        }
        assert_eq!(total, 10);
    }

    #[test]
    fn shard_range_even_division() {
        for i in 0..4 {
            assert_eq!(shard_row_group_range(8, 4, i), (i * 2, 2));
        }
    }

    #[test]
    fn shard_range_more_shards_than_row_groups() {
        // 2 row groups over 4 shards: two 1-count shards then two empty header-only shards.
        assert_eq!(shard_row_group_range(2, 4, 0), (0, 1));
        assert_eq!(shard_row_group_range(2, 4, 1), (1, 1));
        assert_eq!(shard_row_group_range(2, 4, 2), (2, 0));
        assert_eq!(shard_row_group_range(2, 4, 3), (2, 0));
    }

    #[test]
    fn shard_range_zero_row_groups() {
        for i in 0..3 {
            assert_eq!(shard_row_group_range(0, 3, i), (0, 0));
        }
    }

    // ---- AC/AN/AF recount over emitted calls -----------------------------------------

    fn call_with_gt(gt: (Option<u8>, Option<u8>)) -> Call {
        Call { gt, dp: None, gq: None, rnc: ('.', '.') }
    }

    #[test]
    fn recompute_counts_full_calls() {
        // 0/1 and 1/1 over 1 ALT: AN = 4, ALT count = 3, AF = AC/AN = 3/4 = 0.75.
        let calls = [call_with_gt((Some(0), Some(1))), call_with_gt((Some(1), Some(1)))];
        let stats = recompute_allele_stats(&calls, 1);
        assert_eq!(stats.an, 4);
        assert_eq!(stats.ac, vec![3]);
        assert!((stats.af[0] - 0.75).abs() < 1e-9);
    }

    #[test]
    fn recompute_af_denominator_is_an_not_sample_count() {
        // THE load-bearing test for the AF default. Two samples, one fully missing: AN = 2 while
        // the sample count is 2, so the two candidate denominators diverge. AF must be AC/AN =
        // 1/2 = 0.5 (what `bcftools +fill-tags` computes), NOT AC/(2*samples) = 0.25 and NOT the
        // store's discovery estimate. Uncalled samples are excluded, exactly as the spec's
        // definition of AC/AN implies.
        let calls = [call_with_gt((Some(0), Some(1))), call_with_gt((None, None))];
        let stats = recompute_allele_stats(&calls, 1);
        assert_eq!(stats.an, 2);
        assert_eq!(stats.ac, vec![1]);
        assert!(
            (stats.af[0] - 0.5).abs() < 1e-9,
            "AF must be AC/AN = 0.5, not AC/(2*samples) = 0.25; got {}",
            stats.af[0]
        );
    }

    #[test]
    fn recompute_half_call_contributes_one_to_an() {
        // A half-call contributes exactly 1 to AN (the non-missing slot), not 2 and not 0. The
        // single called allele is ALT, so AF = AC/AN = 1/1 = 1.0 -- the odd-looking but correct
        // consequence of AN, not the sample count, being the denominator.
        let calls = [call_with_gt((Some(1), None))];
        let stats = recompute_allele_stats(&calls, 1);
        assert_eq!(stats.an, 1);
        assert_eq!(stats.ac, vec![1]);
        assert!((stats.af[0] - 1.0).abs() < 1e-9, "got {}", stats.af[0]);
    }

    #[test]
    fn recompute_fully_missing_call_contributes_nothing_to_an() {
        let calls = [call_with_gt((None, None)), call_with_gt((Some(0), Some(1)))];
        let stats = recompute_allele_stats(&calls, 1);
        assert_eq!(stats.an, 2);
        assert_eq!(stats.ac, vec![1]);
    }

    #[test]
    fn recompute_drops_ref_from_ac() {
        // REF (index 0) is counted internally but must NOT appear in ac/af, which are Number=A.
        let calls = [call_with_gt((Some(0), Some(0)))];
        let stats = recompute_allele_stats(&calls, 2);
        assert_eq!(stats.an, 2);
        assert_eq!(stats.ac, vec![0, 0], "ac is ALT-only and must be one entry per ALT");
        assert_eq!(stats.af.len(), 2);
    }

    #[test]
    fn recompute_multiallelic_counts_per_alt() {
        let calls = [call_with_gt((Some(1), Some(2))), call_with_gt((Some(2), Some(2)))];
        let stats = recompute_allele_stats(&calls, 2);
        assert_eq!(stats.an, 4);
        assert_eq!(stats.ac, vec![1, 3]);
    }

    #[test]
    fn recompute_all_missing_yields_missing_af_not_zero() {
        // AN == 0 means AF is undefined, NOT zero: emitting 0.0 would assert "this ALT was never
        // seen" at a site where nothing was called at all. NaN is the in-band marker the encoders
        // turn into each format's missing value. One slot per declared ALT is still required.
        let calls = [call_with_gt((None, None))];
        let stats = recompute_allele_stats(&calls, 2);
        assert_eq!(stats.an, 0);
        assert_eq!(stats.ac, vec![0, 0]);
        assert_eq!(stats.af.len(), 2, "AF stays Number=A shaped even when every slot is missing");
        assert!(stats.af.iter().all(|f| f.is_nan()), "AN == 0 must give missing, not 0.0");
    }

    #[test]
    fn recompute_empty_calls_yields_missing_af_not_nan_arithmetic() {
        // An empty selection is a hard error upstream, so this is unreachable in practice — but
        // the function must not divide by zero if it ever is reached. The NaN here is the
        // deliberate missing marker, not the 0/0 an unguarded division would produce.
        let stats = recompute_allele_stats(&[], 1);
        assert_eq!(stats.an, 0);
        assert_eq!(stats.ac, vec![0]);
        assert!(stats.af.iter().all(|f| f.is_nan()));
    }


    #[test]
    fn recompute_ignores_allele_index_beyond_declared_alts() {
        // Defensive: an out-of-range allele index must not panic (indexing) or corrupt counts.
        let calls = [call_with_gt((Some(9), Some(0)))];
        let stats = recompute_allele_stats(&calls, 1);
        assert_eq!(stats.an, 2, "AN counts non-missing slots regardless of index validity");
        assert_eq!(stats.ac, vec![0]);
    }

    #[test]
    fn shard_ranges_partition_whole_file() {
        // With R row groups and N shards, the union of shard_row_group_range(R, N, i) for i in 0..N
        // must be exactly [0, R) with no gap/overlap — so per-shard exports concatenated in order
        // reproduce the whole-file record set. (Pure-range assertion; the byte/record identity across
        // a real bcftools concat is gated by the --jobs test in Task 4 and the nf smoke.)
        let r = 5usize;
        for n in [1usize, 2, 3, 5, 8] {
            let mut cursor = 0;
            for i in 0..n {
                let (start, count) = shard_row_group_range(r, n, i);
                if count > 0 {
                    assert_eq!(start, cursor, "n={n} i={i} not contiguous");
                    cursor += count;
                }
            }
            assert_eq!(cursor, r, "n={n} shards did not cover all {r} row groups");
        }
    }

    // ---- run_jobs_export tests -------------------------------------------------------

    #[test]
    fn jobs_export_record_identical_to_single_process() {
        // Skip when bcftools is unavailable (the concat backend).
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", a), (2000, 2001, b"A", a),
            (3000, 3001, b"A", a), (4000, 4001, b"A", a),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2);

        let single = out.path().join("single.bcf");
        let jobs = out.path().join("jobs.bcf");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &single, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();
        run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &jobs, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            2,
            None,
        ).unwrap();

        // Records identical (headers may differ only by bcftools's ##bcftools_concat provenance line).
        use noodles::bcf; use std::fs::File;
        let read_records = |p: &std::path::Path| {
            let mut r = bcf::io::Reader::new(File::open(p).unwrap());
            let _ = r.read_header().unwrap();
            r.records().map(|rec| {
                let rec = rec.unwrap();
                usize::from(rec.variant_start().unwrap().unwrap())
            }).collect::<Vec<_>>()
        };
        assert_eq!(read_records(&single), read_records(&jobs));
        // .csi sidecar produced by bcftools index.
        let mut csi = jobs.clone().into_os_string(); csi.push(".csi");
        assert!(std::path::PathBuf::from(csi).exists());
    }

    #[test]
    fn jobs_export_gds_is_error() {
        // GDS is not concatenable, so --jobs must reject it (spec error-path coverage). This does not
        // touch bcftools (the format check bails first), so it runs everywhere.
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap().path().join("x.gds");
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", a)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);
        let err = run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            4,
            None,
        )
            .unwrap_err().to_string();
        assert!(err.contains("gds"), "unexpected error: {err}");
    }

    #[test]
    fn jobs_export_true_multishard_record_identical() {
        // A TRUE multi-shard split: a store with 2 genotype row groups exported with jobs=2 gives
        // TWO non-empty shards (rg0 -> shard0, rg1 -> shard1), each contributing real records —
        // unlike the single-row-group tests where one shard is empty. Proves the concat preserves
        // order and content across genuinely non-empty shards.
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", a), (2000, 2001, b"A", a),
            (3000, 3001, b"A", a), (4000, 4001, b"A", a),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        // 2 rows per genotype row group over 4 sites => 2 row groups.
        write_genotypes_columnar_rg(dir.path(), &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2, 2);
        // Sanity: the store genuinely has 2 genotype row groups, so jobs=2 is a real 2-way split
        // (not 1 real + 1 empty).
        assert_eq!(decode::num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap(), 2);

        let single = out.path().join("single.bcf");
        let jobs = out.path().join("jobs.bcf");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &single, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();
        run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &jobs, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            2,
            None,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let read_records = |p: &std::path::Path| {
            let mut r = bcf::io::Reader::new(File::open(p).unwrap());
            let _ = r.read_header().unwrap();
            r.records()
                .map(|rec| usize::from(rec.unwrap().variant_start().unwrap().unwrap()))
                .collect::<Vec<_>>()
        };
        // All 4 records (POS = start + 1), in order, across two non-empty shards.
        assert_eq!(read_records(&single), vec![1001, 2001, 3001, 4001]);
        assert_eq!(read_records(&jobs), read_records(&single));
    }

    #[test]
    fn jobs_export_vcf_record_count_matches_single() {
        // Gate the naive-VCF concat path (`bcftools concat -n` on bgzipped-VCF shards), which the
        // BCF tests don't cover: a 2-row-group store exported to VCF with jobs=2 (two non-empty
        // shards) must yield the same record count as a single-process VCF export — the concat must
        // neither drop nor duplicate records across shards.
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", a), (2000, 2001, b"A", a),
            (3000, 3001, b"A", a), (4000, 4001, b"A", a),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar_rg(dir.path(), &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2, 2);

        let single = out.path().join("single.vcf.gz");
        let jobs = out.path().join("jobs.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &single, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();
        run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &jobs, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            2,
            None,
        ).unwrap();

        use noodles::bgzf;
        use std::fs::File;
        let count = |p: &std::path::Path| -> usize {
            let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(p).unwrap()));
            let _ = reader.read_header().unwrap();
            let mut records = 0usize;
            for record in reader.records() {
                record.expect("VCF record parses");
                records += 1;
            }
            records
        };
        assert_eq!(count(&single), 4);
        assert_eq!(count(&jobs), count(&single));
        let mut csi = jobs.into_os_string();
        csi.push(".csi");
        assert!(std::path::PathBuf::from(csi).exists());
    }

    fn export_test_options<'a>(store: &'a StoreDir, format: ExportFormat, output: &'a Path) -> ExportOptions<'a> {
        ExportOptions {
            shard_output: false,
            store, format, contig: "chr22", output, fai: None,
            compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        }
    }

    fn bgzf_text(path: &Path) -> String {
        use std::io::Read as _;
        let mut text = String::new();
        noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        text
    }

    #[test]
    fn export_vcf_compact_keeps_the_vcf_site_columns_and_writes_only_gt() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", alts), (2000, 2001, b"A", alts)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        // 0/1 and ./. at the first site, 1/1 and ./1 at the second.
        write_genotypes_columnar_with_gts(
            dir.path(), &[1000, 2000], &[1001, 2001], 2, &[&[0x0100, 0xFFFF], &[0x0101, 0x01FF]],
        );
        let compact = out.path().join("compact.vcf.gz");
        let standard = out.path().join("standard.vcf.gz");
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::VcfCompact, &compact), None, None).unwrap();
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &standard), None, None).unwrap();
        let mut csi = compact.clone().into_os_string();
        csi.push(".csi");
        assert!(PathBuf::from(csi).exists(), "vcf-compact must be indexed like vcf");

        let compact_text = bgzf_text(&compact);
        let standard_text = bgzf_text(&standard);
        let header_lines = |text: &str| -> Vec<String> {
            text.lines().filter(|line| line.starts_with('#')).map(str::to_string).collect()
        };
        let standard_header_without_dropped_fields: Vec<String> = header_lines(&standard_text)
            .into_iter()
            .filter(|line| {
                !["##FORMAT=<ID=DP,", "##FORMAT=<ID=GQ,", "##FORMAT=<ID=RNC,"]
                    .iter()
                    .any(|prefix| line.starts_with(prefix))
            })
            .collect();
        assert_eq!(header_lines(&compact_text), standard_header_without_dropped_fields);

        let records = |text: &str| -> Vec<Vec<String>> {
            text.lines()
                .filter(|line| !line.starts_with('#'))
                .map(|line| line.split('\t').map(str::to_string).collect())
                .collect()
        };
        let compact_records = records(&compact_text);
        let standard_records = records(&standard_text);
        assert_eq!(compact_records.len(), 2);
        for (compact_record, standard_record) in compact_records.iter().zip(&standard_records) {
            assert_eq!(compact_record[..8], standard_record[..8], "CHROM..INFO must match --format vcf");
        }
        let sample_columns: Vec<&[String]> = compact_records.iter().map(|record| &record[8..]).collect();
        assert_eq!(sample_columns, [["GT", "0/1", "./."], ["GT", "1/1", "./1"]]);
    }

    #[test]
    fn export_vcf_compact_rejects_liftover_fields() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let output = out.path().join("compact.vcf.gz");
        let store = StoreDir::local(dir.path());
        let options = ExportOptions {
            liftover_fields: true,
            ..export_test_options(&store, ExportFormat::VcfCompact, &output)
        };
        let error = export(options, None, None).unwrap_err();
        assert!(error.to_string().contains("vcf-compact"), "unexpected error: {error}");
        assert!(!output.exists());
    }

    #[test]
    fn jobs_export_vcf_compact_matches_single() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let a: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", a), (2000, 2001, b"A", a),
            (3000, 3001, b"A", a), (4000, 4001, b"A", a),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar_rg(dir.path(), &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2, 2);

        let single = out.path().join("single.vcf.gz");
        let jobs = out.path().join("jobs.vcf.gz");
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::VcfCompact, &single), None, None).unwrap();
        run_jobs_export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::VcfCompact, &jobs), 2, None).unwrap();

        let records = |path: &Path| -> Vec<String> {
            bgzf_text(path).lines().filter(|line| !line.starts_with('#')).map(str::to_string).collect()
        };
        assert_eq!(records(&single).len(), 4);
        assert_eq!(records(&jobs), records(&single));
    }

    /// A store whose DP/GQ and RNC columns are wider than `gt_block_0`, which any decode that reads
    /// them rejects as a value_length mismatch.
    fn write_genotypes_with_undecodable_dp_gq_rnc(dir: &Path, starts: &[u64], ends: &[u64], num_samples: usize) {
        let batch = genotypes_columnar_batch(starts, ends, num_samples);
        let schema = batch.schema();
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let width = num_samples + 1;
        let mut fields: Vec<Field> = schema.fields().iter().map(|field| field.as_ref().clone()).collect();
        let mut columns = batch.columns().to_vec();
        for name in ["dp_gq_block_0", "rnc_block_0"] {
            let index = schema.index_of(name).unwrap();
            fields[index] = Field::new(name, DataType::FixedSizeList(Arc::clone(&item_field), width as i32), false);
            columns[index] = Arc::new(arrow::array::FixedSizeListArray::new(
                Arc::clone(&item_field),
                width as i32,
                Arc::new(UInt16Array::from(vec![0u16; starts.len() * width])),
                None,
            ));
        }
        let corrupted = RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap();
        write_parquet(dir, "genotypes_columnar.parquet", corrupted);
    }

    #[test]
    fn plink_and_pgen_exports_never_read_the_dp_gq_or_rnc_columns() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", alts), (2000, 2001, b"A", alts)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_with_undecodable_dp_gq_rnc(dir.path(), &[1000, 2000], &[1001, 2001], 2);

        // Without this the fixture could be harmless and the exports below would prove nothing.
        let standard = out.path().join("standard.vcf.gz");
        let error = export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &standard), None, None).unwrap_err();
        assert!(format!("{error:#}").contains("value_length mismatch"), "unexpected error: {error:#}");

        for format in [ExportFormat::Plink, ExportFormat::Pgen] {
            let output = out.path().join(format!("{format:?}"));
            export(export_test_options(&StoreDir::local(dir.path()), format, &output), None, None)
                .unwrap_or_else(|error| panic!("{format:?} read a DP/GQ or RNC column: {error:#}"));
        }
    }

    // ---- --liftover-fields combined with --shards/--regions/--jobs (Task 3) ----------

    /// Like `write_format_fields_sidecar` but with real (non-all-null) `pl`/`sb` columns in
    /// addition to `ad`, and row groups capped at `rg_rows` rows -- so the sidecar's row-group
    /// *boundaries* can be made to match `write_genotypes_columnar_rg`'s. The export read path's
    /// staleness guard (`decode.rs::open_format_sidecar`) requires
    /// `format_row_group_rows == geno_row_group_rows`, so a sharded/--jobs test needs both files
    /// built with identical row-group sizing over the same sites -- unlike every existing
    /// `write_format_fields_sidecar*` helper here and in decode.rs, which writes a single row
    /// group (degenerate for a TRUE multi-shard split).
    fn write_format_fields_sidecar_rg(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
        per_site_pl: &[Vec<Option<Vec<Option<i32>>>>],
        per_site_sb: &[Vec<Option<Vec<Option<i32>>>>],
        rg_rows: usize,
    ) {
        use arrow::array::Int32Builder;

        let schema = glnexus_genotyper::columnar_genotyper::sidecar_schema(
            // one block per <=1000 samples; these fixtures are single-block
            per_site_ad.first().map_or(0, |row| row.len()),
        );
        let ad_idx = schema.index_of("ad_block_0").unwrap();
        let sample_field = match schema.field(ad_idx).data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad column to be List, got {other:?}"),
        };
        let slot_field = match sample_field.data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad sample entry to be List, got {other:?}"),
        };

        let build_column = |per_site: &[Vec<Option<Vec<Option<i32>>>>]| {
            let mut builder =
                ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()))
                    .with_field(sample_field.clone());
            for site in per_site {
                let inner = builder.values();
                for sample in site {
                    match sample {
                        Some(slots) => {
                            for slot in slots {
                                match slot {
                                    Some(v) => inner.values().append_value(*v),
                                    None => inner.values().append_null(),
                                }
                            }
                            inner.append(true);
                        }
                        None => inner.append(false),
                    }
                }
                builder.append(true);
            }
            builder.finish()
        };

        let ad_array = build_column(per_site_ad);
        let pl_array = build_column(per_site_pl);
        let sb_array = build_column(per_site_sb);

        let batch = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(UInt64Array::from(starts.to_vec())),
                Arc::new(UInt64Array::from(ends.to_vec())),
                Arc::new(ad_array),
                Arc::new(pl_array),
                Arc::new(sb_array),
            ],
        )
        .unwrap();

        let props = WriterProperties::builder().set_max_row_group_row_count(Some(rg_rows)).build();
        let file = std::fs::File::create(dir.join("format_fields.parquet")).unwrap();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props)).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
    }

    /// A 2-site, 2-sample store with the SAME sites/AD data as `write_liftover_fixture`, plus real
    /// (non-all-null) `pl`/`sb` sidecar data, but with `genotypes_columnar.parquet` AND
    /// `format_fields.parquet` BOTH written one row per row group (2 row groups total) -- the
    /// smallest fixture where `--shards`/`--jobs` produce a TRUE 2-way split (row group 0 = site0,
    /// row group 1 = site1) combined with `--liftover-fields`, rather than the degenerate
    /// one-real-plus-one-empty shard the single-row-group fixtures give.
    fn write_liftover_multi_rg_fixture(dir: &std::path::Path) {
        let alts0: &[&[u8]] = &[b"T"];
        let alts1: &[&[u8]] = &[b"A"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts0),
            (2000u64, 2002u64, b"AC", alts1),
        ];
        write_sample_map(dir, &["S0", "S1"]);
        write_unified_sites(dir, sites);
        write_genotypes_columnar_rg(dir, &[1000u64, 2000u64], &[1001u64, 2002u64], 2, 1);
        write_format_fields_sidecar_rg(
            dir,
            &[1000u64, 2000u64],
            &[1001u64, 2002u64],
            &[
                vec![Some(vec![Some(7), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
            &[
                vec![Some(vec![Some(10), Some(20), Some(30)]), Some(vec![Some(0), Some(30), Some(60)])],
                vec![None, Some(vec![Some(5), Some(15), Some(25)])],
            ],
            &[
                vec![Some(vec![Some(5), Some(5), Some(2), Some(2)]), Some(vec![Some(3), Some(1), Some(4), Some(0)])],
                vec![None, Some(vec![Some(2), Some(2), Some(1), Some(1)])],
            ],
            1,
        );
    }

    #[test]
    fn shard_export_with_liftover_fields_concatenates_to_whole_file() {
        // Each row-group shard (`--shards`, driven by `shard_row_group_range`) exported with
        // `--liftover-fields` on, then concatenated, must equal the whole-file
        // `--liftover-fields` export -- proving `open_format_sidecar` mirrors the genotype
        // reader's row-group restriction under sharding, not just in the whole-file case already
        // covered by `export_vcf_emits_ad_from_liftover_sidecar_when_flag_on`.
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        write_liftover_multi_rg_fixture(dir.path());
        let total = decode::num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap();
        assert_eq!(total, 2, "fixture must be a TRUE 2-row-group split, not one real + one empty");

        // A sharded export requires --fai; use the same fai for whole-file and both shards so
        // ##contig lengths agree.
        let fai_path = dir.path().join("chr22.fa.fai");
        std::fs::write(&fai_path, "chr22\t2002\n").unwrap();

        let whole_vcf = out_dir.path().join("whole.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &whole_vcf, fai: Some(&fai_path),
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let range0 = shard_row_group_range(total, 2, 0);
        let range1 = shard_row_group_range(total, 2, 1);
        let shard0_vcf = out_dir.path().join("shard0.vcf.gz");
        let shard1_vcf = out_dir.path().join("shard1.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &shard0_vcf, fai: Some(&fai_path),
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            Some(range0),
            None,
        ).unwrap();
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &shard1_vcf, fai: Some(&fai_path),
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            Some(range1),
            None,
        ).unwrap();

        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;
        let data_lines = |p: &std::path::Path| -> Vec<String> {
            let mut text = String::new();
            bgzf::io::Reader::new(File::open(p).unwrap()).read_to_string(&mut text).unwrap();
            text.lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
        };

        let whole_lines = data_lines(&whole_vcf);
        let mut shard_lines = data_lines(&shard0_vcf);
        shard_lines.extend(data_lines(&shard1_vcf));

        assert_eq!(whole_lines.len(), 2, "expected 2 records in the whole-file export");
        assert_eq!(
            shard_lines, whole_lines,
            "shard0 + shard1 --liftover-fields VCF records must concatenate to the whole-file export"
        );

        // Pin concrete AD/SB/PL cells (FORMAT = GT:DP:AD:SB:GQ:PL:RNC) so this isn't just "both
        // decodes agree, possibly both wrong" -- values must match the fixture's real data.
        let cols0: Vec<&str> = whole_lines[0].split('\t').collect();
        assert_eq!(cols0[8], "GT:DP:AD:SB:GQ:PL:RNC");
        assert_eq!(cols0[9], "0/0:10:7,3:5,5,2,2:30:10,20,30:.,.", "site0 sample0 AD/SB/PL");
        assert_eq!(cols0[10], "0/0:10:.,2:3,1,4,0:30:0,30,60:.,.", "site0 sample1 per-slot-missing AD");

        let cols1: Vec<&str> = whole_lines[1].split('\t').collect();
        assert_eq!(cols1[9], "0/0:10:.:.,.,.,.:30:.:.,.", "site1 sample0 whole-missing AD/SB/PL");
        assert_eq!(cols1[10], "0/0:10:1,0:2,2,1,1:30:5,15,25:.,.", "site1 sample1 AD/SB/PL");
    }

    #[test]
    fn region_filtered_export_with_liftover_fields_emits_correct_values_for_in_region_site_only() {
        // A region-filtered (`--regions`) export with `--liftover-fields` on must emit the correct
        // AD/SB/PL for exactly the sites overlapping the region -- exercising `open_filtered` ->
        // `open_format_sidecar` with a real multi-row-group sidecar, not just the whole-file path.
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        write_liftover_multi_rg_fixture(dir.path());

        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;
        let data_lines = |p: &std::path::Path| -> Vec<String> {
            let mut text = String::new();
            bgzf::io::Reader::new(File::open(p).unwrap()).read_to_string(&mut text).unwrap();
            text.lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
        };

        // Region overlapping only site0 (POS 1001).
        let out_vcf0 = out_dir.path().join("region_site0.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf0, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:1001-1001"),
        ).unwrap();
        let lines0 = data_lines(&out_vcf0);
        assert_eq!(lines0.len(), 1, "region chr22:1001-1001 must select only site0");
        let cols0: Vec<&str> = lines0[0].split('\t').collect();
        assert_eq!(cols0[1], "1001", "region-filtered record must be site0 (POS 1001)");
        assert_eq!(cols0[8], "GT:DP:AD:SB:GQ:PL:RNC");
        assert_eq!(cols0[9], "0/0:10:7,3:5,5,2,2:30:10,20,30:.,.", "site0 sample0 AD/SB/PL survives region filtering");
        assert_eq!(cols0[10], "0/0:10:.,2:3,1,4,0:30:0,30,60:.,.", "site0 sample1 per-slot-missing AD survives region filtering");

        // Region overlapping only site1 (POS 2001-2002).
        let out_vcf1 = out_dir.path().join("region_site1.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf1, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2002"),
        ).unwrap();
        let lines1 = data_lines(&out_vcf1);
        assert_eq!(lines1.len(), 1, "region chr22:2001-2002 must select only site1");
        let cols1: Vec<&str> = lines1[0].split('\t').collect();
        assert_eq!(cols1[1], "2001", "region-filtered record must be site1 (POS 2001)");
        assert_eq!(cols1[9], "0/0:10:.:.,.,.,.:30:.:.,.", "site1 sample0 whole-missing AD/SB/PL survives region filtering");
        assert_eq!(cols1[10], "0/0:10:1,0:2,2,1,1:30:5,15,25:.,.", "site1 sample1 AD/SB/PL survives region filtering");
    }

    #[test]
    fn jobs_export_with_liftover_fields_record_identical_to_single_process() {
        // `--jobs` (parallel per-shard export + `bcftools concat`) with `--liftover-fields` on
        // must be record-identical, AD/SB/PL cells included, to a single-process
        // `--liftover-fields` export -- extends `jobs_export_vcf_record_count_matches_single`
        // (which only checked record count with liftover off) to the liftover-on + value-identity
        // case.
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_liftover_multi_rg_fixture(dir.path());
        assert_eq!(decode::num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap(), 2);

        let single = out.path().join("single.vcf.gz");
        let jobs = out.path().join("jobs.vcf.gz");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &single, fai: None,
                compression: Codec::None, liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();
        run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &jobs, fai: None,
                compression: Codec::None, liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            2,
            None,
        ).unwrap();

        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;
        let data_lines = |p: &std::path::Path| -> Vec<String> {
            let mut text = String::new();
            bgzf::io::Reader::new(File::open(p).unwrap()).read_to_string(&mut text).unwrap();
            text.lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
        };

        let single_lines = data_lines(&single);
        let jobs_lines = data_lines(&jobs);
        assert_eq!(single_lines.len(), 2);
        assert_eq!(
            jobs_lines, single_lines,
            "--jobs 2 --liftover-fields VCF output must be record-identical to a single-process --liftover-fields export"
        );

        // Spot-check AD/SB/PL survive the bcftools-concat --jobs path, not just GT/DP/GQ/RNC.
        let cols0: Vec<&str> = jobs_lines[0].split('\t').collect();
        assert_eq!(cols0[8], "GT:DP:AD:SB:GQ:PL:RNC");
        assert_eq!(cols0[9], "0/0:10:7,3:5,5,2,2:30:10,20,30:.,.");
        let cols1: Vec<&str> = jobs_lines[1].split('\t').collect();
        assert_eq!(cols1[10], "0/0:10:1,0:2,2,1,1:30:5,15,25:.,.");

        let mut csi = jobs.into_os_string();
        csi.push(".csi");
        assert!(std::path::PathBuf::from(csi).exists());
    }

    // ---- --samples-file end-to-end (Task 6) -------------------------------------------

    /// A 2-site store with `block_sizes` sample blocks, each sample's dp == its global index and
    /// GT alternating 0/0 (even global index) and 0/1 (odd) so AC/AN are hand-checkable.
    fn write_multiblock_store(dir: &std::path::Path, block_sizes: &[usize]) {
        write_multiblock_store_with(dir, block_sizes, &[1000, 2000], |_, global| global as u16);
    }

    /// [`write_multiblock_store`] with one A>T site at each 0-based start and `dp(site, global)`
    /// as each call's dp.
    pub(crate) fn write_multiblock_store_with(
        dir: &std::path::Path,
        block_sizes: &[usize],
        starts: &[u64],
        dp: impl Fn(usize, usize) -> u16,
    ) {
        let sites: Vec<(u64, &[u8])> = starts.iter().map(|&start| (start, &b"A"[..])).collect();
        write_multiblock_store_with_references(dir, block_sizes, &sites, dp);
    }

    /// [`write_multiblock_store_with`] with each site's REF given, so a site spans `[start, start + REF length)`.
    pub(crate) fn write_multiblock_store_with_references(
        dir: &std::path::Path,
        block_sizes: &[usize],
        sites: &[(u64, &[u8])],
        dp: impl Fn(usize, usize) -> u16,
    ) {
        let total: usize = block_sizes.iter().sum();
        let names: Vec<String> = (0..total).map(|index| format!("S{index}")).collect();
        let name_refs: Vec<&str> = names.iter().map(String::as_str).collect();
        write_sample_map(dir, &name_refs);
        let alts: &[&[u8]] = &[b"T"];
        let site_specs: Vec<SiteSpec> =
            sites.iter().map(|&(start, reference)| (start, start + reference.len() as u64, reference, alts)).collect();
        write_unified_sites(dir, &site_specs);
        let starts: Vec<u64> = sites.iter().map(|&(start, _)| start).collect();

        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let mut fields = vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ];
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(starts.clone())),
            Arc::new(UInt64Array::from(site_specs.iter().map(|&(_, end, _, _)| end).collect::<Vec<u64>>())),
        ];
        let mut global_base = 0usize;
        for (block, &size) in block_sizes.iter().enumerate() {
            for (prefix, kind) in [("gt_block_", 0u8), ("dp_gq_block_", 1), ("rnc_block_", 2)] {
                fields.push(Field::new(
                    format!("{prefix}{block}"),
                    DataType::FixedSizeList(Arc::clone(&item_field), size as i32),
                    false,
                ));
                let mut values: Vec<u16> = Vec::new();
                for site in 0..starts.len() {
                    for offset in 0..size {
                        let global = global_base + offset;
                        values.push(match kind {
                            0 => if global.is_multiple_of(2) { 0u16 } else { 1u16 << 8 },
                            1 => dp_gq_packed::pack(Some(dp(site, global)), Some(30)),
                            _ => rnc_packed::pack('.', '.'),
                        });
                    }
                }
                columns.push(Arc::new(arrow::array::FixedSizeListArray::new(
                    Arc::clone(&item_field),
                    size as i32,
                    Arc::new(UInt16Array::from(values)),
                    None,
                )));
            }
            global_base += size;
        }
        let batch = RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap();
        write_parquet(dir, "genotypes_columnar.parquet", batch);
    }

    fn write_samples_file(dir: &std::path::Path, name: &str, entries: &[&str]) -> std::path::PathBuf {
        let path = dir.join(name);
        std::fs::write(&path, format!("{}\n", entries.join("\n"))).unwrap();
        path
    }

    #[test]
    fn export_vcf_samples_file_include_subsets_header_and_records() {
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("subset.vcf.gz");
        write_multiblock_store(dir.path(), &[4, 4]);
        // S1 (block 0) and S7 (block 1), both odd => both GT 0/1. Chosen so EVERY recomputed
        // value differs from what write_unified_sites stored (an=2, ac=[1], af=[0.1]): the
        // subset gives AN=4, AC=2, AF = AC/AN = 0.5. With an even-index sample the
        // recomputed AC would coincidentally equal the stored 1 and the assertion would be vacuous.
        let samples = write_samples_file(dir.path(), "keep.txt", &["S1", "S7"]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let header_line = text.lines().find(|line| line.starts_with("#CHROM")).unwrap();
        let header_columns: Vec<&str> = header_line.split('\t').collect();
        assert_eq!(&header_columns[9..], &["S1", "S7"], "header carries only selected samples");

        let data_line = text.lines().find(|line| !line.starts_with('#')).unwrap();
        let columns: Vec<&str> = data_line.split('\t').collect();
        assert_eq!(columns.len(), 11, "8 fixed + FORMAT + 2 samples");
        assert!(columns[9].starts_with("0/1:1:"), "S1 GT and dp: {}", columns[9]);
        assert!(columns[10].starts_with("0/1:7:"), "S7 GT and dp: {}", columns[10]);
        // Every one of these differs from the stored full-cohort value, so all three discriminate.
        assert!(columns[7].contains("AN=4"), "INFO AN must be recomputed: {}", columns[7]);
        assert!(columns[7].contains("AC=2"), "INFO AC must be recomputed: {}", columns[7]);
        assert!(columns[7].contains("AF=0.5"), "INFO AF must be AC/AN: {}", columns[7]);
    }

    /// A FULL-cohort export recounts all three INFO fields off the calls it writes. The stored
    /// values here (an=2, ac=[1], af=[0.1]) stand in for the real store's broken provenances: AN
    /// scoped to samples with an observation record, and AC a discovery copy-number tally. The
    /// fixture's 8 samples are 4x `0/0` + 4x `0/1`, so the truth is AN=16, AC=4, AF=AC/AN=0.25 —
    /// all three differ from what is stored, so every assertion discriminates.
    #[test]
    fn full_export_recounts_an_ac_af_from_calls() {
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("full.vcf.gz");
        write_multiblock_store(dir.path(), &[4, 4]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let data_line = text.lines().find(|line| !line.starts_with('#')).unwrap();
        let info = data_line.split('\t').nth(7).unwrap();

        assert!(info.contains("AN=16"), "AN must count the emitted calls, not the store: {info}");
        assert!(info.contains("AC=4"), "AC must count ALT alleles in the emitted calls: {info}");
        assert!(info.contains("AF=0.25"), "AF must default to AC/AN over the calls: {info}");
    }

    /// The same export with `--glnexus-af`: AN/AC still recounted, AF back to the stored 0.1.
    /// Together with the test above this pins BOTH sides of the flag, so neither default can flip
    /// silently.
    #[test]
    fn full_export_with_glnexus_af_keeps_the_stored_estimate() {
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("cli_af.vcf.gz");
        write_multiblock_store(dir.path(), &[4, 4]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: true, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let data_line = text.lines().find(|line| !line.starts_with('#')).unwrap();
        let info = data_line.split('\t').nth(7).unwrap();

        assert!(info.contains("AN=16"), "AN is recounted regardless of the flag: {info}");
        assert!(info.contains("AC=4"), "AC is recounted regardless of the flag: {info}");
        assert!(info.contains("AF=0.1"), "--glnexus-af must emit the stored estimate: {info}");
    }

    #[test]
    fn glnexus_af_is_rejected_for_plink_and_pgen() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        write_multiblock_store(dir.path(), &[4, 4]);
        for format in [ExportFormat::Plink, ExportFormat::Pgen] {
            let out = out_dir.path().join("rejected");
            let err = export(
                ExportOptions {
                    shard_output: false,
                    store: &StoreDir::local(dir.path()), format, contig: "chr22", output: &out, fai: None,
                    compression: Codec::lz4(), liftover_fields: false, glnexus_af: true, samples_file: None,
                    variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
                },
                None,
                None,
            ).unwrap_err();
            assert!(
                err.to_string().contains("carry no INFO"),
                "expected an INFO-less-format rejection, got: {err}"
            );
        }
    }

    /// The invariant the reported chr21 record violated (`AN=4;AC=5`). Guards the ordering trap in
    /// `apply_emitted_allele_stats`: reading AC from the store while AN comes from the calls makes
    /// the two mutually unsatisfiable, and no single-field assertion catches that pairing.
    #[test]
    fn emitted_ac_never_exceeds_emitted_an() {
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"T".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![5], af: vec![3.09e-05], an: 6, monoallelic: false, qual: Some(182),
        };
        // Two called samples (one het, one hom-ref) and one fully-missing: AN=4, AC=1.
        let calls = vec![
            call_with_gt((Some(0), Some(1))),
            call_with_gt((Some(0), Some(0))),
            call_with_gt((None, None)),
        ];

        let out = apply_emitted_allele_stats(site, &calls, false);

        assert_eq!(out.an, 4);
        assert_eq!(out.ac, vec![1]);
        assert!(out.ac.iter().all(|&c| c <= out.an), "AC={:?} must not exceed AN={}", out.ac, out.an);
        assert_eq!(out.af, vec![0.25], "default AF is AC/AN over the emitted calls");
    }

    /// `--glnexus-af` keeps the store's discovery estimate while AN/AC are still recounted. The
    /// resulting record is INTENTIONALLY not self-consistent (AF != AC/AN): that is what makes it
    /// byte-comparable with C++ GLnexus output, which is the flag's only purpose.
    #[test]
    fn glnexus_af_carries_the_stored_estimate_while_an_ac_are_recounted() {
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"T".to_vec(), alt_alleles: vec![b"A".to_vec()],
            ac: vec![5], af: vec![3.09e-05], an: 6, monoallelic: false, qual: Some(182),
        };
        let calls = vec![call_with_gt((Some(0), Some(1))), call_with_gt((Some(1), Some(1)))];

        let out = apply_emitted_allele_stats(site, &calls, true);

        assert_eq!(out.an, 4, "AN is recounted even under --glnexus-af");
        assert_eq!(out.ac, vec![3], "AC is recounted even under --glnexus-af");
        assert_eq!(out.af, vec![3.09e-05], "AF is the stored discovery estimate, untouched");
        assert!(
            (out.af[0] - out.ac[0] as f64 / out.an as f64).abs() > 1e-6,
            "fixture must make AF and AC/AN differ, or this asserts nothing"
        );
    }

    /// The GDS counterpart of `full_export_recounts_an_ac_from_calls_and_preserves_stored_af`.
    /// GDS reaches INFO through its own writer (Pass 2 fills an `EmittedAlleleTally` that the
    /// streamed `info/{AC,AN}` leaves drain), so the BCF/VCF fix does not cover it and the
    /// existing subset test cannot either — that one passes on the old code path.
    ///
    /// Under `Codec::None` each info leaf is a raw little-endian i32/f32 array, and the fixture has
    /// 2 sites x 8 samples (4x `0/0`, 4x `0/1`): AN = 16 and AC = 4 per site, against the stored
    /// an=2 / ac=[1] that the old code emitted. AF must remain the stored 0.1 (0x3DCCCCCD), NOT the
    /// 0.25 a recount would give.
    #[test]
    fn export_gds_full_cohort_recounts_an_ac_and_preserves_stored_af() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_gds = out_dir.path().join("full.gds");
        write_multiblock_store(dir.path(), &[4, 4]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out_gds, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let bytes = std::fs::read(&out_gds).unwrap();
        assert!(
            bytes.windows(8).any(|window| window == [16, 0, 0, 0, 16, 0, 0, 0]),
            "GDS INFO/AN must count the emitted calls (expected 16 per site)"
        );
        assert!(
            bytes.windows(8).any(|window| window == [4, 0, 0, 0, 4, 0, 0, 0]),
            "GDS INFO/AC must count ALT alleles in the emitted calls (expected 4 per site)"
        );
        let af_bytes = 0.25f32.to_le_bytes();
        assert!(
            bytes.windows(8).any(|window| window[..4] == af_bytes && window[4..] == af_bytes),
            "GDS INFO/AF must default to AC/AN = 0.25"
        );
    }

    /// GDS honours --glnexus-af too: same AN/AC, but AF reverts to the stored 0.1. This also
    /// exercises the OTHER arm of the AF leaf, which is an eagerly-written `leaf` under the flag
    /// and a streamed producer without it.
    #[test]
    fn export_gds_with_glnexus_af_keeps_the_stored_estimate() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_gds = out_dir.path().join("cli_af.gds");
        write_multiblock_store(dir.path(), &[4, 4]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out_gds, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: true, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let bytes = std::fs::read(&out_gds).unwrap();
        assert!(
            bytes.windows(8).any(|window| window == [16, 0, 0, 0, 16, 0, 0, 0]),
            "AN is recounted regardless of the flag"
        );
        let af_bytes = 0.1f32.to_le_bytes();
        assert!(
            bytes.windows(8).any(|window| window[..4] == af_bytes && window[4..] == af_bytes),
            "--glnexus-af must emit the stored 0.1 estimate"
        );
    }

    #[test]
    fn export_gds_with_samples_file_writes_subset() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_gds = out_dir.path().join("subset.gds");
        write_multiblock_store(dir.path(), &[4, 4]);
        // S1, S3, S7: all odd => all GT 0/1, still spanning both blocks. 3 samples (not 2) so the
        // genotype `data` leaf's dims [layers, n_samples, 2] become [2,3,2] rather than [2,2,2] --
        // a 2-sample fixture's OWN dims array contains a [2,2] window, unrelated to AC/AN, that
        // would make the absence check below unsatisfiable regardless of correctness. Recomputed
        // AN = 6 per site vs the stored full-cohort AN of 2 (write_unified_sites): the AN leaf
        // discriminates. (Recomputed AC = 3 per site, also clear of the stale AN=2 value, unlike
        // the original S1/S7 fixture where AC coincidentally recomputed to 2.)
        let samples = write_samples_file(dir.path(), "keep.txt", &["S1", "S3", "S7"]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out_gds, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        assert!(out_gds.exists() && std::fs::metadata(&out_gds).unwrap().len() > 0);
        let bytes = std::fs::read(&out_gds).unwrap();

        // sample.id is a LEB128-length-prefixed raw-text leaf (corearray.rs:297,
        // seqarray.rs:142-143), so with Codec::None the exact 3-name payload is a byte substring.
        // Checking the payload rather than `text.contains("S1")` also rules out the all-8-samples
        // case, in which "S1" would still be present.
        assert!(
            bytes.windows(9).any(|window| {
                window == [0x02, b'S', b'1', 0x02, b'S', b'3', 0x02, b'S', b'7']
            }),
            "sample.id must be exactly the 3 selected names"
        );

        // THE assertion for Task 7's actual purpose. sample_names reaches write_gds from export()
        // (Task 6), so the name check above passes even if Pass 1 were left as SiteMetaIter and
        // AC/AN/AF were never recomputed. INFO/AN is a raw little-endian i32 array under
        // Codec::None (seqarray.rs:179-181); 2 sites => AN = [6, 6], never the stored [2, 2]. The
        // stored AN can only produce this exact 8-byte window by coincidence (as the 2-sample
        // fixture's genotype dims array did above), so this presence check is the sound guard.
        assert!(
            bytes.windows(8).any(|window| window == [6, 0, 0, 0, 6, 0, 0, 0]),
            "GDS INFO/AN must be recomputed for the subset (expected 6 per site)"
        );
    }

    #[test]
    fn export_gds_with_samples_file_and_regions_stays_in_lockstep() {
        // --format gds + --samples-file + --regions together is the ONLY path that reaches the
        // (Some(slice), Some(filter)) arm in gds_export.rs, where Pass 1 becomes a filtered
        // PairedReader while Pass 2 independently re-applies the same overlap predicate over its
        // own scan. If the two passes selected different sites, the writer's internal
        // `start + 1 == position` guard would fire mid-write. Reaching the end without erroring is
        // the actual assertion here: it proves the two passes stayed in lockstep.
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_gds = out_dir.path().join("region_subset.gds");
        write_multiblock_store(dir.path(), &[4, 4]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S1", "S3", "S7"]);

        // The store's two sites are at 0-based 1000 and 2000; chr22:2001-2001 (1-based) selects
        // exactly the second site.
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out_gds, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2001"),
        ).unwrap();

        assert!(out_gds.exists() && std::fs::metadata(&out_gds).unwrap().len() > 0);
    }

    #[test]
    fn export_vcf_samples_file_exclude_keeps_complement() {
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("exclude.vcf.gz");
        write_multiblock_store(dir.path(), &[4]);
        let samples = write_samples_file(dir.path(), "drop.txt", &["S0", "S2"]);

        // Leading '^' on the ARGUMENT means exclude (bcftools -S convention).
        let spec = format!("^{}", samples.to_str().unwrap());
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: Some(&spec),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let header_line = text.lines().find(|line| line.starts_with("#CHROM")).unwrap();
        let header_columns: Vec<&str> = header_line.split('\t').collect();
        assert_eq!(&header_columns[9..], &["S1", "S3"]);
        // Header names come from selected_names(); the data columns come from the independent
        // BlockProjection -> decode_calls_projected path, and Exclude derives its indices by
        // complement (a different code path from Include). Assert they agree: dp == global index.
        let columns: Vec<&str> = text
            .lines()
            .find(|line| !line.starts_with('#'))
            .unwrap()
            .split('\t')
            .collect();
        assert!(columns[9].starts_with("0/1:1:"), "S1 column: {}", columns[9]);
        assert!(columns[10].starts_with("0/1:3:"), "S3 column: {}", columns[10]);
    }

    #[test]
    fn export_samples_file_unknown_name_is_error() {
        let dir = tempfile::tempdir().unwrap();
        // Bind the TempDir: `tempfile::tempdir().unwrap().path().join(..)` drops the TempDir at
        // end-of-statement, deleting the directory, so a later `!out.exists()` would hold
        // vacuously no matter what export() did.
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("x.bcf");
        write_multiblock_store(dir.path(), &[4]);
        let samples = write_samples_file(dir.path(), "bad.txt", &["S1", "GHOST"]);
        let error = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap_err().to_string();
        assert!(error.contains("GHOST"), "unexpected: {error}");
        assert!(!out.exists(), "no output may be written once the guard fires");
    }

    #[test]
    fn export_samples_file_with_old_ad_only_sidecar_still_works() {
        // A pre-PL/pre-SB sidecar has no pl_block_*/sb_block_* columns at all. Under a selection
        // the projection REQUESTS them, which is only safe because ProjectionMask::columns
        // ignores unknown names. That safety is load-bearing — assert it rather than assume it.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("old_sidecar.vcf.gz");
        write_multiblock_store(dir.path(), &[2, 2]);
        write_multiblock_sidecar_ad_only(dir.path(), &[2, 2]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S3"]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let columns: Vec<&str> = text
            .lines()
            .find(|line| !line.starts_with('#'))
            .unwrap()
            .split('\t')
            .collect();
        // AD survives from the old sidecar; PL/SB render missing because the columns don't exist.
        assert_eq!(columns[9], "0/1:3:3,4:.,.,.,.:30:.:.,.", "old AD-only sidecar under a selection");
    }

    /// Like `write_multiblock_sidecar_for_store` but writes ONLY `ad_block_*` columns — the shape
    /// of a sidecar produced before the PL (Stage 2b) and SB (Stage 2c) columns existed.
    fn write_multiblock_sidecar_ad_only(dir: &std::path::Path, block_sizes: &[usize]) {
        use arrow::array::Int32Builder;
        let mut fields = vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ];
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(vec![1000u64, 2000u64])),
            Arc::new(UInt64Array::from(vec![1001u64, 2001u64])),
        ];
        let slot_field = Arc::new(Field::new("item", DataType::Int32, true));
        let sample_field = Arc::new(Field::new(
            "item",
            DataType::List(Arc::clone(&slot_field)),
            true,
        ));
        let mut global_base = 0usize;
        for (block, &size) in block_sizes.iter().enumerate() {
            fields.push(Field::new(
                format!("ad_block_{block}"),
                DataType::List(Arc::clone(&sample_field)),
                false,
            ));
            let mut builder = ListBuilder::new(
                ListBuilder::new(Int32Builder::new()).with_field(Arc::clone(&slot_field)),
            )
            .with_field(Arc::clone(&sample_field));
            for _ in 0..2 {
                let inner = builder.values();
                for offset in 0..size {
                    let global = (global_base + offset) as i32;
                    inner.values().append_value(global);
                    inner.values().append_value(global + 1);
                    inner.append(true);
                }
                builder.append(true);
            }
            columns.push(Arc::new(builder.finish()));
            global_base += size;
        }
        write_parquet(
            dir,
            "format_fields.parquet",
            RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap(),
        );
    }

    #[test]
    fn export_samples_file_combines_with_regions() {
        use noodles::bcf;
        use std::fs::File;
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("both.bcf");
        write_multiblock_store(dir.path(), &[4, 4]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S5"]);

        // Region selects only the second site (POS 2001); selection only S5.
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2001"),
        ).unwrap();

        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let header = reader.read_header().unwrap();
        assert_eq!(header.sample_names().len(), 1);
        let records: Vec<_> = reader.records().collect::<std::result::Result<_, _>>().unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(usize::from(records[0].variant_start().unwrap().unwrap()), 2001);
    }

    #[test]
    fn export_samples_file_with_regions_and_liftover_threads_projection_through_open_filtered() {
        // --samples-file + --regions + --liftover-fields together exercise
        // open_filtered -> open_format_sidecar, a SEPARATE projection call site from open_range.
        // Omitting apply_block_projection there is silent (correct output, all blocks read), so
        // assert the decoded sidecar VALUES for a sample outside block 0.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("region_liftover.vcf.gz");
        write_multiblock_store(dir.path(), &[2, 2]);
        write_multiblock_sidecar_for_store(dir.path(), &[2, 2]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S3"]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2001"),
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let data_lines: Vec<&str> = text.lines().filter(|line| !line.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 1, "region selects one site");
        let columns: Vec<&str> = data_lines[0].split('\t').collect();
        assert_eq!(columns[9], "0/1:3:3,4:3,4:30:3,4:.,.", "sidecar must survive the region path");
    }

    #[test]
    fn jobs_export_applies_samples_file_to_every_shard() {
        // The interactions contract: sample selection is orthogonal to row-group sharding, so a
        // --jobs run must apply the SAME selection in every shard and concat to one subset export.
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("jobs_subset.bcf");
        write_multiblock_store(dir.path(), &[4, 4]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S1", "S6"]);

        run_jobs_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            2,
            None,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let header = reader.read_header().unwrap();
        assert_eq!(
            header.sample_names().iter().cloned().collect::<Vec<_>>(),
            vec!["S1".to_string(), "S6".to_string()],
            "every shard must carry the same selected sample set"
        );
        assert_eq!(reader.records().count(), 2, "both sites survive the concat");
    }

    #[test]
    fn export_liftover_with_selection_skipping_block_zero_still_emits_pl() {
        // Regression for the sidecar_has_field block-0 trap: selecting only samples in block 1
        // projects `pl_block_0`/`sb_block_0` away; a hardcoded `_block_0` probe would report the
        // fields absent and SILENTLY drop PL/SB from the output.
        use noodles::bgzf;
        use std::fs::File;
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_vcf = out_dir.path().join("pl.vcf.gz");
        write_multiblock_store(dir.path(), &[2, 2]);
        write_multiblock_sidecar_for_store(dir.path(), &[2, 2]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S3"]);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Vcf, contig: "chr22", output: &out_vcf, fai: None,
                compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let mut text = String::new();
        bgzf::io::Reader::new(File::open(&out_vcf).unwrap()).read_to_string(&mut text).unwrap();
        let data_line = text.lines().find(|line| !line.starts_with('#')).unwrap();
        let columns: Vec<&str> = data_line.split('\t').collect();

        // Assert the VALUES, not the field names. The FORMAT key list and the ##FORMAT header
        // lines are driven purely by `emit_liftover` (writer.rs:61-66 and 131-142) and are
        // byte-identical whether or not the sidecar was found — under the block-0 bug `pl_row`
        // is None, every sample's PL is absent, and widen_all_missing_int_array_column renders a
        // width-1 `.` while FORMAT still reads GT:DP:AD:SB:GQ:PL:RNC. Asserting on field
        // presence would pass with the bug intact.
        //
        // write_multiblock_sidecar_for_store writes [global, global+1] for ad/pl/sb, so S3
        // (dp == 3, odd => GT 0/1, gq 30) must render AD/SB/PL all as `3,4`.
        assert_eq!(
            columns[9], "0/1:3:3,4:3,4:30:3,4:.,.",
            "PL/SB must survive a selection that projects pl_block_0/sb_block_0 away; under the \
             hardcoded-_block_0 probe this is 0/1:3:3,4:.,.,.,.:30:.:.,."
        );
    }

    /// A `format_fields.parquet` matching `write_multiblock_store`'s 2 sites and block layout,
    /// with real (non-null) `ad`/`pl`/`sb` in EVERY block.
    fn write_multiblock_sidecar_for_store(dir: &std::path::Path, block_sizes: &[usize]) {
        use arrow::array::Int32Builder;
        let total: usize = block_sizes.iter().sum();
        let schema = glnexus_genotyper::columnar_genotyper::sidecar_schema_with_block_size(
            total,
            block_sizes[0],
        );
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(vec![1000u64, 2000u64])),
            Arc::new(UInt64Array::from(vec![1001u64, 2001u64])),
        ];
        let mut global_base = 0usize;
        for (block, &size) in block_sizes.iter().enumerate() {
            for field in ["ad", "pl", "sb"] {
                let column_index = schema.index_of(&format!("{field}_block_{block}")).unwrap();
                let sample_field = match schema.field(column_index).data_type() {
                    DataType::List(inner) => inner.clone(),
                    other => panic!("expected List, got {other:?}"),
                };
                let slot_field = match sample_field.data_type() {
                    DataType::List(inner) => inner.clone(),
                    other => panic!("expected inner List, got {other:?}"),
                };
                let mut builder =
                    ListBuilder::new(ListBuilder::new(Int32Builder::new()).with_field(slot_field))
                        .with_field(sample_field);
                for _ in 0..2 {
                    let inner = builder.values();
                    for offset in 0..size {
                        let global = (global_base + offset) as i32;
                        inner.values().append_value(global);
                        inner.values().append_value(global + 1);
                        inner.append(true);
                    }
                    builder.append(true);
                }
                columns.push(Arc::new(builder.finish()));
            }
            global_base += size;
        }
        write_parquet(dir, "format_fields.parquet", RecordBatch::try_new(schema, columns).unwrap());
    }

    // ---- run_regions_file_export tests -----------------------------------------------

    #[test]
    fn regions_file_export_yields_union_of_regions_in_order() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("regions.bcf");

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", alts), (2000, 2001, b"A", alts),
            (3000, 3001, b"A", alts), (4000, 4001, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2);

        // Two disjoint regions selecting POS 1001 and POS 4001, skipping the middle two.
        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-1001\nchr22:4001-4001\n").unwrap();

        run_regions_file_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            &regions,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let _ = reader.read_header().unwrap();
        let positions: Vec<usize> = reader
            .records()
            .map(|record| usize::from(record.unwrap().variant_start().unwrap().unwrap()))
            .collect();
        assert_eq!(positions, vec![1001, 4001], "only the two regions' sites, in genome order");

        let mut csi = out_bcf.clone().into_os_string();
        csi.push(".csi");
        assert!(std::path::PathBuf::from(csi).exists(), ".csi sidecar missing");
    }

    #[test]
    fn regions_file_export_emits_a_spanning_site_only_once() {
        // THE claim-rule regression test. A site with 0-based start=1500, end=5000 overlaps BOTH
        // chr22:1001-2000 and chr22:4001-6000 even though those regions are disjoint and sorted,
        // because export uses OVERLAP semantics. Without claim_after_1based the concat emits it
        // twice — and out of coordinate order relative to region 2's other sites.
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("spanning.bcf");

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1500, 5000, b"A", alts), // spans the gap between BOTH regions
            (4500, 4501, b"A", alts), // interior to region 2 only
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1500, 4500], &[5000, 4501], 2);

        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-2000\nchr22:4001-6000\n").unwrap();

        run_regions_file_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            &regions,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let _ = reader.read_header().unwrap();
        let positions: Vec<usize> = reader
            .records()
            .map(|record| usize::from(record.unwrap().variant_start().unwrap().unwrap()))
            .collect();
        assert_eq!(
            positions,
            vec![1501, 4501],
            "the spanning site must be emitted ONCE (claimed by the first region it overlaps), \
             and the result must stay coordinate-sorted"
        );
    }

    #[test]
    fn regions_file_export_tolerates_a_region_matching_nothing() {
        // A region with zero overlapping sites yields a header-only BCF; `bcftools concat -n`
        // must accept it. Plausible real input (a target interval with no variants).
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("gap.bcf");
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", alts), (9000, 9001, b"A", alts)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000, 9000], &[1001, 9001], 2);

        let regions = dir.path().join("regions.txt");
        // Middle region matches nothing.
        std::fs::write(&regions, "chr22:1001-1001\nchr22:5000-5100\nchr22:9001-9001\n").unwrap();

        run_regions_file_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            &regions,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let _ = reader.read_header().unwrap();
        assert_eq!(reader.records().count(), 2);
    }

    #[test]
    fn regions_file_export_gds_is_error() {
        let dir = tempfile::tempdir().unwrap();
        // Bind the TempDir — an unbound temporary is dropped at end-of-statement.
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("x.gds");
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", alts)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000], &[1001], 1);
        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-1001\n").unwrap();

        let error = run_regions_file_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Gds, contig: "chr22", output: &out, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            &regions,
        ).unwrap_err().to_string();
        assert!(error.to_lowercase().contains("gds"), "unexpected: {error}");
    }

    #[test]
    fn regions_file_export_combines_with_samples_file() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out_bcf = out_dir.path().join("both.bcf");
        write_multiblock_store(dir.path(), &[4, 4]);
        let samples = write_samples_file(dir.path(), "keep.txt", &["S5"]);
        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-1001\nchr22:2001-2001\n").unwrap();

        run_regions_file_export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Bcf, contig: "chr22", output: &out_bcf, fai: None,
                compression: Codec::None, liftover_fields: false, glnexus_af: false, samples_file: Some(samples.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            &regions,
        ).unwrap();

        use noodles::bcf;
        use std::fs::File;
        let mut reader = bcf::io::Reader::new(File::open(&out_bcf).unwrap());
        let header = reader.read_header().unwrap();
        assert_eq!(header.sample_names().len(), 1, "sample selection applies to every region");
        let count = reader.records().count();
        assert_eq!(count, 2);
    }

    // ---- --format plink end-to-end (Task 4) -------------------------------------------

    #[test]
    fn export_plink_writes_fileset() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("plinkout.bed");

        let alts0: &[&[u8]] = &[b"T"];
        let alts1: &[&[u8]] = &[b"A"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts0),
            (2000u64, 2002u64, b"AC", alts1),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64], &[1001u64, 2002u64], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22", output: &out,
                fai: None, compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let prefix = out_dir.path().join("plinkout");
        let bed = std::fs::read(prefix.with_extension("bed")).unwrap();
        // 2 samples -> 1 byte per row, 2 biallelic sites -> 2 rows.
        assert_eq!(bed.len(), 3 + 2);
        assert_eq!(&bed[0..3], &[0x6c, 0x1b, 0x01]);
        // The fixture packs gt = 0 (gt_packed::HOM_REF) for every sample, so both rows are two
        // hom-A2 codes plus zero padding. Without this a stubbed bed_code would pass.
        assert_eq!(bed[3], 0b0000_1111);
        assert_eq!(bed[4], 0b0000_1111);

        let fam = std::fs::read_to_string(prefix.with_extension("fam")).unwrap();
        assert_eq!(fam, "0\tS0\t0\t0\t0\t-9\n0\tS1\t0\t0\t0\t-9\n");

        let bim = std::fs::read_to_string(prefix.with_extension("bim")).unwrap();
        assert_eq!(bim, "chr22\tchr22:1001:A:T\t0\t1001\tT\tA\n\
                         chr22\tchr22:2001:AC:A\t0\t2001\tA\tAC\n");
    }

    #[test]
    fn export_plink_honors_samples_file() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let keep = out_dir.path().join("keep.txt");
        // Deliberately out of store order: the .fam must come out in STORE order.
        std::fs::write(&keep, "S2\nS0\n").unwrap();
        let out = out_dir.path().join("sel.bed");

        let alts0: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000u64, 1001u64, b"A", alts0)];
        write_sample_map(dir.path(), &["S0", "S1", "S2", "S3", "S4"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64], &[1001u64], 5);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22", output: &out,
                fai: None, compression: Codec::lz4(), liftover_fields: false, glnexus_af: false,
                samples_file: Some(keep.to_str().unwrap()),
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap();

        let prefix = out_dir.path().join("sel");
        let fam = std::fs::read_to_string(prefix.with_extension("fam")).unwrap();
        assert_eq!(fam, "0\tS0\t0\t0\t0\t-9\n0\tS2\t0\t0\t0\t-9\n");
        let bed = std::fs::read(prefix.with_extension("bed")).unwrap();
        // ceil(2/4) = 1 byte, NOT the full cohort's ceil(5/4) = 2.
        assert_eq!(bed.len(), 3 + 1);
    }

    #[test]
    fn export_plink_honors_single_region() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("reg.bed");

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts),
            (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64, 3000u64],
                                 &[1001u64, 2001u64, 3001u64], 2);

        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22", output: &out,
                fai: None, compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            Some("chr22:2001-2001"),
        ).unwrap();

        let bim = std::fs::read_to_string(out_dir.path().join("reg.bim")).unwrap();
        assert_eq!(bim, "chr22\tchr22:2001:A:T\t0\t2001\tT\tA\n");
        assert_eq!(std::fs::read(out_dir.path().join("reg.bed")).unwrap().len(), 3 + 1);
    }

    #[test]
    fn export_plink_rejects_liftover_fields() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("x.bed");
        let alts0: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000u64, 1001u64, b"A", alts0)];
        write_sample_map(dir.path(), &["S0"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64], &[1001u64], 1);

        let error = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22", output: &out,
                fai: None, compression: Codec::lz4(), liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None,
            None,
        ).unwrap_err();
        assert!(error.to_string().contains("liftover"), "got: {error}");
    }

    #[test]
    fn plink_shard_does_not_require_fai() {
        // Unlike BCF/VCF, .bed has no contig-length header, so shards cannot disagree about one.
        assert!(require_fai_for_shard(None, Some((0, 4)), ExportFormat::Plink).is_ok());
        assert!(require_fai_for_shard(None, Some((0, 4)), ExportFormat::Bcf).is_err());
    }

    #[test]
    fn export_plink_shard_range_without_fai_runs() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let out = out_dir.path().join("shard0.bed");

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts), (4000u64, 4001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar_rg(dir.path(), &[1000u64, 2000u64, 3000u64, 4000u64],
                                    &[1001u64, 2001u64, 3001u64, 4001u64], 2, 2);

        // No --fai, unlike BCF/VCF where this is an error.
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22", output: &out,
                fai: None, compression: Codec::lz4(), liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            Some((0, 1)),
            None,
        ).unwrap();

        let bim = std::fs::read_to_string(out_dir.path().join("shard0.bim")).unwrap();
        assert_eq!(bim.lines().count(), 2, "first row group holds 2 sites");
    }

    #[test]
    fn jobs_export_plink_matches_single() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts), (4000u64, 4001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        // rg_rows = 2 forces two real row groups, so --jobs 2 splits into two non-empty shards.
        write_genotypes_columnar_rg(dir.path(), &[1000u64, 2000u64, 3000u64, 4000u64],
                                    &[1001u64, 2001u64, 3001u64, 4001u64], 2, 2);
        assert_eq!(decode::num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap(), 2);

        let single = out_dir.path().join("single.bed");
        let jobs = out_dir.path().join("jobs.bed");
        let base = ExportOptions {
            shard_output: false,
            store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22",
            output: &single, fai: None, compression: Codec::lz4(),
            liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };
        export(base, None, None).unwrap();
        run_jobs_export(ExportOptions { output: &jobs, ..base }, 2, None).unwrap();

        for extension in ["bed", "bim", "fam"] {
            assert_eq!(
                std::fs::read(out_dir.path().join(format!("single.{extension}"))).unwrap(),
                std::fs::read(out_dir.path().join(format!("jobs.{extension}"))).unwrap(),
                "{extension} must be byte-identical between single-process and --jobs 2",
            );
        }
    }

    #[test]
    fn regions_file_export_plink_matches_single() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts), (4000u64, 4001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64, 3000u64, 4000u64],
                                 &[1001u64, 2001u64, 3001u64, 4001u64], 2);

        // Two regions whose union is the WHOLE site span (positions 1001,2001,3001,4001), so a
        // whole-store single-process export is a valid oracle for the concatenated result, exactly
        // as jobs_export_plink_matches_single reuses one for --jobs.
        let regions_file = dir.path().join("regions.txt");
        std::fs::write(&regions_file, "chr22:1001-2001\nchr22:3001-4001\n").unwrap();

        let base = ExportOptions {
            shard_output: false,
            store: &StoreDir::local(dir.path()), format: ExportFormat::Plink, contig: "chr22",
            output: Path::new("unused"), fai: None, compression: Codec::lz4(),
            liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };

        // Guard against a degenerate split: without this, a bug that emits site 1001/2001 twice
        // (or drops region 2 entirely) could still pass the byte-identity check below if it
        // happened to reconstruct the same bytes by accident. Exporting each region alone through
        // the real region-filter path and requiring a nonzero .bim proves both regions genuinely
        // contribute sites, mirroring how the --jobs test asserts num_genotype_row_groups == 2
        // before trusting its own byte-identity result.
        let precheck_dir = tempfile::tempdir().unwrap();
        for (index, region) in ["chr22:1001-2001", "chr22:3001-4001"].iter().enumerate() {
            let region_out = precheck_dir.path().join(format!("r{index}.bed"));
            export(ExportOptions { output: &region_out, ..base }, None, Some(region)).unwrap();
            let bim = std::fs::read_to_string(precheck_dir.path().join(format!("r{index}.bim"))).unwrap();
            assert!(bim.lines().count() > 0, "region {region} must contribute at least one site");
        }

        let single = out_dir.path().join("single.bed");
        let regions_out = out_dir.path().join("regions.bed");
        export(ExportOptions { output: &single, ..base }, None, None).unwrap();
        run_regions_file_export(ExportOptions { output: &regions_out, ..base }, &regions_file).unwrap();

        for extension in ["bed", "bim", "fam"] {
            assert_eq!(
                std::fs::read(out_dir.path().join(format!("single.{extension}"))).unwrap(),
                std::fs::read(out_dir.path().join(format!("regions.{extension}"))).unwrap(),
                "{extension} must be byte-identical between single-process and --regions-file",
            );
        }
    }

    // ---- --format pgen end-to-end ------------------------------------------------------

    #[test]
    fn export_pgen_writes_fileset() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64], &[1001u64, 2001u64], 2);

        let output = out_dir.path().join("out.pgen");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Pgen, contig: "chr22",
                output: &output, fai: None, compression: Codec::lz4(),
                liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None, None,
        ).unwrap();
        for extension in ["pgen", "pvar", "psam"] {
            let path = out_dir.path().join(format!("out.{extension}"));
            assert!(path.exists(), "{extension} missing");
            assert!(std::fs::metadata(&path).unwrap().len() > 0, "{extension} empty");
        }
    }

    #[test]
    fn export_pgen_rejects_liftover_fields() {
        let dir = tempfile::tempdir().unwrap();
        write_sample_map(dir.path(), &["S0"]);
        let output = dir.path().join("out.pgen");
        let result = export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Pgen, contig: "chr22",
                output: &output, fai: None, compression: Codec::lz4(),
                liftover_fields: true, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None, None,
        );
        assert!(result.is_err());
    }

    #[test]
    fn pgen_shard_does_not_require_fai() {
        assert!(require_fai_for_shard(None, Some((0, 1)), ExportFormat::Pgen).is_ok());
    }

    // The reason .pgen exists: calls .bed must drop survive here.
    #[test]
    fn export_pgen_preserves_multiallelic_genotypes() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T", b"G"];
        let sites: &[SiteSpec] = &[(1000u64, 1001u64, b"A", alts)];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar_with_gts(dir.path(), &[1000u64], &[1001u64], 2, &[&[0x0201u16, 0x0202u16]]);
        let output = out_dir.path().join("out.pgen");
        export(
            ExportOptions {
                shard_output: false,
                store: &StoreDir::local(dir.path()), format: ExportFormat::Pgen, contig: "chr22",
                output: &output, fai: None, compression: Codec::lz4(),
                liftover_fields: false, glnexus_af: false, samples_file: None,
                variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
            },
            None, None,
        ).unwrap();
        let pvar = std::fs::read_to_string(out_dir.path().join("out.pvar")).unwrap();
        let rows: Vec<&str> = pvar.lines().filter(|line| !line.starts_with('#')).collect();
        assert_eq!(rows.len(), 1, "a 2-ALT site is ONE .pvar row, unlike .bim's two");
        assert!(rows[0].ends_with("\tA\tT,G"));
        let pgen = std::fs::read(out_dir.path().join("out.pgen")).unwrap();
        let vrtype_byte = pgen[12 + 8];
        assert_eq!(vrtype_byte & 0b1000, 0b1000, "multiallelic bit 3 must be set");
        // Asserting bit 3 alone would pass with a completely wrong patch track -- exactly the
        // defect class this feature exists to prevent. Decode the genotypes back.
        let genotypes = pgen_encoder::decode_pgen_genotypes_for_test(&out_dir.path().join("out.pgen"), 2).unwrap();
        assert_eq!(genotypes.len(), 1);
        assert_eq!(
            genotypes[0],
            vec![(Some(1), Some(2)), (Some(2), Some(2))],
            "1/2 and 2/2 must survive -- these are precisely the calls --format plink drops",
        );
    }

    #[test]
    fn jobs_export_pgen_matches_single() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts), (4000u64, 4001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar_rg(dir.path(), &[1000u64, 2000u64, 3000u64, 4000u64],
                                    &[1001u64, 2001u64, 3001u64, 4001u64], 2, 2);
        // Rule 2 (restart at row-group boundaries) only fires with more than one row group;
        // without this assertion the byte-identity check below could pass vacuously.
        assert!(decode::num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap() > 1);

        let base = ExportOptions {
            shard_output: false,
            store: &StoreDir::local(dir.path()), format: ExportFormat::Pgen, contig: "chr22",
            output: Path::new("unused"), fai: None, compression: Codec::lz4(),
            liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };
        let single = out_dir.path().join("single.pgen");
        let jobs = out_dir.path().join("jobs.pgen");
        export(ExportOptions { output: &single, ..base }, None, None).unwrap();
        run_jobs_export(ExportOptions { output: &jobs, ..base }, 2, None).unwrap();
        for extension in ["pgen", "pvar", "psam"] {
            assert_eq!(
                std::fs::read(out_dir.path().join(format!("single.{extension}"))).unwrap(),
                std::fs::read(out_dir.path().join(format!("jobs.{extension}"))).unwrap(),
                "{extension} must be byte-identical between single-process and --jobs",
            );
        }
    }

    #[test]
    fn concat_pgen_rejects_disagreeing_psam() {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("a");
        let second = dir.path().join("b");
        for (prefix, sample) in [(&first, "S0"), (&second, "S9")] {
            std::fs::write(pgen_encoder::fileset_path_for_test(prefix, "psam"),
                           format!("#FID\tIID\tSEX\n0\t{sample}\tNA\n")).unwrap();
        }
        let result = pgen_encoder::concat_pgen_shards(&[first, second], &dir.path().join("out"));
        assert!(result.is_err(), "shards exported with different sample sets must not concatenate");
    }

    #[test]
    fn concat_pgen_failure_leaves_prior_output_intact() {
        let dir = tempfile::tempdir().unwrap();
        let out_prefix = dir.path().join("out");
        std::fs::write(pgen_encoder::fileset_path_for_test(&out_prefix, "pgen"), b"PRIOR").unwrap();
        // No shards at all fails during validation, before any output is created.
        let result = pgen_encoder::concat_pgen_shards(&[], &out_prefix);
        assert!(result.is_err());
        assert_eq!(
            std::fs::read(pgen_encoder::fileset_path_for_test(&out_prefix, "pgen")).unwrap(),
            b"PRIOR",
            "a pre-existing good fileset must survive a failure that created nothing",
        );
    }

    #[test]
    fn regions_file_export_pgen_matches_single() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = tempfile::tempdir().unwrap();

        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000u64, 1001u64, b"A", alts), (2000u64, 2001u64, b"A", alts),
            (3000u64, 3001u64, b"A", alts), (4000u64, 4001u64, b"A", alts),
        ];
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), sites);
        write_genotypes_columnar(dir.path(), &[1000u64, 2000u64, 3000u64, 4000u64],
                                 &[1001u64, 2001u64, 3001u64, 4001u64], 2);

        // Two regions whose union is the WHOLE site span, so a whole-store single-process export
        // is a valid oracle for the concatenated result, exactly as jobs_export_pgen_matches_single
        // reuses one for --jobs.
        let regions_file = dir.path().join("regions.txt");
        std::fs::write(&regions_file, "chr22:1001-2001\nchr22:3001-4001\n").unwrap();

        let base = ExportOptions {
            shard_output: false,
            store: &StoreDir::local(dir.path()), format: ExportFormat::Pgen, contig: "chr22",
            output: Path::new("unused"), fai: None, compression: Codec::lz4(),
            liftover_fields: false, glnexus_af: false, samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };

        // Guard against a degenerate split, mirroring regions_file_export_plink_matches_single:
        // proves both regions genuinely contribute sites before trusting byte-identity below.
        let precheck_dir = tempfile::tempdir().unwrap();
        for (index, region) in ["chr22:1001-2001", "chr22:3001-4001"].iter().enumerate() {
            let region_out = precheck_dir.path().join(format!("r{index}.pgen"));
            export(ExportOptions { output: &region_out, ..base }, None, Some(region)).unwrap();
            let pvar = std::fs::read_to_string(precheck_dir.path().join(format!("r{index}.pvar"))).unwrap();
            assert!(
                pvar.lines().filter(|line| !line.starts_with('#')).count() > 0,
                "region {region} must contribute at least one site",
            );
        }

        let single = out_dir.path().join("single.pgen");
        let regions_out = out_dir.path().join("regions.pgen");
        export(ExportOptions { output: &single, ..base }, None, None).unwrap();
        run_regions_file_export(ExportOptions { output: &regions_out, ..base }, &regions_file).unwrap();

        // .pvar and .psam are byte-compared: neither depends on where a region split falls.
        for extension in ["pvar", "psam"] {
            assert_eq!(
                std::fs::read(out_dir.path().join(format!("single.{extension}"))).unwrap(),
                std::fs::read(out_dir.path().join(format!("regions.{extension}"))).unwrap(),
                "{extension} must be byte-identical between single-process and --regions-file",
            );
        }
        // .pgen is NOT byte-compared: a region boundary forces an LD restart (reference reset)
        // that a whole-store single-process export has no reason to reproduce at the same variant,
        // so the encoded bytes legitimately differ. Compare full decoded allele PAIRS instead of
        // categories -- 1/2 and 2/2 are both category 2, so a category-only comparison would be
        // blind to exactly the multiallelic divergence this format exists to preserve.
        let single_genotypes = pgen_encoder::decode_pgen_genotypes_for_test(&single, 2).unwrap();
        let regions_genotypes = pgen_encoder::decode_pgen_genotypes_for_test(&regions_out, 2).unwrap();
        assert_eq!(single_genotypes, regions_genotypes, "genotypes must match even though bytes need not");
    }

    #[test]
    fn region_shards_reassemble_into_the_unsharded_region_export() {
        // A region export split N ways must emit exactly the records the unsharded region export
        // emits, in the same order: row groups partition records, so no record may be dropped or
        // duplicated at a shard boundary.
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let alt: &[&[u8]] = &[b"T"];
        let starts: Vec<u64> = (0..8).map(|i| 1000 + i * 1000).collect();
        let ends: Vec<u64> = starts.iter().map(|start| start + 1).collect();
        let sites: Vec<SiteSpec> =
            starts.iter().zip(&ends).map(|(start, end)| (*start, *end, &b"A"[..], alt)).collect();
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), &sites);
        // rg_rows 2 over 8 sites -> 4 row groups, so a 3-way region shard has a span to divide.
        write_genotypes_columnar_rg(dir.path(), &starts, &ends, 2, 2);

        // Admits 0-based starts 2000..7000 -> 6 sites at POS 2001,3001,4001,5001,6001,7001.
        let region = "chr19:2001-7001";
        let whole_path = out.path().join("whole.bcf");
        let base = ExportOptions {
            shard_output: false,
            store: &StoreDir::local(dir.path()),
            format: ExportFormat::Bcf,
            contig: "chr19",
            output: &whole_path,
            fai: None,
            compression: Codec::None,
            liftover_fields: false,
            glnexus_af: false,
            samples_file: None,
            variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
        };

        use noodles::bcf;
        use std::fs::File;
        let read_positions = |path: &std::path::Path| {
            let mut reader = bcf::io::Reader::new(File::open(path).unwrap());
            let _ = reader.read_header().unwrap();
            reader
                .records()
                .map(|record| usize::from(record.unwrap().variant_start().unwrap().unwrap()))
                .collect::<Vec<_>>()
        };

        export(base, None, Some(region)).unwrap();
        let whole = read_positions(&whole_path);
        assert_eq!(whole, vec![2001, 3001, 4001, 5001, 6001, 7001]);

        let mut sharded = Vec::new();
        for shard_id in 0..3 {
            let shard_path = out.path().join(format!("shard_{shard_id}.bcf"));
            // `..base` reuses every other field; only the output path differs per shard.
            run_region_shard_export(
                ExportOptions { output: &shard_path, ..base },
                region,
                3,
                shard_id,
            )
            .unwrap();
            sharded.extend(read_positions(&shard_path));
        }
        assert_eq!(sharded, whole, "sharded region export must equal the unsharded one");
    }

    #[test]
    fn pgen_region_shards_carry_exact_global_variant_offsets() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let alt: &[&[u8]] = &[b"T"];
        let starts: Vec<u64> = (0..8).map(|i| 1000 + i * 1000).collect();
        let ends: Vec<u64> = starts.iter().map(|start| start + 1).collect();
        let sites: Vec<SiteSpec> =
            starts.iter().zip(&ends).map(|(start, end)| (*start, *end, &b"A"[..], alt)).collect();
        // Same three fixture helpers as Task 2's test. `write_sample_map` is not optional:
        // export_with_filter reads sample_map.parquet through read_sample_names before anything
        // else, so a store without one fails before the region logic is reached.
        write_sample_map(dir.path(), &["S0", "S1"]);
        write_unified_sites(dir.path(), &sites);
        // num_samples 2, rg_rows 2 -> 4 row groups over 8 sites.
        write_genotypes_columnar_rg(dir.path(), &starts, &ends, 2, 2);
        let region = "chr19:2001-7001";

        // Region admits starts 2000..7000 -> 6 sites, split 3 ways over its span.
        let mut total = 0usize;
        let mut per_shard = Vec::with_capacity(3);
        for shard_id in 0..3 {
            let prefix = out.path().join(format!("shard_{shard_id}"));
            run_region_shard_export(
                ExportOptions {
                    shard_output: false,
                    store: &StoreDir::local(dir.path()),
                    format: ExportFormat::Pgen,
                    contig: "chr19",
                    output: &prefix,
                    fai: None,
                    compression: Codec::None,
                    liftover_fields: false,
                    glnexus_af: false,
                    samples_file: None,
                    variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
                },
                region,
                3,
                shard_id,
            )
            .unwrap();
            let records =
                pgen_encoder::read_pgen_variant_count(&pgen_encoder::pgen_prefix(&prefix)).unwrap();
            per_shard.push(records);
            total += records;
        }
        // Asserting the sum alone cannot distinguish a correct per-shard split from a corrupted
        // one that happens to add up to 6 -- the per-shard breakdown is what the offset term
        // actually changes, and matches the running code's measured shard windows (0,2)/(2,1)/(3,1)
        // over row groups 1000-4000/5000-6000/7000-8000, of which 3/2/1 sites pass the filter.
        assert_eq!(per_shard, vec![3, 2, 1], "each shard's own variant count must match its share of the region, not just the total");
        assert_eq!(total, 6, "region shards must together emit every region record exactly once");
    }

    // The only test that can observe whether the region shard's `variant_offset` actually reaches
    // the pgen writer. `variant_offset` changes no byte of a record EXCEPT through the LD restart,
    // and that fires only at a GLOBAL multiple of VARIANTS_PER_BLOCK (65,536) -- so a fixture has
    // to cross one, which every other store in this file (largest: 12,724 sites) is far too small
    // to do. Dropping the region-shard term from the Pgen arm leaves the whole rest of the suite
    // green; it makes plink2 reject this fileset with "(0-based) variant #65536 is LD-compressed".
    //
    // Eight samples, not the two every other fixture here uses: at two samples an all-hom-ref
    // record costs 1 byte as a plain 2-bit track (vrtype 0), tying the LD encoding's 1 byte and
    // winning on vrtype order, so NO record is ever LD-compressed and the restart rule is vacuous.
    // At eight, vrtype 0 costs 2 bytes and LD (vrtype 2) wins, so a missed restart really does put
    // an LD record on the block boundary.
    #[test]
    fn concatenated_pgen_region_shards_hold_the_global_block_boundary_rule() {
        // plink2 is an additional oracle, not the only one: under a plain `cargo test` (no
        // `--nocapture`) Rust's harness captures and discards stderr for a PASSING test, so an
        // early `eprintln!` + `return` here would make the whole test silently cover nothing on
        // a plink2-less machine. The in-crate vrtype assertion below always runs; only the
        // plink2 `--validate` cross-check at the end is conditional on its presence.
        let plink2_available =
            std::process::Command::new("plink2").arg("--version").output().is_ok();
        if !plink2_available {
            eprintln!(
                "plink2 not on PATH: skipping the plink2 --validate cross-check only; \
                 the in-crate vrtype assertion below still runs and still bites"
            );
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let num_samples = 8usize;
        let row_group_rows = 4096usize;
        // 69,632 sites = exactly 17 row groups of 4,096, which a 2-way shard splits 9 / 8.
        let total_sites = pgen_encoder::VARIANTS_PER_BLOCK + row_group_rows;
        let alt: &[&[u8]] = &[b"T"];
        let starts: Vec<u64> = (0..total_sites as u64).map(|index| 1000 + index * 10).collect();
        let ends: Vec<u64> = starts.iter().map(|start| start + 1).collect();
        let sites: Vec<SiteSpec> =
            starts.iter().zip(&ends).map(|(start, end)| (*start, *end, &b"A"[..], alt)).collect();
        let sample_names: Vec<String> = (0..num_samples).map(|index| format!("S{index}")).collect();
        let sample_name_refs: Vec<&str> = sample_names.iter().map(String::as_str).collect();
        write_sample_map(dir.path(), &sample_name_refs);
        write_unified_sites(dir.path(), &sites);
        write_genotypes_columnar_rg(dir.path(), &starts, &ends, num_samples, row_group_rows);
        // Skips the first 100 sites (0-based start 2000 is site 100), so shard 1's offset is a
        // FILTERED count and not the raw row prefix: handing `slice.site_rows.0` through unfiltered
        // would be 100 too high and would land the restart 100 records off the boundary.
        let skipped_sites = 100usize;
        let region = "chr19:2001-700000";

        let shards = 2usize;
        let mut shard_prefixes: Vec<PathBuf> = Vec::with_capacity(shards);
        let mut per_shard: Vec<usize> = Vec::with_capacity(shards);
        for shard_id in 0..shards {
            let output_prefix = out.path().join(format!("shard_{shard_id}"));
            run_region_shard_export(
                ExportOptions {
                    shard_output: false,
                    store: &StoreDir::local(dir.path()),
                    format: ExportFormat::Pgen,
                    contig: "chr19",
                    output: &output_prefix,
                    fai: None,
                    compression: Codec::None,
                    liftover_fields: false,
                    glnexus_af: false,
                    samples_file: None,
                    variants_chunk_size: None, samples_chunk_size: None, zarr_clevel: 7, jobs: 1, mem_gbytes: None, compress_threads: None, qc: None,
                },
                region,
                shards,
                shard_id,
            )
            .unwrap();
            let prefix = pgen_encoder::pgen_prefix(&output_prefix);
            per_shard.push(pgen_encoder::read_pgen_variant_count(&prefix).unwrap());
            shard_prefixes.push(prefix);
        }
        assert_eq!(
            per_shard.iter().sum::<usize>(),
            total_sites - skipped_sites,
            "region shards must together emit every region record exactly once",
        );
        // Guard the premise. If no global block boundary falls strictly inside a LATER shard then
        // variant_offset is unobservable and this test would pass vacuously, so fail loudly rather
        // than silently stop testing what it claims to test.
        let block = pgen_encoder::VARIANTS_PER_BLOCK;
        assert!(
            per_shard[0] > 0 && per_shard[0] < block && per_shard[0] + per_shard[1] > block,
            "fixture no longer straddles a global block boundary inside shard 1: {per_shard:?}",
        );

        let joined = out.path().join("joined");
        pgen_encoder::concat_pgen_shards(&shard_prefixes, &joined).unwrap();

        // The in-crate gate: decode the joined fileset's own vrtype array (real decode, via
        // `read_shard_header`'s parsing logic -- not a guess at a byte offset) and check the rule
        // directly at the global block boundary. This is what makes the test bite even with no
        // plink2 on PATH at all.
        let joined_pgen = plink_encoder::fileset_path(&joined, "pgen");
        let boundary_vrtype = pgen_encoder::read_shard_vrtype_for_test(&joined_pgen, block).unwrap();
        assert!(
            !matches!(boundary_vrtype, 2 | 3),
            "variant #{block} (0-based, the global VARIANTS_PER_BLOCK boundary) is LD-compressed \
             (vrtype {boundary_vrtype}); LD-compressed records are prohibited at multiples of \
             VARIANTS_PER_BLOCK",
        );

        if !plink2_available {
            return;
        }
        let validation = std::process::Command::new("plink2")
            .arg("--pfile")
            .arg(&joined)
            .arg("--validate")
            .arg("--out")
            .arg(out.path().join("validate"))
            .output()
            .unwrap();
        assert!(
            validation.status.success(),
            "plink2 --validate rejected the joined shards (per-shard {per_shard:?}):\n{}\n{}",
            String::from_utf8_lossy(&validation.stdout),
            String::from_utf8_lossy(&validation.stderr),
        );
    }

    // ---- --enable-qc ------------------------------------------------------------------

    /// Two sites x two samples, every cell `0/0` with DP 10 and GQ 30.
    fn write_qc_fixture(dir: &Path) {
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[(1000, 1001, b"A", alts), (2000, 2001, b"A", alts)];
        write_sample_map(dir, &["S0", "S1"]);
        write_unified_sites(dir, sites);
        write_genotypes_columnar(dir, &[1000, 2000], &[1001, 2001], 2);
    }

    /// One above the fixture's DP of 10, so every cell fails DP and none fails GQ.
    const QC_MIN_DP_ELEVEN: QcThresholds = QcThresholds { min_dp: 11, min_gq: 20 };

    fn qc_export_options<'a>(
        store: &'a StoreDir,
        format: ExportFormat,
        output: &'a Path,
        thresholds: QcThresholds,
    ) -> ExportOptions<'a> {
        ExportOptions { qc: Some(thresholds), ..export_test_options(store, format, output) }
    }

    /// `(sample_idx, gt_before, fail_dp, fail_gq)` per companion row, in file order.
    fn read_qc_rows(path: &Path) -> Vec<(u32, String, bool, bool)> {
        use arrow::array::AsArray;
        use arrow::datatypes::UInt32Type;
        let reader = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(path).unwrap())
            .unwrap()
            .build()
            .unwrap();
        let mut rows = Vec::new();
        for batch in reader {
            let batch = batch.unwrap();
            let sample_ids = batch.column_by_name("sample_idx").unwrap().as_primitive::<UInt32Type>();
            let genotypes = batch.column_by_name("gt_before").unwrap().as_string::<i32>();
            let fail_dp = batch.column_by_name("fail_dp").unwrap().as_boolean();
            let fail_gq = batch.column_by_name("fail_gq").unwrap().as_boolean();
            for row in 0..batch.num_rows() {
                rows.push((
                    sample_ids.value(row),
                    genotypes.value(row).to_string(),
                    fail_dp.value(row),
                    fail_gq.value(row),
                ));
            }
        }
        rows
    }

    fn vcf_records(text: &str) -> Vec<Vec<String>> {
        text.lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').map(str::to_string).collect())
            .collect()
    }

    #[test]
    fn qc_masks_and_recounts_in_vcf() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("qc.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &output, QC_MIN_DP_ELEVEN), None, None).unwrap();

        let text = bgzf_text(&output);
        assert!(
            text.lines().any(|line| line == "##varoco_exportQC=min_dp=11,min_gq=20"),
            "QC header line missing"
        );
        let records = vcf_records(&text);
        assert_eq!(records.len(), 2);
        for record in &records {
            assert_eq!(record[6], ".", "QC must not change FILTER");
            assert_eq!(record[7], "AN=0;AC=0;AF=.", "AC/AN/AF must be recounted over the masked calls");
            for sample in &record[9..] {
                assert!(sample.starts_with("./.:10:30:"), "a masked cell keeps its DP and GQ: {sample}");
            }
        }
        let masked_hom_ref = (0u32, "0/0".to_string(), true, false);
        let other_sample = (1u32, "0/0".to_string(), true, false);
        assert_eq!(
            read_qc_rows(&out.path().join("qc.vcf.gz.qc.parquet")),
            vec![masked_hom_ref.clone(), other_sample.clone(), masked_hom_ref, other_sample],
        );
    }

    #[test]
    fn qc_masks_a_called_cell_with_missing_dp_or_gq() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        let alts: &[&[u8]] = &[b"T"];
        write_sample_map(dir.path(), &["S0", "S1", "S2"]);
        write_unified_sites(dir.path(), &[(1000, 1001, b"A", alts)]);
        let dp_gq = vec![
            dp_gq_packed::pack(None, Some(30)),
            dp_gq_packed::pack(Some(10), None),
            dp_gq_packed::pack(Some(10), Some(30)),
        ];
        let batch = genotypes_columnar_batch_with_dp_gq(&[1000], &[1001], 3, vec![0; 3], dp_gq);
        write_parquet(dir.path(), "genotypes_columnar.parquet", batch);
        let output = out.path().join("missing.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &output, QcThresholds::default()), None, None)
            .unwrap();

        let records = vcf_records(&bgzf_text(&output));
        assert_eq!(records.len(), 1);
        let genotypes: Vec<&str> =
            records[0][9..].iter().map(|sample| sample.split(':').next().unwrap()).collect();
        assert_eq!(genotypes, ["./.", "./.", "0/0"]);
        assert_eq!(
            read_qc_rows(&out.path().join("missing.vcf.gz.qc.parquet")),
            vec![(0, "0/0".to_string(), true, false), (1, "0/0".to_string(), false, true)],
        );
    }

    #[test]
    fn qc_run_removes_a_stale_companion_and_a_plain_run_keeps_it() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let stale = out.path().join("qc.qc.parquet");
        std::fs::write(&stale, b"previous run").unwrap();
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::Plink, &out.path().join("qc.bed")), None, None)
            .unwrap();
        assert!(stale.exists(), "a run without --enable-qc leaves the companion alone");

        // A directory where the .bed goes makes the QC export fail after it has started.
        std::fs::remove_file(out.path().join("qc.bed")).unwrap();
        std::fs::create_dir(out.path().join("qc.bed")).unwrap();
        let output = out.path().join("qc.bed");
        assert!(export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Plink, &output, QC_MIN_DP_ELEVEN), None, None)
            .is_err());
        assert!(!stale.exists(), "a failed QC run must not leave the previous companion behind");
        assert!(!out.path().join("qc.qc.parquet.partial").exists());
    }

    #[test]
    fn qc_default_thresholds_mask_nothing_on_the_fixture() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let masked = out.path().join("masked.vcf.gz");
        let plain = out.path().join("plain.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &masked, QcThresholds::default()), None, None)
            .unwrap();
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &plain), None, None).unwrap();

        let masked_text = bgzf_text(&masked);
        let plain_text = bgzf_text(&plain);
        assert!(masked_text.lines().any(|line| line == "##varoco_exportQC=min_dp=10,min_gq=20"));
        let masked_lines: Vec<&str> =
            masked_text.lines().filter(|line| !line.starts_with("##varoco_exportQC=")).collect();
        assert_eq!(masked_lines, plain_text.lines().collect::<Vec<_>>());

        let companion = out.path().join("masked.vcf.gz.qc.parquet");
        let builder = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&companion).unwrap()).unwrap();
        assert_eq!(builder.metadata().file_metadata().num_rows(), 0);
        assert!(!out.path().join("plain.vcf.gz.qc.parquet").exists(), "no companion without --enable-qc");
    }

    #[test]
    fn qc_bcf_matches_qc_vcf() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let bcf = out.path().join("qc.bcf");
        let vcf = out.path().join("qc.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Bcf, &bcf, QC_MIN_DP_ELEVEN), None, None).unwrap();
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &vcf, QC_MIN_DP_ELEVEN), None, None).unwrap();

        let bcf_companion = out.path().join("qc.bcf.qc.parquet");
        let vcf_companion = out.path().join("qc.vcf.gz.qc.parquet");
        assert_eq!(read_qc_rows(&bcf_companion).len(), 4);
        assert!(
            std::fs::read(&bcf_companion).unwrap() == std::fs::read(&vcf_companion).unwrap(),
            "BCF and VCF exports must write the same companion bytes"
        );
    }

    #[test]
    fn qc_vcf_compact_masks_gt() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("compact.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::VcfCompact, &output, QC_MIN_DP_ELEVEN), None, None)
            .unwrap();

        let text = bgzf_text(&output);
        assert!(!text.contains("##FORMAT=<ID=DP,"), "vcf-compact's header stays genotype-only");
        let records = vcf_records(&text);
        assert_eq!(records.len(), 2);
        for record in &records {
            assert_eq!(record[8..], ["GT", "./.", "./."]);
        }
        let rows = read_qc_rows(&out.path().join("compact.vcf.gz.qc.parquet"));
        assert_eq!(rows.len(), 4);
        // A GT-only read would leave GQ missing, and a missing GQ fails too.
        assert!(rows.iter().all(|(_, _, fail_dp, fail_gq)| *fail_dp && !*fail_gq), "{rows:?}");
    }

    #[test]
    fn qc_companion_uses_store_sample_idx_under_a_subset() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let samples = write_samples_file(dir.path(), "keep.txt", &["S1"]);
        let output = out.path().join("subset.vcf.gz");
        let store = StoreDir::local(dir.path());
        let options = ExportOptions {
            samples_file: Some(samples.to_str().unwrap()),
            ..qc_export_options(&store, ExportFormat::Vcf, &output, QC_MIN_DP_ELEVEN)
        };
        export(options, None, None).unwrap();

        let sample_ids: Vec<u32> = read_qc_rows(&out.path().join("subset.vcf.gz.qc.parquet"))
            .into_iter()
            .map(|(sample_idx, _, _, _)| sample_idx)
            .collect();
        assert_eq!(sample_ids, vec![1, 1]);
    }

    #[test]
    fn qc_rejects_gds() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("qc.gds");
        let error = export(
            qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Gds, &output, QcThresholds::default()),
            None,
            None,
        )
        .unwrap_err();
        assert!(error.to_string().contains("--enable-qc"), "unexpected error: {error}");
        assert!(!output.exists());
    }

    #[test]
    fn qc_plink_rows_are_all_missing() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("qc.bed");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Plink, &output, QC_MIN_DP_ELEVEN), None, None).unwrap();

        let bed = std::fs::read(out.path().join("qc.bed")).unwrap();
        let mut expected_row = Vec::new();
        plink_encoder::pack_row(std::iter::repeat_n(plink_encoder::bed_code((None, None), 1), 2), &mut expected_row);
        let rows = &bed[plink_encoder::BED_MAGIC.len()..];
        assert_eq!(rows.len(), 2 * expected_row.len());
        for row in rows.chunks(expected_row.len()) {
            assert_eq!(row, expected_row.as_slice());
        }
        assert_eq!(read_qc_rows(&out.path().join("qc.qc.parquet")).len(), 4);
    }

    #[test]
    fn qc_pgen_pvar_records_thresholds() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("qc.pgen");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Pgen, &output, QC_MIN_DP_ELEVEN), None, None).unwrap();

        let pvar = std::fs::read_to_string(out.path().join("qc.pvar")).unwrap();
        let lines: Vec<&str> = pvar.lines().collect();
        let qc_line = lines.iter().position(|line| *line == "##varoco_exportQC=min_dp=11,min_gq=20");
        let header_line = lines.iter().position(|line| line.starts_with("#CHROM"));
        assert!(matches!((qc_line, header_line), (Some(qc), Some(header)) if qc < header), "{lines:?}");
        assert_eq!(read_qc_rows(&out.path().join("qc.qc.parquet")).len(), 4);
        assert_eq!(pgen_encoder::read_pgen_variant_count(&out.path().join("qc")).unwrap(), 2);
    }

    /// Four sites x two samples in two genotype row groups, so `--jobs 2` splits them two and two.
    fn write_qc_sharding_fixture(dir: &Path) {
        let alts: &[&[u8]] = &[b"T"];
        let sites: &[SiteSpec] = &[
            (1000, 1001, b"A", alts), (2000, 2001, b"A", alts),
            (3000, 3001, b"A", alts), (4000, 4001, b"A", alts),
        ];
        write_sample_map(dir, &["S0", "S1"]);
        write_unified_sites(dir, sites);
        write_genotypes_columnar_rg(dir, &[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2, 2);
    }

    /// Every companion row as one batch, so a comparison covers all columns whatever the row-group layout.
    fn read_qc_batch(path: &Path) -> RecordBatch {
        let builder = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(path).unwrap()).unwrap();
        let schema = builder.schema().clone();
        let batches: Vec<RecordBatch> = builder.build().unwrap().map(|batch| batch.unwrap()).collect();
        arrow::compute::concat_batches(&schema, &batches).unwrap()
    }

    fn assert_jobs_companion_equals_single(format: ExportFormat, file_name: &str, jobs: usize) {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_sharding_fixture(dir.path());
        let single = out.path().join("single").join(file_name);
        let joined = out.path().join("jobs").join(file_name);
        std::fs::create_dir_all(single.parent().unwrap()).unwrap();
        std::fs::create_dir_all(joined.parent().unwrap()).unwrap();
        export(qc_export_options(&StoreDir::local(dir.path()), format, &single, QC_MIN_DP_ELEVEN), None, None).unwrap();
        run_jobs_export(qc_export_options(&StoreDir::local(dir.path()), format, &joined, QC_MIN_DP_ELEVEN), jobs, None).unwrap();

        let single_companion = read_qc_batch(&qc::qc_companion_path(format, &single));
        assert_eq!(single_companion.num_rows(), 8);
        assert_eq!(read_qc_batch(&qc::qc_companion_path(format, &joined)), single_companion);
        let leftovers: Vec<String> = std::fs::read_dir(joined.parent().unwrap())
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|name| name.starts_with("varoco-export-jobs-") || name.ends_with(".partial"))
            .collect();
        assert!(leftovers.is_empty(), "the shard directory and partial files are cleaned up: {leftovers:?}");
    }

    #[test]
    fn qc_jobs_companion_equals_single() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        assert_jobs_companion_equals_single(ExportFormat::Vcf, "qc.vcf.gz", 2);

        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_sharding_fixture(dir.path());
        let single = out.path().join("single.vcf.gz");
        let joined = out.path().join("jobs.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &single, QC_MIN_DP_ELEVEN), None, None).unwrap();
        run_jobs_export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &joined, QC_MIN_DP_ELEVEN), 2, None)
            .unwrap();
        assert_eq!(vcf_records(&bgzf_text(&joined)), vcf_records(&bgzf_text(&single)));
        assert!(bgzf_text(&joined).lines().any(|line| line == "##varoco_exportQC=min_dp=11,min_gq=20"));
    }

    #[test]
    fn qc_jobs_plink_and_pgen_companions_equal_single() {
        assert_jobs_companion_equals_single(ExportFormat::Plink, "qc.bed", 2);
        assert_jobs_companion_equals_single(ExportFormat::Pgen, "qc.pgen", 2);
    }

    #[test]
    fn qc_jobs_with_more_jobs_than_row_groups() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        assert_jobs_companion_equals_single(ExportFormat::Vcf, "qc.vcf.gz", 3);
    }

    #[test]
    fn qc_regions_file_companion_is_the_union_in_order() {
        if std::process::Command::new("bcftools").arg("--version").output().is_err() {
            eprintln!("skipping: bcftools not on PATH");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_sharding_fixture(dir.path());
        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-2001\nchr22:3001-4001\n").unwrap();
        let single = out.path().join("single.vcf.gz");
        let joined = out.path().join("regions.vcf.gz");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &single, QC_MIN_DP_ELEVEN), None, None).unwrap();
        run_regions_file_export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Vcf, &joined, QC_MIN_DP_ELEVEN), &regions)
            .unwrap();

        let single_companion = read_qc_batch(&qc::qc_companion_path(ExportFormat::Vcf, &single));
        assert_eq!(single_companion.num_rows(), 8);
        assert_eq!(read_qc_batch(&qc::qc_companion_path(ExportFormat::Vcf, &joined)), single_companion);
        assert_eq!(vcf_records(&bgzf_text(&joined)), vcf_records(&bgzf_text(&single)));
    }

    #[test]
    fn qc_regions_file_pgen_shares_one_companion() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_sharding_fixture(dir.path());
        let regions = dir.path().join("regions.txt");
        std::fs::write(&regions, "chr22:1001-2001\nchr22:3001-4001\n").unwrap();
        let single = out.path().join("single.pgen");
        let joined = out.path().join("regions.pgen");
        export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Pgen, &single, QC_MIN_DP_ELEVEN), None, None).unwrap();
        run_regions_file_export(qc_export_options(&StoreDir::local(dir.path()), ExportFormat::Pgen, &joined, QC_MIN_DP_ELEVEN), &regions)
            .unwrap();

        let single_companion = read_qc_batch(&qc::qc_companion_path(ExportFormat::Pgen, &single));
        assert_eq!(single_companion.num_rows(), 8);
        assert_eq!(read_qc_batch(&qc::qc_companion_path(ExportFormat::Pgen, &joined)), single_companion);
        assert_eq!(pgen_encoder::read_pgen_variant_count(&out.path().join("regions")).unwrap(), 4);
    }

    #[test]
    fn pgen_without_qc_has_no_qc_line() {
        let dir = tempfile::tempdir().unwrap();
        let out = tempfile::tempdir().unwrap();
        write_qc_fixture(dir.path());
        let output = out.path().join("plain.pgen");
        export(export_test_options(&StoreDir::local(dir.path()), ExportFormat::Pgen, &output), None, None).unwrap();

        let pvar = std::fs::read_to_string(out.path().join("plain.pvar")).unwrap();
        assert!(!pvar.contains("##varoco_exportQC"), "{pvar}");
        assert!(!out.path().join("plain.qc.parquet").exists(), "no companion without --enable-qc");
    }

    #[test]
    fn sample_indices_follow_the_sample_name_order() {
        let dir = tempfile::tempdir().unwrap();
        let schema = Arc::new(Schema::new(vec![
            Field::new("sample_idx", DataType::UInt32, false),
            Field::new("sample_name", DataType::Utf8, false),
        ]));
        let batch = RecordBatch::try_new(schema, vec![
            Arc::new(UInt32Array::from(vec![7u32, 3u32])),
            Arc::new(StringArray::from(vec!["S7", "S3"])),
        ]).unwrap();
        write_parquet(dir.path(), "sample_map.parquet", batch);

        assert_eq!(read_sample_names(&StoreDir::local(dir.path())).unwrap(), vec!["S3".to_string(), "S7".to_string()]);
        assert_eq!(read_sample_indices(&StoreDir::local(dir.path())).unwrap(), vec![3, 7]);
        let selection = samples::SampleSelection { keep_indices: vec![1] };
        assert_eq!(emitted_sample_indices(&StoreDir::local(dir.path()), Some(&selection)).unwrap(), vec![7]);
        let past_the_end = samples::SampleSelection { keep_indices: vec![2] };
        assert!(emitted_sample_indices(&StoreDir::local(dir.path()), Some(&past_the_end)).is_err());
    }

    // ---- S3 input (--input-dir s3://) -------------------------------------------------

    const S3_TEST_PREFIX: &str = "s3://test/store";

    /// `put`s every file of the local store `dir` under `s3://test/store`, then zeroes the write
    /// counter so `writes()` counts only what an export does.
    fn s3_mirror(dir: &Path) -> (Arc<varoco_s3::MemoryStore>, StoreDir) {
        let memory = Arc::new(varoco_s3::MemoryStore::new(5 * varoco_s3::MIB));
        let prefix = varoco_s3::ObjectRef::parse(S3_TEST_PREFIX).unwrap();
        for entry in std::fs::read_dir(dir).unwrap() {
            let entry = entry.unwrap();
            if entry.file_type().unwrap().is_file() {
                let name = entry.file_name().into_string().unwrap();
                memory.put(prefix.child(&name), bytes::Bytes::from(std::fs::read(entry.path()).unwrap()));
            }
        }
        memory.reset_counters();
        let store = StoreDir::s3(memory.clone(), prefix);
        (memory, store)
    }

    /// Rewrites `name` with one row per row group, so the 2-site fixture has row groups to shard.
    fn split_into_single_row_groups(dir: &Path, name: &str) {
        let path = dir.join(name);
        let batches: Vec<RecordBatch> =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&path).unwrap())
                .unwrap()
                .build()
                .unwrap()
                .map(Result::unwrap)
                .collect();
        let properties = WriterProperties::builder().set_max_row_group_row_count(Some(1)).build();
        let file = std::fs::File::create(&path).unwrap();
        let mut writer = ArrowWriter::try_new(file, batches[0].schema(), Some(properties)).unwrap();
        for batch in &batches {
            writer.write(batch).unwrap();
        }
        writer.close().unwrap();
    }

    /// `write_multiblock_store` plus its sidecar, every file split to one row per row group.
    fn write_s3_fixture_store(dir: &Path) {
        write_multiblock_store(dir, &[2, 2]);
        write_multiblock_sidecar_for_store(dir, &[2, 2]);
        for name in ["genotypes_columnar.parquet", "unified_sites.parquet", "format_fields.parquet"] {
            split_into_single_row_groups(dir, name);
        }
    }

    /// Masks S0 and S1 (DP 0 and 1 in `write_multiblock_store`), so the companion is not empty.
    const QC_MIN_DP_TWO: QcThresholds = QcThresholds { min_dp: 2, min_gq: 20 };

    #[derive(Debug, Clone, Copy)]
    enum S3Leg {
        Whole,
        Shard(usize),
        Region,
        RegionShard(usize),
        Samples,
        Liftover,
        Qc,
    }

    /// One export leg, run the way `main` runs it, against either store.
    fn run_s3_leg(store: &StoreDir, format: ExportFormat, leg: S3Leg, output: &Path, fai: &Path, samples: &str) -> Result<()> {
        let options = export_test_options(store, format, output);
        match leg {
            S3Leg::Whole => export(options, None, None),
            S3Leg::Shard(shard_id) => {
                let total = decode::num_genotype_row_groups(store)?;
                export(ExportOptions { fai: Some(fai), ..options }, Some(shard_row_group_range(total, 3, shard_id)), None)
            }
            // Selects the second site only, so the region prunes a row group on each store.
            S3Leg::Region => export(options, None, Some("chr22:2001-2001")),
            // As main runs `--regions` with `--shards`/`--shard-id`, the nf path when export_regions is set.
            S3Leg::RegionShard(shard_id) => {
                let options = ExportOptions { fai: Some(fai), shard_output: true, ..options };
                run_region_shard_export(options, "chr22:1-5000", 3, shard_id)
            }
            S3Leg::Samples => export(ExportOptions { samples_file: Some(samples), ..options }, None, None),
            S3Leg::Liftover => export(ExportOptions { liftover_fields: true, ..options }, None, None),
            S3Leg::Qc => export(ExportOptions { qc: Some(QC_MIN_DP_TWO), ..options }, None, None),
        }
    }

    fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
        let mut name = path.as_os_str().to_owned();
        name.push(suffix);
        PathBuf::from(name)
    }

    fn assert_same_file(local: &Path, remote: &Path, label: &str) {
        let local_bytes = std::fs::read(local).unwrap_or_else(|error| panic!("{label}: {}: {error}", local.display()));
        let remote_bytes = std::fs::read(remote).unwrap_or_else(|error| panic!("{label}: {}: {error}", remote.display()));
        assert!(local_bytes == remote_bytes, "{label}: {} and {} differ", local.display(), remote.display());
    }

    #[test]
    fn s3_and_local_exports_are_byte_identical() {
        let dir = tempfile::tempdir().unwrap();
        write_s3_fixture_store(dir.path());
        let local = StoreDir::local(dir.path());
        let (_memory, remote) = s3_mirror(dir.path());
        assert_eq!(decode::num_genotype_row_groups(&remote).unwrap(), 2, "the shard legs need two row groups");

        let out = tempfile::tempdir().unwrap();
        let fai = out.path().join("contig.fai");
        std::fs::write(&fai, "chr22\t5000\n").unwrap();
        // S1 sits in block 0 and S2 in block 1, so the projection keeps part of each block.
        let samples = write_samples_file(out.path(), "keep.txt", &["S1", "S2"]);
        let samples = samples.to_str().unwrap();
        let legs = [
            S3Leg::Whole, S3Leg::Shard(0), S3Leg::Shard(1), S3Leg::Shard(2), S3Leg::Region, S3Leg::RegionShard(0),
            S3Leg::RegionShard(1), S3Leg::RegionShard(2), S3Leg::Samples, S3Leg::Qc,
        ];
        let mut run = 0usize;
        for format in [ExportFormat::Bcf, ExportFormat::Vcf, ExportFormat::VcfCompact] {
            let extension = if matches!(format, ExportFormat::Bcf) { "bcf" } else { "vcf.gz" };
            // vcf-compact rejects --liftover-fields.
            let liftover = (!matches!(format, ExportFormat::VcfCompact)).then_some(S3Leg::Liftover);
            for leg in legs.into_iter().chain(liftover) {
                let label = format!("{format:?} {leg:?}");
                let local_output = out.path().join(format!("local_{run}.{extension}"));
                let remote_output = out.path().join(format!("remote_{run}.{extension}"));
                run += 1;
                run_s3_leg(&local, format, leg, &local_output, &fai, samples)
                    .unwrap_or_else(|error| panic!("{label} local: {error:#}"));
                run_s3_leg(&remote, format, leg, &remote_output, &fai, samples)
                    .unwrap_or_else(|error| panic!("{label} s3: {error:#}"));
                assert_same_file(&local_output, &remote_output, &label);
                assert_same_file(&with_suffix(&local_output, ".csi"), &with_suffix(&remote_output, ".csi"), &label);
                if matches!(leg, S3Leg::Qc) {
                    let remote_companion = qc::qc_companion_path(format, &remote_output);
                    assert_same_file(&qc::qc_companion_path(format, &local_output), &remote_companion, &label);
                    let companion = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&remote_companion).unwrap()).unwrap();
                    assert!(companion.metadata().file_metadata().num_rows() > 0, "{label}: the companion masked nothing");
                }
            }
        }
    }

    #[test]
    fn s3_export_writes_nothing_to_the_store() {
        let dir = tempfile::tempdir().unwrap();
        write_s3_fixture_store(dir.path());
        let (memory, remote) = s3_mirror(dir.path());
        let out = tempfile::tempdir().unwrap();
        let output = out.path().join("out.bcf");
        let options = ExportOptions {
            liftover_fields: true,
            qc: Some(QC_MIN_DP_TWO),
            ..export_test_options(&remote, ExportFormat::Bcf, &output)
        };
        export(options, None, None).unwrap();
        assert!(memory.range_gets() > 0, "the export must have read the mirror");
        assert_eq!(memory.writes(), 0, "an export must never write to the store it reads");
    }

    #[test]
    fn s3_store_refuses_an_archived_object() {
        let dir = tempfile::tempdir().unwrap();
        write_s3_fixture_store(dir.path());
        let (memory, remote) = s3_mirror(dir.path());
        let genotypes = varoco_s3::ObjectRef::parse(S3_TEST_PREFIX).unwrap().child("genotypes_columnar.parquet");
        memory.set_archive(&genotypes, Some("DEEP_ARCHIVE"), None, None);
        let out = tempfile::tempdir().unwrap();
        let output = out.path().join("out.bcf");
        let error = export(export_test_options(&remote, ExportFormat::Bcf, &output), None, None).unwrap_err();
        let message = format!("{error:#}");
        assert!(message.contains("genotypes_columnar.parquet"), "{message}");
        assert!(message.contains("DEEP_ARCHIVE"), "{message}");
    }

    #[test]
    fn expected_etags_reject_a_replaced_object() {
        use varoco_s3::ObjectStore;
        let dir = tempfile::tempdir().unwrap();
        write_s3_fixture_store(dir.path());
        let (memory, remote) = s3_mirror(dir.path());
        let prefix = varoco_s3::ObjectRef::parse(S3_TEST_PREFIX).unwrap();
        let etags: std::collections::HashMap<String, String> = memory
            .keys_under(&prefix)
            .into_iter()
            .map(|key| {
                let object = varoco_s3::ObjectRef { bucket: prefix.bucket.clone(), key };
                let etag = memory.head_metadata(&object).unwrap().unwrap().etag;
                (object.name().to_string(), etag)
            })
            .collect();
        let remote = remote.with_expected_etags(etags);
        // Identical bytes under a new ETag: only the pin can tell the two versions apart.
        let sites = prefix.child("unified_sites.parquet");
        memory.put(sites.clone(), memory.object(&sites).unwrap());

        let out = tempfile::tempdir().unwrap();
        let output = out.path().join("out.bcf");
        let error = export(export_test_options(&remote, ExportFormat::Bcf, &output), None, None).unwrap_err();
        let message = format!("{error:#}");
        assert!(message.contains("unified_sites.parquet"), "{message}");
        assert!(message.contains("replaced"), "{message}");
    }
}
