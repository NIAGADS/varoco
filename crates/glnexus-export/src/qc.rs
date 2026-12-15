use crate::decode::{SidecarRow, SiteSource};
use crate::vcf_encoder::write_genotype;
use crate::{Call, ExportFormat, SiteMeta, pgen_encoder, plink_encoder};
use anyhow::{Context, Result, anyhow, bail};
use arrow::array::{ArrayRef, BooleanBuilder, RecordBatch, StringBuilder, UInt32Builder};
use arrow::datatypes::{DataType, Field, Schema, SchemaRef};
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, Encoding, ZstdLevel};
use parquet::column::writer::ColumnCloseResult;
use parquet::file::metadata::{KeyValue, PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
use parquet::file::properties::{EnabledStatistics, WriterProperties, WriterPropertiesBuilder};
use parquet::file::writer::SerializedFileWriter;
use parquet::schema::types::ColumnPath;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, Sender, SyncSender};
use std::thread::JoinHandle;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QcThresholds {
    pub min_dp: u16,
    pub min_gq: u8,
}

impl Default for QcThresholds {
    fn default() -> Self {
        Self { min_dp: 10, min_gq: 20 }
    }
}

impl QcThresholds {
    pub(crate) fn header_value(&self) -> String {
        format!("min_dp={},min_gq={}", self.min_dp, self.min_gq)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct MaskedCell {
    pub(crate) position: usize,
    pub(crate) gt_before: (Option<u8>, Option<u8>),
    pub(crate) fail_dp: bool,
    pub(crate) fail_gq: bool,
}

/// Mirrors the C++ `--enable-qc` rule (genotyper.cc:1007): a missing DP or GQ fails.
pub(crate) fn mask_calls(calls: &mut [Call], thresholds: QcThresholds, masked: &mut Vec<MaskedCell>) {
    masked.clear();
    for (position, call) in calls.iter_mut().enumerate() {
        if call.gt == (None, None) {
            continue;
        }
        let fail_dp = call.dp.is_none_or(|depth| depth < thresholds.min_dp);
        let fail_gq = call.gq.is_none_or(|quality| quality < thresholds.min_gq);
        if fail_dp || fail_gq {
            masked.push(MaskedCell { position, gt_before: call.gt, fail_dp, fail_gq });
            call.gt = (None, None);
        }
    }
}

const BATCH_ROWS: usize = 65_536;
const MIN_ROWS_PER_GROUP: usize = 1_048_576;
/// Full row groups a companion may need at most; the other half of Parquet's cap absorbs the
/// partial group each `--jobs` part or VCZ worker ends with.
const FULL_ROW_GROUPS: usize = 16_384;
/// Parquet stores a row group's ordinal as an i16.
const MAX_ROW_GROUPS: usize = 32_767;

/// One value per export, shared by every part writer, from an upper bound on its masked cells
/// (`emitted_samples × store_sites`), so even a companion of every cell fits Parquet's row-group cap.
pub(crate) fn rows_per_group(emitted_samples: usize, store_sites: usize) -> usize {
    emitted_samples
        .saturating_mul(store_sites)
        .div_ceil(FULL_ROW_GROUPS)
        .max(MIN_ROWS_PER_GROUP)
}

pub(crate) fn qc_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("chrom", DataType::Utf8, false),
        Field::new("pos", DataType::UInt32, false),
        Field::new("ref", DataType::Utf8, false),
        Field::new("alt", DataType::Utf8, false),
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("gt_before", DataType::Utf8, false),
        Field::new("fail_dp", DataType::Boolean, false),
        Field::new("fail_gq", DataType::Boolean, false),
    ]))
}

pub(crate) fn qc_writer_properties(thresholds: QcThresholds) -> WriterPropertiesBuilder {
    let sample_column = ColumnPath::from("sample_idx");
    WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::default()))
        // Page statistics and the offset index stay in writer RAM until close, ~2 GB at 10^11 rows.
        .set_statistics_enabled(EnabledStatistics::Chunk)
        .set_offset_index_disabled(true)
        // Ascending ids within a site delta-code to a few bits each; a dictionary would defeat that.
        .set_column_dictionary_enabled(sample_column.clone(), false)
        .set_column_encoding(sample_column, Encoding::DELTA_BINARY_PACKED)
        .set_key_value_metadata(Some(vec![
            KeyValue::new("varoco.version".to_string(), env!("VAROCO_BUILD_VERSION").to_string()),
            KeyValue::new("varoco.qc.min_dp".to_string(), thresholds.min_dp.to_string()),
            KeyValue::new("varoco.qc.min_gq".to_string(), thresholds.min_gq.to_string()),
        ]))
}

/// Batches waiting for the writer thread; the caller blocks once this many are queued.
const QUEUED_BATCHES: usize = 4;

/// Masked cells as plain vectors: the caller only appends here, and the writer thread builds the
/// Arrow columns from them.
#[derive(Default)]
struct RowBatch {
    /// Per site: 1-based POS, where its REF and comma-joined ALT end in `site_alleles`, and one
    /// past its last row.
    site_positions: Vec<u32>,
    site_allele_ends: Vec<(usize, usize)>,
    site_row_ends: Vec<usize>,
    site_alleles: String,
    sample_ids: Vec<u32>,
    genotypes: Vec<(Option<u8>, Option<u8>)>,
    fail_dp: Vec<bool>,
    fail_gq: Vec<bool>,
}

impl RowBatch {
    fn rows(&self) -> usize {
        self.sample_ids.len()
    }

    fn clear(&mut self) {
        self.site_positions.clear();
        self.site_allele_ends.clear();
        self.site_row_ends.clear();
        self.site_alleles.clear();
        self.sample_ids.clear();
        self.genotypes.clear();
        self.fail_dp.clear();
        self.fail_gq.clear();
    }

    /// `cells` must already be checked against `sample_ids`.
    fn push_site(
        &mut self,
        position: u32,
        ref_text: &str,
        alt_text: &str,
        sample_ids: &[u32],
        cells: &[MaskedCell],
    ) {
        self.site_positions.push(position);
        self.site_alleles.push_str(ref_text);
        let ref_end = self.site_alleles.len();
        self.site_alleles.push_str(alt_text);
        self.site_allele_ends.push((ref_end, self.site_alleles.len()));
        for cell in cells {
            self.sample_ids.push(sample_ids[cell.position]);
            self.genotypes.push(cell.gt_before);
            self.fail_dp.push(cell.fail_dp);
            self.fail_gq.push(cell.fail_gq);
        }
        self.site_row_ends.push(self.rows());
    }

    fn to_record_batch(&self, schema: &SchemaRef, contig: &str, genotype_text: &mut Vec<u8>) -> Result<RecordBatch> {
        let rows = self.rows();
        let mut chrom = StringBuilder::with_capacity(rows, rows.saturating_mul(contig.len()));
        let mut positions = UInt32Builder::with_capacity(rows);
        let mut ref_alleles = StringBuilder::new();
        let mut alt_alleles = StringBuilder::new();
        let mut row_start = 0;
        let mut allele_start = 0;
        let sites = self.site_positions.iter().zip(&self.site_allele_ends).zip(&self.site_row_ends);
        for ((&position, &(ref_end, alt_end)), &row_end) in sites {
            let ref_text = self
                .site_alleles
                .get(allele_start..ref_end)
                .ok_or_else(|| anyhow!("QC batch REF text {allele_start}..{ref_end} is out of bounds"))?;
            let alt_text = self
                .site_alleles
                .get(ref_end..alt_end)
                .ok_or_else(|| anyhow!("QC batch ALT text {ref_end}..{alt_end} is out of bounds"))?;
            for _ in row_start..row_end {
                chrom.append_value(contig);
                positions.append_value(position);
                ref_alleles.append_value(ref_text);
                alt_alleles.append_value(alt_text);
            }
            row_start = row_end;
            allele_start = alt_end;
        }
        let mut gt_before = StringBuilder::with_capacity(rows, rows.saturating_mul(3));
        for &genotype in &self.genotypes {
            genotype_text.clear();
            write_genotype(genotype_text, genotype);
            gt_before.append_value(std::str::from_utf8(genotype_text).context("genotype text is not valid UTF-8")?);
        }
        let mut sample_idx = UInt32Builder::with_capacity(rows);
        sample_idx.append_slice(&self.sample_ids);
        let mut fail_dp = BooleanBuilder::with_capacity(rows);
        fail_dp.append_slice(&self.fail_dp);
        let mut fail_gq = BooleanBuilder::with_capacity(rows);
        fail_gq.append_slice(&self.fail_gq);
        let columns: Vec<ArrayRef> = vec![
            Arc::new(chrom.finish()),
            Arc::new(positions.finish()),
            Arc::new(ref_alleles.finish()),
            Arc::new(alt_alleles.finish()),
            Arc::new(sample_idx.finish()),
            Arc::new(gt_before.finish()),
            Arc::new(fail_dp.finish()),
            Arc::new(fail_gq.finish()),
        ];
        RecordBatch::try_new(Arc::clone(schema), columns).context("failed to assemble a QC companion batch")
    }
}

/// The writer thread: builds and writes each batch, then hands the emptied batch back for reuse.
fn write_batches(
    mut writer: ArrowWriter<File>,
    batches: Receiver<RowBatch>,
    emptied: Sender<RowBatch>,
    contig: &str,
    schema: &SchemaRef,
) -> Result<ArrowWriter<File>> {
    let mut genotype_text = Vec::new();
    for mut batch in batches {
        let record_batch = batch.to_record_batch(schema, contig, &mut genotype_text)?;
        writer.write(&record_batch).context("failed to write a QC companion batch")?;
        batch.clear();
        // The caller stops taking batches back only after it has stopped sending them.
        emptied.send(batch).ok();
    }
    Ok(writer)
}

/// Writes the companion on its own thread, so the export's encoding thread only appends to plain
/// vectors and never builds Arrow arrays or runs the Parquet encoder.
pub(crate) struct QcLogWriter {
    path: PathBuf,
    partial_path: PathBuf,
    batch: RowBatch,
    batches: Option<SyncSender<RowBatch>>,
    emptied: Receiver<RowBatch>,
    thread: Option<JoinHandle<Result<ArrowWriter<File>>>>,
    alt_text: String,
    rows_appended: u64,
    finished: bool,
}

impl QcLogWriter {
    pub(crate) fn create(
        path: &Path,
        contig: &str,
        thresholds: QcThresholds,
        rows_per_group: usize,
    ) -> Result<Self> {
        let mut partial_name = path.as_os_str().to_os_string();
        partial_name.push(".partial");
        let partial_path = PathBuf::from(partial_name);
        let file = File::create(&partial_path)
            .with_context(|| format!("failed to create {}", partial_path.display()))?;
        let schema = qc_schema();
        let properties = qc_writer_properties(thresholds)
            .set_max_row_group_row_count(Some(rows_per_group))
            .build();
        let writer = match ArrowWriter::try_new(file, Arc::clone(&schema), Some(properties)) {
            Ok(writer) => writer,
            Err(error) => {
                std::fs::remove_file(&partial_path).ok(); // the writer error is the one worth reporting
                return Err(error).context("failed to create the QC companion writer");
            }
        };
        let (batches, batches_received) = std::sync::mpsc::sync_channel(QUEUED_BATCHES);
        let (emptied_sender, emptied) = std::sync::mpsc::channel();
        let contig = contig.to_string();
        let spawned = std::thread::Builder::new()
            .name("qc-companion".to_string())
            .spawn(move || write_batches(writer, batches_received, emptied_sender, &contig, &schema));
        let thread = match spawned {
            Ok(thread) => thread,
            Err(error) => {
                std::fs::remove_file(&partial_path).ok(); // the spawn error is the one worth reporting
                return Err(error).context("failed to start the QC companion writer thread");
            }
        };
        Ok(Self {
            path: path.to_path_buf(),
            partial_path,
            batch: RowBatch::default(),
            batches: Some(batches),
            emptied,
            thread: Some(thread),
            alt_text: String::new(),
            rows_appended: 0,
            finished: false,
        })
    }

    /// Validates the whole site before buffering any of it, so an error never leaves half a site.
    pub(crate) fn append_site(
        &mut self,
        site: &SiteMeta,
        sample_ids: &[u32],
        masked: &[MaskedCell],
    ) -> Result<()> {
        let one_based_position = site
            .start
            .checked_add(1)
            .and_then(|position| u32::try_from(position).ok())
            .ok_or_else(|| anyhow!("site start {} does not fit a 1-based u32 position", site.start))?;
        let ref_text = std::str::from_utf8(&site.ref_allele)
            .context("REF allele is not valid UTF-8")?;
        self.alt_text.clear();
        for (index, alt_allele) in site.alt_alleles.iter().enumerate() {
            if index > 0 {
                self.alt_text.push(',');
            }
            self.alt_text.push_str(std::str::from_utf8(alt_allele).context("ALT allele is not valid UTF-8")?);
        }
        for cell in masked {
            if cell.position >= sample_ids.len() {
                bail!(
                    "masked cell position {} is past the {} selected samples",
                    cell.position,
                    sample_ids.len()
                );
            }
        }

        let mut remaining = masked;
        while !remaining.is_empty() {
            let room = BATCH_ROWS.saturating_sub(self.batch.rows()).max(1);
            let (now, later) = remaining.split_at(room.min(remaining.len()));
            self.batch.push_site(one_based_position, ref_text, &self.alt_text, sample_ids, now);
            if self.batch.rows() >= BATCH_ROWS {
                self.send_batch()?;
            }
            remaining = later;
        }
        self.rows_appended += masked.len() as u64;
        Ok(())
    }

    fn send_batch(&mut self) -> Result<()> {
        let next = self.emptied.try_recv().unwrap_or_default();
        let full = std::mem::replace(&mut self.batch, next);
        let Some(batches) = &self.batches else {
            bail!("QC companion writer is already closed");
        };
        if batches.send(full).is_ok() {
            return Ok(());
        }
        // The thread only stops receiving early when it has an error to report.
        Err(match self.join_writer() {
            Ok(_) => anyhow!("the QC companion writer thread stopped early"),
            Err(error) => error,
        })
    }

    /// Closing the channel lets the thread drain what is queued and hand back the Parquet writer.
    fn join_writer(&mut self) -> Result<ArrowWriter<File>> {
        self.batches = None;
        let thread = self.thread.take().ok_or_else(|| anyhow!("QC companion writer is already closed"))?;
        thread.join().map_err(|_| anyhow!("the QC companion writer thread panicked"))?
    }

    pub(crate) fn finish(mut self) -> Result<u64> {
        if self.batch.rows() > 0 {
            self.send_batch()?;
        }
        let writer = self.join_writer()?;
        writer.close().context("failed to close the QC companion")?;
        std::fs::rename(&self.partial_path, &self.path).with_context(|| {
            format!("failed to rename {} to {}", self.partial_path.display(), self.path.display())
        })?;
        self.finished = true;
        Ok(self.rows_appended)
    }
}

impl Drop for QcLogWriter {
    fn drop(&mut self) {
        self.batches = None;
        if let Some(thread) = self.thread.take() {
            // The companion is being abandoned, so the thread's own error or panic no longer matters.
            thread.join().ok();
        }
        if !self.finished {
            // A cleanup failure must not mask the error that got us here.
            std::fs::remove_file(&self.partial_path).ok();
        }
    }
}

/// Run when a QC export starts, so a failed run cannot leave the previous run's companion beside
/// its new main output.
pub(crate) fn remove_stale_companion(companion: &Path) -> Result<()> {
    match std::fs::remove_file(companion) {
        Err(error) if error.kind() != std::io::ErrorKind::NotFound => Err(error)
            .with_context(|| format!("failed to remove the previous companion {}", companion.display())),
        _ => Ok(()),
    }
}

/// `<output>.qc.parquet`; for PLINK and PGEN, whose `--output` is a prefix, `<prefix>.qc.parquet`.
pub(crate) fn qc_companion_path(format: ExportFormat, output: &Path) -> PathBuf {
    // Collecting the components drops a trailing separator, so `run.vcz/` gets its companion beside it.
    let stem = match format {
        ExportFormat::Plink => plink_encoder::plink_prefix(output),
        ExportFormat::Pgen => pgen_encoder::pgen_prefix(output),
        _ => output.components().collect(),
    };
    let mut name = stem.into_os_string();
    name.push(".qc.parquet");
    PathBuf::from(name)
}

pub(crate) struct QcState {
    thresholds: QcThresholds,
    sample_ids: Vec<u32>,
    masked: Vec<MaskedCell>,
    log: QcLogWriter,
}

impl QcState {
    /// `sample_ids` holds the store `sample_idx` of each emitted sample, in call order.
    pub(crate) fn create(
        companion: &Path,
        contig: &str,
        thresholds: QcThresholds,
        sample_ids: Vec<u32>,
        rows_per_group: usize,
    ) -> Result<Self> {
        Ok(Self {
            thresholds,
            sample_ids,
            masked: Vec::new(),
            log: QcLogWriter::create(companion, contig, thresholds, rows_per_group)?,
        })
    }

    /// Closes the companion; dropping the state without this leaves no companion behind.
    pub(crate) fn finish(self) -> Result<u64> {
        self.log.finish()
    }

    pub(crate) fn apply(&mut self, site: &SiteMeta, calls: &mut [Call]) -> Result<()> {
        anyhow::ensure!(
            calls.len() == self.sample_ids.len(),
            "QC: the record has {} calls but {} samples were selected",
            calls.len(),
            self.sample_ids.len()
        );
        mask_calls(calls, self.thresholds, &mut self.masked);
        if self.masked.is_empty() {
            return Ok(());
        }
        self.log.append_site(site, &self.sample_ids, &self.masked)
    }
}

/// Masks each site before the writer recounts AC/AN/AF; with `qc` `None` it passes sites through.
/// The state is borrowed so a `--regions-file` run can log all its regions to one companion.
pub(crate) struct QcSource<'a, S> {
    inner: S,
    qc: Option<&'a mut QcState>,
}

impl<'a, S> QcSource<'a, S> {
    pub(crate) fn new(inner: S, qc: Option<&'a mut QcState>) -> Self {
        Self { inner, qc }
    }
}

impl<S: SiteSource> SiteSource for QcSource<'_, S> {
    fn next_site(&mut self) -> Option<Result<(SiteMeta, Vec<Call>)>> {
        let item = self.inner.next_site()?;
        let Some(state) = self.qc.as_deref_mut() else {
            return Some(item);
        };
        Some(item.and_then(|(site, mut calls)| {
            state.apply(&site, &mut calls)?;
            Ok((site, calls))
        }))
    }

    fn sidecar(&self) -> &SidecarRow {
        self.inner.sidecar()
    }
}

impl<S: SiteSource> Iterator for QcSource<'_, S> {
    type Item = Result<(SiteMeta, Vec<Call>)>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_site()
    }
}

fn read_part_metadata(path: &Path) -> Result<ParquetMetaData> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    ParquetMetaDataReader::new()
        .with_page_index_policy(PageIndexPolicy::Skip)
        .parse_and_finish(&file)
        .with_context(|| format!("failed to read the parquet footer of {}", path.display()))
}

fn thresholds_from_metadata(entries: &[KeyValue]) -> Result<QcThresholds> {
    let value = |key: &str| -> Result<&str> {
        entries
            .iter()
            .find(|entry| entry.key == key)
            .and_then(|entry| entry.value.as_deref())
            .ok_or_else(|| anyhow!("QC companion part has no {key} metadata"))
    };
    Ok(QcThresholds {
        min_dp: value("varoco.qc.min_dp")?.parse().context("varoco.qc.min_dp is not a u16")?,
        min_gq: value("varoco.qc.min_gq")?.parse().context("varoco.qc.min_gq is not a u8")?,
    })
}

/// Joins companion parts by copying row groups byte for byte, so ~10^11 rows are never re-encoded.
/// The output keeps part 0's key-value metadata; a part whose schema or metadata differs is an error.
pub(crate) fn concat_qc_parts(parts: &[PathBuf], output: &Path) -> Result<u64> {
    concat_qc_parts_within(parts, output, MAX_ROW_GROUPS)
}

fn concat_qc_parts_within(parts: &[PathBuf], output: &Path, max_row_groups: usize) -> Result<u64> {
    let first_path = parts.first().ok_or_else(|| anyhow!("no QC companion parts to join"))?;
    let mut part_metadata = Vec::with_capacity(parts.len());
    for path in parts {
        part_metadata.push(read_part_metadata(path)?);
    }
    let first = &part_metadata[0];
    let first_key_values = first.file_metadata().key_value_metadata();
    for (path, metadata) in parts.iter().zip(&part_metadata).skip(1) {
        if metadata.file_metadata().schema_descr().root_schema()
            != first.file_metadata().schema_descr().root_schema()
        {
            bail!("{} has a different schema than {}", path.display(), first_path.display());
        }
        if metadata.file_metadata().key_value_metadata() != first_key_values {
            bail!(
                "{} has different QC metadata (thresholds or version) than {}",
                path.display(),
                first_path.display()
            );
        }
    }
    let row_groups: usize = part_metadata.iter().map(ParquetMetaData::num_row_groups).sum();
    if row_groups > max_row_groups {
        bail!(
            "the {} QC companion parts hold {row_groups} row groups, past Parquet's cap of \
             {max_row_groups} per file; {} was not written",
            parts.len(),
            output.display()
        );
    }
    let first_entries = first_key_values.map(Vec::as_slice).unwrap_or_default();
    let properties = qc_writer_properties(thresholds_from_metadata(first_entries)?)
        .set_key_value_metadata(first_key_values.cloned())
        .build();

    let mut partial_name = output.as_os_str().to_os_string();
    partial_name.push(".partial");
    let partial_path = PathBuf::from(partial_name);
    let joined = write_joined_parts(parts, &part_metadata, &partial_path, properties).and_then(|rows| {
        std::fs::rename(&partial_path, output)
            .with_context(|| format!("failed to rename {} to {}", partial_path.display(), output.display()))?;
        Ok(rows)
    });
    if joined.is_err() {
        // A cleanup failure must not mask the error that got us here.
        std::fs::remove_file(&partial_path).ok();
    }
    joined
}

fn write_joined_parts(
    parts: &[PathBuf],
    part_metadata: &[ParquetMetaData],
    partial_path: &Path,
    properties: WriterProperties,
) -> Result<u64> {
    let first = part_metadata.first().ok_or_else(|| anyhow!("no QC companion parts to join"))?;
    let file = File::create(partial_path)
        .with_context(|| format!("failed to create {}", partial_path.display()))?;
    let mut writer = SerializedFileWriter::new(
        file,
        first.file_metadata().schema_descr().root_schema_ptr(),
        Arc::new(properties),
    )
    .context("failed to start the joined QC companion")?;
    let mut total_rows = 0u64;
    for (path, metadata) in parts.iter().zip(part_metadata) {
        let source = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
        for row_group in metadata.row_groups() {
            let mut row_group_writer = writer.next_row_group().context("failed to start a row group")?;
            for column in row_group.columns() {
                let close = ColumnCloseResult {
                    bytes_written: u64::try_from(column.compressed_size())
                        .context("negative column chunk size")?,
                    rows_written: u64::try_from(row_group.num_rows()).context("negative row count")?,
                    metadata: column.clone(),
                    bloom_filter: None,
                    column_index: None,
                    offset_index: None,
                };
                row_group_writer
                    .append_column(&source, close)
                    .with_context(|| format!("failed to copy a column chunk of {}", path.display()))?;
            }
            row_group_writer.close().context("failed to close a copied row group")?;
            total_rows += u64::try_from(row_group.num_rows()).context("negative row count")?;
        }
    }
    writer.close().context("failed to close the joined QC companion")?;
    Ok(total_rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Call;

    fn call(gt: (Option<u8>, Option<u8>), dp: Option<u16>, gq: Option<u8>) -> Call {
        Call { gt, dp, gq, rnc: ('.', '.') }
    }

    fn hom_ref(dp: Option<u16>, gq: Option<u8>) -> Call {
        call((Some(0), Some(0)), dp, gq)
    }

    #[test]
    fn masks_hom_ref_below_min_dp() {
        let mut calls = vec![hom_ref(Some(9), Some(30))];
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        assert_eq!(
            calls,
            vec![Call { gt: (None, None), dp: Some(9), gq: Some(30), rnc: ('.', '.') }]
        );
        assert_eq!(
            masked,
            vec![MaskedCell {
                position: 0,
                gt_before: (Some(0), Some(0)),
                fail_dp: true,
                fail_gq: false,
            }]
        );
    }

    #[test]
    fn threshold_values_pass() {
        let mut calls = vec![hom_ref(Some(10), Some(20))];
        let expected = calls.clone();
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        assert_eq!(calls, expected);
        assert!(masked.is_empty());
    }

    #[test]
    fn missing_dp_or_gq_fails() {
        let mut calls = vec![hom_ref(None, Some(99)), hom_ref(Some(50), None)];
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        let reasons: Vec<(usize, bool, bool)> = masked
            .iter()
            .map(|cell| (cell.position, cell.fail_dp, cell.fail_gq))
            .collect();
        assert_eq!(reasons, vec![(0, true, false), (1, false, true)]);
    }

    #[test]
    fn both_reasons_recorded() {
        let mut calls = vec![hom_ref(Some(3), Some(5))];
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        assert_eq!(masked.len(), 1);
        assert!(masked[0].fail_dp && masked[0].fail_gq);
    }

    #[test]
    fn half_call_is_masked() {
        let mut calls = vec![call((None, Some(1)), Some(2), Some(40))];
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        assert_eq!(calls[0].gt, (None, None));
        assert_eq!(masked.len(), 1);
        assert_eq!(masked[0].gt_before, (None, Some(1)));
    }

    #[test]
    fn already_missing_is_skipped() {
        let mut calls = vec![call((None, None), None, None)];
        let mut masked = Vec::new();
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        assert!(masked.is_empty());
        assert_eq!(calls[0], call((None, None), None, None));
    }

    #[test]
    fn positions_ascend_and_buffer_is_cleared() {
        let mut calls = vec![
            hom_ref(Some(30), Some(60)),
            hom_ref(Some(1), Some(60)),
            hom_ref(Some(30), Some(60)),
            hom_ref(Some(30), Some(1)),
        ];
        let mut masked = vec![MaskedCell {
            position: 99,
            gt_before: (Some(1), Some(1)),
            fail_dp: true,
            fail_gq: true,
        }];
        mask_calls(&mut calls, QcThresholds::default(), &mut masked);
        let positions: Vec<usize> = masked.iter().map(|cell| cell.position).collect();
        assert_eq!(positions, vec![1, 3]);
    }

    #[test]
    fn zero_thresholds_mask_only_missing() {
        let thresholds = QcThresholds { min_dp: 0, min_gq: 0 };
        let mut calls = vec![hom_ref(Some(0), Some(0)), hom_ref(None, Some(0))];
        let mut masked = Vec::new();
        mask_calls(&mut calls, thresholds, &mut masked);
        assert_eq!(calls[0].gt, (Some(0), Some(0)));
        let positions: Vec<usize> = masked.iter().map(|cell| cell.position).collect();
        assert_eq!(positions, vec![1]);
    }

    #[test]
    fn header_value_substitutes_thresholds() {
        assert_eq!(QcThresholds::default().header_value(), "min_dp=10,min_gq=20");
    }

    #[test]
    fn companion_path_strips_trailing_separator() {
        use crate::ExportFormat;
        assert_eq!(
            qc_companion_path(ExportFormat::Vcz, Path::new("out/run.vcz/")),
            PathBuf::from("out/run.vcz.qc.parquet")
        );
        assert_eq!(qc_companion_path(ExportFormat::Plink, Path::new("x/p.bed")), PathBuf::from("x/p.qc.parquet"));
        assert_eq!(qc_companion_path(ExportFormat::Pgen, Path::new("x/g.pgen")), PathBuf::from("x/g.qc.parquet"));
        assert_eq!(qc_companion_path(ExportFormat::Bcf, Path::new("a.bcf")), PathBuf::from("a.bcf.qc.parquet"));
    }

    use arrow::array::AsArray;
    use arrow::datatypes::UInt32Type;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    fn site(start: u64, ref_allele: &str, alt_alleles: &[&str]) -> SiteMeta {
        SiteMeta {
            start,
            end: start + ref_allele.len() as u64,
            ref_allele: ref_allele.as_bytes().to_vec(),
            alt_alleles: alt_alleles.iter().map(|alt| alt.as_bytes().to_vec()).collect(),
            ac: vec![0; alt_alleles.len()],
            af: vec![0.0; alt_alleles.len()],
            an: 0,
            monoallelic: false,
            qual: None,
        }
    }

    fn cell(position: usize, gt_before: (Option<u8>, Option<u8>), fail_dp: bool, fail_gq: bool) -> MaskedCell {
        MaskedCell { position, gt_before, fail_dp, fail_gq }
    }

    fn write_two_sites(path: &Path) -> Result<u64> {
        let mut writer = QcLogWriter::create(path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP)?;
        let sample_ids = [5, 7, 9];
        writer.append_site(
            &site(1000, "A", &["T"]),
            &sample_ids,
            &[
                cell(0, (Some(0), Some(0)), true, false),
                cell(2, (Some(0), Some(1)), false, true),
            ],
        )?;
        writer.append_site(
            &site(2000, "AC", &["A", "ACC"]),
            &sample_ids,
            &[cell(1, (None, Some(1)), true, true)],
        )?;
        writer.finish()
    }

    #[test]
    fn companion_round_trips_rows() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        assert_eq!(write_two_sites(&path).unwrap(), 3);
        assert!(!directory.path().join("qc.parquet.partial").exists());

        let reader = ParquetRecordBatchReaderBuilder::try_new(File::open(&path).unwrap())
            .unwrap()
            .build()
            .unwrap();
        let batches: Vec<RecordBatch> = reader.map(|batch| batch.unwrap()).collect();
        let batch = arrow::compute::concat_batches(&qc_schema(), &batches).unwrap();
        let strings = |index: usize| -> Vec<String> {
            batch.column(index).as_string::<i32>().iter().map(|value| value.unwrap().to_string()).collect()
        };
        let numbers = |index: usize| -> Vec<u32> {
            batch.column(index).as_primitive::<UInt32Type>().values().to_vec()
        };
        let flags = |index: usize| -> Vec<bool> { batch.column(index).as_boolean().iter().map(|v| v.unwrap()).collect() };
        assert_eq!(strings(0), vec!["chr19"; 3]);
        assert_eq!(numbers(1), vec![1001, 1001, 2001]);
        assert_eq!(strings(2), vec!["A", "A", "AC"]);
        assert_eq!(strings(3), vec!["T", "T", "A,ACC"]);
        assert_eq!(numbers(4), vec![5, 9, 7]);
        assert_eq!(strings(5), vec!["0/0", "0/1", "./1"]);
        assert_eq!(flags(6), vec![true, false, true]);
        assert_eq!(flags(7), vec![false, true, true]);
    }

    #[test]
    fn companion_encoding_and_metadata() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        write_two_sites(&path).unwrap();

        let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&path).unwrap()).unwrap();
        let metadata = builder.metadata();
        let column = metadata.row_group(0).column(4);
        assert_eq!(column.column_path().string(), "sample_idx");
        assert!(column.encodings().any(|encoding| encoding == Encoding::DELTA_BINARY_PACKED));
        assert_eq!(column.dictionary_page_offset(), None);
        assert!(matches!(column.compression(), Compression::ZSTD(_)));

        let entries = metadata.file_metadata().key_value_metadata().unwrap();
        let value = |key: &str| {
            entries.iter().find(|entry| entry.key == key).and_then(|entry| entry.value.clone())
        };
        assert_eq!(value("varoco.qc.min_dp").as_deref(), Some("10"));
        assert_eq!(value("varoco.qc.min_gq").as_deref(), Some("20"));
        assert_eq!(value("varoco.version").as_deref(), Some(env!("VAROCO_BUILD_VERSION")));
        assert_no_page_index(&path);
    }

    fn assert_no_page_index(path: &Path) {
        let metadata = read_part_metadata(path).unwrap();
        for column in metadata.row_groups().iter().flat_map(|row_group| row_group.columns()) {
            assert_eq!(column.offset_index_offset(), None, "{}", column.column_path());
            assert_eq!(column.column_index_offset(), None, "{}", column.column_path());
        }
    }

    #[test]
    fn small_stores_keep_the_minimum_row_group() {
        assert_eq!(rows_per_group(5_000, 12_724), 1_048_576);
    }

    #[test]
    fn every_cell_fits_the_full_row_groups() {
        let cells = 100_000usize * 50_000_000;
        let rows = rows_per_group(100_000, 50_000_000);
        assert!(rows * 16_384 >= cells, "{rows} rows per group");
        assert!(rows > 1_048_576);
    }

    #[test]
    fn empty_companion_has_the_schema() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        let writer = QcLogWriter::create(&path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP).unwrap();
        assert_eq!(writer.finish().unwrap(), 0);

        let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&path).unwrap()).unwrap();
        assert_eq!(builder.metadata().file_metadata().num_rows(), 0);
        assert_eq!(builder.schema().fields(), qc_schema().fields());
    }

    #[test]
    fn dropped_writer_leaves_no_companion() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        let mut writer = QcLogWriter::create(&path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP).unwrap();
        writer
            .append_site(&site(1000, "A", &["T"]), &[5], &[cell(0, (Some(0), Some(0)), true, false)])
            .unwrap();
        drop(writer);
        assert!(!path.exists());
        assert!(!directory.path().join("qc.parquet.partial").exists());
    }

    #[test]
    fn rejects_position_past_sample_ids() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        let mut writer = QcLogWriter::create(&path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP).unwrap();
        let result = writer.append_site(
            &site(1000, "A", &["T"]),
            &[5, 7, 9],
            &[cell(3, (Some(0), Some(0)), true, false)],
        );
        assert!(result.is_err());
    }

    /// A site that straddles a batch boundary is written to both batches with its own POS/REF/ALT.
    #[test]
    fn a_site_split_across_batches_keeps_its_rows() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        let sample_ids: Vec<u32> = (0..BATCH_ROWS as u32 + 3).collect();
        let every_sample: Vec<MaskedCell> =
            (0..sample_ids.len()).map(|position| cell(position, (Some(0), Some(0)), true, false)).collect();
        let mut writer = QcLogWriter::create(&path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP).unwrap();
        writer.append_site(&site(1000, "A", &["T"]), &sample_ids, &every_sample[..2]).unwrap();
        writer.append_site(&site(2000, "AC", &["A"]), &sample_ids, &every_sample).unwrap();
        assert_eq!(writer.finish().unwrap(), 2 + every_sample.len() as u64);

        let rows = read_rows(&path);
        assert_eq!(rows.len(), 2 + every_sample.len());
        assert_eq!(rows[..2], [(1001, 0, "0/0".to_string()), (1001, 1, "0/0".to_string())]);
        let second_site: Vec<(u32, u32)> = rows[2..].iter().map(|(pos, sample, _)| (*pos, *sample)).collect();
        let expected: Vec<(u32, u32)> = sample_ids.iter().map(|&sample| (2001, sample)).collect();
        assert_eq!(second_site, expected);
    }

    #[test]
    fn a_failed_rename_leaves_no_partial() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("qc.parquet");
        // A non-empty directory at the final path makes the rename fail.
        std::fs::create_dir(&path).unwrap();
        std::fs::write(path.join("occupied"), b"").unwrap();
        let mut writer = QcLogWriter::create(&path, "chr19", QcThresholds::default(), MIN_ROWS_PER_GROUP).unwrap();
        writer.append_site(&site(1000, "A", &["T"]), &[5], &[cell(0, (Some(0), Some(0)), true, false)]).unwrap();
        let error = writer.finish().unwrap_err();
        assert!(error.to_string().contains("failed to rename"), "{error:#}");
        assert!(!directory.path().join("qc.parquet.partial").exists());
    }

    /// Every write to `/dev/full` fails, so the writer thread errors as soon as it reaches the file.
    #[cfg(target_os = "linux")]
    fn writer_on_a_full_device(directory: &Path) -> QcLogWriter {
        let path = directory.join("qc.parquet");
        std::os::unix::fs::symlink("/dev/full", directory.join("qc.parquet.partial")).unwrap();
        QcLogWriter::create(&path, "chr19", QcThresholds::default(), 1_024).unwrap()
    }

    #[cfg(target_os = "linux")]
    fn full_batch() -> (Vec<u32>, Vec<MaskedCell>) {
        let sample_ids: Vec<u32> = (0..BATCH_ROWS as u32).collect();
        let cells = (0..sample_ids.len()).map(|position| cell(position, (Some(0), Some(1)), true, false)).collect();
        (sample_ids, cells)
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn a_writer_thread_error_surfaces_at_append() {
        let directory = tempfile::tempdir().unwrap();
        let mut writer = writer_on_a_full_device(directory.path());
        let (sample_ids, cells) = full_batch();
        let error = (0..64)
            .find_map(|index| writer.append_site(&site(1000 + index, "A", &["T"]), &sample_ids, &cells).err())
            .expect("the writer thread's error never reached append_site");
        let message = format!("{error:#}");
        assert!(message.contains("failed to write a QC companion batch"), "{message}");
        assert!(message.contains("No space left on device"), "{message}");
        assert!(writer.finish().is_err());
        assert!(std::fs::symlink_metadata(directory.path().join("qc.parquet.partial")).is_err());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn a_writer_thread_error_surfaces_at_finish() {
        let directory = tempfile::tempdir().unwrap();
        let mut writer = writer_on_a_full_device(directory.path());
        let (sample_ids, cells) = full_batch();
        writer.append_site(&site(1000, "A", &["T"]), &sample_ids, &cells).unwrap();
        let message = format!("{:#}", writer.finish().unwrap_err());
        assert!(message.contains("failed to write a QC companion batch"), "{message}");
        assert!(message.contains("No space left on device"), "{message}");
        assert!(std::fs::symlink_metadata(directory.path().join("qc.parquet.partial")).is_err());
        assert!(!directory.path().join("qc.parquet").exists());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn a_failed_close_leaves_no_partial() {
        let directory = tempfile::tempdir().unwrap();
        let mut writer = writer_on_a_full_device(directory.path());
        writer.append_site(&site(1000, "A", &["T"]), &[5], &[cell(0, (Some(0), Some(0)), true, false)]).unwrap();
        let error = writer.finish().unwrap_err();
        assert!(error.to_string().contains("failed to close"), "{error:#}");
        assert!(std::fs::symlink_metadata(directory.path().join("qc.parquet.partial")).is_err());
    }

    fn read_rows(path: &Path) -> Vec<(u32, u32, String)> {
        let reader = ParquetRecordBatchReaderBuilder::try_new(File::open(path).unwrap())
            .unwrap()
            .build()
            .unwrap();
        let mut rows = Vec::new();
        for batch in reader {
            let batch = batch.unwrap();
            let positions = batch.column(1).as_primitive::<UInt32Type>();
            let samples = batch.column(4).as_primitive::<UInt32Type>();
            let genotypes = batch.column(5).as_string::<i32>();
            for row in 0..batch.num_rows() {
                rows.push((positions.value(row), samples.value(row), genotypes.value(row).to_string()));
            }
        }
        rows
    }

    fn write_part(path: &Path, thresholds: QcThresholds, sites: &[(u64, &[u32])]) {
        let mut writer = QcLogWriter::create(path, "chr19", thresholds, MIN_ROWS_PER_GROUP).unwrap();
        for (start, sample_ids) in sites {
            let masked: Vec<MaskedCell> = (0..sample_ids.len())
                .map(|position| cell(position, (Some(0), Some(1)), true, false))
                .collect();
            writer.append_site(&site(*start, "A", &["T"]), sample_ids, &masked).unwrap();
        }
        writer.finish().unwrap();
    }

    fn footer_metadata(path: &Path) -> parquet::file::metadata::ParquetMetaData {
        ParquetRecordBatchReaderBuilder::try_new(File::open(path).unwrap()).unwrap().metadata().as_ref().clone()
    }

    #[test]
    fn concat_skips_nothing_and_tolerates_empty_parts() {
        let directory = tempfile::tempdir().unwrap();
        let part_a = directory.path().join("a.parquet");
        let part_b = directory.path().join("b.parquet");
        let part_c = directory.path().join("c.parquet");
        let output = directory.path().join("joined.parquet");
        write_part(&part_a, QcThresholds::default(), &[(100, &[1, 2])]);
        write_part(&part_b, QcThresholds::default(), &[]);
        write_part(&part_c, QcThresholds::default(), &[(200, &[3]), (300, &[4, 5])]);

        let total = concat_qc_parts(&[part_a.clone(), part_b, part_c.clone()], &output).unwrap();
        assert_eq!(total, 5);
        assert!(!directory.path().join("joined.parquet.partial").exists());

        let mut expected = read_rows(&part_a);
        expected.extend(read_rows(&part_c));
        assert_eq!(read_rows(&output), expected);
        assert_eq!(read_rows(&output).len(), 5);

        let joined = footer_metadata(&output);
        let first = footer_metadata(&part_a);
        assert_eq!(joined.file_metadata().num_rows(), 5);
        assert_eq!(joined.file_metadata().key_value_metadata(), first.file_metadata().key_value_metadata());
        assert_eq!(joined.file_metadata().schema_descr().root_schema(), first.file_metadata().schema_descr().root_schema());
        let column = joined.row_group(0).column(4);
        assert!(column.encodings().any(|encoding| encoding == Encoding::DELTA_BINARY_PACKED));
        assert_eq!(column.dictionary_page_offset(), None);
        assert!(matches!(column.compression(), Compression::ZSTD(_)));
        assert_no_page_index(&output);
    }

    #[test]
    fn concat_refuses_more_row_groups_than_the_cap_before_writing() {
        let directory = tempfile::tempdir().unwrap();
        let part_a = directory.path().join("a.parquet");
        let part_b = directory.path().join("b.parquet");
        let output = directory.path().join("joined.parquet");
        write_part(&part_a, QcThresholds::default(), &[(100, &[1])]);
        write_part(&part_b, QcThresholds::default(), &[(200, &[2])]);
        let parts = [part_a, part_b];

        let error = concat_qc_parts_within(&parts, &output, 1).unwrap_err();
        assert!(error.to_string().contains("cap of 1"), "{error}");
        assert!(!output.exists());
        assert!(!directory.path().join("joined.parquet.partial").exists());
        assert_eq!(concat_qc_parts_within(&parts, &output, 2).unwrap(), 2);
    }

    #[test]
    fn concat_rejects_mismatched_thresholds() {
        let directory = tempfile::tempdir().unwrap();
        let part_a = directory.path().join("a.parquet");
        let part_b = directory.path().join("b.parquet");
        let output = directory.path().join("joined.parquet");
        write_part(&part_a, QcThresholds { min_dp: 10, min_gq: 20 }, &[(100, &[1])]);
        write_part(&part_b, QcThresholds { min_dp: 11, min_gq: 20 }, &[(200, &[2])]);

        assert!(concat_qc_parts(&[part_a, part_b], &output).is_err());
        assert!(!output.exists());
        assert!(!directory.path().join("joined.parquet.partial").exists());
    }

    #[test]
    fn concat_rejects_no_parts() {
        let directory = tempfile::tempdir().unwrap();
        let output = directory.path().join("joined.parquet");
        assert!(concat_qc_parts(&[], &output).is_err());
        assert!(!output.exists());
    }
}
