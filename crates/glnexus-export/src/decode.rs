//! Columnar genotype block decoder: parquet -> Call structs.

use anyhow::{Context, Result};
use arrow::array::{
    Array, ArrayRef, BinaryArray, BooleanArray, FixedSizeListArray, Float64Array, Int32Array,
    ListArray, UInt16Array, UInt32Array, UInt64Array,
};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use glnexus_storage::{dp_gq_packed, rnc_packed};
use parquet::arrow::arrow_reader::statistics::StatisticsConverter;
use parquet::arrow::arrow_reader::{ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder};
use parquet::arrow::ProjectionMask;
use std::sync::Arc;

use crate::region::RegionFilter;
use crate::samples::{BlockProjection, SampleSelection};
use crate::store_dir::StoreDir;
use crate::{Call, CallFields, SiteMeta};

/// Describes the block layout of a `genotypes_columnar` parquet file, inferred
/// from its schema by scanning `gt_block_0`, `gt_block_1`, … until the name is
/// absent.
#[derive(Debug)]
pub struct BlockLayout {
    pub num_samples: usize,
    pub block_sizes: Vec<usize>,
}

/// Rows per Arrow decode batch, derived from how wide the store is.
///
/// Peak export RSS is set by the parquet->Arrow decode of the wide block columns and scales with
/// `batch_rows * num_samples`, NOT with how many rows the export emits: the block columns are
/// `List<u16>` (`List<List<i32>>` in the sidecar), so parquet carries a repetition AND a definition
/// level per value on top of the values. Gated on the 80k-sample chr21 store over
/// chr21:5010001-5400000 (95431 sites): arrow-rs's default 1024 rows/batch peaked at 4.36 GiB
/// (12.50 GiB with `--liftover-fields`); the 100 rows/batch this picks at that width peaked at
/// 1.07 GiB (3.34 GiB) with byte-identical output and a slightly SHORTER wall clock. Holding the
/// product near a constant keeps peak RSS roughly flat across store widths. The ceiling is
/// arrow-rs's own default, so stores narrower than ~7.8k samples decode exactly as before.
///
/// The floor is not free real estate: an empty-region export already costs ~0.5 GiB (~0.8 GiB with
/// the sidecar) parsing 3082 row groups x 245 columns of footer metadata, which no batch size
/// touches. Netting that out, the part this actually controls fell 4.7x.
fn adaptive_batch_rows(num_samples: usize) -> usize {
    const TARGET_VALUES_PER_BATCH: usize = 8_000_000;
    (TARGET_VALUES_PER_BATCH / num_samples.max(1)).clamp(64, 1024)
}

/// Infer a `BlockLayout` from a `genotypes_columnar` Arrow schema.
pub fn block_layout(schema: &arrow::datatypes::Schema) -> Result<BlockLayout> {
    let mut block_sizes = Vec::new();
    let mut i = 0usize;
    loop {
        let name = format!("gt_block_{}", i);
        let Ok(idx) = schema.index_of(&name) else {
            break;
        };
        let field = schema.field(idx);
        let len = match field.data_type() {
            arrow::datatypes::DataType::FixedSizeList(_, n) => *n as usize,
            other => anyhow::bail!("{} is {:?}, expected FixedSizeList", name, other),
        };
        block_sizes.push(len);
        i += 1;
    }
    if block_sizes.is_empty() {
        anyhow::bail!("genotypes_columnar has no gt_block_* columns");
    }
    Ok(BlockLayout {
        num_samples: block_sizes.iter().sum(),
        block_sizes,
    })
}

/// Retrieve a named `FixedSizeList<UInt16>` column and return a reference to its
/// flat values array together with the list element length (samples per block).
fn block_u16<'a>(
    batch: &'a RecordBatch,
    prefix: &str,
    block: usize,
) -> Result<(&'a UInt16Array, usize)> {
    let name = format!("{}{}", prefix, block);
    let col = batch
        .column_by_name(&name)
        .with_context(|| format!("missing {}", name))?;
    let list = col
        .as_any()
        .downcast_ref::<FixedSizeListArray>()
        .with_context(|| format!("{} not FixedSizeList", name))?;
    let len = list.value_length() as usize;
    let values = list
        .values()
        .as_any()
        .downcast_ref::<UInt16Array>()
        .with_context(|| format!("{} values not UInt16", name))?;
    Ok((values, len))
}

/// GQ as GLnexus emits it: missing when either haplotype is OverlappingVariants (`O`) or
/// UnphasedVariants (`U`) (genotyper.cc:841-846). The store keeps the record's GQ there, so
/// the censor happens on decode, where every format and the QC mask read it.
fn emitted_gq(gq: Option<u8>, rnc: (char, char)) -> Option<u8> {
    let censors = |reason: char| reason == 'O' || reason == 'U';
    if censors(rnc.0) || censors(rnc.1) { None } else { gq }
}

/// Decode all sample `Call`s for a single site (`row`) from a `genotypes_columnar`
/// `RecordBatch`.  The `layout` must have been derived from the batch's schema via
/// `block_layout`. The liftover AD/PL/SB fields are NOT part of a `Call`: they live in the
/// reader's reused [`SidecarRow`], indexed by the same sample position this produces.
pub fn decode_calls(batch: &RecordBatch, row: usize, layout: &BlockLayout) -> Result<Vec<Call>> {
    let mut calls = Vec::with_capacity(layout.num_samples);
    for (block, &size) in layout.block_sizes.iter().enumerate() {
        let (gt, glen) = block_u16(batch, "gt_block_", block)?;
        let (dpgq, dpgq_len) = block_u16(batch, "dp_gq_block_", block)?;
        let (rnc, rnc_len) = block_u16(batch, "rnc_block_", block)?;
        anyhow::ensure!(
            dpgq_len == glen && rnc_len == glen,
            "block {block}: gt/dp_gq/rnc value_length mismatch ({glen}/{dpgq_len}/{rnc_len})"
        );
        let base = row * glen;
        for offset in 0..size {
            let g = gt.value(base + offset);
            let a0 = (g & 0xFF) as u8;
            let a1 = (g >> 8) as u8;
            let (dp, gq) = dp_gq_packed::unpack(dpgq.value(base + offset));
            let (r0, r1) = rnc_packed::unpack(rnc.value(base + offset));
            calls.push(Call {
                gt: (allele(a0), allele(a1)),
                dp,
                gq: emitted_gq(gq, (r0, r1)),
                rnc: (r0, r1),
            });
        }
    }
    Ok(calls)
}

/// Projection-aware [`decode_calls`]: decodes ONLY the samples named by `projection`, in ascending
/// store order. `batch` may legitimately be missing any block column the projection excluded, so
/// this never walks blocks sequentially — it visits exactly `projection.blocks`.
///
/// The returned `Call`s are indexed by the running SELECTED position, which is also how the
/// reader's [`SidecarRow`] is filled under a projection.
pub(crate) fn decode_calls_projected(
    batch: &RecordBatch,
    row: usize,
    projection: &BlockProjection,
) -> Result<Vec<Call>> {
    let mut calls = Vec::with_capacity(projection.num_selected());
    for (block, offsets) in &projection.blocks {
        let (gt, gt_len) = block_u16(batch, "gt_block_", *block)?;
        let (dpgq, dpgq_len) = block_u16(batch, "dp_gq_block_", *block)?;
        let (rnc, rnc_len) = block_u16(batch, "rnc_block_", *block)?;
        anyhow::ensure!(
            dpgq_len == gt_len && rnc_len == gt_len,
            "block {block}: gt/dp_gq/rnc value_length mismatch ({gt_len}/{dpgq_len}/{rnc_len})"
        );
        let base = row * gt_len;
        for &offset in offsets {
            anyhow::ensure!(
                offset < gt_len,
                "block {block}: selected offset {offset} exceeds block width {gt_len}"
            );
            let packed_gt = gt.value(base + offset);
            let (dp, gq) = dp_gq_packed::unpack(dpgq.value(base + offset));
            let (rnc0, rnc1) = rnc_packed::unpack(rnc.value(base + offset));
            calls.push(Call {
                gt: (allele((packed_gt & 0xFF) as u8), allele((packed_gt >> 8) as u8)),
                dp,
                gq: emitted_gq(gq, (rnc0, rnc1)),
                rnc: (rnc0, rnc1),
            });
        }
    }
    Ok(calls)
}

/// [`decode_calls_projected`] for a reader opened with [`CallFields::GenotypeOnly`], whose batches
/// carry no `dp_gq_block_*` or `rnc_block_*` column: DP and GQ decode as missing, RNC as `.`.
fn decode_genotypes_projected(
    batch: &RecordBatch,
    row: usize,
    projection: &BlockProjection,
) -> Result<Vec<Call>> {
    let mut calls = Vec::with_capacity(projection.num_selected());
    for (block, offsets) in &projection.blocks {
        let (gt, gt_len) = block_u16(batch, "gt_block_", *block)?;
        let base = row * gt_len;
        for &offset in offsets {
            anyhow::ensure!(
                offset < gt_len,
                "block {block}: selected offset {offset} exceeds block width {gt_len}"
            );
            let packed_gt = gt.value(base + offset);
            calls.push(Call {
                gt: (allele((packed_gt & 0xFF) as u8), allele((packed_gt >> 8) as u8)),
                dp: None,
                gq: None,
                rnc: ('.', '.'),
            });
        }
    }
    Ok(calls)
}

fn allele(byte: u8) -> Option<u8> {
    if byte == 0xFF { None } else { Some(byte) }
}

/// One `format_fields` row's slots for one field, flat.
///
/// Replaces `Vec<Option<Vec<Option<i32>>>>`, which cost one heap allocation per sample per field
/// in the decode and a second when `decode_calls` cloned it into each `Call` — about 571 million
/// allocations over a 190 M-cell region, measured at 69% of all reader time.
///
/// Both `Option` layers survive deliberately. An absent field and a present-but-empty one encode
/// to different BCF bytes (`bcf_encoder.rs:264-287`: absent writes one MISSING then end-of-vector
/// padding, empty writes padding for the whole width), and a null slot encodes as BCF's MISSING
/// bit pattern rather than as any in-band integer.
pub(crate) struct FlatSidecarField {
    /// `sample_count + 1` entries; sample `s` occupies `values[offsets[s]..offsets[s + 1]]`.
    offsets: Vec<u32>,
    values: Vec<Option<i32>>,
    /// `false` where the field was absent for that sample.
    present: Vec<bool>,
    /// The field is missing from this sidecar entirely, or the run carries no sidecar. Short-
    /// circuits `get` so the non-liftover paths pay nothing per row and an older AD-only sidecar
    /// keeps working instead of erroring on a missing `pl_block_0`.
    absent: bool,
}

impl FlatSidecarField {
    pub(crate) fn new(sample_count: usize) -> Self {
        let mut field = Self {
            offsets: Vec::with_capacity(sample_count + 1),
            values: Vec::new(),
            present: Vec::with_capacity(sample_count),
            absent: false,
        };
        field.clear(sample_count);
        field
    }

    /// Reset for a new row, keeping the allocations and lifting any previous absent mark.
    pub(crate) fn clear(&mut self, sample_count: usize) {
        self.offsets.clear();
        self.offsets.reserve(sample_count + 1);
        self.offsets.push(0);
        self.values.clear();
        self.present.clear();
        self.present.reserve(sample_count);
        self.absent = false;
    }

    pub(crate) fn mark_absent(&mut self) {
        self.absent = true;
    }

    pub(crate) fn is_absent(&self) -> bool {
        self.absent
    }

    pub(crate) fn push_absent(&mut self) {
        self.present.push(false);
        self.offsets.push(self.values.len() as u32);
    }

    pub(crate) fn push_slots(&mut self, slots: impl Iterator<Item = Option<i32>>) {
        self.values.extend(slots);
        self.present.push(true);
        self.offsets.push(self.values.len() as u32);
    }

    /// Exactly what `Call.ad.as_deref()` returned before this type existed.
    pub(crate) fn get(&self, sample: usize) -> Option<&[Option<i32>]> {
        if self.absent {
            return None;
        }
        if !self.present.get(sample).copied().unwrap_or(false) {
            return None;
        }
        let start = *self.offsets.get(sample)? as usize;
        let end = *self.offsets.get(sample + 1)? as usize;
        self.values.get(start..end)
    }

    pub(crate) fn len(&self) -> usize {
        self.present.len()
    }

    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.present.is_empty()
    }
}

/// The three liftover fields of one `format_fields` row.
pub(crate) struct SidecarRow {
    pub(crate) ad: FlatSidecarField,
    pub(crate) pl: FlatSidecarField,
    pub(crate) sb: FlatSidecarField,
}

impl SidecarRow {
    pub(crate) fn new(sample_count: usize) -> Self {
        Self {
            ad: FlatSidecarField::new(sample_count),
            pl: FlatSidecarField::new(sample_count),
            sb: FlatSidecarField::new(sample_count),
        }
    }

    /// Reset every field for a new row, keeping the allocations.
    pub(crate) fn clear(&mut self, sample_count: usize) {
        self.ad.clear(sample_count);
        self.pl.clear(sample_count);
        self.sb.clear(sample_count);
    }

    /// The run has no sidecar, or `--liftover-fields` is off: every lookup is `None`, at no
    /// per-sample cost.
    pub(crate) fn mark_all_absent(&mut self) {
        self.ad.mark_absent();
        self.pl.mark_absent();
        self.sb.mark_absent();
    }

    /// Every field must be absent or carry exactly one entry per call.
    ///
    /// While AD/PL/SB lived inside `Call` a misalignment was unrepresentable; now that they arrive
    /// beside the calls, a short or foreign row would render MISSING for the affected samples with
    /// no error and no gate failure. Each consumer checks where calls and sidecar MEET rather than
    /// the reader checking its own output: a per-reader check still passes when one sharded
    /// worker's calls are paired with another worker's sidecar, which is exactly the mix-up a
    /// parallel Pass 2 makes possible.
    pub(crate) fn ensure_aligned(&self, calls: usize, consumer: &str) -> Result<()> {
        for (key, field) in [("AD", &self.ad), ("PL", &self.pl), ("SB", &self.sb)] {
            anyhow::ensure!(
                field.is_absent() || field.len() == calls,
                "{consumer}: the liftover sidecar's {key} carries {} samples but the record has \
                 {calls} calls -- the two do not describe the same samples",
                field.len(),
            );
        }
        Ok(())
    }
}

/// A source of `(SiteMeta, Vec<Call>)` sites that also LENDS the current site's liftover sidecar.
///
/// `std::iter::Iterator` cannot express this. `next(&mut self) -> Option<Self::Item>` must yield
/// an OWNED item, so a reader could only hand out its `SidecarRow` by cloning or `mem::take`ing
/// it -- either of which frees the reused buffers every row, reinstating exactly the per-cell
/// allocations this shape exists to remove. Splitting the advance (`next_site`, owned) from the
/// borrow (`sidecar`, by reference) keeps one buffer alive for the whole export: the owned item
/// ends the mutable borrow, so `sidecar()` borrow-checks in the caller's `while let` body.
///
/// [`PairedReader`] additionally keeps its `impl Iterator`, which the plink/pgen/gds paths consume
/// -- none of them reads the sidecar (all three reject `--liftover-fields`).
pub(crate) trait SiteSource {
    fn next_site(&mut self) -> Option<Result<(SiteMeta, Vec<Call>)>>;
    /// The sidecar row belonging to the site most recently returned by `next_site`.
    fn sidecar(&self) -> &SidecarRow;
}

/// Lets the caller keep a source it lends to a writer, e.g. to `finish` a `QcSource` afterwards.
impl<S: SiteSource + ?Sized> SiteSource for &mut S {
    fn next_site(&mut self) -> Option<Result<(SiteMeta, Vec<Call>)>> {
        (**self).next_site()
    }

    fn sidecar(&self) -> &SidecarRow {
        (**self).sidecar()
    }
}

/// Decode one sidecar row of `field` (`ad`/`pl`/`sb`) into the GLOBAL per-sample vector.
///
/// The sidecar is written per sample block (`<field>_block_0`, `_block_1`, …, same boundaries as
/// the primary genotype matrix — see `sidecar_schema_with_block_size`), so this walks the blocks
/// in order and concatenates them. Blocks partition the samples, so the concatenation is exactly
/// the unblocked per-sample vector callers used to get, and every consumer downstream is
/// unchanged. Stops at the first missing block index, which is the block count.
fn decode_sidecar_row(
    batch: &RecordBatch,
    row: usize,
    field: &str,
) -> Result<Vec<Option<Vec<Option<i32>>>>> {
    let mut out: Vec<Option<Vec<Option<i32>>>> = Vec::new();
    let mut block_idx = 0usize;
    while let Some(column) = batch.column_by_name(&format!("{field}_block_{block_idx}")) {
        let block_col = column
            .as_any()
            .downcast_ref::<ListArray>()
            .with_context(|| format!("{field}_block_{block_idx} not List"))?;
        let per_sample = block_col.value(row);
        let per_sample = per_sample
            .as_any()
            .downcast_ref::<ListArray>()
            .with_context(|| format!("{field}_block_{block_idx} row inner not List"))?;
        out.reserve(per_sample.len());
        for i in 0..per_sample.len() {
            if per_sample.is_null(i) {
                out.push(None);
                continue;
            }
            let slots = per_sample.value(i);
            let slots = slots
                .as_any()
                .downcast_ref::<Int32Array>()
                .with_context(|| format!("{field} sample entry not Int32"))?;
            let vals: Vec<Option<i32>> = (0..slots.len())
                .map(|j| if slots.is_null(j) { None } else { Some(slots.value(j)) })
                .collect();
            out.push(Some(vals));
        }
        block_idx += 1;
    }
    if block_idx == 0 {
        anyhow::bail!("format_fields missing column: {field}_block_0");
    }
    Ok(out)
}

/// Whether a sidecar batch carries `field` at all (an older AD-only sidecar has no `pl`/`sb`).
pub fn sidecar_has_field(batch: &RecordBatch, field: &str) -> bool {
    batch.column_by_name(&format!("{field}_block_0")).is_some()
}

/// Projection-aware [`decode_sidecar_row`]: walks exactly `projection.blocks` rather than probing
/// `{field}_block_0`, `_1`, … sequentially, because a projected batch is missing every excluded
/// block's column. Returns one entry per SELECTED sample, in ascending store order.
pub(crate) fn decode_sidecar_row_projected(
    batch: &RecordBatch,
    row: usize,
    field: &str,
    projection: &BlockProjection,
) -> Result<Vec<Option<Vec<Option<i32>>>>> {
    let mut out: Vec<Option<Vec<Option<i32>>>> = Vec::with_capacity(projection.num_selected());
    for (block, offsets) in &projection.blocks {
        let name = format!("{field}_block_{block}");
        let column = batch
            .column_by_name(&name)
            .with_context(|| format!("format_fields missing column: {name}"))?;
        let block_column = column
            .as_any()
            .downcast_ref::<ListArray>()
            .with_context(|| format!("{name} not List"))?;
        let per_sample = block_column.value(row);
        let per_sample = per_sample
            .as_any()
            .downcast_ref::<ListArray>()
            .with_context(|| format!("{name} row inner not List"))?;
        for &offset in offsets {
            anyhow::ensure!(
                offset < per_sample.len(),
                "{name}: selected offset {offset} exceeds block width {}",
                per_sample.len()
            );
            if per_sample.is_null(offset) {
                out.push(None);
                continue;
            }
            let slots = per_sample.value(offset);
            let slots = slots
                .as_any()
                .downcast_ref::<Int32Array>()
                .with_context(|| format!("{field} sample entry not Int32"))?;
            out.push(Some(
                (0..slots.len())
                    .map(|slot| (!slots.is_null(slot)).then(|| slots.value(slot)))
                    .collect(),
            ));
        }
    }
    Ok(out)
}

/// Flat counterpart of [`decode_sidecar_row`] and [`decode_sidecar_row_projected`], writing into a
/// reused buffer instead of allocating a fresh `Vec` per sample. `projection` selects sample
/// blocks and offsets under `--samples-file`; `None` decodes every block in order. Appends to
/// `out` -- the caller `clear`s it first.
pub(crate) fn decode_sidecar_row_flat(
    batch: &RecordBatch,
    row: usize,
    field: &str,
    projection: Option<&BlockProjection>,
    out: &mut FlatSidecarField,
) -> Result<()> {
    match projection {
        Some(projection) => {
            for (block, offsets) in &projection.blocks {
                let name = format!("{field}_block_{block}");
                let column = batch
                    .column_by_name(&name)
                    .with_context(|| format!("format_fields missing column: {name}"))?;
                let block_column = column
                    .as_any()
                    .downcast_ref::<ListArray>()
                    .with_context(|| format!("{name} not List"))?;
                let per_sample = block_column.value(row);
                let per_sample = per_sample
                    .as_any()
                    .downcast_ref::<ListArray>()
                    .with_context(|| format!("{name} row inner not List"))?;
                for &offset in offsets {
                    anyhow::ensure!(
                        offset < per_sample.len(),
                        "{name}: selected offset {offset} exceeds block width {}",
                        per_sample.len()
                    );
                    if per_sample.is_null(offset) {
                        out.push_absent();
                        continue;
                    }
                    let slots = per_sample.value(offset);
                    let slots = slots
                        .as_any()
                        .downcast_ref::<Int32Array>()
                        .with_context(|| format!("{field} sample entry not Int32"))?;
                    out.push_slots(
                        (0..slots.len()).map(|slot| (!slots.is_null(slot)).then(|| slots.value(slot))),
                    );
                }
            }
        }
        None => {
            let mut block_idx = 0usize;
            while let Some(column) = batch.column_by_name(&format!("{field}_block_{block_idx}")) {
                let block_col = column
                    .as_any()
                    .downcast_ref::<ListArray>()
                    .with_context(|| format!("{field}_block_{block_idx} not List"))?;
                let per_sample = block_col.value(row);
                let per_sample = per_sample
                    .as_any()
                    .downcast_ref::<ListArray>()
                    .with_context(|| format!("{field}_block_{block_idx} row inner not List"))?;
                for i in 0..per_sample.len() {
                    if per_sample.is_null(i) {
                        out.push_absent();
                        continue;
                    }
                    let slots = per_sample.value(i);
                    let slots = slots
                        .as_any()
                        .downcast_ref::<Int32Array>()
                        .with_context(|| format!("{field} sample entry not Int32"))?;
                    out.push_slots(
                        (0..slots.len()).map(|slot| (!slots.is_null(slot)).then(|| slots.value(slot))),
                    );
                }
                block_idx += 1;
            }
            if block_idx == 0 {
                anyhow::bail!("format_fields missing column: {field}_block_0");
            }
        }
    }
    Ok(())
}

/// Whether a sidecar batch carries `field`, correct under column projection.
///
/// [`sidecar_has_field`] hardcodes `{field}_block_0`, which a projection legitimately removes when
/// block 0 holds no selected sample — returning `false` for a field that exists and silently
/// dropping PL/SB from the output. Probe the FIRST PROJECTED block instead.
pub(crate) fn sidecar_has_field_projected(
    batch: &RecordBatch,
    field: &str,
    projection: Option<&BlockProjection>,
) -> bool {
    match projection.and_then(BlockProjection::first_block_index) {
        Some(block) => batch.column_by_name(&format!("{field}_block_{block}")).is_some(),
        None => sidecar_has_field(batch, field),
    }
}

/// Decode one `format_fields` AD sidecar row into per-sample `Option<Vec<Option<i32>>>`: the
/// outer `None` means that sample has no AD data at all, an inner `None` slot is the BCF missing
/// `.` sentinel (e.g. a C++-censored REF depth).
///
/// This owning shape serves the GDS path's standalone sidecar scan (via
/// [`decode_ad_row_projected`]) and is the dense oracle the flat decode is gated against;
/// `PairedReader` fills a reused [`FlatSidecarField`] through [`decode_sidecar_row_flat`] instead.
pub fn decode_ad_row(batch: &RecordBatch, row: usize) -> Result<Vec<Option<Vec<Option<i32>>>>> {
    decode_sidecar_row(batch, row, "ad")
}

/// Decode one `format_fields` PL sidecar row's `pl` column (`List<List<Int32>>`, same shape as
/// `ad` -- schema from `glnexus_genotyper::columnar_genotyper::sidecar_schema()`) into per-sample
/// `Option<Vec<Option<i32>>>`: the outer `None` means that sample has no PL data at all (e.g. a
/// ref-fill sample -- PL has no ref-band source, so this is far more common than for `ad`), an
/// inner `None` slot is a unified-G genotype combination this sample's records never pushed a
/// value into. Mirrors [`decode_ad_row`] exactly (identical Arrow-level null handling).
///
/// Nothing in production reads PL this way any more -- `PairedReader::next()` calls
/// [`decode_sidecar_row_flat`] behind a [`sidecar_has_field_projected`] gate, which is what keeps
/// an older AD-only sidecar working. This survives as the dense oracle for the flat decode's
/// per-sample/per-slot null handling.
pub fn decode_pl_row(batch: &RecordBatch, row: usize) -> Result<Vec<Option<Vec<Option<i32>>>>> {
    decode_sidecar_row(batch, row, "pl")
}

/// Streaming counterpart to [`read_paired`]: yields `(SiteMeta, Vec<Call>)` one site at a
/// time, decoding BOTH `genotypes_columnar` (the site × sample `Call` matrix, the binding
/// ceiling at 50k–100k samples) AND `unified_sites` (one `SiteMeta` per site — multi-GB at
/// 20–50M variants) batch-by-batch. Only the current batch of each is resident, so neither
/// axis is fully materialized. The two files are globally positionally paired and coordinate
/// sorted, so the reader advances a cursor into each in lockstep; the per-row `(start, end)`
/// agreement check in `next()` catches any offset miscalculation. `expected_site_count()` is
/// derived from parquet metadata (no scan), keeping the up-front row-count check available.
pub struct PairedReader {
    layout: BlockLayout,
    geno_reader: ParquetRecordBatchReader,
    geno_batch: Option<RecordBatch>,
    geno_row: usize,
    site_reader: ParquetRecordBatchReader,
    site_batch: Vec<SiteMeta>,
    site_row: usize,
    running_index: usize,
    expected_sites: usize,
    /// Index of this reader's first site within the whole store. See `variant_offset()`.
    variant_offset: usize,
    /// Row counts of the row groups this reader covers, in order; cumulative-summed by
    /// `row_group_boundaries()` into local site-index boundaries. Empty for a region-filtered
    /// reader (`open_filtered`) and for the empty-shard branch of `open_range` -- in both cases
    /// the only restart point is local index 0, which the encoder already treats as a restart
    /// unconditionally (`written == 0`), so an empty list costs nothing.
    shard_row_group_rows: Vec<usize>,
    filter: Option<RegionFilter>,
    /// `Some` when `--samples-file` is active, and always under [`CallFields::GenotypeOnly`] (over
    /// every sample when there is no selection): decode only these blocks/offsets. The readers were
    /// opened with a matching `ProjectionMask`, so excluded columns are absent from every batch and
    /// the projected decode paths MUST be used.
    projection: Option<BlockProjection>,
    fields: CallFields,
    /// Optional AD sidecar (`format_fields.parquet`, `--liftover-fields`), opened only when the
    /// caller asked for it (`CallFields::Liftover`) and the file exists. `None` otherwise, in which case
    /// `sidecar_row` is marked wholly absent and no sidecar I/O happens at all.
    format_reader: Option<ParquetRecordBatchReader>,
    format_batch: Option<RecordBatch>,
    format_row: usize,
    /// The current site's AD/PL/SB, refilled in place by every `next()`. Lent out by
    /// [`SiteSource::sidecar`] rather than yielded, so its buffers survive the whole export.
    sidecar_row: SidecarRow,
    /// Samples this reader emits per row: the projection's selected count under `--samples-file`,
    /// otherwise the store's full width. Only `sidecar_row`'s per-row `reserve` uses it.
    emitted_sample_count: usize,
}

impl PairedReader {
    pub fn open(store: &StoreDir) -> Result<Self> {
        Self::open_range(store, None, CallFields::Standard, None)
    }

    /// Open over an optional contiguous row-group range `[start, start + count)` of
    /// `genotypes_columnar.parquet`. When `Some`, only those row groups are decoded and the
    /// `unified_sites` read is restricted to the matching global row range via
    /// `with_offset`/`with_limit` (which skip skipped rows at the page level — a shard reads
    /// only its own sites, not the whole file then a slice). Because sites and genotype rows
    /// are globally positionally paired, sharding across disjoint ranges and concatenating the
    /// per-shard BCFs in order reproduces the whole-file export.
    pub(crate) fn open_range(
        store: &StoreDir,
        row_group_range: Option<(usize, usize)>,
        fields: CallFields,
        selection: Option<&SampleSelection>,
    ) -> Result<Self> {
        let geno_file = store.open("genotypes_columnar.parquet")?;
        let mut geno_builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
        let layout = block_layout(geno_builder.schema())?;
        let batch_rows = adaptive_batch_rows(layout.num_samples);
        geno_builder = geno_builder.with_batch_size(batch_rows);
        let (mut geno_builder, projection) =
            project_genotype_columns(geno_builder, fields, selection, &layout)?;
        let geno_row_group_rows: Vec<usize> = geno_builder
            .metadata()
            .row_groups()
            .iter()
            .map(|rg| rg.num_rows() as usize)
            .collect();

        let sites_file = store.open("unified_sites.parquet")?;
        let mut sites_builder = ParquetRecordBatchReaderBuilder::try_new(sites_file)?;
        let total_sites = sites_builder.metadata().file_metadata().num_rows() as usize;

        // The global (offset, limit) row range applied to the sites reader, mirrored to the AD
        // sidecar so it tracks the same genotype rows by position. `None` = whole file.
        let mut sidecar_row_range: Option<(usize, usize)> = None;

        let (expected_sites, variant_offset, shard_row_group_rows) = if let Some((rg_start, rg_count)) = row_group_range {
            if rg_count == 0 {
                // Empty shard (shards > row-group count): header-only, zero rows. A start past the
                // last row group is legitimate here, so skip the `rg_start < total_rg` guard.
                geno_builder = geno_builder.with_row_groups(Vec::new());
                sidecar_row_range = Some((0, 0));
                sites_builder = sites_builder.with_limit(0);
                (0, 0, Vec::new())
            } else {
                let total_rg = geno_row_group_rows.len();
                anyhow::ensure!(
                    rg_start < total_rg,
                    "row-group-start {rg_start} >= row-group count {total_rg}"
                );
                let rg_end = (rg_start + rg_count).min(total_rg);
                let site_offset: usize = geno_row_group_rows[..rg_start].iter().sum();
                let selected_rows: usize = geno_row_group_rows[rg_start..rg_end].iter().sum();
                anyhow::ensure!(
                    site_offset + selected_rows <= total_sites,
                    "row-group range rows ({}) exceed unified_sites rows ({})",
                    site_offset + selected_rows,
                    total_sites
                );
                let rg_indices: Vec<usize> = (rg_start..rg_end).collect();
                geno_builder = geno_builder.with_row_groups(rg_indices);
                sidecar_row_range = Some((site_offset, selected_rows));
                sites_builder = sites_builder.with_offset(site_offset).with_limit(selected_rows);
                (selected_rows, site_offset, geno_row_group_rows[rg_start..rg_end].to_vec())
            }
        } else {
            (total_sites, 0, geno_row_group_rows.clone())
        };

        let geno_total_rows: usize = geno_row_group_rows.iter().sum();
        let format_reader = open_format_sidecar(
            store,
            fields == CallFields::Liftover,
            geno_total_rows,
            sidecar_row_range,
            projection.as_ref(),
            batch_rows,
        )?;
        let emitted_sample_count = projection
            .as_ref()
            .map_or(layout.num_samples, BlockProjection::num_selected);

        Ok(Self {
            layout,
            geno_reader: geno_builder.build()?,
            geno_batch: None,
            geno_row: 0,
            site_reader: sites_builder.build()?,
            site_batch: Vec::new(),
            site_row: 0,
            running_index: 0,
            expected_sites,
            variant_offset,
            shard_row_group_rows,
            filter: None,
            sidecar_row: SidecarRow::new(emitted_sample_count),
            emitted_sample_count,
            projection,
            fields,
            format_reader,
            format_batch: None,
            format_row: 0,
        })
    }

    /// Open over a `RegionSlice` (from `region_slice_sharded`) with an exact overlap `filter`. The genotype
    /// reader is pruned with `with_row_groups` (excluded groups' column chunks are never read); the
    /// narrow sites reader with `with_offset`/`with_limit` over the same global rows. `next()` then
    /// drops the boundary rows the row-group-granular slice over-included. An empty slice
    /// (`geno_row_groups.1 == 0`) yields an empty reader.
    pub(crate) fn open_filtered(
        store: &StoreDir,
        slice: RegionSlice,
        filter: RegionFilter,
        fields: CallFields,
        selection: Option<&SampleSelection>,
    ) -> Result<Self> {
        let geno_file = store.open("genotypes_columnar.parquet")?;
        let mut geno_builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
        let layout = block_layout(geno_builder.schema())?;
        let batch_rows = adaptive_batch_rows(layout.num_samples);
        geno_builder = geno_builder.with_batch_size(batch_rows);
        let (mut geno_builder, projection) =
            project_genotype_columns(geno_builder, fields, selection, &layout)?;
        let geno_row_group_rows: Vec<usize> = geno_builder
            .metadata()
            .row_groups()
            .iter()
            .map(|rg| rg.num_rows() as usize)
            .collect();

        let sites_file = store.open("unified_sites.parquet")?;
        let mut sites_builder = ParquetRecordBatchReaderBuilder::try_new(sites_file)?;

        let (rg_start, rg_count) = slice.geno_row_groups;
        let (offset, limit) = slice.site_rows;
        let rg_indices: Vec<usize> = (rg_start..rg_start + rg_count).collect();
        geno_builder = geno_builder.with_row_groups(rg_indices);
        sites_builder = sites_builder.with_offset(offset).with_limit(limit);

        let geno_total_rows: usize = geno_row_group_rows.iter().sum();
        let format_reader = open_format_sidecar(
            store,
            fields == CallFields::Liftover,
            geno_total_rows,
            Some((offset, limit)),
            projection.as_ref(),
            batch_rows,
        )?;
        let emitted_sample_count = projection
            .as_ref()
            .map_or(layout.num_samples, BlockProjection::num_selected);

        Ok(Self {
            layout,
            geno_reader: geno_builder.build()?,
            geno_batch: None,
            geno_row: 0,
            site_reader: sites_builder.build()?,
            site_batch: Vec::new(),
            site_row: 0,
            running_index: 0,
            expected_sites: limit,
            variant_offset: 0,
            shard_row_group_rows: Vec::new(),
            filter: Some(filter),
            sidecar_row: SidecarRow::new(emitted_sample_count),
            emitted_sample_count,
            projection,
            fields,
            format_reader,
            format_batch: None,
            format_row: 0,
        })
    }

    pub fn layout(&self) -> &BlockLayout {
        &self.layout
    }

    /// Number of sites this reader will emit, from parquet metadata (no scan / no resident
    /// `Vec<SiteMeta>`). The caller checks the written record count against it.
    pub fn expected_site_count(&self) -> usize {
        self.expected_sites
    }

    /// Index of this reader's first site within the whole store. Non-zero only for a
    /// row-group-sharded reader; this is what lets a shard honour the 65536-variant block
    /// boundary rule that `.pgen`'s LD compression requires.
    pub(crate) fn variant_offset(&self) -> usize {
        self.variant_offset
    }

    /// Local site indices at which a new row group begins, ascending, always starting at 0.
    /// EMPTY for a region-filtered reader, whose emitted rows do not correspond 1:1 to the
    /// pruned row-group rows -- see `open_filtered`.
    pub(crate) fn row_group_boundaries(&self) -> Vec<usize> {
        let mut boundaries = Vec::with_capacity(self.shard_row_group_rows.len());
        let mut running = 0usize;
        for rows in &self.shard_row_group_rows {
            boundaries.push(running);
            running += rows;
        }
        if boundaries.is_empty() {
            boundaries.push(0);
        }
        boundaries
    }
}

/// Apply a sample-block `ProjectionMask` to a Parquet reader builder, if a selection is active.
/// `prefixes` are the block column prefixes for that file: the genotype matrix has
/// `gt_block_`/`dp_gq_block_`/`rnc_block_`; the sidecar has `ad_block_`/`pl_block_`/`sb_block_`.
///
/// The `T: ChunkReader` bound is REQUIRED, not optional: `ParquetRecordBatchReaderBuilder<T>` is a
/// type alias for `ArrowReaderBuilder<SyncReader<T>>` and `SyncReader<T: ChunkReader>` carries the
/// bound on the struct itself, so merely naming the type in a signature fails the well-formedness
/// check without it (E0277). `parquet_schema()`/`with_projection()` themselves need no extra bound —
/// they live in an unbounded `impl<T> ArrowReaderBuilder<T>`.
fn apply_block_projection<T: parquet::file::reader::ChunkReader>(
    builder: ParquetRecordBatchReaderBuilder<T>,
    projection: Option<&BlockProjection>,
    prefixes: &[&str],
) -> ParquetRecordBatchReaderBuilder<T> {
    let Some(projection) = projection else {
        return builder;
    };
    let names = projection.column_names(prefixes);
    let mask = parquet::arrow::ProjectionMask::columns(
        builder.parquet_schema(),
        names.iter().map(String::as_str),
    );
    builder.with_projection(mask)
}

/// Project the genotype matrix to the columns `fields` needs, for the samples `selection` names.
/// Without a selection the standard and liftover readers need no mask at all, but a genotype-only
/// reader still must drop the DP/GQ and RNC columns, so it projects over every block and always
/// returns `Some` projection.
fn project_genotype_columns<T: parquet::file::reader::ChunkReader>(
    builder: ParquetRecordBatchReaderBuilder<T>,
    fields: CallFields,
    selection: Option<&SampleSelection>,
    layout: &BlockLayout,
) -> Result<(ParquetRecordBatchReaderBuilder<T>, Option<BlockProjection>)> {
    let projection = selection
        .map(|selection| BlockProjection::new(selection, &layout.block_sizes))
        .transpose()?;
    if fields == CallFields::GenotypeOnly {
        let projection = projection.unwrap_or_else(|| BlockProjection::all(&layout.block_sizes));
        let builder = apply_block_projection(builder, Some(&projection), &["gt_block_"]);
        return Ok((builder, Some(projection)));
    }
    let builder = apply_block_projection(builder, projection.as_ref(), &GENOTYPE_BLOCK_PREFIXES);
    Ok((builder, projection))
}

const GENOTYPE_BLOCK_PREFIXES: [&str; 3] = ["gt_block_", "dp_gq_block_", "rnc_block_"];
const SIDECAR_BLOCK_PREFIXES: [&str; 3] = ["ad_block_", "pl_block_", "sb_block_"];

/// Open the optional AD sidecar (`format_fields.parquet`, Task 4, `--liftover-fields`) mirroring
/// the caller's genotype row-group selection exactly, so the two readers advance in lockstep from
/// the first `next()`. Returns `None` when `liftover` is off or the sidecar file doesn't exist --
/// either way, the reader's `SidecarRow` is then wholly absent and no sidecar I/O happens.
///
/// `row_range` is the same global `(offset, limit)` row range applied to the sites reader
/// (`None` = whole file). The sidecar is pruned to the row groups that range touches and then
/// sliced within them (see `sidecar_row_groups_for_range`), so it tracks the genotype rows by
/// position regardless of how its own row groups are laid out. `geno_total_rows` is the sidecar's staleness
/// gate: a total-row-count mismatch means the sidecar predates a later discovery/genotyping run and
/// must not be silently paired with the wrong rows.
fn open_format_sidecar(
    store: &StoreDir,
    liftover: bool,
    geno_total_rows: usize,
    row_range: Option<(usize, usize)>,
    projection: Option<&BlockProjection>,
    batch_rows: usize,
) -> Result<Option<ParquetRecordBatchReader>> {
    if !liftover {
        return Ok(None);
    }
    if !store.exists("format_fields.parquet")? {
        return Ok(None);
    }
    let format_file = store.open("format_fields.parquet")?;
    let mut format_builder =
        ParquetRecordBatchReaderBuilder::try_new(format_file)?.with_batch_size(batch_rows);
    // Staleness guard by TOTAL row count, NOT row-group boundaries. The sidecar is row-aligned with
    // genotypes_columnar by `start` (both written per site in the same global order), but its
    // row-group layout may legitimately differ — sharded_region's ownership_filter used to cap the
    // sidecar at 16-row groups for wide-PL sites while the genotype matrix used larger groups, so
    // requiring identical groups made region+liftover export impossible. That filter is gone (each
    // region now emits only its owned sites and COLLECT byte-copy-splices them, preserving Phase G's
    // aligned groups), but the tolerance stays: it costs nothing and still reads those older stores,
    // and the row-range slice below is what actually establishes alignment. A differing TOTAL means a stale
    // sidecar from an earlier discovery/genotyping run; a differing group layout with the same total
    // is fine: the slice below resolves the SAME global row range against the sidecar's own group
    // boundaries, so the sidecar need not mirror geno's groups.
    let format_total_rows = format_builder.metadata().file_metadata().num_rows() as usize;
    anyhow::ensure!(
        format_total_rows == geno_total_rows,
        "format_fields.parquet has {} rows but genotypes_columnar.parquet has {} -- stale AD sidecar",
        format_total_rows,
        geno_total_rows,
    );
    if let Some((offset, limit)) = row_range {
        // Prune to the row groups the range actually touches BEFORE slicing. `with_offset` alone
        // does not skip column chunks -- the reader decodes and discards every preceding row -- so a
        // high shard id re-read the sidecar from the start of the file. Measured on an 80k chr21
        // store: shard 1500 read 9.4 GB without ever reaching its own rows, while shard 0 reached
        // them after 446 MB. Groups are located from the sidecar's OWN layout, so this keeps working
        // when the sidecar's row groups differ from the genotype matrix's -- the tolerance the
        // staleness guard above deliberately preserves.
        let sidecar_row_group_rows: Vec<usize> = format_builder
            .metadata()
            .row_groups()
            .iter()
            .map(|row_group| row_group.num_rows() as usize)
            .collect();
        let (row_groups, residual_offset) =
            sidecar_row_groups_for_range(&sidecar_row_group_rows, offset, limit);
        format_builder = format_builder
            .with_row_groups(row_groups)
            .with_offset(residual_offset)
            .with_limit(limit);
    }
    format_builder = apply_block_projection(format_builder, projection, &SIDECAR_BLOCK_PREFIXES);
    Ok(Some(format_builder.build()?))
}

/// Indices of the row groups in `row_group_rows` that overlap the global row range
/// `[offset, offset + limit)`, plus the offset of `offset` WITHIN the first selected group (what
/// `with_offset` must be given once `with_row_groups` has narrowed the reader's row space).
/// An empty range selects no groups. Zero-row groups are never selected, so the returned
/// `residual_offset` is always relative to a group that actually contains `offset`.
fn sidecar_row_groups_for_range(
    row_group_rows: &[usize],
    offset: usize,
    limit: usize,
) -> (Vec<usize>, usize) {
    if limit == 0 {
        return (Vec::new(), 0);
    }
    let end = offset + limit;
    let mut selected = Vec::new();
    let mut residual_offset = 0;
    let mut group_start = 0;
    for (index, rows) in row_group_rows.iter().enumerate() {
        let group_end = group_start + rows;
        if *rows > 0 && group_start < end && offset < group_end {
            if selected.is_empty() {
                residual_offset = offset - group_start;
            }
            selected.push(index);
        }
        group_start = group_end;
    }
    (selected, residual_offset)
}

impl Iterator for PairedReader {
    type Item = Result<(SiteMeta, Vec<Call>)>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            // Advance to a genotype row, pulling the next genotype batch as needed. Genotype
            // exhaustion ends iteration (a sites-longer-than-genotypes surplus is caught by the
            // caller's written == expected_site_count() check).
            loop {
                let rows_in_current = self.geno_batch.as_ref().map(|b| b.num_rows()).unwrap_or(0);
                if self.geno_row < rows_in_current {
                    break;
                }
                match self.geno_reader.next() {
                    None => return None,
                    Some(Err(e)) => {
                        return Some(Err(
                            anyhow::Error::new(e).context("reading genotypes_columnar batch")
                        ));
                    }
                    Some(Ok(b)) => {
                        self.geno_batch = Some(b);
                        self.geno_row = 0;
                    }
                }
            }

            // Advance the AD sidecar cursor in lockstep with the genotype cursor, when a sidecar
            // is open. Row groups are aligned with genotypes_columnar by construction (Task 4) and
            // by the metadata check at open time, so pulling one batch per geno-batch pull keeps
            // the two readers in sync.
            if let Some(format_reader) = self.format_reader.as_mut() {
                loop {
                    let rows_in_current = self.format_batch.as_ref().map(|b| b.num_rows()).unwrap_or(0);
                    if self.format_row < rows_in_current {
                        break;
                    }
                    match format_reader.next() {
                        None => {
                            return Some(Err(anyhow::anyhow!(
                                "format_fields.parquet exhausted before genotypes_columnar at row {}",
                                self.running_index
                            )));
                        }
                        Some(Err(e)) => {
                            return Some(Err(
                                anyhow::Error::new(e).context("reading format_fields batch")
                            ));
                        }
                        Some(Ok(b)) => {
                            self.format_batch = Some(b);
                            self.format_row = 0;
                        }
                    }
                }
            }

            // Ensure a decoded site is available for this genotype row.
            while self.site_row >= self.site_batch.len() {
                match self.site_reader.next() {
                    None => {
                        return Some(Err(anyhow::anyhow!(
                            "genotypes_columnar has more rows than unified_sites ({} sites)",
                            self.expected_sites
                        )));
                    }
                    Some(Err(e)) => {
                        return Some(Err(anyhow::Error::new(e).context("reading unified_sites batch")));
                    }
                    Some(Ok(b)) => match decode_sites_batch(&b) {
                        Ok(sites) => {
                            self.site_batch = sites;
                            self.site_row = 0;
                        }
                        Err(e) => return Some(Err(e)),
                    },
                }
            }

            let row = self.geno_row;
            let batch = self.geno_batch.as_ref()?;
            let (geno_start, geno_end) = match read_geno_start_end(batch, row) {
                Ok(v) => v,
                Err(e) => return Some(Err(e)),
            };

            let site = &self.site_batch[self.site_row];
            if geno_start != site.start || geno_end != site.end {
                return Some(Err(anyhow::anyhow!(
                    "site/genotype (start,end) mismatch at row {}: site=({},{}) geno=({},{})",
                    self.running_index,
                    site.start,
                    site.end,
                    geno_start,
                    geno_end
                )));
            }

            // Skip rows outside the region. The row-group slice over-includes at the boundaries;
            // this exact filter removes the non-overlapping rows. Cursors advance in lockstep.
            if let Some(filter) = &self.filter
                && !filter.overlaps_coords(geno_start, geno_end)
            {
                self.geno_row += 1;
                self.site_row += 1;
                if self.format_reader.is_some() {
                    self.format_row += 1;
                }
                self.running_index += 1;
                continue;
            }

            // `clear` before every field, unconditionally: `decode_sidecar_row_flat` APPENDS, and
            // it can also leave a field half-filled when it fails partway through a multi-block
            // row, so a reused buffer must never carry anything in from the previous row.
            self.sidecar_row.clear(self.emitted_sample_count);
            if self.format_reader.is_some() {
                let format_batch = match self.format_batch.as_ref() {
                    Some(b) => b,
                    None => {
                        return Some(Err(anyhow::anyhow!(
                            "format_fields.parquet cursor unset at row {}",
                            self.running_index
                        )));
                    }
                };
                let projection = self.projection.as_ref();
                if let Err(error) = decode_sidecar_row_flat(
                    format_batch,
                    self.format_row,
                    "ad",
                    projection,
                    &mut self.sidecar_row.ad,
                ) {
                    return Some(Err(error));
                }
                // Absent-column tolerance for older sidecars, projection-aware: probing a
                // hardcoded `_block_0` would report "absent" whenever block 0 was projected away.
                // An AD-only sidecar has no `pl`/`sb` columns at all, so those fields are marked
                // absent rather than decoded -- `decode_sidecar_row_flat` would hard-error.
                for (field, target) in [
                    ("pl", &mut self.sidecar_row.pl),
                    ("sb", &mut self.sidecar_row.sb),
                ] {
                    if sidecar_has_field_projected(format_batch, field, projection) {
                        if let Err(error) = decode_sidecar_row_flat(
                            format_batch,
                            self.format_row,
                            field,
                            projection,
                            target,
                        ) {
                            return Some(Err(error));
                        }
                    } else {
                        target.mark_absent();
                    }
                }
            } else {
                self.sidecar_row.mark_all_absent();
            }

            let calls = match (&self.projection, self.fields) {
                (Some(projection), CallFields::GenotypeOnly) => {
                    decode_genotypes_projected(batch, row, projection)
                }
                (Some(projection), _) => decode_calls_projected(batch, row, projection),
                (None, _) => decode_calls(batch, row, &self.layout),
            };
            let calls = match calls {
                Ok(calls) => calls,
                Err(error) => return Some(Err(error)),
            };
            let site = self.site_batch[self.site_row].clone();
            self.geno_row += 1;
            self.site_row += 1;
            if self.format_reader.is_some() {
                self.format_row += 1;
            }
            self.running_index += 1;
            return Some(Ok((site, calls)));
        }
    }
}

impl SiteSource for PairedReader {
    fn next_site(&mut self) -> Option<Result<(SiteMeta, Vec<Call>)>> {
        self.next()
    }

    fn sidecar(&self) -> &SidecarRow {
        &self.sidecar_row
    }
}

/// Per-sample AD/PL/SB in the dense shape test fixtures are written in, packed into the flat
/// [`SidecarRow`] the encoders read. A sample's `None` is the field being absent for it, exactly
/// as `Call.ad`/`.pl`/`.sb` were `None` before those fields moved out of `Call`.
#[cfg(test)]
pub(crate) type SidecarFixtureRow = (
    Option<Vec<Option<i32>>>,
    Option<Vec<Option<i32>>>,
    Option<Vec<Option<i32>>>,
);

#[cfg(test)]
pub(crate) fn sidecar_row_from(samples: &[SidecarFixtureRow]) -> SidecarRow {
    let mut row = SidecarRow::new(samples.len());
    for (ad, pl, sb) in samples {
        for (value, field) in [(ad, &mut row.ad), (pl, &mut row.pl), (sb, &mut row.sb)] {
            match value {
                Some(slots) => field.push_slots(slots.iter().copied()),
                None => field.push_absent(),
            }
        }
    }
    row
}

/// Every field absent for every sample, the shape a run without `--liftover-fields` produces.
#[cfg(test)]
pub(crate) fn absent_sidecar_row() -> SidecarRow {
    let mut row = SidecarRow::new(0);
    row.mark_all_absent();
    row
}

/// Drives [`write_indexed`](crate::writer) from a literal `Vec` of sites in tests, standing in for
/// a `PairedReader`. Every site shares one `SidecarRow`, which is all the tests need: each builds
/// a single record, or repeats one `calls` vector across two sites.
#[cfg(test)]
pub(crate) struct VecSiteSource {
    items: std::vec::IntoIter<Result<(SiteMeta, Vec<Call>)>>,
    sidecar: SidecarRow,
}

#[cfg(test)]
impl VecSiteSource {
    pub(crate) fn new(items: Vec<Result<(SiteMeta, Vec<Call>)>>, sidecar: SidecarRow) -> Self {
        Self { items: items.into_iter(), sidecar }
    }

    /// No liftover fields: the shape of every non-`--liftover-fields` test.
    pub(crate) fn plain(items: Vec<Result<(SiteMeta, Vec<Call>)>>) -> Self {
        Self::new(items, absent_sidecar_row())
    }
}

#[cfg(test)]
impl SiteSource for VecSiteSource {
    fn next_site(&mut self) -> Option<Result<(SiteMeta, Vec<Call>)>> {
        self.items.next()
    }

    fn sidecar(&self) -> &SidecarRow {
        &self.sidecar
    }
}

/// The wide-offset arrow variant of a type collapses to its i32-offset form: `LargeBinary` ->
/// `Binary`, `LargeList<T>` -> `List<canonical T>` (recursively). Everything else is unchanged.
/// polars always writes the wide variants, so a store round-tripped through it carries
/// `large_binary`/`large_list` where the Rust store writes `binary`/`list`; the strict downcasts
/// below only accept the narrow forms. sharded_region used to round-trip unified_sites through
/// polars in its ownership filter; that path is gone, but stores written by it still exist and any
/// future Python step would reintroduce the promotion, so the normalization stays.
fn canonical_arrow_type(dt: &DataType) -> DataType {
    match dt {
        DataType::LargeBinary => DataType::Binary,
        DataType::LargeList(field) => DataType::List(Arc::new(Field::new(
            field.name(),
            canonical_arrow_type(field.data_type()),
            field.is_nullable(),
        ))),
        other => other.clone(),
    }
}

/// Normalize a `unified_sites` batch to the narrow-offset schema the downcasts expect, casting any
/// `large_binary`/`large_list` columns (from a polars round-trip) down to `binary`/`list`. A no-op
/// (clone) for a Rust-written store, whose columns are already narrow. Safe: allele strings/lists
/// are tiny, far under the i32 offset ceiling.
fn normalize_sites_batch(batch: &RecordBatch) -> Result<RecordBatch> {
    let mut changed = false;
    let mut columns: Vec<ArrayRef> = Vec::with_capacity(batch.num_columns());
    let mut fields: Vec<Arc<Field>> = Vec::with_capacity(batch.num_columns());
    for (idx, field) in batch.schema().fields().iter().enumerate() {
        let target = canonical_arrow_type(field.data_type());
        if &target == field.data_type() {
            columns.push(Arc::clone(batch.column(idx)));
            fields.push(Arc::clone(field));
        } else {
            changed = true;
            columns.push(
                cast(batch.column(idx), &target)
                    .with_context(|| format!("normalizing unified_sites column {}", field.name()))?,
            );
            fields.push(Arc::new(Field::new(
                field.name(),
                target,
                field.is_nullable(),
            )));
        }
    }
    if !changed {
        return Ok(batch.clone());
    }
    Ok(RecordBatch::try_new(Arc::new(Schema::new(fields)), columns)?)
}

/// Decode one arrow batch of `unified_sites` rows into `SiteMeta`. Feeds the streaming
/// [`PairedReader`] (one batch resident at a time) and the field-decode test.
fn decode_sites_batch(batch: &RecordBatch) -> Result<Vec<SiteMeta>> {
    // A polars-written store (sharded_region) carries wide-offset columns; collapse them to the
    // narrow forms the strict downcasts require. No-op for a Rust-written store.
    let normalized = normalize_sites_batch(batch)?;
    let batch = &normalized;
    let start_col = batch
        .column_by_name("start")
        .context("unified_sites missing column: start")?
        .as_any()
        .downcast_ref::<UInt64Array>()
        .context("start not UInt64")?;
    let end_col = batch
        .column_by_name("end")
        .context("unified_sites missing column: end")?
        .as_any()
        .downcast_ref::<UInt64Array>()
        .context("end not UInt64")?;
    let ref_allele_col = batch
        .column_by_name("ref_allele")
        .context("unified_sites missing column: ref_allele")?
        .as_any()
        .downcast_ref::<BinaryArray>()
        .context("ref_allele not Binary")?;
    let alt_alleles_col = batch
        .column_by_name("alt_alleles")
        .context("unified_sites missing column: alt_alleles")?
        .as_any()
        .downcast_ref::<ListArray>()
        .context("alt_alleles not List")?;
    let ac_col = batch
        .column_by_name("ac")
        .context("unified_sites missing column: ac")?
        .as_any()
        .downcast_ref::<ListArray>()
        .context("ac not List")?;
    let af_col = batch
        .column_by_name("af")
        .context("unified_sites missing column: af")?
        .as_any()
        .downcast_ref::<ListArray>()
        .context("af not List")?;
    let an_col = batch
        .column_by_name("an")
        .context("unified_sites missing column: an")?
        .as_any()
        .downcast_ref::<UInt32Array>()
        .context("an not UInt32")?;
    let monoallelic_col = batch
        .column_by_name("monoallelic")
        .context("unified_sites missing column: monoallelic")?
        .as_any()
        .downcast_ref::<BooleanArray>()
        .context("monoallelic not Boolean")?;
    // qual column is optional: absent in pre-2026-07-17 stores -> None (renders QUAL '.').
    let qual_col = batch
        .column_by_name("qual")
        .and_then(|c| c.as_any().downcast_ref::<Int32Array>());

    let mut sites = Vec::with_capacity(batch.num_rows());
    for row in 0..batch.num_rows() {
        let alt_allele_list = alt_alleles_col.value(row);
        let alt_allele_arr = alt_allele_list
            .as_any()
            .downcast_ref::<BinaryArray>()
            .context("alt_alleles inner not Binary")?;
        let alt_alleles: Vec<Vec<u8>> = (0..alt_allele_arr.len())
            .map(|i| alt_allele_arr.value(i).to_vec())
            .collect();

        let ac_list = ac_col.value(row);
        let ac_arr = ac_list
            .as_any()
            .downcast_ref::<UInt32Array>()
            .context("ac inner not UInt32")?;
        let ac: Vec<u32> = (0..ac_arr.len()).map(|i| ac_arr.value(i)).collect();

        let af_list = af_col.value(row);
        let af_arr = af_list
            .as_any()
            .downcast_ref::<Float64Array>()
            .context("af inner not Float64")?;
        let af: Vec<f64> = (0..af_arr.len()).map(|i| af_arr.value(i)).collect();

        sites.push(SiteMeta {
            start: start_col.value(row),
            end: end_col.value(row),
            ref_allele: ref_allele_col.value(row).to_vec(),
            alt_alleles,
            ac,
            af,
            an: an_col.value(row),
            monoallelic: monoallelic_col.value(row),
            qual: qual_col.map(|col| col.value(row)),
        });
    }
    Ok(sites)
}

/// Read a genotype row's `(start, end)` for the per-row pairing check.
pub(crate) fn read_geno_start_end(batch: &RecordBatch, row: usize) -> Result<(u64, u64)> {
    read_start_end(batch, row, "genotypes_columnar")
}

/// `read_geno_start_end` over any batch carrying the same `start`/`end` UInt64 pair -- the AD
/// sidecar has them too (`sidecar_schema_with_block_size`), which is what lets a sidecar-only scan
/// apply a region filter on its own instead of being driven by a paired genotype reader.
pub(crate) fn read_start_end(batch: &RecordBatch, row: usize, source: &str) -> Result<(u64, u64)> {
    let start_col = batch
        .column_by_name("start")
        .with_context(|| format!("{source} missing column: start"))?
        .as_any()
        .downcast_ref::<UInt64Array>()
        .with_context(|| format!("{source} start not UInt64"))?;
    let end_col = batch
        .column_by_name("end")
        .with_context(|| format!("{source} missing column: end"))?
        .as_any()
        .downcast_ref::<UInt64Array>()
        .with_context(|| format!("{source} end not UInt64"))?;
    Ok((start_col.value(row), end_col.value(row)))
}

/// Stream the maximum site `end` over `unified_sites.parquet` without materializing any
/// `SiteMeta` (only the `end` column of one batch is touched at a time). Used to derive the
/// contig length for a whole-file, fai-less export.
pub(crate) fn max_site_end(store: &StoreDir) -> Result<u64> {
    let file = store.open("unified_sites.parquet")?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)?.build()?;
    let mut max_end = 0u64;
    for batch in reader {
        let batch = batch?;
        let end_col = batch
            .column_by_name("end")
            .context("unified_sites missing column: end")?
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("end not UInt64")?;
        for i in 0..end_col.len() {
            max_end = max_end.max(end_col.value(i));
        }
    }
    Ok(max_end)
}

/// Number of sites in `unified_sites.parquet` (metadata-only read).
pub(crate) fn store_site_count(store: &StoreDir) -> Result<usize> {
    let file = store.open("unified_sites.parquet")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    usize::try_from(builder.metadata().file_metadata().num_rows())
        .with_context(|| format!("unified_sites.parquet in {} has a negative row count", store.describe()))
}

/// Number of row groups in `genotypes_columnar.parquet` (metadata-only read). Used to split a
/// sharded export via `shard_row_group_range`.
pub fn num_genotype_row_groups(store: &StoreDir) -> Result<usize> {
    let geno_file = store.open("genotypes_columnar.parquet")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
    Ok(builder.metadata().row_groups().len())
}

/// Row count of every row group of `genotypes_columnar.parquet`, in order.
///
/// A Pass 2 worker owns a contiguous variant range and must open a reader over only the row groups
/// covering it; `num_genotype_row_groups` gives the count but not the widths, and
/// `PairedReader::row_group_boundaries` is an instance method on an already-opened reader.
pub(crate) fn genotype_row_group_rows(store: &StoreDir) -> Result<Vec<usize>> {
    let geno_file = store.open("genotypes_columnar.parquet")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
    Ok(builder
        .metadata()
        .row_groups()
        .iter()
        .map(|group| group.num_rows() as usize)
        .collect())
}

/// Parquet's own `memory_size()` estimate for the footers one Pass 2 reader parses and then holds for
/// its whole life: the genotype matrix, its sites, and the liftover sidecar -- the same three
/// `open_range` opens, so a missing sidecar is skipped exactly as `open_format_sidecar` skips it.
pub(crate) fn reader_footer_memory_bytes(store: &StoreDir) -> Result<usize> {
    let mut total = 0usize;
    for name in ["genotypes_columnar.parquet", "unified_sites.parquet", "format_fields.parquet"] {
        if name == "format_fields.parquet" && !store.exists(name)? {
            continue;
        }
        let file = store.open(name)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        total = total.saturating_add(builder.metadata().memory_size());
    }
    Ok(total)
}

/// Map a half-open site range onto the row groups covering it.
///
/// Returns `(first_row_group, exclusive_end_row_group, leading_rows_to_discard)`, or `None` when
/// the range is empty or starts past the last row. The discard is the distance from the first row
/// group's first site to the range's first site, so it is always strictly less than that group's
/// width — the design's "bounded by one row group".
pub(crate) fn row_group_span_for_sites(
    row_group_rows: &[usize],
    sites: std::ops::Range<usize>,
) -> Option<(usize, usize, usize)> {
    if sites.start >= sites.end {
        return None;
    }

    let mut first_row_group = None;
    let mut leading_rows_to_discard = 0usize;
    let mut exclusive_end_row_group = None;
    let mut cumulative_start = 0usize;
    for (index, &rows) in row_group_rows.iter().enumerate() {
        let cumulative_end = cumulative_start.checked_add(rows)?;

        if first_row_group.is_none() && sites.start < cumulative_end {
            first_row_group = Some(index);
            leading_rows_to_discard = sites.start.checked_sub(cumulative_start)?;
        }

        if first_row_group.is_some() && sites.end <= cumulative_end {
            exclusive_end_row_group = Some(index + 1);
            break;
        }

        cumulative_start = cumulative_end;
    }

    let first_row_group = first_row_group?;
    // A range extending past the last row group's end clamps there instead of returning None.
    let exclusive_end_row_group = exclusive_end_row_group.unwrap_or(row_group_rows.len());
    Some((first_row_group, exclusive_end_row_group, leading_rows_to_discard))
}

/// Open `genotypes_columnar.parquet` as a fresh, independent scan restricted to an optional genotype
/// row-group range `(rg_start, rg_count)` (from a `RegionSlice`), returning the batch reader plus the
/// block layout. The streaming GDS genotype source (Pass 2) opens its own reader here rather than
/// sharing the `PairedReader` cursor; for a region export it applies the same row groups as Pass 1.
pub(crate) fn open_genotypes(
    store: &StoreDir,
    geno_row_groups: Option<(usize, usize)>,
    selection: Option<&SampleSelection>,
) -> Result<(ParquetRecordBatchReader, BlockLayout)> {
    let geno_file = store.open("genotypes_columnar.parquet")?;
    let mut builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
    let layout = block_layout(builder.schema())?;
    let projection = selection
        .map(|selection| BlockProjection::new(selection, &layout.block_sizes))
        .transpose()?;
    builder = apply_block_projection(builder, projection.as_ref(), &GENOTYPE_BLOCK_PREFIXES);
    if let Some((rg_start, rg_count)) = geno_row_groups {
        builder = builder.with_row_groups((rg_start..rg_start + rg_count).collect());
    }
    Ok((builder.build()?, layout))
}

/// Open the AD sidecar as a STANDALONE scan for the GDS path, pruned to the same global row range
/// the sites pass uses (`None` = whole file) and to the same sample blocks.
///
/// Unlike [`PairedReader`], nothing drives this reader in lockstep with a genotype reader: the
/// sidecar carries its own `start`/`end` columns, so the caller re-applies the identical region
/// predicate and position cross-check itself. That independence is the point -- it lets AD be
/// emitted without re-reading `genotypes_columnar.parquet`, which for GDS (single-process by
/// construction, with no `--jobs` or shard path) would be unrecoverable serial time.
///
/// Returns the reader plus the `BlockProjection` the caller needs to decode its rows, since a
/// projected batch is missing every block column the selection excluded.
pub(crate) fn open_ad_sidecar(
    store: &StoreDir,
    site_rows: Option<(usize, usize)>,
    selection: Option<&SampleSelection>,
) -> Result<(ParquetRecordBatchReader, Option<BlockProjection>)> {
    // Metadata-only open of the genotype matrix: the sidecar's staleness gate is a total-row-count
    // comparison against it, and the block layout sets both the projection and the batch size.
    let geno_file = store.open("genotypes_columnar.parquet")?;
    let geno_builder = ParquetRecordBatchReaderBuilder::try_new(geno_file)?;
    let layout = block_layout(geno_builder.schema())?;
    let geno_total_rows = geno_builder.metadata().file_metadata().num_rows() as usize;
    let projection = selection
        .map(|selection| BlockProjection::new(selection, &layout.block_sizes))
        .transpose()?;
    let batch_rows = adaptive_batch_rows(layout.num_samples);
    let reader = open_format_sidecar(
        store,
        true,
        geno_total_rows,
        site_rows,
        projection.as_ref(),
        batch_rows,
    )?
    .with_context(|| {
        format!("format_fields.parquet not found in {}", store.describe())
    })?;
    Ok((reader, projection))
}

/// Decode one sidecar row's AD, honouring an optional sample projection. This is the GDS path's
/// standalone sidecar scan, which builds owned per-sample vectors; `PairedReader` instead fills a
/// reused [`FlatSidecarField`] via [`decode_sidecar_row_flat`].
pub(crate) fn decode_ad_row_projected(
    batch: &RecordBatch,
    row: usize,
    projection: Option<&BlockProjection>,
) -> Result<Vec<Option<Vec<Option<i32>>>>> {
    match projection {
        Some(projection) => decode_sidecar_row_projected(batch, row, "ad", projection),
        None => decode_ad_row(batch, row),
    }
}

/// Streaming iterator over `unified_sites.parquet` yielding one `SiteMeta` at a time (only the
/// current decoded batch is resident). This is the Pass-1 sites source for the streaming GDS writer;
/// it is an independent scan from the genotype pass ([`open_genotypes`]), so the two files are read
/// through separate file handles even though they are positionally paired.
pub(crate) struct SiteMetaIter {
    reader: ParquetRecordBatchReader,
    batch: Vec<SiteMeta>,
    row: usize,
    filter: Option<RegionFilter>,
}

impl SiteMetaIter {
    /// Open over an optional row range `(offset, limit)` (from a `RegionSlice`) with an optional
    /// exact overlap `filter`. `next()` drops any rows the range over-included at its boundaries.
    pub(crate) fn open_filtered(
        store: &StoreDir,
        site_rows: Option<(usize, usize)>,
        filter: Option<RegionFilter>,
    ) -> Result<Self> {
        let file = store.open("unified_sites.parquet")?;
        let mut builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        if let Some((offset, limit)) = site_rows {
            builder = builder.with_offset(offset).with_limit(limit);
        }
        Ok(Self { reader: builder.build()?, batch: Vec::new(), row: 0, filter })
    }
}

impl Iterator for SiteMetaIter {
    type Item = Result<SiteMeta>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            while self.row >= self.batch.len() {
                match self.reader.next() {
                    None => return None,
                    Some(Err(e)) => {
                        return Some(Err(anyhow::Error::new(e).context("reading unified_sites batch")));
                    }
                    Some(Ok(b)) => match decode_sites_batch(&b) {
                        Ok(sites) => {
                            self.batch = sites;
                            self.row = 0;
                        }
                        Err(e) => return Some(Err(e)),
                    },
                }
            }
            // The while loop guarantees `self.row < self.batch.len()`; `get` keeps it panic-free.
            let site = self.batch.get(self.row)?.clone();
            self.row += 1;
            if let Some(filter) = &self.filter
                && !filter.overlaps_coords(site.start, site.end)
            {
                continue;
            }
            return Some(Ok(site));
        }
    }
}

/// A region's Parquet selection, computed once from `genotypes_columnar.parquet` statistics.
/// `geno_row_groups = (rg_start, rg_count)` prunes the large genotype file via `with_row_groups`;
/// `site_rows = (offset, limit)` (the same rows, globally) prunes the narrow sites file via
/// `with_offset`/`with_limit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RegionSlice {
    pub(crate) geno_row_groups: (usize, usize),
    pub(crate) site_rows: (usize, usize),
}

/// Compute the `RegionSlice` covering sites that could overlap `filter`, using the genotype file's
/// row-group statistics only (no data pages read). A group is a candidate unless its stats prove no
/// row overlaps: `min(start) + 1 > end_1based` (every row starts past the region) or
/// `max(end) < start_1based` (every row ends before it). Because `start` is coordinate-sorted the
/// candidates cluster into one run; the inclusive `[first, last]` span is a safe superset (a short
/// non-candidate group between two candidates is over-included, then dropped by the exact per-row
/// filter). A group lacking statistics is treated as a candidate (never drops an overlap). Empty
/// selection -> `((0, 0), (total_rows, 0))`.
/// `shard` is `(shards, shard_id)`: the candidate run is divided into `shards` contiguous
/// row-group ranges and this call returns the `shard_id`-th. A shard past the end of the run is
/// empty. `None` returns the whole run.
pub(crate) fn region_slice_sharded(
    store: &StoreDir,
    filter: &RegionFilter,
    shard: Option<(usize, usize)>,
) -> Result<RegionSlice> {
    let file = store.open("genotypes_columnar.parquet")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let arrow_schema = builder.schema();
    let parquet_schema = builder.parquet_schema();
    let row_groups = builder.metadata().row_groups();

    let start_conv = StatisticsConverter::try_new("start", arrow_schema.as_ref(), parquet_schema)?;
    let end_conv = StatisticsConverter::try_new("end", arrow_schema.as_ref(), parquet_schema)?;
    let start_mins = start_conv.row_group_mins(row_groups.iter())?;
    let end_maxes = end_conv.row_group_maxes(row_groups.iter())?;
    let start_mins = start_mins
        .as_any()
        .downcast_ref::<UInt64Array>()
        .context("start-min statistics did not decode as UInt64")?;
    let end_maxes = end_maxes
        .as_any()
        .downcast_ref::<UInt64Array>()
        .context("end-max statistics did not decode as UInt64")?;

    let row_counts: Vec<usize> = row_groups.iter().map(|rg| rg.num_rows() as usize).collect();
    let total: usize = row_counts.iter().sum();

    // Same 0-based -> 1-based `+ 1` as RegionFilter::overlaps_coords; kept explicit.
    #[allow(clippy::int_plus_one)]
    let is_candidate = |i: usize| -> bool {
        let min_start = (!start_mins.is_null(i)).then(|| start_mins.value(i));
        let max_end = (!end_maxes.is_null(i)).then(|| end_maxes.value(i));
        match (min_start, max_end) {
            // Genomic coordinates are far below u64::MAX, so `min_start + 1` cannot overflow.
            (Some(min_start), Some(max_end)) => {
                min_start + 1 <= filter.end_1based && max_end >= filter.start_1based
            }
            _ => true,
        }
    };

    let Some(first) = (0..row_groups.len()).find(|&i| is_candidate(i)) else {
        return Ok(RegionSlice { geno_row_groups: (0, 0), site_rows: (total, 0) });
    };
    let last = (0..row_groups.len())
        .rev()
        .find(|&i| is_candidate(i))
        .unwrap_or(first);

    // Shard the REGION's span, not the store's: the candidate run [first, last] is what this
    // region reads, so slicing it is what makes the shards partition exactly the region's
    // records. Sharding the whole store instead would hand most shards nothing to do and would
    // not line up with the region at all.
    let span_count = last - first + 1;
    let (rg_start, rg_count) = match shard {
        Some((shards, shard_id)) => {
            let (sub_start, sub_count) = crate::shard_row_group_range(span_count, shards, shard_id);
            (first + sub_start, sub_count)
        }
        None => (first, span_count),
    };
    if rg_count == 0 {
        // More shards than the region has row groups. Offset past every site row so the sites
        // reader yields nothing, matching the no-candidate return above.
        return Ok(RegionSlice { geno_row_groups: (rg_start, 0), site_rows: (total, 0) });
    }

    let offset: usize = row_counts[..rg_start].iter().sum();
    let limit: usize = row_counts[rg_start..rg_start + rg_count].iter().sum();
    Ok(RegionSlice { geno_row_groups: (rg_start, rg_count), site_rows: (offset, limit) })
}

/// Number of sites in `unified_sites.parquet` rows `[0, site_row_offset)` that pass `filter`.
///
/// Region-sharded pgen needs the exact count of records the earlier shards emit, because that is
/// what pgen's LD restart keys on and row-group statistics only bound it. Rows in non-candidate
/// row groups provably cannot pass, so counting from row 0 is both exact and simpler than
/// counting from the region's first row. Projects `start`/`end` only -- no genotype decode.
pub(crate) fn count_filtered_sites_before(
    store: &StoreDir,
    filter: &RegionFilter,
    site_row_offset: usize,
) -> Result<usize> {
    if site_row_offset == 0 {
        return Ok(0);
    }
    let file = store.open("unified_sites.parquet")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let projection = ProjectionMask::columns(builder.parquet_schema(), ["start", "end"]);
    let reader = builder.with_projection(projection).with_limit(site_row_offset).build()?;

    let mut passing = 0usize;
    for batch in reader {
        let batch = batch?;
        let starts = batch
            .column_by_name("start")
            .context("unified_sites.parquet has no `start` column")?
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("`start` did not decode as UInt64")?;
        let ends = batch
            .column_by_name("end")
            .context("unified_sites.parquet has no `end` column")?
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("`end` did not decode as UInt64")?;
        for row in 0..batch.num_rows() {
            if filter.overlaps_coords(starts.value(row), ends.value(row)) {
                passing += 1;
            }
        }
    }
    Ok(passing)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{
        BinaryBuilder, BooleanArray, Float64Builder, ListBuilder, UInt16Array, UInt32Array,
        UInt32Builder, UInt64Array,
    };
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;
    use glnexus_storage::{dp_gq_packed, rnc_packed};
    use parquet::arrow::ArrowWriter;
    use std::sync::Arc;

    #[test]
    fn flat_field_distinguishes_absent_from_empty() {
        // The whole reason `present` exists: BCF writes MISSING+padding for absent and
        // padding-only for present-but-empty, so these must not collapse together.
        let mut field = FlatSidecarField::new(2);
        field.clear(2);
        field.push_absent();
        field.push_slots(std::iter::empty());
        assert_eq!(field.get(0), None, "absent");
        assert_eq!(field.get(1), Some(&[][..]), "present but empty");
    }

    #[test]
    fn flat_field_round_trips_slots_including_null_slots() {
        let mut field = FlatSidecarField::new(3);
        field.clear(3);
        field.push_slots([Some(10), None, Some(3)].into_iter());
        field.push_absent();
        field.push_slots([Some(7)].into_iter());
        assert_eq!(field.get(0), Some(&[Some(10), None, Some(3)][..]));
        assert_eq!(field.get(1), None);
        assert_eq!(field.get(2), Some(&[Some(7)][..]));
        assert_eq!(field.len(), 3);
        assert!(!field.is_empty());
    }

    #[test]
    fn flat_field_get_past_the_end_is_none() {
        let mut field = FlatSidecarField::new(1);
        field.clear(1);
        field.push_slots([Some(1)].into_iter());
        assert_eq!(field.get(9), None, "out of range must not panic");
    }

    #[test]
    fn flat_field_clear_reuses_buffers_without_leaking_previous_rows() {
        let mut field = FlatSidecarField::new(2);
        field.clear(2);
        field.push_slots([Some(1), Some(2)].into_iter());
        field.push_slots([Some(3)].into_iter());
        field.clear(2);
        field.push_absent();
        field.push_slots([Some(9)].into_iter());
        assert_eq!(field.get(0), None);
        assert_eq!(field.get(1), Some(&[Some(9)][..]), "no bleed from the previous row");
        assert_eq!(field.len(), 2);
    }

    #[test]
    fn a_field_marked_absent_reads_none_for_every_sample_without_per_sample_pushes() {
        // An older AD-only sidecar has no pl/sb columns at all; that case must stay tolerated
        // (decode.rs:250) and must not cost one push per sample per row on the non-liftover paths.
        let mut field = FlatSidecarField::new(4);
        field.clear(4);
        field.mark_absent();
        for sample in 0..4 {
            assert_eq!(field.get(sample), None, "sample {sample}");
        }
        assert_eq!(field.len(), 0, "absent costs no per-sample storage");
        assert!(field.is_empty());
    }

    #[test]
    fn clear_lifts_a_previous_absent_mark() {
        let mut field = FlatSidecarField::new(1);
        field.clear(1);
        field.mark_absent();
        field.clear(1);
        field.push_slots([Some(5)].into_iter());
        assert_eq!(field.get(0), Some(&[Some(5)][..]), "absent must not be sticky across rows");
    }

    #[test]
    fn adaptive_batch_rows_trades_rows_against_store_width() {
        // Narrow stores must keep arrow-rs's own default, or the validated 5k concordance run
        // would decode differently than it did when its floor was established.
        assert_eq!(adaptive_batch_rows(5_000), 1024);
        assert_eq!(adaptive_batch_rows(7_812), 1024);
        assert_eq!(adaptive_batch_rows(7_813), 1023);

        assert_eq!(adaptive_batch_rows(25_000), 320);
        assert_eq!(adaptive_batch_rows(80_000), 100);

        // The floor keeps per-batch overhead bounded no matter how wide the store gets, and
        // num_samples is never 0 in practice (block_layout rejects a store with no gt blocks) --
        // but the division must not panic if it ever were.
        assert_eq!(adaptive_batch_rows(1_000_000), 64);
        assert_eq!(adaptive_batch_rows(0), 1024);
    }

    fn write_parquet(dir: &std::path::Path, name: &str, batch: RecordBatch) {
        let file = std::fs::File::create(dir.join(name)).unwrap();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
    }

    fn make_unified_sites_batch() -> RecordBatch {
        // Schema mirrors the relevant columns from unified_site_schema() in
        // glnexus-storage/src/schema.rs: Binary (not Large), List items non-nullable.
        let alt_alleles_field = Arc::new(Field::new("item", DataType::Binary, false));
        let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
        let af_field = Arc::new(Field::new("item", DataType::Float64, false));

        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ref_allele", DataType::Binary, false),
            Field::new(
                "alt_alleles",
                DataType::List(Arc::clone(&alt_alleles_field)),
                false,
            ),
            Field::new(
                "ac",
                DataType::List(Arc::clone(&ac_field)),
                false,
            ),
            Field::new(
                "af",
                DataType::List(Arc::clone(&af_field)),
                false,
            ),
            Field::new("an", DataType::UInt32, false),
            Field::new("monoallelic", DataType::Boolean, false),
        ]));

        // Site 0: biallelic, ref="A", alt=["T"], ac=[10], af=[0.1], an=100, mono=false
        // Site 1: multiallelic, ref="A", alt=["A","AT"] (brief example), ac=[5,3], af=[0.05,0.03], an=200, mono=true
        let start = Arc::new(UInt64Array::from(vec![1000u64, 2000u64]));
        let end = Arc::new(UInt64Array::from(vec![1001u64, 2001u64]));

        let mut ref_builder = BinaryBuilder::new();
        ref_builder.append_value(b"A");
        ref_builder.append_value(b"A");
        let ref_allele = Arc::new(ref_builder.finish());

        let mut alt_builder =
            ListBuilder::new(BinaryBuilder::new()).with_field(Arc::clone(&alt_alleles_field));
        alt_builder.values().append_value(b"T");
        alt_builder.append(true);
        alt_builder.values().append_value(b"A");
        alt_builder.values().append_value(b"AT");
        alt_builder.append(true);
        let alt_alleles = Arc::new(alt_builder.finish());

        let mut ac_builder =
            ListBuilder::new(UInt32Builder::new()).with_field(Arc::clone(&ac_field));
        ac_builder.values().append_value(10u32);
        ac_builder.append(true);
        ac_builder.values().append_value(5u32);
        ac_builder.values().append_value(3u32);
        ac_builder.append(true);
        let ac = Arc::new(ac_builder.finish());

        let mut af_builder =
            ListBuilder::new(Float64Builder::new()).with_field(Arc::clone(&af_field));
        af_builder.values().append_value(0.1f64);
        af_builder.append(true);
        af_builder.values().append_value(0.05f64);
        af_builder.values().append_value(0.03f64);
        af_builder.append(true);
        let af = Arc::new(af_builder.finish());

        let an = Arc::new(UInt32Array::from(vec![100u32, 200u32]));
        let monoallelic = Arc::new(BooleanArray::from(vec![false, true]));

        RecordBatch::try_new(
            schema,
            vec![start, end, ref_allele, alt_alleles, ac, af, an, monoallelic],
        )
        .unwrap()
    }

    #[test]
    fn decode_sites_batch_decodes_all_fields() {
        // Field-level decode check for the shared unified_sites decoder (used by the streaming
        // PairedReader). Covers multiallelic alt_alleles and multi-value ac/af.
        let sites = decode_sites_batch(&make_unified_sites_batch()).unwrap();

        assert_eq!(sites.len(), 2);

        let s0 = &sites[0];
        assert_eq!(s0.start, 1000);
        assert_eq!(s0.end, 1001);
        assert_eq!(s0.ref_allele, b"A".to_vec());
        assert_eq!(s0.alt_alleles, vec![b"T".to_vec()]);
        assert_eq!(s0.ac, vec![10u32]);
        assert!((s0.af[0] - 0.1).abs() < 1e-9);
        assert_eq!(s0.an, 100);
        assert!(!s0.monoallelic);

        let s1 = &sites[1];
        assert_eq!(s1.start, 2000);
        assert_eq!(s1.end, 2001);
        assert_eq!(s1.ref_allele, b"A".to_vec());
        assert_eq!(s1.alt_alleles, vec![b"A".to_vec(), b"AT".to_vec()]);
        assert_eq!(s1.ac, vec![5u32, 3u32]);
        assert!((s1.af[0] - 0.05).abs() < 1e-9);
        assert!((s1.af[1] - 0.03).abs() < 1e-9);
        assert_eq!(s1.an, 200);
        assert!(s1.monoallelic);

        // No qual column in make_unified_sites_batch -> None (backward-compat with old stores).
        assert_eq!(s0.qual, None);
    }

    #[test]
    fn decode_sites_batch_reads_qual_when_present() {
        // With a qual column present, SiteMeta.qual is Some(value). Absence -> None is
        // covered by decode_sites_batch_decodes_all_fields (make_unified_sites_batch has
        // no qual column).
        let base = make_unified_sites_batch();
        let qual = Arc::new(arrow::array::Int32Array::from(vec![58, 142]));
        let mut fields: Vec<Arc<Field>> = base.schema().fields().iter().cloned().collect();
        fields.push(Arc::new(Field::new("qual", DataType::Int32, false)));
        let schema = Arc::new(Schema::new(
            fields.iter().map(|f| f.as_ref().clone()).collect::<Vec<_>>(),
        ));
        let mut columns = base.columns().to_vec();
        columns.push(qual);
        let batch = RecordBatch::try_new(schema, columns).unwrap();

        let sites = decode_sites_batch(&batch).unwrap();
        assert_eq!(sites[0].qual, Some(58));
        assert_eq!(sites[1].qual, Some(142));
    }

    #[test]
    fn site_meta_iter_streams_all_sites_in_order() {
        // The Pass-1 GDS sites source: iterate unified_sites.parquet one SiteMeta at a time.
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        let sites: Vec<SiteMeta> = SiteMetaIter::open_filtered(&StoreDir::local(dir.path()), None, None)
            .unwrap()
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(sites.iter().map(|s| s.start).collect::<Vec<_>>(), vec![1000, 2000]);
        assert_eq!(sites[1].alt_alleles, vec![b"A".to_vec(), b"AT".to_vec()]);
    }

    #[test]
    fn open_genotypes_reads_layout_and_batches() {
        let dir = tempfile::tempdir().unwrap();
        let geno = make_geno_batch(&[1000u64, 2000u64], &[1001u64, 2001u64], 2);
        write_parquet(dir.path(), "genotypes_columnar.parquet", geno);
        let (reader, layout) = open_genotypes(&StoreDir::local(dir.path()), None, None).unwrap();
        assert_eq!(layout.num_samples, 2);
        let rows: usize = reader.map(|b| b.unwrap().num_rows()).sum();
        assert_eq!(rows, 2);
    }

    /// Build a one-row `genotypes_columnar` batch with two blocks of 2 samples each,
    /// call `decode_calls`, and assert the four resulting `Call`s match the packed values.
    #[test]
    fn decode_calls_two_blocks() {
        // Inner field for every FixedSizeList column: UInt16, non-nullable (matches schema.rs).
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));

        // Helper: build a FixedSizeList(2) column from two u16 values (1 row × 2 samples).
        let make_col = |v0: u16, v1: u16| -> Arc<dyn arrow::array::Array> {
            let values: Arc<dyn arrow::array::Array> =
                Arc::new(UInt16Array::from(vec![v0, v1]));
            Arc::new(arrow::array::FixedSizeListArray::new(
                Arc::clone(&item_field),
                2,
                values,
                None,
            ))
        };

        // --- Block 0: samples 0 and 1 ---
        // sample 0: gt 0/1 = low=0, high=1 → packed = 0 | (1 << 8) = 0x0100
        // `0 |` is kept so the low/high byte split stays visually parallel with the
        // `0xFF | (2u16 << 8)` line below — these spell out the packed GT wire layout.
        #[allow(clippy::identity_op)]
        let gt0_s0: u16 = 0 | (1u16 << 8);
        // sample 1: gt ./2 → low=0xFF (missing), high=2 → packed = 0xFF | (2 << 8) = 0x02FF
        let gt0_s1: u16 = 0xFF | (2u16 << 8);

        let dpgq0_s0 = dp_gq_packed::pack(Some(10), Some(30));
        let dpgq0_s1 = dp_gq_packed::pack(None, None); // missing dp/gq

        let rnc0_s0 = rnc_packed::pack('.', '.');
        let rnc0_s1 = rnc_packed::pack('O', '.');

        // --- Block 1: samples 2 and 3 ---
        // sample 2: gt ./. → low=0xFF, high=0xFF
        let gt1_s2: u16 = 0xFF | (0xFFu16 << 8);
        // sample 3: gt 1/1 → low=1, high=1
        let gt1_s3: u16 = 1 | (1u16 << 8);

        let dpgq1_s2 = dp_gq_packed::pack(None, None);
        let dpgq1_s3 = dp_gq_packed::pack(Some(20), Some(60));

        let rnc1_s2 = rnc_packed::pack('D', 'D');
        let rnc1_s3 = rnc_packed::pack('.', '.');

        // Schema: start, end, then 3 columns per block (gt, dp_gq, rnc) × 2 blocks.
        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new(
                "gt_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "dp_gq_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "rnc_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "gt_block_1",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "dp_gq_block_1",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "rnc_block_1",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
        ]));

        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(UInt64Array::from(vec![1000u64])),
                Arc::new(UInt64Array::from(vec![1001u64])),
                make_col(gt0_s0, gt0_s1),
                make_col(dpgq0_s0, dpgq0_s1),
                make_col(rnc0_s0, rnc0_s1),
                make_col(gt1_s2, gt1_s3),
                make_col(dpgq1_s2, dpgq1_s3),
                make_col(rnc1_s2, rnc1_s3),
            ],
        )
        .unwrap();

        let layout = block_layout(&batch.schema()).unwrap();
        assert_eq!(layout.num_samples, 4);
        assert_eq!(layout.block_sizes, vec![2, 2]);

        let calls = decode_calls(&batch, 0, &layout).unwrap();
        assert_eq!(calls.len(), 4);

        // sample 0: 0/1, dp=10, gq=30, rnc=('.','.')
        assert_eq!(calls[0].gt, (Some(0), Some(1)));
        assert_eq!(calls[0].dp, Some(10));
        assert_eq!(calls[0].gq, Some(30));
        assert_eq!(calls[0].rnc, ('.', '.'));

        // sample 1: ./2, dp=None, gq=None, rnc=('O','.')
        assert_eq!(calls[1].gt, (None, Some(2)));
        assert_eq!(calls[1].dp, None);
        assert_eq!(calls[1].gq, None);
        assert_eq!(calls[1].rnc, ('O', '.'));

        // sample 2: ./., dp=None, gq=None, rnc=('D','D')
        assert_eq!(calls[2].gt, (None, None));
        assert_eq!(calls[2].dp, None);
        assert_eq!(calls[2].gq, None);
        assert_eq!(calls[2].rnc, ('D', 'D'));

        // sample 3: 1/1, dp=20, gq=60, rnc=('.','.')
        assert_eq!(calls[3].gt, (Some(1), Some(1)));
        assert_eq!(calls[3].dp, Some(20));
        assert_eq!(calls[3].gq, Some(60));
        assert_eq!(calls[3].rnc, ('.', '.'));
    }

    #[test]
    fn decode_censors_gq_on_overlapping_or_unphased_rnc() {
        use crate::samples::{BlockProjection, SampleSelection};
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let cells: [(u16, (char, char)); 4] = [
            (0xFF | (2u16 << 8), ('O', '.')),
            (0xFF | (0xFFu16 << 8), ('U', 'U')),
            (0xFF | (1u16 << 8), ('D', '.')),
            (0xFF | (3u16 << 8), ('.', 'O')),
        ];
        let column = |values: Vec<u16>| -> Arc<dyn arrow::array::Array> {
            Arc::new(arrow::array::FixedSizeListArray::new(
                Arc::clone(&item_field),
                4,
                Arc::new(UInt16Array::from(values)),
                None,
            ))
        };
        let block_field = |name: &str| {
            Field::new(name, DataType::FixedSizeList(Arc::clone(&item_field), 4), false)
        };
        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            block_field("gt_block_0"),
            block_field("dp_gq_block_0"),
            block_field("rnc_block_0"),
        ]));
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(UInt64Array::from(vec![1000u64])),
                Arc::new(UInt64Array::from(vec![1001u64])),
                column(cells.iter().map(|(gt, _)| *gt).collect()),
                column(vec![dp_gq_packed::pack(Some(12), Some(31)); 4]),
                column(cells.iter().map(|(_, (r0, r1))| rnc_packed::pack(*r0, *r1)).collect()),
            ],
        )
        .unwrap();
        // GLnexus keeps GQ only on the `D.` half-call; DP is never censored by these reasons.
        let expected_gq = vec![None, None, Some(31), None];

        let layout = block_layout(&batch.schema()).unwrap();
        let calls = decode_calls(&batch, 0, &layout).unwrap();
        assert_eq!(calls.iter().map(|call| call.gq).collect::<Vec<_>>(), expected_gq);
        assert!(calls.iter().all(|call| call.dp == Some(12)));

        let selection = SampleSelection { keep_indices: (0..4).collect() };
        let projection = BlockProjection::new(&selection, &[4]).unwrap();
        let projected = decode_calls_projected(&batch, 0, &projection).unwrap();
        assert_eq!(projected.iter().map(|call| call.gq).collect::<Vec<_>>(), expected_gq);
    }

    // ---- helpers reused by read_paired tests ----------------------------------------

    fn make_geno_batch(starts: &[u64], ends: &[u64], block_size: usize) -> RecordBatch {
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let n = starts.len();

        // Build FixedSizeList(block_size) filled with zeros for every row.
        let flat_zeros_gt: Vec<u16> = vec![0u16; n * block_size];
        let flat_zeros_dpgq: Vec<u16> = {
            let packed = dp_gq_packed::pack(None, None);
            vec![packed; n * block_size]
        };
        let flat_zeros_rnc: Vec<u16> = {
            let packed = rnc_packed::pack('.', '.');
            vec![packed; n * block_size]
        };

        let make_fsl = |vals: Vec<u16>| -> Arc<dyn arrow::array::Array> {
            Arc::new(arrow::array::FixedSizeListArray::new(
                Arc::clone(&item_field),
                block_size as i32,
                Arc::new(UInt16Array::from(vals)),
                None,
            ))
        };

        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new(
                "gt_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), block_size as i32),
                false,
            ),
            Field::new(
                "dp_gq_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), block_size as i32),
                false,
            ),
            Field::new(
                "rnc_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), block_size as i32),
                false,
            ),
        ]));

        RecordBatch::try_new(
            schema,
            vec![
                Arc::new(UInt64Array::from(starts.to_vec())),
                Arc::new(UInt64Array::from(ends.to_vec())),
                make_fsl(flat_zeros_gt),
                make_fsl(flat_zeros_dpgq),
                make_fsl(flat_zeros_rnc),
            ],
        )
        .unwrap()
    }

    /// Sharded open: a row-group range slices both the genotype row groups read and the
    /// positionally-paired sites, and the union of disjoint ranges reproduces the whole file.
    #[test]
    fn open_range_slices_sites_and_row_groups() {
        use parquet::file::properties::WriterProperties;
        let dir = tempfile::tempdir().unwrap();

        // 4 sites: starts 1000,2000,3000,4000.
        let alt_field = Arc::new(Field::new("item", DataType::Binary, false));
        let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
        let af_field = Arc::new(Field::new("item", DataType::Float64, false));
        let sites_schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ref_allele", DataType::Binary, false),
            Field::new("alt_alleles", DataType::List(Arc::clone(&alt_field)), false),
            Field::new("ac", DataType::List(Arc::clone(&ac_field)), false),
            Field::new("af", DataType::List(Arc::clone(&af_field)), false),
            Field::new("an", DataType::UInt32, false),
            Field::new("monoallelic", DataType::Boolean, false),
        ]));
        let mut ref_b = BinaryBuilder::new();
        let mut alt_b = ListBuilder::new(BinaryBuilder::new()).with_field(Arc::clone(&alt_field));
        let mut ac_b = ListBuilder::new(UInt32Builder::new()).with_field(Arc::clone(&ac_field));
        let mut af_b = ListBuilder::new(Float64Builder::new()).with_field(Arc::clone(&af_field));
        for _ in 0..4 {
            ref_b.append_value(b"A");
            alt_b.values().append_value(b"T");
            alt_b.append(true);
            ac_b.values().append_value(1u32);
            ac_b.append(true);
            af_b.values().append_value(0.1f64);
            af_b.append(true);
        }
        let sites_batch = RecordBatch::try_new(sites_schema, vec![
            Arc::new(UInt64Array::from(vec![1000u64, 2000, 3000, 4000])),
            Arc::new(UInt64Array::from(vec![1001u64, 2001, 3001, 4001])),
            Arc::new(ref_b.finish()),
            Arc::new(alt_b.finish()),
            Arc::new(ac_b.finish()),
            Arc::new(af_b.finish()),
            Arc::new(UInt32Array::from(vec![2u32, 2, 2, 2])),
            Arc::new(BooleanArray::from(vec![false, false, false, false])),
        ]).unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", sites_batch);

        // 4-row genotype parquet, row-group size 2 -> two row groups of 2 rows each.
        let geno = make_geno_batch(&[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2);
        let file = std::fs::File::create(dir.path().join("genotypes_columnar.parquet")).unwrap();
        let props = WriterProperties::builder()
            .set_max_row_group_row_count(Some(2))
            .build();
        let mut writer = ArrowWriter::try_new(file, geno.schema(), Some(props)).unwrap();
        writer.write(&geno).unwrap();
        writer.close().unwrap();

        // Second row group only (index 1, count 1) -> sites 3000,4000.
        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), Some((1, 1)), CallFields::Standard, None).unwrap();
        assert_eq!(reader.expected_site_count(), 2);
        let pairs: Vec<_> = reader.collect::<Result<_>>().unwrap();
        assert_eq!(pairs.iter().map(|(s, _)| s.start).collect::<Vec<_>>(), vec![3000, 4000]);

        // Full range reproduces every site in coordinate order.
        let full = PairedReader::open_range(&StoreDir::local(dir.path()), Some((0, 2)), CallFields::Standard, None).unwrap();
        assert_eq!(full.expected_site_count(), 4);
        let all: Vec<_> = full.collect::<Result<_>>().unwrap();
        assert_eq!(all.iter().map(|(s, _)| s.start).collect::<Vec<_>>(), vec![1000, 2000, 3000, 4000]);
    }

    /// Writes a 4-site, 2-sample store (`unified_sites.parquet` + `genotypes_columnar.parquet`)
    /// with `rg_rows` rows per genotype row group. Mirrors the construction in
    /// `open_range_slices_sites_and_row_groups`.
    fn write_two_row_group_store(dir: &std::path::Path, rg_rows: usize) {
        use parquet::file::properties::WriterProperties;

        let alt_field = Arc::new(Field::new("item", DataType::Binary, false));
        let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
        let af_field = Arc::new(Field::new("item", DataType::Float64, false));
        let sites_schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ref_allele", DataType::Binary, false),
            Field::new("alt_alleles", DataType::List(Arc::clone(&alt_field)), false),
            Field::new("ac", DataType::List(Arc::clone(&ac_field)), false),
            Field::new("af", DataType::List(Arc::clone(&af_field)), false),
            Field::new("an", DataType::UInt32, false),
            Field::new("monoallelic", DataType::Boolean, false),
        ]));
        let mut ref_b = BinaryBuilder::new();
        let mut alt_b = ListBuilder::new(BinaryBuilder::new()).with_field(Arc::clone(&alt_field));
        let mut ac_b = ListBuilder::new(UInt32Builder::new()).with_field(Arc::clone(&ac_field));
        let mut af_b = ListBuilder::new(Float64Builder::new()).with_field(Arc::clone(&af_field));
        for _ in 0..4 {
            ref_b.append_value(b"A");
            alt_b.values().append_value(b"T");
            alt_b.append(true);
            ac_b.values().append_value(1u32);
            ac_b.append(true);
            af_b.values().append_value(0.1f64);
            af_b.append(true);
        }
        let sites_batch = RecordBatch::try_new(sites_schema, vec![
            Arc::new(UInt64Array::from(vec![1000u64, 2000, 3000, 4000])),
            Arc::new(UInt64Array::from(vec![1001u64, 2001, 3001, 4001])),
            Arc::new(ref_b.finish()),
            Arc::new(alt_b.finish()),
            Arc::new(ac_b.finish()),
            Arc::new(af_b.finish()),
            Arc::new(UInt32Array::from(vec![2u32, 2, 2, 2])),
            Arc::new(BooleanArray::from(vec![false, false, false, false])),
        ]).unwrap();
        write_parquet(dir, "unified_sites.parquet", sites_batch);

        let geno = make_geno_batch(&[1000, 2000, 3000, 4000], &[1001, 2001, 3001, 4001], 2);
        let file = std::fs::File::create(dir.join("genotypes_columnar.parquet")).unwrap();
        let props = WriterProperties::builder()
            .set_max_row_group_row_count(Some(rg_rows))
            .build();
        let mut writer = ArrowWriter::try_new(file, geno.schema(), Some(props)).unwrap();
        writer.write(&geno).unwrap();
        writer.close().unwrap();
    }

    #[test]
    fn num_row_groups_counts_groups() {
        // Build a store whose genotypes_columnar has multiple row groups (max 2 rows per group).
        let dir = tempfile::tempdir().unwrap();
        write_two_row_group_store(dir.path(), 2);
        assert_eq!(num_genotype_row_groups(&StoreDir::local(dir.path())).unwrap(), 2);
    }

    #[test]
    fn row_group_span_covers_the_requested_sites_and_discards_only_within_the_first_group() {
        // Three groups of 100, 100, 50. Sites 150..250 start mid-group-1 and end mid-group-2.
        let rows = [100usize, 100, 50];
        let (first, end, discard) = row_group_span_for_sites(&rows, 150..250).unwrap();
        assert_eq!(first, 1, "site 150 lives in group 1");
        assert_eq!(end, 3, "site 249 lives in group 2, so the span is exclusive-end 3");
        assert_eq!(discard, 50, "group 1 starts at site 100, so discard 50 leading rows");
        assert!(discard < rows[first], "discard is bounded by ONE row group, never more");
    }

    #[test]
    fn row_group_span_on_an_exact_boundary_discards_nothing() {
        let rows = [100usize, 100, 50];
        let (first, end, discard) = row_group_span_for_sites(&rows, 100..200).unwrap();
        assert_eq!((first, end, discard), (1, 2, 0));
    }

    #[test]
    fn row_group_span_clamps_a_range_past_the_end_and_rejects_an_empty_one() {
        let rows = [100usize, 100];
        let (first, end, discard) = row_group_span_for_sites(&rows, 150..999).unwrap();
        assert_eq!((first, end, discard), (1, 2, 50));
        assert!(row_group_span_for_sites(&rows, 50..50).is_none(), "empty range has no span");
        assert!(row_group_span_for_sites(&rows, 200..300).is_none(), "range past the end");
    }

    #[test]
    fn genotype_row_group_rows_sums_to_the_store_row_count() {
        // t_base is 3,181 row groups totalling 12,724 rows.
        let dir = std::path::Path::new("../../t_base");
        if !dir.join("genotypes_columnar.parquet").exists() {
            eprintln!("skipping: no t_base");
            return;
        }
        let rows = genotype_row_group_rows(&StoreDir::local(dir)).unwrap();
        assert_eq!(rows.len(), num_genotype_row_groups(&StoreDir::local(dir)).unwrap(),
                   "one entry per row group");
        assert_eq!(rows.iter().sum::<usize>(), 12_724);
    }

    #[test]
    fn reader_footer_memory_counts_the_sidecar_only_when_present() {
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        let without = reader_footer_memory_bytes(&StoreDir::local(dir.path())).unwrap();
        assert!(without > 0);
        // A vcz reader opens the sidecar whenever it exists, so its footer must join the charge
        // then -- and must not fail the export when a non-liftover store has none.
        write_format_fields_sidecar(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[vec![None, None], vec![None, None]],
        );
        let with = reader_footer_memory_bytes(&StoreDir::local(dir.path())).unwrap();
        assert!(with > without, "{with} B with the sidecar against {without} B without");
    }

    #[test]
    fn open_range_zero_count_is_header_only() {
        let dir = tempfile::tempdir().unwrap();
        write_two_row_group_store(dir.path(), 2);
        // A shard past the last row group (count 0) must not error — it yields zero sites.
        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), Some((5, 0)), CallFields::Standard, None).unwrap();
        assert_eq!(reader.expected_site_count(), 0);
        // And an in-range zero-count shard is also empty.
        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), Some((0, 0)), CallFields::Standard, None).unwrap();
        assert_eq!(reader.expected_site_count(), 0);
    }

    // ---- streaming PairedReader (M7) ------------------------------------------------

    #[test]
    fn paired_reader_streams_without_materializing_all_sites() {
        // Whole-file open: expected_site_count comes from metadata (no resident Vec<SiteMeta>),
        // and the reader still yields every paired site in order.
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        let geno = make_geno_batch(&[1000u64, 2000u64], &[1001u64, 2001u64], 2);
        write_parquet(dir.path(), "genotypes_columnar.parquet", geno);

        let reader = PairedReader::open(&StoreDir::local(dir.path())).unwrap();
        assert_eq!(reader.expected_site_count(), 2);
        let pairs: Vec<_> = reader.collect::<Result<_>>().unwrap();
        assert_eq!(pairs.iter().map(|(s, _)| s.start).collect::<Vec<_>>(), vec![1000, 2000]);
    }

    #[test]
    fn paired_reader_streaming_start_end_mismatch_is_err() {
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        // geno row 1 start (9999) disagrees with unified_sites row 1 (2000).
        let geno = make_geno_batch(&[1000u64, 9999u64], &[1001u64, 2001u64], 2);
        write_parquet(dir.path(), "genotypes_columnar.parquet", geno);

        let reader = PairedReader::open(&StoreDir::local(dir.path())).unwrap();
        let result: Result<Vec<_>> = reader.collect();
        assert!(result.is_err(), "streaming reader must reject (start,end) disagreement");
        assert!(result.unwrap_err().to_string().contains("mismatch"));
    }

    #[test]
    fn paired_reader_streaming_more_geno_than_sites_is_err() {
        let dir = tempfile::tempdir().unwrap();
        // unified_sites: 2 rows; genotypes_columnar: 3 rows.
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        let geno = make_geno_batch(&[1000u64, 2000u64, 3000u64], &[1001u64, 2001u64, 3001u64], 2);
        write_parquet(dir.path(), "genotypes_columnar.parquet", geno);

        let reader = PairedReader::open(&StoreDir::local(dir.path())).unwrap();
        let result: Result<Vec<_>> = reader.collect();
        assert!(result.is_err(), "streaming reader must reject more genotype rows than sites");
        assert!(result.unwrap_err().to_string().contains("more rows than unified_sites"));
    }

    /// Verify that `decode_calls` returns `Err` when `dp_gq_block_0` has a different
    /// `value_length` than `gt_block_0`.
    #[test]
    fn decode_calls_block_length_mismatch_is_err() {
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));

        // gt_block_0: FixedSizeList(2) — 2 samples per row
        let gt_col: Arc<dyn arrow::array::Array> = Arc::new(FixedSizeListArray::new(
            Arc::clone(&item_field),
            2,
            Arc::new(UInt16Array::from(vec![0u16, 0u16])),
            None,
        ));
        // dp_gq_block_0: FixedSizeList(3) — intentionally wrong size
        let dpgq_col: Arc<dyn arrow::array::Array> = Arc::new(FixedSizeListArray::new(
            Arc::clone(&item_field),
            3,
            Arc::new(UInt16Array::from(vec![0u16, 0u16, 0u16])),
            None,
        ));
        // rnc_block_0: FixedSizeList(2) — correct size
        let rnc_col: Arc<dyn arrow::array::Array> = Arc::new(FixedSizeListArray::new(
            Arc::clone(&item_field),
            2,
            Arc::new(UInt16Array::from(vec![0u16, 0u16])),
            None,
        ));

        let schema = Arc::new(Schema::new(vec![
            Field::new(
                "gt_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
            Field::new(
                "dp_gq_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 3),
                false,
            ),
            Field::new(
                "rnc_block_0",
                DataType::FixedSizeList(Arc::clone(&item_field), 2),
                false,
            ),
        ]));

        let batch = RecordBatch::try_new(schema, vec![gt_col, dpgq_col, rnc_col]).unwrap();

        let layout = BlockLayout {
            num_samples: 2,
            block_sizes: vec![2],
        };

        let result = decode_calls(&batch, 0, &layout);
        assert!(result.is_err());
        let msg = result.unwrap_err().to_string();
        assert!(
            msg.contains("mismatch"),
            "expected 'mismatch' in error: {msg}"
        );
    }

    // ---- region_slice_sharded (row-group pruning) --------------------------------------

    fn write_geno_rg(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        rg_rows: usize,
        stats: bool,
    ) {
        use parquet::file::properties::{EnabledStatistics, WriterProperties};
        let geno = make_geno_batch(starts, ends, 2); // 2 samples per block
        let enabled = if stats { EnabledStatistics::Chunk } else { EnabledStatistics::None };
        let props = WriterProperties::builder()
            .set_max_row_group_row_count(Some(rg_rows))
            .set_statistics_enabled(enabled)
            .build();
        let file = std::fs::File::create(dir.join("genotypes_columnar.parquet")).unwrap();
        let mut w = ArrowWriter::try_new(file, geno.schema(), Some(props)).unwrap();
        w.write(&geno).unwrap();
        w.close().unwrap();
    }

    #[test]
    fn region_slice_prunes_to_overlapping_row_groups() {
        // 6 sites, row groups of 2: rg0 starts 1000,2000 / rg1 3000,4000 / rg2 5000,6000 (0-based).
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000, 5000, 6000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        // Region chr:3001-4001 (1-based) -> starts 3000,4000 -> only rg1.
        let f = RegionFilter { start_1based: 3001, end_1based: 4001, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &f, None).unwrap();
        assert_eq!(
            slice,
            RegionSlice { geno_row_groups: (1, 1), site_rows: (2, 2) }
        );
    }

    #[test]
    fn region_slice_empty_when_region_outside_all_groups() {
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        let f = RegionFilter { start_1based: 9_000_000, end_1based: 9_000_100, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &f, None).unwrap();
        assert_eq!(
            slice,
            RegionSlice { geno_row_groups: (0, 0), site_rows: (4, 0) }
        );
    }

    #[test]
    fn region_slice_without_stats_selects_all_as_superset() {
        // Statistics disabled -> no group can be excluded -> whole file (safe superset).
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, false);
        let f = RegionFilter { start_1based: 3001, end_1based: 4001, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &f, None).unwrap();
        assert_eq!(
            slice,
            RegionSlice { geno_row_groups: (0, 2), site_rows: (0, 4) }
        );
    }

    #[test]
    fn region_slice_spans_sandwiched_non_candidate_group() {
        // `max_end` is not monotonic under overlap semantics: a candidate row group (via a
        // spanning record) can precede a non-candidate group that precedes another candidate.
        // The `[first, last]` span must still bracket the middle non-candidate (a safe superset
        // the exact per-row filter trims), rather than treat candidates as strictly contiguous.
        // Row groups of 2 (0-based starts / 1-based-inclusive ends):
        //   rg0 starts 10,20   ends 11,150  -> site @20 spans to 150 (reaches region [100,200])
        //   rg1 starts 30,40   ends 31,41   -> all end < 100 (a gap): NON-candidate
        //   rg2 starts 120,130 ends 121,131 -> POS 121/131 inside [100,200]
        let dir = tempfile::tempdir().unwrap();
        let starts = [10u64, 20, 30, 40, 120, 130];
        let ends = [11u64, 150, 31, 41, 121, 131];
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        let f = RegionFilter { start_1based: 100, end_1based: 200, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &f, None).unwrap();
        // rg0 candidate (max_end 150 >= 100), rg1 excluded (max_end 41 < 100), rg2 candidate;
        // span [0, 2] includes the sandwiched rg1 -> whole file, trimmed later by the exact filter.
        assert_eq!(
            slice,
            RegionSlice { geno_row_groups: (0, 3), site_rows: (0, 6) }
        );
    }

    #[test]
    fn sharded_region_slices_partition_the_unsharded_slice() {
        let dir = tempfile::tempdir().unwrap();
        // 8 sites, row groups of 2 -> rg0 1000,2000 / rg1 3000,4000 / rg2 5000,6000 / rg3 7000,8000
        let starts = [1000u64, 2000, 3000, 4000, 5000, 6000, 7000, 8000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        // Region chr:3001-6001 (1-based) spans rg1 and rg2.
        let filter = RegionFilter { start_1based: 3001, end_1based: 6001, claim_after_1based: 0 };

        let whole = region_slice_sharded(&StoreDir::local(dir.path()), &filter, None).unwrap();
        assert_eq!(whole, RegionSlice { geno_row_groups: (1, 2), site_rows: (2, 4) });

        let first = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((2, 0))).unwrap();
        let second = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((2, 1))).unwrap();
        assert_eq!(first, RegionSlice { geno_row_groups: (1, 1), site_rows: (2, 2) });
        assert_eq!(second, RegionSlice { geno_row_groups: (2, 1), site_rows: (4, 2) });

        // Partition: starts where the region starts, contiguous, no overlap, union == whole.
        assert_eq!(first.geno_row_groups.0, whole.geno_row_groups.0);
        assert_eq!(second.geno_row_groups.0, first.geno_row_groups.0 + first.geno_row_groups.1);
        assert_eq!(first.geno_row_groups.1 + second.geno_row_groups.1, whole.geno_row_groups.1);
        assert_eq!(first.site_rows.1 + second.site_rows.1, whole.site_rows.1);
    }

    #[test]
    fn sharded_region_slice_yields_empty_shards_past_the_span() {
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000, 5000, 6000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        // Region chr:3001-4001 covers rg1 only -> a 3-way shard leaves shards 1 and 2 empty.
        let filter = RegionFilter { start_1based: 3001, end_1based: 4001, claim_after_1based: 0 };

        let first = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((3, 0))).unwrap();
        assert_eq!(first.geno_row_groups, (1, 1));
        for shard_id in [1usize, 2] {
            let empty = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((3, shard_id))).unwrap();
            assert_eq!(empty.geno_row_groups.1, 0, "shard {shard_id} must be empty");
            assert_eq!(empty.site_rows.1, 0, "shard {shard_id} must read no site rows");
        }
    }

    #[test]
    fn sharded_region_slice_of_an_out_of_range_region_is_empty_for_every_shard() {
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        let filter =
            RegionFilter { start_1based: 9_000_000, end_1based: 9_000_100, claim_after_1based: 0 };
        for shard_id in [0usize, 1] {
            let slice = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((2, shard_id))).unwrap();
            assert_eq!(slice, RegionSlice { geno_row_groups: (0, 0), site_rows: (4, 0) });
        }
    }

    // ---- PairedReader::open_filtered (region export, per-row skipping) ---------------

    fn write_sites_rg(dir: &std::path::Path, starts: &[u64], ends: &[u64], rg_rows: usize) {
        use parquet::file::properties::WriterProperties;
        let alt_field = Arc::new(Field::new("item", DataType::Binary, false));
        let ac_field = Arc::new(Field::new("item", DataType::UInt32, false));
        let af_field = Arc::new(Field::new("item", DataType::Float64, false));
        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ref_allele", DataType::Binary, false),
            Field::new("alt_alleles", DataType::List(Arc::clone(&alt_field)), false),
            Field::new("ac", DataType::List(Arc::clone(&ac_field)), false),
            Field::new("af", DataType::List(Arc::clone(&af_field)), false),
            Field::new("an", DataType::UInt32, false),
            Field::new("monoallelic", DataType::Boolean, false),
        ]));
        let mut ref_b = BinaryBuilder::new();
        let mut alt_b = ListBuilder::new(BinaryBuilder::new()).with_field(Arc::clone(&alt_field));
        let mut ac_b = ListBuilder::new(UInt32Builder::new()).with_field(Arc::clone(&ac_field));
        let mut af_b = ListBuilder::new(Float64Builder::new()).with_field(Arc::clone(&af_field));
        for _ in 0..starts.len() {
            ref_b.append_value(b"A");
            alt_b.values().append_value(b"T");
            alt_b.append(true);
            ac_b.values().append_value(1u32);
            ac_b.append(true);
            af_b.values().append_value(0.1f64);
            af_b.append(true);
        }
        let batch = RecordBatch::try_new(schema.clone(), vec![
            Arc::new(UInt64Array::from(starts.to_vec())),
            Arc::new(UInt64Array::from(ends.to_vec())),
            Arc::new(ref_b.finish()),
            Arc::new(alt_b.finish()),
            Arc::new(ac_b.finish()),
            Arc::new(af_b.finish()),
            Arc::new(UInt32Array::from(vec![2u32; starts.len()])),
            Arc::new(BooleanArray::from(vec![false; starts.len()])),
        ]).unwrap();
        let props = WriterProperties::builder().set_max_row_group_row_count(Some(rg_rows)).build();
        let file = std::fs::File::create(dir.join("unified_sites.parquet")).unwrap();
        let mut w = ArrowWriter::try_new(file, schema, Some(props)).unwrap();
        w.write(&batch).unwrap();
        w.close().unwrap();
    }

    #[test]
    fn site_meta_iter_open_filtered_selects_region_sites() {
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000];
        let ends = [1001u64, 3500, 3001, 4001];
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        write_sites_rg(dir.path(), &starts, &ends, 2);
        let filter = RegionFilter { start_1based: 3001, end_1based: 3600, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &filter, None).unwrap();
        let got: Vec<u64> =
            SiteMetaIter::open_filtered(&StoreDir::local(dir.path()), Some(slice.site_rows), Some(filter))
                .unwrap()
                .map(|s| s.unwrap().start)
                .collect();
        assert_eq!(got, vec![2000, 3000]);
    }

    #[test]
    fn open_filtered_yields_only_overlapping_sites() {
        let dir = tempfile::tempdir().unwrap();
        // 4 sites at 0-based starts 1000,2000,3000,4000; site 2000 spans to end 3500.
        let starts = [1000u64, 2000, 3000, 4000];
        let ends = [1001u64, 3500, 3001, 4001];
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        write_sites_rg(dir.path(), &starts, &ends, 2);

        // Region chr:3001-3600 (1-based). Overlaps: site 3000 (POS 3001) and the spanning site
        // 2000 (end 3500 >= 3001). Sites 1000 and 4000 excluded.
        let filter = RegionFilter { start_1based: 3001, end_1based: 3600, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &filter, None).unwrap();
        let reader = PairedReader::open_filtered(&StoreDir::local(dir.path()), slice, filter, CallFields::Standard, None).unwrap();
        let got: Vec<u64> = reader.map(|r| r.unwrap().0.start).collect();
        assert_eq!(got, vec![2000, 3000], "spanning-upstream + interior sites only");
    }

    #[test]
    fn count_filtered_sites_before_counts_only_passing_rows() {
        let dir = tempfile::tempdir().unwrap();
        // 6 sites at 0-based starts 1000..6000; the region admits 3000, 4000 and 5000.
        let starts = [1000u64, 2000, 3000, 4000, 5000, 6000];
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_sites_rg(dir.path(), &starts, &ends, 2);
        let filter = RegionFilter { start_1based: 3001, end_1based: 5001, claim_after_1based: 0 };

        assert_eq!(count_filtered_sites_before(&StoreDir::local(dir.path()), &filter, 0).unwrap(), 0);
        // Rows 0..2 are starts 1000,2000 -- both outside the region.
        assert_eq!(count_filtered_sites_before(&StoreDir::local(dir.path()), &filter, 2).unwrap(), 0);
        // Rows 0..4 add starts 3000,4000 -- both inside.
        assert_eq!(count_filtered_sites_before(&StoreDir::local(dir.path()), &filter, 4).unwrap(), 2);
        // Rows 0..6 add 5000 (inside) and 6000 (outside).
        assert_eq!(count_filtered_sites_before(&StoreDir::local(dir.path()), &filter, 6).unwrap(), 3);
    }

    #[test]
    fn count_filtered_sites_before_composes_with_region_slice_sharded_variant_offset() {
        // Neither function alone exercises the pgen arm's actual call: it feeds
        // `region_slice_sharded`'s `site_rows.0` straight into `count_filtered_sites_before` to get
        // `region_shard_variant_offset`. Asserting the exact per-shard VALUES here, rather than a
        // pgen-file record count that `variant_offset` structurally cannot influence (see the
        // `pgen_region_shards_carry_exact_global_variant_offsets` test), is what closes the blind
        // spot: a wrong value from either function, or from their composition, now fails directly.
        let dir = tempfile::tempdir().unwrap();
        // 8 sites at 0-based starts 1000..8000, row groups of 2 -> 4 row groups.
        let starts: Vec<u64> = (0..8).map(|i| 1000 + i * 1000).collect();
        let ends: Vec<u64> = starts.iter().map(|s| s + 1).collect();
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        write_sites_rg(dir.path(), &starts, &ends, 2);
        let filter = RegionFilter { start_1based: 2001, end_1based: 7001, claim_after_1based: 0 };

        let offsets: Vec<usize> = (0..3)
            .map(|shard_id| {
                let slice = region_slice_sharded(&StoreDir::local(dir.path()), &filter, Some((3, shard_id))).unwrap();
                count_filtered_sites_before(&StoreDir::local(dir.path()), &filter, slice.site_rows.0).unwrap()
            })
            .collect();
        // Measured directly from the running code: shard 0 reads row groups (0,2) with no rows
        // before it (offset 0); shard 1's window starts after 4 site rows, of which 3 pass the
        // filter; shard 2's window starts after 6 site rows, of which 5 pass.
        assert_eq!(offsets, vec![0, 3, 5]);
    }

    // ---- AD sidecar (Task 6, --liftover-fields) ---------------------------------------

    /// Build a `format_fields.parquet` fixture: one row per `starts`/`ends` entry, `ad` =
    /// `per_site_ad[site][sample]` (`None` = that sample has no AD data at all). The nested
    /// `List<List<Int32>>` field shapes are pulled directly off
    /// `glnexus_genotyper::columnar_genotyper::sidecar_schema()` so the fixture can never drift
    /// from the schema the real genotyper sidecar writer (Task 4) produces. `pl` and `sb` are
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
        write_format_fields_sidecar_rg(dir, starts, ends, per_site_ad, None)
    }

    /// `write_format_fields_sidecar` with control over the sidecar's own row-group size, so a test
    /// can give the sidecar a row-group layout that DIFFERS from genotypes_columnar's -- the case
    /// `open_format_sidecar`'s staleness guard deliberately tolerates.
    fn write_format_fields_sidecar_rg(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
        rg_rows: Option<usize>,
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

        match rg_rows {
            None => write_parquet(dir, "format_fields.parquet", batch),
            Some(rows) => {
                use parquet::file::properties::WriterProperties;
                let file = std::fs::File::create(dir.join("format_fields.parquet")).unwrap();
                let props =
                    WriterProperties::builder().set_max_row_group_row_count(Some(rows)).build();
                let mut writer =
                    ArrowWriter::try_new(file, batch.schema(), Some(props)).unwrap();
                writer.write(&batch).unwrap();
                writer.close().unwrap();
            }
        }
    }

    /// Like `write_format_fields_sidecar` but writes a real (non-all-null) `pl` column from
    /// `per_site_pl`, in addition to `ad` from `per_site_ad` -- used to test PL decoding
    /// (Stage 2b Task 3). `sb` is filled with an all-whole-sample-None column of the same
    /// per-site sample count (these tests don't exercise `sb` decoding yet). All columns share
    /// the same nested `List<List<Int32>>` field shapes off `sidecar_schema()`, built by the
    /// same per-sample/per-slot null encoding.
    fn write_format_fields_sidecar_with_pl(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
        per_site_pl: &[Vec<Option<Vec<Option<i32>>>>],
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
            let mut builder = ListBuilder::new(
                ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()),
            )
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
        let per_site_sb_none: Vec<Vec<Option<Vec<Option<i32>>>>> = per_site_ad
            .iter()
            .map(|site| vec![None; site.len()])
            .collect();
        let sb_array = build_column(&per_site_sb_none);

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

    /// Like `write_format_fields_sidecar_with_pl` but writes a real (non-all-null) `sb` column
    /// from `per_site_sb`, in addition to `ad` from `per_site_ad` -- used to test SB
    /// decoding (Stage 2c Task 5). `pl` is filled with an all-whole-sample-None column of the
    /// same per-site sample count (these tests don't exercise `pl` decoding). All columns share
    /// the same nested `List<List<Int32>>` field shapes off `sidecar_schema()`, built by the
    /// same per-sample/per-slot null encoding.
    fn write_format_fields_sidecar_with_sb(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
        per_site_sb: &[Vec<Option<Vec<Option<i32>>>>],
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
            let mut builder = ListBuilder::new(
                ListBuilder::new(Int32Builder::new()).with_field(slot_field.clone()),
            )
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
        let per_site_pl_none: Vec<Vec<Option<Vec<Option<i32>>>>> = per_site_ad
            .iter()
            .map(|site| vec![None; site.len()])
            .collect();
        let pl_array = build_column(&per_site_pl_none);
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

        write_parquet(dir, "format_fields.parquet", batch);
    }

    /// Build a `format_fields.parquet` fixture with ONLY `start`/`end`/`ad` columns -- no `pl`
    /// column at all, mimicking an older AD-only sidecar written before Stage 2b Task 2 added
    /// `pl` to `sidecar_schema()`. Exercises the absent-`pl`-column tolerance: PL must read back
    /// absent without erroring, while AD still decodes normally from the same
    /// file.
    fn write_format_fields_sidecar_no_pl_column(
        dir: &std::path::Path,
        starts: &[u64],
        ends: &[u64],
        per_site_ad: &[Vec<Option<Vec<Option<i32>>>>],
    ) {
        use arrow::array::Int32Builder;

        let full_schema = glnexus_genotyper::columnar_genotyper::sidecar_schema(
            // one block per <=1000 samples; these fixtures are single-block
            per_site_ad.first().map_or(0, |row| row.len()),
        );
        let ad_idx = full_schema.index_of("ad_block_0").unwrap();
        let ad_field = full_schema.field(ad_idx).clone();
        let sample_field = match ad_field.data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad column to be List, got {other:?}"),
        };
        let slot_field = match sample_field.data_type() {
            DataType::List(f) => f.clone(),
            other => panic!("expected ad sample entry to be List, got {other:?}"),
        };

        let schema = Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            ad_field.as_ref().clone(),
        ]));

        let mut ad_builder =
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
        }
        let ad_array = ad_builder.finish();

        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(UInt64Array::from(starts.to_vec())),
                Arc::new(UInt64Array::from(ends.to_vec())),
                Arc::new(ad_array),
            ],
        )
        .unwrap();

        write_parquet(dir, "format_fields.parquet", batch);
    }

    /// One drained reader: the `(SiteMeta, Vec<Call>)` pairs plus each row's AD/PL/SB copied back
    /// into the dense per-sample shape the assertions below are written in.
    ///
    /// The copy is what makes this a test helper and not production code: the reader lends ONE
    /// buffer and refills it every row, so a row's values must be taken before the next advance.
    struct Drained {
        pairs: Vec<(SiteMeta, Vec<Call>)>,
        ad: Vec<Vec<Option<Vec<Option<i32>>>>>,
        pl: Vec<Vec<Option<Vec<Option<i32>>>>>,
        sb: Vec<Vec<Option<Vec<Option<i32>>>>>,
    }

    fn drain_with_sidecar(mut reader: PairedReader) -> Result<Drained> {
        let mut drained = Drained {
            pairs: Vec::new(),
            ad: Vec::new(),
            pl: Vec::new(),
            sb: Vec::new(),
        };
        while let Some(item) = reader.next_site() {
            let (site, calls) = item?;
            let sidecar = reader.sidecar();
            let copy = |field: &FlatSidecarField| -> Vec<Option<Vec<Option<i32>>>> {
                (0..calls.len())
                    .map(|sample| field.get(sample).map(<[Option<i32>]>::to_vec))
                    .collect()
            };
            drained.ad.push(copy(&sidecar.ad));
            drained.pl.push(copy(&sidecar.pl));
            drained.sb.push(copy(&sidecar.sb));
            drained.pairs.push((site, calls));
        }
        Ok(drained)
    }

    /// Writes the 2-site, 2-sample geno + sites fixture shared by the sidecar tests below
    /// (mirrors `paired_reader_streams_without_materializing_all_sites`'s construction).
    fn write_two_site_two_sample_store(dir: &std::path::Path) {
        write_parquet(dir, "unified_sites.parquet", make_unified_sites_batch());
        let geno = make_geno_batch(&[1000u64, 2000u64], &[1001u64, 2001u64], 2);
        write_parquet(dir, "genotypes_columnar.parquet", geno);
    }

    #[test]
    fn paired_reader_decodes_ad_sidecar_when_liftover_on() {
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                // site 0: sample 0 uncensored AD; sample 1 has a per-slot None (REF censored).
                vec![Some(vec![Some(5), Some(3)]), Some(vec![None, Some(2)])],
                // site 1: sample 0 has no AD data at all; sample 1 uncensored.
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);

        assert_eq!(drained.ad[0][0], Some(vec![Some(5), Some(3)]));
        assert_eq!(drained.ad[0][1], Some(vec![None, Some(2)]), "per-slot None (REF censored)");
        assert_eq!(drained.ad[1][0], None, "whole-sample None (no AD data at all)");
        assert_eq!(drained.ad[1][1], Some(vec![Some(1), Some(0)]));
    }

    #[test]
    fn sidecar_row_groups_for_range_prunes_and_rebases_the_offset() {
        // 4 groups of 1 row: global rows 2..4 live in groups 2 and 3, and once those are the only
        // groups the reader sees, the offset WITHIN them is 0. Passing the global 2 through would
        // skip past the requested rows entirely.
        assert_eq!(sidecar_row_groups_for_range(&[1, 1, 1, 1], 2, 2), (vec![2, 3], 0));
        // A range starting mid-group keeps the residual inside that group.
        assert_eq!(sidecar_row_groups_for_range(&[3, 3], 4, 2), (vec![1], 1));
        // A range spanning a boundary selects both groups.
        assert_eq!(sidecar_row_groups_for_range(&[3, 3], 2, 2), (vec![0, 1], 2));
        // Whole file: every group, no residual.
        assert_eq!(sidecar_row_groups_for_range(&[2, 2], 0, 4), (vec![0, 1], 0));
    }

    #[test]
    fn sidecar_row_groups_for_range_empty_range_and_zero_row_groups() {
        // An empty shard must select NO groups -- an empty with_row_groups is an empty reader,
        // whereas selecting everything and limiting to 0 would still read column chunks.
        assert_eq!(sidecar_row_groups_for_range(&[2, 2], 0, 0), (Vec::new(), 0));
        // A zero-row group is never selected, so the residual always rebases against a group that
        // really contains `offset`; rebasing against a later group's start would underflow.
        assert_eq!(sidecar_row_groups_for_range(&[2, 0, 2], 2, 2), (vec![2], 0));
    }

    #[test]
    fn paired_reader_shard_reads_correct_sidecar_rows_when_layouts_differ() {
        // geno: 4 sites in 2 row groups of 2. Sidecar: the SAME 4 sites in 4 row groups of 1 -- the
        // differing layout `open_format_sidecar`'s staleness guard deliberately tolerates, so shard
        // reads must resolve the global row range against the SIDECAR's own boundaries. The shard is
        // geno row group 1 = global rows 2..4, which begin exactly at sidecar group 2, so the offset
        // left to apply after pruning is 0 and not the global 2.
        let dir = tempfile::tempdir().unwrap();
        write_two_row_group_store(dir.path(), 2);
        write_format_fields_sidecar_rg(
            dir.path(),
            &[1000, 2000, 3000, 4000],
            &[1001, 2001, 3001, 4001],
            &[
                vec![Some(vec![Some(10), Some(11)]), Some(vec![Some(12), Some(13)])],
                vec![Some(vec![Some(20), Some(21)]), Some(vec![Some(22), Some(23)])],
                vec![Some(vec![Some(30), Some(31)]), Some(vec![Some(32), Some(33)])],
                vec![Some(vec![Some(40), Some(41)]), Some(vec![Some(42), Some(43)])],
            ],
            Some(1),
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), Some((1, 1)), CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2, "shard covers geno row group 1 = the last two sites");
        assert_eq!(drained.pairs[0].0.start, 3000);
        assert_eq!(drained.pairs[1].0.start, 4000);
        // The discriminating assertions: AD must come from sidecar rows 2 and 3. A wrong residual
        // offset yields rows 0/1 (the 10s/20s) or an empty read, both caught here.
        assert_eq!(drained.ad[0][0], Some(vec![Some(30), Some(31)]));
        assert_eq!(drained.ad[0][1], Some(vec![Some(32), Some(33)]));
        assert_eq!(drained.ad[1][0], Some(vec![Some(40), Some(41)]));
        assert_eq!(drained.ad[1][1], Some(vec![Some(42), Some(43)]));
    }

    #[test]
    fn paired_reader_ad_none_when_sidecar_file_absent() {
        // liftover=true but no format_fields.parquet in the store -> every sample's AD is absent,
        // and no sidecar I/O is attempted (the reader must not error on a missing optional file).
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);
        for row in &drained.ad {
            assert!(row.iter().all(Option::is_none));
        }
    }

    #[test]
    fn paired_reader_ad_none_when_liftover_off() {
        // The sidecar file DOES exist, but liftover=false -> it must never be opened/read, and
        // every sample's AD is absent (proves the flag gates reading, not just file presence).
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                vec![Some(vec![Some(5), Some(3)]), Some(vec![Some(1), Some(1)])],
                vec![Some(vec![Some(2), Some(2)]), Some(vec![Some(3), Some(3)])],
            ],
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Standard, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);
        for row in &drained.ad {
            assert!(row.iter().all(Option::is_none));
        }
    }

    #[test]
    fn paired_reader_stale_sidecar_row_group_mismatch_is_err() {
        // The sidecar has only 1 row while genotypes_columnar/unified_sites have 2 -- a stale
        // sidecar from an earlier discovery/genotyping run. Must fail fast at open time rather
        // than silently pairing sidecar row 0 with the wrong genotype row.
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar(
            dir.path(),
            &[1000],
            &[1001],
            &[vec![Some(vec![Some(5), Some(3)]), Some(vec![Some(1), Some(1)])]],
        );

        let result = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None);
        assert!(result.is_err(), "row-group row-count mismatch between sidecar and geno must error");
        let msg = result.err().unwrap().to_string();
        assert!(msg.contains("stale AD sidecar"), "unexpected error: {msg}");
    }

    #[test]
    fn decode_ad_row_decodes_per_sample_and_per_slot_nulls() {
        // Direct unit coverage of decode_ad_row's ListArray<ListArray<Int32>> decode, independent
        // of the PairedReader lockstep plumbing.
        let dir = tempfile::tempdir().unwrap();
        write_format_fields_sidecar(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                vec![Some(vec![Some(5), Some(3)]), None],
                vec![Some(vec![None, Some(7)]), Some(vec![Some(0), Some(0)])],
            ],
        );
        let file = std::fs::File::open(dir.path().join("format_fields.parquet")).unwrap();
        let reader = ParquetRecordBatchReaderBuilder::try_new(file).unwrap().build().unwrap();
        let batches: Vec<RecordBatch> = reader.collect::<std::result::Result<_, _>>().unwrap();
        assert_eq!(batches.len(), 1, "tiny 2-row fixture fits in one batch");
        let batch = &batches[0];

        let row0 = decode_ad_row(batch, 0).unwrap();
        assert_eq!(row0, vec![Some(vec![Some(5), Some(3)]), None]);

        let row1 = decode_ad_row(batch, 1).unwrap();
        assert_eq!(row1, vec![Some(vec![None, Some(7)]), Some(vec![Some(0), Some(0)])]);
    }

    // ---- PL sidecar (Stage 2b Task 3, --liftover-fields) ------------------------------

    #[test]
    fn paired_reader_decodes_pl_sidecar_alongside_ad_when_liftover_on() {
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar_with_pl(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                // AD: same shape as the AD-only test, so this fixture proves ad+pl decode
                // together, not just pl in isolation.
                vec![Some(vec![Some(5), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
            &[
                // site 0: sample 0 has an unpushed unified-G slot (per-slot None); sample 1 has
                // full PL data.
                vec![Some(vec![Some(100), None, Some(255)]), Some(vec![Some(0), Some(30), Some(60)])],
                // site 1: sample 0 has no PL data at all (whole-sample None, e.g. ref-fill);
                // sample 1 has full PL data.
                vec![None, Some(vec![Some(10), Some(0), Some(20)])],
            ],
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);

        // ad still decodes correctly alongside pl.
        assert_eq!(drained.ad[0][0], Some(vec![Some(5), Some(3)]));
        assert_eq!(drained.ad[0][1], Some(vec![None, Some(2)]));
        assert_eq!(drained.ad[1][0], None);
        assert_eq!(drained.ad[1][1], Some(vec![Some(1), Some(0)]));

        // pl: per-slot None, whole-sample None, and fully-populated cases.
        assert_eq!(
            drained.pl[0][0],
            Some(vec![Some(100), None, Some(255)]),
            "per-slot None (unpushed unified-G slot)"
        );
        assert_eq!(drained.pl[0][1], Some(vec![Some(0), Some(30), Some(60)]));
        assert_eq!(drained.pl[1][0], None, "whole-sample None (no PL data at all)");
        assert_eq!(drained.pl[1][1], Some(vec![Some(10), Some(0), Some(20)]));
    }

    #[test]
    fn paired_reader_pl_none_when_sidecar_lacks_pl_column() {
        // A sidecar predating Stage 2b Task 2 (AD-only, no `pl` column at all) must still decode
        // AD normally, while every sample's PL reads back absent -- proving the absent-column probe,
        // not just an absent-file/liftover-off fallback.
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar_no_pl_column(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                vec![Some(vec![Some(5), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);

        assert_eq!(drained.ad[0][0], Some(vec![Some(5), Some(3)]), "ad still decodes");
        assert_eq!(drained.ad[0][1], Some(vec![None, Some(2)]));
        assert_eq!(drained.ad[1][0], None);
        assert_eq!(drained.ad[1][1], Some(vec![Some(1), Some(0)]));

        for row in &drained.pl {
            assert!(row.iter().all(Option::is_none), "no pl column in sidecar -> PL stays absent");
        }
    }

    #[test]
    fn decode_pl_row_decodes_per_sample_and_per_slot_nulls() {
        // Direct unit coverage of decode_pl_row's ListArray<ListArray<Int32>> decode, independent
        // of the PairedReader lockstep plumbing. Mirrors decode_ad_row_decodes_per_sample_and_
        // per_slot_nulls exactly (same Arrow-level null handling, different column).
        let dir = tempfile::tempdir().unwrap();
        write_format_fields_sidecar_with_pl(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                vec![Some(vec![Some(5), Some(3)]), None],
                vec![Some(vec![None, Some(7)]), Some(vec![Some(0), Some(0)])],
            ],
            &[
                vec![Some(vec![Some(1), None]), None],
                vec![Some(vec![None, Some(2)]), Some(vec![Some(3), Some(4)])],
            ],
        );
        let file = std::fs::File::open(dir.path().join("format_fields.parquet")).unwrap();
        let reader = ParquetRecordBatchReaderBuilder::try_new(file).unwrap().build().unwrap();
        let batches: Vec<RecordBatch> = reader.collect::<std::result::Result<_, _>>().unwrap();
        assert_eq!(batches.len(), 1, "tiny 2-row fixture fits in one batch");
        let batch = &batches[0];

        let row0 = decode_pl_row(batch, 0).unwrap();
        assert_eq!(row0, vec![Some(vec![Some(1), None]), None]);

        let row1 = decode_pl_row(batch, 1).unwrap();
        assert_eq!(row1, vec![Some(vec![None, Some(2)]), Some(vec![Some(3), Some(4)])]);
    }

    // ---- SB sidecar (Stage 2c Task 5, --liftover-fields) ------------------------------

    #[test]
    fn paired_reader_decodes_sb_and_tolerates_absent() {
        // (a) an sb-bearing sidecar: a present sample decodes its 4 ints, a whole-sample-None
        // sample (no SB data at all) decodes to None.
        let dir = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir.path());
        write_format_fields_sidecar_with_sb(
            dir.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                // AD: same shape as the AD-only test, so this fixture proves ad+sb decode
                // together, not just sb in isolation.
                vec![Some(vec![Some(5), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
            &[
                // site 0: sample 0 has full SB (4 ints, ref-fwd/ref-rev/alt-fwd/alt-rev); sample 1
                // has no SB data at all.
                vec![Some(vec![Some(10), Some(2), Some(8), Some(1)]), None],
                // site 1: sample 0 has no SB data at all; sample 1 has full SB.
                vec![None, Some(vec![Some(0), Some(0), Some(0), Some(0)])],
            ],
        );

        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Liftover, None).unwrap();
        let drained = drain_with_sidecar(reader).unwrap();
        assert_eq!(drained.pairs.len(), 2);

        // ad still decodes correctly alongside sb.
        assert_eq!(drained.ad[0][0], Some(vec![Some(5), Some(3)]));
        assert_eq!(drained.ad[0][1], Some(vec![None, Some(2)]));
        assert_eq!(drained.ad[1][0], None);
        assert_eq!(drained.ad[1][1], Some(vec![Some(1), Some(0)]));

        assert_eq!(
            drained.sb[0][0],
            Some(vec![Some(10), Some(2), Some(8), Some(1)]),
            "present sample decodes all 4 ints"
        );
        assert_eq!(drained.sb[0][1], None, "whole-sample None (no SB data at all)");
        assert_eq!(drained.sb[1][0], None);
        assert_eq!(drained.sb[1][1], Some(vec![Some(0), Some(0), Some(0), Some(0)]));

        // (b) a sidecar predating Stage 2c Task 4 (AD-only, no `sb` column at all -- reusing the
        // same fixture the pl-absent tolerance test uses) must still decode AD normally,
        // while every sample's SB reads back absent -- proving the absent-column probe, not just an
        // absent-file/liftover-off fallback.
        let dir2 = tempfile::tempdir().unwrap();
        write_two_site_two_sample_store(dir2.path());
        write_format_fields_sidecar_no_pl_column(
            dir2.path(),
            &[1000, 2000],
            &[1001, 2001],
            &[
                vec![Some(vec![Some(5), Some(3)]), Some(vec![None, Some(2)])],
                vec![None, Some(vec![Some(1), Some(0)])],
            ],
        );

        let reader2 = PairedReader::open_range(&StoreDir::local(dir2.path()), None, CallFields::Liftover, None).unwrap();
        let drained2 = drain_with_sidecar(reader2).unwrap();
        assert_eq!(drained2.pairs.len(), 2);

        assert_eq!(drained2.ad[0][0], Some(vec![Some(5), Some(3)]), "ad still decodes");
        assert_eq!(drained2.ad[0][1], Some(vec![None, Some(2)]));
        assert_eq!(drained2.ad[1][0], None);
        assert_eq!(drained2.ad[1][1], Some(vec![Some(1), Some(0)]));

        for row in &drained2.sb {
            assert!(row.iter().all(Option::is_none), "no sb column in sidecar -> SB stays absent");
        }
    }

    /// Multi-block genotype batch: `block_sizes` gives the per-block sample counts, so a fixture
    /// can have `gt_block_0`/`gt_block_1`/… like a real store. Every sample gets a DISTINCT
    /// dp value (its global sample index) so a projected decode can be checked positionally.
    fn make_multiblock_geno_batch(starts: &[u64], ends: &[u64], block_sizes: &[usize]) -> RecordBatch {
        // gt: allele pair (0, 1) for every sample.
        make_multiblock_geno_batch_with_gt(starts, ends, block_sizes, |_| 1u16 << 8)
    }

    /// `packed_gt` maps a sample's GLOBAL index to its packed GT (low byte allele 0, high byte
    /// allele 1, `0xFF` missing).
    fn make_multiblock_geno_batch_with_gt(
        starts: &[u64],
        ends: &[u64],
        block_sizes: &[usize],
        packed_gt: impl Fn(usize) -> u16,
    ) -> RecordBatch {
        let item_field = Arc::new(Field::new("item", DataType::UInt16, false));
        let num_rows = starts.len();
        let mut fields = vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
        ];
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(starts.to_vec())),
            Arc::new(UInt64Array::from(ends.to_vec())),
        ];
        let mut global_base = 0usize;
        for (block, &size) in block_sizes.iter().enumerate() {
            for (prefix, kind) in [("gt_block_", 0u8), ("dp_gq_block_", 1), ("rnc_block_", 2)] {
                fields.push(Field::new(
                    format!("{prefix}{block}"),
                    DataType::FixedSizeList(Arc::clone(&item_field), size as i32),
                    false,
                ));
                let mut values: Vec<u16> = Vec::with_capacity(num_rows * size);
                for _ in 0..num_rows {
                    for offset in 0..size {
                        let global = global_base + offset;
                        values.push(match kind {
                            0 => packed_gt(global),
                            // dp_gq: dp == the sample's GLOBAL index, so a projected decode is
                            // checkable positionally.
                            1 => dp_gq_packed::pack(Some(global as u16), Some(30)),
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
        RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap()
    }

    #[test]
    fn decode_calls_projected_returns_only_selected_samples_in_order() {
        use crate::samples::{BlockProjection, SampleSelection};
        // 3 blocks of 4 samples = 12 samples. Select 1, 4, 11 (blocks 0, 1, 2).
        let batch = make_multiblock_geno_batch(&[1000], &[1001], &[4, 4, 4]);
        let selection = SampleSelection { keep_indices: vec![1, 4, 11] };
        let projection = BlockProjection::new(&selection, &[4, 4, 4]).unwrap();
        let calls = decode_calls_projected(&batch, 0, &projection).unwrap();
        assert_eq!(calls.len(), 3);
        // dp was written as each sample's GLOBAL index, so this proves the right samples came out
        // in the right order.
        assert_eq!(
            calls.iter().map(|call| call.dp).collect::<Vec<_>>(),
            vec![Some(1), Some(4), Some(11)]
        );
        assert_eq!(calls[0].gt, (Some(0), Some(1)));
    }

    #[test]
    fn decode_calls_projected_skipping_block_zero_entirely() {
        use crate::samples::{BlockProjection, SampleSelection};
        let batch = make_multiblock_geno_batch(&[1000], &[1001], &[4, 4, 4]);
        let selection = SampleSelection { keep_indices: vec![9] };
        let projection = BlockProjection::new(&selection, &[4, 4, 4]).unwrap();
        let calls = decode_calls_projected(&batch, 0, &projection).unwrap();
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].dp, Some(9));
    }

    #[test]
    fn decode_calls_projected_matches_unprojected_when_all_selected() {
        use crate::samples::{BlockProjection, SampleSelection};
        let batch = make_multiblock_geno_batch(&[1000], &[1001], &[4, 4]);
        let layout = block_layout(batch.schema().as_ref()).unwrap();
        let selection = SampleSelection { keep_indices: (0..8).collect() };
        let projection = BlockProjection::new(&selection, &[4, 4]).unwrap();
        let projected = decode_calls_projected(&batch, 0, &projection).unwrap();
        let full = decode_calls(&batch, 0, &layout).unwrap();
        assert_eq!(projected, full, "a select-everything projection must be a no-op");
    }

    #[test]
    fn decode_calls_projected_attributes_ad_to_the_right_selected_sample() {
        use crate::samples::{BlockProjection, SampleSelection};
        // Block sizes [2, 2]: global indices 1 and 3 land at LOCAL offset 1 in BOTH their blocks,
        // while their SELECTED index (running position across the whole projection) is 0 and 1.
        // The flat sidecar must be indexed by the selected index, not the local offset -- with
        // this choice of samples the two indices disagree at every position, so indexing by local
        // offset instead of selected index would read the wrong sidecar entry and this test would
        // catch it (a "select everything" or single-block test cannot distinguish the two).
        let geno_batch = make_multiblock_geno_batch(&[1000], &[1001], &[2, 2]);
        let sidecar_batch = make_multiblock_sidecar_batch(&[1000], &[1001], &[2, 2]);
        let selection = SampleSelection { keep_indices: vec![1, 3] };
        let projection = BlockProjection::new(&selection, &[2, 2]).unwrap();
        assert_eq!(
            projection.blocks,
            vec![(0, vec![1]), (1, vec![1])],
            "both selected samples sit at local offset 1, unlike their selected index 0/1"
        );

        let mut ad = FlatSidecarField::new(2);
        decode_sidecar_row_flat(&sidecar_batch, 0, "ad", Some(&projection), &mut ad).unwrap();
        let calls = decode_calls_projected(&geno_batch, 0, &projection).unwrap();

        assert_eq!(calls.len(), 2);
        // dp == global sample index, confirming which physical samples came out in which slot.
        assert_eq!(calls[0].dp, Some(1));
        assert_eq!(calls[1].dp, Some(3));
        // make_multiblock_sidecar_batch writes ad = [global_index, global_index + 100].
        assert_eq!(ad.get(0), Some(&[Some(1), Some(101)][..]), "selected index 0 -> global 1's ad");
        assert_eq!(ad.get(1), Some(&[Some(3), Some(103)][..]), "selected index 1 -> global 3's ad");
    }

    #[test]
    fn sidecar_has_field_projected_probes_the_first_projected_block() {
        use crate::samples::{BlockProjection, SampleSelection};
        // A 2-block sidecar whose `pl` exists in BOTH blocks. Selecting only block 1 must still
        // report pl present — the pre-fix `{field}_block_0` probe returns false here and would
        // silently drop PL from the export.
        let batch = make_multiblock_sidecar_batch(&[1000], &[1001], &[2, 2]);
        let selection = SampleSelection { keep_indices: vec![3] };
        let projection = BlockProjection::new(&selection, &[2, 2]).unwrap();
        // Simulate the projected read: only block 1's columns survive.
        let projected_batch = batch
            .project(&[
                batch.schema().index_of("ad_block_1").unwrap(),
                batch.schema().index_of("pl_block_1").unwrap(),
                batch.schema().index_of("sb_block_1").unwrap(),
            ])
            .unwrap();
        assert!(
            sidecar_has_field_projected(&projected_batch, "pl", Some(&projection)),
            "pl must be detected via the FIRST PROJECTED block, not a hardcoded block 0"
        );
        assert!(sidecar_has_field_projected(&projected_batch, "sb", Some(&projection)));
    }

    #[test]
    fn decode_sidecar_row_projected_returns_only_selected_samples() {
        use crate::samples::{BlockProjection, SampleSelection};
        let batch = make_multiblock_sidecar_batch(&[1000], &[1001], &[2, 2]);
        let selection = SampleSelection { keep_indices: vec![1, 2] };
        let projection = BlockProjection::new(&selection, &[2, 2]).unwrap();
        let decoded = decode_sidecar_row_projected(&batch, 0, "ad", &projection).unwrap();
        assert_eq!(decoded.len(), 2);
        // make_multiblock_sidecar_batch writes ad = [global_index, global_index + 100].
        assert_eq!(decoded[0], Some(vec![Some(1), Some(101)]));
        assert_eq!(decoded[1], Some(vec![Some(2), Some(102)]));
    }

    /// Multi-block `format_fields` sidecar fixture: `ad`/`pl`/`sb` present in EVERY block, each
    /// sample's slots being `[global_index, global_index + 100]`.
    fn make_multiblock_sidecar_batch(starts: &[u64], ends: &[u64], block_sizes: &[usize]) -> RecordBatch {
        use arrow::array::{Int32Builder, ListBuilder};
        let total_samples: usize = block_sizes.iter().sum();
        let schema = glnexus_genotyper::columnar_genotyper::sidecar_schema_with_block_size(
            total_samples,
            block_sizes[0],
        );
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(starts.to_vec())),
            Arc::new(UInt64Array::from(ends.to_vec())),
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
                for _ in 0..starts.len() {
                    let inner = builder.values();
                    for offset in 0..size {
                        let global = (global_base + offset) as i32;
                        inner.values().append_value(global);
                        inner.values().append_value(global + 100);
                        inner.append(true);
                    }
                    builder.append(true);
                }
                columns.push(Arc::new(builder.finish()));
            }
            global_base += size;
        }
        RecordBatch::try_new(schema, columns).unwrap()
    }

    #[test]
    fn paired_reader_with_selection_emits_only_selected_samples() {
        use crate::samples::{BlockProjection, SampleSelection};
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch(&[1000, 2000], &[1001, 2001], &[4, 4]),
        );
        let selection = SampleSelection { keep_indices: vec![2, 5] };
        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Standard, Some(&selection)).unwrap();
        // The layout must still describe the WHOLE store (8 samples), not the selection.
        assert_eq!(reader.layout().num_samples, 8);
        let rows: Vec<(SiteMeta, Vec<Call>)> = reader.collect::<Result<_>>().unwrap();
        assert_eq!(rows.len(), 2);
        for (_, calls) in &rows {
            assert_eq!(calls.len(), 2, "only the 2 selected samples decode");
            // dp == the sample's global index in make_multiblock_geno_batch.
            assert_eq!(calls.iter().map(|call| call.dp).collect::<Vec<_>>(), vec![Some(2), Some(5)]);
        }
        // Sanity: the projection this exercised really did drop no block (both blocks are needed).
        let projection = BlockProjection::new(&selection, &[4, 4]).unwrap();
        assert_eq!(projection.blocks.len(), 2);
    }

    #[test]
    fn open_genotypes_with_selection_prunes_unselected_block_columns() {
        // THE test for the feature's whole mechanism. Everything else would still pass if
        // apply_block_projection were never called — decoding works either way, you would just
        // read every block off disk. This asserts the projection reached the Parquet reader.
        use crate::samples::SampleSelection;
        let dir = tempfile::tempdir().unwrap();
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch(&[1000], &[1001], &[4, 4]),
        );
        let selection = SampleSelection { keep_indices: vec![6] };
        let (mut reader, layout) = open_genotypes(&StoreDir::local(dir.path()), None, Some(&selection)).unwrap();
        assert_eq!(layout.block_sizes, vec![4, 4], "layout must stay the FULL store layout");
        let schema = reader.next().unwrap().unwrap().schema();
        assert!(schema.index_of("gt_block_0").is_err(), "block 0 must never be fetched");
        assert!(schema.index_of("dp_gq_block_0").is_err());
        assert!(schema.index_of("rnc_block_0").is_err());
        assert!(schema.index_of("gt_block_1").is_ok(), "the selected block must be present");
        assert!(schema.index_of("start").is_ok(), "coordinates are always projected");
        assert!(schema.index_of("end").is_ok());
    }

    #[test]
    fn open_format_sidecar_with_selection_prunes_unselected_block_columns() {
        // Same assertion for the SIDECAR reader, which is the larger file at scale (403 GB vs
        // 357 GB on the chr21 80k store) and a separate `apply_block_projection` call site that is
        // easy to omit in open_filtered.
        use crate::samples::{BlockProjection, SampleSelection};
        let dir = tempfile::tempdir().unwrap();
        write_parquet(
            dir.path(),
            "format_fields.parquet",
            make_multiblock_sidecar_batch(&[1000], &[1001], &[2, 2]),
        );
        let selection = SampleSelection { keep_indices: vec![3] };
        let projection = BlockProjection::new(&selection, &[2, 2]).unwrap();
        let mut reader = open_format_sidecar(&StoreDir::local(dir.path()), true, 1, None, Some(&projection), 1024)
            .unwrap()
            .expect("sidecar present");
        let schema = reader.next().unwrap().unwrap().schema();
        assert!(schema.index_of("ad_block_0").is_err(), "sidecar block 0 must never be fetched");
        assert!(schema.index_of("pl_block_0").is_err());
        assert!(schema.index_of("ad_block_1").is_ok());
        assert!(schema.index_of("pl_block_1").is_ok());
        assert!(schema.index_of("sb_block_1").is_ok());
    }

    #[test]
    fn paired_reader_selection_prunes_unneeded_blocks() {
        // A selection confined to block 1: block 0's columns are projected away, so decoding must
        // not depend on them being present.
        use crate::samples::SampleSelection;
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch(&[1000, 2000], &[1001, 2001], &[4, 4]),
        );
        let selection = SampleSelection { keep_indices: vec![6] };
        let reader = PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::Standard, Some(&selection)).unwrap();
        let rows: Vec<(SiteMeta, Vec<Call>)> = reader.collect::<Result<_>>().unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].1.len(), 1);
        assert_eq!(rows[0].1[0].dp, Some(6));
    }

    /// Global sample index -> packed GT on a 5-cycle of `0/0`, `0/1`, `./1`, `./.`, `1/1`. Five
    /// does not divide the 4-sample blocks these tests use, so reading the wrong block or the
    /// wrong offset within one changes a decoded genotype.
    fn cycling_packed_gt(global: usize) -> u16 {
        [0x0000, 0x0100, 0x01FF, 0xFFFF, 0x0101][global % 5]
    }

    fn projected_genotype_columns(reader: &PairedReader) -> Vec<String> {
        use arrow::record_batch::RecordBatchReader as _;
        reader.geno_reader.schema().fields().iter().map(|field| field.name().clone()).collect()
    }

    #[test]
    fn genotype_only_reader_fetches_only_the_gt_columns() {
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch(&[1000, 2000], &[1001, 2001], &[4, 4]),
        );
        let reader =
            PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::GenotypeOnly, None).unwrap();
        assert_eq!(projected_genotype_columns(&reader), ["start", "end", "gt_block_0", "gt_block_1"]);
    }

    #[test]
    fn genotype_only_reader_decodes_each_samples_gt_and_leaves_the_rest_missing() {
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch_with_gt(&[1000, 2000], &[1001, 2001], &[4, 4], cycling_packed_gt),
        );
        let reader =
            PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::GenotypeOnly, None).unwrap();
        let rows: Vec<(SiteMeta, Vec<Call>)> = reader.collect::<Result<_>>().unwrap();
        assert_eq!(rows.len(), 2);
        for (_, calls) in &rows {
            let genotypes: Vec<(Option<u8>, Option<u8>)> = calls.iter().map(|call| call.gt).collect();
            assert_eq!(
                genotypes,
                [
                    (Some(0), Some(0)), (Some(0), Some(1)), (None, Some(1)), (None, None),
                    (Some(1), Some(1)), (Some(0), Some(0)), (Some(0), Some(1)), (None, Some(1)),
                ],
            );
            for call in calls {
                assert_eq!((call.dp, call.gq, call.rnc), (None, None, ('.', '.')));
            }
        }
    }

    #[test]
    fn genotype_only_reader_with_selection_fetches_only_the_selected_blocks_gt() {
        use crate::samples::SampleSelection;
        let dir = tempfile::tempdir().unwrap();
        write_parquet(dir.path(), "unified_sites.parquet", make_unified_sites_batch());
        write_parquet(
            dir.path(),
            "genotypes_columnar.parquet",
            make_multiblock_geno_batch_with_gt(&[1000, 2000], &[1001, 2001], &[4, 4], cycling_packed_gt),
        );
        let selection = SampleSelection { keep_indices: vec![5, 7] };
        let reader =
            PairedReader::open_range(&StoreDir::local(dir.path()), None, CallFields::GenotypeOnly, Some(&selection))
                .unwrap();
        assert_eq!(projected_genotype_columns(&reader), ["start", "end", "gt_block_1"]);
        let rows: Vec<(SiteMeta, Vec<Call>)> = reader.collect::<Result<_>>().unwrap();
        for (_, calls) in &rows {
            let genotypes: Vec<(Option<u8>, Option<u8>)> = calls.iter().map(|call| call.gt).collect();
            assert_eq!(genotypes, [(Some(0), Some(0)), (None, Some(1))]);
        }
    }

    #[test]
    fn genotype_only_region_reader_fetches_only_the_gt_columns() {
        // `open_filtered` builds its own projection, separately from `open_range`.
        let dir = tempfile::tempdir().unwrap();
        let starts = [1000u64, 2000, 3000, 4000];
        let ends = [1001u64, 3500, 3001, 4001];
        write_geno_rg(dir.path(), &starts, &ends, 2, true);
        write_sites_rg(dir.path(), &starts, &ends, 2);
        let filter = RegionFilter { start_1based: 3001, end_1based: 3600, claim_after_1based: 0 };
        let slice = region_slice_sharded(&StoreDir::local(dir.path()), &filter, None).unwrap();
        let reader =
            PairedReader::open_filtered(&StoreDir::local(dir.path()), slice, filter, CallFields::GenotypeOnly, None)
                .unwrap();
        let columns = projected_genotype_columns(&reader);
        assert!(columns.iter().any(|name| name.starts_with("gt_block_")), "{columns:?}");
        assert!(
            columns.iter().all(|name| name == "start" || name == "end" || name.starts_with("gt_block_")),
            "{columns:?}",
        );
        let got: Vec<u64> = reader.map(|row| row.unwrap().0.start).collect();
        assert_eq!(got, vec![2000, 3000]);
    }

    /// Two blocks of two samples with the shapes the design turns on: a null slot, an absent
    /// (outer-null) sample, and a present-but-empty sample.
    ///
    /// sample 0: `[Some(10), None, Some(3)]`   sample 1: absent
    /// sample 2: `[Some(7)]`                   sample 3: `[]` (present, empty)
    ///
    /// `make_multiblock_sidecar_batch` (above) gives every sample slots
    /// `[global_index, global_index + 100]` -- no absent sample and no null slot anywhere -- so a
    /// test built on it could not fail for the reason the flat/dense agreement tests exist to
    /// check. This fixture exists to cover exactly the three shapes that distinguish them.
    fn sidecar_fixture_batch() -> RecordBatch {
        use arrow::array::Int32Builder;
        let schema = glnexus_genotyper::columnar_genotyper::sidecar_schema_with_block_size(4, 2);
        let mut columns: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(UInt64Array::from(vec![1000u64])),
            Arc::new(UInt64Array::from(vec![1001u64])),
        ];
        // Block 0 holds samples 0-1, block 1 holds samples 2-3.
        let block_sample_shapes: [Vec<Option<Vec<Option<i32>>>>; 2] = [
            vec![Some(vec![Some(10), None, Some(3)]), None],
            vec![Some(vec![Some(7)]), Some(vec![])],
        ];
        for (block, shapes) in block_sample_shapes.iter().enumerate() {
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
                let inner = builder.values();
                for shape in shapes {
                    match shape {
                        None => inner.append(false),
                        Some(slots) => {
                            for slot in slots {
                                match slot {
                                    None => inner.values().append_null(),
                                    Some(value) => inner.values().append_value(*value),
                                }
                            }
                            inner.append(true);
                        }
                    }
                }
                builder.append(true);
                columns.push(Arc::new(builder.finish()));
            }
        }
        RecordBatch::try_new(schema, columns).unwrap()
    }

    #[test]
    fn flat_decode_agrees_with_the_dense_decode() {
        let batch = sidecar_fixture_batch();
        let dense = decode_sidecar_row(&batch, 0, "ad").unwrap();
        assert_eq!(dense.len(), 4, "fixture must cover all four sample shapes");
        assert!(dense[1].is_none(), "fixture must contain an absent sample");
        assert!(
            dense[0].as_ref().is_some_and(|v| v.contains(&None)),
            "fixture must contain a null slot"
        );
        let mut flat = FlatSidecarField::new(dense.len());
        flat.clear(dense.len());
        decode_sidecar_row_flat(&batch, 0, "ad", None, &mut flat).unwrap();
        assert_eq!(flat.len(), dense.len());
        for sample in 0..dense.len() {
            assert_eq!(
                flat.get(sample),
                dense[sample].as_deref(),
                "sample {sample} disagrees between flat and dense decode"
            );
        }
    }

    #[test]
    fn flat_decode_agrees_with_the_dense_decode_under_projection() {
        use crate::samples::{BlockProjection, SampleSelection};
        let batch = sidecar_fixture_batch();
        let selection = SampleSelection { keep_indices: vec![1, 2] };
        let projection = BlockProjection::new(&selection, &[2, 2]).unwrap();
        // Note: the dense projected decode takes &BlockProjection, NOT Option<&BlockProjection>.
        let dense = decode_sidecar_row_projected(&batch, 0, "ad", &projection).unwrap();
        let mut flat = FlatSidecarField::new(dense.len());
        flat.clear(dense.len());
        decode_sidecar_row_flat(&batch, 0, "ad", Some(&projection), &mut flat).unwrap();
        assert_eq!(flat.len(), dense.len());
        assert_eq!(dense.len(), 2, "projection must actually narrow the fixture");
        for sample in 0..dense.len() {
            assert_eq!(flat.get(sample), dense[sample].as_deref(), "sample {sample}");
        }
    }

    #[test]
    fn clear_retains_capacity_so_rows_do_not_reallocate() {
        // The whole plan exists to stop allocating per row. A future "simplification" of clear()
        // to `self.values = Vec::with_capacity(..)` would stay functionally green while silently
        // reintroducing the allocation, so pin the capacity here.
        let mut field = FlatSidecarField::new(4);
        field.clear(4);
        for _ in 0..4 {
            field.push_slots([Some(1), Some(2), Some(3)].into_iter());
        }
        let values_capacity = field.values.capacity();
        assert!(values_capacity >= 12);
        field.clear(4);
        assert_eq!(field.values.capacity(), values_capacity, "clear() must not drop the buffers");
    }
}
