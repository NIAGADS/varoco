use crate::generate::{fold_canonical, generate_row_group, n_genotypes, num_row_groups, GenParams, RowGroup};
use crate::profile::FieldProfile;
use anyhow::{anyhow, Context, Result};
use arrow::array::*;
use arrow::datatypes::{DataType, Field, Schema, SchemaRef};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use parquet::file::properties::WriterProperties;
use std::path::Path;
use std::sync::Arc;

pub trait SidecarLayout {
    #[cfg_attr(not(test), allow(dead_code))] // names the per-layout parquet fixture; test-only
    fn name(&self) -> &'static str;
    fn schema(&self, max_alleles: u8) -> SchemaRef;
    fn encode(&self, group: &RowGroup, max_alleles: u8) -> Result<RecordBatch>;
    fn checksum_batch(&self, batch: &RecordBatch) -> Result<u64>;
}

/// Stream groups → parquet, one parquet row group per generated group. Returns (canonical_checksum, cells).
pub fn write_parquet(
    layout: &dyn SidecarLayout, profile: &FieldProfile, params: &GenParams, path: &Path,
) -> Result<(u64, usize)> {
    let rows_per_group = params.sites_per_row_group * params.n_samples;
    let props = WriterProperties::builder()
        .set_max_row_group_row_count(Some(rows_per_group.max(1)))
        .build();
    let file = std::fs::File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut writer = ArrowWriter::try_new(file, layout.schema(profile.max_alleles_cap), Some(props))?;
    let mut canonical: u64 = 0;
    let mut cells: usize = 0;
    for gi in 0..num_row_groups(params) {
        let group = generate_row_group(profile, params, gi)
            .ok_or_else(|| anyhow!("row group {gi} unexpectedly empty"))?;
        fold_canonical(&mut canonical, &group);
        cells += group.ad.len();
        let batch = layout.encode(&group, profile.max_alleles_cap)?;
        writer.write(&batch)?;
        writer.flush()?; // close this parquet row group
    }
    writer.close()?;
    Ok((canonical, cells))
}

pub fn read_parquet_hand(layout: &dyn SidecarLayout, path: &Path) -> Result<u64> {
    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)?.build()?;
    let mut sum: u64 = 0;
    for batch in reader {
        sum = sum.wrapping_add(layout.checksum_batch(&batch?)?);
    }
    Ok(sum)
}

pub struct DensePadded;

fn ad_width(max_alleles: u8) -> i32 { max_alleles as i32 }
fn pl_width(max_alleles: u8) -> i32 { n_genotypes(max_alleles) as i32 }

/// Sum valid Int32 children of the named FixedSizeList/List columns.
fn checksum_columns(batch: &RecordBatch, names: &[&str]) -> Result<u64> {
    let mut sum: u64 = 0;
    for name in names {
        let col = batch.column_by_name(name).ok_or_else(|| anyhow!("missing column {name}"))?;
        let values = if let Some(fsl) = col.as_any().downcast_ref::<FixedSizeListArray>() {
            fsl.values().clone()
        } else if let Some(list) = col.as_any().downcast_ref::<ListArray>() {
            list.values().clone()
        } else {
            return Err(anyhow!("column {name} is neither FixedSizeList nor List"));
        };
        let ints = values.as_any().downcast_ref::<Int32Array>()
            .ok_or_else(|| anyhow!("column {name} child is not Int32"))?;
        for i in 0..ints.len() {
            if ints.is_valid(i) { sum = sum.wrapping_add(ints.value(i) as u64); }
        }
    }
    Ok(sum)
}

/// Broadcast per-site start/end to per-cell (n_cells = sites * samples).
fn per_cell_coords(group: &RowGroup) -> (Vec<u64>, Vec<u64>) {
    let n_cells = group.ad.len();
    let n_samples = n_cells / group.starts.len().max(1);
    let mut starts = Vec::with_capacity(n_cells);
    let mut ends = Vec::with_capacity(n_cells);
    for (&s, &e) in group.starts.iter().zip(group.ends.iter()) {
        for _ in 0..n_samples { starts.push(s); ends.push(e); }
    }
    (starts, ends)
}

impl SidecarLayout for DensePadded {
    fn name(&self) -> &'static str { "dense_padded" }

    fn schema(&self, max_alleles: u8) -> SchemaRef {
        Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ad", DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int32, true)), ad_width(max_alleles)), false),
            Field::new("pl", DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int32, true)), pl_width(max_alleles)), true),
            Field::new("sb", DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int32, true)), 4), true),
        ]))
    }

    fn encode(&self, group: &RowGroup, max_alleles: u8) -> Result<RecordBatch> {
        let n_cells = group.ad.len();
        let ad_w = ad_width(max_alleles) as usize;
        let pl_w = pl_width(max_alleles) as usize;
        let mut ad_builder = FixedSizeListBuilder::new(Int32Builder::new(), ad_w as i32);
        let mut pl_builder = FixedSizeListBuilder::new(Int32Builder::new(), pl_w as i32);
        let mut sb_builder = FixedSizeListBuilder::new(Int32Builder::new(), 4);

        for cell in 0..n_cells {
            let ad = &group.ad[cell];
            for i in 0..ad_w {
                if i < ad.len() { ad_builder.values().append_value(ad[i] as i32); }
                else { ad_builder.values().append_null(); }
            }
            ad_builder.append(true);

            match &group.pl[cell] {
                Some(pl) => {
                    for i in 0..pl_w {
                        if i < pl.len() { pl_builder.values().append_value(pl[i]); }
                        else { pl_builder.values().append_null(); }
                    }
                    pl_builder.append(true);
                }
                None => { for _ in 0..pl_w { pl_builder.values().append_null(); } pl_builder.append(false); }
            }
            match &group.sb[cell] {
                Some(sb) => { for v in sb { sb_builder.values().append_value(*v); } sb_builder.append(true); }
                None => { for _ in 0..4 { sb_builder.values().append_null(); } sb_builder.append(false); }
            }
        }

        let (starts, ends) = per_cell_coords(group);
        RecordBatch::try_new(self.schema(max_alleles), vec![
            Arc::new(UInt64Array::from(starts)),
            Arc::new(UInt64Array::from(ends)),
            Arc::new(ad_builder.finish()),
            Arc::new(pl_builder.finish()),
            Arc::new(sb_builder.finish()),
        ]).map_err(|e| anyhow!("dense encode: {e}"))
    }

    fn checksum_batch(&self, batch: &RecordBatch) -> Result<u64> {
        checksum_columns(batch, &["ad", "pl", "sb"])
    }
}

pub struct SparseList;

impl SidecarLayout for SparseList {
    fn name(&self) -> &'static str { "sparse_list" }

    fn schema(&self, _max_alleles: u8) -> SchemaRef {
        let list = |name: &str, nullable: bool| Field::new(
            name, DataType::List(Arc::new(Field::new("item", DataType::Int32, true))), nullable);
        Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            list("ad", false), list("pl", true), list("sb", true),
        ]))
    }

    fn encode(&self, group: &RowGroup, max_alleles: u8) -> Result<RecordBatch> {
        let n_cells = group.ad.len();
        let mut ad_builder = ListBuilder::new(Int32Builder::new());
        let mut pl_builder = ListBuilder::new(Int32Builder::new());
        let mut sb_builder = ListBuilder::new(Int32Builder::new());
        for cell in 0..n_cells {
            for &v in &group.ad[cell] { ad_builder.values().append_value(v as i32); }
            ad_builder.append(true);
            match &group.pl[cell] {
                Some(pl) => { for &v in pl { pl_builder.values().append_value(v); } pl_builder.append(true); }
                None => pl_builder.append(false),
            }
            match &group.sb[cell] {
                Some(sb) => { for &v in sb { sb_builder.values().append_value(v); } sb_builder.append(true); }
                None => sb_builder.append(false),
            }
        }
        let (starts, ends) = per_cell_coords(group);
        RecordBatch::try_new(self.schema(max_alleles), vec![
            Arc::new(UInt64Array::from(starts)),
            Arc::new(UInt64Array::from(ends)),
            Arc::new(ad_builder.finish()),
            Arc::new(pl_builder.finish()),
            Arc::new(sb_builder.finish()),
        ]).map_err(|e| anyhow!("sparse encode: {e}"))
    }

    fn checksum_batch(&self, batch: &RecordBatch) -> Result<u64> {
        checksum_columns(batch, &["ad", "pl", "sb"])
    }
}

pub struct Hybrid;

impl SidecarLayout for Hybrid {
    fn name(&self) -> &'static str { "hybrid" }

    fn schema(&self, max_alleles: u8) -> SchemaRef {
        Arc::new(Schema::new(vec![
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("ad", DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int32, true)), ad_width(max_alleles)), false),
            Field::new("pl", DataType::List(Arc::new(Field::new("item", DataType::Int32, true))), true),
            Field::new("sb", DataType::List(Arc::new(Field::new("item", DataType::Int32, true))), true),
        ]))
    }

    fn encode(&self, group: &RowGroup, max_alleles: u8) -> Result<RecordBatch> {
        let n_cells = group.ad.len();
        let ad_w = ad_width(max_alleles) as usize;
        let mut ad_builder = FixedSizeListBuilder::new(Int32Builder::new(), ad_w as i32);
        let mut pl_builder = ListBuilder::new(Int32Builder::new());
        let mut sb_builder = ListBuilder::new(Int32Builder::new());
        for cell in 0..n_cells {
            let ad = &group.ad[cell];
            for i in 0..ad_w {
                if i < ad.len() { ad_builder.values().append_value(ad[i] as i32); }
                else { ad_builder.values().append_null(); }
            }
            ad_builder.append(true);
            match &group.pl[cell] {
                Some(pl) => { for &v in pl { pl_builder.values().append_value(v); } pl_builder.append(true); }
                None => pl_builder.append(false),
            }
            match &group.sb[cell] {
                Some(sb) => { for &v in sb { sb_builder.values().append_value(v); } sb_builder.append(true); }
                None => sb_builder.append(false),
            }
        }
        let (starts, ends) = per_cell_coords(group);
        RecordBatch::try_new(self.schema(max_alleles), vec![
            Arc::new(UInt64Array::from(starts)),
            Arc::new(UInt64Array::from(ends)),
            Arc::new(ad_builder.finish()),
            Arc::new(pl_builder.finish()),
            Arc::new(sb_builder.finish()),
        ]).map_err(|e| anyhow!("hybrid encode: {e}"))
    }

    fn checksum_batch(&self, batch: &RecordBatch) -> Result<u64> {
        checksum_columns(batch, &["ad", "pl", "sb"])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn profile() -> FieldProfile {
        FieldProfile {
            n_alleles_dist: vec![(2, 0.85), (3, 0.1), (4, 0.05)],
            variant_genotype_rate: 0.15, max_alleles_cap: 4, mean_ref_depth: 8, pl_max: 255,
        }
    }

    pub(super) fn round_trip<L: SidecarLayout>(layout: &L) {
        let profile = profile();
        let params = GenParams { n_sites: 120, n_samples: 40, sites_per_row_group: 50, seed: 9 };
        let dir = std::env::temp_dir().join(format!("sidecar-bench-{}", layout.name()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("sidecar.parquet");
        let (canonical, cells) = write_parquet(layout, &profile, &params, &path).unwrap();
        assert_eq!(cells, 120 * 40);
        let got = read_parquet_hand(layout, &path).unwrap();
        assert_eq!(got, canonical, "layout {} lost/changed data", layout.name());
    }

    #[test]
    fn dense_padded_round_trips() { round_trip(&DensePadded); }

    #[test]
    fn sparse_list_round_trips() { round_trip(&SparseList); }

    #[test]
    fn hybrid_round_trips() { round_trip(&Hybrid); }
}
