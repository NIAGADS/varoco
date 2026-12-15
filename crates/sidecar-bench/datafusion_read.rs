use anyhow::{anyhow, Result};
use arrow::array::{Array, FixedSizeListArray, Int32Array, ListArray};
use arrow::record_batch::RecordBatch;
use datafusion::execution::context::SessionContext;
use datafusion::execution::memory_pool::FairSpillPool;
use datafusion::execution::runtime_env::RuntimeEnvBuilder;
use datafusion::prelude::{ParquetReadOptions, SessionConfig};
use futures::TryStreamExt;
use std::path::Path;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// Layout-agnostic: sum every valid Int32 child of ad/pl/sb whether FixedSizeList or List.
pub fn checksum_any_int32_children(batch: &RecordBatch) -> u64 {
    let mut sum: u64 = 0;
    for name in ["ad", "pl", "sb"] {
        let Some(col) = batch.column_by_name(name) else { continue };
        let values = if let Some(fsl) = col.as_any().downcast_ref::<FixedSizeListArray>() {
            fsl.values().clone()
        } else if let Some(list) = col.as_any().downcast_ref::<ListArray>() {
            list.values().clone()
        } else { continue };
        if let Some(ints) = values.as_any().downcast_ref::<Int32Array>() {
            for i in 0..ints.len() {
                if ints.is_valid(i) { sum = sum.wrapping_add(ints.value(i) as u64); }
            }
        }
    }
    sum
}

/// Streams `path` through a DataFusion `SessionContext` whose `RuntimeEnv` uses a bounded,
/// spilling `FairSpillPool` (`memory_limit_bytes`), folding every AD/PL/SB cell into one checksum.
/// Measures the DataFusion scan+materialize engine against the hand-rolled reader in `layouts.rs`.
pub fn read_checksum_datafusion(path: &Path, memory_limit_bytes: usize) -> Result<(u64, Duration)> {
    let runtime = RuntimeEnvBuilder::new()
        .with_memory_pool(Arc::new(FairSpillPool::new(memory_limit_bytes)))
        .build_arc()?;
    let config = SessionConfig::new().with_batch_size(8192);
    let ctx = SessionContext::new_with_config_rt(config, runtime);
    let path_str = path.to_str().ok_or_else(|| anyhow!("non-UTF8 path {}", path.display()))?;

    let rt = tokio::runtime::Builder::new_current_thread().enable_all().build()?;
    let started = Instant::now();
    let checksum = rt.block_on(async {
        ctx.register_parquet("sidecar", path_str, ParquetReadOptions::default()).await?;
        let df = ctx.sql("SELECT ad, pl, sb FROM sidecar").await?;
        let mut stream = df.execute_stream().await?;
        let mut sum: u64 = 0;
        while let Some(batch) = stream.try_next().await? {
            sum = sum.wrapping_add(checksum_any_int32_children(&batch));
        }
        Ok::<u64, anyhow::Error>(sum)
    })?;
    Ok((checksum, started.elapsed()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generate::GenParams;
    use crate::layouts::{write_parquet, DensePadded, Hybrid, SidecarLayout, SparseList};
    use crate::profile::FieldProfile;
    use std::path::Path;

    fn write_layout<L: SidecarLayout>(layout: &L, dir: &Path) -> (std::path::PathBuf, u64) {
        let profile = FieldProfile {
            n_alleles_dist: vec![(2, 0.8), (3, 0.15), (4, 0.05)],
            variant_genotype_rate: 0.2, max_alleles_cap: 4, mean_ref_depth: 8, pl_max: 255,
        };
        let params = GenParams { n_sites: 80, n_samples: 50, sites_per_row_group: 40, seed: 3 };
        std::fs::create_dir_all(dir).unwrap();
        let path = dir.join(format!("{}.parquet", layout.name()));
        let (canonical, _cells) = write_parquet(layout, &profile, &params, &path).unwrap();
        (path, canonical)
    }

    #[test]
    fn datafusion_matches_canonical_for_all_layouts() {
        let dir = std::env::temp_dir().join("sidecar-bench-df");
        for (name, (path, expected)) in [
            ("dense", write_layout(&DensePadded, &dir)),
            ("sparse", write_layout(&SparseList, &dir)),
            ("hybrid", write_layout(&Hybrid, &dir)),
        ] {
            let (got, dur) = read_checksum_datafusion(&path, 64 * 1024 * 1024).unwrap();
            assert_eq!(got, expected, "datafusion checksum mismatch for {name}");
            assert!(dur.as_nanos() > 0);
        }
    }
}
