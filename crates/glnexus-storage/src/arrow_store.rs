//! DataFusion-based storage for unified alleles.

use crate::config::{StorageConfig, StorageMetrics, Timer};
use crate::schema::{create_chrom_map_batch, create_unified_site_batch, create_unified_site_batch_with_cache};
use anyhow::{Context, Result};
use arrow::array::{Array, AsArray};
use datafusion::dataframe::DataFrame;
use datafusion::execution::context::SessionContext;
use glnexus_core::region::RegionSet;
use glnexus_core::types::{GenomicRange, UnificationMap, UnifiedSite};
use parquet::arrow::ArrowWriter;
use parquet::file::properties::WriterProperties;
use std::fs::{self, File};
use std::path::Path;
use std::sync::{Arc, RwLock};
use tracing::info;

/// Per-site AN + sample_count, cached by the streaming genotyper before it clears
/// `sample_genotypes`, so the `unified_sites` write can read the scalars instead of
/// re-summing genotypes that no longer reside in RAM.
struct SiteStatsCache {
    an: Vec<u32>,
    sample_count: Vec<u32>,
}

/// DataFusion-based storage for unified sites.
///
/// Provides:
/// - In-memory storage via Arrow RecordBatches
/// - Persistent storage via Parquet files
/// - SQL query interface via DataFusion
pub struct UnifiedAlleleStore {
    /// DataFusion session context
    ctx: SessionContext,
    /// Unified sites in memory
    sites: Vec<UnifiedSite>,
    /// Chromosome mapping
    regions: RegionSet,
    /// Storage configuration
    config: StorageConfig,
    /// Performance metrics (thread-safe for concurrent access)
    metrics: Arc<RwLock<StorageMetrics>>,
    /// Per-site AN/sample_count override for the unified_sites write (set only by
    /// the streaming genotyper; `None` on the load-all path → recompute via `site.an()`).
    site_stats_cache: Option<SiteStatsCache>,
}

impl UnifiedAlleleStore {
    /// Create a new empty store with default config
    pub fn new(regions: RegionSet) -> Self {
        Self::with_config(regions, StorageConfig::default())
    }

    /// Create a new empty store with custom config
    pub fn with_config(regions: RegionSet, config: StorageConfig) -> Self {
        Self {
            ctx: SessionContext::new(),
            sites: Vec::new(),
            regions,
            config,
            metrics: Arc::new(RwLock::new(StorageMetrics::new())),
            site_stats_cache: None,
        }
    }

    /// Build a store directly from already-unified sites (region-sharding Phase 4).
    /// `save_parquet` reads only `sites` + `site_stats_cache` (plus the defaulted `config`
    /// for compression and `metrics`); it never touches `ctx`/`regions`, so a default
    /// `RegionSet` suffices and no DataFusion registration is needed.
    pub fn from_sites(sites: Vec<UnifiedSite>) -> Self {
        let mut store = Self::new(RegionSet::default());
        store.sites = sites;
        store
    }

    /// Get the storage configuration
    pub fn config(&self) -> &StorageConfig {
        &self.config
    }

    /// Get storage metrics
    pub fn metrics(&self) -> StorageMetrics {
        self.metrics.read().unwrap().clone()
    }

    /// Load unified sites into the store
    pub fn load_sites(&mut self, sites: Vec<UnifiedSite>) -> Result<()> {
        info!("Loading {} unified sites into store", sites.len());

        // Create Arrow batches
        let sites_batch =
            create_unified_site_batch(&sites).context("Failed to create sites batch")?;

        let chrom_batch = create_chrom_map_batch(&self.regions.id_to_chrom)
            .context("Failed to create chromosome map batch")?;

        // Register as tables in DataFusion
        self.ctx
            .register_batch("unified_sites", sites_batch)
            .context("Failed to register unified_sites table")?;

        self.ctx
            .register_batch("chromosomes", chrom_batch)
            .context("Failed to register chromosomes table")?;

        self.sites = sites;

        info!("Store loaded with {} sites", self.sites.len());
        Ok(())
    }

    /// Get all unified sites
    pub fn sites(&self) -> &[UnifiedSite] {
        &self.sites
    }

    pub fn sites_mut(&mut self) -> &mut [UnifiedSite] {
        &mut self.sites
    }

    /// Cache per-site AN + sample_count for the unified_sites write (set by the
    /// streaming genotyper before `save_parquet`, after it clears sample_genotypes).
    pub fn set_site_stats_cache(&mut self, an: Vec<u32>, sample_count: Vec<u32>) {
        self.site_stats_cache = Some(SiteStatsCache { an, sample_count });
    }

    /// Get the DataFusion context for SQL queries
    pub fn context(&self) -> &SessionContext {
        &self.ctx
    }

    /// Execute a SQL query and return results as a DataFrame
    pub async fn sql(&self, query: &str) -> Result<DataFrame> {
        self.ctx
            .sql(query)
            .await
            .context("Failed to execute SQL query")
    }

    /// Get sites in a genomic region
    pub async fn query_region(
        &self,
        chrom_id: u32,
        start: u64,
        end: u64,
    ) -> Result<Vec<UnifiedSite>> {
        // For now, filter in-memory. For larger datasets, use SQL query.
        let filtered: Vec<UnifiedSite> = self
            .sites
            .iter()
            .filter(|s| s.range.chrom_id == chrom_id && s.range.start < end && s.range.end > start)
            .cloned()
            .collect();

        Ok(filtered)
    }

    /// Get summary statistics
    pub fn summary_stats(&self) -> Result<SummaryStats> {
        let total_sites = self.sites.len();
        let total_alt_alleles: usize = self.sites.iter().map(|s| s.alt_alleles.len()).sum();
        let max_alleles_per_site = self
            .sites
            .iter()
            .map(|s| s.alt_alleles.len())
            .max()
            .unwrap_or(0);

        // Get allele length distribution
        let mut allele_lengths: Vec<usize> = self
            .sites
            .iter()
            .flat_map(|s| {
                std::iter::once(s.ref_allele.len()).chain(s.alt_alleles.iter().map(|a| a.len()))
            })
            .collect();
        allele_lengths.sort();

        let median_allele_length = if allele_lengths.is_empty() {
            0
        } else {
            allele_lengths[allele_lengths.len() / 2]
        };

        Ok(SummaryStats {
            total_sites,
            total_alt_alleles,
            max_alleles_per_site,
            median_allele_length,
        })
    }

    /// Save to Parquet file
    pub fn save_parquet<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let path = path.as_ref();
        let timer = Timer::start();
        info!(
            "Saving {} sites to {} (compression: {})",
            self.sites.len(),
            path.display(),
            self.config.compression
        );

        let cache = match self.site_stats_cache.as_ref() {
            Some(c)
                if c.an.len() == self.sites.len()
                    && c.sample_count.len() == self.sites.len() =>
            {
                Some((c.an.as_slice(), c.sample_count.as_slice()))
            }
            Some(c) => {
                tracing::warn!(
                    "site stats cache length mismatch (an={}, sample_count={}, sites={}); recomputing an() per site",
                    c.an.len(),
                    c.sample_count.len(),
                    self.sites.len()
                );
                None
            }
            None => None,
        };
        let batch = create_unified_site_batch_with_cache(&self.sites, cache)
            .context("Failed to create Arrow batch for Parquet")?;

        // Estimate uncompressed size from Arrow batch
        let uncompressed_bytes: u64 = batch
            .columns()
            .iter()
            .map(|col| col.get_array_memory_size() as u64)
            .sum();

        let file = File::create(path)
            .with_context(|| format!("Failed to create file: {}", path.display()))?;

        let props = WriterProperties::builder()
            .set_compression(self.config.compression.to_parquet())
            .set_max_row_group_row_count(Some(self.config.row_group_size))
            .set_data_page_size_limit(self.config.data_page_size)
            .set_dictionary_enabled(self.config.dictionary_enabled)
            .set_key_value_metadata(crate::producer_metadata())
            .build();

        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props))
            .context("Failed to create Parquet writer")?;

        writer
            .write(&batch)
            .context("Failed to write batch to Parquet")?;

        writer.close().context("Failed to close Parquet writer")?;

        // Get actual file size
        let compressed_bytes = fs::metadata(path)
            .map(|m| m.len())
            .unwrap_or(0);

        let duration = timer.elapsed();
        let rows = batch.num_rows() as u64;

        // Record metrics
        if let Ok(mut metrics) = self.metrics.write() {
            metrics.record_write(rows, uncompressed_bytes, compressed_bytes, duration);
        }

        info!(
            "Saved to {} ({} -> {}, ratio: {:.2}x, {:.1} MB/s)",
            path.display(),
            human_bytes(uncompressed_bytes),
            human_bytes(compressed_bytes),
            if compressed_bytes > 0 {
                uncompressed_bytes as f64 / compressed_bytes as f64
            } else {
                1.0
            },
            (uncompressed_bytes as f64 / (1024.0 * 1024.0)) / duration.as_secs_f64()
        );

        // Self-describing contig map. unified_sites/genotypes store an internal 0-based
        // chrom_id (always 0 for a single-contig run), so without this sidecar the real
        // contig name lives only in the BED the run was given -- which makes per-chromosome
        // shard outputs ambiguous once collected together. Write it beside the sites parquet.
        let chrom_map_path = path
            .parent()
            .unwrap_or_else(|| Path::new("."))
            .join("chrom_map.parquet");
        let chrom_batch = create_chrom_map_batch(&self.regions.id_to_chrom)
            .context("Failed to create chromosome map batch")?;
        let chrom_file = File::create(&chrom_map_path)
            .with_context(|| format!("Failed to create file: {}", chrom_map_path.display()))?;
        let chrom_props = WriterProperties::builder()
            .set_key_value_metadata(crate::producer_metadata())
            .build();
        let mut chrom_writer = ArrowWriter::try_new(chrom_file, chrom_batch.schema(), Some(chrom_props))
            .context("Failed to create chrom_map Parquet writer")?;
        chrom_writer
            .write(&chrom_batch)
            .context("Failed to write chrom_map batch")?;
        chrom_writer
            .close()
            .context("Failed to close chrom_map Parquet writer")?;
        info!(
            "Wrote chrom_map.parquet ({} contig(s)) -> {}",
            self.regions.id_to_chrom.len(),
            chrom_map_path.display()
        );

        Ok(())
    }
}

/// Format bytes as human-readable string
fn human_bytes(bytes: u64) -> String {
    const KB: u64 = 1024;
    const MB: u64 = KB * 1024;
    const GB: u64 = MB * 1024;

    if bytes >= GB {
        format!("{:.2} GB", bytes as f64 / GB as f64)
    } else if bytes >= MB {
        format!("{:.2} MB", bytes as f64 / MB as f64)
    } else if bytes >= KB {
        format!("{:.2} KB", bytes as f64 / KB as f64)
    } else {
        format!("{} B", bytes)
    }
}

/// Summary statistics for the store
#[derive(Debug, Clone)]
pub struct SummaryStats {
    pub total_sites: usize,
    pub total_alt_alleles: usize,
    pub max_alleles_per_site: usize,
    pub median_allele_length: usize,
}

/// Load unified sites from a Parquet file synchronously (no DataFusion).
/// This is simpler and doesn't require async runtime.
pub fn load_unified_sites_sync<P: AsRef<Path>>(path: P) -> Result<Vec<UnifiedSite>> {
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let path = path.as_ref();
    info!("Loading unified sites from {}", path.display());

    let file = File::open(path)
        .with_context(|| format!("Failed to open {}", path.display()))?;

    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let reader = builder.build()?;

    let mut sites = Vec::new();
    let mut warned_missing_unif = false;

    for batch_result in reader {
        let batch = batch_result?;

        let chrom_ids = batch.column(0).as_primitive::<arrow::datatypes::UInt32Type>();
        let starts = batch.column(1).as_primitive::<arrow::datatypes::UInt64Type>();
        let ends = batch.column(2).as_primitive::<arrow::datatypes::UInt64Type>();
        let ref_alleles = batch.column(3).as_binary::<i32>();
        let alt_lists = batch.column(4).as_list::<i32>();
        // af column is at index 8 if present (contains allele frequencies for revision)
        let af_col = if batch.num_columns() > 8 {
            Some(batch.column(8).as_list::<i32>())
        } else {
            None
        };
        // monoallelic column is at index 10 if present
        let monoallelic_col = if batch.num_columns() > 10 {
            Some(batch.column(10).as_boolean())
        } else {
            None
        };
        // lost_allele_frequency column is at index 11 if present
        let laf_col = if batch.num_columns() > 11 {
            Some(batch.column(11).as_primitive::<arrow::datatypes::Float64Type>())
        } else {
            None
        };

        // Unification columns (indices 12-15) — absent in pre-2026-06-14 files.
        let has_unif = batch.num_columns() > 15;
        let unif_pos_col = if has_unif { Some(batch.column(12).as_list::<i32>()) } else { None };
        let unif_end_col = if has_unif { Some(batch.column(13).as_list::<i32>()) } else { None };
        let unif_alt_col = if has_unif { Some(batch.column(14).as_list::<i32>()) } else { None };
        let unif_idx_col = if has_unif { Some(batch.column(15).as_list::<i32>()) } else { None };
        if !has_unif && !warned_missing_unif {
            warned_missing_unif = true;
            tracing::warn!(
                "unified_sites.parquet has no unification columns (pre-2026-06-14 format); \
                 --db-mode reuse genotyping will lose padded-REF observations. Re-run \
                 discovery to regenerate the file."
            );
        }

        // qual column is appended last (index 16); absent in pre-2026-07-17 files -> 0.
        let qual_col = batch
            .column_by_name("qual")
            .map(|c| c.as_primitive::<arrow::datatypes::Int32Type>());

        for i in 0..batch.num_rows() {
            let chrom_id = chrom_ids.value(i);
            let start = starts.value(i);
            let end = ends.value(i);
            let ref_allele = ref_alleles.value(i).to_vec();

            // Extract alt alleles from list
            let alt_array = alt_lists.value(i);
            let alt_binary = alt_array.as_binary::<i32>();
            let alt_alleles: Vec<Vec<u8>> = (0..alt_binary.len())
                .map(|j| alt_binary.value(j).to_vec())
                .collect();

            let num_alts = alt_alleles.len();

            // Extract allele frequencies from af column if present
            let allele_frequencies = if let Some(af_list) = &af_col {
                let af_array = af_list.value(i);
                let af_floats = af_array.as_primitive::<arrow::datatypes::Float64Type>();
                (0..af_floats.len()).map(|j| af_floats.value(j)).collect()
            } else {
                vec![0.0; num_alts]
            };

            let monoallelic = monoallelic_col.map(|col| col.value(i)).unwrap_or(false);
            let mut unification: UnificationMap = std::collections::HashMap::new();
            if let (Some(pc), Some(ec), Some(ac), Some(ic)) =
                (&unif_pos_col, &unif_end_col, &unif_alt_col, &unif_idx_col)
            {
                // Distinct names so each per-row ArrayRef outlives its downcast (the
                // alt_alleles idiom above).
                let pos_arr = pc.value(i);
                let pos_vals = pos_arr.as_primitive::<arrow::datatypes::UInt64Type>();
                let end_arr = ec.value(i);
                let end_vals = end_arr.as_primitive::<arrow::datatypes::UInt64Type>();
                let alt_arr = ac.value(i);
                let alt_vals = alt_arr.as_binary::<i32>();
                let idx_arr = ic.value(i);
                let idx_vals = idx_arr.as_primitive::<arrow::datatypes::UInt32Type>();
                for k in 0..pos_vals.len() {
                    unification
                        .entry((pos_vals.value(k), end_vals.value(k)))
                        .or_default()
                        .push((alt_vals.value(k).to_vec(), idx_vals.value(k)));
                }
            }
            sites.push(UnifiedSite {
                range: GenomicRange::new(chrom_id, start, end),
                ref_allele,
                alt_alleles,
                sample_genotypes: Vec::new(),
                record_views: Vec::new(),
                allele_frequencies,
                allele_qualities: vec![0; num_alts],
                allele_copy_counts: vec![0; num_alts],
                lost_allele_frequency: laf_col.map(|col| col.value(i)).unwrap_or(0.0),
                total_samples: 0,
                qual: qual_col.map(|col| col.value(i)).unwrap_or(0),
                monoallelic,
                unification,
            });
        }
    }

    info!("Loaded {} unified sites", sites.len());
    Ok(sites)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{RecordBatch, UInt32Array};

    /// Order-insensitive view of a [`UnificationMap`] for round-trip assertions.
    type SortedUnificationMap = std::collections::BTreeMap<(u64, u64), Vec<(Vec<u8>, u32)>>;

    fn make_test_site(chrom: u32, start: u64, ref_allele: &[u8], alt_alleles: Vec<&[u8]>) -> UnifiedSite {
        let alt_alleles_vec: Vec<Vec<u8>> = alt_alleles.iter().map(|a| a.to_vec()).collect();
        let num_alts = alt_alleles_vec.len();
        UnifiedSite {
            range: GenomicRange::new(chrom, start, start + ref_allele.len() as u64),
            ref_allele: ref_allele.to_vec(),
            alt_alleles: alt_alleles_vec,
            sample_genotypes: Vec::new(),
            record_views: Vec::new(),
            allele_frequencies: vec![0.0; num_alts],
            allele_qualities: vec![0; num_alts],
            allele_copy_counts: vec![0; num_alts],
            lost_allele_frequency: 0.0,
            total_samples: 0,
            qual: 0,
            monoallelic: false,
            unification: std::collections::HashMap::new(),
        }
    }

    #[test]
    fn test_store_load_sites() {
        let regions = RegionSet::new();
        let mut store = UnifiedAlleleStore::new(regions);

        let sites = vec![make_test_site(1, 100, b"A", vec![b"G"])];

        store.load_sites(sites).unwrap();
        assert_eq!(store.sites().len(), 1);
    }

    #[tokio::test]
    async fn test_store_query_region() {
        let regions = RegionSet::new();
        let mut store = UnifiedAlleleStore::new(regions);

        let sites = vec![
            make_test_site(1, 100, b"A", vec![b"G"]),
            make_test_site(1, 200, b"C", vec![b"T"]),
        ];

        store.load_sites(sites).unwrap();

        let result = store.query_region(1, 50, 150).await.unwrap();
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].range.start, 100);
    }

    #[test]
    fn unification_map_round_trips_through_parquet_incl_colocated_mono_normal() {
        use std::collections::HashMap;

        // Compare order-insensitively within each range's form list (the map is a set per
        // range; write sorts, so reconstructed Vecs are sorted by (alt, idx)).
        fn norm(m: &UnificationMap) -> SortedUnificationMap {
            m.iter()
                .map(|(k, v)| {
                    let mut v = v.clone();
                    v.sort();
                    (*k, v)
                })
                .collect()
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unified_sites.parquet");

        // Two co-located sites sharing (start,end)=(100,101): a NORMAL site and a MONO site,
        // each with a DIFFERENT map. Range-keyed reload would conflate them; positional
        // alignment (row i = site i) must keep them distinct.
        let mut normal = make_test_site(1, 100, b"A", vec![b"G"]);
        let mut m1: UnificationMap = HashMap::new();
        m1.insert((100, 101), vec![(b"A".to_vec(), 1)]);
        m1.insert((100, 103), vec![(b"AT".to_vec(), 2), (b"AG".to_vec(), 3)]);
        normal.unification = m1.clone();

        let mut mono = make_test_site(1, 100, b"A", vec![b"T"]);
        mono.monoallelic = true;
        let mut m2: UnificationMap = HashMap::new();
        m2.insert((100, 101), vec![(b"T".to_vec(), 1)]);
        mono.unification = m2.clone();

        let batch = create_unified_site_batch(&[normal, mono]).unwrap();
        let file = std::fs::File::create(&path).unwrap();
        let mut writer = parquet::arrow::ArrowWriter::try_new(file, batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();

        let loaded = load_unified_sites_sync(&path).unwrap();
        assert_eq!(loaded.len(), 2);
        assert_eq!(norm(&loaded[0].unification), norm(&m1), "normal site map must round-trip");
        assert_eq!(norm(&loaded[1].unification), norm(&m2), "mono site map must round-trip distinctly");
    }

    #[test]
    fn qual_round_trips_through_load_unified_sites_sync() {
        use glnexus_core::types::{GenomicRange, UnifiedSite};

        let mut site =
            UnifiedSite::new(GenomicRange { chrom_id: 0, start: 100, end: 101 }, b"A".to_vec());
        site.qual = 202;
        let batch = create_unified_site_batch(&[site]).unwrap();

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unified_sites.parquet");
        let file = std::fs::File::create(&path).unwrap();
        let mut writer =
            parquet::arrow::ArrowWriter::try_new(file, batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();

        let loaded = load_unified_sites_sync(&path).unwrap();
        assert_eq!(loaded.len(), 1);
        assert_eq!(loaded[0].qual, 202, "qual must survive save -> load (sharding/reuse)");
    }

    #[test]
    fn save_parquet_emits_self_describing_chrom_map() {
        use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unified_sites.parquet");

        // A single-contig run maps chr19 -> internal id 0 (the case that otherwise surfaces
        // only as the misleading coverage/chr0 dir). chrX -> 1 pins ordering. The sidecar must
        // record the real names so per-chromosome shard outputs are unambiguous when pooled.
        let mut regions = RegionSet::new();
        assert_eq!(regions.get_or_insert_chrom_id("chr19"), 0);
        assert_eq!(regions.get_or_insert_chrom_id("chrX"), 1);
        let mut store = UnifiedAlleleStore::new(regions);
        store
            .load_sites(vec![make_test_site(0, 100, b"A", vec![b"G"])])
            .unwrap();

        store.save_parquet(&path).unwrap();

        let chrom_map_path = dir.path().join("chrom_map.parquet");
        assert!(
            chrom_map_path.exists(),
            "chrom_map.parquet must be written beside unified_sites.parquet"
        );

        let file = std::fs::File::open(&chrom_map_path).unwrap();
        let mut reader = ParquetRecordBatchReaderBuilder::try_new(file)
            .unwrap()
            .build()
            .unwrap();
        let batch = reader.next().unwrap().unwrap();
        let ids = batch
            .column(0)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .unwrap();
        let names = batch
            .column(1)
            .as_any()
            .downcast_ref::<arrow::array::StringArray>()
            .unwrap();
        let mut got = std::collections::HashMap::new();
        for i in 0..batch.num_rows() {
            got.insert(ids.value(i), names.value(i).to_string());
        }
        assert_eq!(got.get(&0).map(String::as_str), Some("chr19"));
        assert_eq!(got.get(&1).map(String::as_str), Some("chrX"));
    }

    #[test]
    fn reuse_load_zeroes_qualities_and_copy_counts_keeps_genotyping_fields() {
        // Contract: load_unified_sites_sync intentionally zeroes allele_qualities and
        // allele_copy_counts on every loaded site (see arrow_store.rs lines 648-649).
        // This is safe ONLY because the genotyper never reads those two fields after
        // loading. If a future change starts reading them, sharded/reuse runs would
        // silently diverge from single-host runs (which compute them during unification).
        // This test pins that contract so any breakage is caught immediately.
        use std::collections::HashMap;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unified_sites.parquet");

        // Multi-ALT site so qualities/copy_counts have length >= 3.
        let mut site = make_test_site(1, 500, b"ACGT", vec![b"A", b"T", b"G"]);
        // Non-default genotyping-relevant fields that DO persist.
        site.allele_frequencies = vec![0.25, 0.10, 0.05];
        site.monoallelic = true;
        let mut unif: UnificationMap = HashMap::new();
        unif.insert((500, 501), vec![(b"A".to_vec(), 1), (b"T".to_vec(), 2)]);
        site.unification = unif.clone();
        // Non-zero qualities and copy_counts — they should be zeroed on load.
        site.allele_qualities = vec![100, 50, 25];
        site.allele_copy_counts = vec![200, 80, 40];

        let batch = create_unified_site_batch(&[site]).unwrap();
        let file = std::fs::File::create(&path).unwrap();
        let mut writer = parquet::arrow::ArrowWriter::try_new(file, batch.schema(), None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();

        let loaded = load_unified_sites_sync(&path).unwrap();
        assert_eq!(loaded.len(), 1);
        let s = &loaded[0];

        // Genotyping-relevant fields survive the round-trip.
        assert_eq!(s.allele_frequencies.len(), 3);
        for (got, want) in s.allele_frequencies.iter().zip(&[0.25f64, 0.10, 0.05]) {
            assert!((got - want).abs() < 1e-12, "allele_frequencies mismatch: {got} vs {want}");
        }
        assert!(s.monoallelic, "monoallelic must survive round-trip");
        let mut want_unif = unif.clone();
        // The loader re-sorts entries per range; normalise both sides.
        for v in want_unif.values_mut() { v.sort(); }
        let mut got_unif = s.unification.clone();
        for v in got_unif.values_mut() { v.sort(); }
        assert_eq!(got_unif, want_unif, "unification map must survive round-trip");

        // allele_qualities and allele_copy_counts are ZEROED on load — pinning the contract.
        assert_eq!(s.allele_qualities, vec![0i32, 0, 0], "allele_qualities must be zeroed after load");
        assert_eq!(s.allele_copy_counts, vec![0u64, 0, 0], "allele_copy_counts must be zeroed after load");
    }

    #[test]
    fn pre_unification_format_loads_with_empty_map() {
        // Synthesize the OLD 12-column layout from a new batch's first 12 columns, write it,
        // and confirm the loader leaves `unification` empty without panicking.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("old_unified_sites.parquet");

        let batch16 = create_unified_site_batch(&[make_test_site(1, 100, b"A", vec![b"G"])]).unwrap();
        let old_fields: Vec<_> = batch16.schema().fields().iter().take(12).cloned().collect();
        let old_schema = std::sync::Arc::new(arrow::datatypes::Schema::new(old_fields));
        let old_cols: Vec<_> = (0..12).map(|c| batch16.column(c).clone()).collect();
        let old_batch = RecordBatch::try_new(old_schema, old_cols).unwrap();

        let file = std::fs::File::create(&path).unwrap();
        let mut writer = parquet::arrow::ArrowWriter::try_new(file, old_batch.schema(), None).unwrap();
        writer.write(&old_batch).unwrap();
        writer.close().unwrap();

        let loaded = load_unified_sites_sync(&path).unwrap();
        assert_eq!(loaded.len(), 1);
        assert!(loaded[0].unification.is_empty(), "old-format file must load with empty unification");
    }

    #[test]
    fn store_files_name_the_build_that_wrote_them() {
        use parquet::file::reader::{FileReader, SerializedFileReader};

        crate::set_producer_version("varoco 0.1.0 (test build)");
        let dir = tempfile::tempdir().unwrap();
        let mut regions = RegionSet::new();
        regions.get_or_insert_chrom_id("chr19");
        let mut store = UnifiedAlleleStore::new(regions);
        store.load_sites(vec![make_test_site(0, 100, b"A", vec![b"G"])]).unwrap();
        store.save_parquet(dir.path().join("unified_sites.parquet")).unwrap();

        for name in ["unified_sites.parquet", "chrom_map.parquet"] {
            let reader = SerializedFileReader::new(std::fs::File::open(dir.path().join(name)).unwrap()).unwrap();
            let producer = reader
                .metadata()
                .file_metadata()
                .key_value_metadata()
                .and_then(|entries| entries.iter().find(|entry| entry.key == "varoco.version"))
                .and_then(|entry| entry.value.clone());
            assert_eq!(producer.as_deref(), crate::producer_version(), "{name}");
            assert!(producer.is_some(), "{name} has no varoco.version footer entry");
        }
    }
}
