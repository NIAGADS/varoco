//! Parquet loaders for streaming genotyping.
//!
//! Loads ref_coverage and observations from Parquet files written
//! by the streaming discovery pipeline.

use anyhow::{Context, Result};
use arrow::array::{Array, AsArray, RecordBatch};
use glnexus_core::translate::{AlleleDepths, RecordView};
use glnexus_core::types::{RegionRefCoverage, SampleGenotype, UnificationMap, UnifiedSite};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use tracing::{debug, info};

/// Load reference coverage from Parquet files into RegionRefCoverage.
///
/// # Arguments
/// * `parquet_pattern` - Glob pattern like "output/ref_coverage_*.parquet"
/// * `sample_names` - Ordered list of sample names (index → name mapping)
///
/// # Returns
/// RegionRefCoverage populated with intervals for each sample
pub fn load_ref_coverage_from_parquet(
    parquet_dir: &Path,
    sample_names: &[Arc<str>],
) -> Result<RegionRefCoverage> {
    let pattern = parquet_dir.join("ref_coverage_*.parquet");
    let pattern_str = pattern.to_string_lossy();

    let files: Vec<_> = glob::glob(&pattern_str)
        .context("Invalid glob pattern")?
        .filter_map(|r| r.ok())
        .collect();

    if files.is_empty() {
        info!("No ref_coverage Parquet files found, returning empty coverage");
        return Ok(RegionRefCoverage::new());
    }

    info!("Loading ref_coverage from {} Parquet files", files.len());

    // Build sample_idx → sample_name mapping
    let idx_to_name: HashMap<u32, Arc<str>> = sample_names
        .iter()
        .enumerate()
        .map(|(i, name)| (i as u32, name.clone()))
        .collect();

    let mut ref_coverage = RegionRefCoverage::new();
    let mut total_intervals = 0u64;

    for file_path in &files {
        let file = File::open(file_path)
            .with_context(|| format!("Failed to open {}", file_path.display()))?;

        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let reader = builder.build()?;

        for batch_result in reader {
            let batch = batch_result?;
            total_intervals += process_ref_coverage_batch(&batch, &idx_to_name, &mut ref_coverage)?;
        }
    }

    info!(
        "Loaded {} ref_coverage intervals for {} samples",
        total_intervals,
        ref_coverage.sample_count()
    );

    Ok(ref_coverage)
}

/// Process a single batch of ref_coverage records.
fn process_ref_coverage_batch(
    batch: &RecordBatch,
    idx_to_name: &HashMap<u32, Arc<str>>,
    ref_coverage: &mut RegionRefCoverage,
) -> Result<u64> {
    // Schema: chrom_id, sample_idx, start, end, min_dp, gq
    let chrom_id_arr = batch.column(0).as_primitive::<arrow::datatypes::UInt32Type>();
    let sample_idx_arr = batch.column(1).as_primitive::<arrow::datatypes::UInt32Type>();
    let start_arr = batch.column(2).as_primitive::<arrow::datatypes::UInt64Type>();
    let end_arr = batch.column(3).as_primitive::<arrow::datatypes::UInt64Type>();
    let min_dp_arr = batch.column(4).as_primitive::<arrow::datatypes::UInt16Type>();
    let gq_arr = batch.column(5).as_primitive::<arrow::datatypes::UInt8Type>();

    let mut count = 0u64;

    for i in 0..batch.num_rows() {
        let sample_idx = sample_idx_arr.value(i);
        let sample_name = match idx_to_name.get(&sample_idx) {
            Some(name) => name.clone(),
            None => continue, // Unknown sample, skip
        };

        let chrom_id = chrom_id_arr.value(i);
        let start = start_arr.value(i);
        let end = end_arr.value(i);
        let min_dp = min_dp_arr.value(i) as u32;
        let gq = gq_arr.value(i) as u32;

        let sample_cov = ref_coverage.get_or_insert(sample_name, chrom_id);
        sample_cov.add_interval(start, end, min_dp, gq);
        count += 1;
    }

    Ok(count)
}

/// GQ threshold for confident records (per C++ GLnexus)
/// Het * records with GQ < this value are not counted for OverlappingVariants
const STAR_RECORD_GQ_THRESHOLD: u32 = 10;

/// Intermediate observation data for collecting before genotype emission.
#[derive(Clone)]
struct ObservationData {
    original_allele_idx: u8,
    unified_allele_idx: usize,
    gt_packed: u16,
    dp: Option<u32>,
    gq: Option<u32>,
    /// Biallelic PL [hom_ref, het, hom_alt]. `Arc` so a spanning obs recorded at N
    /// overlapping sites shares one allocation (clone = refcount bump) instead of N
    /// deep copies; converted to an owned `Vec` only at the leaf (SampleGenotype/RecordView).
    pl: Option<Arc<[i32]>>,
    /// Reference allele depth (AD[0]) for two-level depth check
    ref_ad: Option<u32>,
    /// ALT allele depth (AD[original_allele_idx]) for two-level depth check
    alt_ad: Option<u32>,
    /// True if ALT allele didn't match any unified site ALT (lost allele)
    lost_allele: bool,
    /// True if ALT is a proper prefix of REF (a deletion allele)
    /// Used to distinguish RNC '-' (LostDeletion) from 'L' (LostAllele)
    is_deletion: bool,
    /// Observation range (start, end) for PartialData detection.
    /// If this range doesn't span the full site range and coverage doesn't
    /// fill the gaps, the sample gets PartialData.
    obs_start: u64,
    obs_end: u64,
    /// True if this observation calls the '*' (spanning deletion) allele.
    /// Used to detect OverlappingVariants when confident non-* overlaps with *.
    calls_star: bool,
    /// Number of ALT alleles in the source VCF record.
    /// Used to interpret pl_full array.
    n_alts: u8,
    /// Full PL array for multi-allelic records (only present when n_alts > 1).
    /// `Arc`-shared per source row for the same reason as `pl` (see above).
    pl_full: Option<Arc<[i32]>>,
    /// Record-scalar SB 4-tuple lifted verbatim from the source FORMAT field
    /// (Number=4, no remap). `None` when the source record carried no SB.
    sb: Option<[i32; 4]>,
    /// The source record's QUAL (half-call ranking key). `None` when missing.
    qual: Option<f32>,
}

/// Load observations from Parquet and populate UnifiedSite.sample_genotypes.
///
/// This matches observations to unified sites using two strategies:
/// 1. Exact position match: (chrom_id, pos) → site
/// 2. Range overlap: observation range overlaps site range (for minimized indels)
///
/// For multiallelic sites, collects all observations for a (site, sample) pair
/// first to build a complete allele index mapping before emitting genotypes.
///
/// # Arguments
/// * `parquet_dir` - Directory containing observations_*.parquet files
/// * `sites` - Mutable slice of UnifiedSites to populate
/// * `sample_names` - Ordered list of sample names (index → name mapping)
///
/// # Returns
/// Number of genotypes loaded
pub fn load_observations_into_sites(
    parquet_dir: &Path,
    sites: &mut [UnifiedSite],
    sample_names: &[Arc<str>],
    ad_diag_dir: Option<&Path>,   // debug-only: write ad_assembly_diagnostic.jsonl when Some
    build_sample_genotypes: bool,
) -> Result<u64> {
    let pattern = parquet_dir.join("observations_*.parquet");
    let pattern_str = pattern.to_string_lossy();

    let files: Vec<PathBuf> = glob::glob(&pattern_str)
        .context("Invalid glob pattern")?
        .filter_map(|r| r.ok())
        .collect();

    if files.is_empty() {
        info!("No observation Parquet files found");
        return Ok(0);
    }

    load_observations_into_sites_from_files(&files, sites, sample_names, ad_diag_dir, build_sample_genotypes)
        .map(|(emitted, _an, _sc)| emitted)
}

/// Load observations from an explicit list of Parquet files into the given sites.
///
/// Identical matching/record-view semantics to `load_observations_into_sites`; the
/// only difference is that the caller supplies the file list explicitly.
pub fn load_observations_into_sites_from_files(
    files: &[PathBuf],
    sites: &mut [UnifiedSite],
    sample_names: &[Arc<str>],
    ad_diag_dir: Option<&Path>,
    // When false (the streaming Phase-G path), the per-(site,sample) `SampleGenotype`
    // is NOT stored — only its AN/sample-count contribution is accumulated and
    // returned. The genotyper consumes `record_views` (always built), so skipping the
    // `sample_genotypes` materialization removes a per-bucket-resident near-duplicate
    // of the observed-cell data without changing genotyping output. When true (the
    // load-all oracle path), `sample_genotypes` is populated exactly as before.
    build_sample_genotypes: bool,
) -> Result<(u64, Vec<u32>, Vec<u32>)> {
    if files.is_empty() {
        return Ok((0, vec![0; sites.len()], vec![0; sites.len()]));
    }

    info!("Loading observations from {} Parquet files", files.len());

    // Build site lookup: (chrom_id, pos) → site_index (for exact matches)
    let mut site_lookup: HashMap<(u32, u64), Vec<usize>> = HashMap::new();
    for (site_idx, site) in sites.iter().enumerate() {
        let key = (site.range.chrom_id, site.range.start);
        site_lookup.entry(key).or_default().push(site_idx);
    }

    // Build interval index for range-based lookups (for minimized indels)
    // Sorted by (chrom_id, start) for efficient binary search
    let site_intervals = build_site_interval_index(sites);

    // Collect all observations: (site_idx, sample_idx) → Vec<ObservationData>
    // This allows us to build complete allele mappings for multiallelic sites.
    //
    // The input files are sample-disjoint (discovery writes one file per worker, so a
    // sample's records live in a single file; Phase P shards keep a sample whole — see
    // observation_buckets.rs). So no (site,sample) obs list ever spans two files, which
    // lets every file be read on its own rayon worker into a local map and merged after.
    // collect_observations_batch reads `sites`/`site_lookup`/`site_intervals` immutably,
    // so the shared borrows are safe. The merge is order-preserving: a (site,sample) key
    // comes from exactly one file, so its obs list is that file's batch-order contribution
    // — byte-identical to the prior serial read (map iteration order was already
    // nondeterministic and the genotyper indexes by sample_idx).
    let read_start = std::time::Instant::now();
    let site_lookup_ref = &site_lookup;
    let site_intervals_ref = &site_intervals;
    let sites_ref: &[UnifiedSite] = sites;
    type ObservationMap = HashMap<(usize, u32), Vec<ObservationData>>;
    let per_file: Vec<Result<(ObservationMap, u64)>> = files
        .par_iter()
        .map(|file_path| {
            let file = File::open(file_path)
                .with_context(|| format!("Failed to open {}", file_path.display()))?;
            let reader = ParquetRecordBatchReaderBuilder::try_new(file)?.build()?;
            let mut local: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
            let mut local_total = 0u64;
            for batch_result in reader {
                let batch = batch_result?;
                local_total += collect_observations_batch(
                    &batch,
                    site_lookup_ref,
                    site_intervals_ref,
                    sites_ref,
                    &mut local,
                )?;
            }
            Ok((local, local_total))
        })
        .collect();

    let mut observations: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
    let mut total_obs = 0u64;
    for result in per_file {
        let (local, local_total) = result?;
        total_obs += local_total;
        if observations.is_empty() {
            observations = local;
        } else {
            for (key, mut obs) in local {
                observations.entry(key).or_default().append(&mut obs);
            }
        }
    }

    let read_elapsed = read_start.elapsed();

    // Now emit genotypes with properly remapped allele indices
    // This implements the C++ GLnexus half-call logic for overlapping variants.
    let build_start = std::time::Instant::now();
    let mut genotypes_emitted = 0u64;
    // AN (called-allele count) and sample-count contribution per site, accumulated at
    // every SampleGenotype push point (via `record_sample_genotype`) so the returned
    // totals equal site.an() / site.sample_count() whether or not the SampleGenotype is
    // stored. Indexed by the slice-local site index (`site_idx`).
    let mut an_per_site = vec![0u32; sites.len()];
    let mut sample_count_per_site = vec![0u32; sites.len()];

    use std::io::{BufWriter, Write};
    let mut ad_diag_writer = match ad_diag_dir {
        Some(dir) => {
            std::fs::create_dir_all(dir)
                .with_context(|| format!("creating ad-diag dir {}", dir.display()))?;
            let path = dir.join("ad_assembly_diagnostic.jsonl");
            Some(BufWriter::new(std::fs::File::create(&path)
                .with_context(|| format!("creating {}", path.display()))?))
        }
        None => None,
    };

    // Per-(site,sample) build, parallelized over the sample-disjoint observation
    // entries. Each closure call reads `sites` immutably and returns the record_views
    // + SampleGenotype to apply; the structural branch logic below is unchanged. The
    // record_views push, an/sc accumulation, sample_genotypes push and ad-diag write
    // all move to the serial merge after the collect, so the parallel section has no
    // shared mutable state. Output is order-independent (the genotyper indexes
    // record_views by sample_idx; an/sc are sums); the merge sorts by (site,sample)
    // for deterministic sample_genotypes/record_views ordering.
    struct SampleBuildOutput {
        record_views: Vec<RecordView>,
        sample_gt: SampleGenotype,
        diag_line: Option<String>,
    }
    let want_diag = ad_diag_writer.is_some();
    // `sample_names` is already index-ordered (sample_idx == position), so index it
    // directly instead of rebuilding/hashing a redundant idx->name map per bucket.
    let sample_names_ref: &[Arc<str>] = sample_names;
    // Build per-(site,sample) outputs in bounded chunks: each chunk is genotyped in
    // parallel (reading `sites` immutably) then merged serially (the only site-mutating
    // step). Chunking caps the materialized output (record_views + SampleGenotype) at
    // ~BUILD_CHUNK entries, so peak memory stays within the streaming --mem-gbytes bound
    // rather than holding every bucket-sample's output at once. The HashMap drains as
    // chunks are pulled, freeing each sample's observations progressively. Merge order
    // is chunk/hashmap order (nondeterministic, as before the extraction): the genotyper
    // indexes record_views by sample_idx and an/sc are sums, so order is not semantic.
    const BUILD_CHUNK: usize = 65_536;
    let mut obs_iter = observations.into_iter();
    loop {
        let chunk: Vec<((usize, u32), Vec<ObservationData>)> =
            obs_iter.by_ref().take(BUILD_CHUNK).collect();
        if chunk.is_empty() {
            break;
        }
        let chunk_built: Vec<(usize, u32, SampleBuildOutput)> = {
            let sites_ref: &[UnifiedSite] = sites;
            chunk
                .into_par_iter()
                .filter_map(|((site_idx, sample_idx), obs_list)| {
        let sample_name = sample_names_ref.get(sample_idx as usize)?.clone();

        let site = &sites_ref[site_idx];

        // Group observations by source record (identified by obs_start, obs_end range).
        // Different ranges indicate different gVCF variant records.
        let mut records_by_range: HashMap<(u64, u64), Vec<&ObservationData>> = HashMap::new();
        for obs in &obs_list {
            records_by_range
                .entry((obs.obs_start, obs.obs_end))
                .or_default()
                .push(obs);
        }

        let num_source_records = records_by_range.len();

        // Observation range for PartialData detection (combined across all records)
        let combined_start = obs_list.iter().map(|o| o.obs_start).min().unwrap_or(0);
        let combined_end = obs_list.iter().map(|o| o.obs_end).max().unwrap_or(0);
        let obs_range = Some((combined_start, combined_end));

        // Task 11a: also emit RecordView bundles — the input to the genotyper's new
        // core::translate_genotypes path — for EVERY observed (site,sample). Built
        // here, before the structural branches below move `sample_name` into their
        // SampleGenotype, so we clone the same Arc<str> id and keep record_views in
        // one-to-one correspondence with the sample_genotypes pushes that follow.
        // The structural decision + sample_genotypes pushes stay in place for now
        // (a later task removes them once record_views is the sole genotyper input).
        let record_views = build_record_views(&records_by_range);

        // Single source record: use standard processing
        if num_source_records == 1 {
            let first_obs = &obs_list[0];

            // Build allele mapping: original_idx → unified_idx
            let mut allele_map: HashMap<u8, usize> = HashMap::new();
            allele_map.insert(0, 0);

            // Track lost alleles and whether they're deletions (for RNC code)
            // is_deletion=true -> RNC '-' (LostDeletion)
            // is_deletion=false -> RNC 'L' (LostAllele)
            let mut lost_allele_info: HashMap<u8, bool> = HashMap::new();

            for obs in &obs_list {
                if obs.lost_allele {
                    lost_allele_info.insert(obs.original_allele_idx, obs.is_deletion);
                } else {
                    allele_map.insert(obs.original_allele_idx, obs.unified_allele_idx);
                }
            }

            let gt = remap_genotype(first_obs.gt_packed, &allele_map);

            let allele1 = (first_obs.gt_packed & 0xFF) as u8;
            let allele2 = ((first_obs.gt_packed >> 8) & 0xFF) as u8;

            let get_rnc = |allele: u8| -> char {
                if allele == 255 {
                    return '.';
                }
                match lost_allele_info.get(&allele) {
                    Some(&is_deletion) => if is_deletion { '-' } else { 'L' },
                    None => '.',
                }
            };

            let rnc = [get_rnc(allele1), get_rnc(allele2)];

            // Build AD array: AD[0]=ref_ad, AD[unified_allele_idx]=alt_ad
            // IMPORTANT: Aggregate across ALL observations for multi-ALT genotypes
            // Each observation has its own unified_allele_idx and alt_ad
            // This enables proper two-level depth check per C++ GLnexus
            let ad = {
                let mut ad_vec: Option<Vec<u32>> = None;
                for obs in &obs_list {
                    if let Some(ref_ad) = obs.ref_ad {
                        // Initialize with ref_ad if not yet created
                        let vec = ad_vec.get_or_insert_with(|| vec![ref_ad]);
                        // Ensure ref_ad slot exists (use max ref_ad if multiple)
                        if vec[0] < ref_ad {
                            vec[0] = ref_ad;
                        }
                    }
                    if let Some(alt_ad) = obs.alt_ad {
                        // Skip AD for lost alleles: their unified_allele_idx=0 would
                        // overwrite the REF depth (AD[0]) with the lost ALT's depth,
                        // causing the two-level depth check to incorrectly fail.
                        if !obs.lost_allele
                            && let Some(vec) = &mut ad_vec {
                            let unified_idx = obs.unified_allele_idx;
                            // Extend to include this ALT allele's depth
                            while vec.len() <= unified_idx {
                                vec.push(0);
                            }
                            vec[unified_idx] = alt_ad;
                        }
                    }
                }
                ad_vec
            };

            // Build full allele_mapping and pl_full for multiallelic revision.
            // The allele_mapping is a Vec indexed by original allele idx (0..n_alleles),
            // with values: >=0 for unified idx, -1 for lost/unmapped.
            let (full_pl, full_allele_mapping) = {
                let n_alts = first_obs.n_alts as usize;
                let n_alleles = 1 + n_alts;
                if n_alts > 1 {
                    // Build allele_mapping vec: index 0 = REF → 0
                    let mut mapping = vec![-1i32; n_alleles];
                    mapping[0] = 0; // REF always maps
                    for (&orig_idx, &unified_idx) in &allele_map {
                        if (orig_idx as usize) < n_alleles {
                            mapping[orig_idx as usize] = unified_idx as i32;
                        }
                    }
                    // Lost alleles stay at -1 (default)

                    let pl_full_vec = first_obs.pl_full.as_ref().map(|pf| pf.to_vec());

                    (pl_full_vec, Some(mapping))
                } else {
                    (None, None)
                }
            };

            let mut sample_gt = SampleGenotype::with_obs_range(
                sample_name,
                gt,
                first_obs.dp,
                first_obs.gq,
                first_obs.pl.as_deref().map(|p| p.to_vec()),
                ad,
                rnc,
                obs_range,
            );
            sample_gt.pl_full = full_pl;
            sample_gt.allele_mapping = full_allele_mapping;
            let diag_line = want_diag.then(|| build_ad_diag_line(
                site.range.start, site.range.end, &site.ref_allele,
                sample_idx, &sample_gt.gt, sample_gt.ad.as_ref(), &obs_list,
                "single_record", sample_gt.rnc,
            ));
            return Some((site_idx, sample_idx, SampleBuildOutput { record_views, sample_gt, diag_line }));
        }

        // Multiple source records: apply C++ GLnexus half-call logic
        // See genotyper.cc translate_genotypes() lines 376-426
        //
        // CRITICAL: C++ separates 0/0 records from non-0/0 records (lines 378-393).
        // Only non-0/0 records enter the half-call logic. If ALL records are 0/0,
        // the sample gets hom-ref calls (with depth check in genotyper).
        // 0/0 records contribute to ref coverage but don't trigger half-call logic.

        // Separate records into 0/0 and non-0/0 (matching C++ translate_genotypes)
        let mut records_00: Vec<(u64, u64)> = Vec::new();
        let mut records_non00: HashMap<(u64, u64), Vec<&ObservationData>> = HashMap::new();
        let mut first_00_obs: Option<&ObservationData> = None;

        for ((start, end), record_obs) in &records_by_range {
            let gt_packed = record_obs[0].gt_packed;
            if gt_packed == 0 {
                // All alleles are REF (0/0) - this is a "ref-like" variant record
                records_00.push((*start, *end));
                if first_00_obs.is_none() {
                    first_00_obs = Some(record_obs[0]);
                }
            } else {
                records_non00.insert((*start, *end), record_obs.clone());
            }
        }

        // If no non-0/0 records: all records are hom-ref → use single-record path
        // This matches C++ translate_genotypes() lines 410-426 which calls hom-ref
        // based on min_ref_depth when records_non00 is empty.
        if records_non00.is_empty() {
            // Use the first 0/0 record's observations through the single-record path
            // The genotyper will apply depth checks and monoallelic masking as needed
            let first_obs = &obs_list[0];

            // Build allele mapping from all observations (same as single-record path)
            let mut allele_map: HashMap<u8, usize> = HashMap::new();
            allele_map.insert(0, 0);
            let mut lost_allele_info: HashMap<u8, bool> = HashMap::new();

            for obs in &obs_list {
                if obs.lost_allele {
                    lost_allele_info.insert(obs.original_allele_idx, obs.is_deletion);
                } else {
                    allele_map.insert(obs.original_allele_idx, obs.unified_allele_idx);
                }
            }

            let gt = remap_genotype(first_obs.gt_packed, &allele_map);
            let allele1 = (first_obs.gt_packed & 0xFF) as u8;
            let allele2 = ((first_obs.gt_packed >> 8) & 0xFF) as u8;

            let get_rnc = |allele: u8| -> char {
                if allele == 255 { return '.'; }
                match lost_allele_info.get(&allele) {
                    Some(&is_deletion) => if is_deletion { '-' } else { 'L' },
                    None => '.',
                }
            };
            let rnc = [get_rnc(allele1), get_rnc(allele2)];

            // Build AD from all observations (aggregate ref_ad across records)
            let ad = {
                let mut ad_vec: Option<Vec<u32>> = None;
                for obs in &obs_list {
                    if let Some(ref_ad) = obs.ref_ad {
                        let vec = ad_vec.get_or_insert_with(|| vec![ref_ad]);
                        if vec[0] < ref_ad { vec[0] = ref_ad; }
                    }
                    if let Some(alt_ad) = obs.alt_ad
                        && !obs.lost_allele
                        && let Some(vec) = &mut ad_vec {
                        let unified_idx = obs.unified_allele_idx;
                        while vec.len() <= unified_idx { vec.push(0); }
                        vec[unified_idx] = alt_ad;
                    }
                }
                ad_vec
            };

            let sample_gt = SampleGenotype::with_obs_range(
                sample_name,
                gt,
                first_obs.dp,
                first_obs.gq,
                first_obs.pl.as_deref().map(|p| p.to_vec()),
                ad,
                rnc,
                obs_range,
            );
            let diag_line = want_diag.then(|| build_ad_diag_line(
                site.range.start, site.range.end, &site.ref_allele,
                sample_idx, &sample_gt.gt, sample_gt.ad.as_ref(), &obs_list,
                "all_hom_ref", sample_gt.rnc,
            ));
            return Some((site_idx, sample_idx, SampleBuildOutput { record_views, sample_gt, diag_line }));
        }

        // Exactly one non-0/0 record: full diploid call (C++ call_mode=2)
        // This matches C++ translate_genotypes() lines 427-431:
        //   } else if (records_non00.size() == 1) {
        //       record = records_non00[0].get();
        //       call_mode = 2;  // full diploid call
        //   }
        // With call_mode=2, BOTH alleles are mapped through allele_mapping,
        // preserving REF calls (allele_mapping[0]=0). Without this, the
        // half-call logic below only picks up ALT alleles > 0, dropping REF.
        if records_non00.len() == 1 {
            let (_range_key, record_obs) = records_non00.iter().next().unwrap();
            let first_record_obs = record_obs[0];

            // Build allele mapping from this record's observations only
            // (C++ uses per-record allele_mapping from preprocess_record)
            let mut allele_map: HashMap<u8, usize> = HashMap::new();
            allele_map.insert(0, 0); // REF always maps to 0
            let mut lost_allele_info: HashMap<u8, bool> = HashMap::new();

            for obs in record_obs {
                if obs.lost_allele {
                    lost_allele_info.insert(obs.original_allele_idx, obs.is_deletion);
                } else {
                    allele_map.insert(obs.original_allele_idx, obs.unified_allele_idx);
                }
            }

            let gt = remap_genotype(first_record_obs.gt_packed, &allele_map);
            let allele1 = (first_record_obs.gt_packed & 0xFF) as u8;
            let allele2 = ((first_record_obs.gt_packed >> 8) & 0xFF) as u8;

            let get_rnc = |allele: u8| -> char {
                if allele == 255 {
                    return '.';
                }
                match lost_allele_info.get(&allele) {
                    Some(&is_deletion) => if is_deletion { '-' } else { 'L' },
                    None => '.',
                }
            };
            let rnc = [get_rnc(allele1), get_rnc(allele2)];

            // Build AD from this record's observations
            let ad = {
                let mut ad_vec: Option<Vec<u32>> = None;
                for obs in record_obs {
                    if let Some(ref_ad) = obs.ref_ad {
                        let vec = ad_vec.get_or_insert_with(|| vec![ref_ad]);
                        if vec[0] < ref_ad { vec[0] = ref_ad; }
                    }
                    if let Some(alt_ad) = obs.alt_ad
                        && !obs.lost_allele
                        && let Some(vec) = &mut ad_vec {
                        let unified_idx = obs.unified_allele_idx;
                        while vec.len() <= unified_idx { vec.push(0); }
                        vec[unified_idx] = alt_ad;
                    }
                }
                ad_vec
            };

            // Build full allele_mapping and pl_full for multiallelic revision
            let (full_pl, full_allele_mapping) = {
                let n_alts = first_record_obs.n_alts as usize;
                let n_alleles = 1 + n_alts;
                if n_alts > 1 {
                    let mut mapping = vec![-1i32; n_alleles];
                    mapping[0] = 0;
                    for (&orig_idx, &unified_idx) in &allele_map {
                        if (orig_idx as usize) < n_alleles {
                            mapping[orig_idx as usize] = unified_idx as i32;
                        }
                    }
                    let pl_full_vec = first_record_obs.pl_full.as_ref().map(|pf| pf.to_vec());
                    (pl_full_vec, Some(mapping))
                } else {
                    (None, None)
                }
            };

            let mut sample_gt = SampleGenotype::with_obs_range(
                sample_name,
                gt,
                first_record_obs.dp,
                first_record_obs.gq,
                first_record_obs.pl.as_deref().map(|p| p.to_vec()),
                ad,
                rnc,
                obs_range,
            );
            sample_gt.pl_full = full_pl;
            sample_gt.allele_mapping = full_allele_mapping;
            let diag_line = want_diag.then(|| {
                let diag_obs: Vec<ObservationData> =
                    record_obs.iter().map(|o| (**o).clone()).collect();
                build_ad_diag_line(
                    site.range.start, site.range.end, &site.ref_allele,
                    sample_idx, &sample_gt.gt, sample_gt.ad.as_ref(), &diag_obs,
                    "one_non00_diploid", sample_gt.rnc,
                )
            });
            return Some((site_idx, sample_idx, SampleBuildOutput { record_views, sample_gt, diag_line }));
        }

        // From here on: 2+ non-0/0 records → half-call logic
        // (0/0 records separated out, single non-0/0 handled above)
        //
        // Per C++ genotyper.cc translate_genotypes():
        // 1. Check intersection of non-0/0 record ranges (UnphasedVariants if empty)
        // 2. For each non-0/0 record, check if it's a "usable half-call":
        //    - Exactly ONE ALT allele is mappable to the unified site
        // 3. If ANY record has BOTH alleles > 0 (multi-ALT call): OverlappingVariants
        // 4. Sort usable half-calls by quality (GQ as proxy for QUAL)
        // 5. Create call based on usable count

        // Step 1: Check intersection of non-0/0 record ranges
        let mut intersection_start = combined_start;
        let mut intersection_end = combined_end;
        for (start, end) in records_non00.keys() {
            intersection_start = intersection_start.max(*start);
            intersection_end = intersection_end.min(*end);
        }
        let has_intersection = intersection_start < intersection_end;

        if !has_intersection {
            // Records don't overlap: UnphasedVariants for both alleles
            let first_obs = &obs_list[0];
            let sample_gt = SampleGenotype::with_obs_range(
                sample_name,
                [None, None],  // ./. genotype
                first_obs.dp,
                first_obs.gq,
                first_obs.pl.as_deref().map(|p| p.to_vec()),
                first_obs.ref_ad.map(|ref_ad| vec![ref_ad]),
                ['U', 'U'],  // UnphasedVariants
                obs_range,
            );
            let diag_line = want_diag.then(|| build_ad_diag_line(
                site.range.start, site.range.end, &site.ref_allele,
                sample_idx, &sample_gt.gt, sample_gt.ad.as_ref(), &obs_list,
                "unphased", sample_gt.rnc,
            ));
            return Some((site_idx, sample_idx, SampleBuildOutput { record_views, sample_gt, diag_line }));
        }

        // Step 2-3: Collect usable half-calls and check for multi-ALT records
        // A record is "usable" if exactly ONE of its GT alleles (>0) maps to a unified ALT
        struct HalfCallCandidate {
            unified_allele: usize,  // The unified allele index that's callable
            gq: u32,                // Quality for sorting
            dp: Option<u32>,
            pl: Option<Vec<i32>>,
            ref_ad: Option<u32>,
            alt_ad: Option<u32>,
        }

        let mut usable_half_calls: Vec<HalfCallCandidate> = Vec::new();
        let mut has_multi_alt_record = false;

        // Track * record status for OverlappingVariants detection
        // Per C++ GLnexus: het * records (0/*) only count if GQ >= threshold
        // Hom * records (*/*) always count
        let mut has_star_record = false;
        let mut has_confident_non_star = false;

        for record_obs in records_non00.values() {
            // Get the genotype from this record (all obs in same record have same gt_packed)
            let gt_packed = record_obs[0].gt_packed;
            let al0 = (gt_packed & 0xFF) as u8;
            let al1 = ((gt_packed >> 8) & 0xFF) as u8;
            let record_gq = record_obs[0].gq.unwrap_or(0);

            // Check if this record calls * (spanning deletion)
            let record_calls_star = record_obs.iter().any(|obs| obs.calls_star);

            // Check if this is het * (0/*) or hom * (*/*)
            // For het *, only count if GQ >= threshold
            // For hom *, always count
            if record_calls_star {
                let is_het_star = al0 == 0 || al1 == 0;  // One allele is REF
                if is_het_star {
                    // Het * only counts if GQ >= threshold
                    if record_gq >= STAR_RECORD_GQ_THRESHOLD {
                        has_star_record = true;
                    }
                    // Low-GQ het * records are skipped for overlap detection
                } else {
                    // Hom * always counts
                    has_star_record = true;
                }
            } else {
                // Non-* record: check if it's confident
                if record_gq >= STAR_RECORD_GQ_THRESHOLD {
                    has_confident_non_star = true;
                }
            }

            // Build allele mapping for this record
            let mut record_allele_map: HashMap<u8, usize> = HashMap::new();
            record_allele_map.insert(0, 0);
            for obs in record_obs.iter() {
                if !obs.lost_allele {
                    record_allele_map.insert(obs.original_allele_idx, obs.unified_allele_idx);
                }
            }

            // Check if this is a multi-ALT call (both alleles > 0)
            // Per C++ genotyper.cc:474-478: if al0 > 0 && al1 > 0, clear all half-calls
            let al0_is_alt = al0 != 255 && al0 > 0;
            let al1_is_alt = al1 != 255 && al1 > 0;

            if al0_is_alt && al1_is_alt {
                has_multi_alt_record = true;
                break;  // Multi-ALT record kills all half-calls
            }

            // Skip low-GQ het * records for half-call counting (per C++ GLnexus)
            if record_calls_star && (al0 == 0 || al1 == 0) && record_gq < STAR_RECORD_GQ_THRESHOLD {
                continue;  // Low-confidence het * - skip for half-call counting
            }

            // Check if this record produces a usable half-call
            // A record is usable if exactly ONE ALT allele (>0) maps to a unified ALT
            let al0_mapped = al0 != 255 && al0 > 0 && record_allele_map.contains_key(&al0);
            let al1_mapped = al1 != 255 && al1 > 0 && record_allele_map.contains_key(&al1);

            if al0_mapped && !al1_mapped {
                // Left allele is usable
                usable_half_calls.push(HalfCallCandidate {
                    unified_allele: *record_allele_map.get(&al0).unwrap(),
                    gq: record_gq,
                    dp: record_obs[0].dp,
                    pl: record_obs[0].pl.as_deref().map(|p| p.to_vec()),
                    ref_ad: record_obs[0].ref_ad,
                    alt_ad: record_obs[0].alt_ad,
                });
            } else if al1_mapped && !al0_mapped {
                // Right allele is usable
                usable_half_calls.push(HalfCallCandidate {
                    unified_allele: *record_allele_map.get(&al1).unwrap(),
                    gq: record_gq,
                    dp: record_obs[0].dp,
                    pl: record_obs[0].pl.as_deref().map(|p| p.to_vec()),
                    ref_ad: record_obs[0].ref_ad,
                    alt_ad: record_obs[0].alt_ad,
                });
            }
            // If both mapped or neither mapped: not a usable half-call
        }

        // If any multi-ALT record was found, clear all half-calls (C++ behavior)
        if has_multi_alt_record {
            usable_half_calls.clear();
        }

        // Additional OverlappingVariants trigger:
        // If confident non-* variant overlaps with * record, trigger OverlappingVariants
        // This prevents the non-* variant from being called when there's a spanning deletion
        if has_confident_non_star && has_star_record && !usable_half_calls.is_empty() {
            // Clear all half-calls except the first one to produce ./X with RNC=O
            usable_half_calls.truncate(1);
        }

        // Step 4: Sort by quality (descending)
        usable_half_calls.sort_by_key(|call| std::cmp::Reverse(call.gq));

        // Step 5: Create call based on usable count
        let first_obs = &obs_list[0];

        // Helper to build AD array from ref_ad and alt_ad at unified_allele index
        let build_ad = |ref_ad: Option<u32>, alt_ad: Option<u32>, unified_idx: usize| -> Option<Vec<u32>> {
            match (ref_ad, alt_ad) {
                (Some(r), Some(a)) => {
                    let mut ad = vec![r];
                    while ad.len() <= unified_idx {
                        ad.push(0);
                    }
                    ad[unified_idx] = a;
                    Some(ad)
                }
                (Some(r), None) => Some(vec![r]),
                _ => None,
            }
        };

        let (gt, rnc, dp, gq, pl, ad) = match usable_half_calls.len() {
            0 => {
                // No usable half-calls: OverlappingVariants for both
                (
                    [None, None],
                    ['O', 'O'],
                    first_obs.dp,
                    first_obs.gq,
                    first_obs.pl.as_deref().map(|p| p.to_vec()),
                    first_obs.ref_ad.map(|r| vec![r]),
                )
            }
            1 => {
                // One usable: half-call (./allele) with OverlappingVariants for first
                let hc = &usable_half_calls[0];
                (
                    [None, Some(hc.unified_allele)],
                    ['O', '.'],
                    hc.dp,
                    Some(hc.gq),
                    hc.pl.clone(),
                    build_ad(hc.ref_ad, hc.alt_ad, hc.unified_allele),
                )
            }
            _ => {
                // 2+ usable: create het from top 2 (per top_two_half_calls=true default)
                let hc1 = &usable_half_calls[0];
                let hc2 = &usable_half_calls[1];
                // Build AD array including both alleles' depths
                let ad = match (hc1.ref_ad, hc1.alt_ad, hc2.alt_ad) {
                    (Some(r), Some(a1), Some(a2)) => {
                        let max_idx = hc1.unified_allele.max(hc2.unified_allele);
                        let mut ad = vec![r];
                        while ad.len() <= max_idx {
                            ad.push(0);
                        }
                        ad[hc1.unified_allele] = a1;
                        ad[hc2.unified_allele] = a2;
                        Some(ad)
                    }
                    (Some(r), _, _) => Some(vec![r]),
                    _ => None,
                };
                (
                    [Some(hc1.unified_allele), Some(hc2.unified_allele)],
                    ['.', '.'],
                    hc1.dp,  // Use first record's DP
                    Some(hc1.gq.min(hc2.gq)),  // Min GQ of the two
                    None,  // PL is censored for half-calls
                    ad,
                )
            }
        };

        let sample_gt = SampleGenotype::with_obs_range(
            sample_name,
            gt,
            dp,
            gq,
            pl,
            ad,
            rnc,
            obs_range,
        );
        let diag_line = want_diag.then(|| build_ad_diag_line(
            site.range.start, site.range.end, &site.ref_allele,
            sample_idx, &sample_gt.gt, sample_gt.ad.as_ref(), &obs_list,
            "halfcall", sample_gt.rnc,
        ));
        Some((site_idx, sample_idx, SampleBuildOutput { record_views, sample_gt, diag_line }))
                })
                .collect()
        };
        // Serial merge of this chunk — the only step that mutates `sites`.
        for (site_idx, sample_idx, out) in chunk_built {
            sites[site_idx].record_views.push((sample_idx, out.record_views));
            if let (Some(w), Some(line)) = (ad_diag_writer.as_mut(), out.diag_line.as_ref()) {
                writeln!(w, "{}", line).context("writing ad-diag line")?;
            }
            record_sample_genotype(
                &mut an_per_site,
                &mut sample_count_per_site,
                site_idx,
                &mut sites[site_idx].sample_genotypes,
                out.sample_gt,
                build_sample_genotypes,
            );
            genotypes_emitted += 1;
        }
    }

    if let Some(mut w) = ad_diag_writer {
        w.flush().context("flushing ad-diag writer")?;
    }

    debug!(
        "Loaded {} observations, emitted {} genotypes \
         (read(parallel,{} files) {:.2}s | build(parallel)+merge {:.2}s)",
        total_obs, genotypes_emitted,
        files.len(), read_elapsed.as_secs_f64(), build_start.elapsed().as_secs_f64(),
    );

    Ok((genotypes_emitted, an_per_site, sample_count_per_site))
}

/// Record a per-(site, sample) genotype's contribution to the site's AN
/// (called-allele count) and sample count, storing the full `SampleGenotype` only when
/// `build_sample_genotypes` is set. Accumulating at every push point keeps the per-site
/// totals byte-equal to `site.an()` / `site.sample_count()` regardless of whether the
/// heavy `SampleGenotype` is materialized (the streaming path skips it).
fn record_sample_genotype(
    an_per_site: &mut [u32],
    sample_count_per_site: &mut [u32],
    site_idx: usize,
    sample_genotypes: &mut Vec<SampleGenotype>,
    sample_gt: SampleGenotype,
    build_sample_genotypes: bool,
) {
    an_per_site[site_idx] += sample_gt.gt.iter().filter(|a| a.is_some()).count() as u32;
    sample_count_per_site[site_idx] += 1;
    if build_sample_genotypes {
        sample_genotypes.push(sample_gt);
    }
}

/// Site interval for range-based lookups.
#[derive(Clone)]
struct SiteInterval {
    chrom_id: u32,
    start: u64,
    end: u64,
    site_idx: usize,
}

/// Build a sorted interval index for efficient range queries.
/// Result of building the site interval index.
pub(crate) struct SiteIntervalIndex {
    intervals: Vec<SiteInterval>,
    max_site_length: u64,
}

pub(crate) fn build_site_interval_index(sites: &[UnifiedSite]) -> SiteIntervalIndex {
    let mut intervals: Vec<SiteInterval> = sites
        .iter()
        .enumerate()
        .map(|(idx, site)| SiteInterval {
            chrom_id: site.range.chrom_id,
            start: site.range.start,
            end: site.range.end,
            site_idx: idx,
        })
        .collect();

    // Compute max site length for binary search offset
    // This ensures we find sites that start before the observation but extend to contain it
    let max_site_length = intervals
        .iter()
        .map(|iv| iv.end - iv.start)
        .max()
        .unwrap_or(100);

    // Sort by (chrom_id, start) for binary search
    intervals.sort_by(|a, b| {
        a.chrom_id
            .cmp(&b.chrom_id)
            .then(a.start.cmp(&b.start))
    });

    SiteIntervalIndex {
        intervals,
        max_site_length,
    }
}

/// Find sites that overlap with a given range using binary search, appending them to `out`
/// (cleared first).
///
/// Takes a caller-owned buffer because both callers run once per observation ROW — the Phase-P
/// partition loop over every observation file, and the loader's per-row site assignment — so
/// returning a fresh `Vec` allocated and freed a few million times per run. Both already kept a
/// scratch buffer for exactly this reason and then handed the saving straight back by
/// `extend`-ing a freshly allocated inner `Vec` into it.
pub(crate) fn find_overlapping_sites_into(
    index: &SiteIntervalIndex,
    chrom_id: u32,
    obs_start: u64,
    obs_end: u64,
    out: &mut Vec<usize>,
) {
    out.clear();
    let intervals = &index.intervals;
    if intervals.is_empty() {
        return;
    }

    // Binary search for the first interval that might overlap
    // We want intervals where: interval.start < obs_end AND interval.end > obs_start
    // Use max_site_length as the lookback distance to catch sites that start before
    // the observation but extend to contain it (e.g., a 170bp indel site with an
    // observation at position +102 inside it)
    let search_start = intervals.partition_point(|iv| {
        (iv.chrom_id, iv.start) < (chrom_id, obs_start.saturating_sub(index.max_site_length))
    });

    // Scan forward from search_start to find all overlapping intervals
    for iv in intervals[search_start..].iter() {
        // Stop if we've passed this chromosome
        if iv.chrom_id > chrom_id {
            break;
        }
        // Stop if interval starts after observation ends
        if iv.chrom_id == chrom_id && iv.start >= obs_end {
            break;
        }
        // Check for overlap: interval.start < obs_end AND interval.end > obs_start
        if iv.chrom_id == chrom_id && iv.start < obs_end && iv.end > obs_start {
            out.push(iv.site_idx);
        }
    }
}


/// Other sites a spanning (`ref_len > 1`) observation must mark as deletion-spanned:
/// every site it overlaps except those it was directly matched to. The deletion's own
/// site is in `matched_site_indices` (so it is excluded); co-located sites at the same
/// start that the deletion does NOT match still need the marker, because C++
/// `prepare_dataset_records` keeps the spanning record for any site whose position it
/// overlaps. Marker targeting is therefore position-independent — the previous
/// `other_site_start == pos` skip wrongly dropped co-located unmatched sites (M2).
fn spanning_marker_targets(all_overlapping: Vec<usize>, matched_site_indices: &[usize]) -> Vec<usize> {
    all_overlapping
        .into_iter()
        .filter(|idx| !matched_site_indices.contains(idx))
        .collect()
}

/// Whether an observation should propagate a spanning-deletion marker to the OTHER
/// sites it overlaps. True for a multi-base deletion record (`ref_len > 1`) and for the
/// symbolic `*` spanning-deletion marker (`calls_star`, which is `ref_len == 1`). Both
/// are spanning deletions that C++ `prepare_dataset_records` keeps in `record_rngs` for
/// every overlapped site (genotyper.cc:286); the `*` was previously dropped because the
/// gate only checked `ref_len > 1`.
fn obs_spans_as_deletion(ref_len: usize, calls_star: bool) -> bool {
    ref_len > 1 || calls_star
}

/// Record a lost-allele observation at EVERY overlapping site (not just the first).
/// A non-matching obs is a lost allele at every unified site its range overlaps, so it
/// must be present at each -- mirroring C++ `prepare_dataset_records`, which keeps any
/// record overlapping the site (genotyper.cc:286), and the matched path (`:1294`), which
/// already records at all matching sites. Pushes one clone of `lost_obs` per site and
/// returns the count. (The old fallback recorded at `site_indices[0]` only, so a small
/// site nested inside a larger overlapping site's range never got the obs -> coverage 0/0.)
/// `site_indices` is the obs's deduplicated overlapping-site set (`:1169-1180`).
fn record_lost_obs_at_all_sites(
    observations: &mut HashMap<(usize, u32), Vec<ObservationData>>,
    sample_idx: u32,
    site_indices: &[usize],
    lost_obs: &ObservationData,
) -> usize {
    for &site_idx in site_indices {
        observations
            .entry((site_idx, sample_idx))
            .or_default()
            .push(lost_obs.clone());
    }
    site_indices.len()
}

/// Match an observation's ALT allele to a unified site's ALT alleles.
///
/// Handles two cases:
/// 1. Exact position match: observation and site have same start position
/// 2. Offset match: observation is at a different position (minimized indel)
///
/// Returns `None` if the observation's exact (range, dna) form is not a recorded
/// unification key (C++ leaves `allele_mapping[i]` at -1, genotyper.cc:69).
///
/// `Some(0)` is a match on the site REF, which is distinct from a loss: C++'s
/// `allele_mapping[i] == 0` is legal because `fill_implicit_unification` registers REF
/// keys at index 0. Encoding both as `0` would silently read a REF match as lost.
/// `Some(n >= 1)` is a 1-based index into `site.alt_alleles`.
// exact-only matching: the early lost-return shadows Case 1/2 (kept for recoverability), which
// is also why site_start/site_ref/site_alts read as unused — only the dead branches consume them.
#[allow(unreachable_code, unused_variables)]
fn match_observation_to_site(
    obs_pos: u64,
    obs_ref_len: usize,
    obs_alt: &[u8],
    site_start: u64,
    site_ref: &[u8],
    site_alts: &[Vec<u8>],
    unification: &UnificationMap,
) -> Option<u32> {
    // Map-first: C++-faithful raw-allele lookup (genotyper.cc:69). The unification map
    // carries every original allele form, so a multi-allelic obs whose REF was padded by
    // a sibling ALT (AT→GT) hits the minimized site ALT (A→G) instead of being lost.
    // (pos,end) key is Copy -> no allocation on the per-observation hot path.
    let obs_end = obs_pos + obs_ref_len as u64;
    if let Some(forms) = unification.get(&(obs_pos, obs_end))
        && let Some((_, unified_idx)) = forms.iter().find(|(alt, _)| alt.as_slice() == obs_alt) {
        return Some(*unified_idx);
    }

    // EXACT-ONLY allele matching == C++ `allele_mapping` (genotyper.cc:69): a record allele
    // whose exact (range, dna) form is not a recorded unification key is LOST. This drops the
    // Case-1 padding + Case-2 offset reconstruction below (kept, unreachable, for recoverability).
    // ADOPTED (5k GT floor 0/63.62M, 25k 96 <= 113 baseline). TRADEOFF: the offset/padding
    // fallbacks were also recovering allele equivalences C++ drops, so exact-only OVER-drops the
    // AD/PL FORMAT fields (25k: ~7,556 PL + ~2,337 AD CLI_ONLY -- Rust now omits values the CLI
    // emits) in exchange for the GT improvement. See the 2026-07-14 strict-matcher analysis.
    return None;

    // Case 1: Exact position match - use padding logic
    // CRITICAL: C++ allele matching uses allele(rng, al) where rng is the RECORD's
    // range. The allele comparison includes both range AND DNA sequence:
    //   bool operator==(const allele& rhs) { return pos == rhs.pos && dna == rhs.dna; }
    // So a record with CTTTTT->C at range [258577,258583) does NOT match
    // unification entry allele(range(258577,258580), "C") for site CTT->C
    // because 258583 != 258580. When obs_ref_len > site_ref_len, the record
    // covers a larger range = different variant at the same position.
    if obs_pos == site_start {
        if obs_ref_len <= site_ref.len() {
            let padded_alt = pad_alt_for_lookup(obs_alt, obs_ref_len, site_ref);

            if let Some(idx) = site_alts.iter().position(|a| a.as_slice() == padded_alt.as_slice()) {
                return Some(idx as u32 + 1);
            }
        }
        // obs_ref_len > site_ref_len: different variant (larger range), or
        // ALT not found even with padding - lost allele
        return None;
    }

    // Case 2: Offset match - observation at different position than site
    // This happens when an indel was minimized to a different position
    //
    // Example:
    //   Observation: pos=101, ref_len=2 (TG), alt=T (deletion)
    //   Site: pos=100, ref=ATG, alt=A (same deletion, left-aligned)
    //
    // To match, we need to:
    // 1. Compute the position offset
    // 2. Check if observation's change is equivalent to site's ALT

    let obs_end = obs_pos + obs_ref_len as u64;
    let site_end = site_start + site_ref.len() as u64;

    // Observation must be within or overlapping the site range
    if obs_end <= site_start || obs_pos >= site_end {
        return None; // No overlap
    }

    // An observation anchored BEFORE the site is a different (neighboring/spanning) variant,
    // not one of this site's unified alleles: a normalized indel that IS the same variant as
    // a site ALT shares the same left-aligned position (obs_pos >= site_start). C++'s
    // range-aware allele equality (allele(record_rng, dna)) rejects before-site records; the
    // old offset=0 fallback falsely reconstructed a match -> phantom monoallelic carriers.
    if obs_pos < site_start {
        return None; // lost
    }
    // How many bases into the site's REF does the observation start.
    let offset = (obs_pos - site_start) as usize;

    // For each site ALT, check if the observation could minimize to it
    for (alt_idx, site_alt) in site_alts.iter().enumerate() {
        // Try to match by reconstructing what the observation would look like
        // if it were part of this unified allele
        //
        // The key insight: if we apply the observation's edit (ref→alt) to the
        // site's REF at the correct offset, we should get the site's ALT

        // Build what the site would look like with the observation's edit:
        // site_ref[0..offset] + obs_alt + site_ref[offset + obs_ref_len..]
        if offset + obs_ref_len <= site_ref.len() {
            let mut reconstructed = Vec::with_capacity(site_ref.len() - obs_ref_len + obs_alt.len());
            reconstructed.extend_from_slice(&site_ref[..offset]);
            reconstructed.extend_from_slice(obs_alt);
            if offset + obs_ref_len < site_ref.len() {
                reconstructed.extend_from_slice(&site_ref[offset + obs_ref_len..]);
            }

            if reconstructed == *site_alt {
                return Some(alt_idx as u32 + 1);
            }
        }
    }

    // No match found - mark as lost allele
    None
}

/// Collect observations from a batch into the observations map.
///
/// Uses two-stage lookup:
/// 1. Try exact position match first (most common case)
/// 2. Fall back to range overlap for minimized indels
fn collect_observations_batch(
    batch: &RecordBatch,
    site_lookup: &HashMap<(u32, u64), Vec<usize>>,
    site_intervals: &SiteIntervalIndex,
    sites: &[UnifiedSite],
    observations: &mut HashMap<(usize, u32), Vec<ObservationData>>,
) -> Result<u64> {
    // Schema: chrom_id, pos, alt_allele, ref_len, sample_idx, gt_packed, original_allele_idx, dp, gq, ...
    let chrom_id_arr = batch.column(0).as_primitive::<arrow::datatypes::UInt32Type>();
    let pos_arr = batch.column(1).as_primitive::<arrow::datatypes::UInt64Type>();
    let alt_allele_arr = batch.column(2).as_binary::<i32>();
    let ref_len_arr = batch.column(3).as_primitive::<arrow::datatypes::UInt32Type>();
    let sample_idx_arr = batch.column(4).as_primitive::<arrow::datatypes::UInt32Type>();
    let gt_packed_arr = batch.column(5).as_primitive::<arrow::datatypes::UInt16Type>();
    let original_allele_idx_arr = batch.column(6).as_primitive::<arrow::datatypes::UInt8Type>();
    let dp_arr = batch.column(7).as_primitive::<arrow::datatypes::UInt16Type>();
    let gq_arr = batch.column(8).as_primitive::<arrow::datatypes::UInt8Type>();
    // Columns 9-20: aq, zygosity, ref_ad, alt_ad, is_deletion, pl_hom_ref, pl_het, pl_hom_alt, calls_star, n_alts, pl_full, sb
    let ref_ad_arr = batch.column(11).as_primitive::<arrow::datatypes::UInt16Type>();
    let alt_ad_arr = batch.column(12).as_primitive::<arrow::datatypes::UInt16Type>();
    let is_deletion_arr = batch.column(13).as_boolean();
    let pl_hom_ref_arr = batch.column(14).as_primitive::<arrow::datatypes::Int32Type>();
    let pl_het_arr = batch.column(15).as_primitive::<arrow::datatypes::Int32Type>();
    let pl_hom_alt_arr = batch.column(16).as_primitive::<arrow::datatypes::Int32Type>();
    let calls_star_arr = batch.column(17).as_boolean();
    let n_alts_arr = batch.column(18).as_primitive::<arrow::datatypes::UInt8Type>();
    // Column 19 is pl_full (List<Int32>) - read when needed for multi-allelic revision
    let pl_full_arr = batch.column(19).as_list::<i32>();
    // Column 20 is sb (FixedSizeList<Int32, 4>) - record-scalar, whole-field null when absent
    let sb_arr = batch.column(20).as_fixed_size_list();
    // By name: observation files from a build before the column existed must fail clearly
    // (`--db-mode reuse`, `--shard-id`), not index past the end.
    let qual_arr = batch
        .column_by_name("qual")
        .context("observations have no qual column: rerun discovery with this build")?
        .as_primitive::<arrow::datatypes::Float32Type>();

    let mut collected = 0u64;

    // Reused across rows so the per-row overlap query allocates once, not per row.
    // Filled fresh each iteration at the `find_overlapping_sites_into` call below; its
    // contents are valid only within the current iteration.
    let mut overlapping: Vec<usize> = Vec::new();

    for i in 0..batch.num_rows() {
        let chrom_id = chrom_id_arr.value(i);
        let pos = pos_arr.value(i);
        let alt_allele = alt_allele_arr.value(i);
        let ref_len = ref_len_arr.value(i) as usize;
        let sample_idx = sample_idx_arr.value(i);

        // Get ALL sites that contain this observation:
        // 1. Sites at the exact position (for direct matches)
        // 2. Larger sites that overlap/contain the observation range
        //
        // This is critical for matching observations to unified sites that span
        // a larger region. For example, an observation at pos 258577 (ref_len=1)
        // must match both:
        //   - Sites at pos 258577 (exact match)
        //   - The 24bp site at [258573, 258597) that contains it
        let obs_end = pos + ref_len as u64;
        let mut site_indices: Vec<usize> = site_lookup
            .get(&(chrom_id, pos))
            .cloned()
            .unwrap_or_default();

        // Also include any larger sites that overlap/contain this observation.
        // Reuse the row-scratch `overlapping`: identical to the spanning branch's
        // query below (same site_intervals/chrom_id/pos/obs_end), so we compute it
        // once and iterate it by reference here to keep it alive for that reuse.
        find_overlapping_sites_into(site_intervals, chrom_id, pos, obs_end, &mut overlapping);
        for &idx in &overlapping {
            if !site_indices.contains(&idx) {
                site_indices.push(idx);
            }
        }

        if site_indices.is_empty() {
            continue; // No site found
        }

        // Extract observation data once (outside the site loop)
        let original_allele_idx = original_allele_idx_arr.value(i);
        let gt_packed = gt_packed_arr.value(i);

        let dp = if dp_arr.is_null(i) {
            None
        } else {
            Some(dp_arr.value(i) as u32)
        };

        let gq = if gq_arr.is_null(i) {
            None
        } else {
            Some(gq_arr.value(i) as u32)
        };

        // Build the shared PL once per source row; the per-overlapping-site obs clones
        // below are Arc refcount bumps, not deep copies.
        let pl: Option<Arc<[i32]>> = if pl_hom_ref_arr.is_null(i) {
            None
        } else {
            Some(Arc::from([
                pl_hom_ref_arr.value(i),
                pl_het_arr.value(i),
                pl_hom_alt_arr.value(i),
            ]))
        };

        // Read ref_ad (AD[0]) and alt_ad (AD[allele]) for two-level depth check
        let ref_ad = if ref_ad_arr.is_null(i) {
            None
        } else {
            Some(ref_ad_arr.value(i) as u32)
        };

        let alt_ad = if alt_ad_arr.is_null(i) {
            None
        } else {
            Some(alt_ad_arr.value(i) as u32)
        };

        // Read is_deletion flag for LostDeletion vs LostAllele RNC distinction
        let is_deletion = is_deletion_arr.value(i);

        // Read calls_star flag for OverlappingVariants detection
        let calls_star = calls_star_arr.value(i);

        // Read n_alts and pl_full for multi-allelic genotype revision
        let n_alts = n_alts_arr.value(i);
        let pl_full: Option<Arc<[i32]>> = if pl_full_arr.is_null(i) {
            None
        } else {
            let list = pl_full_arr.value(i);
            let values = list.as_primitive::<arrow::datatypes::Int32Type>();
            Some(Arc::from(values.values().as_ref()))
        };

        // Read sb (record-scalar 4-tuple, whole-field null when the source record had no SB).
        let sb: Option<[i32; 4]> = if sb_arr.is_null(i) {
            None
        } else {
            let components = sb_arr.value(i);
            let components = components.as_primitive::<arrow::datatypes::Int32Type>();
            Some([
                components.value(0),
                components.value(1),
                components.value(2),
                components.value(3),
            ])
        };

        let qual = (!qual_arr.is_null(i)).then(|| qual_arr.value(i));

        // Try to match observation to ALL overlapping sites where the ALT matches.
        // This is critical because an observation can represent the same edit in multiple
        // sites. For example, a deletion at pos 258577 might match:
        //   - A site at [258577, 258580) with the exact ALT
        //   - The larger site at [258573, 258597) where the same deletion is an offset ALT
        //
        // C++ GLnexus processes each site independently and includes all overlapping records,
        // so we must also add the observation to all matching sites.
        let mut matched_any = false;
        let mut matched_site_indices: Vec<usize> = Vec::new();

        for site_idx in &site_indices {
            let site = &sites[*site_idx];

            // Try to match the observation's ALT to the unified site's ALTs
            let matched = match_observation_to_site(
                pos,
                ref_len,
                alt_allele,
                site.range.start,
                &site.ref_allele,
                &site.alt_alleles,
                &site.unification,
            );
            let lost_allele = matched.is_none();
            let unified_allele_idx = matched.unwrap_or(0) as usize;

            if !lost_allele {
                // Found a match - add observation to this site
                let obs_data = ObservationData {
                    original_allele_idx,
                    unified_allele_idx,
                    gt_packed,
                    dp,
                    gq,
                    pl: pl.clone(),
                    ref_ad,
                    alt_ad,
                    lost_allele: false,
                    is_deletion,
                    obs_start: pos,
                    obs_end: pos + ref_len as u64,
                    calls_star,
                    n_alts,
                    pl_full: pl_full.clone(),
                    sb,
                    qual,
                };

                observations
                    .entry((*site_idx, sample_idx))
                    .or_default()
                    .push(obs_data);

                collected += 1;
                matched_any = true;
                matched_site_indices.push(*site_idx);
                // Don't break - continue to try other sites
            }
            // lost_allele=true: continue to try next overlapping site
        }

        // The obs is a lost allele at EVERY overlapping site it did NOT match (C++
        // prepare_dataset_records keeps any record overlapping the site, genotyper.cc:286).
        // Record it at each such site, not just where nothing matched -- a sample whose
        // variant allele is PRUNED at a co-located site (so it matches a SIBLING site at the
        // same start but not THIS one) would otherwise fall to the coverage hom-ref 0/0
        // ref-fill instead of being marked lost (the L.->.. lost-half-call family). When
        // nothing matched, `unmatched == site_indices`, so this subsumes the old
        // `!matched_any` fallback exactly. Mirrors the matched path (:1379), which records at
        // every matching site, and the `:1442` handoff: adding the recorded sites to
        // matched_site_indices keeps the spanning-marker block below from double-recording.
        //
        // Deletions are owned by the spanning-marker block (`obs_spans_as_deletion`): for a
        // spanning obs we leave the old all-sites fallback (fires only when nothing matched)
        // so a matched deletion gets exactly the spanning markers, never a duplicate here.
        let lost_obs = ObservationData {
            original_allele_idx,
            unified_allele_idx: 0,
            gt_packed,
            dp,
            gq,
            pl: pl.clone(),
            ref_ad,
            alt_ad,
            lost_allele: true,
            is_deletion, // Use stored is_deletion flag for LostDeletion vs LostAllele RNC
            obs_start: pos,
            obs_end: pos + ref_len as u64,
            calls_star,
            n_alts,
            pl_full: pl_full.clone(),
            sb,
            qual,
        };

        if obs_spans_as_deletion(ref_len, calls_star) {
            // Spanning obs: keep the original behavior. Record at all overlapping sites only
            // when nothing matched (the spanning-marker block handles co-located unmatched
            // sites for the matched case).
            if !matched_any {
                collected += record_lost_obs_at_all_sites(
                    observations,
                    sample_idx,
                    &site_indices,
                    &lost_obs,
                ) as u64;
                matched_site_indices.extend_from_slice(&site_indices);
            }
        } else {
            // Non-spanning obs: record a lost obs at every overlapping site it did not match,
            // including co-located sibling sites where its allele was pruned.
            let unmatched: Vec<usize> = site_indices
                .iter()
                .copied()
                .filter(|idx| !matched_site_indices.contains(idx))
                .collect();
            collected +=
                record_lost_obs_at_all_sites(observations, sample_idx, &unmatched, &lost_obs)
                    as u64;
            matched_site_indices.extend_from_slice(&unmatched);
        }

        // CRITICAL: For deletions that span multiple sites, add spanning markers to OTHER overlapping sites
        // This prevents those sites from incorrectly calling HOM_REF based on coverage.
        // Example: deletion at [71318, 71356) matches site 326, but also overlaps sites 327-329.
        // The symbolic `*` marker (ref_len==1) is a spanning deletion too — C++ keeps any record
        // overlapping site.pos (record_rngs, genotyper.cc:286), so it must mark overlapped sites
        // as well, otherwise they over-resolve to 0/0 instead of ./ref.
        if obs_spans_as_deletion(ref_len, calls_star) {
            // Mark every OTHER site this deletion overlaps. It is genotyped at its own
            // matched site(s) (excluded via `matched_site_indices`); co-located sites at
            // the same start that it does NOT match still need the marker, matching C++
            // `prepare_dataset_records` (keep the spanning record for any overlapped
            // site). The old `other_site_start == pos` skip dropped those -> MM (M2).
            // Reuses the row-scratch `overlapping` computed above: same
            // (site_intervals, chrom_id, pos, obs_end) args, so it is element-identical
            // to the recompute it replaces. `take()` hands it to spanning_marker_targets
            // by value and leaves an empty scratch for the next iteration.
            for other_site_idx in
                spanning_marker_targets(std::mem::take(&mut overlapping), &matched_site_indices)
            {
                // Tell the genotyper this sample has a deletion spanning this site.
                let spanning_marker = ObservationData {
                    original_allele_idx,
                    unified_allele_idx: 0,
                    gt_packed,
                    dp,
                    gq,
                    pl: pl.clone(),
                    ref_ad,
                    alt_ad,
                    lost_allele: true,
                    is_deletion, // Use stored is_deletion flag for LostDeletion vs LostAllele RNC
                    obs_start: pos,
                    obs_end: pos + ref_len as u64,
                    calls_star,
                    n_alts,
                    pl_full: pl_full.clone(),
                    sb,
                    qual,
                };

                observations
                    .entry((other_site_idx, sample_idx))
                    .or_default()
                    .push(spanning_marker);

                collected += 1;
            }
        }
    }

    Ok(collected)
}

/// Build one `RecordView` per source record group for a single (site, sample).
///
/// This is the live bundling step feeding the Stage-3 port-parity genotyper:
/// it packages each source gVCF record's observations into the shape the pure
/// `core::translate_genotypes` consumes, faithful to the current loader's
/// per-record assembly. It makes no genotype decision itself — it is called per
/// observed (site, sample) at `:309`, and its output (`site.record_views`) is the
/// sole observation input the genotyper feeds to `translate_genotypes` /
/// `translate_monoallelic` (`columnar_genotyper.rs:597`).
///
/// The per-record assembly mirrors the existing loader paths:
/// - `allele_map` / is_deletion follow the per-record `record_allele_map`
///   (`:706-713`) and the `full_allele_mapping` vec (`:344-367`): index 0 = REF→0,
///   each non-lost obs maps `original_allele_idx -> unified_allele_idx`, lost/unmapped
///   stay `-1`.
/// - `pl_full` copies the source `Option<Arc<[i32]>>` to `Vec<i32>` verbatim
///   (`:359-361`); absent -> empty.
/// - `ad` aggregates `ref_ad` (max across obs, as `:318-320`) and per-record-alt
///   `alt_ad` in the record's own allele order.
///
/// All obs in one group share a source record, so the record-scalar fields
/// (`gt_packed`, `dp`, `gq`, `n_alts`, `pl_full`, range) are read from the first obs.
fn build_record_views(
    records_by_range: &HashMap<(u64, u64), Vec<&ObservationData>>,
) -> Vec<RecordView> {
    let mut views = Vec::with_capacity(records_by_range.len());

    for ((obs_start, obs_end), record_obs) in records_by_range {
        // All obs in a group come from the same source record; take record-scalar
        // fields from the first. Skip an (impossible) empty group rather than panic.
        let first = match record_obs.first() {
            Some(obs) => *obs,
            None => continue,
        };

        let n_alts = first.n_alts as usize;
        let n_alleles = 1 + n_alts;

        // allele_map: index 0 = REF -> 0, lost/unmapped -> -1, mapped obs ->
        // unified_allele_idx. is_deletion: per record allele, REF never a deletion.
        let mut allele_map = vec![-1i32; n_alleles];
        let mut is_deletion = vec![false; n_alleles];
        // lost: per allele, true iff it has a LOST observation (mirrors the loader's
        // `lost_allele_info` membership, set ONLY for obs.lost_allele). REF stays false.
        let mut lost = vec![false; n_alleles];
        if let Some(slot) = allele_map.first_mut() {
            *slot = 0;
        }
        // ad.alt holds one slot per record ALT (record's own order); lost ALTs that
        // carry no alt_ad stay None.
        let mut alt = vec![None; n_alts];
        let mut reference: Option<u32> = None;

        for obs in record_obs {
            // reference = max ref_ad across this record's obs (mirrors :318-320).
            if let Some(ref_ad) = obs.ref_ad {
                reference = Some(reference.map_or(ref_ad, |current| current.max(ref_ad)));
            }

            let allele_idx = obs.original_allele_idx as usize;
            if let Some(slot) = is_deletion.get_mut(allele_idx) {
                *slot = obs.is_deletion;
            }

            if obs.lost_allele {
                // Mirrors loader's `lost_allele_info.insert(original_allele_idx, ..)`:
                // only a LOST observation marks the allele lost (drives RNC 'L'/'-').
                if let Some(slot) = lost.get_mut(allele_idx) {
                    *slot = true;
                }
                continue; // lost/unmapped: allele_map stays -1, no alt depth
            }

            if let Some(slot) = allele_map.get_mut(allele_idx) {
                *slot = obs.unified_allele_idx as i32;
            }
            // alt depth is indexed by record-alt-index = original_allele_idx - 1.
            if let (Some(alt_ad), Some(alt_slot)) =
                (obs.alt_ad, allele_idx.checked_sub(1).and_then(|k| alt.get_mut(k)))
            {
                *alt_slot = Some(alt_ad);
            }
        }

        let pl_full = first
            .pl_full
            .as_ref()
            .map(|pf| pf.to_vec())
            .unwrap_or_default();

        // calls_star = any obs in the record calls '*' (mirrors `record_calls_star`
        // at the half-call decision, :683); pl = the record's first obs's biallelic pl.
        let calls_star = record_obs.iter().any(|o| o.calls_star);

        views.push(RecordView {
            gt: glnexus_core::types::gt::unpack(first.gt_packed),
            allele_map,
            lost,
            is_deletion,
            pl_full,
            pl: first.pl.as_deref().map(|p| p.to_vec()),
            ad: AlleleDepths { reference, alt },
            // primary_alt_ad = record_obs[0].alt_ad: the loader's half-call candidate
            // always uses obs[0]'s alt depth regardless of which allele is usable.
            primary_alt_ad: first.alt_ad,
            dp: first.dp,
            gq: first.gq,
            qual: first.qual,
            calls_star,
            sb: first.sb,
            range: (*obs_start, *obs_end),
        });
    }

    // Deterministic order: `records_by_range` is a HashMap (randomized iteration),
    // but the no-call branches of translate_genotypes read dp/gq/pl from
    // `records.first()`. Sorting by range makes that the lowest-range record
    // deterministically (affected cells are no-calls, so exact parquet order is
    // not required — only determinism).
    views.sort_by_key(|v| v.range);

    views
}

/// Remap genotype allele indices using the collected allele mapping.
fn remap_genotype(gt_packed: u16, allele_map: &HashMap<u8, usize>) -> [Option<usize>; 2] {
    const MISSING: u8 = 255;

    let allele1 = (gt_packed & 0xFF) as u8;
    let allele2 = ((gt_packed >> 8) & 0xFF) as u8;

    let map_allele = |a: u8| -> Option<usize> {
        if a == MISSING {
            None
        } else {
            allele_map.get(&a).copied()
        }
    };

    [map_allele(allele1), map_allele(allele2)]
}

/// Pad an ALT allele to match the unified site's REF length.
///
/// When the unified site REF is longer than the original record's REF,
/// we need to append the extra suffix bases to the ALT for proper matching.
///
/// Example:
/// - Original: pos=75139, REF=CTT (len=3), ALT=C
/// - Unified:  pos=75139, REF=CTTT (len=4)
/// - Padded ALT: C + T = "CT" (using unified_ref[3..4])
///
/// # Arguments
/// * `alt_allele` - The original ALT allele sequence
/// * `original_ref_len` - Length of the original record's REF allele
/// * `unified_ref` - The unified site's REF allele
///
/// # Returns
/// The padded ALT allele, or original if no padding needed
fn pad_alt_for_lookup(alt_allele: &[u8], original_ref_len: usize, unified_ref: &[u8]) -> Vec<u8> {
    let unified_ref_len = unified_ref.len();

    // No padding needed if unified REF is same length or shorter
    if unified_ref_len <= original_ref_len {
        return alt_allele.to_vec();
    }

    // Append the extra suffix from unified REF to ALT
    // The suffix starts at original_ref_len and goes to the end
    let mut padded = alt_allele.to_vec();
    padded.extend_from_slice(&unified_ref[original_ref_len..]);
    padded
}

/// Load sample names from a sample_map.parquet file.
///
/// The file should have schema: (sample_idx: u32, sample_name: utf8)
/// Returns sample names in order of sample_idx.
///
/// # Arguments
/// * `path` - Path to the sample_map.parquet file
///
/// # Returns
/// Vector of sample names ordered by sample_idx
pub fn load_sample_names_from_parquet(path: &Path) -> Result<Vec<Arc<str>>> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open sample map: {}", path.display()))?;

    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let reader = builder.build()?;

    let mut samples: Vec<(u32, Arc<str>)> = Vec::new();

    for batch_result in reader {
        let batch = batch_result?;
        let idx_arr = batch.column(0).as_primitive::<arrow::datatypes::UInt32Type>();
        let name_arr = batch.column(1).as_string::<i32>();

        for i in 0..batch.num_rows() {
            let idx = idx_arr.value(i);
            let name = name_arr.value(i);
            samples.push((idx, Arc::from(name)));
        }
    }

    // Sort by sample_idx and extract names
    samples.sort_by_key(|(idx, _)| *idx);
    let names: Vec<Arc<str>> = samples.into_iter().map(|(_, name)| name).collect();

    info!("Loaded {} sample names from {}", names.len(), path.display());
    Ok(names)
}

/// Build one JSONL diagnostic record for the AD-assembly diagnostic (debug-only).
#[allow(clippy::too_many_arguments)]
fn build_ad_diag_line(
    start: u64,
    end: u64,
    ref_allele: &[u8],
    sample_idx: u32,
    gt: &[Option<usize>],
    assembled_ad: Option<&Vec<u32>>,
    obs_list: &[ObservationData],
    branch: &str,
    rnc: [char; 2],
) -> String {
    let v = serde_json::json!({
        "start": start,
        "end": end,
        "ref": String::from_utf8_lossy(ref_allele),
        "sample_idx": sample_idx,
        "branch": branch,
        "rnc": rnc.iter().collect::<String>(),
        "gt": gt.iter().map(|o| o.map(|x| x as i64).unwrap_or(-1)).collect::<Vec<_>>(),
        "assembled_ad": assembled_ad.cloned().unwrap_or_default(),
        "obs_original_idx": obs_list.iter().map(|o| o.original_allele_idx).collect::<Vec<_>>(),
        "obs_unified_idx": obs_list.iter().map(|o| o.unified_allele_idx as u64).collect::<Vec<_>>(),
        "obs_alt_ad": obs_list.iter().map(|o| o.alt_ad.unwrap_or(0)).collect::<Vec<_>>(),
        "obs_lost": obs_list.iter().map(|o| o.lost_allele).collect::<Vec<_>>(),
        "obs_is_deletion": obs_list.iter().map(|o| o.is_deletion).collect::<Vec<_>>(),
        "obs_start": obs_list.iter().map(|o| o.obs_start).collect::<Vec<_>>(),
        "obs_end": obs_list.iter().map(|o| o.obs_end).collect::<Vec<_>>(),
        "obs_gt_packed": obs_list.iter().map(|o| o.gt_packed).collect::<Vec<_>>(),
        "obs_calls_star": obs_list.iter().map(|o| o.calls_star).collect::<Vec<_>>(),
    });
    v.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use glnexus_core::types::gt;

    #[test]
    fn test_remap_genotype() {
        // Build a mapping: original 1 -> unified 2, original 2 -> unified 1
        let mut allele_map = HashMap::new();
        allele_map.insert(0, 0); // REF
        allele_map.insert(1, 2); // Original ALT1 -> Unified ALT2
        allele_map.insert(2, 1); // Original ALT2 -> Unified ALT1

        // 0/0 -> 0/0
        assert_eq!(remap_genotype(0x0000, &allele_map), [Some(0), Some(0)]);

        // 0/1 (original) -> 0/2 (unified)
        assert_eq!(remap_genotype(0x0100, &allele_map), [Some(0), Some(2)]);

        // 0/2 (original) -> 0/1 (unified)
        assert_eq!(remap_genotype(0x0200, &allele_map), [Some(0), Some(1)]);

        // 1/2 (original) -> 2/1 (unified)
        assert_eq!(remap_genotype(0x0201, &allele_map), [Some(2), Some(1)]);

        // ./. -> None/None
        assert_eq!(remap_genotype(0xFFFF, &allele_map), [None, None]);
    }

    #[test]
    fn test_remap_genotype_unmapped_allele() {
        // Mapping with only some alleles
        let mut allele_map = HashMap::new();
        allele_map.insert(0, 0); // REF
        allele_map.insert(1, 1); // ALT1

        // 0/1 -> 0/1
        assert_eq!(remap_genotype(0x0100, &allele_map), [Some(0), Some(1)]);

        // 0/2 (original) -> 0/None (unmapped allele 2)
        assert_eq!(remap_genotype(0x0200, &allele_map), [Some(0), None]);
    }

    #[test]
    fn spanning_marker_targets_includes_co_located_unmatched_site() {
        // A spanning deletion was directly matched only to its own site (index 0).
        // Sites 1 (co-located at the SAME start but unmatched) and 2 (a downstream
        // spanned site) must BOTH receive spanning markers. Regression guard for the
        // removed `other_site_start == pos` skip-gate: co-located unmatched sites were
        // wrongly skipped -> MissingData instead of the lost-deletion half-call C++
        // produces (M2, 1,386 cells / 82% of under-ingestion).
        let all_overlapping = vec![0usize, 1, 2];
        let matched_site_indices = vec![0usize];
        assert_eq!(
            spanning_marker_targets(all_overlapping, &matched_site_indices),
            vec![1usize, 2]
        );
    }

    #[test]
    fn spanning_marker_targets_excludes_matched_sites() {
        // Sites the deletion was directly assigned to never get a duplicate marker
        // (preserves the original `matched_site_indices` guard).
        let all_overlapping = vec![0usize, 1, 2, 3];
        let matched_site_indices = vec![0usize, 2];
        assert_eq!(
            spanning_marker_targets(all_overlapping, &matched_site_indices),
            vec![1usize, 3]
        );
    }

    #[test]
    fn obs_spans_as_deletion_includes_star() {
        // A multi-base deletion spans (ref_len > 1).
        assert!(obs_spans_as_deletion(2, false), "multi-base deletion spans");
        assert!(obs_spans_as_deletion(40, false), "long deletion spans");
        // A plain single-base SNP/observation does NOT span.
        assert!(!obs_spans_as_deletion(1, false), "single-base non-star does not span");
        // The symbolic `*` marker is a spanning deletion even though ref_len == 1.
        // (C++ keeps the overlapping `*` record in record_rngs; genotyper.cc:286.)
        assert!(obs_spans_as_deletion(1, true), "symbolic * spans even at ref_len==1");
        assert!(obs_spans_as_deletion(3, true), "multi-base + star spans");
    }

    #[test]
    fn record_lost_obs_at_all_sites_records_at_every_site() {
        // A non-matching obs overlapping 3 sites (two larger sites that start earlier +
        // the nested small site) must be recorded at ALL of them -- the old fallback
        // recorded only at site_indices[0], so the nested site got 0/0. Ground truth:
        // sample 2936 @ 245726 (CT), interior insertion 245727 T->TA over sites 245664/245679.
        let mut observations: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
        let lost_obs = ObservationData {
            original_allele_idx: 1,
            unified_allele_idx: 0,
            gt_packed: 256,
            dp: Some(13),
            gq: Some(51),
            qual: None,
            pl: Some(Arc::from([51, 0, 442])),
            ref_ad: Some(11),
            alt_ad: Some(2),
            lost_allele: true,
            is_deletion: false,
            obs_start: 245727,
            obs_end: 245728,
            calls_star: false,
            n_alts: 1,
            pl_full: None,
            sb: None,
        };
        let site_indices = vec![3usize, 7, 12]; // larger-earlier, larger-earlier, nested
        let sample_idx = 2936u32;

        let n = record_lost_obs_at_all_sites(&mut observations, sample_idx, &site_indices, &lost_obs);

        assert_eq!(n, 3, "records one lost obs per overlapping site");
        for site_idx in [3usize, 7, 12] {
            let v = observations
                .get(&(site_idx, sample_idx))
                .unwrap_or_else(|| panic!("site {site_idx} must carry the lost obs"));
            assert_eq!(v.len(), 1, "exactly one lost obs at site {site_idx}");
            assert!(v[0].lost_allele, "the recorded obs is lost");
        }
    }

    #[test]
    fn test_pad_alt_for_lookup() {
        // Case 1: No padding needed - same REF length
        assert_eq!(
            pad_alt_for_lookup(b"G", 1, b"A"),
            b"G".to_vec()
        );

        // Case 2: No padding needed - original REF longer than unified
        assert_eq!(
            pad_alt_for_lookup(b"CT", 4, b"CTT"),
            b"CT".to_vec()
        );

        // Case 3: Padding needed - unified REF longer
        // Original: REF=CTT (len=3), ALT=C
        // Unified: REF=CTTT (len=4)
        // Padded: C + T = CT
        assert_eq!(
            pad_alt_for_lookup(b"C", 3, b"CTTT"),
            b"CT".to_vec()
        );

        // Case 4: Multi-base padding
        // Original: REF=A (len=1), ALT=G
        // Unified: REF=ACGT (len=4)
        // Padded: G + CGT = GCGT
        assert_eq!(
            pad_alt_for_lookup(b"G", 1, b"ACGT"),
            b"GCGT".to_vec()
        );

        // Case 5: Insertion with padding
        // Original: REF=A (len=1), ALT=ATCG
        // Unified: REF=ATT (len=3)
        // Padded: ATCG + TT = ATCGTT
        assert_eq!(
            pad_alt_for_lookup(b"ATCG", 1, b"ATT"),
            b"ATCGTT".to_vec()
        );
    }

    #[test]
    fn match_obs_before_site_start_is_lost() {
        // An observation anchored BEFORE the site is a different (neighboring/spanning)
        // variant — not one of this site's unified alleles; C++'s range-aware allele
        // equality rejects it. The old offset=0 fallback falsely reconstructed a match
        // (-> phantom monoallelic carriers: 375 mono 11->1. over-calls, 100% of that bucket).
        // obs at pos 98 (2 before site_start 100), a 5bp deletion -> "A": overlaps the site
        // (98+5=103 > 100) but starts before it. Old code: offset=0 -> reconstruct "A" ==
        // site_alt "A" -> (1,false). Fixed: lost.
        let site_ref = b"ATGCG";
        let site_alts = vec![b"A".to_vec()];
        let no_unif: UnificationMap = std::collections::HashMap::new();
        assert_eq!(match_observation_to_site(98, 5, b"A", 100, site_ref, &site_alts, &no_unif), None);
    }

    #[test]
    fn match_obs_offset_at_or_after_site_start_still_matches() {
        // Exact-only: the offset reconstruction (Case 2) is DISABLED. A minimized indel anchored
        // inside the site whose exact (range,dna) form is not a recorded unification key is LOST
        // -- was (1,false) via the offset path. site ATGCG, ALT ATG; obs at 102 (GCG->G).
        let site_ref = b"ATGCG";
        let site_alts = vec![b"ATG".to_vec()];
        let no_unif: UnificationMap = std::collections::HashMap::new();
        assert_eq!(match_observation_to_site(102, 3, b"G", 100, site_ref, &site_alts, &no_unif), None);
    }

    #[test]
    fn match_observation_distinguishes_ref_match_from_lost() {
        // fill_implicit_unification records the site REF at index 0 (types.cc:404, i=0), so
        // Some(0) -- "this ALT maps to the site REF" -- must not be confused with a loss.
        let site_ref = b"TA";
        let site_alts = vec![b"TT".to_vec()];
        let mut unif: UnificationMap = std::collections::HashMap::new();
        unif.insert((100, 102), vec![(b"TA".to_vec(), 0u32), (b"TT".to_vec(), 1u32)]);

        assert_eq!(
            match_observation_to_site(100, 2, b"TA", 100, site_ref, &site_alts, &unif),
            Some(0)
        );
        assert_eq!(
            match_observation_to_site(100, 2, b"TT", 100, site_ref, &site_alts, &unif),
            Some(1)
        );
        assert_eq!(
            match_observation_to_site(100, 2, b"GG", 100, site_ref, &site_alts, &unif),
            None
        );
    }

    #[test]
    fn match_uses_unification_map_for_padded_obs() {
        // Ground truth: site 91092 A->[G]; sample obs is the multi-allelic record's
        // padded SNP "GT" over REF "AT" (ref_len 2, range [91092,91094)). Today this is
        // rejected (obs_ref_len 2 > site_ref_len 1 -> lost). With the map carrying the
        // original form (91092,91094)->[(GT,1)] it maps to unified ALT 1.
        let site_ref = b"A";
        let site_alts = vec![b"G".to_vec()];
        let mut unif: UnificationMap = std::collections::HashMap::new();
        unif.insert((91092, 91094), vec![(b"GT".to_vec(), 1u32)]);
        assert_eq!(
            match_observation_to_site(91092, 2, b"GT", 91092, site_ref, &site_alts, &unif),
            Some(1)
        );
    }

    #[test]
    fn match_falls_back_on_map_miss() {
        // Exact-only matching (== C++ allele_mapping, genotyper.cc:69): the Case-1/Case-2
        // padding/offset fallback is DISABLED, so an obs whose exact (range,dna) form is not a
        // recorded unification key is LOST -- was (1,false) under the old fallback.
        let site_ref = b"ATGCG";
        let site_alts = vec![b"ATG".to_vec()];
        let empty: UnificationMap = std::collections::HashMap::new();
        // obs (GCG->G) at 102 is offset-reconstructable to ALT "ATG" but NOT a recorded key -> LOST.
        assert_eq!(
            match_observation_to_site(102, 3, b"G", 100, site_ref, &site_alts, &empty),
            None
        );
        // The SAME obs with its exact (range,dna) form recorded -> map-first matches.
        let mut unif: UnificationMap = std::collections::HashMap::new();
        unif.insert((102, 105), vec![(b"G".to_vec(), 1)]);
        assert_eq!(
            match_observation_to_site(102, 3, b"G", 100, site_ref, &site_alts, &unif),
            Some(1)
        );
    }

    /// Helper: an ObservationData with the fields `build_record_views` reads set,
    /// and the rest defaulted to neutral values.
    #[allow(clippy::too_many_arguments)]
    fn obs_fixture(
        original_allele_idx: u8,
        unified_allele_idx: usize,
        gt_packed: u16,
        lost_allele: bool,
        is_deletion: bool,
        ref_ad: Option<u32>,
        alt_ad: Option<u32>,
        n_alts: u8,
        pl_full: Option<Vec<i32>>,
        obs_start: u64,
        obs_end: u64,
    ) -> ObservationData {
        ObservationData {
            original_allele_idx,
            unified_allele_idx,
            gt_packed,
            dp: Some(8),
            gq: Some(50),
            qual: None,
            pl: None,
            ref_ad,
            alt_ad,
            lost_allele,
            is_deletion,
            obs_start,
            obs_end,
            calls_star: false,
            n_alts,
            pl_full: pl_full.map(Arc::from),
            sb: None,
        }
    }

    #[test]
    fn test_build_record_views_mapped_and_all_lost() {
        // Record A: het 0/1 whose single ALT (original idx 1) maps to unified idx 2.
        // pl_full present (n_alts=2 -> 6 diploid genotypes) to exercise the i32 copy.
        // biallelic pl set + calls_star=true on the obs to exercise the two new fields.
        let mut rec_a = obs_fixture(
            1, 2, gt::pack(0, 1), false, false, Some(7), Some(4), 2,
            Some(vec![0, 10, 20, 30, 40, 50]), 100, 101,
        );
        rec_a.pl = Some(Arc::from([10, 0, 40]));
        rec_a.calls_star = true;
        // Record B: het 0/1 whose ALT is LOST (a spanning deletion -> is_deletion=true).
        // Different obs range so it groups separately; allele_map[1] must be -1.
        // No biallelic pl and no '*' -> pl None, calls_star false.
        let rec_b = obs_fixture(
            1, 0, gt::pack(0, 1), true, true, Some(3), None, 1, None, 90, 105,
        );

        let mut records_by_range: HashMap<(u64, u64), Vec<&ObservationData>> = HashMap::new();
        records_by_range.entry((rec_a.obs_start, rec_a.obs_end)).or_default().push(&rec_a);
        records_by_range.entry((rec_b.obs_start, rec_b.obs_end)).or_default().push(&rec_b);

        let mut views = build_record_views(&records_by_range);
        // Deterministic order for assertions (HashMap iteration is unordered).
        views.sort_by_key(|v| v.range);

        assert_eq!(views.len(), 2);

        // View 0 = record B (range starts at 90): all-lost ALT.
        let v_lost = &views[0];
        assert_eq!(v_lost.range, (90, 105));
        assert_eq!(v_lost.gt, (0, 1));
        // allele_map: index 0 = REF -> 0; index 1 = lost -> -1. n_alts=1 -> length 2.
        assert_eq!(v_lost.allele_map, vec![0, -1]);
        // is_deletion: REF false; the lost ALT is a spanning deletion -> true.
        assert_eq!(v_lost.is_deletion, vec![false, true]);
        // lost: REF false; allele 1 has a LOST observation -> true.
        assert_eq!(v_lost.lost, vec![false, true]);
        assert_eq!(v_lost.pl_full, Vec::<i32>::new()); // pl_full absent -> empty
        assert_eq!(v_lost.ad.reference, Some(3));
        assert_eq!(v_lost.ad.alt, vec![None]); // one alt slot, no alt_ad (lost)
        assert_eq!(v_lost.dp, Some(8));
        assert_eq!(v_lost.gq, Some(50));
        assert_eq!(v_lost.pl, None); // fixture has no biallelic pl
        assert!(!v_lost.calls_star); // no obs calls '*'
        assert_eq!(v_lost.primary_alt_ad, None); // obs[0].alt_ad = None (lost)

        // View 1 = record A (range starts at 100): mapped het.
        let v_mapped = &views[1];
        assert_eq!(v_mapped.range, (100, 101));
        assert_eq!(v_mapped.gt, (0, 1));
        // allele_map: index 0 = REF -> 0; index 1 -> unified idx 2. n_alts=2 -> length 3.
        assert_eq!(v_mapped.allele_map, vec![0, 2, -1]);
        assert_eq!(v_mapped.is_deletion, vec![false, false, false]);
        // lost: ALL false — allele 2 is unmapped (allele_map -1) but has NO lost
        // observation (no obs at all), so it is NOT lost. This is exactly the no-obs
        // vs lost-obs distinction the Stage-3 parity fix preserves.
        assert_eq!(v_mapped.lost, vec![false, false, false]);
        // pl_full copied verbatim.
        assert_eq!(v_mapped.pl_full, vec![0i32, 10, 20, 30, 40, 50]);
        assert_eq!(v_mapped.ad.reference, Some(7));
        // alt slot 0 (record-alt-index 1) gets alt_ad; slot 1 (record-alt-index 2) absent.
        assert_eq!(v_mapped.ad.alt, vec![Some(4), None]);
        assert_eq!(v_mapped.dp, Some(8));
        assert_eq!(v_mapped.gq, Some(50));
        // biallelic pl copied from the first obs; calls_star aggregated from obs.
        assert_eq!(v_mapped.pl, Some(vec![10, 0, 40]));
        assert!(v_mapped.calls_star);
        // primary_alt_ad = obs[0].alt_ad (the loader's record_obs[0].alt_ad).
        assert_eq!(v_mapped.primary_alt_ad, Some(4));
    }

    // primary_alt_ad must equal the record's FIRST obs's alt_ad, even on a multi-obs
    // record where obs[0] is NOT the usable allele — and build_record_views must
    // return a deterministic (range-sorted) order.
    #[test]
    fn test_build_record_views_primary_alt_ad_and_sorted() {
        // High-range group (200) with TWO obs: obs[0] = LOST ALT idx 1 (alt_ad=0),
        // obs[1] = MAPPED ALT idx 2 -> unified 1 (alt_ad=5). GT = 0/2, n_alts=2.
        let lost_first = obs_fixture(
            1, 0, gt::pack(0, 2), true, false, Some(9), Some(0), 2, None, 200, 202,
        );
        let mapped_second = obs_fixture(
            2, 1, gt::pack(0, 2), false, false, Some(9), Some(5), 2, None, 200, 202,
        );
        // Low-range group (100): a single simple mapped het.
        let low = obs_fixture(
            1, 1, gt::pack(0, 1), false, false, Some(6), Some(3), 1, None, 100, 101,
        );

        let mut records_by_range: HashMap<(u64, u64), Vec<&ObservationData>> = HashMap::new();
        // Push lost obs FIRST so it is record_obs[0] for the high-range group.
        records_by_range.entry((200, 202)).or_default().push(&lost_first);
        records_by_range.entry((200, 202)).or_default().push(&mapped_second);
        records_by_range.entry((100, 101)).or_default().push(&low);

        let views = build_record_views(&records_by_range);
        assert_eq!(views.len(), 2);
        // Deterministic order: lowest range first (no explicit sort by the caller).
        assert_eq!(views[0].range, (100, 101));
        assert_eq!(views[1].range, (200, 202));

        let high = &views[1];
        // primary_alt_ad reflects obs[0].alt_ad (the LOST allele, depth 0), taken
        // UNCONDITIONALLY. The lost allele's depth is dropped from ad.alt (lost obs
        // skips the alt slot), so ad.alt[0] is None while ad.alt[1]=5 (mapped). This
        // is exactly the case where primary_alt_ad (0) != the usable allele's depth.
        assert_eq!(high.primary_alt_ad, Some(0));
        assert_eq!(high.allele_map, vec![0, -1, 1]); // alt1 lost, alt2 -> unified 1
        assert_eq!(high.ad.alt, vec![None, Some(5)]);
        // lost: alt1 has a LOST observation -> true; alt2 mapped -> false.
        assert_eq!(high.lost, vec![false, true, false]);
    }

    #[test]
    fn test_build_ad_diag_line_serializes_obs_and_ad() {
        let obs = vec![
            ObservationData {
                original_allele_idx: 4, unified_allele_idx: 1, gt_packed: 0,
                dp: Some(8), gq: Some(50), pl: None, ref_ad: Some(7), alt_ad: Some(1),
                qual: None,
                lost_allele: false, is_deletion: false, obs_start: 75138, obs_end: 75142,
                calls_star: false, n_alts: 5, pl_full: None, sb: None,
            },
        ];
        let ad = Some(vec![7u32, 1u32]);
        let gt = vec![Some(0usize), Some(1usize)];
        let line = build_ad_diag_line(75138, 75142, b"CTTT", 369, &gt, ad.as_ref(), &obs, "single_record", ['L', '.']);
        let v: serde_json::Value = serde_json::from_str(&line).unwrap();
        assert_eq!(v["start"], 75138);
        assert_eq!(v["end"], 75142);
        assert_eq!(v["ref"], "CTTT");
        assert_eq!(v["sample_idx"], 369);
        assert_eq!(v["branch"], "single_record");
        assert_eq!(v["rnc"], "L.");
        assert_eq!(v["assembled_ad"], serde_json::json!([7, 1]));
        assert_eq!(v["gt"], serde_json::json!([0, 1]));
        assert_eq!(v["obs_unified_idx"], serde_json::json!([1]));
        assert_eq!(v["obs_alt_ad"], serde_json::json!([1]));
        assert_eq!(v["obs_lost"], serde_json::json!([false]));
        assert_eq!(v["obs_start"], serde_json::json!([75138]));
        assert_eq!(v["obs_end"], serde_json::json!([75142]));
        assert_eq!(v["obs_gt_packed"], serde_json::json!([0]));
        assert_eq!(v["obs_calls_star"], serde_json::json!([false]));
    }

    /// Build a single-row observations `RecordBatch` (the 22-column layout of
    /// `observation_schema`) carrying one sample obs of `alt_allele` at `pos` with the
    /// given `ref_len`, `calls_star`, and `is_deletion`. Drives the per-site assignment
    /// loop in `collect_observations_batch` without touching parquet I/O.
    fn single_obs_batch(
        chrom_id: u32,
        pos: u64,
        alt_allele: &[u8],
        ref_len: u32,
        sample_idx: u32,
        calls_star: bool,
        is_deletion: bool,
    ) -> RecordBatch {
        use arrow::array::{
            BinaryArray, BooleanArray, FixedSizeListBuilder, Float32Array, Int32Array, Int32Builder,
            ListBuilder, UInt16Array, UInt32Array, UInt64Array, UInt8Array,
        };

        let schema = Arc::new(crate::streaming::sparse_observation_schema());

        let mut pl_full_builder = ListBuilder::new(Int32Builder::new());
        pl_full_builder.append_null(); // pl_full absent for this obs

        let mut sb_builder = FixedSizeListBuilder::new(Int32Builder::new(), 4);
        for _ in 0..4 {
            sb_builder.values().append_null();
        }
        sb_builder.append(false); // sb absent for this obs

        let columns: Vec<arrow::array::ArrayRef> = vec![
            Arc::new(UInt32Array::from(vec![chrom_id])),               // 0 chrom_id
            Arc::new(UInt64Array::from(vec![pos])),                    // 1 pos
            Arc::new(BinaryArray::from(vec![alt_allele])),             // 2 alt_allele
            Arc::new(UInt32Array::from(vec![ref_len])),                // 3 ref_len
            Arc::new(UInt32Array::from(vec![sample_idx])),             // 4 sample_idx
            Arc::new(UInt16Array::from(vec![gt::pack(0, 1)])),         // 5 gt_packed (0/1)
            Arc::new(UInt8Array::from(vec![1u8])),                     // 6 original_allele_idx
            Arc::new(UInt16Array::from(vec![Some(8u16)])),             // 7 dp
            Arc::new(UInt8Array::from(vec![Some(50u8)])),              // 8 gq
            Arc::new(Int32Array::from(vec![100i32])),                  // 9 aq
            Arc::new(UInt8Array::from(vec![1u8])),                     // 10 zygosity (het)
            Arc::new(UInt16Array::from(vec![Some(5u16)])),             // 11 ref_ad
            Arc::new(UInt16Array::from(vec![Some(4u16)])),             // 12 alt_ad
            Arc::new(BooleanArray::from(vec![is_deletion])),           // 13 is_deletion
            Arc::new(Int32Array::from(vec![Some(40i32)])),             // 14 pl_hom_ref
            Arc::new(Int32Array::from(vec![Some(0i32)])),              // 15 pl_het
            Arc::new(Int32Array::from(vec![Some(60i32)])),             // 16 pl_hom_alt
            Arc::new(BooleanArray::from(vec![calls_star])),            // 17 calls_star
            Arc::new(UInt8Array::from(vec![1u8])),                     // 18 n_alts
            Arc::new(pl_full_builder.finish()),                        // 19 pl_full
            Arc::new(sb_builder.finish()),                             // 20 sb
            Arc::new(Float32Array::from(vec![Some(65.6f32)])),         // 21 qual
        ];

        RecordBatch::try_new(schema, columns).expect("valid single-obs batch")
    }

    /// Build a `UnifiedSite` at `[start, start+ref.len())` on chrom 0 with the given
    /// ALT sequences and a unification map keyed by the site's own range covering each ALT.
    fn site_fixture(start: u64, reference: &[u8], alts: &[&[u8]]) -> UnifiedSite {
        use glnexus_core::types::GenomicRange;
        let end = start + reference.len() as u64;
        let mut site = UnifiedSite::new(GenomicRange::new(0, start, end), reference.to_vec());
        site.alt_alleles = alts.iter().map(|a| a.to_vec()).collect();
        let forms: Vec<(Vec<u8>, u32)> = alts
            .iter()
            .enumerate()
            .map(|(i, a)| (a.to_vec(), (i + 1) as u32))
            .collect();
        site.unification.insert((start, end), forms);
        site
    }

    #[test]
    fn lost_obs_recorded_at_colocated_unmatched_site() {
        // Two co-located sites at the SAME start (pos 100, ref "A"):
        //   site N (idx 0): kept ALT "C" only  -> does NOT include the obs allele "G"
        //   site M (idx 1): kept ALT "G"       -> DOES include it
        // A NON-deletion sample obs for allele "G" (ref_len=1, calls_star=false) must
        // match M (lost=false) AND be recorded as lost at N (lost=true). Before the fix
        // the obs matches M, so `!matched_any` is false, the spanning block skips it
        // (not a deletion), and N silently ref-fills (no entry at all).
        let site_n = site_fixture(100, b"A", &[b"C"]);
        let site_m = site_fixture(100, b"A", &[b"G"]);
        let sites = vec![site_n, site_m];

        let mut site_lookup: HashMap<(u32, u64), Vec<usize>> = HashMap::new();
        for (site_idx, site) in sites.iter().enumerate() {
            site_lookup
                .entry((site.range.chrom_id, site.range.start))
                .or_default()
                .push(site_idx);
        }
        let site_intervals = build_site_interval_index(&sites);

        let sample_idx = 7u32;
        let batch = single_obs_batch(0, 100, b"G", 1, sample_idx, false, false);

        let mut observations: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
        collect_observations_batch(&batch, &site_lookup, &site_intervals, &sites, &mut observations)
            .expect("collect succeeds");

        // Site M (idx 1) holds the matched obs.
        let at_m = observations
            .get(&(1usize, sample_idx))
            .expect("matched obs recorded at co-located site M");
        assert_eq!(at_m.len(), 1, "exactly one obs at M");
        assert!(!at_m[0].lost_allele, "obs at M is matched (not lost)");

        // Site N (idx 0) holds a lost obs (the gap this fix closes).
        let at_n = observations
            .get(&(0usize, sample_idx))
            .expect("lost obs recorded at co-located unmatched site N");
        assert_eq!(at_n.len(), 1, "exactly one lost obs at N");
        assert!(at_n[0].lost_allele, "obs at N is marked lost");
    }

    #[test]
    fn deletion_lost_not_double_recorded() {
        // A DELETION obs (ref_len=3, "ATG"->"A") matches co-located site M (idx 1) but is
        // lost at co-located site N (idx 0). The spanning-marker block owns deletions, so N
        // must get EXACTLY ONE entry (the spanning marker) -- the new non-spanning per-site
        // recording must be gated OFF for deletions (no duplicate).
        let site_n = site_fixture(100, b"ATG", &[b"AT"]); // kept ALT "AT" (not "A")
        let site_m = site_fixture(100, b"ATG", &[b"A"]); // kept ALT "A" (the deletion)
        let sites = vec![site_n, site_m];

        let mut site_lookup: HashMap<(u32, u64), Vec<usize>> = HashMap::new();
        for (site_idx, site) in sites.iter().enumerate() {
            site_lookup
                .entry((site.range.chrom_id, site.range.start))
                .or_default()
                .push(site_idx);
        }
        let site_intervals = build_site_interval_index(&sites);

        let sample_idx = 9u32;
        // ref_len=3 -> obs_spans_as_deletion true; is_deletion flag set for RNC fidelity.
        let batch = single_obs_batch(0, 100, b"A", 3, sample_idx, false, true);

        let mut observations: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
        collect_observations_batch(&batch, &site_lookup, &site_intervals, &sites, &mut observations)
            .expect("collect succeeds");

        let at_m = observations
            .get(&(1usize, sample_idx))
            .expect("matched deletion recorded at M");
        assert_eq!(at_m.len(), 1, "exactly one obs at M");
        assert!(!at_m[0].lost_allele, "deletion at M is matched");

        let at_n = observations
            .get(&(0usize, sample_idx))
            .expect("spanning marker recorded at co-located site N");
        assert_eq!(
            at_n.len(),
            1,
            "exactly ONE entry at N (the spanning marker), not a duplicate from the new path"
        );
        assert!(at_n[0].lost_allele, "spanning marker at N is lost");
    }

    #[test]
    fn record_view_carries_observation_qual() {
        let sites = vec![site_fixture(100, b"A", &[b"G"])];
        let mut site_lookup: HashMap<(u32, u64), Vec<usize>> = HashMap::new();
        site_lookup.entry((0, 100)).or_default().push(0);
        let site_intervals = build_site_interval_index(&sites);
        let sample_idx = 3u32;
        let batch = single_obs_batch(0, 100, b"G", 1, sample_idx, false, false);

        let mut observations: HashMap<(usize, u32), Vec<ObservationData>> = HashMap::new();
        collect_observations_batch(&batch, &site_lookup, &site_intervals, &sites, &mut observations)
            .expect("collect succeeds");

        let site_obs = observations.get(&(0usize, sample_idx)).expect("obs recorded at the site");
        let mut records_by_range: HashMap<(u64, u64), Vec<&ObservationData>> = HashMap::new();
        for obs in site_obs {
            records_by_range.entry((obs.obs_start, obs.obs_end)).or_default().push(obs);
        }
        let views = build_record_views(&records_by_range);
        assert_eq!(views.len(), 1);
        assert_eq!(views[0].qual, Some(65.6));
    }
}
