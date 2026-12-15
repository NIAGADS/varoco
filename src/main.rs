//! GLnexus-Rust CLI: High-performance gVCF joint calling.

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use glnexus_core::config::{AllelePreference, DatabaseMode, RuntimeConfig, UnifierConfig};
use glnexus_core::region::{RegionSet, load_gvcf_list};
use glnexus_discovery::{StreamingConfig, StreamingDiscoveryPipeline};
use glnexus_genotyper::{ColumnarGenotyper, GenotyperConfig};
use glnexus_storage::UnifiedAlleleStore;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::time::Instant;
use tracing::{Level, info, warn};
use tracing_subscriber::EnvFilter;

mod sharding;
mod phaseg_loop;
mod cleanup;
mod s3_splice;

// Drop-in global allocator. Behavior-neutral; chosen to cut RSS/fragmentation
// under the bucketed Phase-G genotyping churn (no API surface, set once here).
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// Varoco: High-performance gVCF joint calling
#[derive(Parser, Debug, Clone)]
#[command(name = "varoco")]
#[command(author, version = env!("VAROCO_BUILD_VERSION"), about, long_about = None)]
// The region-sharding modes are dispatched in fixed precedence; without this group
// passing more than one silently runs only the top-precedence mode. multiple(false)
// makes clap reject any combination (all pairs, incl. --shard-id vs --assemble).
#[command(group(clap::ArgGroup::new("sharding_mode").args(["shards", "shard_id", "assemble", "splice_regions", "splice_regions_s3", "split_regions", "density_map"]).multiple(false)))]
pub struct CliArgs {
    /// Path to file containing list of gVCF paths (one per line). Required by every mode
    /// except `--split-regions` and `--density-map`, which read only the BED and their
    /// density sources.
    #[arg(
        short = 'l',
        long,
        required_unless_present_any = ["split_regions", "density_map"]
    )]
    pub gvcf_list: Option<PathBuf>,

    /// Path to BED file with extraction regions
    #[arg(short = 'b', long)]
    pub bed: PathBuf,

    /// Output directory for results
    #[arg(short = 'o', long, default_value = "output")]
    pub output_dir: PathBuf,

    /// Database mode: truncate (overwrite) or reuse (read-only)
    #[arg(short = 'd', long, value_enum, default_value = "truncate")]
    pub db_mode: CliDatabaseMode,

    /// Number of worker threads (default: number of CPUs)
    #[arg(short = 'j', long)]
    pub threads: Option<usize>,

    /// Concurrency for the streaming-discovery gVCF reads (S3 fetch + index seek + parse). These
    /// threads sit blocked on per-file S3 round-trips, so ingest throughput is concurrency/latency,
    /// not bandwidth: measured at 80k samples on a 128-vCPU host, 128 in-flight reads give ~91
    /// samples/s at ~1.4s per-sample latency while moving only ~0.36 Gbps of a 50 Gbps NIC (<1%).
    /// Oversubscribing past the core count should therefore scale close to linearly until S3
    /// request-rate or parse CPU binds. Trade-off: concurrency also sets the number of per-thread
    /// observation writers (one parquet file each), and more files slow the Phase-G obs-load.
    /// Default: `--threads` (no change).
    #[arg(long)]
    pub ingest_read_concurrency: Option<usize>,

    /// Read this many extra bases on EACH side of every BED window (a halo), while still OWNING
    /// only the window itself. For `sharded_region`, where each region discovers independently:
    /// the index query is overlap-based, so a region already sees long upstream records that reach
    /// into its window, but NOT alleles that end before its start. Unification over that truncated
    /// allele set can anchor a site below the window start — a site the region then does not own,
    /// while the region upstream never read the record at all, so the site is lost from the
    /// callset. Reading a halo restores the local allele context to what an unsharded run sees.
    /// Costs no extra file opens (same query per (sample, region), just a wider range) and the
    /// halo's own sites are dropped by the ownership trim, so no duplicates. Must exceed the
    /// widest run of overlapping sites straddling a boundary; COLLECT's splice reports the value
    /// actually required. Default 0 (off) — single-region runs need no halo.
    #[arg(long, default_value = "0")]
    pub region_read_pad: u64,

    /// Minimum AQ for single strong observation
    #[arg(long, default_value = "70")]
    pub min_aq1: i32,

    /// Minimum AQ for alleles with multiple observations
    #[arg(long, default_value = "40")]
    pub min_aq2: i32,

    /// Minimum GQ for genotype calls to count toward copy number
    #[arg(long, default_value = "40")]
    pub min_gq: u32,

    /// Minimum total allele copy number across all samples
    #[arg(long, default_value = "1")]
    pub min_copy_number: u64,

    /// Drop alleles where all occurrences were filtered
    #[arg(long, default_value = "false")]
    pub drop_filtered: bool,

    /// Maximum alleles per unified site (2-254; capped by u8 allele-index packing)
    #[arg(long, default_value = "32")]
    pub max_alleles_per_site: usize,

    /// Create monoallelic sites for alleles pruned due to max_alleles_per_site
    #[arg(long, default_value = "true")]
    pub monoallelic_sites_for_lost_alleles: bool,

    /// Memory limit in GB for in-memory processing
    #[arg(long, default_value = "16")]
    pub memory_limit_gb: usize,

    // === Genotyper configuration ===

    /// Minimum depth for genotype calls (0 = no filter)
    #[arg(long, default_value = "1")]
    pub required_dp: u32,

    /// Not implemented, so rejected at startup rather than silently ignored.
    #[arg(long, hide = true)]
    pub allow_partial_data: bool,

    /// Create heterozygous call from two non-overlapping variants
    #[arg(long, default_value = "false")]
    pub top_two_half_calls: bool,

    /// Compact DP values using power-of-2 rounding
    #[arg(long, default_value = "false")]
    pub squeeze: bool,

    /// Skip genotyping stage (only run discovery and unification)
    #[arg(long, default_value = "false")]
    pub skip_genotyping: bool,

    /// Debug-only: path to a file of newline-separated 0-based site starts. When
    /// set, the genotyper emits a per-sample decision-replay trace for those sites
    /// to `<output-dir>/genotype_trace.jsonl`. Absent = no trace file written.
    #[arg(long, value_name = "FILE")]
    pub trace_positions: Option<PathBuf>,

    /// Genotyper mode: `streaming` (default, flat memory) or `load-all` (reference
    /// oracle; loads all observations into RAM as the pre-streaming path did).
    #[arg(long, value_enum, default_value_t = CliGenotyperMode::Streaming)]
    pub genotyper: CliGenotyperMode,

    /// Memory budget in gigabytes for the streaming genotyper. The bucket size is
    /// derived from this so peak memory stays ≈ the budget (it scales inversely with
    /// sample count). Default: available RAM, clamped to the cgroup limit when running in a
    /// container — `/proc/meminfo` reports the HOST, so an unclamped default is ~100x too large
    /// inside a small container and gets OOM-killed. Inert for `--genotyper load-all`.
    #[arg(long, value_parser = clap::value_parser!(u64).range(1..))]
    pub mem_gbytes: Option<u64>,

    /// Region-sharding: emit a shard manifest for N shards (runs discovery + global Phase P,
    /// persists buckets + writes unified_sites.parquet, writes shard_manifest.json, then exits).
    #[arg(long, value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    pub shards: Option<usize>,

    /// Region-sharding: genotype only this shard's bucket-range from a prior `--shards` run.
    #[arg(long, requires = "manifest")]
    pub shard_id: Option<usize>,

    /// Region-sharding: path to shard_manifest.json (required by --shard-id and --assemble).
    #[arg(long)]
    pub manifest: Option<PathBuf>,

    /// Emit N region BED files for the sharded pipeline and exit, instead of running the
    /// pipeline. Replaces `split_region.py`: same output contract (`region_NNNN.bed` plus one
    /// `idx\tchrom\tstart\tend\tpath` line per region on stdout), but cuts on variant density
    /// when `--split-density` is given instead of on base pairs.
    #[arg(long, value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    pub split_regions: Option<usize>,

    /// Density source for `--split-regions`: a `unified_sites.parquet` covering this
    /// chromosome, from a prior full run or from a cheap subsampled discovery pre-pass
    /// (`--skip-genotyping` over a few hundred samples — site density is essentially
    /// cohort-size-invariant, measured r=0.997 between a 5k and a 25k cohort). Regions are
    /// then cut to hold equal SITE COUNTS. Omit for the old equal-base-pair split.
    ///
    /// Equal base pairs is badly unbalanced at scale: on a full chr21 / 80k run it gave a
    /// 2.98x spread in sites per region at 180 shards, and site count predicts a region's
    /// peak RSS at r=0.78. Cutting on density brings that spread to 1.12x.
    #[arg(long, requires = "split_regions")]
    pub split_density: Option<PathBuf>,

    /// Directory for `--split-regions` output.
    #[arg(long, requires = "split_regions", default_value = ".")]
    pub split_out_dir: PathBuf,

    /// Write a compact density map to this path and exit, instead of running the pipeline.
    /// Sources come from one or more `--from-store`; the chromosome name is taken from
    /// `--bed`. The map is what `--split-density` consumes — a few tens of KB for a whole
    /// chromosome against ~11 MB for the `unified_sites.parquet` it replaces, so it can be
    /// committed per chromosome and reused indefinitely.
    #[arg(long)]
    pub density_map: Option<PathBuf>,

    /// Density source for `--density-map`: either a `unified_sites.parquet` or an existing
    /// density map (detected by content). Repeatable — inputs are summed.
    ///
    /// Maps are additive over disjoint regions, so a chromosome too large to pre-pass in one
    /// run can be tiled to fit available RAM and merged here. Peak RSS during a pre-pass
    /// tracks site count at roughly 90 KB/site, which makes tile width a memory dial: a full
    /// chr21 at 500 samples is ~654k sites and ~64 GB, and chr1 needs about six tiles rather
    /// than one run that cannot execute.
    #[arg(long, requires = "density_map")]
    pub from_store: Vec<PathBuf>,

    /// Region-sharding: assemble shard outputs into final genotypes_columnar + unified_sites.
    #[arg(long, requires = "manifest")]
    pub assemble: bool,

    /// sharded_region COLLECT: row-group-splice the ownership-filtered `win_*/` parts under this
    /// directory into `--output-dir` (genotypes_columnar + unified_sites + format_fields). A
    /// compressed byte-copy that re-encodes only runs of row groups smaller than half of
    /// `--row-group-mib` — the fast replacement for concat_regions.py's per-cell re-encode of the
    /// whole matrix. Windows are disjoint + self-discovered, so no
    /// manifest / AN assembly is needed (unlike --assemble).
    #[arg(long)]
    pub splice_regions: Option<PathBuf>,

    /// sharded_region COLLECT on S3: splice the region stores listed in this file (one
    /// `s3://…/win_<start>` location per line) straight into `--output-s3`. Chunk bytes are
    /// copied server-side; the output bytes equal `--splice-regions`'.
    #[arg(long, requires = "output_s3")]
    pub splice_regions_s3: Option<PathBuf>,

    /// Destination prefix for `--splice-regions-s3` (`s3://bucket/prefix`).
    #[arg(long, requires = "splice_regions_s3")]
    pub output_s3: Option<String>,

    /// Remove joint-calling intermediates (coverage/, observations, and region-shard scratch)
    /// after the final genotypes_columnar.parquet is written. Off by default; keeping them
    /// enables `--db-mode reuse` re-genotyping. No-op in `--shards`/`--shard-id` modes.
    #[arg(long)]
    pub cleanup_intermediates: bool,

    /// ZSTD compression level for parquet output (1-22, lower = faster decompression)
    #[arg(long, default_value = "3")]
    pub zstd_level: i32,

    /// Close a genotype-store row group once it holds this many MiB of compressed data, merging
    /// buckets in Phase G and small row groups in --assemble/--splice-regions. A chromosome store
    /// with one row group per bucket outgrows Parquet's 32,768-row-group limit at biobank scale,
    /// and every reader parses each row group's footer entry. 0 = one row group per bucket.
    #[arg(long, default_value = "512")]
    pub row_group_mib: u64,

    // === Streaming discovery (the only discovery path; memory-efficient for large cohorts) ===

    /// Buffer size for streaming discovery (observations to buffer before writing)
    #[arg(long, default_value = "100000")]
    pub streaming_buffer_size: usize,

    /// Export discovered alleles to TSV for debugging (CLI-compatible format)
    #[arg(long)]
    pub export_discovered_alleles: bool,

    /// Debug: emit per-sample provenance (prov_block_N) in columnar genotype
    /// output, identifying which genotyper branch produced each call. Off by
    /// default; not part of normal production output.
    #[arg(long)]
    pub debug_provenance: bool,

    /// Write an optional format_fields.parquet sidecar (AD/PL/SB liftover from the input gVCFs),
    /// row-group-aligned with genotypes_columnar.parquet, so BCF/VCF export can emit these FORMAT
    /// fields. Off by default. Streaming genotyper only (errors with --shards or the load-all path).
    #[arg(long)]
    pub liftover_fields: bool,

    /// Debug-only: write loader AD-assembly diagnostic (ad_assembly_diagnostic.jsonl) to DIR.
    #[arg(long, value_name = "DIR")]
    pub debug_ad_gate: Option<PathBuf>,

    /// Enable verbose logging
    #[arg(short = 'v', long, action = clap::ArgAction::Count)]
    pub verbose: u8,
}

/// CLI database mode enum (with clap support)
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Default)]
pub enum CliDatabaseMode {
    /// Truncate existing database and create fresh (default)
    #[default]
    Truncate,
    /// Reuse existing database without modifications (read-only)
    Reuse,
}

impl From<CliDatabaseMode> for DatabaseMode {
    fn from(mode: CliDatabaseMode) -> Self {
        match mode {
            CliDatabaseMode::Truncate => DatabaseMode::Truncate,
            CliDatabaseMode::Reuse => DatabaseMode::Reuse,
        }
    }
}

/// Genotyper execution mode (with clap support).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Default)]
pub enum CliGenotyperMode {
    /// Coordinate-bucketed streaming genotyper (flat memory; default).
    #[default]
    Streaming,
    /// Load all observations into RAM, then genotype (reference oracle / fallback).
    LoadAll,
}

/// Validate `--max-alleles-per-site` against the genotype-packing limit.
///
/// pack_gt/pack_genotype encode each allele index in a u8 with 255 reserved as the missing
/// sentinel, so a unified site may hold at most 255 distinct alleles (max index 254). Values
/// 0 and 1 disable the per-site cap entirely (`dynamic_sites.rs` gates the cap on `> 1`), which
/// would let indices exceed 254 and silently collapse via `.min(254)`. Require an explicit
/// finite cap in `2..=254` rather than accepting the historical "0 = unlimited".
pub fn validate_max_alleles_per_site(n: usize) -> Result<()> {
    anyhow::ensure!(
        (2..=254).contains(&n),
        "--max-alleles-per-site must be between 2 and 254 (got {n}): 0 and 1 disable the \
         per-site cap (unbounded alleles) and values above 254 exceed the u8 allele-index \
         packing limit (255 is reserved as the missing sentinel)"
    );
    Ok(())
}

impl CliArgs {
    pub fn reject_unimplemented_flags(&self) -> Result<()> {
        anyhow::ensure!(
            !self.allow_partial_data,
            "--allow-partial-data is not implemented: varoco always genotypes as GLnexus does with \
             allow_partial_data: false (its gatk preset); the DeepVariant presets need it"
        );
        Ok(())
    }

    /// Create UnifierConfig from CLI args
    pub fn to_unifier_config(&self) -> Result<UnifierConfig> {
        validate_max_alleles_per_site(self.max_alleles_per_site)?;
        Ok(UnifierConfig {
            min_aq1: self.min_aq1,
            min_aq2: self.min_aq2,
            min_gq: self.min_gq,
            min_copy_number: self.min_copy_number,
            drop_filtered: self.drop_filtered,
            max_alleles_per_site: self.max_alleles_per_site,
            preference: AllelePreference::Common,
            monoallelic_sites_for_lost_alleles: self.monoallelic_sites_for_lost_alleles,
        })
    }

    /// Create RuntimeConfig from CLI args
    pub fn to_runtime_config(&self) -> RuntimeConfig {
        RuntimeConfig {
            threads: self.threads.unwrap_or_else(num_cpus::get),
            memory_limit: self.memory_limit_gb * 1024 * 1024 * 1024,
            db_mode: self.db_mode.into(),
        }
    }

    /// Create GenotyperConfig from CLI args
    pub fn to_genotyper_config(&self) -> GenotyperConfig {
        GenotyperConfig {
            revise_genotypes: true,
            min_assumed_allele_frequency: 0.0001,
            required_dp: self.required_dp,
            min_gq: self.min_gq,
            allele_dp_format: "AD".to_string(),
            ref_dp_format: "MIN_DP".to_string(),
            trim_uncalled_alleles: false,
            squeeze: self.squeeze,
            top_two_half_calls: self.top_two_half_calls,
            liftover: self.liftover_fields,
        }
    }

    pub fn row_group_bytes(&self) -> u64 {
        self.row_group_mib.saturating_mul(1024 * 1024)
    }

    /// Create StreamingConfig from CLI args
    pub fn to_streaming_config(&self) -> StreamingConfig {
        StreamingConfig {
            zstd_level: self.zstd_level,
            buffer_size: self.streaming_buffer_size,
            use_binary_coverage: true, // Default to binary format for better performance
            export_discovered_alleles: self.export_discovered_alleles,
            // Observation files are sized to --threads, NOT --ingest-read-concurrency: the file
            // count is what Phase P pays for (one shard per file × bucket), so an oversubscribed
            // read pool must not multiply it.
            writer_slots: self.threads.unwrap_or_else(num_cpus::get),
            region_read_pad: self.region_read_pad,
        }
    }

    /// The gVCF list. Clap enforces its presence for every mode that reaches this, so the
    /// error arm is unreachable in practice — it exists so `--split-regions` can omit it
    /// without the rest of the pipeline carrying an `Option` through.
    pub fn gvcf_list(&self) -> Result<&PathBuf> {
        self.gvcf_list
            .as_ref()
            .context("--gvcf-list is required for this mode")
    }

    /// True when the columnar streaming genotyper is active (so db-setup skips the
    /// monolithic observation load and Stage 3 takes the Phase P+G branch).
    pub fn genotyper_is_streaming(&self) -> bool {
        !self.skip_genotyping && matches!(self.genotyper, CliGenotyperMode::Streaming)
    }
}

/// Outputs of streaming discovery + coverage-store construction, shared by both the normal
/// streaming pipeline in `main()` and the region-sharding Phase-2 driver (`run_partition`).
pub(crate) struct DiscoveryArtifacts {
    pub(crate) store: UnifiedAlleleStore,
    pub(crate) ref_coverage: glnexus_core::types::RegionRefCoverage,
    pub(crate) sample_ids: Vec<std::sync::Arc<str>>,
    pub(crate) binary_coverage_dir: Option<PathBuf>,
}

/// Run streaming discovery and build the coverage store. Self-contained (re-derives the gVCF
/// list and BED regions from `args`) so both the normal pipeline and sharding modes invoke
/// identical discovery. Mirrors the streaming branch of `main()`'s `DatabaseMode::Truncate`
/// arm exactly: it does NOT load observations into sites (the streaming genotyper loads
/// per-bucket in Phase G).
pub(crate) fn discover_streaming(args: &CliArgs) -> Result<DiscoveryArtifacts> {
    let gvcf_list = args.gvcf_list()?;
    let vcf_paths = load_gvcf_list(gvcf_list)
        .with_context(|| format!("Failed to load gVCF list: {}", gvcf_list.display()))?;
    let regions = RegionSet::from_bed(&args.bed)
        .with_context(|| format!("Failed to load BED file: {}", args.bed.display()))?;

    let unifier_config = args.to_unifier_config()?;
    let streaming_config = args.to_streaming_config();

    // === STREAMING DISCOVERY MODE ===
    // Memory-efficient: streams observations to Parquet during discovery
    info!("Starting STREAMING discovery pipeline (memory-efficient mode)...");

    let mut pipeline = StreamingDiscoveryPipeline::new(
        vcf_paths,
        regions.clone(),
        unifier_config,
        streaming_config,
        &args.output_dir,
    );

    // Streaming discovery is I/O-blocked on per-file S3 round-trips, so the ingest is
    // concurrency-bound at `--threads`. When asked for more, run the WHOLE pipeline on a dedicated
    // oversubscribed pool — that overlaps more S3 round-trips while keeping every par_iter /
    // rayon::broadcast / thread-local writer on one consistent pool (the default genotyping pool,
    // set globally, stays at `--threads`). No-op when the requested concurrency is <= threads.
    let threads = args.threads.unwrap_or_else(num_cpus::get);
    let ingest_conc = args.ingest_read_concurrency.unwrap_or(threads).max(1);
    let result = if ingest_conc > threads {
        info!(
            "Streaming discovery on a dedicated {}-thread read pool (I/O oversubscription; genotyping stays at {})",
            ingest_conc, threads
        );
        let read_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(ingest_conc)
            .build()
            .context("building the discovery read pool")?;
        read_pool.install(|| pipeline.run())?
    } else {
        pipeline.run()?
    };
    print_streaming_discovery_stats(&result);

    // In streaming mode, sample genotypes are in the observations Parquet files
    info!("Output directory: {}", result.output_dir.display());
    info!("Observations pattern: {}", result.observations_glob.display());
    if let Some(ref glob) = result.ref_coverage_glob {
        info!("Ref coverage pattern: {}", glob.display());
    }
    if let Some(ref dir) = result.binary_coverage_dir {
        info!("Binary coverage directory: {}", dir.display());
    }
    info!(
        "Total written: {} observations, {} ref intervals",
        result.total_observations, result.total_ref_intervals
    );

    // Sample names come from each gVCF's own header column 10 — the same thing the C++ CLI
    // uses — collected by discovery, which already parses every header and aborts if any
    // sample fails to read, so the vector is 1:1 with the observation column space
    // (`sample_idx == path_idx`). The file-stem fallback only applies when the BED yielded
    // no regions, i.e. discovery never opened a file; `file_stem()` strips one extension, so
    // it leaves the `.g.vcf` of a `.g.vcf.gz` in the name and is a last resort, not a default.
    let sample_ids: Vec<std::sync::Arc<str>> = if result.sample_names.is_empty() {
        warn!("Discovery processed no regions; falling back to gvcf-list filenames for sample names");
        glnexus_core::region::load_sample_ids(args.gvcf_list()?)?
    } else {
        result.sample_names.clone()
    };

    // Load ref coverage from binary or Parquet files
    let (ref_coverage, binary_coverage_dir) = if let Some(ref binary_dir) =
        result.binary_coverage_dir
    {
        info!("Binary coverage available at: {}", binary_dir.display());
        // Don't load into memory - genotyper will use CoverageStore directly
        (
            glnexus_core::types::RegionRefCoverage::new(),
            Some(binary_dir.clone()),
        )
    } else {
        info!("Loading ref_coverage from Parquet files for genotyping...");
        let cov =
            glnexus_storage::load_ref_coverage_from_parquet(&result.output_dir, &sample_ids)?;
        (cov, None)
    };

    // Load observations into unified sites — unless the streaming genotyper is active,
    // which loads per-bucket in Stage 3. Preserved verbatim from main()'s streaming branch
    // so `--streaming --genotyper load-all` (and --skip-genotyping) keep loading here.
    let mut sites = result.sites;
    if !args.genotyper_is_streaming() {
        info!("Loading observations from Parquet files...");
        let obs_loaded = glnexus_storage::load_observations_into_sites(
            &result.output_dir,
            &mut sites,
            &sample_ids,
            args.debug_ad_gate.as_deref(),
            true, // load-all path: populate sample_genotypes for an()/sample_count()
        )?;
        info!(
            "Loaded {} observations into {} unified sites",
            obs_loaded,
            sites.len()
        );
    } else {
        info!("Streaming genotyper active — deferring observation load to Stage 3");
    }

    let mut store = UnifiedAlleleStore::new(regions.clone());
    store.load_sites(sites)?;

    Ok(DiscoveryArtifacts {
        store,
        ref_coverage,
        sample_ids,
        binary_coverage_dir,
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_columnar_genotyper(
    binary_coverage_dir: &Option<std::path::PathBuf>,
    ref_coverage: glnexus_core::types::RegionRefCoverage,
    sample_ids: &[std::sync::Arc<str>],
    genotyper_config: GenotyperConfig,
    chrom_id: u32,
    num_samples: usize,
    emit_provenance: bool,
    trace_positions: std::collections::HashSet<u64>,
) -> anyhow::Result<ColumnarGenotyper> {
    // Use per-sample coverage if available (memory-efficient, no merge), otherwise fall back to in-memory
    let genotyper = if let Some(binary_dir) = binary_coverage_dir {
        info!("Using per-sample coverage store (memory-mapped, O(log n) queries)...");
        let coverage_store = glnexus_storage::PerSampleCoverageStore::open(binary_dir)?;
        info!("Opened per-sample coverage store at {}", binary_dir.display());

        // Pre-warm the coverage cache to avoid lock contention during parallel genotyping
        let prewarm_start = Instant::now();
        let cached = coverage_store.prewarm_cache(chrom_id, num_samples as u32)?;
        info!(
            "Pre-warmed coverage cache: {} readers in {:.2}s",
            cached,
            prewarm_start.elapsed().as_secs_f64()
        );

        ColumnarGenotyper::with_per_sample_coverage(
            coverage_store,
            chrom_id,
            sample_ids.to_vec(),
            genotyper_config,
        )
        .with_provenance(emit_provenance)
        .with_trace_positions(trace_positions)
    } else {
        ColumnarGenotyper::new(ref_coverage, sample_ids.to_vec(), genotyper_config)
            .with_provenance(emit_provenance)
            .with_trace_positions(trace_positions)
    };
    Ok(genotyper)
}

/// Read newline-separated 0-based site starts from `path` into a set. Blank lines
/// are skipped; a non-numeric line is a hard error (`--trace-positions` is a debug
/// flag and a typo there should surface, not silently empty the set).
fn load_trace_positions(path: &std::path::Path) -> anyhow::Result<std::collections::HashSet<u64>> {
    let contents = fs::read_to_string(path)
        .with_context(|| format!("Failed to read trace positions file: {}", path.display()))?;
    let mut positions = std::collections::HashSet::new();
    for line in contents.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let pos: u64 = trimmed
            .parse()
            .with_context(|| format!("Invalid 0-based position in {}: {:?}", path.display(), trimmed))?;
        positions.insert(pos);
    }
    Ok(positions)
}


/// Split `total` shards across intervals in proportion to `weights`, largest-remainder.
///
/// Every interval gets at least one shard — a zero-shard interval would be silently dropped from
/// the output, which is the failure mode this whole multi-interval path exists to avoid. Callers
/// must therefore ensure `total >= weights.len()`.
fn allocate_shards(weights: &[u64], total: usize) -> Vec<usize> {
    let n = weights.len();
    if n == 0 {
        return Vec::new();
    }
    let sum: u64 = weights.iter().sum();
    // All-zero weights (an empty BED against an empty density) would make every share NaN;
    // fall back to an even split so the output is still a valid partition.
    if sum == 0 {
        let mut out = vec![total / n; n];
        for slot in out.iter_mut().take(total % n) {
            *slot += 1;
        }
        return out;
    }
    // Reserve one shard per interval, then distribute the remainder proportionally.
    let spare = total - n;
    let mut out = vec![1usize; n];
    let mut remainders: Vec<(f64, usize)> = Vec::with_capacity(n);
    let mut handed = 0usize;
    for (index, weight) in weights.iter().enumerate() {
        let exact = (*weight as f64) * (spare as f64) / (sum as f64);
        let whole = exact.floor() as usize;
        out[index] += whole;
        handed += whole;
        remainders.push((exact - exact.floor(), index));
    }
    remainders.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (_, index) in remainders.into_iter().take(spare - handed) {
        out[index] += 1;
    }
    out
}

/// `--split-regions`: emit `shards` region BEDs partitioning the input BED's intervals.
///
/// Output contract is `split_region.py`'s, so the Nextflow module swaps one for the other:
/// `region_NNNN.bed` files (one `chrom\tstart\tend` line each) plus an
/// `idx\tchrom\tstart\tend\tpath` line per region on stdout. What differs is WHERE the cuts
/// fall — on equal site counts when `--split-density` is given, on equal base pairs otherwise.
fn run_split_regions(args: &CliArgs, shards: usize) -> Result<()> {
    let regions = RegionSet::from_bed(&args.bed)
        .with_context(|| format!("Failed to load BED file: {}", args.bed.display()))?;
    let Some(first) = regions.regions.first() else {
        bail!("{} contains no intervals", args.bed.display());
    };
    // Multiple intervals are how a caller excises a centromere or heterochromatic block: without
    // it the splitter must swallow that dead span into one region to reach its site quota, which
    // on chr1 produces an 18 Mb region against a ~260 kb median. varoco is single-chromosome by
    // design, so intervals spanning more than one chromosome are a mistake, not a feature.
    if let Some(other) = regions
        .regions
        .iter()
        .find(|region| region.chrom != first.chrom)
    {
        bail!(
            "--split-regions needs all BED intervals on ONE chromosome, but {} mixes {} and {}",
            args.bed.display(),
            first.chrom,
            other.chrom
        );
    }
    let chrom = first.chrom.clone();
    if shards < regions.regions.len() {
        bail!(
            "--split-regions {shards} is fewer than the {} intervals in {}; each interval needs \
             at least one shard",
            regions.regions.len(),
            args.bed.display()
        );
    }
    let region = first;

    let density = match &args.split_density {
        Some(path) => {
            let (density, source_chrom) =
                glnexus_storage::region_split::load_density_labeled(path)
                    .with_context(|| format!("Failed to read density from {}", path.display()))?;
            // A parquet source carries only a numeric `chrom_id`, not a name, so
            // `source_chrom` is `None` there — nothing to check. A map's declared `chrom=` is
            // real provenance, and checking it here is exactly what would have caught a chr21
            // map merged in under a chr19 BED before it silently degraded 180 shards into an
            // equal-bp split while reporting success.
            if let Some(source_chrom) = &source_chrom
                && source_chrom != &region.chrom
            {
                bail!(
                    "{} declares chrom={source_chrom} but --bed {} is {}",
                    path.display(),
                    args.bed.display(),
                    region.chrom
                );
            }
            // The other way this goes wrong silently, and the only way for a source with no
            // chrom label to check (a parquet, or a map correctly labelled but missing the
            // tile that covers this BED): sites somewhere in the map, but none inside this
            // region's range. Left unchecked, split_equal_work's `total == 0` branch treats
            // "zero in range" identically to "genuinely empty" and falls back to equal-bp
            // without a word.
            let in_range: u64 = regions
                .regions
                .iter()
                .map(|region| density.sites_in_range(region.start, region.end))
                .sum();
            if density.total_sites() > 0 && in_range == 0 {
                bail!(
                    "{} declares {} site(s) but none fall inside any of --bed {}'s {} \
                     interval(s) on {}; the density source likely covers the wrong chromosome, \
                     or (for a tiled map) is missing the tile(s) covering them",
                    path.display(),
                    density.total_sites(),
                    args.bed.display(),
                    regions.regions.len(),
                    chrom
                );
            }
            eprintln!(
                "density from {}: {} sites; cutting {shards} shards on equal site counts",
                path.display(),
                density.total_sites()
            );
            density
        }
        None => {
            eprintln!(
                "WARNING: --split-density not given: falling back to an equal-BASE-PAIR split. \
                 At scale this is badly unbalanced (measured 2.98x spread in sites per region on \
                 a full chr21/80k run at 180 shards)."
            );
            glnexus_storage::region_split::SiteDensity::default()
        }
    };

    // Allocate the shard budget across intervals in proportion to the work each holds — sites
    // when a density source is given, base pairs otherwise — then split each interval on its own
    // share. Largest-remainder so the parts sum to exactly `shards`; every interval gets at
    // least one, which is why `shards >= intervals` is checked above.
    let weights: Vec<u64> = regions
        .regions
        .iter()
        .map(|region| {
            let sites = density.sites_in_range(region.start, region.end);
            if density.total_sites() > 0 {
                sites
            } else {
                region.end.saturating_sub(region.start)
            }
        })
        .collect();
    let allocation = allocate_shards(&weights, shards);
    let parts: Vec<(u64, u64)> = regions
        .regions
        .iter()
        .zip(&allocation)
        .flat_map(|(region, count)| density.split_equal_work(region.start, region.end, *count))
        .collect();
    if regions.regions.len() > 1 {
        eprintln!(
            "{} intervals; shards allocated {:?}",
            regions.regions.len(),
            allocation
        );
    }

    // A density split can ask for more shards than the map can resolve. When the next
    // density boundary would not advance past the cursor, split_equal_work's
    // `max(cursor + 1)` clamp emits a width-1 region — the splitter reporting it had no
    // span left to give. That is exact; "does this region hold sites" is NOT computable
    // here, because the map is a 16 kb histogram with no site positions and a 1-bp region
    // is indistinguishable from its 16,383-bp neighbour inside the same window.
    // Warn rather than fail: the split is still an exact partition, just a wasteful one.
    if args.split_density.is_some() {
        let degenerate = parts.iter().filter(|(lo, hi)| hi - lo == 1).count();
        if degenerate > 0 {
            let occupied = density.windows().filter(|(_, count)| *count > 0).count();
            let mut largest = shards;
            while largest > regions.regions.len().max(1) {
                largest -= 1;
                let trial_alloc = allocate_shards(&weights, largest);
                let clean = regions
                    .regions
                    .iter()
                    .zip(&trial_alloc)
                    .flat_map(|(region, count)| {
                        density.split_equal_work(region.start, region.end, *count)
                    })
                    .all(|(lo, hi)| hi - lo > 1);
                if clean {
                    break;
                }
            }
            eprintln!(
                "WARNING: {shards} shards over {occupied} occupied {} bp windows left \
                 {degenerate} region(s) with a 1 bp span; those jobs will be provisioned \
                 and do effectively nothing. Use --split-regions {largest} or fewer, or \
                 widen the BED.",
                glnexus_storage::region_split::WINDOW_WIDTH
            );
        }
    }

    fs::create_dir_all(&args.split_out_dir).with_context(|| {
        format!(
            "Failed to create split output directory: {}",
            args.split_out_dir.display()
        )
    })?;
    for (index, (start, end)) in parts.iter().enumerate() {
        let path = args.split_out_dir.join(format!("region_{index:04}.bed"));
        fs::write(&path, format!("{chrom}\t{start}\t{end}\n"))
            .with_context(|| format!("Failed to write {}", path.display()))?;
        println!("{index}\t{chrom}\t{start}\t{end}\t{}", path.display());
    }
    eprintln!("wrote {} region BEDs to {}", parts.len(), args.split_out_dir.display());
    Ok(())
}

/// `--density-map`: sum one or more density sources into a compact map and exit.
///
/// The written map's chromosome name comes from the BED because a store's
/// `unified_sites.parquet` carries only a numeric `chrom_id`, and varoco is
/// single-chromosome by design so the BED's chromosome is unambiguous. A map
/// source, unlike a store, declares its own `chrom=` in its header — real
/// provenance rather than a guess — so each map source is cross-checked against
/// the BED's chromosome and rejected on mismatch, rather than silently trusting
/// the BED for sources that already know better.
fn run_density_map(args: &CliArgs, out: &Path) -> Result<()> {
    if args.from_store.is_empty() {
        bail!("--density-map requires at least one --from-store");
    }
    let regions = RegionSet::from_bed(&args.bed)
        .with_context(|| format!("Failed to load BED file: {}", args.bed.display()))?;
    let Some(region) = regions.regions.first() else {
        bail!("{} contains no intervals", args.bed.display());
    };

    let mut merged = glnexus_storage::region_split::SiteDensity::default();
    for source in &args.from_store {
        let (density, source_chrom) =
            glnexus_storage::region_split::load_density_labeled(source)
                .with_context(|| format!("Failed to read density from {}", source.display()))?;
        // A parquet source has no chrom in the file to check — only a numeric chrom_id — so
        // `source_chrom` is `None` there and this is simply skipped for that source.
        if let Some(source_chrom) = &source_chrom
            && source_chrom != &region.chrom
        {
            bail!(
                "{} declares chrom={source_chrom} but --bed {} is {}",
                source.display(),
                args.bed.display(),
                region.chrom
            );
        }
        eprintln!("  + {} ({} sites)", source.display(), density.total_sites());
        merged.merge(&density);
    }

    // Mirrors run_split_regions's create_dir_all for --split-out-dir: the README's own recipe
    // writes into `density_maps/`, a directory nothing else creates, so a fresh clone must not
    // require the operator to `mkdir` it by hand first.
    if let Some(parent) = out.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).with_context(|| {
            format!("Failed to create directory for density map: {}", parent.display())
        })?;
    }
    merged.write_map(out, &region.chrom, None)?;
    eprintln!(
        "wrote {} for {}: {} sites across {} non-empty {} bp windows, from {} source(s)",
        out.display(),
        region.chrom,
        merged.total_sites(),
        merged.windows().filter(|(_, count)| *count > 0).count(),
        glnexus_storage::region_split::WINDOW_WIDTH,
        args.from_store.len()
    );
    Ok(())
}

#[tokio::main]
async fn main() -> Result<()> {
    let args = CliArgs::parse();
    args.reject_unimplemented_flags()?;
    glnexus_storage::set_producer_version(concat!("varoco ", env!("VAROCO_BUILD_VERSION")));

    // Dispatched before logging is initialized, not just before input loading: the tracing
    // subscriber writes to stdout, and `--split-regions` inherits split_region.py's contract
    // that stdout carries ONLY the tab-separated region lines. Its own diagnostics go to
    // stderr. Splitting also needs neither the gVCF list nor a thread pool.
    if let Some(shards) = args.split_regions {
        return run_split_regions(&args, shards);
    }

    // Same reasoning as --split-regions above: dispatched before init_logging so the tracing
    // subscriber's stdout writes cannot interleave with the mode's own output, and because
    // neither the gVCF list nor a thread pool is needed to sum histograms.
    if let Some(out) = args.density_map.clone() {
        return run_density_map(&args, &out);
    }

    // Initialize logging
    init_logging(args.verbose);

    info!("GLnexus-Rust v{}", env!("VAROCO_BUILD_VERSION"));

    // Needs neither the gVCF list, the BED nor a local output dir.
    if let Some(region_list) = &args.splice_regions_s3 {
        return s3_splice::run_splice_regions_s3(&args, region_list);
    }

    // Checked before ingest, which alone runs 10-20 min at 80k: an explicit budget is not clamped
    // to the container, so an impossible one otherwise surfaces only as a Phase-G OOM kill.
    if let Some(gb) = args.mem_gbytes.filter(|_| args.genotyper_is_streaming()) {
        glnexus_storage::check_memory_budget(gb.saturating_mul(1024 * 1024 * 1024))?;
    }

    // Load inputs
    let start = Instant::now();

    info!("Loading gVCF list from: {}", args.gvcf_list()?.display());
    let gvcf_list = args.gvcf_list()?;
    let vcf_paths = load_gvcf_list(gvcf_list)
        .with_context(|| format!("Failed to load gVCF list: {}", gvcf_list.display()))?;
    info!("Loaded {} gVCF paths", vcf_paths.len());

    info!("Loading BED regions from: {}", args.bed.display());
    let regions = RegionSet::from_bed(&args.bed)
        .with_context(|| format!("Failed to load BED file: {}", args.bed.display()))?;
    info!(
        "Loaded {} regions covering {} bp",
        regions.regions.len(),
        regions.total_bp()
    );

    // Create output directory
    fs::create_dir_all(&args.output_dir).with_context(|| {
        format!(
            "Failed to create output directory: {}",
            args.output_dir.display()
        )
    })?;

    // Region-sharding modes (mutually exclusive with the normal full pipeline).
    if let Some(filtered_dir) = &args.splice_regions {
        return sharding::run_splice_regions(&args, filtered_dir);
    }
    if args.assemble {
        return sharding::run_assemble(&args);
    }
    if let Some(shard_id) = args.shard_id {
        return sharding::run_shard_genotyping(&args, shard_id);
    }
    if let Some(n_shards) = args.shards {
        return sharding::run_partition(&args, n_shards);
    }

    // Build configurations
    let unifier_config = args.to_unifier_config()?;
    let runtime_config = args.to_runtime_config();
    let genotyper_config = args.to_genotyper_config();

    info!("Configuration:");
    info!("  Database mode: {}", runtime_config.db_mode);
    info!("  Threads: {}", runtime_config.threads);
    info!("  Memory limit: {} GB", args.memory_limit_gb);
    info!("  min_AQ1: {}", unifier_config.min_aq1);
    info!("  min_AQ2: {}", unifier_config.min_aq2);
    info!("  min_GQ: {}", unifier_config.min_gq);
    info!("  min_copy_number: {}", unifier_config.min_copy_number);
    info!("  drop_filtered: {}", unifier_config.drop_filtered);
    info!("  required_dp: {}", genotyper_config.required_dp);
    info!("  skip_genotyping: {}", args.skip_genotyping);
    info!("  streaming_buffer_size: {}", args.streaming_buffer_size);

    // Initialize rayon thread pool
    rayon::ThreadPoolBuilder::new()
        .num_threads(runtime_config.threads)
        .build_global()
        .context("Failed to initialize thread pool")?;

    // Database path for persistence
    let parquet_path = args.output_dir.join("unified_sites.parquet");
    let db_exists = parquet_path.exists();

    use glnexus_core::types::RegionRefCoverage;

    // Handle database mode
    // Returns (store, ref_coverage, sample_ids, binary_coverage_dir)
    let (mut store, ref_coverage, sample_ids, binary_coverage_dir) = match runtime_config.db_mode {
        DatabaseMode::Reuse => {
            // Reuse existing streaming discovery output without re-running discovery
            if !db_exists {
                bail!(
                    "Database mode is 'reuse' but no existing database found at: {}",
                    parquet_path.display()
                );
            }
            info!("Reusing existing database from: {}", parquet_path.display());

            // Load unified sites directly (sync, no DataFusion)
            let mut sites = glnexus_storage::load_unified_sites_sync(&parquet_path)?;

            // Try to load sample names from sample_map.parquet, fall back to gvcf-list
            let sample_map_path = args.output_dir.join("sample_map.parquet");
            let sample_ids: Vec<std::sync::Arc<str>> = if sample_map_path.exists() {
                info!("Loading sample names from: {}", sample_map_path.display());
                glnexus_storage::load_sample_names_from_parquet(&sample_map_path)?
            } else {
                info!("No sample_map.parquet found, using gvcf-list for sample names");
                vcf_paths.iter()
                    .filter_map(|p| std::path::Path::new(p).file_stem())
                    .filter_map(|s| s.to_str())
                    .map(std::sync::Arc::from)
                    .collect()
            };
            info!("Found {} samples", sample_ids.len());

            // Check for binary coverage directory
            let coverage_dir = args.output_dir.join("coverage");
            let binary_cov_dir = if coverage_dir.exists() {
                info!("Found binary coverage directory: {}", coverage_dir.display());
                Some(coverage_dir)
            } else {
                warn!("No binary coverage directory found, genotyping may be limited");
                None
            };

            // Load observations into unified sites
            // Check if any observation files exist
            let has_obs_files = std::fs::read_dir(&args.output_dir)?
                .filter_map(|e| e.ok())
                .any(|e| e.file_name().to_string_lossy().starts_with("observations_"));

            if has_obs_files && !args.genotyper_is_streaming() {
                info!("Loading observations from Parquet files...");
                let obs_loaded = glnexus_storage::load_observations_into_sites(
                    &args.output_dir,
                    &mut sites,
                    &sample_ids,
                    args.debug_ad_gate.as_deref(),
                    true, // load-all path: populate sample_genotypes for an()/sample_count()
                )?;
                info!("Loaded {} observations into {} unified sites", obs_loaded, sites.len());
            } else if args.genotyper_is_streaming() {
                info!("Streaming genotyper active — deferring observation load to Stage 3");
            } else {
                warn!("No observation files found in {}", args.output_dir.display());
            }

            // Rebuild store with observations loaded
            let mut store = UnifiedAlleleStore::new(regions.clone());
            store.load_sites(sites)?;

            (store, RegionRefCoverage::new(), sample_ids, binary_cov_dir)
        }
        DatabaseMode::Truncate => {
            // Truncate existing database and create fresh
            if db_exists {
                info!("Truncating existing database: {}", parquet_path.display());
            }

            // Streaming discovery is the ONLY discovery path; it is shared with the
            // region-sharding Phase-2 driver (see discover_streaming).
            let artifacts = discover_streaming(&args)?;
            let DiscoveryArtifacts {
                store,
                ref_coverage,
                sample_ids,
                binary_coverage_dir,
            } = artifacts;
            (store, ref_coverage, sample_ids, binary_coverage_dir)
        }
    };

    // Stage 3: Genotype calling
    let columnar_genotypes_path = args.output_dir.join("genotypes_columnar.parquet");

    if !args.skip_genotyping && !sample_ids.is_empty() {
        let genotype_start = Instant::now();
        // Note: do NOT clone the sites here. The streaming branch operates on
        // `store.sites()`/`sites_mut()` directly, and the load-all branch iterates
        // `store.sites().chunks(..)` by reference — neither needs an owned copy, and
        // a `to_vec()` of 20–50M sites (each carrying a `unification` HashMap) is a
        // tens-of-GB transient spike before genotyping even starts.
        let total_sites = store.sites().len();
        let num_samples = sample_ids.len();
        let total_genotypes = total_sites * num_samples;

        // Debug-only decision-replay trace. Empty set (flag absent) = no overhead,
        // byte-identical output, and NO trace file written. Accumulates across the
        // per-bucket / per-batch genotyping loops; flushed once after the loop.
        let trace_positions = match &args.trace_positions {
            Some(path) => load_trace_positions(path)?,
            None => std::collections::HashSet::new(),
        };
        let emit_trace = !trace_positions.is_empty();
        let mut collected_traces: Vec<glnexus_core::trace::GenotypeTrace> = Vec::new();

        {
            // === COLUMNAR GENOTYPER (parallel, direct Arrow output) ===
            // Process sites in batches aligned with row groups to bound memory usage
            // For 2M sites × 50k samples: processes ~2GB per batch instead of 400GB total
            const ROW_GROUP_SIZE: usize = 10_000;

            let num_batches = total_sites.div_ceil(ROW_GROUP_SIZE);
            info!(
                "Starting columnar genotyping: {} sites x {} samples = {} genotypes ({} batches of {} sites)",
                total_sites, num_samples, total_genotypes, num_batches, ROW_GROUP_SIZE
            );

            // Get chrom_id from regions (assuming single region processing)
            let chrom_id = regions.chrom_to_id.values().next().copied().unwrap_or(0);

            if matches!(args.genotyper, CliGenotyperMode::Streaming) {
                // === STREAMING GENOTYPER (Phase P partition + Phase G stream) ===
                use parquet::arrow::ArrowWriter;
                use parquet::basic::{Compression, ZstdLevel};
                use parquet::file::properties::WriterProperties;

                // Captured before the move into build_columnar_genotyper below: gates whether the
                // format_fields.parquet sidecar writer is constructed further down. Driven by
                // `--liftover-fields`, which `varoco-nf` sets by DEFAULT (`liftover_fields =
                // true`), so this is the live production path — not the dead one an older comment
                // here described from before the flag was wired.
                let liftover_enabled = genotyper_config.liftover;

                let genotyper = build_columnar_genotyper(
                    &binary_coverage_dir, ref_coverage, &sample_ids,
                    genotyper_config, chrom_id, num_samples, args.debug_provenance,
                    trace_positions.clone(),
                )?;

                // Derive the bucket size from the memory budget (default: available RAM,
                // clamped to the cgroup limit — see available_system_memory_bytes).
                let budget_bytes = match args.mem_gbytes {
                    Some(g) => g.saturating_mul(1024 * 1024 * 1024),
                    None => {
                        let available = glnexus_storage::available_system_memory_bytes();
                        glnexus_storage::check_memory_budget(available)?;
                        available
                    }
                };
                // resident_buckets=2: the prefetch keeps bucket b's record_views resident
                // (being genotyped) while bucket b+1's load builds its own — two buckets live.
                // Width-aware bucket boundaries: with liftover on, dense multiallelic sites (PL
                // width ~K²/cell) get proportionally smaller buckets so peak memory stays within
                // budget; with liftover off this is the exact old uniform equal-stride bucketing.
                let bucket_starts = glnexus_storage::derive_bucket_boundaries(
                    budget_bytes, store.sites(), num_samples, 2, liftover_enabled,
                );
                let num_buckets_est = bucket_starts.len().saturating_sub(1);
                info!(
                    "Streaming memory budget {:.1} GiB → {} width-aware buckets ({} samples, liftover={})",
                    budget_bytes as f64 / 1_073_741_824.0,
                    num_buckets_est, num_samples, liftover_enabled,
                );

                // Phase P: partition observations into coordinate buckets.
                let bucket_dir = args.output_dir.join("obs_buckets");
                let partition_start = Instant::now();
                let buckets = glnexus_storage::partition_observations(
                    &args.output_dir, store.sites(), &bucket_starts, &bucket_dir,
                )?;
                info!(
                    "Phase P: partitioned observations into {} buckets in {:.2}s",
                    buckets.num_buckets(), partition_start.elapsed().as_secs_f64()
                );

                // Phase G: load one bucket, genotype, cache stats, free, advance.
                let zstd_level = ZstdLevel::try_new(args.zstd_level)
                    .unwrap_or_else(|_| {
                        eprintln!("Warning: Invalid ZSTD level {}, using default 3", args.zstd_level);
                        ZstdLevel::try_new(3).unwrap()
                    });
                // Row groups are closed by run_phaseg_pipeline (--row-group-mib), not by a
                // writer row cap.
                let props = WriterProperties::builder()
                    .set_compression(Compression::ZSTD(zstd_level))
                    .set_dictionary_enabled(true)
                    .set_key_value_metadata(glnexus_storage::producer_metadata())
                    .build();

                // The AD sidecar (Stage 2a liftover fields) shares the primary writer's row-group
                // sizing so `format_fields.parquet`'s row groups line up 1:1 with
                // `genotypes_columnar.parquet`'s — the export-time zip (later stage) depends on
                // that alignment. Cloned (not moved) so both writers see identical properties;
                // `None` when liftover is disabled — byte-identical to the pre-sidecar pipeline.
                let sidecar_writer = if liftover_enabled {
                    let sidecar_path = args.output_dir.join("format_fields.parquet");
                    let sidecar_file = File::create(&sidecar_path).with_context(|| {
                        format!("Failed to create {}", sidecar_path.display())
                    })?;
                    let writer = ArrowWriter::try_new(
                        sidecar_file,
                        glnexus_genotyper::columnar_genotyper::sidecar_schema(num_samples),
                        Some(props.clone()),
                    )
                    .context("Failed to create sidecar parquet writer")?;
                    Some(writer)
                } else {
                    None
                };

                let file = File::create(&columnar_genotypes_path)
                    .with_context(|| format!("Failed to create {}", columnar_genotypes_path.display()))?;
                let schema = genotyper.schema();
                let writer = ArrowWriter::try_new(file, schema, Some(props))
                    .context("Failed to create parquet writer")?;

                // Build contiguous bucket descriptors over the global site array, then drive
                // them through the shared Phase-G pipeline (the prefetch + reclaimer live there).
                // `descriptors` borrows `buckets`; `store.sites_mut()` borrows `store` — separate
                // objects, so the two borrows do not conflict.
                let descriptors: Vec<phaseg_loop::BucketRange> = (0..buckets.num_buckets())
                    .map(|b| {
                        let (lo, hi) = buckets.site_range(b);
                        phaseg_loop::BucketRange { lo, hi, paths: buckets.paths(b) }
                    })
                    .collect();
                let trace_sink = if emit_trace {
                    Some(&mut collected_traces)
                } else {
                    None
                };
                let (an_per_site, sc_per_site) = phaseg_loop::run_phaseg_pipeline(
                    store.sites_mut(),
                    &descriptors,
                    &sample_ids,
                    &genotyper,
                    writer,
                    sidecar_writer,
                    args.row_group_bytes(),
                    trace_sink,
                )?;
                store.set_site_stats_cache(an_per_site, sc_per_site);

                let genotype_time = genotype_start.elapsed();
                info!(
                    "Streaming genotyping complete: {} sites in {:.2}s ({:.0} sites/sec, {:.0} cells/sec)",
                    total_sites, genotype_time.as_secs_f64(),
                    total_sites as f64 / genotype_time.as_secs_f64(),
                    total_genotypes as f64 / genotype_time.as_secs_f64(),
                );

                let sample_map_path = args.output_dir.join("sample_map.parquet");
                save_sample_map(&sample_map_path, genotyper.sample_ids())?;
            } else {
                // === LOAD-ALL COLUMNAR GENOTYPER (reference oracle; pre-streaming path) ===
                // The AD sidecar (format_fields.parquet) is only wired through the streaming
                // Phase-G pipeline (run_phaseg_pipeline); the load-all path has no sidecar writer
                // to feed. `--liftover-fields` is now live (and the nf default), so this DOES
                // fire on `--liftover-fields --genotyper load-all`: it fails loudly rather than
                // silently computing AD and discarding it.
                anyhow::ensure!(
                    !genotyper_config.liftover,
                    "--liftover-fields requires the streaming genotyper (--genotyper streaming); \
                     it is not supported with --genotyper load-all"
                );
                let genotyper = build_columnar_genotyper(
                    &binary_coverage_dir, ref_coverage, &sample_ids,
                    genotyper_config, chrom_id, num_samples, args.debug_provenance,
                    trace_positions.clone(),
                )?;

                // Write columnar genotypes directly to parquet with batched processing
                // Always write output, even in reuse mode (useful for testing algorithm changes)
                {
                    use parquet::arrow::ArrowWriter;
                    use parquet::basic::{Compression, ZstdLevel};
                    use parquet::file::properties::WriterProperties;

                    let file = File::create(&columnar_genotypes_path)
                        .with_context(|| format!("Failed to create {}", columnar_genotypes_path.display()))?;

                    // Optimized for both storage and extraction:
                    // - ZSTD level: Configurable (1-22), lower = faster decompression
                    // - Row group size aligned with batch size for efficient region queries
                    // - Dictionary encoding: Auto-enabled for low-cardinality columns
                    let zstd_level = ZstdLevel::try_new(args.zstd_level)
                        .unwrap_or_else(|_| {
                            eprintln!("Warning: Invalid ZSTD level {}, using default 3", args.zstd_level);
                            ZstdLevel::try_new(3).unwrap()
                        });
                    let props = WriterProperties::builder()
                        .set_compression(Compression::ZSTD(zstd_level))
                        .set_max_row_group_row_count(Some(ROW_GROUP_SIZE))
                        .set_dictionary_enabled(true)
                        .set_key_value_metadata(glnexus_storage::producer_metadata())
                        .build();

                    // Get schema upfront (doesn't require sites)
                    let schema = genotyper.schema();
                    let mut writer = ArrowWriter::try_new(file, schema, Some(props))
                        .context("Failed to create parquet writer")?;

                    // Process sites in batches, writing each batch immediately to bound memory
                    // Each batch becomes one row group, enabling efficient range queries
                    for (batch_idx, site_chunk) in store.sites().chunks(ROW_GROUP_SIZE).enumerate() {
                        let batch = if emit_trace {
                            let (batch, mut chunk_traces) = genotyper
                                .genotype_sites_to_batch_with_traces(site_chunk, glnexus_storage::DEFAULT_SAMPLES_PER_BLOCK)
                                .context("Failed to create columnar genotype batch")?;
                            collected_traces.append(&mut chunk_traces);
                            batch
                        } else {
                            genotyper.genotype_sites_to_batch(site_chunk)
                                .context("Failed to create columnar genotype batch")?
                        };
                        writer.write(&batch).context("Failed to write batch")?;

                        if (batch_idx + 1) % 10 == 0 || batch_idx == num_batches - 1 {
                            let progress = (batch_idx + 1) * 100 / num_batches;
                            let sites_done = ((batch_idx + 1) * ROW_GROUP_SIZE).min(total_sites);
                            info!(
                                "Genotyping progress: {}/{} batches ({}%), {} sites",
                                batch_idx + 1, num_batches, progress, sites_done
                            );
                        }
                    }

                    writer.close().context("Failed to close writer")?;

                    let genotype_time = genotype_start.elapsed();
                    let sites_per_sec = total_sites as f64 / genotype_time.as_secs_f64();
                    let genotypes_per_sec = total_genotypes as f64 / genotype_time.as_secs_f64();
                    let file_size = fs::metadata(&columnar_genotypes_path)
                        .map(|m| m.len())
                        .unwrap_or(0);

                    info!(
                        "Genotyping complete: {} sites in {:.2}s ({:.0} sites/sec, {:.0} cells/sec)",
                        total_sites,
                        genotype_time.as_secs_f64(),
                        sites_per_sec,
                        genotypes_per_sec
                    );
                    info!(
                        "Saved columnar genotypes to {} ({} bytes, {} row groups, ZSTD level {})",
                        columnar_genotypes_path.display(),
                        file_size,
                        num_batches,
                        args.zstd_level,
                    );

                    // Also save sample name mapping
                    let sample_map_path = args.output_dir.join("sample_map.parquet");
                    save_sample_map(&sample_map_path, genotyper.sample_ids())?;
                }
            }

            // Debug-only: flush the decision-replay sidecar. Only written when
            // --trace-positions was given (emit_trace); absent flag = no file.
            if emit_trace {
                let trace_path = args.output_dir.join("genotype_trace.jsonl");
                let mut trace_buf = String::with_capacity(collected_traces.len() * 256);
                for trace in &collected_traces {
                    trace_buf.push_str(&trace.to_json_line());
                    trace_buf.push('\n');
                }
                fs::write(&trace_path, trace_buf)
                    .with_context(|| format!("Failed to write {}", trace_path.display()))?;
                info!(
                    "Wrote {} decision traces to {}",
                    collected_traces.len(),
                    trace_path.display()
                );
            }
        }
    } else if args.skip_genotyping {
        info!("Skipping genotyping stage (--skip-genotyping)");
    } else {
        warn!("Skipping genotyping: no sample ref coverage available");
    }

    // Save unified sites (skip for reuse mode)
    if runtime_config.db_mode != DatabaseMode::Reuse {
        store.save_parquet(&parquet_path)?;
        info!("Saved unified sites to: {}", parquet_path.display());
    }

    // Reclaim genotyping scratch only when the caller opted in AND the deliverable exists.
    // Guarding on the file's presence means a discovery-only or skip-genotyping run (which
    // never wrote it) is a silent no-op rather than a precondition error. The path is
    // re-derived inline (not the earlier `columnar_genotypes_path` local) so this block is
    // independent of that variable's scope.
    if args.cleanup_intermediates
        && args.output_dir.join("genotypes_columnar.parquet").exists()
    {
        cleanup::cleanup_intermediates(&args.output_dir, cleanup::CleanupScope::Normal)?;
    }

    // Summary stats
    let summary = store.summary_stats()?;
    info!("Summary:");
    info!("  Total sites: {}", summary.total_sites);
    info!("  Total ALT alleles: {}", summary.total_alt_alleles);
    info!("  Max alleles per site: {}", summary.max_alleles_per_site);
    info!("  Median allele length: {}", summary.median_allele_length);

    let total_time = start.elapsed();
    info!("Complete! Total time: {:.2}s", total_time.as_secs_f64());

    Ok(())
}

/// Print streaming discovery pipeline statistics
fn print_streaming_discovery_stats(result: &glnexus_discovery::StreamingDiscoveryResult) {
    info!("Streaming Discovery Statistics:");
    info!("  Samples processed: {}", result.stats.samples_processed);
    info!("  Records processed: {}", result.stats.records_processed);
    info!("  Alleles discovered: {}", result.stats.alleles_discovered);
    info!(
        "  Alleles after merge: {}",
        result.stats.alleles_after_merge
    );
    info!(
        "  Alleles after filter: {}",
        result.stats.alleles_after_filter
    );
    info!("  Unified sites: {}", result.stats.sites_unified);
    info!("  Processing time: {:.2}s", result.elapsed_seconds);
    info!(
        "  Performance: {:.0} records/s, {:.0} samples/s",
        result.stats.records_per_second(),
        result.stats.samples_per_second()
    );
    info!(
        "  Timing: VCF {:.2}s, merge {:.2}s, unify {:.2}s",
        result.stats.vcf_read_time,
        result.stats.allele_merge_time,
        result.stats.unification_time
    );
}

fn init_logging(verbosity: u8) {
    let level = match verbosity {
        0 => Level::INFO,
        1 => Level::DEBUG,
        _ => Level::TRACE,
    };

    let filter = EnvFilter::from_default_env()
        .add_directive(level.into())
        .add_directive("datafusion=warn".parse().unwrap())
        .add_directive("arrow=warn".parse().unwrap());

    tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_target(false)
        .init();
}

/// Save sample name mapping to parquet file
pub(crate) fn save_sample_map(path: &PathBuf, sample_ids: &[std::sync::Arc<str>]) -> Result<()> {
    use arrow::array::{StringBuilder, UInt32Builder, ArrayRef};
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;
    use parquet::arrow::ArrowWriter;
    use parquet::basic::Compression;
    use parquet::file::properties::WriterProperties;

    let schema = std::sync::Arc::new(Schema::new(vec![
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("sample_name", DataType::Utf8, false),
    ]));

    // Header sample names can collide where filenames did not (the same sample listed twice,
    // or two gVCFs sharing a header sample id). Not fatal here — but it makes the pair
    // indistinguishable by name downstream, so name it explicitly rather than letting the
    // export-time `--samples-file` ambiguity error be the first sign.
    let mut seen: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    let mut duplicates: Vec<String> = Vec::new();
    for (idx, name) in sample_ids.iter().enumerate() {
        match seen.entry(name.as_ref()) {
            std::collections::hash_map::Entry::Occupied(first) => {
                if duplicates.len() < 10 {
                    duplicates.push(format!("{} (sample_idx {} and {})", name, first.get(), idx));
                }
            }
            std::collections::hash_map::Entry::Vacant(slot) => {
                slot.insert(idx);
            }
        }
    }
    if !duplicates.is_empty() {
        let total = sample_ids.len() - seen.len();
        warn!(
            "{} of {} sample names are duplicates; first {}: {}",
            total,
            sample_ids.len(),
            duplicates.len(),
            duplicates.join(", ")
        );
    }

    let mut idx_builder = UInt32Builder::with_capacity(sample_ids.len());
    let mut name_builder = StringBuilder::with_capacity(sample_ids.len(), sample_ids.len() * 20);

    for (idx, name) in sample_ids.iter().enumerate() {
        idx_builder.append_value(idx as u32);
        name_builder.append_value(name.as_ref());
    }

    let columns: Vec<ArrayRef> = vec![
        std::sync::Arc::new(idx_builder.finish()),
        std::sync::Arc::new(name_builder.finish()),
    ];

    let batch = RecordBatch::try_new(schema.clone(), columns)
        .context("Failed to create sample map batch")?;

    let file = File::create(path)
        .with_context(|| format!("Failed to create {}", path.display()))?;

    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(Default::default()))
        .set_key_value_metadata(glnexus_storage::producer_metadata())
        .build();

    let mut writer = ArrowWriter::try_new(file, schema, Some(props))
        .context("Failed to create parquet writer")?;

    writer.write(&batch).context("Failed to write sample map")?;
    writer.close().context("Failed to close writer")?;

    info!("Saved {} sample names to {}", sample_ids.len(), path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn allocate_shards_sums_to_total_and_never_starves_an_interval() {
        // A zero-shard interval would be silently dropped from the output — the exact failure
        // this multi-interval path exists to avoid — so every interval must get at least one
        // even when its weight rounds to nothing.
        let out = allocate_shards(&[1_000_000, 1], 10);
        assert_eq!(out.iter().sum::<usize>(), 10);
        assert!(out.iter().all(|count| *count >= 1), "got {out:?}");
    }

    #[test]
    fn allocate_shards_splits_in_proportion_to_weight() {
        // chr1-shaped: a small p-arm and a large q-arm holding 3x the sites. Each side reserves
        // one shard first, so the remaining 98 — not 100 — split 1:3; the shares land within a
        // shard of the ideal 25/75 rather than exactly on it.
        let out = allocate_shards(&[250, 750], 100);
        assert_eq!(out.iter().sum::<usize>(), 100);
        assert_eq!(out, vec![26, 74]);
        assert!((out[1] as i64 - 75).abs() <= 1, "q-arm share off by >1: {out:?}");
    }

    #[test]
    fn allocate_shards_handles_all_zero_weights() {
        // An empty BED against an empty density: proportional shares are undefined, so fall
        // back to an even split rather than producing NaN shares or dropping intervals.
        let out = allocate_shards(&[0, 0, 0], 7);
        assert_eq!(out.iter().sum::<usize>(), 7);
        assert!(out.iter().all(|count| *count >= 1), "got {out:?}");
    }

    #[test]
    fn allocate_shards_one_interval_is_unchanged() {
        // The single-interval path must behave exactly as before this change.
        assert_eq!(allocate_shards(&[12_345], 180), vec![180]);
    }

    #[test]
    fn max_alleles_zero_or_one_rejected() {
        // 0 and 1 disable the per-site cap (dynamic_sites.rs gates it on `> 1`), leaving allele
        // indices unbounded -> silent u8 clamp in pack_gt. Both must be rejected.
        assert!(validate_max_alleles_per_site(0).is_err());
        assert!(validate_max_alleles_per_site(1).is_err());
    }

    #[test]
    fn max_alleles_above_packing_limit_rejected() {
        // 255 is the missing sentinel; any site index must be <= 254, so the cap must be <= 254.
        assert!(validate_max_alleles_per_site(255).is_err());
        assert!(validate_max_alleles_per_site(1000).is_err());
    }

    #[test]
    fn max_alleles_in_range_accepted() {
        for n in [2usize, 6, 32, 50, 254] {
            assert!(validate_max_alleles_per_site(n).is_ok(), "{n} should be accepted");
        }
    }

    #[test]
    fn multiple_sharding_modes_are_rejected() {
        // --shards / --shard-id / --assemble are mutually exclusive dispatch modes;
        // supplying more than one used to silently run only the top-precedence one.
        // Every pair must conflict, including --shard-id vs --assemble, which a single
        // conflicts_with on --shards would not cover.
        let base = ["varoco", "--gvcf-list", "x", "--bed", "y", "--manifest", "m"];
        let pairs: [&[&str]; 6] = [
            &["--shards", "4", "--shard-id", "1"],
            &["--shards", "4", "--assemble"],
            &["--shard-id", "1", "--assemble"],
            &["--splice-regions", "d", "--shards", "4"],
            &["--splice-regions", "d", "--shard-id", "1"],
            &["--splice-regions", "d", "--assemble"],
        ];
        for extra in pairs {
            let argv: Vec<&str> = base.iter().chain(extra.iter()).copied().collect();
            assert!(
                CliArgs::try_parse_from(&argv).is_err(),
                "expected a conflict error for {extra:?}"
            );
        }
    }

    #[test]
    fn splice_regions_s3_needs_an_s3_destination() {
        let base = ["varoco", "--bed", "x.bed", "--gvcf-list", "x.txt"];
        assert!(CliArgs::try_parse_from(base.iter().copied().chain(["--splice-regions-s3", "list.txt"])).is_err());
        assert!(CliArgs::try_parse_from(base.iter().copied().chain(["--output-s3", "s3://b/p"])).is_err());
        let both = CliArgs::try_parse_from(
            base.iter().copied().chain(["--splice-regions-s3", "list.txt", "--output-s3", "s3://b/p"]),
        )
        .expect("both flags");
        assert_eq!(both.output_s3.as_deref(), Some("s3://b/p"));
        assert!(CliArgs::try_parse_from(
            base.iter().copied().chain(["--splice-regions-s3", "l", "--output-s3", "s3://b/p", "--splice-regions", "d"])
        )
        .is_err());
    }

    #[test]
    fn allow_partial_data_is_rejected_until_implemented() {
        let base = ["varoco", "--gvcf-list", "x", "--bed", "y"];
        let with_flag = CliArgs::try_parse_from(base.iter().copied().chain(["--allow-partial-data"]))
            .expect("the flag still parses so it can be rejected with a reason");
        let error = with_flag
            .reject_unimplemented_flags()
            .expect_err("--allow-partial-data must be rejected");
        assert!(error.to_string().contains("--allow-partial-data"), "{error}");

        let without_flag = CliArgs::try_parse_from(base).expect("plain argv parses");
        assert!(without_flag.reject_unimplemented_flags().is_ok());
    }

    #[test]
    fn single_sharding_mode_is_accepted() {
        for extra in [vec!["--shards", "4"], vec!["--shard-id", "1"], vec!["--assemble"], vec!["--splice-regions", "d"]] {
            let mut argv = vec!["varoco", "--gvcf-list", "x", "--bed", "y", "--manifest", "m"];
            argv.extend(extra.iter().copied());
            assert!(
                CliArgs::try_parse_from(&argv).is_ok(),
                "expected a single mode to parse: {extra:?}"
            );
        }
    }

    /// Builds `--density-map` args for a BED with one `chrom:0-100000` interval and one or
    /// more `--from-store` map sources, without running clap (avoids needing real file paths
    /// for every field clap would otherwise validate eagerly).
    fn density_map_args(bed: &std::path::Path, out: &std::path::Path, sources: &[std::path::PathBuf]) -> CliArgs {
        let mut argv = vec![
            "varoco".to_string(),
            "--bed".to_string(),
            bed.display().to_string(),
            "--density-map".to_string(),
            out.display().to_string(),
        ];
        for source in sources {
            argv.push("--from-store".to_string());
            argv.push(source.display().to_string());
        }
        CliArgs::try_parse_from(&argv).expect("density-map argv should parse")
    }

    #[test]
    fn density_map_accepts_a_source_chrom_matching_the_bed() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let source = dir.path().join("source.map");
        glnexus_storage::region_split::SiteDensity::from_starts([10u64, 20])
            .write_map(&source, "chr19", None)
            .expect("write source map");

        let out = dir.path().join("out.map");
        let args = density_map_args(&bed, &out, &[source]);
        run_density_map(&args, &out).expect("matching chrom must be accepted");
    }

    /// The README's own recipe writes into `density_maps/`, a directory nothing else creates —
    /// on a fresh clone it does not exist, so `--density-map` must create it rather than fail.
    #[test]
    fn density_map_creates_its_output_directory_if_missing() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let source = dir.path().join("source.map");
        glnexus_storage::region_split::SiteDensity::from_starts([10u64, 20])
            .write_map(&source, "chr19", None)
            .expect("write source map");

        let out = dir.path().join("density_maps").join("chr19.map");
        assert!(!out.parent().expect("out has a parent").exists(), "precondition: dir absent");
        let args = density_map_args(&bed, &out, &[source]);
        run_density_map(&args, &out).expect("missing output directory must be created, not fail");
        assert!(out.exists(), "map file should now exist at {}", out.display());
    }

    #[test]
    fn density_map_rejects_a_source_chrom_mismatched_with_the_bed() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let source = dir.path().join("source.map");
        glnexus_storage::region_split::SiteDensity::from_starts([10u64, 20])
            .write_map(&source, "chr20", None)
            .expect("write source map");

        let out = dir.path().join("out.map");
        let args = density_map_args(&bed, &out, &[source]);
        let error = run_density_map(&args, &out)
            .expect_err("a map declaring chr20 under a chr19 BED must be rejected");
        let message = error.to_string();
        assert!(message.contains("chr20"), "{message}");
        assert!(message.contains("chr19"), "{message}");
    }

    #[test]
    fn density_map_rejects_two_sources_disagreeing_on_chrom() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let matching = dir.path().join("matching.map");
        glnexus_storage::region_split::SiteDensity::from_starts([10u64])
            .write_map(&matching, "chr19", None)
            .expect("write matching map");
        let disagreeing = dir.path().join("disagreeing.map");
        glnexus_storage::region_split::SiteDensity::from_starts([20u64])
            .write_map(&disagreeing, "chr20", None)
            .expect("write disagreeing map");

        let out = dir.path().join("out.map");
        let args = density_map_args(&bed, &out, &[matching, disagreeing]);
        let error = run_density_map(&args, &out)
            .expect_err("two --from-store maps disagreeing on chrom must be rejected");
        assert!(error.to_string().contains("chr20"), "{error}");
    }

    /// Builds `--split-regions` args for a BED with one `chrom:0-100000` interval and a
    /// `--split-density` source, without running clap (avoids needing real file paths for
    /// every field clap would otherwise validate eagerly).
    fn split_regions_args(
        bed: &std::path::Path,
        density: &std::path::Path,
        out_dir: &std::path::Path,
        shards: usize,
    ) -> CliArgs {
        let argv = vec![
            "varoco".to_string(),
            "--bed".to_string(),
            bed.display().to_string(),
            "--split-regions".to_string(),
            shards.to_string(),
            "--split-density".to_string(),
            density.display().to_string(),
            "--split-out-dir".to_string(),
            out_dir.display().to_string(),
        ];
        CliArgs::try_parse_from(&argv).expect("split-regions argv should parse")
    }

    /// The CRITICAL regression this backlog closes: a density map's declared chrom must be
    /// checked against `--split-regions`'s own `--bed`, not just `--density-map`'s. Before this
    /// fix, `run_split_regions` called the label-discarding `load_density` and a mismatched map
    /// silently degraded into an equal-bp split while printing "cutting N shards on equal site
    /// counts" as if density-driven splitting had happened.
    #[test]
    fn split_regions_rejects_a_density_map_chrom_mismatched_with_the_bed() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let density_path = dir.path().join("chr21.map");
        glnexus_storage::region_split::SiteDensity::from_starts([10u64, 20])
            .write_map(&density_path, "chr21", None)
            .expect("write density map");

        let out_dir = dir.path().join("out");
        let args = split_regions_args(&bed, &density_path, &out_dir, 2);
        let error = run_split_regions(&args, 2)
            .expect_err("a map declaring chr21 under a chr19 BED must be rejected");
        let message = error.to_string();
        assert!(message.contains("chr21"), "{message}");
        assert!(message.contains("chr19"), "{message}");
    }

    /// The other half of the CRITICAL fix: a density with sites SOMEWHERE but NONE inside the
    /// BED's range must also be rejected — this is what catches a parquet source pointed at the
    /// wrong chromosome, or a partially-merged tiled map missing the tile covering this BED,
    /// neither of which carries a chrom label the check above can use.
    #[test]
    fn split_regions_rejects_a_density_with_sites_but_none_in_range() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("chr19.bed");
        fs::write(&bed, "chr19\t0\t100000\n").expect("write bed");

        let density_path = dir.path().join("chr19.map");
        glnexus_storage::region_split::SiteDensity::from_starts([500_000u64, 600_000])
            .write_map(&density_path, "chr19", None)
            .expect("write density map");

        let out_dir = dir.path().join("out");
        let args = split_regions_args(&bed, &density_path, &out_dir, 2);
        let error = run_split_regions(&args, 2)
            .expect_err("a density with sites entirely outside the BED's range must be rejected");
        let message = error.to_string();
        // The message now reports the interval COUNT rather than one interval's coordinates,
        // since a multi-interval BED has no single range to name.
        assert!(message.contains("none fall inside"), "{message}");
        assert!(message.contains("chr19"), "{message}");
    }

    #[test]
    fn split_regions_rejects_a_bed_mixing_chromosomes() {
        // varoco is single-chromosome by design; intervals on two contigs are a mistake, and
        // silently splitting only the first one would drop half the requested work.
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("mixed.bed");
        fs::write(&bed, "chr19\t0\t100000\nchr20\t0\t100000\n").expect("write bed");
        let density_path = dir.path().join("chr19.map");
        glnexus_storage::region_split::SiteDensity::from_starts([1_000u64, 2_000])
            .write_map(&density_path, "chr19", None)
            .expect("write density map");
        let out_dir = dir.path().join("out");
        let args = split_regions_args(&bed, &density_path, &out_dir, 4);
        let message = run_split_regions(&args, 4)
            .expect_err("a BED mixing chromosomes must be rejected")
            .to_string();
        assert!(message.contains("ONE chromosome"), "{message}");
    }

    #[test]
    fn split_regions_partitions_every_interval_of_a_multi_interval_bed() {
        // The point of multi-interval support: excise a dead span so the splitter does not have
        // to swallow it into one enormous region. Both intervals must appear in the output, and
        // the emitted regions must stay inside them — never bridging the excised gap.
        let dir = tempfile::tempdir().expect("tempdir");
        let bed = dir.path().join("split.bed");
        fs::write(&bed, "chr19\t0\t100000\nchr19\t900000\t1000000\n").expect("write bed");
        let density_path = dir.path().join("chr19.map");
        let starts: Vec<u64> = (0..50)
            .map(|i| i * 2_000u64)
            .chain((0..50).map(|i| 900_000 + i * 2_000u64))
            .collect();
        glnexus_storage::region_split::SiteDensity::from_starts(starts)
            .write_map(&density_path, "chr19", None)
            .expect("write density map");
        let out_dir = dir.path().join("out");
        let args = split_regions_args(&bed, &density_path, &out_dir, 6);
        run_split_regions(&args, 6).expect("multi-interval split must succeed");

        let mut spans = Vec::new();
        for index in 0..6 {
            let text = fs::read_to_string(out_dir.join(format!("region_{index:04}.bed")))
                .expect("region bed");
            let fields: Vec<&str> = text.trim().split('\t').collect();
            let (start, end): (u64, u64) = (
                fields[1].parse().expect("start"),
                fields[2].parse().expect("end"),
            );
            assert!(
                (start >= 900_000 && end <= 1_000_000) || end <= 100_000,
                "region {index} {start}-{end} bridges the excised gap"
            );
            spans.push((start, end));
        }
        assert!(
            spans.iter().any(|(start, _)| *start >= 900_000),
            "the second interval got no shards: {spans:?}"
        );
        assert!(
            spans.iter().any(|(_, end)| *end <= 100_000),
            "the first interval got no shards: {spans:?}"
        );
    }
}
