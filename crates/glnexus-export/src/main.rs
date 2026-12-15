use anyhow::{bail, ensure, Context, Result};
use clap::Parser;
use glnexus_export::s3_join::{self, JoinOptions};
use glnexus_export::store_dir::{is_s3_url, S3_STORE_FILES};
use glnexus_export::{export, ExportFormat, ExportOptions, QcThresholds, StoreDir};
use glnexus_gds::Codec;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use varoco_s3::{AwsStore, ObjectRef, ObjectStore};

// Same allocator the main `varoco` binary uses (src/main.rs). Not a micro-optimisation here: with
// --liftover-fields the BCF writer heap-allocates AD, PL and SB separately per sample per record
// (~242k allocations per record at 80k samples), and glibc malloc never returns that churn to the
// OS -- peak RSS ratchets up to the widest record ever seen and stays there for the whole run.
// Measured on the 80k chr21 store, one row group with --liftover-fields: glibc 9.65 GB / 15m28s
// vs 8.27 GB / 6m28s here, byte-identical output.
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// On-disk compression for the genotype/metadata leaves of a `--format gds` export. Ignored for
/// BCF/VCF/PLINK output.
#[derive(Debug, Clone, Copy, clap::ValueEnum)]
enum GdsCompression {
    /// LZ4 with a random-access index (`LZ4_RA`), the SeqArray default; much smaller on disk.
    Lz4,
    /// Uncompressed.
    None,
}

impl GdsCompression {
    fn to_codec(self) -> Codec {
        match self {
            GdsCompression::Lz4 => Codec::lz4(),
            GdsCompression::None => Codec::None,
        }
    }
}

#[derive(Parser, Debug)]
#[command(
    name = "varoco-export",
    version = env!("VAROCO_BUILD_VERSION"),
    about = "Export a varoco genotyping run's columnar output to BCF, VCF, GDS, PLINK, PGEN, or VCZ (VCF-Zarr)",
    after_help = "EXAMPLE:\n    varoco-export --input-dir run_out/ --contig chr21 --output out.bcf\n    varoco-export --join-shards shards.txt --output s3://bucket/r6/chr21.bcf\n\nRequired: --input-dir, --contig, --output; or --join-shards, --output."
)]
struct Args {
    /// Run output directory holding `genotypes_columnar.parquet` and site metadata (required), or
    /// an `s3://bucket/prefix` holding the same files. S3 input is read-only, takes credentials
    /// from the standard AWS chain, and supports `--format bcf`, `vcf` or `vcf-compact` without
    /// `--regions-file` or `--jobs`.
    #[arg(short = 'i', long, required_unless_present = "join_shards")]
    input_dir: Option<String>,
    /// S3 input only: `name=etag,...`, the ETag each named store file must have (e.g.
    /// `genotypes_columnar.parquet=abc123`), so every shard of a run reads the same version. A file
    /// not named is pinned to the ETag it had when this process first opened it.
    #[arg(long)]
    store_etags: Option<String>,
    /// Output format.
    #[arg(short = 'f', long, value_enum, default_value = "bcf")]
    format: ExportFormat,
    /// Contig name written into the output header, e.g. `chr21` (required).
    #[arg(long, required_unless_present = "join_shards")]
    contig: Option<String>,
    /// Reference `.fai` index supplying contig lengths for the header. Required when sharding so
    /// every shard shares an identical header, for BCF/VCF; PLINK and PGEN are exempt (neither
    /// `.bed` nor `.pgen` carries a contig-length header, so shards cannot disagree about one).
    #[arg(long)]
    fai: Option<PathBuf>,
    /// Output file path (required). For `--format plink` or `--format pgen` this is a PREFIX: a
    /// trailing `.bed`/`.pgen` is stripped, and `<prefix>.bed`/`.bim`/`.fam` (PLINK) or
    /// `<prefix>.pgen`/`.pvar`/`.psam` (PGEN) are written.
    #[arg(short = 'o', long)]
    output: PathBuf,
    /// Shard export: emit only row groups `[row_group_start, row_group_start + row_group_count)`
    /// of `genotypes_columnar.parquet`. For BCF/VCF, pair with `--fai` so every shard shares an
    /// identical header, then concatenate the per-shard BCFs in row-group order with `bcftools
    /// concat -n`. Neither PLINK nor PGEN needs `--fai`. PLINK and PGEN shards both join with a
    /// native path (`concat_plink_shards`/`concat_pgen_shards`) via `--jobs` or `--regions-file`.
    /// Shards from separate `--shard-id` processes have no join CLI; `.bed` has a documented
    /// manual `tail -c +4` recipe, but `.pgen` does NOT — its header carries absolute block
    /// offsets, so byte-concatenating `.pgen` shards produces a fileset plink2 rejects.
    #[arg(long, requires = "row_group_count")]
    row_group_start: Option<usize>,
    /// Number of row groups to export, starting at `--row-group-start`.
    #[arg(long, requires = "row_group_start")]
    row_group_count: Option<usize>,
    /// Sharded export: this shard's 0-based index among `--shards`. The shard auto-computes its
    /// contiguous row-group range from `genotypes_columnar.parquet` metadata (no manual math).
    /// Requires `--fai` for BCF/VCF (PLINK and PGEN are exempt: neither `.bed` nor `.pgen` has a
    /// contig-length header). Each shard is a separate process and must stamp an identical contig
    /// length. Not combinable with `--row-group-*` or `--regions-file`. Composes with `--regions`:
    /// a region export shards over the region's own span, not the whole store. GDS cannot shard.
    #[arg(long, requires = "shards", conflicts_with_all = ["row_group_start", "row_group_count", "regions_file"])]
    shard_id: Option<usize>,
    /// Total shard count for `--shard-id`.
    #[arg(long, requires = "shard_id", conflicts_with_all = ["row_group_start", "row_group_count", "regions_file"])]
    shards: Option<usize>,
    /// Restrict output to a single genomic region, e.g. `chr21:10000000-20000000` (1-based,
    /// inclusive; bcftools -r overlap semantics). The region's contig must match `--contig`.
    /// Reads only the region's Parquet row groups. Cannot be combined with `--row-group-*`.
    /// Composes with `--shard-id`/`--shards` and with `--jobs`: both shard over the region's own
    /// span rather than the whole store.
    #[arg(long, conflicts_with_all = ["row_group_start", "row_group_count"])]
    regions: Option<String>,
    /// Restrict output to multiple genomic regions: a file with one `chr:start-end` region per
    /// line (1-based inclusive, bcftools `-R` overlap semantics), sorted ascending and
    /// non-overlapping. BCF/VCF/PLINK/PGEN/VCZ: PLINK and PGEN both join the per-region filesets
    /// natively, and `--format vcz` writes every region into one store. Rejected for GDS. Not
    /// combinable with `--regions`, `--row-group-*`, `--shard-id`/`--shards`, or `--jobs`.
    #[arg(long, conflicts_with_all = ["regions", "row_group_start", "row_group_count", "shard_id", "shards", "jobs"])]
    regions_file: Option<PathBuf>,
    /// On-disk compression for `--format gds` (ignored for BCF/VCF/PLINK/PGEN).
    #[arg(long, value_enum, default_value = "lz4")]
    gds_compression: GdsCompression,
    /// Single-node parallel export: split into N shards, export concurrently, and concatenate.
    /// BCF/VCF/PLINK/PGEN. BCF and VCF require bcftools on PATH for concat+index; PLINK and PGEN
    /// both concatenate natively. For `--format vcz` this instead sets the in-process
    /// parallelism of ONE store — a Zarr store needs no concatenation, so there is no shard
    /// step; it is split into reader workers (capped by the memory budget, the genotype row-group
    /// count, and the number of variant chunks) plus the codec threads they share. Not combinable
    /// with `--shards`/`--shard-id`, `--row-group-*`, or `--regions-file`. For BCF/VCF/PLINK/PGEN it
    /// composes with `--regions`: each of the `jobs` shards is a region shard, splitting the
    /// region's own span rather than the whole store. A `--format vcz` export of a region cannot
    /// map chunks onto row groups, so it falls back to one reader worker and spends the threads
    /// on the codec instead. Default 1 (single-process).
    #[arg(long, default_value_t = 1, conflicts_with_all = ["row_group_start", "row_group_count", "shard_id", "shards", "regions_file"])]
    jobs: usize,
    /// BGZF compression threads per BCF/VCF/vcf-compact output file; with `--jobs N`, each of the N
    /// shard files gets this many. Compression is ~43% of a single-threaded 82k-sample VCF export,
    /// so 1-2 threads keep up with one encoding thread. 0 compresses on the encoding thread.
    /// Default: the CPUs this process may use (a Slurm allocation or container limit, not the
    /// host), divided by `--jobs`, minus 1. Output bytes are identical for every value. Rejected
    /// for GDS, PLINK, PGEN and VCF-Zarr, which are not BGZF-compressed.
    #[arg(long)]
    compress_threads: Option<usize>,
    /// Emit AD FORMAT field from the optional `format_fields.parquet` sidecar (written by
    /// `varoco --liftover-fields`). Optional for BCF/VCF/GDS, REQUIRED for `--format vcz`
    /// (whose `call_LAD`/`call_LPL` are derived from the sidecar's AD/PL and have nothing to
    /// compute without it), and rejected by `--format plink`, `--format pgen` and
    /// `--format vcf-compact`. For GDS this
    /// adds `annotation/format/AD`; `annotation/format/GQ` is always written and needs no
    /// sidecar. Errors early if `format_fields.parquet` is not present in `--input-dir`.
    #[arg(long)]
    liftover_fields: bool,

    /// Emit INFO/AF as the discovery-time estimate the C++ GLnexus CLI emits, instead of the
    /// default AC/AN recount over the written genotypes. Use ONLY when comparing against GLnexus
    /// output: the two differ by more than 2x at ~16% of sites. Rejected for PLINK/PGEN, which
    /// carry no INFO fields.
    #[arg(long)]
    glnexus_af: bool,
    /// Restrict output to a subset of samples. Give a file of sample names, one per line
    /// (`--samples-file keep.txt`); a leading `^` excludes them instead
    /// (`--samples-file ^drop.txt`), matching bcftools `-S`. Names must exist in the store and
    /// must not be ambiguous (a name appearing at more than one sample_idx is an error).
    ///
    /// AN/AC/AF are recomputed over the selected samples, AF as AC/AN over those same calls
    /// (unless `--glnexus-af`); QUAL keeps its full-cohort value, as bcftools also does. NOTE:
    /// this recount is unconditional — a full-cohort export's AC/AN is the same kind of recount
    /// as a subset's, just over all samples instead of some. Never compare either one against
    /// the store's internal discovery-time (min-GQ-gated) AC/AN, which export never emits.
    #[arg(long)]
    samples_file: Option<String>,
    /// Variants per Zarr chunk for `--format vcz`. Defaults to an adaptive ladder chosen from
    /// the selected sample count so the in-flight buffer stays near 2 GiB: 1000 at 25k samples,
    /// 250 at 80k. Ignored by every other format.
    #[arg(long)]
    variants_chunk_size: Option<usize>,
    /// Samples per Zarr chunk for `--format vcz` (default 10000, or the selected sample count
    /// when smaller). Ignored by every other format.
    #[arg(long)]
    samples_chunk_size: Option<usize>,
    /// zstd compression level for every array of a `--format vcz` store (default 7).
    #[arg(long, default_value_t = 7)]
    zarr_clevel: i32,
    /// Memory budget for `--format vcz`, in gigabytes. Caps how many Pass 2 workers run, since
    /// each holds its own chunk buffer. Defaults to the container's cgroup limit when one is set,
    /// otherwise ~75% of host RAM. Ignored by every other format.
    #[arg(long)]
    mem_gbytes: Option<usize>,
    /// Set every called genotype whose DP is below `--qc-min-dp` or GQ below `--qc-min-gq` (a
    /// missing DP or GQ fails) to `./.`, recount AC/AN/AF over the result, and log every masked
    /// cell to `<output>.qc.parquet` (`<prefix>.qc.parquet` for PLINK/PGEN). vcf-compact, PLINK and
    /// PGEN must then read DP/GQ, which costs most of their GT-only speed. Rejected for GDS.
    #[arg(long)]
    enable_qc: bool,
    /// Minimum DP a called genotype keeps under `--enable-qc`.
    #[arg(long, default_value_t = 10, requires = "enable_qc")]
    qc_min_dp: u16,
    /// Minimum GQ a called genotype keeps under `--enable-qc`.
    #[arg(long, default_value_t = 20, requires = "enable_qc")]
    qc_min_gq: u8,
    /// Instead of exporting, join `--shard-id` BCF or VCF exports already in S3 into one object at
    /// `--output` (an `s3://` URL) by server-side copy, with a merged `<output>.csi`. The file lists
    /// one shard URL per line, in join order; each shard's `.csi` must sit beside it. The shards
    /// and their `.csi` are deleted once the joined object is verified, unless `--keep-shards`.
    #[arg(long, conflicts_with = "input_dir")]
    join_shards: Option<PathBuf>,
    // clap waives a `requires` whose target conflicts with a present argument, so these name the conflict too.
    /// `--join-shards`: keep the shard objects and their `.csi` after the join.
    #[arg(long, requires = "join_shards", conflicts_with = "input_dir")]
    keep_shards: bool,
    /// `--join-shards`: replace an existing `--output` object and its `.csi`.
    #[arg(long, requires = "join_shards", conflicts_with = "input_dir")]
    allow_overwrite: bool,
}

/// The copy concurrency COLLECT on S3 uses (`COPY_CONCURRENCY` in `src/s3_splice.rs`).
const JOIN_WORKERS: usize = 128;

const S3_INPUT_GUARD: &str = "S3 input supports --format bcf, vcf or vcf-compact without --regions-file or --jobs";

/// Checks the raw `--input-dir` text, before any S3 client exists.
fn check_s3_input(args: &Args) -> Result<()> {
    let input_dir = args.input_dir.as_deref().unwrap_or_default();
    if !is_s3_url(input_dir) {
        ensure!(
            args.store_etags.is_none(),
            "--store-etags pins S3 objects, but --input-dir {input_dir} is not an s3:// prefix"
        );
        return Ok(());
    }
    let supported = matches!(args.format, ExportFormat::Bcf | ExportFormat::Vcf | ExportFormat::VcfCompact);
    if !supported || args.regions_file.is_some() || args.jobs > 1 {
        bail!(S3_INPUT_GUARD);
    }
    Ok(())
}

/// `--store-etags`: `name=etag` pairs. S3 prints ETags quoted, so surrounding quotes are dropped.
fn parse_store_etags(spec: &str) -> Result<HashMap<String, String>> {
    let mut etags = HashMap::new();
    for entry in spec.split(',') {
        let (name, etag) = entry
            .split_once('=')
            .with_context(|| format!("--store-etags entry {entry:?} is not name=etag"))?;
        let (name, etag) = (name.trim(), etag.trim().trim_matches('"'));
        ensure!(!name.is_empty() && !etag.is_empty(), "--store-etags entry {entry:?} is not name=etag");
        // A misspelt name would otherwise pin nothing, silently dropping the cross-shard check.
        ensure!(
            S3_STORE_FILES.contains(&name),
            "--store-etags names {name}, which an export does not read; the store files are {}",
            S3_STORE_FILES.join(", ")
        );
        ensure!(etags.insert(name.to_string(), etag.to_string()).is_none(), "--store-etags names {name} twice");
    }
    Ok(etags)
}

/// `--join-shards`: the output is checked before the shard list is read or S3 is reached.
fn run_join(list: &Path, output: &Path, keep_shards: bool, allow_overwrite: bool) -> Result<()> {
    let output_url = output
        .to_str()
        .filter(|url| is_s3_url(url))
        .with_context(|| format!("--join-shards writes to S3, so --output must be an s3:// URL, not {}", output.display()))?;
    let output = ObjectRef::parse(output_url)?;
    let shards = s3_join::read_shard_list(list)?;
    let store: Arc<dyn ObjectStore> = Arc::new(AwsStore::new().context("connecting to S3")?);
    let options = JoinOptions { keep_shards, allow_overwrite, workers: JOIN_WORKERS };
    let report = s3_join::join_shards(store, &shards, &output, &options)?;
    eprintln!(
        "join: {} shards -> {} and its .csi: {} records, {} bytes in {} copied and {} uploaded parts; \
         {} shards deleted, {} objects left {:?}",
        shards.len(),
        output.url(),
        report.records,
        report.bytes,
        report.copy_parts,
        report.upload_parts,
        report.shards_deleted,
        report.shards_left.len(),
        report.shards_left
    );
    Ok(())
}

/// Warnings, such as an S3 request being retried, go to stderr so stdout stays clean.
fn init_logging() -> Result<()> {
    let filter = tracing_subscriber::EnvFilter::builder()
        .with_default_directive(tracing_subscriber::filter::LevelFilter::WARN.into())
        .from_env_lossy();
    tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_writer(std::io::stderr)
        .with_ansi(std::io::IsTerminal::is_terminal(&std::io::stderr()))
        .with_target(false)
        .try_init()
        .map_err(|error| anyhow::anyhow!("starting the log subscriber: {error}"))
}

fn main() -> Result<()> {
    let args = Args::parse();
    init_logging()?;
    if let Some(list) = args.join_shards.as_deref() {
        return run_join(list, &args.output, args.keep_shards, args.allow_overwrite);
    }
    check_s3_input(&args)?;
    let input_dir = args.input_dir.as_deref().context("--input-dir is required")?;
    let contig = args.contig.as_deref().context("--contig is required")?;
    let expected_etags = args.store_etags.as_deref().map(parse_store_etags).transpose()?;
    let mut store = StoreDir::parse(input_dir)?;
    if let Some(etags) = expected_etags {
        store = store.with_expected_etags(etags);
    }
    let options = ExportOptions {
        store: &store,
        format: args.format,
        contig,
        output: &args.output,
        fai: args.fai.as_deref(),
        compression: args.gds_compression.to_codec(),
        liftover_fields: args.liftover_fields,
        glnexus_af: args.glnexus_af,
        samples_file: args.samples_file.as_deref(),
        variants_chunk_size: args.variants_chunk_size,
        samples_chunk_size: args.samples_chunk_size,
        zarr_clevel: args.zarr_clevel,
        jobs: args.jobs,
        mem_gbytes: args.mem_gbytes,
        compress_threads: args.compress_threads,
        qc: args.enable_qc.then_some(QcThresholds { min_dp: args.qc_min_dp, min_gq: args.qc_min_gq }),
        shard_output: args.shard_id.is_some(),
    };
    if let Some(regions_file) = args.regions_file.as_deref() {
        return glnexus_export::run_regions_file_export(options, regions_file);
    }
    // vcz parallelises inside one process and writes a single store, so it must NOT go through
    // run_jobs_export, which shards the row groups and concatenates the per-shard outputs.
    if args.jobs > 1 && !matches!(args.format, ExportFormat::Vcz) {
        return glnexus_export::run_jobs_export(options, args.jobs, args.regions.as_deref());
    }
    // A region shard's window is computed against the region's span, so it cannot go through the
    // whole-store shard_row_group_range resolution below.
    if let (Some(region), Some(shards), Some(shard_id)) = (args.regions.as_deref(), args.shards, args.shard_id) {
        return glnexus_export::run_region_shard_export(options, region, shards, shard_id);
    }
    let row_group_range = match (args.row_group_start, args.row_group_count, args.shards, args.shard_id) {
        (Some(start), Some(count), _, _) => Some((start, count)),
        (_, _, Some(shards), Some(shard_id)) => {
            anyhow::ensure!(shards >= 1, "--shards must be >= 1");
            anyhow::ensure!(
                shard_id < shards,
                "--shard-id {shard_id} out of range for --shards {shards}"
            );
            let total = glnexus_export::decode::num_genotype_row_groups(&store)?;
            Some(glnexus_export::shard_row_group_range(total, shards, shard_id))
        }
        _ => None,
    };
    export(options, row_group_range, args.regions.as_deref())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qc_thresholds_require_enable_qc() {
        let base = ["varoco-export", "-i", "d", "--contig", "c", "-o", "o"];
        let plain = Args::try_parse_from(base).unwrap();
        assert!(!plain.enable_qc, "the defaults alone must not demand --enable-qc");

        let mut threshold_only = base.to_vec();
        threshold_only.extend(["--qc-min-dp", "5"]);
        assert!(Args::try_parse_from(&threshold_only).is_err());
        let mut gq_only = base.to_vec();
        gq_only.extend(["--qc-min-gq", "5"]);
        assert!(Args::try_parse_from(&gq_only).is_err());

        let mut enabled = threshold_only.clone();
        enabled.push("--enable-qc");
        let args = Args::try_parse_from(&enabled).unwrap();
        assert!(args.enable_qc);
        assert_eq!(args.qc_min_dp, 5);
        assert_eq!(args.qc_min_gq, 20);
    }

    const S3_BASE: [&str; 7] = ["varoco-export", "-i", "s3://b/p", "--contig", "c", "-o", "o"];

    #[test]
    fn s3_input_rejects_unsupported_modes() {
        let unsupported: [&[&str]; 7] = [
            &["--format", "gds"],
            &["--format", "plink"],
            &["--format", "pgen"],
            &["--format", "vcz"],
            &["--jobs", "2"],
            &["--regions-file", "x"],
            &["--format", "vcf", "--regions-file", "x"],
        ];
        for extra in unsupported {
            let args = Args::try_parse_from(S3_BASE.iter().chain(extra)).unwrap();
            let error = check_s3_input(&args).unwrap_err();
            assert_eq!(format!("{error:#}"), S3_INPUT_GUARD, "{extra:?}");
        }
        for extra in [&["--format", "bcf"][..], &["--format", "vcf"], &["--format", "vcf-compact"], &["--jobs", "1"]] {
            let args = Args::try_parse_from(S3_BASE.iter().chain(extra)).unwrap();
            check_s3_input(&args).unwrap_or_else(|error| panic!("{extra:?}: {error:#}"));
        }
    }

    #[test]
    fn s3_store_etags_require_s3_input() {
        let with_etags = ["--store-etags", "unified_sites.parquet=abc"];
        let local = ["varoco-export", "-i", "run_out", "--contig", "c", "-o", "o"];
        let args = Args::try_parse_from(local.iter().chain(&with_etags)).unwrap();
        let error = format!("{:#}", check_s3_input(&args).unwrap_err());
        assert!(error.contains("--store-etags"), "{error}");
        let args = Args::try_parse_from(S3_BASE.iter().chain(&with_etags)).unwrap();
        check_s3_input(&args).unwrap();
    }

    #[test]
    fn join_shards_needs_neither_input_dir_nor_contig_and_excludes_input_dir() {
        let join = ["varoco-export", "--join-shards", "shards.txt", "-o", "s3://b/r6/chr21.bcf"];
        let args = Args::try_parse_from(join).unwrap();
        assert!(args.join_shards.is_some() && args.input_dir.is_none() && args.contig.is_none());
        assert!(!args.keep_shards && !args.allow_overwrite);
        let args = Args::try_parse_from(join.iter().chain(&["--keep-shards", "--allow-overwrite"])).unwrap();
        assert!(args.keep_shards && args.allow_overwrite);
        assert!(Args::try_parse_from(join.iter().chain(&["-i", "d"])).is_err(), "--join-shards excludes --input-dir");
        assert!(Args::try_parse_from(["varoco-export", "--contig", "c", "-o", "o"]).is_err(), "an export needs --input-dir");
        assert!(Args::try_parse_from(["varoco-export", "-i", "d", "-o", "o"]).is_err(), "an export needs --contig");
        for flag in ["--keep-shards", "--allow-overwrite"] {
            let export = ["varoco-export", "-i", "d", "--contig", "c", "-o", "o", flag];
            assert!(Args::try_parse_from(export).is_err(), "{flag} needs --join-shards");
        }
    }

    #[test]
    fn join_shards_output_must_be_s3() {
        let error = run_join(Path::new("/nonexistent/shards.txt"), Path::new("chr21.bcf"), false, false).unwrap_err();
        assert!(format!("{error:#}").contains("s3://"), "{error:#}");
    }

    #[test]
    fn s3_store_etags_parse_name_etag_pairs() {
        let etags = parse_store_etags("genotypes_columnar.parquet=\"abc-12\",unified_sites.parquet=def").unwrap();
        assert_eq!(etags.len(), 2);
        assert_eq!(etags["genotypes_columnar.parquet"], "abc-12", "S3's surrounding quotes are dropped");
        assert_eq!(etags["unified_sites.parquet"], "def");
        for malformed in ["genotypes_columnar.parquet", "=abc", "unified_sites.parquet=", "a=1,a=2", "a=1,"] {
            assert!(parse_store_etags(malformed).is_err(), "{malformed:?} must be rejected");
        }
    }

    #[test]
    fn s3_store_etags_name_only_store_files_the_export_reads() {
        let all = "genotypes_columnar.parquet=a,unified_sites.parquet=b,sample_map.parquet=c,format_fields.parquet=d";
        assert_eq!(parse_store_etags(all).unwrap().len(), 4);
        let error = format!("{:#}", parse_store_etags("genotypes_columnar.parquet=a,unified_site.parquet=b").unwrap_err());
        assert!(error.contains("unified_site.parquet"), "{error}");
        for name in S3_STORE_FILES {
            assert!(error.contains(name), "the error must list {name}: {error}");
        }
    }
}
