# varoco-nf

Nextflow pipeline that orchestrates `varoco` joint genotyping (and export) across nodes — on an
on-prem SLURM cluster (`-profile parcc`) or **AWS Batch** (`-profile aws`, see [Run (AWS Batch)](#run-aws-batch)).
Single-chromosome per run — one pipeline run = one chromosome. Select strategy with `--mode`.

> For the `varoco` tool itself — the calling algorithm, its CLI flags, inputs (incl. `s3://`),
> the output store, and running a single chromosome without Nextflow — see the
> [top-level README](../README.md).

## Build the binaries (Genoa node)
    cargo build --release                 # `varoco` (genotyper) — ~10 min; opt. RUSTFLAGS="-C target-cpu=native"
    cargo build --release -p glnexus-export   # `varoco-export` — only needed for the export modes

`cargo build --release` builds `varoco` only (the sole default member); the `export`/`--export_format`
modes also need `varoco-export`, hence the second command. `export_bin` points at it.

## Configure
Set `--storage_base /vast/projects/<your-project>` (or edit nextflow.config). Outputs land in
`<storage_base>/varoco/<run_name>/`; sharded_central scratch in `<storage_base>/varoco/scratch/<run_name>/`.

`--chrom` is the REAL contig: it is passed to `varoco-export` as `--contig` and names the
export files, so it must exist in the store. `--run_name` is just a LABEL — output dir,
scratch, workDir, publish prefix, report dir and process tags — and defaults to `--chrom`.
Use it to run one contig several ways without collisions:
`--chrom chr21 --run_name chr21-halo-15way`. (Before this split a label like `chr21halo`
passed straight through to `--contig` and only failed at export, after the genotyping was paid for.)

On AWS, `--region_queue spot|ondemand` places RUN_REGION_AWS (default `spot`: a region is a
self-contained retryable unit, and it is the bulk of the compute). COLLECT stays on-demand.

## Run (PARCC)
Pass `--slurm_account <account>` to charge every job to that SLURM account; without it SLURM uses your
default account.

    # Whole chromosome on one node
    nextflow run main.nf -profile parcc --mode single \
        --chrom chr21 --region_bed ../region.chr21.large-variants.bed \
        --gvcf_list ../eighty-thousand-samples.txt --storage_base /vast/projects/<p>

    # Centralized discovery + N distributed genotype shards (byte-identity-gated)
    nextflow run main.nf -profile parcc --mode sharded_central --shards 24 \
        --chrom chr21 --region_bed ../region.chr21.large-variants.bed \
        --gvcf_list ../eighty-thousand-samples.txt --storage_base /vast/projects/<p>

    # Independent coordinate-region jobs (distributes discovery too; boundary-approximate)
    nextflow run main.nf -profile parcc --mode sharded_region --region_chunks 24 \
        --chrom chr21 --region_bed ../region.chr21.large-variants.bed \
        --gvcf_list ../eighty-thousand-samples.txt --storage_base /vast/projects/<p>

    # Chained: genotype then export in one run
    nextflow run main.nf -profile parcc --mode single --export_format bcf \
        --export_shards 24 --export_fai hg38.fa.fai --chrom chr21 \
        --region_bed ../region.chr21.large-variants.bed \
        --gvcf_list ../eighty-thousand-samples.txt --storage_base /vast/projects/<p>

    # Standalone: export an existing store
    nextflow run main.nf -profile parcc --mode export --export_format gds \
        --input_store /vast/projects/<p>/varoco/chr21 --chrom chr21 --storage_base /vast/projects/<p>

## Run (AWS Batch)
The `aws` profile runs the same modes on **AWS Batch** (`single`, `sharded_region`, `export`;
`sharded_central` is PARCC-only and guarded off under `-profile aws`). The cloud changes are
isolated in `modules/cloud/*` (dispatched by `params.platform`), so the PARCC path is byte-for-byte
unchanged. Architecture: **EFS** is the shared store, mounted natively into each Batch task via a
job-definition `efsVolumeConfiguration` (transit-encrypted, IAM-authorized); heavy coverage/
observations scratch stays on node-local disk; the Nextflow workDir is on **S3**; and gVCFs are
read directly from `s3://` (index-aware range reads) by the Batch **job IAM role** — no
`AWS_PROFILE` inside jobs. Per-run **cost-allocation tags** are emitted via `resourceLabels`
(`PROJECT`/`pipeline`/`chrom`/`run`/`mode`) on the Batch job, and the launch template tags the EC2/EBS.

The infrastructure — a dedicated VPC, EFS, two Batch compute environments + queues
(On-Demand + Spot), ECR, IAM roles, and the container **job definition** — is provisioned with
Pulumi (Python) under [`../infra/pulumi/`](../infra/pulumi/). Full setup (build/push the container
to ECR, `pulumi up`, activate cost-allocation tags in Billing, run, teardown) is in the
**[AWS runbook](docs/aws-runbook.md)**. Validated end-to-end on real Batch: `single` mode reading
gVCFs directly from S3 → store on EFS → published to the S3 output bucket, with cost tags on the
job and instance.

    # One chromosome on AWS Batch. Run the Nextflow head from a host with AWS creds; the container
    # + native EFS mount come from the Pulumi job definition. Wire params from `pulumi stack output`
    # (run these inside infra/pulumi, or paste the values):
    nextflow run main.nf -profile aws --mode single --chrom chr21 \
        --gvcf_list  s3://<bucket>/gvcf-list.txt --region_bed region.chr21.bed \
        --job_definition $(pulumi stack output job_definition) \
        --nf_work_bucket s3://$(pulumi stack output work_bucket) \
        --output_bucket  $(pulumi stack output output_bucket) \
        --report_outdir ./reports \
        -w s3://$(pulumi stack output work_bucket)/nf-work/chr21

Head caveats: `--report_outdir` must be a **head-local (non-EFS) path** — the Nextflow head doesn't
mount EFS; a bcf/vcf `--export_fai` may be an `s3://` URI, a head-local path, or an `/mnt/efs` path
(it is a staged input, so Nextflow localizes it into the task); use a distinct
`-w s3://<work_bucket>/nf-work/<chrom>` per chromosome. (`SPLIT_REGION_AWS` used to need `python3`
on the head; it now runs `varoco --split-regions` in the container like every other step, and
inherits the profile executor rather than running locally.)

## Key params
| param | default | meaning |
|---|---|---|
| mode | single | single \| sharded_central \| sharded_region \| export |
| chrom | chr21 | the REAL contig. Passed to `varoco-export` as `--contig` and used for export filenames, so it must exist in the store. Not a label — see `run_name`. |
| run_name | null (=> chrom) | LABEL for the run: output dir, scratch, workDir, publish prefix, report dir, process tags, and the Batch `run` cost label. Lets one contig run several ways without collisions (`--chrom chr21 --run_name chr21-halo-15way`). |
| shards / region_chunks | 24 | fan-out (may exceed concurrent nodes; SLURM self-balances) |
| region_density | null | `sharded_region` only: a `unified_sites.parquet` covering this chromosome. Regions are then cut to hold equal SITE COUNTS instead of equal base pairs — which is what actually balances a shard, since cost tracks sites and variant density varies by orders of magnitude along a chromosome. On the full chr21/80k run, equal-bp at 180 shards gave a **2.98x** spread in sites per region (peak RSS 10.6–162.4 GB, so every container had to be sized for the worst one); density cuts bring it to **1.12x** and the worst region's predicted peak from 149 to 73 GB. chr21 is the mild case — chr1 measures **9.89x → 1.08x** at 180 shards, with 12 of 180 equal-bp regions holding zero sites; see the balance section for the per-chromosome table. null => equal base pairs, byte-identical to the retired `split_region.py`. Accepts a compact density map or a `unified_sites.parquet`, detected by content. Source it from a prior run of this chromosome, or from a subsampled pre-pass — see below. **Do not substitute an external catalog or a cheaper signal**: dbSNP138 measured r=0.68, gVCF index bytes r=0.48, and raw variant-record density r=0.785, all splitting *worse* than equal-bp at some shard counts. |
| mem_gbytes | 160 (aws profile: 64) | `--mem-gbytes` genotyper bucket budget — not a container size; peak RSS runs 1.3–1.9x it. On AWS the RUN_REGION container is 1.5x this + 8 GB, escalating 1x/1.6x/2.2x under a 230 GB cap, so 64 gives 104/166/228 GB |
| cpus | 64 | exclusive node for profiling fidelity |
| region_read_pad | 10000 | `sharded_region` only: extra bases each region READS on either side of its window while still OWNING only the window (a halo). Without it a region unifies without the alleles ending just before its start, can anchor a site below its own window, and that site is then emitted by nobody — a silent boundary loss. Costs no extra file opens (same query, wider range). Must exceed the widest run of overlapping sites straddling a boundary; COLLECT reports the value actually required each run and warns if it was too small. |
| cleanup_intermediates | true | pass `--cleanup-intermediates` to the final-producing step (single: RUN_SINGLE; sharded_central: ASSEMBLE; sharded_region: RUN_REGION) to reclaim coverage/observations/shard scratch. Set `false` to keep them |
| liftover_fields | true | genotype with `--liftover-fields` (emits the `format_fields.parquet` AD/PL/SB sidecar, carried through assemble/collect into the published store) and, for bcf/vcf export, add `--liftover-fields` so AD/PL/SB land in the output. Set `false` for a GT/DP/GQ/RNC-only run. GDS ignores it (SeqArray path), and vcf-compact never passes it (GT-only by definition). In `--mode export`, the flag is applied only if the store actually has the sidecar (a pre-liftover store still exports, GT/DP/GQ/RNC-only). |
| export_format | null | null (no export) or bcf \| vcf \| vcf-compact \| gds \| plink \| pgen. When set, a chained export runs after genotyping (single/sharded modes) or standalone when `--mode export`. Validated up front — an unrecognised value fails before any work, not after the genotyping is paid for. |
| export_shards | 24 | EXPORT_SHARD fan-out, **bcf/vcf/vcf-compact only**. May exceed concurrent nodes. Ignored by gds (single-process) and by plink/pgen (see `export_jobs`). |
| export_jobs | 8 | **plink/pgen only**: `varoco-export --jobs` for the single `EXPORT_FILESET` task, and its cpus request. See the fileset note below for why these two formats do not fan out across nodes. |
| export_fai | null | `.fai` faidx for identical `##contig` length across shards. **Required** for bcf/vcf/vcf-compact sharding; ignored for gds/plink/pgen (none of those carries a contig-length header). Staged into the task, so a local path or `s3://` URI both work. |
| export_regions | null | ONE region, 1-based INCLUSIVE `chr:start-end` (bcftools `-r`) — **not** BED; `region_bed` on the genotyping side is 0-based half-open, spelled differently on purpose. Validated up front against `--chrom`. See the subsetting section below. |
| export_regions_file | null | MANY regions, one `chr:start-end` per line, 1-based inclusive, sorted ascending, non-overlapping. Runs as **one task**; mutually exclusive with `export_regions`. Rejected for `gds`. See below. |
| export_samples_file | null | one sample NAME per line (the store's `sample_map` names). Composes with every format, the shard fan-out, and any region. See below. |
| export_samples_exclude | false | treat `export_samples_file` as an EXCLUDE list (bcftools's leading `^`). Errors if set without `export_samples_file`. |
| export_enable_qc | false | `varoco-export --enable-qc`: mask GT failing DP/GQ, recount AC/AN/AF, publish a per-cell Parquet companion. Rejected for `gds`. See below. |
| export_qc_min_dp | 10 | `--qc-min-dp` (0-65535); only passed with `export_enable_qc`. |
| export_qc_min_gq | 20 | `--qc-min-gq` (0-255); only passed with `export_enable_qc`. |
| export_keep_shards | false | AWS, `s3://` `input_store` export: keep the shard objects and their `.csi` in the workDir after `JOIN_SHARDS_AWS` joins them (`varoco-export --keep-shards`). By default the join deletes them. |
| input_store | null | `--mode export` source store path. If null, export reads from the genotyping output. On AWS it may be an `s3://bucket/prefix` (bcf/vcf/vcf-compact, with `output_bucket`): the head checks and ETag-pins the store objects at launch, and the shards read it straight from S3. See the [runbook](docs/aws-runbook.md#export-from-an-s3-store). |
| export_bin | `target/release/varoco-export` | Path to `varoco-export` binary. |
| output_bucket | null | FULL S3 URI for the finished store. Also redirects the export: the exported output lands in `<output_bucket>/<run_name>/` instead of on the store FS. Chained and EFS-store exports still concatenate with `CONCAT_INDEX_AWS`; only an `s3://` `input_store` export joins in S3 (`JOIN_SHARDS_AWS`). |
| cleanup_published_store | true | AWS, with `output_bucket` set: once PUBLISH and any chained export finish, delete the store's files from EFS, each only after its S3 object is confirmed the same size. Set `false` to keep the EFS copy, e.g. for a later `--mode export`: `varoco-export` reads a POSIX store, so a reaped store must be copied back from S3 first. |

### GT-only VCF (`--export_format vcf-compact`)

`vcf-compact` is `vcf` with every FORMAT field except `GT` dropped: the same records through INFO,
the same `export_shards` fan-out, `export_fai` requirement and region/sample subsetting. It is
published as **`<chrom>.compact.vcf.gz`** (+ `.csi`), so it can sit beside a full `<chrom>.vcf.gz`
export of the same run without overwriting it. It reads only the store's GT columns; measured with
`varoco-export` directly on the 81k chr21 store, a 200 kb region took 3-4 minutes instead of ~17
and came out ~110x smaller. `liftover_fields=true` still governs genotyping but is never passed to
this export.

    nextflow run main.nf -profile parcc --mode export --export_format vcf-compact \
        --export_fai hg38.fa.fai --chrom chr21 --input_store /path/to/store

Validation: `tests/check_export_vcf_compact.sh` (pipeline output vs a direct `varoco-export`, on
both the on-prem and aws-sim paths).

### PLINK filesets (`--export_format plink` / `pgen`)

`plink` writes `<chrom>.bed`/`.bim`/`.fam`, `pgen` writes `<chrom>.pgen`/`.pvar`/`.psam` — three
files off one prefix, published together.

They run as **one `EXPORT_FILESET` task**, not the `export_shards` fan-out that bcf/vcf use.
Shards written by separate `--shard-id` processes have no join CLI for either format, and `.pgen`
cannot be byte-concatenated at all: its header carries absolute block offsets, so a `cat`-ed
fileset is rejected by plink2 outright. `--jobs` shards and rejoins *inside* the binary, so the
parallelism is real but node-local — raise `export_jobs` rather than `export_shards`.

One exception: `--export_regions_file` and `--jobs` are mutually exclusive at the CLI, so a
multi-region fileset export drops `--jobs` (the binary joins the per-region filesets natively
instead) while the `cpus` directive still reserves `export_jobs` cores. Lower `export_jobs` on
such a run; the reservation is the only cost, not correctness.

Two fidelity limits, both inherent to the formats and warned about at launch: **half-calls become
missing** (neither `.bed` nor `.pgen` can represent one), and **AD/PL/SB are not exported** —
`varoco-export` rejects `--liftover-fields` for both, so `liftover_fields=true` still governs
genotyping but contributes nothing to the output. `.pgen` keeps multiallelic sites intact (one
`.pvar` row per site); `.bed` splits them one row per ALT and drops `1/2` to missing.

    # Standalone PGEN export of an existing store — no --export_fai needed
    nextflow run main.nf -profile parcc --mode export --export_format pgen --export_jobs 16 \
        --input_store /vast/projects/<p>/varoco/chr21 --chrom chr21 --storage_base /vast/projects/<p>

### Region and sample subsetting

`--export_regions chr21:5000000-6000000` restricts any format to one region. Coordinates are
**1-based inclusive** (bcftools `-r`), *not* BED — `--region_bed` on the genotyping side is
0-based half-open, and the two are deliberately spelled differently.

bcf/vcf **keep the `export_shards` fan-out** under a region: each shard takes a sub-range of the
region's own Parquet row groups, so the shards partition exactly the region's records.

`--export_regions_file regions.txt` takes many regions (one `chr:start-end` per line, sorted,
non-overlapping) and runs as **one task** — `varoco-export` loops and concatenates internally,
and it is the only path carrying the claim bound that stops a record spanning in from an earlier
region being emitted twice. `export_shards` is ignored. Rejected for `gds`, which is not
concatenable. For plink/pgen it also replaces `--jobs` (mutually exclusive at the CLI) — see the
fileset note above for the resulting cpus-reservation cost.

`--export_samples_file keep.txt` (one sample NAME per line) composes with everything — every
format, the shard fan-out and `--jobs`. Add `--export_samples_exclude` to treat it as a drop list.

    nextflow run main.nf -profile parcc --mode export --export_format vcf \
        --export_fai hg38.fa.fai --chrom chr21 --input_store /path/to/store \
        --export_regions chr21:5000000-6000000 --export_samples_file cohort_a.txt

Validation: `./scripts/validate_export_subsets.sh [store] [contig]` from the repo root. Measured
on `test_5k`: oracle region=2343, multi-region=2261, zero FAIL. Its sharded-region check is
**DEGENERATE** there — `test_5k` is one Parquet row group, so every record lands in shard 0; the
no-drop/no-duplicate property's real coverage is `cargo test -p glnexus-export
region_shards_reassemble`. Run it against `t_base chr19` instead for real non-degenerate shard
coverage (same 5,000 samples/12,724 sites, but 3,181 row groups): exit 0, 34 PASS / 0 FAIL / 0
NOTE, including a 4-non-empty-shard split and a matching sharded-vs-unsharded POS md5.

### QC mask (`--export_enable_qc`)

`--export_enable_qc` passes `--enable-qc --qc-min-dp <export_qc_min_dp> --qc-min-gq
<export_qc_min_gq>` to every export task: a called genotype whose DP or GQ is missing or below its
threshold becomes `./.`, AC/AN/AF are recounted, and every masked cell is written to a Parquet
companion. The rule, the companion's schema and its `sample_idx` join are in
[`crates/glnexus-export/README.md`](../crates/glnexus-export/README.md#qc-mask---enable-qc).
`gds` is rejected at launch. Published companions:

| Path | Companion(s) |
|---|---|
| bcf / vcf / vcf-compact fan-out | one per shard: `<chrom>.<ext>.shard_<i>.qc.parquet`, i = 0..export_shards-1 |
| `export_regions_file` (bcf / vcf / vcf-compact) | `<chrom>.<ext>.qc.parquet` |
| plink / pgen | `<chrom>.bed.qc.parquet` / `<chrom>.pgen.qc.parquet` |

`<ext>` is the main output's suffix (`bcf`, `vcf.gz`, `compact.vcf.gz`). The shard companions are
not joined: concatenated in NUMERIC shard order (a `*.shard_*` glob puts `shard_10` before
`shard_2`) they are exactly the single-process companion, which only matters for a row-for-row
comparison; `pl.scan_parquet('<chrom>.bcf.shard_*.qc.parquet')` reads them all. The companions are
published by the concat (or, for an `s3://` `input_store` export on AWS, the join) task, after the main output,
so a failed concat or join publishes none.

vcf-compact, plink and pgen must read DP and GQ to apply the mask, so they lose their GT-only
read speed. Their memory stays inside the existing directives: an 81k-sample pgen `--jobs 8` export
of a 500 kb region peaks at 7.9 GiB with QC (4.7 without), and a 25k vcf-compact shard at 0.95 GiB
(0.27 without), level with a bcf shard's 0.87.

    nextflow run main.nf -profile parcc --mode export --export_format bcf \
        --export_fai hg38.fa.fai --chrom chr21 --input_store /path/to/store --export_enable_qc

Validation: `./tests/check_export_qc.sh [store] [contig]` (default `../t_base chr19`) requires every
published companion to be byte-identical to the one `varoco-export` writes directly, on-prem and
aws-sim.

**AWS-only params** (set by / used with `-profile aws`; see the [runbook](docs/aws-runbook.md)):
`platform` (`onprem`\|`aws`, dispatches `modules/cloud/*`), `job_definition` (Batch job def name →
`process.container = job-definition://…`), `nf_work_bucket`/`output_bucket` (S3), `efs_mount`
(`/mnt/efs`, the job-def EFS mount point → `storage_base`), `queue_ondemand`/`queue_spot`,
`region_queue` (`spot`\|`ondemand`, default `spot` — places RUN_REGION_AWS, the bulk of the
compute; a region is a self-contained retryable unit, so an interruption costs only that
region's wall-clock. COLLECT is deliberately not switchable: it reaps the region stores),
`aws_region`, `ecr_image`. Batch task cpu/memory come from the process directives — set
`process.memory` (e.g. via `-c`) so tasks aren't capped at the job-def default.

## Balancing `sharded_region` shards (`region_density`)

Shard cost tracks how many variant SITES a region holds — site count predicts a region's peak RSS
at r=0.78 and its runtime at r=0.66 — and variant density varies by orders of magnitude along a
chromosome. Splitting on base pairs therefore leaves one shard doing several times the work of
another, and since containers are provisioned uniformly, every one is sized for the worst region.

> ⚠️ **Both correlations are inflated by empty regions.** Reproduced exactly from the chr21/80k
> trace (r=0.781 and r=0.661), but **26 of those 180 equal-bp regions held ZERO sites** and sat at
> baseline RSS (10.0–11.6 GB). Drop them and score only regions that did work: **r falls to
> 0.489.** The headline 0.78 is substantially "empty regions use little memory," which is true and
> useless for sizing.
>
> Peak RSS is also elastic (see the pre-pass warning below), so an r against a *capped* peak partly
> measures the container rather than the demand; and two chr1 tiles whose site counts differ by
> 0.2% took 19:03 and 28:37 because read throughput dominated. Equalising site counts remains the
> right objective — it is what balances *work*, and it eliminates the empty regions entirely — but
> **do not derive a per-region memory or runtime prediction from a site count.**

`--region_density <unified_sites.parquet>` cuts on equal site counts instead. Two ways to get one:

**Re-running a chromosome you have already processed** — point it at that run's store:

    --region_density /mnt/efs/varoco/chr21/unified_sites.parquet

**A new chromosome** has no prior run — that file is the output of the run you are planning. Take
a cheap discovery-only pre-pass over a few hundred samples first, then convert it to a map:

    head -200 gvcf-list-80k.txt > subsample-200.txt      # any even sample works
    varoco --gvcf-list subsample-200.txt --bed region.chr21.full.bed \
        --required-dp 1 --genotyper streaming --skip-genotyping \
        --output-dir prepass_chr21
    varoco --bed region.chr21.full.bed --density-map density_maps/chr21.map \
        --from-store prepass_chr21/unified_sites.parquet
    rm -rf prepass_chr21          # only the map is needed from here on

then pass `density_maps/chr21.map` as `--region_density`. On full chr21 the pre-pass itself took
**5.5 minutes** for 200 samples — ~0.3% of the 34 task-hours the real run costs — and recovered
**86%** of the achievable balance (1.37x vs the 1.12x perfect-information ceiling, against 2.98x
for equal base pairs). 1000 samples takes 25.9 min and reaches 1.22x; the extra ~20 minutes buys
about 6 GB of headroom, so **200 is usually the right size for a single chromosome** — 500 is the
figure used below for the tiled genome-wide recipe, not for this case.

The map is small enough to commit — a few tens of KB for chr21, 190 KB for chr1 — and density
shape is largely cohort-invariant, which makes a map a durable per-chromosome asset rather than a
per-run cost.

> ⚠️ **Cohort-invariance degrades with the size RATIO — r=0.997 is a 5x comparison, not a
> general property.** Measured window-density correlation:
>
> | comparison | ratio | Pearson r |
> |---|---|---|
> | 5k vs 25k | 5x | 0.997 |
> | 200-sample map vs its own full cohort | — | 0.968 |
> | **500-sample map vs the 80k production chr21 run** | **160x** | **0.92** (Spearman 0.80) |
>
> **The split still works at r=0.92 — that is the number that matters.** Scored against the real
> chr21/80k site distribution at 180 shards: equal-bp **2.90x with 26 of 180 regions empty**, the
> 500-sample map **1.34x with none**, perfect information 1.12x. A subsampled map recovers
> **87.6%** of the achievable balance. Read a lower r as "a subsampled map gives a good split, not
> a perfect one" — not as "rebuild the map from the full cohort."

> ⚠️ The pre-pass writes a full store (**12 GB** for 200 samples, 58 GB for 1000) but only
> `unified_sites.parquet` (~11 MB) is needed — `rm -rf prepass_chr21` above already discards it
> once the map is written.

**Chromosomes too large for one pre-pass.** Tile them, pre-pass each tile, and merge — maps are
additive over disjoint regions, so `--from-store` is repeatable:

    varoco --bed region.chr1.full.bed --density-map density_maps/chr1.map \
        --from-store tile_0/unified_sites.parquet \
        --from-store tile_1/unified_sites.parquet \
        --from-store tile_2/unified_sites.parquet

Each tile's store is deleted once its `unified_sites.parquet` is extracted, so scratch never
exceeds one tile. Verify the merge: the map's `sites=` header must equal the sum of the per-source
counts the converter prints (chr1 below: 3,656,500 across 10 sources).

> ⚠️ **Every tile of one map must use the SAME sample count.** Site count grows steeply with
> cohort size — chr21 goes from 12,850 to 23,502 sites/Mb between 200 and 1000 samples — so a
> 200-sample tile merged beside a 500-sample tile looks ~1.2–1.4x sparser purely as an artifact.
> That is the same order as the imbalance the map exists to correct, and it fails silently: the
> merge succeeds, the header total is right, and every boundary near the seam is wrong. If a tile
> must be re-run, re-run it at the cohort size the rest of the map used.

> ⚠️ **Peak RSS is ELASTIC — it fills available RAM rather than tracking a fixed per-site cost.**
> A pre-pass on a host with headroom to spare reports a much lower peak than the same pre-pass on
> a smaller host, because the allocator simply uses what is there ("peak ≈ cap"). This is the same
> behaviour seen in the Phase-G wide-chunk tests. Consequences:
>
> - A KB/site figure derived from a **capped** run is an artifact of the host, not a property of
>   the workload. Only runs that finish below the ceiling carry signal.
> - Do **not** size tiles by dividing available RAM by a KB/site constant carried over from another
>   dataset. Measure one tile on the target host and cohort first.
> - High RSS and light swap traffic are this workload's normal operating point, not a warning. A
>   stalled sample counter is the real failure signal.

Two measured cohorts, showing how far the coefficient moves between datasets:

| cohort | region | samples | sites | peak RSS | wall | capped? |
|---|---|---|---|---|---|---|
| chr21-only gVCFs (62k set) | chr21 0–10 Mb | 200 | 61,787 | 4.5 GB | 0:16 | no |
| chr21-only gVCFs (62k set) | chr21 full (46.7 Mb) | 200 | 366,913 | 32.8 GB | 3:18 | no |
| chr21-only gVCFs (62k set) | chr21 full | 500 | 653,766 | 63.6 GB | 8:25 | no |
| R6 whole-genome gVCFs | chr1 124.5–149.4 Mb | 500 | 181,966 | 41.9 GB | 9:46 | no |
| R6 whole-genome gVCFs | chr1, 8 of 10 tiles | 500 | 330k–634k | 108.9–117.1 GB | 19:03–32:07 | **yes** (125 GB host) |

The two uncapped families give **~90 KB/site** (chr21-only) and **~230 KB/site** (R6 whole-genome)
— a 2.6x spread for the same tool at the same sample count. Treat the coefficient as a property of
the cohort and its gVCF layout, not of varoco.

**Worked example — full chr1, 500 samples, R6 whole-genome gVCFs.** Ten equal-bp tiles of 24.9 Mb,
run sequentially on a 36-core / 125 GB host reading over NFS: **3,656,500 sites**, 19–32 min per
tile (~4.5 h total), peaks 41.9–117.1 GB, ~20 GB of scratch per tile reaped between runs. The
merged map is **190 KB** against 75 MB of source parquets. At chr1's tile width the whole genome
is ~136 tiles.

> ⚠️ Tile wall-clock is dominated by read throughput, not site count: two chr1 tiles with site
> counts within 0.2% of each other (334,499 and 335,282) took 19:03 and 28:37. Budget from I/O,
> not from the map.

> ⚠️ `--split-density` accepts a map or a `unified_sites.parquet`, detected by content.
>
> ⚠️ **On `-profile aws` the map path is interpolated into the command, not staged as a Nextflow
> input**, so it must resolve *inside the Batch container*. A committed in-repo map works on the
> local and SLURM executors but is invisible to Batch — copy it to `/mnt/efs/…` and point
> `--region_density` there for AWS runs.
>
> ⚠️ A mistyped `--region-density` (hyphen) sets an unrelated Nextflow param and the run silently
> splits on base pairs — check the SPLIT task's `.command.err` for the fallback warning if a
> run's shards look unbalanced.
>
> ⚠️ The **2.98x** equal-bp spread quoted for chr21 was measured on the full chr21/80k production
> run and is **not reproducible from the chr21 maps checked into this repo** (`density_maps/`),
> which are built from small subsamples: they show 4.3–4.6x at 180 shards over chr21's untrimmed
> BED. Use those maps to validate that density-driven splitting works, not to reproduce the
> production magnitude.
>
> ⚠️ **The equal-bp penalty is chromosome-specific, and chr21 is the mild case.** Measured from
> the committed `density_maps/chr1.map` (reproducible — see below):
>
> | shards | equal-bp | density | empty equal-bp regions |
> |---|---|---|---|
> | 24 | 2.81x | **1.01x** | 0 |
> | 180 | 9.89x | **1.08x** | **12 of 180** |
> | 400 | 10.17x | **1.34x** | **28 of 400** |
>
> Two things chr21's 2.98x does not show. First, chr1 at the same 180 shards is **9.89x** — over
> 3x worse — because its centromere and the 1q12 heterochromatic block are far larger. Second,
> equal-bp splitting yields regions holding **zero sites** (~7% of containers at 180 and 400
> shards): scheduled, provisioned, billed, and producing nothing. That cost is invisible in a
> max/ideal ratio.
>
> ⚠️ Density balance has a **resolution floor** at the 16 kb window size. chr1 holds at 1.01x and
> 1.08x but degrades to 1.34x at 400 shards, where a region averages only ~35 windows. Roughly
> 200–250 shards is chr1's practical sweet spot; beyond it, extra shards buy less balance than
> their count implies.
>
> Reproduce with `--split-regions N [--split-density density_maps/chr1.map] --split-out-dir DIR`
> and sum the map's windows per emitted region.

## Local testing
`-profile test,local_aws_sim` runs the exact `modules/cloud/*` on the local executor with EFS
simulated by a local dir — validating the AWS pipeline logic (incl. `sharded_region` byte-identity)
with no AWS spend. Otherwise:
    bash tests/check_config.sh        # config/profile resolution
    bash tests/check_stub_density.sh  # density path: map, parquet, and the
                                      # equal-bp fallback must be distinguishable
    uv run --with polars,pyarrow python tests/test_concat_regions.py
    for t in single central region export export_s3; do bash tests/check_stub_$t.sh; done
    bash tests/check_export_fileset.sh  # real plink/pgen export, both platform paths;
                                        # SKIPs without ../test_5k or the export binary
    bash tests/smoke_local.sh         # real 5k chr19 run across all three modes

The one test that is NOT local, for after an image deploy (needs AWS credentials, ~8 min, cents):
    bash tests/smoke_aws.sh           # real Batch run: sharded_region -> publish -> bcf export

`check_stub_export.sh` covers all five formats on both platform paths (wiring + published paths,
no binary). `check_export_fileset.sh` is the real-data companion for `plink`/`pgen`: it requires
the pipeline's fileset to be byte-identical to `varoco-export --jobs 4` run directly, which is
what lets the binary's own oracle gates (`scripts/validate_{plink,pgen}_5k.sh` in the repo root)
stand in for output correctness.

## Notes
- `sharded_central` is the correctness reference (byte-identity vs single-process over the same
  buckets). `sharded_region` distributes discovery for wall-clock but is boundary-approximate;
  the central-vs-region diff measures the effect. Note this is about *discovery*, not ownership:
  each region unifies from only the records its own window query returns, so alleles near a
  boundary can resolve differently than in a global run. Which region *emits* a site is exact —
  a region keeps only sites whose start lies in its half-open window (`retain_owned_sites`), so
  the windows tile the chromosome with no duplicate and no gap, and COLLECT is a pure row-group
  byte-copy splice with no filtering pass.
- Compute nodes need direct S3 egress + AWS creds (passed via `AWS_PROFILE`). Remote gVCFs need
  `key.csi`/`key.tbi` index objects alongside them.

## Before the first 80k run (verify, not yet auto-checked)
- **AWS_PROFILE must be set in the launch shell.** The config exports `env.AWS_PROFILE =
  System.getenv('AWS_PROFILE')`; nf 26.x's strict parser forbids a conditional guard, so an unset
  profile exports `AWS_PROFILE=''` into every job and can shadow the SDK credential chain → S3
  reads fail at job start. Confirm `echo $AWS_PROFILE` is non-empty before launching.
- **`COLLECT` memory (`sharded_region` only).** COLLECT concatenates every region's filtered
  genotype parquet in-RAM (polars). It runs in the 360 GB group (full node). If a whole-chromosome
  80k concat still approaches that, switch its concat to a streaming `pl.scan_parquet(...)` →
  `pl.concat(...).sink_parquet(...)` (bounded memory, byte-identical output) and re-run the smoke.
- **Walltime.** `process.time = '48h'`; confirm `qos=cpu-max` permits it or jobs are rejected at submit.
- **A-vs-B characterization** (spec §9): run `sharded_central` and `sharded_region` on
  `gvcf-list-8k.chr21.txt` and `scripts/cell_diff.py` the two outputs to quantify the boundary
  effect before trusting `sharded_region` at 80k. (Locally on 5k chr19 it was 0/0/0.)
