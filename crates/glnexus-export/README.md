# varoco-export

Export a Varoco genotyping run's columnar Parquet store to standard variant-call formats: **BCF**, **VCF** (full, or genotype-only as `vcf-compact`), **GDS** (SeqArray), **PLINK 1** (`.bed`/`.bim`/`.fam`), **PLINK 2** (`.pgen`/`.pvar`/`.psam`), or **VCF-Zarr**.

Varoco writes its joint-genotyping results as a directory of Parquet files (fast for analytics, but not directly consumable by most genomics tooling). `varoco-export` reads that store and emits the format you name — coordinate-sorted and, for BCF/VCF, index-ready. BCF, VCF and GDS produce a single file; the two PLINK formats produce a three-file fileset from a shared prefix; VCF-Zarr produces a store directory.

## Build

```bash
cargo build --release -p glnexus-export
# binary: target/release/varoco-export
```

## Synopsis

```bash
varoco-export --input-dir <STORE> --contig <NAME> --output <FILE> [--format bcf|vcf|vcf-compact|gds|plink|pgen|vcz] [OPTIONS]
varoco-export --join-shards <LIST> --output s3://<BUCKET>/<KEY> [--keep-shards] [--allow-overwrite]
```

One run exports one contig (Varoco processes a single chromosome per run; see [Notes](#notes)).

## Formats

| `--format` | Output | Index sidecar | Notes |
|------------|--------|---------------|-------|
| `bcf` (default) | BGZF-compressed BCF | `<output>.csi` | The default; smallest, fastest for `bcftools`. |
| `vcf` | BGZF-compressed VCF (`.vcf.gz`) | `<output>.csi` | Tabix-style CSI header. Name the output `*.vcf.gz`. |
| `vcf-compact` | BGZF-compressed VCF (`.vcf.gz`), `GT` only | `<output>.csi` | `vcf` with every FORMAT field except `GT` dropped; CHROM through INFO are identical. Reads only the store's GT columns (and DP/GQ under `--enable-qc`). Rejects `--liftover-fields`. See [VCF compact](#vcf-compact). |
| `gds` | SeqArray GDS | — | R-readable via `SeqArray::seqOpen()`. `LZ4_RA`-compressed by default. |
| `plink` | PLINK 1 `.bed`/`.bim`/`.fam` | — | `--output` is a **prefix**. Multiallelic sites split into one biallelic row per ALT; a slot referencing a different ALT becomes missing. Reading back with `plink --recode vcf` needs `--keep-allele-order`. Reads only the store's GT columns (and DP/GQ under `--enable-qc`). |
| `pgen` | PLINK 2 `.pgen`/`.pvar`/`.psam` | — | `--output` is a **prefix**. Multiallelic hard-calls kept natively (one `.pvar` row per site), so `1/2` and `2/2` survive. ~9.8x smaller than `.bed`. Needs no `--keep-allele-order`. Reads only the store's GT columns (and DP/GQ under `--enable-qc`). |
| `vcz` | VCF-Zarr 0.5 store (Zarr v2) | — | `--output` is a directory (or `s3://bucket/prefix`). Requires `--liftover-fields`. See [VCF-Zarr](#vcf-zarr). |

The BCF/VCF `.csi` (min_shift 14, depth 5) gives every bin the `loffset` `bcftools index` gives it: the first record reaching the 16 kb window the bin starts at, from htslib's linear index. Readers skip every chunk ending before the loffset of the bin at a query's start (or, when that bin is empty, of a left sibling or an ancestor), so the loffset must not pass records filed in the bin's children. ⚠️ Indexes written by v0.4.0 and earlier took it from the records filed in the bin itself: a query starting in an empty leaf under a bin whose own first record is a straddling deletion skipped every record before that deletion, in bcftools and noodles alike.

BCF, VCF and vcf-compact headers carry `##varoco_exportVersion=<build>`, the same string `varoco-export --version` prints (commit, commit date, `+modified` for uncommitted source changes, profile, rustc). Output from two different builds therefore differs in that line, and in every BGZF block after it; compare decompressed text without it.

## Options

| Flag | Required | Default | Description |
|------|----------|---------|-------------|
| `-i, --input-dir <DIR>` | yes, unless `--join-shards` | — | The Varoco output store directory (see [Input](#input-store)), or an `s3://bucket/prefix` holding the same files (bcf/vcf/vcf-compact only; see [S3 input](#s3-input)). |
| `--store-etags <LIST>` | no | — | S3 input only: `name=etag,...`, the ETag each named store file must have. See [S3 input](#s3-input). |
| `--contig <NAME>` | yes, unless `--join-shards` | — | Contig/chromosome name stamped into the header (e.g. `chr19`). |
| `-o, --output <FILE>` | yes | — | Output file path. The index (BCF/VCF) is written to `<FILE>.csi`. For `plink`/`pgen` this is a **prefix**, not a file: a trailing `.bed`/`.pgen` is stripped and the three fileset members are written beside it. |
| `-f, --format <FMT>` | no | `bcf` | `bcf`, `vcf`, `vcf-compact`, `gds`, `plink`, `pgen`, or `vcz`. |
| `--fai <FILE>` | no¹ | — | `.fai` faidx used to resolve the `##contig` length. Without it, length is `max(site end)`. Required for `--shards` on BCF/VCF (PLINK/PGEN carry no contig length and are exempt); optional for `--jobs`. |
| `--shards <N>` | no² | — | Sharded export: total shard count. Shard auto-computes its row-group range from Parquet metadata (no manual math). Requires `--shard-id`, and `--fai` for BCF/VCF. Composes with `--regions` (the shards split the region's own span). Not combinable with `--row-group-*`, `--regions-file`, or `--jobs`. GDS and VCF-Zarr cannot shard. |
| `--shard-id <I>` | no² | — | Sharded export: this shard's 0-based index (0 ≤ I < `--shards`). Requires `--shards`, and `--fai` for BCF/VCF. |
| `--jobs <N>` | no | `1` | Single-node parallel export. For BCF/VCF/PLINK/PGEN: split into N shards, export them concurrently, and concatenate — BCF/VCF use `bcftools concat -n` (requires bcftools on PATH), PLINK and PGEN concatenate natively, and `--fai` is optional (one process stamps all shards). For `vcz`: up to N reader workers plus N codec threads writing ONE store, with no concatenation (see [VCF-Zarr](#vcf-zarr)). Not supported for `gds`. Composes with `--regions`. Not combinable with `--shards`/`--shard-id`, `--row-group-*`, or `--regions-file`. |
| `--compress-threads <N>` | no | CPUs ÷ `--jobs` − 1 | BCF/VCF/vcf-compact only: BGZF compression threads per output file (with `--jobs N`, per shard file). `0` compresses on the encoding thread. The default counts the CPUs this process may use (a Slurm allocation or container limit, not the host). Output and `.csi` bytes are identical for every value. Rejected for `gds`, `plink`, `pgen` and `vcz`. See [Compression threads](#compression-threads). |
| `--row-group-start <N>` | no | — | Shard export (low-level): first genotype row group to emit. Not supported for `gds` or `vcz`. Requires `--row-group-count`. Not combinable with `--shards`/`--shard-id` or `--jobs`. |
| `--row-group-count <N>` | no | — | Number of row groups to emit from `--row-group-start`. Requires `--row-group-start`. |
| `--regions <REGION>` | no | — | Restrict output to a single region, e.g. `chr21:10000000-20000000` (1-based, inclusive; bcftools `-r` overlap semantics — spanning records that begin upstream are included). The contig must match `--contig`. Reads only the region's Parquet row groups. Works for every format. Composes with `--shards`/`--shard-id` and `--jobs`, which shard the region's own span (a `vcz` region export runs one reader worker). Not combinable with `--row-group-*`. |
| `--samples-file <FILE>` | no | — | Restrict output to a subset of samples: a file of sample names, one per line. A leading `^` **excludes** them instead (`^drop.txt`), matching bcftools `-S`. Names must exist in the store and must be unambiguous. `AN`/`AC`/`AF` are recounted over the selected samples — see [Subsetting](#subsetting-samples-and-regions). |
| `--regions-file <FILE>` | no | — | Restrict output to multiple regions: a file with one `chr:start-end` per line (1-based inclusive, bcftools `-R` overlap semantics), **sorted ascending and non-overlapping**. BCF/VCF/PLINK/PGEN/VCZ: PLINK and PGEN join the per-region filesets natively, and `vcz` writes every region into one store. Rejected for `gds`. Not combinable with `--regions`, `--row-group-*`, `--shards`/`--shard-id`, or `--jobs`. |
| `--gds-compression <C>` | no | `lz4` | GDS on-disk codec: `lz4` (LZ4_RA random-access) or `none`. Ignored for every other format. |
| `--liftover-fields` | no³ | off | Read `format_fields.parquet` (produced by `varoco --liftover-fields`; errors early if absent). BCF/VCF gain the `AD`, `SB` and `PL` FORMAT fields (see [Liftover FORMAT fields](#liftover-format-fields-adsbpl)); GDS gains `annotation/format/AD`; `vcz` **requires** it for `call_LAD`/`call_LPL`. Rejected by `plink`, `pgen` and `vcf-compact`. Off by default: BCF/VCF output is then byte-identical to a run without the sidecar. |
| `--glnexus-af` | no | off | Emit `INFO/AF` as the discovery-time estimate the GLnexus CLI emits, instead of the default `AC/AN` recount. Use only to compare against GLnexus output — the two differ by more than 2x at ~16% of sites. Rejected for `plink`/`pgen`. |
| `--variants-chunk-size <N>` | no | adaptive | `vcz` only: variants per Zarr chunk. Chosen from the selected sample count so the in-flight buffer stays near 2 GiB — 1000 at 25k samples, 250 at 80k. |
| `--samples-chunk-size <N>` | no | `10000` | `vcz` only: samples per Zarr chunk (or the selected sample count, when smaller). |
| `--zarr-clevel <N>` | no | `7` | `vcz` only: zstd level for every array. |
| `--mem-gbytes <N>` | no | cgroup / RAM | `vcz` only: memory budget in GB, which caps the reader-worker count. Defaults to the container's cgroup limit when one is set, otherwise ~75% of host RAM. |
| `--enable-qc` | no | off | Set every called genotype whose DP or GQ is missing or below the thresholds to `./.`, recount AC/AN/AF, and log each masked cell to a Parquet companion (`<output>.qc.parquet`). BCF/VCF/vcf-compact/PLINK/PGEN/VCZ; rejected for `gds` and for a VCZ `s3://` output. See [QC mask](#qc-mask---enable-qc). |
| `--qc-min-dp <N>` | no | `10` | With `--enable-qc` (rejected without it): the lowest DP a called genotype keeps. |
| `--qc-min-gq <N>` | no | `20` | With `--enable-qc` (rejected without it): the lowest GQ a called genotype keeps. |
| `--join-shards <LIST>` | no | — | Instead of exporting, join `--shard-id` BCF/VCF exports already in S3 into `--output` (an `s3://` URL) by server-side copy, with a merged `.csi`. `<LIST>` names one shard object per line, in join order. Not combinable with `--input-dir`. See [Joining shards in S3](#joining-shards-in-s3). |
| `--keep-shards` | no | off | `--join-shards` only: keep the shard objects and their `.csi` after the join. |
| `--allow-overwrite` | no | off | `--join-shards` only: replace an existing `--output` object and its `.csi`. |

¹ `--fai` is **required** for `--shards` on BCF/VCF (each shard must stamp an identical `##contig` length) and optional for `--jobs` (one process stamps all shards).

² `--shards` and `--shard-id` are mutually required (or use `--jobs` for single-node convenience).

³ Required for `--format vcz`.

## Subsetting samples and regions

`--samples-file` selects a subset of the cohort; `--regions` (one region) and `--regions-file`
(many) select a subset of sites. They compose with each other and with sharding.

**`AN` and `AC` are always recounted over the genotypes actually written** — in a full-cohort
export exactly as under `--samples-file`, just over all samples instead of some. `AF` defaults to
`AC/AN` over those same calls, matching `bcftools +fill-tags`, and is missing where no sample is
called. `QUAL` deliberately keeps its full-cohort value, as bcftools also does. None of these is the
store's internal discovery-time (min-GQ-gated) `AC`, which export never emits.

`--glnexus-af` instead emits the discovery-time `AF` the GLnexus CLI emits. The two differ by more
than 2x at ~16% of sites, so use it only to compare against GLnexus output; under a sample subset it
still reports the full cohort's estimate.

## Input store

`--input-dir` is a directory produced by a `varoco` run. Export reads exactly three files from it:

- `sample_map.parquet` — sample index → name (defines column order)
- `genotypes_columnar.parquet` — the per-sample GT/DP/GQ/RNC calls. GQ is written as missing whenever either haplotype's RNC is `O` (OverlappingVariants) or `U` (UnphasedVariants), as the GLnexus CLI censors it (genotyper.cc:841-846); the store keeps the record's GQ there, so every format and the QC mask see the censored value, including from stores written before export did this
- `unified_sites.parquet` — per-site metadata (position, ref/alt alleles, AC/AF/AN, monoallelic)

The other files a run leaves behind (`coverage/`, `observations_*.parquet`, `chrom_map.parquet`) are **not** read by export. The store must be current-schema: `unified_sites.parquet` must carry the `monoallelic` column (older stores lack it and are rejected).

With `--liftover-fields`, export reads one additional file: `format_fields.parquet` (the row-group-aligned AD/PL sidecar written by `varoco --liftover-fields`). It is optional — absent unless that flag was passed to the genotyping run — and is required only when you pass `--liftover-fields` to export.

`coverage/` and `observations_*.parquet` are joint-calling intermediates, not export inputs; `varoco --cleanup-intermediates` removes them once `genotypes_columnar.parquet` is written, so export keeps working after cleanup runs.

## S3 input

`--input-dir s3://bucket/prefix` reads the store straight from S3: the same files as a local
store, as objects under that prefix. Only the columns an export decodes are fetched, as whole
column chunks by ranged GET (a large chunk in concurrent pieces), and nothing is staged on disk. A
`--shard-id` shard fetches only its own row groups of `genotypes_columnar.parquet` and
`format_fields.parquet`, but every shard downloads the decoded columns of the whole
`unified_sites.parquet`, which is one row group in every store. Without `--fai`, a BCF/VCF export
also reads every column of `unified_sites.parquet` to find the contig length; pass `--fai`.

```bash
varoco-export --input-dir s3://bucket/runs/r6/chr21 --contig chr21 --fai GRCh38.fa.fai \
    --shards 64 --shard-id 7 -o chr21.s7.bcf
```

- **Formats.** `--format bcf`, `vcf` and `vcf-compact` only, with or without `--regions`,
  `--samples-file`, `--shards`/`--shard-id`, `--liftover-fields` and `--enable-qc`. S3 input rejects
  every other format, `--regions-file` and `--jobs` > 1 at startup, before any S3 request, with
  `S3 input supports --format bcf, vcf or vcf-compact without --regions-file or --jobs`. The output
  (`-o`) is always a local file.
- **Read-only.** The export reads the store through a handle that can only HEAD and GET; it has no
  write or delete call, so it cannot modify the store it reads.
- **One version per object.** Every GET of an object is conditional on (`If-Match`) the ETag it had
  when this process first opened it, and every later open of it must find that same ETag. An object
  replaced mid-export fails the export, naming the object, instead of mixing two versions.
- **`--store-etags name=etag,...`** pins named objects across processes, e.g.
  `--store-etags genotypes_columnar.parquet=abc123,unified_sites.parquet=def456`. Pass the same list
  to every shard of a run and they all read the same version, or fail. ETags are bare; surrounding
  double quotes (as `aws s3api head-object` prints them) are dropped. A file not named is pinned at
  its first open. A name other than `genotypes_columnar.parquet`, `unified_sites.parquet`,
  `sample_map.parquet` or `format_fields.parquet` is an error, as is `--store-etags` without S3 input.
- **Archived objects.** An object in `GLACIER`, `DEEP_ARCHIVE` or an Intelligent-Tiering archive tier
  that is not restored fails the export at open, naming it, instead of stalling on a GET.
- **Credentials.** Credentials, region and endpoint come from the standard AWS chain (`AWS_PROFILE`,
  `~/.aws/config` including `endpoint_url`, environment, instance role), as for `varoco`'s `s3://`
  gVCF inputs.
- Output from a local store and from the same store's S3 copy is byte-identical (output, `.csi`
  and QC companion): `cargo test -p glnexus-export s3_and_local_exports_are_byte_identical`.

## Examples

Export a whole store to BCF (+ CSI):

```bash
varoco-export --input-dir test_5k --contig chr19 --output test_5k.bcf
# writes test_5k.bcf and test_5k.bcf.csi
```

Bgzipped VCF with an explicit contig length from a faidx:

```bash
varoco-export -i test_5k -f vcf --contig chr19 --fai hg38.fa.fai -o test_5k.vcf.gz
# writes test_5k.vcf.gz and test_5k.vcf.gz.csi
```

SeqArray GDS (LZ4_RA-compressed, R-readable):

```bash
varoco-export -i test_5k -f gds --contig chr19 -o test_5k.gds
# uncompressed variant: --gds-compression none
```

Read it back in R:

```r
library(SeqArray)
f <- seqOpen("test_5k.gds")
seqGetData(f, "genotype")   # ploidy x samples x variants
seqClose(f)
```

Export just a region — reads only that region's Parquet row groups; works for every format:

```bash
varoco-export -i test_5k --contig chr19 --regions chr19:1000000-2000000 -o slice.bcf
# same site set as: bcftools view -r chr19:1000000-2000000 <full-contig-export>.bcf
```

`--regions` uses bcftools `-r` overlap semantics (1-based, inclusive), so a spanning record that begins upstream of the region but reaches into it is included. The region's contig must match `--contig`, and it cannot be combined with the `--row-group-*` sharding flags. An empty region yields a valid header-only BCF/VCF (or a zero-variant GDS), not an error.

## Liftover FORMAT fields (AD/SB/PL)

By default, exported records carry `GT:DP:GQ:RNC`. `--liftover-fields` adds the three GLnexus "liftover" FORMAT fields, giving `GT:DP:AD:SB:GQ:PL:RNC`:

- **`AD`** (`Number=R`, Integer) — per-allele read depths, dense: `[ref_depth, alt1, alt2, …]`, one slot per REF+ALT allele at the site.
- **`SB`** (`Number=4`, Integer) — the strand-bias contingency counts behind Fisher's exact test: `[ref_fwd, ref_rev, alt_fwd, alt_rev]`. Unlike `AD`/`PL` it never collapses: a censored or absent `SB` renders full-width `.,.,.,.`, not a single `.`, matching the CLI's handling of BASIC fields.
- **`PL`** (`Number=G`, Integer) — phred-scaled genotype likelihoods, remapped from each input record's own allele ordering into the unified site's genotype ordering.

All three are read from `format_fields.parquet`, so the genotyping run must have been invoked with `varoco --liftover-fields` (which writes that sidecar). Export errors early if the sidecar is absent. The flag is off by default; without it BCF/VCF output is byte-identical to a run that never had the sidecar. For GDS it adds `annotation/format/AD` only, `vcz` requires it, and `plink`/`pgen`/`vcf-compact` reject it.

```bash
# Genotype with the sidecar, then export with AD/SB/PL:
varoco --gvcf-list gvcf-list.txt --bed region.bed --liftover-fields --output-dir store
varoco-export -i store --contig chr19 --liftover-fields -o out.bcf
```

The emitted values match the GLnexus CLI, with one characterized exception: at a `0/0` variant record that co-occurs with a reference band, the CLI combines `PL` over the reference band and may suppress it, whereas Varoco's per-sample record bundle is variant-only (reference bands are not in its data model), so it emits a `PL` the CLI leaves missing. This affects only `PL` at those hom-ref sites, never `GT`/`DP`/`GQ`/`AD`; on the 5k benchmark it is ~0.03% of PL cells.

## Sharding

Large exports can be split by genotype row group and reassembled, so shards run in parallel (one per host). Supported for BCF, VCF, PLINK and PGEN. GDS does **not** support sharding — GDS files are not concatenable — and neither does VCF-Zarr, which parallelizes inside one store instead (see [VCF-Zarr](#vcf-zarr)).

Two sharding interfaces are provided:

### High-level: `--shards N --shard-id I` (recommended)

The shard auto-computes its contiguous row-group range from Parquet metadata, so you don't need to inspect the store or do manual math. Each shard must be given `--fai` so all shards stamp the **same** `##contig` length.

A `--shard-id` BCF/VCF ends its header on its own BGZF block, so its first record starts a block: the shard's `.csi` puts that record at `(offset, 0)`, and bytes `[0, offset)` decompress to exactly the header. The decompressed text is the same as without `--shard-id`. This is what lets shard bodies be joined byte for byte, in S3, with [`--join-shards`](#joining-shards-in-s3).

```bash
# Distributed shard (one process per host); --fai required for identical ##contig length
varoco-export -i store --contig chr19 --fai hg38.fa.fai --shards 24 --shard-id 7 -o s7.bcf
# shard 0 is: --shards 24 --shard-id 0 -o s0.bcf
# shard 1 is: --shards 24 --shard-id 1 -o s1.bcf
# ...
# Then concatenate in shard order (records already coordinate-sorted):
bcftools concat -n s0.bcf s1.bcf s2.bcf ... s23.bcf -o merged.bcf
bcftools index merged.bcf
```

### Low-level: `--row-group-start N --row-group-count N` (for power users)

If you need precise control over row-group boundaries, use the low-level flags and supply manual ranges:

```bash
# shard 0: row groups [0, 100)
varoco-export -i store --contig chr19 --fai hg38.fa.fai \
  --row-group-start 0 --row-group-count 100 -o shard0.bcf
# shard 1: row groups [100, 200)
varoco-export -i store --contig chr19 --fai hg38.fa.fai \
  --row-group-start 100 --row-group-count 100 -o shard1.bcf
# ...then concatenate in row-group order:
bcftools concat -n shard0.bcf shard1.bcf -o merged.bcf
```

### Single-node parallel: `--jobs N` (convenience)

For single-node runs on a machine with multiple CPUs, `--jobs` splits the export into N shards, runs them concurrently, and concatenates the results automatically. It does not require `--fai` (one process stamps all shards with identical length). BCF/VCF need `bcftools` on `PATH` for the concatenation; PLINK and PGEN concatenate natively.

```bash
# Single node, 16-way parallel (needs bcftools on PATH; no --fai required)
varoco-export -i test_5k --contig chr19 -o out.bcf --jobs 16
```

### Compression threads

A BCF/VCF export reads, encodes and writes records on one thread. BGZF compression is the largest single cost (~43% of an 82k-sample VCF shard, measured with `perf`), so it runs on `--compress-threads` worker threads while the encoding thread moves on. Blocks are compressed by noodles' own BGZF writer and written back in order, so the bytes match a single-threaded export, and `.csi` chunk offsets are resolved once the blocks in front of a record have been written. Up to 256 blocks (16 MiB) queue for compression: an 82k-sample record is ~36 blocks written in one burst, and a shallower queue stalls the encoder on every record.

Measured on one R6 shard (82,259 samples, `--format vcf --liftover-fields`, PARCC, 2026-10-05):

| CPUs | `--compress-threads` | Wall | CPU used |
|---|---|---|---|
| 1 (before this change) | — | 13:47 | 1.0 |
| 3 | 0 | 13:26 | 0.99 |
| 2 | 1 (default) | 8:60 | 1.50 |
| 3 | 2 (default) | 7:08 | 1.96 |

Request 3 CPUs per `--shards` task; at 2 threads the encoding thread is the bottleneck. Every run's `.csi` was byte-identical to the single-threaded export's. Files written before this change end with two BGZF EOF blocks (the old writer finished the stream twice); they now end with one, so an old non-`--jobs` export equals a new one plus 28 trailing bytes.

## Joining shards in S3

`--join-shards <LIST>` makes one object from `--shard-id` BCF or VCF exports already in S3, by
server-side copy (`UploadPartCopy`), so a multi-terabyte chromosome never passes through the joining
host. It writes `<output>.csi`, merged from the shards' own indexes. `<LIST>` names one shard object
per line, in NUMERIC shard order (shard 0 first; blank lines are ignored), and each shard's `.csi`
must sit beside it. `--output` must be an `s3://` URL; `--input-dir` and `--contig` are not used.

```bash
# NUMERIC order: a glob or `sort` puts s10 before s2.
for i in $(seq 0 63); do echo "s3://bucket/r6/chr21/shards/chr21.s$i.vcf.gz"; done > shards.txt
varoco-export --join-shards shards.txt --output s3://bucket/r6/chr21/chr21.vcf.gz
```

- **Layout.** The output is shard 0 without its EOF block, each later shard's body (from its first
  record's block) without its EOF block, and the last shard's body with its EOF block, so it ends
  with exactly one. Every shard's header must equal shard 0's, so the text is that of one export
  over the shards' union, in list order. A shard with no records contributes nothing. Only
  `--shard-id` exports can be joined (see [Sharding](#sharding)); any other export shares its header's
  BGZF block with its first record and is refused.
- **Checked before anything is published.** No prefix above the output, from its directory up to
  the bucket root, may hold a store (`genotypes_columnar.parquet`). The output must not exist,
  unless `--allow-overwrite`. No shard may be listed twice, or be the output or its `.csi`. Every shard and
  `.csi` is HEADed once (an archived, unrestored one is refused), and every GET of them is pinned to
  that ETag (`If-Match`). Each shard must end with the BGZF EOF block, its body must start a BGZF
  block that decompresses, and its header blocks must decompress to exactly shard 0's header. Each
  non-empty shard's first record must be on shard 0's CHROM at a POS no lower than the previous
  non-empty shard's, so a list out of numeric order (`s10` before `s2`) is refused. The merged index
  must count every shard's records, and the parts must fit S3's 10,000.
- **Index.** Chunks move with their shards' blocks. Bin loffsets are not merged from the shards' (a later shard's
  big bin would pass an earlier shard's records filed in its children) but rebuilt as htslib's linear index of the
  joined file: leaf bins give their windows' first records, and each record a shard files above the leaves (it may
  straddle a window edge) is read from the shard with a ranged GET of its chunk. R6's chromosomes have 335-1,300
  such chunks, 0.09-0.34 GB in all per chromosome.
- **Publishing.** `<output>.csi` is uploaded first, then the output as one multipart upload. Any
  failure aborts the upload and deletes that `.csi`. An output whose length then differs from the
  plan is deleted with its `.csi`. With `--allow-overwrite` the old `.csi` is replaced first, so a
  join that fails after that leaves the old output without its `.csi`.
- **A killed join** (a spot interruption) can leave `<output>.csi` with no output beside it, and an
  open multipart upload of the output. Rerunning the same command replaces that `.csi` without
  `--allow-overwrite`, since only the output's existence is checked. After its checks, every join
  lists the open uploads under the output's key and aborts each one for exactly `<output>` or
  `<output>.csi`, printing a line per abort, so a rerun reclaims a killed run's parts. Listing needs
  `s3:ListBucketMultipartUploads`: without it the join prints a warning and continues, so the output
  bucket should still have an `AbortIncompleteMultipartUpload` lifecycle rule.
- **Shards are deleted**, each object and its `.csi`, only after the output is verified, unless
  `--keep-shards`. Nothing else is ever deleted. A delete that fails is a warning, listed in the
  final `join:` line, and the join still exits 0.
- **Index.** Each chunk moves with its block (by the difference between where the shard's body
  starts in the shard and in the output). A bin keeps its chunks in shard order, and its linear
  offset is the smallest moved one. Record counts add up, and shard 0's tabix header (VCF) is kept.
- **Size.** Parts scale with the output: a 9 TB join copies ~4.5 GB parts, 128 at a time. Past
  ~10.7 TB a copy part stays at S3's 5 GiB maximum, and a join that would need more than 10,000
  parts (~53 TB) is refused before anything is uploaded.
- **Not covered.** A server-side copy is not ETag-conditional, so a shard replaced after its HEAD
  is copied as it now is. The final length check catches a shard that changed size.
- Validation: `cargo test -p glnexus-export s3_join` (an in-memory S3 that enforces the part rules:
  the output's text equals the shards' concatenation and a whole-store export, every record is
  found through the merged index, queries across each seam match a streaming filter, and every
  refusal publishes nothing).

## VCF compact

`--format vcf-compact` writes the same bgzipped, CSI-indexed VCF as `--format vcf`, with `GT` as the only FORMAT field. CHROM through INFO are byte-identical to `--format vcf` (AN/AC/AF are recounted over the written genotypes, as always), and the header differs only by the missing `DP`, `GQ` and `RNC` lines. It composes with `--regions`, `--regions-file`, `--samples-file`, `--shards` and `--jobs` exactly as `vcf` does, and rejects `--liftover-fields`.

The export reads only the store's `gt_block_*` columns, a small fraction of the genotype matrix: on the 81k chr21 store they are 4.25 GB of the 392 GB a `vcf` export reads. Under [`--enable-qc`](#qc-mask---enable-qc) it must also read DP and GQ, which are 387 GB of those 392 GB, so most of that saving is lost.

```bash
varoco-export -i store --contig chr21 -f vcf-compact -o chr21.gt.vcf.gz
# writes chr21.gt.vcf.gz and chr21.gt.vcf.gz.csi
```

Measured single-process:

| Store | | `vcf` | `vcf-compact` |
|---|---|---|---|
| 25k samples x 141,873 sites, local disk, warm page cache | wall | 15m31s | 2m55s |
| | peak RSS | 0.67 GiB | 0.25 GiB |
| | output | 5.81 GB | 118.9 MB |
| 81k samples, two 200 kb chr21 regions (~44k sites each) over NFS | wall | 16m57s-17m38s | 2m58s-4m13s |
| | peak RSS | 1.11-1.21 GiB | 0.70-0.71 GiB |
| | output | 5.19-5.35 GB | 47.0-48.9 MB |

## QC mask (--enable-qc)

`--enable-qc` applies the GLnexus CLI's `--enable-qc` genotype mask at export time, to the genotypes already in the store, and logs every cell it changes to a Parquet companion file.

```bash
varoco-export -i store --contig chr19 --enable-qc -o chr19.bcf
# writes chr19.bcf, chr19.bcf.csi and chr19.bcf.qc.parquet
```

- **The rule.** A called genotype becomes `./.` when its DP is missing or below `--qc-min-dp` (default 10), or its GQ is missing or below `--qc-min-gq` (default 20). A value equal to the threshold passes. "Called" is anything but `./.`, so `0/0` and half-calls such as `./1` are masked too; a genotype that is already `./.` is skipped and never logged. The thresholds are checked against DP and GQ as `--format vcf` writes them, so a half-call with an `O` or `U` RNC, whose GQ is censored, is always masked. `--qc-min-dp` and `--qc-min-gq` are rejected without `--enable-qc`.
- **Only GT changes.** A masked cell keeps its DP, GQ and RNC, and with `--liftover-fields` its AD, SB and PL. AC/AN/AF are recounted over the masked genotypes, as every export recounts them; `--glnexus-af` still emits the store's discovery-time AF, which knows nothing of the mask. QUAL is not recomputed. FILTER is untouched: ordinary sites stay `.` and MONOALLELIC sites keep their filter (the GLnexus CLI stamps `PASS` on unfiltered sites; Varoco does not).
- **The output says so.** BCF, VCF and vcf-compact headers and the `.pvar` carry `##varoco_exportQC=min_dp=10,min_gq=20`; a VCZ store's root `vcf_meta_information` carries `["varoco_exportQC", "min_dp=10,min_gq=20"]`. A PLINK 1 fileset has nowhere to record it.
- **Formats.** BCF, VCF, vcf-compact, PLINK, PGEN and VCZ, with every subsetting and parallel mode they support (`--regions`, `--regions-file`, `--samples-file`, `--jobs`, `--shards`/`--shard-id`, `--row-group-*`). Under `--samples-file` only the selected samples are checked and logged. `--format gds` is rejected, and so is a VCZ `--output` on `s3://`.
- **VCZ local alleles.** A masked cell keeps the local alleles of its original genotype, so its AD and PL survive in `call_LAD`/`call_LPL` exactly as they do in a masked `--liftover-fields` VCF. A masked `0/1` therefore reads `call_genotype = [-1, -1]` with `call_LAA = [1, -2]`, where a genotype that was never called has `call_LAA = [-2, -2]`.

### Companion file

| `--format` | Companion |
|---|---|
| `bcf`, `vcf`, `vcf-compact` | `<output>.qc.parquet` (`chr19.bcf` → `chr19.bcf.qc.parquet`) |
| `plink`, `pgen` | `<prefix>.qc.parquet` |
| `vcz` | `<store>.qc.parquet`, beside the store directory (`run.vcz/` → `run.vcz.qc.parquet`) |

`--jobs` and `--regions-file` write one companion, in site order, just as they write one BCF. `--regions-file` runs its regions one after another into that one companion, which appears only once the main output has been joined. Each `--shard-id` process writes its own companion beside its shard output, and no CLI joins them: concatenated in NUMERIC shard order (`s0`, `s1`, …, `s10`; a `s*.qc.parquet` glob puts `s10` before `s2`) they hold the single-process rows in the single-process order. The order only matters for a row-for-row comparison. A run that masks nothing still writes a valid, empty companion.

A run with `--enable-qc` first removes any companion already at its path, so a failed run cannot leave the previous run's companion beside its new output. A run without `--enable-qc` leaves an existing companion untouched.

There is one row per masked cell, ordered by site (export order), then by `sample_idx` ascending. No column is nullable.

| Column | Type | Meaning |
|---|---|---|
| `chrom` | Utf8 | the contig (`--contig`) |
| `pos` | UInt32 | 1-based POS, as in the VCF |
| `ref` | Utf8 | REF |
| `alt` | Utf8 | ALT alleles, comma-joined, as in the VCF |
| `sample_idx` | UInt32 | the sample's id in the store's `sample_map.parquet`, **not** its column position in the export |
| `gt_before` | Utf8 | the genotype before masking, as VCF text (`0/0`, `0/1`, `./1`) |
| `fail_dp` | Boolean | DP missing or below `--qc-min-dp` |
| `fail_gq` | Boolean | GQ missing or below `--qc-min-gq` |

A site is identified by `(chrom, pos, ref, alt)`. `sample_idx` is the same in every export of a store, whatever `--samples-file` selected, and sample names come from a join:

```python
import polars as pl
masked = pl.read_parquet("chr19.bcf.qc.parquet")
names = pl.read_parquet("store/sample_map.parquet")
per_sample = masked.group_by("sample_idx").len().join(names, on="sample_idx")
```

The file is zstd-compressed, with `sample_idx` delta-coded rather than dictionary-encoded, and carries column-chunk statistics but no page index. Its key-value metadata holds `varoco.version`, `varoco.qc.min_dp` and `varoco.qc.min_gq`.

A row group holds max(1,048,576, ⌈exported samples × store sites ÷ 16,384⌉) rows, so a companion stays inside Parquet's limit of 32,767 row groups per file even if every cell were masked. That is 1,048,576 rows on `t_base` and `test_25k_liftover`, but about 42 million (~20-24 MB on disk) on the 81k chr21 store, so a reader that decodes a whole row group at once needs correspondingly more memory there. A `--jobs` or VCZ multi-worker join that would still exceed the limit fails before writing anything.

At the default thresholds:

| Store | Masked cells | Companion | Bits/row |
|---|---|---|---|
| `t_base` chr19, 5,000 samples × 12,724 sites | 9,686,318 (16.3% of the 59,337,041 called cells, 97.1% of them `0/0`) | 5.32 MB | 4.40 |
| `test_25k_liftover` chr19, 25,000 samples × 141,873 sites | 277,650,369 (8.6% of the 3.24 billion called cells) | 132.0 MB | 3.80 |

### Cost

vcf-compact, PLINK and PGEN normally read only the store's GT columns. The mask needs DP and GQ, which are most of the genotype bytes (98.6% at 81k samples), so under `--enable-qc` those formats read them too and lose most of their speed advantage. Their output keeps its shape: vcf-compact still writes `GT` only. BCF and VCF read DP and GQ anyway, so their extra time is the mask and the companion. The companion is encoded on a thread of its own (one per export process, `--jobs` shard and VCZ worker), so the export's encoding thread only collects the masked cells. Measured single-process on `test_25k_liftover` chr19, local disk, warm page cache, the four runs back to back on a 36-core host with no other heavy job (load average 3-9 from desktop processes):

| Export | Wall | Peak RSS | Output |
|---|---|---|---|
| `bcf` | 4m11s | 0.82 GiB | 4.04 GB |
| `bcf --enable-qc` | 4m52s | 0.96 GiB | 4.13 GB + 132.0 MB companion |
| `vcf-compact` | 2m13s | 0.31 GiB | 118.9 MB |
| `vcf-compact --enable-qc` | 5m00s | 0.98 GiB | 223.6 MB + 132.0 MB companion |

With the companion encoded on the export's own thread instead, the same `bcf --enable-qc` run took 5m51s at 0.95 GiB.

### Against the GLnexus CLI

The mask is applied to Varoco's own DP and GQ, which follow the CLI's FORMAT rule (genotyper_utils.h:932-975): the minimum over the records the call was made from, or over every record and reference band overlapping the site when it used none, with GQ as the CLI's genotype revision rewrites it. The concordance gates cover GT, AD, PL and SB, not DP or GQ. Applying the same rule to the CLI's output for `test_5k` (`result_5k.bcf`) leaves the masked genotypes differing from Varoco's at 1 of the 59,337,041 cells both tools call; unmasked, the two do not differ. What remains is GQ on records with one real ALT, which the CLI revises over all six PLs including `<NON_REF>` while Varoco stores only three: 1,116 cells on `test_5k`, 1,098 of them no-calls or half-calls.

## VCF-Zarr

`--format vcz` writes a [VCF-Zarr](https://github.com/sgkit-dev/vcf-zarr-spec) **0.5** store (Zarr v2). `--output` is the store directory, or an `s3://bucket/prefix` — the S3 path is implemented but not yet verified end to end.

```bash
varoco-export -i test_25k_liftover --contig chr19 -f vcz --liftover-fields --jobs 16 -o test_25k.vcz
```

- **`--liftover-fields` is required.** Per-sample allele depths and likelihoods are stored as VCF 4.5 *local alleles* — `call_LAA`, `call_LAD`, `call_LPL` — derived from the sidecar. REF is always local, so a hom-alt call keeps its REF depth and all three likelihoods. `call_AD` and `call_PL` are not written: a dense `call_PL` would be 528 values per cell at 32 alleles, against 6 for `call_LPL`.
- **The PASS column is false for every site.** Ordinary sites carry no FILTER (rendered `.`, as GLnexus does), and spec 0.5 makes a `.` site all-false, so `variant_filter[:, 0]` selects nothing. Exclude MONOALLELIC sites with `~variant_filter[:, 1]`.
- **Types and compression.** `call_DP` is `i4` and `call_GQ` is `i2`. Every array uses numcodecs `shuffle` + `zstd` at `--zarr-clevel` (default 7), not Blosc.
- **Chunking.** `--variants-chunk-size` defaults from the selected sample count (1000 at 25k samples, 250 at 80k); `--samples-chunk-size` defaults to 10,000.
- **Parallelism.** `--jobs N` runs up to N reader workers and N codec threads into the one store; there is no concatenation step, and `--shards`/`--shard-id`/`--row-group-*` are rejected. Workers are capped by the memory budget, by half the genotype row-group count (a store written with few, wide row groups barely shards), and by the chunk count; the run prints which cap applied. A `--regions` export uses a single reader worker, and `--regions-file` writes every region into the one store in order, emitting a site that spans two regions once. Neither the worker count nor `--jobs` changes the bytes written.
- **Reading it.** Dimension names follow the convention vcztools requires (`FORMAT_LAD_dim` and so on). Three vcztools rendering quirks are not store defects: `vcztools view -s` recomputes `AC`/`AN` but not `AF`; a record whose `call_RNC` row is all missing loses its `RNC` key; and a hom-ref `call_LAA = [-2, -2]` makes bcftools warn "Extreme FORMAT/LAA value" while still exiting 0.

## Memory & scale

Export is streaming, not matrix-materializing, so peak memory stays far below `samples × variants`:

- **BCF/VCF** stream genotype batches through a paired reader; the site × sample call matrix is never held whole.
- **GDS** runs two independent Parquet passes (site metadata, then genotype elements). Peak RSS is `O(variants)` metadata plus a per-batch genotype working set — bounded, not `O(samples × variants)`.
- **VCF-Zarr** holds one chunk buffer per reader worker plus the shared codec pool's in-flight blocks, and sizes the worker count from `--mem-gbytes` (or the cgroup limit) to fit that budget. Each worker also holds its own copy of the store's Parquet footers, which is significant on a store with thousands of row groups.

A 61,666-sample × 1.13M-variant GDS export (69.8 billion genotype cells) peaks at ~4.5 GB — where the materialized matrix would be ~140 GB.

For BCF/VCF, a measured 80,000-sample × 95,431-site region export peaks at **~1.1 GiB** by default and **~3.3 GiB** with `--liftover-fields` (the sidecar adds AD/SB/PL columns to each batch). Peak is set by the Arrow decode batch, not by the record writer, so it scales with `batch_rows × samples` and the number of FORMAT columns — not with the number of records you export. The batch is sized from the store's sample count so peak stays roughly flat as stores get wider; stores narrower than ~7.8k samples keep arrow-rs's 1024-row default. Budget per process when running shards concurrently on one host: each pays its own peak.

Below that sits a floor no batch size reaches — an empty-region export of the same store still costs ~0.5 GiB (~0.8 GiB with the sidecar) parsing 3,082 row groups × 245 columns of Parquet footer metadata.

## Notes

- **One contig per run.** Varoco is single-chromosome by design; export stamps the single `--contig` you name. Run additional instances per chromosome and organize outputs by directory.
- **GDS content.** The GDS carries the genotype core plus `annotation/qual`, `annotation/info` `AC`, `AF`, `AN`. `annotation/qual` holds the same QUAL as BCF/VCF (NaN, SeqArray's missing, only for stores built before the `qual` column existed). It validates against R's `SeqArray::seqOpen()`; `--gds-compression none` is byte-identical to the uncompressed writer.
- **High ALT counts in BCF.** A record's GT is stored as Int8 while every allele index is 62 or less, as under the default `--max-alleles-per-site 32`. A record with an index of 63 or more is stored as Int16, which htslib reads correctly up to index 253, the most the cap allows. Before this fix, BCF exports wrote those indexes as Int8, and bcftools read them as negative numbers (`0/63` became `0/-65`). Exports made with any `--max-alleles-per-site` of 63 or less were never affected.
- **Coordinates.** The store is 0-based internally; BCF/VCF output is emitted 1-based per spec — no action needed on your part.
- **`RNC` rendering vs the GLnexus CLI.** The per-haplotype `RNC` FORMAT field (`Number=2, Type=Character`) is emitted as a 2-element character array, which `bcftools`/tools render comma-separated (`.,.`, `1,1`, `D.` → `D,.`). The GLnexus CLI renders the same values concatenated (`..`, `11`, `D.`) because htslib stores `Type=Character` fields as a separator-free char buffer. **The values are identical** — same per-haplotype reason codes, same header line (`Number=2, Type=Character`); only the text separator differs. In BCF the comma is structural: the format stores a `Type=Character` field as a comma-delimited string, so two characters occupy three bytes on disk. The VCF text writer emits the same comma deliberately, to stay byte-identical to the BCF path and to the output this exporter has always produced. We keep `Type=Character` (matching the CLI's header exactly) rather than switch to `Type=String` to chase the separator, so the comma is expected and harmless. The comma form is also the more VCF-spec-standard rendering of a `Number>1` array.
