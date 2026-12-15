# Varoco

High-performance gVCF joint genotyping — a modern Rust reimplementation of
[GLnexus](https://github.com/dnanexus-rnd/GLnexus), built for biobank scale.

![Varoco logo](logo.png)

Varoco unifies alleles across large gVCF cohorts and performs joint genotype calling. It is a
faithful port of GLnexus's calling algorithm (validated cell-for-cell against the GLnexus CLI — see
[How it works](#how-it-works)), rebuilt around a **streaming, memory-bounded** pipeline and a
**columnar Parquet** store so it scales to the cohorts where the original C++ implementation runs out
of memory (50k–100k samples, tens of millions of variants).

- **Faithful to GLnexus.** Three-stage discovery → unification → genotyping, matching the C++
  algorithm (`GENOTYPE_CALLING_ALGORITHM.md`).
- **Memory-bounded at scale.** Streaming discovery + a streaming genotyper whose peak memory ≈ a
  budget you set (`--mem-gbytes`) and is roughly sample-count-invariant; disk, not RAM, is the
  per-sample axis.
- **Columnar output.** Writes Arrow-compatible Parquet, fast for downstream analytics and cloud
  storage.
- **Standard exports.** A separate `varoco-export` tool emits BCF, VCF, SeqArray GDS, PLINK 1 (`.bed`/`.bim`/`.fam`), or PLINK 2 (`.pgen`/`.pvar`/`.psam`).
- **Single-chromosome by design.** One run processes one chromosome; run instances per chromosome
  in parallel and organize outputs by directory. See the
  [Nextflow pipeline](#scale--orchestration) for multi-node orchestration.

## How it works

Varoco reproduces GLnexus's three-stage joint-calling pipeline. The full, source-verified
specification (constants, htslib encodings, exact formulas) lives in
[`GENOTYPE_CALLING_ALGORITHM.md`](GENOTYPE_CALLING_ALGORITHM.md); the summary:

1. **Allele Discovery** — extract candidate alleles from every input gVCF, scoring each by Allele
   Quality (AQ, derived from PL) and copy number. Discovery is **streaming**: observations are
   buffered and spilled to disk (`observations_*.parquet`) so memory stays bounded regardless of
   cohort size.
2. **Allele Unification** — merge and normalize alleles across samples into a single set of unified
   sites: minimize/left-align, partition into active regions, prune by quality, cap alleles per
   site, and emit monoallelic sites for lost alleles. Produces `unified_sites.parquet`.
3. **Genotype Calling** — translate each sample's original calls onto the unified sites, using
   per-site reference coverage to distinguish missing data from reference calls. Produces the
   per-sample `genotypes_columnar.parquet`.

Faithfulness is the design goal, not accidental agreement: the pipeline is gated against the GLnexus
CLI on a 5k-sample chr19 set to a floor of **1 differing genotype cell out of 63.6M**.

## Requirements

- Rust 1.90+ (edition 2024)
- `bcftools` on `PATH` — only for the BCF/VCF concat paths (`varoco-export --jobs`/`--regions-file`
  and the Nextflow export stages). PLINK, PGEN and GDS never shell out to it.
- Input gVCFs (local or `s3://`) and a BED file of target regions

## Build

```bash
cargo build --release                 # builds the `varoco` binary (~10 min)
cargo build --release -p glnexus-export   # builds the `varoco-export` binary
```

> **Gotcha:** `varoco` is the only default workspace member, so a plain `cargo build --release`
> does **not** build `varoco-export` — pass `-p glnexus-export` for it.

Binaries land in `target/release/{varoco,varoco-export}`.

## Quick start

```bash
varoco \
  --gvcf-list gvcf-list.txt \
  --bed region.chr19.bed \
  --output-dir out_chr19
```

This runs streaming discovery, unification, and genotyping over the BED region and writes the
[output store](#output-store) to `out_chr19/`. Set a memory budget for the genotyper on large
cohorts:

```bash
varoco --gvcf-list gvcf-list.txt --bed region.bed --output-dir out --mem-gbytes 120
```

## Inputs

- **`--gvcf-list <FILE>`** — one gVCF path per line. Entries may be local paths **or** `s3://bucket/key`
  URLs. A run must be all-local or all-remote (not mixed). Inputs must carry the FORMAT fields
  GLnexus needs — most importantly **`PL`** (used for AQ); see the algorithm doc.
- **`--bed <FILE>`** — target regions. One chromosome per run (Varoco is single-chromosome by
  design).

### Remote (S3) inputs

`s3://` entries are read **index-aware**: only the queried region's BGZF bytes are fetched via the
object's index, which must exist alongside it as `key.csi` (probed first) or `key.tbi`. Credentials,
region, and endpoint come from the standard AWS chain (`AWS_PROFILE`, `~/.aws/config` incl. SSO and
per-profile `endpoint_url` for S3-compatible stores). No extra flags. Validated against AWS and
AWS-compatible Garage.

## Output store

Written to `--output-dir`:

| File | Contents |
|---|---|
| `unified_sites.parquet` | Per-site metadata: position, ref/alt alleles, AC/AF/AN, monoallelic flag. |
| `genotypes_columnar.parquet` | Per-sample GT/DP/GQ/RNC calls (the joint-genotyping result). |
| `sample_map.parquet` | Sample index → name mapping (column order for the genotype matrix). |
| `observations_*.parquet` | Streaming-discovery intermediates (per bucket). |
| `coverage/` | Per-sample reference-coverage intermediates used by genotyping. |
| `chrom_map.parquet` | Contig id → name mapping. |
| `shard_manifest.json` | Region-sharding manifest (only in `--shards` runs). |

`genotypes_columnar.parquet` + `unified_sites.parquet` + `sample_map.parquet` are the three files
`varoco-export` consumes. The intermediates (`observations_*`, `coverage/`) can be reclaimed with
`--cleanup-intermediates` once the final `genotypes_columnar.parquet` is written.

## Options reference

Run `varoco --help` for the authoritative list. Grouped by purpose:

**Core I/O**

| Flag | Default | Meaning |
|---|---|---|
| `-l, --gvcf-list <FILE>` | — | gVCF list (required). |
| `-b, --bed <FILE>` | — | Target regions (required). |
| `-o, --output-dir <DIR>` | `output` | Output store directory. |
| `-d, --db-mode <MODE>` | `truncate` | `truncate` (overwrite) or `reuse` (read an existing `unified_sites.parquet` read-only and re-genotype). |
| `-j, --threads <N>` | #CPUs | Worker threads. |

**Genotyper**

| Flag | Default | Meaning |
|---|---|---|
| `--genotyper <MODE>` | `streaming` | `streaming` (flat memory; the production path) or `load-all` (reference oracle — loads all observations into RAM). |
| `--mem-gbytes <N>` | system RAM | Memory budget for the streaming genotyper; bucket size is derived so peak ≈ this. Inert for `load-all`. |
| `--required-dp <N>` | `1` | Minimum depth for a genotype call (`0` = no filter). |
| `--allow-partial-data` | — | Not implemented: rejected at startup (Varoco always genotypes as GLnexus's `allow_partial_data: false`, the `gatk` preset). Hidden from `--help`. |
| `--top-two-half-calls` | off | Form a het call from two non-overlapping variants. |
| `--squeeze` | off | Round DP to powers of two. |
| `--skip-genotyping` | off | Discovery + unification only (⚠️ memory trap with `load-all`). |

**Discovery / unification tuning**

| Flag | Default | Meaning |
|---|---|---|
| `--min-aq1 <N>` | `70` | Minimum AQ for a single strong observation. |
| `--min-aq2 <N>` | `40` | Minimum AQ for alleles with multiple observations. |
| `--min-gq <N>` | `40` | Minimum GQ to count toward copy number. |
| `--min-copy-number <N>` | `1` | Minimum total allele copy number across samples. |
| `--drop-filtered` | off | Drop alleles whose every occurrence was FILTERed. |
| `--max-alleles-per-site <N>` | `32` | Max alleles per unified site (2–254). |
| `--monoallelic-sites-for-lost-alleles` | on | Emit monoallelic sites for alleles pruned by the cap. |
| `--memory-limit-gb <N>` | `16` | Memory budget for in-memory processing stages. |
| `--batch-size <N>` | `100` | Samples processed per batch. |
| `--streaming-buffer-size <N>` | `100000` | Observations buffered before a discovery spill. |

**Region sharding** (distribute one chromosome across nodes — see the pipeline for orchestration)

| Flag | Meaning |
|---|---|
| `--shards <N>` | Run discovery + global Phase P, persist buckets, write `shard_manifest.json`, then exit. |
| `--shard-id <I> --manifest <FILE>` | Genotype only shard `I`'s bucket range from a prior `--shards` run. |
| `--assemble --manifest <FILE>` | Assemble per-shard outputs into the final `genotypes_columnar` + `unified_sites`. |

**Output / storage / debug**

| Flag | Default | Meaning |
|---|---|---|
| `--cleanup-intermediates` | off | Reclaim `coverage/`, `observations_*`, and shard scratch after the final `genotypes_columnar.parquet`. |
| `--zstd-level <N>` | `3` | ZSTD level for Parquet output (1–22). |
| `--export-discovered-alleles` | off | Dump discovered alleles to TSV (debug). |
| `--debug-provenance` | off | Emit per-sample genotyper-branch provenance (debug). |
| `--trace-positions <FILE>` | — | Per-sample decision-replay trace for the listed 0-based site starts (debug). |
| `-v, --verbose` | — | Increase log verbosity (repeatable). |

## Export

`varoco` writes Parquet. To emit standard formats, use the **`varoco-export`** tool, which reads
an output store and writes a single coordinate-sorted file:

```bash
varoco-export --input-dir out_chr19 --contig chr19 --output out_chr19.bcf   # + .csi
```

- **Formats:** `--format bcf` (default), `vcf` (bgzipped `.vcf.gz`), or `gds` (SeqArray, R-readable).
- **Parallel export:** `--jobs N` (single node; N threads → `bcftools concat`; requires bcftools) or
  `--shards N --shard-id I` (distribute across hosts, then `bcftools concat -n`).
- **Region slice:** `--regions chr:start-end`.

Full flag reference and sharding/concat details: **[`crates/glnexus-export/README.md`](crates/glnexus-export/README.md)**.

## Scale & orchestration

Varoco is single-chromosome by design; scale is horizontal (per chromosome, and — within a
chromosome — via region sharding) and the genotyper's peak memory is set by `--mem-gbytes`, roughly
independent of sample count. Disk (coverage + observations) is the per-sample cost.

For multi-node runs on SLURM (and local testing), use the **Nextflow pipeline** in
[`varoco-nf/`](varoco-nf/README.md), which wraps discovery, distributed genotyping (centralized
or region-sharded), assembly, and export into one `nextflow run`. All five export formats are
wired: `bcf`/`vcf` fan out across nodes and `bcftools concat -n`, while `gds`/`plink`/`pgen` run as
a single task (none of the three can rejoin shards written by separate processes) — `plink`/`pgen`
parallelize internally via `--export_jobs`.

## Repository layout

Rust workspace (`crates/`):

| Crate | Role |
|---|---|
| `glnexus-core` | Shared types and the core translate/finalize genotyping logic. |
| `glnexus-vcf` | gVCF reading, incl. index-aware local and `s3://` range reads. |
| `glnexus-discovery` | Streaming allele discovery and cross-sample allele unification. |
| `glnexus-genotyper` | Streaming columnar genotype calling. |
| `glnexus-storage` | Columnar Parquet store (Arrow), coverage store, and observation buckets. |
| `glnexus-export` | `varoco-export` binary + library: store → BCF/VCF/GDS. |
| `glnexus-gds` | Pure-Rust SeqArray GDS writer used by the exporter. |

Binaries: **`varoco`** (`src/main.rs`, the joint genotyper) and **`varoco-export`**
(`crates/glnexus-export`). The Nextflow pipeline lives in `varoco-nf/`.

## License

Apache License 2.0: see [LICENSE](LICENSE). Varoco is derived from
[GLnexus](https://github.com/dnanexus-rnd/GLnexus) (Apache-2.0, DNAnexus R&D); see [NOTICE](NOTICE).
