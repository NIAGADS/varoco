# Varoco paper: comparison scripts

Two command-line tools used in the Varoco manuscript to check joint-genotyping results:

| Script | Paper section | What it compares |
|---|---|---|
| `compare_parquet.py` | Partition invariance | Two Varoco stores (Parquet), decoded value by value |
| `gt_concordance.varoco-glnexus.py` (+ `run_gt_concordance.sh`) | Concordance with GLnexus; direct performance comparison | Per-sample GT of two joint-called VCFs (Varoco and GLnexus) |

`data/chr21.12-regions.txt` lists the twelve chromosome 21 regions (about 3.89 Mb each) used in
the paper.

## Requirements

* `compare_parquet.py`: Python ≥ 3.10 with `pyarrow` and `numpy` (`requirements.txt`). Tested
  with Python 3.12, pyarrow 27.0.0 and numpy 2.5.5.
* `gt_concordance.varoco-glnexus.py`: Python ≥ 3.8, standard library only.
* `run_gt_concordance.sh`: bash and [bcftools](https://www.htslib.org/) (the paper used 1.20).

Linux and macOS are supported. With [uv](https://docs.astral.sh/uv/) no install step is needed:

```bash
uv run --with pyarrow,numpy python compare_parquet.py --help
```

Otherwise: `python3 -m pip install -r requirements.txt`.

## compare_parquet.py: are two Varoco stores identical?

A Varoco store is a directory with four Parquet files. The script decodes both stores and
checks, in order:

1. `sample_map.parquet`: same sample names in the same order;
2. `unified_sites.parquet`: same sites, every column (alleles, AC/AN/AF, flags, ...);
3. `genotypes_columnar.parquet`: same GT, DP/GQ and RNC for every site × sample;
4. `format_fields.parquet`: same AD, PL and SB (skipped when neither store has the file).

Stores produced with different partitionings have different row groups, so their files differ
byte-wise even when the data are identical. Rows are therefore compared in order after
decoding, one block of samples at a time. Steps 3 and 4 need both stores to hold the same
number of sites, and stop with an error if the sites are listed in a different order.

```text
compare_parquet.py [--regions FILE] [--batch-rows N] [--max-listed N] [--exit-code]
                   LABEL_A STORE_A LABEL_B STORE_B OUTDIR
```

* `LABEL_A`, `LABEL_B`: short names used in the output keys (for example `s110`, `s55`).
* `--regions FILE`: `CHR:START-END` lines (1-based, sorted). Sites and differing rows are
  also counted per region. A site belongs to the last region that starts at or before it. Only
  start coordinates are used, so use this option with single-contig stores.
* `--exit-code`: exit with status 1 if the stores differ (like `git diff --exit-code`).
* `--batch-rows`: rows decoded per step (default 1024). Changes memory use, not results.
* `--max-listed`: number of differing rows written to the `*.differing_rows.tsv` files (default 1000).

Outputs in `OUTDIR`:

* `summary.tsv`: one `key<TAB>value` line per check, also printed to stdout. Examples:
  `sample_map_identical`, `unified_sites_identical`, `genotypes_rows_with_any_difference`,
  `genotypes_gt_cells_differ`, `format_fields_ad_rows_differ`,
  `genotypes_rows_differ.<region>`.
* `genotypes.differing_rows.tsv` and `format_fields.differing_rows.tsv`: `ROW`, `START0` (0-based
  site start) and the differing `FIELDS` of the first differing rows. These files hold only the
  header when nothing differs.

Example: the paper's 110-region versus 55-region comparison (30,000 genomes, chr21):

```bash
uv run --with pyarrow,numpy python compare_parquet.py --regions data/chr21.12-regions.txt \
    s110 varoco-chr21.full-30k-s110-dmap.chr21 \
    s55  varoco-chr21.full-30k-s55-dmap.chr21  compare/s110_vs_s55
```

Resources: one sample block is decoded at a time, so memory grows with the block size and the
size of the nested AD/PL/SB values rather than with the number of samples. Each paper
comparison (30,000 samples, 5.19 million chr21 sites) took about 2 h 40 min with a peak
resident memory of 12 GB.

## gt_concordance.varoco-glnexus.py: per-sample genotype concordance

Compares the GT of every sample at every record that two joint-called VCFs share, using the
original multiallelic records (before splitting). The paper used it for Varoco versus GLnexus,
but any two VCFs of the same samples can be compared. The first input is labelled `VAROCO` and
the second `GLNEXUS` in the outputs.

Matching, within each position:

1. records with the same REF and the same ALT list are paired;
2. remaining records with the same REF and the same ALT alleles in another order are paired,
   and the second VCF's allele indices are remapped to the first VCF's order;
3. anything left is a one-sided record and is excluded from the genotype comparison.

Genotypes are compared allele by allele without regard to phase or allele order (`0|1` equals
`1/0`, and `1/.` equals `./1`). A genotype is non-reference if any allele is neither `0` nor
missing.

### From two VCFs (recommended)

```bash
run_gt_concordance.sh [-r CHR:START-END] [-n NAME] VAROCO.vcf.gz GLNEXUS.vcf.gz OUTDIR
```

The wrapper checks that both VCFs hold the same samples and writes the first VCF's sample order
to `OUTDIR/NAME.samples.txt`. It streams both VCFs through `bcftools query`, putting the second
VCF's samples in that order. `-r` restricts both VCFs to records whose POS lies in the region,
which needs `.csi` or `.tbi` indexes. Set `BCFTOOLS` and `PYTHON` to choose the executables.

Example: the paper's direct performance comparison (58,506 genomes, 1 Mb):

```bash
run_gt_concordance.sh -n chr21:25500000-26500000 varoco/chr21.vcf.gz glnexus/chr21.vcf.gz gt_concordance
```

### From bcftools query streams

```bash
FMT='%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n'
bcftools query -l VAROCO.vcf.gz > samples.txt
python3 gt_concordance.varoco-glnexus.py REGION \
    <(bcftools query -f "$FMT" VAROCO.vcf.gz) \
    <(bcftools query -S samples.txt -f "$FMT" GLNEXUS.vcf.gz) \
    samples.txt OUTDIR
```

Each stream must cover one contig, sorted by position. Use `-r` to select a region from a
multi-contig VCF. The script stops with an error if positions decrease. With process
substitution, a failing `bcftools` can go unnoticed, which is why the wrapper uses named pipes
and checks each exit status.

### Outputs

All in `OUTDIR`, prefixed with `REGION`:

| File | Content |
|---|---|
| `.gt_summary.tsv` | counts and rates below (also printed to stdout) |
| `.gt_discordant_records.tsv` | matched records with ≥ 1 discordant GT: POS, REF (first 30 bp), number of ALTs, both FILTERs, discordant count, top 3 class pairs |
| `.onesided_records.tsv` | records found in only one VCF: caller, POS, REF, ALT, FILTER |
| `.gt_discordance_by_sample.tsv` | samples with ≥ 1 discordant GT, and their count |
| `.gt_discordant_pairs.tsv` | genotype-class pairs (first VCF, second VCF) of the discordant GTs, with counts |

Genotype classes: `HOMREF`, `HET`, `HOMALT`, `HALF_REF` (`0/.`), `HALF_ALT` (for example `1/.`)
and `MISS` (`./.`). A pair such as `HET(diff alleles)` means both GTs are in the same class but
carry different alleles (for example `0/1` and `0/2`).

Summary keys:

| Key | Meaning |
|---|---|
| `records_matched` | record pairs compared (steps 1 and 2) |
| `records_matched_alt_reordered` | of these, pairs matched in step 2 |
| `records_varoco_only`, `records_glnexus_only` | one-sided records |
| `records_filter_differs` | matched records whose FILTER differs |
| `records_byte_identical_gt` | matched records whose GT strings are identical byte for byte |
| `records_identical_after_canonical` | matched records with identical GTs once phase, allele order and ALT order are ignored |
| `records_with_discordant_gt` | matched records with at least one discordant GT |
| `records_malformed_skipped` | matched records whose number of GT fields is not the number of samples; not compared, but their genotypes are counted in `genotypes_compared` |
| `genotypes_compared` | `records_matched` × samples |
| `genotypes_identical`, `genotypes_discordant` | per-sample GT agreement |
| `genotype_concordance` | `genotypes_identical / genotypes_compared` |
| `nonref_union_genotypes` | GTs that are non-reference in either VCF |
| `nonref_union_discordant`, `nonref_discordance_rate` | discordant GTs among those, and their fraction |
| `samples_with_any_discordance`, `max_discordant_gt_one_sample` | per-sample spread of discordance |

Resources: a single thread, plus one `bcftools` process per VCF. With 58,506 samples, the 1-Mb
region took about 36 minutes, and each 3.9-Mb chr21 region took 40 minutes to 4 hours.

## Tests

```bash
python3 -m unittest discover -s tests -v                                  # gt_concordance only
uv run --with pyarrow,numpy python -m unittest discover -s tests -v       # both scripts
```

The tests use small synthetic inputs and need no external data.

## Changes from the versions used for the paper

On the paper's inputs they produce byte-identical output files. This was checked on the 1-Mb direct-comparison pair, on a region-12 window of the chr21 concordance data and on two 5,000-sample stores, all ADSP controlled-access data that cannot be redistributed. The tests in `tests/` use synthetic data and are the public check.

* `compare_parquet.py` was named `compare_stores.py` when the paper's comparisons were run;
  the code is the same.
* Command-line options and `--help`/`--version` replace hard-coded paths. The twelve-region
  breakdown, previously always on, now needs `--regions data/chr21.12-regions.txt`.
* `compare_parquet.py`: `--exit-code`; input checks (missing store files, unsorted regions file);
  a final `RESULT` line on stderr; correct peak-RSS reporting on macOS.
* `gt_concordance.varoco-glnexus.py`:
  * Stops with an error on unsorted or multi-contig input, which was previously matched
    incorrectly without warning.
  * Ignores blank lines in the samples file.
  * For records both VCFs write identically, non-reference genotypes are now counted correctly
    when GTs are phased or not diploid. The previous fast path assumed unphased diploid GTs
    (both callers' output in the paper) and gives the same counts for them.
* `run_gt_concordance.sh` replaces the cluster-specific SLURM wrappers.

## License

Apache License 2.0, the same as Varoco (see `LICENSE`, or the top-level `LICENSE` when this
folder is part of the Varoco repository).
