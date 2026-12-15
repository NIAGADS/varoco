# Deprecated

Kept for rollback and for the record, not referenced by any module.

## `split_region.py`

Replaced by `varoco --split-regions N [--split-density <unified_sites.parquet>]` in both
`modules/sharded_region.nf` and `modules/cloud/sharded_region_aws.nf`.

It divided a BED into equal base-pair intervals, which does not balance shards: shard cost is
driven by how many variant sites a region contains, and variant density varies by orders of
magnitude along a chromosome. Measured on the full chr21 / 80k run (180 shards):

| | equal base pairs | equal site counts |
|---|---|---|
| spread in sites per region | 2.98x | 1.12x |
| predicted peak RSS, worst region | 149 GB | 73 GB |

Site count predicts a region's peak RSS at r=0.78 and its runtime at r=0.66. With equal-width
shards the observed peak RSS ranged 10.6-162.4 GB across the 180 regions, so every container had
to be provisioned for the worst one.

`varoco --split-regions` without `--split-density` reproduces this script exactly — verified
byte-identical on both the emitted BEDs and stdout at N=180 — so the swap is inert until
`region_density` is set in `nextflow.config`.

Note this script was NOT deleted only because deleting it forecloses a rollback.
It has no remaining callers and no remaining test. `varoco --split-regions` reproduces its
equal-base-pair behaviour exactly, and `tests/check_stub_density.sh` scenario C gates that.
Kept only as a reference for what the retired splitter did.
