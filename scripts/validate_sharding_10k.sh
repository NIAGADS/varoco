#!/usr/bin/env bash
# Region-sharding 10k byte-identity gate (GATE A only). More samples than 5k => more discovered
# sites => more buckets/shards => more prefetch interleave / race surface. Sharded run vs
# reuse-of-the-SAME-discovery (single-host streaming-main loop), both via the shared Phase-G
# core. Self-cleaning. Expect GT/RNC/DP-GQ all 0.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
BIN="${BIN:-./target/release/varoco}"
C="--gvcf-list gvcf-list-10k.txt --bed region.chr19.small-variants.bed --required-dp 1 --genotyper streaming --mem-gbytes 1"
rm -rf t_shard10 t_base10
trap 'rm -rf t_shard10 t_base10' EXIT

echo "[1] Phase 2: discovery + persist buckets + manifest (--shards 8)"
$BIN $C --shards 8 --output-dir t_shard10 2>&1 | grep -E 'Phase 2|buckets' | tail -3

echo "[2] Phase 3: shard-genotype 0..7 + Phase 4 assemble"
for i in 0 1 2 3 4 5 6 7; do
  $BIN $C --shard-id $i --manifest t_shard10/shard_manifest.json --output-dir t_shard10 2>&1 | grep -E 'Phase 3' | tail -1
done
$BIN $C --assemble --manifest t_shard10/shard_manifest.json --output-dir t_shard10 2>&1 | grep -E 'Phase 4' | tail -1

echo "[3] Baseline: reuse-genotype the SAME discovery (single-host streaming-main loop)"
cp -r t_shard10 t_base10
rm -f t_base10/genotypes_columnar.parquet t_base10/genotypes_columnar.shard_*.parquet t_base10/an_sc.shard_*.parquet t_base10/shard_manifest.json
rm -rf t_base10/obs_buckets
$BIN $C --db-mode reuse --output-dir t_base10 2>&1 | grep -E 'genotyping complete|Streaming' | tail -2

echo "=== GATE A (10k): sharded vs reuse-of-same-discovery (expect GT/RNC/DP-GQ all 0) ==="
uv run --with numpy,polars python scripts/cell_diff.py t_shard10/genotypes_columnar.parquet t_base10/genotypes_columnar.parquet 2>&1 | tail -8
echo "=== GATE DONE ==="
