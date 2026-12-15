#!/usr/bin/env bash
# Region-sharding 5k byte-identity gate. The baseline genotypes the SAME discovery as the
# sharded run (via --db-mode reuse) so the ~277-cell discovery wobble can't mask a real diff.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
BIN="${BIN:-./target/release/varoco}"
# --row-group-mib 0 keeps one row group per bucket: t_base is the many-row-group fixture export tests shard on.
C="--gvcf-list gvcf-list-5k.txt --bed region.chr19.small-variants.bed --required-dp 1 --genotyper streaming --mem-gbytes 1 --row-group-mib 0 --liftover-fields"
rm -rf t_shard t_base

echo "[1] Phase 2: discovery + persist buckets + manifest (--shards 4)"
$BIN $C --shards 4 --output-dir t_shard 2>&1 | grep -E 'Phase 2|buckets' | tail -3

echo "[2] Phase 3: shard-genotype 0..3 + Phase 4 assemble"
for i in 0 1 2 3; do $BIN $C --shard-id $i --manifest t_shard/shard_manifest.json --output-dir t_shard 2>&1 | grep -E 'Phase 3' | tail -1; done
$BIN $C --assemble --manifest t_shard/shard_manifest.json --output-dir t_shard 2>&1 | grep -E 'Phase 4' | tail -1

echo "[3] Baseline: reuse-genotype the SAME discovery (single-host of D)"
cp -r t_shard t_base
rm -f t_base/genotypes_columnar.parquet t_base/genotypes_columnar.shard_*.parquet t_base/an_sc.shard_*.parquet t_base/shard_manifest.json
rm -f t_base/format_fields.parquet t_base/format_fields.shard_*.parquet
rm -rf t_base/obs_buckets
$BIN $C --db-mode reuse --output-dir t_base 2>&1 | grep -E 'genotyping complete|Streaming' | tail -2

echo "=== GATE A: sharded vs reuse-of-same-discovery (expect GT/RNC/DP-GQ all 0) ==="
uv run --with numpy,polars python scripts/cell_diff.py t_shard/genotypes_columnar.parquet t_base/genotypes_columnar.parquet 2>&1 | tail -8

echo "=== GATE B: assembled sidecar vs non-sharded sidecar (decoded AD/PL/SB, expect IDENTICAL) ==="
uv run --with polars python - <<'PY'
import polars as pl, sys
# The sidecar is sample-blocked (ad_block_N/pl_block_N/sb_block_N); compare every block column
# that either file carries, so this stays correct at any sample count.
a = pl.read_parquet("t_shard/format_fields.parquet")
b = pl.read_parquet("t_base/format_fields.parquet")
cols = [c for c in a.columns if c == "start" or c == "end" or "_block_" in c]
assert cols == [c for c in b.columns if c == "start" or c == "end" or "_block_" in c], "column sets differ"
a = a.select(cols); b = b.select(cols)
print(f"  shard sidecar rows={a.height}, base sidecar rows={b.height}")
ok = a.equals(b)
print("  SIDECAR DECODED-IDENTICAL" if ok else "  SIDECAR DIFFERS (FAIL)")
sys.exit(0 if ok else 1)
PY
echo -n "  (raw byte cmp, informational): "; cmp -s t_shard/format_fields.parquet t_base/format_fields.parquet && echo "raw bytes identical too" || echo "raw bytes differ (decoded compare above is authoritative)"

echo "=== GATE B2: assembled sidecar passes export staleness guard (row-group aligned) ==="
./target/release/varoco-export -i t_shard --contig chr19 --liftover-fields -o /tmp/t_shard_lift.bcf 2>&1 | tail -1
echo -n "  exported FORMAT: "; bcftools view -H /tmp/t_shard_lift.bcf 2>/dev/null | head -1 | cut -f9
echo "  (no 'stale AD sidecar' error above => assembled sidecar is row-group-aligned with the assembled genotype store)"

echo "=== GATE C: concordance vs CLI (expect 3 after the laf-ceilf fix; was 15) ==="
uv run --with numpy,polars,pyarrow,cyvcf2 python scripts/compare_concordance.py t_shard glnexus_cli_small_output_5k/result_5k.bcf 2>&1 | tail -15
echo "=== GATE DONE ==="
