#!/usr/bin/env bash
# Stub-run of sharded_region: validates SPLIT_REGION -> N RUN_REGION -> COLLECT.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
rm -rf runs/_stub_region
out=$(nextflow run main.nf -stub-run -profile test --mode sharded_region --region_chunks 4 \
        -with-trace runs/_stub_region/trace.txt \
        --storage_base "$PWD/runs/_stub_region" 2>&1)
echo "$out" | tail -6
trace="runs/_stub_region/trace.txt"
n_split=$(grep -c 'SPLIT_REGION' "$trace" 2>/dev/null || true)
n_run=$(grep -c 'RUN_REGION'     "$trace" 2>/dev/null || true)
n_col=$(grep -c 'COLLECT'        "$trace" 2>/dev/null || true)
echo "SPLIT_REGION=$n_split RUN_REGION=$n_run COLLECT=$n_col"
pubdir="runs/_stub_region/varoco/chr19"
missing=""
for f in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet; do
  [ -f "$pubdir/$f" ] || missing="$missing $f"
done
if [ "$n_split" -eq 1 ] && [ "$n_run" -eq 4 ] && [ "$n_col" -eq 1 ] && [ -z "$missing" ]; then
  echo "check_stub_region: PASS"; exit 0
else echo "check_stub_region: FAIL (missing:$missing in $pubdir)"; exit 1; fi
