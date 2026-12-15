#!/usr/bin/env bash
# Stub-run of single mode: validates wiring + publish without the binary or data.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
rm -rf runs/_stub_single
out=$(nextflow run main.nf -stub-run -profile test --mode single \
        --storage_base "$PWD/runs/_stub_single" 2>&1)
echo "$out" | tail -5
pubdir="runs/_stub_single/varoco/chr19"
missing=""
for f in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet; do
  [ -f "$pubdir/$f" ] || missing="$missing $f"
done
if [ -z "$missing" ]; then echo "check_stub_single: PASS"; exit 0; else echo "check_stub_single: FAIL (missing:$missing in $pubdir)"; exit 1; fi
