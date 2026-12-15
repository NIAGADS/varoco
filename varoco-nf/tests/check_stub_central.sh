#!/usr/bin/env bash
# Stub-run of sharded_central: validates DISCOVER -> N GENOTYPE_SHARD -> ASSEMBLE
# ordering and fan-out via the execution trace.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
rm -rf runs/_stub_central
out=$(nextflow run main.nf -stub-run -profile test --mode sharded_central --shards 4 \
        -with-trace runs/_stub_central/trace.txt \
        --storage_base "$PWD/runs/_stub_central" 2>&1)
echo "$out" | tail -6
trace="runs/_stub_central/trace.txt"
n_disc=$(grep -c 'DISCOVER'        "$trace" 2>/dev/null || true)
n_shard=$(grep -c 'GENOTYPE_SHARD' "$trace" 2>/dev/null || true)
n_asm=$(grep -c 'ASSEMBLE'         "$trace" 2>/dev/null || true)
echo "DISCOVER=$n_disc GENOTYPE_SHARD=$n_shard ASSEMBLE=$n_asm"
pubdir="runs/_stub_central/varoco/chr19"
missing=""
for f in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet; do
  [ -f "$pubdir/$f" ] || missing="$missing $f"
done
if [ "$n_disc" -eq 1 ] && [ "$n_shard" -eq 4 ] && [ "$n_asm" -eq 1 ] && [ -z "$missing" ]; then
  echo "check_stub_central: PASS"; exit 0
else echo "check_stub_central: FAIL (missing:$missing in $pubdir)"; exit 1; fi
