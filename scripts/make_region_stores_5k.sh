#!/usr/bin/env bash
# Four real 5k region stores laid out as RUN_REGION writes them (win_<start>/ with region.bed),
# for the --splice-regions / --splice-regions-s3 byte-identity gates.
# Usage: [ROW_GROUP_MIB=N] scripts/make_region_stores_5k.sh <out_dir> [binary]   (ROW_GROUP_MIB=0: one row group per bucket)
set -euo pipefail
OUT="$(realpath -m -- "${1:?usage: [ROW_GROUP_MIB=N] make_region_stores_5k.sh <out_dir> [binary]}")"
cd "$(dirname "$0")/.."
BIN="${2:-./target/release/varoco}"
# Only a previous output of this script (it has beds/) may be replaced, so a fixture like test_5k is never deleted.
if [ -e "$OUT" ] && [ ! -d "$OUT/beds" ]; then
  echo "refusing to replace $OUT: not an output of this script (no beds/)" >&2
  exit 1
fi
rm -rf "$OUT"
mkdir -p "$OUT/beds" "$OUT/logs"
"$BIN" --bed region.chr19.small-variants.bed --split-regions 4 --split-out-dir "$OUT/beds" > /dev/null
for bed in "$OUT"/beds/region_*.bed; do
  read -r _chrom lo _hi < "$bed"
  win="$OUT/win_$(printf '%012d' "$lo")"
  # ROW_GROUP_MIB=0 writes one row group per bucket, so COLLECT must re-encode them.
  "$BIN" --gvcf-list gvcf-list-5k.txt --bed "$bed" --required-dp 1 --genotyper streaming \
      --mem-gbytes 2 --region-read-pad 10000 --liftover-fields ${ROW_GROUP_MIB:+--row-group-mib "$ROW_GROUP_MIB"} \
      --output-dir "$win.work" > "$OUT/logs/$(basename "$win").log" 2>&1
  mkdir -p "$win"
  cp "$bed" "$win/region.bed"
  mv "$win.work"/genotypes_columnar.parquet "$win.work"/unified_sites.parquet \
     "$win.work"/sample_map.parquet "$win.work"/format_fields.parquet "$win/"
  rm -rf "$win.work"
done
ls -la "$OUT"/win_*/genotypes_columnar.parquet
