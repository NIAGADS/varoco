#!/usr/bin/env bash
# Measure peak RSS + wall-clock + output size of a streaming GDS export.
# Usage: gds_peak_rss.sh <store_dir> <contig> <out.gds> [compression=lz4]
# The streaming writer's peak RAM should be O(variants) metadata + a small fixed
# compression working set — i.e. dominated by variant count, ~flat in sample count,
# NOT the O(samples x variants) matrix the v1 buffering held.
set -euo pipefail
BIN=./target/release/varoco-export
STORE="$1"; CONTIG="$2"; OUT="$3"; COMP="${4:-lz4}"
/usr/bin/time -v "$BIN" -i "$STORE" --format gds --contig "$CONTIG" -o "$OUT" \
  --gds-compression "$COMP" 2>&1 \
  | grep -E "Maximum resident set size|Elapsed \(wall clock\)"
printf "output: "; ls -l "$OUT" | awk '{print $5 " bytes  " $NF}'
