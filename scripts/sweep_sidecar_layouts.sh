#!/usr/bin/env bash
# Sweep 3 layouts x 2 read paths across a sample ladder, cells-per-row-group held constant,
# total sites fixed. One write process + one read process per combo (clean per-phase VmHWM).
# Usage: scripts/sweep_sidecar_layouts.sh [out.jsonl] [total_sites] [target_cells_per_row_group]
set -euo pipefail
OUT="${1:-sidecar_sweep_results.jsonl}"
SITES="${2:-4000}"
TARGET_CELLS="${3:-2000000}"
SAMPLES_LADDER=(5000 10000 25000 50000 80000)
LAYOUTS=(dense_padded sparse_list hybrid)
READS=(hand datafusion)

cargo build -p sidecar-bench --release
BIN=target/release/sidecar-bench
: > "$OUT"

for samples in "${SAMPLES_LADDER[@]}"; do
  # sites per row group shrinks as samples grow → cells/row-group ~ constant
  spr=$(( TARGET_CELLS / samples )); [ "$spr" -lt 1 ] && spr=1
  for layout in "${LAYOUTS[@]}"; do
    P=$(mktemp -u --suffix=.parquet)
    echo ">> write layout=$layout samples=$samples sites=$SITES spr=$spr" >&2
    if ! W=$("$BIN" --phase write --layout "$layout" --parquet "$P" \
              --samples "$samples" --sites "$SITES" --sites-per-row-group "$spr"); then
      echo "{\"layout\":\"$layout\",\"samples\":$samples,\"error\":\"write\"}" >> "$OUT"; rm -f "$P"; continue
    fi
    CK=$(echo "$W" | python3 -c "import json,sys;print(json.load(sys.stdin)['canonical_checksum'])")
    WW=$(echo "$W" | python3 -c "import json,sys;print(json.load(sys.stdin)['write_wall_ms'])")
    WR=$(echo "$W" | python3 -c "import json,sys;print(json.load(sys.stdin)['write_peak_rss_kb'])")
    CE=$(echo "$W" | python3 -c "import json,sys;print(json.load(sys.stdin)['cells'])")
    for read in "${READS[@]}"; do
      echo ">> read  layout=$layout read=$read samples=$samples" >&2
      "$BIN" --phase read --layout "$layout" --parquet "$P" \
        --samples "$samples" --sites "$SITES" --sites-per-row-group "$spr" \
        --read "$read" --canonical-checksum "$CK" --write-wall-ms "$WW" \
        --write-peak-rss-kb "$WR" --cells "$CE" >> "$OUT" \
        || echo "{\"layout\":\"$layout\",\"read\":\"$read\",\"samples\":$samples,\"error\":\"read\"}" >> "$OUT"
    done
    rm -f "$P"
  done
done
echo "wrote $OUT" >&2
