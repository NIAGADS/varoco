#!/usr/bin/env bash
# Oracle gate for the GDS annotation/format leaves: export the same store to GDS and to BCF, then
# require every GQ and AD cell to agree. The BCF path is the reference because it is the one the
# concordance ladder already validates against the C++ CLI.
#
# Covers all three row-selection shapes, because GQ and AD reach the file by different routes -- GQ
# rides the genotype pass, AD scans format_fields.parquet alone -- and only the shared slice and
# region predicate hold them in step:
#   whole   whole store, no filtering
#   region  --regions, exercising the coarse row-group slice plus the exact per-row predicate
#   subset  --samples-file, exercising the block projection on both readers
#
# Requires the store to carry format_fields.parquet (i.e. discovery ran with --liftover-fields);
# t_base is the 5k chr19 store that does.
set -euo pipefail
STORE="${1:-t_base}"
CONTIG="${2:-chr19}"
BIN="${VAROCO_EXPORT:-./target/release/varoco-export}"
[ -x "$BIN" ] || { echo "build first: cargo build --release -p glnexus-export" >&2; exit 1; }
[ -f "$STORE/format_fields.parquet" ] && : || {
    echo "$STORE has no format_fields.parquet; re-run discovery with --liftover-fields" >&2; exit 1; }

SIF="${GDS_SIF:-}"
if [ -z "$SIF" ]; then
  for cand in "$HOME/images/r-base-gds-fuse-digest.4.5.1.sif" \
              "$HOME/VSCodeProjects/vcf2gds_converter/r-base-gds-fuse-digest.4.5.1.sif"; do
    [ -f "$cand" ] && { SIF="$cand"; break; }
  done
fi
[ -f "$SIF" ] || { echo "R container not found; set GDS_SIF=/path/to.sif" >&2; exit 1; }

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# One shape per line: name, extra export flags. Region and sample choices are derived below so the
# script stays store-agnostic.
FIRST_POS=$(uv run --with polars python -c "
import polars, sys
print(int(polars.read_parquet(sys.argv[1] + '/unified_sites.parquet', columns=['start'])['start'].min()) + 1)
" "$STORE")
LAST_POS=$(uv run --with polars python -c "
import polars, sys
print(int(polars.read_parquet(sys.argv[1] + '/unified_sites.parquet', columns=['start'])['start'].max()) + 1)
" "$STORE")
MID=$(( FIRST_POS + (LAST_POS - FIRST_POS) / 3 ))
REGION="$CONTIG:$MID-$LAST_POS"
# Every third sample, so the projection spans block boundaries rather than a leading prefix.
uv run --with polars python -c "
import polars, sys
names = polars.read_parquet(sys.argv[1] + '/sample_map.parquet')
col = 'sample_name' if 'sample_name' in names.columns else names.columns[-1]
open(sys.argv[2], 'w').write('\n'.join(names[col].to_list()[::3]) + '\n')
" "$STORE" "$WORK/keep.txt"
echo "region: $REGION    subset: $(wc -l < "$WORK/keep.txt") samples"

status=0
for shape in whole region subset; do
    case "$shape" in
        whole)  EXTRA=() ;;
        region) EXTRA=(--regions "$REGION") ;;
        subset) EXTRA=(--samples-file "$WORK/keep.txt") ;;
    esac
    echo "== $shape: exporting GDS and BCF =="
    "$BIN" --input-dir "$STORE" --contig "$CONTIG" --format gds --liftover-fields \
        --output "$WORK/$shape.gds" "${EXTRA[@]}"
    "$BIN" --input-dir "$STORE" --contig "$CONTIG" --format bcf --liftover-fields \
        --output "$WORK/$shape.bcf" "${EXTRA[@]}"

    echo "== $shape: dumping GDS format leaves =="
    singularity exec -B "$WORK:$WORK" "$SIF" Rscript scripts/gds_dump_format.R \
        "$WORK/$shape.gds" "$WORK" "$shape"

    echo "== $shape: comparing against the BCF =="
    uv run --with numpy,cyvcf2 python scripts/compare_gds_format.py "$WORK" "$shape" || status=1
done

[ "$status" -eq 0 ] && echo "PASS: GQ and AD agree with the BCF across all three shapes" \
                    || echo "FAIL: see mismatches above" >&2
exit "$status"
