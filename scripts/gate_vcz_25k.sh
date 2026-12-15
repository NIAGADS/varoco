#!/usr/bin/env bash
# Scale gate: convert the 25k med-variants store and record wall, CPU, peak RSS and size beside
# bio2zarr 0.2.1's measured figures on the same box (20.0 min wall, 7.72 CPU-h, 4.9 GB output).
set -euo pipefail
STORE="${1:-test_25k}"
CONTIG="${2:-chr19}"
OUT="target/vcz_25k"
JOBS="${JOBS:-$(nproc)}"
# The correctness leg must compare a STRICT SUBSET of the store, or it silently degrades into a
# whole-store comparison: a hardcoded chr19:1-2000000 covers every site of a store whose own BED
# is chr19:1-1000100, which turns a minutes-long check into a ~53 GB export plus 3.5 B cells.
# Pass a third argument to override. The script prints the region's variant count so a
# non-restricting region is visible rather than merely slow.
REGION="${3:-$CONTIG:60000-160000}"

# --format vcz requires the liftover sidecar, and the test_25k store on this box does NOT have
# one (only t_base and t_shard do). Fail here with the rebuild command rather than 20 minutes in.
if [ ! -f "$STORE/format_fields.parquet" ]; then
    cat >&2 <<EOF
$STORE has no format_fields.parquet, which --format vcz requires.
Rebuild the 25k store with the sidecar first (~19 min, peak RSS ~68 GB):

  ./target/release/varoco --gvcf-list gvcf-list-25k.txt \
      --bed region.chr19.med-variants.bed --required-dp 1 --genotyper streaming \
      --debug-provenance --liftover-fields --mem-gbytes 60 --output-dir $STORE
EOF
    exit 1
fi

cargo build --release -p glnexus-export
rm -rf "$OUT"
mkdir -p "$OUT"

/usr/bin/time -v ./target/release/varoco-export --format vcz --input-dir "$STORE" \
    --contig "$CONTIG" --liftover-fields --jobs "$JOBS" --output "$OUT/store.vcz" \
    2> "$OUT/convert.time"

grep -E "Elapsed|Maximum resident|User time|System time|Percent of CPU" "$OUT/convert.time"
echo "store bytes: $(du -sb "$OUT/store.vcz" | cut -f1)"
echo "object count: $(find "$OUT/store.vcz" -type f | wc -l)"

# Correctness over a region rather than the whole store: the per-cell harness on 3.5B cells would
# dominate the run. NOTE: --regions forces the SINGLE-WORKER Pass 2 (a region filter drops rows
# inside the reader, so a worker cannot derive its row-group span from its chunk range), so this
# leg validates the single-worker encoder at 25k width. The sharded path's per-cell gate is
# validate_vcz_5k.sh on t_base (13 workers, 0/63,620,000); sharded worker-count independence at 25k is not
# per-cell gated, but IS byte-identity gated: an 8-worker and a 16-worker whole-store export of
# test_25k_liftover (2026-09-11) are byte-identical across all 5,884 objects / 5,851,405,497 B
# (`diff -r`), which covers the sharded x three-sample-chunk-block cross (10k/10k/5k) and the
# 3,732-row leading discard that t_base's single sample-chunk block cannot exercise.
./target/release/varoco-export --format bcf --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --regions "$REGION" --output "$OUT/region.bcf"
rm -rf "$OUT/region.vcz"
./target/release/varoco-export --format vcz --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --regions "$REGION" --output "$OUT/region.vcz"
echo "region $REGION selected $(uv run --with zarr,numcodecs,numpy python -c "
import zarr; print(zarr.open_group('$OUT/region.vcz', mode='r')['variant_position'].shape[0])
") of the store's variants"
uv run --with zarr,numcodecs,numpy,cyvcf2 python scripts/compare_vcz.py \
    "$OUT/region.vcz" "$OUT/region.bcf"
