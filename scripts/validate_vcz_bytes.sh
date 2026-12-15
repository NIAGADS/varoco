#!/usr/bin/env bash
# Byte-identity gate: BCF and VCF output must not change across a refactor of the shared
# encoder path.
#
#   ./scripts/validate_vcz_bytes.sh record  [store] [contig]   # (re)baseline -- deliberate only
#   ./scripts/validate_vcz_bytes.sh compare [store] [contig]
#
# Baselines live OUTSIDE target/ so `cargo clean` cannot silently delete the thing being
# compared against.
set -euo pipefail
MODE="${1:?usage: validate_vcz_bytes.sh record|compare [store] [contig]}"
case "$MODE" in
    record|compare) ;;
    *) echo "usage: validate_vcz_bytes.sh record|compare [store] [contig]" >&2; exit 1 ;;
esac
STORE="${2:-t_base}"
CONTIG="${3:-chr19}"
OUT="${VCZ_BYTES_DIR:-.vcz-bytes-baseline}"
BCFTOOLS_ENV="LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu"
mkdir -p "$OUT"

# Re-baselining discards the provenance anchor other work is measured against, so it must
# never happen as a side effect of an ordinary `compare` run or a typo'd argument.
if [ "$MODE" = record ] && [ -f "$OUT/baseline.bcf" ] && [ "${VCZ_BYTES_FORCE:-0}" != 1 ]; then
    echo "$OUT/baseline.bcf exists; re-baselining discards the provenance anchor." >&2
    echo "Set VCZ_BYTES_FORCE=1 if that is genuinely what you want." >&2
    exit 1
fi

PREFIX=$([ "$MODE" = record ] && echo baseline || echo compare)
cargo build --release -p glnexus-export
./target/release/varoco-export --format bcf --input-dir "$STORE" \
    --contig "$CONTIG" --liftover-fields --output "$OUT/$PREFIX.bcf"
./target/release/varoco-export --format vcf --input-dir "$STORE" \
    --contig "$CONTIG" --liftover-fields --output "$OUT/$PREFIX.vcf.gz"

# A gate over an empty export is not a gate: two header-only files are trivially identical.
RECORDS=$(env $BCFTOOLS_ENV bcftools index -n "$OUT/$PREFIX.bcf" 2>/dev/null || echo 0)
if [ "$RECORDS" -lt 1000 ]; then
    echo "refusing to gate on $RECORDS records from $STORE $CONTIG" >&2
    exit 1
fi
echo "$PREFIX: $RECORDS records"

if [ "$MODE" = record ]; then
    sha256sum "$OUT/baseline.bcf" "$OUT/baseline.vcf.gz" | tee "$OUT/baseline.sha"
    echo "baselines recorded in $OUT"
    exit 0
fi

for EXT in bcf vcf.gz; do
    [ -f "$OUT/baseline.$EXT" ] || { echo "no baseline.$EXT in $OUT -- run record first" >&2; exit 1; }
done

FAILED=0
for EXT in bcf vcf.gz; do
    if cmp "$OUT/baseline.$EXT" "$OUT/compare.$EXT"; then
        echo "$EXT IDENTICAL"
    else
        echo "$EXT DIFFERS -- this is a failure, not a finding" >&2
        FAILED=1
    fi
done
exit $FAILED
