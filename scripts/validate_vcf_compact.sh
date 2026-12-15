#!/usr/bin/env bash
# vcf-compact gate: every `--format vcf-compact` export must equal the `--format vcf` export of
# the same store and flags with FORMAT replaced by `GT` and each sample column cut at its first
# `:`. Records are compared as RAW TEXT: going through bcftools would re-render AF floats and hide
# a formatting divergence. A separate bcftools leg checks the same equivalence semantically.
# Run on t_base chr19 for real coverage: test_5k has one row group, so its sharded legs are
# degenerate.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

store=${1:-t_base}
contig=${2:-chr19}
region=${3:-$contig:100000-200000}
bin=./target/release/varoco-export
# EXTRA_FLAGS (e.g. --enable-qc) is appended to every varoco-export call, so the same comparison
# runs on masked exports.
read -ra extra_flags <<< "${EXTRA_FLAGS:-}"

# Exit 2, not 0: a gate that cannot run must not read as green to a caller testing `exit 0`.
[ -x "$bin" ] || { echo "SKIP: $bin not built (cargo build --release -p glnexus-export)"; exit 2; }
[ -d "$store" ] || { echo "SKIP: store $store not present"; exit 2; }

work=$(mktemp -d) || exit 1
trap 'rm -rf "$work"' EXIT
fail=0

uv run --with pyarrow python -c "
import pyarrow.parquet as pq
names = pq.read_table('$store/sample_map.parquet').to_pydict()['sample_name']
open('$work/keep.txt','w').write('\n'.join(names[1::7]) + '\n')
" || exit 1
printf '%s:100000-150000\n%s:160000-200000\n' "$contig" "$contig" > "$work/regions.txt"

cut_back() {
    zcat "$1" | awk 'BEGIN { FS = OFS = "\t" }
        /^#/ { next }
        { if (NF > 8) { $9 = "GT"; for (i = 10; i <= NF; i++) sub(/:.*/, "", $i) } print }'
}
records() { zcat "$1" | grep -v '^#'; }
# `##bcftools_concat*` lines carry the per-run temp paths of --jobs/--regions-file shards.
header_without_dropped_fields() {
    zcat "$1" | grep '^#' | grep -v -e '^##FORMAT=<ID=DP,' -e '^##FORMAT=<ID=GQ,' \
        -e '^##FORMAT=<ID=RNC,' -e '^##bcftools_concat'
}
header() { zcat "$1" | grep '^#' | grep -v '^##bcftools_concat'; }

# leg <label> <varoco-export flags...>: export both formats with the same flags, then compare.
leg() {
    local label=$1; shift
    local format
    for format in vcf vcf-compact; do
        "$bin" -i "$store" --contig "$contig" --format "$format" -o "$work/$label.$format.vcf.gz" "$@" \
            "${extra_flags[@]}" >"$work/$label.$format.log" 2>&1 || {
            echo "FAIL | $label | --format $format export failed:"; tail -5 "$work/$label.$format.log"
            fail=1; return; }
    done
    local full=$work/$label.vcf.vcf.gz compact=$work/$label.vcf-compact.vcf.gz
    local count
    count=$(records "$compact" | wc -l)
    if [ "$count" -eq 0 ]; then
        echo "FAIL | $label | zero records: nothing was compared"; fail=1; return
    fi
    if cmp -s <(cut_back "$full") <(records "$compact"); then
        echo "PASS | $label | records identical ($count)"
    else
        echo "FAIL | $label | records differ:"; diff <(cut_back "$full") <(records "$compact") | head -5; fail=1
    fi
    if cmp -s <(header_without_dropped_fields "$full") <(header "$compact"); then
        echo "PASS | $label | header identical bar DP/GQ/RNC"
    else
        echo "FAIL | $label | header differs:"; diff <(header_without_dropped_fields "$full") <(header "$compact"); fail=1
    fi
}

leg whole
leg jobs4 --jobs 4
leg region "--regions=$region"
leg region-jobs3 "--regions=$region" --jobs 3
leg regions-file --regions-file "$work/regions.txt"
leg samples --samples-file "$work/keep.txt"
leg samples-exclude --samples-file "^$work/keep.txt"
leg region-samples-jobs2 "--regions=$region" --samples-file "$work/keep.txt" --jobs 2

# Semantic leg, independent of this script's awk: bcftools drops the three fields from the
# standard export and must arrive at the same records it reads from the compact one.
if cmp -s <(bcftools annotate -x FORMAT/DP,FORMAT/GQ,FORMAT/RNC "$work/whole.vcf.vcf.gz" | bcftools view -H) \
          <(bcftools view -H "$work/whole.vcf-compact.vcf.gz"); then
    echo "PASS | bcftools annotate -x DP,GQ,RNC == compact"
else
    echo "FAIL | bcftools annotate -x DP,GQ,RNC != compact"; fail=1
fi

# The .csi must answer a region query exactly as the standard export's does.
want=$(bcftools view -H -r "$region" "$work/whole.vcf.vcf.gz" | wc -l)
got=$(bcftools view -H -r "$region" "$work/whole.vcf-compact.vcf.gz" | wc -l)
if [ "$got" = "$want" ] && [ "$got" -gt 0 ]; then
    echo "PASS | indexed region query | $got records"
else
    echo "FAIL | indexed region query | got $got want $want"; fail=1
fi

if "$bin" -i "$store" --contig "$contig" --format vcf-compact --liftover-fields \
        -o "$work/liftover.vcf.gz" "${extra_flags[@]}" >/dev/null 2>&1; then
    echo "FAIL | --liftover-fields was accepted"; fail=1
else
    echo "PASS | --liftover-fields rejected"
fi

[ "$fail" -eq 0 ] && echo "ALL PASS" || echo "FAILURES ABOVE"
exit "$fail"
