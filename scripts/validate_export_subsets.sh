#!/usr/bin/env bash
# Every format x region x samples combination of varoco-export, checked against a bcftools
# oracle over a full export of the same store. Guards the pipeline-visible contract: a region
# restriction and a sample selection must compose, and a SHARDED region export must equal the
# unsharded one (row groups partition records, so a boundary must neither drop nor duplicate).
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

store=${1:-test_5k}
contig=${2:-chr19}
bin=./target/release/varoco-export
libs=/usr/lib/x86_64-linux-gnu

# bcftools needs the multiarch dir or it dies with `undefined symbol: bcf_format_gt_v2`.
# varoco-export SPAWNS bcftools itself for --jobs and --regions-file concat/index, and a child
# inherits the ENVIRONMENT, not a shell function -- so the binary needs the variable too, or
# those two paths fail with `bcftools concat failed (exit status: 127)`. Do NOT export it
# globally: it breaks pyarrow's own libarrow (undefined symbol in libarrow_acero).
bcf() { LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" bcftools "$@"; }
vex() { LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" "$bin" "$@"; }

# Exit 2, not 0: a gate that cannot run must not read as green to a caller testing `exit 0`.
[ -x "$bin" ] || { echo "SKIP: $bin not built (cargo build --release -p glnexus-export)"; exit 2; }
[ -d "$store" ] || { echo "SKIP: store $store not present"; exit 2; }

work=$(mktemp -d) || exit 1
trap 'rm -rf "$work"' EXIT
fail=0
check() { # check <label> <got> <want>
    if [ "$2" = "$3" ]; then echo "PASS | $1 | $2"
    else echo "FAIL | $1 | got $2 want $3"; fail=1; fi
}

printf '%s\t258000000\n' "$contig" > "$work/contig.fai"
# No LD_LIBRARY_PATH here on purpose -- it breaks pyarrow's bundled libarrow.
uv run --with pyarrow python -c "
import pyarrow.parquet as pq
names = pq.read_table('$store/sample_map.parquet').to_pydict()['sample_name']
open('$work/keep.txt','w').write('\n'.join(names[:3]) + '\n')
print(pq.ParquetFile('$store/genotypes_columnar.parquet').num_row_groups)
" > "$work/rowgroups.txt" || exit 1
row_groups=$(cat "$work/rowgroups.txt")
total_samples=$(uv run --with pyarrow python -c "
import pyarrow.parquet as pq
print(len(pq.read_table('$store/sample_map.parquet')))")
echo "store: $store  row_groups=$row_groups  samples=$total_samples"

region="$contig:100000-200000"
printf '%s:100000-150000\n%s:160000-200000\n' "$contig" "$contig" > "$work/regions.txt"

# Reference: a full export, then let bcftools do the subsetting. The oracle is bcftools, never
# this binary -- an oracle built from the code under test proves nothing.
vex -i "$store" --contig "$contig" --format bcf --fai "$work/contig.fai" -o "$work/full.bcf" || exit 1
want_region=$(bcf view -H -r "$region" -S "$work/keep.txt" "$work/full.bcf" | wc -l)
want_multi=$(bcf view -H -r "$contig:100000-150000,$contig:160000-200000" -S "$work/keep.txt" "$work/full.bcf" | wc -l)
echo "oracle: region=$want_region multi-region=$want_multi"

want_all=$(bcf view -H "$work/full.bcf" | wc -l)

for format in bcf vcf; do
    ext=$([ "$format" = vcf ] && echo vcf.gz || echo bcf)
    vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        --regions "$region" --samples-file "$work/keep.txt" -o "$work/r.$ext" || fail=1
    check "$format region+samples records" "$(bcf view -H "$work/r.$ext" | wc -l)" "$want_region"
    check "$format region+samples samples" "$(bcf query -l "$work/r.$ext" | wc -l)" 3

    vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        --regions-file "$work/regions.txt" --samples-file "$work/keep.txt" -o "$work/rf.$ext" || fail=1
    check "$format regionsfile+samples records" "$(bcf view -H "$work/rf.$ext" | wc -l)" "$want_multi"

    # samples only, no region: every site survives, only the sample axis narrows.
    vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        --samples-file "$work/keep.txt" -o "$work/s.$ext" || fail=1
    check "$format samples only records" "$(bcf view -H "$work/s.$ext" | wc -l)" "$want_all"
    check "$format samples only samples" "$(bcf query -l "$work/s.$ext" | wc -l)" 3

    # Exclusion form: '^' drops the listed samples instead of keeping them.
    vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        --samples-file "^$work/keep.txt" -o "$work/x.$ext" || fail=1
    check "$format samples exclude" "$(bcf query -l "$work/x.$ext" | wc -l)" "$((total_samples - 3))"

    # Sharded region export must reproduce the unsharded one exactly.
    shards=""
    nonempty=0
    for shard_id in 0 1 2 3; do
        vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
            --regions "$region" --samples-file "$work/keep.txt" \
            --shards 4 --shard-id "$shard_id" -o "$work/s$shard_id.$ext" || fail=1
        shards="$shards $work/s$shard_id.$ext"
        [ "$(bcf view -H "$work/s$shard_id.$ext" | wc -l)" -gt 0 ] && nonempty=$((nonempty + 1))
    done
    bcf concat -n $shards -o "$work/joined.$ext" || fail=1
    check "$format sharded region records" "$(bcf view -H "$work/joined.$ext" | wc -l)" "$want_region"
    check "$format sharded == unsharded POS" \
        "$(bcf query -f '%POS\n' "$work/joined.$ext" | md5sum | cut -d' ' -f1)" \
        "$(bcf query -f '%POS\n' "$work/r.$ext" | md5sum | cut -d' ' -f1)"

    # A shard split can only exercise a BOUNDARY if the region spans >1 row group. On a
    # single-row-group store every record lands in shard 0 and the two checks above hold
    # vacuously -- say so loudly rather than reporting a green that proves nothing.
    if [ "$nonempty" -lt 2 ]; then
        echo "NOTE | $format sharded region split is DEGENERATE ($nonempty non-empty shard of 4;" \
             "store has $row_groups row group(s)) -- the no-drop/no-duplicate property is NOT" \
             "exercised here. Its real coverage is: cargo test -p glnexus-export region_shards_reassemble"
    else
        echo "PASS | $format sharded region split is non-degenerate ($nonempty non-empty shards)"
    fi

    # --jobs must agree with single-process under the same region.
    vex -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        --regions "$region" --samples-file "$work/keep.txt" --jobs 4 -o "$work/j.$ext" || fail=1
    check "$format --jobs region records" "$(bcf view -H "$work/j.$ext" | wc -l)" "$want_region"
done

# GDS: single region only; --regions-file and a sharded region are both rejected by design.
vex -i "$store" --contig "$contig" --format gds --regions "$region" \
    --samples-file "$work/keep.txt" -o "$work/r.gds" || fail=1
[ -s "$work/r.gds" ] && echo "PASS | gds region+samples produced output" || { echo "FAIL | gds"; fail=1; }
vex -i "$store" --contig "$contig" --format gds --samples-file "$work/keep.txt" -o "$work/s.gds" || fail=1
[ -s "$work/s.gds" ] && echo "PASS | gds samples only produced output" || { echo "FAIL | gds samples"; fail=1; }
if vex -i "$store" --contig "$contig" --format gds --regions-file "$work/regions.txt" \
        -o "$work/bad.gds" 2>/dev/null; then
    echo "FAIL | gds --regions-file must be rejected"; fail=1
else
    echo "PASS | gds --regions-file rejected as designed"
fi
# Task 2's guard: clap no longer blocks this, so the binary must.
if vex -i "$store" --contig "$contig" --format gds --regions "$region" \
        --shards 2 --shard-id 0 -o "$work/bad2.gds" 2>/dev/null; then
    echo "FAIL | gds sharded region must be rejected"; fail=1
else
    echo "PASS | gds sharded region rejected as designed"
fi

# PLINK/PGEN: .pvar is one row per SITE so it matches the BCF record count; .bim is one row per
# ALT, so it is only checked for sample count and non-emptiness.
vex -i "$store" --contig "$contig" --format plink --regions "$region" \
    --samples-file "$work/keep.txt" --jobs 4 -o "$work/p" || fail=1
check "plink region+samples fam" "$(wc -l < "$work/p.fam")" 3
[ "$(wc -l < "$work/p.bim")" -ge "$want_region" ] && echo "PASS | plink bim >= sites" || { echo "FAIL | plink bim"; fail=1; }
vex -i "$store" --contig "$contig" --format plink --samples-file "$work/keep.txt" --jobs 4 \
    -o "$work/ps" || fail=1
check "plink samples only fam" "$(wc -l < "$work/ps.fam")" 3

vex -i "$store" --contig "$contig" --format pgen --regions "$region" \
    --samples-file "$work/keep.txt" --jobs 4 -o "$work/g" || fail=1
check "pgen region+samples psam" "$(($(wc -l < "$work/g.psam") - 1))" 3
check "pgen region+samples pvar" "$(grep -vc '^#' "$work/g.pvar")" "$want_region"
vex -i "$store" --contig "$contig" --format pgen --samples-file "$work/keep.txt" --jobs 4 \
    -o "$work/gs" || fail=1
check "pgen samples only psam" "$(($(wc -l < "$work/gs.psam") - 1))" 3
check "pgen samples only pvar" "$(grep -vc '^#' "$work/gs.pvar")" "$want_all"

# --regions-file for the filesets: joined natively (concat_plink_shards/concat_pgen_shards), and
# NOT combinable with --jobs, which is why neither call passes it. Task 6's EXPORT_FILESET must
# drop --jobs in exactly this case.
vex -i "$store" --contig "$contig" --format pgen --regions-file "$work/regions.txt" \
    --samples-file "$work/keep.txt" -o "$work/grf" || fail=1
check "pgen regionsfile+samples pvar" "$(grep -vc '^#' "$work/grf.pvar")" "$want_multi"
vex -i "$store" --contig "$contig" --format plink --regions-file "$work/regions.txt" \
    --samples-file "$work/keep.txt" -o "$work/prf" || fail=1
check "plink regionsfile+samples fam" "$(wc -l < "$work/prf.fam")" 3

if command -v plink2 >/dev/null 2>&1; then
    plink2 --pfile "$work/g" --validate >/dev/null 2>&1 \
        && echo "PASS | pgen plink2 --validate" || { echo "FAIL | pgen plink2 --validate"; fail=1; }
else
    echo "SKIP | plink2 not on PATH (pgen LD-restart validity unverified)"
fi

exit $fail
