#!/usr/bin/env bash
# Real-S3 gates for `varoco-export --input-dir s3://` and `--join-shards`. Uses the dev prefix of
# the work bucket and removes it on exit. Every S3 GET from an on-prem box is billable egress, so
# only the store-root parquet files an export reads are uploaded (never coverage/ or observations_*).
# G1: for bcf/vcf/vcf-compact, every subsetting and shard mode exported from the local store and from
#     its S3 copy must be byte-identical (output, .csi, .qc.parquet). Both sides come from the same
#     binary, so the header's version line matches and a raw cmp is valid.
# G2: the S3-input vcf shards, joined server-side, must equal `bcftools concat -n` of the local
#     shards, and the merged CSI must find every record, seams included.
# Run on t_base chr19: test_5k has one row group, so its shard legs are degenerate.
# Exit codes: 0 = ALL PASS (the full default matrix only), 1 = a check failed, 2 = cannot run,
# 3 = PARTIAL PASS (FORMATS or G1_LEGS narrowed the run, so it is not the gate).
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

store=${1:-t_base}
contig=${2:-chr19}
formats=${FORMATS:-"bcf vcf vcf-compact"}
# G1 legs to run; G2 needs "shards" and the vcf format. Narrowing them is for iterating on the script,
# and such a run can never print ALL PASS (see finish).
legs=${G1_LEGS:-"whole shards regions samples liftover qc"}
bucket=${WORK_BUCKET:?set WORK_BUCKET to a bucket name you can write to}
bin=./target/release/varoco-export
libs=/usr/lib/x86_64-linux-gnu
shard_count=4
random_records=200

# bcftools needs the multiarch dir or it dies with `undefined symbol: bcf_format_gt_v2`; a function
# scopes it to bcftools, since exporting it globally breaks pyarrow's own libarrow.
bcf() { LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" bcftools "$@"; }

# Exit 2, not 0: a gate that cannot run must not read as green to a caller testing `exit 0`.
[ -x "$bin" ] || { echo "SKIP: $bin not built (cargo build --release -p glnexus-export)"; exit 2; }
[ -d "$store" ] || { echo "SKIP: store $store not present"; exit 2; }
bcf --version >/dev/null 2>&1 || { echo "SKIP: bcftools does not run"; exit 2; }
aws sts get-caller-identity >/dev/null 2>&1 || { echo "SKIP: no AWS credentials"; exit 2; }
for name in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet format_fields.parquet; do
    [ -f "$store/$name" ] || { echo "SKIP: $store/$name not present"; exit 2; }
done

stamp="$(date +%Y%m%dT%H%M%S)-$$"
prefix="s3://$bucket/dev/export-s3/$stamp"
work=$(mktemp -d) || exit 1
cleanup() {
    local status=$? job
    # An interrupted run must not leave exports reading the prefix being removed; a job's export is its child.
    for job in $(jobs -p); do
        kill "$job" $(pgrep -P "$job") 2>/dev/null
    done
    aws s3 rm --recursive --quiet "$prefix/" >/dev/null 2>&1 \
        || echo "WARN: could not remove $prefix/; remove it by hand: aws s3 rm --recursive $prefix/" >&2
    rm -rf "$work"
    exit "$status"
}
trap cleanup EXIT
fail=0
uploaded_bytes=0

check() { # check <label> <got> <want>
    if [ "$2" = "$3" ]; then echo "PASS | $1 | $2"
    else echo "FAIL | $1 | got $2 want $3"; fail=1; fi
}

# ALL PASS is reserved for the full default matrix: a narrowed run must not read as the gate.
finish() {
    if [ "$fail" -ne 0 ]; then echo "FAILURES ABOVE"; exit 1; fi
    if [ -n "${FORMATS:-}" ] || [ -n "${G1_LEGS:-}" ]; then
        echo "PARTIAL PASS (narrowed: FORMATS=${FORMATS:-<default>} G1_LEGS=${G1_LEGS:-<default>})"
        exit 3
    fi
    echo "ALL PASS"
    exit 0
}

receive_bytes() {
    local interface
    interface=$(ip route show default 2>/dev/null | awk '{for (i = 1; i < NF; i++) if ($i == "dev") { print $(i + 1); exit }}')
    [ -n "$interface" ] && cat "/sys/class/net/$interface/statistics/rx_bytes" 2>/dev/null || echo 0
}

upload() { # upload <local file> <s3 url>
    aws s3 cp --quiet "$1" "$2" || return 1
    uploaded_bytes=$((uploaded_bytes + $(stat -c %s "$1")))
}

for name in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet format_fields.parquet chrom_map.parquet; do
    [ -f "$store/$name" ] || continue
    upload "$store/$name" "$prefix/store/$name" || { echo "SKIP: upload of $name failed"; exit 2; }
done
echo "store: $store -> $prefix/store/"

printf '%s\t258000000\n' "$contig" > "$work/contig.fai"
uv run --with pyarrow python -c "
import pyarrow.parquet as pq
names = pq.read_table('$store/sample_map.parquet').to_pydict()['sample_name']
open('$work/keep.txt','w').write('\n'.join(names[:50]) + '\n')
" || { echo "SKIP: could not read sample names"; exit 2; }

region="$contig:100000-200000"
rx_before=$(receive_bytes)

# S3 reads are latency-bound (one ranged GET per column chunk of each row group), so the pairs run
# concurrently and their verdicts print in launch order.
mkdir -p "$work/local" "$work/s3" "$work/results"
pair_count=0
max_parallel=${MAX_PARALLEL:-8}

# run_pair_now <label> <format> <output name> <args...>: the same export from the local store and the S3 copy.
run_pair_now() {
    local label=$1 format=$2 name=$3
    shift 3
    local status=0
    "$bin" -i "$store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        -o "$work/local/$name" "$@" > "$work/local/$name.log" 2>&1 || status=1
    "$bin" -i "$prefix/store" --contig "$contig" --format "$format" --fai "$work/contig.fai" \
        -o "$work/s3/$name" "$@" > "$work/s3/$name.log" 2>&1 || status=1
    if [ "$status" -ne 0 ]; then
        echo "FAIL | $label | export failed: $(tail -n 3 "$work/local/$name.log" "$work/s3/$name.log" | tr '\n' ' ')"; return
    fi
    local suffix compared=0 differing=""
    for suffix in "" .csi .qc.parquet; do
        local local_file="$work/local/$name$suffix" s3_file="$work/s3/$name$suffix"
        [ -e "$local_file" ] || [ -e "$s3_file" ] || continue
        compared=$((compared + 1))
        cmp -s "$local_file" "$s3_file" || differing="$differing ${suffix:-output}"
    done
    if [ "$compared" -eq 0 ]; then echo "FAIL | $label | no output files to compare"
    elif [ -n "$differing" ]; then echo "FAIL | $label | differs:$differing"
    else echo "PASS | $label | $compared file(s) byte-identical, $(stat -c %s "$work/s3/$name") bytes"; fi
}
run_pair() {
    pair_count=$((pair_count + 1))
    while [ "$(jobs -rp | wc -l)" -ge "$max_parallel" ]; do wait -n; done
    echo "$1" > "$work/results/$(printf '%04d' "$pair_count").label"
    run_pair_now "$@" > "$work/results/$(printf '%04d' "$pair_count")" &
}
# A pair killed before its verdict leaves an empty or missing result, which must fail, not pass silently.
flush_results() {
    wait
    local number result verdicts
    for number in $(seq 1 "$pair_count"); do
        result="$work/results/$(printf '%04d' "$number")"
        verdicts=$(grep -cE '^(PASS|FAIL) ' "$result" 2>/dev/null)
        if [ "${verdicts:-0}" -ne 1 ]; then
            echo "FAIL | $(cat "$result.label" 2>/dev/null) | ${verdicts:-0} verdicts in its result, not 1"; fail=1
            continue
        fi
        cat "$result"
        if grep -q '^FAIL' "$result"; then fail=1; fi
    done
    return 0
}

for format in $formats; do
    case $format in
        bcf) extension=bcf ;;
        vcf) extension=vcf.gz ;;
        vcf-compact) extension=compact.vcf.gz ;;
        *) echo "SKIP: unknown format $format"; exit 2 ;;
    esac
    has_leg() { case " $legs " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
    has_leg whole && run_pair "$format whole" "$format" "whole.$format.$extension"
    if has_leg shards; then
        for shard in $(seq 0 $((shard_count - 1))); do
            run_pair "$format shard $shard/$shard_count" "$format" "s$shard.$format.$extension" \
                --shards "$shard_count" --shard-id "$shard"
        done
    fi
    has_leg regions && run_pair "$format regions" "$format" "region.$format.$extension" --regions "$region"
    has_leg samples && run_pair "$format samples-file" "$format" "samples.$format.$extension" --samples-file "$work/keep.txt"
    # --liftover-fields is rejected by vcf-compact.
    if has_leg liftover && [ "$format" != vcf-compact ]; then
        run_pair "$format liftover-fields" "$format" "liftover.$format.$extension" --liftover-fields
    fi
    has_leg qc && run_pair "$format enable-qc" "$format" "qc.$format.$extension" --enable-qc
done
flush_results

# G2 joins the vcf shards, so a run without them has nothing to join.
case " $formats |$legs " in *" vcf "*"shards"*) ;; *) echo "NOTE | G2 skipped: needs FORMATS with vcf and G1_LEGS with shards"; finish ;; esac

: > "$work/shards.txt"
for shard in $(seq 0 $((shard_count - 1))); do
    shard_name="s$shard.vcf.vcf.gz"
    upload "$work/s3/$shard_name" "$prefix/shards/$shard_name" \
        && upload "$work/s3/$shard_name.csi" "$prefix/shards/$shard_name.csi" \
        || { echo "FAIL | G2 | could not upload shard $shard"; fail=1; }
    echo "$prefix/shards/$shard_name" >> "$work/shards.txt"
done

joined_url="$prefix/join/joined.vcf.gz"
if "$bin" --join-shards "$work/shards.txt" --output "$joined_url" > "$work/join.log" 2>&1; then
    echo "PASS | join ran | $(tail -1 "$work/join.log")"
else
    echo "FAIL | join ran | exit $?:"; tail -5 "$work/join.log"; fail=1
fi

# KeyCount, not `ls | wc -l`, so a failed listing cannot read as 0; --no-paginate, as paginated KeyCount of no keys is None.
if ! shards_left=$(aws s3api list-objects-v2 --bucket "$bucket" --prefix "dev/export-s3/$stamp/shards/" \
        --no-paginate --query KeyCount --output text 2> "$work/list_shards.err"); then
    shards_left="listing failed: $(tr '\n' ' ' < "$work/list_shards.err")"
fi
check "join deleted the shards and their .csi" "$shards_left" 0

mkdir -p "$work/joined"
if aws s3 cp --quiet "$joined_url" "$work/joined/joined.vcf.gz" && aws s3 cp --quiet "$joined_url.csi" "$work/joined/joined.vcf.gz.csi"; then
    # aws cp keeps S3's LastModified, and the join uploads the .csi first, so htslib would warn on every query.
    touch "$work/joined/joined.vcf.gz.csi"
    local_shards=()
    for shard in $(seq 0 $((shard_count - 1))); do local_shards+=("$work/local/s$shard.vcf.vcf.gz"); done
    bcf concat -n -o "$work/concat.vcf.gz" "${local_shards[@]}" > /dev/null 2>&1 || { echo "FAIL | concat -n of local shards failed"; fail=1; }

    joined_text=$(bcf view --no-version "$work/joined/joined.vcf.gz" | md5sum)
    concat_text=$(bcf view --no-version "$work/concat.vcf.gz" | md5sum)
    check "joined text == concat -n text (md5 of bcftools view)" "$joined_text" "$concat_text"

    want_records=$(bcf view -H "$work/concat.vcf.gz" | wc -l)
    check "the joined shards hold records" "$([ "$want_records" -gt 0 ] && echo yes || echo "no ($want_records)")" yes
    check "index -n == record count" "$(bcf index -n "$work/joined/joined.vcf.gz" 2>/dev/null)" "$want_records"

    bcf query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$work/concat.vcf.gz" > "$work/keys.tsv"
    : > "$work/probe_lines.txt"
    shuf -n "$random_records" --random-source=<(yes) "$work/keys.tsv" >> "$work/probe_lines.txt"
    # Seams are where a shifted CSI chunk would lose a record: every shard's first and last.
    for shard_file in "${local_shards[@]}"; do
        bcf query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$shard_file" | sed -n '1p;$p' >> "$work/probe_lines.txt"
    done
    probes=0 missed=0
    while IFS=$'\t' read -r probe_chrom probe_pos probe_ref probe_alt; do
        probes=$((probes + 1))
        bcf query -r "$probe_chrom:$probe_pos-$probe_pos" -f '%CHROM\t%POS\t%REF\t%ALT\n' "$work/joined/joined.vcf.gz" \
            | grep -Fxq "$probe_chrom"$'\t'"$probe_pos"$'\t'"$probe_ref"$'\t'"$probe_alt" || missed=$((missed + 1))
    done < "$work/probe_lines.txt"
    check "indexed lookups probed records" "$([ "$probes" -gt 0 ] && echo yes || echo "no ($probes)")" yes
    check "indexed lookups ($probes: $random_records random + seam first/last) missed" "$missed" 0
else
    echo "FAIL | G2 | could not download the joined output"; fail=1
fi

rx_after=$(receive_bytes)
echo "INFO | uploaded $uploaded_bytes bytes; host received ~$((rx_after - rx_before)) bytes during the exports and join (all traffic, so an upper bound)"
finish
