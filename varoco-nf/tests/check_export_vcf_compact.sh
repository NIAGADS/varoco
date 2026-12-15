#!/usr/bin/env bash
# Real-data gate for --export_format vcf-compact through Nextflow, on-prem AND aws-sim paths.
# check_stub_export.sh proves the wiring and the published name; this proves the command lines the
# processes build, by requiring the pipeline's records and header to equal the same store exported
# by varoco-export directly. scripts/validate_vcf_compact.sh is the oracle for that direct export.
#
# Runs with the default liftover_fields=true on a store that HAS the sidecar: varoco-export rejects
# --liftover-fields for vcf-compact, so this fails if any task passes it. Defaults to t_base, not
# test_5k: test_5k has one row group, so a 4-way fan-out would put every record in shard 0 and the
# concat would join nothing.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
STORE="${1:-$PWD/../t_base}"
CONTIG="${2:-chr19}"
BIN="${VAROCO_EXPORT:-$PWD/../target/release/varoco-export}"

[ -d "$STORE" ] || { echo "check_export_vcf_compact: SKIP (no store at $STORE)"; exit 0; }
[ -x "$BIN" ]   || { echo "check_export_vcf_compact: SKIP (no binary at $BIN; cargo build --release -p glnexus-export)"; exit 0; }
[ -f "$STORE/format_fields.parquet" ] \
  || echo "check_export_vcf_compact: WARN ($STORE has no sidecar, so the --liftover-fields suppression goes untested)"

R="runs/_vcf_compact"; rm -rf "$R"; mkdir -p "$R/direct"
fail=0
printf '%s\t58617616\n' "$CONTIG" > "$R/contig.fai"
printf '%s:100000-150000\n%s:160000-200000\n' "$CONTIG" "$CONTIG" > "$R/regions.txt"

records() { zcat "$1" | grep -v '^#'; }
# `##bcftools_concat*` lines carry each run's own shard paths.
header() { zcat "$1" | grep '^#' | grep -v '^##bcftools_'; }

for sel in whole regionsfile; do
  direct_flags=""; nf_flags=""
  if [ "$sel" = regionsfile ]; then
    direct_flags="--regions-file $R/regions.txt"
    nf_flags="--export_regions_file $PWD/$R/regions.txt"
  fi
  "$BIN" --input-dir "$STORE" --contig "$CONTIG" --format vcf-compact --fai "$R/contig.fai" \
      --output "$R/direct/$sel.vcf.gz" $direct_flags >/dev/null 2>&1 \
    || { echo "check_export_vcf_compact[$sel]: FAIL (direct export errored)"; fail=1; continue; }

  for prof in test test,local_aws_sim; do
    tag=$([ "$prof" = test ] && echo onprem || echo aws)
    log="$R/$tag-$sel.log"
    nextflow run main.nf -profile "$prof" --mode export --export_format vcf-compact \
        --export_shards 4 --export_fai "$PWD/$R/contig.fai" --chrom "$CONTIG" \
        --input_store "$STORE" --storage_base "$PWD/$R/$tag-$sel" $nf_flags > "$log" 2>&1
    pub="$R/$tag-$sel/varoco/$CONTIG/$CONTIG.compact.vcf.gz"
    problems=""
    if [ ! -f "$pub" ]; then problems="missing $pub"
    else
      [ -f "$pub.csi" ] || problems="$problems missing:.csi"
      count=$(records "$pub" | wc -l)
      [ "$count" -gt 0 ] || problems="$problems zero-records"
      cmp -s <(records "$pub") <(records "$R/direct/$sel.vcf.gz") || problems="$problems records-differ"
      cmp -s <(header "$pub") <(header "$R/direct/$sel.vcf.gz") || problems="$problems header-differs"
    fi
    if [ -z "$problems" ]; then
      echo "check_export_vcf_compact[$tag/$sel]: PASS ($count records identical to direct export)"
    else
      echo "check_export_vcf_compact[$tag/$sel]: FAIL ($problems)"
      tail -6 "$log" | sed 's/^/    | /'
      fail=1
    fi
  done
done

exit $fail
