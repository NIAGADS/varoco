#!/usr/bin/env bash
# Real-data gate for --export_format plink|pgen through Nextflow, on-prem AND aws-sim paths.
# check_stub_export.sh proves the wiring and the published paths; this proves the command line the
# process actually builds is correct, by requiring the pipeline's fileset to be BYTE-IDENTICAL to
# the same store exported by varoco-export directly. That equivalence is what lets the binary's
# own oracle gates (scripts/validate_{plink,pgen}_5k.sh) stand in for correctness here.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
STORE="${1:-$PWD/../test_5k}"
CONTIG="${2:-chr19}"
BIN="${VAROCO_EXPORT:-$PWD/../target/release/varoco-export}"

[ -d "$STORE" ] || { echo "check_export_fileset: SKIP (no store at $STORE; build one with scripts/run_5k.sh)"; exit 0; }
[ -x "$BIN" ]   || { echo "check_export_fileset: SKIP (no binary at $BIN; cargo build --release -p glnexus-export)"; exit 0; }

R="runs/_fileset"; rm -rf "$R"; mkdir -p "$R/direct"
fail=0

for fmt in plink pgen; do
  case "$fmt" in
    plink) exts="bed bim fam" ;;
    pgen)  exts="pgen pvar psam" ;;
  esac
  # --jobs 4 on both sides: the shard split feeds the native concat, so a join bug would change
  # these bytes. Comparing two single-shard exports would test nothing about the join.
  "$BIN" --input-dir "$STORE" --contig "$CONTIG" --format "$fmt" --jobs 4 \
      --output "$R/direct/$fmt" >/dev/null 2>&1 \
    || { echo "check_export_fileset[$fmt]: FAIL (direct export errored)"; fail=1; continue; }

  for prof in test test,local_aws_sim; do
    tag=$([ "$prof" = test ] && echo onprem || echo aws)
    nextflow run main.nf -profile "$prof" --mode export --export_format "$fmt" --export_jobs 4 \
        --chrom "$CONTIG" --input_store "$STORE" --storage_base "$PWD/$R/$tag-$fmt" >/dev/null 2>&1
    diffs=""
    for ext in $exts; do
      pub="$R/$tag-$fmt/varoco/$CONTIG/$CONTIG.$ext"
      if [ ! -f "$pub" ]; then diffs="$diffs missing:$ext"
      elif ! cmp -s "$pub" "$R/direct/$fmt.$ext"; then diffs="$diffs differs:$ext"
      fi
    done
    if [ -z "$diffs" ]; then echo "check_export_fileset[$tag/$fmt]: PASS (3 members byte-identical to direct --jobs 4)"
    else echo "check_export_fileset[$tag/$fmt]: FAIL ($diffs)"; fail=1; fi
  done
done

exit $fail
