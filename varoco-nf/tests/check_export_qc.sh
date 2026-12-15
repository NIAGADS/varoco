#!/usr/bin/env bash
# Real-data gate for --export_enable_qc through Nextflow, on-prem AND aws-sim paths.
# check_stub_export.sh proves the wiring and the published names; this proves the command lines the
# processes build, by requiring every published companion to be BYTE-IDENTICAL to the one
# varoco-export writes directly, and the masked records to equal a direct export's.
# scripts/validate_export_qc.sh is the oracle for those direct exports.
#
# Defaults to t_base: test_5k has one row group, so a 4-way fan-out would put every record in shard 0.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
STORE="${1:-$PWD/../t_base}"
CONTIG="${2:-chr19}"
BIN="${VAROCO_EXPORT:-$PWD/../target/release/varoco-export}"
SHARDS=4

[ -d "$STORE" ] || { echo "check_export_qc: SKIP (no store at $STORE)"; exit 0; }
[ -x "$BIN" ]   || { echo "check_export_qc: SKIP (no binary at $BIN; cargo build --release -p glnexus-export)"; exit 0; }

R="runs/_export_qc"; rm -rf "$R"; mkdir -p "$R/direct"
fail=0
printf '%s\t58617616\n' "$CONTIG" > "$R/contig.fai"
printf '%s:100000-150000\n%s:160000-200000\n' "$CONTIG" "$CONTIG" > "$R/regions.txt"

# Non-default thresholds on the fan-out leg, so a dropped --qc-min-dp/--qc-min-gq cannot pass.
fanout_qc="--enable-qc --qc-min-dp 12 --qc-min-gq 25"
# The pipeline's default liftover_fields=true adds --liftover-fields to bcf whenever the sidecar exists.
lf=""
[ -f "$STORE/format_fields.parquet" ] && lf="--liftover-fields"
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format bcf --fai "$R/contig.fai" \
    --output "$R/direct/whole.bcf" $fanout_qc $lf >/dev/null 2>&1 || { echo "check_export_qc: FAIL (direct bcf errored)"; exit 1; }
for i in $(seq 0 $((SHARDS - 1))); do
  "$BIN" --input-dir "$STORE" --contig "$CONTIG" --format bcf --fai "$R/contig.fai" \
      --shards "$SHARDS" --shard-id "$i" --output "$R/direct/shard_$i.bcf" $fanout_qc $lf >/dev/null 2>&1 \
    || { echo "check_export_qc: FAIL (direct shard $i errored)"; exit 1; }
done
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format vcf-compact --fai "$R/contig.fai" \
    --regions-file "$R/regions.txt" --output "$R/direct/regions.compact.vcf.gz" --enable-qc >/dev/null 2>&1 \
  || { echo "check_export_qc: FAIL (direct regions-file errored)"; exit 1; }
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format pgen --jobs 4 \
    --output "$R/direct/fileset" --enable-qc >/dev/null 2>&1 \
  || { echo "check_export_qc: FAIL (direct pgen errored)"; exit 1; }

records() { bcftools view -H "$1"; }
# `##bcftools_*` lines carry each run's own shard paths.
header() { bcftools view -h "$1" | grep -v '^##bcftools_'; }

# The README's contract for shard companions: concatenated in numeric shard order they are the
# single-process companion, row for row.
shard_union_matches() {
  uv run --with polars python - "$1" "$2" <<'EOF'
import sys, glob, re, polars as pl
directory, single = sys.argv[1], sys.argv[2]
parts = sorted(glob.glob(f"{directory}/*.shard_*.qc.parquet"),
               key=lambda path: int(re.search(r"\.shard_(\d+)\.qc\.parquet$", path).group(1)))
union = pl.concat([pl.read_parquet(part) for part in parts])
reference = pl.read_parquet(single)
sys.exit(0 if union.height > 0 and union.equals(reference) else 1)
EOF
}

for prof in test test,local_aws_sim; do
  tag=$([ "$prof" = test ] && echo onprem || echo aws)

  log="$R/$tag-fanout.log"
  nextflow run main.nf -profile "$prof" --mode export --export_format bcf --export_shards "$SHARDS" \
      --export_fai "$PWD/$R/contig.fai" --chrom "$CONTIG" --input_store "$STORE" \
      --storage_base "$PWD/$R/$tag-fanout" --export_enable_qc --export_qc_min_dp 12 --export_qc_min_gq 25 \
      > "$log" 2>&1
  out="$R/$tag-fanout/varoco/$CONTIG"
  problems=""
  if [ ! -f "$out/$CONTIG.bcf" ]; then problems="missing $CONTIG.bcf"
  else
    cmp -s <(records "$out/$CONTIG.bcf") <(records "$R/direct/whole.bcf") || problems="$problems records-differ"
    cmp -s <(header "$out/$CONTIG.bcf") <(header "$R/direct/whole.bcf") || problems="$problems header-differs"
    # Not grep -q: its early exit SIGPIPEs bcftools, which pipefail reports as a failure.
    header "$out/$CONTIG.bcf" | grep -x '##varoco_exportQC=min_dp=12,min_gq=25' >/dev/null || problems="$problems no-qc-header"
    for i in $(seq 0 $((SHARDS - 1))); do
      cmp -s "$out/$CONTIG.bcf.shard_$i.qc.parquet" "$R/direct/shard_$i.bcf.qc.parquet" || problems="$problems shard_$i-companion"
    done
    shard_union_matches "$out" "$R/direct/whole.bcf.qc.parquet" || problems="$problems shard-union-differs"
  fi
  if [ -z "$problems" ]; then echo "check_export_qc[$tag/fanout]: PASS ($SHARDS shard companions byte-identical, union == single-process)"
  else echo "check_export_qc[$tag/fanout]: FAIL ($problems)"; tail -6 "$log" | sed 's/^/    | /'; fail=1; fi

  log="$R/$tag-regions.log"
  nextflow run main.nf -profile "$prof" --mode export --export_format vcf-compact \
      --export_fai "$PWD/$R/contig.fai" --chrom "$CONTIG" --input_store "$STORE" \
      --storage_base "$PWD/$R/$tag-regions" --export_regions_file "$PWD/$R/regions.txt" --export_enable_qc \
      > "$log" 2>&1
  pub="$R/$tag-regions/varoco/$CONTIG/$CONTIG.compact.vcf.gz.qc.parquet"
  if cmp -s "$pub" "$R/direct/regions.compact.vcf.gz.qc.parquet"; then echo "check_export_qc[$tag/regionsfile]: PASS"
  else echo "check_export_qc[$tag/regionsfile]: FAIL (companion missing or differs)"; tail -6 "$log" | sed 's/^/    | /'; fail=1; fi

  log="$R/$tag-pgen.log"
  nextflow run main.nf -profile "$prof" --mode export --export_format pgen --export_jobs 4 \
      --chrom "$CONTIG" --input_store "$STORE" --storage_base "$PWD/$R/$tag-pgen" --export_enable_qc \
      > "$log" 2>&1
  pub="$R/$tag-pgen/varoco/$CONTIG/$CONTIG.pgen.qc.parquet"
  if cmp -s "$pub" "$R/direct/fileset.qc.parquet"; then echo "check_export_qc[$tag/pgen]: PASS"
  else echo "check_export_qc[$tag/pgen]: FAIL (companion missing or differs)"; tail -6 "$log" | sed 's/^/    | /'; fail=1; fi
done

exit $fail
