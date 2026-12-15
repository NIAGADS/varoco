#!/usr/bin/env bash
# Stub-run of the EXPORT sub-workflow: both entry points (standalone --mode export and chained),
# for bcf/vcf/vcf-compact/gds/plink/pgen. Validates wiring + published output paths without the binary or real
# data. plink/pgen publish a three-file fileset off one prefix, so every member is checked — a
# missing .bim/.psam is exactly the failure a single-file check would wave through.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
fail=0

# Standalone --mode export needs a store dir to point at; a stub store is enough (paths only).
store="runs/_stub_export/store/varoco/chr19"
mkdir -p "$store"
touch "$store/genotypes_columnar.parquet" "$store/unified_sites.parquet" "$store/sample_map.parquet"
# A real 2-column file, not /dev/null: export_fai is a STAGED path input, and a character device
# is not something Nextflow can localize into a task dir.
printf 'chr19\t58617616\n' > "runs/_stub_export/stub.fai"

# Both platforms: the aws modules place their final output from inside the task (the head cannot
# reach EFS), the on-prem ones publish with publishDir — different code paths, same expected result.
for prof in test test,local_aws_sim; do
  tag=$([ "$prof" = test ] && echo onprem || echo aws)
  for fmt in bcf vcf vcf-compact gds plink pgen; do
    rm -rf "runs/_stub_export/$tag-$fmt"
    out=$(nextflow run main.nf -stub-run -profile "$prof" --mode export \
            --export_format "$fmt" --export_shards 3 --export_fai "$PWD/runs/_stub_export/stub.fai" \
            --input_store "$PWD/$store" \
            --storage_base "$PWD/runs/_stub_export/$tag-$fmt" 2>&1)
    echo "$out" | tail -3
    case "$fmt" in
      vcf)   exts="vcf.gz" ;;
      vcf-compact) exts="compact.vcf.gz" ;;
      plink) exts="bed bim fam" ;;
      pgen)  exts="pgen pvar psam" ;;
      *)     exts="$fmt" ;;
    esac
    missing=""
    for ext in $exts; do
      pub="runs/_stub_export/$tag-$fmt/varoco/chr19/chr19.$ext"
      [ -f "$pub" ] || missing="$missing $pub"
    done
    if [ -z "$missing" ]; then echo "check_stub_export[$tag/$fmt]: PASS";
    else echo "check_stub_export[$tag/$fmt]: FAIL (missing$missing)"; fail=1; fi
  done
done

# Region/sample permutations. Stub runs validate WIRING and published paths only — the real-data
# contract is scripts/validate_export_subsets.sh.
printf 'chr19:100000-150000\nchr19:160000-200000\n' > "runs/_stub_export/regions.txt"
printf 'sample_a\nsample_b\n' > "runs/_stub_export/keep.txt"

for prof in test test,local_aws_sim; do
  tag=$([ "$prof" = test ] && echo onprem || echo aws)
  for fmt in bcf vcf vcf-compact gds plink pgen; do
    for sel in region regionsfile samples region+samples; do
      # gds cannot take a regions file (not concatenable) — main.nf rejects it up front.
      [ "$fmt" = gds ] && [ "$sel" = regionsfile ] && continue
      extra=""
      case "$sel" in
        region)         extra="--export_regions chr19:100000-200000" ;;
        regionsfile)    extra="--export_regions_file $PWD/runs/_stub_export/regions.txt" ;;
        samples)        extra="--export_samples_file $PWD/runs/_stub_export/keep.txt" ;;
        region+samples) extra="--export_regions chr19:100000-200000 --export_samples_file $PWD/runs/_stub_export/keep.txt" ;;
      esac
      out_base="runs/_stub_export/$tag-$fmt-$sel"
      rm -rf "$out_base"
      # Kept, not discarded: a FAIL here otherwise reports only "missing .bcf", which says nothing
      # about WHY -- and the most likely why is a param this run rejected outright.
      out=$(nextflow run main.nf -stub-run -profile "$prof" --mode export \
        --export_format "$fmt" --export_shards 3 --export_fai "$PWD/runs/_stub_export/stub.fai" \
        --input_store "$PWD/$store" --storage_base "$PWD/$out_base" $extra 2>&1)
      case "$fmt" in
        vcf)   exts="vcf.gz" ;;
        vcf-compact) exts="compact.vcf.gz" ;;
        plink) exts="bed bim fam" ;;
        pgen)  exts="pgen pvar psam" ;;
        *)     exts="$fmt" ;;
      esac
      missing=""
      for ext in $exts; do
        [ -f "$out_base/varoco/chr19/chr19.$ext" ] || missing="$missing .$ext"
      done
      if [ -z "$missing" ]; then echo "check_stub_export[$tag/$fmt/$sel]: PASS";
      else
        echo "check_stub_export[$tag/$fmt/$sel]: FAIL (missing$missing)"
        echo "$out" | tail -6 | sed 's/^/    | /'
        fail=1
      fi
    done
  done
done

# --export_enable_qc: the bcf/vcf/vcf-compact fan-out publishes one companion per shard, every
# single-task path one companion, and a run without the flag none at all.
for prof in test test,local_aws_sim; do
  tag=$([ "$prof" = test ] && echo onprem || echo aws)
  for fmt in bcf vcf vcf-compact plink pgen; do
    for sel in whole regionsfile noqc; do
      extra="--export_enable_qc"
      [ "$sel" = regionsfile ] && extra="$extra --export_regions_file $PWD/runs/_stub_export/regions.txt"
      [ "$sel" = noqc ] && extra=""
      out_base="runs/_stub_export/$tag-$fmt-qc-$sel"
      rm -rf "$out_base"
      out=$(nextflow run main.nf -stub-run -profile "$prof" --mode export \
        --export_format "$fmt" --export_shards 3 --export_fai "$PWD/runs/_stub_export/stub.fai" \
        --input_store "$PWD/$store" --storage_base "$PWD/$out_base" $extra 2>&1)
      case "$fmt" in
        vcf)         ext="vcf.gz" ;;
        vcf-compact) ext="compact.vcf.gz" ;;
        plink)       ext="bed" ;;
        *)           ext="$fmt" ;;
      esac
      case "$fmt/$sel" in
        */noqc)                       want="" ;;
        plink/*|pgen/*|*/regionsfile) want="chr19.$ext.qc.parquet" ;;
        *)                            want="chr19.$ext.shard_0.qc.parquet chr19.$ext.shard_1.qc.parquet chr19.$ext.shard_2.qc.parquet" ;;
      esac
      got=$(cd "$out_base/varoco/chr19" 2>/dev/null && ls -- *.qc.parquet 2>/dev/null | sort -V | tr '\n' ' ' | sed 's/ $//')
      if [ "$got" = "$want" ] && [ -f "$out_base/varoco/chr19/chr19.$ext" ]; then
        echo "check_stub_export[$tag/$fmt/qc-$sel]: PASS"
      else
        echo "check_stub_export[$tag/$fmt/qc-$sel]: FAIL (companions '$got', want '$want')"
        echo "$out" | tail -6 | sed 's/^/    | /'
        fail=1
      fi
    done
  done
done

out=$(nextflow run main.nf -stub-run -profile test --mode export --export_format gds --export_enable_qc \
  --input_store "$PWD/$store" --storage_base "$PWD/runs/_stub_export/gds-qc" 2>&1)
if echo "$out" | grep -q 'export_enable_qc does not support --export_format gds'; then
  echo "check_stub_export[gds/qc]: PASS (rejected at launch)"
else
  echo "check_stub_export[gds/qc]: FAIL (not rejected at launch)"; echo "$out" | tail -6 | sed 's/^/    | /'; fail=1
fi

exit $fail
