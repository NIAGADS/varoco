#!/usr/bin/env bash
# Asserts the parcc profile resolves to the expected SLURM directives, and that
# an unknown mode is rejected. Run from anywhere; cd's to the pipeline dir.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

fail=0
cfg=$(nextflow config -profile parcc 2>&1)
# These must match nextflow.config's parcc profile EXACTLY. If it fails, fix whichever side is
# actually wrong; do not delete the assertion, because a silently wrong --account submits jobs that
# SLURM rejects at scale.
for needle in "executor = 'slurm'" "genoa-std-mem" "params.slurm_account" "qos=genoa-std"; do
  if ! grep -qF "$needle" <<<"$cfg"; then echo "MISSING in parcc config: $needle"; fail=1; fi
done
# PARCC's submit filter rejects any --mem that is not an exact multiple of 5632M and grants one CPU
# per 5632M, so EXPORT_SHARD's memory must be exactly its `cpus 3` x 5632M. A larger request
# silently becomes more CPUs (198 GB became 36 CPUs for a 1-thread job) and starves the account cap.
if ! grep -A1 -E "withName:'?EXPORT_SHARD(\|[A-Z_|]+)?'? \{" <<<"$cfg" | grep -qF "memory = '16.5 GB'"; then
  echo "MISSING in parcc config: EXPORT_SHARD memory = '16.5 GB'"; fail=1
fi
if ! grep -qE '^\s*cpus 3\b' modules/export.nf; then
  echo "MISSING in modules/export.nf: EXPORT_SHARD cpus 3"; fail=1
fi

# Unknown mode must error out (exit nonzero) with a helpful message. Two wordings are accepted
# because the rejection moved: nextflow_schema.json's enum now catches it inside
# validateParameters(), before main.nf's own `else` branch is reached. That branch is still the
# backstop for a mode reaching params some other way, so neither message is dead.
out=$(nextflow run main.nf -profile test --mode bogus 2>&1)
if [ $? -eq 0 ] || ! grep -qiE 'Unknown params\.mode|--mode \(bogus\)' <<<"$out"; then
  echo "FAIL: bogus mode was not rejected"; fail=1
fi

# Fixtures. Without these Nextflow fails on the unstageable --export_fai and every case below
# would "pass" for the wrong reason.
fx="$PWD/runs/_cfg_fixtures"
mkdir -p "$fx/store/varoco/chr19"
touch "$fx/store/varoco/chr19/genotypes_columnar.parquet" \
      "$fx/store/varoco/chr19/unified_sites.parquet" \
      "$fx/store/varoco/chr19/sample_map.parquet"
printf 'chr19\t58617616\n'                      > "$fx/stub.fai"
printf 'chr19:100000-150000\nchr19:160000-200000\n' > "$fx/regions.txt"
printf 'sample_a\nsample_b\n'                   > "$fx/keep.txt"

# Each case must be rejected FOR THE STATED REASON. Asserting only on a non-zero exit would let
# an unrelated crash count as a pass -- which is exactly how these six would have gone green
# before the feature was written.
expect_fail() { # expect_fail <label> <expected-substring> <args...>
  local label=$1 want=$2; shift 2
  local log="$fx/$label.log"
  if nextflow run main.nf -stub-run -profile test --mode export --export_format bcf \
        --export_fai "$fx/stub.fai" --input_store "$fx/store/varoco/chr19" \
        --storage_base "$PWD/runs/_cfg" "$@" > "$log" 2>&1; then
    echo "check_config[$label]: FAIL (accepted, expected rejection)"; fail=1
  elif grep -qi -- "$want" "$log"; then
    echo "check_config[$label]: PASS"
  else
    echo "check_config[$label]: FAIL (rejected, but not for '$want' -- see $log)"; fail=1
  fi
}

expect_fail "unknown-region"      "--region"            --region chr19:1-100
expect_fail "unknown-samples"     "--samples"           --samples "$fx/keep.txt"
expect_fail "regions-xor-file"    "mutually exclusive"  --export_regions chr19:1-100 \
                                                        --export_regions_file "$fx/regions.txt"
expect_fail "gds-rejects-file"    "not concatenable"    --export_format gds \
                                                        --export_regions_file "$fx/regions.txt"
expect_fail "exclude-needs-file"  "no effect without"   --export_samples_exclude true
expect_fail "contig-mismatch"     "single-contig"       --export_regions chr21:1-100
expect_fail "qc-rejects-gds"      "does not support --export_format gds" --export_format gds --export_enable_qc
expect_fail "qc-min-gq-range"     "300 is greater than 255"              --export_enable_qc --export_qc_min_gq 300

# vcf-compact fans out per shard like vcf, so it needs --export_fai for the same reason. Standalone
# because expect_fail always supplies a fai.
log="$fx/compact-needs-fai.log"
if nextflow run main.nf -stub-run -profile test --mode export --export_format vcf-compact \
      --input_store "$fx/store/varoco/chr19" --storage_base "$PWD/runs/_cfg" > "$log" 2>&1; then
  echo "check_config[compact-needs-fai]: FAIL (accepted, expected rejection)"; fail=1
elif grep -qi -- "requires --export_fai" "$log"; then
  echo "check_config[compact-needs-fai]: PASS"
else
  echo "check_config[compact-needs-fai]: FAIL (rejected, but not for 'requires --export_fai' -- see $log)"; fail=1
fi

# PARCC's submit filter rejects any --mem that is not a multiple of 5632M (closures not covered).
while read -r value unit; do
  case $unit in
    GB) mb=$(awk -v v="$value" 'BEGIN { printf "%.0f", v * 1024 }') ;;
    MB) mb=$value ;;
  esac
  if [ $((mb % 5632)) -ne 0 ]; then
    echo "check_config[parcc-memory]: FAIL ('$value $unit' is not a multiple of 5632M)"; fail=1
  fi
done < <(grep -oE "memory = '[0-9.]+ (GB|MB)'" <<<"$cfg" | sed -E "s/memory = '([0-9.]+) (GB|MB)'/\1 \2/")

# Launch-time pre-flight: a bad store or unbuilt binary must fail before any shard is submitted.
mkdir -p "$fx/not_a_store"
expect_fail "missing-store" "genotypes_columnar.parquet" --input_store "$fx/not_a_store"

# Not a stub run (the binary check skips stubs); it fails at launch, so no export actually runs.
log="$fx/missing-export-bin.log"
if nextflow run main.nf -profile test --mode export --export_format bcf --export_fai "$fx/stub.fai" \
      --input_store "$fx/store/varoco/chr19" --storage_base "$PWD/runs/_cfg" \
      --export_bin "$fx/not_built/varoco-export" > "$log" 2>&1; then
  echo "check_config[missing-export-bin]: FAIL (accepted, expected rejection)"; fail=1
elif grep -qF -- "cargo build --release -p glnexus-export" "$log"; then
  echo "check_config[missing-export-bin]: PASS"
else
  echo "check_config[missing-export-bin]: FAIL (rejected, but not with the build hint -- see $log)"; fail=1
fi

# The launch log must name the pipeline commit and every config file, so a run shows local edits.
log="$fx/provenance.log"
nextflow run main.nf -stub-run -profile test --mode export --export_format bcf --export_fai "$fx/stub.fai" \
      --input_store "$fx/store/varoco/chr19" --storage_base "$PWD/runs/_cfg" > "$log" 2>&1
commit=$(git rev-parse --short HEAD)
if grep -qE "varoco-nf: pipeline ${commit}(\+modified)? .*config files: .*nextflow\.config" "$log"; then
  echo "check_config[provenance]: PASS"
else
  echo "check_config[provenance]: FAIL (no 'varoco-nf: pipeline ${commit} ... config files' line -- see $log)"; fail=1
fi
while read -r edited_path; do
  if ! grep -E "varoco-nf: pipeline" "$log" | grep -qE "[(, ]${edited_path}[,)]"; then
    echo "check_config[provenance]: FAIL (modified ${edited_path} not listed exactly -- see $log)"; fail=1
  fi
done < <(git status --porcelain -- . | awk '{print $NF}')

# Every task records the build it ran. A real run: the empty fixture store fails the export itself,
# but only after the version line has been written to the task's .command.err.
debug_export="$PWD/../target/debug/varoco-export"
if [ -x "$debug_export" ]; then
  work="$PWD/runs/_cfg_version_work"
  rm -rf "$work"
  nextflow run main.nf -profile test -w "$work" --mode export --export_format bcf --export_fai "$fx/stub.fai" \
        --input_store "$fx/store/varoco/chr19" --storage_base "$PWD/runs/_cfg" \
        --export_bin "$debug_export" > "$fx/task-version.log" 2>&1
  if grep -qs "^varoco-export [0-9.]* (" "$work"/*/*/.command.err; then
    echo "check_config[task-version]: PASS"
  else
    echo "check_config[task-version]: FAIL (no task logged 'varoco-export <version> (' -- see $work)"; fail=1
  fi
else
  echo "check_config[task-version]: SKIP (build target/debug/varoco-export first)"
fi

if [ $fail -eq 0 ]; then echo "check_config: PASS"; else echo "check_config: FAIL"; fi
exit $fail
