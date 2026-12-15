#!/usr/bin/env bash
# store_backend s3 under the aws-sim profile: SPLIT_REGION_AWS -> 4 RUN_REGION_S3 -> COLLECT_S3,
# with no PUBLISH/REAP, region URIs under region-stores/<run>/win_<start>, and the launch refusals.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
fx="$PWD/runs/_stub_region_s3"
rm -rf "$fx"
mkdir -p "$fx"
fail=0
# SPLIT_REGION_AWS's stub runs the real binary (the aws profile's bare `varoco` is not on PATH here).
common=(-stub-run -profile test,aws,local_aws_sim -w "$fx/work" --mode sharded_region --region_chunks 4
        --storage_base "$fx/store" --nf_work_bucket s3://stub-work --store_backend s3
        --bin "$PWD/../target/release/varoco")

if nextflow run main.nf "${common[@]}" --output_bucket s3://stub-out/prefix \
     -with-trace "$fx/trace.txt" > "$fx/run.log" 2>&1; then
  n_split=$(grep -c 'SPLIT_REGION_AWS' "$fx/trace.txt")
  n_run=$(grep -c 'RUN_REGION_S3' "$fx/trace.txt")
  n_collect=$(grep -c 'COLLECT_S3' "$fx/trace.txt")
  n_publish=$(grep -cE 'PUBLISH|REAP_PUBLISHED_STORE|RUN_REGION_AWS|COLLECT_AWS' "$fx/trace.txt")
  list=$(find "$fx/work" -name regions.txt | head -1)
  n_uris=$(grep -cE '^s3://stub-work/region-stores/chr19/win_[0-9]{12}$' "$list" 2>/dev/null || true)
  if [ "$n_split" -eq 1 ] && [ "$n_run" -eq 4 ] && [ "$n_collect" -eq 1 ] && [ "$n_publish" -eq 0 ] && [ "$n_uris" -eq 4 ]; then
    echo "check_stub_region_s3[wiring]: PASS"
  else
    echo "check_stub_region_s3[wiring]: FAIL (split=$n_split run=$n_run collect=$n_collect publish=$n_publish uris=$n_uris; see $fx/run.log)"
    fail=1
  fi
else
  echo "check_stub_region_s3[wiring]: FAIL (run failed, see $fx/run.log)"; fail=1
fi

expect_refusal() { # expect_refusal <label> <expected-substring> <extra args...>
  local label=$1 want=$2; shift 2
  if nextflow run main.nf "${common[@]}" "$@" > "$fx/$label.log" 2>&1; then
    echo "check_stub_region_s3[$label]: FAIL (accepted)"; fail=1
  elif grep -qi -- "$want" "$fx/$label.log"; then
    echo "check_stub_region_s3[$label]: PASS"
  else
    echo "check_stub_region_s3[$label]: FAIL (refused, but not for '$want'; see $fx/$label.log)"; fail=1
  fi
}
expect_refusal no-output-bucket "straight to output_bucket"
expect_refusal export "export from the published files" --output_bucket s3://stub-out --export_format gds
expect_refusal single-mode "needs --platform aws and --mode sharded_region" --output_bucket s3://stub-out --mode single
expect_refusal bogus-backend "store_backend" --output_bucket s3://stub-out --store_backend nfs
exit $fail
