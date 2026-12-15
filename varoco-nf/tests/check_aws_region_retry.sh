#!/usr/bin/env bash
# Asserts the aws profile's RUN_REGION settings that the 82k chrY run (2026-09-25..29) exposed:
#   - an allocation-failure abort (exit 134) escalates the container like an OOM kill (137);
#   - a spot reclaim (143) does not;
#   - --ingest-read-concurrency defaults to 4x varoco's --threads, not a flat 512;
#   - mem_gbytes and the queues default to values the 230 GB cap and NVMe CEs can honour.
# Runs the real RUN_REGION_AWS on the local executor against a fake varoco, so no AWS is touched.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

fail=0
fx="$PWD/runs/_aws_region_retry"
rm -rf "$fx"
mkdir -p "$fx"
printf 'chr19\t60384\t80384\n' > "$fx/region_0000.bed"
printf '/dev/null\n'           > "$fx/gvcfs.txt"

# Fake varoco: the first call exits with $fx/first_exit (then that file is consumed), every later
# call records its argv and writes the outputs RUN_REGION_AWS moves.
cat > "$fx/fake_varoco" <<EOF
#!/usr/bin/env bash
# Every task probes --version first; that probe must not spend the injected failure.
[ "\${1:-}" = --version ] && { echo "fake varoco"; exit 0; }
if [ -f "$fx/first_exit" ]; then code=\$(cat "$fx/first_exit"); rm -f "$fx/first_exit"; exit "\$code"; fi
echo "\$*" >> "$fx/argv.log"
mkdir -p out
for f in genotypes_columnar unified_sites sample_map format_fields; do echo x > "out/\$f.parquet"; done
EOF
chmod +x "$fx/fake_varoco"
# nextflow.config pins trace.fields without memory/attempt, which are what this test reads.
printf "trace.fields = 'task_id,name,attempt,exit,memory'\n" > "$fx/trace_fields.config"

run_region() { # run_region <label> <first-exit or ''> <extra nextflow args...>
  local label=$1 first=$2; shift 2
  rm -f "$fx/first_exit" "$fx/argv.log"
  [ -n "$first" ] && echo "$first" > "$fx/first_exit"
  nextflow run tests/run_region_aws_fixture.nf -profile aws,local_aws_sim -c "$fx/trace_fields.config" \
      -w "$fx/work-$label" -with-trace "$fx/trace-$label.tsv" \
      --storage_base "$fx/store-$label" --bin "$fx/fake_varoco" \
      --fixture_bed "$fx/region_0000.bed" --fixture_gvcf_list "$fx/gvcfs.txt" \
      --cpus 2 --mem_gbytes 2 "$@" > "$fx/$label.log" 2>&1
}

# The container each attempt was given, from the trace (columns vary, so find `memory` by name).
attempt_memory() { # attempt_memory <label> <attempt>
  awk -F'\t' -v want="$2" 'NR==1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["name"] ~ /RUN_REGION_AWS/ && $col["attempt"] == want { print $col["memory"] }' \
    "$fx/trace-$1.tsv"
}

# mem_gbytes 2 => base container ceil(1.5*2)+8 = 11 GB; an escalated attempt 2 gets 11*1.6 = 17 GB.
expect_retry_memory() { # expect_retry_memory <first-exit> <expected attempt-2 memory>
  local code=$1 want=$2 got
  if ! run_region "exit$code" "$code"; then
    echo "check_aws_region_retry[exit $code]: FAIL (run failed, see $fx/exit$code.log)"; fail=1; return
  fi
  got=$(attempt_memory "exit$code" 2)
  if [ "$got" = "$want" ]; then echo "check_aws_region_retry[exit $code]: PASS (retry got $got)"
  else echo "check_aws_region_retry[exit $code]: FAIL (retry got '$got', want '$want')"; fail=1; fi
}

expect_retry_memory 137 "17 GB"
expect_retry_memory 134 "17 GB"
expect_retry_memory 143 "11 GB"

expect_argv() { # expect_argv <label> <expected substring> <extra nextflow args...>
  local label=$1 want=$2; shift 2
  if ! run_region "$label" "" "$@"; then
    echo "check_aws_region_retry[$label]: FAIL (run failed, see $fx/$label.log)"; fail=1
  elif grep -qF -- "$want" "$fx/argv.log"; then echo "check_aws_region_retry[$label]: PASS"
  else echo "check_aws_region_retry[$label]: FAIL (want '$want' in: $(cat "$fx/argv.log"))"; fail=1; fi
}

expect_argv "concurrency-default"  "--ingest-read-concurrency 8 "
expect_argv "concurrency-threads"  "--ingest-read-concurrency 12 " --region_threads 3
expect_argv "concurrency-explicit" "--ingest-read-concurrency 7 "  --ingest_read_concurrency 7

cfg=$(nextflow config -profile aws 2>&1)
for needle in "mem_gbytes = 64" "queue_ondemand = 'varoco-nvme-ondemand'" "queue_spot = 'varoco-nvme-spot'"; do
  if grep -qF "$needle" <<<"$cfg"; then echo "check_aws_region_retry[config: $needle]: PASS"
  else echo "check_aws_region_retry[config: $needle]: FAIL"; fail=1; fi
done

if [ $fail -eq 0 ]; then echo "check_aws_region_retry: PASS"; else echo "check_aws_region_retry: FAIL"; fi
exit $fail
