#!/usr/bin/env bash
# Export from an s3:// store, and the S3 join, under the aws-sim profile: the launch-time
# head-object checks of the store and the destination, ETag pins, EXPORT_SHARD_AWS x N ->
# JOIN_SHARDS_AWS (and its retry) for an S3 destination, CONCAT_INDEX_AWS for an EFS one, and the
# launch refusals. A fake `aws` first on PATH answers head-object from a fixture tree, so nothing
# reaches AWS. Only an S3-store export joins in S3: an EFS or chained store published to
# output_bucket sits at the export destination, which the join refuses.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
fx="$PWD/runs/_stub_export_s3"
rm -rf "$fx"
mkdir -p "$fx/bin" "$fx/efs_store"
fail=0
shards=12   # past 10, so a lexicographic shard order (shard_10 before shard_2) cannot pass

cat > "$fx/bin/aws" <<'EOF'
#!/usr/bin/env bash
# Answers `aws s3api head-object` from $FAKE_AWS_HEADS/<bucket>/<key>; an absent file is S3's 404.
[ "${1:-} ${2:-}" = "s3api head-object" ] || { echo "fake aws: unexpected call: $*" >&2; exit 2; }
shift 2
bucket=""; key=""; query=""; output=""
while [ $# -gt 0 ]; do
  case $1 in
    --bucket) bucket=$2 ;;
    --key)    key=$2 ;;
    --query)  query=$2 ;;
    --output) output=$2 ;;
    *) echo "fake aws: unexpected argument $1" >&2; exit 2 ;;
  esac
  shift 2
done
if [ "$query" != '[ETag,StorageClass,ArchiveStatus,Restore]' ] || [ "$output" != json ]; then
  echo "fake aws: unexpected --query '$query' --output '$output'" >&2; exit 2
fi
echo "$bucket/$key" >> "$FAKE_AWS_HEADS/calls.log"
if [ -f "$FAKE_AWS_HEADS/$bucket/$key" ]; then cat "$FAKE_AWS_HEADS/$bucket/$key"; exit 0; fi
echo "An error occurred (404) when calling the HeadObject operation: Not Found" >&2
exit 254
EOF
chmod +x "$fx/bin/aws"
export PATH="$fx/bin:$PATH"

store_uri="s3://stub-store/runs/r6/chr19"
# object_answer <heads dir> <bucket/key> <etag> [storage class] [archive status] [restore]:
# the head-object answer for one object.
object_answer() {
  local path="$fx/$1/$2"
  mkdir -p "$(dirname "$path")"
  local class=${4:-null} archive=${5:-null} restore=${6:-null}
  [ "$class" = null ] || class="\"$class\""
  [ "$archive" = null ] || archive="\"$archive\""
  [ "$restore" = null ] || restore="\"$restore\""
  printf '[\n    "\\"%s\\"",\n    %s,\n    %s,\n    %s\n]\n' "$3" "$class" "$archive" "$restore" > "$path"
}
# head_answer <heads dir> <store file> <etag> [...]: object_answer for a file of the store at $store_uri.
head_answer() { local heads=$1 file=$2; shift 2; object_answer "$heads" "stub-store/runs/r6/chr19/$file" "$@"; }
# A restored DEEP_ARCHIVE object is readable, so the passing fixture carries one.
for heads in heads_ok heads_no_sidecar heads_deep_archive heads_tiering heads_no_samples heads_no_etag \
             heads_output_exists heads_store_ancestor; do
  head_answer "$heads" genotypes_columnar.parquet etag-genotypes-1
  head_answer "$heads" unified_sites.parquet etag-sites-2 DEEP_ARCHIVE null \
    'ongoing-request=\"false\", expiry-date=\"Fri, 21 Dec 2012 00:00:00 GMT\"'
  head_answer "$heads" sample_map.parquet etag-samples-3
  head_answer "$heads" format_fields.parquet etag-sidecar-4
done
rm "$fx/heads_no_sidecar/stub-store/runs/r6/chr19/format_fields.parquet"
head_answer heads_deep_archive genotypes_columnar.parquet etag-genotypes-1 DEEP_ARCHIVE
head_answer heads_tiering genotypes_columnar.parquet etag-genotypes-1 INTELLIGENT_TIERING ARCHIVE_ACCESS
rm "$fx/heads_no_samples/stub-store/runs/r6/chr19/sample_map.parquet"
printf '[\n    null,\n    null,\n    null,\n    null\n]\n' > "$fx/heads_no_etag/stub-store/runs/r6/chr19/genotypes_columnar.parquet"
object_answer heads_output_exists stub-out/R6-export/chr19/chr19.vcf.gz etag-earlier-export
object_answer heads_store_ancestor stub-out/R6-export/genotypes_columnar.parquet etag-another-store

printf 'chr19\t58617616\n' > "$fx/stub.fai"
printf 'sample_a\nsample_b\n' > "$fx/keep.txt"
printf 'chr19:100000-150000\n' > "$fx/regions.txt"
printf 'chr19\t0\t1000000\n' > "$fx/region.bed"
printf 's3://stub-gvcfs/a.g.vcf.gz\n' > "$fx/gvcf-list.txt"
touch "$fx/efs_store/genotypes_columnar.parquet" "$fx/efs_store/unified_sites.parquet" \
      "$fx/efs_store/sample_map.parquet"

common=(-stub-run -profile test,aws,local_aws_sim --export_format vcf --export_shards "$shards"
        --export_fai "$fx/stub.fai")

# run_case <label> <heads dir> <args...>: runs the pipeline in its own work dir; returns its exit code.
run_case() {
  local label=$1 heads=$2; shift 2
  mkdir -p "$fx/$label"
  : > "$fx/$heads/calls.log"
  FAKE_AWS_HEADS="$fx/$heads" nextflow run main.nf "${common[@]}" --storage_base "$fx/$label/storage" \
    -w "$fx/$label/work" -with-trace "$fx/$label/trace.txt" "$@" > "$fx/$label/run.log" 2>&1
}
count() { grep -c -- "$2" "$fx/$1/trace.txt" 2>/dev/null || true; }
# Every recorded shard command, one per line.
shard_commands() { find "$fx/$1/work" -name shard_export.command -exec cat {} + 2>/dev/null; }
join_file() { find "$fx/$1/work" -name "$2" 2>/dev/null | head -1; }
verdict() { # verdict <label> <problems>
  if [ -z "$2" ]; then echo "check_stub_export_s3[$1]: PASS"
  else echo "check_stub_export_s3[$1]: FAIL ($2; see $fx/$1/run.log)"; fail=1; fi
}

# 1. S3 store -> S3 destination: N shards pinned to the launch-time ETags, then the S3 join.
problems=""
if run_case s3-store heads_ok --mode export --input_store "$store_uri/" \
     --output_bucket s3://stub-out/R6-export/ --export_samples_file "$fx/keep.txt"; then
  [ "$(count s3-store EXPORT_SHARD_AWS)" -eq "$shards" ] || problems="$problems shards=$(count s3-store EXPORT_SHARD_AWS)"
  [ "$(count s3-store JOIN_SHARDS_AWS)" -eq 1 ] || problems="$problems joins=$(count s3-store JOIN_SHARDS_AWS)"
  [ "$(count s3-store CONCAT_INDEX_AWS)" -eq 0 ] || problems="$problems concat-ran"
  pins="--store-etags genotypes_columnar.parquet=etag-genotypes-1,unified_sites.parquet=etag-sites-2,sample_map.parquet=etag-samples-3,format_fields.parquet=etag-sidecar-4"
  commands=$(shard_commands s3-store)
  [ "$(grep -c . <<<"$commands")" -eq "$shards" ] || problems="$problems recorded-commands=$(grep -c . <<<"$commands")"
  # The aws profile gives EXPORT_SHARD_AWS 3 CPUs: one encoder and two BGZF threads.
  for want in "--input-dir $store_uri " "$pins" "--samples-file keep.txt" "--liftover-fields" \
              "--format vcf " "--shards $shards " "--compress-threads 2 "; do
    [ "$(grep -cF -- "$want" <<<"$commands")" -eq "$shards" ] || problems="$problems shard-command-lacks:'$want'"
  done
  expected_heads=$(printf 'stub-store/runs/r6/chr19/%s.parquet\n' genotypes_columnar unified_sites sample_map format_fields
                   printf '%s/genotypes_columnar.parquet\n' stub-out/R6-export/chr19 stub-out/R6-export stub-out
                   echo stub-out/R6-export/chr19/chr19.vcf.gz)
  [ "$(sort "$fx/heads_ok/calls.log")" = "$(sort <<<"$expected_heads")" ] || problems="$problems head-calls"
  list=$(join_file s3-store shards.txt)
  want_order=$(for i in $(seq 0 $((shards - 1))); do echo "shard_$i.vcf.gz"; done)
  [ -n "$list" ] && [ "$(xargs -n1 basename < "$list")" = "$want_order" ] || problems="$problems shard-order"
  join_command=$(cat "$(join_file s3-store join_export.command)" 2>/dev/null)
  grep -qF -- "--join-shards shards.txt --output s3://stub-out/R6-export/chr19/chr19.vcf.gz" <<<"$join_command" \
    || problems="$problems join-command:'$join_command'"
  grep -qF -- "--keep-shards" <<<"$join_command" && problems="$problems keep-shards-by-default"
  grep -qF -- "--allow-overwrite" <<<"$join_command" && problems="$problems overwrite-on-attempt-1"
else
  problems="run failed"
fi
verdict s3-store "$problems"

# 1a. A join killed by a signal (143, as on a spot reclaim) is retried, and only the retry passes
# --allow-overwrite, since launch proved the output absent.
problems=""
if VAROCO_STUB_FAIL_JOIN_ONCE=143 run_case s3-store-join-retry heads_ok --mode export --input_store "$store_uri" \
     --output_bucket s3://stub-out/R6-export; then
  [ "$(count s3-store-join-retry JOIN_SHARDS_AWS)" -eq 2 ] || problems="$problems join-attempts=$(count s3-store-join-retry JOIN_SHARDS_AWS)"
  join_commands=$(find "$fx/s3-store-join-retry/work" -name join_export.command -exec cat {} + 2>/dev/null)
  [ "$(grep -c -- "--join-shards" <<<"$join_commands")" -eq 2 ] || problems="$problems recorded-joins"
  [ "$(grep -c -- "--allow-overwrite" <<<"$join_commands")" -eq 1 ] || problems="$problems overwrite-count"
else
  problems="run failed"
fi
verdict s3-store-join-retry "$problems"

# Exit 1-127 is the binary's own failure, which a retry repeats: the run ends without one.
problems=""
if VAROCO_STUB_FAIL_JOIN_ONCE=1 run_case s3-store-join-terminate heads_ok --mode export --input_store "$store_uri" \
     --output_bucket s3://stub-out/R6-export; then
  problems="run succeeded"
else
  [ "$(count s3-store-join-terminate JOIN_SHARDS_AWS)" -eq 1 ] || problems="$problems join-attempts=$(count s3-store-join-terminate JOIN_SHARDS_AWS)"
fi
verdict s3-store-join-terminate "$problems"

# The same rule for a shard: a signal death is retried, an exit 1-127 ends the run before the join.
problems=""
if VAROCO_STUB_FAIL_SHARD_ONCE=143 run_case s3-store-shard-retry heads_ok --mode export --input_store "$store_uri" \
     --output_bucket s3://stub-out/R6-export; then
  [ "$(count s3-store-shard-retry EXPORT_SHARD_AWS)" -eq $((shards + 1)) ] || problems="$problems shard-attempts=$(count s3-store-shard-retry EXPORT_SHARD_AWS)"
  [ "$(count s3-store-shard-retry JOIN_SHARDS_AWS)" -eq 1 ] || problems="$problems joins=$(count s3-store-shard-retry JOIN_SHARDS_AWS)"
else
  problems="run failed"
fi
verdict s3-store-shard-retry "$problems"

problems=""
if VAROCO_STUB_FAIL_SHARD_ONCE=1 run_case s3-store-shard-terminate heads_ok --mode export --input_store "$store_uri" \
     --output_bucket s3://stub-out/R6-export; then
  problems="run succeeded"
else
  [ "$(count s3-store-shard-terminate '(export:0)')" -eq 1 ] || problems="$problems shard0-attempts=$(count s3-store-shard-terminate '(export:0)')"
  [ "$(count s3-store-shard-terminate JOIN_SHARDS_AWS)" -eq 0 ] || problems="$problems join-ran"
fi
verdict s3-store-shard-terminate "$problems"

# 1b. No sidecar object: liftover is off, with the task's WARN, and format_fields is not pinned.
problems=""
if run_case s3-store-no-sidecar heads_no_sidecar --mode export --input_store "$store_uri" \
     --output_bucket s3://stub-out/R6-export --export_keep_shards; then
  commands=$(shard_commands s3-store-no-sidecar)
  grep -qF -- "--liftover-fields" <<<"$commands" && problems="$problems liftover-passed"
  grep -qF -- "format_fields.parquet=" <<<"$commands" && problems="$problems sidecar-pinned"
  [ "$(grep -cF -- "--store-etags genotypes_columnar.parquet=etag-genotypes-1,unified_sites.parquet=etag-sites-2,sample_map.parquet=etag-samples-3" <<<"$commands")" -eq "$shards" ] \
    || problems="$problems pins"
  warnings=$(find "$fx/s3-store-no-sidecar/work" -name .command.err -exec grep -l "WARN: liftover_fields=true but" {} + | wc -l)
  [ "$warnings" -eq "$shards" ] || problems="$problems warnings=$warnings"
  grep -qF -- "--keep-shards" "$(join_file s3-store-no-sidecar join_export.command)" || problems="$problems no-keep-shards"
else
  problems="run failed"
fi
verdict s3-store-no-sidecar "$problems"

# 2. EFS stores with an s3:// output_bucket, chained and standalone: CONCAT_INDEX_AWS, as before.
for label in efs-chained efs-store-s3-out; do
  problems=""
  if [ "$label" = efs-chained ]; then
    stores=(--mode single --mem_gbytes 2 --gvcf_list "$fx/gvcf-list.txt" --region_bed "$fx/region.bed")
  else
    stores=(--mode export --input_store "$fx/efs_store")
  fi
  if run_case "$label" heads_ok "${stores[@]}" --output_bucket s3://stub-out/R6-export; then
    [ "$(count "$label" EXPORT_SHARD_AWS)" -eq "$shards" ] || problems="$problems shards"
    [ "$(count "$label" CONCAT_INDEX_AWS)" -eq 1 ] || problems="$problems concat=$(count "$label" CONCAT_INDEX_AWS)"
    [ "$(count "$label" JOIN_SHARDS_AWS)" -eq 0 ] || problems="$problems join-ran"
    grep -qF -- "--store-etags" <<<"$(shard_commands "$label")" && problems="$problems efs-store-pinned"
    [ -s "$fx/heads_ok/calls.log" ] && problems="$problems head-object-called"
  else
    problems="run failed"
  fi
  verdict "$label" "$problems"
done

# 3. EFS store, no output_bucket: unchanged CONCAT_INDEX_AWS onto the store FS.
problems=""
if run_case efs-store heads_ok --mode export --input_store "$fx/efs_store"; then
  [ "$(count efs-store CONCAT_INDEX_AWS)" -eq 1 ] || problems="$problems concat=$(count efs-store CONCAT_INDEX_AWS)"
  [ "$(count efs-store JOIN_SHARDS_AWS)" -eq 0 ] || problems="$problems join-ran"
  [ -f "$fx/efs-store/storage/varoco/chr19/chr19.vcf.gz" ] || problems="$problems unpublished"
else
  problems="run failed"
fi
verdict efs-store "$problems"

# 4. Launch refusals, each for its stated reason and before any task runs.
expect_refusal() { # expect_refusal <label> <heads dir> <expected substring> <args...>
  local label=$1 heads=$2 want=$3; shift 3
  if run_case "$label" "$heads" --mode export "$@"; then
    echo "check_stub_export_s3[$label]: FAIL (accepted)"; fail=1
  elif ! grep -qF -- "$want" "$fx/$label/run.log"; then
    echo "check_stub_export_s3[$label]: FAIL (refused, but not for '$want'; see $fx/$label/run.log)"; fail=1
  elif [ -s "$fx/$label/trace.txt" ] && [ "$(wc -l < "$fx/$label/trace.txt")" -gt 1 ]; then
    echo "check_stub_export_s3[$label]: FAIL (a task ran before the refusal)"; fail=1
  else
    echo "check_stub_export_s3[$label]: PASS"
  fi
}
s3=(--input_store "$store_uri" --output_bucket s3://stub-out/R6-export)
expect_refusal refuse-gds heads_ok "supports --export_format bcf | vcf | vcf-compact" "${s3[@]}" --export_format gds
expect_refusal refuse-no-output-bucket heads_ok "needs --output_bucket" --input_store "$store_uri"
expect_refusal refuse-output-in-store heads_ok "is under --input_store" \
  --input_store "$store_uri" --output_bucket "$store_uri/exports"
expect_refusal refuse-deep-archive heads_deep_archive \
  "$store_uri/genotypes_columnar.parquet is in storage class DEEP_ARCHIVE and is not restored" "${s3[@]}"
expect_refusal refuse-archive-tier heads_tiering \
  "$store_uri/genotypes_columnar.parquet is in ARCHIVE_ACCESS" "${s3[@]}"
expect_refusal refuse-missing-samples heads_no_samples "$store_uri/sample_map.parquet does not exist" "${s3[@]}"
expect_refusal refuse-no-etag heads_no_etag "gave no ETag for $store_uri/genotypes_columnar.parquet" "${s3[@]}"
expect_refusal refuse-output-exists heads_output_exists \
  "s3://stub-out/R6-export/chr19/chr19.vcf.gz already exists: delete it" "${s3[@]}"
expect_refusal refuse-store-ancestor heads_store_ancestor \
  "s3://stub-out/R6-export is a varoco store (s3://stub-out/R6-export/genotypes_columnar.parquet exists)" "${s3[@]}"
expect_refusal refuse-regions-file heads_ok "does not support --export_regions_file" \
  "${s3[@]}" --export_regions_file "$fx/regions.txt"
mkdir -p "$fx/refuse-onprem"
if FAKE_AWS_HEADS="$fx/heads_ok" nextflow run main.nf -stub-run -profile test --mode export --export_format vcf \
     --export_fai "$fx/stub.fai" --storage_base "$fx/refuse-onprem/storage" -w "$fx/refuse-onprem/work" \
     "${s3[@]}" > "$fx/refuse-onprem/run.log" 2>&1; then
  echo "check_stub_export_s3[refuse-onprem]: FAIL (accepted)"; fail=1
elif grep -qF -- "needs --platform aws" "$fx/refuse-onprem/run.log"; then
  echo "check_stub_export_s3[refuse-onprem]: PASS"
else
  echo "check_stub_export_s3[refuse-onprem]: FAIL (refused, but not for 'needs --platform aws'; see $fx/refuse-onprem/run.log)"; fail=1
fi

exit $fail
