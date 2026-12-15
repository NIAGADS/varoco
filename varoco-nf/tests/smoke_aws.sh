#!/usr/bin/env bash
# Real AWS smoke: the production path (sharded_region -> publish -> chained bcf export) on Batch at
# toy scale -- 30 samples x 260 kb of chr21, ~8 min and cents. Run it after every image deploy. It is
# the only test where this checkout, the deployed image and the live stack (queues, job definition,
# EFS, buckets) meet, and the local suite cannot see a mismatch between them: after the
# VarAccam -> Varoco rename a stale image would have failed every task with "varoco: command not
# found" while every local test stayed green.
# Hard gate: nextflow exits 0, the store and export are published BY THIS RUN, and the BCF carries
# the list's samples, only in-window records, no site emitted by both regions, sorted, and an index
# that finds every record.
# NOT a concordance gate: it proves the stack runs, not that genotypes are right (scripts/run_5k.sh).
#
# Inputs live under $SMOKE_INPUTS, not in the repo (the list names real participants):
#   gvcf-list-smoke.txt   30 distinct s3:// gVCFs. When rebuilding it, HeadObject SUCCEEDS on a Deep
#                         Archive object, so check StorageClass/ArchiveStatus per sample, and that a
#                         .tbi or .csi sits beside each one.
#   region.bed            chr21<TAB>23355000<TAB>23614500
#   chr21.fai             chr21<TAB>46709983
# Leg 2 (after leg 1, which it reads): --mode export from leg 1's published S3 store, joined in S3
# (EXPORT_SHARD_AWS x2 -> JOIN_SHARDS_AWS). Its BCF must carry the same records as leg 1's, and it
# passes the same freshness and content gates. Nothing has run it yet: it needs an image with the join.
# Needs nextflow, bcftools, and AWS credentials that can submit to the queues.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

WORK_BUCKET="${WORK_BUCKET:?set WORK_BUCKET, e.g. s3://varoco-nf-work-<account>}"
SMOKE_INPUTS="${SMOKE_INPUTS:-$WORK_BUCKET/varoco-smoke}"
RUN="${RUN_NAME:-varoco-smoke}"
JOB_DEFINITION="${JOB_DEFINITION:-varoco-jobdef}"
# A path INSIDE the container: region_density is interpolated into the task command, not staged.
DENSITY_MAP="${DENSITY_MAP:-/mnt/efs/varoco/density_maps/chr21.map}"
IMAGE_TAG="${IMAGE_TAG:-e2e}"
AWS_REGION_NAME="${AWS_REGION_NAME:-us-east-1}"
PUBLISHED="$SMOKE_INPUTS/out/$RUN"
R=runs/_smoke_aws

s3_epoch() {  # LastModified of one s3:// object as epoch seconds; fails if the object is absent
  local rest="${1#s3://}" stamp
  stamp=$(aws s3api head-object --bucket "${rest%%/*}" --key "${rest#*/}" \
            --query LastModified --output text 2>/dev/null) || return 1
  date -d "$stamp" +%s
}

# Fail in a second, not after the Batch run: a bcftools that cannot start reads as "0 samples" below.
bcftools --version >/dev/null 2>&1 || {
  echo "smoke_aws: FAIL (bcftools does not run; \"undefined symbol: bcf_format_gt_v2\" means an htslib older than 1.22 shadows the one it was built against -- ldd \$(which bcftools) | grep hts)"; exit 1; }
for f in gvcf-list-smoke.txt region.bed chr21.fai; do
  s3_epoch "$SMOKE_INPUTS/$f" >/dev/null || {
    echo "smoke_aws: FAIL (missing input $SMOKE_INPUTS/$f -- see the header of this script)"; exit 1; }
done

rm -rf "$R"; mkdir -p "$R"
started=$(date +%s)
nextflow run main.nf -ansi-log false \
  -profile aws \
  -w "$WORK_BUCKET/nf-work/$RUN" \
  --mode sharded_region --region_chunks 2 \
  --chrom chr21 --run_name "$RUN" \
  --gvcf_list "$SMOKE_INPUTS/gvcf-list-smoke.txt" \
  --region_bed "$SMOKE_INPUTS/region.bed" \
  --region_density "$DENSITY_MAP" \
  --job_definition "$JOB_DEFINITION" \
  --nf_work_bucket "$WORK_BUCKET" \
  --output_bucket "$SMOKE_INPUTS/out" \
  --cpus 4 --mem_gbytes 8 \
  --export_format bcf --export_shards 2 --export_fai "$SMOKE_INPUTS/chr21.fai" \
  --report_outdir "$PWD/$R/reports" > "$R/nextflow.log" 2>&1
nextflow_exit=$?
grep -E '^\[(PROCESS|SUCCESS|FAILED)' "$R/nextflow.log"

fail=0
[ "$nextflow_exit" -eq 0 ] || { echo "GATE FAIL: nextflow exit $nextflow_exit (see $R/nextflow.log)"; fail=1; }

# The run name is reused, so an object from an earlier run would satisfy a bare existence check.
for f in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet format_fields.parquet \
         chr21.bcf chr21.bcf.csi; do
  if ! modified=$(s3_epoch "$PUBLISHED/$f"); then echo "GATE FAIL: not published: $PUBLISHED/$f"; fail=1
  elif [ "$modified" -lt "$started" ]; then echo "GATE FAIL: stale, not written by this run: $PUBLISHED/$f"; fail=1
  fi
done

# bcf_gate <label> <published prefix> <local dir>: content gate on one leg's BCF.
bcf_gate() {
  local label=$1 published=$2 dir=$3
  mkdir -p "$dir"
  if aws s3 cp --quiet "$published/chr21.bcf" "$dir/" && aws s3 cp --quiet "$published/chr21.bcf.csi" "$dir/" \
     && aws s3 cp --quiet "$SMOKE_INPUTS/gvcf-list-smoke.txt" "$dir/" && aws s3 cp --quiet "$SMOKE_INPUTS/region.bed" "$dir/"; then
    local wanted_samples samples chrom window_start window_end records outside unsorted duplicated indexed
    wanted_samples=$(grep -c . "$dir/gvcf-list-smoke.txt")
    samples=$(bcftools query -l "$dir/chr21.bcf" | wc -l)
    read -r chrom window_start window_end < "$dir/region.bed"
    # BED is 0-based half-open, POS is 1-based: in-window means window_start < POS <= window_end.
    read -r records outside unsorted duplicated < <(
      bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$dir/chr21.bcf" |
        awk -v chrom="$chrom" -v lo="$window_start" -v hi="$window_end" '
          { records++
            if ($1 != chrom || $2 <= lo || $2 > hi) outside++
            if ($2 < previous) unsorted++
            previous = $2
            if (seen[$2 FS $3 FS $4]++) duplicated++ }
          END { printf "%d %d %d %d\n", records, outside, unsorted, duplicated }')
    indexed=$(bcftools view -H -r "$chrom:$((window_start + 1))-$window_end" "$dir/chr21.bcf" | wc -l)
    echo "$label bcf: samples=$samples/$wanted_samples records=$records outside_window=$outside unsorted=$unsorted double_emitted=$duplicated via_index=$indexed"
    if [ "$samples" -ne "$wanted_samples" ] || [ "${records:-0}" -eq 0 ] || [ "$outside" -ne 0 ] \
       || [ "$unsorted" -ne 0 ] || [ "$duplicated" -ne 0 ] || [ "$indexed" -ne "$records" ]; then
      echo "HARD GATE FAIL: $label bcf content (line above)"; fail=1
    fi
  else
    echo "GATE FAIL: $label: could not download the export or the inputs from S3"; fail=1
  fi
}
bcf_gate leg1 "$PUBLISHED" "$R"

# Leg 2 reads leg 1's store and never writes it. The join refuses an existing output and the run name
# is reused, so leg 2 clears ITS OWN output prefix first -- never leg 1's.
RUN2="${RUN_NAME_S3:-varoco-smoke-s3}"
OUT2="$SMOKE_INPUTS/out-s3export"
PUBLISHED2="$OUT2/$RUN2"
R2=runs/_smoke_aws_s3export
aws s3 rm --recursive --quiet "$PUBLISHED2/" || { echo "GATE FAIL: could not clear $PUBLISHED2"; fail=1; }
rm -rf "$R2"; mkdir -p "$R2"
started2=$(date +%s)
nextflow run main.nf -ansi-log false \
  -profile aws \
  -w "$WORK_BUCKET/nf-work/$RUN2" \
  --mode export --input_store "$PUBLISHED" \
  --chrom chr21 --run_name "$RUN2" \
  --job_definition "$JOB_DEFINITION" \
  --nf_work_bucket "$WORK_BUCKET" \
  --output_bucket "$OUT2" \
  --export_format bcf --export_shards 2 --export_fai "$SMOKE_INPUTS/chr21.fai" \
  --report_outdir "$PWD/$R2/reports" > "$R2/nextflow.log" 2>&1
nextflow2_exit=$?
grep -E '^\[(PROCESS|SUCCESS|FAILED)' "$R2/nextflow.log"
[ "$nextflow2_exit" -eq 0 ] || { echo "GATE FAIL: leg 2 nextflow exit $nextflow2_exit (see $R2/nextflow.log)"; fail=1; }
# Leg 2 exists to exercise the S3 join on real AWS: a fallback to CONCAT_INDEX_AWS would pass every check below.
if ! grep -q '^\[.*JOIN_SHARDS_AWS' "$R2/nextflow.log" || grep -q '^\[.*CONCAT_INDEX_AWS' "$R2/nextflow.log"; then
  echo "GATE FAIL: leg 2 did not run JOIN_SHARDS_AWS, or ran CONCAT_INDEX_AWS (see $R2/nextflow.log)"; fail=1
fi

for f in chr21.bcf chr21.bcf.csi; do
  if ! modified=$(s3_epoch "$PUBLISHED2/$f"); then echo "GATE FAIL: not published: $PUBLISHED2/$f"; fail=1
  elif [ "$modified" -lt "$started2" ]; then echo "GATE FAIL: stale, not written by leg 2: $PUBLISHED2/$f"; fail=1
  fi
done
bcf_gate leg2 "$PUBLISHED2" "$R2"
if [ -f "$R/chr21.bcf" ] && [ -f "$R2/chr21.bcf" ]; then
  if cmp -s <(bcftools view -H "$R/chr21.bcf") <(bcftools view -H "$R2/chr21.bcf"); then
    echo "leg2 records == leg1 records (bcftools view -H)"
  else
    echo "HARD GATE FAIL: leg 2's BCF records differ from leg 1's"; fail=1
  fi
fi

# Not a gate: ties this result to the image that produced it, since a Batch job records only the tag.
echo "image under test: $(aws ecr describe-images --region "$AWS_REGION_NAME" --repository-name varoco \
  --image-ids imageTag="$IMAGE_TAG" --query 'imageDetails[0].[join(`,`,imageTags),imageDigest]' --output text 2>&1 | tr '\t' ' ')"

if [ $fail -eq 0 ]; then echo "smoke_aws: PASS"; else echo "smoke_aws: FAIL"; fi
exit $fail
