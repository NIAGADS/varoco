# varoco-nf — AWS Batch + EFS operator runbook

Operator steps for running `varoco-nf` on AWS Batch (EC2) with an EFS shared store and an S3
Nextflow `workDir`, backed by the Pulumi stack under `infra/pulumi/`. All commands below are
copy-paste from the repo root unless noted; `<angle-bracket>` values are yours to fill in
(`<acct>`, `<tag>`, `chrN`, reference paths) — everything else is a real stack output or a real
pipeline param.

## 1. Prerequisites

On the workstation that will act as the Nextflow **head** (drives `pulumi up`, `build_and_push.sh`,
and `nextflow run`):

```bash
# AWS CLI v2, Docker (with BuildKit), Java 17+ and Nextflow, jq, python3
aws --version              # v2
docker --version
java -version               # 17+
curl -s https://get.nextflow.io | bash && sudo mv nextflow /usr/local/bin/
jq --version
python3 --version
```

Pulumi CLI + the pinned Python SDKs (already vendored as a venv at `infra/pulumi/venv/` in this
repo; recreate it if missing):

```bash
curl -fsSL https://get.pulumi.com | sh          # installs the `pulumi` CLI
cd infra/pulumi
python3 -m venv venv && ./venv/bin/pip install -r requirements.txt
```

Pulumi state for this project uses the **local backend** (state files under `~/.pulumi`, not a
Pulumi Cloud account) and an empty secrets passphrase (no `--secret` config is used anywhere in
this stack, so `""` is safe — it is a passphrase *gate*, not a stored secret):

```bash
pulumi login --local
export PULUMI_CONFIG_PASSPHRASE=""
source infra/pulumi/venv/bin/activate
cd infra/pulumi
pulumi stack select dev 2>/dev/null || pulumi stack init dev   # stack config lives in Pulumi.dev.yaml (gitignored)
aws sts get-caller-identity                                     # confirm target account + region us-east-1
```

Every `pulumi` command below assumes you're `cd infra/pulumi && source venv/bin/activate` with
`PULUMI_CONFIG_PASSPHRASE=""` exported and stack `dev` selected.

## 2. IAM model: deployer, runner, runtime

Three distinct identities are involved — don't conflate them:

- **Deployer** (runs `pulumi up`/`pulumi destroy`): needs account-owner/admin-level **create**
  rights on **ec2** (VPC, subnets, IGW, route tables, security groups, launch templates),
  **efs** (file systems, mount targets), **batch** (compute environments, job queues, job definitions),
  **s3** (buckets), **ecr** (repositories), and **iam** (roles, policies, instance profiles) —
  `pulumi up` creates all of these directly under the deployer's own credentials. There is no
  scoped "deployer role" in this stack; the deployer stays the account-owner identity.

- **Runner** (drives day-to-day operations — `build_and_push.sh` and `nextflow run -profile aws`):
  assumes a tailored least-privilege role instead of using the deployer's broad credentials:

  ```bash
  CREDS=$(aws sts assume-role \
    --role-arn "$(pulumi stack output runner_role_arn)" \
    --role-session-name varoco)
  export AWS_ACCESS_KEY_ID=$(echo "$CREDS"     | jq -r .Credentials.AccessKeyId)
  export AWS_SECRET_ACCESS_KEY=$(echo "$CREDS" | jq -r .Credentials.SecretAccessKey)
  export AWS_SESSION_TOKEN=$(echo "$CREDS"     | jq -r .Credentials.SessionToken)
  ```

  Run this before `build_and_push.sh` / `nextflow run` in the same shell — the exported temporary
  creds scope those commands to exactly: `batch:SubmitJob`/describe/register/terminate, S3
  read+write on the work and output buckets, S3 read on the `inputBuckets` (gVCF inputs),
  `iam:PassRole` on the two runtime roles the job definition needs (`job_role_arn`,
  `execution_role_arn` — nothing broader), `ecr:GetAuthorizationToken` + push actions scoped to
  the `varoco` repo, and read-only CloudWatch Logs. The role is assumable by any principal in
  this AWS account (trust policy is the account root); IAM still gates who is *allowed* to call
  `sts:AssumeRole` on it.

- **Runtime roles** (created by the stack, assumed automatically by AWS Batch/ECS — never assumed
  by a human): the Batch **service role**, the EC2 **instance role**/profile (ECS agent only — it
  does not need EFS permissions; EFS is mounted at the task level, not the host, see below), the
  **execution role** (ECR pull + Logs), and the **job (task) role** — read on the `inputBuckets`,
  read+write on the work/output buckets, and EFS client mount/write/root (this is what
  IAM-authorizes the native EFS volume mount below — the job def's
  `efsVolumeConfiguration.authorizationConfig.iam=ENABLED`, so the job role's EFS client actions
  authorize the transit-encrypted mount). Their ARNs are stack outputs (`job_role_arn`, plus the
  others are internal to the stack) — nothing to configure by hand.

- **Job definition** (`job_definition` stack output, `varoco-jobdef`): a custom Batch job
  definition — not the ad-hoc container image Nextflow would otherwise register — that wires the
  job/execution roles above to a native `efsVolumeConfiguration` (transit-encrypted, IAM-authorized
  via the job role — the job def's `efsVolumeConfiguration.authorizationConfig.iam=ENABLED`, so the
  job role's EFS client actions authorize the transit-encrypted mount) mounted at `/mnt/efs` inside
  every task container, plus the ECR image at a
  fixed tag. There is no host-level EFS mount anywhere in this design: the launch template only
  preps node-local NVMe as the Docker scratch root (§4, §6). The `aws` Nextflow profile references
  the job definition via `process.container = "job-definition://${params.job_definition}"` instead
  of a bare image URI — see §6 for wiring `--job_definition` on the CLI.

## 3. Provision the infrastructure (`pulumi up`)

```bash
cd infra/pulumi && source venv/bin/activate && export PULUMI_CONFIG_PASSPHRASE=""
pulumi stack select dev
pulumi up
```

This is **billable** — it creates an EFS filesystem (Elastic throughput), 2 Batch compute
environments (on-demand + spot) with `min_vcpus=0` (scale to zero when idle, but the EFS
filesystem itself and its mount targets bill continuously), a VPC/subnets/security groups, an ECR
repository, the **job definition** (§2 — native EFS volume mount, no separate billing), and the
IAM roles from §2. Review the diff before confirming.

If the spot compute environment's creation fails complaining about a missing spot fleet role
(`spot_iam_fleet_role`), add an
IAM role with `AmazonEC2SpotFleetTaggingRole` attached and pass its ARN as `spot_iam_fleet_role` on
the spot compute environment in `infra/pulumi/compute.py`, then re-run `pulumi up`. The on-demand
queue is unaffected either way.

Confirm the outputs you'll need below:

```bash
pulumi stack output          # vpc_id, subnet_ids, efs_id, work_bucket, output_bucket,
                              # ecr_repo_url, job_role_arn, runner_role_arn, ondemand_queue,
                              # spot_queue, job_definition
```

`ondemand_queue` / `spot_queue` are the EBS-rooted `varoco-ondemand` / `varoco-spot`. The `aws`
Nextflow profile does NOT default to them: `params.queue_ondemand`/`params.queue_spot` in
`varoco-nf/nextflow.config` are the NVMe queues `varoco-nvme-ondemand` / `varoco-nvme-spot`, which
ran a region 2.05x faster at 3.6x lower cost. Pass `--queue_ondemand`/`--queue_spot` only to use
the EBS queues deliberately, or if you changed the Pulumi `namePrefix` away from `varoco`. The queues, the job definition, the work and output
buckets, the ECR repo, the launch templates, the compute environments, the tagger Lambda (with its
role and rule), the EFS `Name` tag and the EFS paths were renamed from `varaccam` on 2026-09-21.
The remaining resources keep the `varaccam` `prefix`: it is in every logical resource name, so
changing it would replace them all, including the EFS that holds the stores.

## 4. Build and push the container image

The ECR repository is created by step 3, so build/push comes **after** `pulumi up`, not before —
`docker push` fails against a repository that doesn't exist yet.

```bash
ACCOUNT=<account-id>          # your account id, matches `aws sts get-caller-identity`
REGION=us-east-1
TAG=<tag>                     # e.g. a git short SHA, or `latest`
varoco-nf/build_and_push.sh "$ACCOUNT" "$REGION" "$TAG"
```

`build_and_push.sh` logs in to ECR, runs `DOCKER_BUILDKIT=1 docker build` against
`varoco-nf/Dockerfile` (rust:1.96-bookworm builder → debian-bookworm-slim runtime with
`varoco`/`varoco-export` on `PATH`, plus `bcftools`/`tabix`/AWS CLI v2/`python3`+polars+pyarrow
baked in), and pushes `${ACCOUNT}.dkr.ecr.${REGION}.amazonaws.com/varoco:${TAG}` — the same image
URI as `$(pulumi stack output ecr_repo_url):${TAG}`. Re-run this any time you want to push a new
tag; it doesn't touch the Pulumi stack. It passes the checkout's commit into the build, so
`docker run --rm <image> varoco-export --version` names the commit the image was built from.

The **job definition** (§2/§3) is what actually runs at `TAG = imageTag` (a Pulumi config value,
default `e2e` — not the pipeline's `--ecr_image` param, which no longer drives the container, see
§6). Since ECR tags are mutable, pushing with `TAG=e2e` (the default) immediately updates the image
the existing job definition resolves on its next task launch — no `pulumi up` needed. To run a
*different* tag, set `pulumi config set imageTag <tag>` and re-run `pulumi up` to re-register the
job definition against it.

**After every push, run `varoco-nf/tests/smoke_aws.sh`** (~8 min, cents). It drives the production
path — `sharded_region` with a density split read off EFS, publish, chained BCF export — through
Batch on 30 samples x 260 kb, then checks the published BCF rather than the exit code. It is the
only test that catches a checkout and an image that disagree: the pipeline invokes the binaries by
name (`params.bin`), so an image built before a binary rename fails every task with "command not
found" while the whole local suite stays green. Its inputs live in S3, not the repo; the script's
header says what they are and how to rebuild them.

## 5. Activate cost-allocation tags

Two tag sets get applied. Both now use the key **`PROJECT`**, uppercase — AWS tag keys are
case-sensitive, so a lowercase `project` is a *different* tag that no `PROJECT` report ever sees:

- **Pulumi-created infrastructure** (VPC, EFS, S3 buckets, ECR repo, IAM roles, the launch
  template's instance/volume tags, the Batch compute environments and job queues) carries
  `PROJECT=WANGLAB-VAROCO`, `stack=dev` (the Pulumi stack name), `managed-by=pulumi`. The value
  follows the account convention (`WANGLAB-DSS`, `GCAD-SEQ-PROCESSING`, …). It was
  `WANGLAB-VARACCAM` until 2026-09-21, so a `PROJECT` report shows earlier spend under that value.
- **Per-run Nextflow jobs** (`process.resourceLabels` in the `aws` profile, `varoco-nf/nextflow.config`)
  attach `PROJECT=<cost_project>`, `pipeline=varoco-nf`, `chrom=<chrom>`, `run=<run_name>`, `mode=<mode>` to
  each submitted Batch job/ECS task at submit time. The label was `varaccam-nf` before 2026-09-21; the
  tagger Lambda accepts both.

> Until 2026-08-03 the infrastructure carried `project=varaccam` (lowercase) — the only lowercase
> `project` tag in the account. `__main__.py` now raises on any casing other than `PROJECT`, since
> a mis-cased key is not an error anywhere in AWS, just a tag nobody reports on.

> ⚠️ The two sets use the same key with **differently-shaped values**: infrastructure is the stable
> `WANGLAB-VAROCO`, while `cost_project` defaults to `varoco-testing` (`varaccam-testing` before
> 2026-09-21) and is usually set per-experiment (past runs: `varaccam-halo-80k`, `varaccam-t2-pack16`). A Cost Explorer report grouped by
> `PROJECT` therefore lists runs *beside* the infrastructure rather than rolled up under it. That is
> deliberate — the tagger Lambda propagates only `PROJECT` to EC2 instances, so per-run EC2 cost
> splitting depends on `PROJECT` carrying the run value. If you would rather have everything roll up
> under `WANGLAB-VAROCO`, set `cost_project` to it and extend the Lambda to propagate `run` as well,
> or per-run EC2 attribution is lost.

After the first `pulumi up`, go to **Billing and Cost Management console → Cost allocation
tags** and activate the user-defined tag keys: `PROJECT`, `pipeline`, `chrom`, `run`, `mode`, `stack`.
This is required before Cost Explorer will break out costs by these tags — allow **up to ~24 hours**
to populate after activation. Historical data is not re-tagged, so spend recorded under the old
lowercase `project` key stays there. Optionally also enable **ECS Split Cost Allocation Data** (Cost Management → same
page) to attribute compute-environment EC2 cost down to the individual Batch task/job level.

Eval-order note — this applies to `workDir` ONLY, not to the cost labels. `workDir` is resolved
before your CLI `--nf_work_bucket`/`--run_name` are overlaid onto `params`, so those flags cannot
change it; pass `-w` explicitly (see §6). `process.resourceLabels` behaves differently: process
directives ARE resolved against the final params, so the cost labels do reflect the run you
actually launched. Verified on the live `chr21halo` job, whose tags read
`PROJECT=varaccam-halo-80k, chrom=chr21halo, mode=sharded_region` — all CLI values, none of them
the `nextflow.config` defaults of the time (`varaccam-testing`/`chr21`/`single`). An earlier revision of this
runbook claimed the labels were approximate; that was wrong. The same asymmetry was confirmed for
`queue`: a stub run with `--region_queue ondemand` placed RUN_REGION_AWS on the on-demand queue.

## 6. Run a chromosome

Wire the Nextflow `aws` profile's params to the live stack outputs. From the repo root, with the
runner credentials from §2 exported in the same shell:

```bash
# `pulumi stack output` reads cached state directly — no venv activation needed for this part
# (only `up`/`preview`/`destroy` invoke the Python provider program).
WORK_BUCKET=$(pulumi -C infra/pulumi stack output work_bucket)
OUTPUT_BUCKET=$(pulumi -C infra/pulumi stack output output_bucket)
JOB_DEFINITION=$(pulumi -C infra/pulumi stack output job_definition)
CHROM=chrN             # e.g. chr22

cd varoco-nf
```

**Head caveats before you run:**

- Run `nextflow run` from a host with AWS credentials in the environment (the runner creds from
  §2, or equivalent) — the head talks to the Batch/S3 APIs directly.
- The head **cannot mount EFS**. EFS is mounted **natively into each Batch task's container** by
  the job definition's `efsVolumeConfiguration` at `/mnt/efs` (§2) — there is no host-level EFS
  mount anywhere in this design, so a plain EC2 instance (including the head) never sees it.
  `params.report_outdir` (execution report/timeline/trace/DAG destination) defaults to a path under
  `params.storage_base`, which the `aws` profile points at the EFS mount (`/mnt/efs/varoco`) —
  unreachable from the head. Override it to a local path: `--report_outdir ./reports`.
- `SPLIT_REGION_AWS` (the region-BED splitter for `sharded_region`) now runs `varoco
  --split-regions` in the container, so the head no longer needs `python3` for it. Set
  `--region_density <path>` — either a compact density map or a `unified_sites.parquet`,
  detected by content — to cut regions on equal SITE COUNTS instead of equal base pairs; without
  it the split is equal-width, byte-identical to the retired `split_region.py` (kept in
  `varoco-nf/deprecated/`). See the main README's "Balancing `sharded_region` shards" section
  for how to build a map.
  > ⚠️ **`region_density` is string-interpolated into the Batch container's command, not staged
  > as a Nextflow `path` input** (it is absent from `SPLIT_REGION_AWS`'s `input:` block in
  > `modules/cloud/sharded_region_aws.nf`), so the path must already resolve *inside the
  > container* via plain `std::fs` — unlike `--gvcf-list`/`--export_fai`, this reader has no
  > `s3://` support. A committed in-repo map or a head-local path is invisible to Batch; copy it
  > to the EFS mount (`/mnt/efs/...`) and point `--region_density` there for AWS runs.
- `--export_fai` (required for `bcf`/`vcf` export) is a **staged `path` input** of `EXPORT_SHARD_AWS`,
  so it accepts an `s3://bucket/key.fai` URI or a head-local path — Nextflow localizes it into the
  task dir before `varoco-export` runs (which opens `--fai` with plain `std::fs`, so an unstaged
  URI would reach it as a nonexistent relative path). An `/mnt/efs/...` path also still works, since
  the job definition mounts EFS in the container.
  With an `s3://` fai, the **Batch job role must be able to read that bucket**: it only has
  `s3:GetObject`/`s3:ListBucket` on the `inputBuckets` list (`pulumi config`) plus the work/output
  buckets. A fai in a bucket outside that set fails the download with 403 — either copy it into the
  workDir bucket (already granted) or add its bucket to `varaccam-aws:inputBuckets` and `pulumi up`.
- Per-chromosome runs need a **distinct workDir**: the `aws` profile's `workDir =
  "${params.nf_work_bucket}/nf-work/${params.chrom}"` is evaluated at profile-parse time, before
  CLI `--chrom`/`--nf_work_bucket` are overlaid onto `params` — so those CLI flags do **not**
  change `workDir`. Pass `-w s3://<work_bucket>/nf-work/<chrom>` directly instead (a core Nextflow
  CLI option, not a `params` value, so it isn't subject to the same eval-order footgun). Still pass
  `--chrom <chrom>` too — it *is* read at workflow-runtime, and it is the REAL contig: it becomes
  the export's `--contig` and names the export files. To label a run without lying about the
  contig (several runs of one chromosome, A/B tests), add `--run_name <label>`; it drives the
  output path, process tags and publish prefix, and defaults to `--chrom`. Match `-w` to it:
  `-w s3://<work_bucket>/nf-work/<run_name>`.

Genotype `CHROM` (single mode):

```bash
nextflow run main.nf \
  -profile aws \
  -w "s3://${WORK_BUCKET}/nf-work/${CHROM}" \
  --mode single \
  --chrom "${CHROM}" \
  --gvcf_list  s3://<your-bucket>/<gvcf-list-for-CHROM>.txt \
  --region_bed s3://<your-bucket>/<region-CHROM>.bed \
  --job_definition "${JOB_DEFINITION}" \
  --nf_work_bucket "s3://${WORK_BUCKET}" \
  --output_bucket "${OUTPUT_BUCKET}" \
  --report_outdir ./reports
```

`--job_definition` is what makes the `aws` profile's `process.container =
"job-definition://${params.job_definition}"` resolve to a real Batch job definition — it replaces
`--ecr_image` for container selection (that param still exists but no longer drives the container;
see §4 for how it feeds the job definition's fixed-tag image instead).

(`sharded_region` is the same shape, with `--mode sharded_region --region_chunks N` in place of
`--mode single`; `sharded_central` is not supported under `platform=aws` — `main.nf` errors out
early if you try it, since it needs a high-throughput shared scratch EFS doesn't provide at that
concurrency.)

`--gvcf_list`/`--region_bed` must be resolvable from the head (`file()` resolves them there before
staging) — `s3://` URLs work directly given the runner's AWS creds. The *individual gVCFs* the
list file references typically live in one of the `inputBuckets` (already read-permitted for
both the runner and job roles); the list/BED files themselves can live in the work bucket, that
same input bucket, or anywhere else the runner role's S3 grants (§2) reach.
`--output_bucket` (a FULL URI — `s3://bucket` or `s3://bucket/prefix`, validated in `main.nf`)
triggers an automatic copy of the finished EFS store to that prefix after genotyping completes.
It also **redirects the export**: with an output_bucket set, `EXPORT_SHARD_AWS`/`CONCAT_INDEX_AWS`
put `${CHROM}.bcf` + `.csi` in `${OUTPUT_BUCKET}/${RUN_NAME}/` next to the published store instead
of on EFS, uploaded straight from the task with the job role. Leave it unset to keep the export on
EFS beside the store. (The S3 join of [Export from an S3 store](#export-from-an-s3-store) is not
used here: it refuses a destination holding a store, which this one does once PUBLISH lands.)

Setting `--output_bucket` publishes the finished store to
`s3://${OUTPUT_BUCKET}/${RUN_NAME}/`; the EFS copy itself lands under
`/mnt/efs/varoco/varoco/${CHROM}/` (the `aws` profile's `storage_base` already includes
`varoco`, and the workflow appends `varoco/<chrom>` again — a real, if odd, path-nesting quirk
of the current config; check there, not `/mnt/efs/varoco/${CHROM}/`, if you inspect the EFS
store directly). These were `/mnt/efs/varaccam/…` until 2026-09-21; the EFS keeps
`/mnt/efs/varaccam -> varoco` and `/mnt/efs/varoco/varaccam -> varoco` symlinks, so the old paths
still resolve.

### Optional: chain a BCF/VCF export

Add to the same command:

```bash
  --export_format bcf \
  --export_shards 24 \
  --export_fai s3://<work_bucket>/ref/<reference>.fa.fai
```

(`vcf`/`gds`/`plink`/`pgen` also work for `--export_format`; only bcf/vcf need `--export_fai`.)
`EXPORT_SHARD_AWS` (3 CPUs), `CONCAT_INDEX_AWS` and `JOIN_SHARDS_AWS` run on the spot queue
(`params.queue_spot`) with `RUN_REGION_AWS`'s retry rule (the `aws` profile's process-selector
override): a spot interruption is retried, up to 8 times, but an exit 1-127 (the binary's own
failure, which a retry repeats) ends the run at once.

`plink`/`pgen` take a different shape: one `EXPORT_FILESET_AWS` task sized by `--export_jobs`
(cpus = `export_jobs`, memory = `4 × export_jobs + 8` GB), not the `export_shards` fan-out —
neither format can rejoin shards written by separate processes, so `--jobs` parallelizes inside
the task instead. Same spot queue, but `errorStrategy = 'retry', maxRetries = 2`. Each writes a three-file fileset off one
prefix, placed at the destination together.

## 7. Teardown

```bash
cd infra/pulumi && source venv/bin/activate && export PULUMI_CONFIG_PASSPHRASE=""
pulumi stack select dev
pulumi destroy
```

Removes the VPC/subnets/security groups, EFS filesystem + mount targets, both Batch compute
environments and job queues, the **job definition**, the launch template, and all IAM
roles/policies. The two S3 buckets (`work_bucket`, `output_bucket`) are created with
`force_destroy=True` and the ECR repository with
`force_delete=True`, so `pulumi destroy` empties and deletes them too — no separate `aws s3 rm`/`aws
ecr batch-delete-image` pass is needed. Confirm the interactive diff before accepting; this stops
all further EFS/Batch/EC2 billing for the stack.

## S3 store backend (`--store_backend s3`)

Use it for `--mode sharded_region` on AWS when nothing downstream reads the store from EFS, for example when exports run elsewhere from the published files.

```bash
nextflow run main.nf -profile aws ... --mode sharded_region --store_backend s3 \
  --output_bucket s3://<bucket>/<prefix> --nf_work_bucket s3://varoco-nf-work-<account> \
  -w s3://varoco-nf-work-<account>/nf-work/<run>
```

`-w` is required: a CLI `--nf_work_bucket` does not set Nextflow's workDir.

- **Region stores** are written to `<region_store_bucket or nf_work_bucket>/region-stores/<run>/win_<start>/`.
- **COLLECT_S3** splices them server-side into `<output_bucket>/<run>/`: genotypes, unified_sites and sample_map, plus format_fields only when every region has one (the sidecar is all-or-none). The output is byte-identical to the EFS COLLECT. PUBLISH and REAP_PUBLISHED_STORE don't run, and `--export_format` is refused.
- **Region stores are deleted** after COLLECT_S3 verifies the published store, unless `--cleanup_intermediates false`.
- **Lifecycle rules** are set by `infra/pulumi/storage.py`, and take effect after `pulumi up` of `infra/pulumi`. The Pulumi work bucket aborts incomplete multipart uploads after 1 day and expires `region-stores/` after 30 days. The Pulumi output bucket only aborts incomplete multipart uploads after 1 day; nothing expires there. Buckets Pulumi does not manage (for example an `--output_bucket` in another account, or a `--region_store_bucket` elsewhere) get neither rule and need their own abort-incomplete-uploads rule.
- **Expiry and `-resume`:** the 30-day `region-stores/` expiry also ends the ability to `-resume` COLLECT_S3 for that run.
- **Lifecycle prefix:** the rule's `region-stores/` prefix only matches when region stores sit at the bucket root, that is `region_store_bucket`/`nf_work_bucket` given as `s3://bucket` with no key prefix.
- **Rerunning COLLECT only:** `-resume` works only while the region stores still exist, that is after a failed COLLECT_S3 or with `--cleanup_intermediates false`. After a successful COLLECT_S3 with cleanup on, the stores are gone and the regions must be rerun. The same regions produce the same bytes, which overwrite the published files.
- **Leftover uploads:** `aws s3api list-multipart-uploads --bucket varoco-nf-work-<account> --prefix region-stores/`, and the same for the output bucket's prefix.

## Export from an S3 store

`--mode export` reads a published store straight from S3: no EFS, and no copy on any host. Each
`EXPORT_SHARD_AWS` task passes the store's `s3://` prefix to `varoco-export --input-dir`, and
`JOIN_SHARDS_AWS` joins the shards inside S3 into `<output_bucket>/<run_name>/<chrom>.<ext>` and its
`.csi`. A chr21 export, giving `<prefix>/chr21/chr21.vcf.gz` + `.csi`:

```bash
nextflow run main.nf -profile aws --mode export --chrom chr21 \
  --input_store s3://<bucket>/<store-prefix>/chr21 \
  --output_bucket s3://<bucket>/<prefix> \
  --export_format vcf --liftover_fields true \
  --export_samples_file <samples.txt> \
  --export_shards <N> \
  --export_fai s3://<bucket>/<reference>.fa.fai \
  --job_definition "${JOB_DEFINITION}" \
  --report_outdir ./reports \
  -w "s3://${WORK_BUCKET}/nf-work/chr21-export"
```

- **Allowed.** `--platform aws`, `--export_format bcf | vcf | vcf-compact`, and an `--output_bucket`
  outside the store. `--export_regions`, `--export_samples_file` (a head-local path or an `s3://`
  URI; it is staged into each shard) and `--export_enable_qc` work as for an EFS store.
  `--export_regions_file` and every other format are refused at launch.
- **Launch checks.** The head runs `aws s3api head-object` on `genotypes_columnar.parquet`,
  `unified_sites.parquet`, `sample_map.parquet` and `format_fields.parquet`, so the launch host needs
  the AWS CLI and credentials that can read the store. A missing required object, or one in
  `GLACIER`/`DEEP_ARCHIVE` that is not restored or in an Intelligent-Tiering archive tier, fails the
  launch naming it. A missing `format_fields.parquet` turns `--liftover-fields` off, and each shard
  logs a WARN. The head also runs the join's own refusals before any shard starts: it fails if
  `<output_bucket>/<run_name>/<chrom>.<ext>` already exists, or if `genotypes_columnar.parquet` sits
  at the destination directory or any prefix above it. Those objects are expected to be absent, and
  S3 answers a HEAD of an absent object with 403, not 404, unless the launch credentials hold
  `s3:ListBucket` on the destination bucket.
- **One store version.** The head passes every object's ETag to every shard (`--store-etags`), so a
  store re-published mid-export fails the shards instead of mixing two versions.
- **Shard count.** Choose `--export_shards` so each shard runs roughly 30-60 minutes. Each shard runs at
  3 CPUs and 24 GB on the spot queue.
- **The join** (`varoco-export --join-shards`) copies the shards server-side and merges their
  indexes, then deletes the shard objects from the workDir unless `--export_keep_shards true`. It
  refuses an output that already exists, an output under a prefix holding a store, and shards whose
  first records are out of order. A retried `JOIN_SHARDS_AWS` passes `--allow-overwrite`: launch
  proved the output absent, so an output the retry finds is the earlier attempt's, joined from the
  same shards, and rewriting it is a server-side copy (~27 min at 9 TB). It is the
  S3-store path only: a chained export, or an export of an EFS `--input_store`, still concatenates
  with `CONCAT_INDEX_AWS` even with `--output_bucket` set, because its destination is the published
  store's own prefix.
- **Permissions.** The job role must read the store and write, delete and multipart-upload at the
  destination, including `s3:ListBucketMultipartUploads` and `s3:AbortMultipartUpload` to reclaim a
  killed join's upload. A destination outside the Pulumi-managed buckets needs its own grant.
- **Lifecycle rule.** A join killed mid-upload (a spot interruption) leaves an open multipart upload,
  billed for every part it holds. The next join to the same output aborts it (it lists the uploads
  under the output's key and prints a line per abort), but only with `s3:ListBucketMultipartUploads`;
  without it the join warns and continues. A killed join that is never rerun still leaks, so the
  destination bucket should have an `AbortIncompleteMultipartUpload` lifecycle rule; a bucket Pulumi
  does not manage needs its own.
- **Do not `-resume` a finished export.** The launch refuses the existing output, and the join
  deleted the shards anyway, so every shard would re-run. To re-export, delete `<chrom>.<ext>` and
  its `.csi` (or pick another `--output_bucket`) and run without `-resume`.
- **A half-finished join.** A join killed or failed after it published leaves one of these states:
  - `<chrom>.<ext>` and its `.csi` exist and `bcftools index -n <chrom>.<ext>` prints the record
    count, but the run failed while deleting shards or copying QC companions. The export is
    complete. Delete any shards left in the `EXPORT_SHARD_AWS` work dirs by hand (the join task's
    `shards.txt` lists them), and copy any missing
    `shard_<i>.<shard ext>.qc.parquet` from the `EXPORT_SHARD_AWS` work dirs as
    `<chrom>.<ext>.shard_<i>.qc.parquet`.
  - `<chrom>.<ext>` exists but its `.csi` does not. Delete `<chrom>.<ext>` and rerun with `-resume`:
    the shards are intact, so only the join re-runs.
  - The shards are gone but the output is not complete: as for `-resume` above, export the shards
    again without `-resume`.
  - In every case, list the open uploads the join may have left, and abort any for `<chrom>.<ext>`
    or its `.csi`:
    `aws s3api list-multipart-uploads --bucket <bucket> --prefix <prefix>/<run_name>/<chrom>.`, then
    `aws s3api abort-multipart-upload --bucket <bucket> --key <Key> --upload-id <UploadId>` for each.
