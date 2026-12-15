# varoco AWS Batch stack (Pulumi)

Pulumi (Python) stack that provisions the AWS infrastructure to run the
[`varoco-nf`](../../varoco-nf/README.md) pipeline on **AWS Batch** (EC2), with **EFS** as the
shared store. For *running the pipeline* on this stack (build/push, run a chromosome, cost tags,
teardown) see the **[operator runbook](../../varoco-nf/docs/aws-runbook.md)**; this file documents
the *stack itself*.

> **Status:** validated end-to-end on live AWS (`us-east-1`) — `pulumi up` → 33 resources; a real
> `single` run (S3 gVCFs → native EFS mount → store → S3 publish, cost tags) and a 250-sample scale run
> on real S3 gVCFs both succeeded.

## What it provisions

| Module | Resources |
|---|---|
| `network.py` | Dedicated VPC `10.0.0.0/16`, 2 **public** subnets across 2 **standard** AZs (Local Zones filtered out) for every compute environment, plus 3 more (`use1-az1/az2/az5`) that only the NVMe compute environments and the EFS mount targets use, IGW + route table, instance SG + EFS SG (NFS 2049 from instances) |
| `storage.py` | **EFS** (Elastic Throughput, encrypted) + 2 mount targets, S3 **work** + **output** buckets (`force_destroy`), **ECR** repo `varoco` (`force_delete`) |
| `iam.py` | ECS instance role + profile, execution role, **job/task role** (read the input buckets + RW work + output buckets + EFS client), and a tailored least-privilege **runner** role (assumable; batch submit/describe + S3 + `iam:PassRole` + ECR push + logs) |
| `compute.py` | Launch template (NVMe→Docker-scratch user-data, MIME-multipart so Batch appends its ECS-join), 2 **Batch compute environments** (On-Demand + Spot, `optimal` instance types), 2 **job queues** (`varoco-ondemand` / `varoco-spot`), and the container **job definition** (native `efsVolumeConfiguration` mounting EFS at `/mnt/efs`, transit-encrypted + IAM-authorized) |

The Nextflow `aws` profile points `process.container` at `job-definition://<job_definition>`, so the
container image + the EFS mount come from the Pulumi job definition; ECS manages the mount.

## Prerequisites
- AWS CLI configured for your account, region `us-east-1` (the deployer needs
  account-owner/admin-level create rights on ec2/efs/batch/s3/ecr/iam).
- `pulumi` ≥ 3.x, `docker`, `python3`.
- State: an **S3 backend** you create, e.g. `s3://varoco-pulumi-state-<account>` (versioned, private). Either
  `pulumi login s3://varoco-pulumi-state-<account>` or set it as `backend.url` in `Pulumi.yaml`, which keeps other
  projects on their own backend. No Pulumi Cloud account is needed.

## Deploy
```bash
cd infra/pulumi
export PULUMI_CONFIG_PASSPHRASE=""            # local backend secrets provider (no real secrets stored)
python3 -m venv venv && ./venv/bin/pip install -r requirements.txt
source venv/bin/activate
pulumi stack init dev 2>/dev/null || pulumi stack select dev
pulumi config set varaccam-aws:inputBuckets my-gvcf-bucket   # comma-separated, read-only
pulumi preview                                # non-billable, reads AWS, creates nothing
pulumi up                                     # billable: ~2 min, 33 resources
```
Then push the container to the ECR repo the stack created (tag must match `imageTag`, default `e2e`):
```bash
../../varoco-nf/build_and_push.sh <account-id> us-east-1 e2e
```
The ECR repo is `MUTABLE`-tagged, so re-pushing the same tag updates the image the job definition uses.

## Stack outputs (`pulumi stack output`)
`vpc_id`, `subnet_ids`, `efs_id`, `work_bucket`, `output_bucket`, `ecr_repo_url`, `job_role_arn`,
`runner_role_arn`, `ondemand_queue` (`varoco-ondemand`), `spot_queue` (`varoco-spot`),
`nvme_ondemand_queue` (`varoco-nvme-ondemand`), `nvme_spot_queue` (`varoco-nvme-spot`),
`job_definition` (`varoco-jobdef`). The pipeline wires these into its `-profile aws` params — see
the [runbook](../../varoco-nf/docs/aws-runbook.md).

## Config (`pulumi config set`, stored in `Pulumi.<stack>.yaml`)
`aws:region` (`us-east-1`), `varaccam-aws:prefix` (`varaccam`; in every logical resource name, so
changing it replaces every resource, the EFS included), `varaccam-aws:namePrefix` (optional, default
`varoco`; names the job queues, the job definition, the work and output buckets, the ECR repo, the
launch templates, the compute environments, the tagger Lambda, its role and rule, and the EFS `Name` tag),
`varaccam-aws:inputBuckets` (required: comma-separated buckets the job role may read, i.e. the gVCFs and any
staged reference asset), `varaccam-aws:imageTag` (optional, default `e2e`).

## Cost
Near-zero standing cost: the compute environments sit at **0 vCPUs** (no EC2 until a job runs), EFS
is Elastic (pay per GB stored/transferred), and the ECR image is ~1 GB. Real cost accrues only while
a Batch job runs one EC2 instance (`optimal` picks a C/M/R instance sized to the job's cpu/memory).

## Teardown
```bash
cd infra/pulumi && export PULUMI_CONFIG_PASSPHRASE="" && source venv/bin/activate
pulumi destroy
```
S3 buckets are `force_destroy` and ECR is `force_delete`, so they empty + delete cleanly.

Other Pulumi projects can share this network and these roles through a stack reference to `subnet_ids`,
`instance_sg_id`, `instance_profile_arn`, `batch_service_role_arn`, `execution_role_arn` and `runner_role_name`,
so keep them exported.

## Notes / gotchas (learned during live validation)
- **Launch-template changes update the compute environments in place.** They run under the Batch
  service-linked role `AWSServiceRoleForBatch` (looked up, not created), which is what lets Batch apply
  a template change as an infrastructure update instead of a replacement. Under Batch's default update
  policy, jobs still running get 30 minutes and are then terminated, so change a template only with the
  queues empty. Renaming a compute environment still replaces it (create-first), so the new name must
  differ from the old.
- ⚠️ **pulumi-aws must stay on 7.x or later.** Its 6.x line updates a compute environment in place only
  under `BEST_FIT_PROGRESSIVE` or `SPOT_CAPACITY_OPTIMIZED`; the spot compute environments use
  `SPOT_PRICE_CAPACITY_OPTIMIZED`, so under 6.x any change to their types, subnets, tags or launch-template
  version becomes a replacement, which then fails on the fixed name. A worktree with an older venv must run
  `./venv/bin/pip install -r requirements.txt` before deploying this stack.
- **S3 resources keep the deprecated `BucketV2` names.** Moving to `s3.Bucket` changes the resource type,
  which without an alias is a delete-and-create — and `varoco-nf-work`/`varoco-output` are `force_destroy`.
- **Instance types = `optimal`.** The `r7id` (instance-store) family is *not offered to Batch* in
  this account/region (`CreateComputeEnvironment` 400). `optimal` lets Batch pick from available
  C/M/R families; those have no instance store, so the launch template's NVMe block is a safe no-op.
  *(Node-local NVMe scratch for very large chromosomes is a documented follow-up — confirm a 'd'
  family's Batch availability, or mount instance store as a container volume.)*
- **Standard AZs only.** `get_availability_zones` returns Local Zones (`us-east-1-nyc/mia/phl`) which
  don't support EFS mount targets; `network.py` filters to `opt-in-status=opt-in-not-required`.
- **EFS is a native Batch volume**, not a host mount — ECS manages it (encrypted, IAM-authorized via
  the job role, retried). No `amazon-efs-utils`/`fstab` in user-data.
- **`process.memory`**: the `aws` profile sets no default task memory, so pass
  `-c process.memory='NN GB'` per run (or add sized `withName` blocks to the profile) — otherwise
  Batch caps the task at the job-def default (2 GB).
- **Nextflow head runs off-cluster** (e.g. your workstation): it can't mount EFS, so use
  `--report_outdir ./reports` (a head-local path); a bcf/vcf `--export_fai` must live on EFS.
- **Full-scale input screening**: `varoco`'s strict index verification **aborts the whole run** on
  any stale/missing `.tbi`. gVCFs re-uploaded without re-indexing have a stale `.tbi`
  (`gz.LastModified > tbi.LastModified`). Screen/regenerate them (`bcftools index -t -f`) before a
  full-cohort run.
