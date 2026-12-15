import pulumi
import pulumi_aws as aws
import network
import storage
import iam
import compute
import tagging

cfg = pulumi.Config()
prefix = cfg.get("prefix") or "varaccam"
# The names people type or see (job queues, the job definition, the buckets, the ECR repo) carry the
# tool's current name. `prefix` cannot follow: it is in every logical resource name, so changing it
# would replace every resource, including the EFS that holds the stores.
name_prefix = cfg.get("namePrefix") or "varoco"
# PROJECT is UPPERCASE and WANGLAB-prefixed to match the account convention (WANGLAB-DSS,
# GCAD-SEQ-PROCESSING, ...). AWS tag keys are CASE-SENSITIVE, so a lowercase `project` is a
# different tag: it is invisible to a PROJECT cost-allocation report, and this stack's resources
# were the only ones in the account carrying one. The value was WANGLAB-VARACCAM until 2026-09-21, so
# a PROJECT report lists this stack's earlier spend under that value.
TAGS = {"PROJECT": "WANGLAB-VAROCO", "stack": pulumi.get_stack(), "managed-by": "pulumi"}

# Fails the deploy rather than shipping a tag that costs nothing to apply and everything to notice:
# a mis-cased key does not error anywhere in AWS, it just creates a second tag that no PROJECT
# report ever sees. Catches `project`, `Project`, and a duplicate pair.
_project_keys = sorted(key for key in TAGS if key.upper() == "PROJECT")
if _project_keys != ["PROJECT"]:
    raise ValueError(
        f"tag key must be exactly 'PROJECT' (uppercase); found {_project_keys}. "
        "AWS tag keys are case-sensitive, so any other casing is a different, unreported tag."
    )

net = network.build(prefix, TAGS)

pulumi.export("vpc_id", net["vpc"].id)
pulumi.export("subnet_ids", net["subnet_ids"])

account_id = aws.get_caller_identity().account_id
# A mount target in every AZ an instance can land in, or its job's EFS volume fails to mount there.
stor = storage.build(prefix, name_prefix, TAGS, net["all_subnet_ids"], net["efs_sg_id"], account_id)
pulumi.export("efs_id", stor["efs_id"])
pulumi.export("work_bucket", stor["work_bucket"])
pulumi.export("output_bucket", stor["output_bucket"])
pulumi.export("ecr_repo_url", stor["ecr_repo_url"])

# Read-only input buckets for the Batch job role: the gVCFs (one list may span several buckets) and
# any staged reference asset, e.g. an s3:// --export_fai.
input_buckets = [b.strip() for b in cfg.require("inputBuckets").split(",") if b.strip()]
roles = iam.build(prefix, TAGS, stor["work_bucket"], stor["output_bucket"], input_buckets)
pulumi.export("job_role_arn", roles["job_role_arn"])

ecr_repo_arn = f"arn:aws:ecr:us-east-1:{account_id}:repository/{name_prefix}"
runner = iam.build_runner(prefix, TAGS, account_id, stor["work_bucket"], stor["output_bucket"],
    input_buckets, roles["job_role_arn"], roles["execution_role_arn"], ecr_repo_arn)
pulumi.export("runner_role_arn", runner["runner_role_arn"])

# The NVMe (instance-store 'idn') family for scratch-heavy RUN_REGION genotyping. r6idn is VALIDATED
# (2026-07-24): Batch accepts it — unlike r7id, whose CreateComputeEnvironment was refused 400 — and
# the LT user-data RAIDs its node-local NVMe onto /var/lib/docker, so coverage/obs scratch (~370-400
# GB per 3 Mb/80k chunk) stays off EBS and off the network. These CEs get their own SMALL-root LT
# (`nvme_root_gb`, measured 38 GB used) instead of the 5 TB scratch root. Set nvmeTypes="" to disable.
# r8idn/r8idb.8xlarge (added 2026-09-25, not yet measured) are the same shape as r6idn.8xlarge with
# a 33-50 Gbps baseline network, added for more spot pools. Keep every type at 8 GiB per vCPU: Batch
# weights each type by its vCPUs, so the spot strategy compares price per vCPU and would favour a
# 64-vCPU/256 GiB box that a memory-bound 32-vCPU region leaves half idle.
nvme_types = [t.strip() for t in (cfg.get("nvmeTypes")
    or "r6idn.4xlarge,r6idn.8xlarge,r8idn.8xlarge,r8idb.8xlarge").split(",") if t.strip()]
# Batch applies a launch-template change to a compute environment in place (an infrastructure update)
# only when it runs under this service-linked role; under a custom service role every template change
# replaces the compute environment, which its fixed name then blocks.
batch_service_role = aws.iam.get_role(name="AWSServiceRoleForBatch")
comp = compute.build(prefix, name_prefix, TAGS, net["subnet_ids"], net["instance_sg_id"],
    batch_service_role.arn, roles["instance_profile_arn"],
    # 'optimal' lets Batch pick from available C/M/R families; these instances have no instance store,
    # so the launch-template NVMe block is a safe no-op on them — RUN_REGION genotyping goes to the
    # `nvme_types` CEs below, and 'optimal' now only backs COLLECT/SPLIT/PUBLISH and any non-NVMe run.
    ondemand_types=["optimal"],
    # A CAP, not a reservation (min/desired vCPUs are 0), so raising it costs nothing idle — it only
    # stops Batch from queueing shards it could otherwise run. 512 capped sharded_region at 8
    # concurrent shards of `cpus 64`, which throttles a full-chromosome run: production is one whole
    # chromosome per run, so the shard count is set by the chromosome, not by the pool. 1200 fits
    # ~18 shards at cpus 64 (or ~37 at cpus 32). Applies to BOTH CEs — the on-demand one only ever
    # runs the small COLLECT/SPLIT/PUBLISH tasks, so its cap is academic.
    spot_types=["optimal"], max_vcpus=1200,
    # Root/scratch volume GB for the 'optimal' (no-instance-store) LT only: 80k-sample coverage/
    # observations overflow the ~30 GB AMI default there. The NVMe CEs use `nvme_root_gb` instead.
    root_gb=int(cfg.get("scratchGb") or 500),
    nvme_types=nvme_types,
    nvme_max_vcpus=int(cfg.get("nvmeMaxVcpus") or 512),
    nvme_subnet_ids=net["all_subnet_ids"])
pulumi.export("ondemand_queue", comp["ondemand_queue"])
pulumi.export("spot_queue", comp["spot_queue"])
if nvme_types:
    pulumi.export("nvme_ondemand_queue", comp["nvme_ondemand_queue"])
    pulumi.export("nvme_spot_queue", comp["nvme_spot_queue"])

# Per-run EC2/EBS instance tagging (Batch resourceLabels don't reach the instance on EC2 Batch). The
# NVMe queues MUST be included or r6idn hosts launch untagged (their RUNNING event won't match the rule).
extra_qs = [comp["nvme_ondemand_queue_arn"], comp["nvme_spot_queue_arn"]] if nvme_types else None
tagger = tagging.build(prefix, name_prefix, TAGS, comp["ondemand_queue_arn"], comp["spot_queue_arn"],
    extra_queue_arns=extra_qs)
pulumi.export("tagger_lambda", tagger["tagger_lambda"])

image_tag = cfg.get("imageTag") or "e2e"
image = stor["ecr_repo_url"].apply(lambda u: f"{u}:{image_tag}")
jobdef = compute.build_jobdef(prefix, name_prefix, TAGS, image, roles["job_role_arn"], roles["execution_role_arn"],
    stor["efs_id"], "/mnt/efs")
pulumi.export("job_definition", jobdef.name)

# gvcf-markers' resources (its bucket, repos, roles, compute environment, queue and job definitions) are in their own
# stack since 2026-11-11: gvcf-markers/infra, project varoco-markers, in the same S3 state backend. It reads these
# through a stack reference; keep them exported.
pulumi.export("instance_sg_id", net["instance_sg_id"])
pulumi.export("instance_profile_arn", roles["instance_profile_arn"])
pulumi.export("batch_service_role_arn", batch_service_role.arn)
pulumi.export("execution_role_arn", roles["execution_role_arn"])
pulumi.export("runner_role_name", runner["runner_role_name"])
