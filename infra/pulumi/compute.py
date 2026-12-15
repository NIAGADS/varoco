import base64
import json
import pulumi
import pulumi_aws as aws

# With an explicit physical name the AWS provider asks for delete-before-replace. For a compute
# environment that deletes it while its queue still points at it (Batch refuses: "found existing
# JobQueue relationship"), and for a launch template it deletes one a compute environment still boots
# from. Creating first lets the queue move to the new compute environment before the old one goes.
# A launch-template change does not replace a compute environment (it runs under the Batch
# service-linked role, so Batch updates it in place); a rename still does, and must change the name.
CREATE_BEFORE_DELETE = pulumi.ResourceOptions(delete_before_replace=False)

# The org's Inspector scans every host SSM's Default Host Management registers, Batch hosts included.
# The tag stops findings and charges; only with tags in instance metadata does the SSM plugin see it
# and skip running at all (Inspector user guide, "Excluding instances from Amazon Inspector scans").
INSPECTOR_EXCLUSION_TAG = {"InspectorEc2Exclusion": "batch"}
INSPECTOR_EXCLUSION_METADATA = aws.ec2.LaunchTemplateMetadataOptionsArgs(instance_metadata_tags="enabled")

USER_DATA = """MIME-Version: 1.0
Content-Type: multipart/mixed; boundary="==BOUNDARY=="

--==BOUNDARY==
Content-Type: text/x-shellscript; charset="us-ascii"

#!/bin/bash
# EFS is provided by the Batch job definition (native efsVolumeConfiguration); this preps
# node-local NVMe as the Docker data root and raises the mmap limit. No `set -e` (best-effort).
set -uo pipefail
echo "[varoco] user-data start $(date -u +%FT%TZ)"
# The per-sample coverage store mmaps ONE file per sample (SampleCoverageReader), so an 80k-sample
# region pre-warms ~63-81k live mappings. The stock AMI default vm.max_map_count=65530 is then
# exhausted and the first genotyper worker thread's sigaltstack mmap fails with ENOMEM ("failed to
# allocate an alternative stack"). vm.max_map_count is a per-process, host-global (non-namespaced)
# limit, so it MUST be raised on the host here — the container cannot override it.
sysctl -w vm.max_map_count=1048576 || echo "[varoco] WARN: could not raise vm.max_map_count"
nvme=$(lsblk -d -o NAME,MODEL | awk '/Instance Storage/ {{print "/dev/"$1}}')
if [ -n "$nvme" ]; then
  count=$(echo "$nvme" | wc -l)
  if [ "$count" -gt 1 ]; then
    mdadm --create --run /dev/md0 --level=0 --raid-devices=$count $nvme && dev=/dev/md0
  else
    dev=$nvme
  fi
  if [ -n "${{dev:-}}" ]; then
    mkfs.xfs -f "$dev"; systemctl stop docker || true; mkdir -p /var/lib/docker
    mount "$dev" /var/lib/docker; systemctl start docker || true
    # Restarting docker to remount it on the NVMe disrupts the ecs agent's boot-time start
    # (ecs.service Requires/After docker.service), leaving it inactive(dead) so the instance never
    # joins the ECS cluster and every Batch job sticks in RUNNABLE forever. Bring the agent up
    # explicitly AFTER docker is settled on the NVMe. Only reached on instance-store families
    # (r6idn/etc.); the 'optimal' non-store instances take the else branch and never restart docker,
    # so their agent is untouched. MUST be --no-block: ecs.service is ordered `After=cloud-final`,
    # and this user-data runs INSIDE cloud-final, so a blocking `systemctl start`/`enable --now`
    # deadlocks (cloud-final waits on us, we wait on ecs, ecs waits on cloud-final) — cloud-init
    # hangs in modules-final forever and the instance never joins. `--no-block restart` queues the
    # (re)start and returns immediately; systemd runs it once cloud-final completes and docker is up.
    systemctl --no-block restart ecs || echo "[varoco] WARN: could not queue ecs restart"
    echo "[varoco] NVMe $dev -> /var/lib/docker; ecs agent restart queued"
  fi
else
  echo "[varoco] no instance-store NVMe; Docker on root volume"
fi

--==BOUNDARY==--
"""

def build(prefix, name_prefix, tags, subnet_ids, instance_sg_id,
          batch_service_role_arn, instance_profile_arn, ondemand_types, spot_types, max_vcpus,
          root_gb=200, nvme_types=None, nvme_max_vcpus=None, nvme_root_gb=150, nvme_subnet_ids=None):
    """Two families of compute environments, each on its OWN launch template:

    - `optimal` (no instance store): container scratch (/var/lib/docker -> coverage/observations)
      lives on the gp3 ROOT, so it gets a large, throughput/IOPS-provisioned root (`root_gb`).
    - `nvme_types` ('d'/'idn' instance-store families, e.g. r6idn): the LT user-data RAIDs the
      node-local NVMe onto /var/lib/docker, so ALL scratch lands there and the root only holds the
      OS+image. Measured on a live 3 Mb/80k chunk: root used 38 GB (1% of 5 TB) vs 368-391 GB of NVMe
      scratch. So this family gets a SMALL root (`nvme_root_gb`, default 150) at DEFAULT gp3 perf
      (no throughput/IOPS premium — the root does no scratch I/O). Passing `nvme_types=None` (the
      default) reproduces the previous single-LT behavior exactly, so the optimal path is unchanged.
    """
    user_data = base64.b64encode(USER_DATA.format().encode()).decode()

    def launch_template(name, vol_gb, provisioned_perf):
        # `provisioned_perf` gates the throughput/IOPS premium: the scratch-on-root (optimal) LT needs
        # it (the 10 Mb probe sustained ~400 MB/s of coverage writes, well above gp3's 125 MB/s
        # default); the NVMe LT does not (root is idle, so default gp3 3000 IOPS/125 MB/s is fine).
        ebs = dict(volume_size=vol_gb, volume_type="gp3", delete_on_termination="true")
        if provisioned_perf:
            ebs.update(throughput=1000, iops=16000)
        return aws.ec2.LaunchTemplate(f"{prefix}-{name}",
            name=f"{name_prefix}-{name}",
            update_default_version=True,
            user_data=user_data,
            iam_instance_profile=aws.ec2.LaunchTemplateIamInstanceProfileArgs(arn=instance_profile_arn),
            block_device_mappings=[aws.ec2.LaunchTemplateBlockDeviceMappingArgs(
                device_name="/dev/xvda",
                ebs=aws.ec2.LaunchTemplateBlockDeviceMappingEbsArgs(**ebs))],
            tag_specifications=[
                aws.ec2.LaunchTemplateTagSpecificationArgs(resource_type="instance",
                    tags={**tags, "Name": f"{name_prefix}-batch", **INSPECTOR_EXCLUSION_TAG}),
                aws.ec2.LaunchTemplateTagSpecificationArgs(resource_type="volume", tags=tags),
            ],
            metadata_options=INSPECTOR_EXCLUSION_METADATA,
            tags=tags,
            opts=CREATE_BEFORE_DELETE)

    lt_scratch = launch_template("lt", root_gb, provisioned_perf=True)
    lt_nvme = launch_template("lt-nvme", nvme_root_gb, provisioned_perf=False) if nvme_types else None

    def ce(name, lt, instance_types, alloc, use_spot, maxv, subnets):
        return aws.batch.ComputeEnvironment(f"{prefix}-{name}",
            name=f"{name_prefix}-{name}",
            type="MANAGED",
            service_role=batch_service_role_arn,
            compute_resources=aws.batch.ComputeEnvironmentComputeResourcesArgs(
                type="SPOT" if use_spot else "EC2",
                allocation_strategy=alloc,
                max_vcpus=maxv, min_vcpus=0, desired_vcpus=0,
                instance_types=instance_types,
                instance_role=instance_profile_arn,
                subnets=subnets,
                security_group_ids=[instance_sg_id],
                # Pin the EXPLICIT version number, not "$Latest". Batch snapshots the source LT
                # into its own managed copy (Batch-lt-*) ONCE, when the compute environment is
                # created/updated, and instances boot from that copy — it does NOT track "$Latest".
                # Referencing the version number makes every LT change flow through to the CE
                # (Pulumi updates it -> Batch re-snapshots), so root-volume / user-data / sysctl
                # edits actually reach the instances. (Without this, v2/v3 LT edits were silently
                # stranded on a v1 snapshot: 30 GB root + default vm.max_map_count.)
                launch_template=aws.batch.ComputeEnvironmentComputeResourcesLaunchTemplateArgs(
                    launch_template_id=lt.id,
                    version=lt.latest_version.apply(lambda v: str(v))),
                **({"bid_percentage": 100} if use_spot else {}),
            ),
            # Batch's own default, which it records on a compute environment after its first
            # infrastructure update; left undeclared, every later preview shows a diff removing it.
            update_policy=aws.batch.ComputeEnvironmentUpdatePolicyArgs(
                terminate_jobs_on_update=False, job_execution_timeout_minutes=30),
            tags=tags,
            opts=CREATE_BEFORE_DELETE)

    def queue(name, ce_res):
        return aws.batch.JobQueue(f"{prefix}-q-{name}", state="ENABLED", priority=1,
            name=f"{name_prefix}-{name}",
            compute_environment_orders=[aws.batch.JobQueueComputeEnvironmentOrderArgs(order=1, compute_environment=ce_res.arn)],
            tags=tags)

    ce_od = ce("ce-ondemand", lt_scratch, ondemand_types, "BEST_FIT_PROGRESSIVE", False, max_vcpus, subnet_ids)
    ce_sp = ce("ce-spot", lt_scratch, spot_types, "SPOT_PRICE_CAPACITY_OPTIMIZED", True, max_vcpus, subnet_ids)
    q_od = queue("ondemand", ce_od)
    q_sp = queue("spot", ce_sp)
    out = {"ondemand_queue": q_od.name, "spot_queue": q_sp.name,
           "ondemand_queue_arn": q_od.arn, "spot_queue_arn": q_sp.arn}

    # Instance-store (NVMe) family for the scratch-heavy RUN_REGION genotyping — small root, node-local
    # NVMe scratch, high network. Separate CEs/queues so RUN_REGION can target them (nf --region_queue)
    # while COLLECT/SPLIT/PUBLISH stay on the optimal queues. Its RUNNING events must be added to the
    # per-run cost tagger's EventBridge rule (tagging.py) or these hosts launch untagged.
    if nvme_types:
        nvme_maxv = nvme_max_vcpus or max_vcpus
        nvme_subnets = nvme_subnet_ids or subnet_ids
        ce_nv_od = ce("ce-nvme-ondemand", lt_nvme, nvme_types, "BEST_FIT_PROGRESSIVE", False, nvme_maxv, nvme_subnets)
        ce_nv_sp = ce("ce-nvme-spot", lt_nvme, nvme_types, "SPOT_PRICE_CAPACITY_OPTIMIZED", True, nvme_maxv, nvme_subnets)
        q_nv_od = queue("nvme-ondemand", ce_nv_od)
        q_nv_sp = queue("nvme-spot", ce_nv_sp)
        out.update(nvme_ondemand_queue=q_nv_od.name, nvme_spot_queue=q_nv_sp.name,
                   nvme_ondemand_queue_arn=q_nv_od.arn, nvme_spot_queue_arn=q_nv_sp.arn)
    return out

def build_jobdef(prefix, name_prefix, tags, image, job_role_arn, execution_role_arn, efs_id, efs_mount):
    props = pulumi.Output.all(image, job_role_arn, execution_role_arn, efs_id).apply(lambda a: json.dumps({
        "image": a[0], "jobRoleArn": a[1], "executionRoleArn": a[2],
        "resourceRequirements": [{"type": "VCPU", "value": "1"}, {"type": "MEMORY", "value": "2048"}],
        "volumes": [{"name": "efs", "efsVolumeConfiguration": {
            "fileSystemId": a[3], "transitEncryption": "ENABLED", "rootDirectory": "/",
            "authorizationConfig": {"iam": "ENABLED"}}}],
        "mountPoints": [{"sourceVolume": "efs", "containerPath": efs_mount, "readOnly": False}],
    }))
    jd = aws.batch.JobDefinition(f"{prefix}-jobdef", name=f"{name_prefix}-jobdef", type="container",
        platform_capabilities=["EC2"], container_properties=props, tags=tags)
    return jd
