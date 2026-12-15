"""Per-run EC2 instance tagging for cost allocation.

AWS Batch resourceLabels tag the JOB (and the ECS task), but on EC2-backed Batch they do NOT
propagate to the underlying instance — instance tags come only from the (static) launch template.
So per-run cost (the bulk of it, EC2) can't be split by the `PROJECT` resourceLabel out of the box.

This wires an EventBridge rule on Batch "Job State Change -> RUNNING" (scoped to our queues) to a
Lambda that reads the job's PROJECT tag and applies it to the instance the job landed on, plus its
attached EBS volumes. Runs are sequential (min_vcpus=0), so every instance in a run's window carries
that run's PROJECT -> Cost Explorer can split EC2/EBS spend per run once PROJECT is activated as a
cost-allocation tag.
"""
import json
import pulumi
import pulumi_aws as aws

LAMBDA_CODE = """
import boto3

batch = boto3.client('batch')
ecs = boto3.client('ecs')
ec2 = boto3.client('ec2')


def handler(event, context):
    detail = event.get('detail', {})
    if detail.get('status') != 'RUNNING':
        return
    job_id = detail.get('jobId')
    if not job_id:
        return
    jobs = batch.describe_jobs(jobs=[job_id]).get('jobs', [])
    if not jobs:
        return
    job = jobs[0]
    tags = job.get('tags') or {}
    project = tags.get('PROJECT')
    # Only touch our pipeline's jobs, never other Batch workloads sharing the account. varaccam-nf is
    # the label before the 2026-09-21 rename; checkouts from that day still send it and run fine.
    if not project or tags.get('pipeline') not in ('varoco-nf', 'varaccam-nf'):
        return
    ci_arn = (job.get('container') or {}).get('containerInstanceArn')
    if not ci_arn:
        return
    # container-instance ARN: arn:...:container-instance/<cluster>/<id>
    resource = ci_arn.split(':')[-1].split('/')
    cluster = resource[1] if len(resource) >= 3 else 'default'
    cis = ecs.describe_container_instances(
        cluster=cluster, containerInstances=[ci_arn]).get('containerInstances', [])
    if not cis:
        return
    instance_id = cis[0]['ec2InstanceId']
    resources = [instance_id]
    vols = ec2.describe_volumes(
        Filters=[{'Name': 'attachment.instance-id', 'Values': [instance_id]}]).get('Volumes', [])
    resources += [v['VolumeId'] for v in vols]
    ec2.create_tags(Resources=resources, Tags=[{'Key': 'PROJECT', 'Value': project}])
    print(f"tagged {resources} PROJECT={project} (job {job_id})")
"""


def build(prefix, name_prefix, tags, ondemand_queue_arn, spot_queue_arn, extra_queue_arns=None):
    role = aws.iam.Role(f"{prefix}-tagger-role",
        name=f"{name_prefix}-tagger-role",
        assume_role_policy=json.dumps({
            "Version": "2012-10-17",
            "Statement": [{"Effect": "Allow", "Principal": {"Service": "lambda.amazonaws.com"},
                           "Action": "sts:AssumeRole"}],
        }),
        tags=tags)

    aws.iam.RolePolicy(f"{prefix}-tagger-policy",
        name=f"{name_prefix}-tagger-policy",
        role=role.id,
        policy=json.dumps({
            "Version": "2012-10-17",
            "Statement": [
                {"Effect": "Allow", "Action": ["logs:CreateLogGroup", "logs:CreateLogStream",
                                               "logs:PutLogEvents"], "Resource": "arn:aws:logs:*:*:*"},
                {"Effect": "Allow", "Action": ["batch:DescribeJobs", "ecs:DescribeContainerInstances",
                                               "ec2:DescribeVolumes"], "Resource": "*"},
                # CreateTags is not resource-scopable in a useful way for just-launched instances;
                # the Lambda only ever tags instances it resolved from our own pipeline's jobs.
                {"Effect": "Allow", "Action": "ec2:CreateTags", "Resource": "*"},
            ],
        }))

    fn = aws.lambda_.Function(f"{prefix}-tagger",
        name=f"{name_prefix}-tagger",
        runtime="python3.12",
        handler="index.handler",
        role=role.arn,
        timeout=30,
        code=pulumi.AssetArchive({"index.py": pulumi.StringAsset(LAMBDA_CODE)}),
        tags=tags)

    # Every queue whose RUNNING events should tag their instance. A queue omitted here launches hosts
    # with NO PROJECT tag (its RUNNING event never matches the rule) — this is exactly why the NVMe
    # queues must be passed in `extra_queue_arns`, or r6idn hosts show up untagged in Cost Explorer.
    queue_arns = [ondemand_queue_arn, spot_queue_arn] + list(extra_queue_arns or [])
    rule = aws.cloudwatch.EventRule(f"{prefix}-tagger-rule",
        name=f"{name_prefix}-tagger-rule",
        description="Batch job RUNNING (varoco queues) -> tag the instance with PROJECT",
        event_pattern=pulumi.Output.all(*queue_arns).apply(lambda qs: json.dumps({
            "source": ["aws.batch"],
            "detail-type": ["Batch Job State Change"],
            "detail": {"status": ["RUNNING"], "jobQueue": list(qs)},
        })),
        tags=tags)

    aws.cloudwatch.EventTarget(f"{prefix}-tagger-target", rule=rule.name, arn=fn.arn)

    aws.lambda_.Permission(f"{prefix}-tagger-perm",
        action="lambda:InvokeFunction", function=fn.name,
        principal="events.amazonaws.com", source_arn=rule.arn)

    return {"tagger_lambda": fn.name}
