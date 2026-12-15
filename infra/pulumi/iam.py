import json
import pulumi
import pulumi_aws as aws

def _assume(service: str) -> str:
    return json.dumps({"Version": "2012-10-17", "Statement": [{
        "Effect": "Allow", "Principal": {"Service": service}, "Action": "sts:AssumeRole"}]})

def _bucket_arns(buckets):
    return [x for b in buckets for x in (f"arn:aws:s3:::{b}", f"arn:aws:s3:::{b}/*")]

def build(prefix: str, tags: dict, work_bucket, output_bucket, input_buckets: list):
    # ECS instance role + profile
    inst_role = aws.iam.Role(f"{prefix}-instance", assume_role_policy=_assume("ec2.amazonaws.com"), tags=tags)
    aws.iam.RolePolicyAttachment(f"{prefix}-instance-ecs", role=inst_role.name,
        policy_arn="arn:aws:iam::aws:policy/service-role/AmazonEC2ContainerServiceforEC2Role")
    inst_profile = aws.iam.InstanceProfile(f"{prefix}-instance-profile", role=inst_role.name, tags=tags)

    # Execution role (ECR pull + logs)
    exec_role = aws.iam.Role(f"{prefix}-execution", assume_role_policy=_assume("ecs-tasks.amazonaws.com"), tags=tags)
    aws.iam.RolePolicyAttachment(f"{prefix}-execution-attach", role=exec_role.name,
        policy_arn="arn:aws:iam::aws:policy/service-role/AmazonECSTaskExecutionRolePolicy")

    # Job (task) role: read the input gVCF buckets, RW work + output buckets, EFS client
    input_arns = _bucket_arns(input_buckets)
    job_role = aws.iam.Role(f"{prefix}-job", assume_role_policy=_assume("ecs-tasks.amazonaws.com"), tags=tags)
    job_policy_doc = pulumi.Output.all(work_bucket, output_bucket).apply(lambda b: json.dumps({
        "Version": "2012-10-17", "Statement": [
            {"Effect": "Allow", "Action": ["s3:GetObject", "s3:ListBucket"],
             "Resource": input_arns},
            # ListBucketMultipartUploads: varoco-export --join-shards aborts a killed join's open upload.
            {"Effect": "Allow", "Action": ["s3:GetObject", "s3:PutObject", "s3:DeleteObject", "s3:ListBucket",
                                           "s3:ListBucketMultipartUploads",
                                           "s3:AbortMultipartUpload", "s3:ListMultipartUploadParts"],
             "Resource": [f"arn:aws:s3:::{b[0]}", f"arn:aws:s3:::{b[0]}/*",
                          f"arn:aws:s3:::{b[1]}", f"arn:aws:s3:::{b[1]}/*"]},
            {"Effect": "Allow", "Action": ["elasticfilesystem:ClientMount",
                "elasticfilesystem:ClientWrite", "elasticfilesystem:ClientRootAccess"],
             "Resource": "*"},
        ]}))
    aws.iam.RolePolicy(f"{prefix}-job-policy", role=job_role.id, policy=job_policy_doc)

    return {"instance_profile_arn": inst_profile.arn,
            "job_role_arn": job_role.arn, "execution_role_arn": exec_role.arn}

def build_runner(prefix, tags, account_id, work_bucket, output_bucket, input_buckets,
                 job_role_arn, execution_role_arn, ecr_repo_arn):
    runner = aws.iam.Role(f"{prefix}-runner",
        assume_role_policy=json.dumps({"Version": "2012-10-17", "Statement": [{
            "Effect": "Allow", "Principal": {"AWS": f"arn:aws:iam::{account_id}:root"},
            "Action": "sts:AssumeRole"}]}), tags=tags)
    doc = pulumi.Output.all(work_bucket, output_bucket, job_role_arn, execution_role_arn, ecr_repo_arn).apply(
        lambda a: json.dumps({"Version": "2012-10-17", "Statement": [
            {"Sid": "Batch", "Effect": "Allow", "Action": [
                "batch:SubmitJob", "batch:DescribeJobs", "batch:ListJobs", "batch:TerminateJob",
                "batch:RegisterJobDefinition", "batch:DeregisterJobDefinition",
                "batch:DescribeJobDefinitions", "batch:DescribeJobQueues",
                "batch:DescribeComputeEnvironments", "batch:TagResource"], "Resource": "*"},
            {"Sid": "S3Work", "Effect": "Allow",
             "Action": ["s3:GetObject", "s3:PutObject", "s3:DeleteObject", "s3:ListBucket"],
             "Resource": [f"arn:aws:s3:::{a[0]}", f"arn:aws:s3:::{a[0]}/*",
                          f"arn:aws:s3:::{a[1]}", f"arn:aws:s3:::{a[1]}/*"]},
            {"Sid": "S3Inputs", "Effect": "Allow", "Action": ["s3:GetObject", "s3:ListBucket"],
             "Resource": _bucket_arns(input_buckets)},
            {"Sid": "PassRole", "Effect": "Allow", "Action": "iam:PassRole",
             "Resource": [a[2], a[3]]},
            {"Sid": "EcrAuth", "Effect": "Allow", "Action": "ecr:GetAuthorizationToken", "Resource": "*"},
            {"Sid": "EcrPush", "Effect": "Allow", "Action": [
                "ecr:BatchCheckLayerAvailability", "ecr:InitiateLayerUpload", "ecr:UploadLayerPart",
                "ecr:CompleteLayerUpload", "ecr:PutImage", "ecr:BatchGetImage"], "Resource": a[4]},
            {"Sid": "Logs", "Effect": "Allow",
             "Action": ["logs:GetLogEvents", "logs:FilterLogEvents", "logs:DescribeLogStreams"],
             "Resource": "*"},
        ]}))
    aws.iam.RolePolicy(f"{prefix}-runner-policy", role=runner.id, policy=doc)
    return {"runner_role_arn": runner.arn, "runner_role_name": runner.name}
