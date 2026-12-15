import pulumi
import pulumi_aws as aws

def build(prefix: str, name_prefix: str, tags: dict, subnet_ids, efs_sg_id, account_id: str):
    efs = aws.efs.FileSystem(f"{prefix}-efs",
        throughput_mode="elastic", encrypted=True,
        tags={**tags, "Name": f"{name_prefix}-efs"})
    for i, sid in enumerate(subnet_ids):
        aws.efs.MountTarget(f"{prefix}-efs-mt-{i}",
            file_system_id=efs.id, subnet_id=sid, security_groups=[efs_sg_id])
    # Buckets: account-suffixed for global uniqueness.
    work = aws.s3.BucketV2(f"{prefix}-nf-work", bucket=f"{name_prefix}-nf-work-{account_id}",
        force_destroy=True, tags=tags)
    # Abandoned multipart uploads are invisible but billed; region stores of a run never collected expire.
    aws.s3.BucketLifecycleConfiguration(f"{prefix}-nf-work-lifecycle", bucket=work.id, rules=[
        aws.s3.BucketLifecycleConfigurationRuleArgs(
            id="abort-incomplete-uploads", status="Enabled",
            filter=aws.s3.BucketLifecycleConfigurationRuleFilterArgs(prefix=""),
            abort_incomplete_multipart_upload=aws.s3.BucketLifecycleConfigurationRuleAbortIncompleteMultipartUploadArgs(
                days_after_initiation=1)),
        aws.s3.BucketLifecycleConfigurationRuleArgs(
            id="expire-region-stores", status="Enabled",
            filter=aws.s3.BucketLifecycleConfigurationRuleFilterArgs(prefix="region-stores/"),
            expiration=aws.s3.BucketLifecycleConfigurationRuleExpirationArgs(days=30)),
    ])
    out = aws.s3.BucketV2(f"{prefix}-output", bucket=f"{name_prefix}-output-{account_id}",
        force_destroy=True, tags=tags)
    # S3 COLLECT writes multipart uploads here; a killed one is invisible but billed.
    aws.s3.BucketLifecycleConfiguration(f"{prefix}-output-lifecycle", bucket=out.id, rules=[
        aws.s3.BucketLifecycleConfigurationRuleArgs(
            id="abort-incomplete-uploads", status="Enabled",
            filter=aws.s3.BucketLifecycleConfigurationRuleFilterArgs(prefix=""),
            abort_incomplete_multipart_upload=aws.s3.BucketLifecycleConfigurationRuleAbortIncompleteMultipartUploadArgs(
                days_after_initiation=1)),
    ])
    ecr = aws.ecr.Repository(f"{prefix}-ecr", name=name_prefix,
        image_tag_mutability="MUTABLE", force_delete=True, tags=tags)
    return {"efs_id": efs.id, "efs": efs,
            "work_bucket": work.bucket, "output_bucket": out.bucket,
            "ecr_repo_url": ecr.repository_url}
