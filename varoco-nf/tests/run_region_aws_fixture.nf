// Fixture for check_aws_region_retry.sh: runs the REAL RUN_REGION_AWS process (and so the aws
// profile's real memory/errorStrategy closures) on one region, against a fake --bin.
include { RUN_REGION_AWS } from '../modules/cloud/sharded_region_aws.nf'

workflow {
    RUN_REGION_AWS(file(params.fixture_bed), file(params.fixture_gvcf_list))
}
