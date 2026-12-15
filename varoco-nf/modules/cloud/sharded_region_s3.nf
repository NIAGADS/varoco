include { report_version } from '../version.nf'
include { SPLIT_REGION_AWS } from './sharded_region_aws.nf'

// store_backend s3: region stores live in S3 and COLLECT_S3 splices them server-side straight into
// the published location, so no store byte crosses EFS or the COLLECT host.

process RUN_REGION_S3 {
    tag "region:${region_bed.baseName}"
    cpus params.cpus

    input:
    path region_bed
    path gvcf_list
    val region_prefix

    output:
    env 'REGION_URI'

    script:
    def cleanup_flag  = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''
    def sidecar       = params.liftover_fields.toString() == 'true' ? ' format_fields.parquet' : ''
    def region_threads = params.region_threads ?: task.cpus
    def read_concurrency = params.ingest_read_concurrency ?: 4 * (region_threads as Integer)
    """
    ${report_version(params.bin)}
    set -euo pipefail
    ${params.bin} --gvcf-list ${gvcf_list} --bed ${region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${region_threads} \
        --ingest-read-concurrency ${read_concurrency} \
        --region-read-pad ${params.region_read_pad} \
        --output-dir out ${cleanup_flag} ${liftover_flag}
    read -r chrom lo hi < ${region_bed}
    REGION_URI="${region_prefix}/win_\$(printf '%012d' "\$lo")"
    # RUN_REGION's errorStrategy ends the run on exit 1-127, which is what aws exits with on a transient error.
    export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
    aws s3 rm --recursive --only-show-errors "\$REGION_URI/"
    cp ${region_bed} out/region.bed
    for f in region.bed genotypes_columnar.parquet unified_sites.parquet sample_map.parquet${sidecar}; do
        aws s3 cp --only-show-errors "out/\$f" "\$REGION_URI/\$f"
    done
    """

    stub:
    """
    read -r chrom lo hi < ${region_bed}
    REGION_URI="${region_prefix}/win_\$(printf '%012d' "\$lo")"
    """
}

process COLLECT_S3 {
    tag "collect:${params.run_name ?: params.chrom}"
    // Copies happen inside S3; the host only issues requests.
    cpus 2

    input:
    val region_uris
    val output_prefix
    path gvcf_list       // staged only to satisfy the binary's required --gvcf-list/--bed
    path region_bed

    output:
    val output_prefix

    script:
    def reap = params.cleanup_intermediates.toString() == 'true'
    """
    ${report_version(params.bin)}
    set -euo pipefail
    printf '%s\\n' ${region_uris.join(' ')} > regions.txt
    echo "[collect] S3 splice start \$(date -u +%FT%TZ) (${region_uris.size()} regions)" >&2
    ${params.bin} --gvcf-list ${gvcf_list} --bed ${region_bed} --splice-regions-s3 regions.txt \
        --output-s3 "${output_prefix}" --region-read-pad ${params.region_read_pad}
    echo "[collect] S3 splice done \$(date -u +%FT%TZ)" >&2
${reap ? """
    # Reached only after varoco verified the published store; the case guard keeps a malformed URI from reaching rm.
    export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
    reaped=0
    failed=()
    while read -r uri; do
        case "\$uri" in
            s3://*/region-stores/*/win_*)
                if aws s3 rm --recursive --only-show-errors "\$uri/"; then reaped=\$((reaped + 1)); else failed+=("\$uri"); fi ;;
            *) echo "[collect] refusing to reap unexpected path: \$uri" >&2; exit 1 ;;
        esac
    done < regions.txt
    echo "[collect] reaped \$reaped region store(s) \$(date -u +%FT%TZ)" >&2
    if [ "\${#failed[@]}" -gt 0 ]; then
        {
            echo "[collect] the store IS published at ${output_prefix}, but \${#failed[@]} region store(s) were NOT deleted:"
            printf '[collect]   %s\\n' "\${failed[@]}"
            echo "[collect] delete them by hand. Do not re-run COLLECT_S3 for this run: its regions are partly gone."
        } >&2
        exit 1
    fi
""" : ''}
    """

    stub:
    """
    printf '%s\\n' ${region_uris.join(' ')} > regions.txt
    """
}

workflow SHARDED_REGION_S3 {
    take:
      output_prefix
      region_prefix
      gvcf_list
      region_bed
    main:
      beds = SPLIT_REGION_AWS( region_bed ).flatten()
      region_uris = RUN_REGION_S3( beds, gvcf_list, region_prefix )
      COLLECT_S3( region_uris.collect(), output_prefix, gvcf_list, region_bed )
    emit:
      COLLECT_S3.out
}
