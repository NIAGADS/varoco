include { report_version } from './version.nf'

process RUN_SINGLE {
    tag "${params.run_name ?: params.chrom}"
    cpus params.cpus
    // No publishDir: like ASSEMBLE, the in-script `mv` IS the publish. publishDir mode:'move' runs
    // on a decoupled async publisher, so the output channel binds (task script done) BEFORE the
    // move lands the finals in ${outdir} — a downstream consumer (chained EXPORT) could then read
    // an incomplete store. An in-script mv + a `val` token emitted only after it eliminates that
    // race (the token is emitted synchronously after the move). Same-FS rename on VAST (no copy).

    input:
    val outdir

    output:
    val "${outdir}/genotypes_columnar.parquet"

    script:
    def cleanup_flag = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''  // .toString(): '--cleanup_intermediates false' on CLI arrives as the string 'false' (truthy in Groovy)
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''  // emits format_fields.parquet (AD/PL/SB); same .toString() CLI-string guard as cleanup_flag
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''  // publish the sidecar next to the store when it was produced
    """
    ${report_version(params.bin)}
    set -euo pipefail
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${params.region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} \
        --output-dir out ${cleanup_flag} ${liftover_flag}
    mkdir -p ${outdir}
    mv out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv} ${outdir}/
    """

    stub:
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''
    """
    mkdir -p out ${outdir}
    touch out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv}
    mv out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv} ${outdir}/
    """
}
