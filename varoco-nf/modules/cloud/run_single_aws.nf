include { report_version } from '../version.nf'

// AWS variant of RUN_SINGLE: gvcf-list + bed are STAGED path inputs (so they exist in the
// container), the binary is on PATH, heavy scratch stays node-local (--output-dir out), and
// the final store is mv'd to the EFS ${outdir}.
process RUN_SINGLE_AWS {
    tag "${params.run_name ?: params.chrom}"
    cpus params.cpus

    input:
    val outdir
    path gvcf_list
    path region_bed

    output:
    val "${outdir}/genotypes_columnar.parquet"

    script:
    def cleanup_flag  = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''
    def sidecar_mv    = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''
    def read_concurrency = params.ingest_read_concurrency ?: 4 * task.cpus
    """
    ${report_version(params.bin)}
    set -euo pipefail
    # Peak-scratch probe: single mode holds the WHOLE region's coverage/observations on this one node.
    # Log root-fs used-GB every 20s while the binary runs so the high-water mark can size the full-chrom
    # scratch (scratchGb). --cleanup-intermediates frees it near the end, so the peak is captured mid-run.
    ( while true; do echo "[scratch] \$(date -u +%FT%TZ) root_used_GB=\$(df -BG --output=used / | tail -1 | tr -dc 0-9)"; sleep 20; done ) >&2 &
    MONPID=\$!
    trap 'kill \$MONPID 2>/dev/null || true' EXIT
    ${params.bin} --gvcf-list ${gvcf_list} --bed ${region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} \
        --ingest-read-concurrency ${read_concurrency} \
        --output-dir out ${cleanup_flag} ${liftover_flag}
    kill \$MONPID 2>/dev/null || true
    mkdir -p ${outdir}
    rm -f ${outdir}/genotypes_columnar.parquet ${outdir}/unified_sites.parquet ${outdir}/sample_map.parquet ${outdir}/format_fields.parquet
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
