include { report_version } from './version.nf'

// Centralized discovery + distributed genotyping over a shared /vast scratch path.
// All three processes read/write ${shared} directly; channels carry only ordering tokens.

process DISCOVER {
    tag "discover:${params.run_name ?: params.chrom}"
    cpus params.cpus

    input:
    val shared

    output:
    val "${shared}/shard_manifest.json"

    script:
    """
    ${report_version(params.bin)}
    mkdir -p ${shared}
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${params.region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} --shards ${params.shards} --output-dir ${shared}
    """

    stub:
    """
    mkdir -p ${shared}
    echo '{"stub":true}' > ${shared}/shard_manifest.json
    """
}

process GENOTYPE_SHARD {
    tag "shard:${shard_id}"
    cpus params.cpus

    input:
    val shard_id
    val manifest
    val shared

    output:
    val shard_id

    script:
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''  // writes format_fields.shard_NNNN.parquet; ASSEMBLE (--assemble) splices these row-group-aligned, presence-based/all-or-none
    """
    ${report_version(params.bin)}
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${params.region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} \
        --shard-id ${shard_id} --manifest ${manifest} --output-dir ${shared} ${liftover_flag}
    """

    stub:
    def sidecar = params.liftover_fields.toString() == 'true' ? " ${shared}/format_fields.shard_${shard_id}.parquet" : ''
    """
    touch ${shared}/genotypes_columnar.shard_${shard_id}.parquet${sidecar}
    """
}

process ASSEMBLE {
    tag "assemble:${params.run_name ?: params.chrom}"

    input:
    val done_ids
    val manifest
    val shared
    val outdir

    // Nextflow rejects `output: path` pointing outside the task workdir (BLOCKER B3 — the check
    // fires even under -stub-run), so we cannot declare the ${shared} finals as path outputs.
    // Instead: assemble into ${shared}, mv the two finals into ${outdir} (same-FS rename on
    // VAST), and emit a val token. Preserves spec §7 (direct ${shared} I/O, channels carry
    // tokens only). No publishDir — the mv IS the publish.
    output:
    val "${outdir}/genotypes_columnar.parquet"

    script:
    // Cleanup runs at the end of --assemble (Sharded scope: removes coverage/, obs_buckets/, the
    // per-shard slices, an_sc slices, and shard_manifest.json), BEFORE the mv of the two kept finals.
    def cleanup_flag = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''  // .toString(): '--cleanup_intermediates false' on CLI arrives as the string 'false' (truthy in Groovy)
    // --assemble splices the per-shard format_fields.shard_NNNN.parquet sidecars into a single
    // format_fields.parquet automatically (presence-based; no flag needed here), and cleanup keeps
    // it as a deliverable — so we only need to move it with the other finals when liftover is on.
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? " ${shared}/format_fields.parquet" : ''
    """
    ${report_version(params.bin)}
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${params.region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} \
        --assemble --manifest ${manifest} --output-dir ${shared} ${cleanup_flag}
    mkdir -p ${outdir}
    # sample_map.parquet is written to \${shared} by DISCOVER and preserved through cleanup; move
    # it with the other two finals so the published store is complete for varoco-export.
    mv ${shared}/genotypes_columnar.parquet ${shared}/unified_sites.parquet ${shared}/sample_map.parquet${sidecar_mv} ${outdir}/
    """

    stub:
    def sidecar = params.liftover_fields.toString() == 'true' ? " ${outdir}/format_fields.parquet" : ''
    """
    mkdir -p ${outdir}
    touch ${outdir}/genotypes_columnar.parquet ${outdir}/unified_sites.parquet ${outdir}/sample_map.parquet${sidecar}
    """
}

workflow SHARDED_CENTRAL {
    take:
      shared        // value channel (absolute /vast scratch path)
      outdir        // value channel
    main:
      manifest  = DISCOVER( shared )
      shard_ids = Channel.of( 0 .. (params.shards.toInteger() - 1) )
      // DISCOVER is invoked with only value-channel inputs (shared), so its output `manifest` is
      // ALREADY a value channel — it broadcasts to all N shards by definition. Do NOT .first() it
      // (nf 26.x warns 'useless operator when applied to a value channel'); same for shared/outdir.
      // The shard fan-out is driven by the shard_ids QUEUE channel (N items).
      sentinels = GENOTYPE_SHARD( shard_ids, manifest, shared )
      ASSEMBLE( sentinels.collect(), manifest, shared, outdir )
    emit:
      ASSEMBLE.out          // single `val "${outdir}/genotypes_columnar.parquet"` token
}
