include { report_version } from './version.nf'

// Independent coordinate-region jobs: each runs the full self-contained pipeline on its
// sub-region, then COLLECT splices the per-region stores into one. Each region already emits
// exactly the sites it owns (varoco trims to the BED window at unification), so COLLECT is a
// pure row-group byte-copy — no ownership filter, no decode/re-encode pass.

process SPLIT_REGION {
    tag "split:${params.region_chunks}"
    executor 'local'
    cpus 1

    input:
    path region_bed

    output:
    path "region_*.bed"

    // See the AWS variant for why this replaced split_region.py: equal base pairs does not
    // balance shards, equal site counts does. `region_density` null => equal base pairs, which
    // is byte-identical to what split_region.py produced.
    script:
    def density_flag = params.region_density ? "--split-density ${params.region_density}" : ''
    """
    ${report_version(params.bin)}
    ${params.bin} --bed ${region_bed} --split-regions ${params.region_chunks} \
        --split-out-dir . ${density_flag}
    """

    stub:
    def density_flag = params.region_density ? "--split-density ${params.region_density}" : ''
    """
    ${params.bin} --bed ${region_bed} --split-regions ${params.region_chunks} \
        --split-out-dir . ${density_flag}
    """
}

process RUN_REGION {
    tag "region:${region_bed.baseName}"
    cpus params.cpus

    input:
    path region_bed

    output:
    tuple path(region_bed), path("out")

    script:
    // COLLECT reads only unified_sites/genotypes_columnar/format_fields, so reclaiming this
    // region's coverage/observations here is safe (Normal scope — each region is a full run).
    def cleanup_flag = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''  // .toString(): '--cleanup_intermediates false' on CLI arrives as the string 'false' (truthy in Groovy)
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''  // each region emits its own row-aligned format_fields.parquet; COLLECT splices it in lockstep
    def read_concurrency = params.ingest_read_concurrency ?: 4 * task.cpus
    """
    ${report_version(params.bin)}
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${task.cpus} \
        --ingest-read-concurrency ${read_concurrency} \
        --region-read-pad ${params.region_read_pad} \
        --output-dir out ${cleanup_flag} ${liftover_flag}
    """

    stub:
    def sidecar = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''
    """
    mkdir -p out
    touch out/genotypes_columnar.parquet out/unified_sites.parquet${sidecar}
    """
}

process COLLECT {
    tag "collect:${params.run_name ?: params.chrom}"
    // No publishDir: like ASSEMBLE/RUN_SINGLE, the in-script `mv` IS the publish. publishDir
    // mode:'move' runs on a decoupled async publisher, so the output channel would bind before the
    // finals actually land in ${outdir} — a chained EXPORT could then read an incomplete store.
    // In-script mv + a `val` token emitted only after it removes that race. Same-FS rename on VAST.

    input:
    val pairs            // list of [region_bed, out_dir] pairs (workflow passes pairs.toList())
    val outdir

    output:
    val "${outdir}/genotypes_columnar.parquet"

    script:
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' final/format_fields.parquet' : ''  // concat_regions emits it iff every region carried one (all-or-none, row-aligned)
    """
    ${report_version(params.bin)}
    set -euo pipefail
    mkdir -p windows final
    # pairs is a list of [region_bed, out_dir] pairs (toList preserves the nesting; collect()
    # would FLATTEN to [bed,out,bed,out,...] and corrupt the it[0]/it[1] indexing — BLOCKER B4).
    beds=( ${pairs.collect{ it[0] }.join(' ')} )
    outs=( ${pairs.collect{ it[1] }.join(' ')} )
    for idx in \${!beds[@]}; do
        read chrom lo hi < \${beds[\$idx]}
        # SYMLINK, not a filter pass. varoco now trims each region to the sites it owns at
        # unification (retain_owned_sites), so a region store IS its window's final content and
        # the splice can byte-copy it straight through. This replaced ownership_filter.py, which
        # decoded and re-encoded the whole matrix to delete the handful of boundary-spanning rows
        # varoco no longer emits (measured 80x slower than the splice, dropping 0 rows).
        #
        # Name the link by zero-padded genomic window start so the splice's sorted glob is in
        # GENOMIC order — RUN_REGION emits in task-completion order, so a bash positional idx
        # would scramble it (M2). Each region's output is already coordinate-sorted internally,
        # so genomic-window-ordered concat is globally sorted with no big-frame re-sort needed.
        key=\$(printf '%012d' "\$lo")
        ln -s "\$(readlink -f "\${outs[\$idx]}")" "windows/win_\$key"
    done
    # Row-group byte-copy splice (no decode/re-encode). Reuses the binary path sharded_central
    # --assemble uses. --gvcf-list/--bed are required by clap but unread here.
    ${params.bin} --gvcf-list ${params.gvcf_list} --bed ${params.region_bed} --splice-regions windows --output-dir final \
        --region-read-pad ${params.region_read_pad}
    # The splice only emits the genotype/site parquets; carry sample_map.parquet forward so the
    # published store is complete for varoco-export. Every RUN_REGION ran the same gvcf-list,
    # so the sample set/order is identical across regions (the same invariant the splice relies
    # on) — use the first region's copy.
    cp "\${outs[0]}/sample_map.parquet" final/sample_map.parquet
    mkdir -p ${outdir}
    mv final/genotypes_columnar.parquet final/unified_sites.parquet final/sample_map.parquet${sidecar_mv} ${outdir}/
    """

    stub:
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' final/format_fields.parquet' : ''
    """
    mkdir -p final ${outdir}
    touch final/genotypes_columnar.parquet final/unified_sites.parquet final/sample_map.parquet${sidecar_mv}
    mv final/genotypes_columnar.parquet final/unified_sites.parquet final/sample_map.parquet${sidecar_mv} ${outdir}/
    """
}

workflow SHARDED_REGION {
    take:
      outdir        // value channel
    main:
      beds  = SPLIT_REGION( Channel.fromPath(params.region_bed) ).flatten()
      pairs = RUN_REGION( beds )
      // toList() preserves [[bed,out],...]; collect() FLATTENS to [bed,out,bed,out,...] which
      // breaks COLLECT's it[0]/it[1] indexing (B4). outdir is a value channel — pass directly (m3).
      COLLECT( pairs.toList(), outdir )
    emit:
      COLLECT.out[0]        // COLLECT's sole output: a val token emitted after its in-script mv
}
