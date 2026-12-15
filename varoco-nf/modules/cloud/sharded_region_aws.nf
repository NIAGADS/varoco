include { report_version } from '../version.nf'

// AWS variant of SHARDED_REGION. Each region runs self-contained (heavy scratch node-local),
// writes its final store to a per-region EFS dir, and hands off VAL tokens (not path("out"),
// which an S3 workDir would round-trip). COLLECT_AWS reads those EFS dirs directly. bin/*.py
// are invoked by bare name (Nextflow bin/ PATH) via ${params.py}.

process SPLIT_REGION_AWS {
    tag "split:${params.region_chunks}"
    // NOT `executor 'local'`: under -profile aws the workDir is S3, and the local executor requires
    // a POSIX workDir ("Local executor requires the use of POSIX compatible file system"). Inherit
    // the profile executor instead — awsbatch on `aws`, local under `local_aws_sim` (local workDir).
    cpus 1

    input:
    path region_bed

    output:
    path "region_*.bed"

    // `varoco --split-regions` replaces split_region.py. Same output contract
    // (region_NNNN.bed + one tab-separated line per region on stdout); the difference is where
    // the cuts fall. With `region_density` set it cuts on equal SITE COUNTS read from a prior
    // unified_sites.parquet; without it, on equal base pairs exactly as split_region.py did.
    // Equal base pairs is badly unbalanced at scale — on the full chr21/80k run it gave a 2.98x
    // spread in sites per region at 180 shards, and site count predicts a region's peak RSS at
    // r=0.78, so the widest region drove both the container size and the wall-clock tail.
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

process RUN_REGION_AWS {
    tag "region:${region_bed.baseName}"
    cpus params.cpus

    input:
    path region_bed
    path gvcf_list

    output:
    val "${params.storage_base}/${params.run_name ?: params.chrom}/regions/${region_bed.baseName}"

    script:
    def cleanup_flag  = params.cleanup_intermediates.toString() == 'true' ? '--cleanup-intermediates' : ''
    def liftover_flag = params.liftover_fields.toString() == 'true' ? '--liftover-fields' : ''
    def sidecar_mv    = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''
    def region_dir    = "${params.storage_base}/${params.run_name ?: params.chrom}/regions/${region_bed.baseName}"
    // varoco's internal thread pool, DECOUPLED from the Batch vCPU request (task.cpus). Defaults
    // to task.cpus (no change). Override to size threads independently of the instance — e.g. to
    // isolate the thread-count effect on a fixed instance size (a bigger cpu request pins a bigger,
    // higher-network instance), since ingest was found to track instance network tier, not cores.
    def region_threads = params.region_threads ?: task.cpus
    def read_concurrency = params.ingest_read_concurrency ?: 4 * (region_threads as Integer)  // a CLI --region_threads arrives as a String
    """
    ${report_version(params.bin)}
    set -euo pipefail
    ${params.bin} --gvcf-list ${gvcf_list} --bed ${region_bed} \
        --required-dp ${params.required_dp} --genotyper streaming \
        --mem-gbytes ${params.mem_gbytes} --threads ${region_threads} \
        --ingest-read-concurrency ${read_concurrency} \
        --region-read-pad ${params.region_read_pad} \
        --output-dir out ${cleanup_flag} ${liftover_flag}
    rm -rf ${region_dir}
    mkdir -p ${region_dir}
    cp ${region_bed} ${region_dir}/region.bed
    mv out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv} ${region_dir}/
    """

    stub:
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' out/format_fields.parquet' : ''
    def region_dir = "${params.storage_base}/${params.run_name ?: params.chrom}/regions/${region_bed.baseName}"
    """
    mkdir -p out
    rm -rf ${region_dir}
    mkdir -p ${region_dir}
    touch out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv}
    cp ${region_bed} ${region_dir}/region.bed
    mv out/genotypes_columnar.parquet out/unified_sites.parquet out/sample_map.parquet${sidecar_mv} ${region_dir}/
    """
}

process COLLECT_AWS {
    tag "collect:${params.run_name ?: params.chrom}"
    // COLLECT is now a row-group byte-copy splice: I/O-bound, single-stream, no decode. The old
    // cpus = min(region_chunks, 16) sized a fan-out of per-region ownership filters that no longer
    // exists (varoco trims each region to its owned sites at unification), so this needs only
    // enough to overlap the copy with the trailing mv/reap.
    cpus 2

    input:
    val region_dirs      // list of per-region EFS dirs
    val outdir
    path gvcf_list       // staged only to satisfy the binary's required --gvcf-list/--bed; the
    path region_bed      // splice reads neither (pure parquet row-group copy)

    output:
    val "${outdir}/genotypes_columnar.parquet"

    script:
    // Files that must exist non-empty in ${outdir} before the per-region stores may be reaped.
    def final_files = 'genotypes_columnar.parquet unified_sites.parquet sample_map.parquet' +
                      (params.liftover_fields.toString() == 'true' ? ' format_fields.parquet' : '')
    def reap = params.cleanup_intermediates.toString() == 'true'
    // The splice output is the WHOLE chromosome store, so it is staged on the store FS, never in
    // the task's node-local scratch: there, 82k chrX (~3.5 TB) hit ENOSPC on a 1.9 TB NVMe, and
    // chr1-7 may outgrow even a 5 TB root. On the same FS as ${outdir}, the hand-off is a rename;
    // the cross-FS copy it replaces took longer than the splice itself (chr19 at 82k: ~3h vs 2h13m).
    // A sibling rather than a subdir, so PUBLISH (a recursive copy of ${outdir}) never sees a
    // partial splice.
    def staging = "${outdir}.splicing"
    """
    ${report_version(params.bin)}
    set -euo pipefail
    mkdir -p windows
    dirs=( ${region_dirs.join(' ')} )
    # A previous attempt that died mid-splice leaves a partial store here.
    rm -rf "${staging}"
    mkdir -p "${staging}"

    # SYMLINK each region store under its zero-padded genomic window start, so the splice's sorted
    # glob is in genomic order (regions complete out of order, so a positional index would
    # scramble it). No copy and no filter pass: varoco trims each region to the sites it owns at
    # unification (retain_owned_sites), so a region store IS its window's final content.
    #
    # This replaced a fan-out of ownership_filter.py, which decoded and re-encoded the whole matrix
    # per region to delete the handful of boundary-spanning rows varoco no longer emits. On
    # chr21ic512 that pass was essentially all of COLLECT's 21m22s; measured 80x slower than the
    # splice on a real region store, while dropping 0 rows.
    echo "[collect] link+splice start \$(date -u +%FT%TZ) (${region_dirs.size()} regions)" >&2
    for d in "\${dirs[@]}"; do
        read chrom lo hi < "\$d/region.bed"
        key=\$(printf '%012d' "\$lo")
        ln -s "\$d" "windows/win_\$key"
    done

    # Row-group byte-copy splice (no decode/re-encode). Reuses the binary path sharded_central
    # --assemble uses. --gvcf-list/--bed are required by clap but unread here.
    ${params.bin} --gvcf-list ${gvcf_list} --bed ${region_bed} --splice-regions windows \
        --output-dir "${staging}" --region-read-pad ${params.region_read_pad}
    echo "[collect] splice done \$(date -u +%FT%TZ)" >&2
    cp "\${dirs[0]}/sample_map.parquet" "${staging}/sample_map.parquet"
    mkdir -p ${outdir}
    rm -f ${outdir}/genotypes_columnar.parquet ${outdir}/unified_sites.parquet ${outdir}/sample_map.parquet ${outdir}/format_fields.parquet
    for f in ${final_files}; do mv "${staging}/\$f" ${outdir}/; done
    rm -rf "${staging}"
${reap ? """
    # Reap the per-region stores. Unlike the on-prem COLLECT — whose region outputs are
    # Nextflow-managed workDir paths that `nextflow clean` owns — RUN_REGION_AWS mkdir's these on
    # EFS itself and emits a bare val path, so NOTHING else ever removes them. At full-genome
    # scale they are a second complete copy of the store sitting on EFS (~13x S3 per GB).
    #
    # Ordering is a correctness requirement, not tidiness: each region dir holds the ONLY copy of
    # that chunk's genotyping output, so this runs LAST and only once every final artifact is
    # verified present and non-empty in ${outdir}. A premature or partial reap costs a full re-run.
    # The */regions/* case guard keeps a malformed path from ever reaching rm -rf.
    #
    # NOTE: this makes a later `-resume` that re-executes COLLECT impossible (its inputs are gone).
    # Pass --cleanup_intermediates false to keep the region stores.
    for f in ${final_files}; do
        if [ ! -s "${outdir}/\$f" ]; then
            echo "[collect] final \$f missing or empty in ${outdir} — NOT reaping regions" >&2
            exit 1
        fi
    done
    reaped=0
    for d in "\${dirs[@]}"; do
        case "\$d" in
            */regions/*) rm -rf "\$d" && reaped=\$((reaped + 1)) ;;
            *) echo "[collect] refusing to reap unexpected path: \$d" >&2; exit 1 ;;
        esac
    done
    echo "[collect] reaped \$reaped region store(s) \$(date -u +%FT%TZ)" >&2
""" : ''}
    """

    stub:
    def sidecar_mv = params.liftover_fields.toString() == 'true' ? ' final/format_fields.parquet' : ''
    """
    mkdir -p final ${outdir}
    touch final/genotypes_columnar.parquet final/unified_sites.parquet final/sample_map.parquet${sidecar_mv}
    mv final/genotypes_columnar.parquet final/unified_sites.parquet final/sample_map.parquet${sidecar_mv} ${outdir}/
    """
}

workflow SHARDED_REGION_AWS {
    take:
      outdir
      gvcf_list
      region_bed
    main:
      beds = SPLIT_REGION_AWS( region_bed ).flatten()
      region_dirs = RUN_REGION_AWS( beds, gvcf_list )
      // gvcf_list/region_bed are value channels -> broadcast to COLLECT_AWS too (for the binary
      // splice's required --gvcf-list/--bed).
      COLLECT_AWS( region_dirs.collect(), outdir, gvcf_list, region_bed )
    emit:
      COLLECT_AWS.out
}
