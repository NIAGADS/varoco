include { report_version } from '../version.nf'

// AWS variant of EXPORT. Difference vs modules/export.nf: CONCAT_INDEX_AWS consumes the shard
// BCFs as STAGED path inputs (Nextflow pulls them from the S3 workDir), instead of reading
// EXPORT_SHARD work dirs by val path — which only works on a shared FS. Both final-output stages
// also place their results from inside the task instead of with publishDir.
//
// Shell fragment placing finished task outputs at `destination`, which is either a POSIX directory
// (the EFS mount, visible only inside the container) or an s3://bucket/prefix. Both are written
// from the task, never from the head — see CONCAT_INDEX_AWS.
def place_outputs(destination, files) {
    destination.toString().startsWith('s3://')
        ? "for f in ${files}; do aws s3 cp \"\$f\" ${destination}/; done"
        : "mkdir -p ${destination} && mv ${files} ${destination}/"
}

// Mirrors modules/export.nf: PLINK 1 = .bed/.bim/.fam, PLINK 2 = .pgen/.pvar/.psam, one shared prefix.
def fileset_suffixes(format) {
    format == 'pgen' ? ['pgen', 'pvar', 'psam'] : ['bed', 'bim', 'fam']
}

// Copies of modules/export.nf's helpers (which carry the reasoning, including why output blocks
// inline the suffix expressions): a Nextflow module script does not share `def` helpers with
// another module file, so the twin carries its own.
def optional_file(value, sentinel) {
    value ? file(value) : file("${projectDir}/assets/${sentinel}")
}

def samples_fragment(staged) {
    """
    sel=""
    if [ "${staged.name}" != "NO_FILE" ]; then
        sel="--samples-file ${params.export_samples_exclude ? '^' : ''}${staged}"
    fi
    """.stripIndent()
}

def region_flag() {
    params.export_regions ? "--regions ${params.export_regions}" : ''
}

def shard_suffix() {
    params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'
}

def published_suffix() {
    [bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]
}

def export_liftover() {
    params.liftover_fields.toString() == 'true' && params.export_format != 'vcf-compact'
}

def qc_enabled() {
    params.export_enable_qc.toString() == 'true'
}

def qc_flags() {
    qc_enabled() ? "--enable-qc --qc-min-dp ${params.export_qc_min_dp} --qc-min-gq ${params.export_qc_min_gq}" : ''
}

def fileset_companion_fragment(dir) {
    if( !qc_enabled() )
        return ''
    def primary = params.export_format == 'pgen' ? 'pgen' : 'bed'
    "mv ${dir}/${params.chrom}.qc.parquet ${dir}/${params.chrom}.${primary}.qc.parquet"
}

// A task cannot `[ -f ]` an s3:// key, so an S3 store's sidecar_present comes from the head.
def liftover_fragment(store, sidecar_present) {
    def present = sidecar_present ? "[ \"${sidecar_present}\" = \"true\" ]" : "[ -f \"${store}/format_fields.parquet\" ]"
    """
    lf=""
    if [ "${export_liftover()}" = "true" ] && ${present}; then
        lf="--liftover-fields"
    elif [ "${export_liftover()}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet absent; GT/DP/GQ/RNC only" >&2
    fi
    """.stripIndent()
}

// Batch gives CPU shares, not a CFS quota, so varoco-export's default would count every host CPU; 0 compresses inline.
def compress_threads_flag(cpus) {
    "--compress-threads ${cpus - 1}"
}

// The stub records this instead of running it, so check_stub_export_s3.sh can assert each shard's flags.
def shard_command(store, shard_id, fai, store_etags, cpus) {
    def pins = store_etags ? "--store-etags ${store_etags}" : ''
    """${params.export_bin} --input-dir ${store} --contig ${params.chrom} \\
        --shards ${params.export_shards} --shard-id ${shard_id} --fai ${fai} \\
        --format ${params.export_format} --output shard_${shard_id}.${shard_suffix()} \\
        ${compress_threads_flag(cpus)} ${region_flag()} ${qc_flags()} ${pins} \$lf \$sel"""
}

def join_command(outdir, attempt) {
    def keep = params.export_keep_shards.toString() == 'true' ? '--keep-shards' : ''
    // Launch refused an existing output, so one found on a retry is this run's own, joined from these same shards.
    def overwrite = attempt > 1 ? '--allow-overwrite' : ''
    "${params.export_bin} --join-shards shards.txt --output ${outdir}/${params.chrom}.${published_suffix()} ${keep} ${overwrite}"
}

// Places each staged shard_<i>.<shard ext>.qc.parquet at `destination` under its published name.
// cp -L, because a staged input may be a symlink, which moved onto EFS would dangle.
def place_shard_companions(destination, ext) {
    if( !qc_enabled() )
        return ''
    def copy = destination.toString().startsWith('s3://')
        ? "aws s3 cp \"\$f\" ${destination}/\$target"
        : "mkdir -p ${destination} && cp -L \"\$f\" ${destination}/\$target"
    """
    for f in shard_*.qc.parquet; do
        id=\${f#shard_}
        target="${params.chrom}.${ext}.shard_\${id%%.*}.qc.parquet"
        ${copy}
    done
    """.stripIndent()
}

process EXPORT_SHARD_AWS {
    tag "export:${shard_id}"
    cpus 1

    input:
    val store
    val shard_id
    // STAGED path (see modules/export.nf): varoco-export opens --fai with std::fs, so an
    // s3:// URI interpolated as a string reaches it as a nonexistent relative path. Staging it
    // is what makes `--export_fai s3://…` work at all on AWS, where the head node's local paths
    // do not exist inside the container.
    path fai
    // Same staging rule for --samples-file; unset stages the assets/NO_FILE sentinel.
    path samples
    val store_etags      // S3 store: name=etag,... from the head's head-object; empty for EFS
    val sidecar_present  // S3 store: 'true' | 'false' from the head; empty for EFS

    output:
    // The .csi is declared so JOIN_SHARDS_AWS finds it beside its shard in the S3 workDir.
    tuple val(shard_id), path("shard_${shard_id}.${params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'}"),
          path("shard_${shard_id}.${params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'}.csi"), emit: shard
    // Declared, unlike on-prem, so it is uploaded to the S3 workDir for CONCAT_INDEX_AWS to stage.
    tuple val(shard_id), path("shard_${shard_id}.${params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'}.qc.parquet"), optional: true, emit: qc

    script:
    """
    ${report_version(params.export_bin)}
    ${liftover_fragment(store, sidecar_present)}
    ${samples_fragment(samples)}
    ${shard_command(store, shard_id, fai, store_etags, task.cpus)}
    """

    stub:
    def ext = shard_suffix()
    """
    ${liftover_fragment(store, sidecar_present)}
    ${samples_fragment(samples)}
    printf '%s\\n' "${shard_command(store, shard_id, fai, store_etags, task.cpus)}" > shard_export.command
    # check_stub_export_s3.sh sets this to an exit code to drive the errorStrategy.
    if [ -n "\${VAROCO_STUB_FAIL_SHARD_ONCE:-}" ] && [ "${shard_id}" = 0 ] && [ "${task.attempt}" = 1 ]; then exit "\$VAROCO_STUB_FAIL_SHARD_ONCE"; fi
    touch shard_${shard_id}.${ext} shard_${shard_id}.${ext}.csi
    if [ "${qc_enabled()}" = "true" ]; then touch shard_${shard_id}.${ext}.qc.parquet; fi
    """
}

// In-script placement, NOT publishDir — the same rule the genotyping stages follow (see
// modules/run_single.nf): publishDir runs on the HEAD, and on AWS the head does not mount EFS
// (only the Batch container does, via the job definition), so an /mnt/efs destination is
// unreachable from there. The container can write both destinations — EFS through its mount, S3
// with the job role — and for an s3:// destination this also skips the work-dir round trip
// publishDir would add on top of a multi-GB BCF.
process CONCAT_INDEX_AWS {
    tag "concat:${params.run_name ?: params.chrom}"
    cpus 1

    input:
    path shard_files       // staged, already in shard-id order
    path shard_companions  // staged shard_<i>.<ext>.qc.parquet; empty without export_enable_qc
    val outdir             // EFS/POSIX dir, or an s3://bucket/prefix

    output:
    val "${outdir}/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}"

    script:
    def ext = published_suffix()
    """
    set -euo pipefail
    bcftools concat -n ${shard_files.join(' ')} -o ${params.chrom}.${ext}
    bcftools index ${params.chrom}.${ext}
    ${place_outputs(outdir, "${params.chrom}.${ext} ${params.chrom}.${ext}.csi")}
    ${place_shard_companions(outdir, ext)}
    """

    stub:
    def ext = published_suffix()
    // Guarded rather than unconditional: a stub run must not try to mkdir an s3:// destination
    // (which would create a literal "s3:" directory in the launch dir).
    """
    if ! echo "${outdir}" | grep -q '^s3://'; then
        mkdir -p ${outdir}
        touch ${outdir}/${params.chrom}.${ext} ${outdir}/${params.chrom}.${ext}.csi
        ${place_shard_companions(outdir, ext)}
    fi
    """
}

// Shards arrive as URIs and are joined inside S3: staging them would download the whole export.
process JOIN_SHARDS_AWS {
    tag "join:${params.run_name ?: params.chrom}"
    // Copies happen inside S3; the host only issues requests, as for COLLECT_S3.
    cpus 2

    input:
    val shard_uris         // s3:// URIs, in shard-id order; each shard's .csi sits beside it
    path shard_companions  // staged shard_<i>.<ext>.qc.parquet; empty without export_enable_qc
    val outdir             // s3://bucket/prefix

    output:
    val "${outdir}/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}"

    script:
    """
    ${report_version(params.export_bin)}
    set -euo pipefail
    printf '%s\\n' ${shard_uris.join(' ')} > shards.txt
    ${join_command(outdir, task.attempt)}
    # A failed companion copy fails the task after the join deleted the shards: see the runbook's half-finished join.
    export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
    ${place_shard_companions(outdir, published_suffix())}
    """

    stub:
    """
    printf '%s\\n' ${shard_uris.join(' ')} > shards.txt
    printf '%s\\n' "${join_command(outdir, task.attempt)}" > join_export.command
    # check_stub_export_s3.sh sets this to an exit code to drive the errorStrategy.
    if [ -n "\${VAROCO_STUB_FAIL_JOIN_ONCE:-}" ] && [ "${task.attempt}" = 1 ]; then exit "\$VAROCO_STUB_FAIL_JOIN_ONCE"; fi
    """
}

// Multi-region variant of the same placement rule. Single task for the reason given in
// modules/export.nf's EXPORT_REGIONS_FILE: varoco-export loops the regions in-process and
// concatenates + indexes internally, and only that path carries the claim bound that stops a
// record spanning in from an earlier region being emitted twice.
process EXPORT_REGIONS_FILE_AWS {
    tag "export-regions:${params.run_name ?: params.chrom}"
    cpus 1

    input:
    val store
    val outdir
    path fai
    path regions
    path samples

    output:
    val "${outdir}/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}"

    script:
    def ext = published_suffix()
    """
    ${report_version(params.export_bin)}
    set -euo pipefail
    lf=""
    if [ "${export_liftover()}" = "true" ] && [ -f "${store}/format_fields.parquet" ]; then
        lf="--liftover-fields"
    elif [ "${export_liftover()}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet absent; GT/DP/GQ/RNC only" >&2
    fi
    ${samples_fragment(samples)}
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} --fai ${fai} \
        --format ${params.export_format} --regions-file ${regions} \
        --output ${params.chrom}.${ext} ${compress_threads_flag(task.cpus)} ${qc_flags()} \$lf \$sel
    ${place_outputs(outdir, "${params.chrom}.${ext} ${params.chrom}.${ext}.csi" + (qc_enabled() ? " ${params.chrom}.${ext}.qc.parquet" : ''))}
    """

    stub:
    def ext = published_suffix()
    """
    if ! echo "${outdir}" | grep -q '^s3://'; then
        mkdir -p ${outdir}
        touch ${outdir}/${params.chrom}.${ext} ${outdir}/${params.chrom}.${ext}.csi
        if [ "${qc_enabled()}" = "true" ]; then touch ${outdir}/${params.chrom}.${ext}.qc.parquet; fi
    fi
    """
}

// GDS variant of the same placement rule; EXPORT_GDS (on-prem) publishes with publishDir, which
// the head cannot do against EFS.
process EXPORT_GDS_AWS {
    tag "export-gds:${params.run_name ?: params.chrom}"
    cpus 1

    input:
    val store
    val outdir
    path samples

    output:
    val "${outdir}/${params.chrom}.gds"

    script:
    // Same sidecar-presence guard as EXPORT_SHARD_AWS. The flag adds `annotation/format/AD`;
    // `annotation/format/GQ` is unconditional and needs no sidecar.
    """
    ${report_version(params.export_bin)}
    set -euo pipefail
    lf=""
    if [ "${params.liftover_fields}" = "true" ] && [ -f "${store}/format_fields.parquet" ]; then
        lf="--liftover-fields"
    elif [ "${params.liftover_fields}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet absent; GDS will have annotation/format/GQ but no AD" >&2
    fi
    ${samples_fragment(samples)}
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} \
        --format gds --output ${params.chrom}.gds \
        ${region_flag()} \$lf \$sel
    ${place_outputs(outdir, "${params.chrom}.gds")}
    """

    stub:
    """
    if ! echo "${outdir}" | grep -q '^s3://'; then
        mkdir -p ${outdir}
        touch ${outdir}/${params.chrom}.gds
    fi
    """
}

// PLINK/PGEN variant of the same placement rule. Single process for the reason given in
// modules/export.nf's EXPORT_FILESET: neither format can rejoin shards written by separate
// processes, so `--jobs` keeps the parallelism inside one task.
process EXPORT_FILESET_AWS {
    tag "export-${params.export_format}:${params.run_name ?: params.chrom}"
    cpus params.export_jobs

    input:
    val store
    val outdir
    // As on-prem: the plink|pgen branch is taken before the regions-file one, so this process is
    // the only place a fileset export can honour export_regions_file.
    path regions
    path samples

    output:
    // Inlined rather than fileset_suffixes() — see modules/export.nf: an output block parses a bare
    // call as a process directive. The token names the fileset by its primary member.
    val "${outdir}/${params.chrom}.${params.export_format == 'pgen' ? 'pgen' : 'bed'}"

    script:
    def primary = params.export_format == 'pgen' ? 'pgen' : 'bed'
    def members = fileset_suffixes(params.export_format).collect { "${params.chrom}.${it}" }.join(' ') +
        (qc_enabled() ? " ${params.chrom}.${primary}.qc.parquet" : '')
    """
    ${report_version(params.export_bin)}
    set -euo pipefail
    ${samples_fragment(samples)}
    # --regions-file cannot be combined with --jobs; the binary joins the per-region filesets
    # natively instead, so this trades the in-process parallelism for the multi-region selection.
    if [ "${regions.name}" != "NO_REGIONS_FILE" ]; then
        sel_regions="--regions-file ${regions}"
        jobs_flag=""
    else
        sel_regions="${region_flag()}"
        jobs_flag="--jobs ${params.export_jobs}"
    fi
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} \
        --format ${params.export_format} --output ${params.chrom} \
        \$jobs_flag \$sel_regions ${qc_flags()} \$sel
    ${fileset_companion_fragment('.')}
    ${place_outputs(outdir, members)}
    """

    stub:
    def primary = params.export_format == 'pgen' ? 'pgen' : 'bed'
    def members = fileset_suffixes(params.export_format).collect { "${params.chrom}.${it}" }.join(' ') +
        (qc_enabled() ? " ${params.chrom}.${primary}.qc.parquet" : '')
    """
    if ! echo "${outdir}" | grep -q '^s3://'; then
        mkdir -p ${outdir}
        for m in ${members}; do touch ${outdir}/\$m; done
    fi
    """
}

workflow EXPORT_AWS {
    take:
      store
      outdir           // a plain value, not a channel: with store_etags it picks the join below
      store_etags
      sidecar_present
    main:
      samples_ch = Channel.value(optional_file(params.export_samples_file, 'NO_FILE'))
      regions_ch = Channel.value(optional_file(params.export_regions_file, 'NO_REGIONS_FILE'))
      if( params.export_format == 'gds' ) {
          done = EXPORT_GDS_AWS( store, outdir, samples_ch )
      } else if( params.export_format in ['plink', 'pgen'] ) {
          // Handles its own regions-file case: this branch is taken before the one below, so a
          // fileset export never reaches EXPORT_REGIONS_FILE_AWS.
          done = EXPORT_FILESET_AWS( store, outdir, regions_ch, samples_ch )
      } else if( params.export_regions_file ) {
          done = EXPORT_REGIONS_FILE_AWS( store, outdir, Channel.value(file(params.export_fai)),
                                          regions_ch, samples_ch )
      } else {
          shard_ids = Channel.of( 0 .. (params.export_shards.toInteger() - 1) )
          shards     = EXPORT_SHARD_AWS( store, shard_ids, Channel.value(file(params.export_fai)), samples_ch,
                                         store_etags, sidecar_present )
          // Sorted on the integer shard id: a name order puts shard_10 before shard_2.
          by_shard   = shards.shard.toSortedList { a, b -> a[0] <=> b[0] }
          companions = shards.qc.toSortedList { a, b -> a[0] <=> b[0] }.map { rows -> rows.collect { it[1] } }
          // Only an s3:// store has store_etags; a store this run published sits at outdir, where the join refuses to write.
          if( store_etags && outdir.toString().startsWith('s3://') ) {
              uris = by_shard.map { rows -> rows.collect { it[1].toUriString() } }
              done = JOIN_SHARDS_AWS( uris, companions, outdir )
          } else {
              ordered = by_shard.map { rows -> rows.collect { it[1] } }
              done = CONCAT_INDEX_AWS( ordered, companions, outdir )
          }
      }
    emit:
      // The export's final artifact, emitted once it is placed. REAP_PUBLISHED_STORE waits on it,
      // because every export task reads the store from EFS.
      done
}
