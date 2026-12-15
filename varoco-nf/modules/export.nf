include { report_version } from './version.nf'

// Reusable EXPORT sub-workflow: a published varoco store (sample_map + genotypes_columnar +
// unified_sites) -> BCF/VCF/VCF-compact/GDS/PLINK/PGEN. BCF/VCF/VCF-compact fan out per row-group
// shard and `bcftools concat -n`; GDS is a single process (GDS files are not concatenable); PLINK
// and PGEN are a single process that parallelizes internally (see EXPORT_FILESET).

// PLINK 1 writes .bed/.bim/.fam, PLINK 2 writes .pgen/.pvar/.psam — both a three-file fileset
// sharing one prefix, which is what varoco-export's --output means for these formats.
def fileset_suffixes(format) {
    format == 'pgen' ? ['pgen', 'pvar', 'psam'] : ['bed', 'bim', 'fam']
}

// Optional `path` inputs stage a sentinel when unset; the task tests the staged NAME rather than
// the param so a null never reaches the command line. The sentinel name differs per input because
// Nextflow refuses to stage two inputs of one process under the same file name ("input file name
// collision" -- measured on EXPORT_FILESET, whose regions and samples inputs are both unset in the
// common case).
def optional_file(value, sentinel) {
    value ? file(value) : file("${projectDir}/assets/${sentinel}")
}

// Sample selection is orthogonal to every other flag — it composes with the shard fan-out and
// with --jobs — so one fragment serves all four processes.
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

// bcf/vcf/vcf-compact suffixes. An output block cannot call these (it parses a bare call as a
// process directive), so each one inlines the same expression.
// vcf-compact IS a bgzipped VCF, so its shards share vcf's suffix.
def shard_suffix() {
    params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'
}

// Distinct for vcf-compact, so it never overwrites a full vcf export of the same run.
def published_suffix() {
    [bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]
}

// varoco-export rejects --liftover-fields for vcf-compact, while liftover_fields (default true) also
// drives genotyping, so a chained vcf-compact run must drop the flag rather than fail on it.
def export_liftover() {
    params.liftover_fields.toString() == 'true' && params.export_format != 'vcf-compact'
}

def qc_enabled() {
    params.export_enable_qc.toString() == 'true'
}

// varoco-export rejects --qc-min-dp/--qc-min-gq without --enable-qc, so all three travel together.
def qc_flags() {
    qc_enabled() ? "--enable-qc --qc-min-dp ${params.export_qc_min_dp} --qc-min-gq ${params.export_qc_min_gq}" : ''
}

// Each shard_<i>.<ext> has its companion beside it in its own work dir; gather them into out/ under
// the published name. A hard link, because a shard's companion reaches GBs at 80k samples.
def shard_companions_fragment(shard_files, ext) {
    if( !qc_enabled() )
        return ''
    """
    for shard in ${shard_files.join(' ')}; do
        name=\$(basename "\$shard")
        id=\${name#shard_}
        target="out/${params.chrom}.${ext}.shard_\${id%%.*}.qc.parquet"
        ln -f "\$shard.qc.parquet" "\$target" 2>/dev/null || cp "\$shard.qc.parquet" "\$target"
    done
    """.stripIndent()
}

// A fileset's companion is <prefix>.qc.parquet; publish it under the primary member's name so a
// plink and a pgen export into one outdir cannot overwrite each other's companion.
def fileset_companion_fragment(dir) {
    if( !qc_enabled() )
        return ''
    def primary = params.export_format == 'pgen' ? 'pgen' : 'bed'
    "mv ${dir}/${params.chrom}.qc.parquet ${dir}/${params.chrom}.${primary}.qc.parquet"
}

process EXPORT_SHARD {
    tag "export:${shard_id}"
    // One thread encodes records and --compress-threads (default: cpus - 1) BGZF-compress them.
    // An 82k-sample R6 vcf shard: 13:47 on 1 CPU, 8:60 on 2, 7:08 on 3 (2026-10-05, PARCC).
    cpus 3

    input:
    val store
    val shard_id
    // STAGED path, not an interpolated `params.export_fai` string: varoco-export opens --fai with
    // std::fs, so a URI (s3://…) reaches it as a nonexistent relative path. As a path input,
    // Nextflow localizes it into the task dir first, so local paths and s3:// both work.
    path fai
    // Same staging rule, for the same reason: --samples-file is opened with std::fs too. Unset
    // means the assets/NO_FILE sentinel, because Nextflow cannot stage a null.
    path samples

    output:
    tuple val(shard_id), path("shard_${shard_id}.${params.export_format == 'bcf' ? 'bcf' : 'vcf.gz'}")

    script:
    def ext = shard_suffix()
    // Emit AD/PL/SB when requested AND the store actually has the sidecar. The presence guard keeps
    // `--mode export` over a pre-liftover (or GDS-only) store from hard-failing; a chained run that
    // genotyped with liftover_fields=true always has it, so this stays exact there.
    """
    ${report_version(params.export_bin)}
    lf=""
    if [ "${export_liftover()}" = "true" ] && [ -f "${store}/format_fields.parquet" ]; then
        lf="--liftover-fields"
    elif [ "${export_liftover()}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet is absent; exporting GT/DP/GQ/RNC only" >&2
    fi
    ${samples_fragment(samples)}
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} \
        --shards ${params.export_shards} --shard-id ${shard_id} --fai ${fai} \
        --format ${params.export_format} --output shard_${shard_id}.${ext} \
        ${region_flag()} ${qc_flags()} \$lf \$sel
    """

    stub:
    def ext = shard_suffix()
    """
    touch shard_${shard_id}.${ext}
    if [ "${qc_enabled()}" = "true" ]; then touch shard_${shard_id}.${ext}.qc.parquet; fi
    """
}

process CONCAT_INDEX {
    tag "concat:${params.run_name ?: params.chrom}"
    cpus 1                 // bcftools concat -n is a block copy; single-threaded
    // saveAs flattens 'out/' so the file + .csi land directly in ${outdir}; 'move' = same-FS rename.
    // An output_bucket redirects ${outdir} to s3:// (main.nf), where a rename has no meaning — the
    // publisher must copy, and the work dir is reclaimed on its own schedule.
    publishDir { outdir }, mode: params.output_bucket ? 'copy' : 'move', overwrite: true, saveAs: { fn -> file(fn).name }

    input:
    // Shard files arrive as `val` absolute paths (not staged `path` inputs), in shard-id order.
    // Assumes EXPORT_SHARD work dirs remain readable on a shared FS (as on /vast) — same
    // token-passing idiom the genotyping stages use.
    val shard_files      // list of shard paths in shard-id order
    val outdir

    output:
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}"
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}.csi"
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}.shard_*.qc.parquet", optional: true

    script:
    def ext = published_suffix()
    """
    mkdir -p out
    bcftools concat -n ${shard_files.join(' ')} -o out/${params.chrom}.${ext}
    bcftools index out/${params.chrom}.${ext}
    ${shard_companions_fragment(shard_files, ext)}
    """

    stub:
    def ext = published_suffix()
    """
    mkdir -p out
    touch out/${params.chrom}.${ext} out/${params.chrom}.${ext}.csi
    ${shard_companions_fragment(shard_files, ext)}
    """
}

// --regions-file is single-task by construction: varoco-export loops the regions in-process and
// concatenates + indexes internally, and it is the only path carrying the claim bound that keeps a
// record spanning in from an earlier region from being emitted twice. export_shards is ignored.
process EXPORT_REGIONS_FILE {
    tag "export-regions:${params.run_name ?: params.chrom}"
    cpus 3                 // same encoder + BGZF compression threads as EXPORT_SHARD
    publishDir { outdir }, mode: params.output_bucket ? 'copy' : 'move', overwrite: true, saveAs: { fn -> file(fn).name }

    input:
    val store
    val outdir
    path fai
    path regions
    path samples

    output:
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}"
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}.csi"
    path "out/${params.chrom}.${[bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]}.qc.parquet", optional: true

    script:
    def ext = published_suffix()
    """
    ${report_version(params.export_bin)}
    mkdir -p out
    lf=""
    if [ "${export_liftover()}" = "true" ] && [ -f "${store}/format_fields.parquet" ]; then
        lf="--liftover-fields"
    elif [ "${export_liftover()}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet is absent; exporting GT/DP/GQ/RNC only" >&2
    fi
    ${samples_fragment(samples)}
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} --fai ${fai} \
        --format ${params.export_format} --regions-file ${regions} \
        --output out/${params.chrom}.${ext} ${qc_flags()} \$lf \$sel
    """

    stub:
    def ext = published_suffix()
    """
    mkdir -p out
    touch out/${params.chrom}.${ext} out/${params.chrom}.${ext}.csi
    if [ "${qc_enabled()}" = "true" ]; then touch out/${params.chrom}.${ext}.qc.parquet; fi
    """
}

process EXPORT_GDS {
    tag "export-gds:${params.run_name ?: params.chrom}"
    cpus 1                 // GDS writer streams single-threaded
    publishDir { outdir }, mode: params.output_bucket ? 'copy' : 'move', overwrite: true, saveAs: { fn -> file(fn).name }

    input:
    val store
    val outdir
    path samples

    output:
    path "out/${params.chrom}.gds"

    script:
    // Same sidecar-presence guard as EXPORT_SHARD. For GDS the flag adds `annotation/format/AD`;
    // `annotation/format/GQ` is unconditional and needs no sidecar, so a store without one still
    // exports every per-sample field GDS can carry except AD.
    """
    ${report_version(params.export_bin)}
    mkdir -p out
    lf=""
    if [ "${params.liftover_fields}" = "true" ] && [ -f "${store}/format_fields.parquet" ]; then
        lf="--liftover-fields"
    elif [ "${params.liftover_fields}" = "true" ]; then
        echo "WARN: liftover_fields=true but ${store}/format_fields.parquet is absent; GDS will have annotation/format/GQ but no AD" >&2
    fi
    ${samples_fragment(samples)}
    ${params.export_bin} --input-dir ${store} --contig ${params.chrom} \
        --format gds --output out/${params.chrom}.gds \
        ${region_flag()} \$lf \$sel
    """

    stub:
    """
    mkdir -p out
    touch out/${params.chrom}.gds
    """
}

// PLINK/PGEN, deliberately ONE process rather than the EXPORT_SHARD fan-out. Shards written by
// separate --shard-id processes have no join CLI for either format, and .pgen cannot be joined by
// byte-concatenation at all — its header carries absolute block offsets, so a cat'd fileset is
// rejected by plink2 outright. `--jobs N` shards and rejoins INSIDE the binary
// (concat_plink_shards/concat_pgen_shards), so the parallelism is real but stays on one node.
// Neither format needs --fai (no contig-length header exists to disagree about) and neither
// accepts --liftover-fields — varoco-export still errors on it for PLINK/PGEN, whose filesets
// carry no per-sample FORMAT field beyond the genotype (GDS does accept it; see EXPORT_GDS).
process EXPORT_FILESET {
    tag "export-${params.export_format}:${params.run_name ?: params.chrom}"
    cpus params.export_jobs
    publishDir { outdir }, mode: params.output_bucket ? 'copy' : 'move', overwrite: true, saveAs: { fn -> file(fn).name }

    input:
    val store
    val outdir
    // A fileset export handles its own regions-file case: the plink|pgen branch of the EXPORT
    // workflow is taken before the regions-file one, so it never reaches EXPORT_REGIONS_FILE.
    path regions
    path samples

    output:
    // Inlined rather than fileset_suffixes(): an output block parses a bare call as a process
    // DIRECTIVE ("Unknown process directive: fileset_suffixes"), unlike script/stub blocks.
    path "out/${params.chrom}.{${params.export_format == 'pgen' ? 'pgen,pvar,psam' : 'bed,bim,fam'}}"
    path "out/${params.chrom}.${params.export_format == 'pgen' ? 'pgen' : 'bed'}.qc.parquet", optional: true

    script:
    // --output is a PREFIX for these formats; the three members are derived from it by the binary.
    """
    ${report_version(params.export_bin)}
    mkdir -p out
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
        --format ${params.export_format} --output out/${params.chrom} \
        \$jobs_flag \$sel_regions ${qc_flags()} \$sel
    ${fileset_companion_fragment('out')}
    """

    stub:
    def members = fileset_suffixes(params.export_format).collect { "out/${params.chrom}.${it}" }.join(' ')
    """
    mkdir -p out
    touch ${members}
    if [ "${qc_enabled()}" = "true" ]; then touch out/${params.chrom}.qc.parquet; fi
    ${fileset_companion_fragment('out')}
    """
}

workflow EXPORT {
    take:
      store        // value channel: published store dir
      outdir       // a plain value: the destination dir
    main:
      samples_ch = Channel.value(optional_file(params.export_samples_file, 'NO_FILE'))
      regions_ch = Channel.value(optional_file(params.export_regions_file, 'NO_REGIONS_FILE'))
      if( params.export_format == 'gds' ) {
          EXPORT_GDS( store, outdir, samples_ch )
      } else if( params.export_format in ['plink', 'pgen'] ) {
          // Handles its own regions-file case: this branch is taken before the one below, so a
          // fileset export never reaches EXPORT_REGIONS_FILE.
          EXPORT_FILESET( store, outdir, regions_ch, samples_ch )
      } else if( params.export_regions_file ) {
          EXPORT_REGIONS_FILE( store, outdir, Channel.value(file(params.export_fai)),
                               regions_ch, samples_ch )
      } else {
          // store is a value channel -> broadcasts to every shard; shard_ids QUEUE drives fan-out.
          // fai is built here (not in the params block) so the gds branch never evaluates
          // file(null); main.nf has already rejected a null export_fai for bcf/vcf.
          shard_ids = Channel.of( 0 .. (params.export_shards.toInteger() - 1) )
          shards    = EXPORT_SHARD( store, shard_ids, Channel.value(file(params.export_fai)), samples_ch )
          // Sort tuples by shard_id, then project to the file path list, so concat is coordinate-ordered.
          ordered   = shards.toSortedList { a, b -> a[0] <=> b[0] }.map { rows -> rows.collect { it[1] } }
          CONCAT_INDEX( ordered, outdir )
      }
}
