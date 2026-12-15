nextflow.enable.dsl = 2
include { validateParameters ; paramsSummaryLog } from 'plugin/nf-schema'

include { RUN_SINGLE      } from './modules/run_single.nf'
include { SHARDED_CENTRAL } from './modules/sharded_central.nf'
include { SHARDED_REGION  } from './modules/sharded_region.nf'
include { DO_EXPORT } from './modules/cloud/do_export.nf'
include { RUN_SINGLE_AWS } from './modules/cloud/run_single_aws.nf'
include { SHARDED_REGION_AWS } from './modules/cloud/sharded_region_aws.nf'
include { SHARDED_REGION_S3 } from './modules/cloud/sharded_region_s3.nf'
include { PUBLISH ; REAP_PUBLISHED_STORE } from './modules/cloud/publish.nf'

// `git -C dir args` output, or null when git or the checkout is unavailable.
def gitOutput(String dir, List<String> args) {
    try {
        def process = (['git', '-C', dir] + args).execute()
        def output = process.text.trim()
        return process.waitFor() == 0 ? output : null
    } catch( Exception ignored ) {
        return null
    }
}

// `aws s3api head-object` on the launch host: [ETag, StorageClass, ArchiveStatus, Restore], or null if absent.
def headS3Object(String bucket, String key) {
    def command = ['aws', 's3api', 'head-object', '--bucket', bucket, '--key', key,
                   '--query', '[ETag,StorageClass,ArchiveStatus,Restore]', '--output', 'json']
    def stdout = new StringBuilder()
    def stderr = new StringBuilder()
    def process = null
    try {
        process = command.execute()
    } catch( IOException e ) {
        error "an s3:// --input_store is checked with the AWS CLI on the launch host, which failed to start: ${e.message}"
    }
    process.waitForProcessOutput(stdout, stderr)
    if( process.exitValue() == 0 )
        return new groovy.json.JsonSlurper().parseText(stdout.toString())
    if( stderr.toString().contains('(404)') || stderr.toString().contains('Not Found') )
        return null
    error "aws s3api head-object s3://${bucket}/${key} failed (exit ${process.exitValue()}): ${stderr.toString().trim()}"
}

// Returns [storeEtags, sidecarPresent]: pinned here, every shard reads the store version seen at launch.
def checkS3Store(String store) {
    def location = store.substring('s3://'.length())
    def slash = location.indexOf('/')
    def bucket = slash < 0 ? location : location.substring(0, slash)
    def prefix = slash < 0 ? '' : location.substring(slash + 1)
    def pins = []
    def sidecarPresent = 'false'
    ['genotypes_columnar', 'unified_sites', 'sample_map', 'format_fields'].each { name ->
        def fileName = "${name}.parquet"
        def key = prefix ? "${prefix}/${fileName}" : fileName
        def head = headS3Object(bucket, key.toString())
        if( head == null ) {
            if( name != 'format_fields' )
                error "--mode export: ${store}/${fileName} does not exist. --input_store must be the prefix " +
                      "holding genotypes_columnar.parquet, unified_sites.parquet and sample_map.parquet"
            return
        }
        def (etag, storageClass, archiveStatus, restore) = head
        if( !etag )
            error "aws s3api head-object gave no ETag for ${store}/${fileName}, so the launch cannot pin the version " +
                  "every shard reads; check the object and the endpoint the AWS CLI is using"
        def objectClass = storageClass ?: 'STANDARD'
        // Same rule as varoco-s3's ensure_readable: HEAD succeeds on an archived object, GET does not.
        if( archiveStatus )
            error "${store}/${fileName} is in ${archiveStatus} (storage class ${objectClass}); it must be restored before it can be read"
        if( objectClass in ['GLACIER', 'DEEP_ARCHIVE'] && !(restore ?: '').contains('ongoing-request="false"') )
            error "${store}/${fileName} is in storage class ${objectClass} and is not restored; it must be restored before it can be read"
        pins << "${fileName}=${etag.toString().replace('"', '')}"
        if( name == 'format_fields' )
            sidecarPresent = 'true'
    }
    return [pins.join(','), sidecarPresent]
}

// The join's own guards, run before the shard fan-out: no store at or above the destination, and no output yet.
def checkJoinDestination(String exportOutdir, String fileName) {
    def location = exportOutdir.substring('s3://'.length())
    def slash = location.indexOf('/')
    def bucket = slash < 0 ? location : location.substring(0, slash)
    def prefix = slash < 0 ? '' : location.substring(slash + 1)
    // split with -1 keeps an empty segment, which S3 treats as part of the key.
    def segments = prefix ? (prefix.split('/', -1) as List) : []
    (segments.size()..0).each { depth ->
        def directory = segments.take(depth).join('/')
        def marker = directory ? "${directory}/genotypes_columnar.parquet" : 'genotypes_columnar.parquet'
        if( headS3Object(bucket, marker.toString()) != null )
            error "s3://${bucket}/${directory} is a varoco store (s3://${bucket}/${marker} exists), so the export " +
                  "${exportOutdir}/${fileName} would land inside it; pick another --output_bucket"
    }
    def output = "${exportOutdir}/${fileName}"
    def key = prefix ? "${prefix}/${fileName}" : fileName
    if( headS3Object(bucket, key.toString()) != null )
        error "the export destination ${output} already exists: delete it and ${output}.csi, or pick another --output_bucket"
}

workflow {
    // Derived inside the workflow body: nf 26.x rejects top-level statements mixed with
    // declarations (BLOCKER B1), and the config params block evaluates before profile
    // overrides of storage_base — so neither the top level nor the config works; derive here.
    // run_name labels the RUN (dirs, workDir, publish prefix, tags); chrom names the real CONTIG
    // and is what varoco-export receives as --contig. Keeping them separate lets the same
    // contig be run several ways without colliding, and stops a label like "chr21-halo" from
    // reaching --contig and failing an export after the genotyping is already paid for.
    def runName = params.run_name ?: params.chrom
    def resolvedOutdir = params.outdir ?: "${params.storage_base}/varoco/${runName}"
    def resolvedShared = params.shared_scratch ?: "${params.storage_base}/varoco/scratch/${runName}"

    // Imported since the pipeline began but never called, so Nextflow absorbed any unknown --foo
    // into params and ran anyway: a mistyped --region silently exported the whole store and exited
    // 0. nextflow_schema.json's "additionalProperties": false is what makes a wrong flag a
    // one-second failure.
    validateParameters()

    // nf-schema's paramsSummaryLog mis-casts a non-null process.container (e.g. the aws profile's
    // 'job-definition://...') to a Map when no nextflow_schema.json is present — a cosmetic summary
    // must never abort the run, so guard it.
    try { log.info(paramsSummaryLog(workflow)) } catch( Exception e ) { log.warn "paramsSummaryLog skipped: ${e.message}" }

    // Names the pipeline revision, its local edits and every config file in play.
    def pipelineDir = projectDir.toString()
    def pipelineCommit = gitOutput(pipelineDir, ['rev-parse', '--short', 'HEAD']) ?: 'unknown'
    def pipelineEdits = gitOutput(pipelineDir, ['status', '--porcelain', '--', '.'])
    def edited = pipelineEdits ? "+modified (${pipelineEdits.readLines()*.replaceFirst(/^\s*\S+\s+/, '').join(', ')})" : ''
    log.info "varoco-nf: pipeline ${pipelineCommit}${edited} config files: ${workflow.configFiles.join(', ')}"

    // Fail BEFORE any work if a bcf/vcf/vcf-compact export is requested without --export_fai: each
    // shard is a separate process and must stamp an identical ##contig length, else the
    // concatenated BCF is invalid. Checking here (not after fan-out) avoids wasting a whole
    // genotyping run in chained mode. GDS is single-process and needs no fai.
    def willExport = (params.mode == 'export') || params.export_format
    // Validate the FORMAT before the fai rule below, and before any work: an unrecognised value
    // previously fell through to the bcf/vcf branch and only failed inside varoco-export, after
    // the fan-out — in chained mode, after the genotyping was already paid for.
    def exportFormats = ['bcf', 'vcf', 'vcf-compact', 'gds', 'plink', 'pgen']
    if( params.export_format && !(params.export_format in exportFormats) )
        error "export_format must be one of ${exportFormats.join(' | ')} (got '${params.export_format}')"
    if( willExport && (params.export_format in ['bcf', 'vcf', 'vcf-compact']) && !params.export_fai )
        error "export to ${params.export_format} requires --export_fai (identical ##contig length across shards)"
    // PLINK/PGEN carry genotypes only. varoco-export REJECTS --liftover-fields for both, and both
    // collapse a half-call to missing (neither .bed nor .pgen can represent one). Say so up front
    // rather than letting a run finish and the AD/PL/SB the user asked for be quietly absent.
    // vcf-compact is GT-only by definition, and varoco-export rejects --liftover-fields for it too;
    // the export modules drop the flag, so a chained run still genotypes with the sidecar.
    if( params.export_format == 'vcf-compact' && params.liftover_fields )
        log.warn "export_format=vcf-compact exports GT only and does not pass --liftover-fields " +
                 "(liftover_fields=true still applies to genotyping)"
    if( params.export_format in ['plink', 'pgen'] ) {
        // export_jobs feeds both --jobs and the cpus directive. Left unchecked, a non-numeric value
        // surfaces as a Nextflow directive error at task SUBMISSION — which in chained mode is after
        // the genotyping. Same reasoning as the format check above.
        if( !(params.export_jobs.toString() ==~ /\d+/) || (params.export_jobs as Integer) < 1 )
            error "export_jobs must be a positive integer (got '${params.export_jobs}')"
        if( params.liftover_fields )
            log.warn "export_format=${params.export_format} exports GT only: the AD/PL/SB sidecar is not " +
                     "representable in a PLINK fileset (liftover_fields=true still applies to genotyping)"
        log.warn "export_format=${params.export_format}: half-calls become missing, and this export runs as " +
                 "ONE task with --jobs ${params.export_jobs} (neither format can rejoin shards written by " +
                 "separate processes); export_shards=${params.export_shards} is ignored"
    }

    // Checked here, before any work, for the same reason as the export_fai rule above: these are
    // consumed only at the very end, so a bad value otherwise surfaces after a chained run has
    // already paid for the genotyping.
    if( params.export_regions && params.export_regions_file )
        error "--export_regions and --export_regions_file are mutually exclusive (got " +
              "'${params.export_regions}' and '${params.export_regions_file}')"
    if( params.export_regions_file && params.export_format == 'gds' )
        error "--export_format gds does not support --export_regions_file; GDS files are not " +
              "concatenable. Use --export_regions for a single-region GDS export."
    if( params.export_samples_exclude && !params.export_samples_file )
        error "--export_samples_exclude has no effect without --export_samples_file"
    if( params.export_enable_qc.toString() == 'true' ) {
        // The thresholds' u16/u8 ranges are enforced by nextflow_schema.json via validateParameters().
        if( params.export_format == 'gds' )
            error "--export_enable_qc does not support --export_format gds (varoco-export rejects it)"
        if( params.export_format in ['vcf-compact', 'plink', 'pgen'] )
            log.warn "export_enable_qc: ${params.export_format} must read DP/GQ to apply the mask, which " +
                     "it normally skips, so it loses its GT-only read speed"
    } else if( params.export_qc_min_dp.toString() != '10' || params.export_qc_min_gq.toString() != '20' ) {
        log.warn "export_qc_min_dp/export_qc_min_gq are ignored without --export_enable_qc"
    }
    if( params.export_regions ) {
        // Export is single-contig, and the binary rejects a mismatch anyway — but only after the
        // task is scheduled, which in chained mode is after the genotyping.
        // Both sides via toString(): Nextflow coerces a numeric CLI value, so `--chrom 21` arrives
        // as an Integer and would never equal the String parsed out of export_regions.
        def regionContig = params.export_regions.toString().tokenize(':')[0]
        if( regionContig != params.chrom.toString() )
            error "--export_regions '${params.export_regions}' names contig '${regionContig}' but " +
                  "--chrom is '${params.chrom}'; the export is single-contig"
        if( params.export_format in ['bcf', 'vcf', 'vcf-compact'] )
            log.info "varoco-nf: region export ${params.export_regions} shards ${params.export_shards} " +
                     "ways over the region's own row groups"
    }
    if( params.export_regions_file && params.export_format in ['bcf', 'vcf', 'vcf-compact'] )
        log.warn "--export_regions_file runs as ONE task (varoco-export concatenates and indexes " +
                 "internally); export_shards=${params.export_shards} is ignored"
    // Fail at launch, not once per shard. On AWS the binary lives in the container.
    if( willExport && params.platform != 'aws' && !workflow.stubRun
            && params.export_bin.toString().contains('/') ) {
        if( !java.nio.file.Files.isExecutable(file(params.export_bin.toString())) )
            error "export_bin ${params.export_bin} is not an executable file. Build it with " +
                  "`cargo build --release -p glnexus-export`; a plain `cargo build --release` " +
                  "builds only varoco"
    }

    if( !(params.region_queue in ['spot', 'ondemand']) )
        error "region_queue must be 'spot' or 'ondemand' (got '${params.region_queue}')"

    if( params.platform == 'aws' && params.mode == 'sharded_central' )
        error "sharded_central is not supported on platform=aws (needs a high-throughput shared " +
              "scratch / FSx). Use mode=single or mode=sharded_region on AWS."

    // ONE convention for both destination params: the caller supplies a FULL URI, scheme included.
    // Forced by workDir, which is genuinely dual-mode — the parcc profile points it at a local
    // /vast path while aws points it at s3:// — so a scheme can never be prepended internally
    // without breaking SLURM. output_bucket follows the same rule for consistency, even though
    // PUBLISH itself is S3-only (`aws s3 cp` rejects local->local).
    //
    // Both are checked BEFORE any work, for the same reason as the fai check above: they are only
    // consumed at the very end (PUBLISH) or deep in the session (workDir), so a malformed value
    // otherwise surfaces after a multi-day run is already paid for.
    def resolvedOutputBucket = null
    if( params.output_bucket ) {
        def bucket = params.output_bucket.toString().trim().replaceAll('/+$', '')
        // Trailing slashes are stripped first: s3://bucket/prefix//<chrom>/ would put the store
        // under "prefix//<chrom>/", since S3 treats the empty path segment literally.
        if( !(bucket ==~ '(?i)^s3://[^/]+(/.*)?$') )
            error "output_bucket must be a full S3 URI — 's3://bucket' or 's3://bucket/prefix' " +
                  "(got '${params.output_bucket}'). PUBLISH copies with `aws s3 cp`, which cannot " +
                  "write to a local path."
        resolvedOutputBucket = bucket
        // --mode export publishes no store; its destination is logged below.
        if( params.mode != 'export' )
            log.info "varoco-nf: publishing store to ${resolvedOutputBucket}/${runName}/"
    }
    // store_backend s3 replaces EFS staging and PUBLISH with a server-side splice into output_bucket.
    def storeOnS3 = params.store_backend.toString() == 's3'
    def resolvedRegionStores = null
    if( storeOnS3 ) {
        if( params.platform != 'aws' || params.mode != 'sharded_region' )
            error "store_backend s3 needs --platform aws and --mode sharded_region " +
                  "(got platform=${params.platform}, mode=${params.mode})"
        if( !resolvedOutputBucket )
            error "store_backend s3 writes the store straight to output_bucket; set " +
                  "--output_bucket s3://bucket[/prefix]"
        if( params.export_format )
            error "store_backend s3 keeps no EFS store for an AWS export to read; export from the " +
                  "published files instead"
        def root = (params.region_store_bucket ?: params.nf_work_bucket)?.toString()?.trim()?.replaceAll('/+$', '')
        if( !root || !(root ==~ '(?i)^s3://[^/]+(/.*)?$') )
            error "store_backend s3 needs region_store_bucket (or nf_work_bucket) as a full S3 URI " +
                  "(got '${root}')"
        resolvedRegionStores = "${root}/region-stores/${runName}"
        log.info "varoco-nf: store_backend s3 — region stores under ${resolvedRegionStores}/, " +
                 "store written to ${resolvedOutputBucket}/${runName}/"
    }
    // PUBLISH only exists on the AWS paths, so only there is the EFS store a second copy.
    def reapPublishedStore = params.platform == 'aws' && resolvedOutputBucket && !storeOnS3 &&
                             params.mode != 'export' && params.cleanup_published_store.toString() == 'true'
    if( reapPublishedStore )
        log.info "varoco-nf: the EFS copy of the store is deleted once published (cleanup_published_store)"

    // With an output_bucket configured the exported BCF/VCF/GDS lands in the SAME S3 prefix as the
    // published store, not on EFS — the export is a final artifact, and keeping it beside the store
    // is what makes the bucket a self-contained copy of the run. Without one it stays on the store
    // FS, as before. The AWS export writes either destination from inside the task, so this is a
    // free choice there; on-prem it publishes through the head, which needs S3 credentials for an
    // s3:// destination (the parcc profile's AWS_PROFILE).
    def resolvedExportOutdir = resolvedOutputBucket ? "${resolvedOutputBucket}/${runName}" : resolvedOutdir
    if( params.export_format )
        log.info "varoco-nf: export destination ${resolvedExportOutdir}"

    // nf_work_bucket feeds ONLY the aws profile's workDir expression, and that GString is
    // interpolated at profile-parse time — before CLI params are overlaid. So a CLI
    // --nf_work_bucket never reaches it and you silently get workDir = "null/nf-work/<chrom>".
    // Catch it here instead of discovering it in the work tree.
    if( params.nf_work_bucket ) {
        def wb = params.nf_work_bucket.toString().trim()
        if( !(wb ==~ '(?i)^[a-z][a-z0-9+.-]*://[^/]+(/.*)?$' || wb.startsWith('/')) )
            error "nf_work_bucket must be a full URI ('s3://bucket[/prefix]') or an absolute path " +
                  "(got '${wb}') — it is interpolated whole into workDir, which is local on SLURM " +
                  "and s3:// on AWS."
    }
    def resolvedWorkDir = workflow.workDir.toString()
    if( resolvedWorkDir.startsWith('null') || resolvedWorkDir.contains('/null/') )
        error "workDir resolved to '${resolvedWorkDir}' — params.nf_work_bucket did not reach it. " +
              "It is read at profile-parse time, before CLI params, so a CLI --nf_work_bucket has " +
              "no effect: pass `-w s3://<bucket>/nf-work/<chrom>` explicitly, or set nf_work_bucket " +
              "in a config/profile file."

    if( params.mode == 'single' ) {
        log.info "varoco-nf: mode=single platform=${params.platform} contig=${params.chrom} run=${runName} -> ${resolvedOutdir}"
        if( params.platform == 'aws' ) {
            // VALUE channels (not fromPath, which yields a 1-item QUEUE): a queue would pair by
            // index with the multi-item `beds` and stop at the shortest -> only 1 region runs.
            gvcf_ch = Channel.value(file(params.gvcf_list))
            bed_ch  = Channel.value(file(params.region_bed))
            store_tok = RUN_SINGLE_AWS( Channel.value(resolvedOutdir), gvcf_ch, bed_ch )
            if( resolvedOutputBucket ) { PUBLISH( store_tok, resolvedOutputBucket ) }
        } else {
            store_tok = RUN_SINGLE( Channel.value(resolvedOutdir) )
        }
        if( params.export_format ) {
            store_ready = store_tok.collect().map { resolvedOutdir }
            DO_EXPORT( store_ready, resolvedExportOutdir.toString(), '', '' )
        }
        if( reapPublishedStore )
            REAP_PUBLISHED_STORE( store_tok, PUBLISH.out,
                                  params.export_format ? DO_EXPORT.out.collect() : Channel.value('no export') )
    } else if( params.mode == 'sharded_central' ) {
        log.info "varoco-nf: mode=sharded_central shards=${params.shards} scratch=${resolvedShared}"
        SHARDED_CENTRAL( Channel.value(resolvedShared), Channel.value(resolvedOutdir) )
        if( params.export_format ) {
            store_ready = SHARDED_CENTRAL.out[0].collect().map { resolvedOutdir }
            DO_EXPORT( store_ready, resolvedExportOutdir.toString(), '', '' )
        }
    } else if( params.mode == 'sharded_region' ) {
        log.info "varoco-nf: mode=sharded_region platform=${params.platform} chunks=${params.region_chunks} -> ${resolvedOutdir}"
        if( params.platform == 'aws' ) {
            // VALUE channels (not fromPath, which yields a 1-item QUEUE): a queue would pair by
            // index with the multi-item `beds` and stop at the shortest -> only 1 region runs.
            gvcf_ch = Channel.value(file(params.gvcf_list))
            bed_ch  = Channel.value(file(params.region_bed))
            if( storeOnS3 ) {
                store_tok = SHARDED_REGION_S3( Channel.value("${resolvedOutputBucket}/${runName}"),
                                               Channel.value(resolvedRegionStores), gvcf_ch, bed_ch )
            } else {
                store_tok = SHARDED_REGION_AWS( Channel.value(resolvedOutdir), gvcf_ch, bed_ch )
                if( resolvedOutputBucket ) { PUBLISH( store_tok, resolvedOutputBucket ) }
            }
        } else {
            store_tok = SHARDED_REGION( Channel.value(resolvedOutdir) )
        }
        if( params.export_format ) {
            store_ready = store_tok.collect().map { resolvedOutdir }
            DO_EXPORT( store_ready, resolvedExportOutdir.toString(), '', '' )
        }
        if( reapPublishedStore )
            REAP_PUBLISHED_STORE( store_tok, PUBLISH.out,
                                  params.export_format ? DO_EXPORT.out.collect() : Channel.value('no export') )
    } else if( params.mode == 'export' ) {
        if( !params.export_format )
            error "--mode export requires --export_format (${exportFormats.join(' | ')})"
        def store = params.input_store ?: resolvedOutdir
        def storeEtags = ''
        def sidecarPresent = ''
        if( store.toString().startsWith('s3://') ) {
            store = store.toString().replaceAll('/+$', '')
            def exportOutdir = resolvedExportOutdir.toString()
            if( params.platform != 'aws' )
                error "an s3:// --input_store needs --platform aws (-profile aws): only the AWS export " +
                      "reads a store from S3 (got platform=${params.platform})"
            if( !exportOutdir.startsWith('s3://') )
                error "an s3:// --input_store needs --output_bucket s3://bucket[/prefix]: its export is " +
                      "joined inside S3 and has no EFS destination (got ${exportOutdir})"
            if( !(params.export_format in ['bcf', 'vcf', 'vcf-compact']) )
                error "an s3:// --input_store supports --export_format bcf | vcf | vcf-compact " +
                      "(got '${params.export_format}')"
            if( params.export_regions_file )
                error "an s3:// --input_store does not support --export_regions_file: varoco-export " +
                      "rejects --regions-file for S3 input. Use --export_regions"
            if( exportOutdir == store || exportOutdir.startsWith("${store}/") )
                error "the export destination ${exportOutdir} is under --input_store ${store}; " +
                      "point --output_bucket outside the store"
            (storeEtags, sidecarPresent) = checkS3Store(store)
            log.info "varoco-nf: S3 store pinned at launch: ${storeEtags}"
            def joinedName = [bcf: 'bcf', vcf: 'vcf.gz', 'vcf-compact': 'compact.vcf.gz'][params.export_format]
            checkJoinDestination(exportOutdir, "${params.chrom}.${joinedName}".toString())
        } else if( params.platform != 'aws' && !file("${store}/genotypes_columnar.parquet").exists() ) {
            // Fail at launch, not once per shard. On AWS the store is on EFS, not the launch host.
            error "--mode export: ${store} is not a Varoco store (no genotypes_columnar.parquet). " +
                  "--input_store must be the directory holding genotypes_columnar.parquet, " +
                  "unified_sites.parquet and sample_map.parquet"
        }
        log.info "varoco-nf: mode=export platform=${params.platform} format=${params.export_format} store=${store} -> ${resolvedExportOutdir}"
        DO_EXPORT( Channel.value(store), resolvedExportOutdir.toString(), storeEtags, sidecarPresent )
    } else {
        error "Unknown params.mode='${params.mode}' (expected: single | sharded_central | sharded_region | export)"
    }
}
