// Platform-aware export entry: branch to EXPORT_AWS (path-staged concat) on AWS, else the
// on-prem EXPORT. Branching inside a workflow body is valid; a Groovy closure calling a
// sub-workflow is not.
include { EXPORT     } from '../export.nf'
include { EXPORT_AWS } from './export_aws.nf'

workflow DO_EXPORT {
    take:
      store
      outdir           // a plain value: EXPORT_AWS routes on its scheme and store_etags
      store_etags      // S3 store only: name=etag,... pinned at launch; empty otherwise
      sidecar_present  // S3 store only: 'true' | 'false' from launch; empty otherwise
    main:
      if( params.platform == 'aws' ) {
          done = EXPORT_AWS( store, outdir, store_etags, sidecar_present )
      } else {
          // On-prem has no PUBLISH, so nothing waits on the export there.
          EXPORT( store, outdir )
          done = Channel.empty()
      }
    emit:
      done
}
