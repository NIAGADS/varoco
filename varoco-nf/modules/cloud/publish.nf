// Copy the finished EFS store to a durable S3 bucket. Runs only when params.output_bucket is set.
// A chained EXPORT still reads the faster EFS copy; S3 holds the system-of-record copy, and
// REAP_PUBLISHED_STORE removes the EFS one after both finish (cleanup_published_store).
process PUBLISH {
    tag "publish:${params.run_name ?: params.chrom}"
    cpus 1

    input:
    val store_tok      // store token = ".../genotypes_columnar.parquet" (a FILE, not the dir)
    val dest           // FULL S3 URI, "s3://bucket[/prefix]", no trailing slash. Validated in
                       // main.nf rather than read from params here, so a malformed value fails at
                       // submit instead of after a multi-day run.

    output:
    val "${dest}/${params.run_name ?: params.chrom}/"

    script:
    // The upstream token is the store's genotypes_columnar.parquet path; publish its PARENT dir
    // so unified_sites/sample_map/format_fields go too. `aws s3 cp --recursive` needs a directory.
    """
    set -euo pipefail
    store_dir="\$(dirname ${store_tok})"
    aws s3 cp --recursive "\$store_dir" ${dest}/${params.run_name ?: params.chrom}/
    """

    stub:
    """
    echo "stub publish ${store_tok} -> ${dest}/${params.run_name ?: params.chrom}/"
    """
}

// Delete the EFS copy of a store once it is safely in S3. EFS costs ~13x S3 per GB (82k chrX is
// 3.49 TB, ~$1,000/month on EFS), and nothing reads the copy after PUBLISH and any chained export.
// Only the store's own files go, each only after its S3 object is confirmed the same size; any
// other file keeps the directory in place.
process REAP_PUBLISHED_STORE {
    tag "reap-efs:${params.run_name ?: params.chrom}"
    cpus 1

    input:
    val store_tok      // the store's genotypes_columnar.parquet on EFS
    val published      // PUBLISH's output: "s3://bucket[/prefix]/<run>/"
    val export_done    // a gate only: arrives once every chained export task has placed its output

    output:
    val published

    script:
    """
    set -euo pipefail
    store_dir="\$(dirname ${store_tok})"
    location="${published}"
    location="\${location#s3://}"
    bucket="\${location%%/*}"
    prefix="\${location#*/}"

    # Verify every file before deleting any, so a mismatch leaves the whole store on EFS. A file
    # already gone is a retry of an earlier reap, not an error.
    verified=()
    for f in genotypes_columnar.parquet unified_sites.parquet sample_map.parquet format_fields.parquet; do
        [ -e "\$store_dir/\$f" ] || continue
        efs_bytes=\$(stat -c %s "\$store_dir/\$f")
        s3_bytes=\$(aws s3api head-object --bucket "\$bucket" --key "\${prefix}\$f" --query ContentLength --output text)
        if [ "\$efs_bytes" != "\$s3_bytes" ]; then
            echo "[reap] \$f is \$efs_bytes bytes on EFS but \$s3_bytes in ${published} — keeping the EFS store" >&2
            exit 1
        fi
        verified+=("\$store_dir/\$f")
    done
    if [ \${#verified[@]} -gt 0 ]; then
        rm -f "\${verified[@]}"
    fi
    echo "[reap] removed \${#verified[@]} store file(s) from \$store_dir, verified against ${published}" >&2
    rmdir "\$store_dir" 2>/dev/null || echo "[reap] \$store_dir still holds other files; left in place" >&2
    """

    stub:
    """
    echo "stub reap ${store_tok} (published ${published})"
    """
}
