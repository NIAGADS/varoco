#!/usr/bin/env Rscript
# Dump a GDS's annotation/format/{GQ,AD} leaves to raw little-endian int32, for comparison against
# a BCF export of the same store (scripts/compare_gds_format.py).
#
# `as.vector` on an R matrix is COLUMN-major, which is exactly the leaf's on-disk element order:
# the leaf is (n_samples x total_columns), so a column -- one variant for Number=1, one allele of
# one variant for Number=R -- is contiguous and holds every sample.
suppressMessages(library(gdsfmt))
args <- commandArgs(TRUE)
gds <- args[1]; outdir <- args[2]; tag <- args[3]

f <- openfn.gds(gds)
for (key in c("GQ", "AD")) {
    matrix_node <- read.gdsn(index.gdsn(f, paste0("annotation/format/", key, "/data")))
    at_data <- read.gdsn(index.gdsn(f, paste0("annotation/format/", key, "/@data")))
    cat(tag, key, "dim:", dim(matrix_node), " variants:", length(at_data), "\n")

    con <- file(file.path(outdir, paste0(tag, ".", key, ".i32")), "wb")
    writeBin(as.integer(as.vector(matrix_node)), con, size = 4L)
    close(con)

    con <- file(file.path(outdir, paste0(tag, ".", key, ".atdata.i32")), "wb")
    writeBin(as.integer(at_data), con, size = 4L)
    close(con)
}
closefn.gds(f)
