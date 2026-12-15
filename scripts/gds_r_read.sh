#!/usr/bin/env bash
# Usage: gds_r_read.sh <file.gds> <node.path>
#   Override the container with GDS_SIF=/path/to.sif; otherwise the first existing
#   candidate below is used.
set -euo pipefail
SIF="${GDS_SIF:-}"
if [[ -z "$SIF" ]]; then
  for cand in \
    "$HOME/images/r-base-gds-fuse-digest.4.5.1.sif" \
    "$HOME/VSCodeProjects/vcf2gds_converter/r-base-gds-fuse-digest.4.5.1.sif"; do
    [[ -f "$cand" ]] && { SIF="$cand"; break; }
  done
fi
[[ -f "$SIF" ]] || { echo "R container not found; set GDS_SIF=/path/to.sif" >&2; exit 1; }
singularity exec "$SIF" Rscript -e '
  a <- commandArgs(TRUE); library(gdsfmt)
  f <- openfn.gds(a[1]); print(f)
  cat("NODE ", a[2], ":\n"); print(read.gdsn(index.gdsn(f, a[2])))
  closefn.gds(f)
' "$1" "$2"
