#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
#
# Per-sample GT concordance between two joint-called VCFs of the same samples
# (Varoco and GLnexus in the paper), using gt_concordance.varoco-glnexus.py.
#
# Usage:
#   run_gt_concordance.sh [-r CHR:START-END] [-n NAME] VAROCO.vcf.gz GLNEXUS.vcf.gz OUTDIR
#
#   -r REGION  compare only records whose POS lies in REGION (needs .csi or .tbi indexes)
#   -n NAME    prefix for the output files (default: REGION, or the first VCF's file name)
#
# Environment: BCFTOOLS (default: bcftools), PYTHON (default: python3).
#
# Both VCFs must hold one contig (or be restricted to one with -r) and the same set of samples.
# Samples of the second VCF are reordered to the first VCF's order. Outputs are described in
# gt_concordance.varoco-glnexus.py; OUTDIR/NAME.samples.txt records the sample order used.
set -euo pipefail

BCFTOOLS=${BCFTOOLS:-bcftools}
PYTHON=${PYTHON:-python3}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SCRIPT="$HERE/gt_concordance.varoco-glnexus.py"

usage() { sed -n '7,13p' "$0" | sed 's/^# \{0,1\}//' >&2; exit 2; }

REGION="" NAME=""
while getopts ":r:n:h" opt; do
    case $opt in
        r) REGION=$OPTARG ;;
        n) NAME=$OPTARG ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 3 ]] || usage
VCF_V=$1 VCF_G=$2 OUT=$3
NAME=${NAME:-${REGION:-$(basename "$VCF_V" .vcf.gz)}}

for f in "$VCF_V" "$VCF_G"; do
    [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
    if [[ -n "$REGION" && ! -f "$f.csi" && ! -f "$f.tbi" ]]; then
        echo "ERROR: -r needs an index: $f.csi or $f.tbi" >&2; exit 1
    fi
done
command -v "$BCFTOOLS" >/dev/null || { echo "ERROR: bcftools not found (set BCFTOOLS)" >&2; exit 1; }

REG=()
[[ -n "$REGION" ]] && REG=(-r "$REGION" --regions-overlap pos)

mkdir -p "$OUT"
SAMPLES="$OUT/$NAME.samples.txt"
"$BCFTOOLS" query -l "$VCF_V" > "$SAMPLES"
cmp -s <(sort "$SAMPLES") <("$BCFTOOLS" query -l "$VCF_G" | sort) \
    || { echo "ERROR: the two VCFs hold different sample sets" >&2; exit 1; }

# Named pipes rather than process substitution, so a bcftools failure is caught below.
FIFOS=$(mktemp -d)
trap 'rm -rf "$FIFOS"' EXIT
mkfifo "$FIFOS/varoco" "$FIFOS/glnexus"
FMT='%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n'
"$BCFTOOLS" query ${REG[@]+"${REG[@]}"} -f "$FMT" "$VCF_V" > "$FIFOS/varoco" & PID_V=$!
"$BCFTOOLS" query ${REG[@]+"${REG[@]}"} -S "$SAMPLES" -f "$FMT" "$VCF_G" > "$FIFOS/glnexus" & PID_G=$!

echo "[$(date)] $NAME: start" >&2
STATUS=0
"$PYTHON" -u "$SCRIPT" "$NAME" "$FIFOS/varoco" "$FIFOS/glnexus" "$SAMPLES" "$OUT" || STATUS=$?
if [[ $STATUS -ne 0 ]]; then
    # A writer whose pipe was never opened would block forever.
    kill "$PID_V" "$PID_G" 2>/dev/null || true
    wait "$PID_V" "$PID_G" 2>/dev/null || true
else
    wait "$PID_V" || { echo "ERROR: bcftools query failed for $VCF_V" >&2; STATUS=1; }
    wait "$PID_G" || { echo "ERROR: bcftools query failed for $VCF_G" >&2; STATUS=1; }
fi
[[ $STATUS -eq 0 ]] || { echo "ERROR: $NAME failed" >&2; exit "$STATUS"; }
echo "[$(date)] $NAME: done" >&2
