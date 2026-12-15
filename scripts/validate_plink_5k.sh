#!/usr/bin/env bash
# Round-trip gate: export the 5k store to PLINK, decode it back through plink 1.9, and check
# the genotypes against our own BCF export of the same store. Run from the repo root.
#
# Expected differences are ONLY the documented lossy mapping:
#   - half-calls and no-calls  -> ./.
#   - multiallelic sites       -> one row per ALT, other-ALT slots missing
# Anything else is a bug.
set -euo pipefail

STORE="${1:-test_5k}"
CONTIG="${2:-chr19}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

BIN=target/release/varoco-export
[ -x "$BIN" ] || { echo "build first: cargo build --release -p glnexus-export"; exit 1; }
# EXTRA_FLAGS (e.g. --enable-qc) is appended to every varoco-export call, so the same comparison
# runs on masked exports.
read -ra extra_flags <<< "${EXTRA_FLAGS:-}"

echo "== exporting $STORE to BCF and PLINK =="
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format bcf   --output "$WORK/ref.bcf" "${extra_flags[@]}"
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format plink --output "$WORK/out.bed" "${extra_flags[@]}"

if [ ! -s "$WORK/out.bim" ]; then
    echo "FAIL: exported .bim is empty — nothing to validate for $STORE $CONTIG"
    exit 1
fi

echo "== decoding .bed back through plink 1.9 =="
# --keep-allele-order is REQUIRED: without it plink reassigns A1 to the minor allele, swapping
# REF/ALT and inverting the dosage on every row whose ALT is the major allele (~5% of test_5k).
plink --bfile "$WORK/out" --keep-allele-order --recode vcf \
      --out "$WORK/roundtrip" --allow-extra-chr >/dev/null

echo "== comparing genotypes =="
uv run --with cyvcf2 python scripts/compare_plink_roundtrip.py \
    "$WORK/ref.bcf" "$WORK/roundtrip.vcf"
