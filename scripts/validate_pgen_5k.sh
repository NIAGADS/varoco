#!/usr/bin/env bash
# Oracle gate for --format pgen: export .pgen and .vcf from the same store, have plink2
# decode the .pgen back to VCF, and require identical genotypes (half-calls normalized to
# fully missing on both sides -- .pgen has no half-call representation, same limit as .bed).
set -euo pipefail
STORE="${1:-test_5k}"
CONTIG="${2:-chr19}"
BIN="${VAROCO_EXPORT:-./target/release/varoco-export}"
[ -x "$BIN" ] || { echo "build first: cargo build --release -p glnexus-export" >&2; exit 1; }
# EXTRA_FLAGS (e.g. --enable-qc) is appended to every varoco-export call, so the same comparison
# runs on masked exports.
read -ra extra_flags <<< "${EXTRA_FLAGS:-}"
command -v plink2 >/dev/null || { echo "plink2 not on PATH" >&2; exit 1; }
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "== exporting $STORE to PGEN and VCF =="
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format pgen --output "$WORK/ours" "${extra_flags[@]}"
"$BIN" --input-dir "$STORE" --contig "$CONTIG" --format vcf  --output "$WORK/ours.vcf.gz" "${extra_flags[@]}"

echo "== decoding .pgen back through plink2 =="
# No --keep-allele-order: .pvar states REF/ALT explicitly and the header's provisional-REF flag
# marks REF authoritative, unlike .bed where plink would otherwise reassign A1 to the minor allele.
plink2 --pfile "$WORK/ours" --export vcf --out "$WORK/plink2" >/dev/null

SITES=$(grep -vc '^#' "$WORK/ours.pvar")
[ "$SITES" -gt 0 ] || { echo "FAIL: .pvar has no variant rows" >&2; exit 1; }
echo "sites: $SITES"

echo "== comparing genotypes =="
uv run --with cyvcf2 python scripts/compare_pgen_roundtrip.py \
    "$WORK/ours.vcf.gz" "$WORK/plink2.vcf"
