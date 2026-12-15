#!/usr/bin/env bash
# The vcz correctness gate: export .vcz and .bcf from ONE store and compare every cell.
# The BCF exporter is validated at 0 / 63,620,000 against the GLnexus C++ CLI, which is what
# makes it a trustworthy oracle here rather than a sibling of unknown quality.
#
# Usage: ./scripts/validate_vcz_5k.sh [store] [contig]
set -euo pipefail
STORE="${1:-t_base}"
CONTIG="${2:-chr19}"
OUT="target/vcz_gate"
# EXTRA_FLAGS (e.g. --enable-qc) is appended to every varoco-export call, here and in
# make_vcz_fixture.sh, so the same comparison runs on masked exports -- except the .plain.bcf
# exports, which leave it off on purpose to stay the unmasked local-allele oracle.
read -ra extra_flags <<< "${EXTRA_FLAGS:-}"

./scripts/make_vcz_fixture.sh "$STORE" "$CONTIG" "$OUT"

# A masked store keeps the local alleles of the pre-mask genotype, so with EXTRA_FLAGS they are
# checked against an export made without them.
store_local_alleles=()
if [ "${#extra_flags[@]}" -gt 0 ]; then
    ./target/release/varoco-export --format bcf --input-dir "$STORE" --contig "$CONTIG" \
        --liftover-fields --output "$OUT/store.plain.bcf"
    store_local_alleles=(--local-alleles-from "$OUT/store.plain.bcf")
fi

echo "== whole store =="
uv run --with zarr,numcodecs,numpy,cyvcf2 python scripts/compare_vcz.py \
    "${store_local_alleles[@]}" "$OUT/store.vcz" "$OUT/store.bcf"

echo "== --samples-file subset =="
uv run --with zarr,numcodecs,numpy python -c "
import zarr
for name in zarr.open_group('$OUT/store.vcz', mode='r')['sample_id'][:25]:
    print(name)
" > "$OUT/keep.txt"
rm -rf "$OUT/subset.vcz" "$OUT/subset.bcf"
./target/release/varoco-export --format vcz --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --samples-file "$OUT/keep.txt" --output "$OUT/subset.vcz" "${extra_flags[@]}"
./target/release/varoco-export --format bcf --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --samples-file "$OUT/keep.txt" --output "$OUT/subset.bcf" "${extra_flags[@]}"
subset_local_alleles=()
if [ "${#extra_flags[@]}" -gt 0 ]; then
    ./target/release/varoco-export --format bcf --input-dir "$STORE" --contig "$CONTIG" \
        --liftover-fields --samples-file "$OUT/keep.txt" --output "$OUT/subset.plain.bcf"
    subset_local_alleles=(--local-alleles-from "$OUT/subset.plain.bcf")
fi
uv run --with zarr,numcodecs,numpy,cyvcf2 python scripts/compare_vcz.py \
    "${subset_local_alleles[@]}" "$OUT/subset.vcz" "$OUT/subset.bcf"

echo "== --jobs $(nproc) must equal --jobs 1 =="
rm -rf "$OUT/serial.vcz"
./target/release/varoco-export --format vcz --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --jobs 1 --output "$OUT/serial.vcz" "${extra_flags[@]}"
diff -r "$OUT/serial.vcz" "$OUT/store.vcz" \
    && echo "byte-identical across --jobs" \
    || { echo "FAIL: --jobs changed the bytes" >&2; exit 1; }

# Companions sit outside the diff above, and a join's bytes differ from a direct write's: compare rows.
if [ "${#extra_flags[@]}" -gt 0 ]; then
    uv run --with polars python -c "
import sys
import polars as pl
serial = pl.read_parquet('$OUT/serial.vcz.qc.parquet')
sharded = pl.read_parquet('$OUT/store.vcz.qc.parquet')
if serial.height == 0:
    sys.exit('FAIL: the --jobs 1 companion has zero rows: nothing was compared')
if not sharded.equals(serial):
    sys.exit(f'FAIL: the --jobs companion differs from --jobs 1 ({sharded.height:,} vs {serial.height:,} rows)')
print(f'companion rows identical across --jobs ({serial.height:,} rows)')
"
fi
