#!/usr/bin/env bash
# Build the .vcz and .bcf pair the Python cross-checks read. Both come from ONE store, so any
# difference between them is an encoder difference and nothing else.
set -euo pipefail
STORE="${1:-t_base}"
CONTIG="${2:-chr19}"
OUT="${3:-target/vcz_fixture}"
# EXTRA_FLAGS (e.g. --enable-qc) is appended to every varoco-export call, so the same comparison
# runs on masked exports.
read -ra extra_flags <<< "${EXTRA_FLAGS:-}"

cargo build --release -p glnexus-export
# tests/python/test_zarr_fixture.py reads target/vcz_fixture_store, written by this test --
# without running it here, `pytest tests/python -q` after this script exits 0 having skipped
# every test that depends on it.
cargo test -p glnexus-zarr --test write_fixture_store
rm -rf "$OUT"
mkdir -p "$OUT"
./target/release/varoco-export --format vcz --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --jobs "$(nproc)" --output "$OUT/store.vcz" "${extra_flags[@]}"
./target/release/varoco-export --format bcf --input-dir "$STORE" --contig "$CONTIG" \
    --liftover-fields --output "$OUT/store.bcf" "${extra_flags[@]}"
echo "wrote $OUT/store.vcz and $OUT/store.bcf"
