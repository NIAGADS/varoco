#!/usr/bin/env bash
# Stub-run of sharded_region's SPLIT stage across all three density sources.
#
# Why this test exists: a broken density path does not fail, it DEGRADES — SPLIT falls back to
# an equal-base-pair split and the pipeline completes normally. So "the run succeeded" proves
# nothing, and scenario C below (density BEDs must DIFFER from equal-bp) is the only assertion
# that catches the regression.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
ROOT=".."
BIN="${VAROCO_BIN:-$ROOT/target/release/varoco}"
MAP="$PWD/assets/test-density-chr19.map"
PARQUET="$ROOT/test_5k/unified_sites.parquet"
CHUNKS=4
fail=0

[ -x "$BIN" ] || { echo "check_stub_density: FAIL (no binary at $BIN)"; exit 1; }
[ -s "$MAP" ] || { echo "check_stub_density: FAIL (no fixture at $MAP)"; exit 1; }

gen_expect() {   # $1=out_dir  $2...=extra params to the binary
  local out_dir="$1"; shift
  # rm -rf before mkdir: without this, a binary-level regression that makes --split-density
  # fail or no-op would silently read back region_*.bed left over from an earlier successful
  # run, and "guard the guard" below would compare against stale data instead of catching it.
  rm -rf "$out_dir"
  mkdir -p "$out_dir"
  local err
  if ! err=$("$BIN" --bed "$ROOT/region.chr19.small-variants.bed" --split-regions "$CHUNKS" \
      "$@" --split-out-dir "$out_dir" 2>&1 >/dev/null); then
    echo "check_stub_density: FAIL (ground-truth generation failed for $out_dir)"
    echo "--- $BIN stderr ---"
    echo "$err"
    exit 1
  fi
}

run_stub() {   # $1=tag  $2...=extra params
  local tag="$1"; shift
  local base="runs/_stub_density/$tag"
  rm -rf "$base"
  # -w is REQUIRED. SPLIT_REGION has no publishDir, so its region_*.bed stay in the Nextflow
  # WORK dir and never appear under --storage_base (which only ever receives the published
  # store). The test profile sets no workDir, so without -w they land in the SHARED
  # varoco-nf/work and mix with beds from every other run in the tree.
  nextflow run main.nf -stub-run -profile test --mode sharded_region \
      -w "$PWD/$base/work" --bin "$(readlink -f "$BIN")" \
      --region_chunks "$CHUNKS" --storage_base "$PWD/$base" "$@" \
      > "runs/_stub_density_$tag.log" 2>&1
  # Recorded to a file, not a variable: this function's caller captures its stdout via
  # `$(run_stub ...)`, which runs the whole function body in a subshell — a plain variable
  # assignment here would vanish when the subshell exits, hiding a Nextflow crash from the caller.
  echo $? > "runs/_stub_density_$tag.status"
  # -type f is REQUIRED: RUN_REGION declares `input: path region_bed`, so Nextflow stages a
  # SYMLINK to each bed into every RUN_REGION work dir. Without it find returns 2N entries
  # ordered by hash directory, and `cat` yields doubled, scrambled content.
  find "$base/work" -type f -name 'region_[0-9]*.bed' 2>/dev/null | sort | xargs -r cat
}

# A Nextflow crash unrelated to density logic degrades into "collected zero beds", which
# scenario A's own guard reports clearly but B/C would otherwise misreport as "disagree" or
# "not equal-bp" — the right verdict for the wrong stated reason. Name this failure explicitly,
# with the log file, so a debugging session gets aimed at the actual cause.
check_run_status() {   # $1=tag  $2=scenario label
  local tag="$1" label="$2" status
  status=$(cat "runs/_stub_density_$tag.status" 2>/dev/null || echo 1)
  if [ "$status" -ne 0 ]; then
    echo "  FAIL: nextflow run exited $status for scenario $label (tag '$tag') — see runs/_stub_density_$tag.log"
    return 1
  fi
  return 0
}

mkdir -p runs/_stub_density
# Expected splits, computed directly by the binary — the stub run must reproduce these exactly.
gen_expect runs/_stub_density/_expect_map --split-density "$MAP"
gen_expect runs/_stub_density/_expect_bp
EXPECT_DENSITY=$(cat runs/_stub_density/_expect_map/region_*.bed)
EXPECT_EQUALBP=$(cat runs/_stub_density/_expect_bp/region_*.bed)

# Guard the guard: if these two were identical the whole test would be vacuous.
if [ "$EXPECT_DENSITY" = "$EXPECT_EQUALBP" ]; then
  echo "check_stub_density: FAIL (fixture does not distinguish density from equal-bp)"; exit 1
fi

echo "=== A: --region_density <map> ==="
GOT_A=$(run_stub map --region_density "$MAP")
if ! check_run_status map A; then
  fail=1
# Collecting nothing must fail loudly: an empty GOT_A would otherwise read as a mere string
# mismatch, hiding a layout change (e.g. SPLIT_REGION gaining a publishDir) behind a wrong-looking
# diff. This is how the first draft of this test silently collected zero beds.
elif [ -z "$GOT_A" ]; then
  echo "  FAIL: collected no region beds — check the workDir layout"; fail=1
elif [ "$GOT_A" = "$EXPECT_DENSITY" ]; then echo "  PASS: map split matches the binary"
else echo "  FAIL: map split differs from the binary"; fail=1; fi

echo "=== B: --region_density <parquet> (dual-accept) ==="
if [ -s "$PARQUET" ]; then
  GOT_B=$(run_stub parquet --region_density "$(readlink -f "$PARQUET")")
  if ! check_run_status parquet B; then
    fail=1
  elif [ -z "$GOT_B" ]; then
    echo "  FAIL: collected no region beds — check the workDir layout"; fail=1
  elif [ "$GOT_B" = "$EXPECT_DENSITY" ]; then echo "  PASS: parquet split matches the map split"
  else echo "  FAIL: parquet and map disagree"; fail=1; fi
else
  echo "  SKIP: no $PARQUET (run scripts/run_5k.sh to create it)"
fi

echo "=== C: no density -> equal-bp, and DIFFERENT from A ==="
GOT_C=$(run_stub none)
if ! check_run_status none C; then
  fail=1
elif [ -z "$GOT_C" ]; then
  echo "  FAIL: collected no region beds — check the workDir layout"; fail=1
elif [ "$GOT_C" = "$EXPECT_EQUALBP" ] && [ "$GOT_C" != "$EXPECT_DENSITY" ]; then
  echo "  PASS: falls back to equal-bp and is distinguishable from the density split"
else
  echo "  FAIL: no-density split is not equal-bp, or is indistinguishable from density"; fail=1
fi

if [ $fail -eq 0 ]; then echo "check_stub_density: PASS"; else echo "check_stub_density: FAIL"; fi
exit $fail
