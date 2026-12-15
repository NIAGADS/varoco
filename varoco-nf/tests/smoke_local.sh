#!/usr/bin/env bash
# Real local smoke: runs all three modes on the 5k chr19 set with the actual binary.
# Hard gate: every mode emits a non-empty genotypes parquet AND sharded_central's
# assembly matches a 1-shard oracle over the SAME buckets (byte-identity, 0/0/0).
# Soft report: single-vs-central and central-vs-region cell diffs.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
ROOT=".."
R=runs/_smoke
rm -rf "$R"; mkdir -p "$R"

run_mode() {  # $1=mode  $2=extra
  echo "=== mode=$1 ==="
  nextflow run main.nf -profile test --mode "$1" --storage_base "$PWD/$R/$1" $2 2>&1 | tail -4
}

run_mode single ""
# The HARD GATE below re-genotypes a 1-shard oracle from sharded_central's persisted buckets +
# shard_manifest.json in scratch. --cleanup_intermediates (default true) deletes exactly those
# during ASSEMBLE, so the oracle cannot run — disable cleanup for this mode. (sample_map
# publishing is exercised under the default cleanup=true by the stub tests.)
run_mode sharded_central "--shards 4 --cleanup_intermediates false"
# region_chunks=5, NOT 4, on purpose: with 4 chunks no window boundary lands inside a site's span,
# so region mode never exercises boundary ownership at all. At 5 the boundary is 298637, which
# falls inside the span of 4 sites — each of those is read by BOTH adjacent regions (the index
# query is overlap-based) and must be emitted by exactly the one that owns its start. That is what
# retain_owned_sites enforces and what the hard gate below checks. Other splitting values, if this
# ever needs widening: 25 (3 boundaries, 6 sites) and 32 (1 boundary, 8 sites).
run_mode sharded_region "--region_chunks 5"

S="$R/single/varoco/chr19/genotypes_columnar.parquet"
C="$R/sharded_central/varoco/chr19/genotypes_columnar.parquet"
G="$R/sharded_region/varoco/chr19/genotypes_columnar.parquet"

fail=0
for f in "$S" "$C" "$G"; do
  if [ ! -s "$f" ]; then echo "GATE FAIL: empty/missing $f"; fail=1; fi
done

# Every published store must be COMPLETE for varoco-export: the genotype/site parquets AND
# sample_map.parquet (the modes historically stranded sample_map in the nf work/scratch tree).
for mode in single sharded_central sharded_region; do
  sm="$R/$mode/varoco/chr19/sample_map.parquet"
  if [ ! -s "$sm" ]; then echo "GATE FAIL: empty/missing $sm"; fail=1; fi
done

# ---- HARD GATE: sharded_central byte-identity vs a 1-shard oracle over the SAME buckets ----
# The NF central run left its persisted buckets/coverage/manifest in $SCRATCH (ASSEMBLE moved
# only the finals out to $C's dir). Re-genotype every bucket as a single shard, assemble, and
# require it to equal the 4-shard assembly $C cell-for-cell (the sharding invariant). Mirrors
# scripts/validate_sharding_5k.sh GATE A. Uses a temp manifest FILE (not process substitution —
# the binary may re-open the path, m5).
echo "=== HARD GATE: sharded_central byte-identity (1-shard oracle) ==="
SCRATCH="$R/sharded_central/varoco/scratch/chr19"
ORACLE="$R/_oracle"; mkdir -p "$ORACLE"
# The NF ASSEMBLE moved unified_sites.parquet (+ genotypes_columnar) OUT of $SCRATCH into the
# published dir (B3 — mv is the publish), so the scratch is no longer self-contained for
# re-genotyping. Restore the unified_sites.parquet the oracle's shard-genotype + assemble read.
cp "$(dirname "$C")/unified_sites.parquet" "$SCRATCH/unified_sites.parquet"
CF="--gvcf-list $ROOT/gvcf-list-5k.txt --bed $ROOT/region.chr19.small-variants.bed --required-dp 1 --genotyper streaming --mem-gbytes 2"
python3 -c "import json;m=json.load(open('$SCRATCH/shard_manifest.json'));m['shards']=[{'shard_id':0,'bucket_lo':0,'bucket_hi':m['num_buckets'],'start_site_idx':0,'end_site_idx':m['num_sites'],'site_count':m['num_sites']}];json.dump(m,open('$ORACLE/m.json','w'))"
"$ROOT/target/release/varoco" $CF --shard-id 0 --manifest "$ORACLE/m.json" --output-dir "$SCRATCH" 2>&1 | tail -1
"$ROOT/target/release/varoco" $CF --assemble  --manifest "$ORACLE/m.json" --output-dir "$SCRATCH" 2>&1 | tail -1
gate=$(uv run --with numpy,polars python "$ROOT/scripts/cell_diff.py" "$C" "$SCRATCH/genotypes_columnar.parquet" 2>&1)
echo "$gate" | grep -E 'cells|diffs' || echo "$gate" | tail -4
gt=$(echo "$gate"  | awk -F: '/GT   diffs/{gsub(/[ ,]/,"",$2);print $2}')
rnc=$(echo "$gate" | awk -F: '/RNC  diffs/{gsub(/[ ,]/,"",$2);print $2}')
dg=$(echo "$gate"  | awk -F: '/DP-GQ diffs/{gsub(/[ ,]/,"",$2);print $2}')
if [ "$gt" = "0" ] && [ "$rnc" = "0" ] && [ "$dg" = "0" ]; then
  echo "HARD GATE: byte-identity OK (0/0/0)"
else
  echo "HARD GATE FAIL: GT=$gt RNC=$rnc DP-GQ=$dg (expected 0/0/0)"; fail=1
fi

echo "=== SOFT REPORT: single vs central (expect ~hundreds: discovery wobble) ==="
uv run --with numpy,polars python "$ROOT/scripts/cell_diff.py" "$S" "$C" 2>&1 | grep -E 'cells|diffs' || true

echo "=== SOFT REPORT: central vs region (boundary effect, expect small/localized) ==="
uv run --with numpy,polars python "$ROOT/scripts/cell_diff.py" "$C" "$G" 2>&1 | grep -E 'cells|diffs|MISMATCH' || true

# ---- HARD GATE: sharded_region OWNERSHIP PARTITION across a SPLITTING boundary ----
# region_chunks=5 puts a window boundary at 298637, inside the span of 4 sites, so adjacent regions
# genuinely contend for sites here (at chunks=4 no boundary splits anything and this is all vacuous).
#
# What is gated is the PARTITION, not discovery fidelity. Each region keeps only sites whose start
# lies in its half-open window (retain_owned_sites) and COLLECT byte-copy-splices the regions with
# no filter pass, so the invariants are: every site emitted by exactly ONE region, none invented,
# and the spliced result in genomic order. A site count BELOW central is NOT a partition failure --
# region mode unifies per window, so an allele near a boundary can merge into a differently-anchored
# site than a whole-region run produces (the "boundary-approximate" caveat in README.md). That is
# reported above as a soft diff; double-emission or reordering is a real bug and fails here.
echo "=== HARD GATE: region ownership partition (expect 0 double-emitted, 0 invented, sorted) ==="
gate=$(uv run --with polars python - "$C" "$G" <<'PY'
import sys, polars as pl
c = pl.read_parquet(sys.argv[1].replace("genotypes_columnar", "unified_sites"))
g = pl.read_parquet(sys.argv[2].replace("genotypes_columnar", "unified_sites"))
cc = c.group_by(["start", "end"]).len().rename({"len": "c"})
gg = g.group_by(["start", "end"]).len().rename({"len": "g"})
j = cc.join(gg, on=["start", "end"], how="full", coalesce=True).fill_null(0)
print(f"  central sites={c.height}  region sites={g.height}")
print(f"  double_emitted={j.filter(pl.col('g') > pl.col('c')).height}")
print(f"  invented={j.filter(pl.col('c') == 0).height}")
print(f"  sorted={str(g['start'].is_sorted()).lower()}")
print(f"  missing_vs_central={j.filter(pl.col('g') == 0).height}  (boundary-approximate, informational)")
PY
)
echo "$gate"
dbl=$(echo "$gate" | awk -F= '/double_emitted/{print $2}')
inv=$(echo "$gate" | awk -F= '/invented/{print $2}')
srt=$(echo "$gate" | awk -F= '/sorted/{print $2}')
if [ "$dbl" = "0" ] && [ "$inv" = "0" ] && [ "$srt" = "true" ]; then
  echo "HARD GATE: region ownership partition OK"
else
  echo "HARD GATE FAIL: double_emitted=$dbl invented=$inv sorted=$srt"; fail=1
fi

echo "=== EXPORT: real bcf/vcf/gds from the single-mode store ==="
EXPORT_BIN="$ROOT/target/release/varoco-export"
STORE="$R/single/varoco/chr19"
printf 'chr19\t58617616\n' > "$R/chr19.fai"
for fmt in bcf vcf gds; do
  rm -rf "$R/export_$fmt"
  nextflow run main.nf -profile test --mode export --export_format "$fmt" \
     --export_shards 4 --export_fai "$PWD/$R/chr19.fai" \
     --input_store "$PWD/$STORE" --storage_base "$PWD/$R/export_$fmt" 2>&1 | tail -3
done
# Record-identity: nf-sharded bcf vs a direct single-process export of the same store. The nf
# export honours params.liftover_fields (default true) and emits GT:DP:AD:SB:GQ:PL:RNC, so the
# direct export must be given the same flag or the comparison fails on the FORMAT set alone —
# sites and INFO were always identical. Drive it off the store so this stays correct if the run
# was made with --liftover_fields false.
LIFT=""
[ -s "$STORE/format_fields.parquet" ] && LIFT="--liftover-fields"
"$EXPORT_BIN" -i "$STORE" --contig chr19 $LIFT -o "$R/direct.bcf"
NF_BCF="$R/export_bcf/varoco/chr19/chr19.bcf"
if diff <(bcftools view -H "$NF_BCF") <(bcftools view -H "$R/direct.bcf") >/dev/null; then
  echo "EXPORT GATE: nf-sharded bcf record-identical to single-process"
else echo "EXPORT GATE FAIL: nf bcf != single-process"; fail=1; fi
[ -s "$R/export_gds/varoco/chr19/chr19.gds" ] || { echo "EXPORT GATE FAIL: empty gds"; fail=1; }

echo "=== EXPORT: chained --mode single --export_format bcf (exercises the main.nf chaining path) ==="
rm -rf "$R/chained"
nextflow run main.nf -profile test --mode single --export_format bcf \
   --export_shards 4 --export_fai "$PWD/$R/chr19.fai" \
   --storage_base "$PWD/$R/chained" 2>&1 | tail -3
CHAINED_BCF="$R/chained/varoco/chr19/chr19.bcf"
if [ -s "$CHAINED_BCF" ] && [ -s "$CHAINED_BCF.csi" ]; then
  echo "EXPORT GATE: chained single->export produced $CHAINED_BCF (+ .csi)"
else echo "EXPORT GATE FAIL: chained single->export missing bcf/csi at $CHAINED_BCF"; fail=1; fi

# ---- HARD GATE: density-split shard balance ----
# The existing sharded_region run above uses equal base pairs at --region_chunks 5. This one
# re-runs at 4 with a density map generated from the 5k store and gates the balance that
# results. Measured on this bed with the FULL 5k store: equal-bp lands at 1.71x max/ideal,
# density at 1.18x, so the 1.35x threshold has margin on both sides. (The spec's 1.13x figure
# is for a 200-sample map, which is NOT what this gate builds.) Site counts are stable
# run-to-run — the ~277 cell genotype wobble does not move which sites exist — so this does
# not flake.
echo "=== HARD GATE: density-split balance (expect <= 1.35x max/ideal) ==="
DMAP="$R/chr19-density.map"
"$ROOT/target/release/varoco" --bed "$ROOT/region.chr19.small-variants.bed" \
    --density-map "$DMAP" --from-store "$(dirname "$S")/unified_sites.parquet" 2>&1 | tail -1
# smoke_local.sh runs without `set -e`, so a failed map generation would otherwise surface three
# steps later as a confusing "no unified_sites.parquet".
[ -s "$DMAP" ] || { echo "HARD GATE FAIL: density map not generated"; fail=1; }
rm -rf "$R/density" "$R/density_work"
# -w: the region beds live in the WORK dir, not storage_base. An isolated one is required —
# the --region_chunks 5 run earlier in this script already put 5 beds in the shared work tree,
# and those would be merged into `parts` below.
nextflow run main.nf -profile test --mode sharded_region --region_chunks 4 \
    --region_density "$(readlink -f "$DMAP")" \
    -w "$PWD/$R/density_work" --storage_base "$PWD/$R/density" 2>&1 | tail -3
DSITES="$R/density/varoco/chr19/unified_sites.parquet"
if [ -s "$DSITES" ]; then
  gate=$(uv run --with polars python - "$DSITES" "$R/density_work" <<'PY'
import sys, glob, os, polars as pl
sites = pl.read_parquet(sys.argv[1], columns=["start"])["start"].to_list()
# Skip symlinks: RUN_REGION stages each bed as an input, so every region appears twice.
beds = sorted(b for b in glob.glob(f"{sys.argv[2]}/**/region_[0-9]*.bed", recursive=True)
              if not os.path.islink(b))
seen, parts = set(), []
for bed in beds:
    chrom, lo, hi = open(bed).read().split()
    if (lo, hi) not in seen:
        seen.add((lo, hi)); parts.append((int(lo), int(hi)))
parts.sort()
counts = [sum(1 for s in sites if lo <= s < hi) for lo, hi in parts]
ideal = len(sites) / len(parts) if parts else 0
ratio = max(counts) / ideal if ideal else 0
print(f"  regions={len(parts)} sites={len(sites)} counts={counts}")
print(f"  max_over_ideal={ratio:.3f}")
PY
)
  echo "$gate"
  regions=$(echo "$gate" | grep -o 'regions=[0-9]*' | cut -d= -f2)
  ratio=$(echo "$gate" | awk -F= '/max_over_ideal/{print $2}')
  # regions=1 makes ratio=1.0 by definition (one bucket is trivially "balanced"
  # against itself), so a collapsed split (e.g. a degenerate density map) would
  # pass the ratio check vacuously. --region_chunks is 4 above; require it landed.
  if [ "$regions" != "4" ]; then
    echo "HARD GATE FAIL: density split produced $regions regions (expected 4)"; fail=1
  fi
  if [ -n "$ratio" ] && awk -v r="$ratio" 'BEGIN{exit !(r > 0 && r <= 1.35)}'; then
    echo "HARD GATE: density balance OK ($ratio x)"
  else
    echo "HARD GATE FAIL: density balance $ratio x (expected <= 1.35, equal-bp is 1.71)"; fail=1
  fi
else
  echo "HARD GATE FAIL: no $DSITES"; fail=1
fi

if [ $fail -eq 0 ]; then echo "smoke_local: PASS"; else echo "smoke_local: FAIL"; fi
exit $fail
