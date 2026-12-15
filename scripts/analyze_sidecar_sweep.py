# Usage: uv run --with polars python scripts/analyze_sidecar_sweep.py sidecar_sweep_results.jsonl
import sys
import polars as pl

df = pl.read_ndjson(sys.argv[1])
if "error" in df.columns:
    df = df.filter(pl.col("error").is_null())

bad = df.filter(~pl.col("checksum_ok")) if "checksum_ok" in df.columns else df.head(0)
if bad.height:
    print(f"!! {bad.height} combos FAILED checksum — data loss; investigate before trusting results")
    print(bad.select(["layout", "read", "samples"]))

print("\n=== scorecard ===")
print(df.select(
    ["layout", "read", "samples", "sites", "read_peak_rss_kb", "write_peak_rss_kb",
     "read_wall_ms", "write_wall_ms", "throughput_cells_per_s"]
).sort(["layout", "read", "samples"]))

print("\n=== RAM invariance per (layout, read): read_peak_rss vs samples (cells/row-group held constant) ===")
# A combo is invariant if peak barely grows across the sample ladder. Guard the ratio with an
# absolute-delta escape hatch so tiny baselines (~15MB) aren't flipped by allocator noise.
ABS_DELTA_KB = 32 * 1024  # 32MB
invariant_combos = set()
for (layout, read), sub in df.group_by(["layout", "read"]):
    sub = sub.sort("samples")
    lo = sub["read_peak_rss_kb"].min()
    hi = sub["read_peak_rss_kb"].max()
    ratio = hi / max(lo, 1)
    is_invariant = ratio < 1.5 or (hi - lo) < ABS_DELTA_KB
    if is_invariant:
        invariant_combos.add((layout, read))
    verdict = "yes" if is_invariant else "NO"
    print(f"  {layout:14s} {read:11s} read_peak {lo//1024}MB -> {hi//1024}MB  ratio={ratio:.2f}  RAM-INVARIANT={verdict}")

print("\n=== winner: at MAX samples, among RAM-invariant combos, fastest read ===")
max_s = df["samples"].max()
inv_layouts = [c[0] for c in invariant_combos]
inv_reads = [c[1] for c in invariant_combos]
top = (
    df.filter(pl.col("samples") == max_s)
    .filter(pl.struct(["layout", "read"]).map_elements(
        lambda s: (s["layout"], s["read"]) in invariant_combos, return_dtype=pl.Boolean))
    .sort("read_wall_ms")
)
if top.height == 0:
    print("  (no RAM-invariant combos)")
else:
    print(top.select(["layout", "read", "read_peak_rss_kb", "read_wall_ms", "throughput_cells_per_s"]))
    winner = top.row(0, named=True)
    print(f"\n  WINNER: {winner['layout']} + {winner['read']} "
          f"(read {winner['read_wall_ms']}ms, {int(winner['read_peak_rss_kb'])//1024}MB @ {max_s} samples)")
