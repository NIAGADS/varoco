#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["cyvcf2", "polars", "numpy"]
# ///
"""
Round-trip validation: columnar genotype store -> BCF -> compare per-(site, sample).

Args: <run_dir> <exported.bcf>

Decodes gt/dp/gq/rnc from the columnar parquet source and from the BCF (via cyvcf2),
then asserts per-(site_row, sample_idx) agreement.  mismatches: 0 proves losslessness.
"""
import sys
import numpy as np
import polars as pl
from cyvcf2 import VCF

if len(sys.argv) < 3:
    print("Usage: validate_bcf_export.py <run_dir> <exported.bcf>", file=sys.stderr)
    sys.exit(1)

RUN_DIR = sys.argv[1]
BCF_PATH = sys.argv[2]

def _require(path: str) -> str:
    import os
    if not os.path.exists(path):
        print(f"ERROR: required file not found: {path}", file=sys.stderr)
        sys.exit(1)
    return path


# ---- load columnar source ----

_require(f"{RUN_DIR}/genotypes_columnar.parquet")
_require(f"{RUN_DIR}/unified_sites.parquet")
_require(f"{RUN_DIR}/sample_map.parquet")

print(f"[load] reading columnar parquet from {RUN_DIR}", file=sys.stderr)

geno = pl.read_parquet(f"{RUN_DIR}/genotypes_columnar.parquet")

gt_cols = sorted(
    [c for c in geno.columns if c.startswith("gt_block_")],
    key=lambda c: int(c.rsplit("_", 1)[1]),
)
dpgq_cols = sorted(
    [c for c in geno.columns if c.startswith("dp_gq_block_")],
    key=lambda c: int(c.rsplit("_", 1)[1]),
)
rnc_cols = sorted(
    [c for c in geno.columns if c.startswith("rnc_block_")],
    key=lambda c: int(c.rsplit("_", 1)[1]),
)

if not gt_cols:
    print(
        "ERROR: genotypes_columnar.parquet has no gt_block_* columns — "
        "run_dir may be stale (old schema). Regenerate the run.",
        file=sys.stderr,
    )
    sys.exit(1)

# Shape: (n_sites, n_samples) as uint16
GT = np.concatenate(
    [np.array(geno[c].to_list(), dtype=np.uint16) for c in gt_cols], axis=1
)
DPGQ = np.concatenate(
    [np.array(geno[c].to_list(), dtype=np.uint16) for c in dpgq_cols], axis=1
)
RNC = np.concatenate(
    [np.array(geno[c].to_list(), dtype=np.uint16) for c in rnc_cols], axis=1
)

n_sites, n_samples = GT.shape
print(f"[load] columnar: {n_sites} sites × {n_samples} samples", file=sys.stderr)

# Decode GT: a1 = low byte, a2 = high byte; 0xFF = missing
col_a1 = (GT & 0xFF).astype(np.int32)
col_a2 = ((GT >> 8) & 0xFF).astype(np.int32)
col_a1[col_a1 == 0xFF] = -1  # normalize to -1 = missing
col_a2[col_a2 == 0xFF] = -1

# Decode DP+GQ: dp = packed >> 7 (9-bit, sentinel=511); gq = packed & 0x7F (7-bit, sentinel=127)
col_dp = (DPGQ >> 7).astype(np.int32)
col_gq = (DPGQ & 0x7F).astype(np.int32)
col_dp[col_dp == 511] = -1  # normalize sentinel to -1
col_gq[col_gq == 127] = -1

# Decode RNC: low byte = hap0 char, high byte = hap1 char.
# Vectorized: build two (n_sites, n_samples) uint8 arrays, then view as 2-char Unicode.
rnc_lo = (RNC & 0xFF).astype(np.uint8)   # hap0 ASCII code
rnc_hi = ((RNC >> 8) & 0xFF).astype(np.uint8)  # hap1 ASCII code
# Stack into (n_sites, n_samples, 2) then decode each byte as a char and join.
# Use vectorized chr conversion via numpy frompyfunc.
_chr = np.frompyfunc(chr, 1, 1)
col_rnc_str = np.char.add(
    _chr(rnc_lo).astype("U1"),
    _chr(rnc_hi).astype("U1"),
)

# sites coords for sanity assertion
sites = pl.read_parquet(
    f"{RUN_DIR}/unified_sites.parquet", columns=["start"]
)
col_starts = sites["start"].to_numpy()  # 0-based

print(f"[load] sites: {len(col_starts)} rows", file=sys.stderr)

# ---- load sample map ----
sample_map = pl.read_parquet(f"{RUN_DIR}/sample_map.parquet").sort("sample_idx")
n_map_samples = sample_map.height
assert n_map_samples == n_samples, (
    f"sample_map has {n_map_samples} samples but columnar has {n_samples}"
)

# ---- read BCF ----
_require(BCF_PATH)
vcf = VCF(BCF_PATH)
bcf_n_samples = len(vcf.samples)
assert bcf_n_samples == n_samples, (
    f"BCF has {bcf_n_samples} samples but columnar has {n_samples}"
)

# cyvcf2's missing int sentinel for format fields
BCF_INT_MISSING = -2147483648  # INT32_MIN

total_cells = 0
total_mismatches = 0
first_mismatches: list[dict] = []
MAX_SHOW = 20

rec_idx = -1
for rec_idx, rec in enumerate(vcf):
    if rec_idx >= n_sites:
        print(
            f"ERROR: BCF has more records than columnar sites ({n_sites})",
            file=sys.stderr,
        )
        sys.exit(1)

    # sanity: POS (1-based) must equal start+1 (0-based start)
    expected_pos = int(col_starts[rec_idx]) + 1
    if rec.POS != expected_pos:
        print(
            f"ERROR: site alignment mismatch at record {rec_idx}: "
            f"BCF POS={rec.POS} but columnar start+1={expected_pos}",
            file=sys.stderr,
        )
        sys.exit(1)

    total_cells += n_samples

    # --- GT: vectorized ---
    # rec.genotypes is list of [a1, a2, phased]; -1 = missing allele
    gg = rec.genotypes
    bcf_a1 = np.fromiter((g[0] for g in gg), count=n_samples, dtype=np.int32)
    bcf_a2 = np.fromiter((g[1] for g in gg), count=n_samples, dtype=np.int32)
    gt_ok = (bcf_a1 == col_a1[rec_idx]) & (bcf_a2 == col_a2[rec_idx])

    # --- DP: shape (n_samples, 1), normalize INT32_MIN -> -1 ---
    raw_dp = rec.format("DP")  # (n_samples, 1) int32
    bcf_dp_flat = raw_dp[:, 0].astype(np.int32)
    bcf_dp_norm = np.where(bcf_dp_flat == BCF_INT_MISSING, -1, bcf_dp_flat)
    dp_ok = bcf_dp_norm == col_dp[rec_idx]

    # --- GQ: shape (n_samples, 1), normalize INT32_MIN -> -1 ---
    raw_gq = rec.format("GQ")  # (n_samples, 1) int32
    bcf_gq_flat = raw_gq[:, 0].astype(np.int32)
    bcf_gq_norm = np.where(bcf_gq_flat == BCF_INT_MISSING, -1, bcf_gq_flat)
    gq_ok = bcf_gq_norm == col_gq[rec_idx]

    # --- RNC: cyvcf2 returns <U3 array with "X,Y" format; normalize to "XY" ---
    bcf_rnc_raw = rec.format("RNC")  # (n_samples,) dtype <U3
    # Strip the comma separator: "X,Y" -> "XY"
    bcf_rnc_norm = np.char.replace(bcf_rnc_raw.astype("U3"), ",", "")
    rnc_ok = bcf_rnc_norm == col_rnc_str[rec_idx]

    all_ok = gt_ok & dp_ok & gq_ok & rnc_ok
    n_mm = int((~all_ok).sum())
    total_mismatches += n_mm

    if n_mm > 0 and len(first_mismatches) < MAX_SHOW:
        for s in np.where(~all_ok)[0]:
            if len(first_mismatches) >= MAX_SHOW:
                break
            fields = []
            if not gt_ok[s]:
                fields.append(
                    f"GT: BCF=({int(bcf_a1[s])},{int(bcf_a2[s])}) "
                    f"src=({int(col_a1[rec_idx,s])},{int(col_a2[rec_idx,s])})"
                )
            if not dp_ok[s]:
                fields.append(
                    f"DP: BCF={int(bcf_dp_norm[s])} src={int(col_dp[rec_idx,s])}"
                )
            if not gq_ok[s]:
                fields.append(
                    f"GQ: BCF={int(bcf_gq_norm[s])} src={int(col_gq[rec_idx,s])}"
                )
            if not rnc_ok[s]:
                fields.append(
                    f"RNC: BCF={bcf_rnc_norm[s]!r} src={col_rnc_str[rec_idx,s]!r}"
                )
            first_mismatches.append({
                "site_row": rec_idx,
                "sample_idx": int(s),
                "pos1": rec.POS,
                "fields": "; ".join(fields),
            })

if rec_idx + 1 != n_sites:  # rec_idx is -1 if BCF had no records
    print(
        f"ERROR: BCF has {rec_idx + 1} records but columnar has {n_sites} sites",
        file=sys.stderr,
    )
    sys.exit(1)

print(f"total cells: {total_cells:,}")
print(f"mismatches: {total_mismatches}")

if first_mismatches:
    print(f"\nFirst {len(first_mismatches)} mismatches:")
    for mm in first_mismatches:
        print(
            f"  site_row={mm['site_row']} sample_idx={mm['sample_idx']} "
            f"POS={mm['pos1']}  {mm['fields']}"
        )

if total_mismatches > 0:
    sys.exit(1)
