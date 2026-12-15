#!/usr/bin/env python3
"""Blast-radius scan for the AD CLI_ONLY fix (plan 2026-07-16, Task 0).

Finds every input gVCF record whose GT calls an allele index that the Rust VCF reader
DROPS at parse time (`<NON_REF>`/IUPAC ALTs, glnexus-vcf record.rs:83-90) -- i.e. every
record the proposed `calls_dropped_allele` revise trigger would fire on.

The point is the DENOMINATOR. The v1 plan verified its fix on the 2 cells it wanted to
fix and never counted the ~141 other records the predicate also fires on; 84 of those
would have diverged from C++ and reproduced the reverted attempt's 'OO'->'O.' overcall.

For each firing record it decides whether C++ KEEPS the called allele:
the called genotype always has PL=0, so its posterior is exactly
`lost_log_prior = ln(1e-4) = -9.2103`; the best in-range rival is normally 0/0 at
`-PL[0]/4.3429`. Hence C++ keeps the call iff PL[0] > 40 -- the crossover the Rust code
documents at revise.rs:5-11 (`40.0 / NEG_TEN_LOG10_E == ln(1e-4)` exactly).

Reads ONE FILE PER bcftools CALL and asserts the field count. A parallel/merged scan tore
its output during review and produced plausible-but-wrong data.
"""

import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

REGION = "chr19:60385-358200"  # 1-based, = region.chr19.small-variants.bed (0-based 60384)
CROSSOVER_PL0 = 40  # revise.rs:5-11


def num_genotypes(n):
    return n * (n + 1) // 2


def raw_allele_count(pl_len):
    """Invert num_genotypes; it is strictly increasing so the inverse is unique."""
    for n in range(2, 256):
        g = num_genotypes(n)
        if g == pl_len:
            return n
        if g > pl_len:
            return None
    return None


def scan_one(path):
    sample = path.split("/")[-1].split("_")[0]
    try:
        out = subprocess.run(
            ["bcftools", "query", "-r", REGION, "-f", "%POS\t%REF\t%ALT\t[%GT\t%PL]\n", path],
            capture_output=True, text=True, timeout=600,
        )
    except subprocess.TimeoutExpired:
        return [], f"{sample}: TIMEOUT"
    if out.returncode != 0:
        return [], f"{sample}: bcftools rc={out.returncode}"

    rows = []
    for line in out.stdout.splitlines():
        f = line.split("\t")
        # 3 site fields + 2 per-sample fields; anything else means a torn/multi-sample read
        if len(f) != 5:
            return [], f"{sample}: NF={len(f)} (expected 5) -- torn or multi-sample"
        pos, ref, alt, gt, pl = f
        if alt == "." or gt in (".", "./.", ".|."):
            continue

        alts = alt.split(",")
        # Rust keeps '*' deliberately (overlap detection) and drops <...> symbolics.
        kept = [a for a in alts if not (a.startswith("<") and a.endswith(">"))]
        n_dropped = len(alts) - len(kept)
        if n_dropped == 0:
            continue
        allele_map_len = 1 + len(kept)

        called = [c for c in gt.replace("|", "/").split("/") if c != "."]
        if not called:
            continue
        try:
            idx = [int(c) for c in called]
        except ValueError:
            continue
        if not any(i >= allele_map_len for i in idx):
            continue  # predicate does not fire

        pls = pl.split(",")
        if pl == "." or len(pls) < 2:
            continue
        try:
            pl0 = int(pls[0])
        except ValueError:
            continue

        n_raw = raw_allele_count(len(pls))
        # Over-fire check: a KEPT allele whose ORIGINAL index is out of range. Only possible
        # if a dropped ALT precedes a kept one (GATK emits <NON_REF> last, so expect 0).
        overfire = any(
            (1 + i) >= allele_map_len
            for i, a in enumerate(alts)
            if not (a.startswith("<") and a.endswith(">"))
        )
        rows.append({
            "sample": sample, "pos": int(pos), "ref": ref, "alt": alt, "gt": gt,
            "n_raw": n_raw, "n_kept_alts": len(kept), "pl_len": len(pls), "pl0": pl0,
            "cpp_keeps": pl0 > CROSSOVER_PL0,
            "pl_full_absent": len(kept) <= 1,  # streaming_pipeline.rs:869 stores pl_full only when n_alts>1
            "overfire_kept_alt_out_of_range": overfire,
        })
    return rows, None


def main():
    paths = [p.strip() for p in open(sys.argv[1] if len(sys.argv) > 1 else "gvcf-list-5k.txt") if p.strip()]
    rows, errors = [], []
    with ProcessPoolExecutor(max_workers=16) as ex:
        for r, err in ex.map(scan_one, paths):
            rows.extend(r)
            if err:
                errors.append(err)

    if errors:
        print(f"ERRORS ({len(errors)}), first 5: {errors[:5]}", file=sys.stderr)

    fires = len(rows)
    keeps = sum(1 for r in rows if r["cpp_keeps"])
    revises = fires - keeps
    overfire = sum(1 for r in rows if r["overfire_kept_alt_out_of_range"])
    no_plfull = sum(1 for r in rows if r["pl_full_absent"])

    print(f"gVCFs scanned                                   : {len(paths)}")
    print(f"records where the trigger FIRES                 : {fires}")
    print(f"  of which C++ KEEPS the call (pl0 > 40)        : {keeps}   <- (A) padding MUST protect these")
    print(f"  of which C++ REVISES     (pl0 <= 40)          : {revises}   <- the target")
    print(f"  with n_kept_alts <= 1 (pl_full absent)        : {no_plfull}   <- biallelic fallback, unanalysed")
    print(f"KEPT DNA ALT out of range (MUST be 0)           : {overfire}")
    if overfire:
        print("\n*** STOP: the predicate can over-fire on a real unification-key allele.", file=sys.stderr)

    try:
        import polars as pl_
        df = pl_.DataFrame(rows)
        df.write_parquet("/tmp/dropped_allele_5k.parquet")
        print("\nwrote /tmp/dropped_allele_5k.parquet")
        print("\n--- by site (top 10):")
        print(df.group_by("pos").agg(
            pl_.len().alias("fires"),
            pl_.col("cpp_keeps").sum().alias("cpp_keeps"),
        ).sort("fires", descending=True).head(10))
    except ImportError:
        pass

    return 1 if overfire else 0


if __name__ == "__main__":
    sys.exit(main())
