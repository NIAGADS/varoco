#!/usr/bin/env python3
"""
Divergence oracle: per-cell classifier for Rust vs CLI mismatches.

Usage:
  uv run --with polars,duckdb python scripts/divergence_oracle.py \
    --mismatches /tmp/mm_5k.parquet \
    --rust-dir test_5k_collapse \
    --cli-unified glnexus_cli_small_output_5k/unified_sites.tsv \
    --cli-bcf glnexus_cli_small_output_5k/result_5k.bcf \
    --gvcf-list gvcf-list-5k.txt \
    --stage l1

Or with --selftest to verify the pure logic layer.

C++ residuals re-run command (5k, 2026-06-18):
  mkdir -p /tmp/glnexus_5k_resid && rm -rf /tmp/glnexus_5k_resid/db
  ~/CLionProjects/GLnexus/glnexus_cli --config gatk --debug \
    --bed region.chr19.small-variants.bed \
    --dir /tmp/glnexus_5k_resid/db \
    --list gvcf-list-5k.txt \
    > /tmp/glnexus_5k_resid/out.bcf 2> /tmp/glnexus_5k_resid/log.txt
  # Residuals output: /tmp/residuals.yml (fixed path, written by --debug)
  # Unified sites: /tmp/sites.yml (all sites, not just lost-call sites)
"""

import argparse
import sys
from pathlib import Path


def parse_residuals(path: Path) -> dict:
    """
    Parse a GLnexus C++ residuals YAML file produced by --debug.

    The file contains `---`-separated YAML documents, each with keys:
      input        - gVCF records per dataset that contributed a residual
      unified_site - the C++ unified site definition (range, alleles, etc.)
      output_vcf   - the BCF call string for the residual samples

    Each doc is keyed by (pos_0based, ref_dna):
      pos_0based = unified_site["range"]["beg"] - 1  (YAML beg is 1-based)
      ref_dna    = unified_site["alleles"][0]["dna"]

    When multiple docs share the same key (e.g. overlapping STR sites), only the
    last one is kept — callers should treat the key as an approximate lookup.

    Docs that are None (trailing `...` / empty separators) are silently skipped.
    Docs missing required keys are silently skipped.

    Returns:
        dict mapping (pos_0based: int, ref_dna: str) -> {
            "input": ...,
            "unified_site": ...,
            "output_vcf": ...,
        }
    """
    import yaml

    residuals: dict = {}
    raw_text = path.read_text(encoding="utf-8")
    for doc in yaml.safe_load_all(raw_text):
        if doc is None:
            continue
        unified_site = doc.get("unified_site")
        if unified_site is None:
            continue
        site_range = unified_site.get("range")
        if site_range is None:
            continue
        beg_1based = site_range.get("beg")
        if beg_1based is None:
            continue
        alleles = unified_site.get("alleles")
        if not alleles:
            continue
        ref_dna = alleles[0].get("dna") if isinstance(alleles[0], dict) else None
        if ref_dna is None:
            continue
        key = (int(beg_1based) - 1, ref_dna)
        residuals[key] = {
            "input": doc.get("input"),
            "unified_site": unified_site,
            "output_vcf": doc.get("output_vcf"),
        }
    return residuals


def _selftest_residuals(tmp_path: Path):
    import yaml

    fixture = """\
---
input:
  body:
    - sample_fixture: |
        SAMPLE1
        chr1\t101\t.\tA\tAT,<NON_REF>\t50\t.\t.\tGT:AD:DP:GQ:PL\t0/1:10,5,0:15:40:60,0,100
unified_site:
  range: {ref: chr1, beg: 101, end: 101}
  in_target: {ref: chr1, beg: 1, end: 1000}
  alleles:
    - dna: A
    - dna: AT
      quality: 50
      frequency: 0.001
  quality: 50
output_vcf: |
  SAMPLE1
  chr1\t101\tchr1_101_A_AT\tA\tAT\t50\t.\tAF=0.001\tGT:DP:AD:GQ:PL:RNC\t./0:15:10,0:5:.:L.
---
...
"""
    tmp_path.write_text(fixture, encoding="utf-8")
    recs = parse_residuals(tmp_path)
    assert len(recs) >= 1, f"Expected >=1 record, got {len(recs)}"
    assert (100, "A") in recs, (
        f"Expected key (100, 'A') in residuals, got keys: {list(recs.keys())}"
    )
    assert "input" in recs[(100, "A")], "Missing 'input' key in residual record"
    assert "unified_site" in recs[(100, "A")], "Missing 'unified_site' key in residual record"
    print("residuals selftest PASS")


def _alts_key(alts):
    if alts is None:
        return ""
    return ",".join(sorted(alts))


def _aggregate_site_alts(sites, col_name):
    """
    Reduce a per-row sites table (pos, ref, alts) to one row per (pos, ref).

    When multiple unified sites share the same (pos, ref) — e.g. the STR cluster at
    310556 — we gather each site's sorted-alt string and join them with '|'.  This
    produces a single canonical key per (pos, ref) so each mismatch row joins to
    exactly one value.
    """
    import polars as pl

    return (
        sites
        .with_columns(
            pl.col("alts")
            .map_elements(_alts_key, return_dtype=pl.Utf8)
            .alias("_per_site_key")
        )
        .group_by(["pos", "ref"])
        .agg(
            pl.col("_per_site_key").sort().str.join(delimiter="|").alias(col_name)
        )
    )


def classify_l1_from_frames(mm, rust_sites, cli_sites):
    """
    Pure logic layer: join mismatch rows against site tables and add l1_site_match.

    Args:
        mm:         polars DataFrame with mismatch rows (must have pos, ref columns).
        rust_sites: polars DataFrame with columns pos(int), ref(str), alts(list[str]).
        cli_sites:  polars DataFrame with columns pos(int), ref(str), alts(list[str]).

    Returns:
        polars DataFrame — one row per mismatch, augmented with site_alts_rust,
        site_alts_cli, and l1_site_match (bool, True when both sides have the same
        aggregated allele set).
    """
    import polars as pl

    rust_agg = _aggregate_site_alts(
        rust_sites.with_columns(pl.col("pos").cast(pl.Int64)),
        "site_alts_rust",
    )
    cli_agg = _aggregate_site_alts(
        cli_sites.with_columns(pl.col("pos").cast(pl.Int64)),
        "site_alts_cli",
    )

    mm_cast = mm.with_columns(pl.col("pos").cast(pl.Int64))

    result = (
        mm_cast
        .join(rust_agg, on=["pos", "ref"], how="left")
        .join(cli_agg, on=["pos", "ref"], how="left")
    )

    return result.with_columns(
        (pl.col("site_alts_rust") == pl.col("site_alts_cli"))
        .fill_null(False)
        .alias("l1_site_match")
    )


def compare_obs(rust: dict, gvcf: dict) -> tuple:
    """
    Compare Rust ingested observation fields against gVCF source fields.

    Fields absent on either side are skipped — this handles reference-band records
    that have no alt_ad.

    Returns (all_match: bool, differing_fields: list[str]).
    """
    fields = ["ref_ad", "alt_ad", "dp", "gq", "ref_len", "pl_hom_ref", "pl_het", "pl_hom_alt"]
    diff = [field for field in fields if field in rust and field in gvcf and rust[field] != gvcf[field]]
    return (len(diff) == 0, diff)


def _selftest_l2():
    ok, diff = compare_obs(
        {"ref_ad": 10, "alt_ad": 5, "dp": 15, "gq": 40, "ref_len": 1},
        {"ref_ad": 10, "alt_ad": 5, "dp": 15, "gq": 40, "ref_len": 1},
    )
    assert ok and diff == [], f"Expected match, got diff={diff}"
    ok2, diff2 = compare_obs(
        {"ref_ad": 10, "alt_ad": 5, "dp": 15, "gq": 40, "ref_len": 1},
        {"ref_ad": 10, "alt_ad": 0, "dp": 10, "gq": 40, "ref_len": 1},
    )
    assert (not ok2) and set(diff2) == {"alt_ad", "dp"}, (
        f"Expected diff={{alt_ad, dp}}, got {set(diff2)}"
    )
    print("L2 selftest PASS")


def _selftest_l1():
    import polars as pl

    mm = pl.DataFrame({
        "pos": [100, 200],
        "ref": ["A", "A"],
        "sample_name": ["s", "s"],
        "sample_idx": [0, 0],
        "category": ["PARTIAL", "OVERCALL"],
        "kind": ["normal", "normal"],
        "cli_gt": ["0/1", "0/0"],
        "rust_gt": ["0/0", "0/1"],
        "cli_rnc": ["..", ".."],
        "rust_rnc": ["..", ".."],
        "rust_prov": [10, 7],
    })
    rust_sites = pl.DataFrame({
        "pos": [100, 200],
        "ref": ["A", "A"],
        "alts": [["AT"], ["AT", "ATT"]],
    })
    cli_sites = pl.DataFrame({
        "pos": [100, 200],
        "ref": ["A", "A"],
        "alts": [["AT"], ["AT"]],
    })

    out = classify_l1_from_frames(mm, rust_sites, cli_sites)
    assert out.filter(pl.col("pos") == 100)["l1_site_match"][0] == True, (
        "Expected pos=100 l1_site_match=True (alleles match)"
    )
    assert out.filter(pl.col("pos") == 200)["l1_site_match"][0] == False, (
        "Expected pos=200 l1_site_match=False (rust has extra ATT)"
    )
    print("L1 selftest PASS")


def _build_sample_name_to_gvcf_path(gvcf_list_path: Path) -> dict:
    """
    Build a map from bare sample name (stripped at _vcpa) to absolute gVCF path.

    gVCF basename prefix (before _vcpa) must match the sample_name in the mismatch dump.
    Raises ValueError if a sample_name matches zero or more than one gVCF path.
    """
    gvcf_paths = [
        line.strip() for line in gvcf_list_path.read_text().splitlines() if line.strip()
    ]
    name_to_path = {}
    for path_str in gvcf_paths:
        basename = Path(path_str).name
        if "_vcpa" in basename:
            bare_name = basename.split("_vcpa")[0]
        else:
            bare_name = basename
        name_to_path[bare_name] = path_str
    return name_to_path


def _resolve_gvcf_path(sample_name: str, name_to_path: dict) -> str:
    """Resolve sample_name to gVCF path, raising a clear error if not found."""
    if sample_name in name_to_path:
        return name_to_path[sample_name]
    # Try prefix matching as fallback.
    matches = [path for name, path in name_to_path.items() if name.startswith(sample_name)]
    if len(matches) == 1:
        return matches[0]
    if len(matches) == 0:
        raise ValueError(
            f"No gVCF found for sample_name '{sample_name}'. "
            f"Available names (first 5): {list(name_to_path.keys())[:5]}"
        )
    raise ValueError(
        f"Multiple gVCF paths match sample_name '{sample_name}': {matches}"
    )


def _query_gvcf_for_positions(gvcf_path: str, chrom: str, positions_0based: list) -> list:
    """
    Run bcftools query over explicit per-position ranges (1-based) and return parsed rows.

    Uses chr19:P-P style ranges to capture overlapping reference-band records.
    Returns list of dicts with keys: pos_1based, ref, alts(list), ad(list or None),
    dp, gq, min_dp, pl(list or None).
    """
    import subprocess

    if not positions_0based:
        return []

    # Build comma-separated region list: 1-based single-bp ranges.
    regions = ",".join(f"{chrom}:{pos + 1}-{pos + 1}" for pos in sorted(set(positions_0based)))
    cmd = [
        "bcftools", "query",
        "-r", regions,
        "-f", r"%CHROM\t%POS\t%REF\t%ALT\t%END[\t%AD\t%DP\t%GQ\t%MIN_DP\t%PL]\n",
        gvcf_path,
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    rows = []
    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        _chrom, pos_str, ref, alt_field = parts[0], parts[1], parts[2], parts[3]
        end_str = parts[4] if len(parts) > 4 else "."
        ad_str = parts[5] if len(parts) > 5 else "."
        dp_str = parts[6] if len(parts) > 6 else "."
        gq_str = parts[7] if len(parts) > 7 else "."
        min_dp_str = parts[8] if len(parts) > 8 else "."
        pl_str = parts[9] if len(parts) > 9 else "."

        alts = [a.strip() for a in alt_field.split(",")]

        # END tag: for reference-band records (gVCF blocks), END extends beyond len(REF).
        end_1based = int(end_str) if end_str and end_str != "." else None

        ad_values = None
        if ad_str and ad_str != ".":
            try:
                ad_values = [int(x) for x in ad_str.split(",")]
            except ValueError:
                ad_values = None

        dp = int(dp_str) if dp_str and dp_str != "." else None
        gq = int(gq_str) if gq_str and gq_str != "." else None
        min_dp = int(min_dp_str) if min_dp_str and min_dp_str != "." else None

        pl_values = None
        if pl_str and pl_str != ".":
            try:
                pl_values = [int(x) for x in pl_str.split(",")]
            except ValueError:
                pl_values = None

        rows.append({
            "pos_1based": int(pos_str),
            "ref": ref,
            "alts": alts,
            "end_1based": end_1based,
            "ad": ad_values,
            "dp": dp,
            "gq": gq,
            "min_dp": min_dp,
            "pl": pl_values,
        })
    return rows


def _build_gvcf_obs(gvcf_rows: list, target_pos_0based: int, target_alt: str) -> dict | None:
    """
    From bcftools query rows for a sample, extract the gVCF observation dict for a
    specific (target_pos_0based, target_alt) pair.

    Implements C2: multiallelic + <NON_REF> handling and reference-band handling.
    Returns None if no matching record is found.
    Returns a dict with some subset of: ref_ad, alt_ad, dp, gq, ref_len, pl_hom_ref, pl_het, pl_hom_alt.
    """
    target_pos_1based = target_pos_0based + 1

    def _record_covers_target(row: dict) -> bool:
        """True when the record's span includes target_pos_1based (1-based inclusive)."""
        if row["pos_1based"] > target_pos_1based:
            return False
        # Use END tag when present (gVCF reference blocks); fall back to len(REF).
        end = row.get("end_1based")
        if end is not None:
            return end >= target_pos_1based
        return row["pos_1based"] + len(row["ref"]) > target_pos_1based

    # Find records whose span covers the target position.
    candidate_rows = [row for row in gvcf_rows if _record_covers_target(row)]

    if not candidate_rows:
        return None

    # Prefer an exact-match variant record over a reference-band.
    exact_rows = [r for r in candidate_rows if r["pos_1based"] == target_pos_1based]
    ref_band_rows = [
        r for r in candidate_rows
        if r["pos_1based"] != target_pos_1based
        or all(a == "<NON_REF>" for a in r["alts"])
    ]

    # Among exact rows, find one with a real ALT matching target_alt (strip <NON_REF>).
    for row in exact_rows:
        real_alts = [a for a in row["alts"] if a != "<NON_REF>"]
        if target_alt in real_alts:
            alt_index = real_alts.index(target_alt)
            gvcf_dict: dict = {
                "ref_len": len(row["ref"]),
            }
            if row["ad"] is not None and len(row["ad"]) > alt_index + 1:
                gvcf_dict["ref_ad"] = row["ad"][0]
                gvcf_dict["alt_ad"] = row["ad"][alt_index + 1]
            effective_dp = row["dp"] if row["dp"] is not None else row["min_dp"]
            if effective_dp is not None:
                gvcf_dict["dp"] = effective_dp
            if row["gq"] is not None:
                gvcf_dict["gq"] = row["gq"]
            if row["pl"] is not None and len(row["pl"]) >= 3:
                gvcf_dict["pl_hom_ref"] = row["pl"][0]
                gvcf_dict["pl_het"] = row["pl"][1]
                gvcf_dict["pl_hom_alt"] = row["pl"][2]
            return gvcf_dict

    # Fall back to reference-band (no real ALT — skip alt_ad).
    ref_band = ref_band_rows[0] if ref_band_rows else (candidate_rows[0] if candidate_rows else None)
    if ref_band is None:
        return None

    gvcf_dict = {
        "ref_len": len(ref_band["ref"]),
    }
    effective_dp = ref_band["dp"] if ref_band["dp"] is not None else ref_band["min_dp"]
    if effective_dp is not None:
        gvcf_dict["dp"] = effective_dp
    if ref_band["gq"] is not None:
        gvcf_dict["gq"] = ref_band["gq"]
    return gvcf_dict


def _load_rust_obs_for_cell(rust_dir: Path, pos: int, sample_idx: int, target_alt: str) -> dict | None:
    """
    Load the Rust ingested observation for (pos, sample_idx, alt_allele==target_alt).

    Queries the observations_*.parquet shards. Returns a dict of fields or None if not found.
    """
    import duckdb

    obs_pattern = str(rust_dir / "observations_*.parquet")
    query = f"""
        SELECT
            ref_len, dp, gq, ref_ad, alt_ad, pl_hom_ref, pl_het, pl_hom_alt
        FROM read_parquet('{obs_pattern}')
        WHERE pos = {pos}
          AND sample_idx = {sample_idx}
          AND decode(alt_allele) = '{target_alt}'
        LIMIT 1
    """
    rows = duckdb.sql(query).fetchall()
    if not rows:
        return None
    row = rows[0]
    return {
        "ref_len": int(row[0]),
        "dp": int(row[1]),
        "gq": int(row[2]),
        "ref_ad": int(row[3]),
        "alt_ad": int(row[4]),
        "pl_hom_ref": int(row[5]),
        "pl_het": int(row[6]),
        "pl_hom_alt": int(row[7]),
    }


def _resolve_cell_target_alt(cell: dict, rust_dir: Path) -> str | None:
    """
    Resolve the target ALT allele for a mismatch cell.

    Priority: (1) the actual alt_allele from the Rust observations table for this
    sample+pos (this is the ingested minimized form, the ground truth for L2);
    (2) first ALT from the unified site at this pos if no obs exists.

    We do NOT derive the target from the genotype display strings because those use
    the translated/re-padded unification form, which differs from the raw obs allele.
    """
    import duckdb

    obs_pattern = str(rust_dir / "observations_*.parquet")
    pos = cell["pos"]
    sample_idx = cell["sample_idx"]

    # First priority: actual Rust obs alt_allele for this sample.
    query = f"""
        SELECT decode(alt_allele) as alt_allele_str
        FROM read_parquet('{obs_pattern}')
        WHERE pos = {pos} AND sample_idx = {sample_idx}
        LIMIT 1
    """
    rows = duckdb.sql(query).fetchall()
    if rows:
        return rows[0][0]

    # Fallback: look up first ALT in unified_sites.parquet at this pos.
    unified_path = str(rust_dir / "unified_sites.parquet")
    site_query = f"""
        SELECT list_transform(alt_alleles, x -> decode(x))[1] as first_alt
        FROM '{unified_path}'
        WHERE start = {pos}
        LIMIT 1
    """
    site_rows = duckdb.sql(site_query).fetchall()
    if site_rows and site_rows[0][0]:
        return site_rows[0][0]

    return None


def run_l2(mismatches_path: Path, rust_dir: Path, gvcf_list_path: Path):
    """
    L2 input parity: for each mismatch cell, compare Rust ingested observation
    against the original gVCF source fields.
    """
    import polars as pl

    if not gvcf_list_path.exists():
        raise FileNotFoundError(f"gVCF list not found: {gvcf_list_path}")
    if not rust_dir.exists():
        raise FileNotFoundError(f"Rust output directory not found: {rust_dir}")

    mm = pl.read_parquet(mismatches_path)
    name_to_path = _build_sample_name_to_gvcf_path(gvcf_list_path)

    # Group cells by sample to batch bcftools queries.
    sample_names = mm["sample_name"].unique().to_list()

    # Pre-build per-sample query batches: sample_name -> set of 0-based positions.
    sample_positions: dict = {}
    for cell in mm.iter_rows(named=True):
        name = cell["sample_name"]
        sample_positions.setdefault(name, set()).add(cell["pos"])

    # Per-sample bcftools query cache: sample_name -> list of parsed gVCF rows.
    gvcf_rows_cache: dict = {}
    for sample_name in sample_names:
        gvcf_path = _resolve_gvcf_path(sample_name, name_to_path)
        positions = list(sample_positions[sample_name])
        gvcf_rows_cache[sample_name] = _query_gvcf_for_positions(
            gvcf_path, "chr19", positions
        )

    print("\n=== L2 Input Parity ===")
    results = []
    for cell in mm.iter_rows(named=True):
        pos = cell["pos"]
        sample_name = cell["sample_name"]
        sample_idx = cell["sample_idx"]

        target_alt = _resolve_cell_target_alt(cell, rust_dir)

        rust_obs = None
        if target_alt is not None:
            rust_obs = _load_rust_obs_for_cell(rust_dir, pos, sample_idx, target_alt)

        gvcf_obs = None
        if target_alt is not None:
            gvcf_rows = gvcf_rows_cache.get(sample_name, [])
            gvcf_obs = _build_gvcf_obs(gvcf_rows, pos, target_alt)

        if rust_obs is None and gvcf_obs is None:
            match_result = None
            diff_fields = []
            status = "NO_OBS_EITHER_SIDE"
        elif rust_obs is None:
            match_result = None
            diff_fields = []
            status = "NO_RUST_OBS"
        elif gvcf_obs is None:
            match_result = None
            diff_fields = []
            status = "NO_GVCF_OBS"
        else:
            match_result, diff_fields = compare_obs(rust_obs, gvcf_obs)
            status = "MATCH" if match_result else "DIVERGE"

        print(f"\n--- pos={pos} (0-based) sample={sample_name} target_alt={target_alt} ---")
        print(f"  category={cell.get('category')} cli_gt={cell.get('cli_gt')} rust_gt={cell.get('rust_gt')}")
        print(f"  rust_obs:  {rust_obs}")
        print(f"  gvcf_obs:  {gvcf_obs}")
        print(f"  l2_status: {status}  diff_fields: {diff_fields}")

        results.append({
            "pos": pos,
            "sample_name": sample_name,
            "target_alt": target_alt or "",
            "l2_input_match": match_result,
            "l2_diff_fields": ",".join(diff_fields),
            "l2_status": status,
        })

    result_df = pl.DataFrame(results)
    print("\n=== L2 Summary ===")
    print(result_df)
    return result_df


def load_rust_sites(rust_dir: Path):
    """Load unified_sites.parquet from a Rust output directory, decoding BLOBs."""
    import duckdb
    import polars as pl

    parquet_path = rust_dir / "unified_sites.parquet"
    if not parquet_path.exists():
        raise FileNotFoundError(f"Rust unified sites not found: {parquet_path}")

    query = f"""
        SELECT
            CAST(start AS BIGINT) AS pos,
            decode(ref_allele) AS ref,
            list_transform(alt_alleles, x -> decode(x)) AS alts
        FROM '{parquet_path}'
    """
    # Fetch via duckdb to avoid requiring pyarrow.
    rows = duckdb.sql(query).fetchall()
    positions = [r[0] for r in rows]
    refs = [r[1] for r in rows]
    alts = [list(r[2]) if r[2] is not None else [] for r in rows]
    return pl.DataFrame({"pos": positions, "ref": refs, "alts": alts})


def load_cli_sites(cli_unified_tsv: Path):
    """
    Load CLI unified_sites.tsv.

    Expected columns (tab-delimited with header):
        chrom, pos, ref_allele, alt_alleles, ...
    pos is 0-based. alt_alleles is comma-joined.
    """
    import polars as pl

    if not cli_unified_tsv.exists():
        raise FileNotFoundError(f"CLI unified sites TSV not found: {cli_unified_tsv}")

    raw = pl.read_csv(cli_unified_tsv, separator="\t")

    required = {"pos", "ref_allele", "alt_alleles"}
    missing = required - set(raw.columns)
    if missing:
        raise ValueError(
            f"CLI TSV missing columns {missing}. Found: {raw.columns}"
        )

    return raw.select([
        pl.col("pos").cast(pl.Int64),
        pl.col("ref_allele").alias("ref"),
        pl.col("alt_alleles").str.split(",").alias("alts"),
    ])


def run_l1(mismatches_path: Path, rust_dir: Path, cli_unified_tsv: Path):
    import polars as pl

    mm = pl.read_parquet(mismatches_path)
    rust_sites = load_rust_sites(rust_dir)
    cli_sites = load_cli_sites(cli_unified_tsv)

    result = classify_l1_from_frames(mm, rust_sites, cli_sites)

    print("\n=== L1 Site Parity ===")
    print(result.select([
        "pos", "ref", "sample_name", "category",
        "cli_gt", "rust_gt",
        "site_alts_rust", "site_alts_cli",
        "l1_site_match",
    ]))

    match_count = result["l1_site_match"].sum()
    total = len(result)
    print(f"\nL1 site match: {match_count}/{total} mismatch cells have identical site alleles")

    return result


def run_residuals_smoke(residuals_path: Path):
    """
    Smoke-test: parse the real residuals YAML, print count + floor-3 key presence.

    Floor-3 positions (0-based): 240346, 258573, 310556
    These correspond to the three remaining concordance mismatches:
      240346 = STR allele-representation class
      258573 = STR depth-gate class
      310556 = harness artifact (Rust byte-faithful to C++ fill_monoallelic)
    """
    floor_3_positions = {240346, 258573, 310556}

    if not residuals_path.exists():
        print(f"ERROR: residuals file not found: {residuals_path}", file=sys.stderr)
        sys.exit(1)

    print(f"\n=== Residuals Smoke: {residuals_path} ===")
    residuals = parse_residuals(residuals_path)
    print(f"Parsed {len(residuals)} residual sites")

    found_floor_3 = []
    for pos_0based in floor_3_positions:
        # The key includes ref_dna; scan all keys at this position.
        matching_keys = [key for key in residuals if key[0] == pos_0based]
        if matching_keys:
            found_floor_3.append(pos_0based)
            print(f"  floor-3 pos {pos_0based} PRESENT: keys={matching_keys}")
        else:
            print(f"  floor-3 pos {pos_0based} ABSENT (not a lost-call site in C++ residuals)")

    print(f"Floor-3 positions present in residuals: {sorted(found_floor_3)} / {sorted(floor_3_positions)}")
    return residuals


def label_cell(l1_match: bool, l2_match: bool, has_trace: bool, artifact_hint: bool) -> str:
    """
    Decision tree: assign a cell to one of four diagnostic labels.

    Priority (checked top-down):
      1. HARNESS_ARTIFACT — co-located normal+mono site; harness (pos,ref)-key mis-pairs them.
      2. L1_SITE          — site allele sets differ between Rust and CLI; different inputs.
      3. L2_INPUT         — same site, but ingested observation fields differ from gVCF source.
      4. L3_LOGIC         — same site, same observations; Rust genotyper decision diverges.
    """
    if artifact_hint:
        return "HARNESS_ARTIFACT"
    if not l1_match:
        return "L1_SITE"
    if not l2_match:
        return "L2_INPUT"
    return "L3_LOGIC"


def _selftest_label():
    assert label_cell(False, True, True, False) == "L1_SITE", "L1_SITE case failed"
    assert label_cell(True, False, True, False) == "L2_INPUT", "L2_INPUT case failed"
    assert label_cell(True, True, True, False) == "L3_LOGIC", "L3_LOGIC case failed"
    assert label_cell(True, True, True, True) == "HARNESS_ARTIFACT", "HARNESS_ARTIFACT case failed"
    print("label selftest PASS")


def _build_artifact_hint_set(rust_dir: Path) -> set:
    """
    Build the set of (pos, ref) pairs where the Rust unified_sites.parquet has BOTH
    a normal site and a monoallelic site at the same (start, ref).

    These are the HARNESS_ARTIFACT candidates: the concordance harness keys by (pos, ref)
    and mis-pairs the normal + mono co-located entries, generating spurious mismatches.
    The 310556-class is the known instance at floor-3.
    """
    import duckdb

    unified_path = str(rust_dir / "unified_sites.parquet")
    query = f"""
        SELECT
            CAST(start AS BIGINT) AS pos,
            decode(ref_allele) AS ref,
            count(*) FILTER (WHERE monoallelic) AS n_mono,
            count(*) FILTER (WHERE NOT monoallelic) AS n_normal
        FROM '{unified_path}'
        GROUP BY 1, 2
        HAVING n_mono > 0 AND n_normal > 0
    """
    rows = duckdb.sql(query).fetchall()
    return {(int(row[0]), row[1]) for row in rows}


def _load_trace_index(trace_jsonl_path: Path) -> dict:
    """
    Load genotype_trace.jsonl and build an index keyed by (pos, sample_idx).

    Each value is a dict with:
      - stages: list of stage dicts
      - final_gt: gt from the Final stage (or None)
      - final_rnc: rnc from the Final stage (or None)
      - final_prov: provenance from the Final stage (or None)
    """
    import json

    index: dict = {}
    with trace_jsonl_path.open(encoding="utf-8") as file_handle:
        for line in file_handle:
            line = line.strip()
            if not line:
                continue
            record = json.loads(line)
            pos = record.get("pos")
            sample_idx = record.get("sample_idx")
            if pos is None or sample_idx is None:
                continue
            stages = record.get("stages", [])
            final_stage = next(
                (stage for stage in reversed(stages) if stage.get("stage") == "Final"),
                None,
            )
            index[(int(pos), int(sample_idx))] = {
                "stages": stages,
                "final_gt": final_stage.get("gt") if final_stage else None,
                "final_rnc": final_stage.get("rnc") if final_stage else None,
                "final_prov": final_stage.get("provenance") if final_stage else None,
            }
    return index


def run_all(
    mismatches_path: Path,
    rust_dir: Path,
    cli_unified_tsv: Path,
    gvcf_list_path: Path,
    residuals_path: Path | None,
    trace_jsonl_path: Path | None,
    out_path: Path | None,
):
    """
    Integrated report: join L1 + L2 + residuals + trace, label each cell, emit report.
    """
    import polars as pl

    print("=== Integrated Divergence Report ===")

    # L1: site parity.
    mm = pl.read_parquet(mismatches_path)
    rust_sites = load_rust_sites(rust_dir)
    cli_sites = load_cli_sites(cli_unified_tsv)
    l1_frame = classify_l1_from_frames(mm, rust_sites, cli_sites)

    # L2: input parity.
    print("\n[L2] Running input parity checks...")
    name_to_path = _build_sample_name_to_gvcf_path(gvcf_list_path)

    sample_positions: dict = {}
    for cell in mm.iter_rows(named=True):
        sample_positions.setdefault(cell["sample_name"], set()).add(cell["pos"])

    gvcf_rows_cache: dict = {}
    for sample_name in mm["sample_name"].unique().to_list():
        gvcf_path = _resolve_gvcf_path(sample_name, name_to_path)
        positions = list(sample_positions[sample_name])
        gvcf_rows_cache[sample_name] = _query_gvcf_for_positions(gvcf_path, "chr19", positions)

    l2_rows = []
    for cell in mm.iter_rows(named=True):
        pos = cell["pos"]
        sample_name = cell["sample_name"]
        sample_idx = cell["sample_idx"]

        target_alt = _resolve_cell_target_alt(cell, rust_dir)
        rust_obs = _load_rust_obs_for_cell(rust_dir, pos, sample_idx, target_alt) if target_alt else None
        gvcf_obs = _build_gvcf_obs(gvcf_rows_cache.get(sample_name, []), pos, target_alt) if target_alt else None

        if rust_obs is None and gvcf_obs is None:
            l2_match = None
            l2_diff_fields = ""
            l2_status = "NO_OBS_EITHER_SIDE"
        elif rust_obs is None:
            l2_match = None
            l2_diff_fields = ""
            l2_status = "NO_RUST_OBS"
        elif gvcf_obs is None:
            l2_match = None
            l2_diff_fields = ""
            l2_status = "NO_GVCF_OBS"
        else:
            match_result, diff_fields = compare_obs(rust_obs, gvcf_obs)
            l2_match = match_result
            l2_diff_fields = ",".join(diff_fields)
            l2_status = "MATCH" if match_result else "DIVERGE"

        l2_rows.append({
            "pos": pos,
            "ref": cell["ref"],
            "sample_idx": sample_idx,
            "l2_input_match": l2_match,
            "l2_diff_fields": l2_diff_fields,
            "l2_status": l2_status,
        })

    l2_frame = pl.DataFrame({
        "pos": [r["pos"] for r in l2_rows],
        "ref": [r["ref"] for r in l2_rows],
        "sample_idx": [r["sample_idx"] for r in l2_rows],
        "l2_input_match": [r["l2_input_match"] for r in l2_rows],
        "l2_diff_fields": [r["l2_diff_fields"] for r in l2_rows],
        "l2_status": [r["l2_status"] for r in l2_rows],
    })

    # Artifact hint set: (pos, ref) co-located normal+mono sites.
    artifact_hint_set = _build_artifact_hint_set(rust_dir)
    print(f"[Artifact] co-located normal+mono sites: {sorted(artifact_hint_set)}")

    # Residuals: load if provided.
    residuals: dict = {}
    if residuals_path is not None and residuals_path.exists():
        residuals = parse_residuals(residuals_path)
        print(f"[Residuals] Loaded {len(residuals)} residual sites")

    # Trace: load if provided.
    trace_index: dict = {}
    if trace_jsonl_path is not None and trace_jsonl_path.exists():
        trace_index = _load_trace_index(trace_jsonl_path)
        print(f"[Trace] Loaded {len(trace_index)} trace entries")

    # Join L1 + L2 + label each cell.
    combined = l1_frame.join(
        l2_frame.select(["pos", "ref", "sample_idx", "l2_input_match", "l2_diff_fields", "l2_status"]),
        on=["pos", "ref", "sample_idx"],
        how="left",
    )

    report_rows = []
    for cell in combined.iter_rows(named=True):
        pos = cell["pos"]
        ref = cell["ref"]
        sample_idx = cell["sample_idx"]
        category = cell.get("category", "")

        l1_match = bool(cell.get("l1_site_match", False))

        # l2_input_match: None means no obs found — treat as mismatch for labelling
        # (missing obs IS an input discrepancy: Rust failed to ingest what gVCF has).
        raw_l2 = cell.get("l2_input_match")
        l2_match = bool(raw_l2) if raw_l2 is not None else False

        artifact_hint = (pos, ref) in artifact_hint_set

        trace_entry = trace_index.get((pos, sample_idx))
        has_trace = trace_entry is not None
        trace_final = (
            f"gt={trace_entry['final_gt']} rnc={trace_entry['final_rnc']} prov={trace_entry['final_prov']}"
            if trace_entry else ""
        )

        # Residual presence: any key at this pos (ref may differ in monoallelic case).
        residual_keys = [key for key in residuals if key[0] == pos]
        residual_present = len(residual_keys) > 0

        label = label_cell(l1_match, l2_match, has_trace, artifact_hint)

        report_rows.append({
            "pos": pos,
            "ref": ref,
            "sample_idx": sample_idx,
            "sample_name": cell.get("sample_name", ""),
            "category": category,
            "cli_gt": cell.get("cli_gt", ""),
            "rust_gt": cell.get("rust_gt", ""),
            "l1_site_match": l1_match,
            "l2_input_match": raw_l2,
            "l2_diff_fields": cell.get("l2_diff_fields", ""),
            "l2_status": cell.get("l2_status", ""),
            "residual_present": residual_present,
            "has_trace": has_trace,
            "trace_final": trace_final,
            "label": label,
        })

    report_frame = pl.DataFrame(report_rows)

    print("\n=== Per-Cell Report ===")
    display_cols = [
        "pos", "ref", "sample_idx", "category", "cli_gt", "rust_gt",
        "l1_site_match", "l2_input_match", "l2_diff_fields", "l2_status",
        "residual_present", "trace_final", "label",
    ]
    print(report_frame.select([c for c in display_cols if c in report_frame.columns]))

    print("\n=== Summary by Label + Category ===")
    summary = (
        report_frame
        .group_by(["label", "category"])
        .agg(pl.len().alias("count"))
        .sort(["label", "category"])
    )
    print(summary)

    if out_path is not None:
        report_frame.write_parquet(out_path)
        print(f"\nReport written to {out_path}")

    return report_frame


def main():
    parser = argparse.ArgumentParser(
        description="Divergence oracle: classify per-cell Rust vs CLI mismatches."
    )
    parser.add_argument("--mismatches", type=Path, help="Mismatch parquet from --dump-mismatches")
    parser.add_argument("--rust-dir", type=Path, help="Rust output directory (contains unified_sites.parquet)")
    parser.add_argument("--cli-unified", type=Path, help="CLI unified_sites.tsv (tab-delimited, 0-based pos)")
    parser.add_argument("--cli-bcf", type=Path, help="CLI result BCF file")
    parser.add_argument("--gvcf-list", type=Path, help="gVCF list file")
    parser.add_argument("--residuals", type=Path, help="C++ residuals YAML (from glnexus_cli --debug)")
    parser.add_argument("--trace-jsonl", type=Path, help="Rust genotype trace JSONL (from --trace-positions)")
    parser.add_argument("--out", type=Path, help="Optional report output path (parquet)")
    parser.add_argument(
        "--stage",
        choices=["l1", "l2", "residuals", "all"],
        default="all",
        help="Which classification stage(s) to run",
    )
    parser.add_argument("--selftest", action="store_true", help="Run self-tests and exit")

    args = parser.parse_args()

    if args.selftest:
        import tempfile
        _selftest_l1()
        _selftest_l2()
        with tempfile.NamedTemporaryFile(suffix=".yml", delete=False) as tmp:
            tmp_path = Path(tmp.name)
        _selftest_residuals(tmp_path)
        tmp_path.unlink(missing_ok=True)
        _selftest_label()
        return

    if args.stage == "residuals":
        if args.residuals is None:
            parser.error("--residuals is required for --stage residuals")
        run_residuals_smoke(args.residuals)
        return

    required_args = {
        "mismatches": args.mismatches,
        "rust-dir": args.rust_dir,
        "cli-unified": args.cli_unified,
        "cli-bcf": args.cli_bcf,
        "gvcf-list": args.gvcf_list,
    }
    missing_args = [name for name, value in required_args.items() if value is None]
    if missing_args:
        parser.error(f"Missing required arguments: {', '.join('--' + a for a in missing_args)}")

    if not args.mismatches.exists():
        print(f"ERROR: mismatches file not found: {args.mismatches}", file=sys.stderr)
        sys.exit(1)

    if args.stage in ("l1", "all") and args.stage != "all":
        run_l1(args.mismatches, args.rust_dir, args.cli_unified)

    if args.stage in ("l2", "all") and args.stage != "all":
        if args.gvcf_list is None:
            parser.error("--gvcf-list is required for --stage l2")
        run_l2(args.mismatches, args.rust_dir, args.gvcf_list)

    if args.stage in ("residuals", "all") and args.stage != "all":
        if args.residuals is not None:
            run_residuals_smoke(args.residuals)

    if args.stage == "all":
        run_all(
            mismatches_path=args.mismatches,
            rust_dir=args.rust_dir,
            cli_unified_tsv=args.cli_unified,
            gvcf_list_path=args.gvcf_list,
            residuals_path=args.residuals,
            trace_jsonl_path=args.trace_jsonl,
            out_path=args.out,
        )


if __name__ == "__main__":
    main()
