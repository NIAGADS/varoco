# scripts/profile_format_fields.py
"""Extract sidecar-layout shape parameters from a GLnexus CLI BCF.

Usage: uv run --with cyvcf2,polars python scripts/profile_format_fields.py \
    glnexus_cli_small_output_5k/result_5k.bcf crates/sidecar-bench/profile.json
"""
import json
import sys
from collections import Counter
from cyvcf2 import VCF


def main(bcf_path: str, out_path: str) -> None:
    vcf = VCF(bcf_path)
    n_alleles = Counter()
    total_cells = 0
    populated_pl_cells = 0
    ref_depth_sum = 0
    ref_depth_n = 0
    pl_max = 0

    for variant in vcf:
        r = len(variant.ALT) + 1  # ref + alts
        n_alleles[r] += 1
        total_cells += len(variant.gt_types)
        pls = variant.format("PL")
        ad = variant.format("AD")
        if pls is not None:
            for row in pls:
                first = row[0]
                if first != -2147483648 and first >= 0:
                    populated_pl_cells += 1
                    row_max = max((int(v) for v in row if v >= 0), default=0)
                    if row_max > pl_max:
                        pl_max = row_max
        if ad is not None:
            for row in ad:
                if row[0] >= 0:
                    ref_depth_sum += int(row[0])
                    ref_depth_n += 1

    site_total = sum(n_alleles.values())
    dist = sorted(((int(k), v / site_total) for k, v in n_alleles.items()))
    profile = {
        "n_alleles_dist": [[k, round(p, 6)] for k, p in dist],
        "variant_genotype_rate": round(populated_pl_cells / max(total_cells, 1), 6),
        "max_alleles_cap": max(n_alleles),
        "mean_ref_depth": round(ref_depth_sum / max(ref_depth_n, 1)),
        "pl_max": int(pl_max),
    }
    with open(out_path, "w") as handle:
        json.dump(profile, handle, indent=2)
    print(json.dumps(profile, indent=2))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
