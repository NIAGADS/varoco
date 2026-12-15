#!/usr/bin/env python3
"""Compare a GDS's annotation/format/{GQ,AD} leaves against a BCF export of the same store.

Reads the raw int32 dumps scripts/gds_dump_format.R produced and rebuilds the same element order
from the BCF with cyvcf2, then requires every cell to match:

  GQ  Number=1  one column per variant  -> [v0 samples..., v1 samples..., ...]
  AD  Number=R  1+n_alts columns/variant -> per variant, allele-major then sample-minor

Missing on the GDS side is NA_integer_ (i32 min); htslib renders its own missing/end-of-vector
sentinels as negatives through cyvcf2, so both are folded to the same value before comparing.
Also asserts the @data column-count vectors and that the BCF consumed every GDS element -- a
truncated or over-long leaf is exactly what a lockstep bug between the two readers would produce.
"""
import sys

import numpy as np
from cyvcf2 import VCF

NA = np.int32(-2147483648)


def normalize(values):
    """htslib missing/end-of-vector arrive as negatives; AD and GQ are never legitimately < 0."""
    values = np.asarray(values).astype(np.int64)
    return np.where(values < 0, NA, values).astype(np.int32)


def main():
    work, tag = sys.argv[1], sys.argv[2]
    gds_gq = np.fromfile(f"{work}/{tag}.GQ.i32", dtype=np.int32)
    gds_ad = np.fromfile(f"{work}/{tag}.AD.i32", dtype=np.int32)
    at_gq = np.fromfile(f"{work}/{tag}.GQ.atdata.i32", dtype=np.int32)
    at_ad = np.fromfile(f"{work}/{tag}.AD.atdata.i32", dtype=np.int32)

    vcf = VCF(f"{work}/{tag}.bcf")
    n_samples = len(vcf.samples)

    gq_offset = ad_offset = 0
    gq_bad = ad_bad = 0
    shape_bad = 0
    examples = []
    sites = 0

    for i, variant in enumerate(vcf):
        n_alt = len(variant.ALT)
        if i >= len(at_gq) or at_gq[i] != 1 or at_ad[i] != n_alt + 1:
            shape_bad += 1
            if len(examples) < 5:
                examples.append(("@data", i, at_gq[i] if i < len(at_gq) else None,
                                 at_ad[i] if i < len(at_ad) else None, n_alt))
            continue

        expected = normalize(variant.format("GQ")).reshape(n_samples)
        got = gds_gq[gq_offset:gq_offset + n_samples]
        diff = np.flatnonzero(got != expected)
        if diff.size:
            gq_bad += int(diff.size)
            if len(examples) < 5:
                examples.append(("GQ", i, int(diff[0]), int(expected[diff[0]]), int(got[diff[0]])))
        gq_offset += n_samples

        # (n_samples, n_alt+1) -> transpose -> allele-major, sample-minor
        expected = normalize(variant.format("AD")).T.reshape(-1)
        got = gds_ad[ad_offset:ad_offset + expected.size]
        diff = np.flatnonzero(got != expected)
        if diff.size:
            ad_bad += int(diff.size)
            if len(examples) < 5:
                examples.append(("AD", i, int(diff[0]), int(expected[diff[0]]), int(got[diff[0]])))
        ad_offset += expected.size
        sites += 1

    consumed = gq_offset == gds_gq.size and ad_offset == gds_ad.size
    print(f"{tag}: sites={sites} gq_cells={gq_offset} ad_cells={ad_offset} "
          f"consumed_all_gds_elements={consumed}")
    print(f"{tag}: mismatches GQ={gq_bad} AD={ad_bad} shape={shape_bad}")
    for example in examples:
        print("   ", example)

    ok = gq_bad == 0 and ad_bad == 0 and shape_bad == 0 and consumed and sites == len(at_gq)
    if not ok and sites != len(at_gq):
        print(f"{tag}: BCF has {sites} records but the GDS declares {len(at_gq)} variants")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
