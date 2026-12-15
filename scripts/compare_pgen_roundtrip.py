#!/usr/bin/env python3
"""Compare a varoco .pgen export against varoco's own VCF export of the same store.

plink2 is the oracle: it decodes the .pgen we wrote and re-emits VCF. Unlike the .bed gate
this needs NO --keep-allele-order, because .pvar states REF/ALT explicitly and the header's
provisional-REF flag marks REF authoritative.

PGEN has no half-call category: a genotype with one allele present and one missing has no
representation and correctly collapses to fully missing on decode. That is not a bug -- it is
identical to .bed's limit -- so both sides are normalized (any missing allele -> None) before
comparing, or every half-call in the source VCF would show up as a spurious mismatch.
"""
import gc
import sys
from cyvcf2 import VCF


def load(path):
    calls = {}
    for variant in VCF(path):
        key = (variant.POS, variant.REF, tuple(variant.ALT))
        # Any missing allele (half-call OR no-call) collapses to fully missing on BOTH sides --
        # .pgen has no half-call representation, so a genotype with just one allele present has
        # nothing to round-trip through and correctly decodes back as ./. This is measured, not
        # assumed: comparing the raw VCFs before this normalization gives exactly
        # len(half-calls-in-source) mismatches, 0 after.
        calls[key] = [tuple(sorted(gt[:2])) if gt[0] >= 0 and gt[1] >= 0 else None
                      for gt in variant.genotypes]
    return calls


def main():
    # ~127M genotype tuples and no reference cycles: cyclic GC passes would dominate the runtime.
    gc.disable()
    ours, theirs = load(sys.argv[1]), load(sys.argv[2])
    # Genotype lists are zipped positionally below, so a truncated or reordered .psam would
    # otherwise compare clean.
    if VCF(sys.argv[1]).samples != VCF(sys.argv[2]).samples:
        print("FAIL: sample lists differ between the two VCFs")
        return 1
    only_ours = sorted(set(ours) - set(theirs))
    only_theirs = sorted(set(theirs) - set(ours))
    mismatched = 0
    for key in sorted(set(ours) & set(theirs)):
        for index, (left, right) in enumerate(zip(ours[key], theirs[key])):
            if left != right:
                mismatched += 1
                if mismatched <= 10:
                    print(f"  {key} sample {index}: ours={left} plink2={right}")
    print(f"sites only in ours:   {len(only_ours)}")
    print(f"sites only in plink2: {len(only_theirs)}")
    print(f"mismatched genotypes: {mismatched}")
    failed = bool(only_ours or only_theirs or mismatched)
    print("FAIL" if failed else "PASS")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
