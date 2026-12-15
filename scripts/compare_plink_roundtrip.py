"""Compare a PLINK round-trip VCF against the BCF export it was derived from.

Only the documented lossy mapping is tolerated:
  - a genotype that is a half-call or no-call in the BCF must be ./. in the round-trip
  - at a multiallelic site, the row for ALT k must call only samples whose GT uses
    solely REF and ALT k; every other sample must be ./.
Any other difference is reported and exits non-zero.
"""
import sys
from collections import defaultdict
from cyvcf2 import VCF


def plink_expected(gt, alt_index):
    """Mirror plink_encoder::bed_code. Returns 0 hom-ref, 1 het, 2 hom-alt, -1 missing."""
    first, second, *_ = gt
    if first < 0 or second < 0:
        return -1
    if (first not in (0, alt_index)) or (second not in (0, alt_index)):
        return -1
    return (first == alt_index) + (second == alt_index)


def main(bcf_path, vcf_path):
    # Key on the .bim ID, which we control, NOT on (pos, ref, alt): plink reassigns A1 to the
    # minor allele unless --keep-allele-order is passed, and keying on alleles would turn that
    # into a flood of phantom "missing row" reports instead of naming the real cause.
    roundtrip = {}
    for variant in VCF(vcf_path):
        roundtrip[variant.ID] = (
            variant.REF.upper(), variant.ALT[0].upper(),
            [int(g[0]) + int(g[1]) if g[0] >= 0 and g[1] >= 0 else -1
             for g in variant.genotypes])

    mismatches = defaultdict(int)
    examples = []
    sites = 0
    expected_rows = 0
    for variant in VCF(bcf_path):
        sites += 1
        for alt_offset, alt in enumerate(variant.ALT):
            expected_rows += 1
            variant_id = f"{variant.CHROM}:{variant.POS}:{variant.REF.upper()}:{alt.upper()}"
            entry = roundtrip.get(variant_id)
            if entry is None:
                mismatches["missing_row"] += 1
                if len(examples) < 10:
                    examples.append(f"no .bed row for {variant_id}")
                continue
            observed_ref, observed_alt, observed = entry
            if (observed_ref, observed_alt) != (variant.REF.upper(), alt.upper()):
                mismatches["allele_swap"] += 1
                if len(examples) < 10:
                    examples.append(
                        f"{variant_id}: plink reordered alleles to "
                        f"REF={observed_ref} ALT={observed_alt} "
                        f"(is --keep-allele-order missing?)")
                continue
            for sample_index, gt in enumerate(variant.genotypes):
                expected = plink_expected(gt, alt_offset + 1)
                if observed[sample_index] != expected:
                    mismatches["genotype"] += 1
                    if len(examples) < 10:
                        examples.append(
                            f"{variant_id} sample {sample_index}: expected {expected}, "
                            f"plink gave {observed[sample_index]} (source GT {gt})")

    # Catches a writer that emits EXTRA or duplicated rows, which the lookup above cannot see.
    if len(roundtrip) != expected_rows:
        mismatches["row_count"] += 1
        examples.append(f"plink has {len(roundtrip)} rows, expected {expected_rows}")
    # plink renames samples to FID_IID, i.e. "0_<name>".
    bcf_samples = VCF(bcf_path).samples
    plink_samples = VCF(vcf_path).samples
    if len(plink_samples) != len(bcf_samples):
        mismatches["sample_count"] += 1
        examples.append(f"plink has {len(plink_samples)} samples, expected {len(bcf_samples)}")
    else:
        # Compare every position, not just index 0: a permutation past the first entry (e.g. two
        # samples swapped mid-list) would otherwise pass silently.
        expected = [f"0_{name}" for name in bcf_samples]
        for index, (observed, wanted) in enumerate(zip(plink_samples, expected)):
            if observed != wanted:
                mismatches["sample_order"] += 1
                if len(examples) < 10:
                    examples.append(f"sample {index} is {observed}, expected {wanted}")

    print(f"sites compared: {sites}")
    print(f"plink rows:     {len(roundtrip)} (expected {expected_rows})")
    if not mismatches:
        print("PASS: round-trip matches the documented mapping exactly")
        return 0
    print(f"FAIL: {dict(mismatches)}")
    for line in examples:
        print("  " + line)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
