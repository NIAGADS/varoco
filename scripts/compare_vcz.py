"""Compare a .vcz store against the .bcf export of the SAME store, cell by cell.

LAA/LAD/LPL are recomputed here from the BCF's dense AD and PL, independently of the Rust
derivation, so this checks the mapping and not just the plumbing.

An --enable-qc store keeps the local alleles of its pre-mask genotypes, so for one, pass
`--local-alleles-from PLAIN.bcf` (the same export without --enable-qc) to derive LAA/LAD/LPL from
its GT/AD/PL; every other field still comes from STORE.bcf.

    uv run --with zarr,numcodecs,numpy,cyvcf2 python scripts/compare_vcz.py STORE.vcz STORE.bcf
"""
import argparse
import sys

import numpy as np
import zarr
from cyvcf2 import VCF

MISSING = -1
FILL = -2


def pick(table, index, valid):
    """table[sample, index[sample]] with out-of-range and negative entries as MISSING."""
    if table is None:
        return np.full(index.shape[0], MISSING, dtype=np.int64)
    width = table.shape[1]
    if width == 0:
        return np.full(index.shape[0], MISSING, dtype=np.int64)
    clamped = np.clip(index, 0, max(width - 1, 0))
    taken = np.take_along_axis(table, clamped[:, None], axis=1)[:, 0]
    # cyvcf2 renders a missing integer as a large negative; the spec's missing is -1.
    return np.where(valid & (index < width) & (taken >= 0), taken, MISSING)


def expected_local(genotypes, allele_depth, likelihoods):
    """Vectorised mirror of derive_local_alleles over every sample of one variant.

    `genotypes` is (samples, 2) with negatives for uncalled. Returns laa (s,2), lad (s,3),
    lpl (s,6).
    """
    samples = genotypes.shape[0]
    alt_first = np.where(genotypes[:, 0] > 0, genotypes[:, 0], 0)
    alt_second = np.where(genotypes[:, 1] > 0, genotypes[:, 1], 0)
    both = (alt_first > 0) & (alt_second > 0)
    lower = np.where(both, np.minimum(alt_first, alt_second),
                     np.maximum(alt_first, alt_second))
    upper = np.where(both & (alt_first != alt_second),
                     np.maximum(alt_first, alt_second), 0)
    # REF is always local, so the list is [0, lower, upper] and is ascending where it is valid.
    local = np.stack([np.zeros(samples, dtype=np.int64), lower, upper], axis=1)
    local_length = 1 + (lower > 0).astype(np.int64) + (upper > 0).astype(np.int64)

    laa = np.stack([np.where(lower > 0, lower, FILL),
                    np.where(upper > 0, upper, FILL)], axis=1)

    lad = np.full((samples, 3), FILL, dtype=np.int64)
    for slot in range(3):
        valid = slot < local_length
        lad[:, slot] = np.where(valid, pick(allele_depth, local[:, slot], valid), FILL)

    lpl = np.full((samples, 6), FILL, dtype=np.int64)
    for low in range(3):
        for high in range(low, 3):
            slot = high * (high + 1) // 2 + low
            valid = high < local_length
            first, second = local[:, low], local[:, high]
            target = second * (second + 1) // 2 + first
            lpl[:, slot] = np.where(valid, pick(likelihoods, target, valid), FILL)
    return laa, lad, lpl


def genotype_pairs(record):
    raw_genotypes = np.asarray(record.genotypes, dtype=np.int64)
    if raw_genotypes.shape[1] != 3:
        raise ValueError(
            f"record.genotypes width is {raw_genotypes.shape[1]}, expected 3 "
            "(allele1, allele2, phased)"
        )
    return raw_genotypes[:, :2]


def normalise(values, width):
    if values is None:
        return None
    array = np.asarray(values)
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    if array.shape[1] < width:
        raise ValueError(f"field is {array.shape[1]} wide, expected at least {width}")
    return np.where(array[:, :width] < 0, MISSING, array[:, :width])


def rnc_characters(values, samples):
    """Our BCF writes RNC as a width-3 character column (`.,.`) -- see the parked
    rnc-comma-vs-htslib note -- so strip the separator before splitting into two U1 columns.

    np.char.replace narrows the dtype to the post-replacement width (<U2, not <U3), so the
    result must be cast back to a fixed width before .view("U1") -- otherwise .view() sees half
    as many code points as expected and the reshape below fails."""
    if values is None:
        return None
    flat = np.char.replace(np.asarray(values).astype("U3"), ",", "").astype("U2")
    return flat.view("U1").reshape(samples, 2)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("store")
    parser.add_argument("bcf")
    parser.add_argument("--block", type=int, default=1000,
                        help="variants held in memory at once")
    parser.add_argument("--limit", type=int, default=0, help="stop after N variants (0 = all)")
    parser.add_argument("--local-alleles-from", metavar="PLAIN_BCF",
                        help="derive LAA/LAD/LPL from this BCF instead (same sites, unmasked GT)")
    arguments = parser.parse_args()

    group = zarr.open_group(arguments.store, mode="r")
    variant_count, samples = group["call_genotype"].shape[:2]
    if arguments.limit:
        variant_count = min(variant_count, arguments.limit)
    fields = ("GT", "DP", "GQ", "RNC", "SB", "LAA", "LAD", "LPL", "POS", "AN", "ALLELE")
    per_variant = {"POS", "AN", "ALLELE"}
    mismatches = dict.fromkeys(fields, 0)
    first = {}
    compared = 0
    reader = VCF(arguments.bcf)
    if len(reader.samples) != samples:
        print(f"BCF has {len(reader.samples)} samples, store has {samples}", file=sys.stderr)
        return 2
    records = iter(reader)
    local_records = None
    if arguments.local_alleles_from:
        local_reader = VCF(arguments.local_alleles_from)
        if local_reader.samples != reader.samples:
            print("the --local-alleles-from BCF has different samples", file=sys.stderr)
            return 2
        local_records = iter(local_reader)

    for block_start in range(0, variant_count, arguments.block):
        block_end = min(block_start + arguments.block, variant_count)
        window = slice(block_start, block_end)
        block = {
            "GT": group["call_genotype"][window],
            "DP": group["call_DP"][window],
            "GQ": group["call_GQ"][window],
            "RNC": group["call_RNC"][window],
            "SB": group["call_SB"][window],
            "LAA": group["call_LAA"][window],
            "LAD": group["call_LAD"][window],
            "LPL": group["call_LPL"][window],
            "POS": group["variant_position"][window],
            "AN": group["variant_AN"][window],
            "ALLELE": group["variant_allele"][window],
        }
        for row in range(block_end - block_start):
            record = next(records, None)
            if record is None:
                print(f"BCF ended early at variant {block_start + row}", file=sys.stderr)
                return 2
            index = block_start + row
            compared += samples

            def note(field, count):
                if count:
                    mismatches[field] += int(count)
                    first.setdefault(field, f"variant {index} ({record.CHROM}:{record.POS})")

            note("POS", int(block["POS"][row]) != record.POS)
            info_an = record.INFO.get("AN")
            if info_an is not None:
                note("AN", int(block["AN"][row]) != int(info_an))
            expected_alleles = np.array([record.REF] + list(record.ALT))
            alleles = np.asarray(block["ALLELE"][row])[: expected_alleles.shape[0]]
            note("ALLELE", (alleles != expected_alleles).sum())

            genotypes = genotype_pairs(record)
            expected_gt = np.where(genotypes < 0, MISSING, genotypes)
            note("GT", (block["GT"][row] != expected_gt).sum())

            depth = normalise(record.format("DP"), 1)
            if depth is not None:
                note("DP", (block["DP"][row] != depth[:, 0]).sum())
            quality = normalise(record.format("GQ"), 1)
            if quality is not None:
                note("GQ", (block["GQ"][row] != quality[:, 0]).sum())
            strand_bias = normalise(record.format("SB"), 4)
            if strand_bias is not None:
                note("SB", (block["SB"][row] != strand_bias).sum())
            reasons = rnc_characters(record.format("RNC"), samples)
            if reasons is not None:
                note("RNC", (block["RNC"][row] != reasons).sum())

            local_record, local_genotypes = record, genotypes
            if local_records is not None:
                local_record = next(local_records, None)
                if local_record is None:
                    print(f"--local-alleles-from BCF ended early at variant {index}", file=sys.stderr)
                    return 2
                if (local_record.POS, local_record.REF, local_record.ALT) != (
                        record.POS, record.REF, record.ALT):
                    print(f"--local-alleles-from BCF disagrees on the site at variant {index}: "
                          f"{local_record.POS} {local_record.REF} {local_record.ALT} vs "
                          f"{record.POS} {record.REF} {record.ALT}", file=sys.stderr)
                    return 2
                local_genotypes = genotype_pairs(local_record)
            allele_depth = local_record.format("AD")
            likelihoods = local_record.format("PL")
            laa, lad, lpl = expected_local(
                local_genotypes,
                np.asarray(allele_depth, dtype=np.int64) if allele_depth is not None else None,
                np.asarray(likelihoods, dtype=np.int64) if likelihoods is not None else None,
            )
            note("LAA", (block["LAA"][row] != laa).sum())
            note("LAD", (block["LAD"][row] != lad).sum())
            note("LPL", (block["LPL"][row] != lpl).sum())

    if not arguments.limit and next(records, None) is not None:
        print(
            f"BCF has more records than the store's {variant_count} variants",
            file=sys.stderr,
        )
        return 2
    if not arguments.limit and local_records is not None and next(local_records, None) is not None:
        print(
            f"--local-alleles-from BCF has more records than the store's {variant_count} variants",
            file=sys.stderr,
        )
        return 2

    total = sum(mismatches.values())
    print(f"compared {compared:,} cells over {variant_count:,} variants")
    for field in fields:
        count = mismatches[field]
        scale = variant_count if field in per_variant else compared
        marker = "" if count == 0 else f"   FIRST: {first.get(field)}"
        print(f"  {field:<4} {count:>12,} / {scale:,}{marker}")
    print("RESULT:", "PASS" if total == 0 else f"FAIL ({total:,} mismatches)")
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
