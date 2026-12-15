"""Parse the C++ [ALLELEDBG] dump into ground truth, with strict validation.

Unlike the prior session's unif_diff.py, this REFUSES to emit a target it cannot
fully account for: torn lines (concurrent stderr writes) silently misattribute a
site's keys to its predecessor, which is how the 24-vs-26 site discrepancy and the
']=C' pseudo-allele got into the design doc's numbers. Run the CLI with -t 1.

Emits two products:
  keys[site]   -> set of (beg, end, dna) unification keys        (structural)
  probes[site] -> set of (rec_beg, rec_end, alt, mapping)        (behavioral; the real target)

The probes are what actually matter: they are the exact (record_range, ALT) lookups
the genotyper performs, with C++'s resulting unified-allele index. Rust must
reproduce `mapping` for every probe. Key-set equality over-constrains (it includes
inert keys no observation ever probes).
"""

import re
import sys
from collections import defaultdict

HEADER = re.compile(r"^\s*UNIF site\.beg=(\d+) keys \(range,dna -> unified_id\):\s*$")
KEY = re.compile(r"^    \[(\d+),(\d+)\) (\S+) -> (-?\d+)$")
REC = re.compile(r"^\[ALLELEDBG\] site\.beg=(\d+) rec=\[(\d+),(\d+)\) ref=(\S+) n_allele=(\d+)$")
ALT = re.compile(r"^    alt\[(\d+)\]=(\S+) key=\(\[(\d+),(\d+)\),(\S+)\) is_dna=([01]) -> mapping=(-?\d+)$")


def parse(path, expected_sites):
    keys = defaultdict(set)
    probes = defaultdict(set)
    in_unif = None
    cur_rec = None
    torn = []

    for lineno, line in enumerate(open(path), 1):
        line = line.rstrip("\n")

        m = HEADER.match(line)
        if m:
            in_unif = int(m.group(1))
            keys.setdefault(in_unif, set())
            cur_rec = None
            continue

        if in_unif is not None:
            m = KEY.match(line)
            if m:
                beg, end, dna, uid = int(m.group(1)), int(m.group(2)), m.group(3), int(m.group(4))
                # uid is retained: the idx-0 key IS (site.pos, ref.dna), which is the only way
                # to recover C++'s site RANGE from the dump. Joining Rust sites on `start` alone
                # is ambiguous -- several sites can share a start (e.g. a monoallelic site and a
                # large multiallelic one at 258573) -- and picks the wrong site.
                keys[in_unif].add((beg, end, dna, uid))
                continue
            in_unif = None  # block ended

        m = REC.match(line)
        if m:
            cur_rec = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
            continue

        m = ALT.match(line)
        if m:
            if cur_rec is None:
                torn.append((lineno, "alt line with no preceding rec header", line))
                continue
            site = cur_rec[0]
            rb, re_ = int(m.group(3)), int(m.group(4))
            alt, is_dna, mapping = m.group(5), int(m.group(6)), int(m.group(7))
            if (rb, re_) != (cur_rec[1], cur_rec[2]):
                torn.append((lineno, "alt range disagrees with rec header", line))
                continue
            if is_dna:
                probes[site].add((rb, re_, alt, mapping))
            continue

        # Any line that looks like it *should* have matched but didn't => torn.
        if "ALLELEDBG" in line or re.match(r"^\s+(alt\[|\[\d+,)", line):
            torn.append((lineno, "unparseable ALLELEDBG-ish line", line))

    return keys, probes, torn


def main():
    dump = sys.argv[1]
    sites_file = sys.argv[2]
    expected = sorted(int(x) for x in open(sites_file) if x.strip())

    keys, probes, torn = parse(dump, expected)

    print(f"expected sites : {len(expected)}")
    print(f"UNIF blocks    : {len(keys)}")
    print(f"probe sites    : {len(probes)}")
    print(f"torn lines     : {len(torn)}")

    for lineno, why, line in torn[:10]:
        print(f"  TORN {lineno}: {why}\n       {line[:120]!r}")

    missing = sorted(set(expected) - set(keys))
    if missing:
        print(f"\nFAIL: {len(missing)} expected sites have no UNIF block: {missing}")
    extra = sorted(set(keys) - set(expected))
    if extra:
        print(f"\nWARN: {len(extra)} unexpected sites dumped: {extra}")

    if torn or missing:
        print("\n=> GROUND TRUTH REJECTED. Re-run glnexus_cli with --threads 1.")
        return 1

    total_keys = sum(len(v) for v in keys.values())
    total_probes = sum(len(v) for v in probes.values())
    hit = sum(1 for s in probes for p in probes[s] if p[3] != -1)
    print(f"\nCLEAN. keys={total_keys} probes={total_probes} (mapped={hit}, unmapped={total_probes-hit})")

    import json
    out = {
        "keys": {str(s): sorted(list(v)) for s, v in keys.items()},
        "probes": {str(s): sorted(list(v)) for s, v in probes.items()},
    }
    with open(sys.argv[3], "w") as fh:
        json.dump(out, fh)
    print(f"wrote {sys.argv[3]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
