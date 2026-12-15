"""Classify the C++ vs Rust unification delta against a CLEAN [ALLELEDBG] dump.

JOIN CORRECTNESS (the thing that makes this analysis trustworthy):
Several sites can share a `start` -- e.g. at 258573 Rust has both a monoallelic
[258573,258579) and a 31-ALT [258573,258597); at 125516 it has seven. Joining on
`start` alone silently compares C++'s site against the wrong Rust site and invents
bogus divergences. C++'s index-0 key IS (site.pos, ref.dna) (fill_implicit_unification,
types.cc:404 with i=0), so the dump reveals C++'s exact site range and REF -- we join
Rust on the FULL (start, end) and verify the REF agrees.

KNOWN GROUND-TRUTH LIMITATION: the C++ instrumentation's `dumped_unif` guard is keyed
by site.pos.beg only, so when several C++ sites share a beg only the FIRST is dumped.
Sites whose C++ REF does not match any Rust site at (start,end) are reported as
UNRESOLVED rather than silently counted as divergences.

Two analyses:
  STRUCTURAL - which C++ keys does Rust lack, bucketed by C++ key family.
  BEHAVIORAL - the real target. Replay every probe C++ performed against Rust's map
               for the SAME site and compare the resulting index.

Usage: unif_classify.py truth.json rust_unified_sites.parquet
"""

import json
import sys
from collections import Counter, defaultdict

import polars as pl


def dec(x):
    return bytes(x).decode() if isinstance(x, (bytes, bytearray, list)) else x


def main():
    truth = json.load(open(sys.argv[1]))
    cpp_keys = {int(k): {tuple(t) for t in v} for k, v in truth["keys"].items()}
    cpp_probes = {int(k): {tuple(t) for t in v} for k, v in truth["probes"].items()}

    sites = pl.read_parquet(sys.argv[2])

    # Rust sites keyed by the FULL range, not just start.
    rust_by_range = {}
    for r in sites.iter_rows(named=True):
        rust_by_range[(r["start"], r["end"])] = (
            dec(r["ref_allele"]),
            [dec(a) for a in r["alt_alleles"]],
            bool(r["monoallelic"]),
            {(p, e, dec(a)): u for p, e, a, u in zip(
                r["unif_orig_pos"], r["unif_orig_end"], r["unif_orig_alt"], r["unif_unified_idx"])},
        )

    # C++ site geometry from the idx-0 (REF) key.
    resolved, unresolved = {}, []
    for site, keyset in cpp_keys.items():
        ref_keys = [(b, e, d) for (b, e, d, u) in keyset if u == 0]
        if len(ref_keys) != 1:
            unresolved.append((site, f"{len(ref_keys)} idx-0 keys; cannot infer site range"))
            continue
        cb, ce, cref = ref_keys[0]
        hit = rust_by_range.get((cb, ce))
        if hit is None:
            unresolved.append((site, f"C++ site [{cb},{ce}) REF={cref[:20]} has NO Rust site at that range"))
            continue
        if hit[0] != cref:
            unresolved.append((site, f"REF mismatch at [{cb},{ce}): cpp={cref[:20]} rust={hit[0][:20]}"))
            continue
        resolved[site] = ((cb, ce), hit)

    print("=" * 74)
    print(f"JOIN: {len(resolved)}/{len(cpp_keys)} sites resolved on full (start,end) + REF")
    print("=" * 74)
    for site, why in unresolved:
        print(f"  UNRESOLVED site {site}: {why}")
    if not resolved:
        print("\nNothing resolved -- cannot report a delta.")
        return 1

    # ---------- STRUCTURAL ----------
    fam = Counter()
    cpp_only_total = rust_only_total = 0
    for site, ((cb, ce), (cref, calts, mono, rmap)) in resolved.items():
        cset = {(b, e, d) for (b, e, d, u) in cpp_keys[site]}
        rset = set(rmap.keys())
        conly, ronly = cset - rset, rset - cset
        cpp_only_total += len(conly)
        rust_only_total += len(ronly)
        for (b, e, d) in conly:
            if (b, e) == (cb, ce) and d == cref:
                fam["padded_REF (idx 0)"] += 1
            elif (b, e) == (cb, ce) and d in calts:
                fam["padded_ALT"] += 1
            elif (b, e) == (cb, ce):
                fam["site_range, dna not a Rust ALT"] += 1
            else:
                fam["sub_range (normalized or original)"] += 1

    print("\n" + "=" * 74)
    print("STRUCTURAL: C++ keys Rust lacks, by family")
    print("=" * 74)
    for k, v in fam.most_common():
        print(f"  {v:5d}  {k}")
    print(f"\n  TOTAL C++-only keys : {cpp_only_total}")
    print(f"  TOTAL Rust-only keys: {rust_only_total}")

    # ---------- BEHAVIORAL ----------
    # The C++ instrumentation gates on site.pos.beg ONLY (targets.count(site.pos.beg)), and its
    # dumped_unif guard is keyed by beg too. So when several sites share a beg, the probes from
    # ALL of them are labelled with that beg while only the FIRST site's keys are dumped --
    # replaying those probes against the joined site compares against the wrong key set and
    # manufactures both false drops and false over-matches. Exclude ambiguous begs; report them.
    beg_counts = Counter(start for (start, _end) in rust_by_range)
    ambiguous = sorted({s for s in resolved if beg_counts[s] > 1})

    agree = miss = disagree = both_miss = 0
    examples = defaultdict(list)
    for site, ((cb, ce), (cref, calts, mono, rmap)) in resolved.items():
        if beg_counts[site] > 1:
            continue
        for (rb, re_, alt, mapping) in cpp_probes.get(site, ()):
            ridx = rmap.get((rb, re_, alt))
            if mapping == -1:
                if ridx is None:
                    both_miss += 1
                else:
                    disagree += 1
                    examples["RUST_MATCHES_CPP_DROPS"].append((site, rb, re_, alt, mapping, ridx))
            elif ridx is None:
                miss += 1
                examples["CPP_MATCHES_RUST_DROPS"].append((site, rb, re_, alt, mapping, None))
            elif ridx == mapping:
                agree += 1
            else:
                disagree += 1
                examples["IDX_DISAGREE"].append((site, rb, re_, alt, mapping, ridx))

    print("\n" + "=" * 74)
    print("BEHAVIORAL: replay C++'s probes against the CORRECTLY JOINED Rust site")
    print("=" * 74)
    print(f"  sites analysed          : {len(resolved) - len(ambiguous)}/{len(resolved)}")
    if ambiguous:
        print(f"  EXCLUDED (beg shared by >1 site; C++ dump cannot attribute probes): {ambiguous}")
    print(f"  agree (same idx)        : {agree}")
    print(f"  both miss (-1)          : {both_miss}")
    print(f"  C++ matches, Rust DROPS : {miss}   <-- the over-drop; target 0")
    print(f"  disagreements           : {disagree}   <-- target 0")

    for k, v in examples.items():
        print(f"\n  {k} ({len(v)}), first 10:")
        for (site, rb, re_, alt, m, ri) in sorted(set(v))[:10]:
            (cb, ce), (cref, calts, mono, _) = resolved[site]
            if (rb, re_) == (cb, ce):
                tag = " [= padded REF]" if alt == cref else (
                    f" [= padded ALT#{calts.index(alt)+1}]" if alt in calts else " [site range, unknown dna]")
            else:
                tag = " [sub-range]"
            print(f"    site {site} [{cb},{ce}) probe ([{rb},{re_}),{alt[:30]}) cpp={m} rust={ri}{tag}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
