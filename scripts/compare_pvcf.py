#!/usr/bin/env python3
"""Per-cell concordance between two joint-called pVCFs that share a region and a sample set.

Unlike compare_concordance.py (varoco parquet store vs GLnexus BCF), both inputs here are
plain VCFs, so the sample sets must be aligned by NAME: varoco names carry the input gVCF
filename (pre-c778304 file_stem naming) while GLnexus carries the bare cohort ID, and the two
files order samples differently. --sample-map supplies the bijection as two index vectors.

Sites are keyed (POS, REF, ALT). That is only 1:1 because both inputs were split with the same
`bcftools norm -m-`; the split also recodes each record's non-represented ALTs identically on
both sides, so a GT-vs-GT comparison stays meaningful even where the two unifiers grouped
alleles into sites differently.
"""
import argparse, json, sys
from collections import defaultdict
import numpy as np
from cyvcf2 import VCF

# BCF integer sentinels: 0x80000000 missing, 0x80000001 end-of-vector. cyvcf2 surfaces both.
INT_MISSING_MAX = -2147483645
VEC_FIELDS = {"AD": None, "SB": 4, "PL": None}   # None = width varies with n_alt
SCALAR_FIELDS = ("DP", "GQ")


def load_map(path):
    m = json.load(open(path))
    return np.asarray(m["r5_idx"], dtype=np.int64), np.asarray(m["va_idx"], dtype=np.int64), m["names"]


def key_of(v):
    return (v.POS, v.REF, v.ALT[0] if v.ALT else "")


def group_by_key(vcf, region):
    """Yield (key, [variant, ...]) in file order, grouping the duplicate keys norm can emit."""
    cur_key, bucket = None, []
    for v in vcf(region):
        k = key_of(v)
        if k != cur_key:
            if cur_key is not None:
                yield cur_key, bucket
            cur_key, bucket = k, [v]
        else:
            bucket.append(v)
    if cur_key is not None:
        yield cur_key, bucket


def fmt(v, tag, n):
    try:
        a = v.format(tag)
    except KeyError:
        return None
    if a is None:
        return None
    a = np.asarray(a)
    if a.ndim == 1:
        a = a.reshape(n, -1)
    return a


def cmp_int_block(a, b, ai, bi, counts, label):
    """Compare an (n_samples, width) int block on the mapped sample subset."""
    if a is None and b is None:
        return
    if a is None or b is None:
        counts[label]["SHAPE_SKIP"] += 1
        return
    a, b = a[ai], b[bi]
    if a.shape[1] != b.shape[1]:
        counts[label]["WIDTH_DIFFER"] += a.shape[0]
        return
    am, bm = a <= INT_MISSING_MAX, b <= INT_MISSING_MAX
    both = ~am & ~bm
    counts[label]["VALUE_DIFFER"] += int(np.count_nonzero(both & (a != b)))
    counts[label]["GLNEXUS_ONLY"] += int(np.count_nonzero(~am & bm))
    counts[label]["VAROCO_ONLY"] += int(np.count_nonzero(am & ~bm))
    counts[label]["CELLS"] += int(a.size)
    an = np.where(am, 0, a)
    bn = np.where(bm, 0, b)
    counts[label]["NORM_DIFFER"] += int(np.count_nonzero(an != bn))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--glnexus", required=True)
    p.add_argument("--varoco", required=True)
    p.add_argument("--sample-map", required=True)
    p.add_argument("--region", required=True)
    p.add_argument("--fields", default="GT,RNC")
    p.add_argument("--out", required=True)
    p.add_argument("--dump-mismatches")
    p.add_argument("--dump-limit", type=int, default=2000)
    args = p.parse_args()

    ai, bi, names = load_map(args.sample_map)
    fields = [f.strip().upper() for f in args.fields.split(",") if f.strip()]
    A, B = VCF(args.glnexus), VCF(args.varoco)
    na, nb = len(A.samples), len(B.samples)

    counts = defaultdict(lambda: defaultdict(int))
    sites = defaultdict(int)
    info = defaultdict(int)
    rnc_pairs = defaultdict(int)
    per_rnc = []
    per_site = []          # (n_gt_mismatch, POS, REF, ALT) for the worst sites
    dump, dumped = [], 0

    ga = group_by_key(A, args.region)
    gb = group_by_key(B, args.region)
    ka = next(ga, None)
    kb = next(gb, None)
    while ka is not None or kb is not None:
        if kb is None or (ka is not None and ka[0] < kb[0]):
            sites["GLNEXUS_ONLY"] += 1
            if any("MONOALLELIC" in (v.FILTER or "") for v in ka[1]):
                sites["GLNEXUS_ONLY_MONOALLELIC"] += 1
            ka = next(ga, None); continue
        if ka is None or kb[0] < ka[0]:
            sites["VAROCO_ONLY"] += 1
            kb = next(gb, None); continue

        key, va_list, vb_list = ka[0], ka[1], kb[1]
        sites["BOTH"] += 1
        if len(va_list) > 1 or len(vb_list) > 1:
            sites["DUP_KEY"] += 1
        va, vb = va_list[0], vb_list[0]

        if "GT" in fields:
            xa = va.genotype.array()[:, :2][ai]
            xb = vb.genotype.array()[:, :2][bi]
            # unphased: compare as unordered pairs
            xa = np.sort(xa, axis=1); xb = np.sort(xb, axis=1)
            bad = np.any(xa != xb, axis=1)
            n_bad = int(np.count_nonzero(bad))
            counts["GT"]["VALUE_DIFFER"] += n_bad
            counts["GT"]["CELLS"] += int(xa.shape[0])
            if n_bad:
                per_site.append((n_bad, key[0], key[1], key[2]))
            an_a = int(np.count_nonzero(xa >= 0)); an_b = int(np.count_nonzero(xb >= 0))
            ac_a = int(np.count_nonzero(xa == 1)); ac_b = int(np.count_nonzero(xb == 1))
            info["ISECT_SITES"] += 1
            if an_a != an_b:
                info["ISECT_AN_DIFFER"] += 1
                info["ISECT_AN_ABSDELTA_SUM"] += abs(an_a - an_b)
                info["ISECT_AN_ABSDELTA_MAX"] = max(info["ISECT_AN_ABSDELTA_MAX"], abs(an_a - an_b))
            if ac_a != ac_b:
                info["ISECT_AC_DIFFER"] += 1
                info["ISECT_AC_ABSDELTA_SUM"] += abs(ac_a - ac_b)
                info["ISECT_AC_ABSDELTA_MAX"] = max(info["ISECT_AC_ABSDELTA_MAX"], abs(ac_a - ac_b))
            if args.dump_mismatches and n_bad and dumped < args.dump_limit:
                for s in np.flatnonzero(bad)[: args.dump_limit - dumped]:
                    dump.append((key[0], key[1], key[2], names[s],
                                 f"{xa[s,0]}/{xa[s,1]}", f"{xb[s,0]}/{xb[s,1]}"))
                    dumped += 1

        if "RNC" in fields:
            ra, rb = fmt(va, "RNC", na), fmt(vb, "RNC", nb)
            if ra is not None and rb is not None:
                ra = np.char.replace(np.asarray(ra).astype("U8"), ",", "")[ai]
                rb = np.char.replace(np.asarray(rb).astype("U8"), ",", "")[bi]
                if ra.ndim > 1:
                    ra = ra.reshape(ra.shape[0], -1)[:, 0]
                if rb.ndim > 1:
                    rb = rb.reshape(rb.shape[0], -1)[:, 0]
                d = ra != rb
                counts["RNC"]["VALUE_DIFFER"] += int(np.count_nonzero(d))
                counts["RNC"]["CELLS"] += int(ra.shape[0])
                if d.any():
                    u, c = np.unique(np.char.add(np.char.add(ra[d], ">"), rb[d]), return_counts=True)
                    for k_, c_ in zip(u.tolist(), c.tolist()):
                        rnc_pairs[k_] += int(c_)
                    top = u[int(np.argmax(c))]
                    per_rnc.append((int(np.count_nonzero(d)), key[0], key[1], key[2], str(top)))

        for tag in SCALAR_FIELDS:
            if tag in fields:
                cmp_int_block(fmt(va, tag, na), fmt(vb, tag, nb), ai, bi, counts, tag)
        for tag in VEC_FIELDS:
            if tag in fields:
                cmp_int_block(fmt(va, tag, na), fmt(vb, tag, nb), ai, bi, counts, tag)

        for tag in ("AC", "AN"):
            try:
                x, y = va.INFO.get(tag), vb.INFO.get(tag)
            except KeyError:
                x = y = None
            if x is None or y is None:
                info[f"{tag}_ABSENT"] += 1
            else:
                x = x[0] if isinstance(x, tuple) else x
                y = y[0] if isinstance(y, tuple) else y
                if x != y:
                    info[f"{tag}_DIFFER"] += 1
                    info[f"{tag}_ABSDELTA_SUM"] += abs(int(x) - int(y))
                    info[f"{tag}_ABSDELTA_MAX"] = max(info[f"{tag}_ABSDELTA_MAX"], abs(int(x) - int(y)))
                info[f"{tag}_COMPARED"] += 1

        ka = next(ga, None); kb = next(gb, None)

    per_site.sort(reverse=True)
    per_rnc.sort(reverse=True)
    out = {"region": args.region, "n_samples": int(len(ai)),
           "sites": dict(sites), "fields": {k: dict(v) for k, v in counts.items()},
           "info": dict(info),
           "rnc_pairs": dict(sorted(rnc_pairs.items(), key=lambda kv: -kv[1])[:40]),
           "worst_sites": [{"n_gt_mismatch": n, "pos": p_, "ref": r, "alt": a}
                           for n, p_, r, a in per_site[:50]],
           "worst_rnc_sites": [{"n": n, "pos": p_, "ref": r, "alt": a, "top": t}
                               for n, p_, r, a, t in per_rnc[:50]]}
    json.dump(out, open(args.out, "w"), indent=1)
    if args.dump_mismatches and dump:
        with open(args.dump_mismatches, "w") as fh:
            fh.write("POS\tREF\tALT\tSAMPLE\tGLNEXUS\tVAROCO\n")
            for r in dump:
                fh.write("\t".join(map(str, r)) + "\n")
    print(json.dumps(out))


if __name__ == "__main__":
    sys.exit(main())
