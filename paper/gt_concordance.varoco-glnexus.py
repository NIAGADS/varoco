#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Per-sample genotype (GT) concordance between two joint-called VCFs over one region.

Written to compare Varoco with GLnexus on multiallelic (not yet split) VCF records, but any two
VCFs of the same samples can be compared; "VAROCO" labels the first input and "GLNEXUS" the
second.

Inputs are two text streams produced by

    bcftools query -f '%POS\\t%REF\\t%ALT\\t%FILTER[\\t%GT]\\n'

one per caller, plus the list of sample names. Both streams must hold one contig, sorted by
position, with the samples in the same order: produce the sample list with
`bcftools query -l VAROCO.vcf.gz` and reorder the second VCF with `bcftools query -S SAMPLES`.
run_gt_concordance.sh does all of this. Streams may be files or /dev/fd/N from process
substitution.

Matching, within each position:
  1. records with the same REF and the same ALT list are paired;
  2. remaining records with the same REF and the same set of ALT alleles in another order are
     paired, and the second caller's allele indices are remapped to the first caller's order;
  3. anything left is a one-sided record and is excluded from the genotype comparison.

Genotypes are compared allele by allele without regard to phase or allele order, so 0|1 equals
1/0 and 1/. equals ./1. A genotype is "non-reference" if any allele is neither 0 nor missing.

Outputs, in OUTDIR, each prefixed with REGION:
  .gt_summary.tsv                 counts and rates (also printed to stdout)
  .gt_discordant_records.tsv      matched records with at least one discordant genotype
  .onesided_records.tsv           records found in only one caller
  .gt_discordance_by_sample.tsv   samples with at least one discordant genotype
  .gt_discordant_pairs.tsv        genotype class pairs (first caller > second) of discordances

Requires Python >= 3.8 and no third-party packages.

Usage:
  gt_concordance.varoco-glnexus.py REGION VAROCO_TSV GLNEXUS_TSV SAMPLES OUTDIR
"""
import argparse
import collections
import os
import sys

__version__ = "1.0.0"

PROGRESS_EVERY = 20000
QUERY_FORMAT = r"%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n"


def read_samples(path):
    """Sample names, one per line; blank lines are ignored."""
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def records(path):
    """Yield (pos, ref, alts, filter, gt_bytes) with gt_bytes starting at the tab before sample 1.

    Raises ValueError if a line has fewer than five fields or positions decrease (input that is
    unsorted or spans more than one contig would otherwise be matched incorrectly).
    """
    last = -1
    with open(path, "rb") as fh:
        for number, line in enumerate(fh, 1):
            line = line.rstrip(b"\n")
            try:
                p1 = line.index(b"\t")
                p2 = line.index(b"\t", p1 + 1)
                p3 = line.index(b"\t", p2 + 1)
                p4 = line.index(b"\t", p3 + 1)
                pos = int(line[:p1])
            except ValueError:
                raise ValueError("%s line %d: expected POS, REF, ALT, FILTER and one GT per sample, "
                                 "tab-separated (bcftools query -f '%s')" % (path, number, QUERY_FORMAT))
            if pos < last:
                raise ValueError("%s line %d: position %d follows %d; input must be one contig sorted by "
                                 "position" % (path, number, pos, last))
            last = pos
            yield (pos, line[p1 + 1:p2], line[p2 + 1:p3], line[p3 + 1:p4], line[p4:])


def groups(it):
    """Group consecutive records by POS."""
    buf, cur = [], None
    for r in it:
        if r[0] != cur and buf:
            yield cur, buf
            buf = []
        cur = r[0]
        buf.append(r)
    if buf:
        yield cur, buf


def gclass(toks):
    """Genotype class of a sorted list of allele tokens."""
    if all(t == "." for t in toks):
        return "MISS"
    if "." in toks:
        return "HALF_REF" if all(t in (".", "0") for t in toks) else "HALF_ALT"
    if all(t == "0" for t in toks):
        return "HOMREF"
    if len(set(toks)) == 1:
        return "HOMALT"
    return "HET"


def nonref(toks):
    return any(t not in (".", "0") for t in toks)


class Concordance:
    """Running tallies for one region."""

    def __init__(self, samples, progress_every=PROGRESS_EVERY):
        self.samples = samples
        self.n = len(samples)
        self.progress_every = progress_every
        self.st = collections.Counter()
        self.pairs = collections.Counter()      # (first class, second class) for discordant genotypes
        self.per_sample = [0] * self.n
        self.disc_rows = []
        self.onesided = []

    def nonref_count_identical(self, gt):
        """Non-reference genotypes in a GT string that both callers wrote identically."""
        n = self.n
        if b"|" not in gt and gt.count(b"/") == n:
            # Every genotype is diploid and unphased: count the four non-"non-reference" forms.
            homref = gt.count(b"\t0/0")
            miss = gt.count(b"\t./.")
            halfref = gt.count(b"\t./0") + gt.count(b"\t0/.")
            return n - homref - miss - halfref
        self.st["records_identical_slow_nonref_count"] += 1
        return sum(1 for field in gt[1:].decode().split("\t")
                   if nonref(field.replace("|", "/").split("/")))

    def compare(self, v, g, remap=False):
        st = self.st
        n = self.n
        pos, ref, valt, vf, vgt = v
        _, _, galt, gf, ggt = g
        st["records_matched"] += 1
        if self.progress_every and st["records_matched"] % self.progress_every == 0:
            sys.stderr.write("progress records=%d pos=%d\n" % (st["records_matched"], pos))
            sys.stderr.flush()
        st["genotypes_compared"] += n
        if vf != gf:
            st["filter_differs"] += 1
        if not remap and vgt == ggt:
            st["genotypes_identical"] += n
            st["nonref_union"] += self.nonref_count_identical(vgt)
            st["records_all_identical"] += 1
            return
        va = vgt[1:].decode().split("\t")
        ga = ggt[1:].decode().split("\t")
        if len(va) != n or len(ga) != n:
            st["records_malformed_skipped"] += 1
            sys.stderr.write("MALFORMED pos=%d ref=%s n_alt=%d varoco_fields=%d glnexus_fields=%d "
                             "varoco_line_bytes=%d glnexus_line_bytes=%d\n"
                             % (pos, ref.decode()[:20], valt.count(b",") + 1, len(va), len(ga), len(vgt), len(ggt)))
            return
        valleles = [ref.decode()] + valt.decode().split(",")
        galleles = [ref.decode()] + galt.decode().split(",")
        nd = 0
        rec_pairs = collections.Counter()
        for i in range(n):
            vt = sorted(va[i].replace("|", "/").split("/"))
            gt_ = ga[i].replace("|", "/").split("/")
            if remap:
                gt_ = [t if t == "." else str(valleles.index(galleles[int(t)])) for t in gt_]
            gt_ = sorted(gt_)
            vnr, gnr = nonref(vt), nonref(gt_)
            if vnr or gnr:
                st["nonref_union"] += 1
            if vt == gt_:
                st["genotypes_identical"] += 1
                continue
            nd += 1
            self.per_sample[i] += 1
            cv, cg = gclass(vt), gclass(gt_)
            key = (cv, cg) if cv != cg else (cv + "(diff alleles)", cg + "(diff alleles)")
            self.pairs[key] += 1
            rec_pairs[key] += 1
            if vnr or gnr:
                st["nonref_union_discordant"] += 1
        if nd == 0:
            st["records_identical_after_canonical"] += 1
        else:
            st["records_with_discordant_gt"] += 1
            st["genotypes_discordant"] += nd
            top = "; ".join("%s>%s:%d" % (a, b, c) for (a, b), c in rec_pairs.most_common(3))
            self.disc_rows.append((pos, ref.decode()[:30], len(valleles) - 1, vf.decode(), gf.decode(), nd, top))

    def run(self, vpath, gpath):
        """Merge-join the two streams by position and compare every matched record."""
        onesided = self.onesided
        vit = groups(records(vpath))
        git = groups(records(gpath))
        vg, gg = next(vit, None), next(git, None)
        while vg or gg:
            if gg is None or (vg and vg[0] < gg[0]):
                for r in vg[1]:
                    onesided.append(("VAROCO_ONLY",) + r[:4])
                vg = next(vit, None)
                continue
            if vg is None or gg[0] < vg[0]:
                for r in gg[1]:
                    onesided.append(("GLNEXUS_ONLY",) + r[:4])
                gg = next(git, None)
                continue
            vr, gr = list(vg[1]), list(gg[1])
            for v in list(vr):                           # exact REF + ALT list
                for g in gr:
                    if v[1] == g[1] and v[2] == g[2]:
                        self.compare(v, g)
                        vr.remove(v)
                        gr.remove(g)
                        break
            for v in list(vr):                           # same REF, same ALT set, different order
                for g in gr:
                    if v[1] == g[1] and set(v[2].split(b",")) == set(g[2].split(b",")):
                        self.st["records_matched_alt_reordered"] += 1
                        self.compare(v, g, remap=True)
                        vr.remove(v)
                        gr.remove(g)
                        break
            for v in vr:
                onesided.append(("VAROCO_ONLY",) + v[:4])
            for g in gr:
                onesided.append(("GLNEXUS_ONLY",) + g[:4])
            vg, gg = next(vit, None), next(git, None)

    def summary_rows(self, region):
        st = self.st
        gc = st["genotypes_compared"]
        return [
            ("region", region),
            ("samples", self.n),
            ("records_matched", st["records_matched"]),
            ("records_matched_alt_reordered", st["records_matched_alt_reordered"]),
            ("records_varoco_only", sum(1 for r in self.onesided if r[0] == "VAROCO_ONLY")),
            ("records_glnexus_only", sum(1 for r in self.onesided if r[0] == "GLNEXUS_ONLY")),
            ("records_filter_differs", st["filter_differs"]),
            ("records_byte_identical_gt", st["records_all_identical"]),
            ("records_identical_after_canonical", st["records_identical_after_canonical"]),
            ("records_with_discordant_gt", st["records_with_discordant_gt"]),
            ("records_malformed_skipped", st["records_malformed_skipped"]),
            ("genotypes_compared", gc),
            ("genotypes_identical", st["genotypes_identical"]),
            ("genotypes_discordant", st["genotypes_discordant"]),
            ("genotype_concordance", "%.9f" % (st["genotypes_identical"] / gc) if gc else "NA"),
            ("nonref_union_genotypes", st["nonref_union"]),
            ("nonref_union_discordant", st["nonref_union_discordant"]),
            ("nonref_discordance_rate",
             "%.3e" % (st["nonref_union_discordant"] / st["nonref_union"]) if st["nonref_union"] else "NA"),
            ("samples_with_any_discordance", sum(1 for n in self.per_sample if n)),
            ("max_discordant_gt_one_sample", max(self.per_sample) if self.per_sample else 0),
        ]

    def write(self, region, outdir):
        os.makedirs(outdir, exist_ok=True)
        base = os.path.join(outdir, region)
        with open(base + ".gt_discordant_records.tsv", "w") as fh:
            fh.write("POS\tREF\tN_ALT\tVAROCO_FILTER\tGLNEXUS_FILTER\tN_DISCORDANT_GT\tTOP_PAIRS(V>G)\n")
            for r in self.disc_rows:
                fh.write("\t".join(map(str, r)) + "\n")
        with open(base + ".onesided_records.tsv", "w") as fh:
            fh.write("CALLER\tPOS\tREF\tALT\tFILTER\n")
            for c, pos, ref, alt, flt in self.onesided:
                fh.write("%s\t%d\t%s\t%s\t%s\n" % (c, pos, ref.decode(), alt.decode(), flt.decode()))
        with open(base + ".gt_discordance_by_sample.tsv", "w") as fh:
            fh.write("SAMPLE\tN_DISCORDANT_GT\n")
            for s, n in zip(self.samples, self.per_sample):
                if n:
                    fh.write("%s\t%d\n" % (s, n))
        with open(base + ".gt_discordant_pairs.tsv", "w") as fh:
            fh.write("VAROCO_CLASS\tGLNEXUS_CLASS\tCOUNT\n")
            for (a, b), c in self.pairs.most_common():
                fh.write("%s\t%s\t%d\n" % (a, b, c))
        with open(base + ".gt_summary.tsv", "w") as fh:
            for k, v in self.summary_rows(region):
                fh.write("%s\t%s\n" % (k, v))
                print("%-36s %s" % (k, v))


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="gt_concordance.varoco-glnexus.py",
        description="Per-sample GT concordance between two joint-called VCFs (Varoco and GLnexus in the "
                    "paper) over one region, from bcftools query streams. See run_gt_concordance.sh for "
                    "a wrapper that starts from the two VCFs.",
        epilog="Each stream must be: bcftools query -f '%s' (one contig, sorted by position, "
               "samples in SAMPLES order)." % QUERY_FORMAT)
    parser.add_argument("region", help="label for this region; prefixes every output file name")
    parser.add_argument("varoco_tsv", help="bcftools query stream of the first VCF (Varoco)")
    parser.add_argument("glnexus_tsv", help="bcftools query stream of the second VCF (GLnexus), "
                                            "with samples reordered to SAMPLES")
    parser.add_argument("samples", help="sample names in stream order, one per line (bcftools query -l)")
    parser.add_argument("outdir", help="output directory (created if missing)")
    parser.add_argument("--progress-every", type=int, default=PROGRESS_EVERY, metavar="N",
                        help="report progress on stderr every N matched records; 0 disables "
                             "(default %(default)s)")
    parser.add_argument("--version", action="version", version="%(prog)s " + __version__)
    args = parser.parse_args(argv)
    if os.sep in args.region:
        parser.error("REGION is used in file names and must not contain '%s'" % os.sep)
    return args


def main(argv=None):
    args = parse_args(argv)
    try:
        samples = read_samples(args.samples)
        if not samples:
            raise ValueError("%s lists no samples" % args.samples)
        tally = Concordance(samples, args.progress_every)
        tally.run(args.varoco_tsv, args.glnexus_tsv)
    except (OSError, ValueError) as error:
        print("gt_concordance: error: %s" % error, file=sys.stderr)
        return 2
    slow = tally.st["records_identical_slow_nonref_count"]
    if slow:
        sys.stderr.write("note: %d identical records held phased or non-diploid GTs; their non-reference "
                         "genotypes were counted allele by allele\n" % slow)
    tally.write(args.region, args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
