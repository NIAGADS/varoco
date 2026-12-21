# SPDX-License-Identifier: Apache-2.0
"""Tests for gt_concordance.varoco-glnexus.py on small synthetic bcftools query streams.

Run from the repository folder:  python3 -m unittest discover -s tests -v
"""
import os
import subprocess
import sys
import tempfile
import unittest

SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                      "gt_concordance.varoco-glnexus.py")
SAMPLES = ["S1", "S2", "S3"]


def line(pos, ref, alt, gts, flt="PASS"):
    return "\t".join([str(pos), ref, alt, flt] + gts) + "\n"


class GtConcordanceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, varoco_lines, glnexus_lines, samples=SAMPLES, region="test"):
        paths = {}
        for name, content in (("v.tsv", "".join(varoco_lines)), ("g.tsv", "".join(glnexus_lines)),
                              ("samples.txt", "".join(s + "\n" for s in samples))):
            paths[name] = os.path.join(self.dir, name)
            with open(paths[name], "w") as fh:
                fh.write(content)
        out = os.path.join(self.dir, "out")
        result = subprocess.run([sys.executable, SCRIPT, region, paths["v.tsv"], paths["g.tsv"],
                                 paths["samples.txt"], out], capture_output=True, text=True)
        summary = {}
        summary_path = os.path.join(out, region + ".gt_summary.tsv")
        if os.path.exists(summary_path):
            with open(summary_path) as fh:
                summary = dict(l.rstrip("\n").split("\t", 1) for l in fh)
        return result, summary, out

    def read(self, out, suffix, region="test"):
        with open(os.path.join(out, region + suffix)) as fh:
            return [l.rstrip("\n").split("\t") for l in fh][1:]

    def test_identical_records(self):
        rows = [line(100, "A", "G", ["0/0", "0/1", "./."]), line(200, "C", "T", ["1/1", "./0", "0/0"])]
        result, s, _ = self.run_script(rows, rows)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_matched"], "2")
        self.assertEqual(s["records_byte_identical_gt"], "2")
        self.assertEqual(s["genotypes_compared"], "6")
        self.assertEqual(s["genotypes_identical"], "6")
        self.assertEqual(s["genotype_concordance"], "1.000000000")
        self.assertEqual(s["nonref_union_genotypes"], "2")      # 0/1 and 1/1

    def test_phase_and_allele_order_are_ignored(self):
        result, s, _ = self.run_script([line(100, "A", "G", ["0|1", "1/.", "0/0"])],
                                       [line(100, "A", "G", ["1/0", "./1", "0/0"])])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_identical_after_canonical"], "1")
        self.assertEqual(s["genotypes_discordant"], "0")
        self.assertEqual(s["nonref_union_genotypes"], "2")

    def test_reordered_alts_are_remapped(self):
        result, s, _ = self.run_script([line(100, "A", "C,G", ["0/1", "0/2", "1/2"])],
                                       [line(100, "A", "G,C", ["0/2", "0/1", "1/2"])])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_matched_alt_reordered"], "1")
        self.assertEqual(s["genotypes_identical"], "3")
        self.assertEqual(s["records_identical_after_canonical"], "1")

    def test_discordant_genotypes(self):
        result, s, out = self.run_script([line(100, "A", "G", ["0/1", "1/1", "0/0"])],
                                         [line(100, "A", "G", ["0/0", "0/1", "0/0"], flt="LowQual")])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["genotypes_discordant"], "2")
        self.assertEqual(s["nonref_union_genotypes"], "2")
        self.assertEqual(s["nonref_union_discordant"], "2")
        self.assertEqual(s["nonref_discordance_rate"], "1.000e+00")
        self.assertEqual(s["records_filter_differs"], "1")
        self.assertEqual(s["samples_with_any_discordance"], "2")
        pairs = {(a, b): int(c) for a, b, c in self.read(out, ".gt_discordant_pairs.tsv")}
        self.assertEqual(pairs, {("HET", "HOMREF"): 1, ("HOMALT", "HET"): 1})
        self.assertEqual(self.read(out, ".gt_discordance_by_sample.tsv"), [["S1", "1"], ["S2", "1"]])
        record = self.read(out, ".gt_discordant_records.tsv")[0]
        self.assertEqual(record[:6], ["100", "A", "1", "PASS", "LowQual", "2"])

    def test_same_class_different_alleles(self):
        _, _, out = self.run_script([line(100, "A", "C,G", ["0/1", "0/0", "0/0"])],
                                    [line(100, "A", "C,G", ["0/2", "0/0", "0/0"])])
        pairs = self.read(out, ".gt_discordant_pairs.tsv")
        self.assertEqual(pairs, [["HET(diff alleles)", "HET(diff alleles)", "1"]])

    def test_onesided_records(self):
        result, s, out = self.run_script(
            [line(100, "A", "G", ["0/0"] * 3), line(150, "T", "C", ["0/1"] * 3), line(300, "G", "A", ["0/0"] * 3)],
            [line(100, "A", "G", ["0/0"] * 3), line(200, "C", "T", ["0/1"] * 3), line(300, "G", "T", ["0/0"] * 3)])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_matched"], "1")
        self.assertEqual(s["records_varoco_only"], "2")
        self.assertEqual(s["records_glnexus_only"], "2")
        callers = [(r[0], r[1]) for r in self.read(out, ".onesided_records.tsv")]
        self.assertEqual(sorted(callers), [("GLNEXUS_ONLY", "200"), ("GLNEXUS_ONLY", "300"),
                                           ("VAROCO_ONLY", "150"), ("VAROCO_ONLY", "300")])

    def test_phased_and_haploid_identical_records(self):
        # The fast path for byte-identical records counts non-reference genotypes correctly when
        # GTs are phased or not diploid: 0|0 and "0" and "." are reference or missing.
        rows = [line(100, "A", "G", ["0|0", "0|1", "1|1"]), line(200, "C", "T", ["0", ".", "1"])]
        result, s, _ = self.run_script(rows, rows)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["genotypes_identical"], "6")
        self.assertEqual(s["nonref_union_genotypes"], "3")
        self.assertIn("phased or non-diploid", result.stderr)

    def test_malformed_record_is_skipped(self):
        result, s, _ = self.run_script([line(100, "A", "G", ["0/0", "0/1"])],
                                       [line(100, "A", "G", ["0/0", "0/0", "0/0"])])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_malformed_skipped"], "1")
        self.assertIn("MALFORMED", result.stderr)

    def test_unsorted_input_is_rejected(self):
        rows = [line(200, "A", "G", ["0/0"] * 3), line(100, "A", "G", ["0/0"] * 3)]
        result, _, _ = self.run_script(rows, rows)
        self.assertEqual(result.returncode, 2)
        self.assertIn("one contig sorted by position", result.stderr)

    def test_blank_lines_in_samples_are_ignored(self):
        rows = [line(100, "A", "G", ["0/0", "0/1", "0/0"])]
        result, s, _ = self.run_script(rows, rows, samples=SAMPLES + [""])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["samples"], "3")

    def test_empty_streams(self):
        result, s, _ = self.run_script([], [])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["records_matched"], "0")
        self.assertEqual(s["genotype_concordance"], "NA")

    def test_help(self):
        result = subprocess.run([sys.executable, SCRIPT, "--help"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0)
        self.assertIn("%POS\\t%REF\\t%ALT\\t%FILTER[\\t%GT]\\n", result.stdout)


if __name__ == "__main__":
    unittest.main()
