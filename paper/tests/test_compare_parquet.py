# SPDX-License-Identifier: Apache-2.0
"""Tests for compare_parquet.py on small synthetic Varoco stores.

Needs pyarrow and numpy. Run from the repository folder:
  uv run --with pyarrow,numpy python -m unittest discover -s tests -v
"""
import os
import subprocess
import sys
import tempfile
import unittest

try:
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
except ImportError:  # pragma: no cover
    pa = None

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(HERE, "compare_parquet.py")
BLOCK = 3            # samples per block (Varoco uses 1000)
N_SAMPLES = 6        # two blocks
N_SITES = 40


def make_store(path, row_group_size, gt_edit=None, ad_edit=None, n_sites=N_SITES):
    """Write a four-file store shaped like Varoco's; optionally change one GT or AD value."""
    os.makedirs(path, exist_ok=True)
    rng = np.random.default_rng(7)
    starts = np.arange(n_sites, dtype=np.uint64) * 100_000 + 5_000_000   # chr21:5,000,001-...
    ends = starts + 1
    pq.write_table(pa.table({"sample_idx": pa.array(range(N_SAMPLES), pa.uint32()),
                             "sample_name": ["S%d" % i for i in range(N_SAMPLES)]}),
                   os.path.join(path, "sample_map.parquet"))
    pq.write_table(pa.table({"chrom_id": pa.array([21] * n_sites, pa.uint32()),
                             "start": pa.array(starts), "end": pa.array(ends),
                             "ref_allele": pa.array([b"A"] * n_sites, pa.binary()),
                             "alt_alleles": pa.array([[b"G"]] * n_sites, pa.list_(pa.binary())),
                             "an": pa.array([2 * N_SAMPLES] * n_sites, pa.uint32())}),
                   os.path.join(path, "unified_sites.parquet"), row_group_size=row_group_size)
    gt = rng.integers(0, 3, size=(n_sites, N_SAMPLES)).astype(np.uint16)
    dp_gq = rng.integers(0, 99, size=(n_sites, N_SAMPLES)).astype(np.uint16)
    rnc = np.zeros((n_sites, N_SAMPLES), dtype=np.uint16)
    ad = rng.integers(0, 30, size=(n_sites, N_SAMPLES, 2)).astype(np.int32)
    pl, sb = ad * 10, ad // 2
    ad = ad.copy()
    if gt_edit:
        row, sample = gt_edit
        gt[row, sample] += 1
    if ad_edit:
        row, sample = ad_edit
        ad[row, sample, 1] += 1

    def fixed(matrix, block):
        values = pa.array(matrix[:, block * BLOCK:(block + 1) * BLOCK].ravel(), pa.uint16())
        return pa.FixedSizeListArray.from_arrays(values, BLOCK)

    def nested(cube, block):
        part = cube[:, block * BLOCK:(block + 1) * BLOCK]
        return pa.array([[list(map(int, cell)) for cell in row] for row in part],
                        pa.list_(pa.list_(pa.int32())))

    genotypes = {"start": pa.array(starts), "end": pa.array(ends)}
    formats = {"start": pa.array(starts), "end": pa.array(ends)}
    for block in range(N_SAMPLES // BLOCK):
        genotypes["gt_block_%d" % block] = fixed(gt, block)
        genotypes["dp_gq_block_%d" % block] = fixed(dp_gq, block)
        genotypes["rnc_block_%d" % block] = fixed(rnc, block)
        formats["ad_block_%d" % block] = nested(ad, block)
        formats["pl_block_%d" % block] = nested(pl, block)
        formats["sb_block_%d" % block] = nested(sb, block)
    pq.write_table(pa.table(genotypes), os.path.join(path, "genotypes_columnar.parquet"),
                   row_group_size=row_group_size)
    pq.write_table(pa.table(formats), os.path.join(path, "format_fields.parquet"),
                   row_group_size=row_group_size)


@unittest.skipIf(pa is None, "pyarrow and numpy are required")
class CompareParquetTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name
        self.regions = os.path.join(self.dir, "regions.txt")
        with open(self.regions, "w") as fh:
            fh.write("# two regions\nchr21:1-6000000\nchr21:6000001-46709983\n")

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, store_a, store_b, *extra):
        out = os.path.join(self.dir, "out")
        result = subprocess.run([sys.executable, SCRIPT, *extra, "a", store_a, "b", store_b, out],
                                capture_output=True, text=True)
        summary = {}
        if os.path.exists(os.path.join(out, "summary.tsv")):
            with open(os.path.join(out, "summary.tsv")) as fh:
                summary = dict(l.rstrip("\n").split("\t", 1) for l in fh)
        return result, summary, out

    def test_identical_data_with_different_row_groups(self):
        a, b = os.path.join(self.dir, "a"), os.path.join(self.dir, "b")
        make_store(a, row_group_size=7)
        make_store(b, row_group_size=11)
        result, s, _ = self.run_script(a, b, "--regions", self.regions, "--batch-rows", "4", "--exit-code")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["sample_map_identical"], "True")
        self.assertEqual(s["unified_sites_identical"], "True")
        self.assertEqual(s["genotypes_rows_compared"], str(N_SITES))
        self.assertEqual(s["genotypes_rows_with_any_difference"], "0")
        self.assertEqual(s["format_fields_rows_with_any_difference"], "0")
        self.assertEqual(s["sites_a.chr21:1-6000000"], "10")
        self.assertEqual(s["sites_a.chr21:6000001-46709983"], "30")
        self.assertIn("identical data", result.stderr)

    def test_differences_are_counted_and_listed(self):
        a, b = os.path.join(self.dir, "a"), os.path.join(self.dir, "b")
        make_store(a, row_group_size=7)
        make_store(b, row_group_size=11, gt_edit=(25, 4), ad_edit=(3, 1))
        result, s, out = self.run_script(a, b, "--regions", self.regions, "--batch-rows", "4")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(s["genotypes_rows_with_any_difference"], "1")
        self.assertEqual(s["genotypes_gt_rows_differ"], "1")
        self.assertEqual(s["genotypes_gt_cells_differ"], "1")
        self.assertEqual(s["genotypes_dp_gq_rows_differ"], "0")
        self.assertEqual(s["format_fields_ad_rows_differ"], "1")
        self.assertEqual(s["format_fields_pl_rows_differ"], "0")
        self.assertEqual(s["genotypes_rows_differ.chr21:6000001-46709983"], "1")
        self.assertEqual(s["format_fields_rows_differ.chr21:1-6000000"], "1")
        with open(os.path.join(out, "genotypes.differing_rows.tsv")) as fh:
            self.assertEqual(fh.read(), "ROW\tSTART0\tFIELDS\n25\t7500000\tgt\n")
        with open(os.path.join(out, "format_fields.differing_rows.tsv")) as fh:
            self.assertEqual(fh.read(), "ROW\tSTART0\tFIELDS\n3\t5300000\tad\n")
        result, _, _ = self.run_script(a, b, "--exit-code")
        self.assertEqual(result.returncode, 1)

    def test_batch_size_does_not_change_results(self):
        a, b = os.path.join(self.dir, "a"), os.path.join(self.dir, "b")
        make_store(a, row_group_size=5)
        make_store(b, row_group_size=13, gt_edit=(39, 0))
        summaries = []
        for batch in ("1", "3", "1024"):
            result, s, _ = self.run_script(a, b, "--batch-rows", batch)
            self.assertEqual(result.returncode, 0, result.stderr)
            summaries.append(s)
        self.assertEqual(summaries[0], summaries[1])
        self.assertEqual(summaries[0], summaries[2])
        self.assertEqual(summaries[0]["genotypes_gt_cells_differ"], "1")

    def test_different_site_counts_skip_matrices(self):
        a, b = os.path.join(self.dir, "a"), os.path.join(self.dir, "b")
        make_store(a, row_group_size=7)
        make_store(b, row_group_size=7, n_sites=N_SITES - 1)
        result, s, _ = self.run_script(a, b, "--exit-code")
        self.assertEqual(result.returncode, 1)
        self.assertEqual(s["unified_sites_identical"], "False")
        self.assertTrue(s["genotypes"].startswith("SKIPPED"))

    def test_not_a_store(self):
        a = os.path.join(self.dir, "a")
        make_store(a, row_group_size=7)
        result, _, _ = self.run_script(a, self.dir)
        self.assertEqual(result.returncode, 2)
        self.assertIn("is not a Varoco store", result.stderr)

    def test_bad_regions_file(self):
        a = os.path.join(self.dir, "a")
        make_store(a, row_group_size=7)
        with open(self.regions, "w") as fh:
            fh.write("chr21:6000001-46709983\nchr21:1-6000000\n")
        result, _, _ = self.run_script(a, a, "--regions", self.regions)
        self.assertEqual(result.returncode, 2)
        self.assertIn("sorted by start", result.stderr)


if __name__ == "__main__":
    unittest.main()
