#!/usr/bin/env python3
import subprocess, sys, tempfile, os
import polars as pl
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
CONCAT = os.path.join(HERE, "..", "bin", "concat_regions.py")


def _region(filtered_dir, key, starts, with_sidecar=False):
    wd = os.path.join(filtered_dir, f"win_{key}")
    os.makedirs(wd, exist_ok=True)
    pl.DataFrame({"start": starts, "end": [s + 1 for s in starts]},
                 schema_overrides={"start": pl.UInt64, "end": pl.UInt64}
                 ).write_parquet(os.path.join(wd, "unified_sites.parquet"))
    pl.DataFrame({"start": starts, "end": [s + 1 for s in starts],
                  "gt_block_0": [[s, s + 1] for s in starts]},
                 schema_overrides={"start": pl.UInt64, "end": pl.UInt64,
                                   "gt_block_0": pl.List(pl.UInt32)}
                 ).write_parquet(os.path.join(wd, "genotypes_columnar.parquet"), row_group_size=1)
    if with_sidecar:
        # format_fields.parquet (--liftover-fields): row-aligned with the window's geno; AD encodes
        # `start` so a scrambled concat is detectable. row_group_size=1 exercises the stream path.
        pl.DataFrame({"start": starts, "end": [s + 1 for s in starts],
                      "ad": [[s] for s in starts], "pl": [[s, s] for s in starts],
                      "sb": [[s] for s in starts]},
                     schema_overrides={"start": pl.UInt64, "end": pl.UInt64,
                                       "ad": pl.List(pl.Int32), "pl": pl.List(pl.Int32),
                                       "sb": pl.List(pl.Int32)}
                     ).write_parquet(os.path.join(wd, "format_fields.parquet"), row_group_size=1)


def test_concat_streams_in_genomic_order():
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    dest = os.path.join(work, "final")
    # create win_* dirs OUT of order; the zero-padded key must drive genomic-order concat
    _region(filtered, "000000000200", [200, 201])
    _region(filtered, "000000000000", [0, 1])
    _region(filtered, "000000000100", [100, 101])
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    fg = pl.read_parquet(os.path.join(dest, "genotypes_columnar.parquet"))
    fs = pl.read_parquet(os.path.join(dest, "unified_sites.parquet"))
    assert fg["start"].to_list() == [0, 1, 100, 101, 200, 201]
    assert fs["start"].to_list() == [0, 1, 100, 101, 200, 201]
    assert fg["gt_block_0"].to_list() == [[0, 1], [1, 2], [100, 101], [101, 102], [200, 201], [201, 202]]
    assert fg.height == 6 and fs.height == 6


def test_empty_region_is_skipped_not_fatal():
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    dest = os.path.join(work, "final")
    _region(filtered, "000000000000", [0, 1])
    # a 0-row region (an owns-nothing window upstream) must not break the concat
    empty = os.path.join(filtered, "win_000000000050")
    os.makedirs(empty, exist_ok=True)
    pl.DataFrame({"start": [], "end": []}, schema={"start": pl.UInt64, "end": pl.UInt64}
                 ).write_parquet(os.path.join(empty, "unified_sites.parquet"))
    pl.DataFrame({"start": [], "end": [], "gt_block_0": []},
                 schema={"start": pl.UInt64, "end": pl.UInt64, "gt_block_0": pl.List(pl.UInt32)}
                 ).write_parquet(os.path.join(empty, "genotypes_columnar.parquet"))
    _region(filtered, "000000000100", [100])
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    fg = pl.read_parquet(os.path.join(dest, "genotypes_columnar.parquet"))
    assert fg["start"].to_list() == [0, 1, 100]


def test_no_regions_errors():
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    os.makedirs(filtered, exist_ok=True)
    dest = os.path.join(work, "final")
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode != 0


def test_sidecar_concat_in_genomic_order():
    # When every window carried a sidecar (all --liftover-fields), concat stitches them in the same
    # zero-padded genomic order as the genotype matrix, row-aligned.
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    dest = os.path.join(work, "final")
    _region(filtered, "000000000200", [200, 201], with_sidecar=True)
    _region(filtered, "000000000000", [0, 1], with_sidecar=True)
    _region(filtered, "000000000100", [100, 101], with_sidecar=True)
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    sc = pl.read_parquet(os.path.join(dest, "format_fields.parquet"))
    assert sc["start"].to_list() == [0, 1, 100, 101, 200, 201]
    assert sc["ad"].to_list() == [[0], [1], [100], [101], [200], [201]]
    assert sc.height == 6


def test_sidecar_absent_is_noop():
    # No sidecars (a run without --liftover-fields): concat emits none, no error.
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    dest = os.path.join(work, "final")
    _region(filtered, "000000000000", [0, 1])
    _region(filtered, "000000000100", [100])
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert not os.path.exists(os.path.join(dest, "format_fields.parquet"))


def test_partial_sidecar_set_errors():
    # A partial sidecar set (some windows have one, some don't) would misalign the concatenated
    # sidecar against the genotype store — reject it rather than emit a corrupt file.
    work = tempfile.mkdtemp()
    filtered = os.path.join(work, "filtered")
    dest = os.path.join(work, "final")
    _region(filtered, "000000000000", [0, 1], with_sidecar=True)
    _region(filtered, "000000000100", [100, 101])  # no sidecar
    out = subprocess.run([sys.executable, CONCAT, filtered, dest], capture_output=True, text=True)
    assert out.returncode != 0
    assert "partial" in out.stderr.lower()


if __name__ == "__main__":
    test_concat_streams_in_genomic_order(); print("test_concat_streams_in_genomic_order: PASS")
    test_empty_region_is_skipped_not_fatal(); print("test_empty_region_is_skipped_not_fatal: PASS")
    test_no_regions_errors(); print("test_no_regions_errors: PASS")
    test_sidecar_concat_in_genomic_order(); print("test_sidecar_concat_in_genomic_order: PASS")
    test_sidecar_absent_is_noop(); print("test_sidecar_absent_is_noop: PASS")
    test_partial_sidecar_set_errors(); print("test_partial_sidecar_set_errors: PASS")
    print("ALL PASS")
