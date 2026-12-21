#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Compare two Varoco stores of the same samples and region, value by value.

A Varoco store is a directory holding four Parquet files. Both stores are decoded and
checked, in order:

  1. sample_map.parquet          identical sample names in identical order
  2. unified_sites.parquet       identical sites (every column: alleles, AC/AN/AF, flags ...)
  3. genotypes_columnar.parquet  identical GT, DP/GQ and RNC for every site x sample
  4. format_fields.parquet       identical AD, PL and SB (skipped if either store lacks it)

Row groups follow each run's region boundaries, so two stores can differ byte-wise even when
their data are identical. Rows are therefore compared in order after decoding, not as bytes.
Steps 3 and 4 run only when both stores hold the same number of sites, and stop with an error
if the two stores list their sites in a different order.

With --regions, differing rows are also counted per genomic region (the paper used the
twelve chr21 regions in data/chr21.12-regions.txt).

Outputs, in OUTDIR:
  summary.tsv                       one "key<TAB>value" line per check (also printed to stdout)
  genotypes.differing_rows.tsv      the first --max-listed differing rows: ROW, START0, FIELDS
  format_fields.differing_rows.tsv  the same for AD/PL/SB

Requires Python >= 3.10, pyarrow and numpy. One sample block is decoded at a time: comparing
two 30,000-sample chr21 stores (5.19 million sites) took about 2 h 40 min and 12 GB of memory.

Example (the paper's partition-invariance comparison, 110 versus 55 regions):
  uv run --with pyarrow,numpy python compare_parquet.py --regions data/chr21.12-regions.txt \\
      s110 STORE_110 s55 STORE_55 compare/s110_vs_s55
"""
import argparse
import os
import resource
import sys
import time

__version__ = "1.0.0"

if sys.version_info < (3, 10):
    sys.exit("compare_parquet.py requires Python >= 3.10")

import numpy as np  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

DEFAULT_BATCH_ROWS = 1024
DEFAULT_MAX_LISTED = 1000
REQUIRED_FILES = ("sample_map.parquet", "unified_sites.parquet", "genotypes_columnar.parquet")


def load_regions(path):
    """Read CHR:START-END lines (1-based, inclusive). Return names and 0-based starts.

    A site is assigned to the last region whose start is at or before the site's start; sites
    before the first region are not assigned. Blank lines and lines starting with '#' are
    skipped. Only the start coordinate is used, and the contig is ignored, so the per-region
    counts are meaningful only for single-contig stores.
    """
    names, starts0 = [], []
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                begin = int(line.rsplit(":", 1)[1].split("-")[0])
            except (IndexError, ValueError):
                raise ValueError("%s line %d: expected CHR:START-END, got %r" % (path, number, line))
            names.append(line)
            starts0.append(begin - 1)
    if any(b < a for a, b in zip(starts0, starts0[1:])):
        raise ValueError("%s: regions must be sorted by start" % path)
    return names, starts0


def aligned_batches(path_a, path_b, columns, batch_rows=DEFAULT_BATCH_ROWS):
    """Yield (batch_a, batch_b) windows of equal row count from two files with different row groups."""
    def rows(path):
        buffered, count = [], 0
        for batch in pq.ParquetFile(path).iter_batches(batch_size=batch_rows, columns=columns):
            buffered.append(batch)
            count += batch.num_rows
            while count >= batch_rows:
                table = pa.Table.from_batches(buffered)
                yield table.slice(0, batch_rows).combine_chunks()
                rest = table.slice(batch_rows)
                buffered, count = rest.to_batches(), rest.num_rows
        if count:
            yield pa.Table.from_batches(buffered).combine_chunks()

    for window_a, window_b in zip(rows(path_a), rows(path_b), strict=True):
        if window_a.num_rows != window_b.num_rows:
            raise RuntimeError("row windows drifted out of step")
        yield window_a, window_b


def differing_rows(column_a, column_b):
    """Row indexes where two equal-length columns differ."""
    if column_a.equals(column_b):
        return np.array([], dtype=np.int64)
    if pa.types.is_fixed_size_list(column_a.type):
        width = column_a.type.list_size
        values_a = column_a.flatten().to_numpy().reshape(-1, width)
        values_b = column_b.flatten().to_numpy().reshape(-1, width)
        return np.nonzero((values_a != values_b).any(axis=1))[0]
    return np.array([i for i in range(len(column_a)) if not column_a.slice(i, 1).equals(column_b.slice(i, 1))],
                    dtype=np.int64)


def differing_cells(column_a, column_b, rows):
    """Number of differing sample cells in the given rows (fixed-size-list columns only)."""
    if not len(rows) or not pa.types.is_fixed_size_list(column_a.type):
        return None
    width = column_a.type.list_size
    values_a = column_a.flatten().to_numpy().reshape(-1, width)[rows]
    values_b = column_b.flatten().to_numpy().reshape(-1, width)[rows]
    return int((values_a != values_b).sum())


def log(message):
    maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_gb = maxrss / 2**30 if sys.platform == "darwin" else maxrss / 2**20  # bytes on macOS, KiB on Linux
    print("[%s] %s (arrow %.1f GB, peak RSS %.1f GB)" % (time.strftime("%H:%M:%S"), message,
          pa.total_allocated_bytes() / 2**30, rss_gb), file=sys.stderr, flush=True)


def compare_matrix(name, path_a, path_b, outdir, summary, row_count, starts, regions,
                   batch_rows=DEFAULT_BATCH_ROWS, max_listed=DEFAULT_MAX_LISTED):
    """Compare one site x sample matrix file; append results to summary. Return True if identical."""
    region_names, region_starts0 = regions
    schema_a, schema_b = pq.read_schema(path_a), pq.read_schema(path_b)
    if schema_a != schema_b:
        summary.append((name, "SCHEMA DIFFERS"))
        return False
    data_columns = [c for c in schema_a.names if c not in ("start", "end")]
    fields = sorted({c.rsplit("_block_", 1)[0] for c in data_columns})
    blocks = sorted({int(c.rsplit("_block_", 1)[1]) for c in data_columns})
    field_diff = {f: np.zeros(row_count, dtype=bool) for f in fields}
    cells_by_field = {f: 0 for f in fields}
    # One sample block (one column per field) per pass: a whole row group of the nested AD/PL/SB
    # columns decodes to tens of GB, which a single all-column pass cannot hold for two stores.
    for block in blocks:
        columns = ["%s_block_%d" % (f, block) for f in fields]
        row = 0
        for window_a, window_b in aligned_batches(path_a, path_b, ["start", "end"] + columns, batch_rows):
            if block == blocks[0] and not (window_a.column("start").equals(window_b.column("start"))
                                           and window_a.column("end").equals(window_b.column("end"))):
                raise RuntimeError("%s: site order differs near row %d; aligned comparison is invalid" % (name, row))
            for field, column in zip(fields, columns):
                column_a = window_a.column(column).combine_chunks()
                column_b = window_b.column(column).combine_chunks()
                rows = differing_rows(column_a, column_b)
                if len(rows):
                    field_diff[field][row + rows] = True
                    cells = differing_cells(column_a, column_b, rows)
                    if cells is not None:
                        cells_by_field[field] += cells
            row += window_a.num_rows
        if row != row_count:
            raise RuntimeError("%s: block %d covered %d rows, expected %d" % (name, block, row, row_count))
        log("%s block %d/%d done, rows differing so far: %s" % (
            name, block + 1, len(blocks), {f: int(field_diff[f].sum()) for f in fields}))

    any_diff = np.zeros(row_count, dtype=bool)
    for field in fields:
        any_diff |= field_diff[field]
    region_index = np.searchsorted(region_starts0, starts, side="right") - 1
    summary.append(("%s_rows_compared" % name, row_count))
    summary.append(("%s_rows_with_any_difference" % name, int(any_diff.sum())))
    for field in fields:
        summary.append(("%s_%s_rows_differ" % (name, field), int(field_diff[field].sum())))
        if pa.types.is_fixed_size_list(schema_a.field(field + "_block_0").type):
            summary.append(("%s_%s_cells_differ" % (name, field), cells_by_field[field]))
    for index, region in enumerate(region_names):
        summary.append(("%s_rows_differ.%s" % (name, region), int((any_diff & (region_index == index)).sum())))
    with open(os.path.join(outdir, "%s.differing_rows.tsv" % name), "w") as fh:
        fh.write("ROW\tSTART0\tFIELDS\n")
        for row in np.nonzero(any_diff)[0][:max_listed]:
            fh.write("%d\t%d\t%s\n" % (row, starts[row], ",".join(f for f in fields if field_diff[f][row])))
    return not any_diff.any()


def compare_stores(label_a, store_a, label_b, store_b, outdir, regions=([], []),
                   batch_rows=DEFAULT_BATCH_ROWS, max_listed=DEFAULT_MAX_LISTED):
    """Run all checks, write OUTDIR/summary.tsv. Return True if the stores hold identical data."""
    region_names, region_starts0 = regions
    os.makedirs(outdir, exist_ok=True)
    summary = [("store_%s" % label_a, store_a), ("store_%s" % label_b, store_b)]
    identical = True

    samples_a = pq.read_table(os.path.join(store_a, "sample_map.parquet"))
    samples_b = pq.read_table(os.path.join(store_b, "sample_map.parquet"))
    summary.append(("samples_%s" % label_a, samples_a.num_rows))
    summary.append(("samples_%s" % label_b, samples_b.num_rows))
    sample_map_identical = samples_a.equals(samples_b)
    summary.append(("sample_map_identical", sample_map_identical))
    identical &= sample_map_identical

    sites_a = pq.read_table(os.path.join(store_a, "unified_sites.parquet")).combine_chunks()
    sites_b = pq.read_table(os.path.join(store_b, "unified_sites.parquet")).combine_chunks()
    summary.append(("sites_%s" % label_a, sites_a.num_rows))
    summary.append(("sites_%s" % label_b, sites_b.num_rows))
    sites_identical = sites_a.schema == sites_b.schema and sites_a.equals(sites_b)
    summary.append(("unified_sites_identical", sites_identical))
    identical &= sites_identical
    if not sites_identical and sites_a.num_rows == sites_b.num_rows and sites_a.schema == sites_b.schema:
        for column in sites_a.schema.names:
            summary.append(("unified_sites_%s_rows_differ" % column,
                            len(differing_rows(sites_a.column(column).combine_chunks(),
                                               sites_b.column(column).combine_chunks()))))
    region_index = np.searchsorted(region_starts0, sites_a.column("start").to_numpy(), side="right") - 1
    for index, region in enumerate(region_names):
        summary.append(("sites_%s.%s" % (label_a, region), int((region_index == index).sum())))

    log("samples and sites compared")
    if sites_a.num_rows == sites_b.num_rows:
        starts = sites_a.column("start").to_numpy()
        identical &= compare_matrix("genotypes", os.path.join(store_a, "genotypes_columnar.parquet"),
                                    os.path.join(store_b, "genotypes_columnar.parquet"), outdir, summary,
                                    sites_a.num_rows, starts, regions, batch_rows, max_listed)
        format_a, format_b = (os.path.join(s, "format_fields.parquet") for s in (store_a, store_b))
        if os.path.exists(format_a) and os.path.exists(format_b):
            identical &= compare_matrix("format_fields", format_a, format_b, outdir, summary,
                                        sites_a.num_rows, starts, regions, batch_rows, max_listed)
        elif os.path.exists(format_a) or os.path.exists(format_b):
            log("format_fields.parquet is present in only one store; AD/PL/SB not compared")
            identical = False
    else:
        summary.append(("genotypes", "SKIPPED: site counts differ, rows cannot be aligned"))
        identical = False

    with open(os.path.join(outdir, "summary.tsv"), "w") as fh:
        for key, value in summary:
            fh.write("%s\t%s\n" % (key, value))
            print("%-52s %s" % (key, value), flush=True)
    log("RESULT: %s" % ("stores hold identical data" if identical else "stores DIFFER (see summary.tsv)"))
    return identical


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="compare_parquet.py",
        description="Decoded, value-by-value comparison of two Varoco stores "
                    "(sample_map, unified_sites, genotypes_columnar and format_fields Parquet files).",
        epilog="Exit status: 0 when the comparison completes (1 with --exit-code if the stores differ); "
               "2 on a usage or input error.")
    parser.add_argument("label_a", help="short name for store A, used in summary keys (e.g. s110)")
    parser.add_argument("store_a", help="directory of store A")
    parser.add_argument("label_b", help="short name for store B (e.g. s55)")
    parser.add_argument("store_b", help="directory of store B")
    parser.add_argument("outdir", help="output directory (created if missing)")
    parser.add_argument("--regions", metavar="FILE",
                        help="CHR:START-END lines (1-based); also count sites and differing rows per region")
    parser.add_argument("--batch-rows", type=int, default=DEFAULT_BATCH_ROWS, metavar="N",
                        help="rows decoded per step; changes memory use, not results (default %(default)s)")
    parser.add_argument("--max-listed", type=int, default=DEFAULT_MAX_LISTED, metavar="N",
                        help="differing rows written to *.differing_rows.tsv (default %(default)s)")
    parser.add_argument("--exit-code", action="store_true",
                        help="exit with status 1 if the stores differ")
    parser.add_argument("--version", action="version", version="%(prog)s " + __version__)
    args = parser.parse_args(argv)
    if args.batch_rows < 1:
        parser.error("--batch-rows must be at least 1")
    if args.max_listed < 0:
        parser.error("--max-listed must not be negative")
    for store in (args.store_a, args.store_b):
        missing = [f for f in REQUIRED_FILES if not os.path.isfile(os.path.join(store, f))]
        if missing:
            parser.error("%s is not a Varoco store: missing %s" % (store, ", ".join(missing)))
    if args.label_a == args.label_b:
        parser.error("the two labels must differ")
    return args


def main(argv=None):
    args = parse_args(argv)
    regions = ([], [])
    if args.regions:
        try:
            regions = load_regions(args.regions)
        except (OSError, ValueError) as error:
            print("compare_parquet.py: error: %s" % error, file=sys.stderr)
            return 2
    identical = compare_stores(args.label_a, args.store_a, args.label_b, args.store_b, args.outdir,
                               regions, args.batch_rows, args.max_listed)
    return 1 if args.exit_code and not identical else 0


if __name__ == "__main__":
    sys.exit(main())
