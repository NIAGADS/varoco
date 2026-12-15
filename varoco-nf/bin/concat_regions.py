#!/usr/bin/env python3
"""Concatenate per-region ownership-filtered outputs into one chromosome-wide pair.

Usage: concat_regions.py <filtered_dir> <dest_dir>
Reads <filtered_dir>/win_*/ in sorted (zero-padded genomic-start) order and writes
<dest_dir>/{genotypes_columnar,unified_sites}.parquet.

genotypes_columnar is the per-sample matrix; concatenating every region in RAM (the old
pl.concat) reassembles the whole chromosome and OOMs at 80k samples. Instead it is streamed
batch-by-batch through a single writer (bounded peak memory). unified_sites is site-level only
(small) so it is concatenated eagerly.
"""
import sys, os, glob
import polars as pl
import pyarrow.parquet as pq

# A per-sample-matrix row costs num_samples * fields bytes, so a FIXED 8192-row batch OOMs at 80k
# (same trap ownership_filter hit). Size the streamed batch to a decompressed-byte budget measured
# from a small probe of the first non-empty part (per-row width scales with sample count).
BUDGET_BYTES = 1_500_000_000


def _batch_rows(paths):
    """Streamed batch rows sized to BUDGET_BYTES from the first non-empty parquet; 8192 if all empty."""
    for path in paths:
        pf = pq.ParquetFile(path)
        for probe in pf.iter_batches(batch_size=64):
            if probe.num_rows:
                per_row = max(1, probe.nbytes // probe.num_rows)
                return max(64, min(8192, BUDGET_BYTES // per_row))
    return 8192


def main(argv):
    if len(argv) != 3:
        sys.stderr.write("usage: concat_regions.py <filtered_dir> <dest_dir>\n")
        return 2
    filtered_dir, dest_dir = argv[1], argv[2]
    parts = sorted(glob.glob(os.path.join(filtered_dir, "win_*", "")))  # zero-padded => genomic order
    if not parts:
        sys.stderr.write(f"no win_* regions found under {filtered_dir}\n")
        return 1

    os.makedirs(dest_dir, exist_ok=True)

    us = pl.concat([pl.read_parquet(os.path.join(p, "unified_sites.parquet")) for p in parts])
    us.write_parquet(os.path.join(dest_dir, "unified_sites.parquet"))

    geno_paths = [os.path.join(p, "genotypes_columnar.parquet") for p in parts]
    geno_batch = _batch_rows(geno_paths)
    writer = None
    geno_rows = 0
    try:
        for gp in geno_paths:
            pf = pq.ParquetFile(gp)
            if writer is None:
                writer = pq.ParquetWriter(os.path.join(dest_dir, "genotypes_columnar.parquet"), pf.schema_arrow)
            for batch in pf.iter_batches(batch_size=geno_batch):
                if batch.num_rows:
                    writer.write_batch(batch)
                    geno_rows += batch.num_rows
    finally:
        if writer is not None:
            writer.close()

    if geno_rows != us.height:
        sys.stderr.write(f"row mismatch after concat: sites={us.height} geno={geno_rows}\n")
        return 1

    # Concatenate the liftover sidecar (format_fields.parquet) in the identical window order if the
    # ownership filter carried one into every window (all-or-none — a partial set would misalign the
    # sidecar's row groups against the concatenated genotype store). Streamed like the geno matrix.
    sidecar_parts = [os.path.join(p, "format_fields.parquet") for p in parts]
    present = [q for q in sidecar_parts if os.path.exists(q)]
    if present:
        if len(present) != len(sidecar_parts):
            sys.stderr.write(f"partial sidecar set: {len(present)}/{len(sidecar_parts)} windows have format_fields.parquet\n")
            return 1
        sc_batch = _batch_rows(sidecar_parts)
        sc_writer = None
        sc_rows = 0
        try:
            for q in sidecar_parts:
                pf = pq.ParquetFile(q)
                if sc_writer is None:
                    sc_writer = pq.ParquetWriter(os.path.join(dest_dir, "format_fields.parquet"), pf.schema_arrow)
                for batch in pf.iter_batches(batch_size=sc_batch):
                    if batch.num_rows:
                        sc_writer.write_batch(batch)
                        sc_rows += batch.num_rows
        finally:
            if sc_writer is not None:
                sc_writer.close()
        if sc_rows != us.height:
            sys.stderr.write(f"sidecar row mismatch after concat: sites={us.height} sidecar={sc_rows}\n")
            return 1

    sys.stdout.write(f"collected sites={us.height} from {len(parts)} regions\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
