#!/usr/bin/env python3
"""Split a single-interval BED into up to N contiguous half-open sub-intervals.

Usage: split_region.py <bed_file> <n> <outdir>
Writes outdir/region_NNNN.bed (one line each) and prints idx\tchrom\tstart\tend\tpath.
"""
import sys, os


def main(argv):
    if len(argv) != 4:
        sys.stderr.write("usage: split_region.py <bed_file> <n> <outdir>\n")
        return 2
    bed_path, n_str, outdir = argv[1], argv[2], argv[3]
    try:
        n = int(n_str)
    except ValueError:
        sys.stderr.write(f"n must be an integer, got {n_str!r}\n")
        return 2
    if n < 1:
        sys.stderr.write("n must be >= 1\n")
        return 2

    with open(bed_path) as fh:
        line = fh.readline().split()
    if len(line) < 3:
        sys.stderr.write(f"expected 'chrom start end' in {bed_path}\n")
        return 2
    chrom, start, end = line[0], int(line[1]), int(line[2])
    if end <= start:
        sys.stderr.write(f"empty interval [{start},{end})\n")
        return 2

    os.makedirs(outdir, exist_ok=True)
    width = end - start
    base, rem = divmod(width, n)
    emitted = 0
    cursor = start
    for i in range(n):
        chunk = base + (1 if i < rem else 0)
        if chunk == 0:
            continue                     # n > width: skip zero-width chunks
        lo, hi = cursor, cursor + chunk
        cursor = hi
        path = os.path.join(outdir, f"region_{emitted:04d}.bed")
        with open(path, "w") as out:
            out.write(f"{chrom}\t{lo}\t{hi}\n")
        sys.stdout.write(f"{emitted}\t{chrom}\t{lo}\t{hi}\t{path}\n")
        emitted += 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
