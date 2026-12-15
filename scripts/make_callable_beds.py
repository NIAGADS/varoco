#!/usr/bin/env python3
"""Rebuild the per-chromosome callable BEDs (<chrom>.callable.bed) from the density maps.

A callable interval is a run of occupied map windows (at least one site in the 500-sample R6
discovery pre-pass) with gaps shorter than --bridge-bp merged, clamped to the contig length.
Density splitting needs the long empty stretches (acrocentric p-arms, pericentromeric
heterochromatin) excised: a region forced to cross one grows to tens of Mb to reach its site count.

    python3 scripts/make_callable_beds.py --fai GRCh38_full_analysis_set_plus_decoy_hla.fa.fai \
        --out-dir beds_callable --whole-contig chrM

Reproduces the production beds_callable/ byte for byte from density_maps/*.map.
chrM has no map (16.5 kb, run as a single region), so --whole-contig writes it as 0..length.
"""
import argparse
import pathlib
import re
import sys

MAP_HEADER = re.compile(r"^# \S+ density map v1 chrom=(\S+) window=(\d+) sites=(\d+)$")


def read_contig_lengths(fai_path):
    lengths = {}
    with open(fai_path) as fai:
        for line in fai:
            fields = line.split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def read_map(map_path):
    with open(map_path) as density_map:
        header = density_map.readline().rstrip("\n")
        match = MAP_HEADER.match(header)
        if match is None:
            sys.exit(f"{map_path}: unrecognised header {header!r}")
        chrom, window, declared_sites = match.group(1), int(match.group(2)), int(match.group(3))
        occupied_starts = []
        total_sites = 0
        for line in density_map:
            start, count = line.split()
            total_sites += int(count)
            if int(count) > 0:
                occupied_starts.append(int(start))
    if total_sites != declared_sites:
        sys.exit(f"{map_path}: windows sum to {total_sites} sites, header says {declared_sites}")
    if not occupied_starts:
        sys.exit(f"{map_path}: no occupied windows")
    return chrom, window, occupied_starts


def callable_intervals(occupied_starts, window, bridge_bp, contig_length):
    intervals = []
    for start in occupied_starts:
        if intervals and start - intervals[-1][1] < bridge_bp:
            intervals[-1][1] = start + window
        else:
            intervals.append([start, start + window])
    intervals[-1][1] = min(intervals[-1][1], contig_length)
    return intervals


def write_bed(path, chrom, intervals):
    with open(path, "w") as bed:
        for start, end in intervals:
            bed.write(f"{chrom}\t{start}\t{end}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fai", required=True, help="reference .fai giving contig lengths")
    parser.add_argument("--maps-dir", default="density_maps")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--bridge-bp", type=int, default=500_000)
    parser.add_argument("--whole-contig", action="append", default=[], help="contig to write as one 0..length interval")
    arguments = parser.parse_args()

    contig_lengths = read_contig_lengths(arguments.fai)
    out_dir = pathlib.Path(arguments.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    map_paths = sorted(pathlib.Path(arguments.maps_dir).glob("*.map"))
    if not map_paths:
        sys.exit(f"no *.map files in {arguments.maps_dir}")
    for map_path in map_paths:
        chrom, window, occupied_starts = read_map(map_path)
        if chrom not in contig_lengths:
            sys.exit(f"{map_path}: {chrom} is not in {arguments.fai}")
        intervals = callable_intervals(occupied_starts, window, arguments.bridge_bp, contig_lengths[chrom])
        write_bed(out_dir / f"{chrom}.callable.bed", chrom, intervals)
        kept = sum(end - start for start, end in intervals)
        print(f"{chrom}\t{len(intervals)} intervals\t{kept / contig_lengths[chrom]:.1%} kept")

    for chrom in arguments.whole_contig:
        if chrom not in contig_lengths:
            sys.exit(f"--whole-contig {chrom} is not in {arguments.fai}")
        write_bed(out_dir / f"{chrom}.callable.bed", chrom, [[0, contig_lengths[chrom]]])
        print(f"{chrom}\t1 interval\t100.0% kept (whole contig)")


if __name__ == "__main__":
    main()
