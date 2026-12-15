#!/usr/bin/env python3
"""Compare genotypes between GLnexus CLI output and Rust implementation for 5k samples.

NOTE: This script now uses proper REF allele matching. When multiple sites exist
at the same position (e.g., C->CA and CA->C), sites are matched by BOTH position
AND REF allele, not just position alone. This ensures accurate concordance reporting.
Without proper REF matching, multi-allelic sites could be compared to the wrong
position, leading to inflated mismatch counts.
"""

import subprocess
import pandas as pd
import numpy as np
from collections import defaultdict

# Read Rust output
print("Loading Rust output...")
rust_sites = pd.read_parquet("output_5k/unified_sites.parquet")
rust_geno = pd.read_parquet("output_5k/genotypes_columnar.parquet")
rust_samples = pd.read_parquet("output_5k/sample_map.parquet")

print(f"  Rust sites: {len(rust_sites)}")
print(f"  Rust samples: {len(rust_samples)}")

# Get sample order from Rust
rust_sample_names = rust_samples.sort_values('sample_idx')['sample_name'].tolist()

# Read GLnexus CLI output using bcftools
print("\nLoading GLnexus CLI output...")
cmd = ["bcftools", "query", "-l", "glnexus_cli_output_5k/result_5k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_sample_names = result.stdout.strip().split('\n')
print(f"  GLnexus samples: {len(glnexus_sample_names)}")

# Create sample index mappings
rust_name_to_idx = {name: i for i, name in enumerate(rust_sample_names)}

# Build mapping from glnexus sample idx to rust sample idx
glnexus_to_rust_idx = {}
for glnexus_idx, name in enumerate(glnexus_sample_names):
    if name in rust_name_to_idx:
        glnexus_to_rust_idx[glnexus_idx] = rust_name_to_idx[name]

# Extract genotypes from GLnexus BCF
print("\nExtracting GLnexus genotypes...")
cmd = ["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", "glnexus_cli_output_5k/result_5k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_lines = result.stdout.strip().split('\n')
print(f"  Extracted {len(glnexus_lines)} variant lines")

def parse_vcf_gt(gt_str):
    if gt_str == './.':
        return (None, None)
    parts = gt_str.replace('|', '/').split('/')
    alleles = []
    for p in parts:
        if p == '.':
            alleles.append(None)
        else:
            alleles.append(int(p))
    return tuple(alleles) if len(alleles) == 2 else (None, None)

def decode_rust_gt(v):
    if v == 65535:
        return (None, None)
    a1 = v >> 8
    a2 = v & 0xFF
    if a2 == 255:
        a2 = None
    return (a1, a2)

def normalize_gt(gt):
    a1, a2 = gt
    if a1 is None and a2 is None:
        return (None, None)
    if a1 is None:
        return (None, a2)
    if a2 is None:
        return (a1, None)
    return tuple(sorted([a1, a2]))

print("\nComparing genotypes...")

# Statistics
total_comparisons = 0
exact_matches = 0
mismatches = 0
both_missing = 0
rust_missing_only = 0
glnexus_missing_only = 0
half_call_diffs = 0
allele_value_diffs = 0
sites_not_found = 0

# Create mapping from (chrom_id, position, ref) to rust row index
# This properly handles multiple sites at the same position with different REF alleles
rust_pos_ref_to_idx = {}
for i, row in rust_sites.iterrows():
    rust_ref = row['ref_allele']
    if isinstance(rust_ref, bytes):
        rust_ref = rust_ref.decode()
    key = (row['chrom_id'], row['start'], rust_ref)
    rust_pos_ref_to_idx[key] = i

# Also keep position-only map as fallback
rust_pos_to_idx = {(row['chrom_id'], row['start']): i for i, row in rust_sites.iterrows()}

# Process each GLnexus variant
for line_idx, line in enumerate(glnexus_lines):
    parts = line.split('\t')
    pos = int(parts[0])
    ref = parts[1]
    alt = parts[2]
    gts = parts[3:]

    rust_pos = pos - 1

    # Find site with matching REF - strict matching required
    rust_idx = rust_pos_ref_to_idx.get((0, rust_pos, ref))

    if rust_idx is None:
        sites_not_found += 1
        continue

    rust_gt_row = rust_geno.iloc[rust_idx]['gt']

    for glnexus_sample_idx, glnexus_gt_str in enumerate(gts):
        rust_sample_idx = glnexus_to_rust_idx.get(glnexus_sample_idx)
        if rust_sample_idx is None:
            continue

        total_comparisons += 1

        glnexus_gt = parse_vcf_gt(glnexus_gt_str)
        rust_gt = decode_rust_gt(int(rust_gt_row[rust_sample_idx]))

        glnexus_gt_norm = normalize_gt(glnexus_gt)
        rust_gt_norm = normalize_gt(rust_gt)

        is_glnexus_missing = glnexus_gt == (None, None)
        is_rust_missing = rust_gt == (None, None)
        is_glnexus_halfcall = glnexus_gt[0] is None or glnexus_gt[1] is None
        is_rust_halfcall = rust_gt[0] is None or rust_gt[1] is None

        if is_glnexus_missing and is_rust_missing:
            both_missing += 1
            exact_matches += 1
        elif is_rust_missing and not is_glnexus_missing:
            rust_missing_only += 1
            mismatches += 1
        elif is_glnexus_missing and not is_rust_missing:
            glnexus_missing_only += 1
            mismatches += 1
        elif glnexus_gt_norm == rust_gt_norm:
            exact_matches += 1
        elif is_glnexus_halfcall or is_rust_halfcall:
            half_call_diffs += 1
            mismatches += 1
        else:
            allele_value_diffs += 1
            mismatches += 1

print("\n" + "="*60)
print("GENOTYPE COMPARISON SUMMARY (5k samples)")
print("="*60)
print(f"Sites in GLnexus:   {len(glnexus_lines):,}")
print(f"Sites in Rust:      {len(rust_sites):,}")
print(f"Sites not found:    {sites_not_found:,}")
print()
print(f"Total comparisons:  {total_comparisons:,}")
print(f"Exact matches:      {exact_matches:,} ({100*exact_matches/total_comparisons:.4f}%)")
print(f"Mismatches:         {mismatches:,} ({100*mismatches/total_comparisons:.4f}%)")
print()
print("Match breakdown:")
print(f"  Both missing:       {both_missing:,}")
print(f"  Called matches:     {exact_matches - both_missing:,}")
print()
print("Mismatch breakdown:")
print(f"  Rust missing only:     {rust_missing_only:,}")
print(f"  GLnexus missing only:  {glnexus_missing_only:,}")
print(f"  Half-call diffs:       {half_call_diffs:,}")
print(f"  Allele value diffs:    {allele_value_diffs:,}")
