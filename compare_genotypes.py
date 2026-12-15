#!/usr/bin/env python3
"""Compare genotypes between GLnexus CLI output and Rust implementation.

NOTE: This script now uses proper REF allele matching. When multiple sites exist
at the same position (e.g., C->CA and CA->C), sites are matched by BOTH position
AND REF allele, not just position alone. This ensures accurate concordance reporting.
Without proper REF matching, multi-allelic sites could be compared to the wrong
position, leading to inflated mismatch counts.
"""

import subprocess
import sys
import pandas as pd
import numpy as np
from collections import defaultdict

# Read Rust output
print("Loading Rust output...")
rust_sites = pd.read_parquet("output_1k_fixed/unified_sites.parquet")
rust_geno = pd.read_parquet("output_1k_fixed/genotypes_columnar.parquet")
rust_samples = pd.read_parquet("output_1k_fixed/sample_map.parquet")

print(f"  Rust sites: {len(rust_sites)}")
print(f"  Rust samples: {len(rust_samples)}")

# Get sample order from Rust
rust_sample_names = rust_samples.sort_values('sample_idx')['sample_name'].tolist()

# Read GLnexus CLI output using bcftools
print("\nLoading GLnexus CLI output...")
cmd = ["bcftools", "query", "-l", "glnexus_cli_output_1k/result_1k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_sample_names = result.stdout.strip().split('\n')
print(f"  GLnexus samples: {len(glnexus_sample_names)}")

# Create sample index mappings
rust_name_to_idx = {name: i for i, name in enumerate(rust_sample_names)}
glnexus_name_to_idx = {name: i for i, name in enumerate(glnexus_sample_names)}

# Verify all samples match
rust_set = set(rust_sample_names)
glnexus_set = set(glnexus_sample_names)
if rust_set == glnexus_set:
    print("  All sample names match!")
else:
    print(f"  WARNING: Sample mismatch!")
    print(f"    Only in Rust: {rust_set - glnexus_set}")
    print(f"    Only in GLnexus: {glnexus_set - rust_set}")

# Build mapping from glnexus sample idx to rust sample idx
glnexus_to_rust_idx = {}
for glnexus_idx, name in enumerate(glnexus_sample_names):
    if name in rust_name_to_idx:
        glnexus_to_rust_idx[glnexus_idx] = rust_name_to_idx[name]

# Extract genotypes from GLnexus BCF
print("\nExtracting GLnexus genotypes...")
cmd = ["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", "glnexus_cli_output_1k/result_1k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_lines = result.stdout.strip().split('\n')
print(f"  Extracted {len(glnexus_lines)} variant lines")

# Parse GLnexus genotypes
def parse_vcf_gt(gt_str):
    """Convert VCF GT string to (allele1, allele2) tuple."""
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
    """Decode Rust GT encoding: (allele1 << 8) | allele2, with 255=missing allele."""
    if v == 65535:
        return (None, None)
    a1 = v >> 8
    a2 = v & 0xFF
    if a2 == 255:
        a2 = None
    return (a1, a2)

def normalize_gt(gt):
    """Normalize genotype for comparison - sort alleles (unphased)."""
    a1, a2 = gt
    if a1 is None and a2 is None:
        return (None, None)
    if a1 is None:
        return (None, a2)
    if a2 is None:
        return (a1, None)
    return tuple(sorted([a1, a2]))

# Build comparison data structures
print("\nComparing genotypes...")
n_sites = len(rust_sites)
n_samples = len(rust_sample_names)

# Statistics
total_comparisons = 0
exact_matches = 0
mismatches = 0
both_missing = 0
rust_missing_only = 0
glnexus_missing_only = 0
half_call_diffs = 0
allele_value_diffs = 0

# Mismatch details
mismatch_details = []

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
    pos = int(parts[0])  # 1-based
    ref = parts[1]
    alt = parts[2]
    gts = parts[3:]

    # Convert to 0-based for Rust
    rust_pos = pos - 1

    # Find site with matching REF - strict matching required
    rust_idx = rust_pos_ref_to_idx.get((0, rust_pos, ref))

    if rust_idx is None:
        print(f"  Warning: Position {pos} with REF={ref} not found in Rust output")
        continue

    # Get Rust genotypes for this site
    rust_gt_row = rust_geno.iloc[rust_idx]['gt']

    # Compare each sample (iterating through GLnexus order)
    for glnexus_sample_idx, glnexus_gt_str in enumerate(gts):
        rust_sample_idx = glnexus_to_rust_idx.get(glnexus_sample_idx)
        if rust_sample_idx is None:
            continue

        total_comparisons += 1

        glnexus_gt = parse_vcf_gt(glnexus_gt_str)
        rust_gt = decode_rust_gt(int(rust_gt_row[rust_sample_idx]))

        # Normalize both
        glnexus_gt_norm = normalize_gt(glnexus_gt)
        rust_gt_norm = normalize_gt(rust_gt)

        # Check various match conditions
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
            if len(mismatch_details) < 200:
                mismatch_details.append({
                    'pos': pos, 'ref': ref, 'alt': alt,
                    'sample': glnexus_sample_names[glnexus_sample_idx],
                    'glnexus': glnexus_gt_str, 'rust': rust_gt,
                    'type': 'rust_missing'
                })
        elif is_glnexus_missing and not is_rust_missing:
            glnexus_missing_only += 1
            mismatches += 1
            if len(mismatch_details) < 200:
                mismatch_details.append({
                    'pos': pos, 'ref': ref, 'alt': alt,
                    'sample': glnexus_sample_names[glnexus_sample_idx],
                    'glnexus': glnexus_gt_str, 'rust': rust_gt,
                    'type': 'glnexus_missing'
                })
        elif glnexus_gt_norm == rust_gt_norm:
            exact_matches += 1
        elif is_glnexus_halfcall or is_rust_halfcall:
            # Half-call difference
            half_call_diffs += 1
            mismatches += 1
            if len(mismatch_details) < 200:
                mismatch_details.append({
                    'pos': pos, 'ref': ref, 'alt': alt,
                    'sample': glnexus_sample_names[glnexus_sample_idx],
                    'glnexus': glnexus_gt_str, 'rust': rust_gt,
                    'type': 'half_call_diff'
                })
        else:
            allele_value_diffs += 1
            mismatches += 1
            if len(mismatch_details) < 200:
                mismatch_details.append({
                    'pos': pos, 'ref': ref, 'alt': alt,
                    'sample': glnexus_sample_names[glnexus_sample_idx],
                    'glnexus': glnexus_gt_str, 'rust': rust_gt,
                    'type': 'allele_diff'
                })

print("\n" + "="*60)
print("GENOTYPE COMPARISON SUMMARY")
print("="*60)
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

if mismatch_details:
    print("\n" + "="*60)
    print(f"SAMPLE MISMATCHES (first 30 of {len(mismatch_details)} captured)")
    print("="*60)

    # Group by type
    by_type = defaultdict(list)
    for m in mismatch_details:
        by_type[m['type']].append(m)

    for mtype, items in by_type.items():
        print(f"\n--- {mtype} ({len(items)} examples) ---")
        for i, m in enumerate(items[:10]):
            print(f"  pos={m['pos']} ref={m['ref']} alt={m['alt']}")
            print(f"    GLnexus={m['glnexus']} vs Rust={m['rust']}")

# Analyze mismatch patterns
if allele_value_diffs > 0:
    print("\n" + "="*60)
    print("ALLELE DIFF ANALYSIS")
    print("="*60)
    allele_diffs = [m for m in mismatch_details if m['type'] == 'allele_diff']

    # Check if any are just ordering issues that slipped through
    patterns = defaultdict(int)
    for m in allele_diffs:
        gt_str = m['glnexus']
        rust_gt = m['rust']
        pattern = f"vcf={gt_str} rust={rust_gt}"
        patterns[pattern] += 1

    print("Top patterns:")
    for pattern, count in sorted(patterns.items(), key=lambda x: -x[1])[:20]:
        print(f"  {count:4d}x {pattern}")
