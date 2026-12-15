#!/usr/bin/env python3
"""Investigate cases where Rust outputs missing but GLnexus has a call.

NOTE: This script now uses proper REF allele matching to ensure accurate analysis.
When multiple sites exist at the same position, sites are matched by BOTH position
AND REF allele, not just position alone.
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

rust_sample_names = rust_samples.sort_values('sample_idx')['sample_name'].tolist()

# Read GLnexus CLI output
print("Loading GLnexus CLI output...")
cmd = ["bcftools", "query", "-l", "glnexus_cli_output_5k/result_5k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_sample_names = result.stdout.strip().split('\n')

rust_name_to_idx = {name: i for i, name in enumerate(rust_sample_names)}
glnexus_to_rust_idx = {i: rust_name_to_idx[name] for i, name in enumerate(glnexus_sample_names) if name in rust_name_to_idx}

# Extract genotypes with DP and GQ
print("\nExtracting GLnexus genotypes with DP/GQ...")
cmd = ["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%GT:%DP:%GQ]\n", "glnexus_cli_output_5k/result_5k.bcf"]
result = subprocess.run(cmd, capture_output=True, text=True)
glnexus_lines = result.stdout.strip().split('\n')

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

# Collect rust_missing_only cases
print("\nAnalyzing rust_missing_only cases...")
rust_missing_cases = []

for line_idx, line in enumerate(glnexus_lines):
    parts = line.split('\t')
    pos = int(parts[0])
    ref = parts[1]
    alt = parts[2]
    sample_data = parts[3:]

    rust_pos = pos - 1

    # Find site with matching REF - strict matching required
    rust_idx = rust_pos_ref_to_idx.get((0, rust_pos, ref))

    if rust_idx is None:
        continue

    rust_gt_row = rust_geno.iloc[rust_idx]['gt']
    rust_dp_row = rust_geno.iloc[rust_idx]['dp']
    rust_gq_row = rust_geno.iloc[rust_idx]['gq']

    for glnexus_sample_idx, data in enumerate(sample_data):
        rust_sample_idx = glnexus_to_rust_idx.get(glnexus_sample_idx)
        if rust_sample_idx is None:
            continue

        # Parse GLnexus data
        fields = data.split(':')
        glnexus_gt_str = fields[0]
        glnexus_dp = int(fields[1]) if len(fields) > 1 and fields[1] != '.' else None
        glnexus_gq = int(fields[2]) if len(fields) > 2 and fields[2] != '.' else None

        glnexus_gt = parse_vcf_gt(glnexus_gt_str)
        rust_gt = decode_rust_gt(int(rust_gt_row[rust_sample_idx]))

        # Check for rust_missing_only
        is_glnexus_missing = glnexus_gt == (None, None)
        is_rust_missing = rust_gt == (None, None)

        if is_rust_missing and not is_glnexus_missing:
            rust_dp = float(rust_dp_row[rust_sample_idx]) if not np.isnan(rust_dp_row[rust_sample_idx]) else None
            rust_gq = float(rust_gq_row[rust_sample_idx]) if not np.isnan(rust_gq_row[rust_sample_idx]) else None

            rust_missing_cases.append({
                'pos': pos,
                'ref': ref,
                'alt': alt,
                'glnexus_gt': glnexus_gt_str,
                'glnexus_dp': glnexus_dp,
                'glnexus_gq': glnexus_gq,
                'rust_dp': rust_dp,
                'rust_gq': rust_gq,
                'sample_idx': rust_sample_idx,
            })

print(f"\nTotal rust_missing_only cases: {len(rust_missing_cases):,}")

# Analyze patterns
print("\n" + "="*60)
print("ANALYSIS OF RUST_MISSING_ONLY CASES")
print("="*60)

# Convert to DataFrame for analysis
df = pd.DataFrame(rust_missing_cases)

# GLnexus GT distribution
print("\nGLnexus GT distribution:")
gt_counts = df['glnexus_gt'].value_counts().head(10)
for gt, count in gt_counts.items():
    print(f"  {gt}: {count:,} ({100*count/len(df):.1f}%)")

# GLnexus DP distribution
print("\nGLnexus DP distribution:")
dp_values = df['glnexus_dp'].dropna()
print(f"  Count with DP: {len(dp_values):,}")
print(f"  Min: {dp_values.min():.0f}")
print(f"  Max: {dp_values.max():.0f}")
print(f"  Mean: {dp_values.mean():.1f}")
print(f"  Median: {dp_values.median():.0f}")

# DP < threshold analysis
print("\nGLnexus DP breakdown:")
for threshold in [1, 2, 3, 4, 5, 10]:
    count = (dp_values < threshold).sum()
    print(f"  DP < {threshold}: {count:,} ({100*count/len(dp_values):.1f}%)")

# GLnexus GQ distribution
print("\nGLnexus GQ distribution:")
gq_values = df['glnexus_gq'].dropna()
print(f"  Count with GQ: {len(gq_values):,}")
print(f"  Min: {gq_values.min():.0f}")
print(f"  Max: {gq_values.max():.0f}")
print(f"  Mean: {gq_values.mean():.1f}")
print(f"  Median: {gq_values.median():.0f}")

# GQ breakdown
print("\nGLnexus GQ breakdown:")
for threshold in [1, 5, 10, 20, 30]:
    count = (gq_values < threshold).sum()
    print(f"  GQ < {threshold}: {count:,} ({100*count/len(gq_values):.1f}%)")

# Rust DP/GQ analysis
print("\nRust DP for these samples (at these sites):")
rust_dp_values = df['rust_dp'].dropna()
print(f"  Count with DP: {len(rust_dp_values):,}")
if len(rust_dp_values) > 0:
    print(f"  Min: {rust_dp_values.min():.0f}")
    print(f"  Max: {rust_dp_values.max():.0f}")
    print(f"  Mean: {rust_dp_values.mean():.1f}")

# Check if these are hom-ref calls in GLnexus
print("\n" + "="*60)
print("HOM-REF vs VARIANT BREAKDOWN")
print("="*60)
hom_ref = df[df['glnexus_gt'] == '0/0']
variants = df[df['glnexus_gt'] != '0/0']
print(f"  Hom-ref (0/0): {len(hom_ref):,} ({100*len(hom_ref)/len(df):.1f}%)")
print(f"  Variants: {len(variants):,} ({100*len(variants)/len(df):.1f}%)")

if len(variants) > 0:
    print("\nVariant GT distribution:")
    var_gt_counts = variants['glnexus_gt'].value_counts().head(10)
    for gt, count in var_gt_counts.items():
        print(f"  {gt}: {count:,}")

# Sample some specific cases
print("\n" + "="*60)
print("SAMPLE CASES (first 20)")
print("="*60)
for i, row in df.head(20).iterrows():
    print(f"  pos={row['pos']} {row['ref']}->{row['alt']}: GLnexus={row['glnexus_gt']} DP={row['glnexus_dp']} GQ={row['glnexus_gq']} | Rust DP={row['rust_dp']} GQ={row['rust_gq']}")

# Check positions with many missing
print("\n" + "="*60)
print("POSITIONS WITH MOST RUST_MISSING_ONLY")
print("="*60)
pos_counts = df['pos'].value_counts().head(20)
for pos, count in pos_counts.items():
    subset = df[df['pos'] == pos].iloc[0]
    print(f"  pos={pos} ({subset['ref']}->{subset['alt']}): {count:,} samples missing in Rust")
