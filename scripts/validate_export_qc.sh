#!/usr/bin/env bash
# --enable-qc gate. A masked export must equal the unmasked export masked independently by
# bcftools (+setGT, then +fill-tags), and its companion Parquet must list exactly the cells the
# mask changed. Every parallel/subset mode and every other format must then agree with the
# single-process BCF. Run on t_base chr19: test_5k has one row group, so its shard leg is
# degenerate. On test_5k the last leg reports the C++ DP/GQ gap; it never fails the gate.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1

store=${1:-t_base}
contig=${2:-chr19}
region=${3:-$contig:100000-200000}
bin=./target/release/varoco-export
min_dp=10
min_gq=20
cpp_bcf=glnexus_cli_small_output_5k/result_5k.bcf

# Exit 2, not 0: a gate that cannot run must not read as green to a caller testing `exit 0`.
[ -x "$bin" ] || { echo "SKIP: $bin not built (cargo build --release -p glnexus-export)"; exit 2; }
[ -d "$store" ] || { echo "SKIP: store $store not present"; exit 2; }

work=$(mktemp -d) || exit 1
trap 'rm -rf "$work"' EXIT
fail=0

cat > "$work/qc_check.py" <<'PYTHON'
import argparse
import functools
import operator
import os
import sys

import numpy as np
import polars as pl
from cyvcf2 import VCF

SCHEMA = {
    "chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String,
    "sample_idx": pl.UInt32, "gt_before": pl.String, "fail_dp": pl.Boolean, "fail_gq": pl.Boolean,
}
MAX_BITS_PER_ROW = 4.95


def report(label, passed, detail):
    print(f"{'PASS' if passed else 'FAIL'} | {label} | {detail}")
    return 0 if passed else 1


def store_ids(sample_map, names):
    table = pl.read_parquet(sample_map)
    lookup = dict(zip(table["sample_name"].to_list(), table["sample_idx"].to_list()))
    return np.array([lookup[name] for name in names], dtype=np.uint32)


def genotype_pairs(record, dtype=np.int64):
    genotypes = np.asarray(record.genotypes, dtype=dtype)
    if genotypes.shape[1] != 3:
        raise ValueError(f"{record.POS}: genotypes are {genotypes.shape[1]} wide, expected 3")
    return genotypes[:, :2]


def fails(record, field, minimum, samples):
    values = record.format(field)
    if values is None:
        return np.ones(samples, dtype=bool)
    # cyvcf2 renders a missing integer as a large negative, so `< 0` is "missing".
    return np.asarray(values)[:, 0] < minimum


def compare(label, actual, expected):
    """Row for row, order included; a height difference counts as that many differing rows."""
    if dict(actual.schema) != dict(expected.schema):
        return report(label, False, f"schema {dict(actual.schema)} != {dict(expected.schema)}")
    overlap = min(actual.height, expected.height)
    differing = abs(actual.height - expected.height)
    first = ""
    if overlap:
        left, right = actual.head(overlap), expected.head(overlap)
        unequal = functools.reduce(operator.or_, [left[name] != right[name] for name in SCHEMA])
        differing += int(unequal.sum())
        positions = np.flatnonzero(unequal.to_numpy())
        if positions.size:
            first = f" (first at row {positions[0]}: {left.row(int(positions[0]))} != {right.row(int(positions[0]))})"
    elif actual.height != expected.height:
        first = f" (heights {actual.height} vs {expected.height})"
    return report(label, differing == 0, f"{differing} differing rows of {expected.height} expected{first}")


def expected(arguments):
    """Leg 2: the companion must hold exactly the called cells of the unmasked BCF that fail."""
    reader = VCF(arguments.bcf)
    ids = store_ids(arguments.sample_map, reader.samples)
    samples = len(reader.samples)
    called_cells = 0
    sites = {"pos": [], "ref": [], "alt": []}
    parts = {"site": [], "sample_idx": [], "first": [], "second": [], "fail_dp": [], "fail_gq": []}
    for site, record in enumerate(reader):
        sites["pos"].append(record.POS)
        sites["ref"].append(record.REF)
        sites["alt"].append(",".join(record.ALT))
        genotypes = genotype_pairs(record)
        called = (genotypes[:, 0] >= 0) | (genotypes[:, 1] >= 0)
        called_cells += int(called.sum())
        fail_dp = fails(record, "DP", arguments.min_dp, samples)
        fail_gq = fails(record, "GQ", arguments.min_gq, samples)
        masked = np.flatnonzero(called & (fail_dp | fail_gq))
        parts["site"].append(np.full(masked.size, site, dtype=np.int64))
        parts["sample_idx"].append(ids[masked])
        parts["first"].append(genotypes[masked, 0])
        parts["second"].append(genotypes[masked, 1])
        parts["fail_dp"].append(fail_dp[masked])
        parts["fail_gq"].append(fail_gq[masked])
    columns = {name: np.concatenate(arrays) if arrays else np.array([]) for name, arrays in parts.items()}
    site = pl.Series(columns["site"], dtype=pl.Int64)

    def allele(name):
        return pl.when(pl.col(name) < 0).then(pl.lit(".")).otherwise(pl.col(name).cast(pl.String))

    want = pl.DataFrame({
        "pos": pl.Series(sites["pos"], dtype=pl.UInt32).gather(site),
        "ref": pl.Series(sites["ref"], dtype=pl.String).gather(site),
        "alt": pl.Series(sites["alt"], dtype=pl.String).gather(site),
        "sample_idx": pl.Series(columns["sample_idx"], dtype=pl.UInt32),
        "first": pl.Series(columns["first"], dtype=pl.Int64),
        "second": pl.Series(columns["second"], dtype=pl.Int64),
        "fail_dp": pl.Series(columns["fail_dp"], dtype=pl.Boolean),
        "fail_gq": pl.Series(columns["fail_gq"], dtype=pl.Boolean),
    }).with_columns(
        chrom=pl.lit(arguments.contig, dtype=pl.String),
        gt_before=pl.concat_str([allele("first"), pl.lit("/"), allele("second")]),
    ).select(list(SCHEMA))

    got = pl.read_parquet(arguments.companion)
    rows = got.height
    if rows == 0 or want.height == 0:
        return report(arguments.label, False, f"zero rows (companion {rows}, expected {want.height}): nothing was compared")
    status = compare(arguments.label, got, want)
    bits = 8 * os.path.getsize(arguments.companion) / rows
    zero_zero = got.filter(pl.col("gt_before") == "0/0").height
    status |= report(f"{arguments.label} size", bits <= MAX_BITS_PER_ROW,
                     f"{rows:,} rows, {bits:.3f} bits/row (limit {MAX_BITS_PER_ROW}), "
                     f"{os.path.getsize(arguments.companion):,} bytes; {100 * rows / called_cells:.2f}% of "
                     f"{called_cells:,} called cells masked, {100 * zero_zero / rows:.1f}% of them 0/0")
    return status


def same(arguments):
    """Leg 3/4: a companion (or the concatenation of shard companions) against the reference."""
    want = pl.read_parquet(arguments.reference)
    if arguments.sites is not None:
        with open(arguments.sites) as handle:
            keys = [line.rstrip("\n") for line in handle]
        site_key = pl.concat_str([pl.col("pos").cast(pl.String), "ref", "alt"], separator="\t")
        want = want.filter(site_key.is_in(keys))
    if arguments.keep is not None:
        with open(arguments.keep) as handle:
            names = [line.strip() for line in handle if line.strip()]
        want = want.filter(pl.col("sample_idx").is_in(store_ids(arguments.sample_map, names).tolist()))
    got = pl.concat([pl.read_parquet(path) for path in arguments.actual])
    if want.height == 0:
        return report(arguments.label, False, "the reference subset has zero rows: nothing was compared")
    return compare(arguments.label, got, want)


def allele_frequency(arguments):
    """Leg 1: AF == AC/AN per ALT, missing where AN = 0 (lines of `AC\\tAN\\tAF` on stdin)."""
    lines = bad = 0
    first = ""
    for line in sys.stdin:
        lines += 1
        counts_text, number_text, frequencies_text = line.rstrip("\n").split("\t")
        counts = [int(value) for value in counts_text.split(",")]
        number = int(number_text)
        frequencies = frequencies_text.split(",")
        if number == 0:
            good = all(value == "." for value in frequencies)
        else:
            good = len(frequencies) == len(counts) and all(
                value != "." and abs(float(value) - count / number) <= 1e-6
                for value, count in zip(frequencies, counts))
        if not good:
            bad += 1
            first = first or f" (first: {line.strip()})"
    if lines == 0:
        return report(arguments.label, False, "zero records: nothing was compared")
    return report(arguments.label, bad == 0, f"{bad} of {lines} records have AF != AC/AN{first}")


def canonical(genotypes, alleles, identifiers):
    """Sorted pairs of shared allele ids, -1 for a missing allele: robust to ALT order."""
    index = np.array([identifiers[allele] for allele in alleles], dtype=np.int64)
    ids = np.where(genotypes < 0, -1, index[np.clip(genotypes, 0, len(index) - 1)])
    return np.sort(ids, axis=1)


def cpp(arguments):
    """Leg 5 (informational): GT cells where C++ masked by the same rule differs from varoco."""
    plain_reader, masked_reader = VCF(arguments.rust_plain), VCF(arguments.rust_masked)
    rust_names = [name.split("_vcpa")[0] for name in plain_reader.samples]
    rust_sites = {}
    duplicates = 0
    for plain, masked in zip(plain_reader, masked_reader):
        key = (plain.POS, plain.REF, tuple(sorted(plain.ALT)))
        duplicates += key in rust_sites
        # int8 keeps two 5k-sample matrices at ~0.25 GB; alleles never exceed 32.
        rust_sites[key] = ([plain.REF] + plain.ALT, genotype_pairs(plain, np.int8), genotype_pairs(masked, np.int8))
    cpp_raw_reader, cpp_masked_reader = VCF(arguments.cpp_raw), VCF(arguments.cpp_masked)
    position = {name: column for column, name in enumerate(rust_names)}
    order = np.array([position.get(name, -1) for name in cpp_raw_reader.samples], dtype=np.int64)
    if len(order) != len(rust_names) or (order < 0).any() or len(set(order.tolist())) != len(rust_names):
        print("INFO | C++ comparison | sample sets differ; not compared")
        return 0
    matched = cells = raw_differing = masked_differing = cpp_only = 0
    for raw, masked in zip(cpp_raw_reader, cpp_masked_reader):
        key = (raw.POS, raw.REF, tuple(sorted(raw.ALT)))
        entry = rust_sites.pop(key, None)
        if entry is None:
            cpp_only += 1
            continue
        rust_alleles, rust_raw, rust_masked = entry
        cpp_alleles = [raw.REF] + raw.ALT
        identifiers = {}
        for allele in cpp_alleles + rust_alleles:
            identifiers.setdefault(allele, len(identifiers))
        cpp_raw_pairs = np.empty_like(rust_raw)
        cpp_masked_pairs = np.empty_like(rust_raw)
        cpp_raw_pairs[order] = genotype_pairs(raw)
        cpp_masked_pairs[order] = genotype_pairs(masked)
        matched += 1
        cells += len(order)
        raw_differing += int(np.any(canonical(cpp_raw_pairs, cpp_alleles, identifiers)
                                    != canonical(rust_raw, rust_alleles, identifiers), axis=1).sum())
        masked_differing += int(np.any(canonical(cpp_masked_pairs, cpp_alleles, identifiers)
                                       != canonical(rust_masked, rust_alleles, identifiers), axis=1).sum())
    print(f"INFO | C++ masked vs varoco masked | {masked_differing:,} GT cells differ over {cells:,} cells "
          f"at {matched:,} matched sites (unmasked: {raw_differing:,} differ)")
    print(f"INFO | C++ site matching | C++ only {cpp_only:,}, varoco only {len(rust_sites):,}, "
          f"varoco duplicate keys {duplicates:,}")
    return 0


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("expected")
    command.add_argument("label")
    command.add_argument("bcf")
    command.add_argument("sample_map")
    command.add_argument("companion")
    command.add_argument("contig")
    command.add_argument("min_dp", type=int)
    command.add_argument("min_gq", type=int)
    command.set_defaults(run=expected)
    command = commands.add_parser("same")
    command.add_argument("label")
    command.add_argument("reference")
    command.add_argument("actual", nargs="+")
    command.add_argument("--sites")
    command.add_argument("--keep")
    command.add_argument("--sample-map")
    command.set_defaults(run=same)
    command = commands.add_parser("af")
    command.add_argument("label")
    command.set_defaults(run=allele_frequency)
    command = commands.add_parser("cpp")
    command.add_argument("cpp_raw")
    command.add_argument("cpp_masked")
    command.add_argument("rust_plain")
    command.add_argument("rust_masked")
    command.set_defaults(run=cpp)
    arguments = parser.parse_args()
    return arguments.run(arguments)


if __name__ == "__main__":
    sys.exit(main())
PYTHON

check() { uv run --with polars,pyarrow,cyvcf2,numpy python "$work/qc_check.py" "$@" || fail=1; }

# run_export <label> <output> <varoco-export flags...>
run_export() {
    local label=$1 output=$2; shift 2
    "$bin" -i "$store" --contig "$contig" -o "$output" "$@" >"$work/$label.log" 2>&1 && return 0
    echo "FAIL | $label | export failed:"; tail -5 "$work/$label.log"; fail=1; return 1
}

# same_lines <label> <file> <file>: identical line by line, and not empty.
same_lines() {
    local label=$1 pairs differing first
    read -r pairs differing first < <(paste -d '\n' "$2" "$3" | awk '
        NR % 2 { line = $0; next }
        { pairs++ }
        $0 != line { differing++; if (first == "") first = substr(line, 1, 40) }
        END { printf "%d %d %s\n", pairs, differing, first }')
    if [ "$pairs" -eq 0 ]; then
        echo "FAIL | $label | zero lines: nothing was compared"; fail=1
    elif [ "$differing" -eq 0 ]; then
        echo "PASS | $label | 0 differing lines of $pairs"
    else
        echo "FAIL | $label | $differing differing lines of $pairs (first: $first)"; fail=1
    fi
}

cells='%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/AC\t%INFO/AN[\t%GT:%DP:%GQ:%RNC]\n'
expression="FMT/DP<$min_dp | FMT/GQ<$min_gq | FMT/DP=\".\" | FMT/GQ=\".\""
records() { bcftools view -H "$@"; }
sites() { bcftools query -f '%POS\t%REF\t%ALT\n' "$@"; }

echo "== leg 1: masked BCF vs bcftools oracle =="
run_export plain "$work/plain.bcf" || exit 1
run_export qc "$work/qc.bcf" --enable-qc || exit 1
bcftools +setGT "$work/plain.bcf" -Ou -- -t q -n . -i "$expression" \
    | bcftools +fill-tags -Ob -o "$work/oracle.bcf" -- -t AC,AN \
    || { echo "FAIL | oracle | bcftools +setGT/+fill-tags failed"; exit 1; }
same_lines "qc.bcf == +setGT/+fill-tags oracle" \
    <(bcftools query -f "$cells" "$work/oracle.bcf") <(bcftools query -f "$cells" "$work/qc.bcf")
check af "qc.bcf AF == AC/AN" < <(bcftools query -f '%INFO/AC\t%INFO/AN\t%INFO/AF\n' "$work/qc.bcf")

echo "== leg 2: companion vs the cells the oracle masks =="
check expected "companion" "$work/plain.bcf" "$store/sample_map.parquet" "$work/qc.bcf.qc.parquet" \
    "$contig" "$min_dp" "$min_gq"
reference=$work/qc.bcf.qc.parquet

echo "== leg 3: modes vs the single-process export =="
if run_export jobs "$work/jobs.bcf" --enable-qc --jobs 4; then
    same_lines "jobs 4 records" <(records "$work/jobs.bcf") <(records "$work/qc.bcf")
    check same "jobs 4 companion" "$reference" "$work/jobs.bcf.qc.parquet"
fi

if run_export region "$work/region.bcf" --enable-qc "--regions=$region"; then
    sites -r "$region" "$work/qc.bcf" > "$work/region.sites"
    same_lines "regions records" <(records "$work/region.bcf") <(records -r "$region" "$work/qc.bcf")
    check same "regions companion" "$reference" "$work/region.bcf.qc.parquet" --sites "$work/region.sites"
fi

region_start=${region#*:}
region_start=${region_start%-*}
region_end=${region##*-}
printf '%s:%s-%s\n%s:%s-%s\n' \
    "$contig" "$region_start" "$(( (region_start + region_end) / 2 ))" \
    "$contig" "$(( region_start + (region_end - region_start) * 6 / 10 ))" "$region_end" > "$work/regions.txt"
region_list=$(paste -sd, "$work/regions.txt")
if run_export regions-file "$work/regions_file.bcf" --enable-qc --regions-file "$work/regions.txt"; then
    sites -r "$region_list" "$work/qc.bcf" > "$work/regions_file.sites"
    same_lines "regions-file records" <(records "$work/regions_file.bcf") <(records -r "$region_list" "$work/qc.bcf")
    check same "regions-file companion" "$reference" "$work/regions_file.bcf.qc.parquet" \
        --sites "$work/regions_file.sites"
fi

uv run --with pyarrow python -c "
import pyarrow.parquet as pq
names = pq.read_table('$store/sample_map.parquet').to_pydict()['sample_name']
open('$work/keep.txt','w').write('\n'.join(names[1::7]) + '\n')
" || exit 1
if run_export samples "$work/samples.bcf" --enable-qc --samples-file "$work/keep.txt"; then
    # bcftools view -S recounts AC/AN but not AF, so AF is checked on its own.
    same_lines "samples-file records (AF aside)" \
        <(bcftools query -f "$cells" "$work/samples.bcf") \
        <(bcftools view -S "$work/keep.txt" -Ou "$work/qc.bcf" | bcftools query -f "$cells")
    check af "samples-file AF == AC/AN" < <(bcftools query -f '%INFO/AC\t%INFO/AN\t%INFO/AF\n' "$work/samples.bcf")
    check same "samples-file companion" "$reference" "$work/samples.bcf.qc.parquet" \
        --keep "$work/keep.txt" --sample-map "$store/sample_map.parquet"
fi

printf '%s\t258000000\n' "$contig" > "$work/contig.fai"
if run_export shard0 "$work/shard0.bcf" --enable-qc --shards 2 --shard-id 0 --fai "$work/contig.fai" \
        && run_export shard1 "$work/shard1.bcf" --enable-qc --shards 2 --shard-id 1 --fai "$work/contig.fai"; then
    if bcftools concat -n "$work/shard0.bcf" "$work/shard1.bcf" -Ob -o "$work/joined.bcf"; then
        same_lines "shards 2 records" <(records "$work/joined.bcf") <(records "$work/qc.bcf")
    else
        echo "FAIL | --shards 2 | bcftools concat -n failed"; fail=1
    fi
    check same "shards 2 companions" "$reference" "$work/shard0.bcf.qc.parquet" "$work/shard1.bcf.qc.parquet"
    if [ "$(records "$work/shard0.bcf" | wc -l)" -eq 0 ] || [ "$(records "$work/shard1.bcf" | wc -l)" -eq 0 ]; then
        echo "NOTE | --shards 2 is DEGENERATE on $store (one shard is empty): the shard boundary is not exercised"
    fi
fi

echo "== leg 4: every format's companion, then the format gates under --enable-qc =="
run_export vcf "$work/qc.vcf.gz" --format vcf --enable-qc \
    && check same "vcf companion" "$reference" "$work/qc.vcf.gz.qc.parquet"
run_export vcf-compact "$work/qc.compact.vcf.gz" --format vcf-compact --enable-qc \
    && check same "vcf-compact companion" "$reference" "$work/qc.compact.vcf.gz.qc.parquet"
run_export plink "$work/qc_plink" --format plink --enable-qc \
    && check same "plink companion" "$reference" "$work/qc_plink.qc.parquet"
run_export pgen "$work/qc_pgen" --format pgen --enable-qc \
    && check same "pgen companion" "$reference" "$work/qc_pgen.qc.parquet"
has_sidecar=0
[ -f "$store/format_fields.parquet" ] && has_sidecar=1
if [ "$has_sidecar" -eq 1 ]; then
    run_export vcz "$work/qc.vcz" --format vcz --liftover-fields --enable-qc \
        && check same "vcz companion" "$reference" "$work/qc.vcz.qc.parquet"
else
    echo "SKIP | vcz | $store has no format_fields.parquet, which --format vcz requires"
fi

# format_gate <script> <args...>: the existing format-vs-BCF gate, run on masked exports.
format_gate() {
    local script=$1; shift
    local log
    log=$work/gate.$(basename "$script" .sh).log
    if EXTRA_FLAGS=--enable-qc "$script" "$@" >"$log" 2>&1; then
        echo "PASS | EXTRA_FLAGS=--enable-qc $script"
    else
        echo "FAIL | EXTRA_FLAGS=--enable-qc $script (exit $?):"; tail -15 "$log"; fail=1
    fi
    grep -E '^FAIL|^PASS$|ALL PASS|RESULT|mismatched genotypes|round-trip matches|identical across|^ +[A-Z]+ +[0-9,]+ /' "$log" \
        | sed 's/^/    /'
}
format_gate ./scripts/validate_vcf_compact.sh "$store" "$contig" "$region"
format_gate ./scripts/validate_plink_5k.sh "$store" "$contig"
format_gate ./scripts/validate_pgen_5k.sh "$store" "$contig"
if [ "$has_sidecar" -eq 1 ]; then
    format_gate ./scripts/validate_vcz_5k.sh "$store" "$contig"
else
    echo "SKIP | validate_vcz_5k.sh | $store has no format_fields.parquet"
fi

if [ "$(basename "$store")" = test_5k ] && [ -f "$cpp_bcf" ]; then
    echo "== leg 5 (informational): the same mask applied to the C++ BCF =="
    if bcftools +setGT "$cpp_bcf" -Ob -o "$work/cpp_qc.bcf" -- -t q -n . -i "$expression"; then
        uv run --with polars,pyarrow,cyvcf2,numpy python "$work/qc_check.py" cpp \
            "$cpp_bcf" "$work/cpp_qc.bcf" "$work/plain.bcf" "$work/qc.bcf" \
            || echo "INFO | C++ comparison did not complete (informational only)"
    else
        echo "INFO | bcftools +setGT on $cpp_bcf failed (informational only)"
    fi
fi

[ "$fail" -eq 0 ] && echo "ALL PASS" || echo "FAILURES ABOVE"
exit "$fail"
