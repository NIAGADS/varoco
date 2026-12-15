"""zarr-python, numcodecs and vcztools read our store the way the spec says they should.

Build the fixture first:  ./scripts/make_vcz_fixture.sh
Run:  uv run --with zarr,numcodecs,numpy,cyvcf2,vcztools,pytest pytest tests/python -q
"""
import pathlib
import subprocess

import numpy as np
import pytest
import zarr

FIXTURE = pathlib.Path(__file__).resolve().parents[2] / "target" / "vcz_fixture"
STORE = FIXTURE / "store.vcz"
BCF = FIXTURE / "store.bcf"


@pytest.fixture(scope="module")
def group():
    if not (STORE / ".zgroup").exists():
        pytest.skip(f"{STORE} missing; run ./scripts/make_vcz_fixture.sh first")
    return zarr.open_group(str(STORE), mode="r")


def test_root_declares_the_spec_version(group):
    assert group.attrs["vcf_zarr_version"] == "0.5"
    assert group.attrs["source"].startswith("varoco-")


def test_every_required_array_is_present(group):
    required = {
        "variant_contig", "variant_position", "variant_allele", "variant_id",
        "variant_id_mask", "variant_quality", "variant_filter", "variant_length",
        "variant_AC", "variant_AF", "variant_AN", "contig_id", "contig_length",
        "filter_id", "filter_description", "sample_id", "region_index",
        "call_genotype", "call_genotype_mask", "call_genotype_phased",
        "call_DP", "call_GQ", "call_RNC", "call_LAA", "call_LAD", "call_LPL", "call_SB",
    }
    assert required <= set(group.array_keys())
    assert "call_AD" not in group, "dense AD is replaced by LAD"
    assert "call_PL" not in group, "dense PL is replaced by LPL"


def test_local_allele_arrays_have_the_diploid_widths(group):
    assert group["call_LAA"].shape[2] == 2
    assert group["call_LAD"].shape[2] == 3
    assert group["call_LPL"].shape[2] == 6


def test_dimensions_agree_across_arrays(group):
    variants = group["variant_position"].shape[0]
    samples = group["sample_id"].shape[0]
    assert group["call_genotype"].shape == (variants, samples, 2)
    assert group["call_DP"].shape == (variants, samples)
    assert group["region_index"].shape[1] == 6


def test_filter_ids_and_the_all_false_pass_column(group):
    assert list(group["filter_id"][:]) == ["PASS", "MONOALLELIC"]
    variant_filter = group["variant_filter"][:]
    assert not variant_filter[:, 0].any(), (
        "varoco emits no FILTER on ordinary sites, so PASS is false everywhere "
        "(spec section 4.4)"
    )
    assert variant_filter[:, 1].any(), "the store has monoallelic sites"


def test_monoallelic_count_matches_the_bcf(group):
    if not BCF.exists():
        pytest.skip("BCF half of the fixture missing")
    from cyvcf2 import VCF

    bcf_monoallelic = sum(1 for record in VCF(str(BCF)) if record.FILTER == "MONOALLELIC")
    assert int(group["variant_filter"][:, 1].sum()) == bcf_monoallelic


def test_positions_are_one_based_and_match_the_bcf(group):
    if not BCF.exists():
        pytest.skip("BCF half of the fixture missing")
    from cyvcf2 import VCF

    positions = group["variant_position"][:]
    bcf_positions = np.array([record.POS for record in VCF(str(BCF))], dtype=positions.dtype)
    np.testing.assert_array_equal(positions, bcf_positions)


def test_genotype_dtype_is_narrow_and_missing_is_minus_one(group):
    genotype = group["call_genotype"]
    assert genotype.dtype in (np.dtype("int8"), np.dtype("int16"))
    block = genotype[: min(1000, genotype.shape[0])]
    assert block.min() >= -1, "ploidy is fixed at 2, so -2 fill never appears in call_genotype"
    mask = group["call_genotype_mask"][: block.shape[0]]
    np.testing.assert_array_equal(mask, block < 0)


def test_rnc_keeps_both_characters(group):
    """bio2zarr 0.2.1 truncates a Number=2 Character field to one character (spike results,
    'Correctness gaps in the reference stack', item 1). Ours must not."""
    assert group["call_RNC"].shape[2] == 2
    second = group["call_RNC"][: min(2000, group["call_RNC"].shape[0]), :, 1]
    assert (second != "").any(), "the second RNC character was dropped"


def test_vcztools_renders_the_header_with_the_right_numbers():
    """The assertion that actually catches a wrong dimension name.

    vcztools maps each field's VCF Number from its trailing dimension NAME alone. A wrong name
    does not degrade quietly — `view -h` raises. bio2zarr's own local-alleles stores fail this
    way on `local_alleles`, which is exactly why we use the `FORMAT_<KEY>_dim` spelling. Exiting
    0 proves little on its own, so assert the Numbers.
    """
    if not (STORE / ".zgroup").exists():
        pytest.skip("store missing")
    result = subprocess.run(
        ["vcztools", "view", "-h", str(STORE)],
        capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stderr[-4000:]
    header = result.stdout
    assert header.startswith("##fileformat=VCF"), header[:200]
    assert "MONOALLELIC" in header
    for key, number in [("LAA", "2"), ("LAD", "3"), ("LPL", "6"), ("SB", "4")]:
        assert f'##FORMAT=<ID={key},Number={number},' in header, (
            f"{key} rendered with the wrong Number; check its trailing _ARRAY_DIMENSIONS name"
        )
    assert '##FORMAT=<ID=RNC,Number=2,Type=Character,' in header
    for key in ("AC", "AF"):
        assert f'##INFO=<ID={key},Number=A,' in header


def test_vcztools_output_parses_as_vcf():
    """A region view must survive bcftools, not merely exit 0."""
    if not (STORE / ".zgroup").exists():
        pytest.skip("store missing")
    import os
    import zarr as _zarr

    contig = str(_zarr.open_group(str(STORE), mode="r")["contig_id"][0])
    view = subprocess.run(
        ["vcztools", "view", "-r", f"{contig}:1-200000", str(STORE)],
        capture_output=True, text=True, timeout=300,
    )
    assert view.returncode == 0, view.stderr[-4000:]
    environment = {**os.environ, "LD_LIBRARY_PATH": "/usr/lib/x86_64-linux-gnu"}
    # `-Ou` is uncompressed BCF, which is still BGZF-wrapped binary, not text — capturing it
    # with text=True corrupts it and makes Python's stdout decode raise UnicodeDecodeError
    # regardless of whether the store is valid, so this half of the pipe must stay binary.
    checked = subprocess.run(
        ["bcftools", "view", "-Ou", "-"],
        input=view.stdout.encode(), capture_output=True, timeout=300, env=environment,
    )
    assert checked.returncode == 0, checked.stderr.decode(errors="replace")[-4000:]
