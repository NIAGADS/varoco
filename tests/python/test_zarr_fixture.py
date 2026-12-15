"""Proves our hand-written Zarr v2 bytes are what numcodecs and zarr-python expect.

Our own reader could never catch a shared misencoding, so a third-party reader is the only
real conformance evidence. Run first:
    cargo test -p glnexus-zarr --test write_fixture_store
"""
import math
import pathlib

import numpy as np
import pytest
import zarr

ROOT = pathlib.Path(__file__).resolve().parents[2] / "target" / "vcz_fixture_store"


@pytest.fixture(scope="module")
def group():
    if not (ROOT / ".zgroup").exists():
        pytest.skip(
            f"{ROOT} missing; run "
            "`cargo test -p glnexus-zarr --test write_fixture_store` first"
        )
    return zarr.open_group(str(ROOT), mode="r")


def test_root_attributes(group):
    assert group.attrs["vcf_zarr_version"] == "0.5"


def test_int32_array_is_trimmed_to_shape_across_padded_chunks(group):
    counts = group["counts"][:]
    assert counts.shape == (4, 3)
    assert counts.dtype == np.dtype("<i4")
    np.testing.assert_array_equal(counts, np.arange(12, dtype="<i4").reshape(4, 3))


def test_bool_float_and_missing_sentinel(group):
    np.testing.assert_array_equal(group["flags"][:], np.array([True, False, True, False]))
    quality = group["quality"][:]
    assert quality[0] == pytest.approx(12.5)
    assert math.isnan(quality[1])
    assert quality[1].view(np.uint32) == 0x7F800001


def test_char_and_string_arrays(group):
    np.testing.assert_array_equal(group["letters"][:], np.array(["A", ".", "Z"], dtype="<U1"))
    assert list(group["names"][:]) == ["alpha", "", "gamma"]


def test_int64_array(group):
    np.testing.assert_array_equal(group["lengths"][:], np.array([64444167, 1], dtype="<i8"))


def test_array_dimensions_attribute_is_present(group):
    assert group["counts"].attrs["_ARRAY_DIMENSIONS"] == ["variants", "samples"]
