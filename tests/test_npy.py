"""Tests for the shared ``.npy`` parser.

This module exists because there were two parsers and every format defect had to
be fixed in both. So the tests that matter here are the ones that used to have to
be written twice: truncation, a malformed header, and the difference between a
structured array and an object array.

Everything must raise :class:`ValueError`. ``struct`` raises ``struct.error``,
which is **not** a ``ValueError`` subclass, so a truncated file used to escape
every caller's documented contract as a traceback about buffer sizes.
"""

from __future__ import annotations

import struct

import pytest

from tests.conftest import dims_of, write_npy
from wiggles_em import npy

CS_DTYPE = [("uid", "<u8"), ("alignments3D/class", "<u4")]


def header_only(path, *, descr="<f8", shape=(4,)):
    """A valid header promising values, with no body at all.

    The point of the fixture: ``read_header`` must succeed on this. If it needed
    the body it could not refuse a multi-gigabyte cryoSPARC file on its header,
    which is the whole reason the split exists.
    """
    return write_npy(path, descr=descr, shape=shape, truncate_body=True)


# -- the header is enough ------------------------------------------------------


def test_a_header_parses_without_reading_the_body(tmp_path):
    header = npy.read_header(header_only(tmp_path / "big.npy", shape=(1_000_000,)))
    assert header.shape == (1_000_000,)
    assert header.count == 1_000_000
    assert header.ndim == 1


def test_the_body_offset_is_where_the_values_start(tmp_path):
    path = write_npy(tmp_path / "a.npy", [1.0, 2.0])
    header = npy.read_header(path)
    assert header.body_offset == len(path.read_bytes()) - 2 * 8


def test_the_helper_aligns_the_header_the_way_numpy_does(tmp_path):
    """numpy pads so `magic + version + header_len + header` is a multiple of 64,
    with the closing newline counted inside it. The helper used to align before
    adding the newline, leaving every fixture one byte out — so a reader that
    found the body by rounding up to the next 64-byte boundary would have passed
    this suite and failed on every real file."""
    for values in ([1.0], [1.0] * 7, [1.0] * 40):
        raw = write_npy(tmp_path / "a.npy", values).read_bytes()
        (header_len,) = struct.unpack("<H", raw[8:10])
        assert (10 + header_len) % 64 == 0
        assert raw[10 + header_len - 1 : 10 + header_len] == b"\n"


def test_count_multiplies_every_dimension(tmp_path):
    header = npy.read_header(header_only(tmp_path / "g.npy", shape=(2, 3, 4)))
    assert header.count == 24
    assert header.ndim == 3


# -- truncation, which must never be a struct.error ----------------------------


def test_struct_error_is_not_a_value_error():
    """The premise. If this ever changes, several guards here become redundant
    rather than wrong — but a caller catching ValueError is relying on it."""
    assert not issubclass(struct.error, ValueError)


def test_a_file_ending_before_the_header_length_is_refused(tmp_path):
    path = tmp_path / "stub.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00")
    with pytest.raises(ValueError, match="truncated"):
        npy.read_header(path)


def test_a_file_ending_inside_the_header_is_refused(tmp_path):
    path = tmp_path / "part.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", 118) + b"{'descr': '<f8',")
    with pytest.raises(ValueError, match="truncated"):
        npy.read_header(path)


def test_a_body_shorter_than_the_header_promises_is_refused(tmp_path):
    path = write_npy(tmp_path / "short.npy", [1.0, 2.0], shape=(4,), truncate_body=True)
    header = npy.read_header(path)
    with pytest.raises(ValueError, match="promises 4 value"):
        npy.read_values(header)


def test_the_truncation_refusal_says_reading_what_is_there_would_drop_the_rest(tmp_path):
    path = write_npy(tmp_path / "short.npy", [1.0], shape=(3,), truncate_body=True)
    with pytest.raises(ValueError, match="silently drop the rest"):
        npy.read_values(npy.read_header(path))


# -- malformed vs dangerous ----------------------------------------------------


def test_an_object_array_is_refused_as_a_pickling_hazard(tmp_path):
    path = write_npy(tmp_path / "obj.npy", descr="|O", shape=(2,))
    with pytest.raises(ValueError, match="unpickling runs whatever code"):
        npy.read_header(path)


def test_a_structured_array_is_refused_as_needing_a_column(tmp_path):
    path = write_npy(tmp_path / "particles.cs", descr=CS_DTYPE, shape=(2,))
    with pytest.raises(ValueError, match="structured array with named columns") as caught:
        npy.read_header(path)
    assert "alignments3D/class" in str(caught.value)
    assert "unpickling" not in str(caught.value)


def test_a_header_with_no_descr_is_malformed_not_dangerous(tmp_path):
    """The residual arm of the same misdiagnosis. A header missing `descr` used to
    be reported as holding Python objects, sending the reader after a security
    problem that is not there."""
    body = "{'fortran_order': False, 'shape': (2,), }"
    body += " " * ((-(10 + len(body) + 1)) % 64) + "\n"
    path = tmp_path / "nodescr.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", len(body)) + body.encode())
    with pytest.raises(ValueError, match="malformed rather than dangerous") as caught:
        npy.read_header(path)
    assert "unpickling" not in str(caught.value)


def test_a_header_that_is_not_a_dict_is_refused(tmp_path):
    body = "[1, 2, 3]"
    body += " " * ((-(10 + len(body) + 1)) % 64) + "\n"
    path = tmp_path / "list.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", len(body)) + body.encode())
    with pytest.raises(ValueError, match="not a dict"):
        npy.read_header(path)


def test_an_unparseable_header_is_refused(tmp_path):
    body = "{'descr': <<<}"
    body += " " * ((-(10 + len(body) + 1)) % 64) + "\n"
    path = tmp_path / "junk.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", len(body)) + body.encode())
    with pytest.raises(ValueError, match="unreadable header"):
        npy.read_header(path)


def test_a_non_npy_file_is_refused(tmp_path):
    path = tmp_path / "x.npy"
    path.write_bytes(b"not numpy at all")
    with pytest.raises(ValueError, match=r"not a \.npy file"):
        npy.read_header(path)


def test_fortran_order_is_refused_by_name(tmp_path):
    body = "{'descr': '<f8', 'fortran_order': True, 'shape': (2, 2), }"
    body += " " * ((-(10 + len(body) + 1)) % 64) + "\n"
    path = tmp_path / "f.npy"
    path.write_bytes(
        b"\x93NUMPY\x01\x00" + struct.pack("<H", len(body)) + body.encode() + b"\x00" * 32
    )
    with pytest.raises(ValueError, match="Fortran-ordered"):
        npy.read_header(path)


def test_an_unsupported_dtype_is_named(tmp_path):
    path = write_npy(tmp_path / "be.npy", descr=">f8", shape=(2,))
    with pytest.raises(ValueError, match="unsupported layout"):
        npy.read_header(path)


def test_a_shape_that_is_not_a_tuple_of_sizes_is_refused(tmp_path):
    body = "{'descr': '<f8', 'fortran_order': False, 'shape': 'four', }"
    body += " " * ((-(10 + len(body) + 1)) % 64) + "\n"
    path = tmp_path / "s.npy"
    path.write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", len(body)) + body.encode())
    with pytest.raises(ValueError, match="not a tuple of sizes"):
        npy.read_header(path)


def test_a_missing_file_raises_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError):
        npy.read_header(tmp_path / "absent.npy")


# -- values --------------------------------------------------------------------


def test_values_come_back_flat_in_c_order(tmp_path):
    path = write_npy(tmp_path / "g.npy", [1.0, 2.0, 3.0, 4.0], shape=(2, 2))
    assert npy.read_values(npy.read_header(path)) == [1.0, 2.0, 3.0, 4.0]


def test_every_supported_dtype_round_trips(tmp_path):
    for descr, values in (
        ("<f4", [1.5, 2.5]),
        ("<f8", [1.5, 2.5]),
        ("<i4", [3, 4]),
        ("<i8", [5, 6]),
    ):
        path = write_npy(tmp_path / f"{descr[1:]}.npy", values, descr=descr)
        assert npy.read_values(npy.read_header(path)) == pytest.approx([float(v) for v in values])


def test_an_empty_array_reads_as_no_values(tmp_path):
    path = write_npy(tmp_path / "empty.npy", [], shape=(0,))
    assert npy.read_values(npy.read_header(path)) == []


# -- the field-name helper -----------------------------------------------------


def test_field_names_lists_the_columns():
    assert npy.field_names(CS_DTYPE) == "uid, alignments3D/class"


def test_field_names_truncates_a_wide_dtype():
    wide = [(f"f{i}", "<f4") for i in range(20)]
    assert npy.field_names(wide).endswith("… 14 more")


def test_dims_of_keeps_numpys_one_dimensional_comma():
    assert dims_of((3,)) == "3,"
    assert dims_of((2, 3)) == "2, 3"


def test_a_file_of_nothing_but_the_magic_is_refused(tmp_path):
    """The narrowest truncation, and the only input the `len(head) < 10` guard is
    load-bearing for.

    An 8-byte stub is caught by the *next* check, so the original test for this
    passed with the guard removed — necessity, not sufficiency, again. At exactly
    six bytes `head[6]` is out of range and, without the guard, raises
    `IndexError`: not a `ValueError`, so it escapes every caller's contract the
    same way `struct.error` did.
    """
    path = tmp_path / "magic.npy"
    path.write_bytes(b"\x93NUMPY")
    with pytest.raises(ValueError, match="truncated"):
        npy.read_header(path)
