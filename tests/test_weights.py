"""Tests for the generic weight reader.

The claim under test is that a weight vector is the same list of floats whatever
produced it, so the reader is method-agnostic and the *label* is the content.
Two consequences get their own tests: an undeclared source must come back
``UNKNOWN`` rather than something plausible, and anything method-specific — like
RECOVAR's "that array is probably the density grid" hint — must come from the
caller and not from here.
"""

from __future__ import annotations

import pytest

from tests.conftest import write_npy
from wiggles_em.populations import WeightSource
from wiggles_em.recovar import read_deconvolved_weights
from wiggles_em.weights import read_float_rows, read_npy_1d, read_weights


def text_weights(tmp_path, *values, name="w.txt"):
    path = tmp_path / name
    path.write_text("\n".join(str(v) for v in values) + "\n")
    return path


# -- the label -----------------------------------------------------------------


def test_an_undeclared_source_comes_back_unknown(tmp_path):
    """Not a middle ground and not a guess. A file carries no provenance."""
    pops = read_weights(text_weights(tmp_path, 0.6, 0.4))
    assert pops.source is WeightSource.UNKNOWN
    assert not pops.is_quantitative


def test_an_undeclared_source_says_so_loudly(tmp_path):
    banner = read_weights(text_weights(tmp_path, 0.6, 0.4)).banner()
    assert "NOT DECLARED" in banner
    assert "unusable for any quantitative claim" in banner


def test_a_declared_source_is_carried(tmp_path):
    pops = read_weights(text_weights(tmp_path, 0.6, 0.4), WeightSource.ENSEMBLE_REWEIGHTED)
    assert pops.source is WeightSource.ENSEMBLE_REWEIGHTED
    assert pops.is_quantitative


def test_nothing_inspects_the_values_to_decide_the_source(tmp_path):
    """The same numbers, two labels. The file cannot tell them apart, so the
    caller must, and the reader must not pretend to."""
    path = text_weights(tmp_path, 0.5, 0.3, 0.2)
    a = read_weights(path, WeightSource.LATENT_HISTOGRAM)
    b = read_weights(path, WeightSource.DECONVOLVED)
    assert a.probabilities == b.probabilities
    assert a.is_quantitative is False
    assert b.is_quantitative is True


# -- what it reads -------------------------------------------------------------


def test_a_text_file_of_one_weight_per_line(tmp_path):
    pops = read_weights(text_weights(tmp_path, 3.0, 1.0))
    assert pops.probabilities == pytest.approx((0.75, 0.25))
    assert pops.raw_total == pytest.approx(4.0)


def test_a_1d_npy(tmp_path):
    pops = read_weights(write_npy(tmp_path / "w.npy", [1.0, 1.0, 2.0]))
    assert pops.probabilities == pytest.approx((0.25, 0.25, 0.5))


def test_a_float32_npy(tmp_path):
    pops = read_weights(write_npy(tmp_path / "w.npy", [0.5, 0.5], descr="<f4"))
    assert pops.probabilities == pytest.approx((0.5, 0.5))


def test_an_integer_npy_of_counts(tmp_path):
    """Counts are the natural form for an assignment tally."""
    pops = read_weights(
        write_npy(tmp_path / "w.npy", [30, 10], descr="<i8"),
        WeightSource.HARD_ASSIGNMENT,
    )
    assert pops.probabilities == pytest.approx((0.75, 0.25))
    assert pops.raw_total == pytest.approx(40.0)


def test_comments_and_blank_lines_are_ignored(tmp_path):
    path = tmp_path / "w.txt"
    path.write_text("# exported 2026-08-17\n\n0.6\n\n0.4\n")
    assert read_weights(path).n_states == 2


def test_uncertainty_and_temperature_reach_the_model(tmp_path):
    pops = read_weights(
        text_weights(tmp_path, 0.98, 0.02),
        WeightSource.ENSEMBLE_REWEIGHTED,
        uncertainty=[0.02, 0.02],
        temperature_k=277.0,
    )
    assert pops.temperature_k == 277.0
    assert pops.uncertainty is not None
    # The rare state sits at p = 0.02 with sigma = 0.02, so sigma has reached p
    # and the upper bound ceases to exist — the asymmetry this model exists for.
    # A smaller sigma keeps a finite bound, which is why the numbers are equal
    # here rather than merely close.
    delta_g, minus, plus = pops.relative_free_energy()[1]
    assert plus is None
    assert minus is not None and minus > 0
    assert delta_g > 0


# -- what it refuses -----------------------------------------------------------


def test_an_empty_file_is_refused(tmp_path):
    path = tmp_path / "w.txt"
    path.write_text("# nothing but a comment\n")
    with pytest.raises(ValueError, match="no weights found"):
        read_weights(path)


def test_a_multidimensional_npy_is_refused_rather_than_flattened(tmp_path):
    path = write_npy(tmp_path / "grid.npy", [1.0, 2.0, 3.0, 4.0], shape=(2, 2))
    with pytest.raises(ValueError, match="one-dimensional"):
        read_weights(path)


def test_a_multi_column_text_file_is_refused(tmp_path):
    path = tmp_path / "grid.txt"
    path.write_text("1.0 2.0\n3.0 4.0\n")
    with pytest.raises(ValueError, match="one weight per state"):
        read_weights(path)


def test_an_object_array_is_refused_rather_than_unpickled(tmp_path):
    path = write_npy(tmp_path / "obj.npy", descr="|O", shape=(2,))
    with pytest.raises(ValueError, match="unpickling runs whatever code"):
        read_weights(path)


def test_a_file_named_npy_that_is_not_one_is_refused(tmp_path):
    path = tmp_path / "w.npy"
    path.write_bytes(b"0.5\n0.5\n")
    with pytest.raises(ValueError, match=r"not a \.npy file"):
        read_weights(path)


def test_a_negative_weight_is_refused_by_the_model(tmp_path):
    with pytest.raises(ValueError, match="negative"):
        read_weights(text_weights(tmp_path, 0.8, -0.1))


# -- the method-specific hint stays method-specific ----------------------------
#
# These two are a pair, and neither is worth much alone. Together they say the
# hint is plumbed *and* that it does not leak into the generic reader.


def test_the_generic_reader_offers_no_method_specific_hint(tmp_path):
    """A classification user's 2-D array is not a density grid, and telling them
    to integrate over a basin would send them somewhere that does not exist."""
    path = write_npy(tmp_path / "grid.npy", [1.0, 2.0, 3.0, 4.0], shape=(2, 2))
    with pytest.raises(ValueError) as caught:
        read_weights(path)
    assert "basin" not in str(caught.value)


def test_the_recovar_door_does_offer_it(tmp_path):
    """The same refusal, through RECOVAR's door, names the step still owed."""
    path = write_npy(tmp_path / "grid.npy", [1.0, 2.0, 3.0, 4.0], shape=(2, 2))
    with pytest.raises(ValueError, match="integrating over each state's basin"):
        read_deconvolved_weights(path)


def test_the_recovar_door_still_labels_its_weights_deconvolved(tmp_path):
    pops = read_deconvolved_weights(write_npy(tmp_path / "w.npy", [3.0, 1.0]))
    assert pops.source is WeightSource.DECONVOLVED
    assert pops.probabilities == pytest.approx((0.75, 0.25))


def test_a_custom_hint_reaches_the_text_refusal_too(tmp_path):
    """Both refusals take it, so a method-specific door reads the same either way."""
    path = tmp_path / "grid.txt"
    path.write_text("1.0 2.0\n")
    with pytest.raises(ValueError, match="a likelihood matrix perhaps"):
        read_weights(path, multidimensional_hint=" a likelihood matrix perhaps.")


# -- the low-level readers -----------------------------------------------------


def test_float_rows_accepts_commas_and_tabs():
    assert read_float_rows("1.0,2.0\n3.0\t4.0\n") == [[1.0, 2.0], [3.0, 4.0]]


def test_float_rows_skips_a_header_line():
    assert read_float_rows("state weight\n0.6\n0.4\n") == [[0.6], [0.4]]


def test_npy_1d_reads_without_the_populations_layer(tmp_path):
    assert read_npy_1d(write_npy(tmp_path / "w.npy", [1.5, 2.5])) == [1.5, 2.5]


def test_an_unsupported_npy_layout_is_named(tmp_path):
    path = write_npy(tmp_path / "w.npy", descr=">f8", shape=(2,))
    with pytest.raises(ValueError, match="unsupported layout"):
        read_npy_1d(path)


# -- structured arrays, i.e. cryoSPARC .cs -------------------------------------
#
# `.cs` is np.save of a *structured* array, so its `descr` is a list of
# (name, format) pairs rather than a dtype string. That used to fall through to
# the object-array branch and tell the user their file needed unpickling, which
# is false and sends them looking for a security problem instead of a column.

CS_DTYPE = [
    ["uid", "<u8"],
    ["alignments3D/class", "<u4"],
    ["alignments3D/class_posterior", "<f4"],
]


def test_a_structured_array_is_not_reported_as_needing_unpickling(tmp_path):
    path = write_npy(tmp_path / "particles.cs", descr=CS_DTYPE, shape=(2,))
    with pytest.raises(ValueError) as caught:
        read_weights(path)
    assert "unpickling" not in str(caught.value)


def test_a_structured_array_is_named_as_one_and_its_columns_listed(tmp_path):
    """A caller who can see the columns can pick the one they meant."""
    path = write_npy(tmp_path / "particles.cs", descr=CS_DTYPE, shape=(2,))
    with pytest.raises(ValueError, match="structured array with named columns") as caught:
        read_weights(path)
    assert "alignments3D/class" in str(caught.value)


def test_the_structured_refusal_mentions_the_non_numpy_cs_format(tmp_path):
    """cryoSPARC's newest .cs format is not numpy-readable at all, so a file that
    fails even to parse is a different problem with the same cause."""
    path = write_npy(tmp_path / "particles.cs", descr=CS_DTYPE, shape=(2,))
    with pytest.raises(ValueError, match="cryosparc-tools"):
        read_weights(path)


def test_many_columns_are_truncated_rather_than_dumped(tmp_path):
    descr = [[f"f{i}", "<f4"] for i in range(20)]
    path = write_npy(tmp_path / "wide.cs", descr=descr, shape=(1,))
    with pytest.raises(ValueError, match="14 more"):
        read_weights(path)


def test_a_cs_file_reaches_the_npy_reader_despite_its_suffix(tmp_path):
    """Dispatch is on the file's magic bytes, not its name. Suffix dispatch sent a
    `.cs` down the text path and refused it as "no weights found" — true, useless,
    and it hid the refusal that says what to do."""
    path = write_npy(tmp_path / "particles.cs", descr=CS_DTYPE, shape=(2,))
    with pytest.raises(ValueError, match="structured array with named columns"):
        read_weights(path)


def test_a_1d_npy_under_any_name_still_reads(tmp_path):
    pops = read_weights(write_npy(tmp_path / "weights.dat", [1.0, 3.0]))
    assert pops.probabilities == pytest.approx((0.25, 0.75))


def test_a_name_that_disagrees_with_the_contents_is_reported(tmp_path):
    """Reading it as text would have worked and been a surprise."""
    path = tmp_path / "w.npy"
    path.write_bytes(b"0.5\n0.5\n")
    with pytest.raises(ValueError, match="name and the contents disagree"):
        read_weights(path)


# -- a corrupt row is not a header ---------------------------------------------
#
# read_float_rows used to drop any unparseable line, so `0.6 / 0.4 / N/A` came
# back as two states summing to exactly 1.0 with the third gone and the
# survivors renormalised. relion.py refuses that case by name; this path did the
# opposite on identical input.


def test_a_corrupt_row_is_refused_rather_than_dropped(tmp_path):
    path = tmp_path / "w.txt"
    path.write_text("0.6\n0.4\nN/A\n")
    with pytest.raises(ValueError, match="renormalise every other one"):
        read_weights(path)


def test_the_corrupt_row_refusal_names_the_line_and_its_contents(tmp_path):
    path = tmp_path / "w.txt"
    path.write_text("0.6\n0.4\nN/A\n")
    with pytest.raises(ValueError, match=r"line 3 does not parse.*'N/A'"):
        read_weights(path)


def test_a_leading_header_line_is_still_a_header(tmp_path):
    """The tolerance that has to survive: a label row before any data is fine."""
    path = tmp_path / "w.txt"
    path.write_text("state weight\n0.6\n0.4\n")
    assert read_weights(path).n_states == 2


def test_a_truncated_npy_raises_value_error_not_struct_error(tmp_path):
    """read_weights documents `Raises: ValueError`, and struct.error is not one."""
    path = write_npy(tmp_path / "w.npy", [1.0], shape=(4,), truncate_body=True)
    with pytest.raises(ValueError, match="truncated"):
        read_weights(path)
