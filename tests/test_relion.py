"""Tests for the RELION class-distribution reader.

Fixtures are shaped like a real ``run_it025_model.star``: a ``data_model_general``
block of pairs, then ``data_model_classes`` as a ``loop_``, then the per-class
``data_model_class_N`` resolution tables that must **not** be mistaken for it.

The guard worth reading first is the 2-D refusal. A 2-D classification writes the
same block with the same field, and its fractions mean something else entirely,
so several tests below check that the refusal cannot be talked out of.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from wiggles_em.populations import WeightSource
from wiggles_em.relion import read_blocks, read_class_distribution

GENERAL = """
data_model_general

_rlnReferenceDimensionality {dim}
_rlnDataDimensionality 2
_rlnOriginalImageSize 128
_rlnNrClasses {n}
"""

CLASS_TABLE = """
data_model_classes

loop_
_rlnReferenceImage #1
_rlnClassDistribution #2
_rlnAccuracyRotations #3
_rlnEstimatedResolution #4
{rows}
"""

# The per-class resolution tables. Present in every real file, and named so that
# any prefix or substring match on "model_class" picks one up instead of the
# distribution table.
TRAILING = """
data_model_class_1

loop_
_rlnSpectralIndex #1
_rlnResolution #2
0 0.000000
1 0.007812
"""


def model_star(path, weights, *, dim=3, names=None, general=True, trailing=True):
    """A ``*_model.star`` carrying ``weights`` as its class distribution."""
    names = names or [f"run_it025_class{i + 1:03d}.mrc" for i in range(len(weights))]
    rows = "\n".join(
        f"{name} {w} 1.800000 8.500000" for name, w in zip(names, weights, strict=False)
    )
    text = ""
    if general:
        text += GENERAL.format(dim=dim, n=len(weights))
    text += CLASS_TABLE.format(rows=rows)
    if trailing:
        text += TRAILING
    path.write_text(text)
    return path


@pytest.fixture
def star(tmp_path):
    def _make(weights=(0.5, 0.3, 0.2), **kw):
        return model_star(tmp_path / "run_it025_model.star", weights, **kw)

    return _make


# -- the happy path ------------------------------------------------------------


def test_the_populations_come_back_in_file_order(star):
    """Index i is RELION's class i+1. Sorting here would repoint every index."""
    job = read_class_distribution(star((0.2, 0.5, 0.3)))
    assert job.populations.probabilities == pytest.approx((0.2, 0.5, 0.3))
    assert job.n_classes == 3


def test_the_source_is_declared_as_classification(star):
    """The label is the whole product of this module."""
    job = read_class_distribution(star())
    assert job.populations.source is WeightSource.THREE_D_CLASSIFICATION
    assert not job.populations.is_quantitative


def test_each_weight_is_traceable_to_its_map(star):
    job = read_class_distribution(star((0.6, 0.4)))
    assert job.references == ("run_it025_class001.mrc", "run_it025_class002.mrc")


def test_the_ranking_orders_by_population_without_reordering_the_weights(star):
    job = read_class_distribution(star((0.2, 0.5, 0.3)))
    assert job.ranking == (1, 2, 0)
    # The claim that matters: the weights themselves did not move.
    assert job.populations.probabilities == pytest.approx((0.2, 0.5, 0.3))


def test_a_tie_in_the_ranking_breaks_by_index(star):
    job = read_class_distribution(star((0.25, 0.5, 0.25)))
    assert job.ranking == (1, 0, 2)


def test_counts_are_normalised_and_the_total_is_kept(star):
    """RELION writes fractions, but a hand-made file may carry counts."""
    job = read_class_distribution(star((300.0, 100.0)))
    assert job.populations.probabilities == pytest.approx((0.75, 0.25))
    assert job.populations.raw_total == pytest.approx(400.0)
    assert "Normalised from a total of 400" in job.populations.banner()


# -- the 2-D refusal -----------------------------------------------------------


def test_a_2d_classification_is_refused(star):
    with pytest.raises(ValueError, match="2-D class averages"):
        read_class_distribution(star(dim=2))


def test_the_2d_refusal_says_what_to_use_instead(star):
    with pytest.raises(ValueError, match=r"_model\.star of a 3-D classification"):
        read_class_distribution(star(dim=2))


def test_a_declared_dimensionality_cannot_override_the_file(star):
    """Believing the caller over the file is how the category error gets in."""
    with pytest.raises(ValueError, match="The file wins"):
        read_class_distribution(star(dim=2), dimensionality=3)


def test_a_file_that_does_not_say_is_refused(star):
    with pytest.raises(ValueError, match="cannot be determined"):
        read_class_distribution(star(general=False))


def test_a_silent_file_can_be_declared_3d(star):
    job = read_class_distribution(star((0.7, 0.3), general=False), dimensionality=3)
    assert job.populations.probabilities == pytest.approx((0.7, 0.3))


def test_a_non_numeric_dimensionality_is_refused(tmp_path):
    path = model_star(tmp_path / "m.star", (0.5, 0.5), dim="three")
    with pytest.raises(ValueError, match="not a number"):
        read_class_distribution(path)


# -- the blocks ----------------------------------------------------------------


def test_the_per_class_tables_are_not_mistaken_for_the_distribution(star):
    """A real file's ordinary layout: the distribution table, then the per-class ones.

    **This test alone does not guard the exact match** — it passed when the
    lookup was mutated to `startswith("model_class")`, because a real file puts
    `data_model_classes` first and insertion order hands a loose match the right
    block anyway. Kept because it is the realistic layout; the guard is the test
    below.
    """
    job = read_class_distribution(star((0.5, 0.5)))
    assert job.n_classes == 2


def test_a_per_class_table_appearing_first_is_still_not_the_distribution(tmp_path):
    """The load-bearing version. `data_model_class_1` is a resolution table with no
    populations in it, and its name is a prefix of the block we want. Order it
    first and any substring or prefix match picks it up — so this file, unlike a
    RELION-written one, can tell an exact match from a loose one.
    """
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + TRAILING
        + CLASS_TABLE.format(rows="a.mrc 0.6 1.8 8.5\nb.mrc 0.4 1.8 8.5\n")
    )
    job = read_class_distribution(path)
    assert job.n_classes == 2
    assert job.populations.probabilities == pytest.approx((0.6, 0.4))
    assert job.references == ("a.mrc", "b.mrc")


def test_a_file_with_no_classes_block_is_refused(tmp_path):
    path = tmp_path / "not_a_model.star"
    path.write_text("data_optics\n\nloop_\n_rlnVoltage #1\n300.0\n")
    with pytest.raises(ValueError, match="no data_model_classes block"):
        read_class_distribution(path)


def test_the_refusal_lists_the_blocks_it_did_find(tmp_path):
    path = tmp_path / "not_a_model.star"
    path.write_text("data_optics\n\nloop_\n_rlnVoltage #1\n300.0\n")
    with pytest.raises(ValueError, match="Blocks found: optics"):
        read_class_distribution(path)


def test_a_missing_distribution_column_is_refused_by_name(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=1)
        + "\ndata_model_classes\n\nloop_\n_rlnReferenceImage #1\n_rlnEstimatedResolution #2\n"
        "a.mrc 8.5\n"
    )
    with pytest.raises(ValueError, match="no _rlnClassDistribution column"):
        read_class_distribution(path)


def test_an_empty_class_table_is_refused(tmp_path):
    path = model_star(tmp_path / "m.star", ())
    with pytest.raises(ValueError, match="no rows"):
        read_class_distribution(path)


# -- malformed rows ------------------------------------------------------------


def test_a_short_row_is_refused_rather_than_dropped(tmp_path):
    """Dropping it would renormalise the rest, changing every number reported."""
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2) + CLASS_TABLE.format(rows="a.mrc 0.5 1.8 8.5\nb.mrc 0.5 1.8\n")
    )
    with pytest.raises(ValueError, match="renormalise the rest"):
        read_class_distribution(path)


def test_a_non_numeric_weight_is_refused(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=1) + CLASS_TABLE.format(rows="a.mrc nan_but_worse 1.8 8.5\n")
    )
    with pytest.raises(ValueError, match="not a number"):
        read_class_distribution(path)


def test_a_negative_population_is_refused_by_the_model(star):
    """Populations.declare owns this; the reader must not normalise around it."""
    with pytest.raises(ValueError, match="negative"):
        read_class_distribution(star((0.8, -0.1)))


def test_a_quoted_reference_with_a_space_stays_one_column(tmp_path):
    """Splitting on whitespace alone would shift every field after the name."""
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + CLASS_TABLE.format(rows="'my job/class 1.mrc' 0.5 1.8 8.5\nb.mrc 0.5 1.8 8.5\n")
    )
    job = read_class_distribution(path)
    assert job.references[0] == "my job/class 1.mrc"
    assert job.populations.probabilities == pytest.approx((0.5, 0.5))


def test_comments_and_blank_lines_are_ignored(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(
        "# written by relion_refine\n\n"
        + GENERAL.format(dim=3, n=2)
        + CLASS_TABLE.format(rows="a.mrc 0.5 1.8 8.5\n\n# a stray note\nb.mrc 0.5 1.8 8.5\n")
    )
    job = read_class_distribution(path)
    assert job.n_classes == 2


# -- the report ----------------------------------------------------------------


def test_the_report_carries_the_bias_caveat(star):
    """The reason this module exists: the number without the label is misleading."""
    report = read_class_distribution(star()).report()
    # The banner prints the source's *value*, uppercased — "3D_CLASSIFICATION",
    # not the enum member's name.
    assert "Population source: 3D_CLASSIFICATION" in report
    assert "Biased under noise" in report
    assert "NOT QUANTITATIVE" in report


def test_the_report_says_which_sense_of_occupancy_it_means(star):
    report = read_class_distribution(star()).report()
    assert "STATE POPULATIONS" in report
    assert "not the per-atom occupancy column" in report


def test_the_report_ranks_the_classes_and_names_their_maps(star):
    report = read_class_distribution(star((0.2, 0.5, 0.3))).report()
    body = [line for line in report.splitlines() if "class " in line and "%" in line]
    assert "class 2" in body[0] and "50.00%" in body[0]
    assert "run_it025_class002.mrc" in body[0]
    assert "class 1" in body[2]


def test_the_report_says_when_no_map_can_be_named(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + "\ndata_model_classes\n\nloop_\n_rlnClassDistribution #1\n0.5\n0.5\n"
    )
    report = read_class_distribution(path).report()
    assert "cannot be traced to" in report


def test_the_report_notes_a_missing_uncertainty_rather_than_implying_precision(star):
    assert "No uncertainty was supplied" in read_class_distribution(star()).report()


# -- free energy, which needs a temperature and never invents one ---------------


def test_free_energies_need_a_temperature(star):
    job = read_class_distribution(star())
    with pytest.raises(ValueError, match="no temperature was declared"):
        job.populations.relative_free_energy()


def test_a_temperature_passes_through_to_the_model(star):
    job = read_class_distribution(star((0.5, 0.5)), temperature_k=277.0)
    assert job.populations.temperature_k == 277.0
    deltas = job.populations.relative_free_energy()
    assert deltas[0][0] == pytest.approx(0.0)
    assert deltas[1][0] == pytest.approx(0.0)


# -- the STAR parser itself ----------------------------------------------------


def test_pairs_and_loops_are_read_from_the_same_file():
    blocks = read_blocks(GENERAL.format(dim=3, n=2) + CLASS_TABLE.format(rows="a.mrc 0.5 1.8 8.5"))
    assert blocks["model_general"].pairs["_rlnReferenceDimensionality"] == "3"
    assert blocks["model_classes"].columns[1] == "_rlnClassDistribution"
    assert blocks["model_classes"].rows == (("a.mrc", "0.5", "1.8", "8.5"),)


def test_a_loop_column_number_does_not_set_the_column_order():
    """Position in the header fixes the order; `#N` is a comment on it."""
    blocks = read_blocks(
        "data_t\n\nloop_\n_second #2\n_first #1\nb a\n",
    )
    assert blocks["t"].columns == ("_second", "_first")
    assert blocks["t"].rows == (("b", "a"),)


# -- the dimensionality argument is now parsed, not assumed --------------------


def test_a_string_dimensionality_is_accepted(star):
    """The spelling a JSON or MCP tool call delivers. `resolved != 3` used to be
    True for "3", refusing a valid file with a message that named 3-D and then
    explained 2-D."""
    job = read_class_distribution(star((0.7, 0.3), general=False), dimensionality="3")
    assert job.populations.probabilities == pytest.approx((0.7, 0.3))


def test_a_float_dimensionality_is_accepted(star):
    job = read_class_distribution(star((0.7, 0.3), general=False), dimensionality=3.0)
    assert job.n_classes == 2


def test_a_non_integral_dimensionality_is_refused_not_rounded(tmp_path):
    """3.7 used to be rounded *into* the accepted value, admitting garbage
    through the check the module describes as impossible to talk out of."""
    path = model_star(tmp_path / "m.star", (0.5, 0.5), dim="3.7")
    with pytest.raises(ValueError, match="not a whole number"):
        read_class_distribution(path)


def test_an_infinite_dimensionality_is_refused_as_a_value_error(tmp_path):
    """int(float("inf")) raises OverflowError, which the guard did not catch, so
    it escaped the documented ValueError contract."""
    path = model_star(tmp_path / "m.star", (0.5, 0.5), dim="inf")
    with pytest.raises(ValueError, match="not a whole number"):
        read_class_distribution(path)


def test_a_boolean_dimensionality_is_refused(star):
    """True == 1 would otherwise make a boolean a dimensionality."""
    with pytest.raises(ValueError, match="boolean"):
        read_class_distribution(star((0.5, 0.5), general=False), dimensionality=True)


def test_a_dimensionality_that_is_neither_2_nor_3_gets_its_own_message(tmp_path):
    """The refusal used to deliver the 2-D explanation for any non-3 value, so a
    file stating 4 was told its populations were about 2-D class averages."""
    path = model_star(tmp_path / "m.star", (0.5, 0.5), dim=4)
    with pytest.raises(ValueError, match="neither 2 nor 3") as caught:
        read_class_distribution(path)
    assert "2-D class averages" not in str(caught.value)


# -- the class count RELION already wrote down --------------------------------


def test_a_short_class_table_is_caught_by_the_declared_count(tmp_path):
    """Two rows of 0.3 against _rlnNrClasses 3 used to come back as 50/50: a class
    gone, both survivors promoted to cover for it."""
    path = tmp_path / "m.star"
    path.write_text(GENERAL.format(dim=3, n=3) + CLASS_TABLE.format(rows="a.mrc 0.3 1.8 8.5"))
    with pytest.raises(ValueError, match="_rlnNrClasses = 3 but"):
        read_class_distribution(path)


def test_the_count_mismatch_says_what_it_would_have_done(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(GENERAL.format(dim=3, n=5) + CLASS_TABLE.format(rows="a.mrc 0.3 1.8 8.5"))
    with pytest.raises(ValueError, match="promote every one of them"):
        read_class_distribution(path)


def test_a_file_without_the_count_still_reads(star):
    """The cross-check is a guard, not a requirement."""
    assert read_class_distribution(star((0.5, 0.5), general=False), dimensionality=3).n_classes == 2


# -- the blocks, more strictly ------------------------------------------------


def test_a_repeated_block_is_refused_rather_than_silently_last_wins(tmp_path):
    """Returning the last of two used to be silent — the loose-block-match error
    in another costume."""
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + CLASS_TABLE.format(rows="a.mrc 0.9 1.8 8.5\nb.mrc 0.1 1.8 8.5")
        + CLASS_TABLE.format(rows="c.mrc 0.5 1.8 8.5\nd.mrc 0.5 1.8 8.5")
    )
    with pytest.raises(ValueError, match="appears more than once"):
        read_class_distribution(path)


def test_a_second_loop_in_one_block_is_refused(tmp_path):
    """It used to append its columns to the first loop's list, after which every
    row failed the length check with a message blaming the row."""
    path = tmp_path / "m.star"
    path.write_text(
        "data_t\n\nloop_\n_a #1\n1\n\nloop_\n_b #1\n2\n",
    )
    with pytest.raises(ValueError, match="more than one loop_"):
        read_blocks(path.read_text())


def test_a_column_index_without_a_space_is_still_stripped(tmp_path):
    """`_rlnClassDistribution#2` used to become the column *name*, and the file
    was refused as carrying no populations."""
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + "\ndata_model_classes\n\nloop_\n_rlnReferenceImage#1\n_rlnClassDistribution#2\n"
        "a.mrc 0.6\nb.mrc 0.4\n"
    )
    job = read_class_distribution(path)
    assert job.populations.probabilities == pytest.approx((0.6, 0.4))
    assert job.references == ("a.mrc", "b.mrc")


# -- references are parallel or absent, enforced at construction ---------------


def test_a_mismatched_reference_list_is_refused_at_construction():
    """The report used to carry a branch for this that the reader could never
    reach. A guard against a shape that cannot occur reads as protection."""
    from wiggles_em.populations import Populations
    from wiggles_em.relion import Classification

    pops = Populations.declare([0.5, 0.5], WeightSource.THREE_D_CLASSIFICATION)
    with pytest.raises(ValueError, match="must be parallel"):
        Classification(path=Path("x.star"), populations=pops, references=("only-one.mrc",))


# -- I3: a class with nothing in it is not an absent conformation --------------


def test_a_negligible_class_is_not_reported_as_zero_percent(tmp_path):
    """ "0.00%" is the numeric spelling of "this state does not occur"."""
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + CLASS_TABLE.format(rows="a.mrc 1e-9 1.8 8.5\nb.mrc 1.0 1.8 8.5")
    )
    report = read_class_distribution(path).report()
    # Checked on the negligible class's own line: "100.00%" for the other class
    # contains "0.00%" as a substring, so a report-wide search proves nothing.
    line = next(ln for ln in report.splitlines() if ln.strip().startswith("class 1"))
    assert "0.00%" not in line
    assert "< 0.01%" in line


def test_a_negligible_class_carries_the_not_absent_caveat(tmp_path):
    path = tmp_path / "m.star"
    path.write_text(
        GENERAL.format(dim=3, n=2)
        + CLASS_TABLE.format(rows="a.mrc 1e-9 1.8 8.5\nb.mrc 1.0 1.8 8.5")
    )
    report = read_class_distribution(path).report()
    assert "not a finding" in report
    assert "look identical" in report


def test_an_ordinary_report_carries_no_negligible_caveat(star):
    assert "too little of the data" not in read_class_distribution(star()).report()
