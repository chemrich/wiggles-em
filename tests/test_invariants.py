"""The SPEC invariants, asserted across the whole tier rather than per tool.

Each tier-3 module tests its own behaviour. This file tests the three claims
that have to hold no matter which tool produced the text, because an invariant
enforced in one function and forgotten in the next is not an invariant.

**I1** — every volume readout states provenance.
**I2** — no latent rendering goes out without its method and that method's caveat.
**I3** — no output turns a gap into an absence.

The parametrisation is deliberately over *reports*, not over functions: what
these invariants constrain is what the package says to a user.
"""

from __future__ import annotations

import pytest
from conftest import make_atoms, render
from test_mapinfo import write_map

from wiggles_em.composition import composition_view
from wiggles_em.deformation import deformation_view
from wiggles_em.heterogeneity import forget_ensemble, load_ensemble
from wiggles_em.latent import contains_absence_claim, latent_traverse_view
from wiggles_em.port import FakePort
from wiggles_em.scene import Scatter, Sense

ROWS = [
    # One partial occupancy so occupancy_view takes its real path rather than
    # the "everything is fully occupied, nothing to show" shortcut.
    ("A", "1", "ALA", "CA", "", 0.5, 20.0),
    ("A", "2", "GLY", "CA", "", 1.0, 30.0),
    ("A", "3", "SER", "CA", "", 1.0, 40.0),
]


@pytest.fixture(autouse=True)
def _clean():
    forget_ensemble()
    yield
    forget_ensemble()


def _ensemble(tmp_path, name, *, marker="z.pkl", rms=(0.5, 0.8, 1.2)):
    root = tmp_path / name
    root.mkdir()
    if marker:
        (root / marker).write_text("x")
    for i, r in enumerate(rms, start=1):
        write_map(root, f"vol_{i}.mrc", rms=r, dmean=0.0)
    names = [f"{name}_f{i:02d}" for i in range(1, len(rms) + 1)]
    load_ensemble(FakePort({"get_names": names}), root, name)
    return FakePort({"get_names": names}), name


def _all_tier3_results(tmp_path) -> dict[str, tuple]:
    """One (report, scene) from every tier-3 view, including its refusals."""
    _, name = _ensemble(tmp_path, "ens")
    _, unknown_name = _ensemble(tmp_path, "bare", marker=None)
    table = {"chain A": 0.2, "chain B": 1.0}
    start = [(0.0, float(i), 0.0) for i in range(len(ROWS))]
    end = [(float(i), float(i), 0.0) for i in range(len(ROWS))]
    atoms = make_atoms(ROWS)

    return {
        # load_ensemble is a loader, not a view — it reads back to confirm the
        # objects arrived, so it keeps taking a port and returns a report only.
        "load_ensemble": (
            load_ensemble(
                FakePort({"get_names": [f"ens2_f{i:02d}" for i in (1, 2, 3)]}),
                (tmp_path / "ens"),
                "ens2",
            ),
            None,
        ),
        "latent_traverse_view": latent_traverse_view(name),
        "latent_traverse_view/refused": latent_traverse_view(unknown_name),
        "deformation_view": deformation_view(
            atoms, start, end, "obj", 2, start_state=1, end_state=2
        ),
        "deformation_view/no_arrows": deformation_view(
            atoms, start, end, "obj", 2, start_state=1, end_state=2, arrows=False
        ),
        "composition_view": composition_view("obj", table, lambda sel: 10),
    }


def _all_tier3_reports(tmp_path) -> dict[str, str]:
    """Just the reports, for the invariants that are claims about the prose."""
    return {
        label: (result[0] if isinstance(result, tuple) else result)
        for label, result in _all_tier3_results(tmp_path).items()
    }


# ── I3: a gap is not an absence ──────────────────────────────────────────────


def test_no_tier3_report_contains_an_absence_claim(tmp_path):
    """The invariant is about what the package says, so it is asserted over
    every report the tier can produce — refusals included, since a refusal is
    still text a user reads."""
    offenders = {
        label: contains_absence_claim(report)
        for label, report in _all_tier3_reports(tmp_path).items()
        if contains_absence_claim(report)
    }
    assert not offenders, f"I3 breached: {offenders}"


def test_the_detector_would_catch_a_breach_if_one_were_introduced(tmp_path):
    """Guards the guard. A detector that never fires proves nothing about the
    reports it is pointed at."""
    reports = _all_tier3_reports(tmp_path)
    doctored = reports["latent_traverse_view"] + "\n  This region is unvisited."
    assert contains_absence_claim(doctored) == "unvisited"


# ── I2: no unlabelled latent rendering ───────────────────────────────────────


def test_every_rendered_latent_view_names_its_method(tmp_path):
    _, name = _ensemble(tmp_path, "ens")
    report, _ = latent_traverse_view(name)
    assert "cryoDRGN" in report


def test_a_latent_view_without_a_method_renders_nothing(tmp_path):
    port, name = _ensemble(tmp_path, "bare", marker=None)
    d = render(latent_traverse_view(name), port=port)

    assert "REFUSED" in d.report
    # The strongest form of the invariant: the scene the view returned draws
    # nothing at all. Asserting on the command log could only ever say that
    # this particular lowering issued nothing.
    assert not d.scene.draws, d.scene
    assert not d.port.calls("isosurface"), d.port.call_log
    assert not d.port.calls("mset"), d.port.call_log


def test_no_view_anywhere_emits_a_latent_scatter(tmp_path):
    """I2 stated positively: Scatter exists so this test can name it.

    Heterogeneity methods recover motion well, while turning latent coordinates
    into population counts is the step that most often fails under noise (via
    the base-rate fallacy), so the rendering users most want from latent space
    is the one the evidence says is most often wrong. FakeBackend refuses a
    Scatter outright, so this holds however a view is later changed.
    """
    for label, result in _all_tier3_results(tmp_path).items():
        if not isinstance(result, tuple) or result[1] is None:
            continue
        _, scene = result
        assert not scene.has(Scatter), f"{label} emitted a latent scatter"


# ── I1: provenance is never dropped ──────────────────────────────────────────


def test_every_volume_report_states_provenance(tmp_path):
    volume_reports = {
        label: report
        for label, report in _all_tier3_reports(tmp_path).items()
        if label.startswith(("load_ensemble", "latent_traverse_view")) and "REFUSED" not in report
    }
    assert volume_reports, "the fixture should produce at least one volume report"

    for label, report in volume_reports.items():
        assert "Provenance:" in report, f"{label} dropped the provenance banner"


# ── the sense split, across both tools that touch occupancy ──────────────────


def test_both_occupancy_tools_name_their_sense(tmp_path):
    """The compendium's single most important design decision: a legend that
    quietly omits which sense it means makes the two tools interchangeable,
    and they are not."""
    from wiggles_em.occupancy import occupancy_view

    sense1, scene1 = occupancy_view(make_atoms(ROWS), "obj")
    sense2, scene2 = composition_view("obj", {"chain A": 0.4}, lambda sel: 10)

    # Each report must *declare* its own sense, not merely mention the word.
    assert "Occupancy shown is SENSE 1" in sense1
    assert "THIS IS OCCUPANCY IN SENSE 2" in sense2

    # And each must disclaim the other's quantity by name, which is the part
    # that makes the declaration useful — "sense 1" means nothing to a reader
    # who does not already know there are two.
    assert "NOT compositional occupancy" in sense1
    assert "NOT the per-atom crystallographic occupancy q" in sense2

    # And as values, so the two can be told apart without reading the prose.
    assert {legend.sense for legend in scene1.legends} == {Sense.ATOM_OCCUPANCY}
    assert {legend.sense for legend in scene2.legends} == {Sense.PARTICLE_COMPOSITION}


# ── I3, extended: the population reports ─────────────────────────────────────
#
# `_all_tier3_reports` enumerates tier-3 *views*, so the population readers were
# outside the sweep entirely — and `contains_absence_claim`'s own docstring says
# it is public "so the invariant can be asserted over any report this package
# grows later". These are that later.


def _all_population_reports(tmp_path) -> dict[str, str]:
    """Every report surface the population readers can produce, refusals aside.

    Includes the awkward shapes on purpose: a class holding essentially nothing,
    and a job with no stable states — both cases where a report is most tempted
    to say a state is not there.
    """
    from wiggles_em.recovar import read_density_job
    from wiggles_em.relion import read_class_distribution

    star = tmp_path / "run_it025_model.star"
    star.write_text(
        "\ndata_model_general\n\n_rlnReferenceDimensionality 3\n_rlnNrClasses 3\n"
        "\ndata_model_classes\n\nloop_\n_rlnReferenceImage #1\n_rlnClassDistribution #2\n"
        "a.mrc 0.7\nb.mrc 0.3\nc.mrc 1e-9\n"
    )
    empty = tmp_path / "bare_job"
    empty.mkdir()

    return {
        "read_class_distribution": read_class_distribution(star).report(),
        "read_class_distribution/banner": read_class_distribution(star).populations.banner(),
        "read_density_job/no states": read_density_job(empty).report(),
        "read_density_job/missing dir": read_density_job(tmp_path / "absent").report(),
    }


def test_no_population_report_contains_an_absence_claim(tmp_path):
    offenders = {
        label: contains_absence_claim(report)
        for label, report in _all_population_reports(tmp_path).items()
        if contains_absence_claim(report)
    }
    assert not offenders, f"I3 breached: {offenders}"


def test_the_detector_fires_on_a_doctored_population_report(tmp_path):
    """Guards the guard, as above: a sweep whose detector never fires over these
    particular strings proves nothing about them."""
    doctored = _all_population_reports(tmp_path)["read_class_distribution"]
    # A phrase the detector actually knows. "not present in the sample" is not in
    # ABSENCE_CLAIMS, and using it here would have made this guard vacuous while
    # looking like the strongest test in the file.
    doctored += "\n  That class is unpopulated."
    assert contains_absence_claim(doctored) == "unpopulated"
