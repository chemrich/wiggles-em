"""Wiggles: cryo-EM heterogeneity, occupancy and resolution views.

Fourteen views for the things a structure viewer usually throws away — partial
occupancy, alternate conformations, ensemble spread, published Q-scores, map
geometry, the per-voxel resolution field, and the latent spaces of
heterogeneity methods. Each one exists because a plausible-looking render was
hiding something a user needed to know.

The design rule the whole package follows: **say what is being shown, and
refuse when the picture would be meaningful-looking and wrong.** ``morph_states``
declines to interpolate states that do not share a topology.
``local_resolution_view`` declines to colour one map by another that does not
share its grid. ``load_map`` records provenance and never guesses it, because a
measured reconstruction and a neural-network hallucination are the same
isosurface once they are drawn.

This package is **viewer-neutral and hosts nothing.** It has no MCP tools, no
server and no viewer dependency; a host wraps these functions and supplies a
port. MCPymol drives PyMOL, protean drives Mol\\* in a browser.

Layout:

======================  ====================================================
``port``                the coupling surface to a viewer
``atoms``, ``bfactors`` shared read layer and the B-factor stash
``occupancy``           ``occupancy_view``, ``altloc_view``
``ensembles``           ``ensemble_spread_view``, ``morph_states``
``qscore``              validation-report parsing and ``qscore_view``
``mapinfo``             MRC/CCP4 header reading; no viewer, no network
``maps``, ``density``   loading volumes, and contouring them honestly
``localres``            ``local_resolution_view``
``heterogeneity``       ensembles and method detection; ``load_ensemble``
``latent``              ``latent_traverse_view`` and invariant I2
``deformation``         ``deformation_view``
``composition``         ``composition_view`` — occupancy in the *other* sense
``provenance``          where a volume came from; the default is UNKNOWN
``populations``         state occupancies and how they were computed
``npy``                 the one ``.npy`` parser, shared by the readers below
``weights``             reading a weight vector, whatever produced it
``recovar``             RECOVAR's density job — the deconvolved route
``relion``              RELION's class distribution — the commonest route
======================  ====================================================

The last four are **not views and draw nothing.** They read and label
populations, which is the half of occupancy a viewer cannot supply: the same
list of floats means a measurement or a biased count depending only on how it
was computed, and no file records that. See ``populations`` for why the source
travels with the number.

Everything above ``port`` is pure: the whole suite runs against ``FakePort``
with no viewer installed at all.

The research this was distilled from — a cited compendium of cryo-EM
heterogeneity methods — lives in a separate repository. Docstrings here name
the entry they came from (`occupancy-two-senses`, `local-resolution`) rather
than a path that would not resolve.
"""

from wiggles_em.atoms import Atom, fetch_atoms
from wiggles_em.bfactors import clear_stash, restore_bfactors
from wiggles_em.composition import composition_view
from wiggles_em.deformation import deformation_view
from wiggles_em.density import MapStats, StatsSource, density_view, to_absolute, to_sigma
from wiggles_em.ensembles import ensemble_spread_view, morph_states
from wiggles_em.heterogeneity import Ensemble, Method, load_ensemble, loaded_ensemble
from wiggles_em.latent import contains_absence_claim, latent_traverse_view
from wiggles_em.localres import grid_differences, local_resolution_view
from wiggles_em.mapinfo import MapHeader, map_info, read_map_header
from wiggles_em.maps import load_map
from wiggles_em.occupancy import altloc_view, occupancy_view
from wiggles_em.populations import Populations, WeightSource
from wiggles_em.port import BridgePort, FakePort, PortError, PymolPort, SendRequestPort
from wiggles_em.provenance import Provenance, declare, provenance_of
from wiggles_em.qscore import qscore_view
from wiggles_em.recovar import DensityJob, read_deconvolved_weights, read_density_job
from wiggles_em.relion import Classification, read_class_distribution
from wiggles_em.weights import read_weights

#: The tool-level entry points a host exposes to its users, by name.
#:
#: Declared rather than inferred. ``__all__`` also carries value types
#: (``MapStats``, ``MapHeader``, ``Atom``), conversions (``to_sigma``) and
#: plumbing (``restore_bfactors``), and no honest rule separates a *tool* from
#: those by shape alone — ``map_info`` and ``read_map_header`` differ in
#: standing, not in signature.
#:
#: This is what ``SPEC.md`` reconciles against. The compendium argues for a
#: tool in an entry's ``implies:`` field, the spec reconciles those into a
#: surface, and ``tools/check_spec.py`` in the wiggles repo checks the three
#: agree. It used to ask *MCPymol* what it registered, which made one consumer's
#: subset look like the package's surface; a tool MCPymol or protean cannot host
#: is a known gap in that host, not drift in the spec.
#:
#: ``restore_bfactors`` is deliberately absent: it undoes a side effect of three
#: other tools and argues for nothing on its own.
TOOLS: tuple[str, ...] = (
    "occupancy_view",
    "altloc_view",
    "ensemble_spread_view",
    "morph_states",
    "qscore_view",
    "map_info",
    "load_map",
    "density_view",
    "local_resolution_view",
    "load_ensemble",
    "latent_traverse_view",
    "deformation_view",
    "composition_view",
)

__all__ = [  # noqa: RUF022
    "TOOLS",
    # the fourteen views, grouped by tier rather than alphabetically
    "occupancy_view",
    "altloc_view",
    "ensemble_spread_view",
    "morph_states",
    "qscore_view",
    "restore_bfactors",
    "map_info",
    "load_map",
    "density_view",
    "local_resolution_view",
    # tier 3 — ensembles
    "load_ensemble",
    "latent_traverse_view",
    "deformation_view",
    "composition_view",
    # the pieces worth reaching for directly
    "MapHeader",
    "read_map_header",
    "to_sigma",
    "to_absolute",
    "MapStats",
    "StatsSource",
    "grid_differences",
    "Ensemble",
    "Method",
    "loaded_ensemble",
    "contains_absence_claim",
    "Provenance",
    "declare",
    "provenance_of",
    # state occupancies. No tool name yet, deliberately — the value types come
    # first so a view has something honest to render.
    "Populations",
    "WeightSource",
    # RECOVAR is the one method shipping a deconvolved density today, so it
    # is the first honest source of a weight. Readers, not tools.
    "DensityJob",
    "read_density_job",
    "read_deconvolved_weights",
    "Classification",
    "read_class_distribution",
    "read_weights",
    "Atom",
    "fetch_atoms",
    "clear_stash",
    "PymolPort",
    "FakePort",
    "BridgePort",
    "SendRequestPort",
    "PortError",
]
