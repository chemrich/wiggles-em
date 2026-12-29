# wiggles-em

[![CI](https://github.com/chemrich/wiggles-em/actions/workflows/ci.yml/badge.svg)](https://github.com/chemrich/wiggles-em/actions/workflows/ci.yml)

Cryo-EM views for the things a structure viewer usually throws away — partial
occupancy, alternate conformations, ensemble spread, published Q-scores, map
geometry, the per-voxel resolution field, and the latent spaces of
heterogeneity methods.

Each view exists because a plausible-looking render was hiding something.
They share one rule:

> **Say what is being shown, and refuse when the picture would be
> meaningful-looking and wrong.**

`morph_states` declines to interpolate states that do not share a topology,
because a morph across independently reconstructed volumes animates a
correspondence nobody established. `local_resolution_view` declines to colour
one map by another that does not share its voxel grid, because sampling a
resolution field at the wrong coordinates does not render visibly broken — it
renders smooth and plausible. `load_map` records provenance and never infers
it: a measured reconstruction and a network-enhanced one are the same
isosurface once drawn.

## Viewer-neutral

This package hosts nothing. No MCP server, no viewer dependency, and **no
runtime dependencies at all** — the MRC reader is `struct`, the `.npy` reader
parses the header rather than importing numpy, and the ensemble maths is a
mean and a root-mean-square.

A host reads data through a port, calls a view, and hands the returned `Scene`
to a backend:

- [MCPymol](https://github.com/chemrich/MCPymol) drives PyMOL.
- [protean](https://github.com/chemrich/protean) drives Mol\* in a browser.

```python
from wiggles_em import fetch_atoms, occupancy_view
from wiggles_em.port import BridgePort

atoms = fetch_atoms(BridgePort(), "6xyz")
report, scene = occupancy_view(atoms, "6xyz")
print(report)
```

Views are pure: they take data that has already been read (such as `atoms` and
an object name) and return `(report, scene)` — a text report and a
viewer-neutral `Scene` value to pass to a backend (such as
`wiggles_em.backends.pymol.draw` for PyMOL). The loaders (`load_map`,
`load_ensemble`) stay separate and still take a port so they can confirm an
object arrived after loading. That boundary is the whole integration surface.

## The views

`TOOLS` lists 13 entry points across three tiers:

| Tier | Views |
|---|---|
| Occupancy and ensembles | `occupancy_view`, `altloc_view`, `ensemble_spread_view`, `morph_states`, `qscore_view` |
| Maps | `map_info`, `load_map`, `density_view`, `local_resolution_view` |
| Heterogeneity | `load_ensemble`, `latent_traverse_view`, `deformation_view`, `composition_view` |

`restore_bfactors` sits outside `TOOLS` (which is why `TOOLS` has 13 entries
rather than 14): it is plumbing that undoes a side effect of views that push a
scalar through the B-factor column.

### Population and reader modules

Five modules are **readers and data models, not views** — they draw nothing
and return no `Scene`:

- `populations` — state population weights (`Populations`), their declared
  estimator (`WeightSource`, defaulting to `UNKNOWN`), and banners stating what
  that estimator can support.
- `relion` — reads 3D-classification class distributions from RELION
  `*_model.star` files, refusing 2D classifications and labelling the weights
  `THREE_D_CLASSIFICATION`.
- `weights` — reads a 1-D weight vector from `.npy` or text with an explicit
  `WeightSource` (defaulting to `UNKNOWN`).
- `recovar` — reads RECOVAR stable-state coordinates and deconvolved weights,
  refusing density `.pkl` files rather than unpickling them.
- `npy` — shared, dependency-free `.npy` parser that reads headers first and
  refuses object arrays.

### Two things named "occupancy"

`occupancy_view` reads per-atom crystallographic `q`. `composition_view` reads
the fraction of imaged *particles* containing a subunit. A model can be
`q = 1.0` everywhere while its subunit is present in half the particles — both
true, different questions, and a render that conflates them looks entirely
normal. They stay separate, neither infers the other, and every legend names
its sense.

## Invariants

- **I1** — provenance defaults to `UNKNOWN` and is never inferred. The one
  deliberate exception is `load_ensemble` declaring `GENERATED`, which asserts
  the conservative direction.
- **I2** — no unlabelled latent plot. `latent_traverse_view` draws no latent
  scatter and estimates no density. Turning volumes or particle images into
  population numbers is the unreliable step: in the community challenge,
  submitted volumes often still contained states that reported populations
  omitted, and per-image counting commits the base-rate fallacy under real
  noise.
- **I3** — a gap is not an absence. Missing density means the method did not
  resolve something there; it does not mean nothing is there.

## Install

```bash
pip install "wiggles-em @ git+https://github.com/chemrich/wiggles-em"
```

PyPI publication is deferred indefinitely; install directly from GitHub.

## Development

```bash
uv sync
uv run pytest          # default suite (excludes live and network markers), with no viewer installed
uv run ruff check
uv run ruff format     # --check in CI; run it without --check before pushing
uv run mypy
```

Development and CI default to Python 3.12 (`.python-version`) while keeping
`requires-python = ">=3.11"` for downstream consumers. CI runs `pytest` on
Python 3.11 and 3.12 (also asserting the collected count matches `ci.yml` and
that `uv run pytest` and `uv run python -m pytest` agree), and runs `ruff`,
`mypy`, and two hygiene guards once each in `lint and types` (checking
`.gitignore` for trailing slashes and `src/`, `tests/`, and `README.md` for
leaked unpublished paths). Static analysis targets Python 3.11 so 3.12-only
syntax cannot break consumers on 3.11. On pull requests that touch `src/`, an
advisory `divergence preview` job also runs `tools/check_divergence.py` without
blocking merges.

Two suites stay out of CI and have to be run by hand:

```bash
uv run pytest -m live      # drives a running PyMOL; CLEARS ITS SESSION
uv run pytest -m network   # hits external APIs (EMDB maps and validation reports); run before a release
```

Views return `(report, scene)` directly and are testable without a viewer or a
fake. `FakePort` records commands and replays canned query results for
loaders, atom reads, and the PyMOL backend. It raises on an unstubbed *data*
query rather than returning `None`, so a call asking for something the test did
not set up fails loudly instead of silently rendering nothing.

`map_info` also runs as a CLI, which is the quickest way to check a real
deposition:

```bash
uv run wiggles-map-info emd_30913.map.gz
```

## Where this came from

The research it was distilled from — a cited compendium of cryo-EM
heterogeneity methods, and the specification the views reconcile to — is **not
published**. Several of its load-bearing findings rest on preprints, and it
stays unpublished until those are resolved. Docstrings here name the entry an
argument came from (`occupancy-two-senses`, `local-resolution`) rather than a
path that would not resolve.

The code lived inside MCPymol as `mcpymol.wiggles` between 2026-08-09 and the
split; it moved out when a second viewer turned up.

## Licence

MIT. See [LICENSE](LICENSE).
