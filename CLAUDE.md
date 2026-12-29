# wiggles-em

Viewer-neutral cryo-EM views: partial occupancy, alternate conformations,
ensemble spread, Q-scores, map geometry, local resolution, heterogeneity
ensembles, and state-population readers.

## Non-negotiable rules

- **Zero runtime dependencies.** Everything in `src/wiggles_em/` uses the Python
  standard library only (`struct` for MRC, hand-parsed `.npy` headers, pure
  math). Two hosts depend on this package (`MCPymol` and `protean`), so a
  third-party runtime dependency breaks both.
- **Python `>=3.11` compatibility.** Dev and CI run on Python 3.12, while
  downstream consumers still declare `>=3.11`. Do not introduce 3.12-only syntax
  (e.g., PEP 695 `type` aliases) or drop `(str, Enum)` compatibility.
- **Say what is being shown; refuse when a render would be plausible and wrong.**
  Fail loudly rather than silently substituting defaults, dropping corrupt rows,
  or flattening multidimensional inputs.
- **Invariants:**
  - **I1** — Provenance defaults to `UNKNOWN` and is never inferred (only
    `load_ensemble` explicitly declares `GENERATED`).
  - **I2** — No unlabelled latent plot. Keep `latent_traverse_view` free of
    latent scatter plots and density estimates; never conflate motion,
    frame-varying volume quality, and estimator-dependent populations.
  - **I3** — A gap is not an absence. Do not emit phrases from `ABSENCE_CLAIMS`
    or render negligible populations as `0.00%`.
- **Two senses of occupancy stay separate.** Crystallographic per-atom `q`
  (`occupancy_view`) and particle-fraction subunit presence (`composition_view`)
  are never inferred from each other.
- **Publication gate.** Unpublished notes stay untracked in `private/`. Never
  commit files under it or introduce references/links to unpublished local paths
  in `src/`, `tests/`, or `README.md`.
- **Keep `.gitignore` free of trailing slashes** on non-comment rules.

## Review focus

CI already runs `ruff check`, `ruff format --check`, `mypy`, and `pytest` — skip
formatting/style nits and focus review comments on:

1. Silent failure modes, plausible-but-wrong numerical behaviour, and missing
   refusals (e.g., `rms=-1`, NaN/Inf, mismatched grids/atom counts, truncated
   files).
2. Invariant I1–I3 regressions and stale wording (especially claiming cryo-EM
   *cannot* recover populations rather than noting estimator bias).
3. Test-suite drift: adding or removing tests requires updating `expected=` and
   its comment in `.github/workflows/ci.yml`.
4. Cross-repo drift: changes to modules mirrored in `mcpymol.wiggles` should be
   considered against `tools/check_divergence.py`.
5. `CHANGELOG.md` updates for user-facing changes.

## Local checks

```bash
uv run ruff check
uv run ruff format --check
uv run mypy
uv run pytest -q
```
