---
name: review
description: Review local changes or a pull request against wiggles-em's invariants, zero-dependency rule, and CI guards. Use before pushing or when reviewing a PR.
---

# wiggles-em Code Review

Read `CLAUDE.md` first and apply its rules to the diff under review (default:
`git diff origin/main...HEAD`, or the PR/branch the user specifies).

## Checklist

1. **Silent failures & numerical honesty:** Check for swallowed exceptions,
   dropped/renormalised corrupt rows, unvalidated inputs (`NaN`, `Inf`,
   `rms=-1`, truncated files), or plausible-looking wrong outputs.
2. **Invariants I1–I3:** Provenance defaults to `UNKNOWN`; no unlabelled latent
   scatter or density plot; no `ABSENCE_CLAIMS` wording or `0.00%` population
   claims; the two senses of occupancy stay separate.
3. **Runtime & Python compatibility:** Zero third-party runtime dependencies in
   `src/wiggles_em/`; Python `>=3.11` compatible (no 3.12-only syntax; preserve
   `(str, Enum)` behaviour).
4. **CI & repo guards:**
   - If tests were added or removed, verify `.github/workflows/ci.yml`'s
     `expected=` count and comment match `uv run pytest --collect-only -q`.
   - No trailing slashes on non-comment rules in `.gitignore`.
   - Nothing from `private/` tracked or linked in public files.
   - Check `tools/check_divergence.py` impact if mirrored modules changed.
5. **Style nits:** Skip anything `ruff check`, `ruff format`, or `mypy`
   already enforces. Report findings ordered by severity with file paths and
   line numbers, and clearly distinguish real defects from optional suggestions.
