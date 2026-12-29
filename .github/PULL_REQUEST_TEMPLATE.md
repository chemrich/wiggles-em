## Checklist

- [ ] Updated `expected=` and the comment above it in `.github/workflows/ci.yml` if tests were added, removed, or re-marked.
- [ ] Updated `CHANGELOG.md` under `## [Unreleased]` if this change is user-facing.
- [ ] Ran `uv run python tools/check_divergence.py` (or checked the advisory `divergence preview` job) if `src/` changed.
- [ ] Confirmed nothing from `private/` is tracked (`git ls-files private`) or linked from public files.
