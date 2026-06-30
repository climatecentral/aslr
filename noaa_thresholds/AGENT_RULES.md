# Agent Rules (for this repo + shared filesystem)

These are the operating rules I will follow while working in this repository, especially when multiple agents are active on the same filesystem.

## 1) Isolation first: never share a working tree

- Assume multiple agents can overwrite the same files at any time.
- Prefer isolated checkouts via `git worktree` (one worktree per agent/branch).
- Avoid editing files outside the current worktree’s scope.

## 2) “One writer” rule for notebooks and core modules

- Only one agent edits a given `.ipynb` at a time.
- Only one agent edits a given shared core module at a time (e.g., `utilities.py`, `SE_model.py`).
- If a notebook must be touched, keep changes minimal and scoped to a single cell block when possible.

## 3) Branch hygiene

- Work only on the intended feature branch (currently: `nws_exceedances`), unless explicitly redirected.
- Don’t mix unrelated changes into the same branch/commit.
- Keep commits small and reviewable (one logical change per commit).
- Rebase/merge from `origin/main` regularly to reduce divergence.

## 4) Artifact discipline

- Treat `input_data/` as read-only (but if we add *new raw/vendor inputs*, they belong under `input_data/`).
- Write derived outputs to:
  - `analysis_data/` (root-level pipeline outputs), or
  - `noaa_thresholds/analysis_data/` (NOAA workflow outputs).
- Keep internal report artifacts date-stamped; prefer `make report` to generate `REPORT_NOAA_STND_NWS_EXCEEDANCES_YYYY-MM-DD.pdf` from the corresponding `.md` without clobbering older reports.
- Keep scratch work in clearly named scratch folders (e.g., `analysis_data/_scratch_<agent>/`) or `/tmp`.
- Do not commit large generated binaries unless explicitly intended.

## 5) Path stability and reproducibility

- Use repo-relative paths (e.g., `./analysis_data/...`, `./noaa_thresholds/analysis_data/...`).
- Keep NOAA workflow outputs inside `noaa_thresholds/` as documented.
- When wiring downstream consumers, prefer stable “interface” artifacts (e.g., a single canonical NetCDF/CSV path) over deep reliance on intermediate per-station files.

## 6) Coordination and conflict avoidance

- Before editing, check for overlap risk:
  - `git status` (local),
  - `git fetch` + compare branch tips (remote),
  - and confirm no other agent is actively editing the same file.
- If overlap is possible, stop and coordinate rather than “racing” merges.

## 7) Validation habits (no formal test suite)

- Validate by rerunning the smallest relevant notebook section or script.
- Sanity-check station counts, expected dims/variables, and missingness rates.
- Keep changes minimal if validation is ambiguous; prefer adding a small helper / doc note to clarify expected inputs/outputs.
