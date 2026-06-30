# Repository Guidelines (Multi-agent / shared filesystem)

This repo is often worked on by multiple agents concurrently on the same filesystem. Follow these rules to avoid clobbering work, creating hard merges, or committing unrelated artifacts.

## Multi-agent safety

- **Never share a working tree**: use `git worktree` (one worktree per agent/branch).
- **One-writer rule**: only one agent edits a given `.ipynb` (or shared core module) at a time.
- **Small, scoped commits**: don’t mix unrelated changes; keep merges reviewable.

## Data and artifacts

- **Raw/vendor inputs** belong in `input_data/` (don’t modify existing vendor inputs).
- **Derived artifacts** created by the workflow belong in `analysis_data/` (repo root) or in the relevant sub-pipeline output folder (e.g., `noaa_thresholds/analysis_data/`).
- Keep scratch work in clearly named scratch folders (e.g., `analysis_data/_scratch_<name>/`) or `/tmp`.

## NOAA thresholds sub-pipeline

- `noaa_thresholds/` is a script-driven workflow; write its outputs **only inside** `noaa_thresholds/` unless explicitly exporting a downstream-friendly product to `analysis_data/`.
- Internal report outputs are **date-stamped**; build via `make report` to generate `REPORT_NOAA_STND_NWS_EXCEEDANCES_YYYY-MM-DD.pdf` (and seed/create the matching `.md` if needed). Avoid overwriting older dated reports.
- See `GIT_MERGE_PLAN.md` for the active integration strategy and sequencing.
