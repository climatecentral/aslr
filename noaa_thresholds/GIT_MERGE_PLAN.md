# Git Merge Plan: Integrate `noaa_thresholds/` into `aslr/` and wire into downstream aggregation

## Why this exists

This file is the shared “source of truth” for how we integrate the NOAA NWS threshold workflow (`noaa_thresholds/`) into the main ASLR notebook pipeline without disrupting other ongoing work. It’s written to match the repo’s notebook-driven style and to keep the workflow restartable and reproducible.

## Current state (what I’ve learned so far)

- Repo root is `/home/dgilford/aslr` with an ordered notebook pipeline (`00_*.ipynb` … `13_*.ipynb`) plus helper modules.
- A full `noaa_thresholds/` directory already exists in-repo with:
  - scripts: `run_11STND.py`, `run_12STND.py`, `run_13STND.py`, `fetch-flood-thresholds.py`, etc.
  - outputs (currently): `noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc` and related summary/QC artifacts.
- The downstream notebook you ultimately want to update is `auxiliary/aggregate_sample_tidegauge_outputdata.ipynb`.
  - That notebook currently reads legacy EWL exceedances (`analysis_data/ewl_exceedances_at_gesla.nc`) and builds a “wide” station×year table for export.
  - It does **not** currently reference NOAA/NWS thresholds or `noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc`.
- Git:
  - Current branch: `auxiliary_add`.
  - There are untracked items in the workspace (including directories like `2025_extension/` and `quantile_error_fix/`), so we need to be careful not to accidentally sweep unrelated work into a merge commit.

## Target outcome (definition of “done”)

1. `noaa_thresholds/` is cleanly integrated in the repo (tracked scripts/docs, outputs committed only where appropriate).
2. We have a **station-limited** view of the analysis pipeline that focuses on stations with NWS thresholds.
3. `auxiliary/aggregate_sample_tidegauge_outputdata.ipynb` can load NOAA exceedance products and optionally:
   - subset to the NOAA/NWS station set, and/or
   - join NOAA exceedance metrics alongside the existing EWL outputs
4. The NOAA workflow remains restartable and writes outputs **only inside** `noaa_thresholds/` (per repository conventions).

## Constraints / guardrails

- Treat `input_data/` as the home for raw/vendor “input” data (and avoid modifying existing vendor inputs).
- Write new derived artifacts to `analysis_data/` (root) or `noaa_thresholds/analysis_data/` (NOAA workflow).
- Avoid a “big bang” merge of unrelated changes: keep commits small and scoped.
- Avoid committing large binary notebook outputs unless they already exist and are intentionally tracked.
- NWS thresholds are treated as definitive; missing NWS remains missing (no NOS fallback).

## Strategy (branching + merge approach)

### Key idea
Keep NOAA integration work isolated in a dedicated feature branch, and keep downstream notebook wiring as a second, follow-on commit (or PR) so it’s easy to review and revert independently.

### Recommended branch layout

- `main`: stays stable; do not merge unrelated local experiments.
- `feat/noaa-thresholds-integration`: tracks `noaa_thresholds/` integration and any small shared helper changes needed to expose its outputs.
- `feat/noaa-aggregate-notebook`: updates `auxiliary/aggregate_sample_tidegauge_outputdata.ipynb` (and any helper functions) to consume NOAA outputs.

If you want to keep using `auxiliary_add`, we can, but the above naming keeps intent clearer when we eventually PR/merge to `main`.

## Step-by-step plan

### Step 0 — Safety: protect unrelated local work (you)
Goal: ensure we don’t accidentally commit unrelated directories or scratch files.

- Check status: `git status --porcelain`
- If you have ongoing work in other subdirs:
  - Option A (preferred): `git stash push -u -m "WIP unrelated"`
  - Option B: move scratch outputs into clearly named folders under `analysis_data/` (untracked) and add to `.gitignore` if appropriate.

Deliverable: working tree is either clean or only contains the NOAA-related changes we mean to commit.

### Step 1 — Create an integration branch (you + me)

- From `main` (or from a known-good base), create:
  - `git checkout main`
  - `git pull` (if desired/allowed)
  - `git checkout -b feat/noaa-thresholds-integration`

Deliverable: a branch dedicated to NOAA integration.

### Step 2 — Inventory and decide what is “source” vs “artifact” (me)
Goal: confirm what in `noaa_thresholds/` should be tracked as source code vs generated outputs.

Actions:
- Identify which of the following should be committed:
  - scripts (`*.py`), docs (`*.md`), station lists (`*.csv`)
  - “reference outputs” that we want reproducible snapshots of (e.g., `flood_thresholds_STND.csv`)
- Identify which artifacts should remain local or be regenerated:
  - big intermediate per-station caches, large binaries, etc.

Deliverable: a clear include/exclude list (and `.gitignore` tweaks only if necessary).

### Step 3 — Normalize paths and interfaces (me)
Goal: ensure NOAA scripts and downstream code use stable, repo-relative paths.

Actions:
- Confirm all NOAA scripts write inside `noaa_thresholds/` (already the stated workflow).
- Add a lightweight “public interface” for downstream consumers:
  - e.g., standardize on `noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc`
  - document expected variables/dims so notebooks can consume consistently

Deliverable: NOAA outputs are discoverable and well-documented.

### Step 4 — Downstream wiring: update `auxiliary/aggregate_sample_tidegauge_outputdata.ipynb` (me)
Goal: allow the notebook to run “EWL-only” as before, plus an optional NOAA/NWS track.

Planned notebook changes:
- Add a cell that loads NOAA dataset:
  - `noaa_path = './noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc'`
  - `noaa_ds = xr.open_dataset(noaa_path)`
- Decide how to subset:
  - Use `noaa_ds.station` indices to subset the existing `meta`/`ds_merged`, OR
  - Build a separate NOAA-only `ds_noaa` and then merge/join.
- Add exported columns analogous to existing wide columns, but prefixed clearly:
  - e.g., `observed_noaa_flood_days_YYYY` and `attributable_noaa_flood_days_YYYY`
  - keep `threshold_name` encoded in column naming if multiple exist later

Deliverable: notebook can export a table restricted to the NWS-threshold station set (and/or include NOAA metrics).

### Step 5 — Validate end-to-end (you + me)
Goal: sanity-check that results and station counts match expectations.

Validation checklist:
- NOAA dataset loads and has expected dims (likely `station`, `time`, `scenario`, `quantile`).
- Station count matches “NWS-threshold stations” expectation.
- Aggregated export is stable:
  - no duplicate station rows
  - columns are clearly named
  - station identifiers match `analysis_data/filtered_stns_meta.csv` indexing

Deliverable: the notebook runs to completion and produces a usable CSV.

### Step 6 — PR / merge back to `main` (you)
Goal: integrate cleanly with minimal review burden.

- Merge `feat/noaa-thresholds-integration` first.
- Merge `feat/noaa-aggregate-notebook` second.
- Resolve any conflicts (expected minimal if we keep scope narrow).

Deliverable: `main` contains NOAA tooling + downstream integration.

## “What I’m doing right now”

- I’m focusing on understanding:
  - how NOAA outputs are stored (`noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc`)
  - how the downstream aggregation notebook currently builds its export table
  - the safest branch strategy so we don’t contaminate `main` with unrelated changes

## “What comes next” (immediate next action)

1. You confirm whether you want to:
   - keep working from `auxiliary_add`, or
   - branch off `main` into `feat/noaa-thresholds-integration`
2. We decide what artifacts in `noaa_thresholds/analysis_data/` should be committed vs regenerated.
3. Then I make the first surgical change: add optional NOAA loading + station subsetting in `auxiliary/aggregate_sample_tidegauge_outputdata.ipynb`.
