# CLAUDE.md — aslr (repo root)

Project-level, permanent gotchas for the attributable-sea-level-rise (ASLR) codebase.
Sub-directories have their own CLAUDE.md (`auxiliary/`, `2025_extension/`).

## Environment
- **Two attribution-dev envs, and the split matters:**
  - `nb16-19` + the QC notebook: **`/home/dgilford/.conda/envs/attribution-dev/bin/python`** (numpy 1.x, xarray, netCDF4, joblib).
  - `nb14` + `nb08b`: **`/home/dgilford/micromamba/envs/attribution-dev/bin/python`** — these need **`haversine`** (dedup + Hammond VLM matching), which the `.conda` env lacks. (numpy 1.26, full stack.)
  - The base `python3` is 3.7 with **no netCDF backend** — it cannot open the project's `.nc` files.
- To **execute notebooks**, use the jupyter kernel **`att_qc`** (registered from the `att` conda env,
  which has jupyter + the sci stack). The default `python3` kernel resolves to 3.7 and fails on netCDF.
- Some frozen pickles (`EWL_thresholds.pkl`, `NOAA_exceedance_thresholds_STND.pkl`,
  `GESLA_BudgetClosure.pkl`, `DeadIDs.pkl`) were written under **numpy ≥ 2** (`numpy._core`). To read
  them in numpy 1.x, alias `sys.modules['numpy._core'] = numpy.core` first (see the shim in nb16).

## GESLA-4 tide-gauge data
- Records live at **`gesla4/input_data/GESLA4/`** (~6,474 files, reach ~2025-07), abstracted behind
  `G4_DIR` in the pipeline scripts — NOT `input_data/GESLA4/`.
- **Never `git add gesla4/`** — it is untracked but NOT gitignored, and is large. Same for
  `2025_extension/figures/`.
- **Mask sea-level records on `use_flag == 1`, never on `sea_level > -99`.** The `> -99` test only
  catches the `-99.9999` null; some contributors use **positive fill values** (99.999 for gbr-bodc,
  9 999 999.99 for nld-rws) that pass the numeric test and corrupt means/thresholds. `use_flag` is the
  authoritative mask; the per-file `NULL VALUE` header is unreliable.
- Records are read with `skiprows=41`, whitespace-delimited: `date time sea_level qc_flag use_flag`.
- GESLA-4 `-noaa` records are on **Station Datum**, which equals the NOAA NWS-minor STND datum — so
  US NWS-minor thresholds and `-noaa` gauge levels are datum-consistent by construction.

## Repo convention: source only
- **`analysis_data/` and `input_data/` are gitignored.** Only source (scripts, notebooks, docs, and
  small reference tables) is committed; generated data/figures are regenerated locally. Preserve this
  when adding files.

## Historical-ASLR flood-day deliverable pipeline (repo-root scripts)
Run order (all with attribution-dev python): **`14`** (v4 QC / station map) → **`15`** (central ASLR
extension) → **`08b`** (new-station interpolation + budget closure) → **`16`** (base manifest +
thresholds + closure guard) → **`19`** (fold in new closed non-US gauges + combined central ASLR) →
**`17`** (annual exceedances, ~2 min, joblib) → **`18`** (wide deliverable tables). nb16/19 need the
numpy shim; nb17 is the heavy step. Deliverable spec = Notion TASK-889 (see `.ai/HANDOFF.md`).

- Station **selection** requires clearing the **≥19-year nodal closure guard** (`MIN_CLOSURE_YEARS` in
  nb16/19): ≥19 seasonally-complete years in the 1993-2020 budget-closure window — one full 18.61-yr
  lunar nodal cycle. Old gauges inherit published v3 closure; new gauges use the extend-budget method.
- The **observed trend** (`total_observed_mm_*` in nb17) is a plain integrated OLS fit on
  seasonally-guarded annual means (month ≥15 days, year = 12 months, ≥30 in-window years, integrated
  over the actual fitted span). **No 18.61-yr nodal term is subtracted** — validated as unsupported at
  the individual-gauge level (the equilibrium signal is swamped by regional decadal variability).
- nb17/16/19 look up ASLR by station **label** (`.sel`), because genuinely-new station ids are 100000+.
