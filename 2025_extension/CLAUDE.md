# CLAUDE.md — `2025_extension/`

## Project Overview

This directory extends the Attributable Sea Level Rise (ASLR) analysis from 2018 to 2025 using polynomial extrapolation with OLS prediction-interval uncertainty. It lives on the `2025_extension` branch of `climatecentral/aslr`.

**Key output:** `analysis_data/total_aslr_at_gesla_extended_to_2025.nc` (96 MB) — extended ASLR at 3,642 GESLA stations across 3 scenarios and 3 quantiles.

## Published Paper

This work corresponds to two companion papers published June 10, 2026:

| Paper | Journal | DOI |
|-------|---------|-----|
| Gilford et al. 2026 (this repo's work) | *Science Advances* | [10.1126/sciadv.adz3595](https://www.science.org/doi/10.1126/sciadv.adz3595) |
| Dangendorf et al. 2026 (companion) | *Nature Climate Change* | [10.1038/s41558-026-02659-0](https://www.nature.com/articles/s41558-026-02659-0) |

Final PDFs are at `auxiliary/sciadv.adz3595_FINAL_PUBLISHED.pdf` and `auxiliary/gilfordetal2026_ASLR_finalSI.pdf` — local only, not committed to git.

Media coverage is tracked in `media/MEDIA_TRACKER.md` (articles downloaded to `media/articles/`).

## Repository Layout

```
2025_extension/
  aslr_extension.py          # Core library (~970 lines): fitting, extension, backtesting, quantile inflation
  aslr_extension_gpr.py      # GPR exploration helpers (separated from core; sklearn dependency)
  00_extend_total_aslr_to_2025.ipynb   # PRODUCTION notebook — generates the .nc output
  01–05_*.ipynb               # Exploration/diagnostics notebooks
  make_*.py, plot_*.py        # Figure-generation scripts (all use Agg backend)
  backtest_sigma_pred_calibration.py   # CLI for rolling-origin z-score calibration
  run_notebooks.py            # Orchestrator: runs notebooks + scripts in sequence
  tests/test_aslr_extension.py  # 11 regression tests (synthetic data, no .nc dependency)
  analysis_data/              # Input components + output .nc
  figures/                    # Generated figures (gitignored)
  QUANTILE_BASELINE_ARTIFACT.md  # Documents reversed-quantile issue in upstream data
  CODE_REVIEW_WORKPLAN.md     # Human review guide for the refactoring changes
```

## Critical Constraints

- **Scientific results are frozen.** Never change regression formulations, time slicing, NaN handling, station selection, quantile levels, or output schema.
- **Never modify files outside `2025_extension/`.** The parent `analysis_data/` directory at repo root is read-only context.
- **Production notebook is `00_extend_total_aslr_to_2025.ipynb`.** All other notebooks are exploration/diagnostics.
- **Authoritative station set = 519 stations** = `combinedclosed_valid_i` (586) minus `DeadIDs` (67). Loaded from pickles in `../analysis_data/`.

## Key Constants and Conventions

- `Q_LOW = 0.17`, `Q_MED = 0.5`, `Q_HIGH = 0.83` — quantile levels for uncertainty envelopes
- `Z_Q83 = 0.9541652531461944` — `scipy.stats.norm.ppf(0.83)`, used for Normal-approximation quantile conversion
- `FitWindow(start_year, end_year)` — frozen dataclass for regression windows
- All ASLR values are cumulative mm relative to 1900
- Time coordinates are integer years (not datetime)
- `_norm_ppf()` implements Acklam's approximation to avoid scipy dependency

## Module Boundaries

| Module | Purpose | Dependencies |
|--------|---------|-------------|
| `aslr_extension` | Production core: loading, fitting, extension, backtesting, quantile inflation | numpy, xarray, pathlib, pickle |
| `aslr_extension_gpr` | Exploration-only GPR helpers | `aslr_extension` + scikit-learn (lazy import) |

`aslr_extension_gpr` imports `FitWindow` and `_ensure_year_int_time` from `aslr_extension`. The dependency is one-way.

## Known Issues (documented in code, not fixed)

1. **Reversed quantile ordering in upstream data** — Some station/year pairs have q=0.83 < q=0.17 numerically. Handled by `ordered_baseline_quantiles()`. See `QUANTILE_BASELINE_ARTIFACT.md`.
2. **sigma_pred undercoverage** — Hindcast shows P(|z|<=1) ~ 0.657 vs Normal target 0.683. Documented in `linear_fit_prediction_interval_sigma()` docstring. Acceptable because sigma_ext is combined in quadrature with larger budget uncertainty.
3. **Notebook 01 local helpers** — `polyfit_predict_centered` and `backtest_errors` duplicate `aslr_extension` functions. Left as-is with a markdown note; the notebook predates the shared library.

## Testing

```bash
cd 2025_extension
python -m pytest tests/ -v          # 11 tests, ~2s, all synthetic data
```

Test `test_load_authoritative_station_ids_count` skips if pickle files are not present.

## Verification Commands

```bash
# Import checks
python -c "from aslr_extension import load_authoritative_station_ids, ordered_baseline_quantiles, compute_inflated_quantiles, Z_Q83, Q_LOW, Q_MED, Q_HIGH"
python -c "from aslr_extension_gpr import gpr_predict_1d, gpr_kernel_library, backtest_gpr_station_metrics"

# Script smoke tests
python make_total_aslr_extension_examples_figure.py
python make_supporting_diagnostics_figures.py
python make_station_quantile_inflation_plots.py --limit 3 --scenario MID
python plot_sigma_pred_undercoverage.py --out /tmp/test_undercov.png

# Full pipeline (slow, runs all notebooks)
python run_notebooks.py --skip-station-plots --timeout 600
```

---

## Refactoring Status (as of 2026-02-11)

### Completed — All 8 steps done, all verification passed

An 8-step refactoring was executed on the `2025_extension` branch. **All changes are unstaged** (not yet committed). The base commit is `363f826`.

| Step | What | Status |
|------|------|--------|
| 1 | Added shared constants (`Q_LOW`, `Q_MED`, `Q_HIGH`, `Z_Q83`) to `aslr_extension.py` | Done |
| 2 | Moved `load_authoritative_station_ids()` to `aslr_extension.py`; updated 3 scripts | Done |
| 3 | Extracted `ordered_baseline_quantiles()` + `compute_inflated_quantiles()` to `aslr_extension.py` | Done |
| 4 | Separated GPR functions into `aslr_extension_gpr.py` (~165 lines) | Done |
| 5 | Updated scripts to use shared imports | Done |
| 6 | Minimal notebook import updates (NB 02, 02b, 03, 04, 05) | Done |
| 7 | Added 11 regression tests in `tests/test_aslr_extension.py` | Done |
| 8 | Documented known issues in code comments/docstrings + NB 01 markdown note | Done |

### What still needs to happen

- **Human code review** — follow `CODE_REVIEW_WORKPLAN.md` (7-phase sequential guide)
- **Commit** — all changes are unstaged; commit after review
- **Optional: end-to-end notebook re-run** — `python run_notebooks.py` to confirm full pipeline still produces identical `.nc` output

### Subtle change to watch

`plot_sigma_pred_undercoverage.py` callsite changed from `repo_root=Path(".")` to `repo_root=Path("..")` because the shared `load_authoritative_station_ids()` uses `repo_root / "analysis_data/"` (expects repo root), whereas the old local function used `repo_root / "../analysis_data/"` (expected `2025_extension/`). This is the only path-semantic change in the refactoring.

### Files changed (10 modified, 3 new)

**Modified:** `aslr_extension.py`, `make_station_quantile_inflation_plots.py`, `make_supporting_diagnostics_figures.py`, `plot_sigma_pred_undercoverage.py`, notebooks 01–05

**New:** `aslr_extension_gpr.py`, `tests/__init__.py`, `tests/test_aslr_extension.py`

**Untouched (by design):** `run_notebooks.py`, `backtest_sigma_pred_calibration.py`, `make_total_aslr_extension_examples_figure.py`, `00_extend_total_aslr_to_2025.ipynb`, `02a_weighted_linear_demo.ipynb`, `Makefile`, all `.md` files, `analysis_data/`

### Reference documents

- **Refactoring plan:** `/home/dgilford/.claude/plans/generic-snacking-eagle.md`
- **Code review workplan:** `CODE_REVIEW_WORKPLAN.md` (in this directory)
- **Conversation transcript:** `/home/dgilford/.claude/projects/-home-dgilford-aslr-2025-extension/248837c7-be20-492c-89fc-1b3973f14fe7.jsonl`
