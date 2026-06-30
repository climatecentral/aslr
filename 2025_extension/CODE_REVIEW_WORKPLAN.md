# Code Review Workplan: `2025_extension` Refactoring

This document guides a sequential human review of all changes made during the
refactoring of the `2025_extension/` directory.  The goal is to verify that
**no scientific behavior changed** and that every structural edit is correct.

---

## Overview of Changes

| File | Status | Lines (before → after) | Nature of change |
|------|--------|----------------------|------------------|
| `aslr_extension.py` | Modified | 1017 → 969 | Added constants, station loader, quantile helpers; removed GPR (~165 lines); added docstring notes |
| `aslr_extension_gpr.py` | **New** | — → 181 | GPR functions extracted from `aslr_extension.py` |
| `make_station_quantile_inflation_plots.py` | Modified | 262 → 205 | Removed 3 function defs + constants; imports from `aslr_extension` |
| `make_supporting_diagnostics_figures.py` | Modified | 185 → 187 | Consolidated imports; replaced inline quantile-ordering block |
| `plot_sigma_pred_undercoverage.py` | Modified | 154 → 146 | Removed local station loader; updated import + callsite path |
| `tests/__init__.py` | **New** | — → (empty) | Package marker |
| `tests/test_aslr_extension.py` | **New** | — → 271 | 11 regression tests |
| `01_backtest_linear_vs_quadratic.ipynb` | Modified | ~8 diff lines | One markdown cell inserted |
| `02_compare_extension_methods.ipynb` | Modified | ~25 diff lines | Import line split (GPR → `aslr_extension_gpr`) |
| `02b_gpr_demo.ipynb` | Modified | ~26 diff lines | Import line split (GPR → `aslr_extension_gpr`) |
| `03_uq_calibration_linear_vs_gpr.ipynb` | Modified | ~72 diff lines | Import line split (GPR → `aslr_extension_gpr`) |
| `04_inflate_quantiles_with_extension_sigma.ipynb` | Modified | ~61 diff lines | Constants imported instead of defined inline |
| `05_sigma_ext_error_process.ipynb` | Modified | ~140 diff lines | Constants + station loader imported; inline code removed |

**Net effect:** −271 lines (excluding new files), +452 lines in new files (GPR
module + tests).  Duplication eliminated across 4+ files.

---

## How To Use This Document

1. Work through each section **in order** — they are sequenced so that you
   understand the "source of truth" additions before reviewing the files that
   consume them.
2. For each file, the workplan tells you **what to look for** and **what could
   go wrong**.
3. Use `git diff HEAD -- <file>` to see the exact changes (all changes are
   unstaged).  For notebooks, `git diff HEAD -- <notebook>` works but is noisy;
   reading the cells directly in Jupyter/VS Code may be easier.
4. Mark each section done as you go (checkbox).

---

## Phase 1: Review the Core Module (`aslr_extension.py`)

This is the most important file.  All other changes flow from it.

**Command:** `git diff HEAD -- aslr_extension.py`

### [ ] 1.1  New import: `import pickle`

- **Location:** Line 3 (top of file, after `from __future__ import annotations`).
- **Why:** Needed by `load_authoritative_station_ids()` below.
- **Check:** `pickle` was already imported locally in the scripts that
  defined this function.  Confirm you're comfortable with `pickle` at
  module level in the core library.

### [ ] 1.2  Shared constants block (lines ~23–35)

```python
Q_LOW = 0.17
Q_MED = 0.5
Q_HIGH = 0.83
Z_Q83 = 0.9541652531461944
```

- **Check:** Verify these values match the hardcoded values that were removed
  from `make_station_quantile_inflation_plots.py` (line 20, old file) and
  `make_supporting_diagnostics_figures.py` (lines 19-20, old file).
- **Check:** `Z_Q83` should equal `scipy.stats.norm.ppf(0.83)`.  You can
  verify: `python -c "from scipy.stats import norm; print(repr(norm.ppf(0.83)))"`.
- **Tip:** The constant is stored to full float64 precision to avoid introducing
  rounding differences.

### [ ] 1.3  `load_authoritative_station_ids()` (lines ~40–66)

- **What it does:** Loads two pickle files from `repo_root / "analysis_data/"`,
  computes `combinedclosed_valid_i` minus `DeadIDs`, returns sorted int array.
- **Check:** Compare line-by-line against the **old** definition in
  `make_station_quantile_inflation_plots.py` (lines 24-40 in the original).
  They should be identical in logic, with the only difference being the
  addition of a proper docstring.
- **Pay attention to:** The path convention is `repo_root / "analysis_data" / ...`.
  This means callers must pass the **repository root** (the directory
  containing `analysis_data/`), not the `2025_extension/` subdirectory.  This
  matters for `plot_sigma_pred_undercoverage.py` — see Section 4.

### [ ] 1.4  `ordered_baseline_quantiles()` (lines ~908–929)

- **What it does:** For each station/time, ensures q=0.17 value < q=0.83 value
  by swapping where reversed.
- **Check:** Compare against the old `_ordered_baseline_quantiles()` in
  `make_station_quantile_inflation_plots.py`.  The logic should be identical.
  The only differences: (a) function is now public (no leading underscore),
  (b) uses module-level `Q_LOW`/`Q_MED`/`Q_HIGH` constants, (c) expanded
  docstring noting the upstream artifact.
- **Check the docstring:** New text mentions "reversed quantile ordering
  numerically" and references `QUANTILE_BASELINE_ARTIFACT.md`.  Confirm this
  matches your understanding of the issue.

### [ ] 1.5  `compute_inflated_quantiles()` (lines ~930–972)

- **What it does:** Combines budget uncertainty (from q17/q83 spread) with
  extension uncertainty (`sigma_ext_q50`) in quadrature.  Returns new
  q17/q83 for extension years.
- **Check:** Compare against old `_compute_inflated_quantiles()` in
  `make_station_quantile_inflation_plots.py`.  Logic must be identical.
- **Key formula to verify:**
  ```
  sigma_total = sqrt(sigma_budget^2 + sigma_ext^2)
  q83_new = q50 + Z_Q83 * sigma_total_hi
  q17_new = q50 - Z_Q83 * sigma_total_lo
  ```

### [ ] 1.6  GPR functions removed (~165 lines deleted)

- **Check:** The following functions should be **gone** from `aslr_extension.py`:
  - `gpr_predict_1d()`
  - `gpr_kernel_library()`
  - `backtest_gpr_station_metrics()`
- **Verify** they now exist in `aslr_extension_gpr.py` (Phase 2).
- **Check:** No other functions were accidentally deleted.  The diff should
  show the deletions are clean — only these three functions and nothing else.

### [ ] 1.7  Docstring addition: `linear_fit_prediction_interval_sigma()`

- **Location:** Inside the existing docstring (after the formula block).
- **Content:** A `.. note::` block documenting systematic undercoverage
  (P(|z|≤1) ≈ 0.657 vs 0.683 target).
- **Check:** This is documentation only — no code change.  Verify the note
  accurately describes what `backtest_sigma_pred_calibration.py` and
  `plot_sigma_pred_undercoverage.py` show.
- **Check:** The note states this is "acceptable for the extension use case"
  because sigma_ext is combined in quadrature with the larger budget
  uncertainty.  Confirm you agree with this framing.

---

## Phase 2: Review the New GPR Module (`aslr_extension_gpr.py`)

**This is a new file.**  Read it in full.

**Command:** `cat aslr_extension_gpr.py` or open in editor.

### [ ] 2.1  Module docstring

- States this is for demo/exploration notebooks only, not production.
- States it's separated to keep the core module free of scikit-learn deps.

### [ ] 2.2  Imports

- `from aslr_extension import FitWindow, _ensure_year_int_time`
- **Check:** These are the only things imported from the core module.
  `_ensure_year_int_time` is a private helper — confirm you're comfortable
  exposing it across the module boundary (it's a simple time-coordinate
  normalizer).

### [ ] 2.3  Function-by-function comparison

For each of the three functions, **diff against the old version** in the
original `aslr_extension.py` (use `git show HEAD:2025_extension/aslr_extension.py`
to see the pre-refactor version):

| Function | Old location (approx line) |
|----------|--------------------------|
| `gpr_predict_1d` | ~843 |
| `gpr_kernel_library` | ~888 |
| `backtest_gpr_station_metrics` | ~930 |

- **Check:** The function bodies should be **byte-for-byte identical** to the
  originals.  No logic changes, no parameter changes.
- **Tip:** `diff <(git show HEAD:2025_extension/aslr_extension.py) aslr_extension_gpr.py`
  won't work cleanly because line numbers shifted, but you can extract
  the old functions and diff them:
  ```bash
  git show HEAD:2025_extension/aslr_extension.py | sed -n '843,1017p' > /tmp/old_gpr.py
  sed -n '17,181p' aslr_extension_gpr.py > /tmp/new_gpr.py
  diff /tmp/old_gpr.py /tmp/new_gpr.py
  ```

---

## Phase 3: Review Modified Scripts

### [ ] 3.1  `make_station_quantile_inflation_plots.py`

**Command:** `git diff HEAD -- make_station_quantile_inflation_plots.py`

**What changed:**
- Removed: `import pickle`
- Removed: local `Z_Q83`, `Q_LOW`, `Q_MED`, `Q_HIGH` definitions
- Removed: `load_authoritative_station_ids()` (moved to core)
- Removed: `_ordered_baseline_quantiles()` (moved to core)
- Removed: `_compute_inflated_quantiles()` (moved to core)
- Added: consolidated `from aslr_extension import (...)` block
- Changed: two callsites from `_ordered_baseline_quantiles` → `ordered_baseline_quantiles` and `_compute_inflated_quantiles` → `compute_inflated_quantiles`

**What to verify:**
- The import block now pulls in everything this script needs.
- The callsites pass **exactly the same arguments** as before.
- No other code changed — plotting logic, argument parsing, output paths all untouched.
- `FIT_WINDOW = FitWindow(2000, 2018)` is still defined locally (not moved).

### [ ] 3.2  `make_supporting_diagnostics_figures.py`

**Command:** `git diff HEAD -- make_supporting_diagnostics_figures.py`

**What changed:**
- Import block consolidated: added `Q_HIGH, Q_LOW, Q_MED, Z_Q83, load_authoritative_station_ids, ordered_baseline_quantiles`
- Removed: old two-line import of `load_authoritative_station_ids` from the plotting script
- Replaced: inline 10-line quantile-ordering block (old lines 121-131) with `ordered_baseline_quantiles(y_ext)` call

**What to verify:**
- The **old inline block** was:
  ```python
  q50 = y_base.sel(quantile=Q_MED)
  q_hi = y_base.sel(quantile=Q_HIGH)
  q_lo = y_base.sel(quantile=Q_LOW)
  sigma_budget_hi = ((q_hi - q50) / Z_Q83).clip(min=0)
  sigma_budget_lo = ((q50 - q_lo) / Z_Q83).clip(min=0)
  sigma_budget = 0.5 * (sigma_budget_hi + sigma_budget_lo)
  ```
  This was **preceded by** manual q-ordering that is now replaced by `ordered_baseline_quantiles()`.  The sigma_budget computation that follows is **not** replaced — it remains inline (it's specific to this diagnostic figure).
- **Check:** After the refactored code, `q50`, `q_hi`, `q_lo` are still
  derived from `y_base` (the output of `ordered_baseline_quantiles`), so the
  downstream sigma_budget computation gets the same values.

### [ ] 3.3  `plot_sigma_pred_undercoverage.py`

**Command:** `git diff HEAD -- plot_sigma_pred_undercoverage.py`

**What changed:**
- Removed: `_load_authoritative_station_ids()` function (9 lines) and its `import pickle`
- Added: `load_authoritative_station_ids` to the import block from `aslr_extension`
- Changed callsite: `_load_authoritative_station_ids(repo_root=Path("."))` →
  `load_authoritative_station_ids(repo_root=Path(".."))`

**PAY CLOSE ATTENTION to the path change.** This is the subtlest edit in the
entire refactoring:

- **Old code:** The local `_load_authoritative_station_ids()` used
  `repo_root / "../analysis_data" / "GESLA_BudgetClosure.pkl"`.  With
  `repo_root=Path(".")` (i.e. `2025_extension/`), this resolved to
  `2025_extension/../analysis_data/...` = `analysis_data/...` at repo root.

- **New code:** The shared `load_authoritative_station_ids()` uses
  `repo_root / "analysis_data" / "GESLA_BudgetClosure.pkl"`.  So now
  `repo_root` must point to the **repo root**, not `2025_extension/`.
  Hence `repo_root=Path("..")`.

- **Verify:** This script is designed to be run from `2025_extension/`
  (like the other scripts).  `Path("..")` from `2025_extension/` gives the
  repo root.  Confirm this matches the `make_station_quantile_inflation_plots.py`
  callsite which already used `repo_root=repo_root` where `repo_root` is set
  to the repo root via `Path(__file__).resolve().parent.parent`.

---

## Phase 4: Review Notebook Changes

Notebook diffs are noisy.  Focus on the **source cells** that changed.  The
easiest approach: open each notebook in Jupyter/VS Code and inspect the
specific cells listed below.  Alternatively, use
`git diff HEAD -- <notebook.ipynb>` and look for `"source":` blocks.

### [ ] 4.1  `01_backtest_linear_vs_quadratic.ipynb` (~8 diff lines)

**Change:** One new markdown cell inserted after the data-loading cell,
before the cell that defines `polyfit_predict_centered` and `backtest_errors`.

**Content:** A note explaining that these local helpers overlap with
`extend_aslr_by_polyfit` and `backtest_polyfit_station_metrics` in
`aslr_extension.py`, and that the shared functions should be preferred for
production use.

**Check:** No code cells were modified.  This is documentation only.

### [ ] 4.2  `02_compare_extension_methods.ipynb` (~25 diff lines)

**Change:** In the import cell, the GPR imports were split out:
```python
# Before:
from aslr_extension import ..., backtest_gpr_station_metrics, gpr_kernel_library

# After:
from aslr_extension import ...  # (non-GPR imports unchanged)
from aslr_extension_gpr import backtest_gpr_station_metrics, gpr_kernel_library
```

**Check:** Only the import source changed.  No function calls modified.

### [ ] 4.3  `02b_gpr_demo.ipynb` (~26 diff lines)

**Change:** Same pattern as 4.2 — GPR imports moved to `aslr_extension_gpr`.
This notebook also imports `gpr_predict_1d`.

**Check:** Only import source changed.

### [ ] 4.4  `03_uq_calibration_linear_vs_gpr.ipynb` (~72 diff lines)

**Change:** Same pattern — GPR imports moved to `aslr_extension_gpr`.  Slightly
more diff noise because this notebook may have had multiple import cells.

**Check:** Only import source changed.  No logic cells modified.

### [ ] 4.5  `04_inflate_quantiles_with_extension_sigma.ipynb` (~61 diff lines)

**Change:** In the import cell (`e15ccba4`):
- Added `Q_LOW, Q_MED, Q_HIGH, Z_Q83` to the `from aslr_extension import ...`
- Added alias `Z_QHIGH = Z_Q83` to preserve the notebook's local naming convention
- Removed 4 inline constant definitions that were below the import block

**Pay attention to:**
- The notebook used `Z_QHIGH` (not `Z_Q83`) as its local name.  The alias
  `Z_QHIGH = Z_Q83` preserves this so that all downstream cells that reference
  `Z_QHIGH` still work without modification.
- **Check:** No other cells in this notebook were changed.  The alias is the
  only "bridge" between naming conventions.

### [ ] 4.6  `05_sigma_ext_error_process.ipynb` (~140 diff lines, largest notebook change)

**Three cells modified:**

1. **Cell `b80951c3` (imports):**
   - Added `Q_LOW, Q_MED, Q_HIGH, Z_Q83, load_authoritative_station_ids` to
     the `from aslr_extension import ...` line
   - Removed `import pickle`
   - Removed inline definitions of `Z_Q83`, `Q_LOW`, `Q_MED`, `Q_HIGH`

2. **Cell `a1cee9ea` (station loading):**
   - Replaced 4 lines of inline pickle loading with:
     `authoritative = load_authoritative_station_ids(repo_root=REPO_ROOT)`
   - **Check:** `REPO_ROOT` should already be defined in an earlier cell
     as `Path("..").resolve()` or similar.  Confirm it points to the repo root
     (the directory containing `analysis_data/`).

3. **Cell `f477c87f`:**
   - Removed re-definition of `Q_LOW, Q_MED, Q_HIGH = 0.17, 0.5, 0.83`
     (these are now imported in cell `b80951c3`).

**Check:** No computation cells were changed.  All three edits are
import/constant consolidation only.

---

## Phase 5: Review the Test Suite

**Files:** `tests/__init__.py` (empty), `tests/test_aslr_extension.py` (271 lines)

### [ ] 5.1  Read the test file end-to-end

These tests use synthetic data only (no dependency on the 96 MB NetCDF or
pickle files, except for the last test which skips if pickles are missing).

### [ ] 5.2  Check test helpers

- `_make_linear_da()`: Creates a noise-free linear DataArray.  Verify the
  formula `values = intercept + slope * (years - start_year)` makes sense.
- `_make_multistation_da()`: Creates a multi-station array with mild noise.
  Uses `rng.default_rng(42)` for reproducibility.

### [ ] 5.3  Check each test for correctness

| Test | What it checks | Key assertion |
|------|---------------|---------------|
| `test_norm_ppf_known_values` | Acklam approximation | ppf(0.5) ≈ 0, ppf(0.83) ≈ Z_Q83, ppf(0.975) ≈ 1.96 |
| `test_compute_total_aslr_sums_components` | Budget summation | NaN-filled component contributes 0 via fillna |
| `test_extend_aslr_linear_preserves_past` | Extension doesn't modify history | past values unchanged to 1e-10 |
| `test_extend_aslr_linear_slope_matches` | Slope recovery on noiseless data | slope exact to 1e-10 |
| `test_extend_aslr_multistation` | Multi-station extension works | shape preserved, past unchanged |
| `test_prediction_interval_sigma_positive` | sigma > 0 | all finite values positive |
| `test_prediction_interval_wider_than_mean` | sigma_pred >= sigma_mean | difference >= -1e-12 |
| `test_ordered_baseline_quantiles_idempotent` | Already-ordered data unchanged | values identical |
| `test_ordered_baseline_quantiles_swaps_reversed` | Reversed q17/q83 get swapped | q_lo=[1,2,3], q_hi=[9,10,11] |
| `test_compute_inflated_quantiles_no_narrowing` | Inflated envelope >= baseline | q83_new >= q83, q17_new <= q17 |
| `test_load_authoritative_station_ids_count` | 519 stations, unique | skips if pickles missing |

**Things to look for:**
- Are tolerances reasonable?  (Most use `atol=1e-10` or `1e-12`.)
- Does `test_compute_total_aslr_sums_components` correctly test the NaN→fillna(0)
  behavior?  (The `Nonthermosteric_aslr` component is all-NaN.)
- Is the `sys.path.insert` at line 19 acceptable for your test runner setup?

### [ ] 5.4  Run the tests yourself

```bash
cd 2025_extension
python -m pytest tests/ -v
```

All 11 should pass.  If `test_load_authoritative_station_ids_count` skips,
that's expected if you're running outside the full repo environment.

---

## Phase 6: End-to-End Verification

After reviewing the code, run each script to confirm identical behavior.

```bash
cd 2025_extension

# 1. Tests
python -m pytest tests/ -v

# 2. Imports resolve
python -c "from aslr_extension import load_authoritative_station_ids, ordered_baseline_quantiles, compute_inflated_quantiles, Z_Q83, Q_LOW, Q_MED, Q_HIGH"
python -c "from aslr_extension_gpr import gpr_predict_1d, gpr_kernel_library, backtest_gpr_station_metrics"

# 3. Scripts produce output
python make_total_aslr_extension_examples_figure.py
python make_supporting_diagnostics_figures.py
python make_station_quantile_inflation_plots.py --limit 3 --scenario MID
python plot_sigma_pred_undercoverage.py --out /tmp/test_undercov.png
```

**Tip:** If you want to compare output figures before/after, stash the current
changes, run the scripts, save the figures, then restore and run again:
```bash
cp -r figures/ /tmp/figures_after/
git stash
# run scripts, figures/ now has pre-refactor output
diff <(md5sum figures/*.png) <(md5sum /tmp/figures_after/*.png)
git stash pop
```

---

## Phase 7: Files That Should Be Unchanged

Confirm these files have **no** unstaged changes:

```bash
git diff HEAD -- run_notebooks.py
git diff HEAD -- backtest_sigma_pred_calibration.py
git diff HEAD -- make_total_aslr_extension_examples_figure.py
git diff HEAD -- 00_extend_total_aslr_to_2025.ipynb
git diff HEAD -- 02a_weighted_linear_demo.ipynb
git diff HEAD -- Makefile
```

All should return empty.

---

## Summary Checklist

- [ ] Phase 1: `aslr_extension.py` — constants, station loader, quantile helpers, GPR removal, docstrings
- [ ] Phase 2: `aslr_extension_gpr.py` — new file, functions identical to originals
- [ ] Phase 3: Modified scripts — import consolidation, callsite renaming, path fix
- [ ] Phase 4: Notebook changes — import-only edits, one markdown note, one alias
- [ ] Phase 5: Test suite — synthetic data, 11 tests, reasonable assertions
- [ ] Phase 6: End-to-end script runs — all produce output without error
- [ ] Phase 7: Unchanged files — confirm no unintended modifications
