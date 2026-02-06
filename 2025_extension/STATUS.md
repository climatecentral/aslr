# 2025 extension status (clean baseline)

This folder extends station-level annual **cumulative total attributable sea level rise (ASLR)** from the upstream attribution dataset (through **2018**) out to **2025** and explores how to represent uncertainty in that extension.

## Primary outputs

- `analysis_data/total_aslr_at_gesla_extended_to_2025.nc`
  - `total_aslr_original` (through 2018)
  - `total_aslr_extended_mean` (linear extension through 2025)
  - `total_aslr_extended_sigma_mm` (extension-model uncertainty; defined for 2019–2025)
  - backtest metrics (`*_backtest_{bias,mae,rmse}_mm`)
- Per-station diagnostic PNGs:
  - `figures/station_quantile_inflation/<SCENARIO>/<station_id>.png`

## Station sets (important)

Several station subsets appear across the broader repo. In this folder we use:

- **QC overlap set (586 stations)**: `combinedclosed_valid_i` from `../analysis_data/GESLA_BudgetClosure.pkl`
- **Authoritative set (519 stations)**: QC overlap set minus `../analysis_data/DeadIDs.pkl`

The per-station PNG generator uses the **519 authoritative** stations.

## What we implemented (so far)

### 1) Mean extension (authoritative production mean)

Notebook: `00_extend_total_aslr_to_2025.ipynb`

- For each station, fit an OLS linear trend over **2000–2018** and extrapolate to **2019–2025**.
- The saved mean is `total_aslr_extended_mean`.

### 2) Extension-model uncertainty (`sigma_ext`)

`sigma_ext` is the stored variable:

- `sigma_ext = total_aslr_extended_sigma_mm`
- Definition (2019–2025): `sigma_ext = sigma_pred` (OLS prediction-interval 1σ)
  - `sigma_pred`: prediction-interval uncertainty for a future realized observation from the 2000–2018 OLS fit (includes residual scatter around the fitted mean).

Diagnostics notebook: `05_sigma_ext_error_process.ipynb`

### 3) “Quantile inflation” for 2019–2025 (no new dims)

Goal: adjust the outer quantiles so `q=0.83` / `q=0.17` reflect (approximately) **budget uncertainty + extension-model uncertainty**, without adding another dimension.

Notebook: `04_inflate_quantiles_with_extension_sigma.ipynb`

Approach:

1. Treat the existing `quantile` spread as a **budget/forcing uncertainty** around `q=0.5`.
2. Convert that spread to a σ-equivalent (`sigma_budget_hi/lo`) using `z0.83 = Φ⁻¹(0.83)`.
3. Combine with extension uncertainty in quadrature:
   - `sigma_total = sqrt(sigma_budget^2 + sigma_ext^2)`
4. Rebuild extension-period quantiles (2019–2025 only) around `q=0.5`:
   - `q83_new = q50 + z0.83 * sigma_total_hi`
   - `q17_new = q50 − z0.83 * sigma_total_lo`

Important implementation note:
- In this dataset, the numeric ordering of `q=0.17` and `q=0.83` can be reversed. We therefore define a baseline ordered envelope via min/max around `q=0.5` to prevent crossovers at the 2018→2019 boundary.

Practical lesson:
- In many cases, `sigma_budget` dominates `sigma_ext`, so the incremental widening of `q=0.83` after adding `sigma_ext` can be visually small. `05_sigma_ext_error_process.ipynb` quantifies this widening (`Δq83`/`Δq17`).

### 4) Per-station PNG generation (for review)

Script: `make_station_quantile_inflation_plots.py`

- Generates one plot per station (authoritative 519) and saves to:
  - `figures/station_quantile_inflation/<SCENARIO>/<station_id>.png`
- Naming convention uses zero-padded station id (e.g., `00014.png`).

## What we learned (so far)

- Using only `sigma_fit` (mean-prediction uncertainty) is typically **too narrow** for hindcast error; the drift term is attempting to account for model/process error beyond parameter uncertainty.
- When combining uncertainty sources, **quadrature with a dominant component** yields small visible changes in the smaller component.
- For consistent plots and comparisons, we standardized example stations in `04` to:
  - Sitka, Hong Kong, Taranaki, Charleston, Cape Town
- Linear mean extrapolation + `sigma_pred` (OLS prediction-interval 1σ) has **mild undercoverage** in hindcast, driven mainly by **systematic underprediction** (consistent with acceleration / nonstationary mean behavior):
  - Rolling-origin backtest (train ends 2008–2017; test through 2018; MID, q=0.5 on `total_aslr_original`): `P(|z|<=1)≈0.657` (target ~0.683), `P(|z|<=z0.83)≈0.630` (target ~0.660), `z_mean≈-0.45`, `z_std≈0.98`
  - We accept this bias for now to keep the mean model simple and transparent; see `figures/sigma_pred_undercoverage_by_lead.png`.

## Notes on the (deprecated) “drift” approach

We previously explored a two-term uncertainty model with a lead-scaled drift component; that context is preserved in `DRIFT_JOURNEY.md`.

## Where to start next

1. Read `05_sigma_ext_error_process.ipynb` to see the error model and component distributions.
2. Inspect the per-station PNGs under `figures/station_quantile_inflation/MID/`.
3. Re-run the sigma calibration backtest for `sigma_pred` coverage:
   - `python backtest_sigma_pred_calibration.py`
   - Rolling-origin summary: `python backtest_sigma_pred_calibration.py --rolling`
4. Regenerate the undercoverage visualization:
   - `python plot_sigma_pred_undercoverage.py`
