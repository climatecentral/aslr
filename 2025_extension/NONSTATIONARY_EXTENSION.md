# Nonstationary (Weighted-Linear) ASLR Extension

This note documents the **nonstationary extension** option added alongside the baseline **linear** extension for extending station-level *total attributable sea level rise (ASLR)* beyond 2018.

**Bottom line**: the **authoritative/production** method remains the **plain linear** extension fit over **2000–2018** and extrapolated to **2019–2025**. The weighted-linear method is a sensitivity test that emphasizes more recent years inside the fit window.

## Context: what is being extended?

We work with station-level annual **cumulative total ASLR** (mm relative to 1900), built as a sum of budget components:

`total_aslr = AIS + GrIS + MtnGlac + thermosteric + Nonthermosteric`

The source dataset runs through **2018**; we extend to **2025**.

## Baseline extension (authoritative)

Baseline extension uses an **OLS linear fit** to each station over **2000–2018**, evaluated for **2019–2025**.

Uncertainty for the extension period (in `00_extend_total_aslr_to_2025.ipynb`) is stored as:
- `total_aslr_extended_sigma_mm` = `sigma_pred` (OLS prediction-interval 1σ)
  - `sigma_pred`: prediction-interval uncertainty for a future realized observation from residuals in the 2000–2018 fit (includes residual scatter around the fitted mean)

## Nonstationary option: exponentially weighted linear fit

The nonstationary method keeps the model **linear**, but changes the fitting to **weighted least squares** so that **recent years influence the slope more strongly**.

### Weighting rule

For years `t` in the fit window `[t_start, t_end]`, we apply weights:

`w(t) ∝ exp(-(t_end - t) / tau_years)`

where:
- `t_end` is the last fit year (e.g., 2018 in the full fit, or 2010 in the backtest train window),
- `tau_years` controls how aggressively the fit “forgets” older data (smaller `tau_years` → more emphasis on recent years).

This is intended to approximate “nonstationary trend” behavior **without** fitting an unconstrained polynomial.

### Implementation

Implemented in:
- `aslr_extension.py`:
  - `extend_aslr_by_weighted_linear_fit(...)`
  - `backtest_weighted_linear_station_metrics(...)`

In `00_extend_total_aslr_to_2025.ipynb`, the weighted-linear method is currently used to **report backtest metrics** (for comparison), but the saved extension mean remains the **plain linear** method:
- `total_aslr_extended_mean`: baseline linear extension (authoritative)

## Comparison vs baseline linear (hindcast/backtest)

Because 2019–2025 observations do not exist in the source dataset, performance is evaluated via a hindcast:

- Train: **2000–2010**
- Test: **2011–2018**
- Slice: **scenario=MID**, **quantile=0.5**
- Error: `Pred − Obs` (mm), summarized by MAE/RMSE over test years

Results on stations with complete coverage in 2000–2018 (N = **3040**):

| Method | Median MAE (mm) | Notes |
|---|---:|---|
| Linear (baseline) | **1.50** | Best overall; stable |
| Weighted-linear (`tau_years = 5`) | **2.34** | Better than linear for ~**6.7%** of stations |
| Quadratic (for reference) | **9.79** | Generally unstable / poor |

Interpretation:
- The weighted-linear fit can help in a subset of stations where the most recent slope differs from the earlier part of the training window, but **it is not generally better than plain linear** in this backtest configuration.

## How to experiment

Use `02_compare_extension_methods.ipynb` to:
- change `WEIGHTED_TAU_YEARS` (e.g., try `2`, `5`, `10`)
- rerun and compare against the baseline using the generated scatter plot:
  - `figures/backtest_mae_method_scatter.png`

## Caveats

- This weighted-linear approach changes *slope sensitivity*, not the underlying model class; it can still misrepresent true curvature/acceleration.
- Choosing `tau_years` is subjective; it is best treated as a sensitivity parameter, not a tuned “winner”.
- Weighted fits do **not** automatically produce a fully calibrated forecast uncertainty; the production uncertainty approach uses the baseline linear OLS prediction-interval `sigma_pred` construction described above.
