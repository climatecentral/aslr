---
title: "Internal memo: Extending station-level total ASLR to 2025"
subtitle: "2019–2025 extension for operational tools (mean + extension uncertainty)"
author:
  - "Daniel Gilford (coauthor)"
  - "AI assistant (coauthor)"
date: "2026-01-22"
geometry: margin=1in
fontsize: 11pt
linestretch: 1.15
header-includes:
  - \usepackage{graphicx}
---

# Purpose

This memo documents the **2019–2025** extension of station-level annual cumulative total attributable sea level rise (ASLR; mm relative to 1900) used in the sea level rise (SLR) tool pipeline.

It is meant to (1) document the specific choices we made, (2) show the validation checks we can do without post-2018 “truth”, and (3) solicit targeted feedback on assumptions, risk, and operational representation of uncertainty.

Feedback requested: please focus on the **“Decisions / feedback requested”** section near the end; that is the set of choices that most affect scientific interpretation and downstream tool behavior.

# Executive summary

## What I did

- **Mean extension:** fit a per-station ordinary least squares (OLS) linear trend over 2000–2018 and extrapolate to 2019–2025.
- **Uncertainty extension:** Combine the OLS prediction-interval 1σ with per-scenario-based uncertainties (over 2019–2025).
- **Final uncertainty bands:** during 2019–2025, widen `q0.17/q0.83` by combining the pre-existing budget quantile spread with the extension uncertainty in quadrature (rebuilding around `q0.5`).

## What I found / what I need

- **Recommendation:** keep the mean extension linear unless there is a strong operational reason to adopt a more complex mean model; quadratic is unstable in hindcasts, and weighted-linear is not a general improvement under the baseline test.
- Under a standard hindcast (train 2000–2010, test 2011–2018; `scenario=MID`, `quantile=0.5`), **median mean absolute error (MAE) is ~1.50 mm (linear) vs ~2.34 mm (weighted-linear)**; quadratic is much worse (~9.79 mm). MAE here is on annual cumulative ASLR levels (mm) across the 2011–2018 test years. The median ASLR change from 2011→2018 is ~16.8 mm, so ~1.5 mm MAE is ~9% of that 8-year change.
- Using prediction-interval 1σ as extension uncertainty shows **mild undercoverage** in our hindcast diagnostic (example summary: `P(|z|≤1)≈0.657` vs nominal ~0.683; `z_mean≈-0.45`, `z_std≈0.98`), consistent with slight underprediction in places where sea level rise is rapidly accelerating.

Takeaway: the extension workflow is **ready for internal use**, but model choice and the uncertainty representation choices should be confirmed before we merge with our existing framework and prepare for operationalization/integration with existing SLR tools.

# Context and motivation

The publication-supporting ASLR analysis provides total human-casued sea level rise through 2018 at tide gauges, by scenario and quantile (median and +/-1σ). Operational sea level rise tools need timeseries of ASLR through present (~2025), but the upstream inputs (i.e., post-2018 sea level rise data and attributable fractions) needed to compute ASLR over 2019-2025 are not available to us.

Takeaway: we extend the station product for **operational continuity**, not to replace the upstream attribution workflow.

# Background: data and station sets

Total ASLR is the station-level annual cumulative sum of the upstream budget components (Antarctic Ice Sheet + Greenland Ice Sheet + Mountain Glaciers + Thermosteric + Non-thermosteric), provided through 2018 on a `scenario`/`quantile` grid.

An authoritative quality-controlled set of 519 stations are used for diagnostics. These are chosen to match the standard validation population used elsewhere in the ASLR project.

# Results

Attached below are headline figures that illustrate the extension behavior and the band widening.

## Mean extension behavior (examples)

Figure 1 shows examples of the station-level annual cumulative ASLR time series through 2018 with the 2019–2025 linear extension appended.
Interpretation: use this to sanity-check continuity at 2018→2019 and to see where linear extrapolation may miss acceleration curvature.

## Quantile widening examples

Figure 2 shows examples of how the 2019–2025 `q0.17/q0.83` envelope widens when combining the pre-existing budget spread with `sigma_ext`.
Interpretation: widening is localized to 2019–2025 and anchored to `q0.5`; the amount of widening is driven by `sigma_ext` combined with the the estimated budget spread (assuming non-stationarity).

# Validation and checks

Because post-2018 “ground truth” is unavailable, validation is via hindcasts inside 2000–2018.

## Baseline hindcast: mean-model comparison

Configuration:

- Train: 2000–2010
- Test: 2011–2018
- Summary slice: `scenario=MID`, `quantile=0.5`
- Error sign: Pred − Obs (mm)

Figure 3 compares station-wise MAE errors across candidate mean models in the hindcast.

## Error structure and uncertainty context

Figures 4–6 show the hindcast error distribution by year, how `sigma_ext` compares to `sigma_budget`, and the implied widening attributable to `sigma_ext`.
Interpretation: The budget uncertainty is much higher than the linear model extension, but total errors are larger still---so we combine them in our final uncertainty estimate.

## Extension-uncertainty coverage (rolling-origin diagnostic)

Figure 7 shows under/over-coverage of `sigma_pred` by lead time in a rolling-origin hindcast.

Interpretation: this check shows mild undercoverage (consistent with slight underprediction of sea levels in places where sea level rise is rapidly accelerating).

# Limitations / risks

- The mean model is intentionally simple; if station-level ASLR has meaningful acceleration after 2000, linear will **under-represent curvature**.
- `sigma_ext` is statistical-model-based and is estimated implicitly from 2000-2018 error behavior; it is a pragmatic uncertainty proxy, not a physical process model.
- The upstream inputs can occasionally contain `q0.17`/`q0.83` ordering inversions (the upper and lower bounds are flipped); our current workflow guards against this error locally when extending the timeseries', but the upstream artifact should be fixed and validated separately (see `QUANTILE_BASELINE_ARTIFACT.md`).

Takeaway: the main scientific risk is **under-representing nonstationarity**; the main operational risk is **over-interpreting the widened bands**.

# Decisions / feedback requested

- Confirm whether the production mean extension should **remain linear**, or whether we should adopt a more flexible mean model (and, if so, what governance/criteria we should use).
- Confirm that the post-2018 uncertainty is specified correctly (i.e., what the widened `q0.17/q0.83` represent during 2019–2025). How should uncertainties should be used/communicated downstream?

# Next steps

- After deciding on the mean model and uncertainty quantification (and communication downstream), integrate the outputs from these findings with the existing ASLR pipeline/repository, for eventual use in SLR tools.

\clearpage

\noindent\textbf{Figure 1. Station-level extension examples (mean and envelopes).}\par
\noindent\includegraphics[width=\linewidth]{figures/total_aslr_extension_examples.png}\par

\noindent\textbf{Figure 2. Quantile widening examples when adding extension uncertainty.}\par
\noindent\includegraphics[width=\linewidth]{figures/quantile_inflation_with_extension_sigma_examples.png}\par

\noindent\textbf{Figure 3. Station-wise MAE comparison across mean models (hindcast).}\par
\noindent\includegraphics[width=\linewidth]{figures/backtest_mae_method_scatter.png}\par

\noindent\textbf{Figure 4. Hindcast error quantiles by year.}\par
\noindent\includegraphics[width=\linewidth]{figures/backtest_error_by_year_quantiles.png}\par

\noindent\textbf{Figure 5. Median sigma\_budget vs sigma\_ext by year.}\par
\noindent\includegraphics[width=\linewidth]{figures/sigma_budget_vs_sigma_ext_median_by_year.png}\par

\noindent\textbf{Figure 6. Quantile widening attributable to sigma\_ext.}\par
\noindent\includegraphics[width=\linewidth]{figures/quantile_widening_due_to_sigma_ext_by_year.png}\par

\noindent\textbf{Figure 7. Under/over-coverage of sigma\_pred by lead time (hindcast).}\par
\noindent\includegraphics[width=\linewidth]{figures/sigma_pred_undercoverage_by_lead.png}\par

\clearpage

# Appendix: data sources, reproducibility, and references

Supporting details and reproducibility notes.

## Data sources (read-only inputs)

- Upstream station attribution products (through 2018) are read from `../analysis_data/attribution_at_gesla/`.
- The underlying tide-gauge archive is GESLA[^gesla].

## Station sets (definitions)

- QC overlap set (586): `combinedclosed_valid_i`
- Authoritative set (519): QC overlap minus `DeadIDs` (default for figures and summary stats)

## Reproducibility (how to rerun)

From `2025_extension/`:

- Build report PDF (regenerates figures used in this report): `make pdf`
- Run notebooks end-to-end (validation): `python run_notebooks.py`
- Generate station panel images (Portable Network Graphics; PNG) only: `python make_station_quantile_inflation_plots.py --scenario MID`
- Recompute rolling-origin coverage diagnostic: `python backtest_sigma_pred_calibration.py --rolling` then `python plot_sigma_pred_undercoverage.py`

## Notes and references

- Quantile ordering artifact context: `QUANTILE_BASELINE_ARTIFACT.md`

[^gesla]: GESLA data source: https://gesla787883612.wordpress.com/
