# Notes: deprecated “drift” uncertainty approach

This file preserves context from an earlier uncertainty formulation for the 2019–2025 extension.

## What we tried

Earlier iterations used a two-term construction for extension uncertainty:

- `sigma_ext = sqrt(sigma_fit_mean^2 + sigma_drift^2)`
  - `sigma_fit_mean`: OLS mean-prediction uncertainty of the fitted mean
  - `sigma_drift`: a backtest-RMSE-based, lead-scaled term intended to capture additional process/model error

## What we learned

- It is easy to **double-count** residual/process variability depending on how the backtest RMSE is estimated and how it overlaps with the regression residual variance.
- The semantics of the resulting uncertainty band can become ambiguous (parameter uncertainty vs realized-process uncertainty vs model misspecification).

## Current baseline

The current baseline removes the separate drift term and uses a single, explicit OLS **prediction-interval** 1σ uncertainty (`sigma_pred`) derived from residuals in the fit window.

