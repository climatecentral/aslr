#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from aslr_extension import FitWindow, backtest_linear_prediction_interval
from aslr_extension import backtest_polyfit_station_metrics, backtest_weighted_linear_station_metrics
from aslr_extension import linear_fit_prediction_interval_sigma
from make_station_quantile_inflation_plots import load_authoritative_station_ids


Z_Q83 = 0.9541652531461944  # norm.ppf(0.83)
Q_LOW, Q_MED, Q_HIGH = 0.17, 0.5, 0.83


def _load_series(*, ds: xr.Dataset, scenario: str) -> tuple[xr.DataArray, xr.DataArray]:
    y_orig = ds["total_aslr_original"].sel(scenario=scenario)
    y_ext = ds["total_aslr_extended_mean"].sel(scenario=scenario)
    return y_orig, y_ext


def main() -> None:
    repo_root = Path(__file__).resolve().parent
    out_dir = repo_root / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    ds = xr.open_dataset(repo_root / "analysis_data" / "total_aslr_at_gesla_extended_to_2025.nc")
    # Station QC lists live one directory up (repo-wide analysis_data/).
    authoritative = load_authoritative_station_ids(repo_root=repo_root.parent)

    scenario = "MID"

    y_orig, y_ext = _load_series(ds=ds, scenario=scenario)
    y_orig = y_orig.sel(station=authoritative)
    y_ext = y_ext.sel(station=authoritative)

    # -----------------------------
    # Fig: MAE scatter (methods)
    # -----------------------------
    train = FitWindow(2000, 2010)
    da = y_orig.sel(quantile=Q_MED)

    lin = backtest_polyfit_station_metrics(da, train_window=train, test_end_year=2018, degree=1)
    quad = backtest_polyfit_station_metrics(da, train_window=train, test_end_year=2018, degree=2)
    wl = backtest_weighted_linear_station_metrics(
        da, train_window=train, test_end_year=2018, tau_years=5
    )

    lin_mae = lin["mae_mm"].values
    quad_mae = quad["mae_mm"].values
    wl_mae = wl["mae_mm"].values

    out = out_dir / "backtest_mae_method_scatter.png"
    fig, ax = plt.subplots(figsize=(7.2, 5.8), constrained_layout=True)
    ax.scatter(lin_mae, quad_mae, s=10, alpha=0.35, label="Quadratic vs linear")
    ax.scatter(lin_mae, wl_mae, s=10, alpha=0.35, label="Weighted-linear (τ=5y) vs linear")
    mx = np.nanmax([lin_mae, quad_mae, wl_mae])
    mx = float(mx) if np.isfinite(mx) else 1.0
    mx = max(mx, 1.0)
    ax.plot([0, mx], [0, mx], color="k", lw=1.0, ls="--", label="1:1")
    ax.set_xlabel("Linear MAE (mm)")
    ax.set_ylabel("Method MAE (mm)")
    ax.set_title(
        "Hindcast MAE comparison (authoritative 519; train 2000–2010, test 2011–2018)"
    )
    ax.set_xlim(0, mx)
    ax.set_ylim(0, mx)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", fontsize=9)
    fig.savefig(out, dpi=200)
    plt.close(fig)

    # -----------------------------
    # Fig: error by year quantiles
    # -----------------------------
    diag = backtest_linear_prediction_interval(da, train_window=train, test_end_year=2018)
    err = diag["err"]
    qs = [0.05, 0.17, 0.5, 0.83, 0.95]
    qv = err.quantile(qs, dim="station", skipna=True)

    out = out_dir / "backtest_error_by_year_quantiles.png"
    fig, ax = plt.subplots(figsize=(8.5, 4.8), constrained_layout=True)
    ax.fill_between(
        qv["time"].values,
        qv.sel(quantile=0.05).values,
        qv.sel(quantile=0.95).values,
        alpha=0.15,
        label="5–95%",
    )
    ax.fill_between(
        qv["time"].values,
        qv.sel(quantile=0.17).values,
        qv.sel(quantile=0.83).values,
        alpha=0.25,
        label="17–83%",
    )
    ax.plot(qv["time"].values, qv.sel(quantile=0.5).values, color="k", lw=1.2, label="Median")
    ax.axhline(0, color="k", ls="--", lw=1.0)
    ax.set_title("Hindcast error by year (authoritative 519; pred − obs)")
    ax.set_xlabel("Year")
    ax.set_ylabel("Error (mm)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best")
    fig.savefig(out, dpi=200)
    plt.close(fig)

    # -----------------------------
    # Fig: sigma_budget vs sigma_ext
    # -----------------------------
    ext_years = np.arange(2019, 2026, dtype=int)

    # sigma_budget from the q0.17/q0.83 envelope around q0.5 (per year, per station)
    q50 = y_ext.sel(quantile=Q_MED)
    q17_raw = y_ext.sel(quantile=Q_LOW)
    q83_raw = y_ext.sel(quantile=Q_HIGH)
    # The upstream product can have reversed numeric ordering for q0.17/q0.83.
    # Define an ordered envelope before computing sigma-like spreads.
    q_hi = xr.where(q83_raw >= q17_raw, q83_raw, q17_raw)
    q_lo = xr.where(q83_raw >= q17_raw, q17_raw, q83_raw)

    sigma_budget_hi = ((q_hi - q50) / Z_Q83).clip(min=0)
    sigma_budget_lo = ((q50 - q_lo) / Z_Q83).clip(min=0)
    sigma_budget = 0.5 * (sigma_budget_hi + sigma_budget_lo)

    # sigma_ext computed from the q0.5 series (as used by the quantile-inflation logic)
    sigma_ext = linear_fit_prediction_interval_sigma(
        y_orig.sel(quantile=Q_MED),
        fit_window=FitWindow(2000, 2018),
        predict_years=ext_years,
    )

    med_budget = sigma_budget.sel(time=ext_years).median("station", skipna=True)
    med_ext = sigma_ext.median("station", skipna=True)

    out = out_dir / "sigma_budget_vs_sigma_ext_median_by_year.png"
    fig, ax = plt.subplots(figsize=(8.5, 4.8), constrained_layout=True)
    ax.plot(
        ext_years,
        med_budget.values,
        marker="o",
        lw=1.6,
        label="Median sigma_budget (from q0.17/q0.83 envelope about q0.5)",
    )
    ax.plot(ext_years, med_ext.values, marker="o", lw=1.6, label="Median sigma_ext (OLS prediction interval on q0.5)")
    ax.set_title("Typical uncertainty scales by year (authoritative 519; scenario MID)")
    ax.set_xlabel("Year")
    ax.set_ylabel("1σ scale (mm)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best")
    fig.savefig(out, dpi=200)
    plt.close(fig)

    # -----------------------------
    # Fig: quantile widening implied by sigma_ext
    # -----------------------------
    sigma_total_hi = np.sqrt(sigma_budget_hi.sel(time=ext_years) ** 2 + sigma_ext**2)
    sigma_total_lo = np.sqrt(sigma_budget_lo.sel(time=ext_years) ** 2 + sigma_ext**2)

    widen_hi = Z_Q83 * (sigma_total_hi - sigma_budget_hi.sel(time=ext_years))
    widen_lo = Z_Q83 * (sigma_total_lo - sigma_budget_lo.sel(time=ext_years))
    widen_med = (0.5 * (widen_hi + widen_lo)).median("station", skipna=True)

    out = out_dir / "quantile_widening_due_to_sigma_ext_by_year.png"
    fig, ax = plt.subplots(figsize=(8.5, 4.8), constrained_layout=True)
    ax.plot(ext_years, widen_med.values, marker="o", lw=1.6)
    ax.set_title("Median q0.17/q0.83 widening from sigma_ext (authoritative 519; scenario MID)")
    ax.set_xlabel("Year")
    ax.set_ylabel("Widening (mm)")
    ax.grid(True, alpha=0.25)
    fig.savefig(out, dpi=200)
    plt.close(fig)

    print("Wrote supporting diagnostic figures under figures/ (authoritative 519).")


if __name__ == "__main__":
    main()
