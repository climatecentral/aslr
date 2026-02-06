from __future__ import annotations

import argparse
from pathlib import Path

import xarray as xr

from aslr_extension import FitWindow, backtest_linear_prediction_interval, summarize_backtest_z
from aslr_extension import rolling_origin_backtest_linear_prediction_interval
from aslr_extension import summarize_backtest_z_long


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Backtest OLS linear extrapolation with prediction-interval sigma (sigma_pred) "
            "and report z-score calibration."
        )
    )
    p.add_argument(
        "--input",
        type=Path,
        default=Path("analysis_data/total_aslr_at_gesla_extended_to_2025.nc"),
        help="Path to NetCDF containing total ASLR (default: analysis_data/...extended_to_2025.nc).",
    )
    p.add_argument(
        "--var",
        type=str,
        default="total_aslr_original",
        help="Variable name to backtest (default: total_aslr_original).",
    )
    p.add_argument("--scenario", type=str, default="MID")
    p.add_argument("--quantile", type=float, default=0.5)
    p.add_argument("--train-start", type=int, default=2000)
    p.add_argument("--train-end", type=int, default=2010)
    p.add_argument("--test-end", type=int, default=2018)
    p.add_argument(
        "--rolling",
        action="store_true",
        help=(
            "Run rolling-origin backtest across multiple train-end years "
            "(defaults: train_end=2008..2017), testing through --test-end."
        ),
    )
    p.add_argument(
        "--rolling-train-end-start",
        type=int,
        default=2008,
        help="First train-end year for --rolling (default: 2008).",
    )
    p.add_argument(
        "--rolling-train-end-stop",
        type=int,
        default=2017,
        help="Last train-end year for --rolling (default: 2017).",
    )
    p.add_argument(
        "--save-diagnostics",
        type=Path,
        default=None,
        help="Optional path to save per-year diagnostics NetCDF.",
    )
    p.add_argument(
        "--save-summary",
        type=Path,
        default=None,
        help="Optional path to save summary NetCDF.",
    )
    return p.parse_args()


def main() -> None:
    args = _parse_args()

    ds = xr.open_dataset(args.input)
    if args.var not in ds:
        raise KeyError(f"{args.var!r} not found in {args.input}")
    da = ds[args.var]
    if "scenario" in da.dims:
        da = da.sel(scenario=args.scenario)
    if "quantile" in da.dims:
        da = da.sel(quantile=args.quantile)

    if args.rolling:
        train_end_years = range(int(args.rolling_train_end_start), int(args.rolling_train_end_stop) + 1)
        diag = rolling_origin_backtest_linear_prediction_interval(
            da,
            train_start_year=int(args.train_start),
            train_end_years=train_end_years,
            max_test_end_year=int(args.test_end),
        )
        z = diag["z"].stack(case=list(diag["z"].dims))
        lead = (z["time"] - z["train_end"]).astype(int)
        z = z.assign_coords(lead=("case", lead.data))
        summary = summarize_backtest_z_long(z)
        header = "Backtest calibration (sigma_pred, rolling-origin):"
        train_desc = f"{args.train_start}-{args.rolling_train_end_start}..{args.rolling_train_end_stop}"
    else:
        train_window = FitWindow(start_year=int(args.train_start), end_year=int(args.train_end))
        diag = backtest_linear_prediction_interval(
            da, train_window=train_window, test_end_year=int(args.test_end)
        )
        summary = summarize_backtest_z(diag["z"])
        header = "Backtest calibration (sigma_pred):"
        train_desc = f"{args.train_start}-{args.train_end}"

    coverage_1sigma = summary["coverage_1sigma"].values
    coverage_q17_q83 = summary["coverage_q17_q83"].values
    z_mean = summary["z_mean"].values
    z_std = summary["z_std"].values

    print(header)
    print(f"  input: {args.input}")
    print(f"  var: {args.var}")
    print(f"  scenario: {args.scenario}  quantile: {args.quantile}")
    if args.rolling:
        print(
            f"  train: {train_desc}  test: up to {args.test_end} (per train_end)"
        )
    else:
        print(
            f"  train: {train_desc}  test: {args.train_end + 1}-{args.test_end}"
        )
    print(f"  coverage |z|<=1: {coverage_1sigma:.3f} (target ~0.683)")
    print(f"  coverage q17-q83: {coverage_q17_q83:.3f} (target ~0.660)")
    print(f"  z mean: {z_mean:.3f} (target ~0)")
    print(f"  z std:  {z_std:.3f} (target ~1)")

    if args.save_diagnostics is not None:
        diag.to_netcdf(args.save_diagnostics)
        print(f"Saved diagnostics to {args.save_diagnostics}")
    if args.save_summary is not None:
        summary.to_netcdf(args.save_summary)
        print(f"Saved summary to {args.save_summary}")


if __name__ == "__main__":
    main()
