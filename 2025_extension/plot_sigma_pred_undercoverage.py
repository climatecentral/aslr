from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from aslr_extension import rolling_origin_backtest_linear_prediction_interval
from aslr_extension import summarize_backtest_z_long


def _load_authoritative_station_ids(*, repo_root: Path) -> np.ndarray:
    closure_path = repo_root / "../analysis_data" / "GESLA_BudgetClosure.pkl"
    dead_path = repo_root / "../analysis_data" / "DeadIDs.pkl"
    import pickle

    closure = pickle.load(open(closure_path, "rb"))
    combined = np.asarray(closure["combinedclosed_valid_i"], dtype=int).reshape(-1)
    dead = np.asarray(pickle.load(open(dead_path, "rb")), dtype=int).reshape(-1)
    return np.asarray(sorted(set(combined.tolist()) - set(dead.tolist())), dtype=int)


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Visualize sigma_pred backtest calibration (under/over-coverage) vs lead time."
        )
    )
    p.add_argument(
        "--input",
        type=Path,
        default=Path("analysis_data/total_aslr_at_gesla_extended_to_2025.nc"),
        help="Path to NetCDF containing total ASLR.",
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
    p.add_argument("--rolling-train-end-start", type=int, default=2008)
    p.add_argument("--rolling-train-end-stop", type=int, default=2017)
    p.add_argument("--test-end", type=int, default=2018)
    p.add_argument("--max-lead", type=int, default=8, help="Max lead to display.")
    p.add_argument(
        "--out",
        type=Path,
        default=Path("figures/sigma_pred_undercoverage_by_lead.png"),
        help="Output PNG path.",
    )
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    ds = xr.open_dataset(args.input)
    if args.var not in ds:
        raise KeyError(f"{args.var!r} not found in {args.input}")
    da = ds[args.var]
    if "scenario" in da.dims:
        da = da.sel(scenario=args.scenario)
    if "quantile" in da.dims:
        da = da.sel(quantile=args.quantile)

    # Match report convention: authoritative 519-station set.
    authoritative = _load_authoritative_station_ids(repo_root=Path("."))
    if "station" in da.dims:
        authoritative_in_da = np.intersect1d(authoritative, da["station"].values)
        da = da.sel(station=authoritative_in_da)

    diag = rolling_origin_backtest_linear_prediction_interval(
        da,
        train_start_year=int(args.train_start),
        train_end_years=range(int(args.rolling_train_end_start), int(args.rolling_train_end_stop) + 1),
        max_test_end_year=int(args.test_end),
    )

    z = diag["z"].stack(case=list(diag["z"].dims))
    lead = (z["time"] - z["train_end"]).astype(int)
    z = z.assign_coords(lead=("case", lead.data))
    summary = summarize_backtest_z_long(z)

    leads = summary["coverage_1sigma_by_lead"][summary["coverage_1sigma_by_lead"].dims[0]].values
    leads = np.asarray(leads, dtype=int)
    max_lead = int(args.max_lead)
    m = leads <= max_lead

    cov1 = summary["coverage_1sigma_by_lead"].values
    covq = summary["coverage_q17_q83_by_lead"].values
    zmean = summary["z_mean_by_lead"].values

    fig, axes = plt.subplots(
        nrows=3,
        ncols=1,
        figsize=(8.5, 8.5),
        sharex=True,
        constrained_layout=True,
    )

    ax = axes[0]
    ax.plot(leads[m], cov1[m], marker="o", lw=1.5, label="Empirical coverage")
    ax.axhline(
        float(summary.attrs.get("coverage_1sigma_target", 0.6827)),
        color="k",
        ls="--",
        lw=1.0,
        label="Target (Normal 1σ)",
    )
    ax.set_ylabel("P(|z| ≤ 1)")
    ax.set_title("sigma_pred calibration by lead (rolling-origin backtest)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best")

    ax = axes[1]
    ax.plot(leads[m], covq[m], marker="o", lw=1.5, label="Empirical coverage")
    ax.axhline(
        float(summary.attrs.get("coverage_q17_q83_target", 0.66)),
        color="k",
        ls="--",
        lw=1.0,
        label="Target (q0.17–q0.83)",
    )
    ax.set_ylabel("P(|z| ≤ z0.83)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best")

    ax = axes[2]
    ax.plot(leads[m], zmean[m], marker="o", lw=1.5, color="tab:red")
    ax.axhline(0.0, color="k", ls="--", lw=1.0)
    ax.set_ylabel("Mean z")
    ax.set_xlabel("Lead years (test_year − train_end_year)")
    ax.grid(True, alpha=0.25)

    fig.suptitle(
        f"{args.var}  scenario={args.scenario}  quantile={args.quantile}\n"
        f"train_start={args.train_start}, train_end={args.rolling_train_end_start}..{args.rolling_train_end_stop}, test_end={args.test_end}\n"
        f"stations: authoritative 519",
        y=1.02,
        fontsize=10,
    )

    fig.savefig(args.out, dpi=200)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
