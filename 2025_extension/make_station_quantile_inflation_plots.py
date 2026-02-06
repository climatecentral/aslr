#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pickle
import xarray as xr

from aslr_extension import FitWindow, linear_fit_prediction_interval_sigma


Z_Q83 = 0.9541652531461944  # norm.ppf(0.83)
Q_LOW, Q_MED, Q_HIGH = 0.17, 0.5, 0.83
FIT_WINDOW = FitWindow(2000, 2018)


def load_authoritative_station_ids(*, repo_root: Path) -> np.ndarray:
    """
    Return authoritative station IDs for plotting.

    Context:
    - Base QC overlap set is `combinedclosed_valid_i` (586 stations).
    - Remove `DeadIDs` (67 stations) -> 519 authoritative stations.
    """
    closure_path = repo_root / "analysis_data" / "GESLA_BudgetClosure.pkl"
    dead_path = repo_root / "analysis_data" / "DeadIDs.pkl"

    closure = pickle.load(open(closure_path, "rb"))
    combined = np.asarray(closure["combinedclosed_valid_i"], dtype=int).reshape(-1)
    dead = np.asarray(pickle.load(open(dead_path, "rb")), dtype=int).reshape(-1)

    authoritative = np.asarray(sorted(set(combined.tolist()) - set(dead.tolist())), dtype=int)
    return authoritative


def _ordered_baseline_quantiles(y_ext: xr.DataArray) -> xr.DataArray:
    """
    Ensure q=0.17 is the lower envelope and q=0.83 the upper envelope (per station/time).

    The underlying dataset sometimes has reversed quantile ordering numerically; this
    baseline ordering avoids q17/q83 crossovers at the 2018->2019 boundary.
    """
    q50 = y_ext.sel(quantile=Q_MED)
    q_lo = y_ext.sel(quantile=Q_LOW)
    q_hi = y_ext.sel(quantile=Q_HIGH)

    q_upper = xr.where(q_hi >= q_lo, q_hi, q_lo)
    q_lower = xr.where(q_hi >= q_lo, q_lo, q_hi)

    y_base = y_ext.copy(deep=True)
    y_base.loc[dict(quantile=Q_LOW)] = q_lower
    y_base.loc[dict(quantile=Q_HIGH)] = q_upper
    _ = q50  # document intent: we order relative to q50
    return y_base


def _compute_inflated_quantiles(
    *,
    y_base: xr.DataArray,
    sigma_ext_q50: xr.DataArray,
    ext_years: np.ndarray,
) -> tuple[xr.DataArray, xr.DataArray]:
    """
    Compute inflated q17 and q83 for extension years only.
    """
    q50 = y_base.sel(quantile=Q_MED)
    q17 = y_base.sel(quantile=Q_LOW)
    q83 = y_base.sel(quantile=Q_HIGH)

    sigma_budget_hi = ((q83 - q50) / Z_Q83).clip(min=0)
    sigma_budget_lo = ((q50 - q17) / Z_Q83).clip(min=0)

    sigma_total_hi = np.sqrt(sigma_budget_hi**2 + sigma_ext_q50**2)
    sigma_total_lo = np.sqrt(sigma_budget_lo**2 + sigma_ext_q50**2)

    q83_new = (q50 + Z_Q83 * sigma_total_hi).sel(time=ext_years)
    q17_new = (q50 - Z_Q83 * sigma_total_lo).sel(time=ext_years)
    return q17_new, q83_new


def plot_station(
    *,
    ds: xr.Dataset,
    station_id: int,
    scenario: str,
    tmin: int,
    ext_start: int,
    ext_end: int,
    out_path: Path,
) -> bool:
    y_ext = ds["total_aslr_extended_mean"].sel(scenario=scenario)
    y_base = _ordered_baseline_quantiles(y_ext)

    ext_years = np.arange(ext_start, ext_end + 1, dtype=int)
    sigma_ext_q50 = linear_fit_prediction_interval_sigma(
        ds["total_aslr_original"].sel(scenario=scenario, quantile=Q_MED),
        fit_window=FIT_WINDOW,
        predict_years=ext_years,
    )

    # Select station series
    base = y_base.sel(station=int(station_id), time=slice(tmin, ext_end))
    sigma_station = sigma_ext_q50.sel(station=int(station_id))

    if not np.isfinite(base.sel(quantile=Q_MED)).any():
        return False

    q17_new, q83_new = _compute_inflated_quantiles(
        y_base=y_base.sel(station=int(station_id)),
        sigma_ext_q50=sigma_station,
        ext_years=ext_years,
    )

    fig, ax = plt.subplots(figsize=(10.5, 3.6))
    ax.plot(base.time, base.sel(quantile=Q_MED), color="k", lw=2, label="q50 (baseline)")
    ax.plot(
        base.time,
        base.sel(quantile=Q_LOW),
        color="#1f77b4",
        lw=1.5,
        ls="--",
        alpha=0.8,
        label="q17 (baseline)",
    )
    ax.plot(
        base.time,
        base.sel(quantile=Q_HIGH),
        color="#1f77b4",
        lw=1.5,
        ls="--",
        alpha=0.8,
        label="q83 (baseline)",
    )

    ax.plot(
        q17_new.time,
        q17_new,
        color="#d62728",
        lw=1.8,
        alpha=0.9,
        label="q17 (inflated, 2019+)",
    )
    ax.plot(
        q83_new.time,
        q83_new,
        color="#d62728",
        lw=1.8,
        alpha=0.9,
        label="q83 (inflated, 2019+)",
    )

    ax.axvspan(ext_start, ext_end + 0.5, color="0.92", zorder=-1)
    station_name = str(ds["station_names"].sel(station=int(station_id)).values)
    s25 = float(sigma_station.sel(time=ext_end).values)
    ax.set_title(
        f"{station_name} | station={station_id} | sigma_ext(q50,{ext_end})={s25:.2f} mm"
    )
    ax.set_xlabel("Year")
    ax.set_ylabel("ASLR (mm rel. 1900)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", ncols=3, fontsize=9)
    fig.tight_layout()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return True


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Generate per-station plots of baseline vs inflated quantile envelopes "
            "for the 2019–2025 ASLR extension."
        )
    )
    parser.add_argument(
        "--data",
        default="analysis_data/total_aslr_at_gesla_extended_to_2025.nc",
        help="Path to extension NetCDF (default: 2025_extension analysis_data output).",
    )
    parser.add_argument(
        "--scenario",
        default="MID",
        choices=["LOW", "MID", "HIGH"],
        help="Scenario to plot (default: MID).",
    )
    parser.add_argument(
        "--tmin",
        type=int,
        default=1990,
        help="First year to plot (default: 1990).",
    )
    parser.add_argument(
        "--ext-start",
        type=int,
        default=2019,
        help="First extension year (default: 2019).",
    )
    parser.add_argument(
        "--ext-end",
        type=int,
        default=2025,
        help="Last extension year (default: 2025).",
    )
    parser.add_argument(
        "--out-dir",
        default="figures/station_quantile_inflation",
        help="Output directory root (default: figures/station_quantile_inflation).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Optional limit for debugging (process only first N stations).",
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[0]
    repo_root = root.parent

    station_ids = load_authoritative_station_ids(repo_root=repo_root)
    if args.limit is not None:
        station_ids = station_ids[: int(args.limit)]

    ds = xr.open_dataset(Path(args.data))
    # sanity: ensure station IDs exist in this dataset
    ds_station_ids = set(int(x) for x in ds["station"].values.tolist())
    station_ids = np.asarray([s for s in station_ids if int(s) in ds_station_ids], dtype=int)

    out_root = Path(args.out_dir) / args.scenario
    n_ok = 0
    n_skip = 0
    for sid in station_ids:
        out_path = out_root / f"{int(sid):05d}.png"
        ok = plot_station(
            ds=ds,
            station_id=int(sid),
            scenario=args.scenario,
            tmin=int(args.tmin),
            ext_start=int(args.ext_start),
            ext_end=int(args.ext_end),
            out_path=out_path,
        )
        if ok:
            n_ok += 1
        else:
            n_skip += 1

    print(f"[station_plots] scenario={args.scenario} wrote={n_ok} skipped={n_skip} out={out_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
