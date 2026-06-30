#!/usr/bin/env python3
"""
Summarize per-station exceedance attribution with defaults and uncertainty envelope.

Reads:
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc

Writes (local to noaa_thresholds/):
  noaa_thresholds/analysis_data/station_exceedance_summary.csv

Default slice:
  scenario=MID, quantile=0.5

Envelope:
  min/median/max across all scenario×quantile combinations available in the file.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import warnings


def assert_local_output_path(path: str, cwd: Path | None = None) -> Path:
    cwd = (cwd or Path(".")).resolve()
    p = Path(path)
    if p.is_absolute() or ".." in p.parts:
        raise ValueError(
            f"Unsafe output path (must stay within noaa_thresholds/): {path!r}"
        )
    resolved = (cwd / p).resolve()
    if resolved == cwd:
        return resolved
    if not str(resolved).startswith(str(cwd) + str(Path("/"))):
        raise ValueError(f"Unsafe output path (escapes cwd): {path!r} -> {resolved}")
    return resolved


def _select_default(da: xr.DataArray, *, scenario: str, quantile: float) -> xr.DataArray:
    sel: dict[str, object] = {}
    if "scenario" in da.dims and scenario in da["scenario"].values:
        sel["scenario"] = scenario
    if "quantile" in da.dims and quantile in da["quantile"].values:
        sel["quantile"] = quantile
    if "threshold_name" in da.dims:
        sel["threshold_name"] = da["threshold_name"].values[0]
    return da.sel(**sel)


def _envelope(da: xr.DataArray, reduce_dims: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Return (min, median, max) over reduce_dims, ignoring NaNs.
    """
    arr = da.values.astype(float)
    # move reduce dims to last axis group for stable reshaping
    keep_dims = [d for d in da.dims if d not in reduce_dims]
    perm = keep_dims + reduce_dims
    da2 = da.transpose(*perm)
    arr2 = da2.values.astype(float)
    tail = int(np.prod([da2.sizes[d] for d in reduce_dims])) if reduce_dims else 1
    lead = int(arr2.size // tail)
    flat = arr2.reshape((lead, tail))
    # avoid noisy warnings when an entire row is NaN
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered", category=RuntimeWarning)
        mn = np.nanmin(flat, axis=1)
        md = np.nanmedian(flat, axis=1)
        mx = np.nanmax(flat, axis=1)
    return mn, md, mx


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", default="MID")
    parser.add_argument("--quantile", type=float, default=0.5)
    parser.add_argument("--output", default="./analysis_data/station_exceedance_summary.csv")
    args = parser.parse_args()

    ds = xr.open_dataset("./analysis_data/noaa_exceedances_at_gesla.nc")
    meta = pd.read_csv("./../analysis_data/filtered_stns_meta.csv")

    station_idx = ds["station"].values.astype(int)
    meta_sub = meta.iloc[station_idx].copy()
    meta_sub.index = station_idx

    # Metrics to summarize (all are per-station already)
    metrics = {
        "att_2000_2018": ds["attributable_counts_2000to2018"],
        "att_frac_of_valid_2000_2018": ds["attributable_flood_fraction_2000to2018"],
        "att_frac_of_baseline_2000_2018": ds["attributable_fraction_of_baseline_2000to2018"],
        "baseline_frac_of_valid_2000_2018": ds["baseline_flood_fraction_2000to2018"],
        "ratio_2000s_vs_1970s": ds["ratio_2000to2018_vs_1970to1989"],
    }

    rows = []
    for sid in station_idx:
        row = {
            "station_idx": int(sid),
            "station": f"s{int(sid):04d}",
        }
        if int(sid) in meta_sub.index:
            m = meta_sub.loc[int(sid)]
            row.update(
                {
                    "site_name": str(m["site_name"]),
                    "lat": float(m["latitude"]),
                    "lon": float(m["longitude"]),
                    "filename": str(m["filename"]),
                }
            )

        # denominators / exposure (no scenario/quantile dims)
        if "valid_days_2000to2018" in ds:
            row["valid_days_2000_2018"] = float(
                ds["valid_days_2000to2018"].sel(station=int(sid)).values.item()
            )
        if "baseline_flood_days_2000to2018" in ds:
            row["baseline_flood_days_2000_2018"] = float(
                ds["baseline_flood_days_2000to2018"].sel(station=int(sid)).values.item()
            )

        for key, da in metrics.items():
            da_s = da.sel(station=int(sid))
            da_def = _select_default(da_s, scenario=args.scenario, quantile=args.quantile)

            # Default value
            row[f"{key}_{args.scenario}_q{args.quantile}"] = (
                float(da_def.values) if np.isfinite(float(da_def.values)) else np.nan
            )

            # Envelope over all scenario×quantile (and threshold_name if present)
            reduce_dims = []
            for d in ["scenario", "quantile", "threshold_name"]:
                if d in da_s.dims:
                    reduce_dims.append(d)
            mn, md, mx = _envelope(da_s, reduce_dims)
            # mn/md/mx come back as 1-element arrays because keep_dims is empty
            row[f"{key}_min"] = float(mn[0]) if np.isfinite(mn[0]) else np.nan
            row[f"{key}_median"] = float(md[0]) if np.isfinite(md[0]) else np.nan
            row[f"{key}_max"] = float(mx[0]) if np.isfinite(mx[0]) else np.nan

        rows.append(row)

    out = pd.DataFrame(rows)
    outpath = assert_local_output_path(args.output)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(outpath, index=False)
    print("Wrote:", outpath)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
