#!/usr/bin/env python3
"""
Run the STND NOAA/NWS exceedance aggregation (12STND) without Jupyter.

Inputs:
  noaa_thresholds/analysis_data/noaa_stnd_exceedances/*.nc

Outputs (local to noaa_thresholds/):
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc
  noaa_thresholds/analysis_data/DeadIDs_noaa_stnd.pkl
"""

from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr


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


def main() -> int:
    sys.path.append("..")
    import utilities as db  # noqa: WPS433

    metapath = "./../analysis_data/filtered_stns_meta.csv"
    meta = pd.read_csv(metapath)
    _ = len(meta)  # sanity / parity with notebook

    datpath = "./analysis_data/noaa_stnd_exceedances/"
    assert_local_output_path(datpath)
    exceed_files = db.list_load_files_by_extension(datpath, ".nc")
    exceed_file_paths = [f"{datpath}{i}" for i in exceed_files]
    if not exceed_file_paths:
        raise RuntimeError(f"No exceedance files found under {datpath!r}")

    def preprocess(ds: xr.Dataset) -> xr.Dataset:
        full_years = np.arange(1950, 2018 + 1)
        # Cast integer count vars to float before reindexing so missing years become NaN
        # (otherwise xarray may fill with int64 sentinel values like -9.22e18).
        for v in ["baseline_counts", "baseline_all_counts"]:
            if v in ds:
                ds[v] = ds[v].astype("float64")

        ds = ds.reindex(time=full_years)

        # Normalize coord ordering so concatenation is stable
        if "scenario" in ds.coords:
            desired = [s for s in ["LOW", "MID", "HIGH", "SE"] if s in ds["scenario"].values]
            ds = ds.sel(scenario=desired)
        if "quantile" in ds.coords:
            desired = [q for q in [0.17, 0.5, 0.83] if q in ds["quantile"].values]
            ds = ds.sel(quantile=desired)
        return ds

    # Avoid xarray.open_mfdataset here: some combinations of integer dtypes +
    # differing time coords can introduce sentinel fill values during concat.
    # Manual open+preprocess+concat keeps missing years as NaN.
    station_datasets: list[xr.Dataset] = []
    for p in exceed_file_paths:
        ds = xr.open_dataset(p)
        station_datasets.append(preprocess(ds))

    exceed_ds = xr.concat(
        station_datasets, dim="station", coords="minimal", compat="override"
    ).load()

    # xarray concat can introduce int64 sentinel values for missing entries
    # (e.g., -9.22e18) when combining integer-like arrays. Treat these as missing.
    sentinel = float(np.iinfo(np.int64).min)
    for v in ["baseline_counts", "baseline_all_counts", "exceedance_counts"]:
        if v in exceed_ds:
            exceed_ds[v] = exceed_ds[v].where(exceed_ds[v] != sentinel)

    # --- Find dead stations, then remove them ---
    b = exceed_ds["baseline_counts"]
    s = exceed_ds["exceedance_counts"]

    b_reduce = [d for d in b.dims if d != "station"]
    s_reduce = [d for d in s.dims if d != "station"]

    b_all_zero = (b.fillna(0) == 0).all(b_reduce) & b.notnull().any(b_reduce)
    s_all_zero = (s.fillna(0) == 0).all(s_reduce) & s.notnull().any(s_reduce)

    dead = (b_all_zero & s_all_zero).compute()
    dead_station_ids = exceed_ds["station"].values[dead.values]

    exceed_ds_clean = exceed_ds.sel(station=~dead)

    baseline = exceed_ds_clean["baseline_counts"]
    stn_diff = (baseline - exceed_ds_clean["exceedance_counts"]).rename(
        "attributable_counts"
    )
    stn_frac = xr.where(baseline > 0, stn_diff / baseline, np.nan).rename(
        "attributable_fraction"
    )

    # group into decadal bins between 1950 and 2020
    bins = np.arange(1950, 2021, 10)
    labels = [f"{decade}s" for decade in bins[:-1]]

    baseline_grouped = exceed_ds_clean["baseline_counts"].groupby_bins(
        "time", bins=bins, labels=labels
    )
    att_diff_grouped = stn_diff.groupby_bins("time", bins=bins, labels=labels)

    baseline_decadal_sum = baseline_grouped.sum(dim="time", min_count=1).rename(
        {"time_bins": "decade"}
    )
    attributable_decadal_sum = att_diff_grouped.sum(dim="time", min_count=1).rename(
        {"time_bins": "decade"}
    )

    decades_1970s_1980s = ["1970s", "1980s"]
    decades_2000s = ["2000s", "2010s"]

    sum_1970s_1980s = attributable_decadal_sum.sel(decade=decades_1970s_1980s).sum(
        dim="decade", min_count=1
    )
    sum_2000s = attributable_decadal_sum.sel(decade=decades_2000s).sum(
        dim="decade", min_count=1
    )

    # denominator mask informed by baseline_all_counts
    all_grouped = exceed_ds_clean["baseline_all_counts"].groupby_bins(
        "time", bins=bins, labels=labels
    )
    all_decadal = all_grouped.sum(dim="time", min_count=1).rename({"time_bins": "decade"})

    min_days = 9 * 365
    den_days = all_decadal.sel(decade=decades_1970s_1980s).sum(
        dim="decade", min_count=1
    )
    den_has_data = den_days >= min_days

    ratio_1970s_2000s = xr.where(
        den_has_data,
        sum_2000s / sum_1970s_1980s,
        np.nan,
    ).rename("ratio_2000to2018_vs_1970to1989")

    attributable_decadal_sum = attributable_decadal_sum.rename("decadal_attributable_counts")
    baseline_decadal_sum = baseline_decadal_sum.rename("decadal_baseline_counts")
    baseline_counts = exceed_ds_clean["baseline_counts"]
    baseline_all_counts = exceed_ds_clean["baseline_all_counts"]
    sum_2000s = sum_2000s.rename("attributable_counts_2000to2018")

    # ---- Missingness-aware normalization (flood days per valid observed days) ----
    # baseline_all_counts counts valid daily-max values per year.
    valid_days_2000to2018 = (
        baseline_all_counts.sel(time=slice(2000, 2018))
        .sum(dim="time", min_count=1)
        .rename("valid_days_2000to2018")
    )

    baseline_flood_days_2000to2018 = (
        baseline_counts.sel(time=slice(2000, 2018))
        .sum(dim="time", min_count=1)
        .rename("baseline_flood_days_2000to2018")
    )

    baseline_flood_fraction_2000to2018 = xr.where(
        valid_days_2000to2018 > 0,
        baseline_flood_days_2000to2018 / valid_days_2000to2018,
        np.nan,
    ).rename("baseline_flood_fraction_2000to2018")

    attributable_flood_fraction_2000to2018 = xr.where(
        valid_days_2000to2018 > 0,
        sum_2000s / valid_days_2000to2018,
        np.nan,
    ).rename("attributable_flood_fraction_2000to2018")

    attributable_fraction_of_baseline_2000to2018 = xr.where(
        baseline_flood_days_2000to2018 > 0,
        sum_2000s / baseline_flood_days_2000to2018,
        np.nan,
    ).rename("attributable_fraction_of_baseline_2000to2018")

    gesla_exceedance_ds = xr.merge(
        [
            attributable_decadal_sum,
            baseline_decadal_sum,
            stn_diff,
            stn_frac,
            baseline_counts,
            baseline_all_counts,
            ratio_1970s_2000s,
            sum_2000s,
            valid_days_2000to2018,
            baseline_flood_days_2000to2018,
            baseline_flood_fraction_2000to2018,
            attributable_flood_fraction_2000to2018,
            attributable_fraction_of_baseline_2000to2018,
        ]
    )

    count_vars = [
        "baseline_counts",
        "baseline_all_counts",
        "decadal_attributable_counts",
        "decadal_baseline_counts",
        "attributable_counts",
        "attributable_counts_2000to2018",
        "valid_days_2000to2018",
        "baseline_flood_days_2000to2018",
    ]
    # IMPORTANT: avoid NaN -> int32 casting producing -2147483648 (min int32).
    # Use DataArray.notnull() (keeps xarray semantics) and then cast.
    fill_value = -9999
    for v in count_vars:
        da = gesla_exceedance_ds[v]
        # Replace NaNs deterministically before casting
        da = da.fillna(fill_value)
        gesla_exceedance_ds[v] = da.astype("int32")

    enc = {v: {"dtype": "int32", "_FillValue": fill_value} for v in count_vars}

    savepath = "./analysis_data/noaa_exceedances_at_gesla.nc"
    assert_local_output_path(savepath)
    gesla_exceedance_ds.to_netcdf(savepath, encoding=enc)

    outpath = "./analysis_data/DeadIDs_noaa_stnd.pkl"
    assert_local_output_path(outpath)
    with open(outpath, "wb") as f:
        pickle.dump(dead_station_ids, f)

    print("Wrote:", savepath)
    print("Wrote:", outpath)
    print("Stations:", int(gesla_exceedance_ds.sizes.get("station", -1)))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
