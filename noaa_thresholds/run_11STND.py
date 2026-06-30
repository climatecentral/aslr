#!/usr/bin/env python3
"""
Run the STND NOAA/NWS exceedance calculation (11STND) without Jupyter.

Writes per-station NetCDF files under:
  noaa_thresholds/analysis_data/noaa_stnd_exceedances/

This script is restartable: it skips stations whose output file already exists.
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
import warnings
from itertools import product
from pathlib import Path
from typing import Iterable, Tuple

import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed


def assert_local_output_path(path: str, cwd: Path | None = None) -> Path:
    """Fail fast if an output path escapes the noaa_thresholds/ folder."""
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


def exceedance_counts_vec(
    ds_sl: xr.DataArray | xr.Dataset,
    thresholds_list: Iterable[float],
    *,
    group: str = "date_time.date",
    datein: str = "date",
    sea_level_var: str = "sea_level",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Vectorized exceedance counting.
    Returns (yeargrid, exceedance_counts, all_counts).
    """
    daily_max = ds_sl.groupby(group, restore_coord_dims=True).max()

    if isinstance(daily_max, xr.Dataset):
        sl_daily = daily_max[sea_level_var]
    else:
        sl_daily = daily_max

    time_dim = datein if datein in sl_daily.dims else sl_daily.dims[0]

    thresholds_list = list(thresholds_list)
    thresholds = xr.DataArray(
        np.asarray(thresholds_list, dtype=float),
        dims=["threshold"],
        coords={"threshold": np.arange(len(thresholds_list))},
        name="threshold",
    )

    exceed = xr.where(sl_daily.notnull(), sl_daily > thresholds, np.nan)

    other_dims = [d for d in exceed.dims if d not in (time_dim, "threshold")]
    if other_dims:
        exceed = exceed.sum(dim=other_dims)

    tcoord = sl_daily[time_dim].values
    years_np = np.array(
        [getattr(t, "year", pd.Timestamp(t).year) for t in tcoord.ravel()], dtype=int
    )
    years = xr.DataArray(years_np, dims=[time_dim], name="year")

    yearly_exceed = exceed.groupby(years).sum(dim=time_dim, min_count=1)
    yearly_all = sl_daily.groupby(years).count(dim=time_dim)

    other_dims_all = [d for d in yearly_all.dims if d != "year"]
    if other_dims_all:
        yearly_all = yearly_all.sum(dim=other_dims_all)

    yeargrid = yearly_exceed["year"].values
    exceedance_counts = yearly_exceed.transpose("year", "threshold").values.astype(int)
    all_counts = yearly_all.values.astype(int)
    return yeargrid, exceedance_counts, all_counts


def exceedance_counts_xr(
    ds_sl: xr.DataArray | xr.Dataset,
    thresholds_list: Iterable[float],
    *,
    group: str = "date_time.date",
    datein: str = "date",
    sea_level_var: str = "sea_level",
) -> tuple[xr.DataArray, xr.DataArray]:
    """
    Exceedance counts that preserves non-time dimensions.

    Returns:
      yearly_exceed: DataArray dims (year, threshold, ...)
      yearly_all:    DataArray dims (year, ...) counts of valid daily-max values
    """
    daily_max = ds_sl.groupby(group, restore_coord_dims=True).max()

    if isinstance(daily_max, xr.Dataset):
        sl_daily = daily_max[sea_level_var]
    else:
        sl_daily = daily_max

    time_dim = datein if datein in sl_daily.dims else sl_daily.dims[0]

    thresholds_list = list(thresholds_list)
    thresholds = xr.DataArray(
        np.asarray(thresholds_list, dtype=float),
        dims=["threshold"],
        coords={"threshold": np.arange(len(thresholds_list))},
        name="threshold",
    )

    exceed = (sl_daily > thresholds).where(sl_daily.notnull())

    tcoord = sl_daily[time_dim].values
    years_np = np.array(
        [getattr(t, "year", pd.Timestamp(t).year) for t in tcoord.ravel()], dtype=int
    )
    years = xr.DataArray(years_np, dims=[time_dim], name="year")

    yearly_exceed = exceed.groupby(years).sum(dim=time_dim, min_count=1)
    yearly_all = sl_daily.groupby(years).count(dim=time_dim)
    return yearly_exceed, yearly_all


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument("--backend", type=str, default="threading")
    parser.add_argument("--limit", type=int, default=None, help="Optional max stations")
    args = parser.parse_args()

    # Local imports (repo root)
    sys.path.append("..")
    import utilities as db  # noqa: WPS433

    # Load GESLA
    geslapath = "./../input_data/GESLA3"
    sys.path.append(f"{geslapath}/GeslaDataset/")
    from gesla import GeslaDataset  # type: ignore

    metapath = "./../analysis_data/filtered_stns_meta.csv"
    meta = pd.read_csv(metapath)
    stn_filename_list = meta["filename"].tolist()

    g3 = GeslaDataset(meta_file=metapath, data_path=f"{geslapath}/gauges/")

    with open("./../analysis_data/GESLA_QCScores.pkl", "rb") as f:
        qc_scores = pickle.load(f)

    with open("./../analysis_data/GESLA_BudgetClosure.pkl", "rb") as f:
        closure_inds = pickle.load(f)
    closure_set = set(closure_inds["combinedclosed_valid_i"].tolist())

    with open("./../analysis_data/NOAA_exceedance_thresholds_STND.pkl", "rb") as f:
        thresh_dict = pickle.load(f)
    threshold_names = list(thresh_dict["threshold_names"])
    threshold_values = np.asarray(thresh_dict["threshold_values"], dtype=float)
    noaa_minor_stnd = threshold_values[:, 0]

    histperiod = [1950, 2018]
    histslice = db.dt64_yrslice(histperiod[0], histperiod[1])

    # Attribution inputs
    se_ds_att = xr.open_dataset("./../analysis_data/SE_attribution_scaled_at_gesla.nc")
    datpath = "./../analysis_data/attribution_at_gesla/"
    att_files = db.list_load_files_by_extension(datpath, ".nc")
    att_file_paths = [f"{datpath}{i}" for i in att_files]

    # Use a template file with full time (119)
    template_path = next(
        p for p in att_file_paths if xr.open_dataset(p).dims.get("time", 0) == 119
    )
    with xr.open_dataset(template_path) as tmpl:
        full_time = tmpl["time"].load()

    def preprocess(ds: xr.Dataset) -> xr.Dataset:
        ds = xr.decode_cf(ds)
        if "time" not in ds.coords:
            ds = ds.assign_coords(time=ds["time"])
        return ds.reindex(time=full_time, fill_value=np.nan)

    att_budget_component_ds = xr.open_mfdataset(
        att_file_paths,
        preprocess=preprocess,
        combine="by_coords",
        join="exact",
    )

    total_aslr_at_gesla = (
        att_budget_component_ds["AIS_aslr"]
        + att_budget_component_ds["GrIS_aslr"]
        + att_budget_component_ds["MtnGlac_aslr"]
        + att_budget_component_ds["Nonthermosteric_aslr"].fillna(0)
        + att_budget_component_ds["thermosteric_aslr"]
    ).rename("total_aslr")

    scen_list = ["LOW", "MID", "HIGH"]
    quant_list = [0.17, 0.5, 0.83]

    outdir = "./analysis_data/noaa_stnd_exceedances/"
    outdir_path = assert_local_output_path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)

    def process_one_station(s: int, sfile: str) -> str | None:
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                category=FutureWarning,
                message=r".*nested sequences for 'parse_dates' in pd\.read_csv is deprecated.*",
                module=r".*gesla.*",
            )

            savestr = outdir_path / f"s{str(s).zfill(4)}.nc"
            if savestr.exists():
                return None

            if qc_scores[s] < 1:
                return None
            if s not in closure_set:
                return None
            if not str(sfile).strip().endswith("-noaa"):
                return None

            thr = float(noaa_minor_stnd[s])
            if not np.isfinite(thr):
                return None

            stndat = g3.files_to_xarray([sfile])
            sl_hist = stndat["sea_level"].sel(date_time=histslice)
            if "station" in sl_hist.dims:
                sl_hist = sl_hist.isel(station=0, drop=True)
            sl_hist = xr.where(sl_hist > -99, sl_hist, np.nan)

            tcoord = sl_hist["date_time"].values
            daily_years = np.array(
                [getattr(t, "year", pd.Timestamp(t).year) for t in tcoord.ravel()],
                dtype=int,
            )

            aligned_total_da = total_aslr_at_gesla.sel(time=daily_years).isel(station=s)
            aligned_se_da = se_ds_att.sel(time=daily_years).isel(station=s)["SE_aslr"]

            aligned_total_da = aligned_total_da.rename({"time": "date_time"}).assign_coords(
                date_time=sl_hist["date_time"]
            )
            aligned_total_da = aligned_total_da.set_index(date_time="date_time")

            aligned_se_da = aligned_se_da.rename({"time": "date_time"}).assign_coords(
                date_time=sl_hist["date_time"]
            )
            aligned_se_da = aligned_se_da.set_index(date_time="date_time")

            budget_in = (sl_hist - aligned_total_da / 1000).rename("sea_level")
            se_in = (sl_hist - aligned_se_da / 1000).rename("sea_level")

            threshes = [thr]

            yeargrid, hist_count, hist_all = exceedance_counts_vec(sl_hist, threshes)
            baseline = xr.DataArray(
                hist_count,
                dims=["time", "threshold_name"],
                coords={"time": yeargrid, "threshold_name": threshold_names},
                name="baseline_counts",
            )
            baseline_all = xr.DataArray(
                hist_all,
                dims=["time"],
                coords={"time": yeargrid},
                name="baseline_all_counts",
            )

            budget_exceed, _ = exceedance_counts_xr(budget_in, threshes)
            da_budget = (
                budget_exceed.rename({"year": "time", "threshold": "threshold_name"})
                .assign_coords(threshold_name=threshold_names)
                .sel(time=yeargrid)
                .sel(scenario=scen_list, quantile=quant_list)
                .transpose("time", "threshold_name", "scenario", "quantile")
                .astype(int)
            )

            se_exceed, _ = exceedance_counts_xr(se_in, threshes)
            da_se = (
                se_exceed.rename({"year": "time", "threshold": "threshold_name"})
                .assign_coords(threshold_name=threshold_names)
                .sel(time=yeargrid)
                .sel(quantile=quant_list)
                .expand_dims({"scenario": ["SE"]})
                .transpose("time", "threshold_name", "scenario", "quantile")
                .astype(int)
            )

            exceedance_counts = xr.concat([da_budget, da_se], dim="scenario").rename(
                "exceedance_counts"
            )

            ds_out = xr.merge([exceedance_counts, baseline, baseline_all]).expand_dims(
                {"station": [s]}
            )
            ds_out.to_netcdf(savestr)
            return str(savestr)

    eligible: list[Tuple[int, str]] = []
    for s, sfile in enumerate(stn_filename_list):
        savestr = outdir_path / f"s{str(s).zfill(4)}.nc"
        if savestr.exists():
            continue
        if qc_scores[s] < 1:
            continue
        if s not in closure_set:
            continue
        if not str(sfile).strip().endswith("-noaa"):
            continue
        thr = float(noaa_minor_stnd[s])
        if not np.isfinite(thr):
            continue
        eligible.append((s, sfile))

    if args.limit is not None:
        eligible = eligible[: args.limit]

    print(f"Eligible stations to process (not yet on disk): {len(eligible)}")
    if not eligible:
        return 0

    if args.n_jobs == 1:
        for i, (s, sfile) in enumerate(eligible, 1):
            if i == 1 or i % 5 == 0:
                print(f"Processing {i}/{len(eligible)}: s{str(s).zfill(4)}")
            process_one_station(s, sfile)
    else:
        Parallel(n_jobs=args.n_jobs, backend=args.backend, verbose=10)(
            delayed(process_one_station)(s, sfile) for s, sfile in eligible
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
