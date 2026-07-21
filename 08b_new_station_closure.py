#!/usr/bin/env python
"""
08b_new_station_closure.py

Add genuinely-new GESLA-4 stations to the analysis by INTERPOLATING the gridded
budget/ASLR products to their locations (the budget is gridded by design) and
re-running the nb08 budget-closure test. Only stations whose budget closes/bounds
enter the deliverable.

Reproduces the published recipe exactly:
  - Central total attributable ASLR (MID, q0.5) = sum of 4 interpolated components
    (AIS, GrIS, MtnGlac, thermosteric) from timevarying_ASLR_gridded.nc.
    Nonthermosteric is identically 0 at MID ((-1+1)/2), so omitted.
    Interp: apply_over_years, latd=lond=1.5, nearkm=120, close_enough_km=1.
  - Budget trend (1993-2020) = sum of 6 interpolated F20 mean components.
  - VLM: nearest/weighted Hammond (nearkm=78, close_enough=10); relative SL = budget - VLM.
  - Observed trend: GESLA-4 1993-2020 annual means (*1000 mm), OLS slope +/- stderr.
  - Closure: combined = (|obs - (budget - vlm)| <= 1*sigma_obs) OR (obs - (budget - vlm) > 0).
  - Central ASLR extended 2019-2026 by linear fit on 2000-2018 (matches nb15).

Outputs:
  analysis_data/new_station_closure_results.csv  (all 122 candidates + diagnostics + closed flag)
  analysis_data/total_aslr_central_NEW_1900_2026.nc  (closed stations; synthetic ids 100000+)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import halfnorm
from haversine import haversine_vector, Unit

import utilities as db

REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "analysis_data"
G4_DIR = REPO / "gesla4" / "input_data" / "GESLA4"

LATD = LOND = 1.5
NEARKM = 120
CLOSE = 1
FIT0, FIT1 = 2000, 2018      # extension fit window (matches nb15)
ID_OFFSET = 100000           # synthetic station ids for new stations


def interp_sum(files_vars, stn_list, tg_latlon):
    """Sum apply_over_years('results') over (file, var) pairs -> (station, time)."""
    total = None
    for f, v, sel in files_vars:
        da = xr.open_dataset(ANALYSIS / f)[v]
        if sel:
            da = da.sel(**sel)
        da = da.transpose("lat", "lon", "time")
        out = db.apply_over_years(da, stn_list, tg_latlon, LATD, LOND,
                                  nearkm=NEARKM, close_enough_km=CLOSE)["results"]
        total = out if total is None else total + out
    return total


def ols_slope(years, vals):
    """OLS slope (per year) and its std error; NaN if <3 finite points."""
    m = np.isfinite(vals)
    if m.sum() < 3:
        return np.nan, np.nan
    p, cov = np.polyfit(years[m], vals[m], 1, cov=True)
    return float(p[0]), float(np.sqrt(cov[0, 0]))


def observed_trend(fn):
    """GESLA-4.1 1993-2020 annual-mean sea level (mm) -> OLS slope, stderr, n_years.

    Masks on the GESLA use_flag == 1 (authoritative; not a numeric > -99 test, which lets
    positive fill values through). Returns NaNs if the record is absent -- e.g. a 4.0-era
    candidate that GESLA-4.1 dropped -- so such a candidate simply fails to close.
    """
    path = G4_DIR / fn
    if not path.exists():
        return np.nan, np.nan, 0
    df = pd.read_csv(path, skiprows=41, sep=r"\s+",
                     names=["date", "time", "sea_level", "qc", "use"], engine="python")
    dt = pd.to_datetime(df["date"] + " " + df["time"], errors="coerce")
    sl = pd.Series(df["sea_level"].to_numpy(), index=dt)
    sl = sl[df["use"].to_numpy() == 1].dropna()
    sl = sl[(sl.index >= "1993-01-01") & (sl.index <= "2020-12-31")]
    if sl.empty:
        return np.nan, np.nan, 0
    ann = (sl.groupby(sl.index.year).mean()) * 1000.0
    yr = ann.index.to_numpy().astype(float)
    s, se = ols_slope(yr, ann.to_numpy())
    return s, se, len(ann)


def vlm_match(lat, lon, vlm_coords, vlm_rate):
    """Hammond VLM: nearest within 10 km, else half-normal weighted within 78 km."""
    d = haversine_vector(np.array([[lat, lon]]), vlm_coords, unit=Unit.KILOMETERS, comb=True).ravel()
    imin = int(np.nanargmin(d))
    if d[imin] <= 10.0:
        return float(vlm_rate[imin])
    within = np.where(d <= 78.0)[0]
    if len(within) == 0:
        return np.nan
    hwwm = (78.0 / 2) / (2 * np.sqrt(2 * np.log(2)) / 2)
    w = halfnorm(loc=0, scale=hwwm).sf(d[within])
    return float(np.average(vlm_rate[within], weights=w))


def extend_linear(hist, years_hist, years_out):
    """Degree-1 fit on FIT0-FIT1, extrapolate; keep original through FIT1 (matches nb15)."""
    fitm = (years_hist >= FIT0) & (years_hist <= FIT1)
    x = years_hist[fitm].astype(float) - FIT0
    out = np.full(len(years_out), np.nan)
    for i, y in enumerate(years_out):
        if y <= years_hist.max():
            out[i] = hist[np.where(years_hist == y)[0][0]]
    yv = hist[fitm]
    if np.isfinite(yv).sum() >= 2:
        p = np.polyfit(x, yv, 1)
        for i, y in enumerate(years_out):
            if y > years_hist.max():
                out[i] = np.polyval(p, y - FIT0)
    return out


def main() -> int:
    cand = pd.read_csv(ANALYSIS / "new_closure_candidates.csv")
    stn_list = cand["filename"].tolist()
    tg_latlon = {fn: [np.array([la]), np.array([lo])]
                 for fn, la, lo in zip(cand.filename, cand.latitude, cand.longitude)}

    cache = ANALYSIS / "_cache_newstn_interp.nc"
    if cache.exists():
        print(f"[cache] loading interpolation from {cache.name}")
        cds = xr.open_dataset(cache)
        aslr, budget = cds["aslr"], cds["budget"]
    else:
        print(f"[interp] central ASLR (4 components) for {len(stn_list)} stations...")
        aslr = interp_sum([
            ("timevarying_ASLR_gridded.nc", "AIS_aslr", {"scenario": "MID", "quantile": 0.5}),
            ("timevarying_ASLR_gridded.nc", "GrIS_aslr", {"scenario": "MID", "quantile": 0.5}),
            ("timevarying_ASLR_gridded.nc", "MtnGlac_aslr", {"scenario": "MID", "quantile": 0.5}),
            ("timevarying_ASLR_gridded.nc", "thermosteric_aslr", {"scenario": "MID", "quantile": 0.5}),
        ], stn_list, tg_latlon)  # (station, time=1900..2018)
        print(f"[interp] F20 budget (6 components)...")
        budget = interp_sum([
            ("thermosteric_rel1900.nc", "thermosteric_mean", None),
            ("regionalocean_rel1900.nc", "nonthermosteric_mean", None),
            ("AIS_rel1900.nc", "AIS_rsl_mean", None),
            ("GrIS_rel1900.nc", "GrIS_rsl_mean", None),
            ("glac_rel1900.nc", "glac_rsl_mean", None),
            ("tws_rel1900.nc", "tws_rsl_mean", None),
        ], stn_list, tg_latlon)
        xr.Dataset({"aslr": aslr, "budget": budget}).to_netcdf(cache)
        print(f"[cache] saved interpolation -> {cache.name}")

    vlm_df = pd.read_csv(REPO / "input_data" / "hammond_vlm_alldat.csv")
    vlm_coords = vlm_df[["Latitude", "Longitude"]].to_numpy()
    vlm_rate = vlm_df["Vertical_Rate"].to_numpy()
    bud_years = budget.time.values                      # 1900..2018
    yrs_ext = np.arange(1900, 2021)                     # extend budget to 2020
    bext_mask = (yrs_ext >= 1993) & (yrs_ext <= 2020)

    rows = []
    for k, fn in enumerate(stn_list):
        la, lo = cand.latitude.iloc[k], cand.longitude.iloc[k]
        # extend the interpolated budget to 2020 (2025-extension method), slope over 1993-2020
        bext = extend_linear(budget.isel(station=k).values, bud_years, yrs_ext)
        bslope, _ = ols_slope(yrs_ext[bext_mask].astype(float), bext[bext_mask])
        vlm = vlm_match(la, lo, vlm_coords, vlm_rate)
        tg_s, tg_sd, nyr = observed_trend(fn)
        bias = tg_s - (bslope - vlm) if np.isfinite(tg_s) and np.isfinite(bslope) and np.isfinite(vlm) else np.nan
        closed = bool(np.isfinite(bias) and np.isfinite(tg_sd) and
                      ((abs(bias) <= tg_sd) or (bias > 0)))
        rows.append(dict(filename=fn, country=cand.country.iloc[k], latitude=la, longitude=lo,
                         obs_slope=tg_s, obs_stderr=tg_sd, n_obs_years=nyr,
                         budget_slope=bslope, vlm=vlm, bias=bias, closed=closed))

    res = pd.DataFrame(rows)
    res.to_csv(ANALYSIS / "new_station_closure_results.csv", index=False)
    nclosed = int(res.closed.sum())
    print(f"[closure] {nclosed}/{len(res)} new stations CLOSE "
          f"(US {int((res.closed & (res.country=='USA')).sum())}, "
          f"non-US {int((res.closed & (res.country!='USA')).sum())})")

    # central ASLR 1900-2025 for CLOSED stations, synthetic ids
    closed_idx = np.where(res.closed.values)[0]
    yrs_hist = aslr.time.values
    yrs_out = np.arange(1900, 2027)   # ASLR values to 2026 (match nb15); counts stay <=2025
    C = np.full((len(closed_idx), len(yrs_out)), np.nan)
    for j, k in enumerate(closed_idx):
        C[j] = extend_linear(aslr.isel(station=k).values, yrs_hist, yrs_out)
    ids = ID_OFFSET + np.arange(len(closed_idx))
    ds = xr.Dataset(
        {"total_aslr_central": (("station", "time"), C),
         "filename": ("station", res.filename.values[closed_idx]),
         "country": ("station", res.country.values[closed_idx]),
         "station_latitudes": ("station", res.latitude.values[closed_idx]),
         "station_longitudes": ("station", res.longitude.values[closed_idx])},
        coords={"station": ids, "time": yrs_out},
    )
    ds["total_aslr_central"].attrs.update(units="mm", scenario="MID", quantile=0.5,
                                          long_name="Central attributable SLR rel 1900 (new stations)")
    ds.to_netcdf(ANALYSIS / "total_aslr_central_NEW_1900_2026.nc")
    print(f"[write] new_station_closure_results.csv; total_aslr_central_NEW_1900_2026.nc "
          f"({len(closed_idx)} closed stations, ids {ID_OFFSET}+)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
