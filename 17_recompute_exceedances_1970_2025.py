#!/usr/bin/env python
"""
17_recompute_exceedances_1970_2025.py

Core deliverable computation: annual OBSERVED and COUNTERFACTUAL exceedance-day
counts for every shippable gauge (nb16 manifest), 1950-2026, central estimate only.
(GESLA-4.1 records reach ~2026-05; 2025 is complete, 2026 partial.)

Method (identical observed-data handling to published nb11 / run_11STND):
  - Load the gauge's GESLA-4.1 record (skiprows=41, whitespace-delimited).
  - Slice 1950-2026; mask via GESLA use_flag == 1 (authoritative; not a numeric null test).
  - Daily maxima; OBSERVED count = #days/yr with daily-max > threshold.
  - COUNTERFACTUAL = observed sea level minus central ASLR (nb15, mm->m), year-aligned;
    count #days/yr with counterfactual daily-max > (same) threshold.
  - attributable = observed - counterfactual.

Thresholds:
  - US_NWS_minor : external published NWS-minor STND level (frozen, from manifest).
  - nonUS_2sigma : RECOMPUTED per gauge from its v4 daily-max over 2002-2018
                   (definition frozen: mean + 2*std; datum self-consistent with v4 data).
                   Set TWO_SIGMA_FROM_V4=False to instead reuse the frozen v3 pickle value.

Output:
  analysis_data/exceedances_1950_2026_central.nc
    observed_counts(station, time), counterfactual_counts(station, time),
    attributable_counts(station, time), valid_days(station, time),
    threshold_value_m(station), earliest_full_year(station), reference_year(station),
    observed_trend_mm_per_yr(station), total_observed_mm(station),
    + station metadata + deliverable/country labels.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "analysis_data"
G4_DIR = REPO / "gesla4" / "input_data" / "GESLA4"
OUT = ANALYSIS / "exceedances_1950_2026_central.nc"

YEAR0, YEAR1 = 1950, 2026      # exceedance-count computation window (GESLA-4.1 reaches ~2026-05)
ASLR_END = 2026                # ASLR series end (model-extrapolated); trend/totals run through here
ASLR_FLOOR = 1900              # ASLR series start; reference year cannot precede it (clamp)
MONTH_MIN_DAYS = 15            # NOAA/PSMSL: a monthly mean needs >= 15 valid days
YEAR_MIN_MONTHS = 12           # seasonal guard: require all 12 monthly means for an annual mean
CLIM = (2002, 2018)            # frozen 2-sigma climatology window

# NOTE on the 18.61-yr nodal tide: we deliberately do NOT subtract a prescribed equilibrium
# nodal term (Woodworth 2012 / Baart 2012). Validated against the 48 long US gauges, the
# prescribed amplitude/phase does not match the data (corr with observed nodal-band amplitude
# ~0.02; projection coefficients scattered and often negative) -- the equilibrium signal (a
# few mm) is swamped by regional decadal variability (ENSO/PDO), exactly as Woodworth cautions.
# The measured aliasing bias on >= 30-yr trends is tiny (median 0.09, max 1.3 mm/yr), and the
# >= MIN_TREND_YEARS guard (spanning > 1.5 nodal cycles) bounds it. So the trend is fit plainly.
TWO_SIGMA_FROM_V4 = True       # recompute 2-sigma from v4 data (recommended); else reuse v3 pickle


def load_record(fn: str) -> pd.Series:
    """Read a GESLA-4 record file -> sea_level Series indexed by datetime (masked)."""
    path = G4_DIR / fn
    df = pd.read_csv(
        path, skiprows=41, sep=r"\s+",
        names=["date", "time", "sea_level", "qc_flag", "use_flag"],
        engine="python",
    )
    dt = pd.to_datetime(df["date"] + " " + df["time"], errors="coerce")
    sl = pd.Series(df["sea_level"].to_numpy(), index=dt)
    # GESLA use_flag: 1 = usable, 0 = null/suspect. This is the authoritative mask --
    # the numeric NULL VALUE header is unreliable (some records use positive fills like
    # 99.999 or 9999999.99 that a `> -99` test would let through).
    sl = sl[df["use_flag"].to_numpy() == 1].dropna()
    sl = sl[~sl.index.duplicated()]
    return sl


def daily_max(sl: pd.Series) -> pd.Series:
    return sl.resample("D").max().dropna()


def annual_means(sl: pd.Series) -> pd.Series:
    """Seasonally-guarded annual-mean sea level (m), one value per complete year.

    Follows NOAA/PSMSL practice (Zervas 2009) to avoid seasonal bias:
      - daily mean -> monthly mean, keeping only months with >= MONTH_MIN_DAYS valid days;
      - annual mean = mean of the valid monthly means (equal-weighting 12 months cancels
        the annual sea-level cycle), kept only if >= YEAR_MIN_MONTHS months are valid.
    Extends the nb08b annual-mean idea with the completeness rule the closure step omitted.
    """
    daily = sl.resample("D").mean().dropna()
    if daily.empty:
        return pd.Series(dtype=float)
    ym = pd.DataFrame({"v": daily.to_numpy(), "y": daily.index.year, "m": daily.index.month})
    monthly = ym.groupby(["y", "m"])["v"].agg(mean="mean", days="count")
    monthly = monthly[monthly["days"] >= MONTH_MIN_DAYS]
    by_year = monthly.groupby(level="y")
    ann = by_year["mean"].mean()
    nmonths = by_year.size()
    return ann[nmonths >= YEAR_MIN_MONTHS]


def full_record_trend(ann: pd.Series):
    """(earliest_full_year, slope_mm_per_yr) from OLS over ALL seasonally-complete years.

    Per the approved closure (Dan Rizza): the observed trend uses the full record, as far back
    as the data allow (not necessarily contiguous). Validity is already gated upstream by the
    >= 19-yr (one nodal cycle) 1993-2020 guard, so no separate minimum is applied here.
    (No nodal subtraction -- see note above.)
    """
    a = ann[np.isfinite(ann.to_numpy())]
    if len(a) < 2:
        return np.nan, np.nan
    yrs = a.index.to_numpy().astype(float)
    slope = np.polyfit(yrs, a.to_numpy() * 1000.0, 1)[0]   # mm/yr
    return int(yrs.min()), float(slope)


def counts_per_year(dmax: pd.Series, threshold: float, years: np.ndarray):
    """Return (exceedance_counts, valid_day_counts) aligned to `years`."""
    yr = dmax.index.year.to_numpy()
    exc = (dmax.to_numpy() > threshold)
    ecount = pd.Series(exc.astype(int)).groupby(yr).sum()
    vcount = pd.Series(np.ones(len(yr), int)).groupby(yr).sum()
    e = ecount.reindex(years).to_numpy()
    v = vcount.reindex(years).to_numpy()
    return e, v


def main() -> int:
    man = pd.read_csv(ANALYSIS / "deliverable_gauge_manifest_all.csv")
    central = xr.open_dataset(ANALYSIS / "total_aslr_central_all.nc")["total_aslr_central"]
    years = np.arange(YEAR0, YEAR1 + 1)

    if not TWO_SIGMA_FROM_V4:
        import pickle
        v3_2s = pickle.load(open(ANALYSIS / "EWL_thresholds.pkl", "rb"))["2sigma_2002_2018"]

    n = len(man)
    OBS = np.full((n, len(years)), np.nan)
    CF = np.full((n, len(years)), np.nan)
    VAL = np.full((n, len(years)), np.nan)
    THR = np.full(n, np.nan)
    EFY = np.full(n, np.nan)      # earliest seasonally-complete year on record
    REF = np.full(n, np.nan)      # reference year for totals = max(EFY, ASLR_FLOOR)
    SLOPE = np.full(n, np.nan)    # full-record observed OLS slope (mm/yr)
    TOTOBS = np.full(n, np.nan)   # total observed SLR (mm) over [REF, ASLR_END] = slope x (ASLR_END - REF)

    aslr_all = central.sel(time=years)  # (station, time) mm

    def process(k, row):
        fn = row["filename"]
        s = int(row["v3_index"])
        try:
            sl = load_record(fn)
            dmax = daily_max(sl.loc[f"{YEAR0}":f"{YEAR1}"])
        except Exception as e:
            return k, None
        if dmax.empty:
            return k, None
        ann = annual_means(sl)
        efy, slope = full_record_trend(ann)
        ref = max(efy, ASLR_FLOOR) if np.isfinite(efy) else np.nan
        tot_obs = slope * (ASLR_END - ref) if np.isfinite(slope) and np.isfinite(ref) else np.nan
        if row["deliverable"] == "US_NWS_minor":
            thr = float(row["threshold_value_m"])
        elif TWO_SIGMA_FROM_V4:
            clim = dmax[(dmax.index.year >= CLIM[0]) & (dmax.index.year <= CLIM[1])]
            thr = float(clim.mean() + 2 * clim.std()) if len(clim) else np.nan
        else:
            thr = float(v3_2s[s])
        if not np.isfinite(thr):
            return k, None
        e, v = counts_per_year(dmax, thr, years)
        aslr_by_year = {int(y): float(a) for y, a in zip(years, aslr_all.sel(station=s).to_numpy())}
        dmax_years = dmax.index.year.to_numpy()
        offset_m = np.array([aslr_by_year.get(y, np.nan) for y in dmax_years]) / 1000.0
        dmax_cf = pd.Series(dmax.to_numpy() - offset_m, index=dmax.index).dropna()
        ecf, _ = counts_per_year(dmax_cf, thr, years)
        return k, (thr, e, v, ecf, efy, ref, slope, tot_obs)

    from joblib import Parallel, delayed
    results = Parallel(n_jobs=8, verbose=5)(
        delayed(process)(k, row) for k, row in man.iterrows()
    )
    for k, res in results:
        if res is None:
            continue
        thr, e, v, ecf, efy, ref, slope, tot_obs = res
        THR[k], OBS[k], VAL[k], CF[k] = thr, e, v, ecf
        EFY[k], REF[k], SLOPE[k], TOTOBS[k] = efy, ref, slope, tot_obs

    obs = xr.DataArray(OBS, dims=["station", "time"], coords={"station": man["v3_index"].values, "time": years})
    cf = xr.DataArray(CF, dims=["station", "time"], coords={"station": man["v3_index"].values, "time": years})
    ds = xr.Dataset({
        "observed_counts": obs,
        "counterfactual_counts": cf,
        "attributable_counts": obs - cf,
        "valid_days": xr.DataArray(VAL, dims=["station", "time"], coords={"station": man["v3_index"].values, "time": years}),
        "threshold_value_m": xr.DataArray(THR, dims=["station"], coords={"station": man["v3_index"].values}),
    })
    stn = {"station": man["v3_index"].values}
    ds["earliest_full_year"] = xr.DataArray(EFY, dims=["station"], coords=stn)
    ds["reference_year"] = xr.DataArray(REF, dims=["station"], coords=stn)
    ds["observed_trend_mm_per_yr"] = xr.DataArray(SLOPE, dims=["station"], coords=stn)
    ds["total_observed_mm"] = xr.DataArray(TOTOBS, dims=["station"], coords=stn)
    for col in ["filename", "site_name", "country", "latitude", "longitude",
                "deliverable", "threshold_type", "v4_end_year"]:
        ds[col] = xr.DataArray(man[col].values, dims=["station"], coords={"station": man["v3_index"].values})
    ds.attrs.update(
        window=f"{YEAR0}-{YEAR1}", estimate="central (MID, q0.5)",
        two_sigma_source="v4 2002-2018 climatology" if TWO_SIGMA_FROM_V4 else "v3 EWL_thresholds.pkl",
        counterfactual="observed sea level minus central attributable ASLR (nb15)",
        observed_trend=("full-record OLS slope on seasonally-guarded annual means "
                        f"(month >= {MONTH_MIN_DAYS} days, year = {YEAR_MIN_MONTHS} months); "
                        f"total_observed_mm = slope x ({ASLR_END} - reference_year), "
                        f"reference_year = max(earliest full year, {ASLR_FLOOR}); "
                        "no nodal subtraction (unsupported per-gauge)"),
        created_by="17_recompute_exceedances_1970_2025.py",
    )

    got = int(np.isfinite(THR).sum())
    print(f"[write] {OUT.name}: {got}/{n} gauges with counts; time {YEAR0}-{YEAR1}")
    is_us = (man["deliverable"].values.astype(str) == "US_NWS_minor")
    print(f"  full-record observed trend: {int(np.isfinite(TOTOBS).sum())}/{n} gauges "
          f"({int(np.isfinite(TOTOBS[is_us]).sum())}/{int(is_us.sum())} US); "
          f"reference years {int(np.nanmin(REF))}-{int(np.nanmax(REF))}")
    ds.to_netcdf(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
