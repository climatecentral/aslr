#!/usr/bin/env python
"""
19_integrate_new_stations.py

Fold the budget-closed genuinely-new GESLA-4 stations (08b) into the deliverable:
  - expanded manifest  = base v3-authoritative manifest (nb16) + new closed NON-US gauges
    (new US closed gauges are excluded: they lack an NWS-minor threshold, and their
     locations are already represented by the NOAA record in the US product).
  - combined central ASLR = v3 central (nb15) concatenated with the new stations (08b),
    so nb17 can look up ASLR by station id (v3 ids 0..3641, new ids 100000+).

Outputs:
  analysis_data/deliverable_gauge_manifest_all.csv
  analysis_data/total_aslr_central_all.nc
"""
from __future__ import annotations
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from joblib import Parallel, delayed

REPO = Path(__file__).resolve().parent
A = REPO / "analysis_data"
G4_DIR = REPO / "gesla4" / "input_data" / "GESLA4"

# Same nodal-length closure guard as nb16: >= 1 full 18.61-yr lunar nodal cycle of
# seasonally-complete years (month >= 15 days, year = 12 months) in the 1993-2020 window,
# use_flag-cleaned. Applied here so the new non-US closed gauges meet the same bar as the
# v3-authoritative set already filtered in nb16.
MIN_CLOSURE_YEARS = 19
CLOSURE_WINDOW = (1993, 2020)
MONTH_MIN_DAYS, YEAR_MIN_MONTHS = 15, 12


def complete_years_in_window(fn: str, y0: int, y1: int) -> int:
    """Seasonally-complete calendar years in [y0, y1] (use_flag-cleaned). Mirror of nb16."""
    try:
        df = pd.read_csv(G4_DIR / fn, skiprows=41, sep=r"\s+",
                         names=["date", "time", "sea_level", "qc_flag", "use_flag"], engine="python")
    except Exception:
        return 0
    dt = pd.to_datetime(df["date"] + " " + df["time"], errors="coerce")
    sl = pd.Series(df["sea_level"].to_numpy(), index=dt)
    sl = sl[df["use_flag"].to_numpy() == 1].dropna()
    sl = sl[~sl.index.duplicated()]
    daily = sl.resample("D").mean().dropna()
    if daily.empty:
        return 0
    ym = pd.DataFrame({"v": daily.to_numpy(), "y": daily.index.year, "m": daily.index.month})
    mon = ym.groupby(["y", "m"])["v"].agg(mean="mean", days="count")
    mon = mon[mon["days"] >= MONTH_MIN_DAYS]
    g = mon.groupby(level="y")
    ok = g.size()
    ok = ok[ok >= YEAR_MIN_MONTHS].index.to_numpy()
    ok = ok[(ok >= y0) & (ok <= y1)]
    return int(len(ok))


def main():
    base = pd.read_csv(A / "deliverable_gauge_manifest.csv")
    newc = xr.open_dataset(A / "total_aslr_central_NEW_1900_2026.nc")
    cand = pd.read_csv(A / "new_closure_candidates.csv")
    site = dict(zip(cand.filename, cand.site_name))
    endy = dict(zip(cand.filename, cand.end_year))

    # Candidate new non-US closed gauges (new US closed gauges have no NWS-minor threshold).
    cand_new = [(int(sid), str(newc.filename.values[i]), str(newc.country.values[i]), i)
                for i, sid in enumerate(newc.station.values)
                if str(newc.country.values[i]) != "USA"]

    y0, y1 = CLOSURE_WINDOW
    cyrs = Parallel(n_jobs=8)(delayed(complete_years_in_window)(fn, y0, y1) for _, fn, _, _ in cand_new)

    rows, dropped = [], 0
    for (sid, fn, ctry, i), ny in zip(cand_new, cyrs):
        if ny < MIN_CLOSURE_YEARS:          # same nodal-length closure guard as nb16
            dropped += 1
            continue
        rows.append(dict(
            v3_index=sid, filename=fn, site_name=site.get(fn, ""),
            country=ctry,
            latitude=float(newc.station_latitudes.values[i]),
            longitude=float(newc.station_longitudes.values[i]),
            is_us=False, deliverable="nonUS_2sigma", threshold_type="EWL_2sigma",
            threshold_value_m=np.nan, closure_years_1993_2020=int(ny),
            v4_end_year=endy.get(fn, np.nan),
        ))
    newrows = pd.DataFrame(rows)
    exp = pd.concat([base, newrows], ignore_index=True)
    exp.to_csv(A / "deliverable_gauge_manifest_all.csv", index=False)

    v3c = xr.open_dataset(A / "total_aslr_central_1900_2026.nc")[["total_aslr_central"]]
    comb = xr.concat([v3c, newc[["total_aslr_central"]]], dim="station")
    comb.to_netcdf(A / "total_aslr_central_all.nc")

    print(f"[expand] base {len(base)} + new non-US {len(newrows)} "
          f"(dropped {dropped} on closure guard >= {MIN_CLOSURE_YEARS} yr) = {len(exp)} deliverable gauges")
    print(f"  US {int((exp.deliverable=='US_NWS_minor').sum())} | "
          f"non-US {int((exp.deliverable=='nonUS_2sigma').sum())}")
    print(f"[combined central] {comb.sizes['station']} stations "
          f"(v3 {v3c.sizes['station']} + new {newc.sizes['station']})")


if __name__ == "__main__":
    raise SystemExit(main())
