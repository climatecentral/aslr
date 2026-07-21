#!/usr/bin/env python
"""
16_assemble_deliverable_thresholds.py

Assemble the deliverable gauge manifest + fixed exceedance thresholds.

Thresholds are FROZEN (per project decision) and reused from the published
artifacts, keyed to the v3 station index. Nothing is recomputed here:
  - Non-U.S. gauges -> EWL 2-sigma level  (EWL_thresholds.pkl['2sigma_2002_2018'])
  - U.S. gauges     -> NWS-minor STND     (NOAA_exceedance_thresholds_STND.pkl)

Deliverable universe = authoritative (ASLR-bearing budget-closure) gauges that
also pass the GESLA-4 QC (nb14) AND have the relevant threshold AND central ASLR (nb15)
AND clear the nodal-length closure guard (>= 19 seasonally-complete years in 1993-2020,
one full 18.61-yr lunar nodal cycle; see MIN_CLOSURE_YEARS).

Output:
  analysis_data/deliverable_gauge_manifest.csv
    one row per shippable gauge:
      v3_index, filename, site_name, country, is_us, deliverable ('US_NWS_minor'|'nonUS_2sigma'),
      threshold_type, threshold_value_m, closure_years_1993_2020, v4_end_year
    nb17 iterates this manifest, loading each gauge's GESLA-4.1 record and counting
    observed + counterfactual exceedances above threshold_value_m over 1950-2026.
"""
from __future__ import annotations

import sys
from pathlib import Path
import pickle

import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed

# The frozen threshold/closure pickles were written under numpy >= 2.0, which renamed
# numpy.core -> numpy._core. Alias it back so numpy 1.x (this env) can unpickle them.
for _m in ("numpy._core", "numpy._core.multiarray", "numpy._core.numeric",
           "numpy._core._multiarray_umath"):
    if _m not in sys.modules:
        try:
            sys.modules[_m] = __import__(_m.replace("_core", "core"), fromlist=["x"])
        except Exception:
            pass

REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "analysis_data"
G4_DIR = REPO / "gesla4" / "input_data" / "GESLA4"
G4_META = G4_DIR / "GESLA4_metadata.csv"
OUT = ANALYSIS / "deliverable_gauge_manifest.csv"

# Closure-trend length guard: require the 1993-2020 budget-closure window to contain at
# least one full 18.6-yr lunar nodal cycle of seasonally-complete years, so the nodal tide
# averages out of the observed trend rather than aliasing into it. use_flag-cleaned.
MIN_CLOSURE_YEARS = 19
CLOSURE_WINDOW = (1993, 2020)
MONTH_MIN_DAYS, YEAR_MIN_MONTHS = 15, 12


def complete_years_in_window(fn: str, y0: int, y1: int) -> int:
    """Count seasonally-complete calendar years (month >= 15 days, year = 12 months) in [y0, y1].

    Uses the GESLA use_flag (1 = usable) as the authoritative mask -- the numeric NULL VALUE
    header is unreliable (some contributors use positive fills like 99.999 / 9999999.99).
    """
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


def main() -> int:
    v3 = pd.read_csv(ANALYSIS / "filtered_stns_meta.csv")
    rec = pd.read_csv(ANALYSIS / "v3_v4_station_reconciliation.csv")
    ewl2s = pickle.load(open(ANALYSIS / "EWL_thresholds.pkl", "rb"))["2sigma_2002_2018"]
    nws = pickle.load(open(ANALYSIS / "NOAA_exceedance_thresholds_STND.pkl", "rb"))["threshold_values"][:, 0]
    central = xr.open_dataset(ANALYSIS / "total_aslr_central_1900_2026.nc")["total_aslr_central"]

    bc = pickle.load(open(ANALYSIS / "GESLA_BudgetClosure.pkl", "rb"))
    try:
        dead = pickle.load(open(ANALYSIS / "DeadIDs.pkl", "rb"))
    except FileNotFoundError:
        dead = np.array([])
    auth = set(int(i) for i in bc["combinedclosed_valid_i"]) - set(int(i) for i in np.ravel(dead))

    v4 = pd.read_csv(G4_META, low_memory=False)
    v4.columns = [c.strip() for c in v4.columns]
    v4end = dict(zip(v4["FILE NAME"].astype(str), pd.to_datetime(v4["END DATE/TIME"], errors="coerce").dt.year))

    passes = set(rec.loc[rec["passes_v4_qc"], "v3_index"])

    # Candidate gauges that pass upstream gates + have a finite threshold and central ASLR.
    candidates = []
    for i in sorted(auth & passes):
        fn = str(v3["filename"].iloc[i])
        is_us = str(v3["country"].iloc[i]) == "USA"
        if not bool(np.isfinite(central.sel(station=i).sel(time=2025))):
            continue
        thr = nws[i] if is_us else ewl2s[i]
        if not np.isfinite(thr):
            continue
        candidates.append((i, fn, is_us, float(thr)))

    # Closure-trend length guard (>= MIN_CLOSURE_YEARS complete years in the 1993-2020 window).
    y0, y1 = CLOSURE_WINDOW
    cyrs = Parallel(n_jobs=8)(delayed(complete_years_in_window)(fn, y0, y1) for _, fn, _, _ in candidates)

    rows, dropped_us = [], 0
    for (i, fn, is_us, thr), ny in zip(candidates, cyrs):
        if ny < MIN_CLOSURE_YEARS:
            dropped_us += int(is_us)
            continue
        deliv = "US_NWS_minor" if is_us else "nonUS_2sigma"
        ttype = "NWS_minor" if is_us else "EWL_2sigma"
        rows.append({
            "v3_index": i,
            "filename": fn,
            "site_name": v3["site_name"].iloc[i],
            "country": v3["country"].iloc[i],
            "latitude": float(v3["latitude"].iloc[i]),
            "longitude": float(v3["longitude"].iloc[i]),
            "is_us": is_us,
            "deliverable": deliv,
            "threshold_type": ttype,
            "threshold_value_m": thr,
            "closure_years_1993_2020": int(ny),
            "v4_end_year": v4end.get(fn, np.nan),
        })

    man = pd.DataFrame(rows).sort_values(["deliverable", "v3_index"]).reset_index(drop=True)
    man.to_csv(OUT, index=False)

    us = man[man["deliverable"] == "US_NWS_minor"]
    nonus = man[man["deliverable"] == "nonUS_2sigma"]
    print(f"[manifest] {OUT.name}: {len(man)} shippable gauges "
          f"(closure guard >= {MIN_CLOSURE_YEARS} yr in {y0}-{y1})")
    print(f"  US  (NWS-minor): {len(us)}  (dropped {dropped_us} US on guard)  | reach 2025: {int((us['v4_end_year']>=2025).sum())}")
    print(f"  non-US (2sigma): {len(nonus)}  | reach 2025: {int((nonus['v4_end_year']>=2025).sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
