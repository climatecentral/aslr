#!/usr/bin/env python
"""
18_build_deliverable_tables.py

Build the Science -> Tech deliverable tables from the validated central-estimate
exceedance counts (nb17) + central ASLR (nb15/19), in the column schema fixed on
Notion (TASK-889).

Two products (central estimate only; quantile=0.5, scenario='central'):
  U.S.    : NWS-minor high-tide-flooding days -> deliverable_US_NWS_flood_days_1950_2025.csv
  non-U.S.: 2-sigma extreme-water-level days  -> deliverable_nonUS_2sigma_days_1950_2025.csv
            (retained for posterity / international extension)

Per-station window (approved closure, D. Rizza): each station has a reference_year =
max(earliest seasonally-complete year, 1900). The two total_* columns are defined over
[reference_year, 2026] -- the same window for observed and attributable, so they compare.

Units: ALL sea-level quantities in millimetres.
  - ASLR_[YYYY]           : central attributable SLR, mm relative to 1900, 1950-2026
  - MINOR/2SIGMA threshold: mm (Station Datum for US NWS; local datum for 2-sigma)
  - reference_year        : start year (19XX) of the per-station total window
  - total_attributable_mm : ASLR_2026 - ASLR_reference_year (mm)
  - total_observed_mm     : full-record OLS slope x (2026 - reference_year) (mm, nb17)

Exceedance columns (integer flood-day counts, per year, reported since each station's earliest
full year through 2025; earlier years NaN):
  observed_exceed_<LEVEL>_[YYYY]     : days/yr the daily-max level exceeds the threshold
  attributable_exceed_<LEVEL>_[YYYY] : observed - counterfactual (counterfactual not shipped)
where <LEVEL> = MINOR (US) or 2SIGMA (non-US).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "analysis_data"
OUTDIR = ANALYSIS / "deliverables"
SRC = ANALYSIS / "exceedances_1950_2026_central.nc"
ASLR = ANALYSIS / "total_aslr_central_all.nc"
META = ANALYSIS / "filtered_stns_meta.csv"

ASLR_Y0, ASLR_Y1 = 1950, 2026   # shipped ASLR_[YYYY] range
EXC_Y0, EXC_Y1 = 1950, 2025     # shipped exceedance range: complete through 2025 on GESLA-4.1
                                # (2026 partial, ~through May; kept in nb17 nc only)


def parse_site_id(filename: str, site_code: str) -> str:
    """US NOAA records embed the CO-OPS id: '<name>-<id>-usa-noaa'. Else fall back to site_code."""
    parts = str(filename).split("-")
    if str(filename).endswith("-noaa") and len(parts) >= 2 and parts[1].isdigit():
        return parts[1]
    return str(site_code)


def build_table(ds: xr.Dataset, aslr: xr.DataArray, meta: pd.DataFrame,
                mask: np.ndarray, level: str, threshold_col: str) -> pd.DataFrame:
    sub = ds.sel(station=ds.station.values[mask])
    exc_years = np.arange(EXC_Y0, EXC_Y1 + 1)
    aslr_years = np.arange(ASLR_Y0, ASLR_Y1 + 1)
    rows = []
    for j, s in enumerate(sub.station.values):
        s = int(s)
        a = aslr.sel(station=s)
        aslr_by_year = {int(y): float(a.sel(time=y)) for y in aslr_years}

        fn = str(sub["filename"].values[j])
        try:
            operator = str(meta["contributor_abbreviated"].iloc[s])
            site_code = meta["site_code"].iloc[s]
        except (KeyError, IndexError):
            operator, site_code = "", ""

        # Per-station window (approved closure): reference_year = max(earliest full year, 1900).
        # Totals run [reference_year, 2026] for both observed and attributable; exceedances start
        # at the earliest full year (earlier partial/absent years left NaN).
        efy = sub["earliest_full_year"].values[j]
        ref = sub["reference_year"].values[j]
        ref_i = int(ref) if np.isfinite(ref) else None
        total_attr = (aslr_by_year[ASLR_Y1] - float(a.sel(time=ref_i))) if ref_i is not None else np.nan

        rec = {
            "station": s,
            "station_name": str(sub["site_name"].values[j]),
            "site_id": parse_site_id(fn, site_code),
            "station_operator": operator,
            "latitude": float(sub["latitude"].values[j]),
            "longitude": float(sub["longitude"].values[j]),
            threshold_col: float(sub["threshold_value_m"].values[j]) * 1000.0,
            "reference_year": ref_i if ref_i is not None else np.nan,
            "total_observed_mm": float(sub["total_observed_mm"].values[j]),
            "total_attributable_mm": total_attr,
            "quantile": 0.5,
            "scenario": "central",
        }
        for y in aslr_years:
            rec[f"ASLR_{y}"] = aslr_by_year[y]

        obs = sub["observed_counts"].isel(station=j).sel(time=exc_years).values
        att = sub["attributable_counts"].isel(station=j).sel(time=exc_years).values
        start = int(efy) if np.isfinite(efy) else EXC_Y0
        for i, y in enumerate(exc_years):
            before = y < start        # only report exceedances since the earliest full year (19XX)
            rec[f"observed_exceed_{level}_{y}"] = np.nan if before else obs[i]
            rec[f"attributable_exceed_{level}_{y}"] = np.nan if before else att[i]
        rows.append(rec)
    return pd.DataFrame(rows)


ABOUT = """\
About these data - Attributable coastal-flood exceedances at tide gauges (1950-2025)
====================================================================================

WHAT THIS IS
  For each tide gauge, for every year since its earliest full year (19XX) through 2025,
  two flood-day counts:
    observed_exceed_<LEVEL>_YYYY      - flood days that actually occurred.
    attributable_exceed_<LEVEL>_YYYY  - flood days ATTRIBUTABLE to human-caused
                                        sea-level rise (observed minus counterfactual).
  A counterfactual count (observed level minus attributable SLR, re-thresholded)
  is used to derive the attributable column but is NOT shipped.

TWO PRODUCTS
  U.S. gauges (LEVEL=MINOR)  : a "flood day" exceeds NOAA National Weather Service
                               (NWS) MINOR high-tide-flooding level (Station Datum).
  non-U.S. gauges (LEVEL=2SIGMA): a "flood day" exceeds the local 2-sigma extreme
                               water level = mean + 2*std of daily-high water 2002-2018.

UNITS
  All sea-level quantities are in MILLIMETRES.
    ASLR_YYYY               : central attributable SLR, mm relative to 1900 (1950-2026).
    <LEVEL>_threshold       : flood threshold in mm above the gauge datum.
    reference_year          : 19XX = max(earliest seasonally-complete year, 1900) for this gauge.
    total_attributable_mm   : ASLR_2026 - ASLR_reference_year.
    total_observed_mm       : full-record OLS gauge trend (seasonally-guarded annual means,
                              month >=15 days, year =12 months; NOAA/PSMSL) x (2026 - reference_year).
  Both totals share the [reference_year, 2026] window so they are directly comparable. A gauge is
  eligible only if it has >=19 complete years in 1993-2020 (one 18.6-yr lunar nodal cycle).

FIXED FIELDS
  quantile = 0.5 ; scenario = 'central' (MID-scenario median attributable rise;
  uncertainty NOT propagated here).  ASLR 2019-2026 uses a linear extension fit 2000-2018.

SOURCES
  Observations : GESLA-4.1 tide-gauge database (July 2026 release; records to ~2026-05).
  Attribution  : Gilford et al. 2026 (Science Advances) attributable SLR budget.

CAVEATS
  - Central estimate only; no uncertainty bounds.
  - Thresholds held fixed in time.
  - Coverage varies by gauge: early years are NaN where the record does not yet exist;
    2026 is withheld (partial, ~through May on GESLA-4.1) but retained in the internal nb17 netCDF.
  - attributable can be slightly negative where local ASLR is negative (land uplift).
"""


def main() -> int:
    OUTDIR.mkdir(exist_ok=True)
    ds = xr.open_dataset(SRC)
    aslr = xr.open_dataset(ASLR)["total_aslr_central"]
    meta = pd.read_csv(META)

    deliv = ds["deliverable"].values.astype(str)
    us = build_table(ds, aslr, meta, deliv == "US_NWS_minor", "MINOR",
                     "MINOR_NWS_threshold").sort_values("site_id")
    non = build_table(ds, aslr, meta, deliv == "nonUS_2sigma", "2SIGMA",
                      "twosigma_threshold").sort_values("station")

    us_path = OUTDIR / "deliverable_US_NWS_flood_days_1950_2025.csv"
    non_path = OUTDIR / "deliverable_nonUS_2sigma_days_1950_2025.csv"
    us.to_csv(us_path, index=False)
    non.to_csv(non_path, index=False)
    (OUTDIR / "ABOUT_deliverables.txt").write_text(ABOUT)

    print(f"[write] {us_path.relative_to(REPO)}  ({len(us)} US gauges, {us.shape[1]} cols)")
    print(f"[write] {non_path.relative_to(REPO)}  ({len(non)} non-US gauges, {non.shape[1]} cols)")
    print(f"[write] {(OUTDIR/'ABOUT_deliverables.txt').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
