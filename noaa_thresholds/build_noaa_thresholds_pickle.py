#!/usr/bin/env python3
"""Build a station-indexed threshold artifact for NOAA minor flood levels.

Outputs are aligned to the station index used throughout the notebooks
(i.e., row order of `analysis_data/filtered_stns_meta.csv`).

The NOAA GESLA records (`*-noaa`) are on Station Datum (STND). This script
therefore populates thresholds only for meta rows whose selected record
ends with `-noaa`, and reads thresholds from `noaa_thresholds/flood_thresholds_STND.csv`.

Default threshold source is NWS. If an NWS threshold is missing, the default
value is left as NaN (no fallback to NOS).

Writes:
- analysis_data/NOAA_minor_thresholds_STND.pkl
- analysis_data/NOAA_minor_thresholds_STND_indexed.csv
"""

import csv
import pickle
import re
from pathlib import Path

import numpy as np


def read_csv_rows(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def to_float_or_nan(x):
    if x is None:
        return np.nan
    s = str(x).strip()
    if not s:
        return np.nan
    try:
        return float(s)
    except ValueError:
        return np.nan


def extract_station_id(meta_row):
    sid = (meta_row.get("site_code") or "").strip()
    if sid:
        return sid
    fn = (meta_row.get("filename") or "").strip()
    m = re.search(r"-(\d+)-", fn)
    return m.group(1) if m else ""


def main() -> int:
    meta_path = Path("analysis_data/filtered_stns_meta.csv")
    thresholds_path = Path("noaa_thresholds/flood_thresholds_STND.csv")

    out_pkl = Path("analysis_data/NOAA_minor_thresholds_STND.pkl")
    out_csv = Path("analysis_data/NOAA_minor_thresholds_STND_indexed.csv")

    meta = read_csv_rows(meta_path)
    n = len(meta)

    noaa_rows = [
        r
        for r in read_csv_rows(thresholds_path)
        if r.get("station_id") and not r["station_id"].startswith("#")
    ]
    noaa_by_id = {r["station_id"].strip(): r for r in noaa_rows}

    nos = np.full((n,), np.nan, dtype=float)
    nws = np.full((n,), np.nan, dtype=float)

    filled = 0
    for idx, row in enumerate(meta):
        fn = (row.get("filename") or "").strip()
        if not fn.endswith("-noaa"):
            continue

        sid = extract_station_id(row)
        if not sid:
            continue

        thr = noaa_by_id.get(sid)
        if not thr:
            continue

        nos[idx] = to_float_or_nan(thr.get("nos_minor_m"))
        nws[idx] = to_float_or_nan(thr.get("nws_minor_m"))
        filled += 1

    payload = {
        "NOS_minor_STND": nos,
        "NWS_minor_STND": nws,
        "NOAA_minor_STND": nws,
        "default_minor_source": "NWS",
        "source_csv": str(thresholds_path),
        "meta_csv": str(meta_path),
        "notes": (
            "Values are meters relative to Station Datum (STND). Populated only for meta rows "
            "whose selected GESLA record is NOAA (filename ends with -noaa). Missing thresholds remain NaN. "
            "Default NOAA minor threshold is NWS (no fallback to NOS)."
        ),
    }

    out_pkl.parent.mkdir(parents=True, exist_ok=True)
    with out_pkl.open("wb") as f:
        pickle.dump(payload, f)

    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "station_index",
                "station_id",
                "filename",
                "site_name",
                "datum_information",
                "NOAA_minor_STND_m",
                "NOS_minor_STND_m",
                "NWS_minor_STND_m",
            ],
        )
        w.writeheader()
        for idx, row in enumerate(meta):
            w.writerow(
                {
                    "station_index": idx,
                    "station_id": extract_station_id(row),
                    "filename": (row.get("filename") or "").strip(),
                    "site_name": row.get("site_name") or "",
                    "datum_information": row.get("datum_information") or "",
                    "NOAA_minor_STND_m": "" if np.isnan(nws[idx]) else f"{nws[idx]:.3f}",
                    "NOS_minor_STND_m": "" if np.isnan(nos[idx]) else f"{nos[idx]:.3f}",
                    "NWS_minor_STND_m": "" if np.isnan(nws[idx]) else f"{nws[idx]:.3f}",
                }
            )

    print("meta_rows", n)
    print("threshold_rows", len(noaa_by_id))
    print("filled_rows_with_noaa_threshold_entry", filled)
    print("nos_defined", int(np.isfinite(nos).sum()))
    print("nws_defined", int(np.isfinite(nws).sum()))
    print("wrote", out_pkl)
    print("wrote", out_csv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
