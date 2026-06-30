#!/usr/bin/env python3
"""Build a station-indexed exceedance-threshold artifact for NOAA stations (STND).

This is intended to plug into `noaa_thresholds/11STND_calculate_noaa_exceedances.ipynb`
as a replacement for the EWL-based thresholds when computing exceedances
against NOAA flood thresholds.

Key assumptions:
- Thresholds are taken from `analysis_data/NOAA_minor_thresholds_STND.pkl`,
  whose default is NWS minor flood threshold in meters relative to STND.
- The GESLA records selected for NOAA stations (filenames ending with `-noaa`)
  are also on Station Datum (STND), so exceedances can be computed directly.

Output:
- analysis_data/NOAA_exceedance_thresholds_STND.pkl
"""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> int:
    repo_root = Path(".")
    meta_path = repo_root / "analysis_data" / "filtered_stns_meta.csv"
    noaa_minor_path = repo_root / "analysis_data" / "NOAA_minor_thresholds_STND.pkl"
    out_path = repo_root / "analysis_data" / "NOAA_exceedance_thresholds_STND.pkl"

    meta = pd.read_csv(meta_path)
    n_stations = len(meta)

    payload = pickle.load(noaa_minor_path.open("rb"))
    if "NOAA_minor_STND" not in payload:
        raise KeyError(
            "Expected key 'NOAA_minor_STND' in "
            f"{noaa_minor_path}. Regenerate with noaa_thresholds/build_noaa_thresholds_pickle.py"
        )

    thresholds = np.asarray(payload["NOAA_minor_STND"], dtype=float)
    if thresholds.shape != (n_stations,):
        raise ValueError(
            f"Expected NOAA_minor_STND shape {(n_stations,)}, got {thresholds.shape}."
        )

    # We only expect these thresholds to be compatible with selected NOAA records.
    filenames = meta["filename"].astype(str).str.strip()
    is_noaa_record = filenames.str.endswith("-noaa").to_numpy()

    threshold_values = thresholds.copy()
    threshold_values[~is_noaa_record] = np.nan

    out = {
        "threshold_names": ["NWS_minor_STND"],
        "threshold_values": threshold_values.reshape((n_stations, 1)),
        "threshold_units": "meters",
        "threshold_datum": "STND",
        "default_minor_source": payload.get("default_minor_source", "NWS"),
        "meta_csv": str(meta_path),
        "source_pickle": str(noaa_minor_path),
        "notes": (
            "Station-indexed exceedance thresholds aligned to analysis_data/filtered_stns_meta.csv. "
            "Values are meters relative to Station Datum (STND). Default threshold is NWS minor flood "
            "threshold; missing values remain NaN (no fallback). Values are set to NaN for stations whose "
            "selected GESLA record is not NOAA (filename does not end with -noaa)."
        ),
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("wb") as f:
        pickle.dump(out, f)

    finite = int(np.isfinite(out["threshold_values"][:, 0]).sum())
    print("meta_rows", n_stations)
    print("noaa_selected_records", int(is_noaa_record.sum()))
    print("thresholds_defined", finite)
    print("wrote", out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
