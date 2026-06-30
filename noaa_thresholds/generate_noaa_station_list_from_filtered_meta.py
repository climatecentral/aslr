#!/usr/bin/env python3
"""Generate a CO-OPS station list from `analysis_data/filtered_stns_meta.csv`.

Goal: maximize overlap between the repo's selected NOAA GESLA records and the
NOAA flood-threshold fetch step.

We include only rows whose selected GESLA record ends with `-noaa` and for which
we can extract a numeric station id.

Output CSV format matches `fetch-flood-thresholds.py` which expects a column
named `NOAA ID`.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd


def extract_station_id(row: pd.Series) -> str:
    site_code = str(row.get("site_code") or "").strip()
    if site_code.isdigit():
        return site_code

    filename = str(row.get("filename") or "").strip()
    match = re.search(r"-(\d+)-", filename)
    return match.group(1) if match else ""


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate NOAA station list from analysis_data/filtered_stns_meta.csv (-noaa records only)."
    )
    parser.add_argument(
        "--meta",
        type=str,
        default="analysis_data/filtered_stns_meta.csv",
        help=(
            "Path to filtered station metadata CSV (default: analysis_data/filtered_stns_meta.csv). "
            "If not found, falls back to ../analysis_data/filtered_stns_meta.csv."
        ),
    )
    parser.add_argument(
        "--output",
        type=str,
        default="stations_from_filtered_meta_noaa.csv",
        help="Output CSV path (default: stations_from_filtered_meta_noaa.csv)",
    )
    args = parser.parse_args()

    meta_path = Path(args.meta)
    if not meta_path.exists():
        fallback = Path("../analysis_data/filtered_stns_meta.csv")
        if fallback.exists():
            meta_path = fallback
        else:
            raise FileNotFoundError(
                f"Could not find metadata CSV at {Path(args.meta)} or {fallback}. "
                "Run from repo root, or pass --meta explicitly."
            )
    out_path = Path(args.output)

    meta = pd.read_csv(meta_path)
    filenames = meta["filename"].astype(str).str.strip()
    is_noaa = filenames.str.endswith("-noaa")
    meta_noaa = meta.loc[is_noaa].copy()

    meta_noaa["NOAA ID"] = meta_noaa.apply(extract_station_id, axis=1)
    meta_noaa["NOAA ID"] = meta_noaa["NOAA ID"].astype(str).str.strip()
    meta_noaa = meta_noaa.loc[meta_noaa["NOAA ID"].str.fullmatch(r"\d+")]

    out_df = (
        meta_noaa[["NOAA ID", "site_name", "filename", "site_code"]]
        .drop_duplicates(subset=["NOAA ID"])
        .sort_values("NOAA ID")
        .reset_index(drop=True)
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, index=False)

    print("meta_rows", len(meta))
    print("noaa_selected_records", int(is_noaa.sum()))
    print("numeric_station_ids", len(out_df))
    print("wrote", out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
