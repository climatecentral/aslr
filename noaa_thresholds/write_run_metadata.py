#!/usr/bin/env python3
"""
Write a provenance/metadata JSON describing the current NOAA STND exceedance run.

Writes (local to noaa_thresholds/):
  noaa_thresholds/analysis_data/run_metadata.json
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np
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


def sha256_file(path: Path) -> Optional[str]:
    if not path.exists():
        return None
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_info(path: Path) -> Dict[str, Any]:
    if not path.exists():
        return {"path": str(path), "exists": False}
    st = path.stat()
    return {
        "path": str(path),
        "exists": True,
        "bytes": int(st.st_size),
        "mtime_utc": datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).isoformat(),
        "sha256": sha256_file(path),
    }


def try_git_head(repo_root: Path) -> Optional[str]:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(repo_root),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out or None
    except Exception:
        return None


def main() -> int:
    now = datetime.now(timezone.utc).isoformat()

    # local (noaa_thresholds/)
    outpath = assert_local_output_path("./analysis_data/run_metadata.json")
    outpath.parent.mkdir(parents=True, exist_ok=True)

    # inputs/outputs we care about
    p_thresholds_csv = Path("./flood_thresholds_STND.csv")
    p_station_list = Path("./stations_from_filtered_meta_noaa.csv")
    p_per_station_dir = Path("./analysis_data/noaa_stnd_exceedances")
    p_agg_nc = Path("./analysis_data/noaa_exceedances_at_gesla.nc")
    p_dead_ids = Path("./analysis_data/DeadIDs_noaa_stnd.pkl")
    p_summary_csv = Path("./analysis_data/station_exceedance_summary.csv")

    # load aggregate dataset for dims/coords
    ds = xr.open_dataset(p_agg_nc) if p_agg_nc.exists() else None
    if ds is not None:
        threshold_names = (
            ds["threshold_name"].values.astype(str).tolist()
            if "threshold_name" in ds.coords
            else None
        )
        scenarios = ds["scenario"].values.astype(str).tolist() if "scenario" in ds.coords else None
        quantiles = (
            [float(x) for x in ds["quantile"].values.tolist()]
            if "quantile" in ds.coords
            else None
        )
        station_count = int(ds.sizes.get("station", -1))
    else:
        threshold_names = scenarios = quantiles = None
        station_count = None

    per_station_files = sorted(p_per_station_dir.glob("s*.nc")) if p_per_station_dir.exists() else []

    meta: Dict[str, Any] = {
        "generated_utc": now,
        "purpose": "NOAA NWS minor flood threshold exceedances in station datum (STND); NWS is default; missing NWS -> NaN/excluded.",
        "defaults": {"threshold_source": "NWS", "datum": "STND", "default_slice": {"scenario": "MID", "quantile": 0.5}},
        "environment": {
            "python": sys.version.split()[0],
            "executable": sys.executable,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "xarray": xr.__version__,
        },
        "git": {"head": try_git_head(Path("..").resolve())},
        "files": {
            "thresholds_csv": file_info(p_thresholds_csv),
            "station_list_csv": file_info(p_station_list),
            "per_station_dir": {
                "path": str(p_per_station_dir),
                "exists": p_per_station_dir.exists(),
                "n_files": len(per_station_files),
            },
            "aggregate_netcdf": file_info(p_agg_nc),
            "dead_ids_pickle": file_info(p_dead_ids),
            "station_summary_csv": file_info(p_summary_csv),
        },
        "dataset": {
            "station_count": station_count,
            "threshold_names": threshold_names,
            "scenarios": scenarios,
            "quantiles": quantiles,
        },
    }

    outpath.write_text(json.dumps(meta, indent=2, sort_keys=False) + "\n")
    print("Wrote:", outpath)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

