#!/usr/bin/env python
"""
15_extend_central_aslr.py

Produce the CENTRAL attributable sea-level-rise (ASLR) series used as the
counterfactual-removal input for the 1970-2025 exceedance deliverables.

"Central estimate only, no uncertainty" (user decision): we take the single
MID-scenario, q=0.5 slice of the validated 2025-extension product and drop all
scenario / quantile / uncertainty machinery.

Input:
  analysis_data/total_aslr_at_gesla_extended_to_2025.nc
    - from the 2025_extension work (linear-fit extension of total ASLR 2018->2025).
    - total_aslr_extended_mean(quantile, scenario, station, time): original ASLR
      through 2018 + linear-mean extension 2019-2025, mm relative to 1900.
    - station axis = v3 GESLA indexing (0..3641), matching filtered_stns_meta.csv.

Output:
  analysis_data/total_aslr_central_1900_2025.nc
    - total_aslr_central(station, time): the MID/q0.5 central series, 1900-2025.
    - station_names / latitude / longitude carried through for joins.
    - v3 station indexing preserved; nb17 maps GESLA-4 gauges -> v3 index by filename.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "analysis_data"
SRC = ANALYSIS / "total_aslr_at_gesla_extended_to_2025.nc"
OUT = ANALYSIS / "total_aslr_central_1900_2026.nc"
EXTEND_TO = 2026   # ASLR values future-proofed to 2026; flood counts stay <=2025 (obs-bounded)

CENTRAL_SCENARIO = "MID"
CENTRAL_QUANTILE = 0.5


def main() -> int:
    ds = xr.open_dataset(SRC)

    mean = ds["total_aslr_extended_mean"].sel(
        scenario=CENTRAL_SCENARIO, quantile=CENTRAL_QUANTILE, drop=True
    )
    orig = ds["total_aslr_original"].sel(
        scenario=CENTRAL_SCENARIO, quantile=CENTRAL_QUANTILE, drop=True
    )

    # --- sanity: extended series must equal the original for years <= 2018 -------
    hist = mean.sel(time=slice(1900, 2018))
    orig_hist = orig.sel(time=slice(1900, 2018))
    both = hist.notnull() & orig_hist.notnull()
    max_abs = float(np.abs((hist - orig_hist).where(both)).max())
    if max_abs > 1e-6:
        raise SystemExit(
            f"[fail] extended_mean != original over 1900-2018 (max |diff| = {max_abs:g} mm); "
            "the extension may not simply append post-2018 years."
        )
    n_ext = int((mean.time > 2018).sum())
    print(f"[check] extended_mean == original through 2018 (max|diff|={max_abs:.2e} mm); "
          f"{n_ext} extension years (2019-{int(mean.time.max())})")

    # Extend one more year to EXTEND_TO on the same 2000-2018 linear fit line.
    # The post-2018 series is already linear, so each step = the fit slope; extrapolate
    # by one step: x_{n+1} = 2*x_n - x_{n-1}. NaN stations propagate to NaN (correct).
    last = int(mean.time.max())
    for y in range(last + 1, EXTEND_TO + 1):
        nxt = (2 * mean.sel(time=y - 1) - mean.sel(time=y - 2)).assign_coords(time=y).expand_dims("time")
        mean = xr.concat([mean, nxt], dim="time")
    print(f"[extend] ASLR values now span 1900-{int(mean.time.max())} "
          f"(added {EXTEND_TO - last} yr past the source's {last})")

    central = mean.rename("total_aslr_central")
    out = central.to_dataset()
    for c in ("station_names", "station_latitudes", "station_longitudes"):
        if c in ds:
            out[c] = ds[c]

    out["total_aslr_central"].attrs.update(
        units="mm",
        long_name="Central attributable sea-level rise (MID scenario, q0.5), relative to 1900",
        baseline="1900",
        scenario=CENTRAL_SCENARIO,
        quantile=CENTRAL_QUANTILE,
        note=("Central estimate only; no uncertainty. Original attribution through 2018, "
              "linear-fit (2000-2018) mean extension 2019-2025. Subtract from observed "
              "sea level (mm->m) to form the counterfactual."),
    )
    out.attrs.update(
        source=str(SRC.name),
        station_indexing="v3 GESLA (matches analysis_data/filtered_stns_meta.csv)",
        created_by="15_extend_central_aslr.py",
    )

    n_stn = out.sizes["station"]
    finite = int(out["total_aslr_central"].sel(time=EXTEND_TO).notnull().sum())
    print(f"[write] {OUT.name}: station={n_stn}, time=1900-{int(out.time.max())}, "
          f"finite @{EXTEND_TO}: {finite}")
    out.to_netcdf(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
