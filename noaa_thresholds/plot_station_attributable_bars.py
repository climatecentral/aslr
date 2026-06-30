#!/usr/bin/env python3
"""
Create per-station barplots of attributable exceedance counts over time.

Reads:
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc

Writes (local to noaa_thresholds/):
  noaa_thresholds/figures/station_attributable_bars/*.png
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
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


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--threshold-name",
        default=None,
        help="Threshold name to plot (default: first in file)",
    )
    args = parser.parse_args()

    datapath = "./analysis_data/noaa_exceedances_at_gesla.nc"
    assert_local_output_path(datapath)
    ds = xr.open_dataset(datapath)

    meta = pd.read_csv("./../analysis_data/filtered_stns_meta.csv")

    outdir = "./figures/station_attributable_bars/"
    outdir_path = assert_local_output_path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)

    # Palette consistent with ../13_plot_study_results.ipynb
    plasma = plt.get_cmap("plasma")
    viridis = plt.get_cmap("viridis")
    att_colors = {"LOW": plasma(0.17), "MID": plasma(0.5), "HIGH": plasma(0.83)}
    se_colors = {0.17: viridis(0.17), 0.5: viridis(0.5), 0.83: viridis(0.83)}
    quantile_alpha = {0.17: 0.35, 0.5: 0.65, 0.83: 0.95}

    v = ds["attributable_counts"]
    if "threshold_name" in v.dims:
        thresh_name = (
            v["threshold_name"].values[0]
            if args.threshold_name is None
            else args.threshold_name
        )
        v = v.sel(threshold_name=thresh_name)
    v_sel = v  # dims: station,time,scenario,quantile

    station_idx = ds["station"].values.astype(int)
    meta_sub = meta.iloc[station_idx].copy()
    meta_sub.index = station_idx

    years = v_sel["time"].values.astype(int)
    scen_vals = v_sel["scenario"].values.tolist() if "scenario" in v_sel.dims else []
    quant_vals = v_sel["quantile"].values.tolist() if "quantile" in v_sel.dims else []

    # Full scenario×quantile list (legend stability)
    series_keys = []
    for scen in ["LOW", "MID", "HIGH", "SE"]:
        if scen not in scen_vals:
            continue
        for q in [0.17, 0.5, 0.83]:
            if q not in quant_vals:
                continue
            series_keys.append((scen, float(q)))

    for i, station_id in enumerate(v_sel["station"].values.astype(int), 1):
        series_vals = []
        series_totals = []
        for scen, q in series_keys:
            arr = (
                v_sel.sel(station=station_id, scenario=scen, quantile=q)
                .values.astype(float)
            )
            series_vals.append(arr)
            series_totals.append(np.nansum(arr))

        series_vals = np.asarray(series_vals, dtype=float)  # (n_series, n_time)
        series_totals = np.asarray(series_totals, dtype=float)

        # Order layers so the most attributable totals are the bottom/widest layer
        order = np.argsort(series_totals)[::-1]
        series_keys_ord = [series_keys[j] for j in order]
        series_vals_ord = series_vals[order, :]

        if station_id in meta_sub.index:
            row = meta_sub.loc[station_id]
            site_name = str(row["site_name"])
            lat = float(row["latitude"])
            lon = float(row["longitude"])
        else:
            site_name = f"station {station_id}"
            lat = np.nan
            lon = np.nan

        fig, ax = plt.subplots(figsize=(14, 4.5), constrained_layout=True)
        ax.axhline(0, color="k", lw=0.8, alpha=0.6)

        n_layers = len(series_keys_ord)
        width_max = 0.92
        width_min = 0.20
        step = (width_max - width_min) / max(n_layers - 1, 1)

        for layer, (scen, q) in enumerate(series_keys_ord):
            vals = series_vals_ord[layer, :]
            finite = np.isfinite(vals)
            vals_plot = np.where(finite, vals, 0.0)

            if scen == "SE":
                color = se_colors.get(float(q), viridis(0.5))
            else:
                color = att_colors.get(scen, plasma(0.5))
            alpha = quantile_alpha.get(float(q), 0.75)

            # If this series is entirely missing for the station, use light grey
            if not np.isfinite(vals).any():
                color = "lightgrey"
                alpha = 0.15

            ax.bar(
                years,
                vals_plot,
                width=width_max - layer * step,
                color=color,
                alpha=alpha,
                linewidth=0,
                zorder=10 + layer,
            )

        title_bits = [f"s{int(station_id):04d}", site_name]
        if np.isfinite(lat) and np.isfinite(lon):
            title_bits.append(f"({lat:.2f}, {lon:.2f})")
        ax.set_title(" | ".join(title_bits))
        ax.set_xlabel("Year")
        ax.set_ylabel("Attributable exceedance days")
        ax.set_xlim(years.min() - 1, years.max() + 1)
        ax.grid(True, axis="y", lw=0.3, alpha=0.5)

        # Fewer x ticks for readability
        xticks = list(range(int(years.min()), int(years.max()) + 1, 5))
        ax.set_xticks(xticks)
        ax.tick_params(axis="x", labelrotation=45)

        # Legend (colors from ../13)
        import matplotlib.patches as mpatches

        legend_patches = []
        for scen, q in series_keys:
            if scen == "SE":
                color = se_colors.get(float(q), viridis(0.5))
            else:
                color = att_colors.get(scen, plasma(0.5))
            legend_patches.append(
                mpatches.Patch(
                    color=color,
                    alpha=quantile_alpha.get(float(q), 0.75),
                    label=f"{scen} q={q}",
                )
            )
        ax.legend(
            handles=legend_patches,
            loc="upper left",
            ncols=3,
            frameon=True,
            framealpha=0.9,
            fontsize=8,
        )

        outpath = outdir_path / f"s{int(station_id):04d}_attributable_bar.png"
        fig.savefig(outpath, dpi=200, bbox_inches="tight")
        plt.close(fig)

        if i % 10 == 0 or i == 1 or i == len(v_sel["station"]):
            print(f"Wrote {i}/{len(v_sel['station'])}: {outpath}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
