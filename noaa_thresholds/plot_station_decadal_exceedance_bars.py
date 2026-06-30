#!/usr/bin/env python3
"""
Create per-station decadal barplots for exceedance counts.

Uses the decadal aggregates already present in:
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc

Writes:
  noaa_thresholds/figures/station_decadal_exceedance_bars/*.png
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

    outdir = "./figures/station_decadal_exceedance_bars/"
    outdir_path = assert_local_output_path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)

    # Palette consistent with ../13_plot_study_results.ipynb
    plasma = plt.get_cmap("plasma")
    viridis = plt.get_cmap("viridis")
    att_colors = {"LOW": plasma(0.17), "MID": plasma(0.5), "HIGH": plasma(0.83)}
    se_colors = {0.17: viridis(0.17), 0.5: viridis(0.5), 0.83: viridis(0.83)}
    quantile_alpha = {0.17: 0.35, 0.5: 0.65, 0.83: 0.95}

    # Baseline decadal exceedance counts (observed)
    base = ds["decadal_baseline_counts"]
    att = ds["decadal_attributable_counts"]

    if "threshold_name" in base.dims:
        thresh_name = (
            base["threshold_name"].values[0]
            if args.threshold_name is None
            else args.threshold_name
        )
        base = base.sel(threshold_name=thresh_name)
    if "threshold_name" in att.dims:
        thresh_name = (
            att["threshold_name"].values[0]
            if args.threshold_name is None
            else args.threshold_name
        )
        att = att.sel(threshold_name=thresh_name)

    base_sel = base  # dims: station,decade
    att_sel = att  # dims: station,decade,scenario,quantile

    station_idx = ds["station"].values.astype(int)
    meta_sub = meta.iloc[station_idx].copy()
    meta_sub.index = station_idx

    decades = base_sel["decade"].values.astype(str).tolist()
    x = np.arange(len(decades))

    for i, station_id in enumerate(base_sel["station"].values.astype(int), 1):
        bvals = base_sel.sel(station=station_id).values.astype(float)  # (decade,)
        b_plot = np.where(np.isfinite(bvals), bvals, 0.0)

        if station_id in meta_sub.index:
            row = meta_sub.loc[station_id]
            site_name = str(row["site_name"])
            lat = float(row["latitude"])
            lon = float(row["longitude"])
        else:
            site_name = f"station {station_id}"
            lat = np.nan
            lon = np.nan

        fig, ax = plt.subplots(figsize=(12, 4.5), constrained_layout=True)
        ax.axhline(0, color="k", lw=0.8, alpha=0.6)

        # Baseline behind everything
        ax.bar(
            x,
            b_plot,
            width=0.95,
            color="#4a5568",
            alpha=0.18,
            label="Baseline (observed)",
            zorder=1,
        )

        scen_vals = att_sel["scenario"].values.tolist() if "scenario" in att_sel.dims else []
        quant_vals = att_sel["quantile"].values.tolist() if "quantile" in att_sel.dims else []

        series_keys = []
        for scen in ["LOW", "MID", "HIGH", "SE"]:
            if scen not in scen_vals:
                continue
            for q in [0.17, 0.5, 0.83]:
                if q not in quant_vals:
                    continue
                series_keys.append((scen, float(q)))

        series_vals = []
        series_totals = []
        for scen, q in series_keys:
            arr = (
                att_sel.sel(station=station_id, scenario=scen, quantile=q)
                .values.astype(float)
            )
            series_vals.append(arr)
            series_totals.append(np.nansum(arr))
        series_vals = np.asarray(series_vals, dtype=float)  # (n_series, n_decades)
        series_totals = np.asarray(series_totals, dtype=float)

        order = np.argsort(series_totals)[::-1]
        series_keys_ord = [series_keys[j] for j in order]
        series_vals_ord = series_vals[order, :]

        n_layers = len(series_keys_ord)
        width_max = 0.90
        width_min = 0.22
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

            if not np.isfinite(vals).any():
                color = "lightgrey"
                alpha = 0.15

            ax.bar(
                x,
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
        ax.set_xlabel("Decade")
        ax.set_ylabel("Exceedance days (count)")
        ax.set_xticks(x)
        ax.set_xticklabels(decades, rotation=45, ha="right")
        ax.grid(True, axis="y", lw=0.3, alpha=0.5)

        import matplotlib.patches as mpatches

        patches = [mpatches.Patch(color="#4a5568", alpha=0.35, label="Baseline (observed)")]
        for scen, q in series_keys:
            if scen == "SE":
                color = se_colors.get(float(q), viridis(0.5))
            else:
                color = att_colors.get(scen, plasma(0.5))
            patches.append(
                mpatches.Patch(
                    color=color,
                    alpha=quantile_alpha.get(float(q), 0.75),
                    label=f"{scen} q={q}",
                )
            )
        ax.legend(
            handles=patches,
            loc="upper left",
            ncols=4,
            frameon=True,
            framealpha=0.9,
            fontsize=7,
        )

        outpath = outdir_path / f"s{int(station_id):04d}_decadal_exceedance_bars.png"
        fig.savefig(outpath, dpi=200, bbox_inches="tight")
        plt.close(fig)

        if i % 10 == 0 or i == 1 or i == len(base_sel["station"]):
            print(f"Wrote {i}/{len(base_sel['station'])}: {outpath}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
