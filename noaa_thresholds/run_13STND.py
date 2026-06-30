#!/usr/bin/env python3
"""
Run the STND NOAA/NWS flood-day plotting (13STND) without Jupyter.

Inputs:
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc

Outputs:
  noaa_thresholds/figures/noaa_stnd_attributable_counts_2000_2018.png
  noaa_thresholds/figures/noaa_stnd_total_exceedances_timeseries.png
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.gridspec import GridSpec

import cartopy.crs as ccrs
import cartopy.feature as cfeature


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


def _lonlat_extent(
    lons: np.ndarray, lats: np.ndarray, *, pad_deg: float = 2.0
) -> tuple[float, float, float, float]:
    lons = np.asarray(lons, dtype=float)
    lats = np.asarray(lats, dtype=float)
    m = np.isfinite(lons) & np.isfinite(lats)
    if not m.any():
        return (-180.0, 180.0, -90.0, 90.0)
    lon_min = float(np.nanmin(lons[m]))
    lon_max = float(np.nanmax(lons[m]))
    lat_min = float(np.nanmin(lats[m]))
    lat_max = float(np.nanmax(lats[m]))

    lon_min = max(-180.0, lon_min - pad_deg)
    lon_max = min(180.0, lon_max + pad_deg)
    lat_min = max(-90.0, lat_min - pad_deg)
    lat_max = min(90.0, lat_max + pad_deg)
    return lon_min, lon_max, lat_min, lat_max


def _add_basemap(ax) -> None:
    ax.add_feature(
        cfeature.LAND.with_scale("50m"),
        facecolor="oldlace",
        edgecolor="none",
        zorder=0,
    )
    ax.add_feature(
        cfeature.OCEAN.with_scale("50m"),
        facecolor="white",
        edgecolor="none",
        zorder=0,
    )
    ax.coastlines(resolution="50m", linewidth=0.6, color="0.25", zorder=1)
    ax.add_feature(
        cfeature.BORDERS.with_scale("50m"),
        linewidth=0.4,
        edgecolor="0.25",
        zorder=1,
    )
    try:
        ax.add_feature(
            cfeature.STATES.with_scale("50m"),
            linewidth=0.3,
            edgecolor="0.35",
            zorder=1,
        )
    except Exception:
        pass
    ax.gridlines(
        crs=ccrs.PlateCarree(),
        draw_labels=False,
        linewidth=0.3,
        color="0.5",
        alpha=0.25,
        linestyle="-",
    )


def _region_axes(fig):
    regions = [
        (
            "CONUS",
            (-130, -65, 23, 51),
            ccrs.LambertConformal(central_longitude=-96, central_latitude=37.5),
            False,
        ),
        (
            "Alaska",
            (-170, -130, 50, 72),
            ccrs.AlbersEqualArea(central_longitude=-154, central_latitude=62),
            False,
        ),
        (
            "Hawaii",
            (-161.5, -154.0, 18.5, 23.5),
            ccrs.Mercator(central_longitude=-157.5),
            False,
        ),
        (
            "Pacific territories",
            (150, 240, -25, 30),  # 0–360 lon convention (dateline-safe)
            ccrs.PlateCarree(central_longitude=180),
            True,
        ),
    ]

    gs = GridSpec(
        nrows=3,
        ncols=2,
        figure=fig,
        width_ratios=[2.25, 1.0],
        height_ratios=[1.0, 1.0, 1.0],
        wspace=0.06,
        hspace=0.12,
    )

    axs = []
    conus_name, _conus_extent, conus_proj, _conus_0360 = regions[0]
    ax_conus = fig.add_subplot(gs[:, 0], projection=conus_proj)
    ax_conus.set_title(conus_name, fontsize=11)
    axs.append(ax_conus)

    for i, (name, _extent, proj, _use_0360) in enumerate(regions[1:], start=0):
        ax = fig.add_subplot(gs[i, 1], projection=proj)
        ax.set_title(name, fontsize=10)
        axs.append(ax)

    return regions, axs


def main() -> int:
    figsavepath = "./figures/"
    assert_local_output_path(figsavepath)
    os.makedirs(figsavepath, exist_ok=True)

    datapath = "./analysis_data/noaa_exceedances_at_gesla.nc"
    assert_local_output_path(datapath)
    meta_path = "./../analysis_data/filtered_stns_meta.csv"

    meta = pd.read_csv(meta_path)
    ds = xr.open_dataset(datapath)

    station_idx = ds["station"].values.astype(int)
    meta_sub = meta.iloc[station_idx].copy()

    lats = xr.DataArray(
        meta_sub["latitude"].to_numpy(dtype=float),
        dims=["station"],
        coords={"station": ds["station"]},
    )
    lons = xr.DataArray(
        meta_sub["longitude"].to_numpy(dtype=float),
        dims=["station"],
        coords={"station": ds["station"]},
    )

    def plot_scatter_map(
        *,
        vals: np.ndarray,
        title: str,
        cbar_label: str,
        outfile: str,
        cmap: str,
        robust_percentiles: tuple[float, float] = (2, 98),
        point_size: int = 52,
    ) -> None:
        vals = np.asarray(vals, dtype=float)
        finite = np.isfinite(vals)
        if finite.any():
            lo = float(np.nanpercentile(vals[finite], robust_percentiles[0]))
            hi = float(np.nanpercentile(vals[finite], robust_percentiles[1]))
            if np.isclose(lo, hi):
                lo = float(np.nanmin(vals[finite]))
                hi = float(np.nanmax(vals[finite]))
        else:
            lo, hi = 0.0, 1.0

        norm = mcolors.Normalize(vmin=lo, vmax=hi, clip=True)

        fig = plt.figure(figsize=(13.2, 6.9), constrained_layout=True)
        fig.suptitle(title, fontsize=12)

        regions, axs = _region_axes(fig)
        scatters = []
        for i, ((region_name, extent, _proj, use_0360), ax) in enumerate(
            zip(regions, axs, strict=True)
        ):
            size = 80 if region_name == "CONUS" else 62
            if use_0360:
                plot_lons = np.where(lons.values < 0, lons.values + 360.0, lons.values)
                extent_crs = ccrs.PlateCarree()
                ax.set_extent(extent, crs=extent_crs)
                mask = (
                    (plot_lons >= extent[0])
                    & (plot_lons <= extent[1])
                    & (lats.values >= extent[2])
                    & (lats.values <= extent[3])
                )
                x = plot_lons[mask]
                y = lats.values[mask]
                c = vals[mask]
            else:
                extent_crs = ccrs.PlateCarree()
                ax.set_extent(extent, crs=extent_crs)
                mask = (
                    (lons.values >= extent[0])
                    & (lons.values <= extent[1])
                    & (lats.values >= extent[2])
                    & (lats.values <= extent[3])
                )
                x = lons.values[mask]
                y = lats.values[mask]
                c = vals[mask]

            _add_basemap(ax)
            sc = ax.scatter(
                x,
                y,
                c=c,
                s=size,
                cmap=cmap,
                norm=norm,
                transform=ccrs.PlateCarree(),
                edgecolors="black",
                linewidths=0.6,
                alpha=0.95,
                zorder=2,
            )
            scatters.append(sc)

        cbar = fig.colorbar(
            scatters[0],
            ax=axs,
            shrink=0.88,
            pad=0.02,
            fraction=0.05,
        )
        cbar.set_label(cbar_label)

        fig.savefig(outfile, dpi=350, bbox_inches="tight")
        plt.close(fig)

    # --- Map scatter: attributable counts 2000–2018 ---
    v = ds["attributable_counts_2000to2018"]

    sel: dict[str, object] = {}
    if "scenario" in v.dims and "MID" in v["scenario"].values:
        sel["scenario"] = "MID"
    if "quantile" in v.dims and 0.5 in v["quantile"].values:
        sel["quantile"] = 0.5
    if "threshold_name" in v.dims:
        sel["threshold_name"] = v["threshold_name"].values[0]

    v_sel = v.sel(**sel)
    vals = v_sel.values.astype(float)

    out1 = os.path.join(figsavepath, "noaa_stnd_attributable_counts_2000_2018.png")
    plot_scatter_map(
        vals=vals,
        title="NOAA STND flood days: attributable flood days (2000–2018; MID, q=0.5)",
        cbar_label="Attributable flood days (days; clipped 2–98th pct)",
        outfile=out1,
        cmap="YlOrRd",
        robust_percentiles=(2, 98),
        point_size=55,
    )

    # --- Map scatter: attributable fraction of valid days 2000–2018 (default MID, q=0.5) ---
    out_frac = None
    if "attributable_flood_fraction_2000to2018" in ds:
        v = ds["attributable_flood_fraction_2000to2018"]

        sel = {}
        if "scenario" in v.dims and "MID" in v["scenario"].values:
            sel["scenario"] = "MID"
        if "quantile" in v.dims and 0.5 in v["quantile"].values:
            sel["quantile"] = 0.5
        if "threshold_name" in v.dims:
            sel["threshold_name"] = v["threshold_name"].values[0]

        v_sel = v.sel(**sel)
        vals = v_sel.values.astype(float)

        out_frac = os.path.join(figsavepath, "noaa_stnd_attributable_flood_fraction_2000_2018.png")
        plot_scatter_map(
            vals=vals,
            title="NOAA STND flood days: attributable fraction of valid days (2000–2018; MID, q=0.5)",
            cbar_label="Attributable fraction (days/valid days; clipped 2–98th pct)",
            outfile=out_frac,
            cmap="YlOrRd",
            robust_percentiles=(2, 98),
            point_size=55,
        )

    # --- Timeseries: totals across stations ---
    baseline = ds["baseline_counts"]
    att = ds["attributable_counts"]

    b_sel: dict[str, object] = {}
    if "threshold_name" in baseline.dims:
        b_sel["threshold_name"] = baseline["threshold_name"].values[0]

    a_sel: dict[str, object] = {}
    if "scenario" in att.dims and "MID" in att["scenario"].values:
        a_sel["scenario"] = "MID"
    if "quantile" in att.dims and 0.5 in att["quantile"].values:
        a_sel["quantile"] = 0.5
    if "threshold_name" in att.dims:
        a_sel["threshold_name"] = att["threshold_name"].values[0]

    baseline_total = baseline.sel(**b_sel).sum(dim="station")
    att_total = att.sel(**a_sel).sum(dim="station")

    fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
    ax.plot(
        baseline_total["time"].values,
        baseline_total.values,
        label="Baseline flood days (observed)",
        lw=2,
    )
    ax.plot(
        att_total["time"].values,
        att_total.values,
        label="Attributable flood days (MID, q=0.5)",
        lw=2,
    )
    ax.set_title("NOAA STND flood days: total counts across stations")
    ax.set_xlabel("Year")
    ax.set_ylabel("Flood days (count)")
    ax.grid(True, lw=0.3, alpha=0.5)
    ax.legend()

    out2 = os.path.join(figsavepath, "noaa_stnd_total_exceedances_timeseries.png")
    fig.savefig(out2, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Wrote:", out1)
    if "attributable_flood_fraction_2000to2018" in ds:
        if out_frac:
            print("Wrote:", out_frac)
    print("Wrote:", out2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
