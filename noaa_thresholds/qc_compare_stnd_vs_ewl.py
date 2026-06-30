#!/usr/bin/env python3
"""
QC comparison: STND/NWS flood-day workflow vs legacy EWL exceedance workflow.

Reads:
  noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc
  ../analysis_data/ewl_exceedances_at_gesla.nc
  ../analysis_data/filtered_stns_meta.csv

Writes (local to noaa_thresholds/):
  noaa_thresholds/analysis_data/qc_stnd_vs_ewl.csv
  noaa_thresholds/analysis_data/qc_stnd_vs_ewl_summary.json
  noaa_thresholds/figures/qc_stnd_vs_ewl_att2000_scatter.png
  noaa_thresholds/figures/qc_stnd_vs_ewl_ratio_scatter.png
  noaa_thresholds/figures/qc_stnd_vs_ewl_att2000_hist.png
  noaa_thresholds/figures/qc_stnd_vs_ewl_att2000_map.png
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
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


def _sel_stnd(ds: xr.Dataset, *, scenario: str, quantile: float) -> dict[str, object]:
    sel: dict[str, object] = {}
    if "scenario" in ds.coords and scenario in ds["scenario"].values:
        sel["scenario"] = scenario
    if "quantile" in ds.coords and quantile in ds["quantile"].values:
        sel["quantile"] = quantile
    if "threshold_name" in ds.coords:
        sel["threshold_name"] = ds["threshold_name"].values[0]
    return sel


def _sel_ewl(
    ds: xr.Dataset, *, sigma_level: int, scenario: str, quantile: float
) -> dict[str, object]:
    sel: dict[str, object] = {}
    if "sigma_level" in ds.coords and sigma_level in ds["sigma_level"].values:
        sel["sigma_level"] = sigma_level
    if "scenario" in ds.coords and scenario in ds["scenario"].values:
        sel["scenario"] = scenario
    if "quantile" in ds.coords and quantile in ds["quantile"].values:
        sel["quantile"] = quantile
    return sel


def _corr(x: np.ndarray, y: np.ndarray) -> float:
    m = np.isfinite(x) & np.isfinite(y)
    if int(m.sum()) < 3:
        return float("nan")
    return float(np.corrcoef(x[m], y[m])[0, 1])

def _robust_symmetric_vlim(vals: np.ndarray, *, pct: float = 98.0) -> float:
    vals = np.asarray(vals, dtype=float)
    finite = np.isfinite(vals)
    if not finite.any():
        return 1.0
    v = float(np.nanpercentile(np.abs(vals[finite]), pct))
    if not np.isfinite(v) or np.isclose(v, 0.0):
        v = float(np.nanmax(np.abs(vals[finite])))
    return float(v) if np.isfinite(v) and v > 0 else 1.0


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
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", default="MID")
    parser.add_argument("--quantile", type=float, default=0.5)
    parser.add_argument("--sigma-level", type=int, default=2)
    parser.add_argument("--out-csv", default="./analysis_data/qc_stnd_vs_ewl.csv")
    parser.add_argument(
        "--out-json", default="./analysis_data/qc_stnd_vs_ewl_summary.json"
    )
    args = parser.parse_args()

    stnd = xr.open_dataset("./analysis_data/noaa_exceedances_at_gesla.nc")
    ewl = xr.open_dataset("./../analysis_data/ewl_exceedances_at_gesla.nc")
    meta = pd.read_csv("./../analysis_data/filtered_stns_meta.csv")

    stnd_stations = stnd["station"].values.astype(int)
    ewl_stations = ewl["station"].values.astype(int)
    overlap = np.intersect1d(stnd_stations, ewl_stations)
    if overlap.size == 0:
        raise RuntimeError("No overlapping stations between STND and EWL datasets.")

    stnd_sel = _sel_stnd(stnd, scenario=args.scenario, quantile=args.quantile)
    ewl_sel = _sel_ewl(
        ewl, sigma_level=args.sigma_level, scenario=args.scenario, quantile=args.quantile
    )

    stnd_att2000 = (
        stnd["attributable_counts_2000to2018"].sel(**stnd_sel).sel(station=overlap)
    )
    ewl_att2000 = (
        ewl["attributable_counts_2000to2018"].sel(**ewl_sel).sel(station=overlap)
    )

    stnd_ratio = (
        stnd["ratio_2000to2018_vs_1970to1989"].sel(**stnd_sel).sel(station=overlap)
    )
    ewl_ratio = (
        ewl["ratio_2000to2018_vs_1970to1989"].sel(**ewl_sel).sel(station=overlap)
    )

    # Baseline totals for 2000–2018 (sum over time)
    stnd_base = stnd["baseline_counts"].sel(threshold_name=stnd_sel["threshold_name"]).sel(
        station=overlap
    )
    ewl_base = ewl["baseline_counts"].sel(sigma_level=args.sigma_level).sel(station=overlap)
    stnd_base_2000 = stnd_base.sel(time=slice(2000, 2018)).sum(dim="time", min_count=1)
    ewl_base_2000 = ewl_base.sel(time=slice(2000, 2018)).sum(dim="time", min_count=1)

    df_meta = meta.iloc[overlap].copy()
    df = pd.DataFrame(
        {
            "station_idx": overlap.astype(int),
            "station": [f"s{int(s):04d}" for s in overlap],
            "site_name": df_meta["site_name"].astype(str).values,
            "lat": df_meta["latitude"].astype(float).values,
            "lon": df_meta["longitude"].astype(float).values,
            "filename": df_meta["filename"].astype(str).values,
            "stnd_att_2000_2018": stnd_att2000.values.astype(float),
            "ewl_att_2000_2018": ewl_att2000.values.astype(float),
            "stnd_ratio": stnd_ratio.values.astype(float),
            "ewl_ratio": ewl_ratio.values.astype(float),
            "stnd_baseline_2000_2018": stnd_base_2000.values.astype(float),
            "ewl_baseline_2000_2018": ewl_base_2000.values.astype(float),
        }
    )
    df["diff_att_2000_2018"] = df["stnd_att_2000_2018"] - df["ewl_att_2000_2018"]
    df["diff_ratio"] = df["stnd_ratio"] - df["ewl_ratio"]

    out_csv = assert_local_output_path(args.out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)

    summary = {
        "selection": {
            "scenario": args.scenario,
            "quantile": args.quantile,
            "ewl_sigma_level": args.sigma_level,
            "stnd_threshold_name": str(stnd_sel["threshold_name"]),
        },
        "overlap_station_count": int(overlap.size),
        "att2000_corr": _corr(df["stnd_att_2000_2018"].values, df["ewl_att_2000_2018"].values),
        "ratio_corr": _corr(df["stnd_ratio"].values, df["ewl_ratio"].values),
        "att2000_diff_mean": float(np.nanmean(df["diff_att_2000_2018"].values)),
        "att2000_diff_median": float(np.nanmedian(df["diff_att_2000_2018"].values)),
        "att2000_diff_rmse": float(
            np.sqrt(np.nanmean((df["diff_att_2000_2018"].values) ** 2))
        ),
    }

    out_json = assert_local_output_path(args.out_json)
    out_json.write_text(json.dumps(summary, indent=2) + "\n")

    figdir = assert_local_output_path("./figures/")
    figdir.mkdir(parents=True, exist_ok=True)

    # Scatter: attributable counts 2000–2018
    x = df["ewl_att_2000_2018"].values.astype(float)
    y = df["stnd_att_2000_2018"].values.astype(float)
    m = np.isfinite(x) & np.isfinite(y)
    fig, ax = plt.subplots(figsize=(6.5, 6.2), constrained_layout=True)
    ax.scatter(
        x[m],
        y[m],
        s=30,
        c="#2b6cb0",
        alpha=0.8,
        edgecolors="white",
        linewidths=0.4,
    )
    lo = float(min(x[m].min(), y[m].min())) if m.any() else 0.0
    hi = float(max(x[m].max(), y[m].max())) if m.any() else 1.0
    ax.plot([lo, hi], [lo, hi], color="black", lw=1, alpha=0.7)
    ax.set_xlabel("EWL attributable exceedance days (2000–2018)")
    ax.set_ylabel("STND/NWS attributable flood days (2000–2018)")
    ax.set_title(
        f"STND vs EWL (scenario={args.scenario}, q={args.quantile}, sigma={args.sigma_level})"
    )
    ax.grid(True, lw=0.3, alpha=0.5)
    ax.text(
        0.02,
        0.98,
        f"r={summary['att2000_corr']:.2f}\nN={int(m.sum())}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.8, linewidth=0.0),
    )
    out_scatter = figdir / "qc_stnd_vs_ewl_att2000_scatter.png"
    fig.savefig(out_scatter, dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Scatter: ratio
    x = df["ewl_ratio"].values.astype(float)
    y = df["stnd_ratio"].values.astype(float)
    m = np.isfinite(x) & np.isfinite(y)
    fig, ax = plt.subplots(figsize=(6.5, 6.2), constrained_layout=True)
    ax.scatter(
        x[m],
        y[m],
        s=30,
        c="#2f855a",
        alpha=0.8,
        edgecolors="white",
        linewidths=0.4,
    )
    lo = float(min(x[m].min(), y[m].min())) if m.any() else 0.0
    hi = float(max(x[m].max(), y[m].max())) if m.any() else 1.0
    ax.plot([lo, hi], [lo, hi], color="black", lw=1, alpha=0.7)
    ax.set_xlabel("EWL ratio (2000–2018 vs 1970–1989)")
    ax.set_ylabel("STND/NWS ratio (2000–2018 vs 1970–1989)")
    ax.set_title(
        f"STND vs EWL ratio (scenario={args.scenario}, q={args.quantile}, sigma={args.sigma_level})"
    )
    ax.grid(True, lw=0.3, alpha=0.5)
    ax.text(
        0.02,
        0.98,
        f"r={summary['ratio_corr']:.2f}\nN={int(m.sum())}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.8, linewidth=0.0),
    )
    out_ratio = figdir / "qc_stnd_vs_ewl_ratio_scatter.png"
    fig.savefig(out_ratio, dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Histogram: differences in attributable counts
    d = df["diff_att_2000_2018"].values.astype(float)
    d = d[np.isfinite(d)]
    fig, ax = plt.subplots(figsize=(7.2, 4.2), constrained_layout=True)
    ax.hist(d, bins=25, color="#805ad5", alpha=0.85)
    ax.axvline(float(np.nanmean(d)), color="black", lw=1.2, label="mean")
    ax.axvline(float(np.nanmedian(d)), color="black", lw=1.2, ls="--", label="median")
    ax.set_title("STND − EWL attributable flood days (2000–2018)")
    ax.set_xlabel("Difference (days)")
    ax.set_ylabel("Stations")
    ax.grid(True, axis="y", lw=0.3, alpha=0.5)
    ax.legend()
    out_hist = figdir / "qc_stnd_vs_ewl_att2000_hist.png"
    fig.savefig(out_hist, dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Map: differences (global map, robust symmetric scaling)
    diff = df["diff_att_2000_2018"].values.astype(float)
    vlim = _robust_symmetric_vlim(diff, pct=98.0)
    norm = matplotlib.colors.TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)

    lons = df["lon"].values.astype(float)
    lats = df["lat"].values.astype(float)

    fig = plt.figure(figsize=(13.2, 6.9), constrained_layout=True)
    fig.suptitle("STND − EWL attributable flood days (2000–2018)", fontsize=12)

    regions, axs = _region_axes(fig)
    scatters = []
    for (_region_name, extent, _proj, use_0360), ax in zip(regions, axs, strict=True):
        if use_0360:
            plot_lons = np.where(lons < 0, lons + 360.0, lons)
            ax.set_extent(extent, crs=ccrs.PlateCarree())
            mask = (
                (plot_lons >= extent[0])
                & (plot_lons <= extent[1])
                & (lats >= extent[2])
                & (lats <= extent[3])
            )
            x = plot_lons[mask]
            y = lats[mask]
            c = diff[mask]
        else:
            ax.set_extent(extent, crs=ccrs.PlateCarree())
            mask = (
                (lons >= extent[0])
                & (lons <= extent[1])
                & (lats >= extent[2])
                & (lats <= extent[3])
            )
            x = lons[mask]
            y = lats[mask]
            c = diff[mask]

        _add_basemap(ax)
        size = 80 if ax is axs[0] else 62
        sc = ax.scatter(
            x,
            y,
            c=c,
            s=size,
            cmap="RdBu_r",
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
    cbar.set_label("Difference (days; clipped to ±98th pct of |diff|)")
    out_map = figdir / "qc_stnd_vs_ewl_att2000_map.png"
    fig.savefig(out_map, dpi=350, bbox_inches="tight")
    plt.close(fig)

    print("Wrote:", out_csv)
    print("Wrote:", out_json)
    print("Wrote:", out_scatter)
    print("Wrote:", out_ratio)
    print("Wrote:", out_hist)
    print("Wrote:", out_map)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
