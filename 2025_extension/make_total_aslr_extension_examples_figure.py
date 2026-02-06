from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr


def _find_station_index(station_names: xr.DataArray, pattern: str) -> int:
    names = station_names.values.astype(str)
    pattern_lower = pattern.lower()
    matches = [i for i, name in enumerate(names) if pattern_lower in name.lower()]
    if not matches:
        raise ValueError(f"No station_names match pattern {pattern!r}")
    return int(matches[0])


def _choose_preferred_match(names: np.ndarray, match_indices: list[int]) -> int:
    for i in match_indices:
        if "-uhslc" in names[i].lower():
            return int(i)
    return int(match_indices[0])


def main() -> None:
    ds_path = Path("analysis_data/total_aslr_at_gesla_extended_to_2025.nc")
    if not ds_path.exists():
        raise FileNotFoundError(f"Missing required dataset: {ds_path}")

    out_fig_dir = Path("figures")
    out_fig_dir.mkdir(parents=True, exist_ok=True)

    out_ds = xr.open_dataset(ds_path)
    station_names = out_ds["station_names"]

    names = station_names.values.astype(str)
    # Prefer UHSLC-named stations where available to match the project’s common examples.
    example_station_queries: dict[str, list[str]] = {
        "Sitka": ["sitka-9451600", "sitka-"],
        "Hong Kong": ["hong_kong-329a", "hong_kong-329b", "hong_kong-"],
        "Taranaki": ["taranaki-076a", "taranaki-"],
        "Charleston": ["charleston_sc-261a", "charleston_sc-261b", "charleston_sc-"],
        "Cape Town": ["cape_town-704a", "cape_town-"],
    }

    stations_to_plot: list[int] = []
    for label, patterns in example_station_queries.items():
        match_indices: list[int] = []
        for pattern in patterns:
            pattern_lower = pattern.lower()
            match_indices = [i for i, name in enumerate(names) if pattern_lower in name.lower()]
            if match_indices:
                break
        if not match_indices:
            raise ValueError(f"No station_names match any pattern for {label}: {patterns}")
        stations_to_plot.append(_choose_preferred_match(names, match_indices))

    print("Using example stations (index -> name):")
    for label, si in zip(example_station_queries.keys(), stations_to_plot, strict=True):
        print(f"- {label}: {si} -> {str(station_names.isel(station=si).values)}")

    fig, axes = plt.subplots(
        nrows=len(stations_to_plot),
        ncols=1,
        figsize=(10, 2.6 * len(stations_to_plot)),
        sharex=True,
    )
    if len(stations_to_plot) == 1:
        axes = [axes]

    tmin = 1990
    extend_start = 2019
    for ax, si in zip(axes, stations_to_plot, strict=True):
        name = str(out_ds["station_names"].isel(station=si).values)
        base = (
            out_ds["total_aslr_original"]
            .sel(scenario="MID", quantile=0.5)
            .isel(station=si)
            .sel(time=slice(tmin, None))
        )
        mean = (
            out_ds["total_aslr_extended_mean"]
            .sel(scenario="MID", quantile=0.5)
            .isel(station=si)
            .sel(time=slice(tmin, None))
        )
        sigma = (
            out_ds["total_aslr_extended_sigma_mm"]
            .sel(scenario="MID", quantile=0.5)
            .isel(station=si)
            .sel(time=slice(tmin, None))
        )

        ax.plot(base.time, base, color="k", lw=2, label="original (through 2018)")
        ax.plot(mean.time, mean, color="#1f77b4", lw=2, label="extended mean (linear)")
        ax.fill_between(
            mean.time,
            mean - sigma,
            mean + sigma,
            where=np.isfinite(sigma),
            color="#1f77b4",
            alpha=0.2,
            label="±1σ (prediction interval)",
        )
        ax.axvspan(extend_start, int(out_ds["time"].max()) + 0.5, color="0.9", zorder=-1)
        ax.set_title(name)
        ax.set_ylabel("ASLR (mm rel. 1900)")
        ax.grid(True, alpha=0.25)

    axes[-1].set_xlabel("Year")
    axes[0].legend(loc="upper left", ncols=2, fontsize=9)
    fig.tight_layout()

    fig_path = out_fig_dir / "total_aslr_extension_examples.png"
    fig.savefig(fig_path, bbox_inches="tight")
    print(f"Wrote {fig_path}")


if __name__ == "__main__":
    main()
