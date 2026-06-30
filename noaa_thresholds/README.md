# NOAA Thresholds + STND Exceedances (Working Area)

This folder contains tooling and notebooks to integrate **NOAA flood thresholds** with the main GESLA/ASLR analysis pipeline.

## What we learned / decided

- **Two threshold sources exist in the CO-OPS metadata**: `nos_*` and `nws_*` flood thresholds (minor/moderate/major).
- We treat **NWS minor flood threshold as the default** for exceedances.
- **Missing NWS stays missing (`NaN`)** (no fallback to NOS).
- For exceedances against NOAA thresholds in **Station Datum (STND)**, we must restrict to stations whose **selected GESLA record is NOAA** (filenames ending in `-noaa`), because those records are on STND.

## Key artifacts (repo root)

- Threshold CSVs (raw fetch output):
  - `noaa_thresholds/flood_thresholds_STND.csv`
  - `noaa_thresholds/flood_thresholds_MHHW.csv`
- Station-indexed thresholds aligned to `analysis_data/filtered_stns_meta.csv`:
  - `analysis_data/NOAA_minor_thresholds_STND.pkl` (includes `NOAA_minor_STND` = NWS default)
  - `analysis_data/NOAA_minor_thresholds_STND_indexed.csv`
- Exceedance-threshold artifact used by the STND exceedance notebook:
  - `analysis_data/NOAA_exceedance_thresholds_STND.pkl` (`threshold_names=['NWS_minor_STND']`, station-indexed)

## Internal report (this folder)

- Markdown source (date-stamped): `REPORT_NOAA_STND_NWS_EXCEEDANCES_YYYY-MM-DD.md`
- PDF output (date-stamped): `REPORT_NOAA_STND_NWS_EXCEEDANCES_YYYY-MM-DD.pdf`
- Build (regenerates `analysis_data/run_metadata.json` and rebuilds a dated PDF for today): `make report`
  - If today’s Markdown doesn’t exist yet, this target seeds it from the most recently modified `REPORT_NOAA_STND_NWS_EXCEEDANCES_*.md`.
  - Override timezone/date stamp basis: `make report REPORT_TZ=America/Los_Angeles`
  - Build today’s dated PDF from a specific Markdown file: `make report REPORT_SRC_MD=REPORT_NOAA_STND_NWS_EXCEEDANCES_YYYY-MM-DD.md`
- Slack draft template: `slack_message_noaa_thresholds_report.txt`

## Notebooks in this folder

- `analyze_overlap_aslr_noaa_thresholds.ipynb`
  - Overlap of ASLR QC stations with NOAA stations and threshold coverage (and shareable maps).
- `compare_noaa_minor_vs_ewl.ipynb`
  - Compares NOAA minor thresholds (NOS vs NWS; default NWS) vs the previous EWL thresholds.
- `11STND_calculate_noaa_exceedances.ipynb`
  - A copy/variant of the original exceedance notebook that computes exceedances vs **NOAA NWS minor (STND)**.
  - Writes outputs locally to:
    - `noaa_thresholds/analysis_data/noaa_stnd_exceedances/`
    - `noaa_thresholds/figures/`
  - Skips stations early unless they satisfy: QC, closure membership, `*-noaa` selected record, and finite NWS threshold.
- `12STND_aggregate_noaa_exceedances.ipynb`
  - Aggregates per-station outputs into `noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc`.
- `13STND_plot_noaa_exceedances.ipynb`
  - Lightweight plotting/sanity checks from `noaa_thresholds/analysis_data/noaa_exceedances_at_gesla.nc`.

## Repro steps (commands)

From repo root (`/home/dgilford/aslr`):

- Fetch thresholds (CO-OPS MDAPI) for a station list:
  - Generate the station list from the project’s selected NOAA records:
    - `python noaa_thresholds/generate_noaa_station_list_from_filtered_meta.py --output noaa_thresholds/stations_from_filtered_meta_noaa.csv`
  - Fetch thresholds:
    - `python noaa_thresholds/fetch-flood-thresholds.py --input noaa_thresholds/stations_from_filtered_meta_noaa.csv --datum STND --output noaa_thresholds/flood_thresholds_STND.csv`
- Build station-indexed threshold artifacts:
  - `python noaa_thresholds/build_noaa_thresholds_pickle.py`
- Build the exceedance-threshold artifact consumed by the STND exceedance notebook:
  - `python noaa_thresholds/build_noaa_exceedance_thresholds_stnd.py`

## Station-selection trace

See `noaa_thresholds/NOAA_STND_EXCEEDANCE_PIPELINE.md` for the full, step-by-step filtering chain from the notebook pipeline (00–12) to the final 85 stations with defined NWS minor thresholds.
