---
title: "Internal memo: Calculating NOAA Flood-Day Exceedances using NWS Thresholds"
author:
  - "Daniel Gilford (coauthor)"
  - "AI assistant (coauthor)"
date: "2026-01-22"
geometry: margin=1in
fontsize: 11pt
linestretch: 1.15
header-includes:
  - \usepackage{graphicx}
---

This report provides a brief status update on how the NOAA / NWS threshold flood-day analysis is being integrated into the attributable sea level rise (ASLR) workflow, and initial results. It is meant to help colleagues quickly understand what’s been built, how it compares with previous exceedance threshold estimates, and what’s validated. At the end I request feedback on what we should do next.

## Executive summary

### What I did

- Built a station-level workflow to count **flood days** (baseline, counterfactual, and attributable=baseline-counterfactual) using the NWS minor flood threshold in Station Datum (STND).
- Used a **datum-consistency gate** as a first pass: only stations whose selected Global Extreme Sea Level Analysis (GESLA) record is NOAA (filename ends with `-noaa`) are eligible for STND thresholds.
- Computed results across **all scenario×quantile combinations** used elsewhere in the ASLR project (LOW/MID/HIGH and semi-empirical, SE; quantiles q=0.17/0.5/0.83).
- Produced **outputs for use downstream**: aggregated dataset, station summary table, reproducibility metadata, and figures for quick review.

### What I found / what I need

- **Absolute exceedance counts are definition-dependent**: NWS “flood days” and extreme water level (EWL) “exceedance days” can differ substantially at the same station.
- **Relative-change metrics are more consistent** across definitions than absolute counts (see quality control (QC) plots). Climate change is causing sea level rise and acceleration regardless of threshold definitions.
- **Negative attributable flood days are valid** where local attributable sea level rise (ASLR) is negative; interpret as reductions in SL (and associated flooding) under the attributable definition.
- Feedback needed: whether **STND + time-fixed thresholds** is acceptable for our use case, and whether a **mean higher high water (MHHW) sensitivity run** would clarify or confuse.

## Results

Headline results are summarized in Figures 1–3:

- **Figure 1**: attributable flood days (2000–2018), station map, default slice `scenario=MID`, `quantile=0.5`.
- **Figure 2**: attributable flood-day fraction (attributable / valid observed days), station map, same slice.
- **Figure 3**: total baseline vs attributable flood days by year aggregated across stations.

## Validation / checks

We compared this STND/NWS output to the legacy EWL exceedance dataset and found 74 stations which overlap. We validate our results using this station subset.

Summary statistics (MID, q=0.5; EWL sigma=2):

- Overlap stations: 74
- Correlation between STND and EWL attributable days (2000-2018): ~0.28 (low)
- Correlation between STND and EWL attributable day ratios (2000–2018 vs 1970–1989): ~0.75 (higher)
- Mean(STND - EWL) attributable days (2000–2018): on average -26 days; median: -58 days

QC figures are shown in Figures 4–7:

- **Figure 4**: relative-change comparison (ratio metric), EWL vs STND/NWS.
- **Figure 5**: absolute-magnitude comparison (total attributable exceedance days), EWL vs STND/NWS.
- **Figure 6**: distribution of STND - EWL differences (attributable exceedance days, 2000–2018).
- **Figure 7**: map of STND - EWL differences (attributable exceedance days, 2000–2018).

Validation takeaway: absolute counts are not interchangeable across threshold definitions, but relative-change metrics agree much more strongly: the climate is changing, and exceedances are growing for fixed threshold definitions.

## Limitations / risks

- Time-fixed thresholds: using the most recent NWS thresholds to calculate exceedances for earlier decades is an assumption; NWS categories can change over time.
- Datum strategy: STND analysis uses a limited set of NOAA-record stations which gates station inclusion in the final analysis; this substantially reduces station coverage relative to the globally-defined EWL thresholds.
- Negative attributable days: These are possible where local ASLR is negative; these values are valid and should be treated as reductions (baseline - counterfactual < 0) rather than “errors.”
- Threshold definition and meaning: NWS minor reflects local impacts; cross-station comparisons of absolute flood-day counts require careful messaging.

## Decisions / feedback requested

Science (framing + metrics):

- For communication products, is it acceptable to **lead with absolute flood days** while using relative-change metrics as the robustness story?
- Should **minor** remain the default for a single headline metric, or should we standardize on showing minor/moderate/major together?

Sea Level (datum + interpretation):

- Is **STND + time-fixed thresholds** acceptable for our use case, or should we prioritize a time-varying threshold interpretation (if feasible) or a different datum strategy?
- Given that **negative attributable flood days** are sometimes valid, how this affect our visualization and communication decisions?
- Would a **MHHW sensitivity run** help (somewhat broader station coverage / less reliance on NOAA-record gating), or would it muddle interpretation? How will we extend/incoorporate ASLR results globally?

Tech (reproducibility + automation):

- What do you need to make the **ASLR repo toolkit-ready** (structure, interfaces, stable outputs, dependency pinning) so this workflow can be slotted into our existing sea level rise toolkit?

## Next steps (proposed)

- Decide whether to keep STND-only (NOAA-record gate) or add an alternate-datum sensitivity view (e.g., MHHW).
- Document and integrate these findings with the existing ASLR pipeline/repository, for eventual use in SLR tools.

\newpage

## Figures

![](figures/noaa_stnd_attributable_counts_2000_2018.png)

Figure 1. Attributable flood days over 2000–2018 (days), using NWS minor (STND). Default slice shown: `scenario=MID`, `quantile=0.5`.

![](figures/noaa_stnd_attributable_flood_fraction_2000_2018.png)

Figure 2. Attributable flood-day fraction over 2000–2018 (attributable flood days / valid observed days). Default slice shown: `scenario=MID`, `quantile=0.5`.

![](figures/noaa_stnd_total_exceedances_timeseries.png)

Figure 3. Total flood days by year aggregated across stations. Baseline = observed flood days; attributable = baseline minus counterfactual flood days (default slice shown for attributable: `scenario=MID`, `quantile=0.5`).

![](figures/qc_stnd_vs_ewl_ratio_scatter.png)

Figure 4. Relative-change comparison: ratio of attributable days (2000–2018 vs 1970–1989), EWL (x) vs STND/NWS (y).

![](figures/qc_stnd_vs_ewl_att2000_scatter.png)

Figure 5. Absolute-magnitude comparison: attributable days in 2000–2018, EWL (x) vs STND/NWS (y).

![](figures/qc_stnd_vs_ewl_att2000_hist.png)

Figure 6. Distribution of station-wise differences (STND - EWL) in attributable days (2000–2018).

![](figures/qc_stnd_vs_ewl_att2000_map.png)

Figure 7. Map of station-wise differences (STND - EWL) in attributable days (2000–2018).

\newpage

## Appendix: data products, reproducibility, and references

Definitions:

- Flood day (STND/NWS): day when observed daily-max sea level exceeds the station’s NWS minor flood threshold.
- Exceedance day (EWL): day exceeding the legacy statistical EWL threshold.
- Counterfactual flood days: flood days computed after removing ASLR from observed sea level, then reapplying the same threshold.
- Attributable flood days: baseline flood days minus counterfactual flood days (can be negative).

Key outputs in `noaa_thresholds/`:

- Aggregated dataset: `analysis_data/noaa_exceedances_at_gesla.nc`
- Station summary table: `analysis_data/station_exceedance_summary.csv`
- STND vs EWL QC table: `analysis_data/qc_stnd_vs_ewl.csv`
- STND vs EWL QC summary: `analysis_data/qc_stnd_vs_ewl_summary.json`
- Provenance: `analysis_data/run_metadata.json`

Threshold inputs:

- Threshold CSV (STND): `flood_thresholds_STND.csv`
- Station list used for fetching: `stations_from_filtered_meta_noaa.csv`

Upstream inputs (repo root, consumed here) are listed in `README.md`.
