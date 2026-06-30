# NOAA STND Exceedance Pipeline (Down to 85 Stations)

This document describes how we go from the original/raw GESLA station universe used by this project through the notebook pipeline (00–12) and then down to the **85 stations** for which we can currently compute exceedances against **NOAA NWS minor flood thresholds** in **Station Datum (STND)**.

## Why this subset exists

NOAA minor flood thresholds (default: **NWS minor**) are defined relative to **Station Datum (STND)** for NOAA tide-gauge stations. Only stations whose selected GESLA record is NOAA (`filename` ends with `-noaa`) are datum-consistent with these thresholds. Additionally, not every NOAA station has an NWS minor threshold in the CO-OPS metadata.

We therefore restrict exceedance calculations to stations that satisfy **all** of:

1. Included in the analysis station universe (`analysis_data/filtered_stns_meta.csv`)
2. Pass quality control (`analysis_data/GESLA_QCScores.pkl`, `qc_scores >= 1`)
3. Included in the “ASLR overlap / combined closure” set (`analysis_data/GESLA_BudgetClosure.pkl`, `combinedclosed_valid_i`)
4. Selected GESLA record is NOAA (`filename` ends with `-noaa`)
5. NOAA **NWS minor** threshold in STND is defined (finite)

## How this matches the 00–12 notebook pipeline

This doc is focused on *station selection / filtering* (not every modeling step). The station-indexed artifacts used throughout the pipeline are created here:

- `04_GESLAstations_qc_and_matchvlm.ipynb`
  - Loads raw GESLA metadata (`input_data/GESLA3/metadata/GESLA_ALL2.csv`) and gauge files.
  - Applies QC logic, removes duplicates, and limits stations by data availability.
  - Interpolates nearby vertical land motion (VLM) to station locations and appends it to the station metadata.
  - Writes the two core, station-indexed artifacts used downstream:
    - `analysis_data/filtered_stns_meta.csv`
    - `analysis_data/GESLA_QCScores.pkl`
- `08_GESLA_trends_and_budget_closure.ipynb`
  - Uses `analysis_data/filtered_stns_meta.csv` + `analysis_data/GESLA_QCScores.pkl` to compute trend/budget closure metrics.
  - Writes the closure-index artifact used downstream:
    - `analysis_data/GESLA_BudgetClosure.pkl` with keys:
      - `bound_valid_i`
      - `budgetclosed_valid_i`
      - `combinedclosed_valid_i`
- Original exceedance workflow (EWL-based) used:
  - `10_define_ewl_thresholds.ipynb` → `analysis_data/EWL_thresholds.pkl`
  - `11_calculate_ewl_exceedances.ipynb` → `analysis_data/ewl_exceedances/s####.nc` (per-station)
  - `12_aggregate_exceedances.ipynb` → aggregates station files and additionally removes “dead” stations (stations whose per-station exceedance outputs are all missing/zero).

The **NOAA STND** exceedance workflow (this extension) is parallel to the original exceedance calculation, but uses NOAA thresholds in STND and therefore must restrict to NOAA-record stations with defined NWS thresholds.

## Inputs and artifacts

### Analysis station universe (after notebook 04)
- `analysis_data/filtered_stns_meta.csv`
  - Station-indexed metadata used throughout the notebook pipeline.
  - Length: **3642** rows (this is our “starting point” for downstream filtering here).

### Quality control
- `analysis_data/GESLA_QCScores.pkl`
  - Station-indexed QC score array.
  - In notebook 04 the QC score is assigned as:
    - `0`: excluded (fails the QC/data-availability criteria)
    - `1`: passes “PERM” tier (≥10 years of data)
    - `2`: passes “STRICT” tier (≥30 years of data)
    - `3`: passes “valid” tier (≥100 years of data)
  - Most downstream analyses (including exceedances) use the gate `qc_scores >= 1`.

### Budget/closure (ASLR overlap set)
- `analysis_data/GESLA_BudgetClosure.pkl`
  - Contains `combinedclosed_valid_i` used as the “ASLR overlap / valid” station set.
  - This “combined” set is constructed in notebook 08 and is used as the main station list for downstream exceedance calculations in notebook 11.

### NOAA threshold sources (STND; NWS is default)
- `noaa_thresholds/fetch-flood-thresholds.py`
  - Fetches station flood thresholds from NOAA CO-OPS MDAPI and writes `noaa_thresholds/flood_thresholds_STND.csv`.
- `noaa_thresholds/build_noaa_thresholds_pickle.py`
  - Builds station-indexed threshold arrays aligned to `analysis_data/filtered_stns_meta.csv`:
    - `analysis_data/NOAA_minor_thresholds_STND.pkl`
    - `analysis_data/NOAA_minor_thresholds_STND_indexed.csv`
  - Default minor threshold is **NWS** (`NOAA_minor_STND = NWS_minor_STND`); missing NWS remains `NaN`.
- `noaa_thresholds/build_noaa_exceedance_thresholds_stnd.py`
  - Produces the exceedance-threshold artifact used by the STND exceedance notebook:
    - `analysis_data/NOAA_exceedance_thresholds_STND.pkl`
  - This artifact:
    - Stores `threshold_names = ['NWS_minor_STND']`
    - Stores `threshold_values` with shape `(n_station, 1)`
    - Sets thresholds to `NaN` for non-`*-noaa` selected records
    - Keeps missing NWS thresholds as `NaN` (no fallback)

## Filtering steps and counts

Counts below are computed directly from the current committed artifacts:

1. **Start:** station universe from `analysis_data/filtered_stns_meta.csv`
   - `N_meta = 3642`
2. **NOAA selected-record indicator (not a filter yet):** `filename` ends with `-noaa`
   - `N_noaa_selected_record = 1099`
3. **QC keep:** `analysis_data/GESLA_QCScores.pkl` with `qc_scores >= 1`
   - `N_qc_keep = 848`
4. **Combined/closure set:** `analysis_data/GESLA_BudgetClosure.pkl` → `combinedclosed_valid_i`
   - `N_combinedclosed_valid_i = 586`
   - This set is built downstream of the QC gate in notebook 08 (so it is expected to be a subset of `qc_scores >= 1`):
     - `N_qc_and_combined = 586`
5. **Datum-consistent NOAA record:** within the combined set, keep stations with `filename` ending `-noaa`
   - `N_combined_and_noaa_record = 114`
6. **Threshold available:** within that NOAA-record subset, keep stations with finite `NWS_minor_STND`
   - `N_combined_noaa_and_thr_defined = 85`

Result: **85 stations** are eligible for NOAA STND exceedance calculations right now.

## Exceedance computation notebook and outputs

We do **not** modify the original exceedance notebook. Instead we use:

- Notebook: `noaa_thresholds/11STND_calculate_noaa_exceedances.ipynb`
  - Reads inputs from `../analysis_data` and `../input_data`
  - Writes outputs locally under:
    - Station files: `noaa_thresholds/analysis_data/noaa_stnd_exceedances/s####.nc`
    - Figures: `noaa_thresholds/figures/`
  - Skips non-eligible stations *early* (before loading station timeseries) using:
    - QC gate
    - Combined/closure membership
    - `*-noaa` selected-record requirement (STND consistency)
    - Finite NWS threshold requirement

## Final station list (85)

Each row below is a station index into `analysis_data/filtered_stns_meta.csv` with its NOAA station id (when parseable), name, location, and the **NWS minor flood threshold in STND** (meters).

|   station_index |   station_id | site_name               |     lat |      lon |   NWS_minor_STND_m |
|----------------:|-------------:|:------------------------|--------:|---------:|-------------------:|
|             866 |      1611400 | Nawiliwili              |  21.954 | -159.356 |              1.590 |
|             915 |      1612480 | Mokuoloe                |  21.433 | -157.790 |              1.932 |
|             868 |      1615680 | Kahului                 |  20.895 | -156.477 |              1.666 |
|             934 |      1617433 | Kawaihae                |  20.037 | -155.829 |              1.876 |
|             856 |      1617760 | Hilo                    |  19.730 | -155.060 |              2.201 |
|             908 |      1770000 | Pago_Pago               | -14.277 | -170.689 |              2.044 |
|             861 |      8413320 | Bar_Harbor              |  44.392 |  -68.204 |              5.782 |
|             828 |      8418150 | Portland                |  43.658 |  -70.244 |              6.265 |
|             870 |      8419870 | Seavey_Island           |  43.080 |  -70.741 |              4.044 |
|             833 |      8443970 | Boston                  |  42.355 |  -71.053 |              4.885 |
|             960 |      8447386 | Fall_River              |  41.704 |  -71.164 |              8.490 |
|            1010 |      8447435 | Chatham                 |  41.688 |  -69.951 |              3.746 |
|             872 |      8447930 | Woods_Hole              |  41.524 |  -70.671 |              2.473 |
|             874 |      8449130 | Nantucket_Island        |  41.285 |  -70.096 |              2.439 |
|             845 |      8452660 | Newport                 |  41.504 |  -71.326 |              2.406 |
|             962 |      8452944 | Conimicut_Light         |  41.717 |  -71.343 |              7.784 |
|             858 |      8454000 | Providence              |  41.807 |  -71.401 |              3.198 |
|             963 |      8454049 | Quonset_Point           |  41.587 |  -71.410 |              8.849 |
|             853 |      8461490 | New_London              |  41.361 |  -72.090 |              2.583 |
|             961 |      8465705 | New_Haven               |  41.283 |  -72.908 |              8.242 |
|             879 |      8467150 | Bridgeport              |  41.173 |  -73.182 |              3.323 |
|             859 |      8510560 | Montauk                 |  41.048 |  -71.959 |              2.558 |
|             957 |      8516945 | Kings_Point             |  40.810 |  -73.765 |              6.976 |
|             838 |      8518750 | The_Battery             |  40.701 |  -74.014 |              3.197 |
|             917 |      8519483 | Bergen_Point_West_Reach |  40.639 |  -74.146 |              3.489 |
|             834 |      8531680 | Sandy_Hook              |  40.467 |  -74.009 |              2.808 |
|             830 |      8534720 | Atlantic_City           |  39.357 |  -74.418 |              3.340 |
|             877 |      8536110 | Cape_May                |  38.968 |  -74.960 |              2.780 |
|             847 |      8557380 | Lewes                   |  38.783 |  -75.119 |              2.677 |
|             964 |      8570283 | Ocean_City_Inlet        |  38.328 |  -75.091 |              3.669 |
|             913 |      8631044 | Wachapreague            |  37.608 |  -75.686 |              2.687 |
|             896 |      8632200 | Kiptopeke               |  37.165 |  -75.988 |              2.477 |
|             951 |      8636580 | Windmill_Point          |  37.616 |  -76.290 |              1.604 |
|             841 |      8638610 | Sewells_Point           |  36.947 |  -76.330 |              2.708 |
|             905 |      8651370 | Duck                    |  36.183 |  -75.747 |              7.340 |
|             930 |      8652587 | Oregon_Inlet_Marina     |  35.795 |  -75.548 |              1.702 |
|             884 |      8656483 | Beaufort                |  34.720 |  -76.670 |              2.085 |
|             849 |      8658120 | Wilmington              |  34.227 |  -77.954 |              2.424 |
|             902 |      8661070 | Springmaid_Pier         |  33.655 |  -78.918 |             11.062 |
|             832 |      8665530 | Charleston              |  32.781 |  -79.924 |              2.977 |
|             850 |      8670870 | Fort_Pulaski            |  32.037 |  -80.902 |              3.962 |
|             829 |      8720030 | Fernandina_Beach        |  30.671 |  -81.466 |              3.127 |
|             958 |      8720218 | Mayport_Bar_Pilots_Dock |  30.398 |  -81.428 |              4.824 |
|             943 |      8721604 | Trident_Pier            |  28.416 |  -80.593 |              7.221 |
|             947 |      8722670 | Lake_Worth_Pier         |  26.613 |  -80.034 |             10.471 |
|             942 |      8723214 | Virginia_Key            |  25.732 |  -80.162 |              4.163 |
|             893 |      8723970 | Vaca_Key                |  24.711 |  -81.106 |              1.407 |
|             831 |      8724580 | Key_West                |  24.551 |  -81.808 |              2.276 |
|             873 |      8725110 | Naples                  |  26.132 |  -81.808 |              1.984 |
|             878 |      8725520 | Fort_Myers              |  26.648 |  -81.871 |              2.340 |
|             857 |      8726520 | St_Petersburg           |  27.761 |  -82.627 |              2.539 |
|             959 |      8726607 | Old_Port_Tampa          |  27.858 |  -82.553 |             10.196 |
|             950 |      8726724 | Clearwater_Beach        |  27.978 |  -82.832 |              2.192 |
|             835 |      8727520 | Cedar_Key               |  29.135 |  -83.032 |              2.379 |
|             895 |      8728690 | Apalachicola            |  29.724 |  -84.981 |              2.470 |
|             894 |      8729108 | Panama_City             |  30.152 |  -85.700 |              2.035 |
|             954 |      8729210 | Panama_City_Beach       |  30.213 |  -85.878 |              9.327 |
|             837 |      8729840 | Pensacola               |  30.404 |  -87.211 |              3.562 |
|             924 |      8735180 | Dauphin_Island          |  30.250 |  -88.075 |              1.857 |
|             966 |      8737048 | Mobile_State_Docks      |  30.705 |  -88.040 |              1.471 |
|             926 |      8747437 | Bay_Waveland_Yacht_Club |  30.325 |  -89.325 |              1.711 |
|             971 |      8768094 | Calcasieu_Pass          |  29.768 |  -93.343 |              9.410 |
|             927 |      8770570 | Sabine_Pass_North       |  29.728 |  -93.870 |              2.269 |
|             938 |      8770613 | Morgans_Point           |  29.682 |  -94.985 |              2.717 |
|             939 |      8771013 | Eagle_Point             |  29.480 |  -94.918 |              2.504 |
|             975 |      8771341 | Galveston_Bay_Entrance  |  29.357 |  -94.725 |              3.830 |
|             826 |      8771450 | Galveston_Pier_21       |  29.310 |  -94.793 |              2.555 |
|            1027 |      8775792 | Packery_Channel         |  27.633 |  -97.237 |              1.559 |
|             922 |      8775870 | Bob_Hall_Pier           |  27.581 |  -97.216 |              7.246 |
|             855 |      8779770 | Port_Isabel             |  26.061 |  -97.216 |              1.937 |
|             827 |      9410170 | San_Diego               |  32.714 | -117.174 |              3.449 |
|             836 |      9410660 | Los_Angeles             |  33.720 | -118.273 |              3.297 |
|             889 |      9410840 | Santa_Monica            |  34.008 | -118.500 |              2.886 |
|             860 |      9412110 | Port_San_Luis           |  35.169 | -120.754 |              3.437 |
|             824 |      9414290 | San_Francisco           |  37.806 | -122.466 |              3.968 |
|             925 |      9416841 | Arena_Cove              |  38.915 | -123.711 |             11.219 |
|             897 |      9418767 | North_Spit              |  40.766 | -124.217 |              7.103 |
|             875 |      9435380 | South_Beach             |  44.625 | -124.045 |              5.063 |
|             840 |      9439040 | Astoria                 |  46.207 | -123.768 |              4.341 |
|             973 |      9442396 | La_Push                 |  47.913 | -124.637 |              4.961 |
|             846 |      9443090 | Neah_Bay                |  48.370 | -124.602 |              3.834 |
|             854 |      9450460 | Ketchikan               |  55.332 | -131.626 |              8.287 |
|             852 |      9451600 | Sitka                   |  57.052 | -135.342 |              5.340 |
|             988 |      9464212 | Village_Cove            |  57.125 | -170.285 |              2.583 |
|             900 |      9755371 | San_Juan                |  18.459 |  -66.116 |              1.795 |
