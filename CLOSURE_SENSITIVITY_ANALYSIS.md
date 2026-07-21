# Budget-closure sensitivity to GESLA-4's post-2018 data

**Context.** The 2025 deliverable recomputes exceedances on GESLA-4 (records through 2025)
but reuses the published attribution/budget-closure machinery, which was built on GESLA-3
(records through ~2018). This note documents a sensitivity analysis of whether GESLA-4's
extra post-2018 observations change **budget closure** — the test that defines which stations
enter the analysis (`combinedclosed_valid_i`).

## The question

Budget closure (nb08) classifies a gauge as *closed/bound* by comparing its **observed**
1993–2020 sea-level trend against the **modeled budget** trend (F20) minus **VLM**:

> closed  ⇔  `|obs_slope − (budget_slope − VLM)| ≤ σ_obs`  **OR**  `obs_slope − (budget_slope − VLM) > 0`

The **Frederikse-2020 budget grids end in 2018.** In v3 the observed record also ended ~2018,
so observed and budget trends shared a window. GESLA-4 extends the *observed* record past 2018.
Does using those extra years change the closed set — and if so, additively or subtractively?
(Not knowable a priori.)

## Approaches considered

| Option | Observed window | Budget window | Verdict |
|---|---|---|---|
| A. Truncate observations | 1993–2018 | 1993–2018 (native) | Discards v4's new data; window-consistent but wasteful |
| **B. Extend the budget (chosen)** | **1993–2020** | **linearly extended to 2020** | Uses all data; windows aligned; matches the 2025-extension method |
| C. Recompute everything uniformly | 1993–2020 | extended | Fully consistent, but would override the published set on an imperfect reproduction |

**Chosen method (B):** extend each station's F20 total budget to 2020 by the *same* linear
method used for the ASLR 2025-extension — degree-1 fit on 2000–2018, extrapolate — then take
the 1993–2020 trend. VLM (Hammond, a 1993–2020 rate) is unchanged. This aligns the observed,
budget, and VLM windows without truncating v4 data.

Note (raised during review): because the extension continues the 2000–2018 fit line, the
extended budget's 1993–2020 slope is *nearly identical* to its 1993–2018 slope — the trend is a
rate, so extrapolation barely moves it. Confirmed empirically below.

## Verification

`verify_closure_window.py` recomputes closure for every v3-authoritative gauge present in v4
(reusing the published per-station F20 budget from `f20_at_gesla/` and VLM from
`filtered_stns_meta.csv`; only the observed record (v4) and the window/extension vary),
under the v3-equivalent test (A) and the extend-budget test (B). Output:
`analysis_data/verify_closure_window.csv`.

### Results (339 v3-authoritative gauges present in GESLA-4)

- **Budget rate is essentially unchanged by extension:** median
  `|budget_slope_extended(1993–2020) − budget_slope(1993–2018)| = 0.038 mm/yr`. Confirms the
  extrapolation is a benign, window-aligning device, not a trend-altering one.
- **Closed counts:** v3-equivalent (1993–2018) = **330**; extend-budget (1993–2020) = **335**.
- **Flips:** **8 gained** (not→closed), **3 lost** (closed→not); **net +5** — mildly *additive*.
- **Reproduction gap:** our recompute reproduces **330 / 339** of the published-closed gauges
  under the v3-equivalent window. The 9-gauge gap reflects small implementation differences
  (budget summed from `f20_at_gesla/` vs nb08's internal computation; borderline `bias > 0`
  cases), **not** a window effect. This is why the recompute is not treated as authoritative
  enough to *override* the published classification.

## Decision (applied in the pipeline)

- **Old (v3-authoritative) stations: keep the published closure** (`combinedclosed_valid_i`).
  They were validly published as closed; the ~4–9-gauge recompute noise does not justify
  dropping any. The extra v4 years are used for their *exceedance counts* (1970–2025) but not
  to re-adjudicate their closure.
- **New (genuinely-new GESLA-4) stations: extend-budget closure** (they have no published
  answer). Implemented in `08b_new_station_closure.py`: interpolate the gridded F20 budget to
  the new location, extend it to 2020, and apply the closure test over 1993–2020. Result:
  **77 of 122 candidates close** (see `analysis_data/new_station_closure_results.csv`).

This "inherit-published-for-old + extend-budget-for-new" split keeps full consistency with the
published paper while bringing the new stations in by an identical, defensible method.

## Artifacts

| File | Contents |
|---|---|
| `verify_closure_window.py` | The A-vs-B sensitivity test (this analysis) |
| `analysis_data/verify_closure_window.csv` | Per-gauge slopes + closed flags under both windows |
| `08b_new_station_closure.py` | New-station interpolation + extend-budget closure |
| `analysis_data/new_station_closure_results.csv` | Per-candidate closure diagnostics + closed flag |

## Caveats

- The recompute is a faithful *reproduction*, not a bit-exact rerun of nb08 (330/339 match).
- One GESLA-4 record (`walsoorden`) had a corrupt trend (~−8.6×10⁶ mm/yr); the closure test
  rejected it automatically — a useful robustness check, but flag any record with an extreme
  observed slope before trusting downstream counts.
- 24 of the 122 new candidates have **no budget** (inland/estuary gauges >120 km from any wet
  grid cell) and cannot be closure-tested; they are legitimately excluded.
