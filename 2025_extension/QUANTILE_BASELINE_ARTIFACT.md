# Quantile Baseline Artifact (0.17/0.83 “Swap”) — Notes for Separate Fix

## Why this exists

While working on the **2019–2025 extension**, we discovered that the upstream gridded ASLR budget product has **quantile ordering inverted** (e.g., `q=0.17 > q=0.83`) for multiple components and the total. This is **not** caused by the extension code; it originates upstream in how the budget time series is constructed “relative to 1900”.

This is a **material change** to results if fixed, so it should be treated as its own project (separate branch / separate validation).

## Symptom (what you’ll see)

In `../analysis_data/timevarying_ASLR_gridded.nc`, at a given scenario/time, some variables satisfy:

- `q0.17 > q0.5 > q0.83` (inverted ordering)
- Example (MID, 2018; representative point): `total_aslr` has `q83-q17 < 0`

This then propagates into station-level attribution files written by:

- `../06a_regrid_ASLR_to_GESLAstations.ipynb`

## Root cause (exact mechanism)

In `../05_literature_attributable_fractions.ipynb`, level-quantiles are created per year as:

- `p17 = mean - sterr * ci_factor`
- `p50 = mean`
- `p83 = mean + sterr * ci_factor`

This part is fine on its own.

The issue is introduced when converting these **level quantiles** (relative-to-1900) into **increments** and re-integrating:

- `../05_literature_attributable_fractions.ipynb` calls `db.get_ds_time_increments(...)`
- Implementation: `../utilities.py:337` `get_ds_time_increments(ds, timekey='time')`
  - It does `diff()` over time, then **forces the first time step to exactly zero** for all quantiles:
    - `xr.concat([ds.isel(time=0) * 0, ds_inc], dim=timekey)`

When you later do `cumsum()`, the re-integrated time series becomes equivalent to:

- `out_q(t) = pp_q(t) - pp_q(1900)` for each quantile `q`

Since at `time=1900` you typically have `pp_q(1900) = mean(1900) ± sterr(1900)` (with `mean(1900)=0` but `sterr(1900)>0`), this introduces a quantile-dependent baseline subtraction. The resulting spread becomes:

- `out_q83(t) - out_q17(t) = 2 * (sterr(t) - sterr(1900))`

So whenever `sterr(t) < sterr(1900)`, the “upper” quantile can end up **below** the “lower” quantile after anchoring.

## What change would fix it (conceptually)

If the intended semantics are:

> “ASLR relative to 1900, with **0 uncertainty at the reference year** by definition of the reference”

…then quantiles should be **co-anchored** at 1900 before forming increments (i.e., all quantiles are exactly 0 at 1900).

Two equivalent upstream approaches:

1. **Override the 1900 quantile slice** after building `pp`:
   - set `pp.loc[dict(time=1900)] = 0` for all quantiles
2. **Make the reference-year uncertainty zero** before quantile construction:
   - set `sterr.loc[dict(time=1900)] = 0` (or a tiny value if needed)

Either approach yields:

- `out_q(t) = pp_q(t)` (since `pp_q(1900)=0`), and
- `out_q83 - out_q17 = 2 * sterr(t)` (no dependence on `sterr(1900)`)

## Downstream implications (what would change)

Fixing this is **material**:

- Bands will widen (often significantly) because you remove the subtraction of `±sterr(1900)`.
- Quantile ordering becomes monotone (`q0.17 ≤ q0.5 ≤ q0.83`) unless the input `sterr`/construction itself is pathological.
- Any downstream products using `../analysis_data/timevarying_ASLR_gridded.nc` quantiles change, including:
  - station regrids (`../06a_regrid_ASLR_to_GESLAstations.ipynb`)
  - exceedance calculations and attribution plots that use those quantiles
  - extension “inflation” that uses the historical bands as the base distribution

Median paths (`q=0.5`) should remain essentially unchanged (since `mean(1900)=0` already), but the uncertainty envelope will change.

## How to reproduce quickly (no full rerun required)

From `2025_extension/`:

- Open `../analysis_data/timevarying_ASLR_gridded.nc` and check `q83-q17`:
  - `total_aslr`, `AIS_aslr`, `GrIS_aslr` are sufficient to see the pattern.

Minimal snippet idea (don’t paste huge arrays; sample one point):

- Open `../analysis_data/AIS_rel1900.nc`
- Construct `pp = concat([mean-sterr, mean, mean+sterr], quantile=[0.17,0.5,0.83])`
- Apply `get_ds_time_increments(pp.to_dataset(...))['...'].cumsum('time')`
- Observe that ordering can invert if `sterr(2018) < sterr(1900)`

## How to implement + test (when you’re ready)

### Implementation location

- Primary: `../05_literature_attributable_fractions.ipynb`
  - Apply the co-anchoring change right after creating `*_rel1900_pp` datasets and before increments.
  - This is preferable to changing `get_ds_time_increments` globally (which may have other users/semantics).

### Regeneration sequence

1. Regenerate `../analysis_data/timevarying_ASLR_gridded.nc` from `../05_literature_attributable_fractions.ipynb`
2. Rerun `../06a_regrid_ASLR_to_GESLAstations.ipynb` to rewrite station-level attribution files
3. Rerun the 2025 extension notebooks that consume those quantiles (notably `04_*` and any station-plot scripts)

### Tests / sanity checks

- Quantile monotonicity check:
  - For each key variable and scenario/time, confirm `q0.17 ≤ q0.5 ≤ q0.83` at a sample of grid points.
- Spot-check against expected magnitude:
  - After the fix, `q83-q17` should track `~2*sterr(t)` (at least in sign and rough scale).
- Confirm extension visuals:
  - The “q17/q83 crossing at extension start” symptom should no longer be present (or should be much rarer), reducing the need for envelope-ordering hacks downstream.

## Notes / practical constraints

- `../analysis_data/timevarying_ASLR_gridded.nc` is very large (multi-GB). Expect heavy I/O.
- Treat `../analysis_data/` inputs as read-only except for intentionally regenerated derived artifacts as part of this dedicated fix effort.

