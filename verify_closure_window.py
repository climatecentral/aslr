#!/usr/bin/env python
"""
verify_closure_window.py

Does using GESLA-4's post-2018 years change budget-closure for the v3-authoritative
gauges? Compares two self-consistent closure tests per gauge:

  (a) v3-equivalent : observed trend 1993-2018  vs  F20 budget trend 1993-2018
  (b) extend-budget : observed trend 1993-2020  vs  F20 budget LINEARLY EXTENDED to 2020
                      (fit 2000-2018, extrapolate 2019-2020 -- exactly the 2025-extension
                       method) then trend 1993-2020

Both use VLM (Hammond 1993-2020 rate, constant) via relative-SL = budget - VLM, and the
nb08 rule: closed = |obs - (budget - vlm)| <= sigma_obs  OR  obs - (budget - vlm) > 0.
Budget total + VLM reused from published per-station products; only the window/extension
and the observed record (v4) vary. One record read per gauge.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr, pickle

REPO = Path(__file__).resolve().parent
A = REPO / "analysis_data"
G4 = REPO / "gesla4" / "input_data" / "GESLA4"
F20 = ["ais_rsl_mean", "glac_rsl_mean", "gris_rsl_mean",
       "nonthermosteric_mean", "thermosteric_mean", "tws_rsl_mean"]
FIT0, FIT1 = 2000, 2018


def ols(years, vals):
    m = np.isfinite(vals)
    if m.sum() < 3:
        return np.nan, np.nan
    p, cov = np.polyfit(years[m], vals[m], 1, cov=True)
    return float(p[0]), float(np.sqrt(cov[0, 0]))


def extend_linear(hist, yrs_hist, yrs_out):
    """2025-extension method: degree-1 fit on FIT0-FIT1, keep original through FIT1."""
    fitm = (yrs_hist >= FIT0) & (yrs_hist <= FIT1)
    out = np.full(len(yrs_out), np.nan)
    for i, y in enumerate(yrs_out):
        if y <= yrs_hist.max():
            out[i] = hist[np.where(yrs_hist == y)[0][0]]
    yv = hist[fitm]
    if np.isfinite(yv).sum() >= 2:
        p = np.polyfit(yrs_hist[fitm].astype(float) - FIT0, yv, 1)
        for i, y in enumerate(yrs_out):
            if y > yrs_hist.max():
                out[i] = np.polyval(p, y - FIT0)
    return out


def obs_annual(fn):
    df = pd.read_csv(G4 / fn, skiprows=41, sep=r"\s+",
                     names=["d", "t", "sl", "q", "u"], engine="python")
    dt = pd.to_datetime(df["d"] + " " + df["t"], errors="coerce")
    sl = pd.Series(df["sl"].to_numpy(), index=dt).dropna()
    sl = sl.where(sl > -99).dropna()
    if sl.empty:
        return None
    return sl.groupby(sl.index.year).mean() * 1000.0   # mm, annual means


def closed(o, s, budslope, vlm):
    if not (np.isfinite(o) and np.isfinite(s) and np.isfinite(budslope) and np.isfinite(vlm)):
        return None
    bias = o - (budslope - vlm)
    return bool((abs(bias) <= s) or (bias > 0))


def main():
    v3 = pd.read_csv(A / "filtered_stns_meta.csv")
    rec = pd.read_csv(A / "v3_v4_station_reconciliation.csv")
    bc = pickle.load(open(A / "GESLA_BudgetClosure.pkl", "rb"))
    try:
        dead = pickle.load(open(A / "DeadIDs.pkl", "rb"))
    except FileNotFoundError:
        dead = np.array([])
    auth = set(int(i) for i in bc["combinedclosed_valid_i"]) - set(int(i) for i in np.ravel(dead))
    vlm_col = v3["vlm_1993_2020(mm/yr)"].to_numpy()

    budget = None
    for v in F20:
        r = xr.open_dataset(A / f"f20_at_gesla/{v}_rel1900.nc")["results"]
        budget = r if budget is None else budget + r
    byr = budget.time.values                              # 1900..2018
    yrs_ext = np.arange(1900, 2021)
    m9318 = (byr >= 1993) & (byr <= 2018)

    inv4 = set(rec.loc[rec["in_v4"], "v3_index"])
    rows = []
    for i in sorted(auth & inv4):
        fn = str(v3["filename"].iloc[i])
        vlm = vlm_col[i]
        bvals = budget.isel(station=i).values
        bslope_9318, _ = ols(byr[m9318], bvals[m9318])
        bext = extend_linear(bvals, byr, yrs_ext)
        me = (yrs_ext >= 1993) & (yrs_ext <= 2020)
        bslope_ext, _ = ols(yrs_ext[me], bext[me])
        ann = obs_annual(fn)
        if ann is None:
            continue
        ay = ann.index.to_numpy().astype(float)
        o18, s18 = ols(ay[(ay >= 1993) & (ay <= 2018)], ann.values[(ay >= 1993) & (ay <= 2018)])
        o20, s20 = ols(ay[(ay >= 1993) & (ay <= 2020)], ann.values[(ay >= 1993) & (ay <= 2020)])
        rows.append(dict(v3_index=i, filename=fn, vlm=vlm,
                         bslope_9318=bslope_9318, bslope_ext=bslope_ext,
                         obs_9318=o18, obs_9320=o20,
                         closed_v3equiv=closed(o18, s18, bslope_9318, vlm),
                         closed_extend=closed(o20, s20, bslope_ext, vlm)))

    df = pd.DataFrame(rows)
    df.to_csv(A / "verify_closure_window.csv", index=False)
    both = df.dropna(subset=["closed_v3equiv", "closed_extend"])
    ca, cb = int(both.closed_v3equiv.sum()), int(both.closed_extend.sum())
    lose = int(((both.closed_v3equiv) & (~both.closed_extend)).sum())
    gain = int(((~both.closed_v3equiv) & (both.closed_extend)).sum())
    dbud = float((both.bslope_ext - both.bslope_9318).abs().median())
    print(f"v3-authoritative gauges present in v4 tested: {len(both)}")
    print(f"  closed, v3-equivalent (1993-2018):        {ca}")
    print(f"  closed, extend-budget (1993-2020):        {cb}")
    print(f"  flips: lose {lose} (v3->not), gain {gain} (not->v3);  net {cb-ca:+d}")
    print(f"  median |budget_slope_ext - budget_slope_9318|: {dbud:.4f} mm/yr  (rate ~unchanged, as expected)")
    print(f"  v3-authoritative failing extend-budget closure: {int((~both.closed_extend).sum())} "
          f"(all were closed in published v3)")
    print("wrote analysis_data/verify_closure_window.csv")


if __name__ == "__main__":
    raise SystemExit(main())
