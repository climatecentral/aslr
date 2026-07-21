#!/usr/bin/env python
"""
14_gesla4_qc_stationmap.py

Apply the EXACT v3 quality-control procedure (from 04_GESLAstations_qc_and_matchvlm.ipynb)
to the GESLA-4 station set, then reconcile the result against the published v3 analysis.

This implements the user's "1+3" decision:
  (3) Run the full v3 QC steps fresh on all GESLA-4 stations -> a v4-native QC'd set.
  (1) Reconcile with the published v3 set: keep only gauges that also carry ASLR
      (i.e. are in the v3 budget-closure universe), and flag any published gauge that
      now FAILS QC on its v4 record.

QC steps reproduced verbatim from nb04 (steps 1-5; VLM step 6 is deferred - it does not
affect station selection or the qc_score gate that the exceedance pipeline uses):
  1. Coastal gauges only              (gauge_type == 'Coastal')
  2. Quality flag                     (overall_record_quality == 'No obvious issues')
  3. De-duplicate co-located gauges   (union-find; R1=100 m / R2=500 m + name + country;
                                       cross-operator, >=80% temporal overlap; keep longest)
  4. Record-length / period tiers     (>=100 yr 1900-2018; >30 yr 1957-2018; >10 yr 2002-2018)
  5. QC score                         (3 / 2 / 1 / 0); exceedance pipeline gates on score >= 1

The 2002-2018 PERM window is intentionally left at 2018: it is also the EWL threshold
climatology period, which stays frozen so the extended (2019-2025) counterfactual remains
comparable to the published thresholds.

Outputs (all under analysis_data/, suffixed _v4 so v3 products are untouched):
  filtered_stns_meta_v4.csv     - v4 QC'd metadata (v3 schema), with cluster_id + qc_score
  GESLA_QCScores_v4.pkl         - qc_scores array aligned to filtered_stns_meta_v4 row order
  v3_v4_station_reconciliation.csv - per published-v3 gauge: present in v4? passes v4 QC?
  logs/duplicate_resolution_log_v4.csv - dedup audit trail
"""
from __future__ import annotations

import pickle
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from haversine import haversine_vector, Unit

REPO = Path(__file__).resolve().parent
G4_DIR = REPO / "gesla4" / "input_data" / "GESLA4"
G4_META = G4_DIR / "GESLA4_metadata.csv"
ANALYSIS = REPO / "analysis_data"
LOGS = REPO / "logs"

# --- v4 -> v3 column schema map (only the columns the QC logic touches, plus context) ------
V4_TO_V3 = {
    "FILE NAME": "filename",
    "SITE NAME": "site_name",
    "SITE CODE": "site_code",
    "COUNTRY": "country",
    "CONTRIBUTOR (ABBREVIATED)": "contributor_abbreviated",
    "CONTRIBUTOR (FULL)": "contributor_full",
    "LATITUDE": "latitude",
    "LONGITUDE": "longitude",
    "COORDINATE SYSTEM": "coordinate_system",
    "START DATE/TIME": "start_date_time",
    "END DATE/TIME": "end_date_time",
    "NUMBER OF YEARS": "number_of_years",
    "DATUM INFORMATION": "datum_information",
    "GAUGE TYPE": "gauge_type",
    "OVERALL RECORD QUALITY": "overall_record_quality",
}


def load_v4_meta() -> pd.DataFrame:
    """Load GESLA-4 metadata and rename to the v3 column schema the QC code expects."""
    df = pd.read_csv(G4_META, low_memory=False)
    df.columns = [c.strip() for c in df.columns]
    df = df.rename(columns=V4_TO_V3)
    # number_of_years must be numeric for the tier filters
    df["number_of_years"] = pd.to_numeric(df["number_of_years"], errors="coerce")
    return df


# ---------------------------------------------------------------------------
# Step 1-2: coastal + quality flag  (nb04 cells 11, 19)
# ---------------------------------------------------------------------------
def coastal_and_flag_filter(df: pd.DataFrame) -> pd.DataFrame:
    reduced_df = df.iloc[np.where(df["gauge_type"] == "Coastal")]
    reduced_df = reduced_df.iloc[
        np.where(reduced_df["overall_record_quality"] == "No obvious issues")
    ]
    print(f"[step1-2] coastal + 'No obvious issues': {len(reduced_df)} stations")
    return reduced_df


# ---------------------------------------------------------------------------
# Step 3: de-duplicate co-located gauges  (nb04 cells 21-24, verbatim logic)
# ---------------------------------------------------------------------------
TS_TOL_THRESH = 0.8
R1 = 100.0   # definitely co-located -> keep longest
R2 = 500.0   # probably co-located if names match


def dedup(reduced_df: pd.DataFrame) -> pd.DataFrame:
    meta = reduced_df.copy(deep=True).reset_index(drop=True)
    meta["start_dt"] = pd.to_datetime(meta["start_date_time"])
    meta["end_dt"] = pd.to_datetime(meta["end_date_time"])

    coords = meta[["latitude", "longitude"]].to_numpy()
    N = len(meta)

    parent = np.arange(N)
    rank = np.zeros(N, dtype=int)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx == ry:
            return
        if rank[rx] < rank[ry]:
            parent[rx] = ry
        elif rank[rx] > rank[ry]:
            parent[ry] = rx
        else:
            parent[ry] = rx
            rank[rx] += 1

    site_norm = (
        meta["site_name"].astype(str).str.lower()
        .str.replace(r"[^a-z0-9]+", "", regex=True).to_numpy()
    )
    countries = meta["country"].astype(str).to_numpy()

    for i in range(N):
        lat1, lon1 = coords[i]
        dists = haversine_vector(
            np.array([[lat1, lon1]]), coords, unit=Unit.METERS, comb=True
        ).ravel()
        dists[i] = np.inf
        close_idx = np.where(dists <= R2)[0]
        ci, ni = countries[i], site_norm[i]
        for j in close_idx:
            if countries[j] != ci:
                continue
            if dists[j] <= R1 or ni == site_norm[j]:
                union(i, j)

    clusters: dict[int, list[int]] = {}
    for i in range(N):
        clusters.setdefault(find(i), []).append(i)
    cluster_id = np.zeros(N, dtype=int)
    for cid, (_, idxs) in enumerate(clusters.items()):
        for idx in idxs:
            cluster_id[idx] = cid
    meta["cluster_id"] = cluster_id

    multi_cids = [cid for cid, idxs in enumerate(clusters.values()) if len(idxs) > 1]
    cross_op_clusters = [
        cid for cid in multi_cids
        if len(set(meta[meta["cluster_id"] == cid]["contributor_abbreviated"])) > 1
    ]

    def build_duplicate_groups(threshold=TS_TOL_THRESH):
        dup_groups = []
        for cid in cross_op_clusters:
            rows = meta[meta["cluster_id"] == cid].copy()
            idx_global = list(rows.index)
            if len(idx_global) < 2:
                continue
            parent_local = {g: g for g in idx_global}
            rank_local = {g: 0 for g in idx_global}

            def find_local(x):
                while parent_local[x] != x:
                    parent_local[x] = parent_local[parent_local[x]]
                    x = parent_local[x]
                return x

            def union_local(x, y):
                rx, ry = find_local(x), find_local(y)
                if rx == ry:
                    return
                if rank_local[rx] < rank_local[ry]:
                    parent_local[rx] = ry
                elif rank_local[rx] > rank_local[ry]:
                    parent_local[ry] = rx
                else:
                    parent_local[ry] = rx
                    rank_local[rx] += 1

            edges = False
            for a, b in combinations(idx_global, 2):
                ra, rb = meta.loc[a], meta.loc[b]
                if ra["contributor_abbreviated"] == rb["contributor_abbreviated"]:
                    continue
                s = max(ra["start_dt"], rb["start_dt"])
                e = min(ra["end_dt"], rb["end_dt"])
                if e <= s:
                    continue
                ov_years = (e - s).total_seconds() / (365.25 * 24 * 3600)
                shorter = min(ra["number_of_years"], rb["number_of_years"])
                if shorter <= 0:
                    continue
                frac = min(ov_years, shorter) / shorter
                if frac >= threshold:
                    union_local(a, b)
                    edges = True
            if edges:
                comp_map: dict[int, list[int]] = {}
                for g in idx_global:
                    comp_map.setdefault(find_local(g), []).append(g)
                for comp in comp_map.values():
                    if len(comp) > 1:
                        dup_groups.append(sorted(comp))
        return dup_groups

    dup_groups = build_duplicate_groups(TS_TOL_THRESH)

    keep: set[int] = set()
    drop: set[int] = set()
    records = []
    group_id = 0
    for group in dup_groups:
        group_id += 1
        sub = meta.loc[group].copy()
        cluster_id_val = int(sub["cluster_id"].iloc[0])
        sub_sorted = sub.sort_values(
            ["number_of_years", "start_dt", "end_dt", "filename"],
            ascending=[False, True, False, True],
        )
        chosen_idx = sub_sorted.index[0]
        L_max = sub_sorted["number_of_years"].iloc[0]
        keep.add(chosen_idx)
        for idx, row in sub.iterrows():
            kept = idx == chosen_idx
            if not kept:
                drop.add(idx)
            records.append({
                "group_id": group_id,
                "cluster_id": cluster_id_val,
                "global_index": idx,
                "filename": row["filename"],
                "site_name": row["site_name"],
                "country": row["country"],
                "number_of_years": row["number_of_years"],
                "kept": kept,
                "overlap_threshold_for_grouping": TS_TOL_THRESH,
            })

    LOGS.mkdir(exist_ok=True)
    if records:
        pd.DataFrame(records).to_csv(LOGS / "duplicate_resolution_log_v4.csv", index=False)

    dedup_indices = sorted(set(range(N)) - drop)
    meta_dedup = meta.loc[dedup_indices].copy().reset_index(drop=True)
    print(f"[step3] dedup: {N} -> {len(meta_dedup)} "
          f"({N - len(meta_dedup)} dropped across {group_id} groups)")
    return meta_dedup


# ---------------------------------------------------------------------------
# Step 4-5: record-length tiers + qc score  (nb04 cells 26-35, verbatim logic)
# ---------------------------------------------------------------------------
def _period_mask(reduced_df, min_num_years, start_period_year, end_period_year):
    """validperiod: index if record spans [start,end] window, else -1 (nb04 cells 26-28)."""
    validperiod = np.full(len(reduced_df), -1, dtype=int)
    for ii, starttime in enumerate(pd.to_datetime(reduced_df["start_date_time"]).values):
        starttime = pd.Timestamp(starttime)
        endtime = pd.Timestamp(pd.to_datetime(reduced_df["end_date_time"]).iloc[ii])
        if (starttime.year <= start_period_year) and (endtime.year >= end_period_year):
            validperiod[ii] = ii
    return validperiod


def score_qc(reduced_df: pd.DataFrame) -> np.ndarray:
    reduced_df = reduced_df.reset_index(drop=True)

    vp        = _period_mask(reduced_df, 100, 1900, 2018)
    vp_strict = _period_mask(reduced_df,  30, 1957, 2018)
    vp_perm   = _period_mask(reduced_df,  10, 2002, 2018)

    valid_df  = reduced_df[vp != -1]
    valid_df  = valid_df.iloc[np.where(valid_df["number_of_years"] >= 100)]
    STRICT_df = reduced_df[vp_strict != -1]
    STRICT_df = STRICT_df.iloc[np.where(STRICT_df["number_of_years"] > 30)]
    PERM_df   = reduced_df[vp_perm != -1]
    PERM_df   = PERM_df.iloc[np.where(PERM_df["number_of_years"] > 10)]

    qc_scores = np.zeros(len(reduced_df)) * np.nan
    for si in reduced_df.index.values.ravel():
        if si in valid_df.index:
            qc_scores[si] = 3
        elif si in STRICT_df.index:
            qc_scores[si] = 2
        elif si in PERM_df.index:
            qc_scores[si] = 1
        else:
            qc_scores[si] = 0

    print(f"[step4-5] qc scores  |  >=100yr(3): {int((qc_scores==3).sum())}  "
          f">=30yr(2): {int((qc_scores==2).sum())}  "
          f">=10yr(1): {int((qc_scores==1).sum())}  fail(0): {int((qc_scores==0).sum())}")
    return qc_scores


# ---------------------------------------------------------------------------
# Reconciliation with the published v3 set  (the "1" half of 1+3)
# ---------------------------------------------------------------------------
def reconcile_with_v3(meta_v4: pd.DataFrame, qc_v4: np.ndarray) -> pd.DataFrame:
    v3 = pd.read_csv(ANALYSIS / "filtered_stns_meta.csv")
    v4_qc = dict(zip(meta_v4["filename"].astype(str), qc_v4))
    rows = []
    for i, fn in v3["filename"].astype(str).items():
        rows.append({
            "v3_index": i,
            "filename": fn,
            "in_v4": fn in v4_qc,
            "v4_qc_score": v4_qc.get(fn, np.nan),
            "passes_v4_qc": bool(v4_qc.get(fn, 0) >= 1),
        })
    rec = pd.DataFrame(rows)
    n = len(rec)
    print(f"[reconcile] published v3 gauges: {n}  |  in v4: {int(rec['in_v4'].sum())}  "
          f"|  pass v4 QC (>=1): {int(rec['passes_v4_qc'].sum())}  "
          f"|  in-v3 but now fail v4 QC: {int(((rec['in_v4']) & (~rec['passes_v4_qc'])).sum())}")
    return rec


def main() -> int:
    df = load_v4_meta()
    print(f"[load] GESLA-4 stations: {len(df)}")
    reduced = coastal_and_flag_filter(df)
    meta_dedup = dedup(reduced)
    qc_scores = score_qc(meta_dedup)

    meta_dedup = meta_dedup.reset_index(drop=True)
    meta_dedup["qc_score"] = qc_scores

    ANALYSIS.mkdir(exist_ok=True)
    meta_dedup.to_csv(ANALYSIS / "filtered_stns_meta_v4.csv", index=False)
    with open(ANALYSIS / "GESLA_QCScores_v4.pkl", "wb") as f:
        pickle.dump(qc_scores, f)

    rec = reconcile_with_v3(meta_dedup, qc_scores)
    rec.to_csv(ANALYSIS / "v3_v4_station_reconciliation.csv", index=False)

    print("\n[done] wrote filtered_stns_meta_v4.csv, GESLA_QCScores_v4.pkl, "
          "v3_v4_station_reconciliation.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
