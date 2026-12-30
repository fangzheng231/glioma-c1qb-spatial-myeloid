#!/usr/bin/env python3
"""
40a_karimi_imc_analysis.py
Independent Protein-Level Perivascular Validation (Karimi et al., Nature 2023 IMC; 106 primary IDHwt GBM patients,
192 cores, 616,561 single cells) — strictly focused on V12's CD163+ monocyte-derived BMDM vs. P2RY12+
brain-resident Microglia spatial organization around CD31+ endothelium (zero overlap with HLA-DR gradients).
"""

import os
import re
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
CELLS_P  = r"C:\Users\Adrien\Documents\Codex\2026-12-26\new-chat\vessel\cells.csv.gz"

df = pd.read_csv(CELLS_P)
print("Unique cell types:\n", df["type"].value_counts().to_string())

# Extract patient ID from core (e.g. Glioma_001C1 -> Glioma_001)
df["patient"] = df["core"].str.replace(r"C\d+$", "", regex=True)
df["CD163_cov"]  = 100.0 * df["CD163"] / df["area"].clip(lower=1)
df["P2RY12_cov"] = 100.0 * df["P2RY12"] / df["area"].clip(lower=1)
df["CD68_cov"]   = 100.0 * df["CD68"] / df["area"].clip(lower=1)

# Identify cell groups
endo_types = [t for t in df["type"].unique() if "endo" in str(t).lower()]
bmdm_types = [t for t in df["type"].unique() if "bmdm" in str(t).lower()]
mg_types   = [t for t in df["type"].unique() if "mg" in str(t).lower() or "microglia" in str(t).lower()]
print(f"\nEndo types: {endo_types}\nBMDM types: {bmdm_types}\nMG types:   {mg_types}")

# Compute Euclidean distance (1 px = 1 um in Karimi IMC) from every cell to nearest Endothelial cell per core
dist_arr = np.full(len(df), np.nan)
for core_id, idx in df.groupby("core").groups.items():
    sub = df.loc[idx]
    endo_sub = sub[sub["type"].isin(endo_types)]
    if len(endo_sub) < 3:
        continue
    tree = cKDTree(endo_sub[["x", "y"]].values)
    d, _ = tree.query(sub[["x", "y"]].values, k=1)
    dist_arr[idx] = d

df["dist_endo_um"] = dist_arr
df_v = df[df["dist_endo_um"].notna()].copy()
print(f"\nValid cells with >=3 endothelial cells in core: {len(df_v):,} across {df_v['core'].nunique()} cores / {df_v['patient'].nunique()} patients")

# 1. Patient-level median distance to nearest CD31+ endothelium:
#    CD163+ BMDM vs All BMDM vs P2RY12+ Microglia vs All Microglia vs Cancer
df_v["Group"] = "Other"
df_v.loc[df_v["type"].isin(bmdm_types), "Group"] = "BMDM"
df_v.loc[df_v["type"].isin(mg_types), "Group"] = "Microglia"
df_v.loc[df_v["type"] == "Cancer", "Group"] = "Tumor"

# Also split BMDM into CD163+ BMDM (CD163 > 0) vs CD163- BMDM, and P2RY12+ MG
pat_dist = []
for pat, grp in df_v.groupby("patient"):
    b_all = grp[grp["Group"] == "BMDM"]["dist_endo_um"]
    b_163 = grp[(grp["Group"] == "BMDM") & (grp["CD163"] > 0)]["dist_endo_um"]
    b_neg = grp[(grp["Group"] == "BMDM") & (grp["CD163"] == 0)]["dist_endo_um"]
    m_all = grp[grp["Group"] == "Microglia"]["dist_endo_um"]
    m_p2r = grp[(grp["Group"] == "Microglia") & (grp["P2RY12"] > 0)]["dist_endo_um"]
    tum   = grp[grp["Group"] == "Tumor"]["dist_endo_um"]
    pat_dist.append({
        "patient": pat,
        "n_BMDM": len(b_all), "n_CD163_BMDM": len(b_163), "n_MG": len(m_all),
        "med_BMDM": b_all.median() if len(b_all) >= 5 else np.nan,
        "med_CD163_BMDM": b_163.median() if len(b_163) >= 5 else np.nan,
        "med_CD163neg_BMDM": b_neg.median() if len(b_neg) >= 5 else np.nan,
        "med_MG": m_all.median() if len(m_all) >= 5 else np.nan,
        "med_P2RY12_MG": m_p2r.median() if len(m_p2r) >= 5 else np.nan,
        "med_Tumor": tum.median() if len(tum) >= 5 else np.nan,
    })
df_pd = pd.DataFrame(pat_dist)
df_pd.to_csv(os.path.join(AUD_DIR, "V12_Karimi_IMC_Patient_EndoDistances.csv"), index=False)

rng = np.random.default_rng(42)
print("\n=== Patient-Level Paired Distance to Nearest CD31+ Endothelial Cell (1 px = 1 um) ===")
for c1, c2, lbl in [
    ("med_CD163_BMDM", "med_P2RY12_MG", "CD163+ BMDM vs. P2RY12+ Microglia"),
    ("med_BMDM", "med_MG", "All BMDM vs. All Microglia"),
    ("med_CD163_BMDM", "med_CD163neg_BMDM", "CD163+ BMDM vs. CD163- BMDM"),
    ("med_CD163_BMDM", "med_Tumor", "CD163+ BMDM vs. Tumor Cells"),
]:
    sub = df_pd[[c1, c2]].dropna()
    diff = (sub[c1] - sub[c2]).values
    boots = [np.mean(rng.choice(diff, len(diff), True)) for _ in range(5000)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    _, pv = wilcoxon(sub[c1].values, sub[c2].values)
    pct_closer = 100.0 * np.mean(diff < 0)
    print(f"  {lbl:36s} (n={len(sub):3d} pts): {sub[c1].mean():.1f} vs {sub[c2].mean():.1f} um | diff={diff.mean():+.2f} um (95% CI {lo:+.2f} to {hi:+.2f}), {pct_closer:.1f}% closer, Wilcoxon P={pv:.3e}")

# 2. Distance bins (0-15, 15-30, 30-45, 45-60, 60-90, 90-120, >=120 um):
#    Patient-weighted mean CD163 coverage (within BMDMs), BMDM / (BMDM + MG) fraction, and P2RY12 coverage
bins = [0, 15, 30, 45, 60, 90, 120, 1e9]
bin_lbls = ["0–15", "15–30", "30–45", "45–60", "60–90", "90–120", "≥120"]
df_v["dist_bin"] = pd.cut(df_v["dist_endo_um"], bins=bins, labels=bin_lbls, right=False)

mye_v = df_v[df_v["Group"].isin(["BMDM", "Microglia"])].copy()
mye_v["is_BMDM"] = (mye_v["Group"] == "BMDM").astype(float)
mye_v["is_CD163_BMDM"] = ((mye_v["Group"] == "BMDM") & (mye_v["CD163"] > 0)).astype(float)

# Per-patient bin summaries (equal patient weight)
pat_bins = mye_v.groupby(["patient", "dist_bin"], observed=True).agg(
    n_mye=("is_BMDM", "size"),
    frac_BMDM=("is_BMDM", "mean"),
    frac_CD163_BMDM=("is_CD163_BMDM", "mean"),
    CD163_cov=("CD163_cov", "mean"),
    P2RY12_cov=("P2RY12_cov", "mean"),
).reset_index()

bin_summary = []
for bl in bin_lbls:
    sub = pat_bins[(pat_bins["dist_bin"] == bl) & (pat_bins["n_mye"] >= 3)]
    row = {"dist_bin": bl, "n_patients": len(sub)}
    for col in ["frac_BMDM", "frac_CD163_BMDM", "CD163_cov", "P2RY12_cov"]:
        v = sub[col].values
        boots = [np.mean(rng.choice(v, len(v), True)) for _ in range(2000)]
        row[f"{col}_mean"] = float(np.mean(v))
        row[f"{col}_lo"]   = float(np.percentile(boots, 2.5))
        row[f"{col}_hi"]   = float(np.percentile(boots, 97.5))
    bin_summary.append(row)
df_bs = pd.DataFrame(bin_summary)
df_bs.to_csv(os.path.join(AUD_DIR, "V12_Karimi_IMC_Distance_Bins.csv"), index=False)
print("\n=== Distance Bins from CD31+ Endothelium (Patient-Weighted Means) ===")
print(df_bs[["dist_bin", "n_patients", "frac_BMDM_mean", "frac_CD163_BMDM_mean", "CD163_cov_mean", "P2RY12_cov_mean"]].round(4).to_string(index=False))

# 3. Pick 2 BEST NON-OVERLAPPING representative GBM cores (strictly excluding 084C1, 060C1, 087C3!)
#    Criteria: high Endothelial + high CD163+ BMDM + decent P2RY12+ Microglia + clear perivascular separation
exclude_cores = {"Glioma_084C1", "Glioma_060C1", "Glioma_087C3"}
core_cand = []
for cid, grp in df_v.groupby("core"):
    if cid in exclude_cores:
        continue
    n_e = (grp["type"].isin(endo_types)).sum()
    b163 = grp[(grp["Group"] == "BMDM") & (grp["CD163"] > 0)]["dist_endo_um"]
    mg   = grp[(grp["Group"] == "Microglia") & (grp["P2RY12"] > 0)]["dist_endo_um"]
    if n_e >= 40 and len(b163) >= 150 and len(mg) >= 80:
        core_cand.append({
            "core": cid, "n_endo": n_e, "n_CD163_BMDM": len(b163), "n_P2RY12_MG": len(mg),
            "med_CD163_BMDM": b163.median(), "med_P2RY12_MG": mg.median(),
            "gap_um": mg.median() - b163.median()
        })
df_cc = pd.DataFrame(core_cand).sort_values("gap_um", ascending=False)
print("\n=== Top Non-Overlapping Candidate GBM Cores (Excluding 084C1, 060C1, 087C3) ===")
print(df_cc.head(8).round(1).to_string(index=False))
