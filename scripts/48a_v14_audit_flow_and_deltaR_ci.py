#!/usr/bin/env python3
"""
48a_v14_audit_flow_and_deltaR_ci.py
V14 P0/P1 Hardening Computations:
  1) Exact TMA Cohort Inclusion Flow (81 -> 75 table cores / 74 OME-TIFF cores -> 72 patients
     -> 66 null model -> 64 PCF -> 51 boundary -> 47 Leave-C1QB-out -> 46 original CN1/CN2)
     plus per-grade Area, IBA1+ Count, and IBA1+ Density QC statistics.
  2) Complete Unified Cross-Scale Delta_r Matrix with 95% CIs, two-sided P-values, and BH-FDR
     for both Scavenger references: (a) CD163/SPP1 and (b) 20-gene Curated Scavenger.
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
P0_DIR   = os.path.join(AUD_DIR, "v13_p0_hardening")
V14_DIR  = os.path.join(AUD_DIR, "v14_hardening")
os.makedirs(V14_DIR, exist_ok=True)

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(n)
    res[order] = adj
    out[ok] = res
    return out

# ==============================================================================
# 1. EXACT TMA COHORT INCLUSION FLOW & AREA/DENSITY QC
# ==============================================================================
df_qc = pd.read_csv(os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"))
df_pat = df_qc.groupby(["Sample_ID", "WHO_grade"], as_index=False).agg(
    n_ome_cores=("Position", "count"),
    n_IBA1_cells=("n_IBA1_cells", "sum"),
    tissue_area_mm2=("tissue_area_mm2", "sum"),
)
df_pat["IBA1_density_mm2"] = df_pat["n_IBA1_cells"] / df_pat["tissue_area_mm2"]

grade_order = ["I", "II", "III", "IV"]
qc_rows = []
for g in grade_order:
    sub = df_pat[df_pat["WHO_grade"] == g]
    qc_rows.append({
        "WHO_grade": f"WHO {g}",
        "n_patients": len(sub),
        "n_ome_cores": int(sub["n_ome_cores"].sum()),
        "median_IBA1_cells": round(float(sub["n_IBA1_cells"].median()), 1),
        "IQR_IBA1_cells": f"{sub['n_IBA1_cells'].quantile(0.25):.0f}-{sub['n_IBA1_cells'].quantile(0.75):.0f}",
        "median_area_mm2": round(float(sub["tissue_area_mm2"].median()), 2),
        "IQR_area_mm2": f"{sub['tissue_area_mm2'].quantile(0.25):.2f}-{sub['tissue_area_mm2'].quantile(0.75):.2f}",
        "median_IBA1_density_mm2": round(float(sub["IBA1_density_mm2"].median()), 1),
        "IQR_IBA1_density_mm2": f"{sub['IBA1_density_mm2'].quantile(0.25):.0f}-{sub['IBA1_density_mm2'].quantile(0.75):.0f}",
    })

kw_cells = stats.kruskal(*[df_pat.loc[df_pat["WHO_grade"] == g, "n_IBA1_cells"] for g in grade_order])
kw_area  = stats.kruskal(*[df_pat.loc[df_pat["WHO_grade"] == g, "tissue_area_mm2"] for g in grade_order])
kw_dens  = stats.kruskal(*[df_pat.loc[df_pat["WHO_grade"] == g, "IBA1_density_mm2"] for g in grade_order])

qc_rows.append({
    "WHO_grade": "All (KW P-value)",
    "n_patients": len(df_pat),
    "n_ome_cores": int(df_pat["n_ome_cores"].sum()),
    "median_IBA1_cells": round(float(kw_cells.pvalue), 4),
    "IQR_IBA1_cells": f"H={kw_cells.statistic:.2f}",
    "median_area_mm2": round(float(kw_area.pvalue), 4),
    "IQR_area_mm2": f"H={kw_area.statistic:.2f}",
    "median_IBA1_density_mm2": round(float(kw_dens.pvalue), 4),
    "IQR_IBA1_density_mm2": f"H={kw_dens.statistic:.2f}",
})
df_grade_qc = pd.DataFrame(qc_rows)
df_grade_qc.to_csv(os.path.join(V14_DIR, "V14_TMA_Grade_Area_Density_QC.csv"), index=False)

# Exact inclusion flow table
flow_rows = [
    ("1. Initial TMA slide cores", 81, "—", 0, "Full 7-color glioma TMA array (Positions 1–81)"),
    ("2. Graded TMA summary table", 75, 72, 6, "Excluded 6 cores without WHO grade (merged 3 duplicate pairs -> 72 unique patients)"),
    ("3. Whole-core OME-TIFF spatial imaging", 74, 72, 1, "1 redundant duplicate core absent from OME-TIFF export; all 72 unique patients retained (2 duplicate pairs merged)"),
    ("4. Centroid-based single-cell spatial atlas", 74, 72, 0, "All 72 graded patients (659,784 IBA1+ centroid detections; median 8,325/patient)"),
    ("5. Abundance-matched spatial null model", 68, 66, 6, "Excluded 6 patients with <10 CD14+CD68+C1QB+ TAM detections (insufficient for 40-um island permutation)"),
    ("6. 0–150 um pair enrichment (PCF)", 66, 64, 8, "Excluded 8 patients with <25 TAMs or <25 TMEM119+ microglia detections"),
    ("7. CN1 boundary decay shell (0–250 um)", 53, 51, 21, "Excluded 21 patients with <50 CN1 cells or <50 non-CN1 cells for radial shell estimation"),
    ("8. Leave-C1QB-out CN1 vs CN2 paired test", 49, 47, 25, "Excluded 25 patients lacking >=10 cells in both CN1_noC1QB and CN2_noC1QB on the same patient tissue"),
    ("9. Original full-marker CN1 vs CN2 sensitivity", 48, 46, 26, "Excluded 26 patients lacking >=10 cells in both full-marker CN1 and CN2 niches"),
]
df_flow = pd.DataFrame(flow_rows, columns=["Analysis_Step", "n_Cores", "n_Patients", "n_Excluded_from_Prior_or_72", "Exact_Inclusion_Exclusion_Criterion"])
df_flow.to_csv(os.path.join(V14_DIR, "V14_TMA_Cohort_Flow_and_Inclusion.csv"), index=False)

print("=== V14 TMA GRADE QC ===")
print(df_grade_qc.to_string(index=False))
print("\n=== V14 TMA INCLUSION FLOW ===")
print(df_flow[["Analysis_Step", "n_Cores", "n_Patients"]].to_string(index=False))

# ==============================================================================
# 2. UNIFIED CROSS-SCALE DELTA-R WITH 95% CI, TWO-SIDED P-VALUE, AND BH-FDR
# ==============================================================================
df_dr = pd.read_csv(os.path.join(P0_DIR, "P0_4_Unified_Complement_minus_Scavenger_DeltaR.csv"))
# Load GLASS paired bootstrap if available
glass_boot_path = os.path.join(AUD_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv")
df_glass_boot = pd.read_csv(glass_boot_path) if os.path.exists(glass_boot_path) else pd.DataFrame()

out_rows = []
for _, r in df_dr.iterrows():
    cohort = r["Cohort"]
    cp     = r["Comp_Prog"]
    sp     = r["Scav_Prog"]
    n      = int(r["n"])
    rc     = float(r["r_Comp"])
    rs     = float(r["r_Scav"])
    dr     = float(r["Delta_r_Comp_minus_Scav"])
    ci_lo  = r["CI95_lo"]
    ci_hi  = r["CI95_hi"]
    pval   = r["SignFlip_P"]

    if cohort.startswith("Visium_"):
        method = "Patient-level paired bootstrap (5,000x) & exact sign-flip"
    else:
        # Analytical Fisher-z 95% CI & two-sided z-test on correlation difference
        zc = np.arctanh(np.clip(rc, -0.999, 0.999))
        zs = np.arctanh(np.clip(rs, -0.999, 0.999))
        se_z = np.sqrt(2.0 / max(n - 3, 1))
        z_stat = (zc - zs) / se_z
        pval = float(2.0 * stats.norm.sf(abs(z_stat)))
        # Delta-method SE on r-scale (conservative independent-r bound)
        se_r = np.sqrt(((1.0 - rc**2)**2 + (1.0 - rs**2)**2) / max(n - 3, 1))
        ci_lo = float(dr - 1.96 * se_r)
        ci_hi = float(dr + 1.96 * se_r)
        method = "Fisher-z two-sided test & delta-method 95% CI"

    out_rows.append({
        "Cohort": cohort,
        "Scav_Ref": sp,
        "Comp_Prog": cp,
        "n": n,
        "r_Comp": round(rc, 4),
        "r_Scav": round(rs, 4),
        "Delta_r": round(dr, 4),
        "CI95_lo": round(float(ci_lo), 4),
        "CI95_hi": round(float(ci_hi), 4),
        "P_value": float(pval),
        "CI_Method": method,
    })

df_full = pd.DataFrame(out_rows)
# Apply BH-FDR within each (Cohort, Scav_Ref) family of 5 complement definitions
df_full["BH_FDR"] = np.nan
for (c, s), idx in df_full.groupby(["Cohort", "Scav_Ref"]).groups.items():
    df_full.loc[idx, "BH_FDR"] = bh_fdr(df_full.loc[idx, "P_value"].values)

df_full.to_csv(os.path.join(V14_DIR, "V14_Unified_DeltaR_Full_CI_FDR.csv"), index=False)

print("\n=== V14 UNIFIED DELTA-R (vs CD163_SPP1) WITH 95% CI & FDR ===")
s1 = df_full[(df_full["Scav_Ref"] == "CD163_SPP1") & (df_full["Comp_Prog"].isin(["C1Q_3g", "Comp_4g", "MP3", "TAM_7"]))]
print(s1[["Cohort", "Comp_Prog", "Delta_r", "CI95_lo", "CI95_hi", "P_value", "BH_FDR"]].to_string(index=False))

print("\n=== V14 UNIFIED DELTA-R (vs Curated_Scav) WITH 95% CI & FDR ===")
s2 = df_full[(df_full["Scav_Ref"] == "Curated_Scav") & (df_full["Comp_Prog"].isin(["C1Q_3g", "Comp_4g", "MP3", "TAM_7"]))]
print(s2[["Cohort", "Comp_Prog", "Delta_r", "CI95_lo", "CI95_hi", "P_value", "BH_FDR"]].to_string(index=False))
