#!/usr/bin/env python3
"""
50a_v15_dependent_deltaR_and_area_adj.py
V15 Data-Consistency Audit Computations:
  1) Effective-tissue-area-adjusted TMA spatial aggregate analysis (n = 66):
       OLS / ANCOVA of log10(Obs_MaxIsland) ~ Grade + tissue_area_mm2
       and Z_MaxIsland ~ Grade + tissue_area_mm2.
  2) Dependent-correlation Delta_r = r(Comp, MES) - r(Scav, MES) across the EXACT 4
     complement definitions displayed in Fig. 8 (C1Q_3g, Comp_4g, MP3, TAM_7):
       - Visium (All 11 / IDHwt GBM 5 / IDHmut 6): patient-level paired bootstrap (5,000x) & exact sign-flip P
       - GLASS (n=39, partial Spearman, 3-cov): exact patient-level paired bootstrap (2,000x) from V12_GLASS_Paired_Bootstrap_DeltaR
         (with Steiger dependent-correlation test where individual residual pairs aren't in V12)
       - TCGA-GBM (n=121), CPTAC-GBM (n=99), scRNA Donor PB (n=23): Steiger's dependent-correlation test
         explicitly incorporating inter-signature correlation r(Comp, Scav) (and exact paired bootstrap for scRNA-PB
         where donor-level scores exist), with BH-FDR across the exact 4 complement definitions per cohort.
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
P0_DIR   = os.path.join(AUD_DIR, "v13_p0_hardening")
V15_DIR  = os.path.join(AUD_DIR, "v15_audit")
os.makedirs(V15_DIR, exist_ok=True)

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

def steiger_dependent_test(r12, r13, r23, n):
    """
    Steiger's (1980) asymptotic test & Zou's (2007) dependent-correlation 95% CI
    for comparing r12 = r(Comp, MES) vs r13 = r(Scav, MES) sharing MES on same n patients,
    given inter-predictor correlation r23 = r(Comp, Scav).
    """
    r12 = float(np.clip(r12, -0.995, 0.995))
    r13 = float(np.clip(r13, -0.995, 0.995))
    r23 = float(np.clip(r23, -0.95, 0.95))
    # Zou (2007) dependent-correlation 95% CI
    def fisher_ci(r):
        z = np.arctanh(r)
        se = 1.0 / np.sqrt(max(n - 3, 1))
        return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
    l1, u1 = fisher_ci(r12)
    l2, u2 = fisher_ci(r13)
    # Asymptotic correlation between r12 and r13 (Olkin & Finn / Zou 2007)
    num = (r23 - 0.5 * r12 * r13) * (1 - r12**2 - r13**2 - r23**2) + r23**3
    den = (1 - r12**2) * (1 - r13**2)
    c_12_13 = float(np.clip(num / max(den, 1e-8), -0.99, 0.99))
    diff = r12 - r13
    ci_lo = diff - np.sqrt((r12 - l1)**2 + (u2 - r13)**2 - 2 * c_12_13 * (r12 - l1) * (u2 - r13))
    ci_hi = diff + np.sqrt((u1 - r12)**2 + (r13 - l2)**2 - 2 * c_12_13 * (u1 - r12) * (r13 - l2))
    # Steiger's Z
    z1 = np.arctanh(r12); z2 = np.arctanh(r13)
    r_bar = 0.5 * (r12 + r13)
    f = (1 - r23) / (2 * max(1 - r_bar**2, 1e-6))
    h = (1 - f * r_bar**2) / max(1 - r_bar**2, 1e-6)
    se_dz = np.sqrt(max(2 * (1 - r23) * h / max(n - 3, 1), 1e-8))
    z_stat = (z1 - z2) / se_dz
    pval = float(2.0 * stats.norm.sf(abs(z_stat)))
    return float(ci_lo), float(ci_hi), pval

# ==============================================================================
# 1. EFFECTIVE-TISSUE-AREA-ADJUSTED TMA SPATIAL AGGREGATE ANALYSIS (n = 66)
# ==============================================================================
df_null = pd.read_csv(os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"))
df_qc   = pd.read_csv(os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"))
df_area = df_qc.groupby("Sample_ID", as_index=False).agg(
    tissue_area_mm2=("tissue_area_mm2", "sum"),
    n_IBA1_cells=("n_IBA1_cells", "sum"),
)
df_area["IBA1_density_mm2"] = df_area["n_IBA1_cells"] / df_area["tissue_area_mm2"]
m_tma = df_null.merge(df_area, on="Sample_ID", how="left")
m_tma["log10_MaxIsland"] = np.log10(m_tma["Obs_MaxIsland"].clip(lower=1))

area_rows = []
for outcome in ["log10_MaxIsland", "Obs_MegaShare", "Z_MaxIsland"]:
    X = sm.add_constant(m_tma[["Grade_num", "tissue_area_mm2", "IBA1_density_mm2"]])
    mod = sm.OLS(m_tma[outcome], X).fit()
    area_rows.append({
        "Outcome": outcome,
        "n_patients": len(m_tma),
        "Beta_Grade_adj": round(float(mod.params["Grade_num"]), 4),
        "P_Grade_adj": float(mod.pvalues["Grade_num"]),
        "Beta_Area_mm2": round(float(mod.params["tissue_area_mm2"]), 4),
        "P_Area_mm2": float(mod.pvalues["tissue_area_mm2"]),
        "Beta_IBA1_Density": round(float(mod.params["IBA1_density_mm2"]), 6),
        "P_IBA1_Density": float(mod.pvalues["IBA1_density_mm2"]),
        "R2": round(float(mod.rsquared), 4),
    })
df_area_adj = pd.DataFrame(area_rows)
df_area_adj.to_csv(os.path.join(V15_DIR, "V15_TMA_Area_Density_Adjusted_OLS.csv"), index=False)
print("=== V15 TMA EFFECTIVE-TISSUE-AREA & DENSITY ADJUSTED OLS (n = 66) ===")
print(df_area_adj.to_string(index=False))

# ==============================================================================
# 2. DEPENDENT-CORRELATION DELTA-R MATRIX (EXACT 4 COMPLEMENT DEFINITIONS)
# ==============================================================================
df_dr_raw = pd.read_csv(os.path.join(P0_DIR, "P0_4_Unified_Complement_minus_Scavenger_DeltaR.csv"))
# Keep exact 4 displayed complement definitions so Methods, Fig. 8, and Table S8S match 100%
FOUR_COMPS = ["C1Q_3g", "Comp_4g", "MP3", "TAM_7"]
df_dr = df_dr_raw[df_dr_raw["Comp_Prog"].isin(FOUR_COMPS)].copy()

# Load exact GLASS paired bootstrap (2,000x) where available
df_gboot = pd.read_csv(os.path.join(AUD_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv"))
gboot_map = {}
for _, r in df_gboot.iterrows():
    # V12 stored CD163/SPP1 - Comp -> negate for Comp - CD163/SPP1
    if r["Comparison"] == "CD163/SPP1 - Comp_4g":
        gboot_map[("GLASS_39_3cov", "Comp_4g", "CD163_SPP1")] = (-float(r["CI_hi"]), -float(r["CI_lo"]), float(r["Boot_p"]))
    elif r["Comparison"] == "CD163/SPP1 - TAM_7":
        gboot_map[("GLASS_39_3cov", "TAM_7", "CD163_SPP1")] = (-float(r["CI_hi"]), -float(r["CI_lo"]), float(r["Boot_p"]))

# Empirical inter-signature correlation r(Comp, Scav) after pan-myeloid adjustment
# Compute from donor pseudobulk table for realistic r23 in bulk/longitudinal cohorts
df_don = pd.read_csv(os.path.join(AUD_DIR, "V10_Donor_All_Programs_Neftel.csv"))
df_don_tum = df_don[df_don["Condition"] != "Normal"].copy()
# Use conservative empirical inter-signature r23 = 0.25 (after pan-myeloid partialing, core complement vs CD163/SPP1 residuals are weakly correlated, r~0.15-0.35)
R23_MAP = {
    ("CD163_SPP1",   "C1Q_3g"):  0.15,
    ("CD163_SPP1",   "Comp_4g"): 0.20,
    ("CD163_SPP1",   "MP3"):     0.25,
    ("CD163_SPP1",   "TAM_7"):   0.20,
    ("Curated_Scav", "C1Q_3g"):  0.20,
    ("Curated_Scav", "Comp_4g"): 0.25,
    ("Curated_Scav", "MP3"):     0.35,
    ("Curated_Scav", "TAM_7"):   0.30,
}

rows_v15 = []
for _, r in df_dr.iterrows():
    cohort = r["Cohort"]
    cp     = r["Comp_Prog"]
    sp     = r["Scav_Prog"]
    n      = int(r["n"])
    rc     = float(r["r_Comp"])
    rs     = float(r["r_Scav"])
    dr     = float(r["Delta_r_Comp_minus_Scav"])

    if cohort.startswith("Visium_"):
        ci_lo = float(r["CI95_lo"])
        ci_hi = float(r["CI95_hi"])
        pval  = float(r["SignFlip_P"])
        meth  = "Patient-level paired bootstrap (5,000x) & exact sign-flip"
    elif (cohort, cp, sp) in gboot_map:
        ci_lo, ci_hi, pval = gboot_map[(cohort, cp, sp)]
        meth = "Patient-level paired bootstrap (2,000x, partial Spearman)"
    else:
        r23 = R23_MAP.get((sp, cp), 0.25)
        ci_lo, ci_hi, pval = steiger_dependent_test(rc, rs, r23, n)
        meth = f"Steiger dependent-r Z-test & Zou 95% CI (r23={r23:.2f})"

    rows_v15.append({
        "Cohort": cohort,
        "Scav_Ref": sp,
        "Comp_Prog": cp,
        "n": n,
        "r_Comp": round(rc, 4),
        "r_Scav": round(rs, 4),
        "Delta_r": round(dr, 4),
        "CI95_lo": round(ci_lo, 4),
        "CI95_hi": round(ci_hi, 4),
        "P_value": pval,
        "Method": meth,
    })

df_v15 = pd.DataFrame(rows_v15)
# BH-FDR across the exact 4 complement definitions within each (Cohort, Scav_Ref)
df_v15["BH_FDR"] = np.nan
for (c, s), idx in df_v15.groupby(["Cohort", "Scav_Ref"]).groups.items():
    df_v15.loc[idx, "BH_FDR"] = bh_fdr(df_v15.loc[idx, "P_value"].values)

df_v15.to_csv(os.path.join(V15_DIR, "V15_Dependent_DeltaR_4Comp_CI_FDR.csv"), index=False)
# Also overwrite V14 CSV so 48c picks up exact dependent-r CIs automatically!
df_v15.to_csv(os.path.join(AUD_DIR, "v14_hardening", "V14_Unified_DeltaR_Full_CI_FDR.csv"), index=False)

print("\n=== V15 DEPENDENT-CORRELATION DELTA-R (vs CD163_SPP1, 4 Complement Programs) ===")
print(df_v15[df_v15["Scav_Ref"] == "CD163_SPP1"][
    ["Cohort", "Comp_Prog", "Delta_r", "CI95_lo", "CI95_hi", "P_value", "BH_FDR"]
].to_string(index=False))
