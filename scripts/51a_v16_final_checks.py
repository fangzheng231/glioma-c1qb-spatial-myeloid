#!/usr/bin/env python3
"""
51a_v16_final_checks.py
Final submission-ready V16 verification:
  1) Exact signature provenance for GLASS unadjusted r = 0.727 (MES1) and r = 0.841 (HAVCR2).
  2) Complete HC3 heteroskedasticity-robust OLS 95% CIs, Adjusted R2, and categorical WHO IV vs I
     sensitivity for Table_S8T_Area_Adjusted_OLS (n = 66).
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
import statsmodels.api as sm

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
P0_DIR   = os.path.join(AUD_DIR, "v13_p0_hardening")
V15_DIR  = os.path.join(AUD_DIR, "v15_audit")

# 1. GLASS exact provenance
g = pd.read_csv(os.path.join(AUD_DIR, "V10_GLASS_39Pairs_Full_Deltas.csv"))
print("=== GLASS UNADJUSTED CORRELATIONS (n = 39) ===")
for c in ["d_C1QB", "d_C1Q_3g", "d_Comp_4g", "d_NoC1Q_9g", "d_TAM_12g"]:
    pm, pmp = pearsonr(g[c], g["d_MES1"])
    sm_, smp = spearmanr(g[c], g["d_MES1"])
    ph, php = pearsonr(g[c], g["d_HAVCR2"])
    sh, shp = spearmanr(g[c], g["d_HAVCR2"])
    print(f"{c:12s} | MES1: P={pm:.4f} (p={pmp:.2e}), S={sm_:.4f} (p={smp:.2e}) | HAVCR2: P={ph:.4f} (p={php:.2e}), S={sh:.4f} (p={shp:.2e})")

# 2. Complete Area-Adjusted OLS with HC3 robust SEs, 95% CIs, Adj R2, and Categorical WHO IV vs I
df_null = pd.read_csv(os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"))
df_qc   = pd.read_csv(os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"))
df_area = df_qc.groupby("Sample_ID", as_index=False).agg(
    tissue_area_mm2=("tissue_area_mm2", "sum"),
    n_IBA1_cells=("n_IBA1_cells", "sum"),
)
df_area["IBA1_density_mm2"] = df_area["n_IBA1_cells"] / df_area["tissue_area_mm2"]
m = df_null.merge(df_area, on="Sample_ID", how="left")
m["log10_MaxIsland"] = np.log10(m["Obs_MaxIsland"].clip(lower=1))
m["is_G2"] = (m["WHO_grade"] == "II").astype(float)
m["is_G3"] = (m["WHO_grade"] == "III").astype(float)
m["is_G4"] = (m["WHO_grade"] == "IV").astype(float)

rows = []
for outcome in ["log10_MaxIsland", "Obs_MegaShare", "Z_MaxIsland"]:
    X = sm.add_constant(m[["Grade_num", "tissue_area_mm2", "IBA1_density_mm2"]])
    mod = sm.OLS(m[outcome], X).fit(cov_type="HC3")
    ci = mod.conf_int()
    # Categorical WHO II, III, IV vs I sensitivity
    Xc = sm.add_constant(m[["is_G2", "is_G3", "is_G4", "tissue_area_mm2", "IBA1_density_mm2"]])
    modc = sm.OLS(m[outcome], Xc).fit(cov_type="HC3")
    rows.append({
        "Outcome": outcome,
        "n_patients": len(m),
        "Beta_Grade_Ordinal_1to4": round(float(mod.params["Grade_num"]), 4),
        "CI95_Grade_HC3": f"[{ci.loc['Grade_num',0]:.4f}, {ci.loc['Grade_num',1]:.4f}]",
        "P_Grade_HC3": float(mod.pvalues["Grade_num"]),
        "Beta_Area_mm2": round(float(mod.params["tissue_area_mm2"]), 4),
        "CI95_Area_HC3": f"[{ci.loc['tissue_area_mm2',0]:.4f}, {ci.loc['tissue_area_mm2',1]:.4f}]",
        "P_Area_HC3": float(mod.pvalues["tissue_area_mm2"]),
        "Beta_IBA1_Density": round(float(mod.params["IBA1_density_mm2"]), 6),
        "P_Density_HC3": float(mod.pvalues["IBA1_density_mm2"]),
        "Adj_R2": round(float(mod.rsquared_adj), 4),
        "Cat_WHO_IV_vs_I_Beta": round(float(modc.params["is_G4"]), 4),
        "Cat_WHO_IV_vs_I_P_HC3": float(modc.pvalues["is_G4"]),
    })

df_out = pd.DataFrame(rows)
df_out.to_csv(os.path.join(V15_DIR, "V15_TMA_Area_Density_Adjusted_OLS.csv"), index=False)
print("\n=== V16 HC3 ROBUST AREA-ADJUSTED OLS + CATEGORICAL WHO IV vs I ===")
print(df_out[["Outcome", "Beta_Grade_Ordinal_1to4", "CI95_Grade_HC3", "P_Grade_HC3", "P_Area_HC3", "Adj_R2", "Cat_WHO_IV_vs_I_Beta", "Cat_WHO_IV_vs_I_P_HC3"]].to_string(index=False))
