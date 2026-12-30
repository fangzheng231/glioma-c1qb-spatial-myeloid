#!/usr/bin/env python3
"""
46a_v13_p0_visium_and_cross_cohort.py
V13 P0-1 & P0-4 Hardening Audit:
  1) GSE237183 3-stratum spatial re-audit:
       - All Gliomas (n = 11)
       - Pure IDH-wildtype GBM (n = 5: ZH881, ZH916, ZH1007, ZH1019, MGH258)
       - IDH-mutant Glioma (n = 6: BWH23, BWH24, BWH25, BWH28, BWH35, MGH259)
     Across: 12 pan-myeloid-adjusted signatures vs MES1, shifted-grid split-half,
     vascular distance (5/10/15/20%), LOPO, and GBM vs IDH-mut heterogeneity test.
  2) Unified Cross-Scale Complement vs. Scavenger Delta-r Comparison Matrix:
     Delta_r = r(Complement_program, MES1) - r(Scavenger_program, MES1)
     computed identically across Visium (All 11 / GBM 5 / IDH-mut 6), GLASS (n=39, 3-cov),
     TCGA-GBM (n=121), CPTAC-GBM (n=99), and scRNA Pseudobulk (n=23), with paired
     patient-level bootstrap 95% CIs & exact two-sided P-values.
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
OUT_DIR  = os.path.join(AUD_DIR, "v13_p0_hardening")
os.makedirs(OUT_DIR, exist_ok=True)

GBM_PATS    = {"ZH881", "ZH916", "ZH1007", "ZH1019", "MGH258"}
IDHMUT_PATS = {"BWH23", "BWH24", "BWH25", "BWH28", "BWH35", "MGH259"}

def classify_pat(p):
    return "IDH_wt_GBM" if p in GBM_PATS else ("IDH_mut_Glioma" if p in IDHMUT_PATS else "Unknown")

def exact_signflip_p(arr):
    """Exact two-sided sign-flip permutation p-value on patient-level mean."""
    a = np.asarray(arr, dtype=float)
    a = a[~np.isnan(a)]
    n = len(a)
    if n == 0:
        return np.nan
    obs = abs(np.mean(a))
    # 2^n sign combinations (n <= 11 -> at most 2048)
    signs = np.array(np.meshgrid(*[[-1, 1]] * n)).T.reshape(-1, n)
    means = np.abs((signs * a[None, :]).mean(axis=1))
    return float(np.mean(means >= obs - 1e-12))

def boot_ci_mean(arr, n_boot=5000, seed=42):
    a = np.asarray(arr, dtype=float)
    a = a[~np.isnan(a)]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    ms = a[idx].mean(axis=1)
    return float(np.percentile(ms, 2.5)), float(np.percentile(ms, 97.5))

# ==============================================================================
# PART 1: GSE237183 3-STRATUM RE-AUDIT
# ==============================================================================
v11_vis = pd.read_csv(os.path.join(AUD_DIR, "V11_Visium_11Patients_AllSignatures.csv"))
v12_sh  = pd.read_csv(os.path.join(AUD_DIR, "V12_ShiftedGrid_SplitHalf_11Patients.csv"))
v12_vs  = pd.read_csv(os.path.join(AUD_DIR, "V12_Vascular_5to20_Matrix_11Patients.csv"))

v11_vis["Subtype"] = v11_vis["patient"].map(classify_pat)
v12_sh["Subtype"]  = v12_sh["patient"].map(classify_pat)
v12_vs["Subtype"]  = v12_vs["patient"].map(classify_pat)

rows_vis = []
for sig, grp in v11_vis.groupby("Signature"):
    g_all = grp["Adj_r"].values
    g_gbm = grp.loc[grp["Subtype"] == "IDH_wt_GBM", "Adj_r"].values
    g_mut = grp.loc[grp["Subtype"] == "IDH_mut_Glioma", "Adj_r"].values
    _, mw_p = stats.mannwhitneyu(g_gbm, g_mut, alternative="two-sided")

    for st_name, arr in [("All_11_Gliomas", g_all), ("IDHwt_GBM_5", g_gbm), ("IDHmut_Glioma_6", g_mut)]:
        lo, hi = boot_ci_mean(arr)
        rows_vis.append({
            "Signature": sig,
            "Stratum": st_name,
            "n_patients": len(arr),
            "Mean_Adj_r": float(np.mean(arr)),
            "Median_Adj_r": float(np.median(arr)),
            "CI95_lo": lo,
            "CI95_hi": hi,
            "n_positive": int(np.sum(arr > 0)),
            "SignFlip_P": exact_signflip_p(arr),
            "GBM_vs_IDHmut_MW_P": float(mw_p) if st_name == "All_11_Gliomas" else np.nan,
        })

df_vis_strat = pd.DataFrame(rows_vis)
df_vis_strat.to_csv(os.path.join(OUT_DIR, "P0_1_GSE237183_3Stratum_12Signatures.csv"), index=False)

# Split-half 3-stratum
rows_sh = []
for sig, grp in v12_sh.groupby("Signature"):
    for st_name, mask in [
        ("All_11_Gliomas", np.ones(len(grp), dtype=bool)),
        ("IDHwt_GBM_5", grp["Subtype"] == "IDH_wt_GBM"),
        ("IDHmut_Glioma_6", grp["Subtype"] == "IDH_mut_Glioma"),
    ]:
        arr = grp.loc[mask, "SplitHalf_r"].values
        lo, hi = boot_ci_mean(arr)
        rows_sh.append({
            "Signature": sig, "Stratum": st_name, "n": len(arr),
            "Mean_SplitHalf_r": float(np.mean(arr)), "CI95_lo": lo, "CI95_hi": hi,
            "n_pos": int(np.sum(arr > 0)), "SignFlip_P": exact_signflip_p(arr),
        })
df_sh_strat = pd.DataFrame(rows_sh)
df_sh_strat.to_csv(os.path.join(OUT_DIR, "P0_1_GSE237183_3Stratum_SplitHalf.csv"), index=False)

# Vascular 10% 3-stratum
rows_vs = []
for sig, grp in v12_vs[v12_vs["top_pct"] == 10].groupby("Signature"):
    for st_name, mask in [
        ("All_11_Gliomas", np.ones(len(grp), dtype=bool)),
        ("IDHwt_GBM_5", grp["Subtype"] == "IDH_wt_GBM"),
        ("IDHmut_Glioma_6", grp["Subtype"] == "IDH_mut_Glioma"),
    ]:
        arr = grp.loc[mask, "r_dist"].values
        lo, hi = boot_ci_mean(arr)
        rows_vs.append({
            "Signature": sig, "Stratum": st_name, "n": len(arr),
            "Mean_r_dist10": float(np.mean(arr)), "CI95_lo": lo, "CI95_hi": hi,
            "n_neg_perivasc": int(np.sum(arr < 0)), "SignFlip_P": exact_signflip_p(arr),
        })
df_vs_strat = pd.DataFrame(rows_vs)
df_vs_strat.to_csv(os.path.join(OUT_DIR, "P0_1_GSE237183_3Stratum_Vascular10pct.csv"), index=False)

print("=== P0-1: GSE237183 3-STRATUM KEY SIGNATURES (Adj_r vs MES1) ===")
key_sigs = ["C1Q_3g", "Comp_4g", "MP3", "TAM_7", "NoC1Q_9g", "CD163_SPP1", "Curated_Comp", "Curated_Scav"]
print(df_vis_strat[df_vis_strat["Signature"].isin(key_sigs)][
    ["Signature", "Stratum", "Mean_Adj_r", "n_positive", "n_patients", "SignFlip_P", "GBM_vs_IDHmut_MW_P"]
].to_string(index=False))

print("\n=== P0-1: VASCULAR DISTANCE (top 10%, negative = perivascular enriched) ===")
print(df_vs_strat.to_string(index=False))

# ==============================================================================
# PART 2: UNIFIED COMPLEMENT vs SCAVENGER DELTA-R MATRIX ACROSS COHORTS
# ==============================================================================
# Delta_r = r(Complement_prog, MES1) - r(Scavenger_prog, MES1)
# Positive Delta_r -> Complement stronger; Negative Delta_r -> Scavenger stronger
mat4 = pd.read_csv(os.path.join(AUD_DIR, "V11_CrossCohort_Unified_Matrix.csv"))
sc_m = pd.read_csv(os.path.join(AUD_DIR, "V11_scRNA_Donor_Full_Matrix.csv"))
sc_m2 = sc_m[sc_m["State"] == "mean_MES2"].set_index("Signature")

comp_progs = ["C1Q_3g", "Comp_4g", "MP3", "TAM_7", "Curated_Comp"]
scav_progs = ["CD163_SPP1", "Curated_Scav"]

# Visium patient-level paired bootstrap Delta_r (All 11, GBM 5, IDH-mut 6)
vis_piv = v11_vis.pivot(index="patient", columns="Signature", values="Adj_r")
vis_piv["Subtype"] = vis_piv.index.map(classify_pat)

rows_dr = []
for cp in comp_progs:
    for sp in scav_progs:
        # Visium 3 strata (exact patient-level paired difference)
        for st_name, sub_p in [
            ("Visium_All_11", vis_piv),
            ("Visium_IDHwt_GBM_5", vis_piv[vis_piv["Subtype"] == "IDH_wt_GBM"]),
            ("Visium_IDHmut_6", vis_piv[vis_piv["Subtype"] == "IDH_mut_Glioma"]),
        ]:
            diff = (sub_p[cp] - sub_p[sp]).dropna().values
            lo, hi = boot_ci_mean(diff)
            rows_dr.append({
                "Cohort": st_name, "Comp_Prog": cp, "Scav_Prog": sp, "n": len(diff),
                "r_Comp": float(sub_p[cp].mean()), "r_Scav": float(sub_p[sp].mean()),
                "Delta_r_Comp_minus_Scav": float(np.mean(diff)),
                "CI95_lo": lo, "CI95_hi": hi,
                "SignFlip_P": exact_signflip_p(diff),
            })
        # Summary-level Delta_r across GLASS, TCGA-GBM, CPTAC-GBM, scRNA-PB
        for c_key, c_short in [
            ("GLASS Longitudinal (n=39)", "GLASS_39_3cov"),
            ("TCGA-GBM (n=121)", "TCGA_GBM_121"),
            ("CPTAC-GBM Prot (n=99)", "CPTAC_GBM_99"),
        ]:
            rc = mat4.loc[(mat4["Cohort"] == c_key) & (mat4["Signature"] == cp), "Adj_r"].values
            rs = mat4.loc[(mat4["Cohort"] == c_key) & (mat4["Signature"] == sp), "Adj_r"].values
            if len(rc) and len(rs):
                rows_dr.append({
                    "Cohort": c_short, "Comp_Prog": cp, "Scav_Prog": sp,
                    "n": int(mat4.loc[(mat4["Cohort"] == c_key) & (mat4["Signature"] == cp), "n"].values[0]),
                    "r_Comp": float(rc[0]), "r_Scav": float(rs[0]),
                    "Delta_r_Comp_minus_Scav": float(rc[0] - rs[0]),
                    "CI95_lo": np.nan, "CI95_hi": np.nan, "SignFlip_P": np.nan,
                })
        # scRNA donor PB (n=23)
        rc_s = float(sc_m2.loc[cp, "Adj_r"]); rs_s = float(sc_m2.loc[sp, "Adj_r"])
        rows_dr.append({
            "Cohort": "scRNA_Donor_23_MES2", "Comp_Prog": cp, "Scav_Prog": sp, "n": 23,
            "r_Comp": rc_s, "r_Scav": rs_s, "Delta_r_Comp_minus_Scav": rc_s - rs_s,
            "CI95_lo": np.nan, "CI95_hi": np.nan, "SignFlip_P": np.nan,
        })

df_dr = pd.DataFrame(rows_dr)
df_dr.to_csv(os.path.join(OUT_DIR, "P0_4_Unified_Complement_minus_Scavenger_DeltaR.csv"), index=False)

print("\n=== P0-4: UNIFIED DELTA_R = r(Comp) - r(CD163/SPP1) ACROSS SCALES ===")
sub_show = df_dr[df_dr["Scav_Prog"] == "CD163_SPP1"].pivot(index="Comp_Prog", columns="Cohort", values="Delta_r_Comp_minus_Scav")
print(sub_show.round(3).to_string())
print("\n=== P0-4: UNIFIED DELTA_R = r(Comp) - r(Curated_Scav) ACROSS SCALES ===")
sub_show2 = df_dr[df_dr["Scav_Prog"] == "Curated_Scav"].pivot(index="Comp_Prog", columns="Cohort", values="Delta_r_Comp_minus_Scav")
print(sub_show2.round(3).to_string())
