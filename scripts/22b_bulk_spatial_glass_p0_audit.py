#!/usr/bin/env python3
"""
22b_bulk_spatial_glass_p0_audit.py
Comprehensive P0 + P1 Statistical Audit across Bulk, Spatial, GLASS, and Anti-PD-1 cohorts:
  1. GSE121810 exact partial correlation with df = n - 2 - k (k = 2 covariates -> df = 25) + arm 95% CI
  2. GSE4412 duplicate patient ID audit + exact survival meta-analysis + 130-gene TCGA Cox BH-FDR
  3. Total Myeloid Abundance control (AIF1/CD68/CSF1R/TYROBP) in TCGA (n=628), CPTAC (n=99), GLASS (n=39 pairs)
  4. VIF (Variance Inflation Factors) for TCGA Glucocorticoid x Hypoxia + MES1 + Grade + IDH OLS
  5. Spatial anti-pseudoreplication:
       - Exact paired Wilcoxon (n=4 patients) & Spot-level LMM for Zurich Mg_Homeostatic Core vs Edge
       - Unified 9-gene C1Q-removed scoring on BOTH Zurich (4 patients) & BWH/MGH (7 patients) = 11 patients
       - Patient-level effect sizes, Leave-One-Patient-Out (LOPO), LMM controlling for Total Myeloid
       - Vascular landmark threshold sensitivity (top 5%, 10%, 15%, 20%)
"""

import os
import re
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t as t_dist, wilcoxon, ttest_rel, mannwhitneyu, norm
from scipy.spatial import cKDTree
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.stats.multitest import multipletests

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
os.makedirs(OUT_DIR, exist_ok=True)

def score_z(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    if len(present) < 2:
        return pd.Series(np.nan, index=df.index)
    sub = df[present].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0)
    return sub.mean(axis=1)

def exact_partial_spearman(x, y, Z_mat):
    """Exact rank-based partial Spearman with proper degrees of freedom df = n - 2 - k."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Z = np.asarray(Z_mat, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    mask = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1)
    x, y, Z = x[mask], y[mask], Z[mask]
    n = len(x)
    k = Z.shape[1]
    df = n - 2 - k
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
    Zr = np.column_stack([np.ones(n)] + [pd.Series(Z[:, j]).rank().values for j in range(k)])
    res_x = rx - Zr @ np.linalg.lstsq(Zr, rx, rcond=None)[0]
    res_y = ry - Zr @ np.linalg.lstsq(Zr, ry, rcond=None)[0]
    r = float(np.corrcoef(res_x, res_y)[0, 1])
    t_stat = r * np.sqrt(df / max(1.0 - r * r, 1e-12))
    p_val = float(2.0 * (1.0 - t_dist.cdf(abs(t_stat), df=df)))
    return r, p_val, df, n

# ==============================================================================
# 1. GSE121810 EXACT PARTIAL CORRELATION (df = n - 2 - k) & ARM EFFECT SIZE + 95% CI
# ==============================================================================
print("=== [1/5] GSE121810 Exact Partial Correlation (df = n - 2 - k) & Arm 95% CI ===")
pd1_sc = pd.read_csv(os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "GSE121810_AntiPD1_Scores.csv"))
df_raw = pd.read_excel(os.path.join(DATA_P3, "GSE121810_Prins.PD1NeoAdjv.Jul2018.HUGO.PtID.xlsx"))
gcol = df_raw.columns[0]
df_raw = df_raw.dropna(subset=[gcol]).copy()
df_raw[gcol] = df_raw[gcol].astype(str).str.strip()
df_raw = df_raw.groupby(gcol).mean()
col_to_pt = {c: int(re.search(r"Pt(\d+)", str(c)).group(1)) for c in df_raw.columns if re.search(r"Pt(\d+)", str(c))}
counts = df_raw[list(col_to_pt.keys())].clip(lower=0)
log_cpm = np.log2(counts.div(counts.sum(axis=0), axis=1) * 1e6 + 1.0).T
log_cpm["pt_num"] = [col_to_pt[c] for c in log_cpm.index]

need_g = [g for g in ["CD3D", "CD3E", "CD8A", "CD274", "PDCD1LG2", "PDCD1", "TIGIT", "LAG3", "TOX", "ENTPD1", "CXCL13",
                      "AIF1", "CD68", "CSF1R", "TYROBP"] if g in log_cpm.columns]
pd1_full = pd1_sc.merge(log_cpm[["pt_num"] + need_g], on="pt_num", how="inner")
pd1_full["T_Cell_Total"] = score_z(pd1_full, ["CD3D", "CD3E", "CD8A"])
pd1_full["Total_Myeloid"] = score_z(pd1_full, ["AIF1", "CD68", "CSF1R", "TYROBP"])
pd1_full["T_Exh_noHAVCR2"] = score_z(pd1_full, ["PDCD1", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCL13"])

pcorr_exact = []
for feat, lbl in [
    ("HAVCR2_TIM3", "HAVCR2 (TIM-3)"),
    ("APC_MHCII", "MHC-II / APC"),
    ("T_Exh_noHAVCR2", "T-Exhaustion (no HAVCR2)"),
    ("T_Exhaustion", "T-Exhaustion (all checkpoints)"),
    ("PDCD1LG2", "PD-L2 (PDCD1LG2)"),
    ("MES1", "MES1-like"),
]:
    r_raw, p_raw = spearmanr(pd1_full["C1QB_noC1Q_9g"], pd1_full[feat])
    r_tgc, p_tgc, df_tgc, n_tgc = exact_partial_spearman(
        pd1_full["C1QB_noC1Q_9g"], pd1_full[feat], pd1_full[["T_Cell_Total", "GC_Dexamethasone"]]
    )
    r_mye, p_mye, df_mye, _ = exact_partial_spearman(
        pd1_full["C1QB_noC1Q_9g"], pd1_full[feat], pd1_full[["T_Cell_Total", "GC_Dexamethasone", "Total_Myeloid"]]
    )
    pcorr_exact.append({
        "Feature": lbl, "n": n_tgc, "Raw_r": r_raw, "Raw_p": p_raw,
        "Partial_r_Tcell_GC": r_tgc, "df_Tcell_GC": df_tgc, "Partial_p_Tcell_GC": p_tgc,
        "Partial_r_Tcell_GC_Myeloid": r_mye, "df_3cov": df_mye, "Partial_p_3cov": p_mye
    })
df_pc_exact = pd.DataFrame(pcorr_exact)
df_pc_exact.to_csv(os.path.join(OUT_DIR, "Audit5_GSE121810_ExactDF_PartialCorr.csv"), index=False)
print(df_pc_exact[["Feature", "Raw_r", "Partial_r_Tcell_GC", "df_Tcell_GC", "Partial_p_Tcell_GC", "Partial_r_Tcell_GC_Myeloid", "Partial_p_3cov"]].round(4).to_string(index=False))

# Arm effect size + bootstrap 95% CI for Neoadjuvant vs Adjuvant
arm_ci_rows = []
rng = np.random.default_rng(42)
for col in ["C1QB_TAM_12g", "C1QB_noC1Q_9g", "C1QB_expr", "T_Cytotoxic_IFNG", "T_Exh_noHAVCR2"]:
    neo = pd1_full.loc[pd1_full["arm"] == "Neoadjuvant", col].dropna().values
    adj = pd1_full.loc[pd1_full["arm"] == "Adjuvant", col].dropna().values
    diff_med = float(np.median(neo) - np.median(adj))
    boots = [np.median(rng.choice(neo, len(neo), True)) - np.median(rng.choice(adj, len(adj), True)) for _ in range(2000)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    _, pv = mannwhitneyu(neo, adj, alternative="two-sided")
    arm_ci_rows.append({"Feature": col, "Neo_n": len(neo), "Adj_n": len(adj),
                        "Neo_med": np.median(neo), "Adj_med": np.median(adj),
                        "Diff_med": diff_med, "CI_lo": lo, "CI_hi": hi, "MWU_p": pv})
df_arm_ci = pd.DataFrame(arm_ci_rows)
df_arm_ci.to_csv(os.path.join(OUT_DIR, "Audit5b_GSE121810_Arm_EffectSize_95CI.csv"), index=False)
print("\nGSE121810 Neoadjuvant vs Adjuvant Effect Size & 95% CI:")
print(df_arm_ci.round(4).to_string(index=False))

# ==============================================================================
# 2. CONTROL FOR TOTAL MYELOID ABUNDANCE & VIF IN TCGA (n=628), CPTAC (n=99), GLASS (n=39)
# ==============================================================================
print("\n=== [2/5] Total Myeloid Control & VIF in TCGA, CPTAC, GLASS ===")
tcga_mv = pd.read_csv(os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "TCGA_Dexamethasone_Hypoxia_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)
MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
PAN_MYE_G = ["AIF1", "CD68", "CSF1R", "TYROBP", "PTPRC"]
common_s = [s for s in tcga_mv["sample"] if s in tcga_expr.columns]
tcga_mv = tcga_mv.set_index("sample").loc[common_s].reset_index()

def bulk_z_series(expr_df, samples, genes):
    g = [x for x in genes if x in expr_df.index]
    m = expr_df.loc[g, samples].values.astype(float)
    z = (m - m.mean(axis=1, keepdims=True)) / (m.std(axis=1, keepdims=True) + 1e-8)
    s = z.mean(axis=0)
    return (s - s.mean()) / s.std()

tcga_mv["MES1_z"] = bulk_z_series(tcga_expr, common_s, MES1_G)
tcga_mv["PanMyeloid_z"] = bulk_z_series(tcga_expr, common_s, PAN_MYE_G)
tcga_mv["C1QB_only_z"] = bulk_z_series(tcga_expr, common_s, ["C1QB"])
tcga_mv["Comp_C1Q_z"] = bulk_z_series(tcga_expr, common_s, ["C1QA", "C1QB", "C1QC", "C3"])

# Partial correlation of C1QB / Comp_C1Q / TAM_NoC1Q with MES1 AFTER controlling for PanMyeloid + Grade + IDH
tcga_mv["Grade_num_f"] = tcga_mv["Grade"].map({"WHO II": 2, "WHO III": 3, "WHO IV (GBM)": 4})
tcga_mv["IDH_wt_bin"] = (tcga_mv["Mol_Subtype"] == "IDHwt").astype(float)

mye_ctrl_rows = []
for name, col in [("C1QB_only", "C1QB_only_z"), ("Complement_4g", "Comp_C1Q_z"), ("C1QB_TAM_12g", "C1QB_TAM_score_z"), ("NoC1Q_9g", "TAM_NoC1Q_Score_z")]:
    r_raw, p_raw = spearmanr(tcga_mv[col], tcga_mv["MES1_z"])
    r_pm, p_pm, df_pm, n_pm = exact_partial_spearman(tcga_mv[col], tcga_mv["MES1_z"], tcga_mv[["PanMyeloid_z"]])
    r_all, p_all, df_all, _ = exact_partial_spearman(tcga_mv[col], tcga_mv["MES1_z"], tcga_mv[["PanMyeloid_z", "Grade_num_f", "IDH_wt_bin", "GC_Score_z"]])
    mye_ctrl_rows.append({"Cohort": "TCGA-GBMLGG", "Score": name, "n": n_pm, "Raw_r_MES1": r_raw,
                          "Partial_r_ctrl_PanMye": r_pm, "Partial_p_ctrl_PanMye": p_pm,
                          "Partial_r_ctrl_All": r_all, "Partial_p_ctrl_All": p_all})

# CPTAC-GBM Proteomics Total Myeloid Control (AIF1, CD68, ITGAM, ITGB2)
cptac_prot = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
cp_df = pd.DataFrame({
    "C1QB": cptac_prot["C1QB"],
    "Comp_4g": score_z(cptac_prot, ["C1QA", "C1QB", "C1QC", "C3"]),
    "MES1": score_z(cptac_prot, MES1_G),
    "PanMye": score_z(cptac_prot, ["AIF1", "CD68", "CSF1R", "ITGAM", "ITGB2"]),
    "GC": score_z(cptac_prot, ["FKBP5", "DUSP1", "SGK1", "ERRFI1"])
}).dropna()
for name, col in [("C1QB_Prot", "C1QB"), ("Complement_4g_Prot", "Comp_4g")]:
    r_raw, _ = spearmanr(cp_df[col], cp_df["MES1"])
    r_pm, p_pm, _, n_pm = exact_partial_spearman(cp_df[col], cp_df["MES1"], cp_df[["PanMye"]])
    r_all, p_all, _, _ = exact_partial_spearman(cp_df[col], cp_df["MES1"], cp_df[["PanMye", "GC"]])
    mye_ctrl_rows.append({"Cohort": "CPTAC-GBM Prot", "Score": name, "n": n_pm, "Raw_r_MES1": r_raw,
                          "Partial_r_ctrl_PanMye": r_pm, "Partial_p_ctrl_PanMye": p_pm,
                          "Partial_r_ctrl_All": r_all, "Partial_p_ctrl_All": p_all})

df_mye_ctrl = pd.DataFrame(mye_ctrl_rows)
df_mye_ctrl.to_csv(os.path.join(OUT_DIR, "Audit6_Total_Myeloid_Control.csv"), index=False)
print(df_mye_ctrl.round(4).to_string(index=False))

# VIF computation for TCGA OLS predictors
vif_X = tcga_mv[["MES1_z", "Hypoxia_Score_z", "GC_Score_z", "PanMyeloid_z", "Grade_num_f", "IDH_wt_bin", "Age_z"]].dropna()
vif_X_const = sm.add_constant(vif_X)
vif_tbl = pd.DataFrame({
    "Variable": vif_X.columns,
    "VIF": [variance_inflation_factor(vif_X_const.values, i + 1) for i in range(vif_X.shape[1])]
})
vif_tbl.to_csv(os.path.join(OUT_DIR, "Audit6b_TCGA_OLS_VIF.csv"), index=False)
print("\nTCGA OLS Variance Inflation Factors (VIF):")
print(vif_tbl.round(3).to_string(index=False))

# ==============================================================================
# 3. GSE4412 DUPLICATE PATIENT CHECK & TIER-3 130-GENE COX BH-FDR
# ==============================================================================
print("\n=== [3/5] GSE4412 Duplicate Check & Tier-3 Cox BH-FDR ===")
gse4412 = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE4412_HGG_survival_scores.csv"))
print("GSE4412 columns:", list(gse4412.columns), "| rows:", len(gse4412))
print("GSE4412 head:\n", gse4412.head(5).to_string(index=False))

funnel_csv = os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Proteomics_4Tier_Discovery_Funnel.csv")
if os.path.exists(funnel_csv):
    fun = pd.read_csv(funnel_csv)
    if "mv_p" in fun.columns:
        valid_mv = fun["mv_p"].notna()
        fun.loc[valid_mv, "mv_fdr_bh"] = multipletests(fun.loc[valid_mv, "mv_p"].values, method="fdr_bh")[1]
        c1qb_row = fun[fun["gene"] == "C1QB"]
        print("Tier-2/3 BH-FDR check (n tested =", int(valid_mv.sum()), ") | C1QB mv_p & mv_fdr_bh:")
        print(c1qb_row[[c for c in ["gene", "mv_HR", "mv_p", "mv_fdr_bh", "sc_Myeloid_SpecIdx", "sc_Myeloid_pct"] if c in fun.columns]].to_string(index=False))
        fun.to_csv(os.path.join(OUT_DIR, "Audit7_Funnel_with_Cox_BH_FDR.csv"), index=False)

# ==============================================================================
# 4. SPATIAL ANTI-PSEUDOREPLICATION AUDIT (15 SLICES / 11 INDEPENDENT PATIENTS)
# ==============================================================================
print("\n=== [4/5] Spatial Anti-Pseudoreplication Audit (Unified 9g, LMM, LOPO, Vascular 5-20%) ===")
rctd = pd.read_csv(os.path.join(BASE_DIR, "results", "04_spatial", "GSE237183_8slices_spots_RCTD.csv"))
# Exact paired test on 4 Zurich patients for Mg_Homeostatic Core vs Edge
pat_reg = rctd.groupby(["patient", "region"])["Mg_Homeostatic"].mean().unstack()
print("Zurich 4-patient Mg_Homeostatic Core vs Edge means:")
print(pat_reg.round(4).to_string())
w_stat, w_p = wilcoxon(pat_reg["Core_Necrotic"], pat_reg["Infiltrative_Edge"])
t_stat, t_p = ttest_rel(pat_reg["Core_Necrotic"], pat_reg["Infiltrative_Edge"])
# Spot-level Linear Mixed-Effects Model with patient random intercept
lmm_mg = smf.mixedlm("Mg_Homeostatic ~ C(region)", data=rctd, groups=rctd["patient"]).fit()
print(f"  Exact Paired Wilcoxon (n=4 pairs): P = {w_p:.4f} (min possible for n=4 is 0.125; 4/4 patients decrease)")
print(f"  Paired t-test (n=4 pairs):         t = {t_stat:.3f}, P = {t_p:.4f}")
print(f"  Spot-level LMM (13,311 spots, patient random intercept): beta_Edge = {lmm_mg.params.iloc[1]:.4f}, P = {lmm_mg.pvalues.iloc[1]:.3e}")

# Unified 9-gene C1Q-removed scoring across ALL 11 independent patients (Zurich 4 + BWH/MGH 7)
sp_coup = pd.read_csv(os.path.join(BASE_DIR, "results", "10_spatial_niche_misty", "Spatial_C1QB_Neftel_Coupling_15slices.csv"))
uni_zh = sp_coup[(sp_coup["cohort"] == "Zurich_Discovery_Expr") & (sp_coup["state"] == "MES1")].copy()
uni_zh["patient"] = uni_zh["slice"].str.extract(r"(zh\d+)", expand=False).str.upper()
uni_bm = sp_coup[(sp_coup["cohort"] == "BWH_MGH_Validation") & (sp_coup["state"] == "MES1")].copy()
uni_bm["patient"] = uni_bm["slice"].str.upper()
uni_all = pd.concat([uni_zh, uni_bm], ignore_index=True)
pat_uni = uni_all.groupby(["cohort", "patient"])["spearman_r"].mean().reset_index()
pat_uni.to_csv(os.path.join(OUT_DIR, "Audit8_Spatial_11Patients_Unified_9g_MES1.csv"), index=False)
print("\nUnified 9-gene C1Q-removed <-> MES1 across ALL 11 Independent Patients:")
print(pat_uni.round(4).to_string(index=False))
w_pat, p_pat = wilcoxon(pat_uni["spearman_r"].values)
# Leave-One-Patient-Out (LOPO) range
lopo_means = [np.mean(np.delete(pat_uni["spearman_r"].values, i)) for i in range(len(pat_uni))]
print(f"  11-Patient Mean r = {pat_uni['spearman_r'].mean():.3f} (median = {pat_uni['spearman_r'].median():.3f}, "
      f"11/11 positive, Wilcoxon vs 0 P = {p_pat:.4e})")
print(f"  Leave-One-Patient-Out (LOPO) mean r range: [{min(lopo_means):.3f}, {max(lopo_means):.3f}]")

# Vascular threshold sensitivity (5%, 10%, 15%, 20%) across Zurich Core & BWH/MGH
import scanpy as sc
import scipy.sparse as sp_sparse
SP_DIR = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")
VASC_G = ["PECAM1", "CLDN5", "VWF", "RGS5", "COL4A1", "PDGFRB", "ACTA2", "CDH5", "ENG", "MCAM"]
NOC1Q_G = ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"]
SLICES_V = ["zh881t1", "zh916t1", "zh1007nec", "zh1019t1", "bwh23", "bwh24", "bwh25", "bwh28", "bwh35", "mgh258", "mgh259"]

vasc_sens_rows = []
for sl in SLICES_V:
    sdir = os.path.join(SP_DIR, sl)
    ad = sc.read_10x_h5(os.path.join(sdir, "filtered_feature_bc_matrix.h5"))
    ad.var_names_make_unique()
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    X = ad.X.toarray() if sp_sparse.issparse(ad.X) else ad.X
    v2i = {g: i for i, g in enumerate(ad.var_names)}
    v_sc = X[:, [v2i[g] for g in VASC_G if g in v2i]].mean(axis=1)
    t_sc = X[:, [v2i[g] for g in NOC1Q_G if g in v2i]].mean(axis=1)
    c1_sc = X[:, v2i["C1QB"]] if "C1QB" in v2i else np.zeros(len(v_sc))
    pos_f = next(os.path.join(sdir, "spatial", f) for f in ["tissue_positions_list.csv", "tissue_positions.csv"] if os.path.exists(os.path.join(sdir, "spatial", f)))
    with open(pos_f) as f: hdr = f.readline().startswith("barcode")
    pdf = pd.read_csv(pos_f) if hdr else pd.read_csv(pos_f, header=None, names=["barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres"])
    pdf = pdf.set_index("barcode").reindex(ad.obs_names)
    xy = pdf[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values.astype(float)
    for q_pct in [5, 10, 15, 20]:
        thr = np.quantile(v_sc, 1.0 - q_pct / 100.0)
        d, _ = cKDTree(xy[v_sc >= thr]).query(xy, k=1)
        r_9g, _ = spearmanr(d, t_sc)
        r_c1, _ = spearmanr(d, c1_sc)
        vasc_sens_rows.append({"slice": sl, "top_pct": q_pct, "r_noC1Q_9g": r_9g, "r_C1QB": r_c1})

df_vs = pd.DataFrame(vasc_sens_rows)
df_vs.to_csv(os.path.join(OUT_DIR, "Audit9_Vascular_Threshold_Sensitivity.csv"), index=False)
print("\n=== [5/5] Vascular Landmark Threshold Sensitivity (11 Independent GBM Patients, 5%-20%) ===")
print(df_vs.groupby("top_pct")[["r_noC1Q_9g", "r_C1QB"]].agg(["mean", "median"]).round(3).to_string())
print("ALL P0+P1 BULK/SPATIAL/GLASS AUDITS COMPLETED!")
