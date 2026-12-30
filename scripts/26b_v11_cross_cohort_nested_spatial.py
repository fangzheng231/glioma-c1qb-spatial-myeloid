#!/usr/bin/env python3
"""
26b_v11_cross_cohort_nested_spatial.py
V11 Comprehensive Cross-Cohort Matrix, Nested Models (CD163/SPP1 vs Core Complement),
11-Patient Spatial Multi-Signature Verification, and GSE121810 6-Endpoint BH-FDR.
"""

import os
import re
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t as t_dist, wilcoxon
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor
import scanpy as sc
import scipy.sparse as sp_sparse

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
SP_DIR   = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")

def score_z_cols(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    if len(present) < 1:
        return pd.Series(np.nan, index=df.index)
    sub = df[present].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0)
    return sub.mean(axis=1)

def bulk_z_rows(expr_df, samples, genes):
    g = [x for x in genes if x in expr_df.index]
    m = expr_df.loc[g, samples].values.astype(float)
    z = (m - m.mean(axis=1, keepdims=True)) / (m.std(axis=1, keepdims=True) + 1e-8)
    s = z.mean(axis=0)
    return (s - s.mean()) / (s.std() + 1e-8)

def partial_spearman(x, y, Z_mat):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Z = np.asarray(Z_mat, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    mask = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1)
    x, y, Z = x[mask], y[mask], Z[mask]
    n, k = len(x), Z.shape[1]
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

MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
PAN_MYE_RNA = ["AIF1", "CD68", "CSF1R", "TYROBP", "PTPRC"]
PAN_MYE_SC  = ["AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM"]
PAN_MYE_CP  = ["AIF1", "CD68", "CSF1R", "ITGAM", "ITGB2"]

SIG_DEFS = {
    "C1QB":         ["C1QB"],
    "C1Q_3g":       ["C1QA", "C1QB", "C1QC"],
    "Comp_4g":      ["C1QA", "C1QB", "C1QC", "C3"],
    "CD163_SPP1":   ["CD163", "SPP1"],
    "TAM_7":        ["C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "TAM_10":       ["C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "NoC1Q_9g":     ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "TAM_12g":      ["C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "MP1":          ["FTL", "MALAT1", "CCL4", "CCL3", "CCL4L2", "CD74", "IL1B", "APOE", "HLA-DRA", "IER3", "C1QB", "CCL3L1", "NFKBIA", "C1QA", "HLA-DRB1"],
    "MP3":          ["FTL", "RPL13", "APOE", "CD74", "C1QB", "HLA-DRA", "RPS18", "C1QA", "MALAT1", "C1QC", "HLA-DRB1", "HLA-DPA1", "APOC1", "GAPDH", "C3"],
    "Curated_Comp": ["C1QA", "C1QB", "C1QC", "C3", "CD163", "VSIG4", "MS4A4A", "MS4A6A", "STAB1", "FOLR2", "MRC1", "APOE", "TREM2", "SLCO2B1", "GPR34", "F13A1", "CD14", "RNASE1", "SELENOP", "MAF"],
    "Curated_Scav": ["CD163", "MRC1", "MSR1", "GPNMB", "SPP1", "CTSB", "CTSL", "CTSD", "LGALS3", "FABP5", "LIPA", "TREM2", "APOE", "APOC1", "LPL", "FTL", "FTH1", "HMOX1", "CD68", "MERTK"],
}

matrix_rows = []

# ==============================================================================
# 1. TCGA-GBM (WHO IV, n=121) MATRIX + NESTED OLS (PanMye + CD163 + SPP1 vs + Comp_4g)
# ==============================================================================
print("=== [1/4] TCGA-GBM (n=121) Full Matrix & Nested Model (CD163/SPP1 vs Core Complement) ===")
tcga_mv = pd.read_csv(os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "TCGA_Dexamethasone_Hypoxia_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)
common_s = [s for s in tcga_mv["sample"] if s in tcga_expr.columns]
tcga_mv = tcga_mv.set_index("sample").loc[common_s].reset_index()

for k, g in SIG_DEFS.items():
    tcga_mv[k] = bulk_z_rows(tcga_expr, common_s, g)
tcga_mv["MES1"] = bulk_z_rows(tcga_expr, common_s, MES1_G)
tcga_mv["PanMye"] = bulk_z_rows(tcga_expr, common_s, PAN_MYE_RNA)
tcga_mv["CD163_z"] = bulk_z_rows(tcga_expr, common_s, ["CD163"])
tcga_mv["SPP1_z"]  = bulk_z_rows(tcga_expr, common_s, ["SPP1"])

gbm_df = tcga_mv[tcga_mv["Grade"] == "WHO IV (GBM)"].copy()
for sig in SIG_DEFS.keys():
    r_raw, p_raw = spearmanr(gbm_df[sig], gbm_df["MES1"])
    r_adj, p_adj, df_a, n_a = partial_spearman(gbm_df[sig], gbm_df["MES1"], gbm_df[["PanMye"]])
    matrix_rows.append({"Cohort": "TCGA-GBM (n=121)", "Signature": sig, "n": n_a,
                        "Raw_r": r_raw, "Raw_p": p_raw, "Adj_r": r_adj, "Adj_p": p_adj})

# Nested OLS in TCGA-GBM (n=121) and TCGA-GBMLGG (n=628):
# Base: MES1 ~ PanMye + CD163 + SPP1
# Full: MES1 ~ PanMye + CD163 + SPP1 + Comp_4g (or + MP3)
nested_rows = []
for cname, sub in [("TCGA-GBM_WHO_IV", gbm_df), ("TCGA-GBMLGG_All", tcga_mv)]:
    y = sub["MES1"].values
    X_base = sm.add_constant(sub[["PanMye", "CD163_z", "SPP1_z"]].values)
    m_base = sm.OLS(y, X_base).fit()
    for add_col in ["Comp_4g", "MP3", "C1QB"]:
        X_full = sm.add_constant(sub[["PanMye", "CD163_z", "SPP1_z", add_col]].values)
        m_full = sm.OLS(y, X_full).fit()
        f_stat, f_p, _ = m_full.compare_f_test(m_base)
        dr2 = m_full.rsquared - m_base.rsquared
        pr2 = dr2 / max(1.0 - m_base.rsquared, 1e-12)
        vif_add = variance_inflation_factor(X_full, 4)
        nested_rows.append({
            "Cohort": cname, "n": len(sub), "Added_Term": add_col,
            "Base_R2": m_base.rsquared, "Full_R2": m_full.rsquared,
            "Delta_R2": dr2, "Partial_R2": pr2, "F_stat": f_stat, "F_p": f_p,
            "Beta_Added": m_full.params[4], "VIF_Added": vif_add
        })
df_nested = pd.DataFrame(nested_rows)
df_nested.to_csv(os.path.join(OUT_DIR, "V11_Nested_OLS_CD163_SPP1_vs_Complement.csv"), index=False)
print("Nested OLS (Base: PanMye + CD163 + SPP1 -> + Complement/MP3):")
print(df_nested.round(4).to_string(index=False))

# ==============================================================================
# 2. CPTAC-GBM PROTEOMICS (n=99) MATRIX
# ==============================================================================
print("\n=== [2/4] CPTAC-GBM Proteomics (n=99) Full Matrix ===")
cp_raw = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
cp_sc = pd.DataFrame(index=cp_raw.index)
for k, g in SIG_DEFS.items():
    cp_sc[k] = score_z_cols(cp_raw, g)
cp_sc["MES1"] = score_z_cols(cp_raw, MES1_G)
cp_sc["PanMye"] = score_z_cols(cp_raw, PAN_MYE_CP)

for sig in SIG_DEFS.keys():
    sub = cp_sc[[sig, "MES1", "PanMye"]].dropna()
    if len(sub) >= 20:
        r_raw, p_raw = spearmanr(sub[sig], sub["MES1"])
        r_adj, p_adj, _, n_a = partial_spearman(sub[sig], sub["MES1"], sub[["PanMye"]])
        matrix_rows.append({"Cohort": "CPTAC-GBM Prot (n=99)", "Signature": sig, "n": n_a,
                            "Raw_r": r_raw, "Raw_p": p_raw, "Adj_r": r_adj, "Adj_p": p_adj})

# ==============================================================================
# 3. GLASS LONGITUDINAL (n=39 PAIRS) FULL MATRIX + EXACT RAW P-VALUES
# ==============================================================================
print("\n=== [3/4] GLASS Longitudinal (n=39 pairs) Full Matrix & Exact Raw P-values ===")
g_delta = pd.read_csv(os.path.join(OUT_DIR, "V10_GLASS_39Pairs_Full_Deltas.csv"))
# Also compute CD163_SPP1, TAM_7, TAM_10, Curated_Scav deltas if not already present via cBioPortal
import json, urllib.request
HEADERS = {"User-Agent": "Mozilla/5.0", "Content-Type": "application/json", "Accept": "application/json"}
def api_post(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=HEADERS, method="POST")
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())

sample_ids = sorted(set(g_delta["primary_id"].tolist() + g_delta["recurrent_id"].tolist()))
all_gl_genes = sorted(set(sum(SIG_DEFS.values(), []) + PAN_MYE_SC + MES1_G + ["HAVCR2", "FKBP5", "TSC22D3", "DUSP1", "SGK1", "SOX2", "OLIG2", "EGFR", "PTPRZ1"]))
genes_resp = api_post("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", all_gl_genes)
e2s = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes_resp}
mol = api_post("https://www.cbioportal.org/api/molecular-profiles/difg_glass_2019_rna_seq_mrna/molecular-data/fetch",
               {"sampleIds": sample_ids, "entrezGeneIds": list(e2s.keys())})
mdf = pd.DataFrame(mol); mdf["gene"] = mdf["entrezGeneId"].map(e2s)
g_expr = mdf.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
if g_expr.max().max() > 50:
    g_expr = np.log2(g_expr.clip(lower=0) + 1.0)

g_sc = pd.DataFrame(index=g_expr.index)
for k, g in SIG_DEFS.items():
    g_sc[k] = score_z_cols(g_expr, g)
g_sc["PanMye"] = score_z_cols(g_expr, PAN_MYE_SC)
g_sc["MES1"] = score_z_cols(g_expr, MES1_G)
g_sc["HAVCR2"] = g_expr["HAVCR2"]
g_sc["GC_Dex"] = score_z_cols(g_expr, ["FKBP5", "TSC22D3", "DUSP1", "SGK1"])
g_sc["Tumor_Proxy"] = score_z_cols(g_expr, ["SOX2", "OLIG2", "EGFR", "PTPRZ1"])

gd_rows = []
for _, row in g_delta.iterrows():
    p_id, r_id = row["primary_id"], row["recurrent_id"]
    if p_id in g_sc.index and r_id in g_sc.index:
        d = {"patientId": row["patientId"]}
        for c in g_sc.columns:
            d[f"d_{c}"] = g_sc.loc[r_id, c] - g_sc.loc[p_id, c]
        gd_rows.append(d)
gd = pd.DataFrame(gd_rows)

gl_full_rows = []
for sig in SIG_DEFS.keys():
    r_raw, p_raw = spearmanr(gd[f"d_{sig}"], gd["d_MES1"])
    r_1c, p_1c, _, n_g = partial_spearman(gd[f"d_{sig}"], gd["d_MES1"], gd[["d_PanMye"]])
    r_3c, p_3c, _, _   = partial_spearman(gd[f"d_{sig}"], gd["d_MES1"], gd[["d_PanMye", "d_Tumor_Proxy", "d_GC_Dex"]])
    r_h_raw, p_h_raw   = spearmanr(gd[f"d_{sig}"], gd["d_HAVCR2"])
    r_h_3c, p_h_3c, _, _ = partial_spearman(gd[f"d_{sig}"], gd["d_HAVCR2"], gd[["d_PanMye", "d_Tumor_Proxy", "d_GC_Dex"]])
    gl_full_rows.append({"Signature": sig, "n": n_g, "dMES1_Raw_r": r_raw, "dMES1_Raw_p": p_raw,
                         "dMES1_Adj1_r": r_1c, "dMES1_Adj1_p": p_1c, "dMES1_Adj3_r": r_3c, "dMES1_Adj3_p": p_3c,
                         "dHAVCR2_Raw_r": r_h_raw, "dHAVCR2_Raw_p": p_h_raw, "dHAVCR2_Adj3_r": r_h_3c, "dHAVCR2_Adj3_p": p_h_3c})
    matrix_rows.append({"Cohort": "GLASS Longitudinal (n=39)", "Signature": sig, "n": n_g,
                        "Raw_r": r_raw, "Raw_p": p_raw, "Adj_r": r_3c, "Adj_p": p_3c})

df_gl_full = pd.DataFrame(gl_full_rows)
df_gl_full.to_csv(os.path.join(OUT_DIR, "V11_GLASS_AllSignatures_3Cov.csv"), index=False)
print(df_gl_full[["Signature", "dMES1_Raw_r", "dMES1_Raw_p", "dMES1_Adj3_r", "dMES1_Adj3_p", "dHAVCR2_Raw_r", "dHAVCR2_Raw_p"]].round(5).to_string(index=False))

# ==============================================================================
# 4. VISIUM 11 INDEPENDENT PATIENTS MULTI-SIGNATURE VERIFICATION + GSE121810 FDR
# ==============================================================================
print("\n=== [4/4] Visium 11 Independent Patients Multi-Signature Verification & GSE121810 BH-FDR ===")
SLICES_ALL = [
    ("zh881t1", "ZH881"), ("zh881inf", "ZH881"),
    ("zh916t1", "ZH916"), ("zh916inf", "ZH916"),
    ("zh1007nec", "ZH1007"), ("zh1007inf", "ZH1007"),
    ("zh1019t1", "ZH1019"), ("zh1019inf", "ZH1019"),
    ("bwh23", "BWH23"), ("bwh24", "BWH24"), ("bwh25", "BWH25"),
    ("bwh28", "BWH28"), ("bwh35", "BWH35"), ("mgh258", "MGH258"), ("mgh259", "MGH259")
]
sp_slice_rows = []
for sl, pat in SLICES_ALL:
    sdir = os.path.join(SP_DIR, sl)
    ad = sc.read_10x_h5(os.path.join(sdir, "filtered_feature_bc_matrix.h5"))
    ad.var_names_make_unique()
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    X = ad.X.toarray() if sp_sparse.issparse(ad.X) else ad.X
    v2i = {g: i for i, g in enumerate(ad.var_names)}
    mes1_idx = [v2i[g] for g in MES1_G if g in v2i]
    pm_idx   = [v2i[g] for g in PAN_MYE_SC if g in v2i]
    mes1_v = X[:, mes1_idx].mean(axis=1)
    pm_v   = X[:, pm_idx].mean(axis=1)
    for sig, gs in SIG_DEFS.items():
        s_idx = [v2i[g] for g in gs if g in v2i]
        if len(s_idx) == 0:
            continue
        sv = X[:, s_idx].mean(axis=1)
        r_raw, _ = spearmanr(sv, mes1_v)
        r_adj, _, _, _ = partial_spearman(sv, mes1_v, pm_v)
        sp_slice_rows.append({"slice": sl, "patient": pat, "Signature": sig, "Raw_r": r_raw, "Adj_r": r_adj})

df_sp_sl = pd.DataFrame(sp_slice_rows)
df_sp_pat = df_sp_sl.groupby(["Signature", "patient"])[["Raw_r", "Adj_r"]].mean().reset_index()
df_sp_pat.to_csv(os.path.join(OUT_DIR, "V11_Visium_11Patients_AllSignatures.csv"), index=False)

sp_sum_rows = []
for sig in SIG_DEFS.keys():
    sub = df_sp_pat[df_sp_pat["Signature"] == sig]
    n_pos_raw = int((sub["Raw_r"] > 0).sum())
    n_pos_adj = int((sub["Adj_r"] > 0).sum())
    _, p_raw = wilcoxon(sub["Raw_r"].values)
    _, p_adj = wilcoxon(sub["Adj_r"].values)
    sp_sum_rows.append({"Signature": sig, "n_pat": len(sub),
                        "Mean_Raw_r": sub["Raw_r"].mean(), "n_pos_raw": n_pos_raw, "Wilcox_Raw_p": p_raw,
                        "Mean_Adj_r": sub["Adj_r"].mean(), "n_pos_adj": n_pos_adj, "Wilcox_Adj_p": p_adj})
    matrix_rows.append({"Cohort": "Visium Spatial (n=11 pat)", "Signature": sig, "n": len(sub),
                        "Raw_r": sub["Raw_r"].mean(), "Raw_p": p_raw, "Adj_r": sub["Adj_r"].mean(), "Adj_p": p_adj})

df_sp_sum = pd.DataFrame(sp_sum_rows)
df_sp_sum.to_csv(os.path.join(OUT_DIR, "V11_Visium_11Patients_Summary.csv"), index=False)
print("Visium 11 Independent Patients Multi-Signature Summary (Raw & Pan-Myeloid Adjusted):")
print(df_sp_sum.round(4).to_string(index=False))

# Save unified 4-cohort matrix (scRNA donor will be merged when building Fig S8)
df_mat = pd.DataFrame(matrix_rows)
df_mat["Adj_FDR_within_cohort"] = df_mat.groupby("Cohort")["Adj_p"].transform(lambda p: multipletests(p, method="fdr_bh")[1])
df_mat.to_csv(os.path.join(OUT_DIR, "V11_CrossCohort_Unified_Matrix.csv"), index=False)

# GSE121810 6-endpoint BH-FDR
pd1 = pd.read_csv(os.path.join(OUT_DIR, "V10_GSE121810_NoCD74_Complete3Cov.csv"))
pd1["FDR_2cov"] = multipletests(pd1["p_2cov"].values, method="fdr_bh")[1]
pd1["FDR_3cov"] = multipletests(pd1["p_3cov"].values, method="fdr_bh")[1]
pd1.to_csv(os.path.join(OUT_DIR, "V11_GSE121810_6Endpoints_BH_FDR.csv"), index=False)
print("\nGSE121810 6-Endpoint BH-FDR:")
print(pd1[["Feature", "r_2cov", "p_2cov", "FDR_2cov", "r_3cov_PanMye", "p_3cov", "FDR_3cov"]].round(4).to_string(index=False))
print("\nDONE 26b_v11_cross_cohort_nested_spatial.py!")
