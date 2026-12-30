#!/usr/bin/env python3
"""
28_v12_minor_revision_checks.py
Surgical Minor Revision Checks for V12 Final Lock:
  1. GLASS (n=39 pairs) patient-level paired bootstrap (2,000 resamples) for Delta r:
     r(CD163/SPP1) - r(TAM-7) and r(CD163/SPP1) - r(Comp_4g) (3-covariate adjusted)
  2. Visium (n=11 patients) paired Wilcoxon comparisons: MP3 vs CD163/SPP1 and Comp_4g vs CD163/SPP1
  3. MP3-clean sensitivity (removing MALAT1, GAPDH, RPL13, RPS18 -> 11 genes) in TCGA-GBM nested OLS & Visium 11 patients
  4. Family-wise BH-FDR for all 12 signatures in Visium, GLASS Delta MES1, and GLASS Delta HAVCR2
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon, t as t_dist
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor
import scanpy as sc
import scipy.sparse as sp_sparse

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
SP_DIR   = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")

def partial_spearman_r(x, y, Z):
    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float); Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1: Z = Z[:, None]
    n, k = len(x), Z.shape[1]
    rx = pd.Series(x).rank().values; ry = pd.Series(y).rank().values
    Zr = np.column_stack([np.ones(n)] + [pd.Series(Z[:, j]).rank().values for j in range(k)])
    res_x = rx - Zr @ np.linalg.lstsq(Zr, rx, rcond=None)[0]
    res_y = ry - Zr @ np.linalg.lstsq(Zr, ry, rcond=None)[0]
    return float(np.corrcoef(res_x, res_y)[0, 1])

# ==============================================================================
# 1. GLASS PAIRED BOOTSTRAP FOR DELTA r (CD163/SPP1 vs TAM-7 & Comp_4g)
# ==============================================================================
print("=== [1/4] GLASS Paired Bootstrap Delta r (n=39 pairs, 2,000 resamples) ===")
gl_f = pd.read_csv(os.path.join(OUT_DIR, "V11_GLASS_AllSignatures_3Cov.csv"))
gl_f["dMES1_Adj3_FDR"]   = multipletests(gl_f["dMES1_Adj3_p"].values, method="fdr_bh")[1]
gl_f["dHAVCR2_Adj3_FDR"] = multipletests(gl_f["dHAVCR2_Adj3_p"].values, method="fdr_bh")[1]
gl_f.to_csv(os.path.join(OUT_DIR, "V12_GLASS_12Sig_FDR.csv"), index=False)
print("GLASS 12-Signature Family-Wise BH-FDR (3-cov):")
print(gl_f[["Signature", "dMES1_Adj3_r", "dMES1_Adj3_p", "dMES1_Adj3_FDR", "dHAVCR2_Adj3_r", "dHAVCR2_Adj3_FDR"]].round(4).to_string(index=False))

# Recompute exact patient-level deltas from V10_GLASS_39Pairs_Full_Deltas + cBioPortal for bootstrap
import json, urllib.request
HEADERS = {"User-Agent": "Mozilla/5.0", "Content-Type": "application/json", "Accept": "application/json"}
def api_post(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=HEADERS, method="POST")
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())

def score_z_cols(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    sub = df[present].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0)
    return sub.mean(axis=1)

MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
PAN_MYE_SC = ["AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM"]
g_old = pd.read_csv(os.path.join(OUT_DIR, "V10_GLASS_39Pairs_Full_Deltas.csv"))
sids = sorted(set(g_old["primary_id"].tolist() + g_old["recurrent_id"].tolist()))
need = sorted(set(["C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB",
                   "FKBP5", "TSC22D3", "DUSP1", "SGK1", "SOX2", "OLIG2", "EGFR", "PTPRZ1"] + PAN_MYE_SC + MES1_G))
resp = api_post("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", need)
e2s = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in resp}
mol = api_post("https://www.cbioportal.org/api/molecular-profiles/difg_glass_2019_rna_seq_mrna/molecular-data/fetch",
               {"sampleIds": sids, "entrezGeneIds": list(e2s.keys())})
mdf = pd.DataFrame(mol); mdf["gene"] = mdf["entrezGeneId"].map(e2s)
ge = mdf.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
if ge.max().max() > 50: ge = np.log2(ge.clip(lower=0) + 1.0)

gsc = pd.DataFrame(index=ge.index)
gsc["CD163_SPP1"] = score_z_cols(ge, ["CD163", "SPP1"])
gsc["TAM_7"]      = score_z_cols(ge, ["C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"])
gsc["Comp_4g"]    = score_z_cols(ge, ["C1QA", "C1QB", "C1QC", "C3"])
gsc["MES1"]       = score_z_cols(ge, MES1_G)
gsc["PanMye"]     = score_z_cols(ge, PAN_MYE_SC)
gsc["Tumor"]      = score_z_cols(ge, ["SOX2", "OLIG2", "EGFR", "PTPRZ1"])
gsc["GC"]         = score_z_cols(ge, ["FKBP5", "TSC22D3", "DUSP1", "SGK1"])

gd = pd.DataFrame([{c: gsc.loc[r["recurrent_id"], c] - gsc.loc[r["primary_id"], c] for c in gsc.columns}
                   for _, r in g_old.iterrows()])

rng = np.random.default_rng(42)
n_p = len(gd)
Z_all = gd[["PanMye", "Tumor", "GC"]].values
y_all = gd["MES1"].values
boot_rows = []
for comp_col in ["TAM_7", "Comp_4g"]:
    r_a = partial_spearman_r(gd["CD163_SPP1"].values, y_all, Z_all)
    r_b = partial_spearman_r(gd[comp_col].values, y_all, Z_all)
    obs_diff = r_a - r_b
    diffs = []
    for _ in range(2000):
        idx = rng.integers(0, n_p, size=n_p)
        ra = partial_spearman_r(gd["CD163_SPP1"].values[idx], y_all[idx], Z_all[idx])
        rb = partial_spearman_r(gd[comp_col].values[idx], y_all[idx], Z_all[idx])
        diffs.append(ra - rb)
    diffs = np.array(diffs)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p_boot = 2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0))
    boot_rows.append({"Comparison": f"CD163/SPP1 - {comp_col}", "r_A": r_a, "r_B": r_b,
                      "Delta_r": obs_diff, "CI_lo": lo, "CI_hi": hi, "Boot_p": p_boot})
df_boot = pd.DataFrame(boot_rows)
df_boot.to_csv(os.path.join(OUT_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv"), index=False)
print("\nGLASS Paired Bootstrap Delta r (3-cov adjusted):")
print(df_boot.round(4).to_string(index=False))

# ==============================================================================
# 2. VISIUM (n=11 PATIENTS) PAIRED COMPARISONS & 12-SIG BH-FDR
# ==============================================================================
print("\n=== [2/4] Visium (n=11 patients) Paired Comparisons & 12-Sig BH-FDR ===")
sp_sum = pd.read_csv(os.path.join(OUT_DIR, "V11_Visium_11Patients_Summary.csv"))
sp_sum["Wilcox_Adj_FDR"] = multipletests(sp_sum["Wilcox_Adj_p"].values, method="fdr_bh")[1]
sp_sum.to_csv(os.path.join(OUT_DIR, "V12_Visium_12Sig_FDR.csv"), index=False)
print(sp_sum[["Signature", "Mean_Adj_r", "n_pos_adj", "Wilcox_Adj_p", "Wilcox_Adj_FDR"]].round(4).to_string(index=False))

sp_pat = pd.read_csv(os.path.join(OUT_DIR, "V11_Visium_11Patients_AllSignatures.csv"))
piv = sp_pat.pivot(index="patient", columns="Signature", values="Adj_r")
for a, b in [("MP3", "CD163_SPP1"), ("Comp_4g", "CD163_SPP1"), ("TAM_7", "CD163_SPP1"), ("Curated_Scav", "MP3")]:
    diff = piv[a] - piv[b]
    _, pv = wilcoxon(piv[a].values, piv[b].values)
    print(f"  Visium paired Wilcoxon (n=11): {a} ({piv[a].mean():.3f}) vs {b} ({piv[b].mean():.3f}) -> diff={diff.mean():+.3f}, P={pv:.4f}")

# ==============================================================================
# 3. MP3-CLEAN SENSITIVITY (EXCLUDING MALAT1, GAPDH, RPL13, RPS18 -> 11 GENES)
# ==============================================================================
print("\n=== [3/4] MP3-Clean (11 genes, excl. MALAT1/GAPDH/RPL13/RPS18) Sensitivity ===")
MP3_CLEAN = ["FTL", "APOE", "CD74", "C1QB", "HLA-DRA", "C1QA", "C1QC", "HLA-DRB1", "HLA-DPA1", "APOC1", "C3"]
tcga_mv = pd.read_csv(os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "TCGA_Dexamethasone_Hypoxia_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)
common_s = [s for s in tcga_mv["sample"] if s in tcga_expr.columns]
tcga_mv = tcga_mv.set_index("sample").loc[common_s].reset_index()

def bulk_z(expr_df, samples, genes):
    g = [x for x in genes if x in expr_df.index]
    m = expr_df.loc[g, samples].values.astype(float)
    z = (m - m.mean(axis=1, keepdims=True)) / (m.std(axis=1, keepdims=True) + 1e-8)
    s = z.mean(axis=0)
    return (s - s.mean()) / (s.std() + 1e-8)

tcga_mv["MES1"]      = bulk_z(tcga_expr, common_s, MES1_G)
tcga_mv["PanMye"]    = bulk_z(tcga_expr, common_s, ["AIF1", "CD68", "CSF1R", "TYROBP", "PTPRC"])
tcga_mv["CD163_z"]   = bulk_z(tcga_expr, common_s, ["CD163"])
tcga_mv["SPP1_z"]    = bulk_z(tcga_expr, common_s, ["SPP1"])
tcga_mv["MP3_Clean"] = bulk_z(tcga_expr, common_s, MP3_CLEAN)

for nm, sub in [("TCGA-GBM_WHO_IV", tcga_mv[tcga_mv["Grade"] == "WHO IV (GBM)"]), ("TCGA-GBMLGG_All", tcga_mv)]:
    r_pm = partial_spearman_r(sub["MP3_Clean"].values, sub["MES1"].values, sub[["PanMye"]].values)
    df_p = len(sub) - 3
    p_pm = float(2.0 * (1.0 - t_dist.cdf(abs(r_pm * np.sqrt(df_p / max(1 - r_pm**2, 1e-12))), df=df_p)))
    Xb = sm.add_constant(sub[["PanMye", "CD163_z", "SPP1_z"]].values)
    Xf = sm.add_constant(sub[["PanMye", "CD163_z", "SPP1_z", "MP3_Clean"]].values)
    mb = sm.OLS(sub["MES1"].values, Xb).fit(); mf = sm.OLS(sub["MES1"].values, Xf).fit()
    f_st, f_p, _ = mf.compare_f_test(mb)
    dr2 = mf.rsquared - mb.rsquared
    vif_c = variance_inflation_factor(Xf, 4)
    print(f"  {nm:16s} (n={len(sub)}): MP3-Clean PanMye-adj r={r_pm:.3f} (P={p_pm:.4g}) | Nested Delta R2={100*dr2:.2f}%, F={f_st:.2f}, P={f_p:.4g}, VIF={vif_c:.2f}")

# Visium 11-patient MP3-Clean check
SLICES_ALL = [
    ("zh881t1", "ZH881"), ("zh881inf", "ZH881"), ("zh916t1", "ZH916"), ("zh916inf", "ZH916"),
    ("zh1007nec", "ZH1007"), ("zh1007inf", "ZH1007"), ("zh1019t1", "ZH1019"), ("zh1019inf", "ZH1019"),
    ("bwh23", "BWH23"), ("bwh24", "BWH24"), ("bwh25", "BWH25"),
    ("bwh28", "BWH28"), ("bwh35", "BWH35"), ("mgh258", "MGH258"), ("mgh259", "MGH259")
]
sp_c = []
for sl, pat in SLICES_ALL:
    ad = sc.read_10x_h5(os.path.join(SP_DIR, sl, "filtered_feature_bc_matrix.h5"))
    ad.var_names_make_unique(); sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    X = ad.X.toarray() if sp_sparse.issparse(ad.X) else ad.X
    v2i = {g: i for i, g in enumerate(ad.var_names)}
    m1 = X[:, [v2i[g] for g in MES1_G if g in v2i]].mean(axis=1)
    pm = X[:, [v2i[g] for g in PAN_MYE_SC if g in v2i]].mean(axis=1)
    mc = X[:, [v2i[g] for g in MP3_CLEAN if g in v2i]].mean(axis=1)
    sp_c.append({"patient": pat, "Adj_r": partial_spearman_r(mc, m1, pm)})
sp_c_pat = pd.DataFrame(sp_c).groupby("patient")["Adj_r"].mean()
_, p_spc = wilcoxon(sp_c_pat.values)
print(f"  Visium 11 patients MP3-Clean PanMye-adj: mean r={sp_c_pat.mean():.3f} ({int((sp_c_pat>0).sum())}/11 positive, Wilcoxon P={p_spc:.4f})")
print("\nDONE 28_v12_minor_revision_checks.py!")
