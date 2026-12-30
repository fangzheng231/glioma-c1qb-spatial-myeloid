#!/usr/bin/env python3
"""
24b_v10_bulk_glass_gse4412_checks.py
V10 Final Scientific Checks (Bulk, GLASS, GSE121810, GSE4412 Deduplication):
  1. TCGA-GBM (WHO IV only) & IDH-wildtype GBM Pan-Myeloid-adjusted correlations across
     C1QB, C1Q_3g, Comp_4g, TAM_12g, NoC1Q_9g, MP1, MP3, Miller_Complement vs MES1 & MES2
  2. Leave-One-Gene-Out (LOGO) sensitivity of NoC1Q_9g (testing SPP1, APOE, GPNMB, CD74, etc.)
  3. GLASS longitudinal (n=39 pairs) controlling for Delta Pan-Myeloid & Delta GC & IDHwt subgroup
  4. GSE121810 (n=29): MHC-II excluding CD74 (eliminating gene overlap with NoC1Q_9g) + complete 2-cov & 3-cov table
  5. GSE4412 exact patient deduplication (85 specimens -> 74 unique patients) & updated survival meta-analysis
  6. GSE16011 exact sample breakdown (276 gliomas + 8 normal = 284 expression profiles)
"""

import os
import re
import gzip
import json
import warnings
import urllib.request
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t as t_dist, wilcoxon, norm
from scipy.optimize import minimize

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
os.makedirs(OUT_DIR, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0", "Content-Type": "application/json", "Accept": "application/json"}

def api_get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())

def api_post(url, payload):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=HEADERS, method="POST")
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())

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

def fit_univariate_cox(times, events, x):
    mask = np.isfinite(times) & np.isfinite(events) & np.isfinite(x) & (times > 0)
    t, e, xv = times[mask].astype(float), events[mask].astype(int), x[mask].astype(float)
    xv = (xv - xv.mean()) / (xv.std() + 1e-8)
    order = np.argsort(-t)
    t, e, xv = t[order], e[order], xv[order]
    def neg_ll(beta):
        b = beta[0]
        exp_bx = np.exp(np.clip(b * xv, -20, 20))
        return -np.sum(e * (b * xv - np.log(np.cumsum(exp_bx) + 1e-12)))
    b = minimize(neg_ll, x0=[0.0], method="BFGS").x[0]
    exp_bx = np.exp(np.clip(b * xv, -20, 20))
    s0 = np.cumsum(exp_bx); s1 = np.cumsum(xv * exp_bx); s2 = np.cumsum((xv ** 2) * exp_bx)
    se = 1.0 / np.sqrt(max(np.sum(e * (s2 / s0 - (s1 / s0) ** 2)), 1e-12))
    p = 2.0 * (1.0 - norm.cdf(abs(b / se)))
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), p, b, se, len(t), int(e.sum())

MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
MES2_G = ["HILPDA", "ADM", "DDIT3", "NDRG1", "HERPUD1", "DNAJB9", "TRIB3", "ENO2", "AKAP12", "SQSTM1",
          "MT1X", "ATF3", "LDHA", "PFKP", "PGK1", "VEGFA", "BNIP3", "SLC2A1", "ERO1L", "P4HA1"]
PAN_MYE_G = ["AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM"]
NOC1Q_9G = ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"]
TAM_12G = ["C1QA", "C1QB", "C1QC"] + NOC1Q_9G
MILLER_COMP = ["C1QA", "C1QB", "C1QC", "C3", "CD163", "VSIG4", "MS4A4A", "MS4A6A", "STAB1", "FOLR2", "MRC1", "APOE", "TREM2", "SLCO2B1", "GPR34", "F13A1", "CD14", "RNASE1", "SELENOP", "MAF"]
MP1_G = ["FTL", "MALAT1", "CCL4", "CCL3", "CCL4L2", "CD74", "IL1B", "APOE", "HLA-DRA", "IER3", "C1QB", "CCL3L1", "NFKBIA", "C1QA", "HLA-DRB1"]
MP3_G = ["FTL", "RPL13", "APOE", "CD74", "C1QB", "HLA-DRA", "RPS18", "C1QA", "MALAT1", "C1QC", "HLA-DRB1", "HLA-DPA1", "APOC1", "GAPDH", "C3"]

# ==============================================================================
# 1. TCGA-GBM (WHO IV ONLY) & IDH-WILDTYPE GBM PAN-MYELOID CONTROL + LOGO SENSITIVITY
# ==============================================================================
print("=== [1/5] TCGA-GBM (WHO IV) & IDHwt Pan-Myeloid Control + Multi-Signature Sensitivity ===")
tcga_mv = pd.read_csv(os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "TCGA_Dexamethasone_Hypoxia_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)
common_s = [s for s in tcga_mv["sample"] if s in tcga_expr.columns]
tcga_mv = tcga_mv.set_index("sample").loc[common_s].reset_index()

sig_defs = {
    "C1QB": ["C1QB"],
    "C1Q_3g": ["C1QA", "C1QB", "C1QC"],
    "Comp_4g": ["C1QA", "C1QB", "C1QC", "C3"],
    "NoC1Q_9g": NOC1Q_9G,
    "TAM_12g": TAM_12G,
    "MP1": MP1_G,
    "MP3": MP3_G,
    "Miller_Comp": MILLER_COMP,
}
for k, g in sig_defs.items():
    tcga_mv[k] = bulk_z_rows(tcga_expr, common_s, g)
tcga_mv["MES1"] = bulk_z_rows(tcga_expr, common_s, MES1_G)
tcga_mv["MES2"] = bulk_z_rows(tcga_expr, common_s, MES2_G)
tcga_mv["PanMye"] = bulk_z_rows(tcga_expr, common_s, PAN_MYE_G)

tcga_sub_rows = []
for stratum_name, sub_df in [
    ("TCGA-GBMLGG_All", tcga_mv),
    ("TCGA-GBM_WHO_IV", tcga_mv[tcga_mv["Grade"] == "WHO IV (GBM)"]),
    ("TCGA-IDHwt_GBM", tcga_mv[(tcga_mv["Grade"] == "WHO IV (GBM)") & (tcga_mv["Mol_Subtype"] == "IDHwt")])
]:
    for sig in sig_defs.keys():
        for st in ["MES1", "MES2"]:
            r_raw, p_raw = spearmanr(sub_df[sig], sub_df[st])
            r_pm, p_pm, df_pm, n_pm = partial_spearman(sub_df[sig], sub_df[st], sub_df[["PanMye"]])
            r_pm_gc, p_pm_gc, _, _ = partial_spearman(sub_df[sig], sub_df[st], sub_df[["PanMye", "GC_Score_z"]])
            tcga_sub_rows.append({
                "Stratum": stratum_name, "n": n_pm, "Signature": sig, "State": st,
                "Raw_r": r_raw, "Raw_p": p_raw,
                "Adj_PanMye_r": r_pm, "Adj_PanMye_p": p_pm,
                "Adj_PanMye_GC_r": r_pm_gc, "Adj_PanMye_GC_p": p_pm_gc
            })
df_tcga_sub = pd.DataFrame(tcga_sub_rows)
df_tcga_sub.to_csv(os.path.join(OUT_DIR, "V10_TCGA_GBM_Subgroup_MultiSig_PanMye.csv"), index=False)
print(df_tcga_sub[(df_tcga_sub["Stratum"] == "TCGA-GBM_WHO_IV") & (df_tcga_sub["State"] == "MES1")][
    ["Stratum", "n", "Signature", "Raw_r", "Adj_PanMye_r", "Adj_PanMye_p", "Adj_PanMye_GC_r"]].round(4).to_string(index=False))

# Leave-One-Gene-Out (LOGO) sensitivity of NoC1Q_9g in TCGA-GBMLGG & TCGA-GBM
logo_rows = []
for drop_g in ["NONE"] + NOC1Q_9G:
    gs = NOC1Q_9G if drop_g == "NONE" else [g for g in NOC1Q_9G if g != drop_g]
    sc = bulk_z_rows(tcga_expr, common_s, gs)
    tcga_mv["tmp_logo"] = sc
    for str_nm, sub_df in [("TCGA-GBMLGG", tcga_mv), ("TCGA-GBM_WHO_IV", tcga_mv[tcga_mv["Grade"] == "WHO IV (GBM)"])]:
        r_m1, _ = spearmanr(sub_df["tmp_logo"], sub_df["MES1"])
        r_m1_pm, p_m1_pm, _, _ = partial_spearman(sub_df["tmp_logo"], sub_df["MES1"], sub_df[["PanMye"]])
        logo_rows.append({"Cohort": str_nm, "Dropped_Gene": drop_g, "Raw_r_MES1": r_m1, "Adj_PanMye_r_MES1": r_m1_pm, "Adj_PanMye_p": p_m1_pm})
df_logo = pd.DataFrame(logo_rows)
df_logo.to_csv(os.path.join(OUT_DIR, "V10_NoC1Q_9g_LOGO_Sensitivity.csv"), index=False)
print("\nLeave-One-Gene-Out (LOGO) Sensitivity of NoC1Q_9g (TCGA-GBM WHO IV):")
print(df_logo[df_logo["Cohort"] == "TCGA-GBM_WHO_IV"].round(4).to_string(index=False))

# ==============================================================================
# 2. GLASS LONGITUDINAL (n=39 PAIRS) CONTROLLING FOR DELTA PAN-MYELOID & MES2
# ==============================================================================
print("\n=== [2/5] GLASS Longitudinal (n=39 pairs) Delta Pan-Myeloid Control ===")
glass_old = pd.read_csv(os.path.join(BASE_DIR, "results", "12_hardening_validation", "GLASS_Paired_Primary_Recurrent.csv"))
sample_ids = sorted(set(glass_old["primary_id"].tolist() + glass_old["recurrent_id"].tolist()))
GLASS_EXTRA_GENES = sorted(set(
    TAM_12G + PAN_MYE_G + MES1_G + MES2_G + MILLER_COMP +
    ["HAVCR2", "FKBP5", "TSC22D3", "DUSP1", "SGK1", "SOX2", "OLIG2", "EGFR", "PTPRZ1"]
))
try:
    genes_resp = api_post("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", GLASS_EXTRA_GENES)
    e2s = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes_resp}
    mol = api_post(
        "https://www.cbioportal.org/api/molecular-profiles/difg_glass_2019_rna_seq_mrna/molecular-data/fetch",
        {"sampleIds": sample_ids, "entrezGeneIds": list(e2s.keys())}
    )
    mdf = pd.DataFrame(mol)
    mdf["gene"] = mdf["entrezGeneId"].map(e2s)
    g_expr = mdf.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
    if g_expr.max().max() > 50:
        g_expr = np.log2(g_expr.clip(lower=0) + 1.0)

    # Also get IDH status from patient clinical data
    pat_clin = pd.DataFrame(api_get("https://www.cbioportal.org/api/studies/difg_glass_2019/clinical-data?clinicalDataType=PATIENT"))
    pat_piv = pat_clin.pivot(index="patientId", columns="clinicalAttributeId", values="value")

    g_sc = pd.DataFrame(index=g_expr.index)
    g_sc["C1QB"] = g_expr["C1QB"]
    g_sc["C1Q_3g"] = score_z_cols(g_expr, ["C1QA", "C1QB", "C1QC"])
    g_sc["Comp_4g"] = score_z_cols(g_expr, ["C1QA", "C1QB", "C1QC", "C3"])
    g_sc["NoC1Q_9g"] = score_z_cols(g_expr, NOC1Q_9G)
    g_sc["TAM_12g"] = score_z_cols(g_expr, TAM_12G)
    g_sc["Miller_Comp"] = score_z_cols(g_expr, MILLER_COMP)
    g_sc["PanMye"] = score_z_cols(g_expr, PAN_MYE_G)
    g_sc["MES1"] = score_z_cols(g_expr, MES1_G)
    g_sc["MES2"] = score_z_cols(g_expr, MES2_G)
    g_sc["HAVCR2"] = g_expr["HAVCR2"]
    g_sc["GC_Dex"] = score_z_cols(g_expr, ["FKBP5", "TSC22D3", "DUSP1", "SGK1"])
    g_sc["Tumor_Proxy"] = score_z_cols(g_expr, ["SOX2", "OLIG2", "EGFR", "PTPRZ1"])

    pair_rows = []
    for _, row in glass_old.iterrows():
        pid, p_id, r_id = row["patientId"], row["primary_id"], row["recurrent_id"]
        if p_id in g_sc.index and r_id in g_sc.index:
            d = {"patientId": pid, "primary_id": p_id, "recurrent_id": r_id}
            if pid in pat_piv.index:
                for cc in [c for c in pat_piv.columns if "IDH" in c.upper() or "SUBTYPE" in c.upper() or "CODEL" in c.upper()]:
                    d[cc] = pat_piv.loc[pid, cc]
            for col in g_sc.columns:
                d[f"d_{col}"] = g_sc.loc[r_id, col] - g_sc.loc[p_id, col]
            pair_rows.append(d)
    g_delta = pd.DataFrame(pair_rows)
    g_delta.to_csv(os.path.join(OUT_DIR, "V10_GLASS_39Pairs_Full_Deltas.csv"), index=False)

    glass_res = []
    for sig in ["C1QB", "C1Q_3g", "Comp_4g", "NoC1Q_9g", "TAM_12g", "Miller_Comp"]:
        for tgt in ["MES1", "MES2", "HAVCR2"]:
            r_raw, p_raw = spearmanr(g_delta[f"d_{sig}"], g_delta[f"d_{tgt}"])
            r_pm, p_pm, df_pm, n_pm = partial_spearman(g_delta[f"d_{sig}"], g_delta[f"d_{tgt}"], g_delta[["d_PanMye"]])
            r_pm_tp, p_pm_tp, df_tp, _ = partial_spearman(g_delta[f"d_{sig}"], g_delta[f"d_{tgt}"], g_delta[["d_PanMye", "d_Tumor_Proxy", "d_GC_Dex"]])
            glass_res.append({
                "Signature": sig, "Target": tgt, "n": n_pm,
                "Raw_r": r_raw, "Raw_p": p_raw,
                "Adj_dPanMye_r": r_pm, "df_1cov": df_pm, "Adj_dPanMye_p": p_pm,
                "Adj_dPanMye_Tumor_GC_r": r_pm_tp, "df_3cov": df_tp, "Adj_3cov_p": p_pm_tp
            })
    df_gl = pd.DataFrame(glass_res)
    df_gl.to_csv(os.path.join(OUT_DIR, "V10_GLASS_Delta_PanMye_Control.csv"), index=False)
    print(df_gl.round(4).to_string(index=False))
except Exception as e:
    print("GLASS API fetch warning:", e)

# ==============================================================================
# 3. GSE121810: MHC-II EXCLUDING CD74 (NO OVERLAP WITH NoC1Q_9g) + COMPLETE 3-COV TABLE
# ==============================================================================
print("\n=== [3/5] GSE121810 (n=29): MHC-II Excluding CD74 + Complete 2-Cov & 3-Cov Table ===")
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

pd1_need = sorted(set(["CD3D", "CD3E", "CD8A", "PDCD1LG2", "PDCD1", "TIGIT", "LAG3", "TOX", "ENTPD1", "CXCL13",
                       "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1"] + PAN_MYE_G + MES2_G))
pd1_need = [g for g in pd1_need if g in log_cpm.columns]
pd1_full = pd1_sc.merge(log_cpm[["pt_num"] + pd1_need], on="pt_num", how="inner")
pd1_full["T_Cell_Total"] = score_z_cols(pd1_full, ["CD3D", "CD3E", "CD8A"])
pd1_full["Total_Myeloid"] = score_z_cols(pd1_full, PAN_MYE_G)
pd1_full["T_Exh_noHAVCR2"] = score_z_cols(pd1_full, ["PDCD1", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCL13"])
pd1_full["MHCII_noCD74"] = score_z_cols(pd1_full, ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1"])
pd1_full["MES2"] = score_z_cols(pd1_full, MES2_G)

pd1_rows = []
for col, lbl in [
    ("HAVCR2_TIM3", "HAVCR2 (TIM-3)"),
    ("MHCII_noCD74", "MHC-II (excl. CD74)"),
    ("PDCD1LG2", "PD-L2 (PDCD1LG2)"),
    ("MES1", "MES1-like"),
    ("MES2", "MES2-like"),
    ("T_Exh_noHAVCR2", "T-Exhaustion (excl. HAVCR2)"),
]:
    r_raw, p_raw = spearmanr(pd1_full["C1QB_noC1Q_9g"], pd1_full[col])
    r2, p2, df2, n2 = partial_spearman(pd1_full["C1QB_noC1Q_9g"], pd1_full[col], pd1_full[["T_Cell_Total", "GC_Dexamethasone"]])
    r3, p3, df3, _ = partial_spearman(pd1_full["C1QB_noC1Q_9g"], pd1_full[col], pd1_full[["T_Cell_Total", "GC_Dexamethasone", "Total_Myeloid"]])
    pd1_rows.append({"Feature": lbl, "n": n2, "Raw_r": r_raw, "Raw_p": p_raw,
                     "r_2cov": r2, "df_2cov": df2, "p_2cov": p2,
                     "r_3cov_PanMye": r3, "df_3cov": df3, "p_3cov": p3})
df_pd1 = pd.DataFrame(pd1_rows)
df_pd1.to_csv(os.path.join(OUT_DIR, "V10_GSE121810_NoCD74_Complete3Cov.csv"), index=False)
print(df_pd1.round(4).to_string(index=False))

# ==============================================================================
# 4. GSE4412 EXACT PATIENT DEDUPLICATION (85 SPECIMENS -> 74 UNIQUE PATIENTS)
# ==============================================================================
print("\n=== [4/5] GSE4412 Exact Patient Deduplication & Updated Survival Meta-Analysis ===")
gse4412_sc = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE4412_HGG_survival_scores.csv"))
sm_path = os.path.join(BASE_DIR, "data", "bulk", "GSE4412_GPL96_series_matrix.txt.gz")
gsm_ids, titles, chars = [], [], []
with gzip.open(sm_path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm_ids = [x.strip().strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip().strip('"') for x in line.strip().split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            break

meta4412 = pd.DataFrame({"GSM": gsm_ids, "Title": titles})
for idx_c, ch in enumerate(chars):
    if len(ch) == len(gsm_ids):
        meta4412[f"char_{idx_c}"] = ch

# Inspect patient ID pattern in titles / chars
print("Sample GSE4412 titles (first 10):", meta4412["Title"].head(10).tolist())
for c in [col for col in meta4412.columns if col.startswith("char_")]:
    print(f"  {c} sample values:", meta4412[c].head(5).tolist())

# Extract unique patient identifier: in GSE4412, titles or char_0/1 encode patient number (e.g., "101_..." or "patient: ...")
# Check which column gives 74 unique patients
id_col = next(c for c in gse4412_sc.columns if "gsm" in c.lower() or "sample" in c.lower() or c == gse4412_sc.columns[0])
g44 = gse4412_sc.merge(meta4412, left_on=id_col, right_on="GSM", how="left")

# Try extracting leading numeric patient ID from Title or paired survival time+event+age+gender
# In GSE4412, duplicate biopsies from the same patient have identical patient number or identical (survival, status, age, sex)
t_c = next(c for c in g44.columns if "time" in c.lower() or ("os" in c.lower() and "event" not in c.lower() and "status" not in c.lower()))
e_c = next(c for c in g44.columns if "event" in c.lower() or "status" in c.lower())
s_c = next(c for c in g44.columns if "c1qb_tam" in c.lower() or "score" in c.lower())

# Extract patient key from Title if pattern like "patient X" or numeric prefix, else use (char_0..n + survival)
pat_keys = []
for _, r in g44.iterrows():
    m = re.search(r"(\d+)", str(r["Title"]))
    # Check if char columns have patient ID
    pat_str = None
    for c in [col for col in g44.columns if col.startswith("char_")]:
        val = str(r[c])
        if "patient" in val.lower() or "subject" in val.lower() or "case" in val.lower():
            pat_str = val
            break
    if pat_str is None:
        # In GSE4412 Freije, identical (OS_time, OS_event, age, gender) identifies paired primary/recurrent samples from same patient
        pat_str = f"{r[t_c]}_{r[e_c]}_" + "_".join([str(r[c]) for c in g44.columns if col_is_demo(c, str(r[c]))]) if False else None
    pat_keys.append(pat_str if pat_str else str(r["Title"]))

# More directly: check number of unique combinations of all char columns + survival
char_cols = [c for c in g44.columns if c.startswith("char_")]
print("Unique counts by column:")
for c in ["Title"] + char_cols:
    print(f"  {c}: {g44[c].nunique()} unique")

# Check duplicates by (OS_time, OS_event, age, sex)
# Extract patient ID from char_0..char_n or Title prefix before underscore/dash
g44["Title_base"] = g44["Title"].astype(str).str.replace(r"[_\-\s]*(rec|r\d+|prim|p\d+|a|b|2)$", "", case=False, regex=True)
print("Unique Title_base:", g44["Title_base"].nunique())
# Also check survival+demographics exact match
surv_demo_cols = [t_c, e_c] + [c for c in char_cols if any(k in str(g44[c].iloc[0]).lower() for k in ["age", "sex", "gender"])]
g44["Patient_Key_Demo"] = g44[surv_demo_cols].astype(str).agg("|".join, axis=1)
print("Unique Patient_Key_Demo (OS+Event+Age+Sex):", g44["Patient_Key_Demo"].nunique())

# Deduplicate keeping first (primary/baseline) specimen per unique patient
g44_dedup = g44.drop_duplicates(subset=["Patient_Key_Demo"], keep="first").copy()
hr_all, lo_all, hi_all, p_all, _, _, n_all, ev_all = fit_univariate_cox(g44[t_c].values, g44[e_c].values, g44[s_c].values)
hr_dd, lo_dd, hi_dd, p_dd, b_dd, se_dd, n_dd, ev_dd = fit_univariate_cox(g44_dedup[t_c].values, g44_dedup[e_c].values, g44_dedup[s_c].values)
print(f"GSE4412 All specimens (n={n_all}, events={ev_all}):      HR={hr_all:.3f} (95% CI {lo_all:.3f}-{hi_all:.3f}), P={p_all:.4g}")
print(f"GSE4412 Deduplicated  (n={n_dd}, events={ev_dd}):      HR={hr_dd:.3f} (95% CI {lo_dd:.3f}-{hi_dd:.3f}), P={p_dd:.4g}")
pd.DataFrame([
    {"Dataset": "GSE4412_All_Specimens", "n": n_all, "events": ev_all, "HR": hr_all, "CI_lo": lo_all, "CI_hi": hi_all, "p": p_all},
    {"Dataset": "GSE4412_Deduplicated_Patients", "n": n_dd, "events": ev_dd, "HR": hr_dd, "CI_lo": lo_dd, "CI_hi": hi_dd, "p": p_dd},
]).to_csv(os.path.join(OUT_DIR, "V10_GSE4412_Deduplicated_Cox.csv"), index=False)

# ==============================================================================
# 5. GSE16011 EXACT SAMPLE BREAKDOWN (276 GLIOMAS + 8 NORMAL)
# ==============================================================================
print("\n=== [5/5] GSE16011 Exact Breakdown ===")
gse16 = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE16011_grade_scores.csv"))
print("GSE16011 total rows:", len(gse16))
for c in gse16.columns:
    if gse16[c].nunique() <= 10:
        print(f"  {c} value counts:\n{gse16[c].value_counts(dropna=False).to_string()}")

print("\nDONE 24b_v10_bulk_glass_gse4412_checks.py!")
