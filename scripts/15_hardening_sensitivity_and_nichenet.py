import os
import json
import warnings
import urllib.request
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, wilcoxon, norm, chi2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings("ignore")

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR = os.path.join(BASE_DIR, "results", "12_hardening_validation")
DATA_P3 = os.path.join(BASE_DIR, "data", "external_phase3")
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

def score_z_df(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    if len(present) < 2:
        return pd.Series(np.nan, index=df.index)
    sub = df[present].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0)
    return sub.mean(axis=1)

# ==============================================================================
# MODULE 1: Dexamethasone Variance Partitioning (Delta R2) + Low-GC Stratified Check
# ==============================================================================
print("=== [1/5] Module 1: Dexamethasone Variance Partitioning & Low-GC Stratified Sensitivity ===")
tcga_mv = pd.read_csv(os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "TCGA_Dexamethasone_Hypoxia_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)

MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
common_tcga = [s for s in tcga_mv["sample"] if s in tcga_expr.columns]
tcga_mv = tcga_mv.set_index("sample").loc[common_tcga].reset_index()
mes1_present = [g for g in MES1_G if g in tcga_expr.index]
m_sub = tcga_expr.loc[mes1_present, common_tcga].values.astype(float)
m_z = (m_sub - m_sub.mean(axis=1, keepdims=True)) / (m_sub.std(axis=1, keepdims=True) + 1e-8)
tcga_mv["MES1_z"] = m_z.mean(axis=0)
tcga_mv["MES1_z"] = (tcga_mv["MES1_z"] - tcga_mv["MES1_z"].mean()) / tcga_mv["MES1_z"].std()

# Fit nested OLS models to quantify UNIQUE incremental R2 of each block
m_full = smf.ols("C1QB_TAM_score_z ~ C(Grade) + C(Mol_Subtype) + MES1_z + Hypoxia_Score_z + GC_Score_z + Age_z", data=tcga_mv).fit()
m_no_gc = smf.ols("C1QB_TAM_score_z ~ C(Grade) + C(Mol_Subtype) + MES1_z + Hypoxia_Score_z + Age_z", data=tcga_mv).fit()
m_no_mes1 = smf.ols("C1QB_TAM_score_z ~ C(Grade) + C(Mol_Subtype) + Hypoxia_Score_z + GC_Score_z + Age_z", data=tcga_mv).fit()
m_no_gi = smf.ols("C1QB_TAM_score_z ~ MES1_z + Hypoxia_Score_z + GC_Score_z + Age_z", data=tcga_mv).fit()
m_no_hyp = smf.ols("C1QB_TAM_score_z ~ C(Grade) + C(Mol_Subtype) + MES1_z + GC_Score_z + Age_z", data=tcga_mv).fit()
m_gc_only = smf.ols("C1QB_TAM_score_z ~ GC_Score_z", data=tcga_mv).fit()
m_tumor_block = smf.ols("C1QB_TAM_score_z ~ C(Grade) + C(Mol_Subtype) + MES1_z + Hypoxia_Score_z", data=tcga_mv).fit()

vp_rows = [
    {"Block": "Full Model (All Predictors)", "R2": m_full.rsquared, "Unique_Delta_R2": m_full.rsquared},
    {"Block": "Tumor-Intrinsic + MES1 + Hypoxia (Joint)", "R2": m_tumor_block.rsquared, "Unique_Delta_R2": m_full.rsquared - m_gc_only.rsquared},
    {"Block": "MES1 Malignant State (Unique)", "R2": np.nan, "Unique_Delta_R2": m_full.rsquared - m_no_mes1.rsquared},
    {"Block": "WHO Grade + IDH/1p19q (Unique)", "R2": np.nan, "Unique_Delta_R2": m_full.rsquared - m_no_gi.rsquared},
    {"Block": "Hypoxia Program (Unique)", "R2": np.nan, "Unique_Delta_R2": m_full.rsquared - m_no_hyp.rsquared},
    {"Block": "Glucocorticoid / Dex Proxy (Unique)", "R2": m_gc_only.rsquared, "Unique_Delta_R2": m_full.rsquared - m_no_gc.rsquared},
]
vp_df = pd.DataFrame(vp_rows)
vp_df.to_csv(os.path.join(OUT_DIR, "TCGA_Variance_Partitioning.csv"), index=False)
print(vp_df.round(4).to_string(index=False))

# Low-GC Bottom-50% Stratified Sensitivity across TCGA, CPTAC, GSE121810
low_gc_rows = []
# 1. TCGA Low-GC
tcga_low = tcga_mv[tcga_mv["GC_Score_z"] <= tcga_mv["GC_Score_z"].median()]
r_tl, p_tl = spearmanr(tcga_low["C1QB_TAM_score_z"], tcga_low["MES1_z"])
r_tl_no, p_tl_no = spearmanr(tcga_low["TAM_NoC1Q_Score_z"], tcga_low["MES1_z"])
low_gc_rows.append({"Cohort": "TCGA-GBMLGG (Low-GC 50%)", "n": len(tcga_low), "Pair": "C1QB+ TAM vs MES1", "r": r_tl, "p": p_tl})
low_gc_rows.append({"Cohort": "TCGA-GBMLGG (Low-GC 50%)", "n": len(tcga_low), "Pair": "No-C1Q 9g vs MES1", "r": r_tl_no, "p": p_tl_no})

# 2. CPTAC-GBM Low-GC
cptac_prot = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
cptac_mes1 = score_z_df(cptac_prot, MES1_G)
cptac_gc = score_z_df(cptac_prot, ["FKBP5", "DUSP1", "SGK1", "ERRFI1"])
cptac_df = pd.DataFrame({"C1QB": cptac_prot["C1QB"], "MES1": cptac_mes1, "GC": cptac_gc}).dropna()
cptac_low = cptac_df[cptac_df["GC"] <= cptac_df["GC"].median()]
r_cl, p_cl = spearmanr(cptac_low["C1QB"], cptac_low["MES1"])
low_gc_rows.append({"Cohort": "CPTAC-GBM Prot (Low-GC 50%)", "n": len(cptac_low), "Pair": "C1QB Prot vs MES1 Prot", "r": r_cl, "p": p_cl})

# 3. GSE121810 Low-GC
pd1_sc = pd.read_csv(os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "GSE121810_AntiPD1_Scores.csv"))
pd1_low = pd1_sc[pd1_sc["GC_Dexamethasone"] <= pd1_sc["GC_Dexamethasone"].median()]
r_pl_tim3, p_pl_tim3 = spearmanr(pd1_low["C1QB_noC1Q_9g"], pd1_low["HAVCR2_TIM3"])
r_pl_mes1, p_pl_mes1 = spearmanr(pd1_low["C1QB_noC1Q_9g"], pd1_low["MES1"])
low_gc_rows.append({"Cohort": "GSE121810 Anti-PD1 (Low-GC 50%)", "n": len(pd1_low), "Pair": "No-C1Q 9g vs TIM-3", "r": r_pl_tim3, "p": p_pl_tim3})
low_gc_rows.append({"Cohort": "GSE121810 Anti-PD1 (Low-GC 50%)", "n": len(pd1_low), "Pair": "No-C1Q 9g vs MES1", "r": r_pl_mes1, "p": p_pl_mes1})

low_gc_df = pd.DataFrame(low_gc_rows)
low_gc_df.to_csv(os.path.join(OUT_DIR, "Low_GC_Stratified_Sensitivity.csv"), index=False)
print("\nLow-GC Bottom-50% Stratified Sensitivity:")
print(low_gc_df.round(4).to_string(index=False))

# ==============================================================================
# MODULE 2: GSE121810 Partial Correlation Controlling for Total T-cell Infiltration
# ==============================================================================
print("\n=== [2/5] Module 2: GSE121810 Partial Correlation Controlling for Total T-cell Infiltration ===")
df_raw = pd.read_excel(os.path.join(DATA_P3, "GSE121810_Prins.PD1NeoAdjv.Jul2018.HUGO.PtID.xlsx"))
gene_col = df_raw.columns[0]
df_raw = df_raw.dropna(subset=[gene_col]).copy()
df_raw[gene_col] = df_raw[gene_col].astype(str).str.strip()
df_raw = df_raw.groupby(gene_col).mean()
import re
col_to_pt = {c: int(re.search(r"Pt(\d+)", str(c)).group(1)) for c in df_raw.columns if re.search(r"Pt(\d+)", str(c))}
counts = df_raw[list(col_to_pt.keys())].clip(lower=0)
log_cpm = np.log2(counts.div(counts.sum(axis=0), axis=1) * 1e6 + 1.0).T
log_cpm["pt_num"] = [col_to_pt[c] for c in log_cpm.index]
pd1_full = pd1_sc.merge(log_cpm[["pt_num", "CD3D", "CD3E", "CD8A", "CD274", "PDCD1LG2", "PDCD1", "TIGIT", "LAG3"]], on="pt_num", how="inner")
pd1_full["T_Cell_Total"] = score_z_df(pd1_full, ["CD3D", "CD3E", "CD8A"])
pd1_full["Exhaust_minus_Cytotox"] = pd1_full["T_Exhaustion"] - pd1_full["T_Cytotoxic_IFNG"]

def partial_spearman(x, y, z):
    """Exact rank-based partial Spearman correlation controlling for z (1D or 2D)."""
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
    Z = np.column_stack([np.ones(len(x)), pd.DataFrame(z).rank().values])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    res_x = rx - Z @ bx
    res_y = ry - Z @ by
    r, p = spearmanr(res_x, res_y)
    return r, p

pcorr_rows = []
for feat, lbl in [
    ("HAVCR2_TIM3", "HAVCR2 (TIM-3)"),
    ("APC_MHCII", "MHC-II / APC"),
    ("T_Exhaustion", "T-cell Exhaustion"),
    ("PDCD1LG2", "PD-L2 (PDCD1LG2)"),
    ("MES1", "MES1-like"),
    ("Exhaust_minus_Cytotox", "Exhaustion - Cytotox"),
]:
    r_raw, p_raw = spearmanr(pd1_full["C1QB_noC1Q_9g"], pd1_full[feat])
    r_part, p_part = partial_spearman(pd1_full["C1QB_noC1Q_9g"].values, pd1_full[feat].values, pd1_full[["T_Cell_Total"]].values)
    r_part_gc, p_part_gc = partial_spearman(pd1_full["C1QB_noC1Q_9g"].values, pd1_full[feat].values, pd1_full[["T_Cell_Total", "GC_Dexamethasone"]].values)
    pcorr_rows.append({
        "Feature": lbl, "Raw_r": r_raw, "Raw_p": p_raw,
        "Partial_r_ctrl_Tcell": r_part, "Partial_p_ctrl_Tcell": p_part,
        "Partial_r_ctrl_Tcell_GC": r_part_gc, "Partial_p_ctrl_Tcell_GC": p_part_gc
    })
pcorr_df = pd.DataFrame(pcorr_rows)
pcorr_df.to_csv(os.path.join(OUT_DIR, "GSE121810_Partial_Correlations.csv"), index=False)
print(pcorr_df.round(4).to_string(index=False))

# ==============================================================================
# MODULE 3: GLASS Longitudinal Paired Primary -> Recurrent Glioma (difg_glass_2019)
# ==============================================================================
print("\n=== [3/5] Module 3: GLASS Longitudinal Paired Primary -> Recurrent Glioma (difg_glass_2019) ===")
glass_ok = False
glass_pairs_df = pd.DataFrame()
try:
    g_samples = pd.DataFrame(api_get("https://www.cbioportal.org/api/studies/difg_glass_2019/samples"))
    g_clin_smp = pd.DataFrame(api_get("https://www.cbioportal.org/api/studies/difg_glass_2019/clinical-data?clinicalDataType=SAMPLE"))
    g_clin_pat = pd.DataFrame(api_get("https://www.cbioportal.org/api/studies/difg_glass_2019/clinical-data?clinicalDataType=PATIENT"))
    smp_piv = g_clin_smp.pivot(index="sampleId", columns="clinicalAttributeId", values="value")
    pat_piv = g_clin_pat.pivot(index="patientId", columns="clinicalAttributeId", values="value")
    g_meta = g_samples[["sampleId", "patientId", "sampleType"]].merge(smp_piv, on="sampleId", how="left").merge(pat_piv, on="patientId", how="left")

    # Fetch RNA-seq for our core signature panel
    GLASS_GENES = sorted(set(
        ["C1QB", "C1QA", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB",
         "HAVCR2", "PDCD1", "LAG3", "TIGIT", "FKBP5", "TSC22D3", "DUSP1", "SGK1", "VEGFA", "LDHA", "HILPDA", "ADM", "BNIP3"] + MES1_G
    ))
    genes_resp = api_post("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", GLASS_GENES)
    e2s = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes_resp}
    mol = api_post(
        "https://www.cbioportal.org/api/molecular-profiles/difg_glass_2019_rna_seq_mrna/molecular-data/fetch",
        {"sampleIds": g_meta["sampleId"].tolist(), "entrezGeneIds": list(e2s.keys())}
    )
    mdf = pd.DataFrame(mol)
    if len(mdf) > 0:
        mdf["gene"] = mdf["entrezGeneId"].map(e2s)
        g_expr = mdf.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
        if g_expr.max().max() > 50:
            g_expr = np.log2(g_expr.clip(lower=0) + 1.0)
        g_meta_rna = g_meta[g_meta["sampleId"].isin(g_expr.index)].copy()
        # Identify strictly disjoint Primary (-TP) vs Recurrent (-R1/-R2/-R3) samples per patient
        g_meta_rna["is_primary"] = g_meta_rna["sampleId"].str.contains(r"-TP\b|-TP-", case=False, regex=True)
        g_meta_rna["is_recurrent"] = g_meta_rna["sampleId"].str.contains(r"-R\d", case=False, regex=True)

        # Score each sample
        g_sc = pd.DataFrame(index=g_expr.index)
        g_sc["C1QB"] = g_expr["C1QB"] if "C1QB" in g_expr.columns else np.nan
        g_sc["C1QB_TAM_12g"] = score_z_df(g_expr, ["C1QB", "C1QA", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"])
        g_sc["C1QB_noC1Q_9g"] = score_z_df(g_expr, ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"])
        g_sc["MES1"] = score_z_df(g_expr, MES1_G)
        g_sc["Hypoxia"] = score_z_df(g_expr, ["VEGFA", "LDHA", "HILPDA", "ADM", "BNIP3"])
        g_sc["GC_Dex"] = score_z_df(g_expr, ["FKBP5", "TSC22D3", "DUSP1", "SGK1"])
        g_sc["HAVCR2"] = g_expr["HAVCR2"] if "HAVCR2" in g_expr.columns else np.nan

        g_merged = g_meta_rna.merge(g_sc, left_on="sampleId", right_index=True)
        pair_rows = []
        for pid, grp in g_merged.groupby("patientId"):
            pr = grp[grp["is_primary"]]
            rc = grp[grp["is_recurrent"]].sort_values("sampleId")
            if len(pr) >= 1 and len(rc) >= 1:
                p_row = pr.iloc[0]
                r_row = rc.iloc[0]
                row_d = {"patientId": pid, "primary_id": p_row["sampleId"], "recurrent_id": r_row["sampleId"]}
                for col in ["C1QB", "C1QB_TAM_12g", "C1QB_noC1Q_9g", "MES1", "Hypoxia", "GC_Dex", "HAVCR2"]:
                    row_d[f"{col}_P"] = p_row[col]
                    row_d[f"{col}_R"] = r_row[col]
                    row_d[f"d_{col}"] = r_row[col] - p_row[col]
                pair_rows.append(row_d)
        glass_pairs_df = pd.DataFrame(pair_rows)
        if len(glass_pairs_df) >= 10:
            glass_ok = True
            glass_pairs_df.to_csv(os.path.join(OUT_DIR, "GLASS_Paired_Primary_Recurrent.csv"), index=False)
            print(f"GLASS paired primary->recurrent patients with RNA-seq: n = {len(glass_pairs_df)}")
            for col in ["C1QB", "C1QB_TAM_12g", "C1QB_noC1Q_9g", "MES1", "HAVCR2"]:
                sub_p = glass_pairs_df[[f"{col}_P", f"{col}_R"]].dropna()
                w_stat, w_p = wilcoxon(sub_p[f"{col}_R"], sub_p[f"{col}_P"])
                print(f"  Paired Wilcoxon {col:14s}: median P={sub_p[f'{col}_P'].median():.3f} -> R={sub_p[f'{col}_R'].median():.3f} (P={w_p:.4g})")
            r_d_mes1, p_d_mes1 = spearmanr(glass_pairs_df["d_C1QB_noC1Q_9g"], glass_pairs_df["d_MES1"], nan_policy="omit")
            r_d_tim3, p_d_tim3 = spearmanr(glass_pairs_df["d_C1QB_noC1Q_9g"], glass_pairs_df["d_HAVCR2"], nan_policy="omit")
            r_d_gc, p_d_gc = spearmanr(glass_pairs_df["d_C1QB_noC1Q_9g"], glass_pairs_df["d_GC_Dex"], nan_policy="omit")
            print(f"  Within-patient longitudinal evolution (n={len(glass_pairs_df)} pairs):")
            print(f"    Delta C1QB_noC1Q_9g vs Delta MES1:   r = {r_d_mes1:.3f} (P = {p_d_mes1:.3e})")
            print(f"    Delta C1QB_noC1Q_9g vs Delta HAVCR2: r = {r_d_tim3:.3f} (P = {p_d_tim3:.3e})")
            print(f"    Delta C1QB_noC1Q_9g vs Delta GC_Dex: r = {r_d_gc:.3f} (P = {p_d_gc:.3e})")
except Exception as e:
    print("GLASS check note:", e)

# ==============================================================================
# MODULE 4: Bidirectional C1QB+ TAM <-> MES1 L-R-TF-Target Circuit (LIANA + CollecTRI)
# ==============================================================================
print("\n=== [4/5] Module 4: Bidirectional C1QB+ TAM <-> MES1 L-R-TF-Target Circuit ===")
liana = pd.read_csv(os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "LIANA_GBM_TME_consensus.csv"))
tam_types = ["TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67"]

# Direction A: C1QB+ TAM -> Glioma (top consensus ligand-receptor pairs)
dir_a = liana[(liana["source"].isin(tam_types)) & (liana["target"] == "Glioma")].copy()
dir_a["score"] = -np.log10(dir_a["magnitude_rank"].clip(lower=1e-6))
top_a = dir_a.groupby(["ligand_complex", "receptor_complex"]).agg(
    mean_score=("score", "mean"), n_tam_subtypes=("source", "nunique"), min_rank=("magnitude_rank", "min")
).reset_index().sort_values("mean_score", ascending=False).head(12)
top_a["direction"] = "TAM -> Glioma/MES1"

# Direction B: Glioma -> C1QB+ TAM
dir_b = liana[(liana["source"] == "Glioma") & (liana["target"].isin(tam_types))].copy()
dir_b["score"] = -np.log10(dir_b["magnitude_rank"].clip(lower=1e-6))
top_b = dir_b.groupby(["ligand_complex", "receptor_complex"]).agg(
    mean_score=("score", "mean"), n_tam_subtypes=("target", "nunique"), min_rank=("magnitude_rank", "min")
).reset_index().sort_values("mean_score", ascending=False).head(12)
top_b["direction"] = "Glioma/MES1 -> TAM"

bidir_df = pd.concat([top_a, top_b], ignore_index=True)
bidir_df.to_csv(os.path.join(OUT_DIR, "Bidirectional_TAM_Glioma_LR_Circuit.csv"), index=False)
print("Top Bidirectional TAM <-> Glioma LIANA Axes:")
print(bidir_df[["direction", "ligand_complex", "receptor_complex", "mean_score", "n_tam_subtypes"]].head(16).round(3).to_string(index=False))

# ==============================================================================
# MODULE 5: Pan-Glioma vs Pure-GBM Stratified Survival Meta-Analysis
# ==============================================================================
print("\n=== [5/5] Module 5: Stratified Survival Meta-Analysis (Pan-Glioma vs Pure GBM) ===")
# Use lifelines if available, else fast exact univariate Cox via scipy.optimize
from scipy.optimize import minimize

def fit_univariate_cox(times, events, x):
    """Exact Breslow partial-likelihood univariate Cox PH (returns HR, lo95, hi95, p, logHR, se)."""
    mask = np.isfinite(times) & np.isfinite(events) & np.isfinite(x) & (times > 0)
    t = times[mask].astype(float)
    e = events[mask].astype(int)
    xv = x[mask].astype(float)
    xv = (xv - xv.mean()) / (xv.std() + 1e-8)

    order = np.argsort(-t)
    t, e, xv = t[order], e[order], xv[order]

    def neg_ll(beta):
        b = beta[0]
        exp_bx = np.exp(np.clip(b * xv, -20, 20))
        risk_sum = np.cumsum(exp_bx)
        ll = np.sum(e * (b * xv - np.log(risk_sum + 1e-12)))
        return -ll

    res = minimize(neg_ll, x0=[0.0], method="BFGS")
    b = res.x[0]
    # Exact second derivative (Fisher information)
    exp_bx = np.exp(np.clip(b * xv, -20, 20))
    s0 = np.cumsum(exp_bx)
    s1 = np.cumsum(xv * exp_bx)
    s2 = np.cumsum((xv ** 2) * exp_bx)
    info = np.sum(e * (s2 / s0 - (s1 / s0) ** 2))
    se = 1.0 / np.sqrt(max(info, 1e-12))
    z = b / se
    p = 2.0 * (1.0 - norm.cdf(abs(z)))
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), p, b, se, len(t), int(e.sum())

meta_rows = []
# 1. TCGA-GBMLGG (Pan-glioma & IDHwt GBM)
tcga_all = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "TCGA_GBMLGG_clinical_scores.csv"))
hr, lo, hi, p, b, se, n, ev = fit_univariate_cox(tcga_all["OS.time"].values, tcga_all["OS"].values, tcga_all["C1QB_TAM_score"].values)
meta_rows.append({"Cohort": "TCGA-GBMLGG (Pan-Glioma)", "Stratum": "Pan-Glioma", "n": n, "events": ev, "HR": hr, "CI_lo": lo, "CI_hi": hi, "p": p, "logHR": b, "se": se})

tcga_gbm = tcga_all[tcga_all["Grade"] == "WHO IV (GBM)"]
hr, lo, hi, p, b, se, n, ev = fit_univariate_cox(tcga_gbm["OS.time"].values, tcga_gbm["OS"].values, tcga_gbm["C1QB_TAM_score"].values)
meta_rows.append({"Cohort": "TCGA-GBM (WHO IV only)", "Stratum": "Pure GBM", "n": n, "events": ev, "HR": hr, "CI_lo": lo, "CI_hi": hi, "p": p, "logHR": b, "se": se})

# 2. Freije GSE4412 (HGG WHO III-IV)
gse4412 = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE4412_HGG_survival_scores.csv"))
t_col = next(c for c in gse4412.columns if "time" in c.lower() or "os" in c.lower() and "event" not in c.lower() and "status" not in c.lower())
e_col = next(c for c in gse4412.columns if "event" in c.lower() or "status" in c.lower())
s_col = next(c for c in gse4412.columns if "c1qb_tam" in c.lower() or "score" in c.lower())
hr, lo, hi, p, b, se, n, ev = fit_univariate_cox(gse4412[t_col].values, gse4412[e_col].values, gse4412[s_col].values)
meta_rows.append({"Cohort": "Freije GSE4412 (HGG III-IV)", "Stratum": "Pan-Glioma", "n": n, "events": ev, "HR": hr, "CI_lo": lo, "CI_hi": hi, "p": p, "logHR": b, "se": se})

# 3. Murat GSE7696 (Pure GBM)
gse7696 = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE7696_GBM_survival_scores.csv"))
t_col7 = next(c for c in gse7696.columns if "time" in c.lower() or "os" in c.lower() and "event" not in c.lower() and "status" not in c.lower())
e_col7 = next(c for c in gse7696.columns if "event" in c.lower() or "status" in c.lower())
s_col7 = next(c for c in gse7696.columns if "c1qb_tam" in c.lower() or "score" in c.lower())
hr, lo, hi, p, b, se, n, ev = fit_univariate_cox(gse7696[t_col7].values, gse7696[e_col7].values, gse7696[s_col7].values)
meta_rows.append({"Cohort": "Murat GSE7696 (Pure GBM)", "Stratum": "Pure GBM", "n": n, "events": ev, "HR": hr, "CI_lo": lo, "CI_hi": hi, "p": p, "logHR": b, "se": se})

# 4. CPTAC-GBM (Pure GBM LC-MS/MS Proteomics)
cptac_clin = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_clinical.csv")).set_index("sampleId")
cptac_clin["OS_event"] = (cptac_clin["VITAL_STATUS"].astype(str).str.upper() == "DECEASED").astype(int)
cptac_clin["OS_days"] = np.where(
    cptac_clin["OS_event"] == 1,
    pd.to_numeric(cptac_clin["PATH_DIAG_TO_DEATH_DAYS"], errors="coerce"),
    pd.to_numeric(cptac_clin["PATH_DIAG_TO_LAST_CONTACT_DAYS"], errors="coerce")
)
cptac_tam_prot = score_z_df(cptac_prot, ["C1QB", "C1QA", "C1QC", "C3", "CD163", "APOE", "SPP1", "CD74", "GPNMB", "ITGAM"])
cptac_m = cptac_clin[["OS_days", "OS_event"]].join(cptac_tam_prot.rename("TAM_Prot")).dropna()
hr, lo, hi, p, b, se, n, ev = fit_univariate_cox(cptac_m["OS_days"].values, cptac_m["OS_event"].values, cptac_m["TAM_Prot"].values)
meta_rows.append({"Cohort": "CPTAC-GBM (Pure GBM Prot)", "Stratum": "Pure GBM", "n": n, "events": ev, "HR": hr, "CI_lo": lo, "CI_hi": hi, "p": p, "logHR": b, "se": se})

# Inverse-variance pooled Pure GBM meta-effect
pure_gbm = pd.DataFrame([r for r in meta_rows if r["Stratum"] == "Pure GBM"])
w_iv = 1.0 / (pure_gbm["se"].values ** 2)
b_pool = np.sum(w_iv * pure_gbm["logHR"].values) / np.sum(w_iv)
se_pool = np.sqrt(1.0 / np.sum(w_iv))
p_pool = 2.0 * (1.0 - norm.cdf(abs(b_pool / se_pool)))
meta_rows.append({
    "Cohort": "Pooled Pure-GBM (IV Meta)", "Stratum": "Pooled_GBM",
    "n": int(pure_gbm["n"].sum()), "events": int(pure_gbm["events"].sum()),
    "HR": np.exp(b_pool), "CI_lo": np.exp(b_pool - 1.96 * se_pool), "CI_hi": np.exp(b_pool + 1.96 * se_pool),
    "p": p_pool, "logHR": b_pool, "se": se_pool
})

meta_df = pd.DataFrame(meta_rows)
meta_df.to_csv(os.path.join(OUT_DIR, "Stratified_Cox_Meta_Analysis.csv"), index=False)
print(meta_df[["Cohort", "n", "events", "HR", "CI_lo", "CI_hi", "p"]].round(4).to_string(index=False))

# ==============================================================================
# PLOTTING: 6-Panel Publication-Grade Hardening Figure
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 0.85
plt.rcParams["xtick.labelsize"] = 8.4
plt.rcParams["ytick.labelsize"] = 8.4

fig = plt.figure(figsize=(19.0, 11.4), dpi=300)
gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.50, hspace=0.42, left=0.115, right=0.975, top=0.935, bottom=0.075)

# --- Panel A: TCGA-GBMLGG Variance Partitioning (Unique Delta R2) ---
axA = fig.add_subplot(gs[0, 0])
vp_plot = vp_df.iloc[1:].copy().sort_values("Unique_Delta_R2", ascending=True)
vp_lbls = [b.replace(" (Unique)", "").replace("Tumor-Intrinsic + MES1 + Hypoxia (Joint)", "Tumor + MES1 + Hypoxia\n(Joint)") for b in vp_plot["Block"]]
vp_cols = ["#95A5A6" if "Glucocorticoid" in b else ("#C0392B" if "Joint" in b else "#2980B9") for b in vp_plot["Block"]]
barsA = axA.barh(vp_lbls, vp_plot["Unique_Delta_R2"].values * 100, color=vp_cols, height=0.62, edgecolor="black", linewidth=0.5)
for b_i, val in enumerate(vp_plot["Unique_Delta_R2"].values * 100):
    axA.text(val + 0.8, b_i, f"{val:.1f}%", va="center", fontsize=8.2, fontweight="bold")
axA.set_xlim(0, max(vp_plot["Unique_Delta_R2"].values * 100) + 12)
axA.set_xlabel("Incremental Variance Explained (ΔR², %)", fontsize=9.2, fontweight="bold")
axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)

# --- Panel B: Low-GC Bottom-50% Stratified Sensitivity Check ---
axB = fig.add_subplot(gs[0, 1])
lg_lbls = [f"{r['Cohort'].split(' (')[0]}\n({r['Pair']})" for _, r in low_gc_df.iterrows()]
y_b = np.arange(len(low_gc_df))[::-1]
axB.barh(y_b, low_gc_df["r"].values, height=0.58, color="#1F77B4", edgecolor="black", linewidth=0.5)
for i, (_, r) in enumerate(low_gc_df.iterrows()):
    star = "***" if r["p"] < 0.001 else ("**" if r["p"] < 0.01 else ("*" if r["p"] < 0.05 else "ns"))
    axB.text(r["r"] + 0.02, y_b[i], f"r={r['r']:.2f} ({star}, n={int(r['n'])})", va="center", fontsize=8.0, fontweight="bold")
axB.set_yticks(y_b)
axB.set_yticklabels(lg_lbls, fontsize=8.0)
axB.set_xlim(0, 1.18)
axB.set_xlabel("Spearman Correlation (r) in Low-GC 50% Patients", fontsize=9.2, fontweight="bold")
axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)

# --- Panel C: GSE121810 Partial Correlation Controlling for T-cell Infiltration & GC ---
axC = fig.add_subplot(gs[0, 2])
y_c = np.arange(len(pcorr_df))[::-1]
axC.barh(y_c + 0.18, pcorr_df["Raw_r"].values, height=0.33, color="#BDC3C7", edgecolor="black", linewidth=0.4, label="Raw Spearman r")
axC.barh(y_c - 0.18, pcorr_df["Partial_r_ctrl_Tcell_GC"].values, height=0.33, color="#C0392B", edgecolor="black", linewidth=0.5, label="Partial r (ctrl T-cell + GC)")
axC.axvline(0, ls="--", lw=0.9, color="#555555")
for i, (_, r) in enumerate(pcorr_df.iterrows()):
    pv = r["Partial_p_ctrl_Tcell_GC"]
    star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else "ns"))
    x_pos = max(r["Partial_r_ctrl_Tcell_GC"], 0) + 0.025
    axC.text(x_pos, y_c[i] - 0.18, f"{r['Partial_r_ctrl_Tcell_GC']:.2f} ({star})", va="center", fontsize=7.8, fontweight="bold" if pv < 0.05 else "normal")
axC.set_yticks(y_c)
axC.set_yticklabels(pcorr_df["Feature"].values, fontsize=8.2)
axC.set_xlim(-0.25, 1.15)
axC.set_xlabel("Correlation with No-C1Q 9g TAM Score", fontsize=9.2, fontweight="bold")
axC.set_title("C", loc="left", fontsize=14, fontweight="bold", pad=6)
axC.legend(frameon=True, facecolor="white", fontsize=7.6, loc="lower right")
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)

# --- Panel D: GLASS Longitudinal Paired Primary -> Recurrent Evolution ---
axD = fig.add_subplot(gs[1, 0])
if glass_ok and len(glass_pairs_df) >= 10:
    valid_g = glass_pairs_df[["d_C1QB_noC1Q_9g", "d_MES1", "d_HAVCR2"]].dropna()
    r_dm, p_dm = spearmanr(valid_g["d_C1QB_noC1Q_9g"], valid_g["d_MES1"])
    r_dh, p_dh = spearmanr(valid_g["d_C1QB_noC1Q_9g"], valid_g["d_HAVCR2"])
    sns.regplot(x="d_C1QB_noC1Q_9g", y="d_MES1", data=valid_g,
                scatter_kws={"s": 28, "alpha": 0.78, "color": "#C0392B"}, line_kws={"color": "#7B241C", "lw": 2.0},
                ax=axD, label=f"ΔMES1 (r={r_dm:.2f}, P={p_dm:.1e})")
    sns.regplot(x="d_C1QB_noC1Q_9g", y="d_HAVCR2", data=valid_g,
                scatter_kws={"s": 24, "alpha": 0.55, "color": "#2980B9"}, line_kws={"color": "#154360", "lw": 1.8, "ls": "--"},
                ax=axD, label=f"ΔHAVCR2/TIM-3 (r={r_dh:.2f}, P={p_dh:.1e})")
    axD.axhline(0, ls=":", lw=0.8, color="#666666")
    axD.axvline(0, ls=":", lw=0.8, color="#666666")
    axD.set_xlabel("Within-Patient ΔC1QB+ TAM (Recurrent − Primary)", fontsize=9.0, fontweight="bold")
    axD.set_ylabel("Within-Patient ΔState / ΔTIM-3", fontsize=9.0, fontweight="bold")
    axD.set_title("D", loc="left", fontsize=14, fontweight="bold", pad=6)
    axD.legend(frameon=True, facecolor="white", fontsize=7.8, loc="upper left")
else:
    axD.text(0.5, 0.5, "GLASS paired RNA unavailable", ha="center", va="center", transform=axD.transAxes)
axD.spines["top"].set_visible(False)
axD.spines["right"].set_visible(False)

# --- Panel E: Bidirectional C1QB+ TAM <-> Glioma/MES1 Consensus L-R Circuit ---
axE = fig.add_subplot(gs[1, 1])
top_bi = pd.concat([top_a.head(6), top_b.head(6)], ignore_index=True)
top_bi["pair"] = top_bi["ligand_complex"] + " → " + top_bi["receptor_complex"]
top_bi = top_bi.iloc[::-1].reset_index(drop=True)
cols_e = ["#C0392B" if "TAM ->" in d else "#2980B9" for d in top_bi["direction"]]
axE.barh(np.arange(len(top_bi)), top_bi["mean_score"].values, color=cols_e, height=0.68, edgecolor="black", linewidth=0.45)
axE.set_yticks(np.arange(len(top_bi)))
axE.set_yticklabels(top_bi["pair"].values, fontsize=7.9)
axE.set_xlabel("LIANA Consensus Strength (-log10 Magnitude Rank)", fontsize=8.8, fontweight="bold")
axE.set_title("E", loc="left", fontsize=14, fontweight="bold", pad=6)
from matplotlib.patches import Patch
axE.legend(handles=[Patch(facecolor="#C0392B", label="TAM → Glioma"), Patch(facecolor="#2980B9", label="Glioma → TAM")],
           frameon=True, facecolor="white", fontsize=7.8, loc="upper right")
axE.spines["top"].set_visible(False)
axE.spines["right"].set_visible(False)

# --- Panel F: Pan-Glioma vs Pure-GBM Stratified Survival Meta-Analysis Forest Plot ---
axF = fig.add_subplot(gs[1, 2])
y_f = np.arange(len(meta_df))[::-1]
for i, (_, r) in enumerate(meta_df.iterrows()):
    col = "#C0392B" if r["Stratum"] == "Pan-Glioma" else ("#1F2937" if r["Stratum"] == "Pooled_GBM" else "#2980B9")
    mk = "D" if r["Stratum"] == "Pooled_GBM" else "o"
    axF.errorbar(r["HR"], y_f[i], xerr=[[r["HR"] - r["CI_lo"]], [r["CI_hi"] - r["HR"]]],
                 fmt=mk, color=col, ecolor=col, elinewidth=1.6, capsize=3.5, markersize=6.5)
    p_str = "P<1e-16" if r["p"] < 1e-16 else (f"P={r['p']:.1e}" if r["p"] < 0.001 else f"P={r['p']:.3f}")
    axF.text(r["CI_hi"] + 0.06, y_f[i], f"HR={r['HR']:.2f} ({p_str})", va="center", fontsize=7.8,
             fontweight="bold" if r["p"] < 0.05 else "normal")
axF.axvline(1.0, ls="--", lw=0.9, color="#555555")
axF.set_yticks(y_f)
axF.set_yticklabels([f"{r['Cohort']} (n={int(r['n'])})" for _, r in meta_df.iterrows()], fontsize=8.0)
axF.set_xlim(0.5, max(meta_df["CI_hi"].max() + 0.85, 2.8))
axF.set_xlabel("Hazard Ratio per 1-SD C1QB+ TAM Score (95% CI)", fontsize=8.8, fontweight="bold")
axF.set_title("F", loc="left", fontsize=14, fontweight="bold", pad=6)
axF.spines["top"].set_visible(False)
axF.spines["right"].set_visible(False)

png_out = os.path.join(OUT_DIR, "Fig_Hardening_Mechanistic_and_Sensitivity.png")
pdf_out = os.path.join(OUT_DIR, "Fig_Hardening_Mechanistic_and_Sensitivity.pdf")
fig.savefig(png_out, dpi=300)
fig.savefig(pdf_out)
plt.close(fig)
print(f"\nSaved hardening figure to:\n  {png_out}\n  {pdf_out}")
print("ALL HARDENING MODULES COMPLETED!")
