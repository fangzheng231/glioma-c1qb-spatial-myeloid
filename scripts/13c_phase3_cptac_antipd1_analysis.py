import os
import gzip
import re
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, chi2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings("ignore")

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
DATA_DIR = os.path.join(BASE_DIR, "data", "external_phase3")
OUT_DIR = os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy")
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# 1. CPTAC-GBM PROTEOMICS + MATCHED RNA-SEQ (n = 99 GBM)
# ==============================================================================
print("=== [1/2] Analyzing CPTAC-GBM Proteomics & Matched RNA-seq (n = 99) ===")
clin = pd.read_csv(os.path.join(DATA_DIR, "CPTAC_GBM_clinical.csv")).set_index("sampleId")
prot = pd.read_csv(os.path.join(DATA_DIR, "CPTAC_GBM_protein_panel.csv"), index_col=0)
mrna = pd.read_csv(os.path.join(DATA_DIR, "CPTAC_GBM_mrna_panel.csv"), index_col=0)

# Log2-transform FPKM-UQ mRNA if raw scale
if mrna.max().max() > 50:
    mrna_log = np.log2(mrna.clip(lower=0) + 1.0)
else:
    mrna_log = mrna.copy()

common_samples = sorted(set(clin.index) & set(prot.index) & set(mrna_log.index))
clin = clin.loc[common_samples].copy()
prot = prot.loc[common_samples].copy()
mrna_log = mrna_log.loc[common_samples].copy()
print(f"CPTAC matched samples: n = {len(common_samples)} | proteins = {prot.shape[1]} | mRNAs = {mrna_log.shape[1]}")

# 1A. Protein-RNA concordance for key funnel + complement + TAM markers
key_genes = ["C1QB", "C1QA", "C1QC", "C3", "CD163", "APOE", "TREM2", "SPP1", "ITGAM", "ITGB2", "TYMP", "APOC1", "SERPINA1", "LYZ", "CD74", "GPNMB"]
conc_rows = []
for g in key_genes:
    if g in prot.columns and g in mrna_log.columns:
        valid = prot[g].notna() & mrna_log[g].notna()
        n_v = int(valid.sum())
        if n_v >= 20:
            r, p = spearmanr(prot.loc[valid, g], mrna_log.loc[valid, g])
            conc_rows.append({"gene": g, "n_valid": n_v, "spearman_r": r, "pvalue": p,
                              "in_7funnel": g in ["C1QB", "C1QC", "APOC1", "TYMP", "SERPINA1", "LYZ", "ITGAM"]})
conc_df = pd.DataFrame(conc_rows).sort_values("spearman_r", ascending=False)
conc_df.to_csv(os.path.join(OUT_DIR, "CPTAC_Protein_RNA_Concordance.csv"), index=False)
print("\nCPTAC Protein-RNA Concordance:")
print(conc_df.to_string(index=False))

# 1B. Protein-level signature scores (z-scored across tumors)
def score_z(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    if len(present) < 2:
        return pd.Series(np.nan, index=df.index), present
    sub = df[present].apply(lambda col: (col - col.mean()) / col.std(), axis=0)
    return sub.mean(axis=1), present

SIGS_CPTAC = {
    "Complement_Prot": ["C1QA", "C1QB", "C1QC", "C3"],
    "TAM_noC1Q_Prot": ["C3", "APOE", "CD163", "SPP1", "CD74", "GPNMB", "ITGAM", "ITGB2", "TYMP", "LYZ"],
    "MES1_Prot": ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3", "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"],
    "MES2_Prot": ["NDRG1", "ENO2", "AKAP12", "SQSTM1", "LDHA", "BNIP3", "VEGFA", "ENO1", "PGK1", "SLC2A1", "P4HA1", "CA9", "HK2", "PDK1"],
    "AC_Prot": ["CST3", "S100B", "SLC1A3", "HOPX", "MT3", "SPARCL1", "MLC1", "GFAP", "FABP7", "BCAN", "SPARC", "AQP4", "PTPRZ1", "CLU", "ATP1A2", "ALDOC", "GJA1", "NDRG2"],
    "OPC_Prot": ["PLP1", "OLIG1", "OLIG2", "OMG", "APOD", "SIRT2", "TNR", "THY1", "VCAN", "CNP", "PDGFRA", "CSPG4", "SOX10"],
    "NPC_Prot": ["SOX4", "TUBB3", "HES6", "CD24", "STMN1", "STMN2", "DCX", "MLLT11", "SOX11", "MAP2", "TUBA1A", "SYT1"],
    "GC_Prot": ["FKBP5", "DUSP1", "SGK1", "ERRFI1"],
}

prot_scores = pd.DataFrame(index=prot.index)
prot_scores["C1QB_Prot"] = prot["C1QB"]
for sname, glist in SIGS_CPTAC.items():
    sc_s, used = score_z(prot, glist)
    prot_scores[sname] = sc_s
    print(f"  CPTAC Protein score {sname:16s}: {len(used):2d} proteins")

# Correlations at PROTEIN level
prot_corr_rows = []
for target in ["C1QB_Prot", "Complement_Prot", "TAM_noC1Q_Prot"]:
    for feat in ["MES1_Prot", "MES2_Prot", "AC_Prot", "OPC_Prot", "NPC_Prot", "GC_Prot"]:
        valid = prot_scores[target].notna() & prot_scores[feat].notna()
        r, p = spearmanr(prot_scores.loc[valid, target], prot_scores.loc[valid, feat])
        prot_corr_rows.append({"target": target, "feature": feat, "n": int(valid.sum()), "spearman_r": r, "pvalue": p})
prot_corr_df = pd.DataFrame(prot_corr_rows)
prot_corr_df.to_csv(os.path.join(OUT_DIR, "CPTAC_Protein_State_Correlations.csv"), index=False)
print("\nCPTAC Protein-Level Correlations with Neftel States:")
print(prot_corr_df[prot_corr_df["target"] == "C1QB_Prot"].to_string(index=False))

# 1C. CPTAC Survival Analysis (OS from PATH_DIAG_TO_DEATH_DAYS / PATH_DIAG_TO_LAST_CONTACT_DAYS)
clin["OS_event"] = (clin["VITAL_STATUS"].astype(str).str.upper() == "DECEASED").astype(int)
clin["OS_days"] = np.where(
    clin["OS_event"] == 1,
    pd.to_numeric(clin["PATH_DIAG_TO_DEATH_DAYS"], errors="coerce"),
    pd.to_numeric(clin["PATH_DIAG_TO_LAST_CONTACT_DAYS"], errors="coerce")
)
clin["OS_months"] = clin["OS_days"] / 30.4375
surv_df = clin[["OS_months", "OS_event", "AGE", "SEX"]].join(prot_scores).dropna(subset=["OS_months", "C1QB_Prot"])
surv_df = surv_df[surv_df["OS_months"] > 0].copy()

def kaplan_meier_and_logrank(times, events, groups):
    """Exact Kaplan-Meier curve & Mantel-Cox log-rank test (0 vs 1)."""
    t_unique = np.sort(np.unique(times[events == 1]))
    O1 = E1 = V1 = 0.0
    for t in t_unique:
        at_risk_0 = np.sum((times >= t) & (groups == 0))
        at_risk_1 = np.sum((times >= t) & (groups == 1))
        n_risk = at_risk_0 + at_risk_1
        if n_risk <= 1:
            continue
        d0 = np.sum((times == t) & (events == 1) & (groups == 0))
        d1 = np.sum((times == t) & (events == 1) & (groups == 1))
        d = d0 + d1
        e1 = d * (at_risk_1 / n_risk)
        v1 = (at_risk_0 * at_risk_1 * d * (n_risk - d)) / (n_risk**2 * (n_risk - 1))
        O1 += d1
        E1 += e1
        V1 += v1
    stat = ((O1 - E1) ** 2) / V1 if V1 > 0 else 0.0
    pval = 1.0 - chi2.cdf(stat, df=1)

    curves = {}
    for g in [0, 1]:
        tg = times[groups == g]
        eg = events[groups == g]
        order = np.argsort(tg)
        tg, eg = tg[order], eg[order]
        uniq_t = np.unique(tg)
        s_t = [0.0]
        s_p = [1.0]
        cur = 1.0
        for ut in uniq_t:
            nr = np.sum(tg >= ut)
            nd = np.sum((tg == ut) & (eg == 1))
            if nr > 0:
                cur *= (1.0 - nd / nr)
            s_t.append(ut)
            s_p.append(cur)
        curves[g] = (np.array(s_t), np.array(s_p))
    return curves, stat, pval

med_c1qb = surv_df["C1QB_Prot"].median()
surv_df["C1QB_high"] = (surv_df["C1QB_Prot"] >= med_c1qb).astype(int)
km_curves, lr_stat, lr_p = kaplan_meier_and_logrank(
    surv_df["OS_months"].values, surv_df["OS_event"].values, surv_df["C1QB_high"].values
)
med_os_hi = surv_df.loc[surv_df["C1QB_high"] == 1, "OS_months"].median()
med_os_lo = surv_df.loc[surv_df["C1QB_high"] == 0, "OS_months"].median()
print(f"\nCPTAC-GBM OS (n={len(surv_df)}, events={int(surv_df['OS_event'].sum())}): "
      f"C1QB_high median OS={med_os_hi:.1f}m vs C1QB_low={med_os_lo:.1f}m, log-rank P={lr_p:.4f}")

# ==============================================================================
# 2. GSE121810 REAL GBM ANTI-PD-1 IMMUNOTHERAPY COHORT (n = 29)
# ==============================================================================
print("\n=== [2/2] Analyzing GSE121810 Real GBM Anti-PD-1 Cohort (n = 29) ===")
mat_path = os.path.join(DATA_DIR, "GSE121810_series_matrix.txt.gz")
titles, gsms, therapies = [], [], []
with gzip.open(mat_path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1") and "therapy:" in line:
            therapies = [x.strip('"').replace("therapy: ", "") for x in line.strip().split("\t")[1:]]

gse_meta = pd.DataFrame({"title": titles, "gsm": gsms, "therapy": therapies})
gse_meta["pt_num"] = gse_meta["title"].str.extract(r"Patient\s+(\d+)").astype(int)
gse_meta["arm"] = np.where(gse_meta["therapy"].str.contains("neoadjuvant", case=False), "Neoadjuvant", "Adjuvant")
print("GSE121810 arm counts:\n", gse_meta["arm"].value_counts().to_string())

df_raw = pd.read_excel(os.path.join(DATA_DIR, "GSE121810_Prins.PD1NeoAdjv.Jul2018.HUGO.PtID.xlsx"))
gene_col = df_raw.columns[0]
df_raw = df_raw.dropna(subset=[gene_col]).copy()
df_raw[gene_col] = df_raw[gene_col].astype(str).str.strip()
df_raw = df_raw.groupby(gene_col).mean()

# Map column names like 'Pt3_A' to pt_num
col_to_pt = {}
for c in df_raw.columns:
    m = re.search(r"Pt(\d+)", str(c))
    if m:
        col_to_pt[c] = int(m.group(1))

# Log2-CPM normalization
counts = df_raw[list(col_to_pt.keys())].clip(lower=0)
lib_sizes = counts.sum(axis=0)
cpm = counts.div(lib_sizes, axis=1) * 1e6
log_cpm = np.log2(cpm + 1.0).T  # samples x genes
log_cpm["pt_num"] = [col_to_pt[c] for c in log_cpm.index]
gse_merged = gse_meta.merge(log_cpm, on="pt_num", how="inner")
print(f"GSE121810 matched patients: n = {len(gse_merged)} (Neoadjuvant={(gse_merged['arm']=='Neoadjuvant').sum()}, Adjuvant={(gse_merged['arm']=='Adjuvant').sum()})")

SIGS_PD1 = {
    "C1QB_TAM_12g": ["C1QB", "C1QA", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "C1QB_noC1Q_9g": ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "MES1": ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3", "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"],
    "MES2": ["HILPDA", "ADM", "DDIT3", "NDRG1", "ENO2", "AKAP12", "SQSTM1", "LDHA", "BNIP3", "VEGFA", "ENO1", "PGK1", "SLC2A1", "P4HA1", "CA9", "HK2", "PDK1"],
    "T_Exhaustion": ["HAVCR2", "PDCD1", "LAG3", "TIGIT", "CTLA4", "TOX", "PDCD1LG2", "CD274"],
    "T_Cytotoxic_IFNG": ["CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10"],
    "APC_MHCII": ["HLA-DRA", "HLA-DPA1", "HLA-DPB1", "HLA-DRB1", "CD74", "CIITA"],
    "GC_Dexamethasone": ["FKBP5", "TSC22D3", "DUSP1", "ZBTB16", "PER1", "SGK1", "ERRFI1"],
}

pd1_scores = gse_merged[["title", "gsm", "pt_num", "arm"]].copy()
pd1_scores["C1QB_expr"] = gse_merged["C1QB"].values if "C1QB" in gse_merged.columns else np.nan
pd1_scores["HAVCR2_TIM3"] = gse_merged["HAVCR2"].values if "HAVCR2" in gse_merged.columns else np.nan
for sname, glist in SIGS_PD1.items():
    sc_s, used = score_z(gse_merged, glist)
    pd1_scores[sname] = sc_s.values
pd1_scores.to_csv(os.path.join(OUT_DIR, "GSE121810_AntiPD1_Scores.csv"), index=False)

# Compare Neoadjuvant vs Adjuvant
arm_rows = []
for feat in ["C1QB_TAM_12g", "C1QB_noC1Q_9g", "C1QB_expr", "T_Cytotoxic_IFNG", "T_Exhaustion", "APC_MHCII", "MES1", "GC_Dexamethasone"]:
    neo = pd1_scores.loc[pd1_scores["arm"] == "Neoadjuvant", feat].dropna()
    adj = pd1_scores.loc[pd1_scores["arm"] == "Adjuvant", feat].dropna()
    stat, p = mannwhitneyu(neo, adj, alternative="two-sided")
    arm_rows.append({"feature": feat, "neo_median": neo.median(), "adj_median": adj.median(), "diff": neo.median() - adj.median(), "pvalue": p})
arm_df = pd.DataFrame(arm_rows)
arm_df.to_csv(os.path.join(OUT_DIR, "GSE121810_Neoadjuvant_vs_Adjuvant.csv"), index=False)
print("\nGSE121810 Neoadjuvant vs Adjuvant anti-PD-1:")
print(arm_df.round(4).to_string(index=False))

# Correlations of C1QB_TAM_12g and C1QB_noC1Q_9g with immune & tumor axes in anti-PD-1 GBM
pd1_corr_rows = []
for target in ["C1QB_TAM_12g", "C1QB_noC1Q_9g", "C1QB_expr"]:
    for feat in ["HAVCR2_TIM3", "T_Exhaustion", "APC_MHCII", "T_Cytotoxic_IFNG", "MES1", "MES2", "GC_Dexamethasone"]:
        r, p = spearmanr(pd1_scores[target], pd1_scores[feat])
        pd1_corr_rows.append({"target": target, "feature": feat, "spearman_r": r, "pvalue": p})
pd1_corr_df = pd.DataFrame(pd1_corr_rows)
pd1_corr_df.to_csv(os.path.join(OUT_DIR, "GSE121810_AntiPD1_Correlations.csv"), index=False)
print("\nGSE121810 Correlations with C1QB_noC1Q_9g (anti-PD-1 GBM, n=29):")
print(pd1_corr_df[pd1_corr_df["target"] == "C1QB_noC1Q_9g"].round(4).to_string(index=False))
print("\nGSE121810 Correlations with C1QB_TAM_12g (anti-PD-1 GBM, n=29):")
print(pd1_corr_df[pd1_corr_df["target"] == "C1QB_TAM_12g"].round(4).to_string(index=False))

# ==============================================================================
# 3. PLOTTING: Publication-Grade 6-Panel Figure (Fig_CPTAC_and_AntiPD1_Validation)
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 0.85
plt.rcParams["xtick.labelsize"] = 8.5
plt.rcParams["ytick.labelsize"] = 8.5

fig = plt.figure(figsize=(18.5, 11.4), dpi=300)
gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.33, hspace=0.40, left=0.055, right=0.975, top=0.935, bottom=0.075)

# --- Panel A: CPTAC-GBM Protein-mRNA Concordance (n=99) ---
axA = fig.add_subplot(gs[0, 0])
c_plot = conc_df.sort_values("spearman_r", ascending=True)
colors_a = ["#C0392B" if g == "C1QB" else ("#E67E22" if f else "#5DADE2") for g, f in zip(c_plot["gene"], c_plot["in_7funnel"])]
axA.barh(c_plot["gene"], c_plot["spearman_r"], color=colors_a, height=0.72, edgecolor="black", linewidth=0.5)
for idx_i, (_, row) in enumerate(c_plot.iterrows()):
    axA.text(row["spearman_r"] + 0.015, idx_i, f"r={row['spearman_r']:.2f}", va="center", fontsize=7.6,
             fontweight="bold" if row["gene"] == "C1QB" else "normal")
axA.set_xlim(0, 1.05)
axA.set_xlabel("Protein–mRNA Spearman Correlation (r)", fontsize=9.2, fontweight="bold")
axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)

# --- Panel B: CPTAC-GBM Protein Co-Expression Heatmap (Complement + Myeloid + MES1 vs AC/OPC) ---
axB = fig.add_subplot(gs[0, 1])
hm_genes = [g for g in ["C1QA", "C1QB", "C1QC", "C3", "CD163", "APOE", "ITGAM", "ITGB2", "TYMP",
                        "CHI3L1", "ANXA2", "CD44", "VIM", "FN1", "S100A4",
                        "GFAP", "AQP4", "OLIG2", "SOX10"] if g in prot.columns]
corr_mat = prot[hm_genes].corr(method="spearman")
sns.heatmap(
    corr_mat, cmap="RdBu_r", center=0, vmin=-0.8, vmax=0.9,
    linewidths=0.35, linecolor="white", cbar_kws={"label": "Protein Spearman r", "shrink": 0.78},
    ax=axB
)
axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
axB.set_xticklabels(axB.get_xticklabels(), rotation=45, ha="right", fontsize=7.5)
axB.set_yticklabels(axB.get_yticklabels(), rotation=0, fontsize=7.5)

# --- Panel C: CPTAC-GBM C1QB Protein vs MES1 Protein Score (Scatter + Regression) ---
axC = fig.add_subplot(gs[0, 2])
valid_c = prot_scores[["C1QB_Prot", "MES1_Prot", "AC_Prot"]].dropna()
r_mes1, p_mes1 = spearmanr(valid_c["C1QB_Prot"], valid_c["MES1_Prot"])
r_ac, p_ac = spearmanr(valid_c["C1QB_Prot"], valid_c["AC_Prot"])

sns.regplot(x="C1QB_Prot", y="MES1_Prot", data=valid_c, scatter_kws={"s": 28, "alpha": 0.78, "color": "#C0392B"},
            line_kws={"color": "#7B241C", "lw": 2.0}, ax=axC, label=f"MES1 Protein (r={r_mes1:.2f}, P={p_mes1:.1e})")
sns.regplot(x="C1QB_Prot", y="AC_Prot", data=valid_c, scatter_kws={"s": 24, "alpha": 0.55, "color": "#2980B9"},
            line_kws={"color": "#154360", "lw": 1.8, "ls": "--"}, ax=axC, label=f"AC Protein (r={r_ac:.2f}, P={p_ac:.2g})")
axC.axhline(0, ls=":", lw=0.8, color="#666666")
axC.set_xlabel("CPTAC C1QB Protein Abundance (log2 ratio)", fontsize=9.2, fontweight="bold")
axC.set_ylabel("Malignant State Protein Score (Z)", fontsize=9.2, fontweight="bold")
axC.set_title("C", loc="left", fontsize=14, fontweight="bold", pad=6)
axC.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0, loc="upper left")
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)

# --- Panel D: CPTAC-GBM Protein-Level Overall Survival (Pre-specified Median Split) ---
axD = fig.add_subplot(gs[1, 0])
t0, s0 = km_curves[0]
t1, s1 = km_curves[1]
axD.step(t0, s0, where="post", color="#2980B9", lw=2.2, label=f"C1QB Protein Low (n={(surv_df['C1QB_high']==0).sum()}, med={med_os_lo:.1f}m)")
axD.step(t1, s1, where="post", color="#C0392B", lw=2.2, label=f"C1QB Protein High (n={(surv_df['C1QB_high']==1).sum()}, med={med_os_hi:.1f}m)")
axD.text(0.55, 0.72, f"Log-rank P = {lr_p:.3f}\n(Pre-specified median split)", transform=axD.transAxes,
         fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CCCCCC"))
axD.set_ylim(-0.02, 1.05)
axD.set_xlabel("Overall Survival (Months)", fontsize=9.2, fontweight="bold")
axD.set_ylabel("Survival Probability", fontsize=9.2, fontweight="bold")
axD.set_title("D", loc="left", fontsize=14, fontweight="bold", pad=6)
axD.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=7.9, loc="lower left")
axD.spines["top"].set_visible(False)
axD.spines["right"].set_visible(False)

# --- Panel E: GSE121810 Neoadjuvant vs Adjuvant Anti-PD-1 (n = 29) ---
axE = fig.add_subplot(gs[1, 1])
melt_e = pd1_scores.melt(
    id_vars=["arm"],
    value_vars=["C1QB_TAM_12g", "T_Cytotoxic_IFNG", "T_Exhaustion", "MES1", "GC_Dexamethasone"],
    var_name="Signature", value_name="Score"
)
sig_lbl_map = {
    "C1QB_TAM_12g": "C1QB+ TAM",
    "T_Cytotoxic_IFNG": "IFN-γ/Cytotox",
    "T_Exhaustion": "T-Exhaustion",
    "MES1": "MES1",
    "GC_Dexamethasone": "GC/Dex"
}
melt_e["Signature"] = melt_e["Signature"].map(sig_lbl_map)
sns.boxplot(
    data=melt_e, x="Signature", y="Score", hue="arm", hue_order=["Adjuvant", "Neoadjuvant"],
    palette=["#7F8C8D", "#C0392B"], width=0.62, fliersize=0, linewidth=1.0, ax=axE, boxprops=dict(alpha=0.75)
)
sns.stripplot(
    data=melt_e, x="Signature", y="Score", hue="arm", hue_order=["Adjuvant", "Neoadjuvant"],
    dodge=True, palette=["#2C3E50", "#7B241C"], size=4.0, alpha=0.85, ax=axE, legend=False
)
# Annotate Mann-Whitney P values
for idx_s, raw_s in enumerate(["C1QB_TAM_12g", "T_Cytotoxic_IFNG", "T_Exhaustion", "MES1", "GC_Dexamethasone"]):
    pv = arm_df.loc[arm_df["feature"] == raw_s, "pvalue"].values[0]
    p_txt = f"P={pv:.3f}" if pv >= 0.001 else f"P={pv:.1e}"
    y_top = melt_e.loc[melt_e["Signature"] == sig_lbl_map[raw_s], "Score"].max() + 0.22
    axE.text(idx_s, y_top, p_txt, ha="center", va="bottom", fontsize=7.6,
             fontweight="bold" if pv < 0.05 else "normal", color="#C0392B" if pv < 0.05 else "#444444")
axE.set_ylim(melt_e["Score"].min() - 0.3, melt_e["Score"].max() + 0.65)
axE.set_xlabel("")
axE.set_ylabel("Standardized Signature Score (Z)", fontsize=9.2, fontweight="bold")
axE.set_title("E", loc="left", fontsize=14, fontweight="bold", pad=6)
axE.legend(title="", frameon=True, facecolor="white", fontsize=8.0, loc="lower right")
axE.spines["top"].set_visible(False)
axE.spines["right"].set_visible(False)

# --- Panel F: GSE121810 C1QB+ TAM (noC1Q 9g & 12g) Immune & Tumor Axis Correlations ---
axF = fig.add_subplot(gs[1, 2])
f_order = ["HAVCR2_TIM3", "APC_MHCII", "T_Exhaustion", "MES1", "T_Cytotoxic_IFNG", "MES2", "GC_Dexamethasone"]
f_labels = ["HAVCR2 (TIM-3)", "MHC-II / APC", "T-cell Exhaustion", "MES1-like", "IFN-γ / Cytotoxic", "MES2 Hypoxic", "GC / Dexamethasone"]
sub12 = pd1_corr_df[pd1_corr_df["target"] == "C1QB_TAM_12g"].set_index("feature").loc[f_order]
sub9 = pd1_corr_df[pd1_corr_df["target"] == "C1QB_noC1Q_9g"].set_index("feature").loc[f_order]

y_pos = np.arange(len(f_order))[::-1]
axF.barh(y_pos + 0.17, sub12["spearman_r"].values, height=0.32, color="#C0392B", label="C1QB+ TAM (12-gene)", edgecolor="black", linewidth=0.5)
axF.barh(y_pos - 0.17, sub9["spearman_r"].values, height=0.32, color="#2980B9", label="C1QB-removed (9-gene)", edgecolor="black", linewidth=0.5)
axF.axvline(0, ls="--", lw=0.9, color="#555555")
for i, (r12, p12) in enumerate(zip(sub12["spearman_r"].values, sub12["pvalue"].values)):
    star = "***" if p12 < 0.001 else ("**" if p12 < 0.01 else ("*" if p12 < 0.05 else "ns"))
    x_txt = r12 + 0.025 if r12 >= 0 else r12 - 0.16
    axF.text(x_txt, y_pos[i] + 0.17, f"{r12:.2f} ({star})", va="center", fontsize=7.6, fontweight="bold" if p12 < 0.05 else "normal")
axF.set_yticks(y_pos)
axF.set_yticklabels(f_labels, fontsize=8.4)
axF.set_xlim(-0.35, 1.15)
axF.set_xlabel("Spearman Correlation (r) in Anti-PD-1 rGBM", fontsize=9.2, fontweight="bold")
axF.set_title("F", loc="left", fontsize=14, fontweight="bold", pad=6)
axF.legend(frameon=True, facecolor="white", fontsize=7.8, loc="lower right")
axF.spines["top"].set_visible(False)
axF.spines["right"].set_visible(False)

png_out = os.path.join(OUT_DIR, "Fig_CPTAC_and_AntiPD1_Validation.png")
pdf_out = os.path.join(OUT_DIR, "Fig_CPTAC_and_AntiPD1_Validation.pdf")
fig.savefig(png_out, dpi=300)
fig.savefig(pdf_out)
plt.close(fig)
print(f"\nSaved Phase 3 figure to:\n  {png_out}\n  {pdf_out}")
print("DONE!")
