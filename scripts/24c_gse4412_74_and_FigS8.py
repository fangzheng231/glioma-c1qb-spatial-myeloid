#!/usr/bin/env python3
"""
24c_gse4412_74_and_FigS8.py
1. Extract exact 74 non-redundant primary patients from GSE4412 using `hc_74_samples` metadata & compute exact Cox HR.
2. Generate crisp minimalist Nature-style Supplementary Figure S8 (4 panels A-D, NO suptitles):
   A: Single-cell alignment with Miller et al. Nature 2025 programs (n=59,103 myeloid cells) & TCGA-GBM WHO IV Pan-Myeloid-adjusted MES1 coupling
   B: GLASS longitudinal (n=39 pairs) raw vs Delta-Pan-Myeloid-adjusted & 3-covariate-adjusted coupling (Delta MES1 & Delta HAVCR2)
   C: Leave-One-Gene-Out (LOGO) sensitivity of NoC1Q_9g in TCGA-GBMLGG & TCGA-GBM
   D: Stratified HAVCR2 cellular origin across Normal, LGG, ndGBM, rGBM, and GBM Combined (log1p expression share)
"""

import os
import gzip
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")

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

# --- 1. Exact 74-patient GSE4412 Deduplication ---
gse4412_sc = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "GSE4412_HGG_survival_scores.csv"))
sm_path = os.path.join(BASE_DIR, "data", "bulk", "GSE4412_GPL96_series_matrix.txt.gz")
gsm_ids, chars = [], []
with gzip.open(sm_path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsm_ids = [x.strip().strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip().strip('"') for x in line.strip().split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            break

hc74 = None
for ch in chars:
    if len(ch) == len(gsm_ids) and any("hc_74_samples" in x for x in ch):
        hc74 = ch
        break

meta = pd.DataFrame({"GSM": gsm_ids, "hc74": hc74})
id_col = gse4412_sc.columns[0]
g44 = gse4412_sc.merge(meta, left_on=id_col, right_on="GSM", how="left")
print("hc74 value counts:\n", g44["hc74"].value_counts(dropna=False).to_string())

# Non-redundant 74 primary patients have prefix "hc_74_samples:"
g44_74 = g44[g44["hc74"].astype(str).str.startswith("hc_74_samples:")].copy()
t_c = next(c for c in g44.columns if "time" in c.lower() or ("os" in c.lower() and "event" not in c.lower() and "status" not in c.lower()))
e_c = next(c for c in g44.columns if "event" in c.lower() or "status" in c.lower())
s_c = next(c for c in g44.columns if "c1qb_tam" in c.lower() or "score" in c.lower())

hr74, lo74, hi74, p74, b74, se74, n74, ev74 = fit_univariate_cox(g44_74[t_c].values, g44_74[e_c].values, g44_74[s_c].values)
print(f"EXACT GSE4412 74-patient deduplicated Cox (n={n74}, events={ev74}): HR={hr74:.3f} (95% CI {lo74:.3f}-{hi74:.3f}), P={p74:.4g}")
pd.DataFrame([{"Dataset": "GSE4412_Exact_74_Patients", "n": n74, "events": ev74, "HR": hr74, "CI_lo": lo74, "CI_hi": hi74, "p": p74}]).to_csv(
    os.path.join(OUT_DIR, "V10_GSE4412_Exact74_Cox.csv"), index=False
)

# --- 2. Build Crisp Minimalist Nature-Style Fig S8 (2x2, NO suptitles) ---
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.5,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

sc_mil = pd.read_csv(os.path.join(OUT_DIR, "V10_Miller2025_scRNA_Correlations.csv"))
tcga_s = pd.read_csv(os.path.join(OUT_DIR, "V10_TCGA_GBM_Subgroup_MultiSig_PanMye.csv"))
gl_df  = pd.read_csv(os.path.join(OUT_DIR, "V10_GLASS_Delta_PanMye_Control.csv"))
logo   = pd.read_csv(os.path.join(OUT_DIR, "V10_NoC1Q_9g_LOGO_Sensitivity.csv"))
hav_st = pd.read_csv(os.path.join(OUT_DIR, "V10_HAVCR2_Lineage_Stratified.csv"))

fig = plt.figure(figsize=(11.5, 8.6), dpi=300)
gs = gridspec.GridSpec(2, 2, wspace=0.34, hspace=0.36, left=0.10, right=0.96, top=0.95, bottom=0.09)

# Panel A: Alignment with Miller Nature 2025 (scRNA) & Pan-Myeloid-adjusted TCGA-GBM coupling
axA = fig.add_subplot(gs[0, 0])
sigs = ["MP1_Complement_APC", "MP3_Complement_APC_2", "C1Q_3g", "Comp_4g", "NoC1Q_9g", "TAM_12g"]
lbls = ["MP1 (NMF)", "MP3 (NMF)", "C1QA/B/C (3g)", "Complement (4g)", "C1Q-removed (9g)", "C1QB+ TAM (12g)"]
tcga_map = {"MP1_Complement_APC": "MP1", "MP3_Complement_APC_2": "MP3", "C1Q_3g": "C1Q_3g",
            "Comp_4g": "Comp_4g", "NoC1Q_9g": "NoC1Q_9g", "TAM_12g": "TAM_12g"}

mat = np.zeros((len(sigs), 4))
for i, s in enumerate(sigs):
    row_m = sc_mil[sc_mil["Signature"] == s].iloc[0]
    row_t = tcga_s[(tcga_s["Stratum"] == "TCGA-GBM_WHO_IV") & (tcga_s["State"] == "MES1") & (tcga_s["Signature"] == tcga_map[s])].iloc[0]
    mat[i, 0] = row_m["r_Miller_Complement"]
    mat[i, 1] = row_m["r_Miller_Scavenger"]
    mat[i, 2] = row_t["Raw_r"]
    mat[i, 3] = row_t["Adj_PanMye_r"]

sns.heatmap(
    mat, ax=axA, annot=True, fmt=".2f", cmap="YlGnBu", vmin=0.0, vmax=0.85,
    xticklabels=["Miller Comp.\n(scRNA)", "Miller Scav.\n(scRNA)", "TCGA-GBM\nMES1 (Raw)", "TCGA-GBM\nMES1 (Adj. Mye)"],
    yticklabels=lbls, linewidths=0.6, linecolor="white",
    cbar_kws={"label": "Spearman r", "shrink": 0.85}, annot_kws={"fontsize": 8}
)
axA.tick_params(axis="x", labelsize=7.5, rotation=0)
axA.tick_params(axis="y", labelsize=8, rotation=0)
axA.text(-0.26, 1.06, "A", transform=axA.transAxes, fontsize=13, fontweight="bold", va="top")

# Panel B: GLASS Longitudinal (n=39 pairs) Raw vs Delta-Pan-Myeloid Adjusted
axB = fig.add_subplot(gs[0, 1])
gl_sub = gl_df[(gl_df["Signature"].isin(["C1Q_3g", "Comp_4g", "TAM_12g", "NoC1Q_9g", "Miller_Comp"])) & (gl_df["Target"] == "MES1")].copy()
order_b = ["C1Q_3g", "Comp_4g", "Miller_Comp", "TAM_12g", "NoC1Q_9g"]
lbl_b   = ["C1Q (3g)", "Comp. (4g)", "Miller Comp.", "TAM (12g)", "No-C1Q (9g)"]
gl_sub["Signature"] = pd.Categorical(gl_sub["Signature"], categories=order_b, ordered=True)
gl_sub = gl_sub.sort_values("Signature")

y_pos = np.arange(len(order_b))
h = 0.26
axB.barh(y_pos + h, gl_sub["Raw_r"], height=h, color="#8DA0CB", label="Raw ΔSpearman r")
axB.barh(y_pos,     gl_sub["Adj_dPanMye_r"], height=h, color="#3B6E8C", label="Adj. ΔPan-Myeloid")
axB.barh(y_pos - h, gl_sub["Adj_dPanMye_Tumor_GC_r"], height=h, color="#C85A53", label="Adj. ΔPanMye + ΔTumor + ΔGC")

for i, (_, r) in enumerate(gl_sub.iterrows()):
    star = "***" if r["Adj_3cov_p"] < 0.001 else ("*" if r["Adj_3cov_p"] < 0.05 else "ns")
    axB.text(max(r["Adj_dPanMye_Tumor_GC_r"], 0) + 0.02, y_pos[i] - h, f"{r['Adj_dPanMye_Tumor_GC_r']:.2f} ({star})", va="center", fontsize=7.2, color="#7A2E29")

axB.axvline(0, color="#444444", lw=0.7)
axB.set_yticks(y_pos)
axB.set_yticklabels(lbl_b, fontsize=8)
axB.set_xlim(-0.10, 0.96)
axB.set_xlabel("GLASS Longitudinal ΔSignature vs. ΔMES1 (Spearman r, n = 39 pairs)")
axB.legend(frameon=False, fontsize=7.0, loc="upper center", bbox_to_anchor=(0.5, 1.11), ncol=2)
axB.text(-0.18, 1.06, "B", transform=axB.transAxes, fontsize=13, fontweight="bold", va="top")

# Panel C: Leave-One-Gene-Out (LOGO) Sensitivity of NoC1Q_9g
axC = fig.add_subplot(gs[1, 0])
logo_all = logo[logo["Cohort"] == "TCGA-GBMLGG"].copy()
logo_gbm = logo[logo["Cohort"] == "TCGA-GBM_WHO_IV"].copy()
genes_c = ["NONE", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"]
lbl_c   = ["Full 9g"] + [f"−{g}" for g in genes_c[1:]]
x_c = np.arange(len(genes_c))

v_all = [logo_all.loc[logo_all["Dropped_Gene"] == g, "Adj_PanMye_r_MES1"].values[0] for g in genes_c]
v_gbm = [logo_gbm.loc[logo_gbm["Dropped_Gene"] == g, "Adj_PanMye_r_MES1"].values[0] for g in genes_c]

axC.plot(x_c, v_all, "-o", color="#2B5C8F", lw=1.8, ms=5.5, label="TCGA-GBMLGG (n = 628, adj. PanMye)")
axC.plot(x_c, v_gbm, "-s", color="#C86D51", lw=1.8, ms=5.5, label="TCGA-GBM WHO IV (n = 121, adj. PanMye)")
axC.axhline(v_all[0], color="#2B5C8F", ls="--", lw=0.7, alpha=0.5)
axC.axhline(v_gbm[0], color="#C86D51", ls="--", lw=0.7, alpha=0.5)
axC.axhline(0, color="#666666", lw=0.6)
axC.set_xticks(x_c)
axC.set_xticklabels(lbl_c, rotation=38, ha="right", fontsize=7.8)
axC.set_ylabel("Partial Spearman r with MES1\n(Adjusted for Pan-Myeloid)")
axC.set_ylim(-0.08, 0.85)
axC.legend(frameon=False, fontsize=7.5, loc="upper right")
axC.text(-0.18, 1.06, "C", transform=axC.transAxes, fontsize=13, fontweight="bold", va="top")

# Panel D: Stratified HAVCR2 Cellular Origin Across Disease Stages
axD = fig.add_subplot(gs[1, 1])
stages = ["Normal", "LGG", "ndGBM", "rGBM", "GBM_Combined"]
st_lbl = ["Normal\nBrain", "LGG", "Primary\nGBM", "Recurrent\nGBM", "GBM\nCombined"]
mye_s = [hav_st[(hav_st["Stratum"] == s) & (hav_st["Lineage"] == "Myeloid")]["HAVCR2_sum_share_pct"].values[0] for s in stages]
tnk_s = [hav_st[(hav_st["Stratum"] == s) & (hav_st["Lineage"] == "T/NK")]["HAVCR2_sum_share_pct"].values[0] for s in stages]
oth_s = [100.0 - m - t for m, t in zip(mye_s, tnk_s)]

x_d = np.arange(len(stages))
axD.bar(x_d, mye_s, width=0.56, color="#3B6E8C", label="Myeloid")
axD.bar(x_d, tnk_s, width=0.56, bottom=mye_s, color="#D97B66", label="T / NK")
axD.bar(x_d, oth_s, width=0.56, bottom=np.array(mye_s) + np.array(tnk_s), color="#C9C9C9", label="Other Lineages")
for i, m in enumerate(mye_s):
    axD.text(x_d[i], m / 2.0, f"{m:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8.2)
axD.set_xticks(x_d)
axD.set_xticklabels(st_lbl, fontsize=8)
axD.set_ylim(0, 108)
axD.set_ylabel("Share of Total log1p HAVCR2 Expression (%)")
axD.legend(frameon=False, fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.05))
axD.text(-0.18, 1.06, "D", transform=axD.transAxes, fontsize=13, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS8_Specificity_Miller_GLASS_Control.png")
out_pdf = os.path.join(OUT_DIR, "FigS8_Specificity_Miller_GLASS_Control.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("SAVED FigS8:", out_png)
