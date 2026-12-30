#!/usr/bin/env python3
"""
26c_upgrade_FigS8_v11.py
Upgraded V11 Supplementary Figure S8 (4-panel minimalist Nature style, NO suptitles):
  A: Unified 5-Cohort Adjusted Effect-Size Matrix across all 12 signatures (zero selective reporting)
  B: Nested OLS Incremental Explained Variance (Delta R2) on top of Pan-Myeloid + CD163 + SPP1
  C: Overlap-Excluded Reference Alignment (0 shared genes) at single-cell & donor levels
  D: Stage-Stratified HAVCR2 Cellular Origin (Raw UMI vs. log1p share across Normal -> rGBM)
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.2,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

mat4 = pd.read_csv(os.path.join(OUT_DIR, "V11_CrossCohort_Unified_Matrix.csv"))
sc_m = pd.read_csv(os.path.join(OUT_DIR, "V11_scRNA_Donor_Full_Matrix.csv"))
nest = pd.read_csv(os.path.join(OUT_DIR, "V11_Nested_OLS_CD163_SPP1_vs_Complement.csv"))
ov_d = pd.read_csv(os.path.join(OUT_DIR, "V11_OverlapExcluded_Reference_Corrs.csv"))
umi  = pd.read_csv(os.path.join(OUT_DIR, "V11_HAVCR2_RawUMI_Stratified.csv"))
log1 = pd.read_csv(os.path.join(OUT_DIR, "V10_HAVCR2_Lineage_Stratified.csv"))

fig = plt.figure(figsize=(12.2, 9.2), dpi=300)
gs = gridspec.GridSpec(2, 2, wspace=0.34, hspace=0.36, left=0.11, right=0.96, top=0.95, bottom=0.09, width_ratios=[1.22, 1.0])

# --- Panel A: Unified 5-Cohort Adjusted Effect-Size Matrix ---
axA = fig.add_subplot(gs[0, 0])
sigs = ["C1QB", "C1Q_3g", "Comp_4g", "TAM_7", "TAM_10", "MP1", "MP3", "NoC1Q_9g", "TAM_12g", "CD163_SPP1", "Curated_Comp", "Curated_Scav"]
sig_lbls = ["C1QB", "C1Q (3g)", "Comp. (4g)", "TAM-7 (−CD163/SPP1)", "TAM-10 (−CD163/SPP1)",
            "MP1 (NMF)", "MP3 (NMF)", "No-C1Q (9g)", "TAM (12g)", "CD163/SPP1 (2g)", "Curated Comp.", "Curated Scav."]
cohorts = ["TCGA-GBM (n=121)", "CPTAC-GBM Prot (n=99)", "scRNA Donor (n=23)", "Visium Spatial (n=11)", "GLASS Δ 3-cov (n=39)"]
col_lbls = ["TCGA-GBM\n(n=121)", "CPTAC Prot\n(n=99)", "scRNA PB\n(n=23, MES2)", "Visium ST\n(n=11 pat)", "GLASS Δ\n(n=39, 3-cov)"]

vals = np.full((len(sigs), 5), np.nan)
ann  = np.empty((len(sigs), 5), dtype=object)

sc_m2 = sc_m[sc_m["State"] == "mean_MES2"].set_index("Signature")
for i, s in enumerate(sigs):
    for j, c_key in enumerate(["TCGA-GBM (n=121)", "CPTAC-GBM Prot (n=99)", "SCRNA", "Visium Spatial (n=11 pat)", "GLASS Longitudinal (n=39)"]):
        if c_key == "SCRNA":
            r = sc_m2.loc[s, "Adj_r"]; p = sc_m2.loc[s, "Adj_p"]
        else:
            sub = mat4[(mat4["Cohort"] == c_key) & (mat4["Signature"] == s)]
            if len(sub) == 0:
                ann[i, j] = "—"; continue
            r = sub["Adj_r"].values[0]; p = sub["Adj_p"].values[0]
        vals[i, j] = r
        st = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))
        ann[i, j] = f"{r:.2f}{st}"

sns.heatmap(
    vals, ax=axA, annot=ann, fmt="", cmap="RdBu_r", center=0.0, vmin=-0.35, vmax=0.68,
    xticklabels=col_lbls, yticklabels=sig_lbls, linewidths=0.5, linecolor="white",
    cbar_kws={"label": "Adjusted Spearman r", "shrink": 0.82}, annot_kws={"fontsize": 7.0}
)
axA.tick_params(axis="x", labelsize=7.2, rotation=0)
axA.tick_params(axis="y", labelsize=7.3, rotation=0)
axA.text(-0.34, 1.05, "A", transform=axA.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel B: Nested OLS Delta R2 on top of PanMyeloid + CD163 + SPP1 ---
axB = fig.add_subplot(gs[0, 1])
terms = ["C1QB", "Comp_4g", "MP3"]
t_lbl = ["+ C1QB", "+ Comp. (4g)", "+ MP3 (NMF)"]
x_b = np.arange(len(terms))
w = 0.34

n_gbm = nest[nest["Cohort"] == "TCGA-GBM_WHO_IV"].set_index("Added_Term")
n_all = nest[nest["Cohort"] == "TCGA-GBMLGG_All"].set_index("Added_Term")

b1 = [100 * n_gbm.loc[t, "Delta_R2"] for t in terms]
b2 = [100 * n_all.loc[t, "Delta_R2"] for t in terms]
p1 = [n_gbm.loc[t, "F_p"] for t in terms]
p2 = [n_all.loc[t, "F_p"] for t in terms]

axB.bar(x_b - w/2, b1, width=w, color="#C86D51", label="TCGA-GBM WHO IV (n = 121)")
axB.bar(x_b + w/2, b2, width=w, color="#3B6E8C", label="TCGA-GBMLGG All (n = 628)")
for i in range(len(terms)):
    s1 = f"{b1[i]:.2f}%\n(P={p1[i]:.3f})" if p1[i] >= 0.001 else f"{b1[i]:.2f}%\n(P<1e-3)"
    s2 = f"{b2[i]:.2f}%\n(P={p2[i]:.3f})" if p2[i] >= 0.001 else f"{b2[i]:.2f}%\n(P<1e-3)"
    axB.text(x_b[i] - w/2, b1[i] + 0.12, s1, ha="center", va="bottom", fontsize=6.8, color="#7A2E29")
    axB.text(x_b[i] + w/2, b2[i] + 0.12, s2, ha="center", va="bottom", fontsize=6.8, color="#1F4E6B")

axB.set_xticks(x_b)
axB.set_xticklabels(t_lbl, fontsize=8.2)
axB.set_ylim(0, 4.7)
axB.set_ylabel("Incremental ΔR² (%) for MES1\n(Added to PanMyeloid + CD163 + SPP1)")
axB.legend(frameon=False, fontsize=7.5, loc="upper left")
axB.text(-0.18, 1.05, "B", transform=axB.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel C: Overlap-Excluded Reference Alignment (0 shared genes) ---
axC = fig.add_subplot(gs[1, 0])
ov_sigs = ["Comp_4g", "TAM_7", "NoC1Q_9g", "TAM_12g", "MP3", "CD163_SPP1"]
ov_lbls = ["Comp. (4g)", "TAM-7", "No-C1Q (9g)", "TAM (12g)", "MP3 (NMF)", "CD163/SPP1"]
y_c = np.arange(len(ov_sigs))
h_c = 0.25

ov_cc = ov_d[ov_d["Reference"] == "Curated_Comp"].set_index("Signature")
ov_cs = ov_d[ov_d["Reference"] == "Curated_Scav"].set_index("Signature")

axC.barh(y_c + h_c, [ov_cc.loc[s, "sc_r_noOverlap"] for s in ov_sigs], height=h_c, color="#3B6E8C", label="vs. Curated Comp. (scRNA, 0 shared)")
axC.barh(y_c,       [ov_cc.loc[s, "donor_r_noOverlap"] for s in ov_sigs], height=h_c, color="#8DA0CB", label="vs. Curated Comp. (Donor n=32, 0 shared)")
axC.barh(y_c - h_c, [ov_cs.loc[s, "donor_r_noOverlap"] for s in ov_sigs], height=h_c, color="#D97B66", label="vs. Curated Scav. (Donor n=32, 0 shared)")

axC.axvline(0, color="#444444", lw=0.7)
axC.set_yticks(y_c)
axC.set_yticklabels(ov_lbls, fontsize=8)
axC.set_xlim(-0.32, 0.80)
axC.set_xlabel("Overlap-Excluded Spearman r (Shared Genes Removed)")
axC.legend(frameon=False, fontsize=6.9, loc="upper center", bbox_to_anchor=(0.48, 1.15), ncol=1)
axC.text(-0.22, 1.05, "C", transform=axC.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel D: Raw UMI vs log1p Stage-Stratified HAVCR2 Myeloid Share ---
axD = fig.add_subplot(gs[1, 1])
stages = ["Normal", "LGG", "ndGBM", "rGBM", "GBM_Combined"]
st_lbl = ["Normal\nBrain", "LGG", "Primary\nGBM", "Recurrent\nGBM", "GBM\nCombined"]
x_d = np.arange(len(stages))
w_d = 0.34

m_umi = [umi[(umi["Stratum"] == s) & (umi["Lineage"] == "Myeloid")]["UMI_share_pct"].values[0] for s in stages]
m_log = [log1[(log1["Stratum"] == s) & (log1["Lineage"] == "Myeloid")]["HAVCR2_sum_share_pct"].values[0] for s in stages]
t_umi = [umi[(umi["Stratum"] == s) & (umi["Lineage"] == "T/NK")]["UMI_share_pct"].values[0] for s in stages]

axD.bar(x_d - w_d/2, m_umi, width=w_d, color="#2B5C8F", label="Myeloid (Raw UMI Share)")
axD.bar(x_d + w_d/2, m_log, width=w_d, color="#7AA6C2", label="Myeloid (log1p Share)")
for i in range(len(stages)):
    axD.text(x_d[i] - w_d/2, m_umi[i] + 1.2, f"{m_umi[i]:.1f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#1E3F66")
    axD.text(x_d[i] + w_d/2, m_log[i] - 5.5, f"{m_log[i]:.1f}%", ha="center", va="top", fontsize=6.6, color="white", fontweight="bold")
    axD.text(x_d[i], 3.0, f"T/NK UMI:\n{t_umi[i]:.1f}%", ha="center", va="bottom", fontsize=6.4, color="#FFE8E0", fontweight="bold")

axD.set_xticks(x_d)
axD.set_xticklabels(st_lbl, fontsize=8)
axD.set_ylim(0, 112)
axD.set_ylabel("Myeloid Share of Intratumoral HAVCR2 (%)")
axD.legend(frameon=False, fontsize=7.4, loc="upper center", bbox_to_anchor=(0.5, 1.04), ncol=2)
axD.text(-0.18, 1.05, "D", transform=axD.transAxes, fontsize=13, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS8_Specificity_Miller_GLASS_Control.png")
out_pdf = os.path.join(OUT_DIR, "FigS8_Specificity_Miller_GLASS_Control.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("SAVED UPGRADED V11 FigS8:", out_png)
