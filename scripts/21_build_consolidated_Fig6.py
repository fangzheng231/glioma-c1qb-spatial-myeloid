#!/usr/bin/env python3
"""
21_build_consolidated_Fig6.py
Build the consolidated, zero-duplication New Figure 6 (External Proteomic, Longitudinal GLASS,
Anti-PD-1 Partial-Correlation & Stratified Survival Meta-Validation) in strict Nature minimal style.
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
RES_P3   = os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy")
RES_HD   = os.path.join(BASE_DIR, "results", "12_hardening_validation")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.85,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# Load precomputed tables
conc_df   = pd.read_csv(os.path.join(RES_P3, "CPTAC_Protein_RNA_Concordance.csv"))
prot      = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
glass_df  = pd.read_csv(os.path.join(RES_HD, "GLASS_Paired_Primary_Recurrent.csv"))
pcorr_df  = pd.read_csv(os.path.join(BASE_DIR, "results", "13_peer_review_audit", "Audit5_GSE121810_ExactDF_PartialCorr.csv"))
pcorr_df  = pcorr_df[pcorr_df["Feature"] != "T-Exhaustion (all checkpoints)"].reset_index(drop=True)
meta_df   = pd.read_csv(os.path.join(RES_HD, "Stratified_Cox_Meta_Analysis.csv"))

def score_z(df, genes):
    present = [g for g in genes if g in df.columns and df[g].notna().sum() >= 10]
    sub = df[present].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0)
    return sub.mean(axis=1)

MES1_G = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
          "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
AC_G   = ["CST3", "S100B", "SLC1A3", "HOPX", "MT3", "SPARCL1", "MLC1", "GFAP", "FABP7", "BCAN", "SPARC", "AQP4", "PTPRZ1", "CLU", "ATP1A2", "ALDOC", "GJA1", "NDRG2"]

valid_c = pd.DataFrame({
    "C1QB_Prot": prot["C1QB"],
    "MES1_Prot": score_z(prot, MES1_G),
    "AC_Prot":   score_z(prot, AC_G),
}).dropna()

fig = plt.figure(figsize=(19.2, 11.2), facecolor="white")
gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.52, hspace=0.36, left=0.065, right=0.975, top=0.945, bottom=0.075)

# --- Panel A: CPTAC-GBM Protein-mRNA Concordance (n = 99) ---
axA = fig.add_subplot(gs[0, 0])
c_plot = conc_df.sort_values("spearman_r", ascending=True)
cols_a = ["#C84B31" if g == "C1QB" else ("#E08E45" if f else "#5B9BD5") for g, f in zip(c_plot["gene"], c_plot["in_7funnel"])]
axA.barh(c_plot["gene"], c_plot["spearman_r"], color=cols_a, height=0.72, edgecolor="#1F2937", linewidth=0.45)
for idx_i, (_, row) in enumerate(c_plot.iterrows()):
    axA.text(row["spearman_r"] + 0.015, idx_i, f"r={row['spearman_r']:.2f}", va="center", fontsize=7.6,
             fontweight="bold" if row["gene"] == "C1QB" else "normal")
axA.set_xlim(0, 1.06)
axA.set_xlabel("CPTAC-GBM Protein–mRNA Spearman r (n = 99)", fontsize=9.0, fontweight="bold")
axA.set_title("A", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

# --- Panel B: CPTAC-GBM Protein Co-Variation Module ---
axB = fig.add_subplot(gs[0, 1])
hm_genes = [g for g in ["C1QA", "C1QB", "C1QC", "C3", "CD163", "APOE", "ITGAM", "ITGB2", "TYMP",
                        "CHI3L1", "ANXA2", "CD44", "VIM", "FN1", "S100A4",
                        "GFAP", "AQP4", "OLIG2", "SOX10"] if g in prot.columns]
corr_mat = prot[hm_genes].corr(method="spearman")
sns.heatmap(corr_mat, cmap="RdBu_r", center=0, vmin=-0.8, vmax=0.9,
            linewidths=0.35, linecolor="white", cbar_kws={"label": "Protein Spearman r", "shrink": 0.78}, ax=axB)
axB.set_xticklabels(axB.get_xticklabels(), rotation=45, ha="right", fontsize=7.5)
axB.set_yticklabels(axB.get_yticklabels(), rotation=0, fontsize=7.5)
axB.set_title("B", loc="left", fontsize=14.5, fontweight="bold", pad=6)

# --- Panel C: CPTAC-GBM Protein-Level C1QB <-> MES1 Coupling (n = 99) ---
axC = fig.add_subplot(gs[0, 2])
r_m1, p_m1 = spearmanr(valid_c["C1QB_Prot"], valid_c["MES1_Prot"])
r_ac, p_ac = spearmanr(valid_c["C1QB_Prot"], valid_c["AC_Prot"])
sns.regplot(x="C1QB_Prot", y="MES1_Prot", data=valid_c,
            scatter_kws={"s": 30, "alpha": 0.80, "color": "#C84B31", "edgecolors": "white", "linewidths": 0.5},
            line_kws={"color": "#8E2D1A", "lw": 2.0}, ax=axC, label=f"MES1 Protein (r={r_m1:.2f}, P={p_m1:.1e})")
sns.regplot(x="C1QB_Prot", y="AC_Prot", data=valid_c,
            scatter_kws={"s": 24, "alpha": 0.55, "color": "#3B7EA1", "edgecolors": "white", "linewidths": 0.4},
            line_kws={"color": "#1E4D6B", "lw": 1.8, "ls": "--"}, ax=axC, label=f"AC Protein (r={r_ac:.2f}, P={p_ac:.2g})")
axC.axhline(0, ls=":", lw=0.8, color="#64748B")
axC.set_xlabel("CPTAC C1QB Protein Abundance (log2 ratio)", fontsize=9.0, fontweight="bold")
axC.set_ylabel("Malignant State Protein Score (Z)", fontsize=9.0, fontweight="bold")
axC.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0, loc="upper left")
axC.set_title("C", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axC.spines["top"].set_visible(False); axC.spines["right"].set_visible(False)

# --- Panel D: GLASS Longitudinal Paired Evolution (n = 39 pairs) ---
axD = fig.add_subplot(gs[1, 0])
valid_g = glass_df[["d_C1QB_noC1Q_9g", "d_MES1", "d_HAVCR2"]].dropna()
r_dm, p_dm = spearmanr(valid_g["d_C1QB_noC1Q_9g"], valid_g["d_MES1"])
r_dh, p_dh = spearmanr(valid_g["d_C1QB_noC1Q_9g"], valid_g["d_HAVCR2"])
sns.regplot(x="d_C1QB_noC1Q_9g", y="d_MES1", data=valid_g,
            scatter_kws={"s": 32, "alpha": 0.82, "color": "#C84B31", "edgecolors": "white", "linewidths": 0.5},
            line_kws={"color": "#8E2D1A", "lw": 2.0}, ax=axD, label=f"ΔMES1 (r={r_dm:.2f}, P={p_dm:.1e})")
sns.regplot(x="d_C1QB_noC1Q_9g", y="d_HAVCR2", data=valid_g,
            scatter_kws={"s": 28, "alpha": 0.65, "color": "#3B7EA1", "edgecolors": "white", "linewidths": 0.5},
            line_kws={"color": "#1E4D6B", "lw": 1.8, "ls": "--"}, ax=axD, label=f"ΔHAVCR2/TIM-3 (r={r_dh:.2f}, P={p_dh:.1e})")
axD.axhline(0, ls=":", lw=0.8, color="#64748B")
axD.axvline(0, ls=":", lw=0.8, color="#64748B")
axD.set_xlabel("GLASS Within-Patient ΔC1QB+ TAM (Rec − Pri)", fontsize=9.0, fontweight="bold")
axD.set_ylabel("Within-Patient ΔMES1 / ΔTIM-3 (n = 39 pairs)", fontsize=9.0, fontweight="bold")
axD.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0, loc="upper left")
axD.set_title("D", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axD.spines["top"].set_visible(False); axD.spines["right"].set_visible(False)

# --- Panel E: GSE121810 Anti-PD-1 Exact Partial Correlation (df = 25, ctrl T-cell + GC) ---
axE = fig.add_subplot(gs[1, 1])
y_e = np.arange(len(pcorr_df))[::-1]
axE.barh(y_e + 0.18, pcorr_df["Raw_r"].values, height=0.33, color="#CBD5E1", edgecolor="#475569", linewidth=0.4, label="Raw Spearman r")
axE.barh(y_e - 0.18, pcorr_df["Partial_r_Tcell_GC"].values, height=0.33, color="#C84B31", edgecolor="#1F2937", linewidth=0.5, label="Partial r (df=25, ctrl T+GC)")
axE.axvline(0, ls="--", lw=0.9, color="#64748B")
for i, (_, r) in enumerate(pcorr_df.iterrows()):
    pv = r["Partial_p_Tcell_GC"]
    star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else "ns"))
    x_pos = max(r["Partial_r_Tcell_GC"], 0) + 0.025
    axE.text(x_pos, y_e[i] - 0.18, f"{r['Partial_r_Tcell_GC']:.2f} ({star})", va="center", fontsize=8.0,
             fontweight="bold" if pv < 0.05 else "normal")
axE.set_yticks(y_e)
axE.set_yticklabels(pcorr_df["Feature"].values, fontsize=8.2)
axE.set_xlim(-0.15, 1.18)
axE.set_xlabel("GSE121810 Anti-PD-1 rGBM Correlation (n = 29, df = 25)", fontsize=8.8, fontweight="bold")
axE.legend(frameon=True, facecolor="white", fontsize=7.8, loc="lower right")
axE.set_title("E", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axE.spines["top"].set_visible(False); axE.spines["right"].set_visible(False)

# --- Panel F: Stratified Survival Meta-Analysis (Pan-Glioma vs Pure WHO IV GBM) ---
axF = fig.add_subplot(gs[1, 2])
y_f = np.arange(len(meta_df))[::-1]
for i, (_, r) in enumerate(meta_df.iterrows()):
    col = "#C84B31" if r["Stratum"] == "Pan-Glioma" else ("#1F2937" if r["Stratum"] == "Pooled_GBM" else "#3B7EA1")
    mk = "D" if r["Stratum"] == "Pooled_GBM" else "o"
    axF.errorbar(r["HR"], y_f[i], xerr=[[r["HR"] - r["CI_lo"]], [r["CI_hi"] - r["HR"]]],
                 fmt=mk, color=col, ecolor=col, elinewidth=1.6, capsize=3.5, markersize=6.8)
    p_str = "P<1e-16" if r["p"] < 1e-16 else (f"P={r['p']:.1e}" if r["p"] < 0.001 else f"P={r['p']:.3f}")
    axF.text(r["CI_hi"] + 0.06, y_f[i], f"HR={r['HR']:.2f} ({p_str})", va="center", fontsize=8.0,
             fontweight="bold" if r["p"] < 0.05 else "normal")
axF.axvline(1.0, ls="--", lw=0.9, color="#64748B")
axF.set_yticks(y_f)
axF.set_yticklabels([f"{r['Cohort']} (n={int(r['n'])})" for _, r in meta_df.iterrows()], fontsize=8.0)
axF.set_xlim(0.5, max(meta_df["CI_hi"].max() + 0.85, 2.85))
axF.set_xlabel("Hazard Ratio per 1-SD C1QB+ TAM Score (95% CI)", fontsize=9.0, fontweight="bold")
axF.set_title("F", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axF.spines["top"].set_visible(False); axF.spines["right"].set_visible(False)

out_png = os.path.join(RES_P3, "Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png")
out_pdf = os.path.join(RES_P3, "Fig6_External_Proteomic_GLASS_AntiPD1_Meta.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print(f"Saved consolidated New Figure 6:\n  {out_png}\n  {out_pdf}")
