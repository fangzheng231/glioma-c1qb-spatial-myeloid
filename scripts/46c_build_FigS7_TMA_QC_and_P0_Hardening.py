#!/usr/bin/env python3
"""
46c_build_FigS7_TMA_QC_and_P0_Hardening.py
Build Supplementary Figure S7 (V13 P0 Hardening & TMA Quality Control, A-D):
  A: 72-patient TMA QC (segmented IBA1+ cells & tissue area across WHO I-IV; 74 cores -> 72 patients)
  B: Leave-C1QB-out & Leave-self-out CN1 vs CN2 paired single-cell C1QB intensity (n=47, +22.9%, P=6.82e-06; DAPI P=0.220)
  C: Per-patient abundance-matched Random Labelling spatial null model (n=66, median Z=+6.32, P=2.79e-09)
  D: GSE237183 3-stratum audit (All 11 / 5 IDH-wt GBM / 6 IDH-mut) & unified cross-scale Delta-r (Comp - CD163/SPP1)
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
P0_DIR   = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v13_p0_hardening")
MEGA_DIR = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")

plt.rcParams.update({
    "font.family": "Arial",
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#334155",
    "pdf.fonttype": 42,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

COL_RED   = "#B2182B"
COL_AMB   = "#D97706"
COL_BLUE  = "#2166AC"
COL_TEAL  = "#0F766E"
COL_SLATE = "#64748B"

df_qc   = pd.read_csv(os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"))
df_lco  = pd.read_csv(os.path.join(P0_DIR, "P0_2_LeaveC1QBout_CN1_vs_CN2_Paired.csv"))
df_null = pd.read_csv(os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"))
df_dr   = pd.read_csv(os.path.join(P0_DIR, "P0_4_Unified_Complement_minus_Scavenger_DeltaR.csv"))

fig = plt.figure(figsize=(12.2, 9.2), dpi=300, facecolor="white")

# --- Panel A: TMA Core QC (IBA1+ cells & tissue area across WHO grades) ---
ax_a = fig.add_axes([0.075, 0.565, 0.385, 0.365])
grade_ord = ["I", "II", "III", "IV"]
pal_g = ["#4E79A7", "#59A14F", "#F28E2B", "#E15759"]
# Patient-level summed IBA1+ cells & area
pat_qc = df_qc.groupby(["Sample_ID", "WHO_grade"], as_index=False).agg(
    n_cells=("n_IBA1_cells", "sum"), area=("tissue_area_mm2", "sum")
)
pat_qc["density"] = pat_qc["n_cells"] / pat_qc["area"]
grps_a = [pat_qc.loc[pat_qc["WHO_grade"] == g, "n_cells"].values / 1000.0 for g in grade_ord]
_, kw_a = stats.kruskal(*grps_a)
bp = ax_a.boxplot(grps_a, positions=range(4), widths=0.42, patch_artist=True, showfliers=False,
                  medianprops=dict(color="#111111", lw=1.6))
for bi, p in enumerate(bp["boxes"]):
    p.set_facecolor(pal_g[bi]); p.set_alpha(0.60); p.set_edgecolor("#222")
rng = np.random.default_rng(42)
for gi, vals in enumerate(grps_a):
    ax_a.scatter(gi + rng.uniform(-0.14, 0.14, len(vals)), vals, s=16, color=pal_g[gi], edgecolors="#222", lw=0.4, alpha=0.85, zorder=4)
ax_a.set_xticks(range(4)); ax_a.set_xticklabels([f"WHO {g}\n(n={len(grps_a[i])})" for i, g in enumerate(grade_ord)], fontsize=8.4, fontweight="bold")
ax_a.set_ylabel("Segmented IBA1+ Myeloid Cells per Patient (×10³)", fontsize=8.6, fontweight="bold")
ax_a.set_title(f"72-Patient TMA QC (659,784 Cells; KW P = {kw_a:.3f}, NS)", fontsize=9.2, fontweight="bold", pad=6)
ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
ax_a.grid(axis="y", ls=":", alpha=0.35)
ax_a.text(-0.16, 1.07, "A", transform=ax_a.transAxes, fontsize=14, fontweight="bold", color="#111827")

# --- Panel B: Leave-C1QB-out & Leave-self-out Paired C1QB Intensity (n = 47) ---
ax_b = fig.add_axes([0.575, 0.565, 0.385, 0.365])
_, w_p = stats.wilcoxon(df_lco["C1QB_CN1_mean"], df_lco["C1QB_CN2_mean"])
_, wd_p = stats.wilcoxon(df_lco["DAPI_CN1_mean"], df_lco["DAPI_CN2_mean"])
n_gt = int((df_lco["C1QB_CN1_mean"] > df_lco["C1QB_CN2_mean"]).sum())
pct_hi = 100.0 * (df_lco["C1QB_CN1_mean"].median() / df_lco["C1QB_CN2_mean"].median() - 1.0)

for _, r in df_lco.iterrows():
    col_l = COL_RED if r["C1QB_CN1_mean"] > r["C1QB_CN2_mean"] else "#94A3B8"
    ax_b.plot([0, 1], [r["C1QB_CN2_mean"], r["C1QB_CN1_mean"]], color=col_l, lw=0.85, alpha=0.45, zorder=2)
bp_b = ax_b.boxplot([df_lco["C1QB_CN2_mean"].values, df_lco["C1QB_CN1_mean"].values],
                    positions=[0, 1], widths=0.32, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#111", lw=1.8))
bp_b["boxes"][0].set_facecolor("#7C3AED"); bp_b["boxes"][0].set_alpha(0.60)
bp_b["boxes"][1].set_facecolor(COL_RED);   bp_b["boxes"][1].set_alpha(0.65)
ax_b.set_xticks([0, 1])
ax_b.set_xticklabels(["CN2 (TMEM119+ MG)\n[Leave-C1QB-out]", "CN1 (CD14+CD68+ TAM)\n[Leave-C1QB-out]"], fontsize=8.3, fontweight="bold")
ax_b.set_ylabel("Within-Patient Single-Cell C1QB Intensity (a.u.)", fontsize=8.6, fontweight="bold")
ax_b.set_title("Leave-C1QB-out & Leave-Self-Out CN Validation", fontsize=9.2, fontweight="bold", pad=6)
ax_b.text(0.5, 0.94, f"+{pct_hi:.1f}% ({n_gt}/{len(df_lco)} CN1 > CN2)\nPaired Wilcoxon P = {w_p:.2e}\nDAPI control P = {wd_p:.3f} (NS)",
          transform=ax_b.transAxes, ha="center", va="top", fontsize=7.8, fontweight="bold",
          bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF5F0", edgecolor=COL_RED, lw=0.75))
ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
ax_b.grid(axis="y", ls=":", alpha=0.35)
ax_b.text(-0.16, 1.07, "B", transform=ax_b.transAxes, fontsize=14, fontweight="bold", color="#111827")

# --- Panel C: Abundance-Matched Random Labelling Spatial Null Model (n = 66) ---
ax_c = fig.add_axes([0.075, 0.105, 0.385, 0.355])
grps_z = [df_null.loc[df_null["WHO_grade"] == g, "Z_MaxIsland"].values for g in grade_ord]
_, p_z0 = stats.wilcoxon(df_null["Z_MaxIsland"].values, alternative="greater")
_, kw_z = stats.kruskal(*grps_z)
ax_c.axhline(0.0, ls="--", lw=0.9, color="#64748B", label="Random null (Z = 0)")
ax_c.axhline(2.0, ls=":", lw=0.9, color=COL_RED, label="Significance threshold (Z = 2)")
bp_c = ax_c.boxplot(grps_z, positions=range(4), widths=0.42, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#111", lw=1.6))
for bi, p in enumerate(bp_c["boxes"]):
    p.set_facecolor(pal_g[bi]); p.set_alpha(0.60); p.set_edgecolor("#222")
for gi, vals in enumerate(grps_z):
    ax_c.scatter(gi + rng.uniform(-0.14, 0.14, len(vals)), vals, s=16, color=pal_g[gi], edgecolors="#222", lw=0.4, alpha=0.85, zorder=4)
ax_c.set_xticks(range(4)); ax_c.set_xticklabels([f"WHO {g}\n(n={len(grps_z[i])})" for i, g in enumerate(grade_ord)], fontsize=8.4, fontweight="bold")
ax_c.set_ylabel("Abundance-Adjusted Spatial Z-Score (Max TAM Island)", fontsize=8.4, fontweight="bold")
ax_c.set_title("Random Labelling Spatial Null Model (200 Perms/Core)", fontsize=9.2, fontweight="bold", pad=6)
ax_c.text(0.5, 0.96, f"All patients (n={len(df_null)}): median Z = +{df_null['Z_MaxIsland'].median():.2f} (51/66 Z > 2)\nOne-sample vs. 0: P = {p_z0:.2e} | Across grades KW P = {kw_z:.3f}",
          transform=ax_c.transAxes, ha="center", va="top", fontsize=7.4, fontweight="bold",
          bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.7))
ax_c.legend(loc="lower right", frameon=False, fontsize=7.3)
ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)
ax_c.grid(axis="y", ls=":", alpha=0.35)
ax_c.text(-0.16, 1.07, "C", transform=ax_c.transAxes, fontsize=14, fontweight="bold", color="#111827")

# --- Panel D: Unified Cross-Scale Delta-r = r(Comp) - r(CD163/SPP1) Heatmap ---
ax_d = fig.add_axes([0.575, 0.125, 0.365, 0.335])
sub_dr = df_dr[df_dr["Scav_Prog"] == "CD163_SPP1"]
col_ord = ["Visium_All_11", "Visium_IDHwt_GBM_5", "Visium_IDHmut_6", "TCGA_GBM_121", "CPTAC_GBM_99", "GLASS_39_3cov", "scRNA_Donor_23_MES2"]
col_lbl = ["Visium\nAll (11)", "Visium\nGBM (5)", "Visium\nIDHmut (6)", "TCGA\nGBM (121)", "CPTAC\nProt (99)", "GLASS Δ\n(39 pairs)", "scRNA PB\n(23)"]
row_ord = ["C1Q_3g", "Comp_4g", "TAM_7", "MP3", "Curated_Comp"]
row_lbl = ["C1Q (3g)", "Comp. (4g)", "TAM-7", "MP3 (NMF)", "Curated Comp."]
piv = sub_dr.pivot(index="Comp_Prog", columns="Cohort", values="Delta_r_Comp_minus_Scav").loc[row_ord, col_ord]
sns.heatmap(piv, ax=ax_d, cmap="RdBu_r", center=0.0, vmin=-0.65, vmax=0.30, annot=True, fmt="+.2f",
            xticklabels=col_lbl, yticklabels=row_lbl, linewidths=0.5, linecolor="white",
            cbar_kws={"label": "Δr = r(Comp) − r(CD163/SPP1)", "shrink": 0.85}, annot_kws={"fontsize": 7.4})
ax_d.tick_params(axis="x", labelsize=7.3, rotation=22); plt.setp(ax_d.get_xticklabels(), ha="right")
ax_d.tick_params(axis="y", labelsize=8.0, rotation=0)
ax_d.set_xlabel(""); ax_d.set_ylabel("")
ax_d.set_title("Unified Cross-Scale Δr: Spatial (+) vs. Bulk/Longitudinal (−)", fontsize=9.0, fontweight="bold", pad=6)
ax_d.text(-0.22, 1.07, "D", transform=ax_d.transAxes, fontsize=14, fontweight="bold", color="#111827")

out_png = os.path.join(MEGA_DIR, "FigS7_TMA_QC_and_P0_Hardening.png")
out_pdf = os.path.join(MEGA_DIR, "FigS7_TMA_QC_and_P0_Hardening.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
fig.savefig(out_pdf, facecolor="white")
plt.close(fig)
print("Saved:", out_png)
