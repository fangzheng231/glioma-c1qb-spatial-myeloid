#!/usr/bin/env python3
"""
32c_redesign_Fig1_Rows34_Nature.py
Unified Nature-style redesign of Figure 1:
  - Row 3 (2-col): Panels E (4-Tier Funnel) & F (Myeloid Specificity Scatter)
  - Row 4 (2-col): Panels G (CPTAC Protein-mRNA Lollipop) & H (CPTAC 19-Protein Co-Variation Heatmap w/ 3-module strips)
  - Row 5 (2-col): Panels I (CPTAC C1QB vs MES1/AC Scatter) & J (CPTAC Protein State Correlation Profile across 6 states)
Every row is 2 spacious, well-proportioned columns matching Rows 1 (A-B) and 2 (C-D).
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
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
FUN_DIR  = os.path.join(BASE_DIR, "results", "07_proteomics_funnel")
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
RES_P3   = os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy")

OUT_R3_PNG = os.path.join(FUN_DIR, "Fig1_Row3_EF_Nature.png")
OUT_R4_PNG = os.path.join(RES_P3,  "Fig1_Row4_GH_Nature.png")
OUT_R5_PNG = os.path.join(RES_P3,  "Fig1_Row5_IJ_Nature.png")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#475569",
})

COL_RED   = "#B2182B"
COL_AMB   = "#D97706"
COL_BLUE  = "#2166AC"
COL_SKY   = "#4393C3"
COL_SLATE = "#64748B"

cmap_nature = mcolors.LinearSegmentedColormap.from_list(
    "NatureRdBu",
    ["#2166AC", "#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#B2182B"],
    N=256,
)

# ==============================================================================
# ROW 3: Panels E & F (2 spacious columns)
# ==============================================================================
funnel_df = pd.read_csv(os.path.join(FUN_DIR, "Proteomics_4Tier_Discovery_Funnel.csv"))
n0, n1 = 1040, 442
n2 = int(funnel_df["pass_Tier2_RNA"].sum())
n3 = int(funnel_df["pass_Tier3_MVCox"].sum())
n4 = int(funnel_df["pass_Tier4_Myeloid"].sum())

fig3 = plt.figure(figsize=(13.2, 4.15), dpi=300, facecolor="white")

ax_e = fig3.add_axes([0.195, 0.145, 0.275, 0.785])
steps = [
    "All Mapped iTRAQ DEPs\n(WHO I–IV vs. Normal)",
    "Tier 1: WHO IV Protein UP\n(Fold Change ≥ 2.0)",
    "Tier 2: TCGA RNA Concordant\n(GBM > LGG, FDR < 0.05)",
    "Tier 3: Multivariable Cox\n(Indep. OS HR > 1, P < 0.05)",
    "Tier 4: scRNA Myeloid-Specific\n(123,125-Cell Atlas, Spec ≥ 0.70)",
]
counts_e = [n0, n1, n2, n3, n4]
log_vals = [np.log10(c + 1) for c in counts_e]
bar_cols = ["#CBD5E1", "#92C5DE", "#4393C3", COL_AMB, COL_RED]

y_e = np.arange(len(steps))[::-1]
ax_e.xaxis.grid(True, linestyle="--", linewidth=0.6, color="#CBD5E1", alpha=0.85, zorder=0)
ax_e.set_axisbelow(True)
ax_e.barh(y_e, log_vals, height=0.58, color=bar_cols, edgecolor="none", zorder=2)
for i, (lv, cnt) in enumerate(zip(log_vals, counts_e)):
    is_last = (i == len(counts_e) - 1)
    ax_e.text(lv + 0.07, y_e[i], f"n = {cnt:,}", va="center", ha="left",
              fontsize=8.8, fontweight="bold", color=COL_RED if is_last else "#1F2937")

ax_e.set_yticks(y_e)
ax_e.set_yticklabels(steps, fontsize=8.4, color="#111827")
ax_e.get_yticklabels()[-1].set_fontweight("bold")
ax_e.get_yticklabels()[-1].set_color(COL_RED)
ax_e.set_xlim(0, 3.68)
ax_e.set_xticks([0, 1, 2, 3])
ax_e.set_xlabel(r"$\log_{10}$(Candidate Count + 1)", fontsize=9.0, fontweight="bold", color="#111827", labelpad=5)
ax_e.tick_params(axis="x", labelsize=8.4, colors="#1F2937")
ax_e.tick_params(axis="y", length=0, pad=6)
ax_e.spines["top"].set_visible(False)
ax_e.spines["right"].set_visible(False)

ax_f = fig3.add_axes([0.525, 0.145, 0.320, 0.785])
t3 = funnel_df[funnel_df["pass_Tier3_MVCox"] == True].copy()
t3["mye_pct_100"] = t3["sc_Myeloid_pct"] * 100.0

ax_f.add_patch(Rectangle((0.70, 50.0), 0.28, 58.0, facecolor="#FFF1F2", edgecolor="none", zorder=0))
ax_f.axvline(0.70, ls="--", lw=0.95, color="#94A3B8", zorder=1)
ax_f.axhline(50.0, ls="--", lw=0.85, color="#CBD5E1", zorder=1)
ax_f.grid(True, linestyle=":", linewidth=0.5, color="#E2E8F0", zorder=0)

for _, row in t3.iterrows():
    g = row["gene"]
    x, y = row["sc_Myeloid_SpecIdx"], row["mye_pct_100"]
    s = 42.0 + (np.clip(row["mv_HR"], 1.15, 1.45) - 1.15) * 420.0
    if g == "C1QB":
        fc, ec, lw, z = COL_RED, "#FFFFFF", 1.3, 5
    elif bool(row["pass_Tier4_Myeloid"]):
        fc, ec, lw, z = COL_AMB, "#FFFFFF", 1.0, 4
    else:
        fc, ec, lw, z = "#7B8FA1", "#FFFFFF", 0.7, 3
    ax_f.scatter([x], [y], s=s, color=fc, edgecolors=ec, linewidths=lw, alpha=0.92, zorder=z)

label_offsets = {
    "C1QB":     (-0.10, +5.5,  "right", COL_RED, True),
    "C1QC":     (+0.03, -6.5,  "left",  "#9A3412", True),
    "APOC1":    (-0.08, -3.5,  "right", "#B45309", True),
    "TYMP":     (-0.06, -10.5, "right", "#B45309", True),
    "SERPINA1": (+0.03, +5.0,  "left",  "#B45309", False),
    "LYZ":      (+0.03, -1.5,  "left",  "#B45309", False),
    "ITGAM":    (-0.03, -4.5,  "right", "#B45309", False),
    "HSPB1":    (-0.04, +5.5,  "right", "#475569", False),
    "RAB27A":   (+0.05, -2.5,  "left",  "#475569", False),
    "CHI3L1":   (+0.08, +12.5, "left",  "#475569", False),
}
for g, (dx, dy, ha, col, is_b) in label_offsets.items():
    sub = t3[t3["gene"] == g]
    if len(sub) == 0:
        continue
    r = sub.iloc[0]
    x0, y0 = r["sc_Myeloid_SpecIdx"], r["mye_pct_100"]
    lbl = f"{g}\n(HR={r['mv_HR']:.2f}, IV={r['FC_IV']:.1f}×)"
    ax_f.annotate(
        lbl, xy=(x0, y0), xytext=(x0 + dx, y0 + dy),
        ha=ha, va="center", fontsize=6.9 if g != "C1QB" else 7.4,
        fontweight="bold" if is_b else "normal", color=col,
        arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6, shrinkA=1, shrinkB=4),
        zorder=6,
    )

ax_f.set_xlim(-0.02, 0.96)
ax_f.set_ylim(-5, 108)
ax_f.set_xlabel("Single-Cell Myeloid Specificity Index [Myeloid / (Myeloid + Max Other)]", fontsize=8.6, fontweight="bold", color="#111827", labelpad=5)
ax_f.set_ylabel("Myeloid Cells Expressing Gene (%)", fontsize=8.8, fontweight="bold", color="#111827")
ax_f.tick_params(labelsize=8.3, colors="#1F2937")
ax_f.spines["top"].set_visible(False)
ax_f.spines["right"].set_visible(False)

leg_f = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_RED, markersize=7.5, label="C1QB (Lead Target)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_AMB, markersize=7.0, label="Tier-4 Myeloid (n = 6)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#7B8FA1", markersize=6.5, label="Non-Myeloid / Ubiquitous"),
]
ax_f.legend(handles=leg_f, loc="upper left", bbox_to_anchor=(1.02, 0.98),
            frameon=False, fontsize=7.8, title="Candidate Class", title_fontsize=8.2)
ax_f.text(1.04, 0.56, "Point size:\nMultivar. Cox HR\n(1.18 – 1.43)", transform=ax_f.transAxes,
          fontsize=7.6, color="#475569", va="top", ha="left")

fig3.savefig(OUT_R3_PNG, dpi=300, facecolor="white")
plt.close(fig3)
print(f"Saved Row 3 (E & F): {OUT_R3_PNG}")

# ==============================================================================
# ROW 4: Panels G (CPTAC Lollipop) & H (CPTAC Co-Variation Heatmap w/ Module Strips)
# ==============================================================================
conc_df = pd.read_csv(os.path.join(RES_P3, "CPTAC_Protein_RNA_Concordance.csv"))
prot    = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
state_df = pd.read_csv(os.path.join(RES_P3, "CPTAC_Protein_State_Correlations.csv"))

fig4 = plt.figure(figsize=(13.2, 4.45), dpi=300, facecolor="white")

# --- Panel G (Left, spacious!) ---
ax_g = fig4.add_axes([0.085, 0.140, 0.365, 0.805])
c_plot = conc_df.sort_values("spearman_r", ascending=True).reset_index(drop=True)
y_g = np.arange(len(c_plot))

ax_g.xaxis.grid(True, linestyle="--", linewidth=0.6, color="#CBD5E1", alpha=0.85, zorder=0)
ax_g.set_axisbelow(True)

for i, row in c_plot.iterrows():
    g = row["gene"]
    rv = row["spearman_r"]
    is_lead = (g == "C1QB")
    col = COL_RED if is_lead else (COL_AMB if bool(row["in_7funnel"]) else COL_SKY)
    ax_g.plot([0, rv], [i, i], color=col, lw=2.6 if is_lead else 2.0, alpha=0.88, solid_capstyle="round", zorder=2)
    ax_g.scatter([rv], [i], s=95 if is_lead else 62, color=col, edgecolors="#FFFFFF", linewidths=1.0, zorder=3)
    ax_g.text(rv + 0.025, i, f"r = {rv:.2f}", va="center", ha="left",
              fontsize=8.2, fontweight="bold" if is_lead else "normal",
              color=COL_RED if is_lead else "#1F2937")

ax_g.set_yticks(y_g)
ax_g.set_yticklabels(c_plot["gene"].values, fontsize=8.6, color="#111827")
for tl, g in zip(ax_g.get_yticklabels(), c_plot["gene"].values):
    if g == "C1QB":
        tl.set_fontweight("bold")
        tl.set_color(COL_RED)

ax_g.set_xlim(0, 1.05)
ax_g.set_ylim(-0.65, len(c_plot) - 0.35)
ax_g.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax_g.tick_params(axis="x", labelsize=8.6, colors="#1F2937")
ax_g.tick_params(axis="y", length=0, pad=6)
ax_g.set_xlabel("CPTAC-GBM Protein–mRNA Spearman r (n = 99)", fontsize=9.2, fontweight="bold", color="#111827", labelpad=5)
ax_g.spines["top"].set_visible(False)
ax_g.spines["right"].set_visible(False)

leg_g = [
    Line2D([0], [0], marker="o", color=COL_RED, lw=2.0, markersize=6.5, markeredgecolor="#FFFFFF", label="C1QB (Lead Target)"),
    Line2D([0], [0], marker="o", color=COL_AMB, lw=1.8, markersize=6.0, markeredgecolor="#FFFFFF", label="Tier-4 Myeloid Funnel"),
    Line2D([0], [0], marker="o", color=COL_SKY, lw=1.8, markersize=6.0, markeredgecolor="#FFFFFF", label="Other Myeloid / Comp."),
]
ax_g.legend(handles=leg_g, loc="lower right", frameon=True, facecolor="#FFFFFF",
            edgecolor="#E2E8F0", framealpha=0.96, fontsize=8.0, handlelength=1.4, borderpad=0.5)

# --- Panel H (Right, spacious square heatmap with 3-module color strips!) ---
ax_h = fig4.add_axes([0.565, 0.165, 0.320, 0.785])
hm_genes = [g for g in ["C1QA", "C1QB", "C1QC", "C3", "CD163", "APOE", "ITGAM", "ITGB2", "TYMP",
                        "CHI3L1", "ANXA2", "CD44", "VIM", "FN1", "S100A4",
                        "GFAP", "AQP4", "OLIG2", "SOX10"] if g in prot.columns]
corr_mat = prot[hm_genes].corr(method="spearman")
norm_h = mcolors.TwoSlopeNorm(vmin=-0.8, vcenter=0.0, vmax=0.9)

im_h = ax_h.imshow(corr_mat.values, cmap=cmap_nature, norm=norm_h, aspect="equal", interpolation="nearest")
n_h = len(hm_genes)
ax_h.set_xticks(np.arange(-0.5, n_h, 1), minor=True)
ax_h.set_yticks(np.arange(-0.5, n_h, 1), minor=True)
ax_h.grid(which="minor", color="#FFFFFF", linestyle="-", linewidth=0.8)
ax_h.tick_params(which="minor", length=0)

for sep in [8.5, 14.5]:
    ax_h.axhline(sep, color="#1F2937", lw=1.0, alpha=0.75)
    ax_h.axvline(sep, color="#1F2937", lw=1.0, alpha=0.75)

# Left-side module color strips matching Panel C
mod_strips = [
    ("Myeloid / Comp.", COL_RED,  -0.42, 8.42),
    ("MES1",            COL_AMB,   8.58, 14.42),
    ("Glial",           COL_BLUE, 14.58, 18.42),
]
for m_lbl, m_col, y0_m, y1_m in mod_strips:
    ax_h.add_patch(Rectangle((-3.95, y0_m), 0.55, y1_m - y0_m,
                             facecolor=m_col, edgecolor="none", clip_on=False))
    ax_h.text(-4.25, (y0_m + y1_m) / 2.0, m_lbl, ha="right", va="center", rotation=90,
              fontsize=7.6, fontweight="bold", color=m_col, clip_on=False)

ax_h.set_xticks(range(n_h))
ax_h.set_yticks(range(n_h))
ax_h.set_xticklabels(hm_genes, rotation=45, ha="right", fontsize=7.6, color="#111827")
ax_h.set_yticklabels(hm_genes, fontsize=7.6, color="#111827")
for tl in ax_h.get_xticklabels() + ax_h.get_yticklabels():
    if tl.get_text() == "C1QB":
        tl.set_fontweight("bold")
        tl.set_color(COL_RED)
ax_h.tick_params(axis="both", length=0, pad=3)
for sp in ax_h.spines.values():
    sp.set_edgecolor("#CBD5E1")
    sp.set_linewidth(0.8)

cax_h = fig4.add_axes([0.892, 0.240, 0.014, 0.630])
cb_h = fig4.colorbar(im_h, cax=cax_h, ticks=[-0.8, -0.4, 0.0, 0.4, 0.8])
cb_h.outline.set_linewidth(0.75)
cb_h.outline.set_edgecolor("#475569")
cb_h.ax.tick_params(labelsize=8.0, length=2.5, width=0.75, colors="#1F2937")
cb_h.set_label("CPTAC Protein Spearman r (n = 99)", fontsize=8.6, fontweight="bold", color="#111827", labelpad=5)

fig4.savefig(OUT_R4_PNG, dpi=300, facecolor="white")
plt.close(fig4)
print(f"Saved Row 4 (G & H): {OUT_R4_PNG}")

# ==============================================================================
# ROW 5: Panels I (CPTAC Scatter) & J (CPTAC All-State Protein Correlation Profile)
# ==============================================================================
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

fig5 = plt.figure(figsize=(13.2, 3.85), dpi=300, facecolor="white")

# --- Panel I (Left, spacious scatter!) ---
ax_i = fig5.add_axes([0.085, 0.165, 0.385, 0.775])
r_m1, p_m1 = spearmanr(valid_c["C1QB_Prot"], valid_c["MES1_Prot"])
r_ac, p_ac = spearmanr(valid_c["C1QB_Prot"], valid_c["AC_Prot"])

ax_i.grid(True, linestyle=":", linewidth=0.6, color="#E2E8F0", zorder=0)
ax_i.axhline(0, ls="--", lw=0.9, color="#94A3B8", zorder=1)

sns.regplot(x="C1QB_Prot", y="MES1_Prot", data=valid_c,
            scatter_kws={"s": 42, "alpha": 0.86, "color": COL_RED, "edgecolors": "#FFFFFF", "linewidths": 0.65, "zorder": 3},
            line_kws={"color": "#881337", "lw": 2.3, "zorder": 4},
            ax=ax_i, label=f"MES1 Protein (r = {r_m1:.2f}, P = {p_m1:.1e})")
sns.regplot(x="C1QB_Prot", y="AC_Prot", data=valid_c,
            scatter_kws={"s": 34, "alpha": 0.62, "color": COL_BLUE, "edgecolors": "#FFFFFF", "linewidths": 0.55, "zorder": 2},
            line_kws={"color": "#1E40AF", "lw": 2.0, "ls": "--", "zorder": 3},
            ax=ax_i, label=f"AC Protein (r = {r_ac:.2f}, P = {p_ac:.2g})")

ax_i.set_xlabel(r"CPTAC-GBM C1QB Protein Abundance ($\log_2$ ratio, n = 99)", fontsize=9.1, fontweight="bold", color="#111827", labelpad=5)
ax_i.set_ylabel("Malignant State Protein Score (Z)", fontsize=9.1, fontweight="bold", color="#111827")
ax_i.tick_params(labelsize=8.6, colors="#1F2937")
ax_i.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", framealpha=0.96,
            fontsize=8.3, loc="upper left", borderpad=0.5)
ax_i.spines["top"].set_visible(False)
ax_i.spines["right"].set_visible(False)

# --- Panel J (Right, CPTAC Protein Correlation Profile across All 6 States & 3 Myeloid Axes) ---
ax_j = fig5.add_axes([0.600, 0.165, 0.375, 0.775])

feat_order = ["MES1_Prot", "MES2_Prot", "GC_Prot", "OPC_Prot", "AC_Prot", "NPC_Prot"]
feat_names = [
    "MES1 (Mesenchymal)",
    "MES2 (Hypoxia-MES)",
    "Glucocorticoid (GC)",
    "OPC-like",
    "AC-like (Astrocytic)",
    "NPC-like (Neural)",
]
targets = [
    ("C1QB_Prot",       "C1QB Protein",            COL_RED,   +0.25),
    ("Complement_Prot", "Complement 4-gene Prot.", COL_AMB,    0.00),
    ("TAM_noC1Q_Prot",  "TAM 9-gene (no-C1Q)",     COL_BLUE,  -0.25),
]

y_j = np.arange(len(feat_order))[::-1]
for i in y_j:
    if i % 2 == 1:
        ax_j.axhspan(i - 0.45, i + 0.45, color="#F8FAFC", zorder=0)

ax_j.xaxis.grid(True, linestyle="--", linewidth=0.55, color="#CBD5E1", alpha=0.85, zorder=0)
ax_j.axvline(0, color="#334155", lw=1.0, zorder=1)
ax_j.set_axisbelow(True)

for tgt_key, tgt_lbl, col, y_off in targets:
    sub_t = state_df[state_df["target"] == tgt_key].set_index("feature")
    vals_j = [float(sub_t.loc[f, "spearman_r"]) for f in feat_order]
    pvs_j  = [float(sub_t.loc[f, "pvalue"]) for f in feat_order]
    ax_j.barh(y_j + y_off, vals_j, height=0.22, color=col, alpha=0.90, edgecolor="none", label=tgt_lbl, zorder=2)
    for idx_k, (vv, pv) in enumerate(zip(vals_j, pvs_j)):
        star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
        if star:
            xp = vv + 0.025 if vv >= 0 else vv - 0.025
            ha = "left" if vv >= 0 else "right"
            ax_j.text(xp, y_j[idx_k] + y_off, star, va="center", ha=ha,
                      fontsize=7.8, fontweight="bold", color=col, zorder=3)

ax_j.set_yticks(y_j)
ax_j.set_yticklabels(feat_names, fontsize=8.6, color="#111827")
ax_j.get_yticklabels()[0].set_fontweight("bold")
ax_j.get_yticklabels()[0].set_color(COL_RED)
ax_j.set_xlim(-0.58, 0.90)
ax_j.set_xticks([-0.5, -0.25, 0.0, 0.25, 0.5, 0.75])
ax_j.tick_params(axis="x", labelsize=8.4, colors="#1F2937")
ax_j.tick_params(axis="y", length=0, pad=6)
ax_j.set_xlabel("CPTAC-GBM Protein Spearman r (n = 99)", fontsize=9.1, fontweight="bold", color="#111827", labelpad=5)
ax_j.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", framealpha=0.96,
            fontsize=7.8, loc="lower right", borderpad=0.45)
ax_j.spines["top"].set_visible(False)
ax_j.spines["right"].set_visible(False)

fig5.savefig(OUT_R5_PNG, dpi=300, facecolor="white")
plt.close(fig5)
print(f"Saved Row 5 (I & J): {OUT_R5_PNG}")
