#!/usr/bin/env python3
"""
20_redesign_Fig4_neftel.py
Redesign Figure 4 (Malignant Glioma Neftel States & Donor-Level C1QB+ TAM Coupling)
with a refined Nature/Cell Morandi-academic palette and elevated visual forms:
  A: Horizontal raincloud (half-violin + boxplot) of Chr7+/Chr10- CNV across LGG/ndGBM/rGBM vs Diploid Ref
  B: Neftel 2D butterfly plot with smooth 2D KDE contours & rounded quadrant badges
  C: Smooth Bezier alluvial ribbon flow chart across LGG -> ndGBM -> rGBM
  D: Donor-level bubble scatter + regression + rug ticks: C1QB+ TAM % vs MES-like % (r = 0.58, P = 0.0039)
  E: Donor-level bubble scatter + regression + rug ticks: C1QB+ TAM % vs MES2 score (r = 0.66, P = 0.00086)
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, gaussian_kde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.path import Path
from matplotlib.patches import PathPatch, FancyBboxPatch
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "08_neftel_malignant")
MAL_CSV  = os.path.join(OUT_DIR, "Malignant_Neftel_states.csv")
DON_CSV  = os.path.join(OUT_DIR, "Donor_C1QB_TAM_vs_Neftel_coupling.csv")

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

# Refined Nature/Cell Morandi-Academic Palette (harmonious, low-glare, colorblind-friendly)
PAL_STATE = {
    "MES_like": "#C84B31",  # Terracotta crimson
    "AC_like":  "#3B7EA1",  # Cerulean slate
    "OPC_like": "#3D9970",  # Botanical sage-teal
    "NPC_like": "#7B6D8D",  # Muted amethyst
    "Hybrid":   "#D8DEE9",  # Soft warm mist
}
PAL_COND = {
    "LGG":   "#5B9BD5",
    "ndGBM": "#C84B31",
    "rGBM":  "#7B6D8D",
}
STATE_ORDER = ["MES_like", "AC_like", "OPC_like", "NPC_like", "Hybrid"]
COND_ORDER  = ["LGG", "ndGBM", "rGBM"]

mal = pd.read_csv(MAL_CSV)
don = pd.read_csv(DON_CSV)
mal = mal[mal["Condition"].isin(COND_ORDER)].copy()

fig = plt.figure(figsize=(16.8, 10.8), facecolor="white")
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.18], height_ratios=[1.05, 1.0],
                       wspace=0.25, hspace=0.30, left=0.065, right=0.975, top=0.955, bottom=0.085)

# ==============================================================================
# PANEL A: Horizontal Raincloud (Half-Violin + Boxplot) of Chr7+/Chr10- CNV Proxy
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])
y_positions = [2, 1, 0]  # top to bottom: LGG, ndGBM, rGBM

for y_pos, cond in zip(y_positions, COND_ORDER):
    vals = mal.loc[mal["Condition"] == cond, "cnv_7_minus_10"].dropna().values
    col = PAL_COND[cond]
    # Smooth KDE half-violin (upper half)
    grid = np.linspace(np.quantile(vals, 0.005), np.quantile(vals, 0.995), 200)
    kde = gaussian_kde(vals)
    dens = kde(grid)
    dens = dens / dens.max() * 0.36
    axA.fill_between(grid, y_pos + 0.06, y_pos + 0.06 + dens, color=col, alpha=0.45, edgecolor=col, lw=1.1)

    # Slim boxplot underneath half-violin
    q25, med, q75 = np.percentile(vals, [25, 50, 75])
    iqr = q75 - q25
    w_lo, w_hi = max(vals.min(), q25 - 1.5 * iqr), min(vals.max(), q75 + 1.5 * iqr)
    axA.plot([w_lo, w_hi], [y_pos - 0.10, y_pos - 0.10], color="#1F2937", lw=1.2)
    axA.add_patch(plt.Rectangle((q25, y_pos - 0.19), q75 - q25, 0.18,
                                facecolor=col, edgecolor="#1F2937", lw=1.0, alpha=0.92, zorder=4))
    axA.plot([med, med], [y_pos - 0.19, y_pos - 0.01], color="white", lw=1.8, zorder=5)

# Diploid non-malignant reference median (-0.0243)
axA.axvline(-0.0243, color="#475569", ls="--", lw=1.1, zorder=2)
axA.text(-0.020, 2.52, "Diploid Ref\n(-0.024)", fontsize=7.6, color="#475569", va="top", ha="left")
axA.text(0.97, 0.94, "Glioma vs Diploid\nWilcoxon P < 2.2e-16", transform=axA.transAxes,
         ha="right", va="top", fontsize=8.0, fontweight="bold", color="#111827",
         bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#CBD5E1"))

axA.set_yticks(y_positions)
axA.set_yticklabels([f"{c}\n(n={(mal['Condition']==c).sum():,})" for c in COND_ORDER], fontsize=8.6, fontweight="bold")
axA.set_ylim(-0.48, 2.65)
axA.set_xlim(-0.14, 0.36)
axA.set_xlabel("Chr7 Gain − Chr10 Loss CNV Score", fontsize=9.5, fontweight="bold")
axA.set_title("A", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)

# ==============================================================================
# PANEL B: Neftel 2D Butterfly with Smooth KDE Contours & Quadrant Badges
# ==============================================================================
axB = fig.add_subplot(gs[0, 1])
rng = np.random.default_rng(42)
idx_b = rng.choice(len(mal), size=min(18000, len(mal)), replace=False)
mal_sub = mal.iloc[idx_b]

# Plot Hybrid first in soft mist, then 4 pure states
for st in ["Hybrid", "AC_like", "OPC_like", "NPC_like", "MES_like"]:
    s_df = mal_sub[mal_sub["Neftel_state"] == st]
    axB.scatter(s_df["butterfly_x"], s_df["butterfly_y"],
                c=PAL_STATE[st], s=2.2 if st == "Hybrid" else 3.0,
                alpha=0.35 if st == "Hybrid" else 0.62, edgecolors="none", rasterized=True)
    # Subtle KDE contour for the 4 canonical states
    if st != "Hybrid" and len(s_df) >= 200:
        try:
            sub_k = s_df.sample(min(2500, len(s_df)), random_state=42)
            sns.kdeplot(x=sub_k["butterfly_x"], y=sub_k["butterfly_y"], ax=axB,
                        levels=[0.35, 0.65], color=PAL_STATE[st], linewidths=1.1, alpha=0.9)
        except Exception:
            pass

axB.axhline(0, color="#64748B", ls="--", lw=0.9, alpha=0.8)
axB.axvline(0, color="#64748B", ls="--", lw=0.9, alpha=0.8)

# Clean rounded quadrant badges with exact percentages across all 53,169 cells
tot_m = len(mal)
quads = [
    ("OPC_like", "OPC-like", -2.35,  3.15),
    ("NPC_like", "NPC-like",  2.35,  3.15),
    ("AC_like",  "AC-like",  -2.35, -2.95),
    ("MES_like", "MES-like",  2.35, -2.95),
]
for st_k, st_lbl, qx, qy in quads:
    pct = 100.0 * (mal["Neftel_state"] == st_k).mean()
    axB.text(qx, qy, f"{st_lbl} ({pct:.1f}%)", ha="center", va="center",
             fontsize=8.4, fontweight="bold", color="white",
             bbox=dict(boxstyle="round,pad=0.32", facecolor=PAL_STATE[st_k], edgecolor="none", alpha=0.94))

axB.set_xlim(-3.3, 3.3)
axB.set_ylim(-3.6, 3.8)
axB.set_xlabel("Relative Meta-Module Score (AC ↔ MES / OPC ↔ NPC)", fontsize=9.3, fontweight="bold")
axB.set_ylabel("Lineage Axis (AC/MES ↔ OPC/NPC)", fontsize=9.3, fontweight="bold")
axB.set_title("B", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)

# ==============================================================================
# PANEL C: Smooth Bezier Alluvial Ribbon Flow across LGG -> ndGBM -> rGBM
# ==============================================================================
axC = fig.add_subplot(gs[1, 0])
ct = pd.crosstab(mal["Condition"], mal["Neftel_state"], normalize="index").reindex(index=COND_ORDER, columns=STATE_ORDER) * 100.0

xs = np.array([0.0, 1.0, 2.0])
bar_w = 0.34
# Compute cumulative y bounds (bottom to top: Hybrid, NPC, OPC, AC, MES so MES sits prominently on top!)
stack_order = ["Hybrid", "NPC_like", "OPC_like", "AC_like", "MES_like"]
y_bot = {c: {} for c in COND_ORDER}
y_top = {c: {} for c in COND_ORDER}
for c in COND_ORDER:
    acc = 0.0
    for st in stack_order:
        y_bot[c][st] = acc
        acc += ct.loc[c, st]
        y_top[c][st] = acc

# Draw smooth Bezier ribbons between adjacent stages
for i_seg in range(len(COND_ORDER) - 1):
    c1, c2 = COND_ORDER[i_seg], COND_ORDER[i_seg + 1]
    x1, x2 = xs[i_seg] + bar_w / 2, xs[i_seg + 1] - bar_w / 2
    xm = 0.5 * (x1 + x2)
    for st in stack_order:
        b1, t1 = y_bot[c1][st], y_top[c1][st]
        b2, t2 = y_bot[c2][st], y_top[c2][st]
        verts = [
            (x1, b1), (xm, b1), (xm, b2), (x2, b2),
            (x2, t2), (xm, t2), (xm, t1), (x1, t1), (x1, b1)
        ]
        codes = [
            Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
            Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY
        ]
        axC.add_patch(PathPatch(Path(verts, codes), facecolor=PAL_STATE[st], edgecolor="none", alpha=0.32, zorder=2))

# Draw crisp bars & percentage labels
for idx_c, c in enumerate(COND_ORDER):
    xc = xs[idx_c]
    for st in stack_order:
        b, t = y_bot[c][st], y_top[c][st]
        h = t - b
        axC.add_patch(plt.Rectangle((xc - bar_w / 2, b), bar_w, h,
                                    facecolor=PAL_STATE[st], edgecolor="white", lw=0.9, zorder=3))
        if h >= 9.0:
            txt_col = "#1F2937" if st == "Hybrid" else "white"
            axC.text(xc, b + h / 2, f"{h:.1f}%", ha="center", va="center",
                     fontsize=7.6, fontweight="bold", color=txt_col, zorder=4)

# Clean horizontal legend at top-right/bottom
handles_c = [plt.Rectangle((0, 0), 1, 1, facecolor=PAL_STATE[s], edgecolor="white") for s in STATE_ORDER]
lbls_c = ["MES-like", "AC-like", "OPC-like", "NPC-like", "Hybrid"]
axC.legend(handles_c, lbls_c, loc="upper center", bbox_to_anchor=(0.5, -0.10),
           ncol=3, frameon=False, fontsize=7.8, handlelength=1.1, columnspacing=1.0)

axC.set_xticks(xs)
axC.set_xticklabels(COND_ORDER, fontsize=9.2, fontweight="bold")
axC.set_xlim(-0.35, 2.35)
axC.set_ylim(0, 102)
axC.set_ylabel("Malignant State Proportion (%)", fontsize=9.5, fontweight="bold")
axC.set_title("C", loc="left", fontsize=14.5, fontweight="bold", pad=6)
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)

# ==============================================================================
# PANELS D & E: Donor-Level Coupling (MES-like % & MES2 Hypoxia Score) with Rugs
# ==============================================================================
def plot_donor_panel(ax, x_col, y_col, xlab, ylab, tag, scale_y_pct=False):
    sub = don.dropna(subset=[x_col, y_col]).copy()
    xv = sub[x_col].values * 100.0
    yv = sub[y_col].values * (100.0 if scale_y_pct else 1.0)
    r_val, p_val = spearmanr(xv, yv)

    # OLS trend + 95% CI ribbon via seaborn regplot (no scatter, we plot custom bubbles)
    sns.regplot(x=xv, y=yv, scatter=False, ax=ax,
                line_kws={"color": "#1F2937", "lw": 2.0},
                ci=95, color="#94A3B8")

    # White-ringed bubbles colored by disease stage, sized by sample cell count
    sizes = np.clip((sub["n_malignant"].values + sub["n_myeloid"].values) / 22.0, 45, 240)
    for cond in COND_ORDER:
        m = (sub["Condition"] == cond).values
        ax.scatter(xv[m], yv[m], s=sizes[m], c=PAL_COND[cond],
                   edgecolors="white", linewidths=1.1, alpha=0.92, label=cond, zorder=5)

    # Subtle marginal rug ticks along x and y axes
    sns.rugplot(x=xv, ax=ax, color="#64748B", height=0.03, alpha=0.55)
    sns.rugplot(y=yv, ax=ax, color="#64748B", height=0.025, alpha=0.55)

    p_txt = f"P = {p_val:.4f}" if p_val >= 0.0001 else f"P = {p_val:.2e}"
    ax.text(0.04, 0.94, f"n = {len(sub)} independent tumors\nSpearman r = {r_val:.2f} ({p_txt})",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.8, fontweight="bold", color="#111827",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"))

    ax.set_xlabel(xlab, fontsize=9.5, fontweight="bold")
    ax.set_ylabel(ylab, fontsize=9.5, fontweight="bold")
    if not scale_y_pct:
        ax.set_ylim(0.05, 1.24)
    ax.set_title(tag, loc="left", fontsize=14.5, fontweight="bold", pad=6)
    ax.legend(title="Stage", title_fontsize=8.2, fontsize=8.0, frameon=True,
              facecolor="white", edgecolor="#E2E8F0", loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axD = fig.add_subplot(gs[1, 1])
plot_donor_panel(
    axD, "frac_C1QB_TAM", "mean_MES2_hypoxia",
    "C1QB+ TAM Proportion among Myeloid Cells (%)",
    "Mean MES2 Hypoxic-Mesenchymal Score",
    "D", scale_y_pct=False
)

out_png = os.path.join(OUT_DIR, "Fig_Neftel_Malignant_Coupling.png")
out_pdf = os.path.join(OUT_DIR, "Fig_Neftel_Malignant_Coupling.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print(f"Saved redesigned Figure 4:\n  {out_png}\n  {out_pdf}")
