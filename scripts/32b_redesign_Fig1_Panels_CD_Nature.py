#!/usr/bin/env python3
"""
32b_redesign_Fig1_Panels_CD_Nature.py
Publication-grade Nature-style redesign of Figure 1 Panels C (iTRAQ Proteomics Heatmap)
and D (GO-BP Enrichment Lollipop + Bubble Plot) using 100% exact real data.
Outputs Fig1_Row2_CD_Nature.png sized cleanly for Fig1_Nature_Mega assembly.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
FUN_DIR  = os.path.join(BASE_DIR, "results", "07_proteomics_funnel")
CSV_C    = os.path.join(FUN_DIR, "Fig1C_22genes_exact.csv")
CSV_D    = os.path.join(FUN_DIR, "Proteomics_WHO4_UP_GO_BP.csv")
OUT_PNG  = os.path.join(FUN_DIR, "Fig1_Row2_CD_Nature.png")
OUT_PDF  = os.path.join(FUN_DIR, "Fig1_Row2_CD_Nature.pdf")

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["axes.linewidth"] = 0.9

# --- Load Exact Data ---
df_c = pd.read_csv(CSV_C).set_index("gene")
df_d = pd.read_csv(CSV_D)

groups = [
    ("Complement",       "#B2182B", ["C1QB", "C1QC", "C3", "C4A", "C9", "CFH"]),
    ("Myeloid / Immune", "#D97706", ["ITGAM", "ITGB2", "CD14", "S100A9", "S100A8", "MNDA", "TYMP", "B2M", "LGALS3BP", "APOE"]),
    ("Neuronal",         "#2166AC", ["SYN1", "SYN2", "SNAP25", "SYP", "SLC1A2", "VSNL1"]),
]
cols = ["log2_I", "log2_II", "log2_III", "log2_IV"]
col_labels = ["WHO I", "WHO II", "WHO III", "WHO IV"]

# Refined Nature diverging colormap (ColorBrewer RdBu_r)
cmap_nature = mcolors.LinearSegmentedColormap.from_list(
    "NatureRdBu",
    ["#2166AC", "#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#B2182B"],
    N=256,
)
norm_c = mcolors.TwoSlopeNorm(vmin=-5.0, vcenter=0.0, vmax=5.0)

# Prepare Panel D top 10 GO-BP
ego_top = df_d.sort_values("p.adjust").head(10).copy()
ego_top["negLogP"] = -np.log10(ego_top["p.adjust"])
ego_top["is_immune"] = ego_top["Description"].str.contains(
    "complement|myeloid|leukocyte|immune|humoral|neutrophil|phagocyt|inflam",
    case=False, regex=True
)
# Capitalize first letter cleanly
ego_top["Label"] = ego_top["Description"].apply(lambda s: s[0].upper() + s[1:] if len(s) > 0 else s)
ego_top = ego_top.iloc[::-1].reset_index(drop=True)  # top term at top

# --- Build 2-Panel Wide Figure (compact height matching Rows 3-5) ---
fig = plt.figure(figsize=(13.2, 4.35), dpi=300, facecolor="white")

# ==================== PANEL C: Grouped Nature Heatmap ====================
ax_c = fig.add_axes([0.095, 0.155, 0.315, 0.785])

# Assign y-coordinates with clean 0.45-unit gap between the 3 modules
y_pos = []
y_cur = 0.0
group_spans = []
ordered_genes = []
for g_idx, (g_name, g_col, g_list) in enumerate(groups):
    present = [g for g in g_list if g in df_c.index]
    y_start = y_cur
    for g in present:
        ordered_genes.append(g)
        y_pos.append(y_cur)
        y_cur += 1.0
    y_end = y_cur - 1.0
    group_spans.append((g_name, g_col, y_start, y_end))
    y_cur += 0.48  # clean module separator gap

n_rows = len(ordered_genes)
tile_h = 0.88
tile_w = 0.92

for r_i, (gene, yc) in enumerate(zip(ordered_genes, y_pos)):
    vals = df_c.loc[gene, cols].values.astype(float)
    for c_i, val in enumerate(vals):
        v_clip = np.clip(val, -5.0, 5.0)
        fc = cmap_nature(norm_c(v_clip))
        ec = "#111827" if gene == "C1QB" else "#FFFFFF"
        lw = 1.15 if gene == "C1QB" else 0.9
        rect = Rectangle((c_i - tile_w/2, yc - tile_h/2), tile_w, tile_h,
                         facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3 if gene == "C1QB" else 2)
        ax_c.add_patch(rect)
        # In-cell crisp value annotation
        txt_col = "#FFFFFF" if abs(v_clip) >= 2.35 else "#1F2937"
        txt_wt  = "bold" if gene == "C1QB" else "normal"
        if abs(val) < 0.05:
            sign_s = "0.0"
        elif val > 0:
            sign_s = f"+{val:.1f}"
        else:
            sign_s = f"{val:.1f}"
        ax_c.text(c_i, yc, sign_s, ha="center", va="center",
                  fontsize=6.6, fontweight=txt_wt, color=txt_col, zorder=4)

# Module annotation strips on the left of gene labels
for g_name, g_col, ys, ye in group_spans:
    bar_x = -1.24
    ax_c.add_patch(Rectangle((bar_x, ys - tile_h/2), 0.11, (ye - ys) + tile_h,
                             facecolor=g_col, edgecolor="none", clip_on=False))
    ax_c.text(bar_x - 0.14, (ys + ye) / 2.0, g_name,
              ha="right", va="center", rotation=90,
              fontsize=7.6, fontweight="bold", color=g_col, clip_on=False)

# Gene labels
for gene, yc in zip(ordered_genes, y_pos):
    is_lead = (gene == "C1QB")
    is_comp = gene in ["C1QB", "C1QC", "C3"]
    ax_c.text(-0.54, yc, gene, ha="right", va="center",
              fontsize=7.6 if is_lead else 7.2,
              fontweight="bold" if is_comp else "normal",
              color="#B2182B" if is_lead else "#111827")

ax_c.set_xlim(-0.50, 3.50)
ax_c.set_ylim(y_pos[-1] + 0.65, -0.65)  # top-down
ax_c.set_xticks(range(4))
ax_c.set_xticklabels(col_labels, fontsize=9.2, fontweight="bold", color="#111827")
ax_c.xaxis.tick_top()
ax_c.tick_params(axis="x", length=0, pad=5)
ax_c.set_yticks([])
for sp in ax_c.spines.values():
    sp.set_visible(False)

# Compact horizontal colorbar below Panel C
cax = fig.add_axes([0.125, 0.082, 0.255, 0.024])
sm = plt.cm.ScalarMappable(cmap=cmap_nature, norm=norm_c)
sm.set_array([])
cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[-5, -2.5, 0, 2.5, 5])
cb.outline.set_linewidth(0.7)
cb.outline.set_edgecolor("#475569")
cb.ax.tick_params(labelsize=7.8, length=2.5, width=0.7, colors="#1F2937")
cb.set_label(r"iTRAQ Protein $\log_2$(FC vs. Normal)", fontsize=8.4, fontweight="bold", color="#111827", labelpad=3)

# ==================== PANEL D: Nature Lollipop + Bubble Enrichment Plot ====================
ax_d = fig.add_axes([0.655, 0.185, 0.325, 0.745])

y_idx = np.arange(len(ego_top))
COL_IMM = "#B2182B"
COL_OTH = "#64748B"

# Subtle horizontal alternating zebra bands for effortless row tracking
for i in y_idx:
    if i % 2 == 1:
        ax_d.axhspan(i - 0.44, i + 0.44, color="#F8FAFC", zorder=0)

ax_d.xaxis.grid(True, linestyle="--", linewidth=0.6, color="#CBD5E1", alpha=0.85, zorder=1)
ax_d.set_axisbelow(True)

# Lollipop stems + sized bubbles
counts = ego_top["Count"].values
# Map count [13..40] to marker area [105..340] for compact row height
sizes = 95.0 + (counts - 10.0) * 7.8

for i, row in ego_top.iterrows():
    col = COL_IMM if row["is_immune"] else COL_OTH
    x_v = row["negLogP"]
    sz  = sizes[i]
    # Stem
    ax_d.plot([0, x_v], [i, i], color=col, linewidth=2.3, alpha=0.82, solid_capstyle="round", zorder=2)
    # Bubble with crisp white ring
    ax_d.scatter([x_v], [i], s=sz, color=col, edgecolors="#FFFFFF", linewidths=1.2, zorder=3)
    # Count inside bubble
    ax_d.text(x_v, i, f"{int(row['Count'])}", ha="center", va="center",
              fontsize=7.2, fontweight="bold", color="#FFFFFF", zorder=4)
    # Fold enrichment right next to bubble
    fe_txt = f"{row['FoldEnrichment']:.1f}×"
    ax_d.text(x_v + 0.55, i, fe_txt, ha="left", va="center",
              fontsize=8.2, fontweight="bold" if row["is_immune"] else "normal",
              color=col, zorder=4)

ax_d.set_yticks(y_idx)
ax_d.set_yticklabels(ego_top["Label"].values, fontsize=8.8, color="#111827")
for tick_lbl, is_imm in zip(ax_d.get_yticklabels(), ego_top["is_immune"].values):
    if is_imm:
        tick_lbl.set_fontweight("bold")
        tick_lbl.set_color("#881337")

ax_d.set_xlim(0, 14.3)
ax_d.set_ylim(-0.6, len(ego_top) - 0.4)
ax_d.set_xticks([0, 2.5, 5.0, 7.5, 10.0, 12.5])
ax_d.tick_params(axis="x", labelsize=8.6, colors="#1F2937")
ax_d.tick_params(axis="y", length=0, pad=6)
ax_d.set_xlabel(r"$-\log_{10}$(BH-adjusted $P$-value)", fontsize=9.4, fontweight="bold", color="#111827", labelpad=5)

ax_d.spines["top"].set_visible(False)
ax_d.spines["right"].set_visible(False)
ax_d.spines["left"].set_color("#475569")
ax_d.spines["bottom"].set_color("#475569")

# Clean top-right annotation explaining right-side numbers
ax_d.text(14.1, len(ego_top) - 0.18, "Bubble = Gene count (n)  |  Label = Fold enrichment",
          ha="right", va="bottom", fontsize=7.6, style="italic", color="#475569")

# Compact bottom legend below Panel D
leg_handles = [
    Line2D([0], [0], marker="o", color=COL_IMM, lw=2.0, markersize=7.5,
           markeredgecolor="#FFFFFF", label="Complement / Myeloid Immunity"),
    Line2D([0], [0], marker="o", color=COL_OTH, lw=2.0, markersize=7.5,
           markeredgecolor="#FFFFFF", label="Metabolic / Coagulation"),
]
ax_d.legend(handles=leg_handles, loc="upper center", bbox_to_anchor=(0.45, -0.170),
            ncol=2, frameon=False, fontsize=8.4, handletextpad=0.5, columnspacing=1.2)

fig.savefig(OUT_PNG, dpi=300, facecolor="white")
fig.savefig(OUT_PDF, facecolor="white")
plt.close(fig)
print(f"Saved Nature-style Row 2 (Panels C & D): {OUT_PNG}")
