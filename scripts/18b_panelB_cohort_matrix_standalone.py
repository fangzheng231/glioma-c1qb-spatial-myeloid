#!/usr/bin/env python3
"""
18b_panelB_cohort_matrix_standalone.py
Standalone high-precision code-generated Panel B (Cohort & Sample Inventory Matrix)
closely replicating the Nature/Cancer Cell reference Panel B aesthetic with 100% real
datasets and sample counts from our C1QB+ TAM glioma multi-omics study.
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, Circle, RegularPolygon

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR = os.path.join(BASE_DIR, "results", "00_study_overview")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def draw_marker(ax, shape, x, y, r, fc, ec, lw=1.1, zorder=4):
    """Use scatter markers so every hexagon/square/circle/triangle/diamond is 100% equilateral."""
    mk_map = {"hex": "h", "square": "s", "circle": "o", "tri": "^", "diamond": "D"}
    scale_map = {"hex": 1.15, "square": 0.90, "circle": 0.95, "tri": 1.05, "diamond": 0.85}
    s_pt = ((r * 780.0) ** 2) * scale_map[shape]
    ax.scatter([x], [y], marker=mk_map[shape], s=s_pt, facecolors=fc, edgecolors=ec, linewidths=lw, zorder=zorder)


def main():
    fig, ax = plt.subplots(figsize=(11.8, 5.4), facecolor="white")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.02)
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ax.axis("off")

    # Panel label B
    ax.text(0.012, 0.975, "B", fontsize=16, fontweight="bold", color="#111827", va="top", ha="left")

    # Palette matching reference Panel B (warm gold, deep ocean blue, rose-pink, slate, sky)
    COL_GOLD = "#F4B942"   # GBM Core / ndGBM / WHO IV
    COL_BLUE = "#1B75BC"   # Infiltrative Edge / LGG
    COL_ROSE = "#E66CA0"   # rGBM / BWH-MGH External / WHO III
    COL_SLATE = "#94A3B8"  # Normal Brain
    COL_SKY = "#7DD3FC"    # WHO I-II

    # =========================================================================
    # TOP SECTION: DISCOVERY & SPATIAL COHORT
    # =========================================================================
    # Left lavender vertical pill
    ax.add_patch(FancyBboxPatch((0.022, 0.500), 0.038, 0.365,
                                boxstyle="round,pad=0.004,rounding_size=0.014",
                                facecolor="#D7C4E8", edgecolor="none", zorder=2))
    ax.text(0.041, 0.682, "Discovery cohort", fontsize=8.8, fontweight="bold", color="#1F2937",
            rotation=90, ha="center", va="center", zorder=3)

    # Top white rounded card container
    ax.add_patch(FancyBboxPatch((0.072, 0.500), 0.775, 0.365,
                                boxstyle="round,pad=0.006,rounding_size=0.022",
                                facecolor="#FFFFFF", edgecolor="#CBD5E1", lw=1.0, zorder=1))

    # 4 Pastel Header Pills (exact reference color order: green, peach, butter, sky)
    top_pills = [
        (0.080, 0.888, 0.205, "#C5E0B4", "3-Cohort scRNA-seq"),
        (0.298, 0.888, 0.140, "#F8CBAD", "iTRAQ Proteomics"),
        (0.451, 0.888, 0.195, "#FFE699", "TMA mIF (n = 72)"),
        (0.659, 0.888, 0.180, "#BDD7EE", "Visium ST (n = 15)"),
    ]
    for px, py, pw, pc, ptxt in top_pills:
        ax.add_patch(FancyBboxPatch((px, py), pw, 0.056,
                                    boxstyle="round,pad=0.004,rounding_size=0.018",
                                    facecolor=pc, edgecolor="none", zorder=3))
        ax.text(px + pw / 2, py + 0.028, ptxt, fontsize=8.5, fontweight="bold",
                color="#1F2937", ha="center", va="center", zorder=4)

    # Subtle vertical separators inside top card
    for vx in [0.292, 0.445, 0.652]:
        ax.plot([vx, vx], [0.525, 0.845], color="#F1F5F9", lw=1.1, zorder=2)

    # --- Col 1: 3-Cohort scRNA-seq (27 donors as clean hexagons: 4 Norm, 4 LGG, 13 ndGBM, 6 rGBM) ---
    sc_cols = [COL_GOLD] * 13 + [COL_ROSE] * 6 + [COL_BLUE] * 4 + [COL_SLATE] * 4
    for idx, col in enumerate(sc_cols):
        r_i = idx // 7
        c_i = idx % 7
        xx = 0.098 + c_i * 0.0275
        yy = 0.812 - r_i * 0.068
        draw_marker(ax, "hex", xx, yy, 0.0145, fc=col, ec="white", lw=0.6)
    ax.text(0.182, 0.522, "27 donors | 123,125 cells (59,103 Myeloid)", fontsize=7.0,
            color="#475569", ha="center", fontweight="bold")

    # --- Col 2: iTRAQ Proteomics (15 samples: 3 IV, 3 III, 3 II, 3 I, 3 Normal as squares) ---
    itraq_rows = [
        (COL_GOLD,  "IV"),
        (COL_ROSE,  "III"),
        (COL_BLUE,  "II"),
        (COL_SKY,   "I"),
        (COL_SLATE, "N"),
    ]
    for r_i, (col, gl) in enumerate(itraq_rows):
        yy = 0.822 - r_i * 0.058
        ax.text(0.305, yy, gl, fontsize=6.8, fontweight="bold", color="#475569", va="center", ha="left")
        for c_i in range(3):
            xx = 0.342 + c_i * 0.032
            draw_marker(ax, "square", xx, yy, 0.0135, fc=col, ec="white", lw=0.6)
    ax.text(0.368, 0.522, "n = 15 (1,040 DEPs)", fontsize=7.0, color="#475569", ha="center", fontweight="bold")

    # --- Col 3: 72-Patient TMA mIF (18 circles, each = 4 patients: 5 IV, 5 III, 4 II, 4 I) ---
    tma_spec = [
        (COL_GOLD, 5, "IV (19)"),
        (COL_ROSE, 5, "III (19)"),
        (COL_BLUE, 4, "II (18)"),
        (COL_SKY,  4, "I (16)"),
    ]
    for r_i, (col, cnt, lbl) in enumerate(tma_spec):
        yy = 0.812 - r_i * 0.068
        for c_i in range(cnt):
            xx = 0.470 + c_i * 0.025
            draw_marker(ax, "circle", xx, yy, 0.0125, fc=col, ec="white", lw=0.6)
        ax.text(0.640, yy, lbl, fontsize=7.0, color="#334155", va="center", ha="right")
    ax.text(0.548, 0.522, "n = 72 TMA (mIF, P = 0.008)", fontsize=7.0, color="#475569", ha="center", fontweight="bold")

    # --- Col 4: Dual-Center Visium ST (15 slices: 4 Zurich Core gold tri, 4 Edge blue tri, 7 BWH/MGH rose tri) ---
    # Row 1: Zurich Core (4 gold triangles)
    for c_i in range(4):
        draw_marker(ax, "tri", 0.680 + c_i * 0.038, 0.812, 0.0155, fc=COL_GOLD, ec="white", lw=0.5)
    # Row 2: Zurich Edge (4 blue triangles)
    for c_i in range(4):
        draw_marker(ax, "tri", 0.680 + c_i * 0.038, 0.735, 0.0155, fc=COL_BLUE, ec="white", lw=0.5)
    # Row 3-4: BWH/MGH External (7 hollow rose-edged triangles, matching reference hollow HD ST triangles!)
    for idx in range(7):
        r_i = idx // 4
        c_i = idx % 4
        draw_marker(ax, "tri", 0.680 + c_i * 0.038, 0.658 - r_i * 0.068, 0.0155, fc="#FFF1F2", ec=COL_ROSE, lw=1.2)
    ax.text(0.749, 0.522, "8 Paired + 7 Ext (29,786 spots)", fontsize=6.9, color="#475569", ha="center", fontweight="bold")

    # =========================================================================
    # BOTTOM SECTION: VALIDATION COHORT
    # =========================================================================
    # Left lilac vertical pill
    ax.add_patch(FancyBboxPatch((0.022, 0.055), 0.038, 0.375,
                                boxstyle="round,pad=0.004,rounding_size=0.014",
                                facecolor="#BFA2DB", edgecolor="none", zorder=2))
    ax.text(0.041, 0.242, "Validation cohort", fontsize=8.8, fontweight="bold", color="#1F2937",
            rotation=90, ha="center", va="center", zorder=3)

    # Bottom white rounded card container
    ax.add_patch(FancyBboxPatch((0.072, 0.055), 0.775, 0.295,
                                boxstyle="round,pad=0.006,rounding_size=0.022",
                                facecolor="#FFFFFF", edgecolor="#CBD5E1", lw=1.0, zorder=1))

    # 2 Bottom Header Pills (exact reference brown & ocean-blue!)
    ax.add_patch(FancyBboxPatch((0.080, 0.370), 0.365, 0.062,
                                boxstyle="round,pad=0.004,rounding_size=0.022",
                                facecolor="#9B7E6B", edgecolor="none", zorder=3))
    ax.text(0.262, 0.401, "Proteomic, Longitudinal & Spatial cohorts", fontsize=8.4,
            fontweight="bold", color="white", ha="center", va="center", zorder=4)

    ax.add_patch(FancyBboxPatch((0.460, 0.370), 0.380, 0.062,
                                boxstyle="round,pad=0.004,rounding_size=0.022",
                                facecolor="#1B6CA8", edgecolor="none", zorder=3))
    ax.text(0.650, 0.401, "Immunotherapy & Bulk-transcriptomic cohorts", fontsize=8.4,
            fontweight="bold", color="white", ha="center", va="center", zorder=4)

    # Vertical divider inside bottom card
    ax.plot([0.452, 0.452], [0.080, 0.325], color="#E2E8F0", lw=1.0, ls="--", zorder=2)

    # Left half (2x2 clean grid like reference)
    left_val = [
        (0.098, 0.278, "square",  COL_GOLD, "#B45309", "n = 99 (CPTAC-GBM)"),
        (0.098, 0.195, "diamond", COL_ROSE, "#BE185D", "n = 39 pairs (GLASS)"),
        (0.098, 0.112, "tri",     "white",  "#BE185D", "n = 7 (BWH/MGH ST)"),
        (0.278, 0.278, "hex",     "white",  "#64748B", "n = 9 (GSE162631)"),
        (0.278, 0.195, "hex",     "white",  "#64748B", "n = 11 (GSE182109)"),
        (0.278, 0.112, "hex",     "white",  "#64748B", "n = 7 (GSE173278)"),
    ]
    for xx, yy, sh, fc, ec, lbl in left_val:
        draw_marker(ax, sh, xx, yy, 0.0155, fc=fc, ec=ec, lw=1.15)
        ax.text(xx + 0.023, yy, lbl, fontsize=7.6, color="#1F2937", va="center", ha="left")

    # Right half (2x3 clean grid like reference)
    right_val = [
        (0.478, 0.278, "circle",  COL_ROSE, "#BE185D", "n = 29 (GSE121810 PD-1)"),
        (0.478, 0.195, "diamond", "white",  "#475569", "n = 664 (TCGA-GBMLGG)"),
        (0.478, 0.112, "diamond", "white",  "#475569", "n = 284 (GSE16011)"),
        (0.680, 0.278, "square",  "white",  "#475569", "n = 85 (GSE4412)"),
        (0.680, 0.195, "square",  "white",  "#475569", "n = 80 (GSE7696)"),
        (0.680, 0.112, "circle",  COL_GOLD, "#B45309", "n = 72 (In-house TMA)"),
    ]
    for xx, yy, sh, fc, ec, lbl in right_val:
        draw_marker(ax, sh, xx, yy, 0.0155, fc=fc, ec=ec, lw=1.15)
        ax.text(xx + 0.023, yy, lbl, fontsize=7.6, color="#1F2937", va="center", ha="left")

    # =========================================================================
    # FAR-RIGHT LEGEND COLUMN (exact reference style)
    # =========================================================================
    lx = 0.870
    ax.text(lx, 0.775, "Region / Grade", fontsize=8.4, fontweight="bold", color="#111827")
    leg_colors = [
        (COL_GOLD,  "GBM Core / WHO IV"),
        (COL_BLUE,  "Edge / LGG (II)"),
        (COL_ROSE,  "rGBM / WHO III"),
        (COL_SKY,   "WHO I Glioma"),
        (COL_SLATE, "Normal Brain"),
    ]
    for i, (col, lbl) in enumerate(leg_colors):
        yy = 0.725 - i * 0.052
        draw_marker(ax, "square", lx + 0.010, yy, 0.012, fc=col, ec="white", lw=0.5)
        ax.text(lx + 0.028, yy, lbl, fontsize=7.4, color="#334155", va="center")

    ax.text(lx, 0.395, "Public datasets", fontsize=8.4, fontweight="bold", color="#111827")
    for i, sh in enumerate(["tri", "square", "hex", "diamond"]):
        draw_marker(ax, sh, lx + 0.012 + i * 0.028, 0.340, 0.012, fc="white", ec="#475569", lw=1.1)
    ax.text(lx, 0.270, "Filled = Discovery /\nKey Proteomic & Trial", fontsize=7.1, color="#475569", va="top")

    out_png = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_Standalone.png")
    out_pdf = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_Standalone.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved standalone Panel B:\n  {out_png}\n  {out_pdf}")


if __name__ == "__main__":
    main()
