#!/usr/bin/env python3
"""
18_study_design_overview_fig.py
Generate a crisp, publication-grade Nature/Cancer Cell style Study Design & Cohort Inventory
Overview Figure (Panel A: Graphical Multi-Omic Framework; Panel B: Exact Discovery & Validation
Cohort Matrix) faithfully reflecting every real dataset and sample count in the manuscript.
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
from matplotlib.patches import FancyBboxPatch, Polygon, Circle, RegularPolygon, FancyArrowPatch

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


def draw_person(ax, x, y, scale=1.0, color="#2E86AB"):
    """Draw a clean stylized human silhouette."""
    head = Circle((x, y + 0.055 * scale), 0.022 * scale, facecolor=color, edgecolor="white", lw=0.6, zorder=5)
    body = FancyBboxPatch(
        (x - 0.024 * scale, y - 0.035 * scale), 0.048 * scale, 0.068 * scale,
        boxstyle="round,pad=0.008,rounding_size=0.018", facecolor=color, edgecolor="white", lw=0.6, zorder=4
    )
    ax.add_patch(body)
    ax.add_patch(head)


def draw_brain_with_glioma(ax, cx, cy, s=1.0):
    """Draw a clean coronal brain cross-section with a right-hemisphere GBM + perivascular cuff."""
    # Left & right cerebral hemispheres (soft rose/peach)
    left_hemi = patches.Ellipse((cx - 0.058 * s, cy), 0.135 * s, 0.185 * s, angle=8,
                                facecolor="#F7D6D0", edgecolor="#C07A74", lw=1.4, zorder=3)
    right_hemi = patches.Ellipse((cx + 0.058 * s, cy), 0.135 * s, 0.185 * s, angle=-8,
                                 facecolor="#F7D6D0", edgecolor="#C07A74", lw=1.4, zorder=3)
    # Inner white matter
    left_wm = patches.Ellipse((cx - 0.052 * s, cy - 0.005 * s), 0.092 * s, 0.132 * s, angle=8,
                              facecolor="#FCEAE6", edgecolor="none", zorder=4)
    right_wm = patches.Ellipse((cx + 0.052 * s, cy - 0.005 * s), 0.092 * s, 0.132 * s, angle=-8,
                               facecolor="#FCEAE6", edgecolor="none", zorder=4)
    # Midline & ventricles
    vent_l = patches.Ellipse((cx - 0.016 * s, cy + 0.012 * s), 0.020 * s, 0.042 * s, angle=-18,
                             facecolor="#E8D5D2", edgecolor="#B5838D", lw=0.6, zorder=5)
    vent_r = patches.Ellipse((cx + 0.016 * s, cy + 0.012 * s), 0.020 * s, 0.042 * s, angle=18,
                             facecolor="#E8D5D2", edgecolor="#B5838D", lw=0.6, zorder=5)
    # Brainstem
    stem = FancyBboxPatch((cx - 0.024 * s, cy - 0.125 * s), 0.048 * s, 0.055 * s,
                          boxstyle="round,pad=0.005,rounding_size=0.015",
                          facecolor="#F2C6BE", edgecolor="#C07A74", lw=1.1, zorder=2)

    for p in [stem, left_hemi, right_hemi, left_wm, right_wm, vent_l, vent_r]:
        ax.add_patch(p)

    # Subtle cortical sulci lines
    for dx, dy, ang in [(-0.085, 0.045, 30), (-0.095, -0.02, -15), (0.085, 0.05, -35)]:
        arc = patches.Arc((cx + dx * s, cy + dy * s), 0.04 * s, 0.025 * s, angle=ang,
                          theta1=0, theta2=160, color="#C98A84", lw=0.8, zorder=5)
        ax.add_patch(arc)

    # Right-hemisphere GBM lesion: Blue infiltrative border -> Gold perivascular ring -> Crimson necrotic core
    tx, ty = cx + 0.068 * s, cy + 0.012 * s
    edge_halo = Circle((tx, ty), 0.050 * s, facecolor="#5DADE2", alpha=0.35, edgecolor="#2E86C1", lw=0.9, ls="--", zorder=6)
    perivasc_ring = Circle((tx, ty), 0.036 * s, facecolor="#F5B041", alpha=0.82, edgecolor="#D35400", lw=0.9, zorder=7)
    nec_core = Circle((tx, ty), 0.020 * s, facecolor="#922B21", alpha=0.95, edgecolor="#641E16", lw=0.8, zorder=8)
    for p in [edge_halo, perivasc_ring, nec_core]:
        ax.add_patch(p)


def draw_iso_slide(ax, x, y, w, h, face_color, edge_color, label, sublabel, icon_type="ms"):
    """Draw a sleek isometric 3D omics slide matching Nature/Cancer Cell style."""
    skew = 0.045
    pts = [
        (x, y),
        (x + w, y + skew),
        (x + w + 0.035, y + skew + h),
        (x + 0.035, y + h),
    ]
    # Subtle 3D thickness edge
    pts_bot = [(px, py - 0.010) for (px, py) in pts]
    ax.add_patch(Polygon([pts[0], pts[1], pts_bot[1], pts_bot[0]], facecolor=edge_color, edgecolor="none", alpha=0.7, zorder=4))
    ax.add_patch(Polygon([pts[1], pts[2], pts_bot[2], pts_bot[1]], facecolor=edge_color, edgecolor="none", alpha=0.5, zorder=4))
    ax.add_patch(Polygon(pts, facecolor=face_color, edgecolor=edge_color, lw=1.2, zorder=5))

    # Mini platform graphic inside the slide
    cx = x + w * 0.48 + 0.015
    cy = y + h * 0.50 + skew * 0.45
    if icon_type == "ms":
        # Mass spec chromatogram peaks
        xs = np.linspace(cx - 0.055, cx + 0.055, 11)
        hs = [0.006, 0.022, 0.010, 0.038, 0.014, 0.045, 0.018, 0.028, 0.008, 0.020, 0.005]
        for xi, hi in zip(xs, hs):
            ax.plot([xi, xi], [cy - 0.015, cy - 0.015 + hi], color="#922B21", lw=1.6, zorder=6)
        ax.plot([xs[0] - 0.005, xs[-1] + 0.005], [cy - 0.015, cy - 0.015], color="#922B21", lw=0.9, zorder=6)
    elif icon_type == "scrna":
        # Colored single-cell clusters
        rng = np.random.default_rng(7)
        for ox, oy, col in [(-0.035, 0.005, "#C0392B"), (0.005, 0.012, "#2980B9"), (0.038, -0.005, "#27AE60"), (-0.005, -0.016, "#8E44AD")]:
            ax.scatter(cx + ox + rng.normal(0, 0.008, 9), cy + oy + rng.normal(0, 0.005, 9), s=8, c=col, alpha=0.85, zorder=6)
    elif icon_type == "visium":
        # Hexagonal Visium spot array
        for r_i, dy in enumerate([-0.016, 0.0, 0.016]):
            for c_i in range(5):
                dx = -0.042 + c_i * 0.021 + (0.010 if r_i % 2 == 1 else 0.0)
                col = "#C0392B" if (c_i in [1, 2] and r_i == 1) else ("#F39C12" if c_i == 3 else "#2471A3")
                ax.add_patch(RegularPolygon((cx + dx, cy + dy), numVertices=6, radius=0.0085,
                                            facecolor=col, edgecolor="white", lw=0.4, alpha=0.9, zorder=6))
    elif icon_type == "mif":
        # Dark-field mIF circular tissue core with glowing DAPI/IBA1/C1QB/CD68 spots
        ax.add_patch(Circle((cx, cy), 0.028, facecolor="#0B2545", edgecolor="#1E8449", lw=1.0, zorder=6))
        rng = np.random.default_rng(42)
        for col in ["#38BDF8", "#FB923C", "#F43F5E", "#A7F3D0"]:
            ang = rng.uniform(0, 2 * np.pi, 7)
            rad = rng.uniform(0.003, 0.022, 7)
            ax.scatter(cx + rad * np.cos(ang), cy + rad * np.sin(ang), s=7, c=col, alpha=0.95, zorder=7)

    # Crisp label to the right of slide
    ax.text(x + w + 0.048, y + h * 0.65 + skew * 0.6, label, fontsize=8.4, fontweight="bold", color="#111827", va="center", ha="left")
    ax.text(x + w + 0.048, y + h * 0.18 + skew * 0.6, sublabel, fontsize=7.2, color="#4B5563", va="center", ha="left")


def draw_panel_a(ax):
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ax.axis("off")

    ax.text(0.0, 0.985, "A", fontsize=15, fontweight="bold", color="#111827", va="top", ha="left")
    ax.text(0.045, 0.982, "Multi-Omic & Spatial Study Design", fontsize=11.5, fontweight="bold", color="#111827", va="top", ha="left")

    # 1. Left: Glioma patients group
    ax.text(0.095, 0.87, "Human Glioma\nCohorts", fontsize=8.8, fontweight="bold", ha="center", va="center", color="#111827")
    for px, py, sc, col in [
        (0.045, 0.72, 0.92, "#2E86AB"), (0.095, 0.75, 1.02, "#C0392B"), (0.145, 0.72, 0.92, "#D68910"),
        (0.068, 0.65, 0.95, "#1F618D"), (0.122, 0.65, 0.95, "#7D3C98")
    ]:
        draw_person(ax, px, py, scale=sc, color=col)
    ax.text(0.095, 0.555, "Normal / LGG (I–III)\nndGBM & rGBM\n(n > 1,300 patients)", fontsize=7.3, ha="center", va="top", color="#4B5563")

    # Arrow patients -> brain
    ax.annotate("", xy=(0.245, 0.70), xytext=(0.178, 0.70),
                arrowprops=dict(arrowstyle="-|>", color="#374151", lw=1.6, mutation_scale=13))

    # 2. Center-left: Brain coronal cross-section with GBM
    ax.text(0.36, 0.885, "Glioma Microanatomy\n& Niche Architecture", fontsize=8.8, fontweight="bold", ha="center", va="center", color="#111827")
    draw_brain_with_glioma(ax, 0.36, 0.70, s=0.95)

    # Arrows from brain down to 2 zoom-in niche medallions
    ax.annotate("", xy=(0.20, 0.395), xytext=(0.32, 0.54),
                arrowprops=dict(arrowstyle="-|>", color="#D35400", lw=1.4, mutation_scale=12))
    ax.annotate("", xy=(0.42, 0.395), xytext=(0.38, 0.54),
                arrowprops=dict(arrowstyle="-|>", color="#922B21", lw=1.4, mutation_scale=12))

    # Medallion 1: Perivascular C1QB+ TAM - MES1 Niche
    m1x, m1y = 0.175, 0.27
    ax.add_patch(Circle((m1x, m1y), 0.105, facecolor="#FEF5E7", edgecolor="#D35400", lw=1.6, zorder=3))
    # Vessel lumen in center
    ax.add_patch(Circle((m1x, m1y), 0.026, facecolor="#E74C3C", edgecolor="#922B21", lw=1.0, zorder=5))
    ax.add_patch(Circle((m1x, m1y), 0.015, facecolor="#FADBD8", edgecolor="none", zorder=6))
    # Surrounding C1QB+ TAMs (crimson) & MES1 cells (amber)
    for ang in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        r1 = 0.052
        ax.add_patch(Circle((m1x + r1 * np.cos(ang), m1y + r1 * np.sin(ang)), 0.014,
                            facecolor="#C0392B", edgecolor="white", lw=0.6, zorder=6))
        r2 = 0.080
        ax.add_patch(RegularPolygon((m1x + r2 * np.cos(ang + 0.35), m1y + r2 * np.sin(ang + 0.35)),
                                    numVertices=5, radius=0.013, facecolor="#F39C12", edgecolor="white", lw=0.5, zorder=5))
    ax.text(m1x, 0.13, "Perivascular Niche (0–150 μm)\nC1QB+ TAM ↔ MES1 Coupling", fontsize=7.6, fontweight="bold",
            ha="center", va="top", color="#A04000")

    # Medallion 2: Hypoxic/Necrotic Core & TIM-3 Exhaustion
    m2x, m2y = 0.415, 0.27
    ax.add_patch(Circle((m2x, m2y), 0.105, facecolor="#F4ECF7", edgecolor="#7D3C98", lw=1.6, zorder=3))
    ax.add_patch(Circle((m2x, m2y), 0.036, facecolor="#641E16", edgecolor="#922B21", lw=1.0, alpha=0.88, zorder=5))
    for ang in np.linspace(0, 2 * np.pi, 9, endpoint=False):
        r1 = 0.062
        ax.add_patch(Circle((m2x + r1 * np.cos(ang), m2y + r1 * np.sin(ang)), 0.013,
                            facecolor="#8E44AD", edgecolor="white", lw=0.5, zorder=6))
        r2 = 0.085
        ax.add_patch(Circle((m2x + r2 * np.cos(ang + 0.25), m2y + r2 * np.sin(ang + 0.25)), 0.011,
                            facecolor="#2E86C1", edgecolor="white", lw=0.5, zorder=5))
    ax.text(m2x, 0.13, "Hypoxic Core & Rim (250–400 μm)\nMES2 + TIM-3+ Exhausted TME", fontsize=7.6, fontweight="bold",
            ha="center", va="top", color="#5B2C6F")

    # Arrow brain -> Multi-omics platform stack
    ax.annotate("", xy=(0.540, 0.70), xytext=(0.478, 0.70),
                arrowprops=dict(arrowstyle="-|>", color="#374151", lw=1.6, mutation_scale=13))

    # 3. Right: 4 Isometric Multi-Omics Platform Slides
    ax.text(0.73, 0.905, "Multi-Omics & Spatial\nTechnologies", fontsize=8.8, fontweight="bold", ha="center", va="center", color="#111827")
    slides = [
        (0.545, 0.72, "#FADBD8", "#C0392B", "Proteomics (iTRAQ + CPTAC)", "1,040 DEPs + n=99 LC-MS/MS", "ms"),
        (0.545, 0.52, "#FDEBD0", "#D68910", "3-Cohort scRNA-seq", "123,125 cells (59,103 Myeloid)", "scrna"),
        (0.545, 0.32, "#D6EAF8", "#2471A3", "Dual-Center Visium ST", "15 slices / 29,786 spots + MISTy", "visium"),
        (0.545, 0.12, "#D4EFDF", "#1E8449", "72-Patient TMA mIF & Portal", "WHO I–IV protein + GlioNexus", "mif"),
    ]
    for sx, sy, fc, ec, lbl, sub, ic in slides:
        draw_iso_slide(ax, sx, sy, 0.142, 0.092, fc, ec, lbl, sub, icon_type=ic)


def draw_panel_b(ax):
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ax.axis("off")

    ax.text(0.0, 0.985, "B", fontsize=15, fontweight="bold", color="#111827", va="top", ha="left")
    ax.text(0.042, 0.982, "Discovery, Spatial & External Validation Cohort Inventory", fontsize=11.5, fontweight="bold", color="#111827", va="top", ha="left")

    # =========================================================================
    # TOP BLOCK: DISCOVERY & SPATIAL COHORTS (matches reference top purple sidebar)
    # =========================================================================
    # Left vertical pill: Discovery cohort
    ax.add_patch(FancyBboxPatch((0.015, 0.505), 0.042, 0.365, boxstyle="round,pad=0.006,rounding_size=0.015",
                                facecolor="#C8B6E2", edgecolor="none", zorder=2))
    ax.text(0.036, 0.688, "Discovery & Spatial", fontsize=8.4, fontweight="bold", color="#1F2937",
            rotation=90, ha="center", va="center", zorder=3)

    # Outer container border for top block
    ax.add_patch(FancyBboxPatch((0.072, 0.505), 0.775, 0.365, boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor="#FAFAFA", edgecolor="#D1D5DB", lw=0.9, zorder=1))

    # 4 Column Header Pills
    headers = [
        (0.082, 0.885, 0.155, "#F9D5C7", "iTRAQ Proteomics"),
        (0.252, 0.885, 0.185, "#C7E9C0", "3-Cohort scRNA-seq"),
        (0.452, 0.885, 0.195, "#C6DBEF", "Visium ST (GSE237183)"),
        (0.662, 0.885, 0.175, "#FEE391", "TMA mIF (n = 72)"),
    ]
    for hx, hy, hw, hc, htxt in headers:
        ax.add_patch(FancyBboxPatch((hx, hy), hw, 0.048, boxstyle="round,pad=0.004,rounding_size=0.014",
                                    facecolor=hc, edgecolor="none", zorder=3))
        ax.text(hx + hw / 2, hy + 0.024, htxt, fontsize=7.9, fontweight="bold", color="#111827", ha="center", va="center", zorder=4)

    # Col 1: In-house iTRAQ (15 samples: 5 groups x 3 squares: Normal, I, II, III, IV)
    itraq_colors = ["#64748B", "#60A5FA", "#38BDF8", "#F59E0B", "#DC2626"]
    itraq_lbls = ["Norm", "I", "II", "III", "IV"]
    for r_i, (col, gl) in enumerate(zip(itraq_colors, itraq_lbls)):
        yy = 0.815 - r_i * 0.062
        ax.text(0.088, yy, gl, fontsize=6.6, color="#4B5563", va="center", ha="left", fontweight="bold")
        for c_i in range(3):
            xx = 0.135 + c_i * 0.032
            ax.add_patch(patches.Rectangle((xx - 0.011, yy - 0.016), 0.022, 0.032,
                                           facecolor=col, edgecolor="white", lw=0.6, zorder=4))
    ax.text(0.160, 0.525, "n = 15 (1,040 DEPs)", fontsize=6.9, color="#374151", ha="center", fontweight="bold")

    # Col 2: 3-Cohort scRNA-seq (27 tumor/normal donors as hexagons: 4 Normal, 4 LGG, 13 ndGBM, 6 rGBM)
    sc_palette = ["#64748B"] * 4 + ["#38BDF8"] * 4 + ["#F59E0B"] * 13 + ["#DC2626"] * 6
    for idx, col in enumerate(sc_palette):
        row = idx // 6
        col_i = idx % 6
        xx = 0.270 + col_i * 0.029
        yy = 0.815 - row * 0.056
        ax.add_patch(RegularPolygon((xx, yy), numVertices=6, radius=0.014,
                                    facecolor=col, edgecolor="white", lw=0.5, zorder=4))
    ax.text(0.344, 0.545, "27 Donors / 3 Cohorts", fontsize=6.9, color="#374151", ha="center", fontweight="bold")
    ax.text(0.344, 0.518, "123,125 cells (59,103 Myeloid)", fontsize=6.5, color="#4B5563", ha="center")

    # Col 3: Dual-Center Visium ST (Zurich 4 Core gold hex + 4 Edge blue hex + BWH/MGH 7 External rose triangles)
    # Row 1: Zurich Core (4 gold hex)
    for i in range(4):
        ax.add_patch(RegularPolygon((0.478 + i * 0.042, 0.810), numVertices=6, radius=0.017,
                                    facecolor="#F59E0B", edgecolor="#B45309", lw=0.7, zorder=4))
    ax.text(0.548, 0.768, "Zurich Core (n = 4)", fontsize=6.6, color="#92400E", ha="center")
    # Row 2: Zurich Edge (4 teal hex)
    for i in range(4):
        ax.add_patch(RegularPolygon((0.478 + i * 0.042, 0.720), numVertices=6, radius=0.017,
                                    facecolor="#0EA5E9", edgecolor="#0369A1", lw=0.7, zorder=4))
    ax.text(0.548, 0.678, "Zurich Edge (n = 4)", fontsize=6.6, color="#0369A1", ha="center")
    # Row 3: BWH/MGH External (7 rose triangles)
    for i in range(7):
        ax.add_patch(RegularPolygon((0.466 + i * 0.0275, 0.620), numVertices=3, radius=0.016,
                                    facecolor="#E11D48", edgecolor="#9F1239", lw=0.6, zorder=4))
    ax.text(0.548, 0.578, "BWH/MGH External (n = 7)", fontsize=6.6, color="#9F1239", ha="center")
    ax.text(0.548, 0.525, "15 Slices / 29,786 Spots", fontsize=6.9, color="#374151", ha="center", fontweight="bold")

    # Col 4: 72-Patient TMA mIF (each circle = 4 patients: I=4, II=4.5->5, III=5, IV=5 -> show exact grade bars/dots)
    tma_rows = [
        ("WHO I (16)", 4, "#60A5FA"),
        ("WHO II (18)", 5, "#38BDF8"),
        ("WHO III (19)", 5, "#F59E0B"),
        ("WHO IV (19)", 5, "#DC2626"),
    ]
    for r_i, (tlbl, ndots, col) in enumerate(tma_rows):
        yy = 0.805 - r_i * 0.066
        for c_i in range(ndots):
            xx = 0.674 + c_i * 0.0205
            ax.add_patch(Circle((xx, yy), 0.0095, facecolor=col, edgecolor="white", lw=0.5, zorder=4))
        ax.text(0.838, yy, tlbl, fontsize=6.4, color="#374151", ha="right", va="center")
    ax.text(0.750, 0.525, "n = 72 TMA (mIF, P=0.008)", fontsize=6.9, color="#374151", ha="center", fontweight="bold")

    # =========================================================================
    # BOTTOM BLOCK: EXTERNAL VALIDATION COHORTS (matches reference bottom section)
    # =========================================================================
    ax.add_patch(FancyBboxPatch((0.015, 0.075), 0.042, 0.365, boxstyle="round,pad=0.006,rounding_size=0.015",
                                facecolor="#A78BFA", edgecolor="none", zorder=2))
    ax.text(0.036, 0.258, "Validation Cohorts", fontsize=8.4, fontweight="bold", color="white",
            rotation=90, ha="center", va="center", zorder=3)

    ax.add_patch(FancyBboxPatch((0.072, 0.075), 0.775, 0.310, boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor="#FFFFFF", edgecolor="#D1D5DB", lw=0.9, zorder=1))

    # 2 Bottom Header Pills
    ax.add_patch(FancyBboxPatch((0.082, 0.398), 0.355, 0.048, boxstyle="round,pad=0.004,rounding_size=0.014",
                                facecolor="#8D6E63", edgecolor="none", zorder=3))
    ax.text(0.260, 0.422, "Proteogenomic & Longitudinal Cohorts", fontsize=8.0, fontweight="bold", color="white", ha="center", va="center", zorder=4)

    ax.add_patch(FancyBboxPatch((0.452, 0.398), 0.385, 0.048, boxstyle="round,pad=0.004,rounding_size=0.014",
                                facecolor="#1E6091", edgecolor="none", zorder=3))
    ax.text(0.644, 0.422, "Immunotherapy & Bulk Clinical Cohorts", fontsize=8.0, fontweight="bold", color="white", ha="center", va="center", zorder=4)

    # Vertical divider inside validation box
    ax.plot([0.444, 0.444], [0.095, 0.365], color="#E5E7EB", lw=1.0, ls="--", zorder=2)

    # Left validation items (Proteomic + GLASS + Public scRNA)
    val_left = [
        ("square", "#F59E0B", "#B45309", True,  "n = 99  CPTAC-GBM (LC-MS/MS + RNA-seq)"),
        ("diamond", "#7C3AED", "#5B21B6", True, "n = 39 pairs  GLASS (Primary → Recurrent)"),
        ("hex", "#10B981", "#047857", False,    "n = 3 cohorts  GSE162631 / 182109 / 173278"),
        ("tri", "#E11D48", "#9F1239", False,    "n = 7 slices  BWH/MGH External Visium"),
    ]
    for i, (shape, fc, ec, filled, txt) in enumerate(val_left):
        yy = 0.335 - i * 0.070
        xx = 0.105
        fcol = fc if filled else "white"
        if shape == "square":
            ax.add_patch(patches.Rectangle((xx - 0.013, yy - 0.017), 0.026, 0.034, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "diamond":
            ax.add_patch(RegularPolygon((xx, yy), numVertices=4, radius=0.018, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "hex":
            ax.add_patch(RegularPolygon((xx, yy), numVertices=6, radius=0.017, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "tri":
            ax.add_patch(RegularPolygon((xx, yy), numVertices=3, radius=0.017, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        ax.text(xx + 0.026, yy, txt, fontsize=7.5, color="#1F2937", va="center", ha="left", fontweight="bold" if filled else "normal")

    # Right validation items (GSE121810 Anti-PD-1 + 4 Bulk Clinical Cohorts)
    val_right = [
        ("circle", "#DC2626", "#991B1B", True,  "n = 29  GSE121810 (Anti-PD-1 rGBM Trial)"),
        ("square", "#1E6091", "#1E6091", False, "n = 664  TCGA-GBMLGG (MV Cox n = 628)"),
        ("diamond", "#2563EB", "#1D4ED8", False,"n = 284  Gravendeel (GSE16011, WHO I–IV)"),
        ("hex", "#475569", "#334155", False,    "n = 85 (GSE4412) + n = 80 (GSE7696 GBM)"),
    ]
    for i, (shape, fc, ec, filled, txt) in enumerate(val_right):
        yy = 0.335 - i * 0.070
        xx = 0.472
        fcol = fc if filled else "white"
        if shape == "circle":
            ax.add_patch(Circle((xx, yy), 0.015, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "square":
            ax.add_patch(patches.Rectangle((xx - 0.013, yy - 0.017), 0.026, 0.034, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "diamond":
            ax.add_patch(RegularPolygon((xx, yy), numVertices=4, radius=0.018, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        elif shape == "hex":
            ax.add_patch(RegularPolygon((xx, yy), numVertices=6, radius=0.017, facecolor=fcol, edgecolor=ec, lw=1.3, zorder=4))
        ax.text(xx + 0.026, yy, txt, fontsize=7.5, color="#1F2937", va="center", ha="left", fontweight="bold" if filled else "normal")

    # =========================================================================
    # FAR-RIGHT LEGEND COLUMN
    # =========================================================================
    lx = 0.868
    ax.text(lx, 0.855, "Tissue / Grade", fontsize=7.8, fontweight="bold", color="#111827")
    leg_items = [
        ("#64748B", "Normal Brain"),
        ("#60A5FA", "WHO I / Edge"),
        ("#38BDF8", "WHO II (LGG)"),
        ("#F59E0B", "WHO III / Core"),
        ("#DC2626", "WHO IV (GBM)"),
        ("#E11D48", "BWH/MGH Val"),
    ]
    for i, (col, lbl) in enumerate(leg_items):
        yy = 0.815 - i * 0.044
        ax.add_patch(patches.Rectangle((lx, yy - 0.012), 0.020, 0.024, facecolor=col, edgecolor="white", lw=0.5))
        ax.text(lx + 0.028, yy, lbl, fontsize=7.0, color="#374151", va="center")

    ax.text(lx, 0.435, "Cohort Type", fontsize=7.8, fontweight="bold", color="#111827")
    ax.add_patch(Circle((lx + 0.010, 0.390), 0.011, facecolor="#DC2626", edgecolor="#991B1B", lw=1.0))
    ax.text(lx + 0.028, 0.390, "In-house /\nKey Trial", fontsize=6.8, color="#374151", va="center")
    ax.add_patch(RegularPolygon((lx + 0.010, 0.320), numVertices=6, radius=0.012, facecolor="white", edgecolor="#334155", lw=1.2))
    ax.text(lx + 0.028, 0.320, "Public Multi-\nOmics Cohort", fontsize=6.8, color="#374151", va="center")


def main():
    fig = plt.figure(figsize=(18.5, 7.6), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[0.96, 1.04], wspace=0.05, left=0.015, right=0.99, top=0.96, bottom=0.02)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])

    draw_panel_a(axA)
    draw_panel_b(axB)

    out_png = os.path.join(OUT_DIR, "Fig0_Study_Design_Overview.png")
    out_pdf = os.path.join(OUT_DIR, "Fig0_Study_Design_Overview.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved Study Design Overview figure:\n  {out_png}\n  {out_pdf}")


if __name__ == "__main__":
    main()
