#!/usr/bin/env python3
"""
18d_export_panelB_v12_updated.py
Generate updated V12 Panel B (Cohort & Sample Inventory Matrix) in:
  1) 100% Adobe Illustrator-friendly, ZERO-clipping-mask, cleanly layered native SVG
     with live editable Times New Roman text (harmonizing with Panel A).
  2) High-resolution matching PDF & 400-DPI PNG for direct visual QC and Fig 1 assembly.

V12 Updates applied on top of original Panel B:
  - Reordered top 4 modules to match proteomics-first flow:
      1) iTRAQ Proteomics (In-house)
      2) 3-Cohort scRNA-seq (Public)
      3) Visium ST (n = 15, Public)
      4) 7-Color TMA mIF (In-house)  [subtitle: 72 pts · 659,784 cells]
  - Top purple bar updated to 'Core & spatial cohorts'
  - Bottom-right duplicate 'n = 72 (In-house TMA)' replaced with 'n = 106 (Karimi IMC)' (Public hollow circle)
  - Deduplicated 'n = 74 pts (GSE4412)' and clarified 'n = 276+8 (GSE16011)'
  - No embedded 'B' letter (unified bold Arial 'B' is placed during Fig 1 assembly)
"""

import os
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, RegularPolygon, Rectangle, Circle, Polygon

OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\00_study_overview"
os.makedirs(OUT_DIR, exist_ok=True)
OUT_SVG = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_v12_AI_Editable.svg")
OUT_PDF = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_v12.pdf")
OUT_PNG = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_v12.png")

# Canvas in points (11.8 in x 5.4 in = 850 x 390 pt)
W, H = 850.0, 390.0

def X(u): return round(u * W, 2)
def Y(v): return round((1.0 - v) * H, 2)

COL_GOLD  = "#F4B942"
COL_BLUE  = "#1B75BC"
COL_ROSE  = "#E66CA0"
COL_SLATE = "#94A3B8"
COL_SKY   = "#7DD3FC"

FONT_FAM = "Times New Roman, Times, Georgia, serif"

# ==================== 1. NATIVE AI-EDITABLE SVG ====================
def svg_rect(x, y, w, h, rx=0, fill="none", stroke="none", sw=0):
    s = f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}"'
    if rx > 0:
        s += f' rx="{rx:.2f}" ry="{rx:.2f}"'
    s += f' fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    return s

def svg_text(x, y, text, size=8.5, weight="normal", fill="#1F2937", anchor="start", rotate=0):
    esc = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    tr = f' transform="rotate({rotate},{x:.2f},{y:.2f})"' if rotate != 0 else ""
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT_FAM}" '
            f'font-size="{size}" font-weight="{weight}" fill="{fill}" '
            f'text-anchor="{anchor}" dominant-baseline="central"{tr}>{esc}</text>')

def svg_shape(shape, cx, cy, r_pt, fill, stroke="none", sw=0):
    if shape == "circle":
        return f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r_pt:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    elif shape == "square":
        s = r_pt * 1.72
        return f'<rect x="{cx - s/2:.2f}" y="{cy - s/2:.2f}" width="{s:.2f}" height="{s:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    elif shape == "hex":
        pts = []
        for k in range(6):
            ang = math.radians(60 * k - 30)
            pts.append(f"{cx + r_pt * 1.08 * math.cos(ang):.2f},{cy + r_pt * 1.08 * math.sin(ang):.2f}")
        return f'<polygon points="{" ".join(pts)}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    elif shape == "tri":
        pts = []
        for k in range(3):
            ang = math.radians(120 * k - 90)
            pts.append(f"{cx + r_pt * 1.15 * math.cos(ang):.2f},{cy + r_pt * 1.15 * math.sin(ang) + r_pt*0.18:.2f}")
        return f'<polygon points="{" ".join(pts)}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    elif shape == "diamond":
        pts = [
            f"{cx:.2f},{cy - r_pt*1.12:.2f}",
            f"{cx + r_pt*1.12:.2f},{cy:.2f}",
            f"{cx:.2f},{cy + r_pt*1.12:.2f}",
            f"{cx - r_pt*1.12:.2f},{cy:.2f}",
        ]
        return f'<polygon points="{" ".join(pts)}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    return ""

# Top 4 columns reordered: iTRAQ (In-house) | scRNA-seq (Public) | Visium ST (Public) | 7-Color TMA mIF (In-house)
# Width allocation inside [0.072, 0.847] (total 0.775):
#   Col1 iTRAQ:   0.080..0.228 (w=0.148)
#   Col2 scRNA:   0.240..0.448 (w=0.208)
#   Col3 Visium:  0.460..0.635 (w=0.175)
#   Col4 TMA mIF: 0.647..0.838 (w=0.191)
DIVIDERS = [0.234, 0.454, 0.641]

TOP_PILLS = [
    (0.080, 0.946, 0.148, 0.060, "#F8CBAD", "#1F2937", "iTRAQ (In-house)"),
    (0.240, 0.946, 0.208, 0.060, "#C5E0B4", "#1F2937", "3-Cohort scRNA-seq (Public)"),
    (0.460, 0.946, 0.175, 0.060, "#BDD7EE", "#1F2937", "Visium ST (Public)"),
    (0.647, 0.946, 0.191, 0.060, "#FFE699", "#1F2937", "7-Color TMA mIF (In-house)"),
    (0.080, 0.432, 0.365, 0.062, "#9B7E6B", "#FFFFFF", "Proteomic, Longitudinal & Spatial cohorts"),
    (0.460, 0.432, 0.380, 0.062, "#1B6CA8", "#FFFFFF", "Immunotherapy, Bulk & External IMC cohorts"),
]

VAL_ITEMS = [
    (0.098, 0.278, "square",  COL_GOLD, "#B45309", "n = 99 (CPTAC-GBM)"),
    (0.098, 0.195, "diamond", COL_ROSE, "#BE185D", "n = 39 pairs (GLASS)"),
    (0.098, 0.112, "tri",     "#FFFFFF","#BE185D", "n = 7 (BWH/MGH ST)"),
    (0.278, 0.278, "hex",     "#FFFFFF","#64748B", "n = 9 (GSE162631)"),
    (0.278, 0.195, "hex",     "#FFFFFF","#64748B", "n = 11 (GSE182109)"),
    (0.278, 0.112, "hex",     "#FFFFFF","#64748B", "n = 7 (GSE173278)"),
    (0.478, 0.278, "circle",  COL_ROSE, "#BE185D", "n = 29 (GSE121810 PD-1)"),
    (0.478, 0.195, "diamond", "#FFFFFF","#475569", "n = 664 (TCGA-GBMLGG)"),
    (0.478, 0.112, "diamond", "#FFFFFF","#475569", "n = 276+8 (GSE16011)"),
    (0.680, 0.278, "square",  "#FFFFFF","#475569", "n = 74 pts (GSE4412)"),
    (0.680, 0.195, "square",  "#FFFFFF","#475569", "n = 80 (GSE7696)"),
    (0.680, 0.112, "circle",  "#FFFFFF","#0F766E", "n = 106 (Karimi IMC)"),
]

L1_bg, L2_hdr, L3_disc, L4_val, L5_leg, L6_txt = [], [], [], [], [], []

L1_bg.append(svg_rect(0, 0, W, H, fill="#FFFFFF"))
L1_bg.append(svg_rect(X(0.022), Y(0.865), 0.038 * W, 0.365 * H, rx=8, fill="#D7C4E8"))
L1_bg.append(svg_rect(X(0.072), Y(0.865), 0.775 * W, 0.365 * H, rx=12, fill="#FFFFFF", stroke="#CBD5E1", sw=1.1))
L1_bg.append(svg_rect(X(0.022), Y(0.430), 0.038 * W, 0.375 * H, rx=8, fill="#BFA2DB"))
L1_bg.append(svg_rect(X(0.072), Y(0.350), 0.775 * W, 0.295 * H, rx=12, fill="#FFFFFF", stroke="#CBD5E1", sw=1.1))
for vx in DIVIDERS:
    L1_bg.append(f'<line x1="{X(vx)}" y1="{Y(0.845)}" x2="{X(vx)}" y2="{Y(0.525)}" stroke="#F1F5F9" stroke-width="1.1"/>')
L1_bg.append(f'<line x1="{X(0.452)}" y1="{Y(0.325)}" x2="{X(0.452)}" y2="{Y(0.080)}" stroke="#E2E8F0" stroke-width="1.0" stroke-dasharray="4,3"/>')

for px, py_top, pw, ph, bg, fg, txt in TOP_PILLS:
    L2_hdr.append(svg_rect(X(px), Y(py_top), pw * W, ph * H, rx=9, fill=bg))
    L2_hdr.append(svg_text(X(px + pw / 2), Y(py_top - ph / 2), txt, size=8.3, weight="bold", fill=fg, anchor="middle"))

L6_txt.append(svg_text(X(0.041), Y(0.682), "Core & spatial cohorts", size=8.6, weight="bold", fill="#1F2937", anchor="middle", rotate=-90))
L6_txt.append(svg_text(X(0.041), Y(0.242), "Validation cohorts", size=8.6, weight="bold", fill="#1F2937", anchor="middle", rotate=-90))

# Col 1: iTRAQ Proteomics (In-house, 15 squares)
for r_i, (col, gl) in enumerate([(COL_GOLD, "IV"), (COL_ROSE, "III"), (COL_BLUE, "II"), (COL_SKY, "I"), (COL_SLATE, "N")]):
    yy = Y(0.822 - r_i * 0.058)
    L6_txt.append(svg_text(X(0.090), yy, gl, size=7.6, weight="bold", fill="#334155", anchor="start"))
    for c_i in range(3):
        L3_disc.append(svg_shape("square", X(0.130 + c_i * 0.032), yy, 5.4, fill=col, stroke="#FFFFFF", sw=0.5))
L6_txt.append(svg_text(X(0.154), Y(0.522), "n = 15 (1,040 DEPs)", size=7.3, weight="bold", fill="#334155", anchor="middle"))

# Col 2: 3-Cohort scRNA-seq (Public, 27 hexagons)
sc_cols = [COL_GOLD] * 13 + [COL_ROSE] * 6 + [COL_BLUE] * 4 + [COL_SLATE] * 4
for idx, col in enumerate(sc_cols):
    r_i, c_i = idx // 7, idx % 7
    L3_disc.append(svg_shape("hex", X(0.260 + c_i * 0.0275), Y(0.812 - r_i * 0.068), 6.1, fill=col, stroke="#FFFFFF", sw=0.5))
L6_txt.append(svg_text(X(0.344), Y(0.522), "27 donors | 123,125 cells (59,103 Myeloid)", size=7.1, weight="bold", fill="#334155", anchor="middle"))

# Col 3: Visium ST (Public, 15 triangles)
for c_i in range(4):
    L3_disc.append(svg_shape("tri", X(0.484 + c_i * 0.038), Y(0.812), 6.4, fill=COL_GOLD, stroke="#FFFFFF", sw=0.5))
    L3_disc.append(svg_shape("tri", X(0.484 + c_i * 0.038), Y(0.735), 6.4, fill=COL_BLUE, stroke="#FFFFFF", sw=0.5))
for idx in range(7):
    r_i, c_i = idx // 4, idx % 4
    L3_disc.append(svg_shape("tri", X(0.484 + c_i * 0.038), Y(0.658 - r_i * 0.068), 6.4, fill="#FFF1F2", stroke=COL_ROSE, sw=1.2))
L6_txt.append(svg_text(X(0.548), Y(0.522), "8 Paired + 7 Ext (29,786 spots)", size=7.1, weight="bold", fill="#334155", anchor="middle"))

# Col 4: 7-Color TMA mIF (In-house, 72 patients)
for r_i, (col, cnt, lbl) in enumerate([(COL_GOLD, 5, "IV (19)"), (COL_ROSE, 5, "III (19)"), (COL_BLUE, 4, "II (18)"), (COL_SKY, 4, "I (16)")]):
    yy = Y(0.812 - r_i * 0.068)
    for c_i in range(cnt):
        L3_disc.append(svg_shape("circle", X(0.664 + c_i * 0.025), yy, 5.2, fill=col, stroke="#FFFFFF", sw=0.5))
    L6_txt.append(svg_text(X(0.834), yy, lbl, size=7.6, weight="bold", fill="#334155", anchor="end"))
L6_txt.append(svg_text(X(0.742), Y(0.522), "72 pts · 659,784 IBA1+ cells", size=7.2, weight="bold", fill="#334155", anchor="middle"))

for ux, uy, sh, fc, ec, lbl in VAL_ITEMS:
    L4_val.append(svg_shape(sh, X(ux), Y(uy), 6.2, fill=fc, stroke=ec, sw=1.25))
    L4_val.append(svg_text(X(ux + 0.020), Y(uy), lbl, size=8.0, weight="bold", fill="#1F2937", anchor="start"))

lx = 0.865
L5_leg.append(svg_text(X(lx), Y(0.790), "Region / Grade", size=8.8, weight="bold", fill="#111827"))
for i, (col, lbl) in enumerate([
    (COL_GOLD,  "GBM Core / WHO IV"),
    (COL_BLUE,  "Edge / LGG (II)"),
    (COL_ROSE,  "rGBM / WHO III"),
    (COL_SKY,   "WHO I Glioma"),
    (COL_SLATE, "Normal Brain"),
]):
    yy = Y(0.735 - i * 0.054)
    L5_leg.append(svg_shape("square", X(lx + 0.010), yy, 5.0, fill=col, stroke="#FFFFFF", sw=0.5))
    L5_leg.append(svg_text(X(lx + 0.026), yy, lbl, size=7.8, weight="bold", fill="#334155"))

L5_leg.append(svg_text(X(lx), Y(0.400), "Public datasets", size=8.8, weight="bold", fill="#111827"))
for i, sh in enumerate(["tri", "square", "hex", "diamond", "circle"]):
    L5_leg.append(svg_shape(sh, X(lx + 0.010 + i * 0.024), Y(0.340), 4.8, fill="#FFFFFF", stroke="#475569", sw=1.15))
L5_leg.append(svg_text(X(lx), Y(0.258), "Filled = Core /", size=7.5, weight="bold", fill="#475569"))
L5_leg.append(svg_text(X(lx), Y(0.218), "Proteomic & Trial", size=7.5, weight="bold", fill="#475569"))
L5_leg.append(svg_text(X(lx), Y(0.168), "Outline = Public", size=7.5, weight="bold", fill="#475569"))
L5_leg.append(svg_text(X(lx), Y(0.128), "validation cohorts", size=7.5, weight="bold", fill="#475569"))

svg_content = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}pt" height="{H}pt" viewBox="0 0 {W} {H}">
  <g id="01_Background_Containers">
    {chr(10) + "    ".join(L1_bg)}
  </g>
  <g id="02_Header_Pills">
    {chr(10) + "    ".join(L2_hdr)}
  </g>
  <g id="03_Core_Spatial_Icons">
    {chr(10) + "    ".join(L3_disc)}
  </g>
  <g id="04_Validation_Icons_and_Text">
    {chr(10) + "    ".join(L4_val)}
  </g>
  <g id="05_Legend">
    {chr(10) + "    ".join(L5_leg)}
  </g>
  <g id="06_Labels_and_Titles">
    {chr(10) + "    ".join(L6_txt)}
  </g>
</svg>
'''
with open(OUT_SVG, "w", encoding="utf-8") as f:
    f.write(svg_content)
print(f"Saved AI-editable SVG: {OUT_SVG} ({os.path.getsize(OUT_SVG):,} bytes)")

# ==================== 2. EXACT MATCHING MATPLOTLIB PDF & 400-DPI PNG ====================
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "Times", "DejaVu Serif"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

fig = plt.figure(figsize=(11.8, 5.42), dpi=400)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)  # SVG-identical top-down coordinate system!
ax.axis("off")

def mpl_rrect(x, y, w, h, rx=8, fc="#FFFFFF", ec="none", lw=0):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={rx}",
                       facecolor=fc, edgecolor=ec, linewidth=lw)
    ax.add_patch(p)

def mpl_shape(shape, cx, cy, r_pt, fc, ec="none", lw=0):
    if shape == "circle":
        ax.add_patch(Circle((cx, cy), r_pt, facecolor=fc, edgecolor=ec, linewidth=lw))
    elif shape == "square":
        s = r_pt * 1.72
        ax.add_patch(Rectangle((cx - s/2, cy - s/2), s, s, facecolor=fc, edgecolor=ec, linewidth=lw))
    elif shape == "hex":
        pts = [(cx + r_pt * 1.08 * math.cos(math.radians(60 * k - 30)),
                cy + r_pt * 1.08 * math.sin(math.radians(60 * k - 30))) for k in range(6)]
        ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw))
    elif shape == "tri":
        pts = [(cx + r_pt * 1.15 * math.cos(math.radians(120 * k - 90)),
                cy + r_pt * 1.15 * math.sin(math.radians(120 * k - 90)) + r_pt * 0.18) for k in range(3)]
        ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw))
    elif shape == "diamond":
        pts = [(cx, cy - r_pt*1.12), (cx + r_pt*1.12, cy), (cx, cy + r_pt*1.12), (cx - r_pt*1.12, cy)]
        ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw))

# Containers
mpl_rrect(X(0.022), Y(0.865), 0.038 * W, 0.365 * H, rx=8, fc="#D7C4E8")
mpl_rrect(X(0.072), Y(0.865), 0.775 * W, 0.365 * H, rx=12, fc="#FFFFFF", ec="#CBD5E1", lw=1.1)
mpl_rrect(X(0.022), Y(0.430), 0.038 * W, 0.375 * H, rx=8, fc="#BFA2DB")
mpl_rrect(X(0.072), Y(0.350), 0.775 * W, 0.295 * H, rx=12, fc="#FFFFFF", ec="#CBD5E1", lw=1.1)
for vx in DIVIDERS:
    ax.plot([X(vx), X(vx)], [Y(0.845), Y(0.525)], color="#F1F5F9", lw=1.1)
ax.plot([X(0.452), X(0.452)], [Y(0.325), Y(0.080)], color="#E2E8F0", lw=1.0, ls="--")

# Header Pills
for px, py_top, pw, ph, bg, fg, txt in TOP_PILLS:
    mpl_rrect(X(px), Y(py_top), pw * W, ph * H, rx=9, fc=bg)
    ax.text(X(px + pw / 2), Y(py_top - ph / 2), txt, fontsize=8.8, fontweight="bold",
            color=fg, ha="center", va="center")

# Sidebar labels
ax.text(X(0.041), Y(0.682), "Core & spatial cohorts", fontsize=9.0, fontweight="bold",
        color="#1F2937", ha="center", va="center", rotation=90)
ax.text(X(0.041), Y(0.242), "Validation cohorts", fontsize=9.0, fontweight="bold",
        color="#1F2937", ha="center", va="center", rotation=90)

# Col 1: iTRAQ
for r_i, (col, gl) in enumerate([(COL_GOLD, "IV"), (COL_ROSE, "III"), (COL_BLUE, "II"), (COL_SKY, "I"), (COL_SLATE, "N")]):
    yy = Y(0.822 - r_i * 0.058)
    ax.text(X(0.090), yy, gl, fontsize=8.0, fontweight="bold", color="#334155", ha="left", va="center")
    for c_i in range(3):
        mpl_shape("square", X(0.130 + c_i * 0.032), yy, 5.4, fc=col, ec="#FFFFFF", lw=0.5)
ax.text(X(0.154), Y(0.522), "n = 15 (1,040 DEPs)", fontsize=7.6, fontweight="bold", color="#334155", ha="center", va="center")

# Col 2: scRNA-seq
for idx, col in enumerate(sc_cols):
    r_i, c_i = idx // 7, idx % 7
    mpl_shape("hex", X(0.260 + c_i * 0.0275), Y(0.812 - r_i * 0.068), 6.1, fc=col, ec="#FFFFFF", lw=0.5)
ax.text(X(0.344), Y(0.522), "27 donors | 123,125 cells (59,103 Myeloid)", fontsize=7.4, fontweight="bold", color="#334155", ha="center", va="center")

# Col 3: Visium ST
for c_i in range(4):
    mpl_shape("tri", X(0.484 + c_i * 0.038), Y(0.812), 6.4, fc=COL_GOLD, ec="#FFFFFF", lw=0.5)
    mpl_shape("tri", X(0.484 + c_i * 0.038), Y(0.735), 6.4, fc=COL_BLUE, ec="#FFFFFF", lw=0.5)
for idx in range(7):
    r_i, c_i = idx // 4, idx % 4
    mpl_shape("tri", X(0.484 + c_i * 0.038), Y(0.658 - r_i * 0.068), 6.4, fc="#FFF1F2", ec=COL_ROSE, lw=1.2)
ax.text(X(0.548), Y(0.522), "8 Paired + 7 Ext (29,786 spots)", fontsize=7.4, fontweight="bold", color="#334155", ha="center", va="center")

# Col 4: TMA mIF
for r_i, (col, cnt, lbl) in enumerate([(COL_GOLD, 5, "IV (19)"), (COL_ROSE, 5, "III (19)"), (COL_BLUE, 4, "II (18)"), (COL_SKY, 4, "I (16)")]):
    yy = Y(0.812 - r_i * 0.068)
    for c_i in range(cnt):
        mpl_shape("circle", X(0.664 + c_i * 0.025), yy, 5.2, fc=col, ec="#FFFFFF", lw=0.5)
    ax.text(X(0.834), yy, lbl, fontsize=8.0, fontweight="bold", color="#334155", ha="right", va="center")
ax.text(X(0.742), Y(0.522), r"72 pts $\cdot$ 659,784 $\mathrm{IBA1}^+$ cells", fontsize=7.5, fontweight="bold", color="#334155", ha="center", va="center")

# Validation icons
for ux, uy, sh, fc, ec, lbl in VAL_ITEMS:
    mpl_shape(sh, X(ux), Y(uy), 6.2, fc=fc, ec=ec, lw=1.25)
    ax.text(X(ux + 0.020), Y(uy), lbl, fontsize=8.4, fontweight="bold", color="#1F2937", ha="left", va="center")

# Legend
ax.text(X(lx), Y(0.790), "Region / Grade", fontsize=9.2, fontweight="bold", color="#111827", ha="left", va="center")
for i, (col, lbl) in enumerate([
    (COL_GOLD,  "GBM Core / WHO IV"),
    (COL_BLUE,  "Edge / LGG (II)"),
    (COL_ROSE,  "rGBM / WHO III"),
    (COL_SKY,   "WHO I Glioma"),
    (COL_SLATE, "Normal Brain"),
]):
    yy = Y(0.735 - i * 0.054)
    mpl_shape("square", X(lx + 0.010), yy, 5.0, fc=col, ec="#FFFFFF", lw=0.5)
    ax.text(X(lx + 0.026), yy, lbl, fontsize=8.1, fontweight="bold", color="#334155", ha="left", va="center")

ax.text(X(lx), Y(0.400), "Public datasets", fontsize=9.2, fontweight="bold", color="#111827", ha="left", va="center")
for i, sh in enumerate(["tri", "square", "hex", "diamond", "circle"]):
    mpl_shape(sh, X(lx + 0.010 + i * 0.024), Y(0.340), 4.8, fc="#FFFFFF", ec="#475569", lw=1.15)
ax.text(X(lx), Y(0.258), "Filled = Core /", fontsize=7.8, fontweight="bold", color="#475569", ha="left", va="center")
ax.text(X(lx), Y(0.218), "Proteomic & Trial", fontsize=7.8, fontweight="bold", color="#475569", ha="left", va="center")
ax.text(X(lx), Y(0.168), "Outline = Public", fontsize=7.8, fontweight="bold", color="#475569", ha="left", va="center")
ax.text(X(lx), Y(0.128), "validation cohorts", fontsize=7.8, fontweight="bold", color="#475569", ha="left", va="center")

fig.savefig(OUT_PDF, bbox_inches="tight", pad_inches=0.04, facecolor="#FFFFFF")
fig.savefig(OUT_PNG, dpi=400, bbox_inches="tight", pad_inches=0.04, facecolor="#FFFFFF")
plt.close(fig)
print(f"Saved PDF: {OUT_PDF}")
print(f"Saved PNG: {OUT_PNG}")
