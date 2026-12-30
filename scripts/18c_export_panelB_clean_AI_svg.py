#!/usr/bin/env python3
"""
18c_export_panelB_clean_AI_svg.py
Generate a 100% Adobe Illustrator-friendly, ZERO-clipping-mask, cleanly layered native SVG
of Panel B (Cohort & Sample Inventory Matrix).
- Every text element is live editable Arial text (not outlined).
- Every shape (hexagon, square, circle, triangle, diamond, rounded box) is a standalone vector path.
- Organized into 6 clean named Illustrator layers (<g id="...">) with ZERO clipping masks.
"""

import os
import math

OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\00_study_overview"
os.makedirs(OUT_DIR, exist_ok=True)
OUT_SVG = os.path.join(OUT_DIR, "Fig_PanelB_Cohort_Matrix_AI_Editable.svg")

# Canvas in points (11.8 in x 5.4 in at 72 pt/in = 849.6 x 388.8 pt)
W, H = 850.0, 390.0

def X(u): return round(u * W, 2)
def Y(v): return round((1.0 - v) * H, 2)

def svg_rect(x, y, w, h, rx=0, fill="none", stroke="none", sw=0):
    s = f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}"'
    if rx > 0:
        s += f' rx="{rx:.2f}" ry="{rx:.2f}"'
    s += f' fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
    return s

def svg_text(x, y, text, size=8.5, weight="normal", fill="#1F2937", anchor="start", rotate=0):
    esc = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    tr = f' transform="rotate({rotate},{x:.2f},{y:.2f})"' if rotate != 0 else ""
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-family="Arial, Helvetica, sans-serif" '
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

COL_GOLD  = "#F4B942"
COL_BLUE  = "#1B75BC"
COL_ROSE  = "#E66CA0"
COL_SLATE = "#94A3B8"
COL_SKY   = "#7DD3FC"

L1_bg, L2_hdr, L3_disc, L4_val, L5_leg, L6_txt = [], [], [], [], [], []

# Layer 1: Clean containers & vertical sidebars (zero clipping masks)
L1_bg.append(svg_rect(0, 0, W, H, fill="#FFFFFF"))
# Top sidebar + container
L1_bg.append(svg_rect(X(0.022), Y(0.865), 0.038 * W, 0.365 * H, rx=8, fill="#D7C4E8"))
L1_bg.append(svg_rect(X(0.072), Y(0.865), 0.775 * W, 0.365 * H, rx=12, fill="#FFFFFF", stroke="#CBD5E1", sw=1.1))
# Bottom sidebar + container
L1_bg.append(svg_rect(X(0.022), Y(0.430), 0.038 * W, 0.375 * H, rx=8, fill="#BFA2DB"))
L1_bg.append(svg_rect(X(0.072), Y(0.350), 0.775 * W, 0.295 * H, rx=12, fill="#FFFFFF", stroke="#CBD5E1", sw=1.1))
# Subtle column dividers
for vx in [0.292, 0.445, 0.652]:
    L1_bg.append(f'<line x1="{X(vx)}" y1="{Y(0.845)}" x2="{X(vx)}" y2="{Y(0.525)}" stroke="#F1F5F9" stroke-width="1.1"/>')
L1_bg.append(f'<line x1="{X(0.452)}" y1="{Y(0.325)}" x2="{X(0.452)}" y2="{Y(0.080)}" stroke="#E2E8F0" stroke-width="1.0" stroke-dasharray="4,3"/>')

# Layer 2: Header Pills
top_pills = [
    (0.080, 0.944, 0.205, 0.056, "#C5E0B4", "#1F2937", "3-Cohort scRNA-seq"),
    (0.298, 0.944, 0.140, 0.056, "#F8CBAD", "#1F2937", "iTRAQ Proteomics"),
    (0.451, 0.944, 0.195, 0.056, "#FFE699", "#1F2937", "TMA mIF (n = 72)"),
    (0.659, 0.944, 0.180, 0.056, "#BDD7EE", "#1F2937", "Visium ST (n = 15)"),
    (0.080, 0.432, 0.365, 0.062, "#9B7E6B", "#FFFFFF", "Proteomic, Longitudinal & Spatial cohorts"),
    (0.460, 0.432, 0.380, 0.062, "#1B6CA8", "#FFFFFF", "Immunotherapy & Bulk-transcriptomic cohorts"),
]
for px, py_top, pw, ph, bg, fg, txt in top_pills:
    L2_hdr.append(svg_rect(X(px), Y(py_top), pw * W, ph * H, rx=9, fill=bg))
    L2_hdr.append(svg_text(X(px + pw / 2), Y(py_top - ph / 2), txt, size=8.6, weight="bold", fill=fg, anchor="middle"))

# Layer 6: Sidebar vertical labels & Panel B title
L6_txt.append(svg_text(X(0.015), Y(0.968), "B", size=16, weight="bold", fill="#111827", anchor="start"))
L6_txt.append(svg_text(X(0.041), Y(0.682), "Discovery cohort", size=8.8, weight="bold", fill="#1F2937", anchor="middle", rotate=-90))
L6_txt.append(svg_text(X(0.041), Y(0.242), "Validation cohort", size=8.8, weight="bold", fill="#1F2937", anchor="middle", rotate=-90))

# Layer 3: Discovery Icons (all individual editable shapes!)
# Col 1: 3-Cohort scRNA-seq (27 hexagons)
sc_cols = [COL_GOLD] * 13 + [COL_ROSE] * 6 + [COL_BLUE] * 4 + [COL_SLATE] * 4
for idx, col in enumerate(sc_cols):
    r_i, c_i = idx // 7, idx % 7
    L3_disc.append(svg_shape("hex", X(0.098 + c_i * 0.0275), Y(0.812 - r_i * 0.068), 6.2, fill=col, stroke="#FFFFFF", sw=0.5))
L6_txt.append(svg_text(X(0.182), Y(0.522), "27 donors | 123,125 cells (59,103 Myeloid)", size=7.1, weight="bold", fill="#475569", anchor="middle"))

# Col 2: iTRAQ Proteomics (15 squares)
for r_i, (col, gl) in enumerate([(COL_GOLD, "IV"), (COL_ROSE, "III"), (COL_BLUE, "II"), (COL_SKY, "I"), (COL_SLATE, "N")]):
    yy = Y(0.822 - r_i * 0.058)
    L6_txt.append(svg_text(X(0.305), yy, gl, size=7.0, weight="bold", fill="#475569", anchor="start"))
    for c_i in range(3):
        L3_disc.append(svg_shape("square", X(0.342 + c_i * 0.032), yy, 5.4, fill=col, stroke="#FFFFFF", sw=0.5))
L6_txt.append(svg_text(X(0.368), Y(0.522), "n = 15 (1,040 DEPs)", size=7.1, weight="bold", fill="#475569", anchor="middle"))

# Col 3: 72-Patient TMA mIF (18 circles)
for r_i, (col, cnt, lbl) in enumerate([(COL_GOLD, 5, "IV (19)"), (COL_ROSE, 5, "III (19)"), (COL_BLUE, 4, "II (18)"), (COL_SKY, 4, "I (16)")]):
    yy = Y(0.812 - r_i * 0.068)
    for c_i in range(cnt):
        L3_disc.append(svg_shape("circle", X(0.470 + c_i * 0.025), yy, 5.2, fill=col, stroke="#FFFFFF", sw=0.5))
    L6_txt.append(svg_text(X(0.640), yy, lbl, size=7.2, fill="#334155", anchor="end"))
L6_txt.append(svg_text(X(0.548), Y(0.522), "n = 72 TMA (mIF, P = 0.008)", size=7.1, weight="bold", fill="#475569", anchor="middle"))

# Col 4: Visium ST (15 triangles: 4 Core + 4 Edge + 7 External)
for c_i in range(4):
    L3_disc.append(svg_shape("tri", X(0.680 + c_i * 0.038), Y(0.812), 6.5, fill=COL_GOLD, stroke="#FFFFFF", sw=0.5))
    L3_disc.append(svg_shape("tri", X(0.680 + c_i * 0.038), Y(0.735), 6.5, fill=COL_BLUE, stroke="#FFFFFF", sw=0.5))
for idx in range(7):
    r_i, c_i = idx // 4, idx % 4
    L3_disc.append(svg_shape("tri", X(0.680 + c_i * 0.038), Y(0.658 - r_i * 0.068), 6.5, fill="#FFF1F2", stroke=COL_ROSE, sw=1.2))
L6_txt.append(svg_text(X(0.749), Y(0.522), "8 Paired + 7 Ext (29,786 spots)", size=7.0, weight="bold", fill="#475569", anchor="middle"))

# Layer 4: Validation Icons & Text
val_items = [
    (0.098, 0.278, "square",  COL_GOLD, "#B45309", "n = 99 (CPTAC-GBM)"),
    (0.098, 0.195, "diamond", COL_ROSE, "#BE185D", "n = 39 pairs (GLASS)"),
    (0.098, 0.112, "tri",     "#FFFFFF","#BE185D", "n = 7 (BWH/MGH ST)"),
    (0.278, 0.278, "hex",     "#FFFFFF","#64748B", "n = 9 (GSE162631)"),
    (0.278, 0.195, "hex",     "#FFFFFF","#64748B", "n = 11 (GSE182109)"),
    (0.278, 0.112, "hex",     "#FFFFFF","#64748B", "n = 7 (GSE173278)"),
    (0.478, 0.278, "circle",  COL_ROSE, "#BE185D", "n = 29 (GSE121810 PD-1)"),
    (0.478, 0.195, "diamond", "#FFFFFF","#475569", "n = 664 (TCGA-GBMLGG)"),
    (0.478, 0.112, "diamond", "#FFFFFF","#475569", "n = 284 (GSE16011)"),
    (0.680, 0.278, "square",  "#FFFFFF","#475569", "n = 85 (GSE4412)"),
    (0.680, 0.195, "square",  "#FFFFFF","#475569", "n = 80 (GSE7696)"),
    (0.680, 0.112, "circle",  COL_GOLD, "#B45309", "n = 72 (In-house TMA)"),
]
for ux, uy, sh, fc, ec, lbl in val_items:
    L4_val.append(svg_shape(sh, X(ux), Y(uy), 6.2, fill=fc, stroke=ec, sw=1.2))
    L4_val.append(svg_text(X(ux + 0.022), Y(uy), lbl, size=7.8, fill="#1F2937", anchor="start"))

# Layer 5: Legend
lx = 0.870
L5_leg.append(svg_text(X(lx), Y(0.775), "Region / Grade", size=8.5, weight="bold", fill="#111827"))
for i, (col, lbl) in enumerate([
    (COL_GOLD,  "GBM Core / WHO IV"),
    (COL_BLUE,  "Edge / LGG (II)"),
    (COL_ROSE,  "rGBM / WHO III"),
    (COL_SKY,   "WHO I Glioma"),
    (COL_SLATE, "Normal Brain"),
]):
    yy = Y(0.725 - i * 0.052)
    L5_leg.append(svg_shape("square", X(lx + 0.010), yy, 5.0, fill=col, stroke="#FFFFFF", sw=0.5))
    L5_leg.append(svg_text(X(lx + 0.028), yy, lbl, size=7.5, fill="#334155"))

L5_leg.append(svg_text(X(lx), Y(0.395), "Public datasets", size=8.5, weight="bold", fill="#111827"))
for i, sh in enumerate(["tri", "square", "hex", "diamond"]):
    L5_leg.append(svg_shape(sh, X(lx + 0.012 + i * 0.028), Y(0.340), 5.2, fill="#FFFFFF", stroke="#475569", sw=1.1))
L5_leg.append(svg_text(X(lx), Y(0.260), "Filled = Discovery /", size=7.2, fill="#475569"))
L5_leg.append(svg_text(X(lx), Y(0.222), "Key Proteomic & Trial", size=7.2, fill="#475569"))

svg_content = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}pt" height="{H}pt" viewBox="0 0 {W} {H}">
  <g id="01_Background_Containers">
    {chr(10) + "    ".join(L1_bg)}
  </g>
  <g id="02_Header_Pills">
    {chr(10) + "    ".join(L2_hdr)}
  </g>
  <g id="03_Discovery_Icons">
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

print(f"Saved clean zero-clip-mask AI-editable SVG: {OUT_SVG} ({os.path.getsize(OUT_SVG):,} bytes)")
