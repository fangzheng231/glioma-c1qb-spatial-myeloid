#!/usr/bin/env python3
"""
32_rebuild_Fig1_aligned_with_user_PanelB.py
Rebuild Figure 1 (A-I, 9 panels) with:
  - User's newly edited crisp Panel B PDF (rendered at 400 DPI)
  - Strict grid alignment across all 4 rows (identical left & right margins, zero stray titles,
    unified bold Arial A-I tags with A, C, E, G locked on the exact same vertical x-axis)
"""

import os
import numpy as np
from PIL import Image, ImageDraw, ImageFont

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
RES_DIR  = os.path.join(BASE_DIR, "results")
OUT_DIR  = os.path.join(RES_DIR, "14_nature_mega_figures")
USER_PDF = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798273429566_c47d7369.pdf"

TARGET_W = 4200
PAD_X    = 130   # Strict left & right content margin for EVERY row
INNER_W  = TARGET_W - 2 * PAD_X
GAP_Y    = 85
GAP_X    = 75

def get_bold_font(size=76):
    for fp in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf"]:
        if os.path.exists(fp):
            return ImageFont.truetype(fp, size)
    return ImageFont.load_default()

def trim_white(img, thresh=248, pad=6):
    arr = np.asarray(img.convert("RGB"))
    mask = np.any(arr < thresh, axis=2)
    ys, xs = np.where(mask)
    if len(ys) == 0:
        return img
    y0, y1 = max(0, ys.min() - pad), min(arr.shape[0], ys.max() + pad)
    x0, x1 = max(0, xs.min() - pad), min(arr.shape[1], xs.max() + pad)
    return img.crop((x0, y0, x1, y1))

def render_pdf_page1(pdf_path, dpi=400):
    try:
        import fitz
        doc = fitz.open(pdf_path)
        pix = doc[0].get_pixmap(dpi=dpi, alpha=False)
        img = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
        doc.close()
        return img
    except Exception:
        import pypdfium2 as pdfium
        pdf = pdfium.PdfDocument(pdf_path)
        img = pdf[0].render(scale=dpi / 72.0).to_pil().convert("RGB")
        return img

def resize_to_h(img, target_h):
    w, h = img.size
    return img.resize((int(round(w * target_h / float(h))), target_h), Image.Resampling.LANCZOS)

def resize_to_w(img, target_w):
    w, h = img.size
    return img.resize((target_w, int(round(h * target_w / float(w)))), Image.Resampling.LANCZOS)

# --- 1. Row 1: Panel A (Study Design) + Panel B (User's Edited PDF) ---
ov = Image.open(os.path.join(RES_DIR, r"00_study_overview\Fig0_Study_Design_Overview.png")).convert("RGB")
wo, ho = ov.size
# Crop Panel A cleanly (left 41.5%, below top title band ~7.5%)
panelA = trim_white(ov.crop((0, int(ho * 0.085), int(wo * 0.415), ho)), pad=8)

# Render user's Panel B PDF at 400 DPI and trim whitespace cleanly
panelB = trim_white(render_pdf_page1(USER_PDF, dpi=400), pad=8)

# Scale Panel A and Panel B to the EXACT SAME HEIGHT such that wA + GAP_X + wB == INNER_W
arA = panelA.width / float(panelA.height)
arB = panelB.width / float(panelB.height)
row1_h = int(round((INNER_W - GAP_X) / (arA + arB)))
panelA_r = resize_to_h(panelA, row1_h)
panelB_r = resize_to_h(panelB, row1_h)
# Fine-adjust width by 1-2 px if rounding shifted total width
row1_img = Image.new("RGB", (INNER_W, row1_h), (255, 255, 255))
row1_img.paste(panelA_r, (0, 0))
row1_img.paste(panelB_r, (INNER_W - panelB_r.width, 0))
x_B_rel = (INNER_W - panelB_r.width) / float(INNER_W)

# --- 2. Rows 2 & 3: Proteomics Discovery Funnel (C-D and E-F) ---
fun = Image.open(os.path.join(RES_DIR, r"07_proteomics_funnel\Fig1_Proteomics_Discovery_Funnel.png")).convert("RGB")
wf, hf = fun.size
# Paint white over old A, B, C, D letters in fun before trimming
df = ImageDraw.Draw(fun)
for (x1, y1, x2, y2) in [
    (0.000, 0.000, 0.035, 0.055),
    (0.450, 0.000, 0.495, 0.055),
    (0.000, 0.495, 0.035, 0.555),
    (0.450, 0.495, 0.495, 0.555),
]:
    df.rectangle([int(x1 * wf), int(y1 * hf), int(x2 * wf), int(y2 * hf)], fill=(255, 255, 255))

row2_raw = trim_white(fun.crop((0, 0, wf, int(hf * 0.518))), pad=6)
row3_raw = trim_white(fun.crop((0, int(hf * 0.522), wf, hf)), pad=6)
row2_img = resize_to_w(row2_raw, INNER_W)
row3_img = resize_to_w(row3_raw, INNER_W)

# --- 3. Row 4: CPTAC-GBM Proteomics (G, H, I) ---
f6 = Image.open(os.path.join(RES_DIR, r"11_cptac_immunotherapy\Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png")).convert("RGB")
w6, h6 = f6.size
row4_raw = f6.crop((0, 0, w6, int(h6 * 0.485))).copy()
w4, h4 = row4_raw.size
d4 = ImageDraw.Draw(row4_raw)
for (x1, y1, x2, y2) in [
    (0.045, 0.020, 0.090, 0.115),
    (0.385, 0.020, 0.430, 0.115),
    (0.725, 0.020, 0.770, 0.115),
]:
    d4.rectangle([int(x1 * w4), int(y1 * h4), int(x2 * w4), int(y2 * h4)], fill=(255, 255, 255))
row4_trim = trim_white(row4_raw, pad=6)
row4_img  = resize_to_w(row4_trim, INNER_W)

# --- 4. Assemble Strictly Aligned 4-Row Portrait Canvas ---
TOP_M = 95
BOT_M = 70
LABEL_PAD = 55  # vertical headroom above each row for crisp A/B, C/D, E/F, G/H/I tags
total_h = (
    TOP_M + BOT_M
    + row1_img.height + row2_img.height + row3_img.height + row4_img.height
    + 3 * (GAP_Y + LABEL_PAD)
)

canvas = Image.new("RGB", (TARGET_W, total_h), (255, 255, 255))
draw = ImageDraw.Draw(canvas)
font = get_bold_font(76)

y = TOP_M
# Row 1 (A, B)
draw.text((48, y - 62), "A", fill=(17, 24, 39), font=font)
draw.text((PAD_X + int(x_B_rel * INNER_W) - 42, y - 62), "B", fill=(17, 24, 39), font=font)
canvas.paste(row1_img, (PAD_X, y))
y += row1_img.height + GAP_Y + LABEL_PAD

# Row 2 (C, D)
draw.text((48, y - 62), "C", fill=(17, 24, 39), font=font)
draw.text((PAD_X + int(0.465 * INNER_W), y - 62), "D", fill=(17, 24, 39), font=font)
canvas.paste(row2_img, (PAD_X, y))
y += row2_img.height + GAP_Y + LABEL_PAD

# Row 3 (E, F)
draw.text((48, y - 62), "E", fill=(17, 24, 39), font=font)
draw.text((PAD_X + int(0.465 * INNER_W), y - 62), "F", fill=(17, 24, 39), font=font)
canvas.paste(row3_img, (PAD_X, y))
y += row3_img.height + GAP_Y + LABEL_PAD

# Row 4 (G, H, I)
draw.text((48, y - 62), "G", fill=(17, 24, 39), font=font)
draw.text((PAD_X + int(0.355 * INNER_W), y - 62), "H", fill=(17, 24, 39), font=font)
draw.text((PAD_X + int(0.700 * INNER_W), y - 62), "I", fill=(17, 24, 39), font=font)
canvas.paste(row4_img, (PAD_X, y))

out_png = os.path.join(OUT_DIR, "Fig1_Nature_Mega.png")
out_pdf = os.path.join(OUT_DIR, "Fig1_Nature_Mega.pdf")
canvas.save(out_png, dpi=(300, 300))
canvas.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved strictly aligned Fig1_Nature_Mega: {canvas.size[0]}x{canvas.size[1]} (ratio 1:{canvas.size[1]/canvas.size[0]:.2f})")
