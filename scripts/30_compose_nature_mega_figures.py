#!/usr/bin/env python3
"""
30_compose_nature_mega_figures.py
Compose 6 Full-Page Portrait Nature/Cell-Density Main Figures (A4 portrait aspect, 8-12 panels each,
unified bold Arial panel tags, zero duplicate letters, 300 DPI PNG + PDF):
  Fig 1 (A-I, 9 panels):  Overview + iTRAQ Funnel (A-F) + CPTAC-GBM Proteomics (G-I)
  Fig 2 (A-H, 8 panels):  Global 123k Atlas + Myeloid 59k 14-Subclusters (A-E) + Upstream CollecTRI TFs (F-H)
  Fig 3 (A-J, 10 panels): Consensus NMF K=8 & Glucocorticoid Partitioning (A-F) + 5-Cohort Matrix, Nested OLS, Overlap-Excluded Ref, Raw UMI HAVCR2 (G-J)
  Fig 4 (A-G, 7 panels):  Malignant Neftel Coupling (A-D) + LIANA 5-Algorithm TME Crosstalk (E-G)
  Fig 5 (A-J, 10 panels): Dual-Center Spatial Niches, Distance GAMs & MISTy (A-F) + Paired Core/Edge & Proximity L-R (G-H) + SpaTrack Trajectories & Cascade (I-J)
  Fig 6 (A-L, 12 panels): GLASS Longitudinal + GSE121810 Anti-PD-1 + Survival Meta (A-C) + Bulk Clinical WHO/IDH/KM/Cox (D-I) + drug2cell Therapeutics & UMAPs (J-L)
"""

import os
from PIL import Image, ImageDraw, ImageFont

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
RES_DIR  = os.path.join(BASE_DIR, "results")
OUT_DIR  = os.path.join(RES_DIR, "14_nature_mega_figures")
os.makedirs(OUT_DIR, exist_ok=True)

TARGET_W = 4200  # 14.0 inches @ 300 DPI

def get_bold_font(size):
    for fp in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf", r"C:\Windows\Fonts\DejaVuSans-Bold.ttf"]:
        if os.path.exists(fp):
            return ImageFont.truetype(fp, size)
    return ImageFont.load_default()

def load_rgb(rel_path):
    return Image.open(os.path.join(RES_DIR, rel_path)).convert("RGB")

def resize_to_width(img, target_w=TARGET_W):
    w, h = img.size
    new_h = int(round(h * (target_w / float(w))))
    return img.resize((target_w, new_h), Image.Resampling.LANCZOS)

def patch_and_label(img, patches, font_size=72):
    """
    patches: list of (rx1, ry1, rx2, ry2, new_label, lx, ly) in fractional coordinates [0..1] of img.
    Paints pure white over (rx1, ry1, rx2, ry2) and stamps bold Arial new_label at (lx, ly).
    """
    im = img.copy()
    draw = ImageDraw.Draw(im)
    w, h = im.size
    font = get_bold_font(font_size)
    for (rx1, ry1, rx2, ry2, lbl, lx, ly) in patches:
        if rx2 > rx1 and ry2 > ry1:
            draw.rectangle([int(rx1 * w), int(ry1 * h), int(rx2 * w), int(ry2 * h)], fill=(255, 255, 255))
        if lbl:
            draw.text((int(lx * w), int(ly * h)), lbl, fill=(17, 24, 39), font=font)
    return im

def stack_vertical(blocks, gap=60, pad_top=30, pad_bot=30):
    resized = [resize_to_width(b, TARGET_W) for b in blocks]
    total_h = pad_top + pad_bot + sum(b.height for b in resized) + gap * (len(resized) - 1)
    canvas = Image.new("RGB", (TARGET_W, total_h), (255, 255, 255))
    y = pad_top
    for b in resized:
        canvas.paste(b, (0, y))
        y += b.height + gap
    return canvas

def save_mega(img, name):
    png_p = os.path.join(OUT_DIR, f"{name}.png")
    pdf_p = os.path.join(OUT_DIR, f"{name}.pdf")
    img.save(png_p, dpi=(300, 300))
    img.save(pdf_p, "PDF", resolution=300.0)
    print(f"Saved {name}: {img.size[0]}x{img.size[1]} px (ratio 1:{img.size[1]/img.size[0]:.2f}) -> {png_p}")

# ==============================================================================
# FIGURE 1 (A-I, 9 panels): Overview + iTRAQ Funnel (A-F) + CPTAC Proteomics (G-I)
# ==============================================================================
f1_top = load_rgb(r"07_proteomics_funnel\Fig1_Overview_and_Proteomics_Combined.png")
f6_src = load_rgb(r"11_cptac_immunotherapy\Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png")
w6, h6 = f6_src.size
f1_bot = f6_src.crop((0, 0, w6, int(h6 * 0.485)))
f1_bot = resize_to_width(f1_bot, TARGET_W)
f1_bot = patch_and_label(f1_bot, [
    (0.055, 0.030, 0.085, 0.105, "G", 0.058, 0.035),
    (0.390, 0.030, 0.425, 0.105, "H", 0.394, 0.035),
    (0.730, 0.030, 0.765, 0.105, "I", 0.735, 0.035),
], font_size=68)
fig1 = stack_vertical([f1_top, f1_bot], gap=40)
save_mega(fig1, "Fig1_Nature_Mega")

# ==============================================================================
# FIGURE 2 (A-H, 8 panels): Global 123k + Myeloid 59k (A-E) + Upstream TFs (F-H)
# ==============================================================================
f2_top = load_rgb(r"03_pub_figures\Fig2_Global_and_Myeloid_Atlas_Combined.png")
f2_bot = load_rgb(r"09_nmf_tf_dex\Fig_Myeloid_TF_Regulons.png")
f2_bot = resize_to_width(f2_bot, TARGET_W)
f2_bot = patch_and_label(f2_bot, [
    (0.045, 0.040, 0.075, 0.100, "F", 0.050, 0.045),
    (0.300, 0.040, 0.335, 0.100, "G", 0.305, 0.045),
    (0.570, 0.030, 0.605, 0.095, "H", 0.575, 0.035),
], font_size=72)
fig2 = stack_vertical([f2_top, f2_bot], gap=50)
save_mega(fig2, "Fig2_Nature_Mega")

# ==============================================================================
# FIGURE 3 (A-J, 10 panels): Consensus NMF & GC (A-F) + 5-Cohort Matrix & Nested OLS & UMI HAVCR2 (G-J)
# ==============================================================================
f3_top = load_rgb(r"09_nmf_tf_dex\Fig_Myeloid_NMF_and_Dexamethasone.png")
f3_bot = load_rgb(r"13_peer_review_audit\FigS8_Specificity_Miller_GLASS_Control.png")
f3_bot = resize_to_width(f3_bot, TARGET_W)
f3_bot = patch_and_label(f3_bot, [
    (0.000, 0.008, 0.048, 0.080, "G", 0.012, 0.022),
    (0.520, 0.008, 0.605, 0.080, "H", 0.545, 0.022),
    (0.000, 0.505, 0.058, 0.580, "I", 0.012, 0.518),
    (0.520, 0.505, 0.605, 0.580, "J", 0.545, 0.518),
], font_size=72)
fig3 = stack_vertical([f3_top, f3_bot], gap=50)
save_mega(fig3, "Fig3_Nature_Mega")

# ==============================================================================
# FIGURE 4 (A-G, 7 panels): Malignant Neftel Coupling (A-D) + LIANA Crosstalk (E-G)
# ==============================================================================
f4_top = load_rgb(r"08_neftel_malignant\Fig_Neftel_Malignant_Coupling.png")
f4_bot_raw = load_rgb(r"05_liana_drug2cell\Fig6_LIANA_TME_Crosstalk.png")
wl, hl = f4_bot_raw.size
# Crop out the top title band cleanly
f4_bot = f4_bot_raw.crop((0, int(hl * 0.068), wl, hl))
f4_bot = resize_to_width(f4_bot, TARGET_W)
# Add small top white padding for clean bold E, F, G tags
f4_bot_pad = Image.new("RGB", (TARGET_W, f4_bot.height + 70), (255, 255, 255))
f4_bot_pad.paste(f4_bot, (0, 70))
f4_bot_pad = patch_and_label(f4_bot_pad, [
    (0, 0, 0, 0, "E", 0.015, 0.005),
    (0, 0, 0, 0, "F", 0.365, 0.005),
    (0, 0, 0, 0, "G", 0.695, 0.005),
], font_size=72)
fig4 = stack_vertical([f4_top, f4_bot_pad], gap=50)
save_mega(fig4, "Fig4_Nature_Mega")

# ==============================================================================
# FIGURE 5 (A-J, 10 panels): Dual-Center Spatial + Distance + MISTy (A-F) + Paired/LR (G-H) + SpaTrack (I-J)
# ==============================================================================
f5_top = load_rgb(r"10_spatial_niche_misty\Fig_Spatial_Niche_Distance_MISTy.png")
f5_mid_raw = load_rgb(r"04_spatial\Fig4_Spatial_Niche_and_LR.png")
wm, hm = f5_mid_raw.size
f5_mid = f5_mid_raw.crop((0, int(hm * 0.105), wm, hm))
f5_mid = resize_to_width(f5_mid, TARGET_W)
f5_mid_pad = Image.new("RGB", (TARGET_W, f5_mid.height + 65), (255, 255, 255))
f5_mid_pad.paste(f5_mid, (0, 65))
f5_mid_pad = patch_and_label(f5_mid_pad, [
    (0, 0, 0, 0, "G", 0.012, 0.004),
    (0, 0, 0, 0, "H", 0.555, 0.004),
], font_size=72)

f5_bot_raw = load_rgb(r"04_spatial\spatrack\FigS5_SpaTrack_Combined.png")
ws, hs = f5_bot_raw.size
f5_bot = f5_bot_raw.crop((0, int(hs * 0.074), ws, hs))
f5_bot = resize_to_width(f5_bot, TARGET_W)
f5_bot_pad = Image.new("RGB", (TARGET_W, f5_bot.height + 65), (255, 255, 255))
f5_bot_pad.paste(f5_bot, (0, 65))
f5_bot_pad = patch_and_label(f5_bot_pad, [
    (0, 0, 0, 0, "I", 0.012, 0.004),
    (0, 0, 0, 0, "J", 0.695, 0.004),
], font_size=72)

fig5 = stack_vertical([f5_top, f5_mid_pad, f5_bot_pad], gap=45)
save_mega(fig5, "Fig5_Nature_Mega")

# ==============================================================================
# FIGURE 6 (A-L, 12 panels): GLASS + Anti-PD-1 + Survival Meta (A-C) + Bulk Clinical (D-I) + drug2cell (J-L)
# ==============================================================================
f6_top = f6_src.crop((0, int(h6 * 0.495), w6, h6))
f6_top = resize_to_width(f6_top, TARGET_W)
f6_top = patch_and_label(f6_top, [
    (0.050, 0.030, 0.085, 0.110, "A", 0.055, 0.035),
    (0.395, 0.030, 0.430, 0.110, "B", 0.400, 0.035),
    (0.730, 0.030, 0.770, 0.110, "C", 0.738, 0.035),
], font_size=68)

f6_mid = load_rgb(r"06_bulk_clinical\Fig8_Bulk_Clinical_Validation.png")
f6_mid = resize_to_width(f6_mid, TARGET_W)
f6_mid = patch_and_label(f6_mid, [
    (0.000, 0.002, 0.040, 0.060, "D", 0.008, 0.010),
    (0.330, 0.002, 0.375, 0.060, "E", 0.340, 0.010),
    (0.660, 0.002, 0.705, 0.060, "F", 0.670, 0.010),
    (0.000, 0.495, 0.040, 0.558, "G", 0.008, 0.505),
    (0.308, 0.495, 0.375, 0.558, "H", 0.315, 0.505),
    (0.615, 0.495, 0.638, 0.540, "I", 0.620, 0.498),
], font_size=68)

f6_bot = load_rgb(r"05_liana_drug2cell\FigS9_drug2cell_Combined.png")
f6_bot = resize_to_width(f6_bot, TARGET_W)
f6_bot = patch_and_label(f6_bot, [
    (0.045, 0.015, 0.075, 0.060, "J", 0.050, 0.020),
    (0.515, 0.015, 0.545, 0.060, "K", 0.520, 0.020),
    (0.045, 0.555, 0.075, 0.605, "L", 0.050, 0.560),
], font_size=68)

fig6 = stack_vertical([f6_top, f6_mid, f6_bot], gap=45)
save_mega(fig6, "Fig6_Nature_Mega")
print("ALL 6 NATURE-DENSITY MEGA-FIGURES COMPOSED!")
