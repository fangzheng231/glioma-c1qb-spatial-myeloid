#!/usr/bin/env python3
"""
33_unify_all_panel_letter_sizes.py
Unify EVERY panel letter (A-J / A-G) in Fig 3, Fig 4, and Fig 5 to the EXACT SAME
crisp bold Arial 72 px font size across top and bottom blocks, then update the Word manuscript.
"""

import os
from PIL import Image, ImageDraw, ImageFont

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
RES_DIR  = os.path.join(BASE_DIR, "results")
OUT_DIR  = os.path.join(RES_DIR, "14_nature_mega_figures")
TARGET_W = 4200

def get_bold_font(size=72):
    for fp in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf"]:
        if os.path.exists(fp):
            return ImageFont.truetype(fp, size)
    return ImageFont.load_default()

def load_rgb(rel_path):
    return Image.open(os.path.join(RES_DIR, rel_path)).convert("RGB")

def resize_to_width(img, target_w=TARGET_W):
    w, h = img.size
    return img.resize((target_w, int(round(h * (target_w / float(w))))), Image.Resampling.LANCZOS)

def patch_and_label(img, patches, font_size=72):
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

def stack_vertical(blocks, gap=50, pad_top=30, pad_bot=30):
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
    print(f"Saved unified {name}: {img.size[0]}x{img.size[1]}")

# ==============================================================================
# FIGURE 3 (A-J): Unify A-F (top) to exact same 72px bold Arial as G-J (bottom)
# ==============================================================================
f3_top = resize_to_width(load_rgb(r"09_nmf_tf_dex\Fig_Myeloid_NMF_and_Dexamethasone.png"), TARGET_W)
f3_top = patch_and_label(f3_top, [
    # Erase tiny old A, B, C, D, E, F and stamp unified 72px bold Arial at clean top-left corners
    (0.090, 0.010, 0.140, 0.065, "A", 0.012, 0.010),
    (0.415, 0.010, 0.460, 0.065, "B", 0.355, 0.010),
    (0.745, 0.010, 0.795, 0.065, "C", 0.715, 0.010),
    (0.090, 0.515, 0.130, 0.565, "D", 0.012, 0.510),
    (0.420, 0.515, 0.455, 0.565, "E", 0.355, 0.510),
    (0.745, 0.515, 0.790, 0.565, "F", 0.715, 0.510),
], font_size=72)

f3_bot = resize_to_width(load_rgb(r"13_peer_review_audit\FigS8_Specificity_Miller_GLASS_Control.png"), TARGET_W)
f3_bot = patch_and_label(f3_bot, [
    (0.000, 0.008, 0.048, 0.080, "G", 0.012, 0.022),
    (0.520, 0.008, 0.605, 0.080, "H", 0.545, 0.022),
    (0.000, 0.505, 0.058, 0.580, "I", 0.012, 0.518),
    (0.520, 0.505, 0.605, 0.580, "J", 0.545, 0.518),
], font_size=72)
save_mega(stack_vertical([f3_top, f3_bot], gap=50), "Fig3_Nature_Mega")

# ==============================================================================
# FIGURE 4 (A-G): Unify A-D (top) to exact same 72px bold Arial as E-G (bottom)
# ==============================================================================
f4_top = resize_to_width(load_rgb(r"08_neftel_malignant\Fig_Neftel_Malignant_Coupling.png"), TARGET_W)
f4_top = patch_and_label(f4_top, [
    (0.055, 0.015, 0.090, 0.060, "A", 0.015, 0.012),
    (0.525, 0.015, 0.565, 0.060, "B", 0.515, 0.012),
    (0.055, 0.505, 0.090, 0.550, "C", 0.015, 0.500),
    (0.525, 0.505, 0.565, 0.550, "D", 0.515, 0.500),
], font_size=72)

f4_bot_raw = load_rgb(r"05_liana_drug2cell\Fig6_LIANA_TME_Crosstalk.png")
wl, hl = f4_bot_raw.size
f4_bot = resize_to_width(f4_bot_raw.crop((0, int(hl * 0.068), wl, hl)), TARGET_W)
f4_bot_pad = Image.new("RGB", (TARGET_W, f4_bot.height + 70), (255, 255, 255))
f4_bot_pad.paste(f4_bot, (0, 70))
f4_bot_pad = patch_and_label(f4_bot_pad, [
    (0, 0, 0, 0, "E", 0.015, 0.005),
    (0, 0, 0, 0, "F", 0.365, 0.005),
    (0, 0, 0, 0, "G", 0.695, 0.005),
], font_size=72)
save_mega(stack_vertical([f4_top, f4_bot_pad], gap=50), "Fig4_Nature_Mega")

# ==============================================================================
# FIGURE 5 (A-J): Unify A-F (top) to exact same 72px bold Arial as G-J (mid/bot)
# ==============================================================================
f5_top = resize_to_width(load_rgb(r"10_spatial_niche_misty\Fig_Spatial_Niche_Distance_MISTy.png"), TARGET_W)
f5_top = patch_and_label(f5_top, [
    (0.045, 0.015, 0.080, 0.060, "A", 0.012, 0.012),
    (0.390, 0.015, 0.425, 0.060, "B", 0.355, 0.012),
    (0.680, 0.015, 0.750, 0.065, "C", 0.665, 0.012),
    (0.045, 0.495, 0.080, 0.540, "D", 0.012, 0.490),
    (0.390, 0.495, 0.425, 0.540, "E", 0.355, 0.490),
    (0.680, 0.495, 0.720, 0.540, "F", 0.665, 0.490),
], font_size=72)

f5_mid_raw = load_rgb(r"04_spatial\Fig4_Spatial_Niche_and_LR.png")
wm, hm = f5_mid_raw.size
f5_mid = resize_to_width(f5_mid_raw.crop((0, int(hm * 0.105), wm, hm)), TARGET_W)
f5_mid_pad = Image.new("RGB", (TARGET_W, f5_mid.height + 65), (255, 255, 255))
f5_mid_pad.paste(f5_mid, (0, 65))
f5_mid_pad = patch_and_label(f5_mid_pad, [
    (0, 0, 0, 0, "G", 0.012, 0.004),
    (0, 0, 0, 0, "H", 0.555, 0.004),
], font_size=72)

f5_bot_raw = load_rgb(r"04_spatial\spatrack\FigS5_SpaTrack_Combined.png")
ws, hs = f5_bot_raw.size
f5_bot = resize_to_width(f5_bot_raw.crop((0, int(hs * 0.074), ws, hs)), TARGET_W)
f5_bot_pad = Image.new("RGB", (TARGET_W, f5_bot.height + 65), (255, 255, 255))
f5_bot_pad.paste(f5_bot, (0, 65))
f5_bot_pad = patch_and_label(f5_bot_pad, [
    (0, 0, 0, 0, "I", 0.012, 0.004),
    (0, 0, 0, 0, "J", 0.695, 0.004),
], font_size=72)
save_mega(stack_vertical([f5_top, f5_mid_pad, f5_bot_pad], gap=45), "Fig5_Nature_Mega")
print("ALL PANEL LETTER SIZES UNIFIED!")
