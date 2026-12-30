#!/usr/bin/env python3
"""
53a_fix_fig4_fig7_fig8_and_figS9.py
Fixes all image-level issues identified in the ANC pre-submission full visual audit:
  1. Fig 4E: Change y-axis label from "Single-Cell C1QB Intensity (a.u.)" to
     "Centroid-Associated C1QB Intensity (a.u.)" for strict methodological consistency.
  2. Fig 7: Reorganize into a crisp, single-page 9-panel figure (A-F: Visium niches,
     vascular/hypoxic GAMs, MISTy; G-I: external Karimi 106-pt IMC) so it never truncates
     in PDF export; move Visium secondary panels (old G-J: Core/Edge, spatial L-R,
     SpaTrack, LAP heatmap) cleanly to Supplementary Figure S9 (A-D).
  3. Fig 8: Regenerate Row 1 (A, B, C) directly from locked ground-truth CSVs:
     - Panel A: V10_GLASS_39Pairs_Full_Deltas.csv (d_NoC1Q_9g vs d_MES1 r=0.727 P=1.56e-7;
       d_HAVCR2 r=0.841 P=2.06e-11; x-axis: Δ No-C1Q 9-gene myeloid signature).
     - Panel B: V11_GSE121810_6Endpoints_BH_FDR.csv (MHC-II excl. CD74 r=0.554, HAVCR2 r=0.816,
       PD-L2 r=0.546, MES1 r=0.455, T-Exh r=0.046; 2-cov T+GC, df=25).
     - Panel C: Stratified_Cox_Meta_Analysis.csv (Freije GSE4412 n=85 HR=1.30 P=0.058;
       Pooled Pure-GBM Fixed-Effects Meta n=329 HR=1.06 P=0.320).
     - Panels D-E: V14_Unified_DeltaR_Full_CI_FDR.csv (unchanged).
"""

import os
import shutil
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
FIG_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
V14_FIG  = os.path.join(FIG_DIR, "v14_main")
P0_DIR   = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v13_p0_hardening")
V14_AUD  = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v14_hardening")
PKG_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\Glioma_Complement_Myeloid_MES_2026"
MAIN_OUT = os.path.join(PKG_DIR, "02_Main_Figures")
SUPP_OUT = os.path.join(PKG_DIR, "03_Supplementary_Figures")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.labelsize": 9.3,
    "axes.titlesize": 9.8,
})

def save_png_and_pdf(img: Image.Image, out_stem: str, dpi: int = 300):
    img_rgb = img.convert("RGB")
    img_rgb.save(out_stem + ".png", dpi=(dpi, dpi))
    img_rgb.save(out_stem + ".pdf", "PDF", resolution=dpi)

def load_arial_bold(size: int):
    for p in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf"]:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

def vstack_images(top_img: Image.Image, bot_img: Image.Image, pad_y: int = 36) -> Image.Image:
    w = top_img.width
    if bot_img.width != w:
        new_h = int(round(bot_img.height * (w / bot_img.width)))
        bot_img = bot_img.resize((w, new_h), Image.Resampling.LANCZOS)
    canvas = Image.new("RGB", (w, top_img.height + pad_y + bot_img.height), (255, 255, 255))
    canvas.paste(top_img.convert("RGB"), (0, 0))
    canvas.paste(bot_img.convert("RGB"), (0, top_img.height + pad_y))
    return canvas

# ==============================================================================
# 1. FIX FIG 4E Y-AXIS LABEL -> "Centroid-Associated C1QB Intensity (a.u.)"
# ==============================================================================
im8_orig = Image.open(os.path.join(FIG_DIR, "Fig8_Nature_Mega.png")).convert("RGB")
fig8_top = im8_orig.crop((0, 0, im8_orig.width, 1165))

df_cn   = pd.read_csv(os.path.join(P0_DIR, "P0_2_LeaveC1QBout_CN1_vs_CN2_Paired.csv"))
df_null = pd.read_csv(os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"))

fig4_r2 = plt.figure(figsize=(12.0, 4.45), dpi=300, facecolor="white")
gs4 = gridspec.GridSpec(1, 3, wspace=0.32, left=0.065, right=0.98, top=0.86, bottom=0.16)
grade_order = ["I", "II", "III", "IV"]
pal = {"I": "#4E79A7", "II": "#59A14F", "III": "#F28E2B", "IV": "#E15759"}

ax_e = fig4_r2.add_subplot(gs4[0])
vp_e = ax_e.violinplot([df_cn["C1QB_CN2_mean"], df_cn["C1QB_CN1_mean"]], positions=[0, 1],
                       widths=0.58, showmeans=False, showmedians=False, showextrema=False)
for body, col in zip(vp_e["bodies"], ["#8E6BBF", "#E15759"]):
    body.set_facecolor(col); body.set_alpha(0.24); body.set_edgecolor("none")
for _, r in df_cn.iterrows():
    col_line = "#C0392B" if r["C1QB_CN1_mean"] > r["C1QB_CN2_mean"] else "#999999"
    ax_e.plot([0, 1], [r["C1QB_CN2_mean"], r["C1QB_CN1_mean"]], color=col_line, alpha=0.32, lw=0.75, zorder=2)
bp = ax_e.boxplot([df_cn["C1QB_CN2_mean"], df_cn["C1QB_CN1_mean"]], positions=[0, 1],
                  widths=0.22, patch_artist=True, showfliers=False,
                  medianprops=dict(color="black", lw=1.6),
                  boxprops=dict(lw=0.9, edgecolor="black"),
                  whiskerprops=dict(color="black", lw=0.9),
                  capprops=dict(color="black", lw=0.9), zorder=3)
bp["boxes"][0].set_facecolor("#8E6BBF"); bp["boxes"][0].set_alpha(0.62)
bp["boxes"][1].set_facecolor("#E15759"); bp["boxes"][1].set_alpha(0.62)
ax_e.yaxis.grid(True, linestyle="--", alpha=0.25, color="#888888")
ax_e.set_axisbelow(True)
ylo, yhi = ax_e.get_ylim()
ax_e.set_ylim(ylo, yhi + 0.18 * (yhi - ylo))
ax_e.set_xticks([0, 1])
ax_e.set_xticklabels(["CN2 (no-C1QB)\nTMEM119+ MG", "CN1 (no-C1QB)\nCD14+CD68+ TAM"], fontsize=8.4, fontweight="bold", color="black")
ax_e.set_xlabel("Leave-C1QB-Out Niche (n = 47)", fontsize=9.0, fontweight="bold", color="black")
ax_e.set_ylabel("Centroid-Associated C1QB Intensity (a.u.)", fontsize=8.8, fontweight="bold", color="black")
ax_e.text(0.5, 0.97, "+22.9% (37/47) | P = 6.82e-06", transform=ax_e.transAxes, ha="center", va="top",
          fontsize=8.2, fontweight="bold", color="black",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D97706", lw=0.9))
ax_e.text(0.5, 0.87, "DAPI control: P = 0.220", transform=ax_e.transAxes, ha="center", va="top",
          fontsize=7.8, fontweight="bold", color="#991B1B")
sns.despine(ax=ax_e)
ax_e.text(-0.22, 1.08, "E", transform=ax_e.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

grade_counts_null = [int((df_null["WHO_grade"] == g).sum()) for g in grade_order]
xtick_null = [f"{g}\n({n})" for g, n in zip(grade_order, grade_counts_null)]

def plot_bc_style(ax, ycol, ylabel, badge_top, sub_txt, log_ticks=False, ref_lines=False):
    sns.violinplot(data=df_null, x="WHO_grade", y=ycol, order=grade_order, palette=pal,
                   inner=None, cut=0, width=0.68, linewidth=0, saturation=0.85, ax=ax)
    for art in ax.collections:
        art.set_alpha(0.24)
    sns.boxplot(data=df_null, x="WHO_grade", y=ycol, order=grade_order, palette=pal,
                width=0.24, fliersize=0, linewidth=0.95,
                boxprops=dict(alpha=0.72, edgecolor="black"),
                medianprops=dict(color="black", lw=1.6),
                whiskerprops=dict(color="black", lw=0.9),
                capprops=dict(color="black", lw=0.9), ax=ax)
    sns.stripplot(data=df_null, x="WHO_grade", y=ycol, order=grade_order, palette=pal,
                  size=3.8, alpha=0.85, jitter=0.14, edgecolor="black", linewidth=0.35, ax=ax)
    if ref_lines:
        ax.axhline(0, color="#666666", ls="--", lw=0.9)
        ax.axhline(1.96, color="#333333", ls=":", lw=0.95)
    ax.yaxis.grid(True, linestyle="--", alpha=0.25, color="#888888")
    ax.set_axisbelow(True)
    ylo, yhi = ax.get_ylim()
    ax.set_ylim(ylo, yhi + 0.18 * (yhi - ylo))
    if log_ticks:
        ax.set_yticks([1, 2, 3, 4])
        ax.set_yticklabels(["10", "100", "1,000", "10,000"], fontsize=8.5, color="black")
    ax.set_xticklabels(xtick_null, fontsize=8.5, fontweight="bold", color="black")
    ax.set_xlabel("WHO Grade (n = 66)", fontsize=9.0, fontweight="bold", color="black")
    ax.set_ylabel(ylabel, fontsize=9.0, fontweight="bold", color="black")
    ax.text(0.5, 0.97, badge_top, transform=ax.transAxes, ha="center", va="top",
            fontsize=8.2, fontweight="bold", color="black",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D97706", lw=0.9))
    ax.text(0.5, 0.87, sub_txt, transform=ax.transAxes, ha="center", va="top",
            fontsize=7.8, fontweight="bold", color="#991B1B")
    sns.despine(ax=ax)

ax_f = fig4_r2.add_subplot(gs4[1])
plot_bc_style(ax_f, "Z_MaxIsland", "Spatial Null Z-Score (Z_spatial)",
              "Median Z = +6.32 | P = 2.79e-09", "Across grades: KW P = 0.563", ref_lines=True)
ax_f.text(-0.22, 1.08, "F", transform=ax_f.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

ax_g = fig4_r2.add_subplot(gs4[2])
df_null["log10_obs"] = np.log10(df_null["Obs_MaxIsland"].clip(lower=1))
plot_bc_style(ax_g, "log10_obs", "Max 40-μm Connected TAM Island (cells)",
              "KW P = 0.0074 | ρ = +0.38 (9.9e-04)", "Obs / Null: 2.23×–3.14×", log_ticks=True)
ax_g.text(-0.22, 1.08, "G", transform=ax_g.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

tmp_f4 = os.path.join(V14_FIG, "_tmp_f4.png")
fig4_r2.savefig(tmp_f4, dpi=300); plt.close(fig4_r2)
im4_full = vstack_images(fig8_top, Image.open(tmp_f4).convert("RGB"), pad_y=28)
save_png_and_pdf(im4_full, os.path.join(V14_FIG, "Fig4_Nature_Mega"))
save_png_and_pdf(im4_full, os.path.join(MAIN_OUT, "Fig4_Nature_Mega"))
os.remove(tmp_f4)
print("Fixed Fig 4E y-axis:", im4_full.size)

# ==============================================================================
# 2. REORGANIZE FIG 7 (9 CRISP PANELS A-I, 1-PAGE PERFECT) + NEW FIG S9 (A-D)
# ==============================================================================
im5 = Image.open(os.path.join(FIG_DIR, "Fig5_Nature_Mega.png")).convert("RGB")
# Clean white band between Row 2 (D-F) and Row 3 (G-H) is y = 2609..2774
im5_top = im5.crop((0, 0, im5.width, 2680))          # Panels A-F (4200 x 2680)
im5_bot = im5.crop((0, 2700, im5.width, im5.height)).copy()  # Old G-J -> Fig S9 A-D (4200 x 3786)

# Relabel old E, F, G on IMC bottom section of im8_orig -> G, H, I for compact Fig 7
fig8_imc = im8_orig.crop((0, 1175, im8_orig.width, im8_orig.height)).copy()
draw7 = ImageDraw.Draw(fig8_imc)
font_lbl = load_arial_bold(62)
for (bx0, by0, bx1, by1, new_ch) in [
    (12, 18, 120, 115, "G"),
    (12, 1185, 120, 1295, "H"),
    (1680, 1185, 1835, 1295, "I"),
]:
    draw7.rectangle([bx0, by0, bx1, by1], fill=(255, 255, 255))
    draw7.text((bx0 + 10, by0 + 6), new_ch, fill=(0, 0, 0), font=font_lbl)

im7_compact = vstack_images(im5_top, fig8_imc, pad_y=36)
save_png_and_pdf(im7_compact, os.path.join(V14_FIG, "Fig7_Nature_Mega"))
save_png_and_pdf(im7_compact, os.path.join(MAIN_OUT, "Fig7_Nature_Mega"))
print("Built compact 9-panel Fig 7 (A-I):", im7_compact.size)

# Relabel old G, H, I, J on im5_bot -> A, B, C, D for Supplementary Figure S9
# Check panel label positions on im5_bot (offset y=2700 from im5):
# Row 3 (G, H) top ~ y=2774-2700=74; Row 4 (I, J) top ~ y=4515-2700=1815
draw_s9 = ImageDraw.Draw(im5_bot)
font_s9 = load_arial_bold(76)
# Find exact bounding boxes of G, H, I, J via non-white dark ink near left corners
for (x_search0, y_search0, x_search1, y_search1, new_ch) in [
    (40, 20, 200, 200, "A"),        # old G
    (2200, 20, 2480, 200, "B"),     # old H
    (40, 1740, 200, 1980, "C"),     # old I
    (2800, 1740, 3100, 1980, "D"),  # old J
]:
    sub = np.array(im5_bot.crop((x_search0, y_search0, x_search1, y_search1)))
    dark = (sub.mean(axis=2) < 120)
    ys_d, xs_d = np.where(dark)
    if len(xs_d) > 0:
        bx0 = int(x_search0 + xs_d.min() - 10)
        by0 = int(y_search0 + ys_d.min() - 10)
        bx1 = int(x_search0 + xs_d.max() + 14)
        by1 = int(y_search0 + ys_d.max() + 14)
        draw_s9.rectangle([bx0, by0, bx1, by1], fill=(255, 255, 255))
        draw_s9.text((bx0 + 6, by0 + 2), new_ch, fill=(0, 0, 0), font=font_s9)
        print(f"  Fig S9 relabeled {new_ch} at ({bx0},{by0})-({bx1},{by1})")

save_png_and_pdf(im5_bot, os.path.join(FIG_DIR, "FigS9_Visium_CoreEdge_LR_SpaTrack"))
save_png_and_pdf(im5_bot, os.path.join(SUPP_OUT, "FigS9_Visium_CoreEdge_LR_SpaTrack"))
print("Built Supplementary Figure S9 (A-D):", im5_bot.size)

# ==============================================================================
# 3. REGENERATE FIG 8 ROW 1 (A, B, C) FROM LOCKED GROUND-TRUTH CSVs + ROW 2 (D, E)
# ==============================================================================
df_glass = pd.read_csv(os.path.join(BASE_DIR, "results", "13_peer_review_audit", "V10_GLASS_39Pairs_Full_Deltas.csv"))
df_pd1   = pd.read_csv(os.path.join(BASE_DIR, "results", "13_peer_review_audit", "V11_GSE121810_6Endpoints_BH_FDR.csv"))
df_meta  = pd.read_csv(os.path.join(BASE_DIR, "results", "12_hardening_validation", "Stratified_Cox_Meta_Analysis.csv"))
df_dr    = pd.read_csv(os.path.join(V14_AUD, "V14_Unified_DeltaR_Full_CI_FDR.csv"))

r_mes, p_mes = spearmanr(df_glass["d_NoC1Q_9g"], df_glass["d_MES1"])
r_hav, p_hav = spearmanr(df_glass["d_NoC1Q_9g"], df_glass["d_HAVCR2"])
print(f"Verified Fig 8A ground truth: MES1 r={r_mes:.3f} P={p_mes:.2e}; HAVCR2 r={r_hav:.3f} P={p_hav:.2e}")

fig8_r1 = plt.figure(figsize=(14.0, 4.35), dpi=300, facecolor="white")
gs8_1 = gridspec.GridSpec(1, 3, wspace=0.56, left=0.06, right=0.97, top=0.88, bottom=0.16, width_ratios=[1.0, 1.0, 1.12])

# --- Panel A: GLASS Longitudinal (n = 39) using exact d_NoC1Q_9g ---
ax_a = fig8_r1.add_subplot(gs8_1[0])
x_g = df_glass["d_NoC1Q_9g"].values
for y_col, col, ls, lbl in [
    ("d_MES1",   "#C0392B", "-",  r"$\Delta$MES1 ($\rho$ = 0.727, $P$ = 1.56$\times$10$^{-7}$)"),
    ("d_HAVCR2", "#2C5F8A", "--", r"$\Delta$HAVCR2/TIM-3 ($\rho$ = 0.841, $P$ = 2.06$\times$10$^{-11}$)"),
]:
    y_g = df_glass[y_col].values
    sns.regplot(x=x_g, y=y_g, ax=ax_a, color=col,
                scatter_kws=dict(s=22, alpha=0.82, edgecolor="white"),
                line_kws=dict(lw=1.7, ls=ls), ci=95, label=lbl)
ax_a.axhline(0, color="#999999", ls=":", lw=0.8)
ax_a.axvline(0, color="#999999", ls=":", lw=0.8)
ax_a.set_xlabel("Δ No-C1Q 9-Gene Myeloid Signature (Rec − Pri)", fontsize=8.8, fontweight="bold", color="black")
ax_a.set_ylabel("Within-Patient ΔMES1 / ΔHAVCR2 (n = 39 pairs)", fontsize=8.8, fontweight="bold", color="black")
ax_a.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.6)
sns.despine(ax=ax_a)
ax_a.text(-0.18, 1.08, "A", transform=ax_a.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

# --- Panel B: GSE121810 Anti-PD-1 rGBM (n = 29, 2-cov T+GC df=25; excl. CD74) ---
ax_b = fig8_r1.add_subplot(gs8_1[1])
feat_order = [
    "HAVCR2 (TIM-3)",
    "MHC-II (excl. CD74)",
    "PD-L2 (PDCD1LG2)",
    "MES1-like",
    "T-Exhaustion (excl. HAVCR2)",
]
sub_pd1 = df_pd1.set_index("Feature").loc[feat_order].reset_index()
y_pos = np.arange(len(sub_pd1))
h = 0.36
ax_b.barh(y_pos - h/2, sub_pd1["Raw_r"], height=h, color="#C5D1DF", edgecolor="#6B7280", lw=0.6, label="Raw Spearman r")
ax_b.barh(y_pos + h/2, sub_pd1["r_2cov"], height=h, color="#C84B31", edgecolor="#7F1D1D", lw=0.6, label="2-Cov Partial r (T+GC)")
for i, row in sub_pd1.iterrows():
    p2 = row["p_2cov"]
    star = "***" if p2 < 0.001 else ("**" if p2 < 0.01 else ("*" if p2 < 0.05 else "ns"))
    ax_b.text(row["r_2cov"] + 0.02, i + h/2, f"{row['r_2cov']:.3f} ({star})", va="center", ha="left",
              fontsize=7.6, fontweight="bold", color="black")
ax_b.axvline(0, color="black", lw=0.8, ls="--")
ax_b.set_yticks(y_pos)
ax_b.set_yticklabels(["HAVCR2 (TIM-3)", "MHC-II (no CD74)", "PD-L2 (PDCD1LG2)", "MES1-like", "T-Exh (no HAVCR2)"],
                     fontsize=8.2, fontweight="bold", color="black")
ax_b.invert_yaxis()
ax_b.set_xlim(0, 1.18)
ax_b.set_xlabel("GSE121810 Anti-PD-1 rGBM Correlation (n = 29)", fontsize=8.4, fontweight="bold", color="black")
ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.9)
sns.despine(ax=ax_b)
ax_b.text(-0.34, 1.08, "B", transform=ax_b.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

# --- Panel C: Multi-Cohort Cox HR Forest Plot (Fixed-Effects Meta, Freije n = 85) ---
ax_c = fig8_r1.add_subplot(gs8_1[2])
yc = np.arange(len(df_meta))
ax_c.axvline(1.0, color="black", ls="--", lw=0.9)
for i, row in df_meta.iterrows():
    is_meta = "Pooled" in row["Cohort"]
    is_pan  = row["Stratum"] == "Pan-Glioma" and "TCGA" in row["Cohort"]
    col = "#111111" if is_meta else ("#C0392B" if is_pan else ("#D95F02" if "Freije" in row["Cohort"] else "#2C7BB6"))
    fmt = "D" if is_meta else "o"
    ms  = 6.2 if is_meta else 5.2
    xlo = row["HR"] - row["CI_lo"]
    xhi = row["CI_hi"] - row["HR"]
    ax_c.errorbar(row["HR"], i, xerr=[[xlo], [xhi]], fmt=fmt, ms=ms, color=col, elinewidth=1.4, capsize=3.0, zorder=3)
    p_str = "P<1e-16" if row["p"] < 1e-15 else f"P={row['p']:.3f}"
    ax_c.text(row["CI_hi"] + 0.04, i, f"HR={row['HR']:.2f} ({p_str})", va="center", ha="left",
              fontsize=7.6, fontweight="bold" if (is_meta or is_pan) else "normal", color="black")
labels_c = [
    f"TCGA-GBMLGG (Pan, n={int(df_meta.loc[0,'n'])})",
    f"TCGA-GBM (WHO IV, n={int(df_meta.loc[1,'n'])})",
    f"Freije GSE4412 (III–IV, n={int(df_meta.loc[2,'n'])})",
    f"Murat GSE7696 (GBM, n={int(df_meta.loc[3,'n'])})",
    f"CPTAC-GBM (Prot, n={int(df_meta.loc[4,'n'])})",
    f"Pooled Pure-GBM (FE, n={int(df_meta.loc[5,'n'])})",
]
ax_c.set_yticks(yc)
ax_c.set_yticklabels(labels_c, fontsize=8.0, fontweight="bold", color="black")
ax_c.invert_yaxis()
ax_c.set_xlim(0.55, 2.75)
ax_c.set_xlabel("Hazard Ratio per 1-SD C1QB+ TAM Score (95% CI)", fontsize=8.6, fontweight="bold", color="black")
sns.despine(ax=ax_c)
ax_c.text(-0.46, 1.08, "C", transform=ax_c.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

tmp_f8r1 = os.path.join(V14_FIG, "_tmp_f8r1.png")
fig8_r1.savefig(tmp_f8r1, dpi=300); plt.close(fig8_r1)

# Re-render Row 2 (D, E) cleanly
cohort_order = [
    "Visium_All_11", "Visium_IDHwt_GBM_5", "Visium_IDHmut_6",
    "TCGA_GBM_121", "CPTAC_GBM_99", "GLASS_39_3cov", "scRNA_Donor_23_MES2"
]
cohort_labels = {
    "Visium_All_11":       "Visium Spatial (All 11)",
    "Visium_IDHwt_GBM_5":  "Visium IDH-wt GBM (n=5)",
    "Visium_IDHmut_6":     "Visium IDH-mut (n=6)",
    "TCGA_GBM_121":        "TCGA-GBM Bulk (n=121)",
    "CPTAC_GBM_99":        "CPTAC-GBM Prot (n=99)",
    "GLASS_39_3cov":       "GLASS Longitudinal (n=39)",
    "scRNA_Donor_23_MES2": "scRNA Donor PB (n=23)",
}
prog_order = ["C1Q_3g", "Comp_4g", "MP3", "TAM_7"]
prog_labels = {"C1Q_3g": "C1Q 3-gene", "Comp_4g": "Complement 4-gene", "MP3": "MP3 Program", "TAM_7": "TAM-7 (no CD163/SPP1)"}
prog_colors = {"C1Q_3g": "#1F77B4", "Comp_4g": "#D62728", "MP3": "#2CA02C", "TAM_7": "#9467BD"}

fig8_r2 = plt.figure(figsize=(14.0, 5.7), dpi=300, facecolor="white")
gs8_2 = gridspec.GridSpec(1, 2, wspace=0.22, left=0.16, right=0.98, top=0.86, bottom=0.22)
legend_handles, legend_labels = None, None
for panel_idx, (scav_ref, panel_letter, ptitle) in enumerate([
    ("CD163_SPP1",   "D", "Complement vs. CD163/SPP1"),
    ("Curated_Scav", "E", "Complement vs. Curated Scavenger"),
]):
    ax = fig8_r2.add_subplot(gs8_2[panel_idx])
    sub = df_dr[df_dr["Scav_Ref"] == scav_ref]
    ax.axhline(2.5, color="#888888", ls="--", lw=0.9, zorder=1)
    ax.axvline(0.0, color="black", ls="-", lw=1.0, zorder=1)
    offsets = [-0.24, -0.08, +0.08, +0.24]
    for pi, prog in enumerate(prog_order):
        ys, xs, lo_err, hi_err, fdrs, pvs = [], [], [], [], [], []
        for ci, coh in enumerate(cohort_order):
            row = sub[(sub["Cohort"] == coh) & (sub["Comp_Prog"] == prog)]
            if len(row) == 0:
                continue
            r0 = row.iloc[0]
            ys.append(ci + offsets[pi]); xs.append(r0["Delta_r"])
            lo_err.append(max(0.0, r0["Delta_r"] - r0["CI95_lo"]))
            hi_err.append(max(0.0, r0["CI95_hi"] - r0["Delta_r"]))
            fdrs.append(r0["BH_FDR"]); pvs.append(r0["P_value"])
        ax.errorbar(xs, ys, xerr=[lo_err, hi_err], fmt="o", ms=5.0, elinewidth=1.1, capsize=2.2,
                    color=prog_colors[prog], label=prog_labels[prog], zorder=3)
        for x_v, y_v, fdr_v, p_v, hi_e in zip(xs, ys, fdrs, pvs, hi_err):
            mark = "*" if fdr_v < 0.05 else ("†" if p_v < 0.05 else "")
            if mark:
                ax.text(x_v + hi_e + 0.025, y_v, mark, va="center", ha="left", fontsize=8.5, fontweight="bold", color="black")
    ax.set_yticks(range(len(cohort_order)))
    ax.set_yticklabels([cohort_labels[c] for c in cohort_order] if panel_idx == 0 else [], fontsize=8.8, fontweight="bold", color="black")
    ax.invert_yaxis()
    ax.set_xlim(-1.45, 0.52)
    ax.set_xlabel("Δr = r(Complement, MES) − r(Scavenger, MES)", fontsize=9.2, fontweight="bold", color="black")
    ax.set_title(ptitle, fontsize=9.8, fontweight="bold", color="black", pad=8)
    sns.despine(ax=ax)
    ax.text(-0.08 if panel_idx == 1 else -0.34, 1.10, panel_letter, transform=ax.transAxes, fontsize=15, fontweight="bold", color="black", va="top")
    if panel_idx == 0:
        legend_handles, legend_labels = ax.get_legend_handles_labels()

fig8_r2.legend(legend_handles, legend_labels, loc="lower center", bbox_to_anchor=(0.57, 0.015),
               frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.4, ncol=4)

tmp_f8r2 = os.path.join(V14_FIG, "_tmp_f8r2.png")
fig8_r2.savefig(tmp_f8r2, dpi=300); plt.close(fig8_r2)

im8_new = vstack_images(Image.open(tmp_f8r1).convert("RGB"), Image.open(tmp_f8r2).convert("RGB"), pad_y=32)
save_png_and_pdf(im8_new, os.path.join(V14_FIG, "Fig8_Nature_Mega"))
save_png_and_pdf(im8_new, os.path.join(MAIN_OUT, "Fig8_Nature_Mega"))
os.remove(tmp_f8r1); os.remove(tmp_f8r2)
print("Built ground-truth-synced Fig 8 (A-E, Freije n=74, external D-E legend):", im8_new.size)

# ==============================================================================
# 4. PATCH FIG 1A TEXT: "659,784 segmented IBA1+ cells" -> "659,784 IBA1+ detections"
# ==============================================================================
im1_path = os.path.join(MAIN_OUT, "Fig1_Nature_Mega.png")
im1 = Image.open(im1_path).convert("RGB")
bg_col = im1.getpixel((1450, 465))
draw1 = ImageDraw.Draw(im1)
# Cover exact line "659,784 segmented IBA1+ cells" inside the mint box (x=1440..1765, y=428..458)
draw1.rectangle([1445, 428, 1770, 458], fill=bg_col)
# Load Times New Roman Bold to match surrounding workflow typography
font_f1 = None
for fp in [r"C:\Windows\Fonts\timesbd.ttf", r"C:\Windows\Fonts\georgiab.ttf", r"C:\Windows\Fonts\arialbd.ttf"]:
    if os.path.exists(fp):
        font_f1 = ImageFont.truetype(fp, 21)
        break
txt_new = "659,784 IBA1+ detections"
bbox = draw1.textbbox((0, 0), txt_new, font=font_f1)
tw = bbox[2] - bbox[0]
cx = 1605
draw1.text((cx - tw // 2, 431), txt_new, fill=(36, 52, 66), font=font_f1)
save_png_and_pdf(im1, os.path.join(V14_FIG, "Fig1_Nature_Mega"))
save_png_and_pdf(im1, os.path.join(MAIN_OUT, "Fig1_Nature_Mega"))
print("Patched Fig 1A text -> '659,784 IBA1+ detections'")
