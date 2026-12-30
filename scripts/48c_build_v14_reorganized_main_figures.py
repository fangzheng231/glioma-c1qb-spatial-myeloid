#!/usr/bin/env python3
"""
48c_build_v14_reorganized_main_figures.py
Build the complete V14 Reorganized Main Figures (Fig 1 - Fig 8) + Fig S8:
  - V14 Fig 1 = old Fig 1 (Proteomics discovery & CPTAC)
  - V14 Fig 2 = old Fig 2 (scRNA-seq heterogeneity of C1QB+ myeloid states)
  - V14 Fig 3 = old Fig 7 (72-patient 7-color TMA mIF composition remodeling)
  - V14 Fig 4 = old Fig 8A-D + NEW Row 2 (E: Leave-C1QB-out paired +22.9%; F: Spatial Null Z=+6.32; G: 40um TAM Island Coalescence)
  - V14 Fig 5 = old Fig 3 (NMF Complement vs Scavenger myeloid programs)
  - V14 Fig 6 = old Fig 4 (Myeloid programs & mesenchymal tumor states)
  - V14 Fig 7 = old Fig 5A-J + old Fig 8E-G (relabeled K-M: Karimi 106-pt GBM IMC perivascular validation)
  - V14 Fig 8 = old Fig 6A-C + NEW Row 2 (D: Unified Cross-Scale Delta_r vs CD163/SPP1 with 95% CIs & FDR;
                                          E: Unified Cross-Scale Delta_r vs 20-gene Curated Scavenger with 95% CIs & FDR)
  - V14 Fig S8 = old Fig 6D-I (relabeled A-F: Bulk grade escalation & pan-glioma survival stratification)
"""

import os
import shutil
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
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
os.makedirs(V14_FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.labelsize": 9.5,
    "axes.titlesize": 10.0,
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
# 1. DIRECT COPIES FOR UNCHANGED REORDERED MAIN FIGURES (Fig 1, 2, 3, 5, 6)
# ==============================================================================
direct_map = {
    "Fig1_Nature_Mega": "Fig1_Nature_Mega",
    "Fig2_Nature_Mega": "Fig2_Nature_Mega",
    "Fig3_Nature_Mega": "Fig7_Nature_Mega",
    "Fig5_Nature_Mega": "Fig3_Nature_Mega",
    "Fig6_Nature_Mega": "Fig4_Nature_Mega",
}
for dst_stem, src_stem in direct_map.items():
    for ext in [".png", ".pdf"]:
        shutil.copy2(os.path.join(FIG_DIR, src_stem + ext), os.path.join(V14_FIG, dst_stem + ext))
print("Copied direct-mapped V14 Main Figures: Fig1, Fig2, Fig3, Fig5, Fig6")

# ==============================================================================
# 2. V14 FIG 4: TMA SPATIAL NEIGHBORHOODS (Old Fig 8A-D) + NEW E, F, G
# ==============================================================================
im8 = Image.open(os.path.join(FIG_DIR, "Fig8_Nature_Mega.png")).convert("RGB")
# Old Fig8 is 3600 x 3476; top TMA row A-D ends cleanly around y = 1165
fig8_top = im8.crop((0, 0, im8.width, 1165))

# Render Row 2 (E, F, G) at 12.0 x 4.4 in @ 300 DPI = 3600 x 1320 px
df_cn   = pd.read_csv(os.path.join(P0_DIR, "P0_2_LeaveC1QBout_CN1_vs_CN2_Paired.csv"))
df_null = pd.read_csv(os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"))

fig4_r2 = plt.figure(figsize=(12.0, 4.45), dpi=300, facecolor="white")
gs4 = gridspec.GridSpec(1, 3, wspace=0.32, left=0.06, right=0.98, top=0.86, bottom=0.16)
grade_order = ["I", "II", "III", "IV"]
pal = {"I": "#4E79A7", "II": "#59A14F", "III": "#F28E2B", "IV": "#E15759"}

# Panel E: Leave-C1QB-out & Leave-self-out paired C1QB intensity (n = 47) — styled to match B-C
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
ax_e.set_ylabel("Single-Cell C1QB Intensity (a.u.)", fontsize=9.2, fontweight="bold", color="black")
ax_e.text(0.5, 0.97, "+22.9% (37/47) | P = 6.82e-06", transform=ax_e.transAxes, ha="center", va="top",
          fontsize=8.2, fontweight="bold", color="black",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D97706", lw=0.9))
ax_e.text(0.5, 0.87, "DAPI control: P = 0.220", transform=ax_e.transAxes, ha="center", va="top",
          fontsize=7.8, fontweight="bold", color="#991B1B")
sns.despine(ax=ax_e)
ax_e.text(-0.22, 1.08, "E", transform=ax_e.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

# Helper for B-C style violin + narrow boxplot + jittered dots across WHO I-IV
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
    ax.set_ylabel(ylabel, fontsize=9.2, fontweight="bold", color="black")
    ax.text(0.5, 0.97, badge_top, transform=ax.transAxes, ha="center", va="top",
            fontsize=8.2, fontweight="bold", color="black",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D97706", lw=0.9))
    ax.text(0.5, 0.87, sub_txt, transform=ax.transAxes, ha="center", va="top",
            fontsize=7.8, fontweight="bold", color="#991B1B")
    sns.despine(ax=ax)

# Panel F: Abundance-matched Random-Labelling Spatial Null Z-scores (n = 66)
ax_f = fig4_r2.add_subplot(gs4[1])
plot_bc_style(
    ax_f, "Z_MaxIsland", "Spatial Null Z-Score (Z_spatial)",
    "Median Z = +6.32 | P = 2.79e-09",
    "Across grades: KW P = 0.563",
    log_ticks=False, ref_lines=True,
)
ax_f.text(-0.22, 1.08, "F", transform=ax_f.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

# Panel G: 40-um Connected TAM Island Coalescence
ax_g = fig4_r2.add_subplot(gs4[2])
df_null["log10_obs"] = np.log10(df_null["Obs_MaxIsland"].clip(lower=1))
plot_bc_style(
    ax_g, "log10_obs", "Max 40-μm Connected TAM Island (cells)",
    "KW P = 0.0074 | ρ = +0.38 (9.9e-04)",
    "Obs / Null: 2.23×–3.14×",
    log_ticks=True, ref_lines=False,
)
ax_g.text(-0.22, 1.08, "G", transform=ax_g.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

tmp_f4r2 = os.path.join(V14_FIG, "_tmp_fig4_r2.png")
fig4_r2.savefig(tmp_f4r2, dpi=300)
plt.close(fig4_r2)

im4_r2 = Image.open(tmp_f4r2).convert("RGB")
im4_full = vstack_images(fig8_top, im4_r2, pad_y=28)
save_png_and_pdf(im4_full, os.path.join(V14_FIG, "Fig4_Nature_Mega"))
os.remove(tmp_f4r2)
print("Built V14 Fig 4:", im4_full.size)

# ==============================================================================
# 3. V14 FIG 7: VISIUM SPATIAL (Old Fig 5A-J) + EXTERNAL IMC (Old Fig 8E-G -> K-M)
# ==============================================================================
im5 = Image.open(os.path.join(FIG_DIR, "Fig5_Nature_Mega.png")).convert("RGB")
# Crop bottom IMC section of old Fig 8 (y = 1175 to bottom)
fig8_imc = im8.crop((0, 1175, im8.width, im8.height)).copy()
# Relabel E -> K, F -> L, G -> M on fig8_imc (3600 x 2301)
draw = ImageDraw.Draw(fig8_imc)
font_lbl = load_arial_bold(62)
# Exact coordinates of E, F, G inside fig8_imc (offset by y=1175 from im8)
# E is around x=20..90, y=20..110; F is around x=20..90, y=1200..1290; G is around x=1680..1760, y=1200..1290
for (bx0, by0, bx1, by1, new_ch) in [
    (12, 18, 120, 115, "K"),
    (12, 1185, 120, 1295, "L"),
    (1680, 1185, 1835, 1295, "M"),
]:
    draw.rectangle([bx0, by0, bx1, by1], fill=(255, 255, 255))
    draw.text((bx0 + 10, by0 + 6), new_ch, fill=(0, 0, 0), font=font_lbl)

im7_full = vstack_images(im5, fig8_imc, pad_y=40)
save_png_and_pdf(im7_full, os.path.join(V14_FIG, "Fig7_Nature_Mega"))
print("Built V14 Fig 7:", im7_full.size)

# ==============================================================================
# 4. V14 FIG 8: GLASS LONGITUDINAL (Old Fig 6A-C) + UNIFIED CROSS-SCALE DELTA-R (D-E)
# ==============================================================================
im6 = Image.open(os.path.join(FIG_DIR, "Fig6_Nature_Mega.png")).convert("RGB")
# Old Fig 6 is 4200 x 3685; Row 1 (A, B, C) ends cleanly around y = 1230
fig6_top = im6.crop((0, 0, im6.width, 1235))
fig6_bot = im6.crop((0, 1235, im6.width, im6.height)).copy()

# Render Row 2 of V14 Fig 8 (Panels D & E: Unified Cross-Scale Delta_r with 95% CIs & FDR)
df_dr = pd.read_csv(os.path.join(V14_AUD, "V14_Unified_DeltaR_Full_CI_FDR.csv"))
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

fig8_r2 = plt.figure(figsize=(14.0, 5.4), dpi=300, facecolor="white")
gs8 = gridspec.GridSpec(1, 2, wspace=0.22, left=0.16, right=0.98, top=0.84, bottom=0.16)

for panel_idx, (scav_ref, panel_letter, ptitle) in enumerate([
    ("CD163_SPP1",   "D", "Complement vs. CD163/SPP1"),
    ("Curated_Scav", "E", "Complement vs. Curated Scavenger"),
]):
    ax = fig8_r2.add_subplot(gs8[panel_idx])
    sub = df_dr[df_dr["Scav_Ref"] == scav_ref]

    # Clean neutral horizontal divider between Spatial and Bulk/Longitudinal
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
            y_pos = ci + offsets[pi]
            ys.append(y_pos); xs.append(r0["Delta_r"])
            lo_err.append(max(0.0, r0["Delta_r"] - r0["CI95_lo"]))
            hi_err.append(max(0.0, r0["CI95_hi"] - r0["Delta_r"]))
            fdrs.append(r0["BH_FDR"]); pvs.append(r0["P_value"])
        ax.errorbar(xs, ys, xerr=[lo_err, hi_err], fmt="o", ms=5.0, elinewidth=1.1, capsize=2.2,
                    color=prog_colors[prog], label=prog_labels[prog], zorder=3)
        for x_v, y_v, fdr_v, p_v, hi_e in zip(xs, ys, fdrs, pvs, hi_err):
            if fdr_v < 0.05:
                mark = "*"
            elif p_v < 0.05:
                mark = "†"
            else:
                mark = ""
            if mark:
                ax.text(x_v + hi_e + 0.025, y_v, mark, va="center", ha="left",
                        fontsize=8.5, fontweight="bold", color="black")

    ax.set_yticks(range(len(cohort_order)))
    if panel_idx == 0:
        ax.set_yticklabels([cohort_labels[c] for c in cohort_order], fontsize=8.8, fontweight="bold", color="black")
    else:
        ax.set_yticklabels([])
    ax.invert_yaxis()
    ax.set_xlim(-1.45, 0.52)
    ax.set_xlabel("Δr = r(Complement, MES) − r(Scavenger, MES)", fontsize=9.2, fontweight="bold", color="black")
    ax.set_title(ptitle, fontsize=9.8, fontweight="bold", color="black", pad=8)
    sns.despine(ax=ax)
    ax.text(-0.08 if panel_idx == 1 else -0.34, 1.10, panel_letter, transform=ax.transAxes, fontsize=15, fontweight="bold", color="black", va="top")
    if panel_idx == 0:
        ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.8, ncol=1)

tmp_f8r2 = os.path.join(V14_FIG, "_tmp_fig8_r2.png")
fig8_r2.savefig(tmp_f8r2, dpi=300)
plt.close(fig8_r2)

im8_r2 = Image.open(tmp_f8r2).convert("RGB")
im8_full = vstack_images(fig6_top, im8_r2, pad_y=36)
save_png_and_pdf(im8_full, os.path.join(V14_FIG, "Fig8_Nature_Mega"))
os.remove(tmp_f8r2)
print("Built V14 Fig 8:", im8_full.size)

# ==============================================================================
# 5. V14 FIG S8: BULK GRADE ESCALATION & PAN-GLIOMA SURVIVAL (Old Fig 6D-I -> A-F)
# ==============================================================================
draw_s8 = ImageDraw.Draw(fig6_bot)
font_s8 = load_arial_bold(76)
# Old Fig 6D-I inside fig6_bot (4200 x 2450):
# Row 1 (D, E, F) at y~10..105; Row 2 (G, H, I) at y~1215..1310
for (bx0, by0, bx1, by1, new_ch) in [
    (15, 70, 130, 195, "A"),
    (1415, 70, 1535, 195, "B"),
    (2815, 70, 2935, 195, "C"),
    (15, 1245, 130, 1375, "D"),
    (1310, 1245, 1445, 1375, "E"),
    (2590, 1245, 2715, 1340, "F"),
]:
    draw_s8.rectangle([bx0, by0, bx1, by1], fill=(255, 255, 255))
    draw_s8.text((bx0 + 18, by0 + 18), new_ch, fill=(0, 0, 0), font=font_s8)

save_png_and_pdf(fig6_bot, os.path.join(FIG_DIR, "FigS8_Bulk_Grade_and_Survival_Validation"))
print("Built V14 Fig S8:", fig6_bot.size)
