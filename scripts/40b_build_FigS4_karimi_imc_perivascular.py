#!/usr/bin/env python3
"""
40b_build_FigS4_karimi_imc_perivascular.py
Build Supplementary Figure S4: Independent Single-Cell Spatial Proteomics Validation of
Perivascular CD163+ BMDM vs. P2RY12+ Microglia Organization Around CD31+ Endothelium
(Karimi et al., Nature 2023 IMC; 106 primary IDHwt GBM patients, 192 cores, 616,561 cells;
strictly non-overlapping cores Glioma_042C1 & Glioma_041C2; zero HLA-DR channel used).
"""

import os
import io
import zipfile
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from PIL import Image, ImageSequence
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
OUT_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
ZIP_P    = r"C:\Users\Adrien\Downloads\BrainData.zip"
CELLS_P  = r"C:\Users\Adrien\Documents\Codex\2026-12-26\new-chat\vessel\cells.csv.gz"

# Verified 0-indexed TIFF channels from 40a check
CH_DNA    = 12
CH_CD31   = 6
CH_CD163  = 3
CH_P2RY12 = 18

def screen_blend(layers):
    """Screen-blend list of (mask_01, rgb_tuple, weight) into crisp RGB [0,1] image."""
    h, w = layers[0][0].shape
    out = np.zeros((h, w, 3), dtype=np.float32)
    for mask, rgb, wt in layers:
        m = (mask.astype(np.float32) / 255.0) * wt
        for c in range(3):
            layer_c = np.clip(m * rgb[c], 0.0, 1.0)
            out[:, :, c] = 1.0 - (1.0 - out[:, :, c]) * (1.0 - layer_c)
    return np.clip(out, 0.0, 1.0)

def render_core_rgb(zf, core_name):
    raw = zf.read(f"Brain_Data2/BRAIN_IMC_MaskTif/{core_name}.tif")
    im = Image.open(io.BytesIO(raw))
    pages = [np.array(p) for p in ImageSequence.Iterator(im)]
    rgb = screen_blend([
        (pages[CH_DNA],    (0.22, 0.36, 0.78), 0.75),  # Deep blue DNA
        (pages[CH_CD31],   (0.05, 0.92, 0.95), 1.00),  # Bright cyan CD31
        (pages[CH_CD163],  (0.95, 0.25, 0.55), 0.95),  # Vivid magenta-coral CD163
        (pages[CH_P2RY12], (0.20, 0.88, 0.42), 0.95),  # Emerald green P2RY12
    ])
    return rgb, pages[CH_CD31], pages[CH_CD163]

def pick_best_crop(cd31, cd163, box=260):
    """Find a 260x260 um ROI rich in BOTH CD31+ vessels and CD163+ BMDMs."""
    h, w = cd31.shape
    best_sc, best_xy = -1, (w // 2 - box // 2, h // 2 - box // 2)
    step = 40
    for y in range(60, h - box - 60, step):
        for x in range(60, w - box - 60, step):
            v_sum = (cd31[y:y+box, x:x+box] > 0).mean()
            m_sum = (cd163[y:y+box, x:x+box] > 0).mean()
            sc = np.sqrt(v_sum * m_sum)
            if sc > best_sc:
                best_sc = sc; best_xy = (x, y)
    return best_xy

with zipfile.ZipFile(ZIP_P) as zf:
    rgb1, v1, m1 = render_core_rgb(zf, "Glioma_042C1")
    rgb2, v2, m2 = render_core_rgb(zf, "Glioma_041C2")

x1, y1 = pick_best_crop(v1, m1, box=260)
x2, y2 = pick_best_crop(v2, m2, box=260)

df_pd = pd.read_csv(os.path.join(AUD_DIR, "V12_Karimi_IMC_Patient_EndoDistances.csv"))
df_bs = pd.read_csv(os.path.join(AUD_DIR, "V12_Karimi_IMC_Distance_Bins.csv"))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.4,
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig = plt.figure(figsize=(13.6, 8.6), dpi=300)
gs_main = gridspec.GridSpec(2, 1, height_ratios=[1.12, 1.0], hspace=0.34, left=0.055, right=0.955, top=0.94, bottom=0.09)

# --- TOP ROW: Panel A (2 Non-Overlapping IMC Cores + Zoomed Insets) ---
gs_top = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=gs_main[0], wspace=0.06, width_ratios=[1, 1, 1, 1])

for idx_c, (rgb, rx, ry, cname) in enumerate([(rgb1, x1, y1, "Glioma_042C1"), (rgb2, x2, y2, "Glioma_041C2")]):
    ax_full = fig.add_subplot(gs_top[0, idx_c * 2])
    ax_full.imshow(rgb)
    rect = patches.Rectangle((rx, ry), 260, 260, lw=1.3, edgecolor="white", facecolor="none")
    ax_full.add_patch(rect)
    # 200 um scale bar
    ax_full.plot([45, 245], [rgb.shape[0] - 45, rgb.shape[0] - 45], color="white", lw=2.5)
    ax_full.text(145, rgb.shape[0] - 62, "200 μm", color="white", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax_full.set_title(f"{cname} (Full Core)", fontsize=8.5, fontweight="bold", pad=4)
    ax_full.axis("off")
    if idx_c == 0:
        ax_full.text(-0.14, 1.12, "A", transform=ax_full.transAxes, fontsize=13.5, fontweight="bold", va="top")

    ax_zoom = fig.add_subplot(gs_top[0, idx_c * 2 + 1])
    ax_zoom.imshow(rgb[ry:ry+260, rx:rx+260])
    # 50 um scale bar
    ax_zoom.plot([18, 68], [244, 244], color="white", lw=2.5)
    ax_zoom.text(43, 236, "50 μm", color="white", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax_zoom.set_title(f"{cname} (260×260 μm Zoom)", fontsize=8.5, fontweight="bold", pad=4)
    ax_zoom.axis("off")

# Channel legend bar centered under Panel A
leg_ax = fig.add_axes([0.16, 0.495, 0.68, 0.032])
leg_ax.set_facecolor("#111827")
leg_ax.set_xlim(0, 4); leg_ax.set_ylim(0, 1)
for k, (lbl, col) in enumerate([("DNA (Nuclei)", "#6B8CFF"), ("CD31 (Endothelium)", "#18F2F5"),
                                ("CD163 (Mo-Derived BMDM)", "#F5478E"), ("P2RY12 (Resident Microglia)", "#3CE070")]):
    leg_ax.text(k + 0.5, 0.5, lbl, color=col, ha="center", va="center", fontsize=8.2, fontweight="bold")
leg_ax.set_xticks([]); leg_ax.set_yticks([])
for sp in leg_ax.spines.values(): sp.set_visible(False)

# --- BOTTOM ROW: Panel B (Patient-Level Distance to CD31+) + Panel C (Distance Bin Gradients) ---
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_main[1], wspace=0.34, width_ratios=[1.0, 1.18])

# Panel B: Patient-level median distance to nearest CD31+ endothelium (n=104-106 GBM patients)
axB = fig.add_subplot(gs_bot[0, 0])
cols_b = ["med_CD163_BMDM", "med_P2RY12_MG", "med_Tumor"]
lbls_b = ["CD163+ BMDM\n(Mo-Derived)", "P2RY12+ Microglia\n(Brain-Resident)", "Tumor Cells\n(Cancer)"]
pal_b  = ["#C85A53", "#2A9D8F", "#6B7280"]

data_b = [df_pd[c].dropna().values for c in cols_b]
bp = axB.boxplot(data_b, positions=[0, 1, 2], widths=0.45, patch_artist=True, showfliers=False,
                 medianprops=dict(color="white", lw=1.8), whiskerprops=dict(color="#444444", lw=1.0),
                 capprops=dict(color="#444444", lw=1.0))
for patch, col in zip(bp["boxes"], pal_b):
    patch.set_facecolor(col); patch.set_alpha(0.85); patch.set_edgecolor("#222222")

rng = np.random.default_rng(42)
for i, arr in enumerate(data_b):
    jit = rng.normal(0, 0.06, size=len(arr))
    axB.scatter(np.full(len(arr), i) + jit, arr, s=11, color=pal_b[i], alpha=0.38, edgecolors="none", zorder=2)

# Significance brackets
def add_bracket(ax, x1, x2, y, h, txt):
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], lw=1.0, color="#1F2937")
    ax.text((x1+x2)/2, y+h+2.0, txt, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1F2937")

add_bracket(axB, 0, 1, 146, 5, "−5.4 μm (P = 0.0078, n = 104)")
add_bracket(axB, 0, 2, 168, 5, "−13.2 μm (P = 3.27e-09, n = 106)")

axB.set_xticks([0, 1, 2])
axB.set_xticklabels(lbls_b, fontsize=8.2)
axB.set_ylim(10, 192)
axB.set_ylabel("Patient-Level Median Distance to Nearest\nCD31+ Endothelial Cell (μm)")
axB.text(-0.11, 1.09, "B", transform=axB.transAxes, fontsize=13.5, fontweight="bold", va="top")

# Panel C: Dual-Axis Distance Gradient from CD31+ Endothelium (BMDM Share vs. P2RY12 Coverage)
axC = fig.add_subplot(gs_bot[0, 1])
x_c = np.arange(len(df_bs))
bmdm_m  = 100 * df_bs["frac_BMDM_mean"].values
bmdm_lo = 100 * df_bs["frac_BMDM_lo"].values
bmdm_hi = 100 * df_bs["frac_BMDM_hi"].values

p2r_m  = df_bs["P2RY12_cov_mean"].values
p2r_lo = df_bs["P2RY12_cov_lo"].values
p2r_hi = df_bs["P2RY12_cov_hi"].values

l1 = axC.plot(x_c, bmdm_m, "-o", color="#C85A53", lw=2.2, ms=6, label="Monocyte-Derived BMDM Share (%)")
axC.fill_between(x_c, bmdm_lo, bmdm_hi, color="#C85A53", alpha=0.16)
axC.set_ylabel("BMDM Share Among Total Macrophages (%)", color="#C85A53", fontweight="bold")
axC.tick_params(axis="y", labelcolor="#C85A53")
axC.set_ylim(68, 88.5)

axC2 = axC.twinx()
axC2.spines["top"].set_visible(False)
l2 = axC2.plot(x_c, p2r_m, "-s", color="#2A9D8F", lw=2.2, ms=6, label="P2RY12 Protein Coverage (%)")
axC2.fill_between(x_c, p2r_lo, p2r_hi, color="#2A9D8F", alpha=0.16)
axC2.set_ylabel("Mean P2RY12 Protein Coverage (%)", color="#2A9D8F", fontweight="bold")
axC2.tick_params(axis="y", labelcolor="#2A9D8F")
axC2.set_ylim(10.5, 24.5)

axC.set_xticks(x_c)
axC.set_xticklabels(df_bs["dist_bin"].values, fontsize=8.2)
axC.set_xlabel("Physical Distance to Nearest CD31+ Endothelial Cell (μm, n = 106 GBM Patients)")

lines = l1 + l2
labels = [l.get_label() for l in lines]
axC.legend(lines, labels, frameon=False, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=2)
axC.text(-0.15, 1.09, "C", transform=axC.transAxes, fontsize=13.5, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS4_IMC_CD31_Perivascular_CD163_vs_P2RY12.png")
out_pdf = os.path.join(OUT_DIR, "FigS4_IMC_CD31_Perivascular_CD163_vs_P2RY12.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("SAVED FigS4:", out_png)
