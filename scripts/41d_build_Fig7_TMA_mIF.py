import os
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle
from PIL import Image, ImageDraw, ImageFont

CROP_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_ome_crops"
CSV_PATH = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_72patient_7color_full.csv"
OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\14_nature_mega_figures"
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(CSV_PATH)
npz = np.load(os.path.join(CROP_DIR, "tma_4grades_uniform_crops.npz"))
with open(os.path.join(CROP_DIR, "tma_4grades_crop_meta.json")) as f:
    meta_all = json.load(f)

scale_params = {int(k): tuple(v) for k, v in meta_all["scale_params"].items()}
zoom_boxes = meta_all["zoom_boxes"]
meta = meta_all["meta"]

COLORS = {
    0: np.array([0.22, 0.48, 1.00]),  # DAPI - Blue
    1: np.array([0.00, 0.90, 0.90]),  # IBA1 - Cyan
    4: np.array([1.00, 0.82, 0.05]),  # C1QB - Gold
    5: np.array([1.00, 0.16, 0.50]),  # CD68 - Magenta
    6: np.array([0.22, 0.98, 0.30]),  # CD14 - Green
}

def norm_u(img, ch, gamma=0.90):
    lo, hi = scale_params[ch]
    x = np.clip((img.astype(np.float32) - lo) / (hi - lo), 0.0, 1.0)
    return np.power(x, gamma)

def make_merge(crop0):
    H, W = crop0.shape[1], crop0.shape[2]
    rgb = np.zeros((H, W, 3), dtype=np.float32)
    weights = {0: 0.65, 1: 0.78, 4: 0.80, 5: 0.88, 6: 0.82}
    for ch in (0, 1, 4, 5, 6):
        n = norm_u(crop0[ch], ch, gamma=0.95 if ch != 0 else 0.92)
        rgb += n[..., None] * COLORS[ch][None, None, :] * weights[ch]
    return np.clip(rgb, 0.0, 1.0)

def make_single(crop0, ch):
    n = norm_u(crop0[ch], ch, gamma=0.85)
    return np.clip(n[..., None] * COLORS[ch][None, None, :], 0.0, 1.0)

# Build high-res portrait Nature-style canvas: 12 x 14.2 inches at 300 DPI (3600 x 4260 px)
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.0, 14.2), dpi=300, facecolor="white")

# Outer GridSpec: top block for Panel A (mIF 4x6), bottom block for Panels B-G (2x3)
outer = gridspec.GridSpec(
    2, 1, figure=fig, height_ratios=[1.12, 1.0],
    left=0.062, right=0.985, top=0.968, bottom=0.045, hspace=0.165
)

# --- TOP BLOCK: Panel A (4 WHO grades x 6 columns) ---
gs_top = gridspec.GridSpecFromSubplotSpec(
    4, 6, subplot_spec=outer[0], wspace=0.035, hspace=0.045
)

grades_info = [
    ("WHO I",   "WHO_I",   "WHO I\n(n=16)"),
    ("WHO II",  "WHO_II",  "WHO II\n(n=18)"),
    ("WHO III", "WHO_III", "WHO III\n(n=19)"),
    ("WHO IV",  "WHO_IV",  "WHO IV\n(n=19)"),
]
col_titles = [
    "Merge (50 µm)",
    "Zoom (20 µm)",
    "IBA1",
    "C1QB",
    "CD68",
    "CD14",
]
title_colors = ["#111111", "#111111", "#008B8B", "#B8860B", "#C71559", "#1B8A2E"]

for r, (glabel, gkey, row_lbl) in enumerate(grades_info):
    c = npz[gkey]
    zy, zx = zoom_boxes[glabel]
    merge_full = make_merge(c)
    merge_zoom = merge_full[zy:zy+308, zx:zx+308]
    panels = [
        merge_full,
        merge_zoom,
        make_single(c, 1)[zy:zy+308, zx:zx+308],
        make_single(c, 4)[zy:zy+308, zx:zx+308],
        make_single(c, 5)[zy:zy+308, zx:zx+308],
        make_single(c, 6)[zy:zy+308, zx:zx+308],
    ]
    for col, img in enumerate(panels):
        ax = fig.add_subplot(gs_top[r, col])
        ax.imshow(img, interpolation="bilinear")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#222222"); sp.set_linewidth(0.7)
        if r == 0:
            ax.set_title(col_titles[col], fontsize=10.5, fontweight="bold",
                         color=title_colors[col], pad=5)
        if col == 0:
            ax.set_ylabel(row_lbl, fontsize=9.8, fontweight="bold", color="#111111", labelpad=5)
            ax.add_patch(Rectangle((zx, zy), 308, 308, fill=False, edgecolor="white",
                                   linewidth=1.1, linestyle="--"))
            # 50 um = 154 px
            ax.plot([1024 - 44 - 154, 1024 - 44], [1024 - 44, 1024 - 44], color="white", lw=2.4)
        elif col == 1:
            # 20 um = 62 px
            ax.plot([308 - 18 - 62, 308 - 18], [308 - 18, 308 - 18], color="white", lw=2.2)

# Clean centered colored legend strip right under Panel A
legend_ax = fig.add_axes([0.05, 0.483, 0.935, 0.024], facecolor="white")
legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1)
legend_ax.axis("off")
swatch_items = [
    (0.11, "#387AFF", "DAPI (nuclei)"),
    (0.27, "#00B8B8", "IBA1 (pan-myeloid)"),
    (0.46, "#D4A000", "C1QB (complement)"),
    (0.65, "#D61F69", "CD68 (phagocytic)"),
    (0.83, "#1FA832", "CD14 (monocyte)"),
]
for sx, scol, slbl in swatch_items:
    legend_ax.add_patch(Rectangle((sx - 0.014, 0.26), 0.011, 0.48, facecolor=scol, edgecolor="#222222", lw=0.5))
    legend_ax.text(sx + 0.002, 0.5, slbl, ha="left", va="center", fontsize=8.5, fontweight="bold", color="#222222")

# --- BOTTOM BLOCK: Panels B-G (2 x 3 quantitative plots, n = 72 patients) ---
gs_bot = gridspec.GridSpecFromSubplotSpec(
    2, 3, subplot_spec=outer[1], wspace=0.29, hspace=0.30
)

grade_order = ["I", "II", "III", "IV"]
grade_labels = ["WHO I\n(n=16)", "WHO II\n(n=18)", "WHO III\n(n=19)", "WHO IV\n(n=19)"]
palette = ["#4E79A7", "#59A14F", "#F28E2B", "#E15759"]

panel_specs = [
    ("CD68_positive_percent",    r"$\mathrm{CD68}^+$ among $\mathrm{C1QB}^+\mathrm{IBA1}^+$ (%)",               True,  False),
    ("CD68_C1QB_IBA1_cells_mm2", r"$\mathrm{CD68}^+\mathrm{C1QB}^+\mathrm{IBA1}^+$ Density (/mm$^2$, log$_{10}$+1)", True,  True),
    ("CD14_positive_percent",    r"$\mathrm{CD14}^+$ among $\mathrm{C1QB}^+\mathrm{IBA1}^+$ (%)",               True,  False),
    ("CD14_C1QB_IBA1_cells_mm2", r"$\mathrm{CD14}^+\mathrm{C1QB}^+\mathrm{IBA1}^+$ Density (/mm$^2$, log$_{10}$+1)", True,  True),
    ("TMEM119_positive_percent", r"$\mathrm{TMEM119}^+$ among $\mathrm{C1QB}^+\mathrm{IBA1}^+$ (%)",            False, False),
    ("C1QB_IBA1_in_IBA1_percent",r"$\mathrm{C1QB}^+\mathrm{IBA1}^+$ / $\mathrm{IBA1}^+$ (%)",                   False, False),
]

rng = np.random.default_rng(42)
bot_axes = []

for idx, (col, ylabel, highlight_sig, use_log1p) in enumerate(panel_specs):
    ax = fig.add_subplot(gs_bot[idx // 3, idx % 3])
    bot_axes.append(ax)
    groups = [df.loc[df["WHO_grade"] == g, col].dropna().values for g in grade_order]
    kw_h, kw_p = stats.kruskal(*groups)
    rho, sp_p = stats.spearmanr(df["Grade_num"], df[col])
    _, p_41 = stats.mannwhitneyu(groups[3], groups[0], alternative="two-sided")

    plot_groups = [np.log10(g + 1.0) if use_log1p else g for g in groups]

    # Violin + Box + Jitter
    vp = ax.violinplot(plot_groups, positions=range(4), widths=0.68, showextrema=False)
    for bi, body in enumerate(vp["bodies"]):
        body.set_facecolor(palette[bi])
        body.set_edgecolor("none")
        body.set_alpha(0.24)

    bp = ax.boxplot(
        plot_groups, positions=range(4), widths=0.30, patch_artist=True,
        showfliers=False,
        medianprops=dict(color="#111111", linewidth=1.8),
        whiskerprops=dict(color="#333333", linewidth=1.0),
        capprops=dict(color="#333333", linewidth=1.0),
    )
    for bi, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(palette[bi])
        patch.set_alpha(0.55)
        patch.set_edgecolor("#222222")
        patch.set_linewidth(0.9)

    for gi, vals in enumerate(plot_groups):
        xj = gi + rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(xj, vals, s=16, color=palette[gi], edgecolor="#222222",
                   linewidth=0.45, alpha=0.88, zorder=4)

    ax.set_xticks(range(4))
    ax.set_xticklabels(grade_labels, fontsize=8.4, color="#111111")
    ax.set_ylabel(ylabel, fontsize=8.5, fontweight="bold", color="#111111")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")

    # Clean stat box with generous headroom
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin
    ax.set_ylim(ymin - 0.03 * yr, ymax + 0.30 * yr)

    p_kw_str = f"P = {kw_p:.4f}" if kw_p >= 0.0001 else f"P = {kw_p:.1e}"
    p_sp_str = f"P = {sp_p:.4f}" if sp_p >= 0.001 else f"P = {sp_p:.1e}"
    stat_txt = f"KW {p_kw_str}  |  ρ = {rho:+.2f} ({p_sp_str})"
    box_fc = "#FFF5F0" if (kw_p < 0.05 or sp_p < 0.05) else "#F4F6F8"
    box_ec = "#D95F02" if (kw_p < 0.05 or sp_p < 0.05) else "#AAAAAA"
    ax.text(
        0.5, 0.97, stat_txt, transform=ax.transAxes,
        ha="center", va="top", fontsize=7.6, fontweight="bold", color="#111111",
        bbox=dict(boxstyle="round,pad=0.25", facecolor=box_fc, edgecolor=box_ec, linewidth=0.8)
    )

    # Bracket for WHO IV vs I if significant
    if p_41 < 0.05:
        by = ymax + 0.06 * yr
        ax.plot([0, 0, 3, 3], [by - 0.025*yr, by, by, by - 0.025*yr], color="#222222", lw=0.9)
        ax.text(1.5, by + 0.015 * yr, f"IV vs I: P = {p_41:.4f}", ha="center", va="bottom",
                fontsize=7.4, fontweight="bold", color="#B22222")

out_png = os.path.join(OUT_DIR, "Fig7_Nature_Mega.png")
out_pdf = os.path.join(OUT_DIR, "Fig7_Nature_Mega.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
fig.savefig(out_pdf, dpi=300, facecolor="white")
plt.close(fig)

# Stamp crisp unified 72px bold Arial panel letters A-G (matching Fig1-Fig6!)
im = Image.open(out_png).convert("RGB")
draw = ImageDraw.Draw(im)
W, H = im.size
try:
    font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 72)
except Exception:
    font = ImageFont.load_default()

# Coordinates in 3600 x 4260 canvas
# Panel A top-left: (28, 18)
# Row 1 of bottom block (B, C, D): y ~ 2145
# Row 2 of bottom block (E, F, G): y ~ 3215
letters = [
    ("A", 28,   18),
    ("B", 28,   2220),
    ("C", 1225, 2220),
    ("D", 2420, 2220),
    ("E", 28,   3225),
    ("F", 1225, 3225),
    ("G", 2420, 3225),
]
for ch, lx, ly in letters:
    draw.text((lx, ly), ch, fill=(0, 0, 0), font=font)

im.save(out_png, dpi=(300, 300))
# Also save PDF from stamped PIL image so PDF & PNG match 100% identically
im.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved Fig7_Nature_Mega.png & .pdf ({W}x{H} px)")
