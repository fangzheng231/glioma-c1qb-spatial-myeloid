#!/usr/bin/env python3
"""
48b_build_FigS7_TMA_QC_Centroid_Overlay.py
Build V14 Supplementary Figure S7:
  - Panel A: Visual verification of centroid-based IBA1+ cell detection on real OME-TIFF
             high-magnification fields (WHO IV Pos 59 & WHO I Pos 16: Raw mIF vs. Centroid Overlay)
  - Panel B: Complete TMA Sample Flow & Sub-Cohort Inclusion Criteria (81 -> 75/74 -> 72 -> 66/64/51/47/46)
  - Panel C: Per-grade TMA Quality Control across 72 patients (IBA1+ Cell Count KW P=0.860,
             Effective Tissue Area KW P=0.021, IBA1+ Density KW P=0.284)
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import ndimage, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
import seaborn as sns

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
P0_DIR   = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v13_p0_hardening")
V14_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v14_hardening")
FIG_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.labelsize": 9.5,
    "axes.titlesize": 10.5,
})

GRID_MAP = [
    [81, 80, 79, 78, 77, 76, 75, 74],
    [73, 72, 71, 70, 69, 68, 67, 66],
    [65, 64, 63, 62, 61, 60, 59, 58],
    [57, 56, 55, 54, 53, 52, 51, 50],
    [49, 48, 47, 46, 45, 44, 43, 42],
    [41, 40, 39, 38, 37, 36, 35, 34],
    [33, 32, 31, 30, 29, 28, 27, 26],
    [25, 24, 23, 22, 21, 20, 19, 18],
    [17, 16, 15, 14, 12, 11, 10,  9],
    [ 8,  7,  6,  5,  4,  3,  2,  1],
]
y_edges = np.linspace(1250, 27850, 11).astype(int)
x_edges = np.linspace(900, 14900, 9).astype(int)

# Channel order in OME-TIFF: 0=DAPI, 1=IBA1, 2=FCGR3B, 3=TMEM119, 4=C1QB, 5=CD68, 6=CD14
def extract_crop_and_centroids(arr2, pos_num, crop_px=200):
    """Extract a dense 200x200 px (260x260 um) crop from Level-2 OME-TIFF and detect IBA1+ centroids."""
    r_idx, c_idx = None, None
    for ri, row in enumerate(GRID_MAP):
        if pos_num in row:
            r_idx, c_idx = ri, row.index(pos_num)
            break
    y0, y1 = y_edges[r_idx], y_edges[r_idx + 1]
    x0, x1 = x_edges[c_idx], x_edges[c_idx + 1]
    sub = np.asarray(arr2[:, y0:y1, x0:x1], dtype=np.float32)  # (7, H, W)

    # Detect IBA1+ centroids exactly as in 46b (sigma=1.6, footprint=5 -> 6.5 um min sep)
    dapi = sub[0]
    iba1 = sub[1]
    tissue = ndimage.binary_closing(dapi > np.percentile(dapi, 40), iterations=3)
    sm = ndimage.gaussian_filter(iba1, sigma=1.6)
    loc_max = (sm == ndimage.maximum_filter(sm, size=5))
    thr_iba1 = max(np.percentile(iba1[tissue], 65), 10.0) if tissue.sum() > 100 else 15.0
    pts = np.argwhere(loc_max & (iba1 > thr_iba1) & tissue)

    # Local 5x5 (6.5x6.5 um) mean intensities
    H, W = iba1.shape
    ys, xs = pts[:, 0], pts[:, 1]
    valid = (ys >= 3) & (ys < H - 3) & (xs >= 3) & (xs < W - 3)
    ys, xs = ys[valid], xs[valid]
    ch_vals = np.zeros((len(ys), 7), dtype=np.float32)
    for ch in range(7):
        box = ndimage.uniform_filter(sub[ch], size=5)
        ch_vals[:, ch] = box[ys, xs]

    # Core-level 75th percentile thresholds for display classification
    t_tmem = np.percentile(ch_vals[:, 3], 75)
    t_c1qb = np.percentile(ch_vals[:, 4], 75)
    t_cd68 = np.percentile(ch_vals[:, 5], 75)
    t_cd14 = np.percentile(ch_vals[:, 6], 75)

    is_tam = (ch_vals[:, 6] >= t_cd14) & (ch_vals[:, 5] >= t_cd68) & (ch_vals[:, 4] >= t_c1qb)
    is_mg  = (ch_vals[:, 3] >= t_tmem) & (~is_tam)

    # Pick a high-density 200x200 window containing rich TAM + MG signal
    best_score, best_yc, best_xc = -1, H // 2, W // 2
    for yc in range(crop_px // 2 + 20, H - crop_px // 2 - 20, 80):
        for xc in range(crop_px // 2 + 20, W - crop_px // 2 - 20, 80):
            in_w = (ys >= yc - crop_px // 2) & (ys < yc + crop_px // 2) & (xs >= xc - crop_px // 2) & (xs < xc + crop_px // 2)
            sc = in_w.sum() + 5 * (in_w & is_tam).sum() + 3 * (in_w & is_mg).sum()
            if sc > best_score:
                best_score, best_yc, best_xc = sc, yc, xc

    cy0, cy1 = best_yc - crop_px // 2, best_yc + crop_px // 2
    cx0, cx1 = best_xc - crop_px // 2, best_xc + crop_px // 2
    crop = sub[:, cy0:cy1, cx0:cx1]

    # Build RGB composite: DAPI (blue), C1QB (gold), CD68 (magenta/red), CD14 (green), TMEM119 (violet)
    def norm_ch(im, p_lo=20, p_hi=99.2):
        lo, hi = np.percentile(im, p_lo), np.percentile(im, p_hi)
        if hi <= lo:
            return np.zeros_like(im)
        return np.clip((im - lo) / (hi - lo), 0, 1)

    c_dapi = norm_ch(crop[0], 30, 99.5)
    c_tmem = norm_ch(crop[3], 55, 99.5)
    c_c1qb = norm_ch(crop[4], 55, 99.5)
    c_cd68 = norm_ch(crop[5], 60, 99.5)
    c_cd14 = norm_ch(crop[6], 55, 99.5)

    rgb = np.zeros((crop_px, crop_px, 3), dtype=np.float32)
    rgb[..., 0] = np.clip(0.15 * c_dapi + 0.95 * c_c1qb + 0.95 * c_cd68 + 0.65 * c_tmem, 0, 1)
    rgb[..., 1] = np.clip(0.25 * c_dapi + 0.78 * c_c1qb + 0.90 * c_cd14 + 0.25 * c_tmem, 0, 1)
    rgb[..., 2] = np.clip(0.75 * c_dapi + 0.10 * c_c1qb + 0.45 * c_cd68 + 0.95 * c_tmem, 0, 1)

    in_c = (ys >= cy0) & (ys < cy1) & (xs >= cx0) & (xs < cx1)
    pts_df = pd.DataFrame({
        "y": ys[in_c] - cy0,
        "x": xs[in_c] - cx0,
        "is_tam": is_tam[in_c],
        "is_mg": is_mg[in_c],
    })
    return rgb, pts_df

from PIL import Image
HAVE_OME = os.path.exists(OME_PATH)
PREV_S7  = os.path.join(FIG_DIR, "FigS7_TMA_QC_and_P0_Hardening.png")
CACHE_A  = os.path.join(V14_DIR, "FigS7_PanelA_clean_cache.png")
if HAVE_OME:
    store = tifffile.imread(OME_PATH, aszarr=True)
    z = zarr.open(store, mode="r")
    arr2 = z["2"]
    rgb_iv, pts_iv = extract_crop_and_centroids(arr2, 59, crop_px=200)
    rgb_i,  pts_i  = extract_crop_and_centroids(arr2, 16, crop_px=200)
else:
    if os.path.exists(CACHE_A):
        raw_c = Image.open(CACHE_A).convert("RGB")
        # Keep strictly the 4 tiles + top titles (drop bottom legend strip & left 'A' margin)
        raw_top = raw_c.crop((int(raw_c.width * 0.035), 0, raw_c.width, int(raw_c.height * 0.84)))
        arr_a = np.asarray(raw_top)
        non_white = (arr_a < 245).any(axis=2)
        ys_nw = np.where(non_white.any(axis=1))[0]
        xs_nw = np.where(non_white.any(axis=0))[0]
        row_a_crop = raw_top.crop((int(xs_nw[0]), int(ys_nw[0]), int(xs_nw[-1]) + 1, int(ys_nw[-1]) + 1))
    else:
        prev_im = Image.open(PREV_S7).convert("RGB")
        raw_a = prev_im.crop((0, 0, prev_im.width, int(prev_im.height * 0.255)))
        arr_a = np.asarray(raw_a)
        non_white = (arr_a < 250).any(axis=2)
        ys_nw = np.where(non_white.any(axis=1))[0]
        xs_nw = np.where(non_white.any(axis=0))[0]
        row_a_crop = raw_a.crop((int(xs_nw[0]), int(ys_nw[0]), int(xs_nw[-1]) + 1, int(ys_nw[-1]) + 1))
        row_a_crop.save(CACHE_A)

# Load QC & Flow data
df_qc = pd.read_csv(os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"))
df_pat = df_qc.groupby(["Sample_ID", "WHO_grade"], as_index=False).agg(
    n_cells=("n_IBA1_cells", "sum"),
    area=("tissue_area_mm2", "sum"),
)
df_pat["density"] = df_pat["n_cells"] / df_pat["area"]
df_flow = pd.read_csv(os.path.join(V14_DIR, "V14_TMA_Cohort_Flow_and_Inclusion.csv"))

# ==============================================================================
# BUILD FIGURE S7 (3-row Nature Supplementary Layout, Panel A flush with Panel B width)
# ==============================================================================
fig_w = 14.5
ax_w_in = fig_w * (0.97 - 0.06)  # 13.195 in
if HAVE_OME:
    h_a_in = 3.9
else:
    h_a_in = ax_w_in * (row_a_crop.height / row_a_crop.width)
h_b_in = 3.55
h_c_in = 4.25
fig_h = h_a_in + h_b_in + h_c_in + 1.65

fig = plt.figure(figsize=(fig_w, fig_h), dpi=300, facecolor="white")
gs = gridspec.GridSpec(3, 1, height_ratios=[h_a_in, h_b_in, h_c_in], hspace=0.22, left=0.06, right=0.97, top=0.97, bottom=0.05)

# --- ROW 1 (Panel A): 4 subpanels: WHO IV Raw | WHO IV Overlay | WHO I Raw | WHO I Overlay ---
if HAVE_OME:
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0], wspace=0.08)
    panel_specs = [
        (rgb_iv, None,   "WHO IV (Pos 59) Raw mIF"),
        (rgb_iv, pts_iv, f"WHO IV (Pos 59) Overlay (n={len(pts_iv)})"),
        (rgb_i,  None,   "WHO I (Pos 16) Raw mIF"),
        (rgb_i,  pts_i,  f"WHO I (Pos 16) Overlay (n={len(pts_i)})"),
    ]
    for idx, (img, pts, title) in enumerate(panel_specs):
        ax = fig.add_subplot(gs_a[idx])
        ax.imshow(img, interpolation="nearest")
        if pts is not None:
            oth = pts[(~pts["is_tam"]) & (~pts["is_mg"])]
            mg  = pts[pts["is_mg"]]
            tam = pts[pts["is_tam"]]
            ax.scatter(oth["x"], oth["y"], s=6, facecolors="none", edgecolors="#7FDBFF", linewidths=0.55, alpha=0.65)
            ax.scatter(mg["x"],  mg["y"],  s=14, facecolors="none", edgecolors="#D28EFF", linewidths=0.95, alpha=0.95)
            ax.scatter(tam["x"], tam["y"], s=16, facecolors="none", edgecolors="#FF3B30", linewidths=1.05, alpha=0.95)
        ax.plot([148, 148 + 38.5], [186, 186], color="white", lw=2.6)
        ax.text(148 + 19.2, 179, "50 μm", color="white", fontsize=7.5, fontweight="bold", ha="center", va="bottom")
        ax.set_title(title, fontsize=9.0, fontweight="bold", color="black", pad=5)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("black"); sp.set_linewidth(0.8)
        if idx == 0:
            ax.text(-0.14, 1.12, "A", transform=ax.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

    fig.text(
        0.515, 0.648,
        "Channels: DAPI (blue), C1QB (gold), CD68 (magenta), CD14 (green), TMEM119 (violet)   |   "
        "Overlays: Red = CD14+CD68+C1QB+ TAM, Purple = TMEM119+ MG, Cyan = Other IBA1+",
        ha="center", va="center", fontsize=8.2, color="black",
    )
else:
    ax_a = fig.add_subplot(gs[0])
    ax_a.imshow(row_a_crop, aspect="auto")
    ax_a.axis("off")
    ax_a.text(-0.035, 1.07, "A", transform=ax_a.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

# --- ROW 2 (Panel B): Standard 3-Line Academic Table (pure white background, zero fill) ---
ax_b = fig.add_subplot(gs[1])
ax_b.set_xlim(0, 1)
ax_b.set_ylim(0, 1)
ax_b.axis("off")
ax_b.text(-0.035, 1.07, "B", transform=ax_b.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

col_x = [0.00, 0.28, 0.35, 0.43, 0.50]
col_ha = ["left", "center", "center", "center", "left"]
headers = ["Analysis Tier", "Cores", "Patients", "Excluded", "Exact Inclusion / Exclusion Criterion"]

n_rows = len(df_flow)
y_top = 0.94
y_hdr = 0.86
y_bot = 0.04
row_ys = np.linspace(0.76, 0.09, n_rows)

# Top thick rule, mid thin rule under header, bottom thick rule
ax_b.plot([0.0, 1.0], [y_top, y_top], color="black", lw=1.4, clip_on=False)
ax_b.plot([0.0, 1.0], [y_hdr - 0.04, y_hdr - 0.04], color="black", lw=0.75, clip_on=False)
ax_b.plot([0.0, 1.0], [y_bot, y_bot], color="black", lw=1.4, clip_on=False)

for cx, ha, htxt in zip(col_x, col_ha, headers):
    ax_b.text(cx + (0.03 if ha == "center" else 0.005), y_hdr + 0.01, htxt,
              fontsize=8.6, fontweight="bold", color="black", ha=ha, va="center")

for ry, (_, r) in zip(row_ys, df_flow.iterrows()):
    vals = [
        str(r["Analysis_Step"]),
        str(r["n_Cores"]),
        str(r["n_Patients"]),
        str(r["n_Excluded_from_Prior_or_72"]),
        str(r["Exact_Inclusion_Exclusion_Criterion"]),
    ]
    for ci, (cx, ha, vtxt) in enumerate(zip(col_x, col_ha, vals)):
        ax_b.text(cx + (0.03 if ha == "center" else 0.005), ry, vtxt,
                  fontsize=8.0, fontweight=("bold" if ci == 2 else "normal"),
                  color="black", ha=ha, va="center")

# --- ROW 3 (Panel C): Per-Grade TMA Quality Control (Counts, Area, Density) ---
gs_c = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[2], wspace=0.28)
grade_order = ["I", "II", "III", "IV"]
pal = {"I": "#4E79A7", "II": "#59A14F", "III": "#F28E2B", "IV": "#E15759"}

qc_panels = [
    ("n_cells", "Detected IBA1+ Cells / Patient", "Kruskal–Wallis P = 0.860"),
    ("area",    "Effective Tissue Area (mm²)",    "Kruskal–Wallis P = 0.021"),
    ("density", "IBA1+ Density (cells / mm²)",    "Kruskal–Wallis P = 0.284"),
]

for idx, (col, ylabel, ptxt) in enumerate(qc_panels):
    ax = fig.add_subplot(gs_c[idx])
    sns.violinplot(data=df_pat, x="WHO_grade", y=col, order=grade_order, palette=pal,
                   inner=None, cut=0, width=0.68, linewidth=0, saturation=0.85, ax=ax)
    for art in ax.collections:
        art.set_alpha(0.24)
    sns.boxplot(data=df_pat, x="WHO_grade", y=col, order=grade_order, palette=pal,
                width=0.24, fliersize=0, linewidth=0.95,
                boxprops=dict(alpha=0.72, edgecolor="black"),
                medianprops=dict(color="black", lw=1.6),
                whiskerprops=dict(color="black", lw=0.9),
                capprops=dict(color="black", lw=0.9), ax=ax)
    sns.stripplot(data=df_pat, x="WHO_grade", y=col, order=grade_order, palette=pal,
                  size=4.0, alpha=0.85, jitter=0.14, edgecolor="black", linewidth=0.35, ax=ax)
    ylo, yhi = ax.get_ylim()
    ax.set_ylim(ylo, yhi + 0.16 * (yhi - ylo))
    ax.yaxis.grid(True, linestyle="--", alpha=0.25, color="#888888")
    ax.set_axisbelow(True)
    ax.set_xticklabels(["I\n(16)", "II\n(18)", "III\n(19)", "IV\n(19)"], fontsize=8.8, fontweight="bold", color="black")
    ax.set_xlabel("WHO Grade (n = 72)", fontsize=9.0, fontweight="bold", color="black")
    ax.set_ylabel(ylabel, fontsize=9.2, fontweight="bold", color="black")
    ax.text(0.5, 0.97, ptxt, transform=ax.transAxes, ha="center", va="top", fontsize=8.4, fontweight="bold", color="black",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D97706", lw=0.9))
    sns.despine(ax=ax)
    if idx == 0:
        ax.text(-0.20, 1.10, "C", transform=ax.transAxes, fontsize=15, fontweight="bold", color="black", va="top")

out_png = os.path.join(FIG_DIR, "FigS7_TMA_QC_and_P0_Hardening.png")
out_pdf = os.path.join(FIG_DIR, "FigS7_TMA_QC_and_P0_Hardening.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("Saved V14 FigS7:", out_png)
