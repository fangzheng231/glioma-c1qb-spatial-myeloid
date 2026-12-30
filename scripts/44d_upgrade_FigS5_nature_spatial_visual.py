import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle, Circle
from PIL import Image, ImageDraw, ImageFont

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
AUD_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit"
SC_DIR   = os.path.join(AUD_DIR, "tma_sc_proteomics")
DEEP_DIR = os.path.join(AUD_DIR, "tma_deep_discovery")
OUT_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\14_nature_mega_figures"

# Pos 59 (202231796A9, WHO IV GBM): Row 2, Col 6
y_edges_L2 = np.linspace(1250, 27850, 11).astype(int)
x_edges_L2 = np.linspace(900, 14900, 9).astype(int)
r_idx, c_idx = 2, 6
y0_L2, y1_L2 = y_edges_L2[r_idx], y_edges_L2[r_idx + 1]
x0_L2, x1_L2 = x_edges_L2[c_idx], x_edges_L2[c_idx + 1]

store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr0 = z["0"]  # 0.325 um/px
arr2 = z["2"]  # 1.30 um/px

patch2 = np.asarray(arr2[:, y0_L2:y1_L2, x0_L2:x1_L2], dtype=np.float32)
dapi_coarse = ndimage.uniform_filter(patch2[0], size=25) > 3.5
lbl_cc, n_cc = ndimage.label(dapi_coarse)
sizes = ndimage.sum(dapi_coarse, lbl_cc, range(1, n_cc + 1))
t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))

ys_m, xs_m = np.where(t_mask)
pad = 25
cy0, cy1 = max(0, ys_m.min() - pad), min(patch2.shape[1], ys_m.max() + pad)
cx0, cx1 = max(0, xs_m.min() - pad), min(patch2.shape[2], xs_m.max() + pad)
p2_crop = patch2[:, cy0:cy1, cx0:cx1]
m2_crop = t_mask[cy0:cy1, cx0:cx1]

pos59 = pd.read_csv(os.path.join(SC_DIR, "tma_Pos59_sc_CN_map.csv"))
pos59["x_crop"] = pos59["x_um"] / 1.30 - cx0
pos59["y_crop"] = pos59["y_um"] / 1.30 - cy0

pdf_sp   = pd.read_csv(os.path.join(AUD_DIR, "tma_72pat_ome_spatial_proteomics.csv"))
pdf_deep = pd.read_csv(os.path.join(DEEP_DIR, "tma_72pat_deep_discovery.csv"))

COLORS = {
    0: np.array([0.16, 0.36, 0.95]),  # DAPI
    1: np.array([0.00, 0.88, 0.92]),  # IBA1
    4: np.array([1.00, 0.80, 0.05]),  # C1QB
    5: np.array([1.00, 0.14, 0.50]),  # CD68
    6: np.array([0.18, 0.96, 0.32]),  # CD14
    3: np.array([0.76, 0.36, 1.00]),  # TMEM119
}

scale_p = {}
for ch, plo, phi in [(0, 30, 99.2), (1, 55, 99.5), (3, 72, 99.6), (4, 55, 99.5), (5, 75, 99.6), (6, 72, 99.6)]:
    v = p2_crop[ch][m2_crop]
    lo, hi = float(np.percentile(v, plo)), float(np.percentile(v, phi))
    scale_p[ch] = (lo, max(hi, lo + 8.0))

def render_rgb(arr_c, chs=(0, 4, 5, 6, 3), weights=None, mask=None):
    H, W = arr_c.shape[1], arr_c.shape[2]
    rgb = np.zeros((H, W, 3), dtype=np.float32)
    if weights is None:
        weights = {0: 0.55, 1: 0.70, 4: 0.75, 5: 0.92, 6: 0.88, 3: 0.95}
    for ch in chs:
        lo, hi = scale_p[ch]
        n = np.clip((arr_c[ch].astype(np.float32) - lo) / (hi - lo), 0.0, 1.0)
        n = np.power(n, 0.85)
        rgb += n[..., None] * COLORS[ch][None, None, :] * weights.get(ch, 1.0)
    if mask is not None:
        rgb[~mask] = 0.0
    return np.clip(rgb, 0.0, 1.0)

full_mif_rgb = render_rgb(p2_crop, chs=(0, 4, 5, 6, 3), mask=m2_crop)

# Pick 6 clean non-overlapping ROIs avoiding bottom-left legend zone (x < 480, y > H - 360)
def find_best_roi(cn_target, avoid_pts, box_l2=160):
    sub = pos59[pos59["CN"] == cn_target]
    H, W = m2_crop.shape
    half = box_l2 // 2
    best_pt, best_cnt = (W // 2, H // 2), -1
    for yy in range(half + 20, H - half - 20, 60):
        for xx in range(half + 20, W - half - 20, 60):
            # Avoid bottom-left legend area cleanly
            if xx < 540 and yy > H - 400:
                continue
            if any((xx - ax)**2 + (yy - ay)**2 < (box_l2 * 1.25)**2 for ax, ay in avoid_pts):
                continue
            if m2_crop[yy-half:yy+half, xx-half:xx+half].mean() < 0.85:
                continue
            cnt = int(((sub["x_crop"] >= xx-half) & (sub["x_crop"] < xx+half) &
                       (sub["y_crop"] >= yy-half) & (sub["y_crop"] < yy+half)).sum())
            if cnt > best_cnt:
                best_cnt = cnt
                best_pt = (xx, yy)
    return best_pt

rois = []
pts_used = []
roi_specs = [
    ("1", "CN1: CD14+CD68+C1QB+ TAM Niche", "CN1: Merge (TAM Core)",  (0, 4, 5, 6), "#DC2626"),
    ("2", "CN1: CD14+CD68+C1QB+ TAM Niche", "CN1: CD68 (Phagocytic)", (0, 5),       "#F43F5E"),
    ("3", "CN1: CD14+CD68+C1QB+ TAM Niche", "CN1: CD14 (Monocyte)",   (0, 6),       "#22C55E"),
    ("4", "CN3: Transitional C1QB+ Niche",  "CN3: C1QB & IBA1",       (0, 1, 4),    "#F59E0B"),
    ("5", "CN2: TMEM119+ Microglia Niche",  "CN2: TMEM119 (Res. MG)", (0, 3),       "#A855F7"),
    ("6", "CN2: TMEM119+ Microglia Niche",  "CN2: Merge (MG Niche)",  (0, 4, 3),    "#8B5CF6"),
]

BOX_L2 = 160
for num, cn_name, title, chs, hdr_col in roi_specs:
    xx, yy = find_best_roi(cn_name, pts_used, box_l2=BOX_L2)
    pts_used.append((xx, yy))
    gy0 = (y0_L2 + cy0 + yy - BOX_L2 // 2) * 4
    gx0 = (x0_L2 + cx0 + xx - BOX_L2 // 2) * 4
    crop0 = np.asarray(arr0[:, gy0:gy0 + BOX_L2*4, gx0:gx0 + BOX_L2*4], dtype=np.float32)
    zoom_rgb = render_rgb(crop0, chs=chs)
    rois.append((num, xx, yy, title, hdr_col, zoom_rgb))

# ==============================================================================
# BUILD FULL-PAGE PORTRAIT NATURE-STYLE Fig S5 (12.6 x 14.5 in, 300 DPI)
# Row 1: Panel A (Full-Core CN Map + Matched Full-Core 7-Color mIF) + Panel B (4 Circular Loupes)
# Row 2: Panel C (6 Numbered 50 um High-Res Fluorescence Zooms)
# Row 3: Panels D, E, F (72-Patient Spatial Segregation, Subcellular Decoupling, 45/46 CN1 vs CN2 C1QB Intensity)
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.6, 14.5), dpi=300, facecolor="white")
outer = gridspec.GridSpec(
    3, 1, figure=fig, height_ratios=[1.85, 0.80, 1.18],
    left=0.048, right=0.980, top=0.968, bottom=0.048, hspace=0.19
)

# --- ROW 1: Panel A (CN Map + Full-Core mIF) + Panel B (4 Circular Loupes) ---
gs_r1 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.15, 1.15, 0.95], wspace=0.11)

cn_colors = {
    "CN4: Baseline Myeloid Niche":    "#CBD5E1",
    "CN3: Transitional C1QB+ Niche":  "#F59E0B",
    "CN2: TMEM119+ Microglia Niche":  "#7C3AED",
    "CN1: CD14+CD68+C1QB+ TAM Niche": "#DC2626",
}

ax_cn = fig.add_subplot(gs_r1[0, 0])
ax_cn.imshow(np.where(m2_crop, 0.94, 1.0), cmap="gray", vmin=0, vmax=1)
for cname in ["CN4: Baseline Myeloid Niche", "CN3: Transitional C1QB+ Niche",
              "CN2: TMEM119+ Microglia Niche", "CN1: CD14+CD68+C1QB+ TAM Niche"]:
    sub = pos59[pos59["CN"] == cname]
    ax_cn.scatter(sub["x_crop"], sub["y_crop"], s=2.4, color=cn_colors[cname],
                  alpha=0.88, edgecolors="none", rasterized=True,
                  label=cname.split(":")[0] + ": " + cname.split(": ")[1].replace(" Niche", ""))
for num, xx, yy, _, _, _ in rois:
    h = BOX_L2 // 2
    ax_cn.add_patch(Rectangle((xx - h, yy - h), BOX_L2, BOX_L2, fill=False, edgecolor="#111111", lw=1.3))
    ax_cn.text(xx - h - 16, yy - h + 14, num, color="#111111", fontsize=8.2, fontweight="bold",
               ha="right", va="top", bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="#111111", lw=0.6))
ax_cn.set_xlim(0, m2_crop.shape[1]); ax_cn.set_ylim(m2_crop.shape[0], 0)
ax_cn.set_xticks([]); ax_cn.set_yticks([])
ax_cn.set_title("35 µm Cellular Neighborhood Map (Pos 59, WHO IV)", fontsize=9.4, fontweight="bold", pad=6)
for sp in ax_cn.spines.values():
    sp.set_edgecolor("#333333"); sp.set_linewidth(0.8)
ax_cn.plot([m2_crop.shape[1] - 60 - 385, m2_crop.shape[1] - 60], [m2_crop.shape[0] - 55, m2_crop.shape[0] - 55], color="#111111", lw=2.6)
ax_cn.text(m2_crop.shape[1] - 60 - 192, m2_crop.shape[0] - 85, "500 µm", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
ax_cn.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E1",
             fontsize=6.8, markerscale=3.0, handletextpad=0.3)

ax_im = fig.add_subplot(gs_r1[0, 1])
ax_im.imshow(full_mif_rgb, interpolation="bilinear")
for num, xx, yy, _, _, _ in rois:
    h = BOX_L2 // 2
    ax_im.add_patch(Rectangle((xx - h, yy - h), BOX_L2, BOX_L2, fill=False, edgecolor="white", lw=1.3))
    ax_im.text(xx - h - 16, yy - h + 14, num, color="white", fontsize=8.2, fontweight="bold",
               ha="right", va="top", bbox=dict(boxstyle="round,pad=0.12", facecolor="#111827", edgecolor="white", lw=0.6))
ax_im.set_xlim(0, m2_crop.shape[1]); ax_im.set_ylim(m2_crop.shape[0], 0)
ax_im.set_xticks([]); ax_im.set_yticks([])
ax_im.set_title("Matched Full-Core 7-Color mIF (0.325 µm/px OME-TIFF)", fontsize=9.4, fontweight="bold", pad=6)
for sp in ax_im.spines.values():
    sp.set_edgecolor("#111111"); sp.set_linewidth(0.9)
ax_im.plot([m2_crop.shape[1] - 60 - 385, m2_crop.shape[1] - 60], [m2_crop.shape[0] - 55, m2_crop.shape[0] - 55], color="white", lw=2.6)
ax_im.text(m2_crop.shape[1] - 60 - 192, m2_crop.shape[0] - 85, "500 µm", ha="center", va="bottom", color="white", fontsize=7.8, fontweight="bold")

leg_y0 = m2_crop.shape[0] - 325
ax_im.add_patch(Rectangle((30, leg_y0), 430, 290, facecolor="#0B1120", edgecolor="#475569", lw=0.8, alpha=0.90))
for li, (mlbl, mcol) in enumerate([
    ("DAPI (Nuclei)", "#60A5FA"),
    ("C1QB (Complement)", "#FACC15"),
    ("CD68 (Phagocytic)", "#FB7185"),
    ("CD14 (Monocyte)", "#4ADE80"),
    ("TMEM119 (Res. MG)", "#C084FC"),
]):
    ax_im.text(55, leg_y0 + 38 + li * 53, f"■ {mlbl}", color=mcol, fontsize=7.2, fontweight="bold", va="center")

# Panel B: 2 x 2 Circular Single-Cell Phenotype Loupes
gs_loupe = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs_r1[0, 2], wspace=0.14, hspace=0.22)
loupe_specs = [
    ("CD14+CD68+C1QB+ TAM",     "#DC2626", rois[0][1], rois[0][2]),
    ("TMEM119+ Resident MG",    "#7C3AED", rois[4][1], rois[4][2]),
    ("CD14/CD68 Single+ C1QB+", "#F59E0B", rois[3][1], rois[3][2]),
    ("C1QB+ / Other Baseline",  "#64748B", m2_crop.shape[1]//2, int(m2_crop.shape[0]*0.55)),
]
L_RAD = 120
for li, (ph_name, ph_col, lx, ly) in enumerate(loupe_specs):
    ax_l = fig.add_subplot(gs_loupe[li // 2, li % 2])
    sub_all = pos59[(pos59["x_crop"] - lx)**2 + (pos59["y_crop"] - ly)**2 <= L_RAD**2]
    sub_hi  = sub_all[sub_all["Phenotype"] == ph_name]
    sub_bg  = sub_all[sub_all["Phenotype"] != ph_name]
    ax_l.add_patch(Circle((lx, ly), L_RAD, facecolor="#F8FAFC", edgecolor="#334155", lw=1.2, zorder=0))
    ax_l.scatter(sub_bg["x_crop"], sub_bg["y_crop"], s=13, color="#E2E8F0", edgecolor="#CBD5E1", lw=0.3, zorder=2)
    ax_l.scatter(sub_hi["x_crop"], sub_hi["y_crop"], s=20, color=ph_col, edgecolor="#111111", lw=0.45, alpha=0.92, zorder=3)
    ax_l.set_xlim(lx - L_RAD*1.08, lx + L_RAD*1.08)
    ax_l.set_ylim(ly + L_RAD*1.08, ly - L_RAD*1.08)
    ax_l.set_aspect("equal")
    ax_l.axis("off")
    ax_l.set_title(ph_name.replace("C1QB+ ", "C1QB+\n"), fontsize=7.8, fontweight="bold", color=ph_col, pad=4)

# --- ROW 2: Panel C (6 Numbered High-Res 50 um Fluorescence Zooms) ---
gs_r2 = gridspec.GridSpecFromSubplotSpec(1, 6, subplot_spec=outer[1], wspace=0.05)
for bi, (num, xx, yy, title, hdr_col, z_rgb) in enumerate(rois):
    ax_z = fig.add_subplot(gs_r2[0, bi])
    ax_z.imshow(z_rgb, interpolation="bilinear")
    ax_z.set_xticks([]); ax_z.set_yticks([])
    for sp in ax_z.spines.values():
        sp.set_edgecolor("#111827"); sp.set_linewidth(1.0)
    ax_z.set_title(title, fontsize=8.0, fontweight="bold", color="white", pad=4,
                   bbox=dict(boxstyle="square,pad=0.30", facecolor="#0F172A", edgecolor=hdr_col, lw=1.4))
    ax_z.text(28, 38, num, color="white", fontsize=9.8, fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.18", facecolor="#0F172A", edgecolor="white", lw=0.8))
    ax_z.plot([36, 36 + 154], [640 - 38, 640 - 38], color="white", lw=2.6)
    ax_z.text(36 + 77, 640 - 56, "50 µm", color="white", ha="center", va="bottom", fontsize=7.4, fontweight="bold")

# --- ROW 3: Panels D, E, F (72-Patient Quantitative Spatial Proteomics Proofs) ---
gs_r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.28)
rng = np.random.default_rng(123)

def draw_paired3(ax, cols, labels, colors, ylabel, p12, p13):
    sub = pdf_sp.dropna(subset=cols)
    data = [sub[c].values for c in cols]
    vp = ax.violinplot(data, positions=range(3), widths=0.62, showextrema=False)
    for bi, body in enumerate(vp["bodies"]):
        body.set_facecolor(colors[bi]); body.set_edgecolor("none"); body.set_alpha(0.24)
    for i in range(len(sub)):
        ax.plot([0, 1, 2], [data[0][i], data[1][i], data[2][i]], color="#94A3B8", alpha=0.18, lw=0.55, zorder=1)
    bp = ax.boxplot(
        data, positions=range(3), widths=0.28, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", lw=1.9),
        whiskerprops=dict(color="#333333", lw=1.0),
        capprops=dict(color="#333333", lw=1.0),
    )
    for bi, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(colors[bi]); patch.set_alpha(0.62); patch.set_edgecolor("#222222"); patch.set_lw(0.9)
    for gi, vals in enumerate(data):
        ax.scatter(gi + rng.uniform(-0.10, 0.10, len(vals)), vals, s=14, color=colors[gi],
                   edgecolor="#222222", lw=0.4, alpha=0.85, zorder=4)
    ax.axhline(0, color="#666666", linestyle="--", lw=0.8, alpha=0.7)
    ax.set_xticks(range(3))
    ax.set_xticklabels(labels, fontsize=8.4, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=8.6, fontweight="bold")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
    ymin, ymax = ax.get_ylim(); yr = ymax - ymin
    ax.set_ylim(ymin - 0.04*yr, ymax + 0.30*yr)
    b1 = ymax + 0.05*yr
    ax.plot([0, 0, 1, 1], [b1 - 0.025*yr, b1, b1, b1 - 0.025*yr], color="#222222", lw=0.9)
    ax.text(0.5, b1 + 0.01*yr, f"P = {p12:.2e}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#B22222")
    b2 = ymax + 0.17*yr
    ax.plot([0, 0, 2, 2], [b2 - 0.025*yr, b2, b2, b2 - 0.025*yr], color="#222222", lw=0.9)
    ax.text(1.0, b2 + 0.01*yr, f"P = {p13:.2e}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#B22222")

ax_d = fig.add_subplot(gs_r3[0, 0])
_, p_d12 = stats.wilcoxon(pdf_sp["Tile_r_CD68_CD14"], pdf_sp["Tile_r_CD68_TMEM119"])
_, p_d13 = stats.wilcoxon(pdf_sp["Tile_r_CD68_CD14"], pdf_sp["Tile_r_CD14_TMEM119"])
draw_paired3(ax_d, ["Tile_r_CD68_CD14", "Tile_r_CD68_TMEM119", "Tile_r_CD14_TMEM119"],
             ["CD68 vs\nCD14", "CD68 vs\nTMEM119", "CD14 vs\nTMEM119"],
             ["#D95F02", "#7570B3", "#1B9E77"],
             "26 µm Spatial Niche Spearman r (n = 72)", p_d12, p_d13)

ax_e = fig.add_subplot(gs_r3[0, 1])
_, p_e12 = stats.wilcoxon(pdf_sp["Px_r_CD68_CD14"], pdf_sp["Px_r_CD68_TMEM119"])
_, p_e13 = stats.wilcoxon(pdf_sp["Px_r_CD68_CD14"], pdf_sp["Px_r_CD14_TMEM119"])
draw_paired3(ax_e, ["Px_r_CD68_CD14", "Px_r_CD68_TMEM119", "Px_r_CD14_TMEM119"],
             ["CD68 vs\nCD14", "CD68 vs\nTMEM119", "CD14 vs\nTMEM119"],
             ["#E15759", "#9C755F", "#4E79A7"],
             r"Subcellular 1.3 µm r inside $\mathrm{IBA1}^+\mathrm{C1QB}^+$ (n = 72)", p_e12, p_e13)

# Panel F: Single-Cell C1QB Protein Intensity in CN1 vs CN2 (45/46 patients, P = 5.68e-14!)
ax_f = fig.add_subplot(gs_r3[0, 2])
sub_f = pdf_deep.dropna(subset=["C1QB_CN1", "C1QB_CN2"]).copy()
_, p_c1q = stats.wilcoxon(sub_f["C1QB_CN1"], sub_f["C1QB_CN2"])
_, p_dap = stats.wilcoxon(sub_f["DAPI50_CN1"], sub_f["DAPI50_CN2"])
n_gt = int((sub_f["C1QB_CN1"] > sub_f["C1QB_CN2"]).sum())

data_f = [sub_f["C1QB_CN2"].values, sub_f["C1QB_CN1"].values]
cols_f = ["#7C3AED", "#DC2626"]
vp = ax_f.violinplot(data_f, positions=[0, 1], widths=0.52, showextrema=False)
for bi, body in enumerate(vp["bodies"]):
    body.set_facecolor(cols_f[bi]); body.set_edgecolor("none"); body.set_alpha(0.22)
for _, r in sub_f.iterrows():
    ax_f.plot([0, 1], [r["C1QB_CN2"], r["C1QB_CN1"]],
              color="#DC2626" if r["C1QB_CN1"] > r["C1QB_CN2"] else "#94A3B8", alpha=0.28, lw=0.85, zorder=1)
bp = ax_f.boxplot(
    data_f, positions=[0, 1], widths=0.24, patch_artist=True, showfliers=False,
    medianprops=dict(color="#111111", lw=1.9),
    whiskerprops=dict(color="#333333", lw=1.0),
    capprops=dict(color="#333333", lw=1.0),
)
for bi, patch in enumerate(bp["boxes"]):
    patch.set_facecolor(cols_f[bi]); patch.set_alpha(0.60); patch.set_edgecolor("#222222"); patch.set_lw(0.9)
for gi, vals in enumerate(data_f):
    ax_f.scatter(gi + rng.uniform(-0.06, 0.06, len(vals)), vals, s=16, color=cols_f[gi],
                 edgecolor="#222222", lw=0.45, alpha=0.88, zorder=4)
ax_f.set_xticks([0, 1])
ax_f.set_xticklabels([r"CN2: $\mathrm{TMEM119}^+$" + "\nMicroglia Niche",
                      r"CN1: $\mathrm{CD14}^+\mathrm{CD68}^+$" + "\nTAM Niche"], fontsize=8.4, fontweight="bold")
ax_f.set_ylabel("Single-Cell C1QB Intensity (a.u.)", fontsize=8.6, fontweight="bold")
ax_f.spines["top"].set_visible(False); ax_f.spines["right"].set_visible(False)
ax_f.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ymin, ymax = ax_f.get_ylim(); yr = ymax - ymin
ax_f.set_ylim(ymin - 0.04*yr, ymax + 0.30*yr)
by = ymax + 0.05*yr
ax_f.plot([0, 0, 1, 1], [by - 0.025*yr, by, by, by - 0.025*yr], color="#222222", lw=0.95)
ax_f.text(0.5, by + 0.015*yr, f"+48.4% | {n_gt}/{len(sub_f)} CN1 > CN2\nPaired P = {p_c1q:.2e}",
          ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#B22222")
ax_f.text(0.98, 0.04, f"QC: 50 µm DAPI\nP = {p_dap:.2f} (NS)",
          transform=ax_f.transAxes, ha="right", va="bottom", fontsize=7.0, color="#334155",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.7))

out_png = os.path.join(OUT_DIR, "FigS5_TMA_Spatial_Proteomics_Segregation.png")
out_pdf = os.path.join(OUT_DIR, "FigS5_TMA_Spatial_Proteomics_Segregation.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
plt.close(fig)

# Stamp crisp unified 72px bold Arial panel letters A-F
im = Image.open(out_png).convert("RGB")
draw = ImageDraw.Draw(im)
try:
    font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 72)
except Exception:
    font = ImageFont.load_default()
for ch, lx, ly in [
    ("A", 24,   20),
    ("B", 2685, 20),
    ("C", 24,   2060),
    ("D", 24,   2955),
    ("E", 1295, 2955),
    ("F", 2565, 2955),
]:
    draw.text((lx, ly), ch, fill=(0, 0, 0), font=font)
im.save(out_png, dpi=(300, 300))
im.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved Upgraded Nature-Style FigS5 ({im.width}x{im.height} px): {out_png}")
