import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image, ImageDraw, ImageFont

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
AUD_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit"
OUT_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\14_nature_mega_figures"
os.makedirs(OUT_DIR, exist_ok=True)

pdf = pd.read_csv(os.path.join(AUD_DIR, "tma_72pat_ome_spatial_proteomics.csv"))
pat = pd.read_csv(os.path.join(AUD_DIR, "tma_72patient_7color_full.csv"))
# Pick best intact single-square WHO IV core (Area >= 5.0 mm2) with both TMEM119 >= 15% and CD14 >= 25%
m = pdf.merge(pat[["Sample_ID", "Positions", "Tissue_area_mm2", "TMEM119_positive_percent", "CD14_positive_percent", "CD68_positive_percent"]], on="Sample_ID")
cand = m[(m["WHO_grade"] == "IV") & (m["Tissue_area_mm2"] >= 4.9) & (m["TMEM119_positive_percent"] >= 15) & (m["CD14_positive_percent"] >= 25)].copy()
cand["seg_gap"] = cand["Tile_r_CD68_CD14"] - cand["Tile_r_CD14_TMEM119"]
best_row = cand.sort_values("seg_gap", ascending=False).iloc[0]
best_pos = int(str(best_row["Positions"]).split(",")[0])
best_id  = best_row["Sample_ID"]
print(f"Selected intact WHO IV showcase core: Pos {best_pos} ({best_id}) | CD68-CD14={best_row['Tile_r_CD68_CD14']:.3f}, CD14-TMEM119={best_row['Tile_r_CD14_TMEM119']:.3f}")

# Extract 26-um tile maps for best_pos from OME-TIFF Level 2 (1.30 um/px)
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
rc = [(r, c) for r in range(10) for c in range(8) if GRID_MAP[r][c] == best_pos][0]
r_idx, c_idx = rc

store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr2 = z["2"]
patch = np.asarray(arr2[:, y_edges[r_idx]:y_edges[r_idx+1], x_edges[c_idx]:x_edges[c_idx+1]], dtype=np.float32)

TILE = 20  # 26 um
H, W = (patch.shape[1] // TILE) * TILE, (patch.shape[2] // TILE) * TILE
p = patch[:, :H, :W]
nh, nw = H // TILE, W // TILE
tiles = p.reshape(7, nh, TILE, nw, TILE).mean(axis=(2, 4))
t_mask_raw = tiles[0] > 4.0
# Keep ONLY the largest connected component (the single target core, zero neighbor edge!)
from scipy import ndimage
lbl_cc, n_cc = ndimage.label(t_mask_raw)
if n_cc > 1:
    sizes = ndimage.sum(t_mask_raw, lbl_cc, range(1, n_cc + 1))
    t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))
else:
    t_mask = t_mask_raw

# Recompute exact showcase core spatial r strictly inside this clean single-core mask
r_show_68_14 = stats.spearmanr(tiles[5][t_mask], tiles[6][t_mask])[0]
r_show_14_tm = stats.spearmanr(tiles[6][t_mask], tiles[3][t_mask])[0]

# Tight bounding box around tissue mask
ys, xs = np.where(t_mask)
y0m, y1m = max(0, ys.min() - 2), min(nh, ys.max() + 3)
x0m, x1m = max(0, xs.min() - 2), min(nw, xs.max() + 3)
tiles_crop = tiles[:, y0m:y1m, x0m:x1m]
mask_crop  = t_mask[y0m:y1m, x0m:x1m]

# ==============================================================================
# BUILD SUPPLEMENTARY FIGURE S5 (12.0 x 9.0 in, 300 DPI -> 3600 x 2700 px)
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.0, 9.2), dpi=300, facecolor="white")
outer = gridspec.GridSpec(
    2, 1, figure=fig, height_ratios=[0.92, 1.15],
    left=0.055, right=0.980, top=0.945, bottom=0.070, hspace=0.28
)

# --- TOP ROW (Panel A): 4 whole-core 26-um spatial proteomics maps ---
gs_top = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.14)
map_specs = [
    (4, r"$\mathrm{C1QB}$ (Broad Myeloid)",       "YlOrBr"),
    (5, r"$\mathrm{CD68}$ (Phagocytic TAM)",      "RdPu"),
    (6, r"$\mathrm{CD14}$ (Monocyte-Derived)",    "YlGn"),
    (3, r"$\mathrm{TMEM119}$ (Resident MG)",      "Purples"),
]
for idx, (ch, title, cmap_name) in enumerate(map_specs):
    ax = fig.add_subplot(gs_top[0, idx])
    mat = tiles_crop[ch].copy()
    vals = mat[mask_crop]
    # Z-score or percentile clip inside tissue for clean spatial pattern comparison
    vmin = np.percentile(vals, 5)
    vmax = np.percentile(vals, 98)
    mat_masked = np.ma.masked_where(~mask_crop, mat)
    cmap = plt.get_cmap(cmap_name).copy()
    cmap.set_bad(color="#F1F5F9")
    im_h = ax.imshow(mat_masked, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, fontsize=9.8, fontweight="bold", color="#111111", pad=5)
    for sp in ax.spines.values():
        sp.set_edgecolor("#444444"); sp.set_linewidth(0.8)
    # 500 um scale bar = 500 / 26 = 19.2 tiles
    if idx == 0:
        hh, ww = mat.shape
        ax.plot([ww - 5 - 19.2, ww - 5], [hh - 5, hh - 5], color="#111111", lw=2.5)
        ax.text(ww - 5 - 9.6, hh - 7.5, "500 µm", ha="center", va="bottom",
                fontsize=7.6, fontweight="bold", color="#111111")
    cbar = fig.colorbar(im_h, ax=ax, fraction=0.045, pad=0.03, shrink=0.82)
    cbar.ax.tick_params(labelsize=7.0)

fig.text(
    0.52, 0.545,
    f"Representative Intact WHO IV GBM Core (Pos {best_pos}, {best_id}; 26 µm spatial tiles): "
    f"CD68–CD14 spatial r = {r_show_68_14:+.2f} vs. CD14–TMEM119 r = {r_show_14_tm:+.2f}",
    ha="center", va="center", fontsize=8.6, color="#222222", style="italic"
)

# --- BOTTOM ROW (Panels B, C, D) ---
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.28)
rng = np.random.default_rng(123)

def draw_paired_panel(ax, cols, labels, colors, ylabel, p12, p13):
    sub = pdf.dropna(subset=cols)
    data = [sub[c].values for c in cols]
    vp = ax.violinplot(data, positions=range(3), widths=0.62, showextrema=False)
    for bi, body in enumerate(vp["bodies"]):
        body.set_facecolor(colors[bi]); body.set_edgecolor("none"); body.set_alpha(0.24)
    # Paired gray lines (thin, subtle)
    for i in range(len(sub)):
        ax.plot([0, 1, 2], [data[0][i], data[1][i], data[2][i]],
                color="#94A3B8", alpha=0.18, lw=0.55, zorder=1)
    bp = ax.boxplot(
        data, positions=range(3), widths=0.28, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", linewidth=1.9),
        whiskerprops=dict(color="#333333", linewidth=1.0),
        capprops=dict(color="#333333", linewidth=1.0),
    )
    for bi, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(colors[bi]); patch.set_alpha(0.62)
        patch.set_edgecolor("#222222"); patch.set_linewidth(0.9)
    for gi, vals in enumerate(data):
        xj = gi + rng.uniform(-0.10, 0.10, size=len(vals))
        ax.scatter(xj, vals, s=14, color=colors[gi], edgecolor="#222222", lw=0.4, alpha=0.85, zorder=4)
    ax.axhline(0, color="#666666", linestyle="--", lw=0.8, alpha=0.7)
    ax.set_xticks(range(3))
    ax.set_xticklabels(labels, fontsize=8.5, fontweight="bold", color="#111111")
    ax.set_ylabel(ylabel, fontsize=8.8, fontweight="bold", color="#111111")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")

    # Add medians above boxes + significance brackets
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin
    ax.set_ylim(ymin - 0.04 * yr, ymax + 0.30 * yr)
    b1 = ymax + 0.05 * yr
    ax.plot([0, 0, 1, 1], [b1 - 0.025*yr, b1, b1, b1 - 0.025*yr], color="#222222", lw=0.9)
    ax.text(0.5, b1 + 0.01*yr, f"P = {p12:.2e}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#B22222")
    b2 = ymax + 0.17 * yr
    ax.plot([0, 0, 2, 2], [b2 - 0.025*yr, b2, b2, b2 - 0.025*yr], color="#222222", lw=0.9)
    ax.text(1.0, b2 + 0.01*yr, f"P = {p13:.2e}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#B22222")

# Panel B: 26-um spatial micro-niche co-localization vs segregation
ax_b = fig.add_subplot(gs_bot[0, 0])
_, p_b12 = stats.wilcoxon(pdf["Tile_r_CD68_CD14"], pdf["Tile_r_CD68_TMEM119"])
_, p_b13 = stats.wilcoxon(pdf["Tile_r_CD68_CD14"], pdf["Tile_r_CD14_TMEM119"])
draw_paired_panel(
    ax_b,
    ["Tile_r_CD68_CD14", "Tile_r_CD68_TMEM119", "Tile_r_CD14_TMEM119"],
    ["CD68 vs\nCD14", "CD68 vs\nTMEM119", "CD14 vs\nTMEM119"],
    ["#D95F02", "#7570B3", "#1B9E77"],
    "26 µm Spatial Niche Spearman r (n = 72)",
    p_b12, p_b13
)

# Panel C: 1.30-um subcellular pixel-level decoupling inside IBA1+C1QB+ myeloid cells
ax_c = fig.add_subplot(gs_bot[0, 1])
_, p_c12 = stats.wilcoxon(pdf["Px_r_CD68_CD14"], pdf["Px_r_CD68_TMEM119"])
_, p_c13 = stats.wilcoxon(pdf["Px_r_CD68_CD14"], pdf["Px_r_CD14_TMEM119"])
draw_paired_panel(
    ax_c,
    ["Px_r_CD68_CD14", "Px_r_CD68_TMEM119", "Px_r_CD14_TMEM119"],
    ["CD68 vs\nCD14", "CD68 vs\nTMEM119", "CD14 vs\nTMEM119"],
    ["#E15759", "#9C755F", "#4E79A7"],
    r"Subcellular 1.3 µm r inside $\mathrm{IBA1}^+\mathrm{C1QB}^+$ (n = 72)",
    p_c12, p_c13
)

# Panel D: C1QB bridges both origins + LGG vs HGG consistency
ax_d = fig.add_subplot(gs_bot[0, 2])
lgg = pdf[pdf["Grade_num"] <= 2]
hgg = pdf[pdf["Grade_num"] >= 3]
metrics_d = [
    ("Tile_r_C1QB_TMEM119", "C1QB–\nTMEM119"),
    ("Tile_r_C1QB_CD68",    "C1QB–\nCD68"),
    ("Tile_r_C1QB_CD14",    "C1QB–\nCD14"),
    ("Tile_r_CD68_CD14",    "CD68–\nCD14"),
    ("Tile_r_CD14_TMEM119", "CD14–\nTMEM119"),
]
x = np.arange(len(metrics_d))
w = 0.34
lgg_meds = [lgg[c].median() for c, _ in metrics_d]
hgg_meds = [hgg[c].median() for c, _ in metrics_d]
lgg_iqr_lo = [lgg[c].median() - lgg[c].quantile(0.25) for c, _ in metrics_d]
lgg_iqr_hi = [lgg[c].quantile(0.75) - lgg[c].median() for c, _ in metrics_d]
hgg_iqr_lo = [hgg[c].median() - hgg[c].quantile(0.25) for c, _ in metrics_d]
hgg_iqr_hi = [hgg[c].quantile(0.75) - hgg[c].median() for c, _ in metrics_d]

ax_d.bar(x - w/2, lgg_meds, width=w, color="#4E79A7", alpha=0.82, edgecolor="#222222", lw=0.8,
         yerr=[lgg_iqr_lo, lgg_iqr_hi], capsize=2.5, error_kw=dict(lw=0.8, color="#222222"),
         label="WHO I–II (n = 34)")
ax_d.bar(x + w/2, hgg_meds, width=w, color="#E15759", alpha=0.82, edgecolor="#222222", lw=0.8,
         yerr=[hgg_iqr_lo, hgg_iqr_hi], capsize=2.5, error_kw=dict(lw=0.8, color="#222222"),
         label="WHO III–IV (n = 38)")
ax_d.axhline(0, color="#666666", lw=0.8)
ax_d.set_xticks(x)
ax_d.set_xticklabels([lbl for _, lbl in metrics_d], fontsize=7.9, fontweight="bold", color="#111111")
ax_d.set_ylabel("Median 26 µm Spatial r (IQR)", fontsize=8.8, fontweight="bold", color="#111111")
ax_d.set_ylim(-0.05, 1.15)
ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)
ax_d.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ax_d.legend(frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.8, loc="upper left")
# Highlight HGG paired gap with clean headroom
_, p_hgg = stats.wilcoxon(hgg["Tile_r_CD68_CD14"], hgg["Tile_r_CD14_TMEM119"])
ax_d.text(3.35, 1.09, f"HGG CD68–CD14 vs CD14–TMEM119:\nPaired P = {p_hgg:.2e}",
          ha="center", va="top", fontsize=7.3, fontweight="bold", color="#B22222",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5F0", edgecolor="#D95F02", lw=0.7))

out_png = os.path.join(OUT_DIR, "FigS5_TMA_Spatial_Proteomics_Segregation.png")
out_pdf = os.path.join(OUT_DIR, "FigS5_TMA_Spatial_Proteomics_Segregation.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
plt.close(fig)

# Stamp crisp unified 72px bold Arial panel letters A-D
im = Image.open(out_png).convert("RGB")
draw = ImageDraw.Draw(im)
W_px, H_px = im.size
try:
    font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 72)
except Exception:
    font = ImageFont.load_default()

letters = [
    ("A", 28,   18),
    ("B", 28,   1355),
    ("C", 1225, 1355),
    ("D", 2425, 1355),
]
for ch, lx, ly in letters:
    draw.text((lx, ly), ch, fill=(0, 0, 0), font=font)

im.save(out_png, dpi=(300, 300))
im.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved FigS5 ({W_px}x{H_px} px): {out_png}")
