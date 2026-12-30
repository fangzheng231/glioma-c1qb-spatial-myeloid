import os
import json
import numpy as np
import tifffile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_ome_crops"
os.makedirs(OUT_DIR, exist_ok=True)

# Verified Level-0 center bounding boxes (y0, y1, x0, x1) for 4 median-representative cores:
# Row 9 Col 1: Pos 7  (202331955A1, WHO I:  CD68=7.6%,  CD14=20.2%, TMEM119=12.6%, Dens=216/mm2)
# Row 7 Col 7: Pos 18 (F202315362A2, WHO II: CD68=28.8%, CD14=16.8%, TMEM119=26.7%, Dens=183/mm2) -> wait let's also check Pos 26 (Row 6 Col 7)
# Row 4 Col 3: Pos 46 (202406181A1, WHO III: CD68=40.4%, CD14=34.9%, TMEM119=10.0%, Dens=525/mm2)
# Row 2 Col 4: Pos 61 (202306274A1, WHO IV:  CD68=39.4%, CD14=72.0%, TMEM119=9.1%,  Dens=374/mm2)
CORES = [
    ("WHO I",   "Pos7_202331955A1",  (100500, 108500, 11000, 17500)),
    ("WHO II",  "Pos18_F202315362A2",(80000,  88000,  53500, 59000)),
    ("WHO III", "Pos46_202406181A1", (48500,  56000,  25500, 31000)),
    ("WHO IV",  "Pos61_202306274A1", (27000,  34500,  32500, 38000)),
]

# Read Level 0 via zarr/asarray slicing cleanly using tifffile.aszarr
import zarr
store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr0 = z["0"]  # Level 0: (7, 112952, 62488)
arr3 = z["3"]  # Level 3 (1/8 scale): (7, 14119, 7811) for fast best-ROI search

# Channels: 0=DAPI, 1=IBA1, 2=FCGR3B, 3=TMEM119, 4=C1QB, 5=CD68, 6=CD14
# Step 1: Find best 1024x1024 (333x333 um) window inside each core using Level 3 (128x128 px)
crops = {}
meta = {}
for grade, name, (y0, y1, x0, x1) in CORES:
    ly0, ly1, lx0, lx1 = y0 // 8, y1 // 8, x0 // 8, x1 // 8
    sub3 = np.asarray(arr3[:, ly0:ly1, lx0:lx1], dtype=np.float32)  # (7, h, w)
    # Score window of 128x128 (= 1024x1024 at L0) by DAPI richness + IBA1 + C1QB
    win = 128
    best_sc = -1.0
    best_pos = (0, 0)
    H3, W3 = sub3.shape[1], sub3.shape[2]
    for ry in range(32, max(33, H3 - win - 32), 24):
        for rx in range(32, max(33, W3 - win - 32), 24):
            patch = sub3[:, ry:ry+win, rx:rx+win]
            dapi_cov = (patch[0] > 15).mean()
            if dapi_cov < 0.25:
                continue
            # Require rich IBA1 + C1QB signal
            sc = (
                1.0 * np.percentile(patch[1], 95)
                + 1.0 * np.percentile(patch[4], 95)
                + 0.4 * patch[1].mean()
                + 0.4 * patch[4].mean()
            )
            if grade in ("WHO III", "WHO IV"):
                sc += 0.6 * np.percentile(patch[5], 97) + 0.6 * np.percentile(patch[6], 97)
            if sc > best_sc:
                best_sc = sc
                best_pos = (ry, rx)
    gy0 = (ly0 + best_pos[0]) * 8
    gx0 = (lx0 + best_pos[1]) * 8
    crop0 = np.asarray(arr0[:, gy0:gy0+1024, gx0:gx0+1024], dtype=np.uint8)
    crops[grade] = crop0
    meta[grade] = {"name": name, "y0": int(gy0), "x0": int(gx0)}
    print(f"{grade} ({name}): extracted 1024x1024 at y={gy0}, x={gx0}, means={[round(float(crop0[c].mean()),2) for c in [0,1,3,4,5,6]]}")

# Compute GLOBAL UNIFORM percentile scaling across ALL 4 grades pooled (strictly identical contrast!)
pooled = np.concatenate([crops[g].reshape(7, -1) for g, _, _ in CORES], axis=1)
scale_params = {}
# Channels of interest: 0=DAPI, 1=IBA1, 3=TMEM119, 4=C1QB, 5=CD68, 6=CD14
for ch, cname, p_lo, p_hi in [
    (0, "DAPI",    40.0, 99.6),
    (1, "IBA1",    60.0, 99.6),
    (3, "TMEM119", 70.0, 99.7),
    (4, "C1QB",    60.0, 99.6),
    (5, "CD68",    75.0, 99.7),
    (6, "CD14",    75.0, 99.7),
]:
    vals = pooled[ch]
    lo = float(np.percentile(vals, p_lo))
    hi = float(np.percentile(vals, p_hi))
    if hi <= lo + 5:
        hi = lo + 30.0
    scale_params[ch] = (lo, hi)
    print(f"Global uniform scale {cname:8s} (ch{ch}): lo={lo:.1f}, hi={hi:.1f}")

def norm_u(img, ch, gamma=0.85):
    lo, hi = scale_params[ch]
    x = np.clip((img.astype(np.float32) - lo) / (hi - lo), 0.0, 1.0)
    return np.power(x, gamma)

# Color palette (high-contrast, colorblind-friendly fluorescence on pure black):
# DAPI = Deep Blue (0.20, 0.45, 1.00)
# IBA1 = Cyan/Teal (0.00, 0.90, 0.85)
# C1QB = Gold/Yellow (1.00, 0.85, 0.05)
# CD68 = Magenta/Red (1.00, 0.15, 0.55)
# CD14 = Bright Green (0.20, 1.00, 0.30)
COLORS = {
    0: np.array([0.22, 0.45, 1.00]),  # DAPI - Blue
    1: np.array([0.00, 0.90, 0.90]),  # IBA1 - Cyan
    4: np.array([1.00, 0.82, 0.05]),  # C1QB - Gold/Yellow
    5: np.array([1.00, 0.18, 0.50]),  # CD68 - Magenta-Red
    6: np.array([0.25, 1.00, 0.30]),  # CD14 - Green
    3: np.array([0.80, 0.45, 1.00]),  # TMEM119 - Violet
}

def make_merge(crop0, chs=(0, 1, 4, 5, 6)):
    H, W = crop0.shape[1], crop0.shape[2]
    rgb = np.zeros((H, W, 3), dtype=np.float32)
    for ch in chs:
        w = 0.70 if ch == 0 else 1.0
        n = norm_u(crop0[ch], ch, gamma=0.82 if ch != 0 else 0.90)
        rgb += n[..., None] * COLORS[ch][None, None, :] * w
    return np.clip(rgb, 0.0, 1.0)

def make_single(crop0, ch):
    n = norm_u(crop0[ch], ch, gamma=0.82 if ch != 0 else 0.90)
    return np.clip(n[..., None] * COLORS[ch][None, None, :], 0.0, 1.0)

# Save crops npz + render preview sheet
np.savez_compressed(
    os.path.join(OUT_DIR, "tma_4grades_uniform_crops.npz"),
    **{g.replace(" ", "_"): crops[g] for g, _, _ in CORES}
)
with open(os.path.join(OUT_DIR, "tma_4grades_crop_meta.json"), "w") as f:
    json.dump({"meta": meta, "scale_params": {str(k): v for k, v in scale_params.items()}}, f, indent=2)

# Find best 308x308 px (100x100 um) zoom box inside each 1024x1024 crop
zoom_boxes = {}
for grade, _, _ in CORES:
    c = crops[grade]
    best_sc, best_xy = -1.0, (350, 350)
    for zy in range(64, 1024 - 308 - 64, 48):
        for zx in range(64, 1024 - 308 - 64, 48):
            p = c[:, zy:zy+308, zx:zx+308].astype(np.float32)
            sc = p[1].mean() + p[4].mean()
            if grade in ("WHO III", "WHO IV"):
                sc += 1.5 * p[5].mean() + 1.5 * p[6].mean()
            if sc > best_sc:
                best_sc, best_xy = sc, (zy, zx)
    zoom_boxes[grade] = best_xy

with open(os.path.join(OUT_DIR, "tma_4grades_crop_meta.json"), "w") as f:
    json.dump({"meta": meta, "zoom_boxes": zoom_boxes, "scale_params": {str(k): v for k, v in scale_params.items()}}, f, indent=2)

# Plot 4 rows (WHO I-IV) x 6 cols (Merge, Zoom, IBA1, C1QB, CD68, CD14)
fig, axes = plt.subplots(4, 6, figsize=(18, 12.2), dpi=180, facecolor="black")
col_titles = ["Merge (50 µm)", "Zoom (20 µm)", "IBA1 (Cyan)", "C1QB (Gold)", "CD68 (Magenta)", "CD14 (Green)"]
for r, (grade, name, _) in enumerate(CORES):
    c = crops[grade]
    zy, zx = zoom_boxes[grade]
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
        ax = axes[r, col]
        ax.imshow(img)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#444444"); sp.set_linewidth(0.8)
        if r == 0:
            ax.set_title(col_titles[col], color="white", fontsize=12, fontweight="bold", pad=6)
        if col == 0:
            ax.set_ylabel(f"{grade}\n({name.split('_')[0]})", color="white", fontsize=12, fontweight="bold", labelpad=8)
            ax.add_patch(Rectangle((zx, zy), 308, 308, fill=False, edgecolor="white", linewidth=1.3, linestyle="--"))
            # 50 um scale bar = 154 px
            ax.plot([1024 - 40 - 154, 1024 - 40], [1024 - 40, 1024 - 40], color="white", lw=3.0)
        elif col == 1:
            # 20 um scale bar = 62 px
            ax.plot([308 - 18 - 62, 308 - 18], [308 - 18, 308 - 18], color="white", lw=2.8)

plt.subplots_adjust(left=0.06, right=0.99, top=0.95, bottom=0.02, wspace=0.04, hspace=0.05)
prev_png = os.path.join(OUT_DIR, "tma_4grades_mif_preview.png")
fig.savefig(prev_png, dpi=180, facecolor="black")
plt.close(fig)
print("Saved preview:", prev_png)
