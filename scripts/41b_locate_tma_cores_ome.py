import os
import numpy as np
import tifffile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_ome_crops"
os.makedirs(OUT_DIR, exist_ok=True)

with tifffile.TiffFile(OME_PATH) as tif:
    s0 = tif.series[0]
    # Level 5 is (7, 3529, 1952) -> scale factor = 32 from Level 0 (112952, 62488)
    arr = s0.levels[5].asarray()  # (7, H5, W5)

dapi = arr[0].astype(np.float32)
iba1 = arr[1].astype(np.float32)
c1qb = arr[4].astype(np.float32)

# Normalize nicely
def norm_ch(x, p_hi=99.5):
    hi = np.percentile(x[x > 0], p_hi) if np.any(x > 0) else 255.0
    return np.clip(x / max(hi, 1.0), 0, 1)

rgb = np.zeros((arr.shape[1], arr.shape[2], 3), dtype=np.float32)
rgb[..., 2] = norm_ch(dapi, 99.2) * 0.9
rgb[..., 1] = norm_ch(iba1, 99.5) * 0.85
rgb[..., 0] = norm_ch(c1qb, 99.5) * 0.95

# Plot with Level-0 pixel coordinate ticks
H5, W5 = arr.shape[1], arr.shape[2]
scale_y = 112952.0 / H5
scale_x = 62488.0 / W5

fig, ax = plt.subplots(figsize=(10, 17), dpi=150)
ax.imshow(rgb, extent=[0, 62488, 112952, 0])
ax.set_xticks(np.arange(0, 65000, 5000))
ax.set_yticks(np.arange(0, 115000, 5000))
ax.grid(color="yellow", alpha=0.45, linewidth=0.7)
ax.set_xlabel("X (Level 0 pixels, 0.325 um/px)")
ax.set_ylabel("Y (Level 0 pixels, 0.325 um/px)")
ax.set_title("OME-TIFF Whole-Slide TMA Overview (Blue=DAPI, Green=IBA1, Red=C1QB)")
plt.tight_layout()
out_png = os.path.join(OUT_DIR, "tma_whole_slide_overview.png")
fig.savefig(out_png, dpi=150)
plt.close(fig)
print("Saved:", out_png, "L5 shape:", arr.shape)
