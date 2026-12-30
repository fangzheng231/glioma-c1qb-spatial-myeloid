#!/usr/bin/env python3
"""
19_aligned_FigS3_4patients_spatial.py
Render all 8 paired Zurich Visium slices (4 GBM patients: ZH881, ZH916, ZH1007, ZH1019)
in a single pixel-aligned 4x6 GridSpec so every column, title, tissue center, and colorbar
lines up cleanly from top to bottom.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
RCTD_CSV = os.path.join(BASE_DIR, "results", "04_spatial", "GSE237183_8slices_spots_RCTD.csv")
OUT_DIR  = os.path.join(BASE_DIR, "results", "04_spatial")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

df = pd.read_csv(RCTD_CSV)

# Moran's I annotations from exact spatial autocorrelation analysis
MORAN_I = {
    "zh881t1":   "0.35", "zh881inf":  "0.07",
    "zh916t1":   "0.27", "zh916inf":  "0.04",
    "zh1007nec": "0.21", "zh1007inf": "0.21",
    "zh1019t1":  "0.09", "zh1019inf": "0.11",
}

LEFT_SLICES  = [("zh881t1", "ZH881 Core (zh881t1)"), ("zh881inf", "ZH881 Edge (zh881inf)"),
                ("zh1007nec", "ZH1007 Core (zh1007nec)"), ("zh1007inf", "ZH1007 Edge (zh1007inf)")]
RIGHT_SLICES = [("zh916t1", "ZH916 Core (zh916t1)"), ("zh916inf", "ZH916 Edge (zh916inf)"),
                ("zh1019t1", "ZH1019 Core (zh1019t1)"), ("zh1019inf", "ZH1019 Edge (zh1019inf)")]

TRACKS = [
    ("expr_C1QB",      "C1QB Expression",     "PuRd",   None),
    ("TAM_C1QB_total", "C1QB+ TAM (RCTD)",    "YlGnBu", (0.0, 0.50)),
    ("Mg_Homeostatic", "Homeostatic Mg (RCTD)", "Greens", (0.0, 0.50)),
]

fig = plt.figure(figsize=(20.5, 13.0), facecolor="white")
outer = gridspec.GridSpec(1, 2, figure=fig, wspace=0.14, left=0.045, right=0.98, top=0.95, bottom=0.025)

for side_idx, slice_list in enumerate([LEFT_SLICES, RIGHT_SLICES]):
    gs_side = gridspec.GridSpecFromSubplotSpec(4, 3, subplot_spec=outer[side_idx], wspace=0.22, hspace=0.24)
    for r_i, (sl, sl_lbl) in enumerate(slice_list):
        sub = df[df["slice"] == sl]
        x = sub["x_um"].values
        y = sub["y_um"].values
        # Identical square bounding box centered on tissue centroid -> pixel-perfect column alignment!
        cx, cy = 0.5 * (x.min() + x.max()), 0.5 * (y.min() + y.max())
        half = 0.53 * max(x.max() - x.min(), y.max() - y.min())
        pt_size = 7.5 if len(sub) > 2000 else (10.5 if len(sub) > 1300 else 13.0)

        for c_i, (col, col_title, cmap_name, vlim) in enumerate(TRACKS):
            ax = fig.add_subplot(gs_side[r_i, c_i])
            vals = sub[col].values
            vmin = 0.0 if vlim is None else vlim[0]
            vmax = float(np.quantile(vals, 0.99)) if vlim is None else vlim[1]
            vmax = max(vmax, 0.5)

            sc = ax.scatter(x, y, c=vals, cmap=cmap_name, vmin=vmin, vmax=vmax,
                            s=pt_size, marker="h", edgecolors="none", rasterized=True)
            ax.set_xlim(cx - half, cx + half)
            ax.set_ylim(cy - half, cy + half)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)

            if c_i == 0:
                ax.set_title(f"{sl_lbl}\nC1QB (Moran's I = {MORAN_I[sl]})", fontsize=8.8, fontweight="bold", pad=4, color="#111827")
            else:
                ax.set_title(col_title if r_i == 0 else "", fontsize=8.8, fontweight="bold", pad=4, color="#111827")

            cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02, shrink=0.72)
            cb.ax.tick_params(labelsize=7.0, length=2)

out_png = os.path.join(OUT_DIR, "FigS3_Spatial_Paired_4Patients_Combined.png")
out_pdf = os.path.join(OUT_DIR, "FigS3_Spatial_Paired_4Patients_Combined.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print(f"Saved pixel-aligned 4-patient spatial atlas:\n  {out_png}\n  {out_pdf}")
