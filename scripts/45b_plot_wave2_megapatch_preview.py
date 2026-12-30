import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image, ImageDraw, ImageFont

OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
DEEP_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_deep_discovery"

pdf = pd.read_csv(os.path.join(DEEP_DIR, "tma_72pat_wave2_discovery.csv"))
sdf = pd.read_csv(os.path.join(DEEP_DIR, "tma_72pat_cn1_boundary_shells.csv"))

# Helper to extract TAM connected components (40 um) for 2 showcase cores:
# WHO I Pos 7 (Row 9, Col 1) vs WHO IV Pos 59 (Row 2, Col 6)
y_edges = np.linspace(1250, 27850, 11).astype(int)
x_edges = np.linspace(900, 14900, 9).astype(int)
PX_UM = 1.30
TH_C1QB, TH_TMEM, TH_CD68, TH_CD14 = 5.36, 4.20, 3.20, 6.84

store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr2 = z["2"]

def get_core_islands(r_idx, c_idx):
    patch = np.asarray(arr2[:, y_edges[r_idx]:y_edges[r_idx+1], x_edges[c_idx]:x_edges[c_idx+1]], dtype=np.float32)
    dapi_coarse = ndimage.uniform_filter(patch[0], size=25) > 3.5
    lbl_cc, n_cc = ndimage.label(dapi_coarse)
    sizes = ndimage.sum(dapi_coarse, lbl_cc, range(1, n_cc + 1))
    t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))
    iba1_sm = ndimage.gaussian_filter(patch[1], sigma=1.6)
    local_max = (iba1_sm == ndimage.maximum_filter(iba1_sm, size=7)) & (iba1_sm > 10.0) & t_mask
    ys, xs = np.where(local_max)
    ch = {i: ndimage.uniform_filter(patch[i], size=5)[ys, xs] for i in (3, 4, 5, 6)}
    is_tam = (ch[4] > TH_C1QB) & (ch[5] > TH_CD68) & (ch[6] > TH_CD14)
    is_mg  = (ch[3] > TH_TMEM) & ~is_tam
    coords = np.column_stack([xs * PX_UM, ys * PX_UM])

    # Connected components of TAMs within 40 um
    tam_idx = np.where(is_tam)[0]
    comp_size_per_cell = np.zeros(len(ys), dtype=int)
    max_comp_mask = np.zeros(len(ys), dtype=bool)
    max_sz = 0
    if len(tam_idx) >= 2:
        tree = cKDTree(coords[tam_idx])
        pairs = tree.query_pairs(r=40.0)
        parent = list(range(len(tam_idx)))
        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        for a, b in pairs:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        roots = np.array([find(a) for a in range(len(tam_idx))])
        vc = pd.Series(roots).value_counts()
        max_root = vc.index[0]
        max_sz = int(vc.iloc[0])
        for loc_i, rt in enumerate(roots):
            comp_size_per_cell[tam_idx[loc_i]] = vc[rt]
            if rt == max_root:
                max_comp_mask[tam_idx[loc_i]] = True
    return coords, is_tam, is_mg, comp_size_per_cell, max_comp_mask, max_sz

c_g1 = get_core_islands(9, 1)  # WHO I Pos 7
c_g4 = get_core_islands(2, 6)  # WHO IV Pos 59

# ==============================================================================
# BUILD 4-PANEL EXPLORATORY WAVE-2 FIGURE (12.4 x 9.4 in, 300 DPI)
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.4, 9.4), dpi=300, facecolor="white")
gs = gridspec.GridSpec(
    2, 2, figure=fig, left=0.068, right=0.965, top=0.935, bottom=0.082,
    wspace=0.28, hspace=0.35
)

# --- PANEL A: Side-by-Side Spatial TAM Island Coalescence (WHO I vs WHO IV) ---
gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], wspace=0.08)
for idx_c, (res, title_c) in enumerate([(c_g1, "WHO I (Pos 7)\nFragmented Islands"),
                                        (c_g4, "WHO IV (Pos 59)\nCoalescing Mega-Patch")]):
    coords, is_tam, is_mg, csz, max_m, max_sz = res
    ax = fig.add_subplot(gs_a[0, idx_c])
    other = ~is_tam & ~is_mg
    ax.scatter(coords[other, 0], coords[other, 1], s=1.6, color="#E2E8F0", alpha=0.6, edgecolors="none", rasterized=True)
    ax.scatter(coords[is_mg, 0], coords[is_mg, 1], s=2.2, color="#7C3AED", alpha=0.72, edgecolors="none", rasterized=True,
               label="TMEM119+ MG" if idx_c == 0 else None)
    small_tam = is_tam & (csz < 15)
    mega_tam  = is_tam & (csz >= 15) & ~max_m
    ax.scatter(coords[small_tam, 0], coords[small_tam, 1], s=2.8, color="#F59E0B", alpha=0.85, edgecolors="none", rasterized=True,
               label="Small TAM (<15)" if idx_c == 0 else None)
    ax.scatter(coords[mega_tam, 0], coords[mega_tam, 1], s=3.2, color="#EF4444", alpha=0.88, edgecolors="none", rasterized=True,
               label="Mega-Patch (>=15)" if idx_c == 0 else None)
    ax.scatter(coords[max_m, 0], coords[max_m, 1], s=4.2, color="#991B1B", alpha=0.95, edgecolors="none", rasterized=True,
               label="Largest Island" if idx_c == 0 else None)
    ax.invert_yaxis()
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"{title_c}\n(Max island = {max_sz} cells)", fontsize=8.6, fontweight="bold", pad=4)
    for sp in ax.spines.values():
        sp.set_edgecolor("#333333"); sp.set_linewidth(0.8)
    xmin, xmax = ax.get_xlim(); ymin, ymax = ax.get_ylim()
    ax.plot([xmax - 560, xmax - 60], [ymin - 80, ymin - 80], color="#111111", lw=2.2)
    ax.text(xmax - 310, ymin - 120, "500 µm", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    if idx_c == 0:
        ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E1",
                  fontsize=6.2, markerscale=2.4, handletextpad=0.2)

# --- PANEL B: Maximum TAM Island Size (log10) & Mega-Patch Fraction across WHO I-IV ---
ax_b = fig.add_subplot(gs[0, 1])
grades = ["I", "II", "III", "IV"]
palette = ["#4E79A7", "#59A14F", "#F28E2B", "#E15759"]
rng = np.random.default_rng(42)

groups_sz = [np.log10(pdf.loc[pdf["WHO_grade"] == g, "TAM_max_island_cells"].values + 1.0) for g in grades]
raw_sz    = [pdf.loc[pdf["WHO_grade"] == g, "TAM_max_island_cells"].values for g in grades]
_, kw_sz = stats.kruskal(*raw_sz)
rho_sz, sp_sz = stats.spearmanr(pdf["Grade_num"], pdf["TAM_max_island_cells"])
_, p41_sz = stats.mannwhitneyu(raw_sz[3], raw_sz[0])

vp = ax_b.violinplot(groups_sz, positions=range(4), widths=0.62, showextrema=False)
for bi, body in enumerate(vp["bodies"]):
    body.set_facecolor(palette[bi]); body.set_edgecolor("none"); body.set_alpha(0.24)
bp = ax_b.boxplot(
    groups_sz, positions=range(4), widths=0.28, patch_artist=True, showfliers=False,
    medianprops=dict(color="#111111", lw=2.0),
    whiskerprops=dict(color="#333333", lw=1.0),
    capprops=dict(color="#333333", lw=1.0),
)
for bi, patch in enumerate(bp["boxes"]):
    patch.set_facecolor(palette[bi]); patch.set_alpha(0.60); patch.set_edgecolor("#222222"); patch.set_lw(0.9)
for gi, vals in enumerate(groups_sz):
    ax_b.scatter(gi + rng.uniform(-0.12, 0.12, len(vals)), vals, s=16, color=palette[gi],
                 edgecolor="#222222", lw=0.45, alpha=0.88, zorder=4)
    # Annotate exact raw median cell count
    med_raw = np.median(raw_sz[gi])
    ax_b.text(gi, np.median(vals) + 0.12, f"{med_raw:.0f}", ha="center", va="bottom",
              fontsize=7.6, fontweight="bold", color="#111111")

ax_b.set_xticks(range(4))
ax_b.set_xticklabels(["WHO I\n(n=16)", "WHO II\n(n=18)", "WHO III\n(n=19)", "WHO IV\n(n=19)"], fontsize=8.8, fontweight="bold")
ax_b.set_ylabel("Max Contiguous TAM Island Size\n(log10[cells + 1], 40 µm graph)", fontsize=8.8, fontweight="bold")
ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
ax_b.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ymin, ymax = ax_b.get_ylim(); yr = ymax - ymin
ax_b.set_ylim(ymin - 0.04*yr, ymax + 0.30*yr)
ax_b.text(0.5, 0.97, f"KW P = {kw_sz:.4f} | ρ = {rho_sz:+.2f} (P = {sp_sz:.1e})\nMega-patch (>=15 cells): 8.5% -> 53.7% (IV vs I P = 0.0048)",
          transform=ax_b.transAxes, ha="center", va="top", fontsize=7.3, fontweight="bold",
          bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFF5F0", edgecolor="#D95F02", lw=0.75))
by = ymax + 0.05*yr
ax_b.plot([0, 0, 3, 3], [by - 0.025*yr, by, by, by - 0.025*yr], color="#222222", lw=0.9)
ax_b.text(1.5, by + 0.015*yr, f"IV vs I: 19.5 -> 298 cells (15×, P = {p41_sz:.4f})",
          ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#B22222")

# --- PANEL C: Spatial Polarization (Gini CD68) & Resident MG Compaction (Assortativity TMEM119) ---
ax_c = fig.add_subplot(gs[1, 0])
x = np.arange(4)
g_meds = [pdf.loc[pdf["WHO_grade"] == g, "Gini_CD68"].median() for g in grades]
g_q25  = [pdf.loc[pdf["WHO_grade"] == g, "Gini_CD68"].quantile(0.25) for g in grades]
g_q75  = [pdf.loc[pdf["WHO_grade"] == g, "Gini_CD68"].quantile(0.75) for g in grades]
a_meds = [pdf.loc[pdf["WHO_grade"] == g, "Assort_TMEM"].median() for g in grades]
a_q25  = [pdf.loc[pdf["WHO_grade"] == g, "Assort_TMEM"].quantile(0.25) for g in grades]
a_q75  = [pdf.loc[pdf["WHO_grade"] == g, "Assort_TMEM"].quantile(0.75) for g in grades]

_, kw_g = stats.kruskal(*[pdf.loc[pdf["WHO_grade"] == g, "Gini_CD68"].dropna() for g in grades])
rho_g, _ = stats.spearmanr(pdf["Grade_num"], pdf["Gini_CD68"])
_, kw_a = stats.kruskal(*[pdf.loc[pdf["WHO_grade"] == g, "Assort_TMEM"].dropna() for g in grades])
rho_a, _ = stats.spearmanr(pdf["Grade_num"], pdf["Assort_TMEM"])

ax_c.fill_between(x, g_q25, g_q75, color="#E15759", alpha=0.18)
ax_c.plot(x, g_meds, "-o", color="#E15759", lw=2.4, ms=6.5,
          label=f"CD68 Spatial Gini (100 µm): KW P={kw_g:.3f}, ρ={rho_g:+.2f}")
ax_c.set_ylabel("CD68 Spatial Gini Inequality (IQR)", fontsize=8.8, fontweight="bold", color="#B22222")
ax_c.tick_params(axis="y", colors="#B22222", labelsize=8.4)
ax_c.set_ylim(0.02, 0.28)
ax_c.set_xticks(x)
ax_c.set_xticklabels(["WHO I\n(n=16)", "WHO II\n(n=18)", "WHO III\n(n=19)", "WHO IV\n(n=19)"], fontsize=8.8, fontweight="bold")
ax_c.spines["top"].set_visible(False)
ax_c.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")

ax_c2 = ax_c.twinx()
ax_c2.fill_between(x, a_q25, a_q75, color="#7C3AED", alpha=0.16)
ax_c2.plot(x, a_meds, "-s", color="#7C3AED", lw=2.4, ms=6.0,
           label=f"TMEM119 Assortativity (35 µm): KW P={kw_a:.3f}, ρ={rho_a:+.2f}")
ax_c2.set_ylabel("TMEM119 Spatial Assortativity (IQR)", fontsize=8.8, fontweight="bold", color="#5B21B6")
ax_c2.tick_params(axis="y", colors="#5B21B6", labelsize=8.4)
ax_c2.set_ylim(0.15, 0.55)
ax_c2.spines["top"].set_visible(False)

h1, l1 = ax_c.get_legend_handles_labels()
h2, l2 = ax_c2.get_legend_handles_labels()
ax_c.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.5)

# --- PANEL D: Multi-Layered Distance-from-CN1-Boundary Protein Decay Shells (0 -> 400 um, n = 51) ---
ax_d = fig.add_subplot(gs[1, 1])
shell_x = np.arange(7)
shell_lbls = ["Inside\nCN1", "0–25\nµm", "25–50\nµm", "50–100\nµm", "100–150\nµm", "150–250\nµm", "250–400\nµm"]
markers_d = [
    ("CD14", "#16A34A", "-o", "CD14 (Monocyte)"),
    ("C1QB", "#D97706", "-s", "C1QB (Complement)"),
    ("CD68", "#DC2626", "-^", "CD68 (Phagocytic)"),
    ("TMEM", "#7C3AED", "-D", "TMEM119 (Resident MG)"),
]
rng_b = np.random.default_rng(42)
for mk, col, sty, lbl in markers_d:
    meds, los, his = [], [], []
    for si in range(7):
        v = sdf[f"{mk}_s{si}"].dropna().values
        meds.append(np.median(v))
        bs = [np.median(rng_b.choice(v, len(v), replace=True)) for _ in range(800)]
        los.append(np.percentile(bs, 2.5)); his.append(np.percentile(bs, 97.5))
    ax_d.fill_between(shell_x, los, his, color=col, alpha=0.14)
    ax_d.plot(shell_x, meds, sty, color=col, lw=2.2, ms=5.5, label=lbl)

ax_d.axhline(0.0, color="#64748B", linestyle="--", lw=1.0)
ax_d.axvspan(0.5, 2.2, color="#FEF3C7", alpha=0.45, zorder=0)
ax_d.text(1.35, 1.04, "~50 µm Sharp\nBoundary Decay", ha="center", va="top",
          fontsize=7.3, fontweight="bold", color="#92400E")
ax_d.set_xticks(shell_x)
ax_d.set_xticklabels(shell_lbls, fontsize=7.9, fontweight="bold")
ax_d.set_xlabel("Physical Distance Outside CN1 TAM Niche Boundary (n = 51 Patients)", fontsize=8.4, fontweight="bold")
ax_d.set_ylabel("Within-Core Standardized Intensity (Z-score)", fontsize=8.6, fontweight="bold")
ax_d.set_ylim(-0.55, 1.15)
ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)
ax_d.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ax_d.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.4)
ax_d.text(0.98, 0.05, "Inside CN1 vs 150–250 µm:\nC1QB, CD68, CD14 all P = 1.42e-14",
          transform=ax_d.transAxes, ha="right", va="bottom", fontsize=7.3, fontweight="bold", color="#B22222",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5F0", edgecolor="#DC2626", lw=0.7))

out_png = os.path.join(DEEP_DIR, "Explore_TMA_Wave2_MegaPatch_Coalescence.png")
out_pdf = os.path.join(DEEP_DIR, "Explore_TMA_Wave2_MegaPatch_Coalescence.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
plt.close(fig)

im = Image.open(out_png).convert("RGB")
draw = ImageDraw.Draw(im)
try:
    font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 72)
except Exception:
    font = ImageFont.load_default()
for ch, lx, ly in [("A", 24, 20), ("B", 1835, 20), ("C", 24, 1410), ("D", 1835, 1410)]:
    draw.text((lx, ly), ch, fill=(0, 0, 0), font=font)
im.save(out_png, dpi=(300, 300))
im.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved Wave-2 Preview Figure: {out_png} ({im.width}x{im.height} px)")
