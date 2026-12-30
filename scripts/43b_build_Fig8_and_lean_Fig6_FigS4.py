import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image, ImageDraw, ImageFont

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
SC_DIR   = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "tma_sc_proteomics")
MEGA_DIR = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
RES_DIR  = os.path.join(BASE_DIR, "results")

TARGET_W = 3600  # High-res 300 DPI standard width (12 inches)

def get_font(sz=72):
    try:
        return ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", sz)
    except Exception:
        return ImageFont.load_default()

def resize_to_w(im, w):
    ratio = w / im.width
    return im.resize((w, int(round(im.height * ratio))), Image.LANCZOS)

# ==============================================================================
# PART 1: BUILD TOP HALF OF FIGURE 8 (In-House 72-Pat TMA Single-Cell Spatial Proteomics: A-D)
# ==============================================================================
pos68 = pd.read_csv(os.path.join(SC_DIR, "tma_Pos68_sc_CN_map.csv"))
pat_ph = pd.read_csv(os.path.join(SC_DIR, "tma_72pat_sc_phenotypes.csv"))
pat_cn = pd.read_csv(os.path.join(SC_DIR, "tma_72pat_cellular_neighborhoods.csv"))
pcf_df = pd.read_csv(os.path.join(SC_DIR, "tma_72pat_spatial_pcf_0_150um.csv"))

plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.0, 3.90), dpi=300, facecolor="white")
gs = gridspec.GridSpec(
    1, 4, figure=fig, width_ratios=[1.00, 1.04, 1.04, 1.22],
    left=0.040, right=0.985, top=0.91, bottom=0.19, wspace=0.29
)

# Panel A: Pos 68 WHO IV GBM Full-Width Single-Cell Cellular Neighborhood Spatial Map (CN1-CN4)
ax_a = fig.add_subplot(gs[0, 0])
cn_colors = {
    "CN4: Baseline Myeloid Niche":    "#CBD5E1",
    "CN3: Transitional C1QB+ Niche":  "#F59E0B",
    "CN2: TMEM119+ Microglia Niche":  "#7C3AED",
    "CN1: CD14+CD68+C1QB+ TAM Niche": "#DC2626",
}
cn_short = {
    "CN1: CD14+CD68+C1QB+ TAM Niche": "CN1: CD14+CD68+ TAM",
    "CN2: TMEM119+ Microglia Niche":  "CN2: TMEM119+ MG",
    "CN3: Transitional C1QB+ Niche":  "CN3: Transitional",
    "CN4: Baseline Myeloid Niche":    "CN4: Baseline",
}
for cname in ["CN4: Baseline Myeloid Niche", "CN3: Transitional C1QB+ Niche",
              "CN2: TMEM119+ Microglia Niche", "CN1: CD14+CD68+C1QB+ TAM Niche"]:
    sub = pos68[pos68["CN"] == cname]
    ax_a.scatter(sub["x_um"], sub["y_um"], s=2.4, color=cn_colors[cname],
                 alpha=0.86, edgecolors="none", rasterized=True, label=cn_short[cname])
ax_a.invert_yaxis()
ax_a.set_aspect("equal", adjustable="box")
ax_a.set_xticks([]); ax_a.set_yticks([])
ax_a.set_title("WHO IV Core (Pos 68, 35 µm CNs)", fontsize=8.0, fontweight="bold", pad=5)
for sp in ax_a.spines.values():
    sp.set_edgecolor("#333333"); sp.set_linewidth(0.8)
# 500 um scale bar
xmin, xmax = ax_a.get_xlim(); ymin, ymax = ax_a.get_ylim()  # note inverted y: ymin > ymax
ax_a.plot([xmax - 560, xmax - 60], [ymin - 90, ymin - 90], color="#111111", lw=2.2)
ax_a.text(xmax - 310, ymin - 130, "500 µm", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.03), ncol=2, frameon=False,
            fontsize=6.4, markerscale=3.0, handletextpad=0.2, columnspacing=0.5)

# Helper for WHO I-IV violin+box panels (B and C)
grade_order = ["I", "II", "III", "IV"]
grade_lbls  = ["I\n(16)", "II\n(18)", "III\n(19)", "IV\n(19)"]
palette = ["#4E79A7", "#59A14F", "#F28E2B", "#E15759"]
rng = np.random.default_rng(77)

def draw_grade_panel(ax, df_in, col, ylabel):
    groups = [df_in.loc[df_in["WHO_grade"] == g, col].values for g in grade_order]
    _, kw_p = stats.kruskal(*groups)
    rho, sp_p = stats.spearmanr(df_in["Grade_num"], df_in[col])
    _, p41 = stats.mannwhitneyu(groups[3], groups[0])

    vp = ax.violinplot(groups, positions=range(4), widths=0.68, showextrema=False)
    for bi, body in enumerate(vp["bodies"]):
        body.set_facecolor(palette[bi]); body.set_edgecolor("none"); body.set_alpha(0.24)
    bp = ax.boxplot(
        groups, positions=range(4), widths=0.30, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", lw=1.8),
        whiskerprops=dict(color="#333333", lw=0.9),
        capprops=dict(color="#333333", lw=0.9),
    )
    for bi, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(palette[bi]); patch.set_alpha(0.58)
        patch.set_edgecolor("#222222"); patch.set_linewidth(0.85)
    for gi, vals in enumerate(groups):
        xj = gi + rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(xj, vals, s=13, color=palette[gi], edgecolor="#222222", lw=0.4, alpha=0.86, zorder=4)
    ax.set_xticks(range(4))
    ax.set_xticklabels(grade_lbls, fontsize=8.0, fontweight="bold")
    ax.set_xlabel("WHO Grade (n = 72)", fontsize=8.2, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=8.2, fontweight="bold")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")

    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin
    ax.set_ylim(ymin - 0.03 * yr, ymax + 0.30 * yr)
    ax.text(
        0.5, 0.98, f"KW P = {kw_p:.4f} | ρ = {rho:+.2f} ({sp_p:.1e})",
        transform=ax.transAxes, ha="center", va="top", fontsize=7.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5F0", edgecolor="#D95F02", lw=0.75)
    )
    by = ymax + 0.06 * yr
    ax.plot([0, 0, 3, 3], [by - 0.025*yr, by, by, by - 0.025*yr], color="#222222", lw=0.85)
    ax.text(1.5, by + 0.015 * yr, f"IV vs I: P = {p41:.4f}", ha="center", va="bottom",
            fontsize=7.0, fontweight="bold", color="#B22222")

# Panel B: Quadruple-positive CD14+CD68+C1QB+ TAM fraction
ax_b = fig.add_subplot(gs[0, 1])
draw_grade_panel(ax_b, pat_ph, "CD14+CD68+C1QB+ TAM",
                 r"$\mathrm{CD14}^+\mathrm{CD68}^+\mathrm{C1QB}^+$ TAM (%)")

# Panel C: CN1 (35 um CD14+CD68+C1QB+ TAM Niche) expansion
ax_c = fig.add_subplot(gs[0, 2])
draw_grade_panel(ax_c, pat_cn, "CN1: CD14+CD68+C1QB+ TAM Niche",
                 r"CN1 ($\mathrm{CD14}^+\mathrm{CD68}^+$ TAM Niche, %)")

# Panel D: 0-150 um Spatial Pair Enrichment Curves (n = 64 patients, bootstrap 95% CI)
ax_d = fig.add_subplot(gs[0, 3])
bin_centers = np.array([12.5, 37.5, 62.5, 87.5, 112.5, 137.5])
homo_med, homo_lo, homo_hi = [], [], []
het_med, het_lo, het_hi = [], [], []
rng_b = np.random.default_rng(42)

for bi in range(6):
    hv = pcf_df[f"Homo_TAM_b{bi}"].dropna().values
    mv = pcf_df[f"Hetero_MG_b{bi}"].dropna().values
    homo_med.append(np.median(hv))
    het_med.append(np.median(mv))
    hb = [np.median(rng_b.choice(hv, len(hv), replace=True)) for _ in range(1000)]
    mb = [np.median(rng_b.choice(mv, len(mv), replace=True)) for _ in range(1000)]
    homo_lo.append(np.percentile(hb, 2.5)); homo_hi.append(np.percentile(hb, 97.5))
    het_lo.append(np.percentile(mb, 2.5));  het_hi.append(np.percentile(mb, 97.5))

ax_d.axhline(1.0, color="#64748B", linestyle="--", lw=1.0, label="Random expectation (1.0×)")
ax_d.fill_between(bin_centers, homo_lo, homo_hi, color="#DC2626", alpha=0.18)
ax_d.plot(bin_centers, homo_med, "-o", color="#DC2626", lw=2.2, ms=5.5,
          label=r"Homotypic TAM–TAM ($\mathrm{CD14}^+\mathrm{CD68}^+$)")
ax_d.fill_between(bin_centers, het_lo, het_hi, color="#7C3AED", alpha=0.18)
ax_d.plot(bin_centers, het_med, "-s", color="#7C3AED", lw=2.2, ms=5.2,
          label=r"Heterotypic TAM–MG ($\mathrm{TMEM119}^+$)")

ax_d.set_xlabel("Physical Distance from TAM Centroid (µm)", fontsize=8.2, fontweight="bold")
ax_d.set_ylabel("Spatial Pair Enrichment Ratio (n = 64)", fontsize=8.2, fontweight="bold")
ax_d.set_xticks([0, 25, 50, 75, 100, 125, 150])
ax_d.set_ylim(0.55, 2.85)
ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)
ax_d.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ax_d.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.8)
ax_d.annotate(
    "0–25 µm: 2.31× vs 0.81×\nPaired P = 2.07e-11",
    xy=(12.5, 2.31), xytext=(45, 1.98),
    fontsize=7.0, fontweight="bold", color="#B22222",
    arrowprops=dict(arrowstyle="->", color="#B22222", lw=0.9),
    bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5F0", edgecolor="#DC2626", lw=0.7)
)

top_tmp = os.path.join(SC_DIR, "_fig8_top_tmp.png")
fig.savefig(top_tmp, dpi=300, facecolor="white")
plt.close(fig)

# Compose Figure 8 = Top (In-House 72-Pat TMA A-D) + Bottom (External 106-Pat Karimi IMC E-G)
im_top = resize_to_w(Image.open(top_tmp).convert("RGB"), TARGET_W)
# Stamp A, B, C, D cleanly on top half
draw_t = ImageDraw.Draw(im_top)
f72 = get_font(72)
for ch, lx, ly in [("A", 28, 12), ("B", 880, 12), ("C", 1765, 12), ("D", 2645, 12)]:
    draw_t.text((lx, ly), ch, fill=(0, 0, 0), font=f72)

# Load Karimi IMC figure (FigS4) and cleanly restamp its A, B, C -> E, F, G
im_bot = resize_to_w(Image.open(os.path.join(MEGA_DIR, "FigS4_IMC_CD31_Perivascular_CD163_vs_P2RY12.png")).convert("RGB"), TARGET_W)
draw_b = ImageDraw.Draw(im_bot)
W_b, H_b = im_bot.size
# Check exact letter box positions of FigS4 (A top-left, B bottom-left, C bottom-right)
# White-out old A, B, C boxes and stamp crisp 72px E, F, G
# Inspecting FigS4 layout: A is at top-left (~0..110, 0..105), B is at mid-left (~0..110, ~0.52*H..0.58*H), C is at mid-right (~0.50*W..0.54*W, ~0.52*H..0.58*H)
# Wait: let's locate exact dark-pixel letter regions in FigS4 automatically or use exact coordinates from 40b!
# In 40b, FigS4 was 12x9.6 in (3600x2880 px) with A=(24,18), B=(24, 1510), C=(1825, 1510) approx. Let's inspect 40b coords precisely via whiteout+stamp!
# Even better: check pixel boxes cleanly
for bx0, by0, bx1, by1, new_ch, nx, ny in [
    (0,               0,               160,              185,              "E", 24,            18),
    (0,               int(H_b*0.516),  140,              int(H_b*0.568),   "F", 24,            int(H_b*0.520)),
    (int(W_b*0.455),  int(H_b*0.516),  int(W_b*0.515),   int(H_b*0.568),   "G", int(W_b*0.482),int(H_b*0.520)),
]:
    draw_b.rectangle([bx0, by0, bx1, by1], fill=(255, 255, 255))
    draw_b.text((nx, ny), new_ch, fill=(0, 0, 0), font=f72)

# Clean white gap between In-House TMA (A-D) and External IMC (E-G) without horizontal divider line
gap = 30
fig8 = Image.new("RGB", (TARGET_W, im_top.height + gap + im_bot.height), (255, 255, 255))
fig8.paste(im_top, (0, 0))
fig8.paste(im_bot, (0, im_top.height + gap))

fig8_png = os.path.join(MEGA_DIR, "Fig8_Nature_Mega.png")
fig8_pdf = os.path.join(MEGA_DIR, "Fig8_Nature_Mega.pdf")
fig8.save(fig8_png, dpi=(300, 300))
fig8.save(fig8_pdf, "PDF", resolution=300.0)
print(f"Saved Fig8_Nature_Mega ({fig8.width}x{fig8.height} px)")

# ==============================================================================
# PART 2: SPLIT EXISTING Fig6 -> LEAN Fig6 (Clinical A-I) + NEW FigS4 (drug2cell A-C)
# ==============================================================================
def patch_and_label(im, boxes, fsize=72):
    im = im.copy()
    dr = ImageDraw.Draw(im)
    f = get_font(fsize)
    W, H = im.size
    for x0, y0, x1, y1, lbl, lx, ly in boxes:
        dr.rectangle([int(x0*W), int(y0*H), int(x1*W), int(y1*H)], fill=(255, 255, 255))
        if lbl:
            dr.text((int(lx*W), int(ly*H)), lbl, fill=(0, 0, 0), font=f)
    return im

# Exact lossless crop of existing Fig6_Nature_Mega.png (which already has unified 72px A-I!)
# removing only the bottom drug2cell block (FigS9_drug2cell_Combined.png)
orig_f6 = Image.open(os.path.join(MEGA_DIR, "Fig6_Nature_Mega.png")).convert("RGB")
d2c_src = Image.open(os.path.join(RES_DIR, "05_liana_drug2cell", "FigS9_drug2cell_Combined.png")).convert("RGB")
d2c_h_at_f6w = int(round(d2c_src.height * (orig_f6.width / d2c_src.width)))
# Only crop if orig_f6 still includes the bottom drug2cell block
if orig_f6.height > d2c_h_at_f6w + 1500:
    cut_y = orig_f6.height - d2c_h_at_f6w - 45
    fig6_lean = orig_f6.crop((0, 0, orig_f6.width, cut_y))
    fig6_lean.save(os.path.join(MEGA_DIR, "Fig6_Nature_Mega.png"), dpi=(300, 300))
    fig6_lean.save(os.path.join(MEGA_DIR, "Fig6_Nature_Mega.pdf"), "PDF", resolution=300.0)
    print(f"Saved Lean Fig6_Nature_Mega ({fig6_lean.width}x{fig6_lean.height} px)")
else:
    print(f"Fig6_Nature_Mega already lean ({orig_f6.width}x{orig_f6.height} px)")

# Supplementary Figure S4: Exploratory drug2cell (relabeled A, B, C; keep Alpidem label 100% intact)
f_d2c = resize_to_w(d2c_src, TARGET_W)
f_d2c = patch_and_label(f_d2c, [
    (0.035, 0.008, 0.085, 0.072, "A", 0.044, 0.014),
    (0.475, 0.005, 0.515, 0.048, "B", 0.482, 0.012),
    (0.035, 0.545, 0.085, 0.615, "C", 0.044, 0.554),
], fsize=72)
f_d2c.save(os.path.join(MEGA_DIR, "FigS4_Exploratory_drug2cell.png"), dpi=(300, 300))
f_d2c.save(os.path.join(MEGA_DIR, "FigS4_Exploratory_drug2cell.pdf"), "PDF", resolution=300.0)
print(f"Saved FigS4_Exploratory_drug2cell ({f_d2c.width}x{f_d2c.height} px)")
