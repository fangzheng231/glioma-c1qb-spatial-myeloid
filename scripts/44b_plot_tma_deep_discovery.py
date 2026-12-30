import os
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image, ImageDraw, ImageFont

OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_deep_discovery"
pdf = pd.read_csv(os.path.join(OUT_DIR, "tma_72pat_deep_discovery.csv"))

# Recompute exact K=3 immunotypes (deterministic seed=42)
X = StandardScaler().fit_transform(pdf[["CN1_pct", "CN2_pct", "CN3_pct", "CN4_pct"]])
km3 = KMeans(n_clusters=3, random_state=42, n_init=20).fit(X)
pdf["Immunotype_raw"] = km3.labels_
# Map deterministically by dominant CN
meds = pdf.groupby("Immunotype_raw")[["CN1_pct", "CN2_pct", "CN4_pct"]].median()
id_mono = int(meds["CN1_pct"].idxmax())
id_mg   = int(meds["CN2_pct"].idxmax())
id_base = [i for i in range(3) if i not in (id_mono, id_mg)][0]
imap = {
    id_base: "Type I: Quiescent\nBaseline (CN4)",
    id_mg:   "Type II: Microglia\nDominant (CN2)",
    id_mono: "Type III: Monocyte\nTAM Niche (CN1/3)",
}
pdf["Immunotype"] = pdf["Immunotype_raw"].map(imap)

plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 1.0

fig = plt.figure(figsize=(12.2, 9.2), dpi=300, facecolor="white")
gs = gridspec.GridSpec(
    2, 2, figure=fig, left=0.075, right=0.965, top=0.935, bottom=0.085,
    wspace=0.28, hspace=0.34
)

# ==============================================================================
# PANEL A: Single-Cell C1QB Protein Intensity in CN1 vs CN2 (46-Patient Paired)
# ==============================================================================
ax_a = fig.add_subplot(gs[0, 0])
sub_a = pdf.dropna(subset=["C1QB_CN1", "C1QB_CN2"]).copy()
_, p_c1q = stats.wilcoxon(sub_a["C1QB_CN1"], sub_a["C1QB_CN2"])
_, p_dap = stats.wilcoxon(sub_a["DAPI50_CN1"], sub_a["DAPI50_CN2"])
n_gt = int((sub_a["C1QB_CN1"] > sub_a["C1QB_CN2"]).sum())

data_a = [sub_a["C1QB_CN2"].values, sub_a["C1QB_CN1"].values]
cols_a = ["#7C3AED", "#DC2626"]
vp = ax_a.violinplot(data_a, positions=[0, 1], widths=0.52, showextrema=False)
for bi, body in enumerate(vp["bodies"]):
    body.set_facecolor(cols_a[bi]); body.set_edgecolor("none"); body.set_alpha(0.22)
for _, r in sub_a.iterrows():
    lcol = "#DC2626" if r["C1QB_CN1"] > r["C1QB_CN2"] else "#94A3B8"
    ax_a.plot([0, 1], [r["C1QB_CN2"], r["C1QB_CN1"]], color=lcol, alpha=0.28, lw=0.85, zorder=1)
bp = ax_a.boxplot(
    data_a, positions=[0, 1], widths=0.24, patch_artist=True, showfliers=False,
    medianprops=dict(color="#111111", lw=2.0),
    whiskerprops=dict(color="#333333", lw=1.0),
    capprops=dict(color="#333333", lw=1.0),
)
for bi, patch in enumerate(bp["boxes"]):
    patch.set_facecolor(cols_a[bi]); patch.set_alpha(0.60); patch.set_edgecolor("#222222"); patch.set_lw(0.9)
rng = np.random.default_rng(42)
for gi, vals in enumerate(data_a):
    ax_a.scatter(gi + rng.uniform(-0.06, 0.06, len(vals)), vals, s=18, color=cols_a[gi],
                 edgecolor="#222222", lw=0.45, alpha=0.88, zorder=4)

ax_a.set_xticks([0, 1])
ax_a.set_xticklabels(["CN2: TMEM119⁺\nMicroglia Niche", "CN1: CD14⁺CD68⁺\nTAM Niche"], fontsize=9.0, fontweight="bold")
# Avoid unicode superscript tofu in Arial -> use mathtext!
ax_a.set_xticklabels([r"CN2: $\mathrm{TMEM119}^+$" + "\nMicroglia Niche",
                      r"CN1: $\mathrm{CD14}^+\mathrm{CD68}^+$" + "\nTAM Niche"], fontsize=9.0, fontweight="bold")
ax_a.set_ylabel("Single-Cell C1QB Protein Intensity (a.u.)", fontsize=9.2, fontweight="bold")
ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
ax_a.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ymin, ymax = ax_a.get_ylim(); yr = ymax - ymin
ax_a.set_ylim(ymin - 0.04*yr, ymax + 0.30*yr)
by = ymax + 0.05*yr
ax_a.plot([0, 0, 1, 1], [by - 0.025*yr, by, by, by - 0.025*yr], color="#222222", lw=1.0)
ax_a.text(0.5, by + 0.015*yr, f"+48.4%  |  {n_gt}/{len(sub_a)} patients CN1 > CN2\nPaired Wilcoxon P = {p_c1q:.2e}",
          ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#B22222")
ax_a.text(0.98, 0.04, f"QC: 50 µm DAPI cellularity\nCN1 vs CN2 P = {p_dap:.2f} (NS)",
          transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.4, color="#334155",
          bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.7))

# ==============================================================================
# PANEL B: Origin of CD68+ Phagocytic Cells across WHO I-IV (n = 72)
# ==============================================================================
ax_b = fig.add_subplot(gs[0, 1])
grades = ["I", "II", "III", "IV"]
x = np.arange(4)
w = 0.34
cd14_meds = [pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_CD14"].median() for g in grades]
tmem_meds = [pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_TMEM"].median() for g in grades]
cd14_lo = [cd14_meds[i] - pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_CD14"].quantile(0.25) for i, g in enumerate(grades)]
cd14_hi = [pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_CD14"].quantile(0.75) - cd14_meds[i] for i, g in enumerate(grades)]
tmem_lo = [tmem_meds[i] - pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_TMEM"].quantile(0.25) for i, g in enumerate(grades)]
tmem_hi = [pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_TMEM"].quantile(0.75) - tmem_meds[i] for i, g in enumerate(grades)]

b1 = ax_b.bar(x - w/2, cd14_meds, width=w, color="#E15759", alpha=0.85, edgecolor="#222222", lw=0.9,
              yerr=[cd14_lo, cd14_hi], capsize=3, error_kw=dict(lw=0.9, color="#222222"),
              label=r"$\mathrm{CD14}^+$ Monocyte-Derived Origin")
b2 = ax_b.bar(x + w/2, tmem_meds, width=w, color="#7C3AED", alpha=0.85, edgecolor="#222222", lw=0.9,
              yerr=[tmem_lo, tmem_hi], capsize=3, error_kw=dict(lw=0.9, color="#222222"),
              label=r"Pure $\mathrm{TMEM119}^+$ Resident MG Origin")

for i in range(4):
    ax_b.text(x[i] - w/2, cd14_meds[i] + cd14_hi[i] + 2.5, f"{cd14_meds[i]:.1f}%",
              ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#B22222")
    ax_b.text(x[i] + w/2, tmem_meds[i] + tmem_hi[i] + 2.5, f"{tmem_meds[i]:.1f}%",
              ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#5B21B6")

ax_b.set_xticks(x)
ax_b.set_xticklabels(["WHO I\n(n=16)", "WHO II\n(n=18)", "WHO III\n(n=19)", "WHO IV\n(n=19)"], fontsize=8.8, fontweight="bold")
ax_b.set_ylabel(r"Share of All $\mathrm{CD68}^+$ Phagocytic Cells (%, IQR)", fontsize=9.0, fontweight="bold")
ax_b.set_ylim(0, 122)
ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
ax_b.grid(axis="y", linestyle=":", alpha=0.35, color="#888888")
ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.8)
_, kw_cd14 = stats.kruskal(*[pdf.loc[pdf["WHO_grade"] == g, "CD68_share_from_CD14"] for g in grades])
ax_b.text(0.98, 0.96, f"CD14+ Share KW P = {kw_cd14:.4f}\nWHO IV: 88.3% vs 2.4%",
          transform=ax_b.transAxes, ha="right", va="top", fontsize=7.8, fontweight="bold", color="#B22222",
          bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF5F0", edgecolor="#D95F02", lw=0.75))

# ==============================================================================
# PANEL C: 35 um Physical Contact Adjacency Matrix log2(Observed / Expected)
# ==============================================================================
ax_c = fig.add_subplot(gs[1, 0])
# Exact matrix computed across all 659,784 cells in 44a
log2_oe = np.array([
    [ 0.607, -1.882, -1.036, -5.191],
    [-1.882,  0.699, -0.947, -2.515],
    [-1.036, -0.947,  1.012, -1.145],
    [-5.191, -2.515, -1.145,  0.412],
])
cn_names = ["CN1: TAM\n(CD14+CD68+)", "CN2: MG\n(TMEM119+)", "CN3: Trans.\n(Buffer)", "CN4: Base\n(Quiescent)"]
im_c = ax_c.imshow(log2_oe, cmap="RdBu_r", vmin=-3.5, vmax=1.5, aspect="equal")
for i in range(4):
    for j in range(4):
        v = log2_oe[i, j]
        txt_col = "white" if (v < -1.7 or v > 0.75) else "#111111"
        ax_c.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=9.5, fontweight="bold", color=txt_col)
ax_c.set_xticks(range(4)); ax_c.set_yticks(range(4))
ax_c.set_xticklabels(cn_names, fontsize=8.0, fontweight="bold")
ax_c.set_yticklabels(cn_names, fontsize=8.0, fontweight="bold")
ax_c.set_xlabel("35 µm Physical Contact Adjacency: log2(Obs / Exp)", fontsize=8.8, fontweight="bold", labelpad=6)
cbar = fig.colorbar(im_c, ax=ax_c, fraction=0.046, pad=0.04, shrink=0.88)
cbar.set_label("log2(Obs / Exp)", fontsize=8.2, fontweight="bold")
cbar.ax.tick_params(labelsize=7.8)

# ==============================================================================
# PANEL D: Unsupervised Spatial Immunotypes x WHO Grade + Spatial Shannon Entropy
# ==============================================================================
ax_d = fig.add_subplot(gs[1, 1])
order_it = ["Type I: Quiescent\nBaseline (CN4)", "Type II: Microglia\nDominant (CN2)", "Type III: Monocyte\nTAM Niche (CN1/3)"]
ct = pd.crosstab(pdf["WHO_grade"], pdf["Immunotype"]).reindex(index=grades, columns=order_it, fill_value=0)
ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
chi2, p_chi, _, _ = stats.chi2_contingency(ct)

it_cols = ["#94A3B8", "#7C3AED", "#DC2626"]
bottom = np.zeros(4)
for ci, it_name in enumerate(order_it):
    vals = ct_pct[it_name].values
    ax_d.bar(x, vals, width=0.56, bottom=bottom, color=it_cols[ci], alpha=0.86,
             edgecolor="#222222", lw=0.85, label=it_name.replace("\n", " "))
    for gi in range(4):
        if vals[gi] >= 12:
            ax_d.text(x[gi], bottom[gi] + vals[gi]/2, f"{vals[gi]:.0f}%",
                      ha="center", va="center", fontsize=8.0, fontweight="bold",
                      color="white" if ci > 0 else "#111111")
    bottom += vals

# Overlay Spatial Shannon Entropy line on twin y-axis!
ax_d2 = ax_d.twinx()
ent_meds = [pdf.loc[pdf["WHO_grade"] == g, "CN_Shannon_Entropy"].median() for g in grades]
_, kw_ent = stats.kruskal(*[pdf.loc[pdf["WHO_grade"] == g, "CN_Shannon_Entropy"] for g in grades])
rho_ent, p_ent = stats.spearmanr(pdf["Grade_num"], pdf["CN_Shannon_Entropy"])
ax_d2.plot(x, ent_meds, "-D", color="#F59E0B", markeredgecolor="#111111", lw=2.3, ms=6.5,
           label="Spatial Shannon Entropy (bits)")
ax_d2.set_ylabel("Median Spatial Shannon Entropy (bits)", fontsize=8.8, fontweight="bold", color="#B45309")
ax_d2.tick_params(axis="y", colors="#B45309", labelsize=8.2)
ax_d2.set_ylim(0.5, 2.05)
ax_d2.spines["top"].set_visible(False)

ax_d.set_xticks(x)
ax_d.set_xticklabels(["WHO I\n(n=16)", "WHO II\n(n=18)", "WHO III\n(n=19)", "WHO IV\n(n=19)"], fontsize=8.8, fontweight="bold")
ax_d.set_ylabel("Patient Spatial Immunotype Share (%)", fontsize=9.0, fontweight="bold")
ax_d.set_ylim(0, 134)
ax_d.spines["top"].set_visible(False)

# Combined legend + stats
h1, l1 = ax_d.get_legend_handles_labels()
h2, l2 = ax_d2.get_legend_handles_labels()
ax_d.legend(h1 + h2, l1 + l2, loc="upper left", ncol=2, frameon=True, facecolor="white",
            edgecolor="#CBD5E1", fontsize=6.8, columnspacing=0.8)
ax_d.text(0.98, 0.77, f"Immunotype × Grade: P = {p_chi:.4f}\nEntropy: KW P = {kw_ent:.3f}, ρ = {rho_ent:+.2f}",
          transform=ax_d.transAxes, ha="right", va="top", fontsize=7.3, fontweight="bold", color="#111111",
          bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFFBEB", edgecolor="#F59E0B", lw=0.75))

out_png = os.path.join(OUT_DIR, "Explore_TMA_7color_DeepDiscovery.png")
out_pdf = os.path.join(OUT_DIR, "Explore_TMA_7color_DeepDiscovery.pdf")
fig.savefig(out_png, dpi=300, facecolor="white")
plt.close(fig)

# Stamp crisp 72px bold Arial letters A-D
im = Image.open(out_png).convert("RGB")
draw = ImageDraw.Draw(im)
try:
    font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", 72)
except Exception:
    font = ImageFont.load_default()
for ch, lx, ly in [("A", 28, 22), ("B", 1815, 22), ("C", 28, 1390), ("D", 1815, 1390)]:
    draw.text((lx, ly), ch, fill=(0, 0, 0), font=font)
im.save(out_png, dpi=(300, 300))
im.save(out_pdf, "PDF", resolution=300.0)
print(f"Saved Exploratory Deep Discovery Figure: {out_png} ({im.width}x{im.height} px)")
