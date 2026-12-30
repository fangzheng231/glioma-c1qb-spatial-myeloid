#!/usr/bin/env python3
"""
17_combined_drug2cell_figure.py
Native unified publication-grade GridSpec figure combining:
  - Panel A: drug2cell differential vulnerability volcano (2,158 ChEMBL drugs, zero label overlap)
  - Panel B: Top 20 C1QB+ TAM-selective candidate drugs heatmap across 12 myeloid subtypes
  - Panel C: 4-column single-cell UMAP activity projections for lead actionable compounds
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.io as sio
import anndata as ad
import scanpy as sc
import drug2cell as d2c

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MYE_DIR  = os.path.join(BASE_DIR, "results", "02_myeloid", "py_export")
OUT_DIR  = os.path.join(BASE_DIR, "results", "05_liana_drug2cell")
D2C_CSV  = os.path.join(OUT_DIR, "drug2cell_C1QB_high_vs_low.csv")
SUB_CSV  = os.path.join(OUT_DIR, "drug2cell_by_myeloid_subtype.csv")
UMAP_CSV = os.path.join(MYE_DIR, "umap.csv")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.85,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

DRUGS_PANEL = [
    {"chembl": "CHEMBL4298211|PEGCETACOPLAN", "title": "Pegcetacoplan (C3)", "subtitle": "FDA-Approved; Rank #1 in C1QB_high TAMs"},
    {"chembl": "CHEMBL3813873|PEXIDARTINIB",  "title": "Pexidartinib (CSF1R/KIT)", "subtitle": "TAM-Depleting Kinase Inhibitor"},
    {"chembl": "CHEMBL1201182|TEMSIROLIMUS",  "title": "Temsirolimus (mTOR)", "subtitle": "Immunosuppressive TAM Reprogramming"},
    {"chembl": "CHEMBL54349|ALPIDEM",         "title": "Alpidem (TSPO)", "subtitle": "Top TAM vs. Microglia Selectivity (+0.82)"},
]

def clean_drug_label(name):
    return name.split("|", 1)[1].title() if "|" in name else name

print("Loading drug2cell tables & myeloid UMAP...")
df_c1qb = pd.read_csv(D2C_CSV)
df_sub  = pd.read_csv(SUB_CSV, index_col=0)
umap_df = pd.read_csv(UMAP_CSV)
umap_df = umap_df.set_index("barcode" if "barcode" in umap_df.columns else umap_df.columns[0])
u_cols = list(umap_df.columns[:2])

d2c_idx = df_c1qb.set_index("names")
custom_drugs = {
    item["chembl"]: [g.strip() for g in str(d2c_idx.loc[item["chembl"], "target_genes"]).split(",") if g.strip()]
    for item in DRUGS_PANEL
}

print("Scoring 4 lead drugs across 59,103 myeloid cells...")
X = sio.mmread(os.path.join(MYE_DIR, "counts.mtx")).T.tocsr().astype(np.float32)
with open(os.path.join(MYE_DIR, "genes.txt"), "r", encoding="utf-8") as f:
    genes = [l.strip() for l in f if l.strip()]
with open(os.path.join(MYE_DIR, "barcodes.txt"), "r", encoding="utf-8") as f:
    barcodes = [l.strip() for l in f if l.strip()]

adata = ad.AnnData(X=X)
adata.var_names = pd.Index(genes)
adata.obs_names = pd.Index(barcodes)
adata.var_names_make_unique()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
d2c.score(adata, targets=custom_drugs, use_raw=False)
drug_ad = adata.uns["drug2cell"]
umap_xy = umap_df.loc[drug_ad.obs_names, u_cols].values.astype(np.float32)

# ==============================================================================
# UNIFIED 2-ROW PUBLICATION GRIDSPEC (Top: A Volcano + B Heatmap; Bottom: C 4x UMAP)
# ==============================================================================
fig = plt.figure(figsize=(18.5, 12.0), facecolor="white")
outer = gridspec.GridSpec(
    2, 1, figure=fig, height_ratios=[1.38, 0.92], hspace=0.34,
    left=0.055, right=0.975, top=0.955, bottom=0.055
)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.0, 1.25], wspace=0.27)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[1], wspace=0.22)

# --- Panel A: Volcano ---
axA = fig.add_subplot(gs_top[0, 0])
df_plot = df_c1qb.copy()
hi_mask = (df_plot["delta_score"] > 0.05) & (df_plot["pvals_adj"] < 0.01)
lo_mask = (df_plot["delta_score"] < -0.05) & (df_plot["pvals_adj"] < 0.01)
ns_mask = ~(hi_mask | lo_mask)

axA.scatter(df_plot.loc[ns_mask, "delta_score"], df_plot.loc[ns_mask, "scores"],
            c="#CBD5E1", s=14, alpha=0.55, edgecolors="none", rasterized=True)
axA.scatter(df_plot.loc[lo_mask, "delta_score"], df_plot.loc[lo_mask, "scores"],
            c="#2563EB", s=22, alpha=0.75, edgecolors="none", label="Enriched in C1QB_low", rasterized=True)
axA.scatter(df_plot.loc[hi_mask, "delta_score"], df_plot.loc[hi_mask, "scores"],
            c="#DC2626", s=26, alpha=0.85, edgecolors="#7F1D1D", linewidths=0.3,
            label="Enriched in C1QB_high TAMs", rasterized=True)

axA.axvline(0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)
axA.axvline(-0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)
axA.axhline(0, color="#E5E7EB", linestyle="-", linewidth=0.8)

# Clean non-overlapping label positions
highlight_map = {
    "CHEMBL4298211|PEGCETACOPLAN": ("Pegcetacoplan (C3)", (-115, -3)),
    "CHEMBL1789843|BELIMUMAB": ("Belimumab (TNFSF13B)", (12, 4)),
    "CHEMBL65375|TIPIRACIL HYDROCHLORIDE": ("Tipiracil (TYMP)", (16, -6)),
    "CHEMBL1201575|EFALIZUMAB": ("Efalizumab (ITGAL/ITGB2)", (-122, 12)),
    "CHEMBL325041|BORTEZOMIB": ("Bortezomib (PSMB/HIF1A)", (-122, 4)),
    "CHEMBL1703|METFORMIN HYDROCHLORIDE": ("Metformin (OXPHOS)", (-115, -10)),
    "CHEMBL436|TOLRESTAT": ("Tolrestat (AKR1B1)", (12, -2)),
    "CHEMBL3813873|PEXIDARTINIB": ("Pexidartinib (CSF1R)", (12, 3)),
    "CHEMBL521686|OLAPARIB": ("Olaparib (PARP1/2)", (-98, -14)),
    "CHEMBL1743029|IBALIZUMAB": ("Ibalizumab (CD4)", (14, -7)),
    "CHEMBL54349|ALPIDEM": ("Alpidem (TSPO)", (12, -3)),
    "CHEMBL1201182|TEMSIROLIMUS": ("Temsirolimus (mTOR/FKBP1A)", (12, -8)),
}
for chembl_key, (lbl, (ox, oy)) in highlight_map.items():
    sub = df_plot[df_plot["names"] == chembl_key]
    if len(sub) == 0:
        continue
    row = sub.iloc[0]
    axA.scatter([row["delta_score"]], [row["scores"]], c="#991B1B", s=44,
                edgecolors="white", linewidths=0.8, zorder=5)
    axA.annotate(
        lbl, xy=(row["delta_score"], row["scores"]),
        xytext=(ox, oy), textcoords="offset points",
        fontsize=7.6, fontweight="bold", color="#111827",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82),
        arrowprops=dict(arrowstyle="-", color="#4B5563", lw=0.65)
    )

axA.set_xlabel("Mean Drug2Cell Score Difference (C1QB_high − C1QB_low)", fontsize=9.5, fontweight="bold")
axA.set_ylabel("Wilcoxon Rank-Sum Z-Score", fontsize=9.5, fontweight="bold")
axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.2)

# --- Panel B: Top 20 TAM-Selective Drugs Heatmap ---
axB = fig.add_subplot(gs_top[0, 1])
present_subs = [
    c for c in [
        "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
        "TAM_C1QB_Trans", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
        "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
    ] if c in df_sub.columns
]
top20 = df_sub.head(20).copy()
mat = top20[present_subs].copy()
mat.index = [clean_drug_label(n) for n in mat.index]
mat_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1) + 1e-8, axis=0)

sns.heatmap(
    mat_z, ax=axB, cmap="RdBu_r", center=0, vmin=-2.0, vmax=2.0,
    linewidths=0.35, linecolor="#F3F4F6",
    cbar_kws={"label": "Row Z-scored Drug2Cell", "shrink": 0.78, "pad": 0.02}
)
axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
axB.set_xlabel("")
axB.set_ylabel("")
axB.tick_params(axis="x", rotation=38, labelsize=8.0)
axB.tick_params(axis="y", rotation=0, labelsize=8.1)
for lbl in axB.get_xticklabels():
    if lbl.get_text().startswith("TAM_C1QB"):
        lbl.set_fontweight("bold")
        lbl.set_color("#B91C1C")
    elif lbl.get_text().startswith("Mg_"):
        lbl.set_color("#1D4ED8")

# --- Panel C: 4-Column Single-Cell UMAP Activity Strip ---
fig.text(0.055, 0.415, "C", fontsize=14, fontweight="bold", color="#111827")

cmap_bcs = LinearSegmentedColormap.from_list(
    "bcs_rose",
    ["#3B6EE8", "#8BA9F5", "#E8EEFC", "#F7F7F7", "#FBD0E0", "#EC6FA0", "#D12672"],
    N=256,
)

for i, item in enumerate(DRUGS_PANEL):
    ax = fig.add_subplot(gs_bot[0, i])
    key = item["chembl"]
    raw_vals = np.asarray(drug_ad[:, key].X).ravel().astype(np.float64)
    lo, hi = np.percentile(raw_vals, [1, 99])
    scaled = np.clip((raw_vals - lo) / (hi - lo + 1e-8), 0.0, 1.0)
    sp = float(np.median(scaled))
    if sp < 0.12:
        sp = float(np.mean(scaled))
    sp = float(np.clip(sp, 0.12, 0.75))
    norm = TwoSlopeNorm(vmin=0.0, vcenter=sp, vmax=1.0)

    order = np.argsort(scaled)
    sc_plot = ax.scatter(
        umap_xy[order, 0], umap_xy[order, 1],
        c=scaled[order], cmap=cmap_bcs, norm=norm,
        s=1.35, alpha=0.88, edgecolors="none", rasterized=True
    )
    ax.set_title(item["title"], fontsize=9.2, fontweight="bold", pad=4)
    ax.set_xlabel("UMAP 1", fontsize=8.2)
    if i == 0:
        ax.set_ylabel("UMAP 2", fontsize=8.2)
    else:
        ax.set_ylabel("")
    ax.tick_params(labelsize=7.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    cb = fig.colorbar(sc_plot, ax=ax, fraction=0.042, pad=0.02, shrink=0.78)
    cb.set_ticks([0.0, sp, 1.0])
    cb.set_ticklabels(["0", f"{sp:.2f}", "1"])
    cb.ax.tick_params(labelsize=7.2)
    cb.ax.set_title("D2C", fontsize=7.5, fontweight="bold", pad=3)

out_png = os.path.join(OUT_DIR, "FigS9_drug2cell_Combined.png")
out_pdf = os.path.join(OUT_DIR, "FigS9_drug2cell_Combined.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print(f"Saved native unified FigS9 to:\n  {out_png}\n  {out_pdf}")
