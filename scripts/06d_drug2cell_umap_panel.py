#!/usr/bin/env python3
"""
06d_drug2cell_umap_panel.py
Plot single-cell drug2cell UMAP activity maps (diverging Blue-White-Rose style)
for the 4 top clinically actionable C1QB+ TAM-selective drugs across 59,103 myeloid cells.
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
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MYE_DIR  = os.path.join(BASE_DIR, "results", "02_myeloid", "py_export")
OUT_DIR  = os.path.join(BASE_DIR, "results", "05_liana_drug2cell")
D2C_CSV  = os.path.join(OUT_DIR, "drug2cell_C1QB_high_vs_low.csv")
UMAP_CSV = os.path.join(MYE_DIR, "umap.csv")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

DRUGS_PANEL = [
    {
        "chembl": "CHEMBL4298211|PEGCETACOPLAN",
        "title": "PEGCETACOPLAN",
        "subtitle": "COMPLEMENT C3 INHIBITOR\n(FDA-APPROVED; RANK #1 IN C1QB_HIGH TAMs)",
    },
    {
        "chembl": "CHEMBL3813873|PEXIDARTINIB",
        "title": "PEXIDARTINIB",
        "subtitle": "CSF1R, KIT, FLT3 INHIBITOR\n(TAM-DEPLETING KINASE INHIBITOR)",
    },
    {
        "chembl": "CHEMBL1201182|TEMSIROLIMUS",
        "title": "TEMSIROLIMUS",
        "subtitle": "mTOR / FKBP1A INHIBITOR\n(IMMUNOSUPPRESSIVE TAM REPROGRAMMING)",
    },
    {
        "chembl": "CHEMBL54349|ALPIDEM",
        "title": "ALPIDEM",
        "subtitle": "TSPO LIGAND (TRANSLOCATOR PROTEIN)\n(TOP TAM vs HOMEOSTATIC MICROGLIA SELECTIVITY)",
    },
]


def main():
    print("Loading UMAP & target genes from drug2cell results...")
    umap_df = pd.read_csv(UMAP_CSV)
    # Identify UMAP coordinate columns flexibly
    if "barcode" in umap_df.columns:
        umap_df = umap_df.set_index("barcode")
    else:
        umap_df = umap_df.set_index(umap_df.columns[0])
    u_cols = list(umap_df.columns[:2])

    d2c_df = pd.read_csv(D2C_CSV).set_index("names")
    custom_drugs = {}
    for item in DRUGS_PANEL:
        key = item["chembl"]
        genes_str = str(d2c_df.loc[key, "target_genes"])
        custom_drugs[key] = [g.strip() for g in genes_str.split(",") if g.strip()]
        print(f"  {item['title']}: targets = {custom_drugs[key]}")

    print("Loading 59,103 myeloid counts...")
    X = sio.mmread(os.path.join(MYE_DIR, "counts.mtx")).T.tocsr().astype(np.float32)
    with open(os.path.join(MYE_DIR, "genes.txt"), "r", encoding="utf-8") as f:
        genes = [line.strip() for line in f if line.strip()]
    with open(os.path.join(MYE_DIR, "barcodes.txt"), "r", encoding="utf-8") as f:
        barcodes = [line.strip() for line in f if line.strip()]

    adata = ad.AnnData(X=X)
    adata.var_names = pd.Index(genes)
    adata.obs_names = pd.Index(barcodes)
    adata.var_names_make_unique()

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    print("Scoring 4 selected drugs with drug2cell...")
    d2c.score(adata, targets=custom_drugs, use_raw=False)
    drug_ad = adata.uns["drug2cell"]

    # Align UMAP coordinates
    umap_xy = umap_df.loc[drug_ad.obs_names, u_cols].values.astype(np.float32)

    # Custom diverging colormap matching Beyondcell/Nature Medicine aesthetic:
    # Royal Blue -> Pale Periwinkle -> Clean White -> Soft Pink -> Deep Magenta-Rose
    cmap_bcs = LinearSegmentedColormap.from_list(
        "bcs_rose",
        ["#3B6EE8", "#8BA9F5", "#E8EEFC", "#F7F7F7", "#FBD0E0", "#EC6FA0", "#D12672"],
        N=256,
    )

    fig, axes = plt.subplots(1, 4, figsize=(21, 5.4), facecolor="white")
    plt.subplots_adjust(left=0.035, right=0.975, top=0.80, bottom=0.16, wspace=0.28)

    for ax, item in zip(axes, DRUGS_PANEL):
        key = item["chembl"]
        raw_vals = np.asarray(drug_ad[:, key].X).ravel().astype(np.float64)

        # Robust min-max scaling to [0, 1] using 1st-99th percentile
        p01, p99 = np.percentile(raw_vals, [1, 99])
        scaled = np.clip((raw_vals - p01) / (p99 - p01 + 1e-8), 0.0, 1.0)
        # Switch point = median of scaled score (clamped cleanly within [0.15, 0.75] for visual balance)
        sw = float(np.median(scaled))
        if sw < 0.12:
            sw = float(np.mean(scaled))
        sw = float(np.clip(sw, 0.12, 0.75))

        norm = TwoSlopeNorm(vmin=0.0, vcenter=sw, vmax=1.0)

        # Plot cells ordered by distance from switch point so both high-pink and low-blue pop
        order = np.argsort(scaled)
        sc_plot = ax.scatter(
            umap_xy[order, 0],
            umap_xy[order, 1],
            c=scaled[order],
            cmap=cmap_bcs,
            norm=norm,
            s=1.4,
            alpha=0.88,
            edgecolors="none",
            rasterized=True,
        )

        # Clean axes matching reference style
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlabel("umap_1", fontsize=9.5, color="#111827")
        ax.set_ylabel("umap_2", fontsize=9.5, color="#111827")
        ax.tick_params(labelsize=8, colors="#374151")

        # Two-tier title: bold drug name + subtle mechanism subtitle
        ax.set_title(item["title"], fontsize=12, fontweight="bold", pad=26, color="#111827")
        ax.text(
            0.5, 1.02, item["subtitle"],
            transform=ax.transAxes, ha="center", va="bottom",
            fontsize=7.4, color="#374151", linespacing=1.25
        )
        # Switch point caption underneath x-axis
        ax.text(
            0.5, -0.20, f"Switch point = {sw:.2f}",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=8.2, color="#374151"
        )

        # Compact vertical colorbar with 0, switch point, 1 ticks
        cbar = fig.colorbar(sc_plot, ax=ax, fraction=0.042, pad=0.025, shrink=0.72)
        cbar.set_ticks([0.0, sw, 1.0])
        cbar.set_ticklabels(["0", f"{sw:.2f}", "1"])
        cbar.ax.tick_params(labelsize=7.5, length=2)
        cbar.ax.set_title("D2C", fontsize=8.5, fontweight="bold", pad=5)

    out_png = os.path.join(OUT_DIR, "Fig7B_drug2cell_UMAP.png")
    out_pdf = os.path.join(OUT_DIR, "Fig7B_drug2cell_UMAP.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved: {out_png}")


if __name__ == "__main__":
    main()
