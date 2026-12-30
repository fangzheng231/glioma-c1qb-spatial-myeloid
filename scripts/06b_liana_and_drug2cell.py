#!/usr/bin/env python3
"""
06b_liana_and_drug2cell.py
1. LIANA Multi-Algorithm Consensus Cell-Cell Communication (GBM TME, 13 cell types)
2. drug2cell Single-Cell Targeted Drug Prioritization (59,103 Myeloid cells, ChEMBL)

CPU-only, Windows 64-bit, 32 GB RAM safe.
"""

import os
import gc
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

import scanpy as sc
import anndata as ad
import liana as li
import drug2cell as d2c

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "results", "05_liana_drug2cell")
TME_DIR  = os.path.join(OUT_DIR, "tme_export")
MYE_DIR  = os.path.join(BASE_DIR, "results", "02_myeloid", "py_export")
MYE_MAP  = os.path.join(OUT_DIR, "myeloid_subtypes_map.csv")
os.makedirs(OUT_DIR, exist_ok=True)

sc.settings.verbosity = 0

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.8,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load_mtx_as_adata(mtx_dir, meta_csv=None):
    """Load MatrixMarket (genes x cells) into AnnData (cells x genes) as float32 CSR."""
    mtx_path = os.path.join(mtx_dir, "counts.mtx")
    genes_path = os.path.join(mtx_dir, "genes.txt")
    barcodes_path = os.path.join(mtx_dir, "barcodes.txt")

    X = sio.mmread(mtx_path).T.tocsr().astype(np.float32)
    with open(genes_path, "r", encoding="utf-8") as f:
        genes = [line.strip() for line in f if line.strip()]
    with open(barcodes_path, "r", encoding="utf-8") as f:
        barcodes = [line.strip() for line in f if line.strip()]

    adata = ad.AnnData(X=X)
    adata.var_names = pd.Index(genes)
    adata.obs_names = pd.Index(barcodes)
    adata.var_names_make_unique()

    if meta_csv is None:
        meta_csv = os.path.join(mtx_dir, "metadata.csv")
    meta = pd.read_csv(meta_csv)
    if "barcode" in meta.columns:
        meta = meta.set_index("barcode")
    meta = meta.loc[adata.obs_names]
    adata.obs = meta
    return adata


# ==============================================================================
# PART 1: LIANA CONSENSUS CELL-CELL COMMUNICATION IN GBM TME
# ==============================================================================
def run_liana_tme():
    print("\n" + "=" * 70)
    print("PART 1: LIANA Consensus Cell-Cell Communication (GBM TME)")
    print("=" * 70)

    adata = load_mtx_as_adata(TME_DIR)
    print(f"Loaded GBM TME AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
    print(adata.obs["tme_celltype"].value_counts().to_string())

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.obs["tme_celltype"] = pd.Categorical(adata.obs["tme_celltype"])

    print("Running LIANA rank_aggregate (consensus resource, 5 algorithms, 100 perms)...")
    li.mt.rank_aggregate(
        adata,
        groupby="tme_celltype",
        resource_name="consensus",
        expr_prop=0.10,
        min_cells=20,
        n_perms=100,
        use_raw=False,
        verbose=True,
        inplace=True,
    )

    liana_res = adata.uns["liana_res"].copy()
    liana_res["lr_pair"] = liana_res["ligand_complex"] + " -> " + liana_res["receptor_complex"]
    liana_res["neg_log10_spec"] = -np.log10(np.clip(liana_res["specificity_rank"].values, 1e-6, 1.0))
    liana_res["neg_log10_mag"]  = -np.log10(np.clip(liana_res["magnitude_rank"].values, 1e-6, 1.0))
    out_csv = os.path.join(OUT_DIR, "LIANA_GBM_TME_consensus.csv")
    liana_res.to_csv(out_csv, index=False)
    print(f"Saved LIANA consensus table ({len(liana_res)} interactions): {out_csv}")

    # Print top interactions from C1QB+ TAMs
    c1qb_tams = ["TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67"]
    sig = liana_res[(liana_res["specificity_rank"] < 0.05) & (liana_res["magnitude_rank"] < 0.05)]
    print(f"Total high-confidence consensus interactions (spec<0.05 & mag<0.05): {len(sig)}")

    out_c1qb = sig[sig["source"].isin(c1qb_tams) & (~sig["target"].isin(c1qb_tams))].sort_values(
        ["magnitude_rank", "specificity_rank"]
    )
    print("\nTop 20 Outgoing Consensus L-R from C1QB+ TAMs -> Other TME cells:")
    print(out_c1qb[["source", "target", "lr_pair", "magnitude_rank", "specificity_rank", "lr_means"]].head(20).to_string(index=False))

    in_c1qb = sig[(~sig["source"].isin(c1qb_tams)) & sig["target"].isin(c1qb_tams)].sort_values(
        ["magnitude_rank", "specificity_rank"]
    )
    print("\nTop 15 Incoming Consensus L-R to C1QB+ TAMs from TME:")
    print(in_c1qb[["source", "target", "lr_pair", "magnitude_rank", "specificity_rank", "lr_means"]].head(15).to_string(index=False))

    # Plot Fig 6: Publication-grade LIANA multi-panel figure
    plot_liana_figure(liana_res, c1qb_tams)

    del adata
    gc.collect()
    return liana_res


def plot_liana_figure(liana_res, c1qb_tams):
    sig = liana_res[(liana_res["specificity_rank"] < 0.05) & (liana_res["magnitude_rank"] < 0.05)].copy()

    cell_order = [
        "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67",
        "Mg_Homeostatic", "Mono_VCAN_VEGFA", "Neu_FCGR3B",
        "T_NK", "Glioma", "Endothelial", "Pericyte_SMC", "Oligodendrocyte"
    ]
    present = [c for c in cell_order if c in liana_res["source"].unique()]

    # Count matrix
    cnt_mat = pd.crosstab(sig["source"], sig["target"]).reindex(index=present, columns=present, fill_value=0)

    # Select top outgoing L-R pairs from C1QB+ TAMs -> key TME targets
    key_targets = ["T_NK", "Glioma", "Endothelial", "Pericyte_SMC", "Neu_FCGR3B"]
    sub_out = liana_res[
        liana_res["source"].isin(["TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE"]) &
        liana_res["target"].isin(key_targets) &
        (liana_res["magnitude_rank"] < 0.05)
    ].copy()

    # Pick top 22 distinct biologically informative L-R pairs ranked by best magnitude_rank
    top_lr_out = (
        sub_out.groupby("lr_pair")["magnitude_rank"].min()
        .sort_values().head(22).index.tolist()
    )
    # Collapse across C1QB+ TAM sources by taking strongest (min magnitude_rank) per (target, lr_pair)
    out_agg = (
        sub_out[sub_out["lr_pair"].isin(top_lr_out)]
        .sort_values("magnitude_rank")
        .groupby(["target", "lr_pair"], as_index=False)
        .first()
    )

    # Incoming to C1QB+ TAMs from key TME sources
    sub_in = liana_res[
        liana_res["source"].isin(["Glioma", "Endothelial", "Pericyte_SMC", "T_NK", "Neu_FCGR3B"]) &
        liana_res["target"].isin(["TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE"]) &
        (liana_res["magnitude_rank"] < 0.05)
    ].copy()
    top_lr_in = (
        sub_in.groupby("lr_pair")["magnitude_rank"].min()
        .sort_values().head(18).index.tolist()
    )
    in_agg = (
        sub_in[sub_in["lr_pair"].isin(top_lr_in)]
        .sort_values("magnitude_rank")
        .groupby(["source", "lr_pair"], as_index=False)
        .first()
    )

    fig = plt.figure(figsize=(19, 9.2), facecolor="white")
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.15, 1.0, 1.0], wspace=0.45,
                           left=0.09, right=0.97, top=0.88, bottom=0.16)

    # --- Panel A: Interaction Count Heatmap ---
    axA = fig.add_subplot(gs[0, 0])
    sns.heatmap(
        cnt_mat, ax=axA, cmap="YlOrRd", annot=True, fmt="d",
        annot_kws={"size": 7.5}, linewidths=0.4, linecolor="#F3F4F6",
        cbar_kws={"label": "Consensus L-R Pairs (p < 0.05)", "shrink": 0.72}
    )
    axA.set_title("A. GBM TME Consensus Signaling Network\n(LIANA 5-Method Rank Aggregate)",
                  fontsize=11, fontweight="bold", pad=10)
    axA.set_xlabel("Receiver (Target Cell Type)", fontsize=9.5, fontweight="bold")
    axA.set_ylabel("Sender (Source Cell Type)", fontsize=9.5, fontweight="bold")
    axA.tick_params(axis="x", rotation=45, labelsize=8)
    axA.tick_params(axis="y", rotation=0, labelsize=8)
    for lbl in axA.get_yticklabels() + axA.get_xticklabels():
        if lbl.get_text().startswith("TAM_C1QB"):
            lbl.set_fontweight("bold")
            lbl.set_color("#B91C1C")

    # --- Panel B: Outgoing from C1QB+ TAMs -> TME Targets ---
    axB = fig.add_subplot(gs[0, 1])
    x_map = {t: i for i, t in enumerate(key_targets)}
    y_map = {lr: i for i, lr in enumerate(top_lr_out[::-1])}
    xs = [x_map[t] for t in out_agg["target"]]
    ys = [y_map[lr] for lr in out_agg["lr_pair"]]
    sizes = np.clip(out_agg["neg_log10_spec"].values * 42 + 25, 25, 220)
    colors = out_agg["neg_log10_mag"].values
    scB = axB.scatter(xs, ys, s=sizes, c=colors, cmap="RdYlBu_r",
                      edgecolors="#111827", linewidths=0.55, zorder=3)
    axB.set_xticks(range(len(key_targets)))
    axB.set_xticklabels(key_targets, rotation=35, ha="right", fontsize=8.5, fontweight="bold")
    axB.set_yticks(range(len(top_lr_out)))
    axB.set_yticklabels(top_lr_out[::-1], fontsize=8)
    axB.set_xlim(-0.6, len(key_targets) - 0.4)
    axB.set_ylim(-0.7, len(top_lr_out) - 0.3)
    axB.grid(True, linestyle=":", alpha=0.45, zorder=0)
    axB.set_title("B. Outgoing Axes from C1QB+ TAMs\n(to T/NK, Glioma, Vascular & Neutrophils)",
                  fontsize=10.5, fontweight="bold", pad=10)
    axB.set_xlabel("Target Cell Type", fontsize=9.5, fontweight="bold")
    cbB = fig.colorbar(scB, ax=axB, fraction=0.045, pad=0.03, shrink=0.55)
    cbB.set_label("-log10(Magnitude Rank)", fontsize=8)
    cbB.ax.tick_params(labelsize=7.5)

    # --- Panel C: Incoming to C1QB+ TAMs from TME Sources ---
    axC = fig.add_subplot(gs[0, 2])
    in_sources = ["Glioma", "Endothelial", "Pericyte_SMC", "T_NK", "Neu_FCGR3B"]
    x_map_in = {s_: i for i, s_ in enumerate(in_sources)}
    y_map_in = {lr: i for i, lr in enumerate(top_lr_in[::-1])}
    xs_in = [x_map_in[s_] for s_ in in_agg["source"]]
    ys_in = [y_map_in[lr] for lr in in_agg["lr_pair"]]
    sizes_in = np.clip(in_agg["neg_log10_spec"].values * 42 + 25, 25, 220)
    colors_in = in_agg["neg_log10_mag"].values
    scC = axC.scatter(xs_in, ys_in, s=sizes_in, c=colors_in, cmap="viridis",
                      edgecolors="#111827", linewidths=0.55, zorder=3)
    axC.set_xticks(range(len(in_sources)))
    axC.set_xticklabels(in_sources, rotation=35, ha="right", fontsize=8.5, fontweight="bold")
    axC.set_yticks(range(len(top_lr_in)))
    axC.set_yticklabels(top_lr_in[::-1], fontsize=8)
    axC.set_xlim(-0.6, len(in_sources) - 0.4)
    axC.set_ylim(-0.7, len(top_lr_in) - 0.3)
    axC.grid(True, linestyle=":", alpha=0.45, zorder=0)
    axC.set_title("C. Incoming TME Signals to C1QB+ TAMs\n(Recruitment & Polarization Drivers)",
                  fontsize=10.5, fontweight="bold", pad=10)
    axC.set_xlabel("Source Cell Type", fontsize=9.5, fontweight="bold")
    cbC = fig.colorbar(scC, ax=axC, fraction=0.045, pad=0.03, shrink=0.55)
    cbC.set_label("-log10(Magnitude Rank)", fontsize=8)
    cbC.ax.tick_params(labelsize=7.5)

    fig.suptitle("Multi-Algorithm Consensus Cell-Cell Communication of C1QB+ TAMs in Glioblastoma (LIANA)",
                 fontsize=13.5, fontweight="bold", y=0.96, color="#111827")

    out_png = os.path.join(OUT_DIR, "Fig6_LIANA_TME_Crosstalk.png")
    out_pdf = os.path.join(OUT_DIR, "Fig6_LIANA_TME_Crosstalk.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved LIANA figure: {out_png}")


# ==============================================================================
# PART 2: SINGLE-CELL drug2cell TARGETED DRUG PRIORITIZATION (59,103 MYELOID)
# ==============================================================================
def run_drug2cell_myeloid():
    print("\n" + "=" * 70)
    print("PART 2: Single-Cell drug2cell Drug Prioritization (Myeloid Atlas)")
    print("=" * 70)

    adata = load_mtx_as_adata(MYE_DIR, meta_csv=MYE_MAP)
    print(f"Loaded Myeloid AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
    print(adata.obs["C1QB_status"].value_counts().to_string())

    # Filter genes expressed in >= 20 cells for speed & memory efficiency
    sc.pp.filter_genes(adata, min_cells=20)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    print("Running drug2cell.score() with ChEMBL curated drug-target database...")
    d2c.score(adata, use_raw=False)
    drug_adata = adata.uns["drug2cell"].copy()
    print(f"drug2cell scored {drug_adata.n_vars} ChEMBL drugs across {drug_adata.n_obs} myeloid cells!")

    # 1. Differential drug vulnerability: C1QB_high vs C1QB_low (within tumor: LGG+ndGBM+rGBM)
    tumor_mask = drug_adata.obs["Condition"].isin(["LGG", "ndGBM", "rGBM"]).values
    drug_tumor = drug_adata[tumor_mask, :].copy()
    drug_tumor.obs["C1QB_status"] = pd.Categorical(drug_tumor.obs["C1QB_status"])

    sc.tl.rank_genes_groups(
        drug_tumor, groupby="C1QB_status", groups=["C1QB_high"],
        reference="C1QB_low", method="wilcoxon", pts=True
    )
    df_c1qb_drugs = sc.get.rank_genes_groups_df(drug_tumor, group="C1QB_high")
    # Attach mean drug score in C1QB_high vs C1QB_low and target genes
    X_hi = drug_tumor[drug_tumor.obs["C1QB_status"] == "C1QB_high", :].X
    X_lo = drug_tumor[drug_tumor.obs["C1QB_status"] == "C1QB_low", :].X
    mean_hi = np.asarray(X_hi.mean(axis=0)).ravel()
    mean_lo = np.asarray(X_lo.mean(axis=0)).ravel()
    mean_map = pd.DataFrame({
        "names": drug_tumor.var_names,
        "mean_C1QB_high": mean_hi,
        "mean_C1QB_low": mean_lo,
        "delta_score": mean_hi - mean_lo,
    })
    if "genes" in drug_tumor.var.columns:
        mean_map["target_genes"] = drug_tumor.var["genes"].astype(str).values
    df_c1qb_drugs = df_c1qb_drugs.merge(mean_map, on="names", how="left")
    df_c1qb_drugs = df_c1qb_drugs.sort_values(["scores", "delta_score"], ascending=[False, False])
    out_c1qb_csv = os.path.join(OUT_DIR, "drug2cell_C1QB_high_vs_low.csv")
    df_c1qb_drugs.to_csv(out_c1qb_csv, index=False)
    print(f"Saved C1QB_high vs C1QB_low drug ranking: {out_c1qb_csv}")
    print("\nTop 25 drugs selectively enriched in C1QB_high tumor myeloid cells:")
    cols_show = [c for c in ["names", "scores", "delta_score", "pvals_adj", "mean_C1QB_high", "mean_C1QB_low", "target_genes"] if c in df_c1qb_drugs.columns]
    print(df_c1qb_drugs[cols_show].head(25).to_string(index=False))

    # 2. Subtype-level mean drug scores across key myeloid subtypes (all 59,103 cells)
    sub_order = [
        "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
        "TAM_C1QB_Trans", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
        "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
    ]
    present_subs = [s_ for s_ in sub_order if s_ in drug_adata.obs["cell_subtype"].unique()]

    # Compute mean drug score per subtype
    sub_means = {}
    for st in present_subs:
        m = (drug_adata.obs["cell_subtype"] == st).values
        sub_means[st] = np.asarray(drug_adata[m, :].X.mean(axis=0)).ravel()
    df_sub = pd.DataFrame(sub_means, index=drug_adata.var_names)
    # Selectivity index: mean across C1QB+ TAMs minus mean across homeostatic microglia
    tam_cols = [c for c in ["TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67"] if c in df_sub.columns]
    mg_cols  = [c for c in ["Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2"] if c in df_sub.columns]
    df_sub["mean_C1QB_TAM"] = df_sub[tam_cols].mean(axis=1)
    df_sub["mean_Homeo_Mg"] = df_sub[mg_cols].mean(axis=1)
    df_sub["TAM_vs_Mg_selectivity"] = df_sub["mean_C1QB_TAM"] - df_sub["mean_Homeo_Mg"]
    if "genes" in drug_adata.var.columns:
        df_sub["target_genes"] = drug_adata.var["genes"].astype(str).values
    df_sub = df_sub.sort_values("TAM_vs_Mg_selectivity", ascending=False)
    out_sub_csv = os.path.join(OUT_DIR, "drug2cell_by_myeloid_subtype.csv")
    df_sub.to_csv(out_sub_csv)
    print(f"\nSaved subtype-level drug matrix: {out_sub_csv}")
    print("\nTop 20 drugs with highest C1QB+ TAM vs Homeostatic Microglia selectivity:")
    print(df_sub[["mean_C1QB_TAM", "mean_Homeo_Mg", "TAM_vs_Mg_selectivity"]].head(20).to_string())

    # Plot Fig 7: Publication-grade drug2cell figure
    plot_drug2cell_figure(df_c1qb_drugs, df_sub, present_subs, adata)

    del adata, drug_adata, drug_tumor
    gc.collect()


def clean_drug_label(name):
    """Shorten ChEMBL drug label 'CHEMBLxxx|DRUGNAME' -> 'DRUGNAME'."""
    if "|" in name:
        return name.split("|", 1)[1].title()
    return name


def plot_drug2cell_figure(df_c1qb, df_sub, present_subs, adata_expr):
    fig = plt.figure(figsize=(18.5, 9.0), facecolor="white")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.0, 1.35], wspace=0.34,
                           left=0.06, right=0.97, top=0.88, bottom=0.17)

    # --- Panel A: Differential Drug Vulnerability (C1QB_high vs C1QB_low) ---
    axA = fig.add_subplot(gs[0, 0])
    df_plot = df_c1qb.copy()
    df_plot["neg_log10_p"] = -np.log10(np.clip(df_plot["pvals_adj"].values, 1e-300, 1.0))
    # Cap y for clean visual scale
    df_plot["y_plot"] = np.clip(df_plot["neg_log10_p"].values, 0, 300)
    df_plot["short_name"] = [clean_drug_label(n) for n in df_plot["names"]]

    # Color categories
    hi_mask = (df_plot["delta_score"] > 0.05) & (df_plot["pvals_adj"] < 0.01)
    lo_mask = (df_plot["delta_score"] < -0.05) & (df_plot["pvals_adj"] < 0.01)
    ns_mask = ~(hi_mask | lo_mask)

    axA.scatter(df_plot.loc[ns_mask, "delta_score"], df_plot.loc[ns_mask, "y_plot"],
                c="#CBD5E1", s=14, alpha=0.6, edgecolors="none", rasterized=True)
    axA.scatter(df_plot.loc[lo_mask, "delta_score"], df_plot.loc[lo_mask, "y_plot"],
                c="#2563EB", s=22, alpha=0.75, edgecolors="none", label="Enriched in C1QB_low", rasterized=True)
    axA.scatter(df_plot.loc[hi_mask, "delta_score"], df_plot.loc[hi_mask, "y_plot"],
                c="#DC2626", s=26, alpha=0.85, edgecolors="#7F1D1D", linewidths=0.3,
                label="Enriched in C1QB_high TAMs", rasterized=True)

    axA.axvline(0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)
    axA.axvline(-0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)

    # Label top 14 drugs by delta_score among significant C1QB_high hits
    top_label = df_plot[hi_mask].sort_values("delta_score", ascending=False).head(14)
    offsets = [(6, 4), (6, -8), (-55, 6), (6, 8), (6, -10), (8, 2), (-60, -8),
               (6, 5), (6, -7), (-50, 8), (6, 4), (6, -9), (6, 6), (-50, -6)]
    for idx_i, (_, row) in enumerate(top_label.iterrows()):
        ox, oy = offsets[idx_i % len(offsets)]
        axA.annotate(
            row["short_name"],
            xy=(row["delta_score"], row["y_plot"]),
            xytext=(ox, oy), textcoords="offset points",
            fontsize=7.8, fontweight="bold", color="#111827",
            arrowprops=dict(arrowstyle="-", color="#6B7280", lw=0.6)
        )

    axA.set_xlabel("Mean Drug2Cell Score Difference (C1QB_high - C1QB_low)", fontsize=9.5, fontweight="bold")
    axA.set_ylabel("-log10(Adjusted P-value, capped at 300)", fontsize=9.5, fontweight="bold")
    axA.set_title("A. Single-Cell Drug Vulnerability in Tumor Myeloid Cells\n(drug2cell ChEMBL Screen, C1QB_high vs C1QB_low)",
                  fontsize=11, fontweight="bold", pad=10)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.2)

    # --- Panel B: Subtype-Selective Drug Heatmap (Top 24 C1QB+ TAM-Selective Drugs) ---
    axB = fig.add_subplot(gs[0, 1])
    top24 = df_sub.head(24).copy()
    mat = top24[present_subs].copy()
    mat.index = [clean_drug_label(n) for n in mat.index]
    # Row Z-score to highlight subtype selectivity cleanly
    mat_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1) + 1e-8, axis=0)

    sns.heatmap(
        mat_z, ax=axB, cmap="RdBu_r", center=0, vmin=-2.0, vmax=2.0,
        linewidths=0.35, linecolor="#F3F4F6",
        cbar_kws={"label": "Row Z-scored Drug2Cell Score", "shrink": 0.72}
    )
    axB.set_title("B. Top 24 C1QB+ TAM-Selective Candidate Drugs across Myeloid Subtypes\n(High Activity in C1QB+ TAMs vs Low Activity in Homeostatic Microglia)",
                  fontsize=10.5, fontweight="bold", pad=10)
    axB.set_xlabel("Myeloid Subtype (3-Cohort Atlas, n = 59,103)", fontsize=9.5, fontweight="bold")
    axB.set_ylabel("ChEMBL Candidate Drug", fontsize=9.5, fontweight="bold")
    axB.tick_params(axis="x", rotation=40, labelsize=8.2)
    axB.tick_params(axis="y", rotation=0, labelsize=8.2)
    for lbl in axB.get_xticklabels():
        if lbl.get_text().startswith("TAM_C1QB"):
            lbl.set_fontweight("bold")
            lbl.set_color("#B91C1C")
        elif lbl.get_text().startswith("Mg_"):
            lbl.set_color("#1D4ED8")

    fig.suptitle("Single-Cell Drug Repurposing Targeting C1QB+ Tumor-Associated Macrophages (drug2cell)",
                 fontsize=13.5, fontweight="bold", y=0.96, color="#111827")

    out_png = os.path.join(OUT_DIR, "Fig7_drug2cell_C1QB_TAM_Therapeutics.png")
    out_pdf = os.path.join(OUT_DIR, "Fig7_drug2cell_C1QB_TAM_Therapeutics.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved drug2cell figure: {out_png}")


def main():
    run_liana_tme()
    run_drug2cell_myeloid()
    print("\nALL LIANA + drug2cell ANALYSES COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
