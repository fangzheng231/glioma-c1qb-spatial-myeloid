#!/usr/bin/env python3
"""
05_spatial_spatrack.py
SpaTrack Spatial Trajectory & Least Action Path (LAP) Analysis
on GSE237183 Paired GBM Visium Core/Necrotic Slices (zh881t1, zh916t1, zh1007nec).

CPU-only, Windows 64-bit, 32 GB RAM safe.
"""

import os
import sys
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import entropy, spearmanr
from scipy.signal import savgol_filter
from statsmodels.stats.multitest import multipletests
from pygam import LinearGAM, s

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

import scanpy as sc
import spaTrack as spt

# ------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------
BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
SP_DIR = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")
RCTD_CSV = os.path.join(BASE_DIR, "results", "04_spatial", "GSE237183_8slices_spots_RCTD.csv")
OUT_DIR = os.path.join(BASE_DIR, "results", "04_spatial", "spatrack")
os.makedirs(OUT_DIR, exist_ok=True)

SLICES = [
    {"slice": "zh881t1", "patient": "ZH881", "label": "ZH881 Core (zh881t1)", "res": 0.45},
    {"slice": "zh916t1", "patient": "ZH916", "label": "ZH916 Core (zh916t1)", "res": 0.45},
    {"slice": "zh1007nec", "patient": "ZH1007", "label": "ZH1007 Necrotic Core (zh1007nec)", "res": 0.50},
]

KEY_GENES = [
    "MBP", "PLP1", "P2RY12", "CX3CR1",
    "C1QA", "C1QB", "C1QC", "CD163", "TREM2", "APOE",
    "SPP1", "VEGFA", "LDHA", "HILPDA", "FN1", "COL4A1"
]

CURVE_GENES = ["MBP", "C1QB", "CD163", "APOE", "SPP1", "VEGFA"]
CURVE_COLORS = {
    "MBP": "#2B6CB0",      # Border/Myelin blue
    "C1QB": "#C53030",     # Complement crimson
    "CD163": "#DD6B20",    # Perivascular/M2 TAM orange
    "APOE": "#805AD5",     # Lipid-associated TAM purple
    "SPP1": "#2F855A",     # SPP1+ TAM emerald
    "VEGFA": "#1A202C",    # Hypoxic/Necrotic charcoal
}

NICHE_PALETTE = [
    "#3B82F6",  # blue
    "#10B981",  # emerald
    "#F59E0B",  # amber
    "#EF4444",  # red
    "#8B5CF6",  # violet
    "#EC4899",  # pink
    "#06B6D4",  # cyan
    "#84CC16",  # lime
    "#6366F1",  # indigo
]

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

sc.settings.verbosity = 0


def get_dense_expr(adata, gene):
    """Safely extract 1D float array of expression for a gene."""
    if gene not in adata.var_names:
        return np.zeros(adata.n_obs, dtype=np.float32)
    x = adata[:, gene].X
    if sp.issparse(x):
        return np.asarray(x.toarray()).ravel().astype(np.float32)
    return np.asarray(x).ravel().astype(np.float32)


def compute_spot_entropy(adata):
    """Compute per-spot Shannon entropy on positive log-normalized expression (sparse-safe)."""
    X = adata.X
    ent = np.zeros(adata.n_obs, dtype=np.float64)
    if sp.issparse(X):
        X = X.tocsr()
        for i in range(adata.n_obs):
            row = X.getrow(i).data
            row = row[row > 0]
            ent[i] = entropy(row) if len(row) > 1 else 0.0
    else:
        for i in range(adata.n_obs):
            row = X[i]
            row = row[row > 0]
            ent[i] = entropy(row) if len(row) > 1 else 0.0
    return ent


def annotate_spatial_niches(adata):
    """
    Objectively annotate Leiden spatial domains using RCTD weights and canonical markers.
    Returns (cluster_labels_dict, summary_df).
    """
    rctd_cols = [
        "Mg_Homeostatic", "Oligodendrocyte", "Glioma", "Endothelial",
        "Pericyte_SMC", "TAM_C1QB_total", "TAM_C1QB_CD163", "TAM_C1QB_SPP1",
        "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "T_NK", "Neu_FCGR3B"
    ]
    df_meta = adata.obs[["leiden"] + [c for c in rctd_cols if c in adata.obs.columns]].copy()
    for g in ["C1QB", "SPP1", "VEGFA", "CD163", "MBP", "P2RY12", "PECAM1"]:
        df_meta[f"g_{g}"] = get_dense_expr(adata, g)

    summary = df_meta.groupby("leiden", observed=False).mean(numeric_only=True)
    summary["n_spots"] = df_meta.groupby("leiden", observed=False).size()

    # Z-score key niche axes across clusters for objective assignment
    axes = pd.DataFrame(index=summary.index)
    for col in ["Oligodendrocyte", "Mg_Homeostatic", "TAM_C1QB_total",
                "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "Mono_VCAN_VEGFA",
                "Endothelial", "Pericyte_SMC", "Glioma",
                "g_C1QB", "g_SPP1", "g_VEGFA", "g_MBP"]:
        if col in summary.columns:
            std = summary[col].std()
            axes[col] = (summary[col] - summary[col].mean()) / (std if std > 1e-8 else 1.0)
        else:
            axes[col] = 0.0

    # Composite biological niche scores per Leiden cluster
    niche_scores = pd.DataFrame(index=summary.index)
    niche_scores["Border_Mg_Oligo"] = axes["Oligodendrocyte"] + axes["Mg_Homeostatic"] + axes["g_MBP"] - 0.5 * axes["g_VEGFA"]
    niche_scores["Hypoxic_Necrotic"] = 1.2 * axes["g_VEGFA"] + axes["Mono_VCAN_VEGFA"] + 0.6 * axes["g_SPP1"]
    niche_scores["C1QB_TAM_Core"] = 1.2 * axes["TAM_C1QB_total"] + 1.2 * axes["g_C1QB"] + 0.5 * axes["TAM_C1QB_SPP1"]
    niche_scores["Vascular_C1QB"] = axes["Endothelial"] + axes["Pericyte_SMC"] + 0.8 * axes["TAM_C1QB_CD163"]
    niche_scores["Glioma_Cellular"] = 1.2 * axes["Glioma"] - 0.5 * axes["g_VEGFA"] - 0.5 * axes["Oligodendrocyte"]

    used_names = {}
    cluster_to_name = {}
    # Assign in priority order of strongest biological distinction
    remaining = list(summary.index)
    priority_niches = ["Border_Mg_Oligo", "Hypoxic_Necrotic", "C1QB_TAM_Core", "Vascular_C1QB"]

    for niche in priority_niches:
        if not remaining:
            break
        best_cl = niche_scores.loc[remaining, niche].idxmax()
        cluster_to_name[best_cl] = niche
        used_names[niche] = 1
        remaining.remove(best_cl)

    # Label any remaining clusters by their top score with numeric suffix
    for cl in remaining:
        top_niche = niche_scores.loc[cl].idxmax()
        cnt = used_names.get(top_niche, 0) + 1
        used_names[top_niche] = cnt
        cluster_to_name[cl] = f"{top_niche}_{cnt}" if cnt > 1 else top_niche

    summary["niche_label"] = [cluster_to_name[c] for c in summary.index]
    summary["border_score"] = niche_scores["Border_Mg_Oligo"]
    summary["c1qb_core_score"] = niche_scores["C1QB_TAM_Core"]
    summary["hypoxia_score"] = niche_scores["Hypoxic_Necrotic"]

    return cluster_to_name, summary


def find_spatial_medoid_idx(coords, candidate_mask):
    """Return integer index into coords of the spot closest to the centroid of candidate_mask."""
    idxs = np.where(candidate_mask)[0]
    sub = coords[idxs]
    centroid = sub.mean(axis=0)
    dists = np.linalg.norm(sub - centroid, axis=1)
    return int(idxs[np.argmin(dists)])


def fit_dynamic_genes_gam(sub_adata, genes_to_test):
    """
    Fit LinearGAM + Spearman correlation along LAP pseudotime (ptime).
    Fast, single-threaded, Windows-safe, zero pandas 2.3 incompatibility.
    """
    ptime = sub_adata.obs["ptime"].values.astype(np.float64)
    X_pt = ptime.reshape(-1, 1)
    grid_x = np.linspace(ptime.min(), ptime.max(), 100).reshape(-1, 1)

    rows = []
    for g in genes_to_test:
        if g not in sub_adata.var_names:
            continue
        y = get_dense_expr(sub_adata, g).astype(np.float64)
        prop = float((y > 0).mean())
        if prop < 0.05 or np.std(y) < 1e-6:
            continue
        rho, sp_p = spearmanr(ptime, y)
        try:
            gam = LinearGAM(s(0, n_splines=6, lam=10.0)).fit(X_pt, y)
            y_pred = gam.predict(X_pt)
            ss_res = np.sum((y - y_pred) ** 2)
            ss_tot = np.sum((y - y.mean()) ** 2)
            r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 1e-8 else 0.0
            gam_p = float(gam.statistics_["p_values"][0])
            curve = gam.predict(grid_x)
            peak_pt = float(grid_x[np.argmax(curve), 0])
            trend = "increase" if curve[-1] >= curve[0] else "decrease"
        except Exception:
            r2, gam_p, peak_pt, trend = 0.0, 1.0, 0.5, "flat"

        rows.append({
            "gene": g,
            "exp_prop": prop,
            "spearman_rho": float(rho) if np.isfinite(rho) else 0.0,
            "spearman_p": float(sp_p) if np.isfinite(sp_p) else 1.0,
            "gam_r2": r2,
            "gam_p": gam_p,
            "peak_ptime": peak_pt,
            "trend": trend,
        })

    df = pd.DataFrame(rows)
    if len(df) > 0:
        df["gam_fdr"] = multipletests(df["gam_p"].fillna(1.0).values, method="fdr_bh")[1]
        df["spearman_fdr"] = multipletests(df["spearman_p"].fillna(1.0).values, method="fdr_bh")[1]
        df = df.sort_values(["gam_r2", "gam_fdr"], ascending=[False, True]).reset_index(drop=True)
    return df


def run_spatrack_for_slice(slice_cfg, rctd_df):
    sl = slice_cfg["slice"]
    print(f"\n{'='*65}\nRunning SpaTrack on {sl} ({slice_cfg['label']})\n{'='*65}")

    h5_path = os.path.join(SP_DIR, sl, "filtered_feature_bc_matrix.h5")
    adata = sc.read_10x_h5(h5_path)
    adata.var_names_make_unique()

    # Align to exact QC'd spots & RCTD deconvolution table
    sl_rctd = rctd_df[rctd_df["slice"] == sl].copy().set_index("barcode")
    common_bc = [bc for bc in sl_rctd.index if bc in adata.obs_names]
    adata = adata[common_bc, :].copy()
    sl_rctd = sl_rctd.loc[common_bc]

    # Attach spatial coordinates & RCTD weights
    coords = sl_rctd[["x_um", "y_um"]].values.astype(np.float64)
    adata.obsm["X_spatial"] = coords
    adata.obsm["spatial"] = coords
    for col in sl_rctd.columns:
        if col not in ["x_um", "y_um", "slice", "patient", "region"]:
            adata.obs[col] = sl_rctd[col].values

    # Preprocessing (official SpaTrack workflow)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # HVG + PCA + Leiden spatial domains
    sc.pp.highly_variable_genes(adata, n_top_genes=3000)
    sc.tl.pca(adata, n_comps=30, svd_solver="arpack", random_state=42)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=42)
    sc.tl.leiden(adata, resolution=slice_cfg["res"], random_state=42)

    # Objective biological annotation of spatial niches
    cl_map, niche_summary = annotate_spatial_niches(adata)
    adata.obs["cluster"] = pd.Categorical([cl_map[c] for c in adata.obs["leiden"]])
    print("Spatial niches identified:")
    print(niche_summary[["n_spots", "niche_label", "Oligodendrocyte", "Mg_Homeostatic",
                         "TAM_C1QB_total", "g_C1QB", "g_SPP1", "g_VEGFA"]].to_string())

    # Transcriptomic entropy per spot
    adata.obs["entropy"] = compute_spot_entropy(adata)
    ent_order = adata.obs.groupby("cluster", observed=False)["entropy"].mean().sort_values(ascending=False)
    print("Cluster mean transcriptomic entropy:\n", ent_order.round(4).to_string())

    # Save niche annotation summary
    niche_summary_out = niche_summary.copy()
    niche_summary_out["slice"] = sl
    niche_summary_out["mean_entropy"] = [
        float(adata.obs.loc[adata.obs["leiden"] == c, "entropy"].mean()) for c in niche_summary.index
    ]
    niche_summary_out.to_csv(os.path.join(OUT_DIR, f"niche_summary_{sl}.csv"))

    # Select objective Start Cells: spatial core of Border_Mg_Oligo niche
    start_cluster = "Border_Mg_Oligo"
    start_mask = (adata.obs["cluster"] == start_cluster).values
    start_medoid_idx = find_spatial_medoid_idx(coords, start_mask)
    start_point = coords[start_medoid_idx].tolist()

    start_cells = spt.set_start_cells(
        adata,
        select_way="coordinates",
        cell_type=start_cluster,
        start_point=start_point,
        n_neigh=min(30, int(start_mask.sum())),
    )
    print(f"Start cluster: {start_cluster} | n_start_cells={len(start_cells)} | medoid={np.round(start_point, 1)}")

    # 1. Optimal Transport transition matrix (gene expression 0.6 + spatial 0.4)
    print("Computing SpaTrack Optimal Transport transition matrix...")
    adata.obsp["trans"] = spt.get_ot_matrix(
        adata, data_type="spatial", alpha1=0.6, alpha2=0.4, random_state=42, n_pcs=30
    )

    # 2. Spatial Pseudotime
    print("Computing SpaTrack spatial pseudotime...")
    adata.obs["ptime"] = spt.get_ptime(adata, start_cells)
    # Normalize ptime to [0, 1] for cross-slice comparability
    pt = adata.obs["ptime"].values.astype(np.float64)
    adata.obs["ptime_norm"] = (pt - pt.min()) / (pt.max() - pt.min() + 1e-12)

    # 3. Spatial Velocity Field (streamlines grid)
    print("Computing SpaTrack velocity streamlines...")
    adata.uns["E_grid"], adata.uns["V_grid"] = spt.get_velocity(
        adata, basis="spatial", n_neigh_pos=50
    )

    # 4. VectorField & Least Action Path (LAP) from Border_Mg_Oligo -> C1QB_TAM_Core / Hypoxic_Necrotic
    print("Constructing VectorField and Least Action Path (LAP)...")
    VecFld = spt.VectorField(adata, basis="spatial")
    sc.pp.neighbors(adata, use_rep="X_spatial", key_added="X_spatial", n_neighbors=50)

    # Objective LAP target: highest combined (C1QB+ TAM core / hypoxic niche & high ptime)
    target_candidates = adata.obs["cluster"].isin(["C1QB_TAM_Core", "Hypoxic_Necrotic"]).values
    if target_candidates.sum() < 10:
        target_candidates = adata.obs["ptime_norm"].values >= np.quantile(adata.obs["ptime_norm"].values, 0.85)
    # Among target cluster spots, pick medoid of top 30% ptime spots for a crisp terminal anchor
    pt_thresh = np.quantile(adata.obs["ptime_norm"].values[target_candidates], 0.70)
    end_mask = target_candidates & (adata.obs["ptime_norm"].values >= pt_thresh)
    end_medoid_idx = find_spatial_medoid_idx(coords, end_mask)
    end_cluster = str(adata.obs["cluster"].iloc[end_medoid_idx])
    print(f"LAP Start: {start_cluster} (idx={start_medoid_idx}) -> LAP Target: {end_cluster} (idx={end_medoid_idx})")

    lap = spt.least_action(
        adata,
        init_cells=adata.obs_names[start_medoid_idx],
        target_cells=adata.obs_names[end_medoid_idx],
        vecfld=VecFld,
        basis="spatial",
        adj_key="X_spatial_distances",
        EM_steps=5,
        n_points=20,
    )

    # Map spots around the LAP corridor
    LAP_ptime, LAP_nbrs = spt.map_cell_to_LAP(adata, basis="spatial", cell_neighbors=60)
    sub_adata = adata[LAP_nbrs, :].copy()
    sub_adata.obs["ptime"] = LAP_ptime
    sub_adata = sub_adata[np.argsort(sub_adata.obs["ptime"].values), :].copy()
    print(f"LAP corridor spots mapped: {sub_adata.n_obs} / {adata.n_obs}")

    # 5. Dynamic genes along LAP pseudotime (key genes + top 500 HVGs)
    hvg_list = adata.var_names[adata.var["highly_variable"]].tolist()[:500]
    genes_to_test = list(dict.fromkeys(KEY_GENES + hvg_list))
    print(f"Fitting GAM models for {len(genes_to_test)} genes along LAP pseudotime...")
    df_dyn = fit_dynamic_genes_gam(sub_adata, genes_to_test)
    df_dyn["slice"] = sl
    df_dyn.to_csv(os.path.join(OUT_DIR, f"SpaTrack_LAP_dynamic_genes_{sl}.csv"), index=False)

    # Print key genes summary
    key_df = df_dyn[df_dyn["gene"].isin(KEY_GENES)].sort_values("spearman_rho", ascending=False)
    print("Key genes along LAP pseudotime:")
    print(key_df[["gene", "spearman_rho", "gam_r2", "gam_fdr", "peak_ptime", "trend"]].to_string(index=False))

    # Global correlation between spatial ptime and C1QB / TAM_C1QB_total / VEGFA / SPP1 / Mg_Homeostatic
    corr_stats = {"slice": sl, "patient": slice_cfg["patient"], "n_spots": int(adata.n_obs),
                  "n_lap_spots": int(sub_adata.n_obs), "start_niche": start_cluster, "end_niche": end_cluster}
    for feat, vals in [
        ("C1QB", get_dense_expr(adata, "C1QB")),
        ("SPP1", get_dense_expr(adata, "SPP1")),
        ("VEGFA", get_dense_expr(adata, "VEGFA")),
        ("CD163", get_dense_expr(adata, "CD163")),
        ("MBP", get_dense_expr(adata, "MBP")),
        ("TAM_C1QB_total", adata.obs["TAM_C1QB_total"].values),
        ("Mg_Homeostatic", adata.obs["Mg_Homeostatic"].values),
    ]:
        r, p = spearmanr(adata.obs["ptime_norm"].values, vals)
        corr_stats[f"rho_ptime_{feat}"] = float(r) if np.isfinite(r) else 0.0
        corr_stats[f"p_ptime_{feat}"] = float(p) if np.isfinite(p) else 1.0

    # Save spot-level ptime table
    spot_out = pd.DataFrame({
        "barcode": adata.obs_names,
        "slice": sl,
        "x_um": coords[:, 0],
        "y_um": coords[:, 1],
        "niche": adata.obs["cluster"].astype(str).values,
        "entropy": adata.obs["entropy"].values,
        "ptime_raw": adata.obs["ptime"].values,
        "ptime_norm": adata.obs["ptime_norm"].values,
        "C1QB": get_dense_expr(adata, "C1QB"),
        "SPP1": get_dense_expr(adata, "SPP1"),
        "VEGFA": get_dense_expr(adata, "VEGFA"),
        "TAM_C1QB_total": adata.obs["TAM_C1QB_total"].values,
        "Mg_Homeostatic": adata.obs["Mg_Homeostatic"].values,
        "in_LAP": adata.obs_names.isin(sub_adata.obs_names),
    })
    spot_out.to_csv(os.path.join(OUT_DIR, f"SpaTrack_spots_{sl}.csv"), index=False)

    return {
        "slice": sl,
        "label": slice_cfg["label"],
        "adata": adata,
        "sub_adata": sub_adata,
        "lap_points": adata.uns["LAP_spatial"]["prediction"][0],
        "df_dyn": df_dyn,
        "corr_stats": corr_stats,
        "start_medoid": coords[start_medoid_idx],
        "end_medoid": coords[end_medoid_idx],
    }


def make_main_spatrack_figure(results):
    """
    Create 3-row x 4-column publication figure:
      Col 1: Spatial Niches + SpaTrack Velocity Streamlines
      Col 2: Spatial Pseudotime (ptime) + Least Action Path (LAP)
      Col 3: Spatial C1QB Expression + LAP Corridor
      Col 4: Smoothed GAM Gene Dynamics along LAP Pseudotime
    """
    fig = plt.figure(figsize=(20, 14.5), facecolor="white")
    gs = gridspec.GridSpec(3, 4, figure=fig, wspace=0.28, hspace=0.34,
                           left=0.04, right=0.97, top=0.93, bottom=0.06)

    col_titles = [
        "Spatial Niches & SpaTrack Velocity Field",
        "Spatial Pseudotime & Least Action Path (LAP)",
        "C1QB Spatial Expression along LAP",
        "Dynamic Gene Cascade along LAP Pseudotime"
    ]

    for row_idx, res in enumerate(results):
        adata = res["adata"]
        sub_adata = res["sub_adata"]
        coords = adata.obsm["X_spatial"]
        E_grid = adata.uns["E_grid"]
        V_grid = adata.uns["V_grid"]
        lap_pts = res["lap_points"]

        niches = list(adata.obs["cluster"].cat.categories)
        niche_colors = {n: NICHE_PALETTE[i % len(NICHE_PALETTE)] for i, n in enumerate(niches)}
        # Consistent biological coloring
        fixed_colors = {
            "Border_Mg_Oligo": "#3B82F6",
            "Glioma_Cellular": "#CBD5E1",
            "Glioma_Cellular_2": "#94A3B8",
            "Vascular_C1QB": "#F59E0B",
            "C1QB_TAM_Core": "#DC2626",
            "Hypoxic_Necrotic": "#7C3AED",
        }
        for n in niches:
            if n in fixed_colors:
                niche_colors[n] = fixed_colors[n]

        spot_s = 14 if adata.n_obs > 2000 else 28

        # ---------------- COL 1: Spatial Niches + Streamlines ----------------
        ax1 = fig.add_subplot(gs[row_idx, 0])
        for n in niches:
            mask = (adata.obs["cluster"] == n).values
            ax1.scatter(coords[mask, 0], coords[mask, 1], c=niche_colors[n],
                        s=spot_s, alpha=0.82, edgecolors="none", label=n, rasterized=True)
        ax1.streamplot(
            E_grid[0], E_grid[1], V_grid[0], V_grid[1],
            density=1.15, color="#111827", linewidth=1.35, arrowsize=1.0
        )
        ax1.set_aspect("equal", adjustable="datalim")
        ax1.set_xticks([])
        ax1.set_yticks([])
        for sp_side in ax1.spines.values():
            sp_side.set_visible(False)
        ax1.set_ylabel(res["label"], fontsize=11, fontweight="bold", color="#111827")
        if row_idx == 0:
            ax1.set_title(col_titles[0], fontsize=11.5, fontweight="bold", pad=10)
        ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.88,
                   edgecolor="#E5E7EB", fontsize=7.2, markerscale=1.3, handletextpad=0.3,
                   borderpad=0.3, labelspacing=0.25)

        # ---------------- COL 2: Pseudotime + LAP ----------------
        ax2 = fig.add_subplot(gs[row_idx, 1])
        sc2 = ax2.scatter(coords[:, 0], coords[:, 1], c=adata.obs["ptime_norm"].values,
                          cmap="RdYlBu_r", s=spot_s, alpha=0.90, edgecolors="none",
                          vmin=0, vmax=1, rasterized=True)
        # LAP curve with outline
        ax2.plot(lap_pts[:, 0], lap_pts[:, 1], color="white", linewidth=5.2, zorder=8)
        ax2.plot(lap_pts[:, 0], lap_pts[:, 1], color="#111827", linewidth=3.0, zorder=9)
        ax2.scatter(lap_pts[0, 0], lap_pts[0, 1], c="#2563EB", s=95, edgecolors="white",
                    linewidths=1.5, zorder=10, label="Start (Border)")
        ax2.scatter(lap_pts[-1, 0], lap_pts[-1, 1], c="#DC2626", s=110, marker="*",
                    edgecolors="white", linewidths=1.0, zorder=10, label="Target (Core)")
        # Direction arrowheads along LAP
        for k in [len(lap_pts) // 3, (2 * len(lap_pts)) // 3]:
            dx = lap_pts[k + 1, 0] - lap_pts[k, 0]
            dy = lap_pts[k + 1, 1] - lap_pts[k, 1]
            ax2.annotate("", xy=(lap_pts[k + 1, 0], lap_pts[k + 1, 1]),
                         xytext=(lap_pts[k, 0], lap_pts[k, 1]),
                         arrowprops=dict(arrowstyle="-|>", color="#111827", lw=2.2, mutation_scale=14),
                         zorder=11)
        ax2.set_aspect("equal", adjustable="datalim")
        ax2.set_xticks([])
        ax2.set_yticks([])
        for sp_side in ax2.spines.values():
            sp_side.set_visible(False)
        if row_idx == 0:
            ax2.set_title(col_titles[1], fontsize=11.5, fontweight="bold", pad=10)
        cb2 = fig.colorbar(sc2, ax=ax2, fraction=0.036, pad=0.02, shrink=0.72)
        cb2.set_label("SpaTrack ptime", fontsize=8)
        cb2.ax.tick_params(labelsize=7.5)
        ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.88,
                   edgecolor="#E5E7EB", fontsize=7.5, handletextpad=0.3)

        # ---------------- COL 3: C1QB Spatial + LAP Corridor ----------------
        ax3 = fig.add_subplot(gs[row_idx, 2])
        c1qb_expr = get_dense_expr(adata, "C1QB")
        vmax_c1qb = np.quantile(c1qb_expr[c1qb_expr > 0], 0.96) if (c1qb_expr > 0).any() else 3.0
        # Background spots muted, LAP corridor highlighted
        in_lap = adata.obs_names.isin(sub_adata.obs_names)
        ax3.scatter(coords[~in_lap, 0], coords[~in_lap, 1], c=c1qb_expr[~in_lap],
                    cmap="Reds", s=spot_s * 0.85, alpha=0.28, edgecolors="none",
                    vmin=0, vmax=vmax_c1qb, rasterized=True)
        sc3 = ax3.scatter(coords[in_lap, 0], coords[in_lap, 1], c=c1qb_expr[in_lap],
                          cmap="Reds", s=spot_s * 1.15, alpha=0.95, edgecolors="#111827",
                          linewidths=0.18, vmin=0, vmax=vmax_c1qb, rasterized=True)
        ax3.plot(lap_pts[:, 0], lap_pts[:, 1], color="#111827", linestyle="--", linewidth=1.8, zorder=9)
        ax3.set_aspect("equal", adjustable="datalim")
        ax3.set_xticks([])
        ax3.set_yticks([])
        for sp_side in ax3.spines.values():
            sp_side.set_visible(False)
        rho_c1qb = res["corr_stats"]["rho_ptime_C1QB"]
        p_c1qb = res["corr_stats"]["p_ptime_C1QB"]
        p_str = "p < 1e-10" if p_c1qb < 1e-10 else f"p = {p_c1qb:.2e}"
        ax3.text(0.03, 0.03, f"C1QB vs ptime\nSpearman r = {rho_c1qb:.2f}\n({p_str})",
                 transform=ax3.transAxes, fontsize=8, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#D1D5DB", alpha=0.92))
        if row_idx == 0:
            ax3.set_title(col_titles[2], fontsize=11.5, fontweight="bold", pad=10)
        cb3 = fig.colorbar(sc3, ax=ax3, fraction=0.036, pad=0.02, shrink=0.72)
        cb3.set_label("C1QB log1p", fontsize=8)
        cb3.ax.tick_params(labelsize=7.5)

        # ---------------- COL 4: GAM Dynamic Gene Curves along LAP ----------------
        ax4 = fig.add_subplot(gs[row_idx, 3])
        pt_lap = sub_adata.obs["ptime"].values.astype(np.float64)
        X_pt = pt_lap.reshape(-1, 1)
        grid_x = np.linspace(0.0, 1.0, 120).reshape(-1, 1)

        for g in CURVE_GENES:
            if g not in sub_adata.var_names:
                continue
            y = get_dense_expr(sub_adata, g).astype(np.float64)
            if np.std(y) < 1e-6:
                continue
            try:
                gam = LinearGAM(s(0, n_splines=6, lam=12.0)).fit(X_pt, y)
                pred = gam.predict(grid_x)
                # Min-max scale to [0, 1] for multi-gene cascade comparison
                p_min, p_max = pred.min(), pred.max()
                pred_scaled = (pred - p_min) / (p_max - p_min + 1e-8)
                lw = 2.6 if g in ["C1QB", "SPP1", "VEGFA"] else 1.8
                ax4.plot(grid_x.ravel(), pred_scaled, color=CURVE_COLORS[g],
                         linewidth=lw, label=g, alpha=0.95)
            except Exception:
                continue

        ax4.set_xlim(0, 1)
        ax4.set_ylim(-0.05, 1.08)
        ax4.set_xlabel("LAP Spatial Pseudotime (Border -> Core)", fontsize=9)
        ax4.set_ylabel("Scaled GAM Expression", fontsize=9)
        ax4.spines["top"].set_visible(False)
        ax4.spines["right"].set_visible(False)
        ax4.grid(axis="x", linestyle=":", alpha=0.45)
        ax4.tick_params(labelsize=8.5)
        if row_idx == 0:
            ax4.set_title(col_titles[3], fontsize=11.5, fontweight="bold", pad=10)
        ax4.legend(loc="upper left", ncol=2, frameon=True, facecolor="white",
                   framealpha=0.88, edgecolor="#E5E7EB", fontsize=7.8, handlelength=1.4)

    fig.suptitle("SpaTrack Spatial Trajectory & Least Action Path Reconstruction in Glioblastoma (GSE237183)",
                 fontsize=14, fontweight="bold", y=0.975, color="#111827")

    out_png = os.path.join(OUT_DIR, "Fig5_SpaTrack_Spatial_Trajectory.png")
    out_pdf = os.path.join(OUT_DIR, "Fig5_SpaTrack_Spatial_Trajectory.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved main figure: {out_png}")


def make_cascade_heatmap(res_primary):
    """
    Create a publication-grade smoothed gene expression cascade heatmap along LAP pseudotime
    for the primary slice (zh881t1), highlighting complement/TAM/hypoxia/border driver genes.
    """
    sub_adata = res_primary["sub_adata"]
    df_dyn = res_primary["df_dyn"]

    # Select significant dynamic genes (GAM FDR < 0.05 & R2 > 0.08) + always include available KEY_GENES
    sig = df_dyn[(df_dyn["gam_fdr"] < 0.05) & (df_dyn["gam_r2"] > 0.08)]
    top_genes = sig.head(32)["gene"].tolist()
    for g in KEY_GENES:
        if g in sub_adata.var_names and g not in top_genes:
            y = get_dense_expr(sub_adata, g)
            if (y > 0).mean() >= 0.05:
                top_genes.append(g)

    pt = sub_adata.obs["ptime"].values.astype(np.float64)
    X_pt = pt.reshape(-1, 1)
    grid_x = np.linspace(0.0, 1.0, 100).reshape(-1, 1)

    mat_rows = []
    peak_pos = []
    kept_genes = []
    for g in top_genes:
        y = get_dense_expr(sub_adata, g).astype(np.float64)
        if np.std(y) < 1e-6:
            continue
        try:
            gam = LinearGAM(s(0, n_splines=6, lam=12.0)).fit(X_pt, y)
            curve = gam.predict(grid_x)
            z = (curve - curve.mean()) / (curve.std() + 1e-8)
            mat_rows.append(z)
            peak_pos.append(int(np.argmax(z)))
            kept_genes.append(g)
        except Exception:
            continue

    order = np.argsort(peak_pos)
    mat = np.vstack([mat_rows[i] for i in order])
    ordered_genes = [kept_genes[i] for i in order]

    fig, ax = plt.subplots(figsize=(5.8, max(7.8, len(ordered_genes) * 0.24)), facecolor="white")
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0, interpolation="bilinear")
    ax.set_yticks(np.arange(len(ordered_genes)))
    ax.set_yticklabels(ordered_genes, fontsize=8.4)
    for tick, g in zip(ax.get_yticklabels(), ordered_genes):
        if g in ["C1QA", "C1QB", "C1QC", "CD163", "SPP1", "APOE", "TREM2", "VEGFA", "MBP", "P2RY12"]:
            tick.set_fontweight("bold")
            tick.set_color("#B91C1C" if g in ["C1QA", "C1QB", "C1QC"] else "#111827")

    ax.set_xticks([0, 25, 50, 75, 99])
    ax.set_xticklabels(["0.0\n(Border)", "0.25", "0.50\n(Trans.)", "0.75", "1.0\n(Core)"], fontsize=8.5)
    ax.set_xlabel("LAP Spatial Pseudotime (zh881t1)", fontsize=9.8, fontweight="bold")
    ax.set_title("SpaTrack Spatial Transcriptional\nCascade along Border-to-Core LAP",
                 fontsize=10.8, fontweight="bold", pad=10)

    cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03, shrink=0.78)
    cbar.set_label("Z-scored GAM Expression", fontsize=9)
    plt.tight_layout()

    out_png = os.path.join(OUT_DIR, "Fig5B_SpaTrack_Gene_Cascade_Heatmap.png")
    out_pdf = os.path.join(OUT_DIR, "Fig5B_SpaTrack_Gene_Cascade_Heatmap.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved cascade heatmap: {out_png}")


def main():
    print("Loading RCTD spot annotations...")
    rctd_df = pd.read_csv(RCTD_CSV)

    results = []
    summary_rows = []
    for cfg in SLICES:
        res = run_spatrack_for_slice(cfg, rctd_df)
        results.append(res)
        summary_rows.append(res["corr_stats"])

    df_summary = pd.DataFrame(summary_rows)
    summary_csv = os.path.join(OUT_DIR, "SpaTrack_3slices_summary.csv")
    df_summary.to_csv(summary_csv, index=False)
    print("\n=== 3-Slice SpaTrack Summary ===")
    print(df_summary[["slice", "n_spots", "n_lap_spots", "start_niche", "end_niche",
                      "rho_ptime_C1QB", "rho_ptime_SPP1", "rho_ptime_VEGFA",
                      "rho_ptime_TAM_C1QB_total", "rho_ptime_Mg_Homeostatic"]].to_string(index=False))

    make_main_spatrack_figure(results)
    make_cascade_heatmap(results[0])
    print("\nALL SPATRACK ANALYSES COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
