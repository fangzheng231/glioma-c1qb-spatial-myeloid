#!/usr/bin/env python3
"""
39_build_FigS3_spatial_autocorr_and_paired_contrasts.py
HLA-DR-Paper-Grade Spatial Autocorrelation Control & Cross-Scale Paired Contrast Figure (Fig S3):
  - Panel A: Shifted-Grid Split-Half Spatial Autocorrelation Control (5-spot grid shifted 48x,
    evaluating MES1 on Half 1 vs Pan-Myeloid-adjusted MP3 / TAM-7 / NoC1Q_9g / Comp_4g on Half 2
    across 15 Visium slices / 11 independent GBM patients) + Exact 2^11 = 2,048 Patient Sign-Flip
    Permutation Distribution
  - Panel B: Vascular Landmark Threshold Sensitivity Matrix (Top 5%, 10%, 15%, 20% vascular spots x
    5 signatures across 11 independent GBM patients)
  - Panel C: Direct Cross-Scale Paired Difference Forest Plot (Visium n=11 patients vs GLASS n=39 pairs,
    with 95% patient-bootstrap CIs and paired P-values)
"""

import os
import itertools
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from scipy.spatial import cKDTree
import scanpy as sc
import scipy.sparse as sp_sparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
SP_DIR   = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
OUT_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
os.makedirs(OUT_DIR, exist_ok=True)

MES1_G     = ["CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3",
              "TIMP1", "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "PLAU", "TNC", "NNMT", "COL1A2", "COL1A1"]
VASC_G     = ["PECAM1", "CLDN5", "VWF", "RGS5", "COL4A1", "PDGFRB", "ACTA2", "CDH5", "ENG", "MCAM"]
PAN_MYE_G  = ["AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM"]
SIGS = {
    "C1QB":      ["C1QB"],
    "Comp_4g":   ["C1QA", "C1QB", "C1QC", "C3"],
    "TAM_7":     ["C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "NoC1Q_9g":  ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "MP3_Clean": ["FTL", "APOE", "CD74", "C1QB", "HLA-DRA", "C1QA", "C1QC", "HLA-DRB1", "HLA-DPA1", "APOC1", "C3"],
}

SLICES_ALL = [
    ("zh881t1", "ZH881"), ("zh881inf", "ZH881"),
    ("zh916t1", "ZH916"), ("zh916inf", "ZH916"),
    ("zh1007nec", "ZH1007"), ("zh1007inf", "ZH1007"),
    ("zh1019t1", "ZH1019"), ("zh1019inf", "ZH1019"),
    ("bwh23", "BWH23"), ("bwh24", "BWH24"), ("bwh25", "BWH25"),
    ("bwh28", "BWH28"), ("bwh35", "BWH35"), ("mgh258", "MGH258"), ("mgh259", "MGH259")
]
SLICES_CORE = ["zh881t1", "zh916t1", "zh1007nec", "zh1019t1", "bwh23", "bwh24", "bwh25", "bwh28", "bwh35", "mgh258", "mgh259"]

def partial_rank_r(x, y, Z):
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
    Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1: Z = Z[:, None]
    Zr = np.column_stack([np.ones(len(x))] + [pd.Series(Z[:, j]).rank().values for j in range(Z.shape[1])])
    ex = rx - Zr @ np.linalg.lstsq(Zr, rx, rcond=None)[0]
    ey = ry - Zr @ np.linalg.lstsq(Zr, ry, rcond=None)[0]
    if np.std(ex) < 1e-12 or np.std(ey) < 1e-12:
        return np.nan
    return float(np.corrcoef(ex, ey)[0, 1])

# ==============================================================================
# 1. SHIFTED-GRID SPLIT-HALF (48 shifts, 5-spot blocks) + VASCULAR 5-20% MATRIX
# ==============================================================================
print("=== [1/2] Running Shifted-Grid Split-Half (48 shifts) & Vascular 5-20% Matrix across 15 slices ===")
rng = np.random.default_rng(42)
grid_rows = []
vasc_rows = []

for sl, pat in SLICES_ALL:
    sdir = os.path.join(SP_DIR, sl)
    ad = sc.read_10x_h5(os.path.join(sdir, "filtered_feature_bc_matrix.h5"))
    ad.var_names_make_unique()
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    X = ad.X.toarray() if sp_sparse.issparse(ad.X) else ad.X
    v2i = {g: i for i, g in enumerate(ad.var_names)}

    pos_f = next(os.path.join(sdir, "spatial", f) for f in ["tissue_positions_list.csv", "tissue_positions.csv"]
                 if os.path.exists(os.path.join(sdir, "spatial", f)))
    with open(pos_f) as f: hdr = f.readline().startswith("barcode")
    pdf = pd.read_csv(pos_f) if hdr else pd.read_csv(pos_f, header=None,
                      names=["barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres"])
    pdf = pdf.set_index("barcode").reindex(ad.obs_names)
    ar = pdf["array_row"].values.astype(float)
    ac = pdf["array_col"].values.astype(float)
    xy = pdf[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values.astype(float)

    mes1 = X[:, [v2i[g] for g in MES1_G if g in v2i]].mean(axis=1)
    pm   = X[:, [v2i[g] for g in PAN_MYE_G if g in v2i]].mean(axis=1)
    vasc = X[:, [v2i[g] for g in VASC_G if g in v2i]].mean(axis=1)
    sig_vals = {k: X[:, [v2i[g] for g in gs if g in v2i]].mean(axis=1) for k, gs in SIGS.items()}

    # Shifted-Grid Split-Half: 5-spot block width, 48 random shifts
    # Half 1 computes block-mean MES1 + coords; Half 2 computes block-mean Signature + PanMye
    block_w = 5.0
    for sig_name, sv in sig_vals.items():
        shift_rs = []
        for _ in range(48):
            ox = rng.uniform(0, block_w)
            oy = rng.uniform(0, block_w)
            bx = np.floor((ar + ox) / block_w).astype(int)
            by = np.floor((ac + oy) / block_w).astype(int)
            bid = bx * 10000 + by
            # Vectorized random split per spot
            half = rng.integers(0, 2, size=len(bid))
            df_b = pd.DataFrame({"bid": bid, "half": half, "mes1": mes1, "sv": sv, "pm": pm, "ar": ar, "ac": ac})
            h0 = df_b[df_b["half"] == 0].groupby("bid").agg(n0=("mes1","size"), mes1=("mes1","mean"), ar=("ar","mean"), ac=("ac","mean"))
            h1 = df_b[df_b["half"] == 1].groupby("bid").agg(n1=("sv","size"), sv=("sv","mean"), pm=("pm","mean"))
            m = h0.join(h1, how="inner")
            m = m[(m["n0"] >= 3) & (m["n1"] >= 3)]
            if len(m) >= 15:
                r_sh = partial_rank_r(m["sv"].values, m["mes1"].values, m[["pm", "ar", "ac"]].values)
                if np.isfinite(r_sh):
                    shift_rs.append(r_sh)
        grid_rows.append({"slice": sl, "patient": pat, "Signature": sig_name,
                          "SplitHalf_r": float(np.median(shift_rs)) if shift_rs else np.nan})

    # Vascular threshold sensitivity matrix (5%, 10%, 15%, 20%) for 11 core/external GBM patients
    if sl in SLICES_CORE:
        for q in [5, 10, 15, 20]:
            thr = np.quantile(vasc, 1.0 - q / 100.0)
            dist, _ = cKDTree(xy[vasc >= thr]).query(xy, k=1)
            for sig_name, sv in sig_vals.items():
                r_v, _ = spearmanr(dist, sv)
                vasc_rows.append({"patient": pat, "top_pct": q, "Signature": sig_name, "r_dist": r_v})

df_grid = pd.DataFrame(grid_rows)
pat_grid = df_grid.groupby(["Signature", "patient"])["SplitHalf_r"].mean().reset_index()
pat_grid.to_csv(os.path.join(AUD_DIR, "V12_ShiftedGrid_SplitHalf_11Patients.csv"), index=False)

# Exact 2^11 = 2,048 patient-level sign-flip permutation test
signs = np.array(list(itertools.product([-1.0, 1.0], repeat=11)))  # (2048, 11)
sf_summary = []
sf_dists = {}
for sig_name in SIGS.keys():
    vals = pat_grid[pat_grid["Signature"] == sig_name].sort_values("patient")["SplitHalf_r"].values
    obs = float(np.mean(vals))
    null_means = (signs * vals[None, :]).mean(axis=1)
    p_sf = float(np.mean(np.abs(null_means) >= abs(obs) - 1e-12))
    sf_dists[sig_name] = (obs, null_means, p_sf, int((vals > 0).sum()))
    sf_summary.append({"Signature": sig_name, "Mean_SplitHalf_r": obs, "n_pos": int((vals > 0).sum()), "Exact_SignFlip_p": p_sf})

df_sf = pd.DataFrame(sf_summary)
df_sf.to_csv(os.path.join(AUD_DIR, "V12_ShiftedGrid_SignFlip_Summary.csv"), index=False)
print("\nShifted-Grid Split-Half (Out-of-Spot, Adj. PanMye + Coords) & Exact 2^11 Sign-Flip (n=11 patients):")
print(df_sf.round(4).to_string(index=False))

df_vasc = pd.DataFrame(vasc_rows)
df_vasc.to_csv(os.path.join(AUD_DIR, "V12_Vascular_5to20_Matrix_11Patients.csv"), index=False)
vasc_piv = df_vasc.groupby(["Signature", "top_pct"])["r_dist"].mean().unstack()
print("\nVascular Distance Sensitivity Matrix (Mean Spearman r with distance, 11 GBM patients):")
print(vasc_piv.round(3).to_string())

# ==============================================================================
# 2. CROSS-SCALE PAIRED CONTRASTS (VISIUM n=11 vs GLASS n=39)
# ==============================================================================
sp_pat = pd.read_csv(os.path.join(AUD_DIR, "V11_Visium_11Patients_AllSignatures.csv"))
piv_sp = sp_pat.pivot(index="patient", columns="Signature", values="Adj_r")
gl_boot = pd.read_csv(os.path.join(AUD_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv"))

contrast_rows = []
for a, b, lbl in [
    ("MP3", "CD163_SPP1", "Visium (n=11): MP3 − CD163/SPP1"),
    ("TAM_7", "CD163_SPP1", "Visium (n=11): TAM-7 − CD163/SPP1"),
    ("Comp_4g", "CD163_SPP1", "Visium (n=11): Comp 4g − CD163/SPP1"),
    ("Curated_Scav", "MP3", "Visium (n=11): Scavenger − MP3"),
]:
    d = (piv_sp[a] - piv_sp[b]).values
    obs = float(np.mean(d))
    boots = [np.mean(rng.choice(d, len(d), True)) for _ in range(5000)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    _, pv = wilcoxon(piv_sp[a].values, piv_sp[b].values)
    contrast_rows.append({"Label": lbl, "Scale": "Spatial (Visium)", "Diff": obs, "CI_lo": lo, "CI_hi": hi, "p": pv})

for _, r in gl_boot.iterrows():
    lbl = f"GLASS (n=39): {r['Comparison'].replace('_', ' ').replace(' - ', ' − ')}"
    contrast_rows.append({"Label": lbl, "Scale": "Longitudinal (GLASS)", "Diff": r["Delta_r"],
                          "CI_lo": r["CI_lo"], "CI_hi": r["CI_hi"], "p": r["Boot_p"]})
df_con = pd.DataFrame(contrast_rows)

# ==============================================================================
# 3. RENDER CRISP HLA-DR-STYLE 3-PANEL FIGURE S3 (NO SUPTITLE)
# ==============================================================================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.3,
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig = plt.figure(figsize=(15.0, 4.9), dpi=300)
gs = gridspec.GridSpec(1, 3, wspace=0.45, left=0.055, right=0.975, top=0.87, bottom=0.17, width_ratios=[1.15, 0.95, 1.35])

# --- Panel A: Shifted-Grid Split-Half Exact Sign-Flip Distribution (MP3_Clean & TAM_7) ---
axA = fig.add_subplot(gs[0, 0])
obs_m, null_m, p_m, npos_m = sf_dists["MP3_Clean"]
obs_t, null_t, p_t, npos_t = sf_dists["TAM_7"]

axA.hist(null_m, bins=26, color="#2B5C8F", alpha=0.72, edgecolor="white", lw=0.4, label="Exact 2¹¹ Sign-Flip Null (MP3-clean)")
axA.axvline(obs_m, color="#C85A53", lw=2.2, label=f"Observed MP3-clean: r={obs_m:.2f} ({npos_m}/11, P={p_m:.4f})")
axA.axvline(obs_t, color="#2A9D8F", lw=2.0, ls="--", label=f"Observed TAM-7: r={obs_t:.2f} ({npos_t}/11, P={p_t:.4f})")
axA.axvline(0, color="#666666", lw=0.7, ls=":")
axA.set_xlabel("Patient-Mean Shifted-Grid Split-Half Partial r\n(Out-of-Spot MES1 vs. Adj. Myeloid, 48 Shifts)")
axA.set_ylabel("Exact Sign-Flip Permutations (2¹¹ = 2,048)")
axA.set_xlim(-0.32, 0.36)
axA.legend(frameon=False, fontsize=6.9, loc="upper left", bbox_to_anchor=(-0.02, 1.16))
axA.text(-0.18, 1.13, "A", transform=axA.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel B: Vascular Distance Threshold Sensitivity Matrix (5% - 20%) ---
axB = fig.add_subplot(gs[0, 1])
sig_ord = ["MP3_Clean", "NoC1Q_9g", "TAM_7", "Comp_4g", "C1QB"]
sig_lbl = ["MP3-clean (11g)", "No-C1Q (9g)", "TAM-7 (−CD163/SPP1)", "Comp. (4g)", "C1QB"]
mat_v = vasc_piv.loc[sig_ord, [5, 10, 15, 20]].values

sns.heatmap(
    mat_v, ax=axB, annot=True, fmt=".2f", cmap="GnBu_r", vmin=-0.25, vmax=0.0,
    xticklabels=["Top 5%", "Top 10%", "Top 15%", "Top 20%"],
    yticklabels=sig_lbl, linewidths=0.8, linecolor="white",
    cbar_kws={"label": "Mean r with Vascular Distance\n(Negative = Closer to Vessels)", "shrink": 0.85},
    annot_kws={"fontsize": 8.0, "fontweight": "bold"}
)
axB.set_xlabel("Vascular Landmark Definition Cutoff\n(n = 11 Independent GBM Patients)")
axB.tick_params(axis="x", labelsize=7.8)
axB.tick_params(axis="y", labelsize=7.8, rotation=0)
axB.text(-0.42, 1.13, "B", transform=axB.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel C: Direct Cross-Scale Paired Difference Forest Plot ---
axC = fig.add_subplot(gs[0, 2])
y_c = np.arange(len(df_con))[::-1]
axC.axvline(0.0, color="#444444", ls="--", lw=0.9)

for idx, (_, r) in enumerate(df_con.iterrows()):
    y = y_c[idx]
    col = "#2A9D8F" if r["Scale"] == "Spatial (Visium)" else "#C85A53"
    mk = "o" if r["Scale"] == "Spatial (Visium)" else "D"
    axC.errorbar(r["Diff"], y, xerr=[[r["Diff"] - r["CI_lo"]], [r["CI_hi"] - r["Diff"]]],
                 fmt=mk, color=col, ecolor=col, elinewidth=1.7, capsize=3, markersize=6.0)
    p_txt = f"P={r['p']:.4f}" if r["p"] < 0.05 else f"P={r['p']:.3f}"
    axC.text(r["CI_hi"] + 0.025, y, f"Δr={r['Diff']:+.2f} ({p_txt})", va="center", fontsize=7.3,
             fontweight="bold" if r["p"] < 0.05 else "normal", color=col)

axC.axhline(1.5, color="#CBD5E1", lw=0.9, ls="-")
axC.set_yticks(y_c)
axC.set_yticklabels(df_con["Label"], fontsize=7.6)
axC.set_xlim(-0.30, 1.18)
axC.set_xlabel("Paired Difference in Adjusted Correlation Δr (95% Bootstrap CI)")
axC.text(-0.34, 1.13, "C", transform=axC.transAxes, fontsize=13, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png")
out_pdf = os.path.join(OUT_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("SAVED FigS3:", out_png)
