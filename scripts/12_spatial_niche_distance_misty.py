import os
import json
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, wilcoxon
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from pygam import LinearGAM, s
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings("ignore")

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
SP_DIR = os.path.join(BASE_DIR, "data", "sp", "GSE237183", "samples")
RCTD_CSV = os.path.join(BASE_DIR, "results", "04_spatial", "GSE237183_8slices_spots_RCTD.csv")
OUT_DIR = os.path.join(BASE_DIR, "results", "10_spatial_niche_misty")
os.makedirs(OUT_DIR, exist_ok=True)

# Canonical Neftel et al. (Cell 2019) malignant state gene sets
NEFTEL_GENES = {
    "MES1": [
        "CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "C1S", "NAMPT", "EFEMP1",
        "C1R", "SOD2", "IFITM3", "TIMP1", "SPP1", "A2M", "S100A11", "MT1X", "S100A10",
        "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "WWTR1", "PLAU", "PDPN", "TNC",
        "NNMT", "COL1A2", "COL1A1"
    ],
    "MES2": [
        "HILPDA", "ADM", "DDIT3", "NDRG1", "HERPUD1", "DNAJB9", "TRIB3", "ENO2",
        "AKAP12", "SQSTM1", "MT1X", "ATF3", "NAMPT", "NRN1", "LDHA", "BNIP3", "VEGFA",
        "ENO1", "PGK1", "SLC2A1", "P4HA1", "EGLN3", "CA9", "GAPDH", "HK2", "PDK1",
        "DDIT4", "ERO1A", "FAM162A", "ANGPTL4"
    ],
    "AC": [
        "CST3", "S100B", "SLC1A3", "HEPN1", "HOPX", "MT3", "SPARCL1", "MLC1", "GFAP",
        "FABP7", "BCAN", "PON2", "METTL7B", "SPARC", "GATM", "RAMP1", "PMP2", "AQP4",
        "DBI", "EDNRB", "PTPRZ1", "CLU", "PMP22", "ATP1A2", "S100A16", "HEY1", "ALDOC",
        "GJA1", "NDRG2", "AGT"
    ],
    "OPC": [
        "BCAN", "PLP1", "GPR17", "FIBIN", "LHFPL3", "OLIG1", "PSAT1", "SCRG1", "OMG",
        "APOD", "SIRT2", "TNR", "THY1", "PHYHIPL", "SOX2-OT", "NKAIN4", "LPPR1",
        "PTPRZ1", "VCAN", "DBI", "PMP2", "CNP", "PDGFRA", "SCD5", "OLIG2", "CSPG4",
        "SOX10", "DLL3", "ASCL1", "SEZ6L"
    ],
    "NPC": [
        "DLL3", "DLL1", "SOX4", "TUBB3", "HES6", "TAGLN3", "NEU4", "MARCKSL1", "CD24",
        "STMN1", "STMN2", "DCX", "MIAT", "MLLT11", "DLX6-AS1", "SOX11", "NREP", "FNBP1L",
        "MAP2", "ELAVL4", "BEX1", "RND3", "HMP19", "TUBA1A", "GNG3", "NSG1", "MYT1",
        "SEZ6", "KIF5A", "SYT1"
    ]
}

SIGNATURES = {
    "C1QB_TAM_12g": ["C1QB", "C1QA", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "C1QB_noC1Q_9g": ["C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"],
    "Vascular": ["PECAM1", "CLDN5", "VWF", "RGS5", "COL4A1", "PDGFRB", "ACTA2", "CDH5", "ENG", "MCAM"],
    "Hypoxia_Necrosis": ["VEGFA", "LDHA", "HILPDA", "ADM", "BNIP3", "ENO1", "PGK1", "SLC2A1", "CA9", "NDRG1"],
    "Mg_Homeo_Expr": ["P2RY12", "TMEM119", "CX3CR1", "GPR34", "OLFML3", "SALL1"]
}

ZURICH_SLICES = ["zh881t1", "zh881inf", "zh916t1", "zh916inf", "zh1007nec", "zh1007inf", "zh1019t1", "zh1019inf"]
BWHMGH_SLICES = ["bwh23", "bwh24", "bwh25", "bwh28", "bwh35", "mgh258", "mgh259"]


def load_visium_slice(slice_name):
    sdir = os.path.join(SP_DIR, slice_name)
    h5_path = os.path.join(sdir, "filtered_feature_bc_matrix.h5")
    adata = sc.read_10x_h5(h5_path)
    adata.var_names_make_unique()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Read tissue positions for exact physical coordinates (Visium hexagonal grid pitch = 100 um)
    pos_candidates = [
        os.path.join(sdir, "spatial", "tissue_positions_list.csv"),
        os.path.join(sdir, "spatial", "tissue_positions.csv"),
    ]
    pos_file = next(p for p in pos_candidates if os.path.exists(p))
    with open(pos_file, "r") as f:
        first_line = f.readline().strip()
    if first_line.startswith("barcode"):
        pos_df = pd.read_csv(pos_file)
    else:
        pos_df = pd.read_csv(
            pos_file, header=None,
            names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
        )
    pos_df = pos_df.set_index("barcode").reindex(adata.obs_names)
    # Calibrate pixel coordinates to microns using median nearest-neighbor pitch = 100 um
    px_xy = pos_df[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values.astype(float)
    tree = cKDTree(px_xy)
    dists, _ = tree.query(px_xy, k=2)
    nn_px = np.median(dists[:, 1])
    um_per_px = 100.0 / nn_px if nn_px > 0 else 1.0
    adata.obs["x_um"] = px_xy[:, 0] * um_per_px
    adata.obs["y_um"] = -px_xy[:, 1] * um_per_px
    return adata


def score_gene_sets(adata):
    X = adata.X
    if sp.issparse(X):
        X = X.toarray()
    var_to_idx = {g: i for i, g in enumerate(adata.var_names)}
    # Global mean & std per gene across spots for z-scored signature
    df = pd.DataFrame(index=adata.obs_names)

    for name, genes in {**NEFTEL_GENES, **SIGNATURES}.items():
        present = [var_to_idx[g] for g in genes if g in var_to_idx]
        if len(present) >= 2:
            sub = X[:, present]
            # Mean log-normalized expression (robust across slices without distorting cross-slice baseline)
            df[name] = sub.mean(axis=1)
        else:
            df[name] = np.nan

    df["MES_all"] = 0.5 * (df["MES1"] + df["MES2"])
    for g in ["C1QB", "C1QA", "SPP1", "CD163", "VEGFA", "P2RY12", "PECAM1"]:
        df[f"g_{g}"] = X[:, var_to_idx[g]] if g in var_to_idx else 0.0
    return df


print("=== [1/5] Loading 8 Zurich paired slices (RCTD) + 7 BWH/MGH independent slices ===")
rctd = pd.read_csv(RCTD_CSV)
print(f"Loaded RCTD table: {rctd.shape[0]} spots across {rctd['slice'].nunique()} Zurich slices.")

all_slice_dfs = []
for cohort, slist in [("Zurich_Discovery", ZURICH_SLICES), ("BWH_MGH_Validation", BWHMGH_SLICES)]:
    for sl in slist:
        adata = load_visium_slice(sl)
        sc_df = score_gene_sets(adata)
        sc_df["barcode"] = sc_df.index
        sc_df["slice"] = sl
        sc_df["cohort"] = cohort
        sc_df["x_um_calc"] = adata.obs["x_um"].values
        sc_df["y_um_calc"] = adata.obs["y_um"].values
        all_slice_dfs.append(sc_df.reset_index(drop=True))
        print(f"  Scored {cohort:18s} | {sl:10s} | n={len(sc_df):4d} spots")

expr_all = pd.concat(all_slice_dfs, ignore_index=True)

# Merge Zurich RCTD weights
zurich_df = pd.merge(
    rctd,
    expr_all[expr_all["cohort"] == "Zurich_Discovery"].drop(columns=["x_um_calc", "y_um_calc"]),
    on=["slice", "barcode"],
    how="inner"
)
val_df = expr_all[expr_all["cohort"] == "BWH_MGH_Validation"].copy()
val_df["x_um"] = val_df["x_um_calc"]
val_df["y_um"] = val_df["y_um_calc"]
print(f"Merged Zurich RCTD+Neftel: {len(zurich_df)} spots | BWH/MGH Validation: {len(val_df)} spots")

# ==============================================================================
# PART A: Spatial C1QB+ TAM <-> Neftel Malignant State Coupling (15 slices, 2 centers)
# ==============================================================================
print("\n=== [2/5] Part A: Spatial C1QB+ TAM <-> Neftel Coupling across 15 slices (2 centers) ===")
coupling_rows = []
for cohort, df_sub, target_col in [
    ("Zurich_Discovery", zurich_df, "TAM_C1QB_total"),
    ("Zurich_Discovery_Expr", zurich_df, "C1QB_noC1Q_9g"),
    ("BWH_MGH_Validation", val_df, "C1QB_noC1Q_9g"),
    ("BWH_MGH_C1QB", val_df, "g_C1QB"),
]:
    for sl, grp in df_sub.groupby("slice"):
        region = grp["region"].iloc[0] if "region" in grp.columns else "GBM_Core"
        for st in ["MES1", "MES2", "MES_all", "AC", "OPC", "NPC"]:
            r, p = spearmanr(grp[target_col], grp[st])
            coupling_rows.append({
                "cohort": cohort, "slice": sl, "region": region,
                "target": target_col, "state": st, "spearman_r": r, "pvalue": p, "n_spots": len(grp)
            })

coupling_df = pd.DataFrame(coupling_rows)
coupling_df.to_csv(os.path.join(OUT_DIR, "Spatial_C1QB_Neftel_Coupling_15slices.csv"), index=False)

for cohort in ["Zurich_Discovery", "BWH_MGH_Validation", "BWH_MGH_C1QB"]:
    sub = coupling_df[coupling_df["cohort"] == cohort]
    print(f"\n  [{cohort}] Mean Spearman r across slices:")
    print(sub.groupby("state")["spearman_r"].agg(["mean", "median", "min", "max"]).round(3).to_string())

# ==============================================================================
# PART B: Unsupervised Multicellular Spatial Niches (Zurich 8 slices, 13,311 spots)
# ==============================================================================
print("\n=== [3/5] Part B: Unsupervised Multicellular Spatial Niches (13,311 Zurich spots) ===")
niche_features = [
    "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_MKI67", "Mg_C1QB_LGG",
    "Mg_Homeostatic", "Mono_VCAN_VEGFA", "Neu_FCGR3B", "Endothelial",
    "Pericyte_SMC", "T_NK", "Oligodendrocyte", "Glioma",
    "MES1", "MES2", "AC", "OPC", "NPC", "Vascular", "Hypoxia_Necrosis"
]
X_niche = StandardScaler().fit_transform(zurich_df[niche_features].fillna(0).values)
km = KMeans(n_clusters=5, n_init=25, random_state=42)
zurich_df["niche_raw"] = km.fit_predict(X_niche)

# Profile each raw cluster by z-score means and assign biological names
z_df = pd.DataFrame(X_niche, columns=niche_features)
z_df["niche_raw"] = zurich_df["niche_raw"].values
prof = z_df.groupby("niche_raw").mean()
print("Raw niche profiles (key markers):")
print(prof[["Oligodendrocyte", "Mg_Homeostatic", "AC", "OPC", "Vascular", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "MES1", "MES2", "Hypoxia_Necrosis", "Neu_FCGR3B"]].round(2).to_string())

# Deterministically map clusters to biological niche labels based on highest enrichment
remaining = set(prof.index)
label_map = {}
# 1. Border/Oligo niche: highest Oligodendrocyte + Mg_Homeostatic
c_border = max(remaining, key=lambda c: prof.loc[c, "Oligodendrocyte"] + prof.loc[c, "Mg_Homeostatic"])
label_map[c_border] = "N1: Infiltrative Brain Border (Oligo/Mg)"
remaining.remove(c_border)
# 2. Hypoxic/Necrotic MES2-SPP1 niche: highest Hypoxia_Necrosis + MES2
c_hypox = max(remaining, key=lambda c: prof.loc[c, "Hypoxia_Necrosis"] + prof.loc[c, "MES2"])
label_map[c_hypox] = "N4: Hypoxic/Necrotic MES2-SPP1 Niche"
remaining.remove(c_hypox)
# 3. Perivascular C1QB+ TAM-MES1 niche: highest Vascular + TAM_C1QB_CD163 + MES1
c_vasc = max(remaining, key=lambda c: prof.loc[c, "Vascular"] + prof.loc[c, "TAM_C1QB_CD163"] + prof.loc[c, "MES1"])
label_map[c_vasc] = "N3: Perivascular C1QB+ TAM-MES1 Niche"
remaining.remove(c_vasc)
# 4. AC/OPC Cellular Tumor: highest AC + OPC + Glioma
c_tumor = max(remaining, key=lambda c: prof.loc[c, "AC"] + prof.loc[c, "OPC"] + prof.loc[c, "Glioma"])
label_map[c_tumor] = "N2: AC/OPC Cellular Tumor"
remaining.remove(c_tumor)
# 5. Remaining cluster: Inflammatory / Immune-infiltrated or Transitional niche
c_rem = list(remaining)[0]
top_rem = prof.loc[c_rem].sort_values(ascending=False).index[:3].tolist()
if "TAM_C1QB_CD163" in top_rem or "Neu_FCGR3B" in top_rem or "T_NK" in top_rem or "Mono_VCAN_VEGFA" in top_rem:
    label_map[c_rem] = "N5: Myeloid-Inflamed C1QB+ Niche"
else:
    label_map[c_rem] = f"N5: Mixed Tumor-Myeloid Niche"

zurich_df["niche"] = zurich_df["niche_raw"].map(label_map)
niche_order = [
    "N1: Infiltrative Brain Border (Oligo/Mg)",
    "N2: AC/OPC Cellular Tumor",
    "N3: Perivascular C1QB+ TAM-MES1 Niche",
    "N4: Hypoxic/Necrotic MES2-SPP1 Niche",
    label_map[c_rem],
]
prof_named = z_df.copy()
prof_named["niche"] = zurich_df["niche"].values
niche_profile_df = prof_named.groupby("niche")[niche_features].mean().reindex(niche_order)
niche_profile_df.to_csv(os.path.join(OUT_DIR, "Spatial_Niches_Profile_Zscores.csv"))

niche_region_tab = pd.crosstab(zurich_df["region"], zurich_df["niche"], normalize="index").reindex(columns=niche_order) * 100
niche_region_tab.to_csv(os.path.join(OUT_DIR, "Spatial_Niches_Core_vs_Edge_Pct.csv"))
print("\nNiche % in Core vs Edge:")
print(niche_region_tab.round(1).to_string())

# ==============================================================================
# PART C: Physical Spatial Distance Gradients (um) to Vascular & Hypoxic Landmarks
# ==============================================================================
print("\n=== [4/5] Part C: Physical Distance Gradients (um) to Vascular & Hypoxic Landmarks ===")
core_slices = ["zh881t1", "zh916t1", "zh1007nec", "zh1019t1"]
dist_dfs = []
dist_stats = []

for cohort_name, df_src, slist in [
    ("Zurich_Core", zurich_df[zurich_df["slice"].isin(core_slices)].copy(), core_slices),
    ("BWH_MGH_Val", val_df.copy(), BWHMGH_SLICES),
]:
    for sl in slist:
        g = df_src[df_src["slice"] == sl].copy()
        xy = g[["x_um", "y_um"]].values
        # Independent vascular landmarks: top 10% Vascular score (PECAM1/CLDN5/VWF/RGS5/COL4A1/PDGFRB/ACTA2)
        vasc_thr = np.quantile(g["Vascular"], 0.90)
        hypox_thr = np.quantile(g["Hypoxia_Necrosis"], 0.90)
        vasc_xy = xy[g["Vascular"] >= vasc_thr]
        hypox_xy = xy[g["Hypoxia_Necrosis"] >= hypox_thr]

        d_vasc, _ = cKDTree(vasc_xy).query(xy, k=1)
        d_hypox, _ = cKDTree(hypox_xy).query(xy, k=1)
        g["d_vasc_um"] = d_vasc
        g["d_hypox_um"] = d_hypox
        g["cohort_grp"] = cohort_name

        # Z-score signatures within each slice so GAM curves across slices are on a shared scale
        vars_to_z = ["C1QB_TAM_12g", "C1QB_noC1Q_9g", "g_C1QB", "MES1", "MES2", "Mg_Homeo_Expr", "Vascular", "Hypoxia_Necrosis"]
        if cohort_name == "Zurich_Core":
            vars_to_z += ["TAM_C1QB_total", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "Mono_VCAN_VEGFA", "Mg_Homeostatic"]
        for col in vars_to_z:
            sd = g[col].std()
            g[f"z_{col}"] = (g[col] - g[col].mean()) / (sd if sd > 0 else 1.0)
            r_v, p_v = spearmanr(d_vasc, g[col])
            r_h, p_h = spearmanr(d_hypox, g[col])
            dist_stats.append({
                "cohort": cohort_name, "slice": sl, "feature": col,
                "r_dist_vasc": r_v, "p_dist_vasc": p_v,
                "r_dist_hypox": r_h, "p_dist_hypox": p_h
            })
        dist_dfs.append(g)

dist_all = pd.concat(dist_dfs, ignore_index=True)
dist_stats_df = pd.DataFrame(dist_stats)
dist_stats_df.to_csv(os.path.join(OUT_DIR, "Spatial_Distance_Gradient_Stats.csv"), index=False)

print("Distance gradient summary (negative r = enriched CLOSE to landmark):")
for c_name in ["Zurich_Core", "BWH_MGH_Val"]:
    sub = dist_stats_df[dist_stats_df["cohort"] == c_name]
    print(f"  [{c_name}]")
    print(sub.groupby("feature")[["r_dist_vasc", "r_dist_hypox"]].mean().round(3).to_string())

# ==============================================================================
# PART D: MISTy-Style Multi-View Spatial Modeling (Intraview + Juxtaview + Paraview)
# ==============================================================================
print("\n=== [5/5] Part D: MISTy Multi-View Spatial Modeling (5-fold Spatial Block CV) ===")
misty_predictors = [
    "MES1", "MES2", "AC", "OPC", "NPC",
    "Endothelial", "Pericyte_SMC", "T_NK", "Neu_FCGR3B",
    "Oligodendrocyte", "Mono_VCAN_VEGFA", "Hypoxia_Necrosis"
]
target_var = "TAM_C1QB_total"

misty_r2_rows = []
misty_imp_rows = []

for sl in core_slices:
    g = zurich_df[zurich_df["slice"] == sl].reset_index(drop=True)
    xy = g[["x_um", "y_um"]].values
    y = g[target_var].values
    X_intra = g[misty_predictors].values.astype(float)
    n = len(g)

    # Compute pairwise distance matrix for Juxtaview (<=130 um) and Paraview (130-450 um, Gaussian sigma=200 um)
    tree = cKDTree(xy)
    X_juxta = np.zeros_like(X_intra)
    X_para = np.zeros_like(X_intra)

    juxta_nb = tree.query_ball_point(xy, r=130.0)
    para_nb = tree.query_ball_point(xy, r=450.0)
    for i in range(n):
        jn = [j for j in juxta_nb[i] if j != i]
        if jn:
            X_juxta[i] = X_intra[jn].mean(axis=0)
        else:
            X_juxta[i] = X_intra[i]

        pn = [j for j in para_nb[i] if j != i]
        if pn:
            dists = np.linalg.norm(xy[pn] - xy[i], axis=1)
            mask = dists > 130.0
            if np.any(mask):
                pn_sel = np.array(pn)[mask]
                d_sel = dists[mask]
                w = np.exp(-0.5 * (d_sel / 200.0) ** 2)
                w /= w.sum()
                X_para[i] = (X_intra[pn_sel] * w[:, None]).sum(axis=0)
            else:
                X_para[i] = X_juxta[i]
        else:
            X_para[i] = X_intra[i]

    # Spatial 5-fold block cross-validation (avoids spatial leakage between adjacent spots)
    blocks = KMeans(n_clusters=5, n_init=10, random_state=42).fit_predict(xy)

    view_sets = {
        "Intraview": X_intra,
        "Intra+Juxta": np.hstack([X_intra, X_juxta]),
        "Intra+Juxta+Para": np.hstack([X_intra, X_juxta, X_para]),
    }

    for vname, Xv in view_sets.items():
        preds_ridge = np.zeros(n)
        preds_rf = np.zeros(n)
        for fold in range(5):
            tr = blocks != fold
            te = blocks == fold
            sc_x = StandardScaler()
            Xtr = sc_x.fit_transform(Xv[tr])
            Xte = sc_x.transform(Xv[te])

            ridge = RidgeCV(alphas=np.logspace(-1, 4, 25))
            ridge.fit(Xtr, y[tr])
            preds_ridge[te] = ridge.predict(Xte)

            rf = RandomForestRegressor(n_estimators=120, max_depth=8, min_samples_leaf=8, n_jobs=-1, random_state=42)
            rf.fit(Xtr, y[tr])
            preds_rf[te] = rf.predict(Xte)

        r2_ridge = r2_score(y, preds_ridge)
        r2_rf = r2_score(y, preds_rf)
        misty_r2_rows.append({
            "slice": sl, "view": vname, "R2_Ridge": r2_ridge, "R2_RF": r2_rf, "n_spots": n
        })

    # Fit full standardized model on Intra+Juxta+Para to extract view-specific importance (RF + Ridge |beta|)
    X_full = StandardScaler().fit_transform(view_sets["Intra+Juxta+Para"])
    y_z = (y - y.mean()) / (y.std() if y.std() > 0 else 1.0)
    rf_full = RandomForestRegressor(n_estimators=200, max_depth=8, min_samples_leaf=8, n_jobs=-1, random_state=42)
    rf_full.fit(X_full, y_z)
    ridge_full = RidgeCV(alphas=np.logspace(-1, 4, 25)).fit(X_full, y_z)

    p_len = len(misty_predictors)
    for v_idx, v_label in enumerate(["Intraview (0 um)", "Juxtaview (<=130 um)", "Paraview (130-450 um)"]):
        for f_idx, feat in enumerate(misty_predictors):
            col_i = v_idx * p_len + f_idx
            misty_imp_rows.append({
                "slice": sl, "view": v_label, "feature": feat,
                "rf_importance": rf_full.feature_importances_[col_i],
                "ridge_beta": ridge_full.coef_[col_i]
            })

misty_r2_df = pd.DataFrame(misty_r2_rows)
misty_imp_df = pd.DataFrame(misty_imp_rows)
misty_r2_df.to_csv(os.path.join(OUT_DIR, "MISTy_SpatialBlockCV_R2.csv"), index=False)
misty_imp_df.to_csv(os.path.join(OUT_DIR, "MISTy_View_Feature_Importance.csv"), index=False)

print("\nMISTy Spatial Block CV R2:")
print(misty_r2_df.pivot(index="slice", columns="view", values="R2_RF")[["Intraview", "Intra+Juxta", "Intra+Juxta+Para"]].round(3).to_string())
print("\nMean R2 across 4 GBM Core slices (RF):")
print(misty_r2_df.groupby("view")[["R2_RF", "R2_Ridge"]].mean().loc[["Intraview", "Intra+Juxta", "Intra+Juxta+Para"]].round(4).to_string())

# ==============================================================================
# PLOTTING: Publication-Grade 6-Panel Figure (Fig_Spatial_Niche_Distance_MISTy)
# ==============================================================================
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["xtick.labelsize"] = 8.5
plt.rcParams["ytick.labelsize"] = 8.5

fig = plt.figure(figsize=(18.5, 11.8), dpi=300)
gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.33, hspace=0.38, left=0.055, right=0.975, top=0.935, bottom=0.07)

# --- Panel A: Multi-center Spatial Coupling (C1QB+ TAM <-> Neftel States across 15 slices, 2 centers) ---
axA = fig.add_subplot(gs[0, 0])
plot_states = ["MES1", "MES2", "AC", "OPC", "NPC"]
sub_zh = coupling_df[(coupling_df["cohort"] == "Zurich_Discovery") & (coupling_df["state"].isin(plot_states))]
sub_bm = coupling_df[(coupling_df["cohort"] == "BWH_MGH_Validation") & (coupling_df["state"].isin(plot_states))]
plot_c = pd.concat([
    sub_zh.assign(Cohort="Zurich Discovery (n=8 slices, RCTD)"),
    sub_bm.assign(Cohort="BWH/MGH External (n=7 slices, no-C1Q 9g)")
])

sns.boxplot(
    data=plot_c, x="state", y="spearman_r", hue="Cohort", order=plot_states,
    palette=["#C0392B", "#2471A3"], width=0.62, fliersize=0, linewidth=1.0, ax=axA,
    boxprops=dict(alpha=0.75)
)
sns.stripplot(
    data=plot_c, x="state", y="spearman_r", hue="Cohort", order=plot_states,
    dodge=True, palette=["#7B241C", "#154360"], size=4.2, alpha=0.85, ax=axA, legend=False
)
axA.axhline(0, ls="--", lw=0.9, color="#555555")
axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
axA.set_xlabel("Neftel Malignant Cell State", fontsize=9.5, fontweight="bold")
axA.set_ylabel("Within-Slice Spatial Spearman r", fontsize=9.5, fontweight="bold")
axA.legend(title="", frameon=True, facecolor="white", framealpha=0.9, fontsize=7.8, loc="lower left")
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)

# --- Panel B: Unsupervised Multicellular Spatial Niche Composition Heatmap ---
axB = fig.add_subplot(gs[0, 1])
hm_cols = [
    "Oligodendrocyte", "Mg_Homeostatic", "AC", "OPC",
    "Vascular", "Pericyte_SMC", "Endothelial",
    "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "MES1", "MES2", "Hypoxia_Necrosis", "Neu_FCGR3B"
]
hm_data = niche_profile_df[hm_cols].copy()
short_y = [
    "N1: Brain Border", "N2: AC/OPC Tumor", "N3: Perivasc C1QB-MES1",
    "N4: Hypoxic MES2 Core", "N5: Mixed OPC-Myeloid"
]
hm_data.index = short_y
hm_data.columns = [
    "Oligo", "Mg_Homeo", "AC", "OPC", "Vasc_Score", "Pericyte", "Endo",
    "TAM_CD163", "TAM_SPP1", "MES1", "MES2", "Hypoxia", "Neu_FCGR3B"
]
sns.heatmap(
    hm_data, cmap="RdBu_r", center=0, vmin=-1.3, vmax=1.8,
    linewidths=0.5, linecolor="white", cbar_kws={"label": "Mean Z-score", "shrink": 0.78},
    ax=axB
)
axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
axB.set_xticklabels(axB.get_xticklabels(), rotation=42, ha="right", fontsize=8)
axB.set_yticklabels(axB.get_yticklabels(), rotation=0, fontsize=8.3)
axB.set_xlabel("")
axB.set_ylabel("")

# --- Panel C: Spatial Niche Map on Representative Core Slice (zh881t1) ---
axC = fig.add_subplot(gs[0, 2])
niche_palette = {
    niche_order[0]: "#4E79A7",  # Border blue
    niche_order[1]: "#76B7B2",  # AC/OPC teal
    niche_order[2]: "#E15759",  # Perivasc C1QB-MES1 red
    niche_order[3]: "#F28E2B",  # Hypoxic MES2-SPP1 orange
    niche_order[4]: "#B07AA1",  # Inflamed purple
}
sl_demo = zurich_df[zurich_df["slice"] == "zh881t1"]
for idx_n, n_lbl in enumerate(niche_order):
    sub_n = sl_demo[sl_demo["niche"] == n_lbl]
    axC.scatter(sub_n["x_um"], sub_n["y_um"], s=11, c=niche_palette[n_lbl], label=short_y[idx_n], alpha=0.92, edgecolors="none")
axC.set_aspect("equal")
axC.set_title("C", loc="left", fontsize=14, fontweight="bold", pad=6)
axC.set_xlabel("X coordinate (μm)", fontsize=9)
axC.set_ylabel("Y coordinate (μm)", fontsize=9)
axC.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5, markerscale=1.6, ncol=1)
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)

# --- Panel D: Exact Physical Distance Gradient to Vascular Landmarks (GAM 0-700 um) ---
axD = fig.add_subplot(gs[1, 0])
zh_core_dist = dist_all[dist_all["cohort_grp"] == "Zurich_Core"]
bm_dist = dist_all[dist_all["cohort_grp"] == "BWH_MGH_Val"]
x_grid = np.linspace(0, 700, 140)

vasc_curves = [
    ("z_TAM_C1QB_total", "TAM_C1QB_total (Zurich RCTD)", "#C0392B", "-", zh_core_dist),
    ("z_MES1", "MES1-like (Zurich)", "#E67E22", "-", zh_core_dist),
    ("z_C1QB_noC1Q_9g", "C1QB+ TAM 9g (BWH/MGH Val)", "#8E44AD", "--", bm_dist),
    ("z_Mg_Homeostatic", "Mg_Homeostatic (Zurich)", "#2980B9", "-", zh_core_dist),
]
for col, lbl, color, ls, dsrc in vasc_curves:
    sub = dsrc[dsrc["d_vasc_um"] <= 700]
    gam = LinearGAM(s(0, n_splines=8)).fit(sub["d_vasc_um"].values[:, None], sub[col].values)
    y_hat = gam.predict(x_grid[:, None])
    ci = gam.confidence_intervals(x_grid[:, None], width=0.95)
    axD.plot(x_grid, y_hat, color=color, ls=ls, lw=2.1, label=lbl)
    axD.fill_between(x_grid, ci[:, 0], ci[:, 1], color=color, alpha=0.14)

axD.axhline(0, ls=":", lw=0.8, color="#666666")
axD.set_xlim(0, 700)
axD.set_title("D", loc="left", fontsize=14, fontweight="bold", pad=6)
axD.set_xlabel("Distance to Nearest Vascular Spot (μm)", fontsize=9.5, fontweight="bold")
axD.set_ylabel("Standardized Abundance / Score (Z)", fontsize=9.5, fontweight="bold")
axD.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.6, loc="upper right")
axD.spines["top"].set_visible(False)
axD.spines["right"].set_visible(False)

# --- Panel E: Exact Physical Distance Gradient to Hypoxic/Necrotic Landmarks (GAM 0-700 um) ---
axE = fig.add_subplot(gs[1, 1])
hypox_curves = [
    ("z_MES2", "MES2 Hypoxic-Mesenchymal (Zurich)", "#D35400", "-", zh_core_dist),
    ("z_TAM_C1QB_SPP1", "TAM_C1QB_SPP1 (Zurich)", "#C0392B", "-", zh_core_dist),
    ("z_TAM_C1QB_CD163", "TAM_C1QB_CD163 (Zurich)", "#8E44AD", "-", zh_core_dist),
    ("z_C1QB_noC1Q_9g", "C1QB+ TAM 9g (BWH/MGH Val)", "#27AE60", "--", bm_dist),
    ("z_Mg_Homeostatic", "Mg_Homeostatic (Zurich)", "#2980B9", "-", zh_core_dist),
]
for col, lbl, color, ls, dsrc in hypox_curves:
    sub = dsrc[dsrc["d_hypox_um"] <= 700]
    gam = LinearGAM(s(0, n_splines=8)).fit(sub["d_hypox_um"].values[:, None], sub[col].values)
    y_hat = gam.predict(x_grid[:, None])
    ci = gam.confidence_intervals(x_grid[:, None], width=0.95)
    axE.plot(x_grid, y_hat, color=color, ls=ls, lw=2.0, label=lbl)
    axE.fill_between(x_grid, ci[:, 0], ci[:, 1], color=color, alpha=0.13)

axE.axhline(0, ls=":", lw=0.8, color="#666666")
axE.set_xlim(0, 700)
axE.set_title("E", loc="left", fontsize=14, fontweight="bold", pad=6)
axE.set_xlabel("Distance to Nearest Hypoxic/Necrotic Spot (μm)", fontsize=9.5, fontweight="bold")
axE.set_ylabel("Standardized Abundance / Score (Z)", fontsize=9.5, fontweight="bold")
axE.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4, loc="upper right")
axE.spines["top"].set_visible(False)
axE.spines["right"].set_visible(False)

# --- Panel F: MISTy Multi-View Spatial Modeling (View R2 Gain + View-Specific Feature Importance) ---
gs_F = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 2], height_ratios=[0.95, 1.35], hspace=0.45)
axF1 = fig.add_subplot(gs_F[0, 0])
axF2 = fig.add_subplot(gs_F[1, 0])

view_order = ["Intraview", "Intra+Juxta", "Intra+Juxta+Para"]
v_means = misty_r2_df.groupby("view")["R2_RF"].mean().reindex(view_order)
bars = axF1.bar(
    ["Intra\n(0 μm)", "Intra+Juxta\n(≤130 μm)", "Intra+Juxta+Para\n(≤450 μm)"],
    v_means.values, color=["#95A5A6", "#5DADE2", "#C0392B"], width=0.55, edgecolor="black", linewidth=0.7
)
# Overlay individual slice trajectories
for sl, grp in misty_r2_df.groupby("slice"):
    ys = grp.set_index("view").loc[view_order, "R2_RF"].values
    axF1.plot([0, 1, 2], ys, color="#2C3E50", alpha=0.55, marker="o", markersize=3.5, lw=1.0)
for b, val in zip(bars, v_means.values):
    axF1.text(b.get_x() + b.get_width() / 2, val + 0.015, f"{val:.3f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
axF1.set_ylim(0, max(misty_r2_df["R2_RF"].max() + 0.08, 0.55))
axF1.set_ylabel("Spatial CV R²", fontsize=8.8, fontweight="bold")
axF1.set_title("F", loc="left", fontsize=14, fontweight="bold", pad=6)
axF1.spines["top"].set_visible(False)
axF1.spines["right"].set_visible(False)

# Bottom subpanel: Top predictors by view (stacked RF importance across Intra / Juxta / Para)
imp_piv = misty_imp_df.groupby(["feature", "view"])["rf_importance"].mean().unstack()
imp_piv["total"] = imp_piv.sum(axis=1)
top8 = imp_piv.sort_values("total", ascending=True).tail(8)
v_cols = ["Intraview (0 um)", "Juxtaview (<=130 um)", "Paraview (130-450 um)"]
v_colors = ["#7F8C8D", "#3498DB", "#E74C3C"]
left_acc = np.zeros(len(top8))
for vc, col in zip(v_cols, v_colors):
    vals = top8[vc].values
    axF2.barh(top8.index, vals, left=left_acc, color=col, height=0.68, label=vc.split(" ")[0], edgecolor="white", linewidth=0.4)
    left_acc += vals
axF2.set_xlabel("Mean Multi-View RF Importance", fontsize=8.8, fontweight="bold")
axF2.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.5, ncol=3)
axF2.spines["top"].set_visible(False)
axF2.spines["right"].set_visible(False)

png_out = os.path.join(OUT_DIR, "Fig_Spatial_Niche_Distance_MISTy.png")
pdf_out = os.path.join(OUT_DIR, "Fig_Spatial_Niche_Distance_MISTy.pdf")
fig.savefig(png_out, dpi=300)
fig.savefig(pdf_out)
plt.close(fig)
print(f"\nSaved figure to:\n  {png_out}\n  {pdf_out}")
print("DONE!")
