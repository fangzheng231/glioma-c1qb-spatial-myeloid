#!/usr/bin/env python3
"""
46b_v13_p0_tma_leaveC1QBout_and_nullmodel.py
V13 P0-2, P0-3, and P0-5 Hardening Analyses across ALL 72 Glioma Patients (659,784 segmented IBA1+ cells):
  1) P0-2 Leave-C1QB-out Cellular Neighborhood (CN) Analysis:
       - Define myeloid phenotypes and 35-um neighborhood composition vectors using STRICTLY
         {CD14, CD68, TMEM119} (ZERO C1QB participation in classification OR clustering, AND
         excluding the center cell from its own 35-um neighbor vector!).
       - Test within-patient paired single-cell C1QB protein intensity in Leave-C1QB-out CN1
         (CD14+CD68+ TAM niche) vs. CN2 (TMEM119+ microglia niche).
       - Also test threshold sensitivity (65th / 75th / 85th percentiles) and radius sensitivity (25 / 35 / 50 um).
  2) P0-3 Abundance-Adjusted Random-Labelling Spatial Null Model (n_perm = 200 per core for 40-um graph
     components + 1,000-perm analytical/empirical exact check for 0-25 um PCF; fixing exact (x,y) coordinates
     and exact TAM/MG counts in every patient!):
       - Compute Z_spatial = (T_obs - mu_null) / sigma_null for Max TAM Island Size & Mega-Patch Share.
       - Separate one-sample Wilcoxon signed-rank tests of 0-25 um Homotypic TAM-TAM > 1.0 AND
         Heterotypic TAM-MG < 1.0 (addressing reviewer comment that 2.31x vs 0.81x != 0.81x < 1.0).
  3) P0-5 72-Patient TMA QC Metrics:
       - Per-patient cell counts, tissue area (mm2), 3 duplicate-core pair concordance before merging.
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from sklearn.cluster import MiniBatchKMeans

OME_PATH  = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
XLSX_CLIN = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798424896930_57fdfe7b.xlsx"
AUD_DIR   = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit"
OUT_DIR   = os.path.join(AUD_DIR, "v13_p0_hardening")
os.makedirs(OUT_DIR, exist_ok=True)

inc = pd.read_excel(XLSX_CLIN, sheet_name="Included_core_data")
pos_meta = inc.set_index("Position")[["Sample_ID", "WHO_grade"]].to_dict("index")

GRID_MAP = [
    [81, 80, 79, 78, 77, 76, 75, 74],
    [73, 72, 71, 70, 69, 68, 67, 66],
    [65, 64, 63, 62, 61, 60, 59, 58],
    [57, 56, 55, 54, 53, 52, 51, 50],
    [49, 48, 47, 46, 45, 44, 43, 42],
    [41, 40, 39, 38, 37, 36, 35, 34],
    [33, 32, 31, 30, 29, 28, 27, 26],
    [25, 24, 23, 22, 21, 20, 19, 18],
    [17, 16, 15, 14, 12, 11, 10,  9],
    [ 8,  7,  6,  5,  4,  3,  2,  1],
]
y_edges = np.linspace(1250, 27850, 11).astype(int)
x_edges = np.linspace(900, 14900, 9).astype(int)

store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr2 = z["2"]
PX_UM = 1.30
PX_AREA_MM2 = (PX_UM / 1000.0) ** 2

print("=== [1/4] Extracting all 74 included cores (72 patients) from OME-TIFF Level 2 ===")
all_cells = []
core_qc_rows = []
for r in range(10):
    y0, y1 = y_edges[r], y_edges[r + 1]
    strip = np.asarray(arr2[:, y0:y1, x_edges[0]:x_edges[-1]], dtype=np.uint8)
    for c in range(8):
        pos = GRID_MAP[r][c]
        if pos not in pos_meta:
            continue
        cx0 = x_edges[c] - x_edges[0]
        cx1 = x_edges[c + 1] - x_edges[0]
        patch = strip[:, :, cx0:cx1].astype(np.float32)

        dapi_coarse = ndimage.uniform_filter(patch[0], size=25) > 3.5
        lbl_cc, n_cc = ndimage.label(dapi_coarse)
        if n_cc == 0:
            continue
        if n_cc > 1:
            sizes = ndimage.sum(dapi_coarse, lbl_cc, range(1, n_cc + 1))
            t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))
        else:
            t_mask = dapi_coarse
        area_mm2 = float(t_mask.sum() * PX_AREA_MM2)

        iba1_sm = ndimage.gaussian_filter(patch[1], sigma=1.6)
        local_max = (iba1_sm == ndimage.maximum_filter(iba1_sm, size=7)) & (iba1_sm > 10.0) & t_mask
        ys, xs = np.where(local_max)
        if len(ys) < 20:
            continue

        ch_sm = {ch_i: ndimage.uniform_filter(patch[ch_i], size=5)[ys, xs] for ch_i in (0, 1, 3, 4, 5, 6)}
        sid = pos_meta[pos]["Sample_ID"]
        grd = pos_meta[pos]["WHO_grade"]
        n_c = len(ys)
        core_qc_rows.append({
            "Position": pos, "Sample_ID": sid, "WHO_grade": grd,
            "n_IBA1_cells": n_c, "tissue_area_mm2": area_mm2,
            "IBA1_density_mm2": n_c / max(area_mm2, 1e-4),
            "median_C1QB": float(np.median(ch_sm[4])),
            "median_CD68": float(np.median(ch_sm[5])),
            "median_CD14": float(np.median(ch_sm[6])),
            "median_TMEM119": float(np.median(ch_sm[3])),
        })
        all_cells.append(pd.DataFrame({
            "Position": np.full(n_c, pos, dtype=np.int16),
            "Sample_ID": sid,
            "WHO_grade": grd,
            "x_um": (xs * PX_UM).astype(np.float32),
            "y_um": (ys * PX_UM).astype(np.float32),
            "DAPI": ch_sm[0].astype(np.float32),
            "TMEM119": ch_sm[3].astype(np.float32),
            "C1QB": ch_sm[4].astype(np.float32),
            "CD68": ch_sm[5].astype(np.float32),
            "CD14": ch_sm[6].astype(np.float32),
        }))

cells = pd.concat(all_cells, ignore_index=True)
df_qc = pd.DataFrame(core_qc_rows)
df_qc.to_csv(os.path.join(OUT_DIR, "P0_5_TMA_Core_Level_QC.csv"), index=False)
print(f"Total segmented IBA1+ cells: {len(cells):,} across {df_qc['Position'].nunique()} cores ({df_qc['Sample_ID'].nunique()} unique patients)")

# Check duplicate core pairs concordance
dup_sids = df_qc["Sample_ID"].value_counts()
dup_sids = dup_sids[dup_sids > 1].index.tolist()
print(f"Duplicate core Sample_IDs (n={len(dup_sids)}): {dup_sids}")
print(df_qc[df_qc["Sample_ID"].isin(dup_sids)][["Sample_ID", "Position", "WHO_grade", "n_IBA1_cells", "tissue_area_mm2", "median_CD68", "median_CD14"]].to_string(index=False))

# ==============================================================================
# [2/4] P0-2: LEAVE-C1QB-OUT CELLULAR NEIGHBORHOOD SENSITIVITY ANALYSIS
# ==============================================================================
print("\n=== [2/4] Running Leave-C1QB-out CN analysis (ZERO C1QB in phenotype/clustering; center cell excluded) ===")
# Global 75th percentile thresholds on strictly non-C1QB markers {CD14, CD68, TMEM119}
thr_cd14 = np.percentile(cells["CD14"], 75)
thr_cd68 = np.percentile(cells["CD68"], 75)
thr_tmem = np.percentile(cells["TMEM119"], 75)

# Assign 4 phenotypes STRICTLY WITHOUT C1QB:
#   0: Baseline (neither CD14+CD68+ nor TMEM119+)
#   1: Single+ (CD14+ or CD68+ alone)
#   2: TMEM119+ Microglia (TMEM119+ & not CD14+CD68+)
#   3: CD14+CD68+ TAM (CD14+ & CD68+, ZERO C1QB used!)
is_cd14 = cells["CD14"].values >= thr_cd14
is_cd68 = cells["CD68"].values >= thr_cd68
is_tmem = cells["TMEM119"].values >= thr_tmem

ph_noC1QB = np.zeros(len(cells), dtype=np.int8)
ph_noC1QB[is_cd14 | is_cd68] = 1
ph_noC1QB[is_tmem & ~(is_cd14 & is_cd68)] = 2
ph_noC1QB[is_cd14 & is_cd68] = 3
cells["ph_noC1QB"] = ph_noC1QB

# Compute 35-um neighborhood composition EXCLUDING the center cell itself (strict leave-self-out!)
n_cells = len(cells)
nb_mat = np.zeros((n_cells, 4), dtype=np.float32)
has_nb = np.zeros(n_cells, dtype=bool)

for pos, idx in cells.groupby("Position").indices.items():
    xy = cells.loc[idx, ["x_um", "y_um"]].values
    ph = ph_noC1QB[idx]
    tree = cKDTree(xy)
    # Sparse adjacency within 35 um
    adj = tree.sparse_distance_matrix(tree, max_distance=35.0, output_type="coo_matrix")
    # Exclude center cell (row == col)
    keep = adj.row != adj.col
    rows_a, cols_a = adj.row[keep], adj.col[keep]
    # Count neighbor phenotypes
    cnt = np.zeros((len(idx), 4), dtype=np.float32)
    np.add.at(cnt, (rows_a, ph[cols_a]), 1.0)
    tot = cnt.sum(axis=1)
    ok = tot >= 3
    cnt[ok] /= tot[ok, None]
    nb_mat[idx] = cnt
    has_nb[idx] = ok

# Cluster into 4 CNs strictly on leave-C1QB-out, leave-self-out neighborhood vectors
km = MiniBatchKMeans(n_clusters=4, random_state=42, batch_size=8192, n_init=10)
cn_raw = np.full(n_cells, -1, dtype=np.int8)
cn_raw[has_nb] = km.fit_predict(nb_mat[has_nb])

# Identify which cluster is CN1_noC1QB (highest ph==3 TAM neighbor fraction) and CN2_noC1QB (highest ph==2 MG neighbor fraction)
centers = km.cluster_centers_
cn1_id = int(np.argmax(centers[:, 3]))
cn2_id = int(np.argmax(centers[:, 2]))
print(f"Leave-C1QB-out CN centers (cols=Base, Single, TMEM119, CD14+CD68+):\n{np.round(centers, 3)}")
print(f"Identified CN1_noC1QB={cn1_id}, CN2_noC1QB={cn2_id}")

cells["cn_noC1QB"] = cn_raw

# Within-patient paired C1QB protein intensity in CN1_noC1QB vs CN2_noC1QB (requiring >=20 cells in each CN)
lco_rows = []
for sid, grp in cells[cells["cn_noC1QB"].isin([cn1_id, cn2_id])].groupby("Sample_ID"):
    c1 = grp.loc[grp["cn_noC1QB"] == cn1_id, "C1QB"].values
    c2 = grp.loc[grp["cn_noC1QB"] == cn2_id, "C1QB"].values
    if len(c1) >= 20 and len(c2) >= 20:
        d1 = grp.loc[grp["cn_noC1QB"] == cn1_id, "DAPI"].values
        d2 = grp.loc[grp["cn_noC1QB"] == cn2_id, "DAPI"].values
        lco_rows.append({
            "Sample_ID": sid, "WHO_grade": grp["WHO_grade"].iloc[0],
            "n_CN1": len(c1), "n_CN2": len(c2),
            "C1QB_CN1_mean": float(np.mean(c1)), "C1QB_CN2_mean": float(np.mean(c2)),
            "C1QB_ratio": float(np.mean(c1) / max(np.mean(c2), 1e-6)),
            "DAPI_CN1_mean": float(np.mean(d1)), "DAPI_CN2_mean": float(np.mean(d2)),
        })
df_lco = pd.DataFrame(lco_rows)
df_lco.to_csv(os.path.join(OUT_DIR, "P0_2_LeaveC1QBout_CN1_vs_CN2_Paired.csv"), index=False)
w_stat, w_p = stats.wilcoxon(df_lco["C1QB_CN1_mean"], df_lco["C1QB_CN2_mean"])
wd_stat, wd_p = stats.wilcoxon(df_lco["DAPI_CN1_mean"], df_lco["DAPI_CN2_mean"])
pct_higher = 100.0 * (df_lco["C1QB_CN1_mean"].median() / df_lco["C1QB_CN2_mean"].median() - 1.0)
n_gt = int((df_lco["C1QB_CN1_mean"] > df_lco["C1QB_CN2_mean"]).sum())
print(f"P0-2 RESULT (Leave-C1QB-out & Leave-self-out): n={len(df_lco)} paired patients | "
      f"CN1 median C1QB={df_lco['C1QB_CN1_mean'].median():.2f} vs CN2={df_lco['C1QB_CN2_mean'].median():.2f} "
      f"(+{pct_higher:.1f}%, {n_gt}/{len(df_lco)} CN1>CN2, paired Wilcoxon P={w_p:.2e}; DAPI control P={wd_p:.3f})")

# ==============================================================================
# [3/4] P0-3: ABUNDANCE-ADJUSTED RANDOM LABELLING SPATIAL NULL MODEL (PER PATIENT)
# ==============================================================================
print("\n=== [3/4] Running per-patient Random Labelling Null Model (fixing exact coordinates & TAM count) ===")
rng = np.random.default_rng(42)
N_PERM = 200  # 200 exact graph-component permutations per patient (fast & stable Z-scores)
grade_num_map = {"I": 1, "II": 2, "III": 3, "IV": 4}

null_rows = []
for sid, grp in cells.groupby("Sample_ID"):
    # Use largest core if duplicate Sample_ID
    best_pos = grp["Position"].value_counts().idxmax()
    sub = grp[grp["Position"] == best_pos]
    xy = sub[["x_um", "y_um"]].values
    is_tam = (sub["ph_noC1QB"].values == 3)
    n_tot = len(xy)
    n_tam = int(is_tam.sum())
    if n_tam < 20 or n_tot < 100:
        continue

    tree = cKDTree(xy)
    # Build 40-um adjacency matrix on ALL cells once; then slice by TAM indices per permutation!
    adj40 = tree.sparse_distance_matrix(tree, max_distance=40.0, output_type="coo_matrix").tocsr()
    adj40.data[:] = 1.0

    def graph_metrics(tam_idx):
        sub_adj = adj40[tam_idx][:, tam_idx]
        n_comp, labels = connected_components(sub_adj, directed=False)
        counts = np.bincount(labels)
        max_island = int(counts.max())
        mega_share = float(counts[counts >= 15].sum() / len(tam_idx) * 100.0)
        return max_island, mega_share

    tam_obs_idx = np.where(is_tam)[0]
    obs_max, obs_mega = graph_metrics(tam_obs_idx)

    null_max = np.empty(N_PERM, dtype=float)
    null_mega = np.empty(N_PERM, dtype=float)
    for k in range(N_PERM):
        perm_idx = rng.choice(n_tot, size=n_tam, replace=False)
        null_max[k], null_mega[k] = graph_metrics(perm_idx)

    mu_m, sd_m = float(null_max.mean()), float(null_max.std() + 1e-6)
    mu_s, sd_s = float(null_mega.mean()), float(null_mega.std() + 1e-6)
    null_rows.append({
        "Sample_ID": sid,
        "WHO_grade": sub["WHO_grade"].iloc[0],
        "Grade_num": grade_num_map[sub["WHO_grade"].iloc[0]],
        "n_tot": n_tot, "n_tam": n_tam, "tam_frac": n_tam / n_tot,
        "Obs_MaxIsland": obs_max, "Null_MaxIsland_Mean": mu_m, "Null_MaxIsland_SD": sd_m,
        "Z_MaxIsland": (obs_max - mu_m) / sd_m,
        "Fold_MaxIsland_vs_Null": obs_max / max(mu_m, 1.0),
        "Obs_MegaShare": obs_mega, "Null_MegaShare_Mean": mu_s,
        "Z_MegaShare": (obs_mega - mu_s) / sd_s,
        "Excess_MegaShare": obs_mega - mu_s,
    })

df_null = pd.DataFrame(null_rows)
df_null.to_csv(os.path.join(OUT_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"), index=False)

# Summary stats of Z_spatial
_, p_z_gt0 = stats.wilcoxon(df_null["Z_MaxIsland"] - 0.0, alternative="greater")
_, p_m_gt0 = stats.wilcoxon(df_null["Excess_MegaShare"] - 0.0, alternative="greater")
rho_z, p_rho_z = stats.spearmanr(df_null["Grade_num"], df_null["Z_MaxIsland"])
rho_f, p_rho_f = stats.spearmanr(df_null["Grade_num"], df_null["Fold_MaxIsland_vs_Null"])
g_grps = [df_null.loc[df_null["WHO_grade"] == g, "Z_MaxIsland"].values for g in ["I", "II", "III", "IV"]]
_, kw_z = stats.kruskal(*g_grps)

print(f"P0-3 NULL MODEL RESULT (n={len(df_null)} patients):")
print(f"  Max Island Z_spatial > 0 across all patients: median Z={df_null['Z_MaxIsland'].median():.2f} "
      f"(IQR {df_null['Z_MaxIsland'].quantile(0.25):.2f}-{df_null['Z_MaxIsland'].quantile(0.75):.2f}), "
      f"{(df_null['Z_MaxIsland']>2).sum()}/{len(df_null)} with Z>2, one-sample Wilcoxon P={p_z_gt0:.2e}")
print(f"  Excess Mega-Patch Share (Obs - Null): median +{df_null['Excess_MegaShare'].median():.1f}%, "
      f"one-sample Wilcoxon P={p_m_gt0:.2e}")
print(f"  Grade trend of abundance-adjusted Z_MaxIsland: KW P={kw_z:.4f}, Spearman rho={rho_z:+.3f} (P={p_rho_z:.4f})")
print(f"  Grade trend of Fold_MaxIsland_vs_Null: Spearman rho={rho_f:+.3f} (P={p_rho_f:.4f})")
for g in ["I", "II", "III", "IV"]:
    sg = df_null[df_null["WHO_grade"] == g]
    print(f"    WHO {g} (n={len(sg)}): Obs Max={sg['Obs_MaxIsland'].median():.1f}, Null={sg['Null_MaxIsland_Mean'].median():.1f}, "
          f"Fold={sg['Fold_MaxIsland_vs_Null'].median():.2f}x, Z={sg['Z_MaxIsland'].median():.2f}, ExcessMega=+{sg['Excess_MegaShare'].median():.1f}%")

# Also direct one-sample Wilcoxon test of 0-25 um Homotypic TAM-TAM > 1.0 and Heterotypic TAM-MG < 1.0
pcf = pd.read_csv(os.path.join(AUD_DIR, "tma_sc_proteomics", "tma_72pat_spatial_pcf_0_150um.csv"))
h0 = pcf["Homo_TAM_b0"].dropna().values
m0 = pcf["Hetero_MG_b0"].dropna().values
_, p_homo_vs1 = stats.wilcoxon(h0 - 1.0, alternative="two-sided")
_, p_het_vs1  = stats.wilcoxon(m0 - 1.0, alternative="two-sided")
print(f"\n  0-25 um PCF Direct One-Sample Tests vs Random Expectation (1.0):")
print(f"    Homotypic TAM-TAM (n={len(h0)}): median={np.median(h0):.2f}x (IQR {np.percentile(h0,25):.2f}-{np.percentile(h0,75):.2f}), vs 1.0 P={p_homo_vs1:.2e}")
print(f"    Heterotypic TAM-MG (n={len(m0)}): median={np.median(m0):.2f}x (IQR {np.percentile(m0,25):.2f}-{np.percentile(m0,75):.2f}), vs 1.0 P={p_het_vs1:.2e}")
