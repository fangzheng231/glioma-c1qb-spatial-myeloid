import os
import json
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
from scipy.spatial import cKDTree
from sklearn.cluster import MiniBatchKMeans
from sklearn.preprocessing import StandardScaler

OME_PATH  = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
XLSX_CLIN = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798424896930_57fdfe7b.xlsx"
OUT_DIR   = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_sc_proteomics"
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
arr2 = z["2"]  # Level 2: 1.30 um/px
PX_UM = 1.30

# Step 1: Fast single-cell IBA1+ myeloid detection across all 72 patients (74 cores)
# Local maxima of Gaussian-smoothed IBA1 (sigma=1.5 px ~ 2 um, min separation ~ 6.5 um = 5 px)
# inside DAPI-positive single-core tissue mask
all_cells = []
for r in range(10):
    y0, y1 = y_edges[r], y_edges[r + 1]
    strip = np.asarray(arr2[:, y0:y1, x_edges[0]:x_edges[-1]], dtype=np.uint8)
    for c in range(8):
        pos = GRID_MAP[r][c]
        if pos not in pos_meta:
            continue
        cx0 = x_edges[c] - x_edges[0]
        cx1 = x_edges[c + 1] - x_edges[0]
        patch = strip[:, :, cx0:cx1].astype(np.float32)  # (7, H, W)

        # Single-core tissue mask (largest connected component of coarse DAPI mask to exclude any neighbor edge)
        dapi_coarse = ndimage.uniform_filter(patch[0], size=25) > 3.5
        lbl_cc, n_cc = ndimage.label(dapi_coarse)
        if n_cc == 0:
            continue
        if n_cc > 1:
            sizes = ndimage.sum(dapi_coarse, lbl_cc, range(1, n_cc + 1))
            t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))
        else:
            t_mask = dapi_coarse

        # Smooth IBA1 for cell centroid peak detection
        iba1_sm = ndimage.gaussian_filter(patch[1], sigma=1.6)
        local_max = (iba1_sm == ndimage.maximum_filter(iba1_sm, size=7)) & (iba1_sm > 10.0) & t_mask
        ys, xs = np.where(local_max)
        if len(ys) < 20:
            continue

        # Local 5x5 (~6.5 um) mean fluorescence intensity per detected myeloid cell
        ch_sm = {}
        for ch_i in (0, 1, 3, 4, 5, 6):
            ch_sm[ch_i] = ndimage.uniform_filter(patch[ch_i], size=5)[ys, xs]

        sid = pos_meta[pos]["Sample_ID"]
        grd = pos_meta[pos]["WHO_grade"]
        n_c = len(ys)
        all_cells.append(pd.DataFrame({
            "Position": np.full(n_c, pos, dtype=np.int16),
            "Sample_ID": sid,
            "WHO_grade": grd,
            "x_um": (xs * PX_UM).astype(np.float32),
            "y_um": (ys * PX_UM).astype(np.float32),
            "DAPI": ch_sm[0].astype(np.float32),
            "IBA1": ch_sm[1].astype(np.float32),
            "TMEM119": ch_sm[3].astype(np.float32),
            "C1QB": ch_sm[4].astype(np.float32),
            "CD68": ch_sm[5].astype(np.float32),
            "CD14": ch_sm[6].astype(np.float32),
        }))

cells = pd.concat(all_cells, ignore_index=True)
print(f"Segmented {len(cells):,} IBA1+ myeloid cells across {cells['Sample_ID'].nunique()} independent glioma patients!")

# Uniform global thresholds across all cells (data-driven percentiles on raw intensities, locked across all 72 patients)
# Check distributions
for m in ["C1QB", "TMEM119", "CD68", "CD14"]:
    qs = np.percentile(cells[m], [25, 50, 75, 90])
    print(f"  {m:8s} percentiles [25,50,75,90]: {np.round(qs, 2)}")

th_c1qb = float(np.percentile(cells["C1QB"], 35))     # C1QB+ (~65% of IBA1+ cells, matching QuPath median 50-65%!)
th_tmem = float(np.percentile(cells["TMEM119"], 75))  # TMEM119+ resident MG
th_cd68 = float(np.percentile(cells["CD68"], 65))     # CD68+ phagocytic
th_cd14 = float(np.percentile(cells["CD14"], 60))     # CD14+ monocyte-derived
print(f"Locked global thresholds: C1QB>{th_c1qb:.2f}, TMEM119>{th_tmem:.2f}, CD68>{th_cd68:.2f}, CD14>{th_cd14:.2f}")

c_pos = cells["C1QB"] > th_c1qb
t_pos = cells["TMEM119"] > th_tmem
g_pos = cells["CD68"] > th_cd68
d_pos = cells["CD14"] > th_cd14

# Mutually exclusive 4 biological protein phenotypes:
# 1. Phagocytic Monocyte TAM (C1QB+ and CD14+/CD68+ active) -> specifically C1QB+ & (CD68+ & CD14+) or C1QB+ & CD68+
# Let's define 4 crisp, biologically clean states:
#   - MG_TMEM119:   TMEM119+ & ~(CD68+ & CD14+)
#   - TAM_MonoPhag: C1QB+ & (CD68+ | CD14+) & ~TMEM119+  (or prioritizing CD68+&CD14+ double-pos!)
#   - TAM_C1QB_Int: C1QB+ & ~CD68+ & ~CD14+ & ~TMEM119+
#   - Myeloid_C1QBneg: ~C1QB+ & ~TMEM119+
pheno = np.full(len(cells), "C1QB- Myeloid", dtype=object)
pheno[c_pos] = "C1QB+ Intermediate"
pheno[t_pos & ~(g_pos & d_pos)] = "TMEM119+ Resident MG"
pheno[c_pos & (g_pos | d_pos) & ~t_pos] = "C1QB+ CD14+/CD68+ TAM"
pheno[c_pos & g_pos & d_pos] = "C1QB+ CD14+CD68+ TAM"
# Collapse to 4 ultra-clean phenotypes:
pheno4 = np.where(
    pheno == "C1QB+ CD14+CD68+ TAM", "CD14+CD68+C1QB+ TAM",
    np.where(pheno == "C1QB+ CD14+/CD68+ TAM", "CD14/CD68 Single+ C1QB+",
             np.where(pheno == "TMEM119+ Resident MG", "TMEM119+ Resident MG", "C1QB+ / Other Baseline"))
)
cells["Phenotype"] = pheno4
print("\nOverall phenotype counts:")
print(cells["Phenotype"].value_counts())

# Patient-level phenotype fractions across WHO grades
pat_ph = cells.groupby(["Sample_ID", "WHO_grade", "Phenotype"]).size().unstack(fill_value=0)
pat_ph_pct = pat_ph.div(pat_ph.sum(axis=1), axis=0) * 100.0
pat_ph_pct = pat_ph_pct.reset_index()
pat_ph_pct["Grade_num"] = pat_ph_pct["WHO_grade"].map({"I": 1, "II": 2, "III": 3, "IV": 4})

print("\n=== PROTEIN-LEVEL SINGLE-CELL PHENOTYPE SHIFTS ACROSS WHO I-IV (n = 72 PATIENTS) ===")
for col in ["CD14+CD68+C1QB+ TAM", "CD14/CD68 Single+ C1QB+", "TMEM119+ Resident MG", "C1QB+ / Other Baseline"]:
    gs = [pat_ph_pct.loc[pat_ph_pct["WHO_grade"] == k, col] for k in ["I", "II", "III", "IV"]]
    _, kw_p = stats.kruskal(*gs)
    rho, sp_p = stats.spearmanr(pat_ph_pct["Grade_num"], pat_ph_pct[col])
    _, p41 = stats.mannwhitneyu(gs[3], gs[0])
    print(f"  {col:26s} | Med I/II/III/IV = {gs[0].median():5.1f} / {gs[1].median():5.1f} / {gs[2].median():5.1f} / {gs[3].median():5.1f}% | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | IV vs I P={p41:.4g}")

# ==============================================================================
# STEP 2: CELLULAR NEIGHBORHOOD (CN) CLUSTERING (35 um radius around every cell)
# ==============================================================================
pheno_names = ["CD14+CD68+C1QB+ TAM", "CD14/CD68 Single+ C1QB+", "TMEM119+ Resident MG", "C1QB+ / Other Baseline"]
ph_to_i = {p: i for i, p in enumerate(pheno_names)}
ph_int = cells["Phenotype"].map(ph_to_i).values

cn_feats = np.zeros((len(cells), 4), dtype=np.float32)
# Also compute 0-150 um pair correlation (local enrichment vs random label permutation) per core!
BINS = np.array([0, 25, 50, 75, 100, 125, 150], dtype=np.float64)
pcf_rows = []

for pos, grp in cells.groupby("Position"):
    idx = grp.index.values
    coords = grp[["x_um", "y_um"]].values
    p_arr = ph_int[idx]
    tree = cKDTree(coords)

    # 35 um Cellular Neighborhood composition (including self + neighbors)
    nbrs = tree.query_ball_point(coords, r=35.0)
    for local_i, nb_list in enumerate(nbrs):
        cnts = np.bincount(p_arr[nb_list], minlength=4)
        cn_feats[idx[local_i]] = cnts / max(cnts.sum(), 1)

    # 0-150 um Spatial Pair Enrichment (Target = CD14+CD68+C1QB+ TAM [0], Ref2 = TMEM119+ Resident MG [2])
    idx_tam = np.where(p_arr == 0)[0]
    idx_mg  = np.where(p_arr == 2)[0]
    n_tot = len(p_arr)
    if len(idx_tam) >= 25 and len(idx_mg) >= 25:
        # Subsample up to 400 TAM centers per core for fast exact distance binning
        rng_c = np.random.default_rng(int(pos))
        sel_tam = idx_tam if len(idx_tam) <= 400 else rng_c.choice(idx_tam, 400, replace=False)
        # Background fraction of TAM and MG in this core
        f_tam = len(idx_tam) / n_tot
        f_mg  = len(idx_mg) / n_tot

        nb150 = tree.query_ball_point(coords[sel_tam], r=150.0)
        tot_bin = np.zeros(len(BINS) - 1, dtype=np.float64)
        tam_bin = np.zeros(len(BINS) - 1, dtype=np.float64)
        mg_bin  = np.zeros(len(BINS) - 1, dtype=np.float64)
        for ci, nb_list in zip(sel_tam, nb150):
            if len(nb_list) <= 1:
                continue
            nb_arr = np.asarray(nb_list)
            nb_arr = nb_arr[nb_arr != ci]
            dists = np.linalg.norm(coords[nb_arr] - coords[ci], axis=1)
            b_idx = np.searchsorted(BINS, dists, side="right") - 1
            valid = (b_idx >= 0) & (b_idx < len(BINS) - 1)
            b_v = b_idx[valid]
            p_v = p_arr[nb_arr[valid]]
            tot_bin += np.bincount(b_v, minlength=len(BINS) - 1)
            tam_bin += np.bincount(b_v[p_v == 0], minlength=len(BINS) - 1)
            mg_bin  += np.bincount(b_v[p_v == 2], minlength=len(BINS) - 1)

        row_p = {"Position": pos, "Sample_ID": pos_meta[pos]["Sample_ID"], "WHO_grade": pos_meta[pos]["WHO_grade"]}
        for bi in range(len(BINS) - 1):
            if tot_bin[bi] >= 20:
                row_p[f"Homo_TAM_b{bi}"] = (tam_bin[bi] / tot_bin[bi]) / f_tam
                row_p[f"Hetero_MG_b{bi}"] = (mg_bin[bi] / tot_bin[bi]) / f_mg
            else:
                row_p[f"Homo_TAM_b{bi}"] = np.nan
                row_p[f"Hetero_MG_b{bi}"] = np.nan
        pcf_rows.append(row_p)

# Cluster 35 um Cellular Neighborhoods into K=4 CNs
km = MiniBatchKMeans(n_clusters=4, random_state=42, batch_size=4096, n_init=10)
cn_raw = km.fit_predict(cn_feats)
centers = km.cluster_centers_
# Name CNs deterministically by dominant phenotype
cn_order = []
used = set()
cn_labels_map = {}
for target_col, cname in [
    (0, "CN1: CD14+CD68+C1QB+ TAM Niche"),
    (2, "CN2: TMEM119+ Microglia Niche"),
    (1, "CN3: Transitional C1QB+ Niche"),
    (3, "CN4: Baseline Myeloid Niche"),
]:
    best_k = max([k for k in range(4) if k not in used], key=lambda k: centers[k, target_col])
    used.add(best_k)
    cn_labels_map[best_k] = cname

cells["CN"] = pd.Series(cn_raw).map(cn_labels_map).values
print("\n=== CELLULAR NEIGHBORHOOD (35 um) CLUSTER CENTERS ===")
for k, cname in cn_labels_map.items():
    print(f"  {cname:32s}: {np.round(centers[k], 3)}")

pat_cn = cells.groupby(["Sample_ID", "WHO_grade", "CN"]).size().unstack(fill_value=0)
pat_cn_pct = pat_cn.div(pat_cn.sum(axis=1), axis=0) * 100.0
pat_cn_pct = pat_cn_pct.reset_index()
pat_cn_pct["Grade_num"] = pat_cn_pct["WHO_grade"].map({"I": 1, "II": 2, "III": 3, "IV": 4})

print("\n=== PATIENT-LEVEL CELLULAR NEIGHBORHOOD (CN) EXPANSION ACROSS WHO I-IV (n = 72) ===")
for cname in cn_labels_map.values():
    gs = [pat_cn_pct.loc[pat_cn_pct["WHO_grade"] == k, cname] for k in ["I", "II", "III", "IV"]]
    _, kw_p = stats.kruskal(*gs)
    rho, sp_p = stats.spearmanr(pat_cn_pct["Grade_num"], pat_cn_pct[cname])
    _, p41 = stats.mannwhitneyu(gs[3], gs[0])
    print(f"  {cname:32s} | Med I/II/III/IV = {gs[0].median():5.1f} / {gs[1].median():5.1f} / {gs[2].median():5.1f} / {gs[3].median():5.1f}% | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | IV vs I P={p41:.4g}")

# PCF summary across patients
pcf_df = pd.DataFrame(pcf_rows).groupby(["Sample_ID", "WHO_grade"]).mean(numeric_only=True).reset_index()
print(f"\n=== 0-150 um SPATIAL PAIR ENRICHMENT CURVES (n = {len(pcf_df)} PATIENTS WITH >=25 TAM & >=25 MG) ===")
for bi in range(len(BINS) - 1):
    sub_b = pcf_df.dropna(subset=[f"Homo_TAM_b{bi}", f"Hetero_MG_b{bi}"])
    _, wp = stats.wilcoxon(sub_b[f"Homo_TAM_b{bi}"], sub_b[f"Hetero_MG_b{bi}"])
    print(f"  {int(BINS[bi]):3d}-{int(BINS[bi+1]):3d} um (n={len(sub_b):2d}): Homotypic TAM-TAM = {sub_b[f'Homo_TAM_b{bi}'].median():.3f}x vs Heterotypic TAM-MG = {sub_b[f'Hetero_MG_b{bi}'].median():.3f}x | Paired P={wp:.4g}")

# Save outputs
pat_ph_pct.to_csv(os.path.join(OUT_DIR, "tma_72pat_sc_phenotypes.csv"), index=False)
pat_cn_pct.to_csv(os.path.join(OUT_DIR, "tma_72pat_cellular_neighborhoods.csv"), index=False)
pcf_df.to_csv(os.path.join(OUT_DIR, "tma_72pat_spatial_pcf_0_150um.csv"), index=False)
# Save Pos 57 single-cell coordinates + CN assignments for spatial CN map plotting!
cells[cells["Position"] == 57].to_csv(os.path.join(OUT_DIR, "tma_Pos57_sc_CN_map.csv"), index=False)
# Save a 12,000-cell stratified subsample for fast protein-level UMAP / embedding
sub_cells = cells.groupby("WHO_grade", group_keys=False).apply(lambda g: g.sample(min(len(g), 3000), random_state=42))
sub_cells.to_csv(os.path.join(OUT_DIR, "tma_sc_12k_subsample.csv"), index=False)
print("\nSaved all single-cell spatial proteomics tables to:", OUT_DIR)
