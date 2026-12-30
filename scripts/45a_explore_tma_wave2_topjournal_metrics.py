import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
from scipy.spatial import cKDTree

OME_PATH  = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
XLSX_CLIN = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798424896930_57fdfe7b.xlsx"
OUT_DIR   = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\tma_deep_discovery"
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
TH_C1QB, TH_TMEM, TH_CD68, TH_CD14 = 5.36, 4.20, 3.20, 6.84
CENTERS = np.array([
    [0.725, 0.105, 0.060, 0.110],  # 0 = CN1
    [0.065, 0.025, 0.743, 0.168],  # 1 = CN2
    [0.223, 0.251, 0.120, 0.405],  # 2 = CN3
    [0.030, 0.044, 0.037, 0.890],  # 3 = CN4
])

def gini_coef(x):
    x = np.sort(np.asarray(x, dtype=np.float64))
    x = x[x >= 0]
    if len(x) < 2 or x.sum() == 0:
        return np.nan
    n = len(x)
    return float((2 * np.sum(np.arange(1, n + 1) * x)) / (n * x.sum()) - (n + 1) / n)

rows = []
shell_rows = []
SHELL_BINS = np.array([0, 25, 50, 100, 150, 250, 400], dtype=np.float64)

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

        iba1_sm = ndimage.gaussian_filter(patch[1], sigma=1.6)
        local_max = (iba1_sm == ndimage.maximum_filter(iba1_sm, size=7)) & (iba1_sm > 10.0) & t_mask
        ys, xs = np.where(local_max)
        if len(ys) < 30:
            continue

        ch = {ch_i: ndimage.uniform_filter(patch[ch_i], size=5)[ys, xs] for ch_i in (0, 1, 2, 3, 4, 5, 6)}
        c_pos = ch[4] > TH_C1QB
        t_pos = ch[3] > TH_TMEM
        g_pos = ch[5] > TH_CD68
        d_pos = ch[6] > TH_CD14

        n_tot = len(ys)
        ph_int = np.full(n_tot, 3, dtype=np.int8)
        ph_int[t_pos & ~(g_pos & d_pos)] = 2
        ph_int[c_pos & (g_pos | d_pos) & ~t_pos] = 1
        ph_int[c_pos & g_pos & d_pos] = 0

        coords = np.column_stack([xs * PX_UM, ys * PX_UM])
        tree = cKDTree(coords)
        nbrs = tree.query_ball_point(coords, r=35.0)
        cn_feats = np.zeros((n_tot, 4), dtype=np.float32)
        for i, nb in enumerate(nbrs):
            cnts = np.bincount(ph_int[nb], minlength=4)
            cn_feats[i] = cnts / max(cnts.sum(), 1)
        cn_id = np.argmin(np.linalg.norm(cn_feats[:, None, :] - CENTERS[None, :, :], axis=2), axis=1)

        # ------------------------------------------------------------------
        # METRIC 1: Single-Cell Protein Coordination Rewiring (C1QB partner shift!)
        # ------------------------------------------------------------------
        r_c1q_cd14 = stats.spearmanr(ch[4], ch[6])[0]
        r_c1q_cd68 = stats.spearmanr(ch[4], ch[5])[0]
        r_c1q_tmem = stats.spearmanr(ch[4], ch[3])[0]
        rewire_idx = r_c1q_cd14 - r_c1q_tmem  # >0: C1QB preferentially coupled to CD14 over TMEM119!

        # ------------------------------------------------------------------
        # METRIC 2: Spatial Graph Assortativity of C1QB, CD14, CD68, TMEM119 (35 um graph)
        # Pearson r between node intensity and neighbor mean intensity!
        # ------------------------------------------------------------------
        edge_i, edge_j = [], []
        for i, nb in enumerate(nbrs):
            for j in nb:
                if j > i:
                    edge_i.append(i); edge_j.append(j)
        if len(edge_i) >= 50:
            ei = np.asarray(edge_i); ej = np.asarray(edge_j)
            assort_c1q  = float(np.corrcoef(ch[4][ei], ch[4][ej])[0, 1])
            assort_cd14 = float(np.corrcoef(ch[6][ei], ch[6][ej])[0, 1])
            assort_cd68 = float(np.corrcoef(ch[5][ei], ch[5][ej])[0, 1])
            assort_tmem = float(np.corrcoef(ch[3][ei], ch[3][ej])[0, 1])
        else:
            assort_c1q = assort_cd14 = assort_cd68 = assort_tmem = np.nan

        # ------------------------------------------------------------------
        # METRIC 3: TAM Island / Patch Morphology (Connected Components of CD14+CD68+C1QB+ TAMs within 40 um!)
        # Do high-grade tumors form MORE islands or LARGER coalescing mega-islands?
        # ------------------------------------------------------------------
        tam_idx = np.where(ph_int == 0)[0]
        n_islands = 0
        max_island = 0
        med_island = 0.0
        frac_in_mega = 0.0  # fraction of TAMs inside cohesive mega-islands (>= 15 cells)
        if len(tam_idx) >= 5:
            t_tree = cKDTree(coords[tam_idx])
            pairs = t_tree.query_pairs(r=40.0)
            # Union-Find for fast connected components
            parent = list(range(len(tam_idx)))
            def find(a):
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                return a
            for a, b in pairs:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
            comp_sizes = pd.Series([find(a) for a in range(len(tam_idx))]).value_counts().values
            cohesive = comp_sizes[comp_sizes >= 5]
            n_islands = len(cohesive)
            max_island = int(comp_sizes.max())
            med_island = float(np.median(cohesive)) if len(cohesive) > 0 else 0.0
            frac_in_mega = float(comp_sizes[comp_sizes >= 15].sum()) / len(tam_idx) * 100.0

        # ------------------------------------------------------------------
        # METRIC 4: Spatial Inequality (Gini coefficient across 100-um macro-tiles)
        # ------------------------------------------------------------------
        TILE100 = 77  # ~100 um at L2
        H, W = (patch.shape[1] // TILE100) * TILE100, (patch.shape[2] // TILE100) * TILE100
        if H >= TILE100*2 and W >= TILE100*2:
            t100 = patch[:, :H, :W].reshape(7, H//TILE100, TILE100, W//TILE100, TILE100).mean(axis=(2, 4))
            tm100 = t100[0] > 4.0
            gini_cd68 = gini_coef(t100[5][tm100])
            gini_cd14 = gini_coef(t100[6][tm100])
            gini_c1qb = gini_coef(t100[4][tm100])
        else:
            gini_cd68 = gini_cd14 = gini_c1qb = np.nan

        # ------------------------------------------------------------------
        # METRIC 5: Multi-Layered Distance-from-CN1-Boundary Shell Profile (0 -> 400 um)
        # ------------------------------------------------------------------
        cn1_idx = np.where(cn_id == 0)[0]
        if len(cn1_idx) >= 30 and (cn_id != 0).sum() >= 50:
            cn1_tree = cKDTree(coords[cn1_idx])
            dists_to_cn1, _ = cn1_tree.query(coords, k=1)
            # Normalize each protein to z-score within this core to see pure spatial shell gradient!
            z_c1q  = (ch[4] - ch[4].mean()) / (ch[4].std() + 1e-6)
            z_cd68 = (ch[5] - ch[5].mean()) / (ch[5].std() + 1e-6)
            z_cd14 = (ch[6] - ch[6].mean()) / (ch[6].std() + 1e-6)
            z_tmem = (ch[3] - ch[3].mean()) / (ch[3].std() + 1e-6)
            srow = {"Position": pos, "Sample_ID": pos_meta[pos]["Sample_ID"], "WHO_grade": pos_meta[pos]["WHO_grade"]}
            # Shell 0 = inside CN1 (dist == 0), Shells 1..6 = (0,25], (25,50], (50,100], (100,150], (150,250], (250,400]
            for si in range(len(SHELL_BINS)):
                if si == 0:
                    smask = (cn_id == 0)
                else:
                    smask = (cn_id != 0) & (dists_to_cn1 > SHELL_BINS[si-1]) & (dists_to_cn1 <= SHELL_BINS[si])
                if smask.sum() >= 10:
                    srow[f"C1QB_s{si}"] = float(z_c1q[smask].mean())
                    srow[f"CD68_s{si}"] = float(z_cd68[smask].mean())
                    srow[f"CD14_s{si}"] = float(z_cd14[smask].mean())
                    srow[f"TMEM_s{si}"] = float(z_tmem[smask].mean())
                else:
                    srow[f"C1QB_s{si}"] = srow[f"CD68_s{si}"] = srow[f"CD14_s{si}"] = srow[f"TMEM_s{si}"] = np.nan
            shell_rows.append(srow)

        rows.append({
            "Position": pos, "Sample_ID": pos_meta[pos]["Sample_ID"], "WHO_grade": pos_meta[pos]["WHO_grade"],
            "r_C1QB_CD14": r_c1q_cd14, "r_C1QB_CD68": r_c1q_cd68, "r_C1QB_TMEM": r_c1q_tmem,
            "C1QB_Rewire_CD14_minus_TMEM": rewire_idx,
            "Assort_C1QB": assort_c1q, "Assort_CD14": assort_cd14, "Assort_CD68": assort_cd68, "Assort_TMEM": assort_tmem,
            "TAM_n_islands": n_islands, "TAM_max_island_cells": max_island,
            "TAM_med_island_cells": med_island, "TAM_frac_in_mega15": frac_in_mega,
            "Gini_C1QB": gini_c1qb, "Gini_CD68": gini_cd68, "Gini_CD14": gini_cd14,
        })

pdf = pd.DataFrame(rows).groupby(["Sample_ID", "WHO_grade"]).mean(numeric_only=True).reset_index()
pdf["Grade_num"] = pdf["WHO_grade"].map({"I": 1, "II": 2, "III": 3, "IV": 4})
pdf.to_csv(os.path.join(OUT_DIR, "tma_72pat_wave2_discovery.csv"), index=False)

print("=== WAVE-2 DISCOVERY 1: SINGLE-CELL PROTEIN REWIRING, ASSORTATIVITY, TAM ISLAND COALESCENCE, GINI ===")
for col in ["C1QB_Rewire_CD14_minus_TMEM", "r_C1QB_CD14", "r_C1QB_CD68", "r_C1QB_TMEM",
            "TAM_max_island_cells", "TAM_frac_in_mega15", "TAM_n_islands",
            "Assort_C1QB", "Assort_CD14", "Assort_CD68", "Assort_TMEM",
            "Gini_C1QB", "Gini_CD68", "Gini_CD14"]:
    sub = pdf.dropna(subset=[col])
    gs = [sub.loc[sub["WHO_grade"] == k, col] for k in ["I", "II", "III", "IV"]]
    _, kw_p = stats.kruskal(*gs)
    rho, sp_p = stats.spearmanr(sub["Grade_num"], sub[col])
    _, p41 = stats.mannwhitneyu(gs[3], gs[0])
    print(f"  {col:28s} | Med I/II/III/IV = {gs[0].median():6.2f} / {gs[1].median():6.2f} / {gs[2].median():6.2f} / {gs[3].median():6.2f} | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | IV vs I P={p41:.4g}")

sdf = pd.DataFrame(shell_rows).groupby(["Sample_ID", "WHO_grade"]).mean(numeric_only=True).reset_index()
sdf.to_csv(os.path.join(OUT_DIR, "tma_72pat_cn1_boundary_shells.csv"), index=False)
print(f"\n=== WAVE-2 DISCOVERY 2: MULTI-LAYERED DISTANCE-FROM-CN1-BOUNDARY PROTEIN SHELLS (n = {len(sdf)} PATIENTS) ===")
shell_names = ["Inside CN1", "0-25 um", "25-50 um", "50-100 um", "100-150 um", "150-250 um", "250-400 um"]
for si, sn in enumerate(shell_names):
    c1q_m = sdf[f"C1QB_s{si}"].median()
    cd68_m = sdf[f"CD68_s{si}"].median()
    cd14_m = sdf[f"CD14_s{si}"].median()
    tmem_m = sdf[f"TMEM_s{si}"].median()
    n_v = int(sdf[f"C1QB_s{si}"].notna().sum())
    print(f"  {sn:11s} (n={n_v:2d}) | Z-score med: C1QB={c1q_m:+.3f} | CD68={cd68_m:+.3f} | CD14={cd14_m:+.3f} | TMEM119={tmem_m:+.3f}")
# Paired Wilcoxon of TMEM119 inside CN1 vs 150-250 um shell, and C1QB inside CN1 vs 150-250 um shell!
for mk in ["C1QB", "CD68", "CD14", "TMEM"]:
    sub_s = sdf.dropna(subset=[f"{mk}_s0", f"{mk}_s5"])
    _, wp = stats.wilcoxon(sub_s[f"{mk}_s0"], sub_s[f"{mk}_s5"])
    print(f"  Paired {mk:4s} (Inside CN1 vs 150-250 um, n={len(sub_s)}): {sub_s[f'{mk}_s0'].median():+.3f} vs {sub_s[f'{mk}_s5'].median():+.3f} | P={wp:.4g}")
