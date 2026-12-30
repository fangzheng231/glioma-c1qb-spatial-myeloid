import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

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
arr2 = z["2"]  # Level 2: 1.30 um/px
PX_UM = 1.30

# Exact locked thresholds from 43a
TH_C1QB, TH_TMEM, TH_CD68, TH_CD14 = 5.36, 4.20, 3.20, 6.84
CENTERS = np.array([
    [0.725, 0.105, 0.060, 0.110],  # 0 = CN1: CD14+CD68+C1QB+ TAM
    [0.065, 0.025, 0.743, 0.168],  # 1 = CN2: TMEM119+ MG
    [0.223, 0.251, 0.120, 0.405],  # 2 = CN3: Transitional C1QB+
    [0.030, 0.044, 0.037, 0.890],  # 3 = CN4: Baseline Myeloid
])

rows = []
adj_total = np.zeros((4, 4), dtype=np.float64)
adj_exp   = np.zeros((4, 4), dtype=np.float64)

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

        # Single-core tissue mask
        dapi_coarse = ndimage.uniform_filter(patch[0], size=25) > 3.5
        lbl_cc, n_cc = ndimage.label(dapi_coarse)
        if n_cc == 0:
            continue
        if n_cc > 1:
            sizes = ndimage.sum(dapi_coarse, lbl_cc, range(1, n_cc + 1))
            t_mask = (lbl_cc == (int(np.argmax(sizes)) + 1))
        else:
            t_mask = dapi_coarse

        # Local cellularity proxy: 50 um (~38 px) mean DAPI intensity
        dapi_50 = ndimage.uniform_filter(patch[0], size=39)
        # Local neutrophil proxy: 35 um (~27 px) mean FCGR3B intensity
        fcg_35  = ndimage.uniform_filter(patch[2], size=27)

        iba1_sm = ndimage.gaussian_filter(patch[1], sigma=1.6)
        local_max = (iba1_sm == ndimage.maximum_filter(iba1_sm, size=7)) & (iba1_sm > 10.0) & t_mask
        ys, xs = np.where(local_max)
        if len(ys) < 30:
            continue

        ch_sm = {ch_i: ndimage.uniform_filter(patch[ch_i], size=5)[ys, xs] for ch_i in (0, 1, 2, 3, 4, 5, 6)}
        c_pos = ch_sm[4] > TH_C1QB
        t_pos = ch_sm[3] > TH_TMEM
        g_pos = ch_sm[5] > TH_CD68
        d_pos = ch_sm[6] > TH_CD14

        # Fine-grained 6-state dissection including hybrid states!
        # Hybrid 1: TMEM119+CD68+ (phagocytic resident microglia!)
        # Hybrid 2: TMEM119+CD14+ (double-origin / transitioning?)
        n_tot = len(ys)
        frac_tmem_cd68 = float((t_pos & g_pos & ~d_pos).sum()) / n_tot * 100.0
        frac_tmem_pure = float((t_pos & ~g_pos & ~d_pos).sum()) / n_tot * 100.0
        frac_mono_cd68 = float((d_pos & g_pos & ~t_pos).sum()) / n_tot * 100.0
        frac_triple_hyb = float((t_pos & d_pos & g_pos).sum()) / n_tot * 100.0
        # Fraction of ALL CD68+ phagocytic myeloid cells that are CD14+ vs TMEM119+!
        n_g = int(g_pos.sum())
        cd68_from_cd14 = float((g_pos & d_pos).sum()) / max(n_g, 1) * 100.0
        cd68_from_tmem = float((g_pos & t_pos & ~d_pos).sum()) / max(n_g, 1) * 100.0

        # 4 phenotypes for CN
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

        # 1. Spatial Shannon Entropy of CN1-CN4
        cn_probs = np.bincount(cn_id, minlength=4) / n_tot
        shannon_H = -float(np.sum([p * np.log2(p) for p in cn_probs if p > 0]))

        # 2. Keren Cell 2018 Mixing Score (within 35 um: heterotypic TAM[0]-MG[2] edges / homotypic TAM[0]-TAM[0] edges)
        het_edges = 0
        hom_edges = 0
        # Also CN-CN physical adjacency matrix (within 35 um)
        local_adj = np.zeros((4, 4), dtype=np.float64)
        for i, nb in enumerate(nbrs):
            ci = cn_id[i]
            pi = ph_int[i]
            for j in nb:
                if j == i:
                    continue
                local_adj[ci, cn_id[j]] += 1.0
                if pi == 0:
                    if ph_int[j] == 2:
                        het_edges += 1
                    elif ph_int[j] == 0:
                        hom_edges += 1
        mixing_score = (het_edges / hom_edges) if hom_edges >= 20 else np.nan
        if local_adj.sum() > 0:
            adj_total += local_adj
            # Expected under random mixing in this core
            p_cn = np.bincount(cn_id, minlength=4) / n_tot
            adj_exp += local_adj.sum() * np.outer(p_cn, p_cn)

        # 3. Local Cellularity (DAPI 50 um) & Neutrophil (FCGR3B 35 um) across CN1 vs CN2!
        d50_vals = dapi_50[ys, xs]
        f35_vals = fcg_35[ys, xs]
        d50_cn1 = float(np.median(d50_vals[cn_id == 0])) if (cn_id == 0).sum() >= 15 else np.nan
        d50_cn2 = float(np.median(d50_vals[cn_id == 1])) if (cn_id == 1).sum() >= 15 else np.nan
        f35_cn1 = float(np.mean(f35_vals[cn_id == 0])) if (cn_id == 0).sum() >= 15 else np.nan
        f35_cn2 = float(np.mean(f35_vals[cn_id == 1])) if (cn_id == 1).sum() >= 15 else np.nan
        # C1QB protein intensity INSIDE CN1 vs CN2!
        c1q_cn1 = float(np.median(ch_sm[4][cn_id == 0])) if (cn_id == 0).sum() >= 15 else np.nan
        c1q_cn2 = float(np.median(ch_sm[4][cn_id == 1])) if (cn_id == 1).sum() >= 15 else np.nan
        # Spatial density of IBA1+ cells (number of myeloid neighbors within 35 um) in CN1 vs CN2!
        nb_deg = np.array([len(nb) - 1 for nb in nbrs], dtype=np.float32)
        deg_cn1 = float(np.median(nb_deg[cn_id == 0])) if (cn_id == 0).sum() >= 15 else np.nan
        deg_cn2 = float(np.median(nb_deg[cn_id == 1])) if (cn_id == 1).sum() >= 15 else np.nan

        rows.append({
            "Position": pos, "Sample_ID": pos_meta[pos]["Sample_ID"], "WHO_grade": pos_meta[pos]["WHO_grade"],
            "n_cells": n_tot,
            "Frac_TMEM_CD68_hybrid": frac_tmem_cd68,
            "Frac_TMEM_pure": frac_tmem_pure,
            "Frac_Mono_CD68": frac_mono_cd68,
            "Frac_Triple_hybrid": frac_triple_hyb,
            "CD68_share_from_CD14": cd68_from_cd14,
            "CD68_share_from_TMEM": cd68_from_tmem,
            "CN_Shannon_Entropy": shannon_H,
            "Mixing_Score_TAM_MG": mixing_score,
            "DAPI50_CN1": d50_cn1, "DAPI50_CN2": d50_cn2,
            "FCGR3B35_CN1": f35_cn1, "FCGR3B35_CN2": f35_cn2,
            "C1QB_CN1": c1q_cn1, "C1QB_CN2": c1q_cn2,
            "Myeloid_Crowd_CN1": deg_cn1, "Myeloid_Crowd_CN2": deg_cn2,
            "CN1_pct": cn_probs[0]*100, "CN2_pct": cn_probs[1]*100, "CN3_pct": cn_probs[2]*100, "CN4_pct": cn_probs[3]*100,
        })

cdf = pd.DataFrame(rows)
pdf = cdf.groupby(["Sample_ID", "WHO_grade"]).mean(numeric_only=True).reset_index()
pdf["Grade_num"] = pdf["WHO_grade"].map({"I": 1, "II": 2, "III": 3, "IV": 4})
pdf.to_csv(os.path.join(OUT_DIR, "tma_72pat_deep_discovery.csv"), index=False)

print("=== DISCOVERY 1: WHO GRADE TRENDS OF NEW SPATIAL PROTEOMICS METRICS (n = 72) ===")
for col in ["CD68_share_from_CD14", "CD68_share_from_TMEM", "Frac_TMEM_CD68_hybrid", "Frac_Mono_CD68",
            "CN_Shannon_Entropy", "Mixing_Score_TAM_MG"]:
    sub = pdf.dropna(subset=[col])
    gs = [sub.loc[sub["WHO_grade"] == k, col] for k in ["I", "II", "III", "IV"]]
    _, kw_p = stats.kruskal(*gs)
    rho, sp_p = stats.spearmanr(sub["Grade_num"], sub[col])
    _, p41 = stats.mannwhitneyu(gs[3], gs[0])
    print(f"  {col:24s} (n={len(sub):2d}) | Med I/II/III/IV = {gs[0].median():6.2f} / {gs[1].median():6.2f} / {gs[2].median():6.2f} / {gs[3].median():6.2f} | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | IV vs I P={p41:.4g}")

print("\n=== DISCOVERY 2: PAIRED MICROENVIRONMENTAL CONTEXT OF CN1 (TAM NICHE) vs CN2 (MG NICHE) ===")
for a, b, desc in [
    ("DAPI50_CN1", "DAPI50_CN2", "Local Tissue Cellularity (50 um DAPI)"),
    ("FCGR3B35_CN1", "FCGR3B35_CN2", "Local Neutrophil Signal (35 um FCGR3B)"),
    ("C1QB_CN1", "C1QB_CN2", "Single-Cell C1QB Protein Intensity"),
    ("Myeloid_Crowd_CN1", "Myeloid_Crowd_CN2", "Myeloid Cell Crowding (Neighbors in 35 um)"),
]:
    sub = pdf.dropna(subset=[a, b])
    _, wp = stats.wilcoxon(sub[a], sub[b])
    n_gt = int((sub[a] > sub[b]).sum())
    print(f"  {desc:44s} (n={len(sub):2d}) | CN1={sub[a].median():6.2f} vs CN2={sub[b].median():6.2f} | {n_gt}/{len(sub)} CN1>CN2 | Paired P={wp:.4g}")

print("\n=== DISCOVERY 3: CN-CN SPATIAL ADJACENCY LOG2(OBSERVED / EXPECTED) MATRIX ===")
cn_lbls = ["CN1_TAM", "CN2_MG", "CN3_Trans", "CN4_Base"]
log2_oe = np.log2((adj_total + 1) / (adj_exp + 1))
print(pd.DataFrame(np.round(log2_oe, 3), index=cn_lbls, columns=cn_lbls).to_string())

print("\n=== DISCOVERY 4: UNSUPERVISED PATIENT SPATIAL IMMUNOTYPES (K = 3 on CN1-CN4) ===")
X = StandardScaler().fit_transform(pdf[["CN1_pct", "CN2_pct", "CN3_pct", "CN4_pct"]])
km3 = KMeans(n_clusters=3, random_state=42, n_init=20).fit(X)
pdf["Immunotype"] = km3.labels_
ct = pd.crosstab(pdf["Immunotype"], pdf["WHO_grade"])
chi2, p_chi, _, _ = stats.chi2_contingency(ct)
print(f"Chi-square Immunotype x WHO Grade: chi2={chi2:.2f}, P={p_chi:.4g}")
print(ct)
print(pdf.groupby("Immunotype")[["CN1_pct", "CN2_pct", "CN3_pct", "CN4_pct", "CN_Shannon_Entropy"]].median().round(1))
