import os
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import stats, ndimage

XLSX_ORIG = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\BLXM2607101PSI-房政数据分析.xlsx"
XLSX_CLIN = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798424896930_57fdfe7b.xlsx"
OME_PATH  = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
OUT_DIR   = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit"
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# PART 1: EXACT 30 um & 50 um CONCENTRIC SPATIAL NICHE ENRICHMENT (Sheet1 + Sheet3)
# ==============================================================================
s1 = pd.read_excel(XLSX_ORIG, sheet_name="Sheet1")
s3 = pd.read_excel(XLSX_ORIG, sheet_name="Sheet3")
inc = pd.read_excel(XLSX_CLIN, sheet_name="Included_core_data")

s1_sub = s1[["Image", "FCGR3B+细胞数", "组织面积（µm^2", "FCGR3B+细胞到C1QB+IBA1+细胞平均距离 um"]].copy()
s1_sub.columns = ["Position", "FCGR3B_total", "Area_total_um2", "Mean_dist_FCGR3B_to_C1QB_um"]

s3_30 = s3[s3["C1QB+IBA1+细胞外范围 um"] == 30][["Image", "组织面积（µm^2", "FCGR3B+细胞数"]].copy()
s3_30.columns = ["Position", "Area_30_um2", "FCGR3B_30"]

s3_50 = s3[s3["C1QB+IBA1+细胞外范围 um"] == 50][["Image", "组织面积（µm^2", "FCGR3B+细胞数"]].copy()
s3_50.columns = ["Position", "Area_50_um2", "FCGR3B_50"]

m = inc[["Position", "Sample_ID", "WHO_grade", "IBA1_C1QB_count"]].merge(s1_sub, on="Position").merge(s3_30, on="Position").merge(s3_50, on="Position")

# Aggregate to 72 independent patients
pat_sp = m.groupby(["Sample_ID", "WHO_grade"]).agg(
    FCGR3B_total=("FCGR3B_total", "sum"),
    Area_total_um2=("Area_total_um2", "sum"),
    FCGR3B_30=("FCGR3B_30", "sum"),
    Area_30_um2=("Area_30_um2", "sum"),
    FCGR3B_50=("FCGR3B_50", "sum"),
    Area_50_um2=("Area_50_um2", "sum"),
    Mean_dist_um=("Mean_dist_FCGR3B_to_C1QB_um", "mean"),
    IBA1_C1QB_count=("IBA1_C1QB_count", "sum"),
).reset_index()

pat_sp["D_global"] = pat_sp["FCGR3B_total"] / (pat_sp["Area_total_um2"] / 1e6)
pat_sp["D_in30"]   = pat_sp["FCGR3B_30"] / (pat_sp["Area_30_um2"] / 1e6)
pat_sp["D_out30"]  = (pat_sp["FCGR3B_total"] - pat_sp["FCGR3B_30"]).clip(lower=0) / ((pat_sp["Area_total_um2"] - pat_sp["Area_30_um2"]).clip(lower=1e4) / 1e6)
pat_sp["D_in50"]   = pat_sp["FCGR3B_50"] / (pat_sp["Area_50_um2"] / 1e6)
pat_sp["D_out50"]  = (pat_sp["FCGR3B_total"] - pat_sp["FCGR3B_50"]).clip(lower=0) / ((pat_sp["Area_total_um2"] - pat_sp["Area_50_um2"]).clip(lower=1e4) / 1e6)
pat_sp["Enrich_30_vs_global"] = pat_sp["D_in30"] / (pat_sp["D_global"] + 1e-9)
pat_sp["Enrich_30_vs_out30"]  = (pat_sp["D_in30"] + 0.1) / (pat_sp["D_out30"] + 0.1)

pos_f = pat_sp[pat_sp["FCGR3B_total"] >= 5].copy()
w30_g, p30_g = stats.wilcoxon(pos_f["D_in30"], pos_f["D_global"])
w30_o, p30_o = stats.wilcoxon(pos_f["D_in30"], pos_f["D_out30"])
w50_o, p50_o = stats.wilcoxon(pos_f["D_in50"], pos_f["D_out50"])
n_gt30 = int((pos_f["D_in30"] > pos_f["D_out30"]).sum())
n_gt50 = int((pos_f["D_in50"] > pos_f["D_out50"]).sum())

print("=== PART 1: 30 um / 50 um CONCENTRIC NICHE ENRICHMENT (FCGR3B+ around C1QB+IBA1+) ===")
print(f"Patients with >=5 FCGR3B+ cells: n = {len(pos_f)} / 72")
print(f"  30 um inside vs global: median {pos_f['D_in30'].median():.2f} vs {pos_f['D_global'].median():.2f} /mm2 | median ratio={pos_f['Enrich_30_vs_global'].median():.2f}x | Wilcoxon P={p30_g:.4g}")
print(f"  30 um inside vs outside: median {pos_f['D_in30'].median():.2f} vs {pos_f['D_out30'].median():.2f} /mm2 | {n_gt30}/{len(pos_f)} enriched | Wilcoxon P={p30_o:.4g}")
print(f"  50 um inside vs outside: median {pos_f['D_in50'].median():.2f} vs {pos_f['D_out50'].median():.2f} /mm2 | {n_gt50}/{len(pos_f)} enriched | Wilcoxon P={p50_o:.4g}")
for gr in ["I", "II", "III", "IV"]:
    sg = pos_f[pos_f["WHO_grade"] == gr]
    print(f"  WHO {gr:3s} (n={len(sg):2d}): med D_in30={sg['D_in30'].median():6.2f}, D_out30={sg['D_out30'].median():6.2f}, ratio={sg['Enrich_30_vs_global'].median():.2f}x, dist={sg['Mean_dist_um'].median():.1f} um")

pat_sp.to_csv(os.path.join(OUT_DIR, "tma_72pat_30um_50um_niche_enrichment.csv"), index=False)

# ==============================================================================
# PART 2: OME-TIFF WHOLE-TMA SPATIAL PROTEOMICS (Level 2 = 1.30 um/px, 75 cores)
# ==============================================================================
print("\n=== PART 2: OME-TIFF SPATIAL PROTEOMICS (ALL 72 PATIENTS, LEVEL 2 = 1.30 um/px) ===")
store = tifffile.imread(OME_PATH, aszarr=True)
z = zarr.open(store, mode="r")
arr2 = z["2"]  # (7, 28238, 15622), scale = 1/4 of L0 -> 1.30 um/px

# Exact 10 rows x 8 cols core position lookup (verified on whole-slide overview)
# Row 0 (top) to Row 9 (bottom), Col 0 (left) to Col 7 (right):
GRID_MAP = [
    [81, 80, 79, 78, 77, 76, 75, 74],  # Row 0
    [73, 72, 71, 70, 69, 68, 67, 66],  # Row 1
    [65, 64, 63, 62, 61, 60, 59, 58],  # Row 2
    [57, 56, 55, 54, 53, 52, 51, 50],  # Row 3
    [49, 48, 47, 46, 45, 44, 43, 42],  # Row 4
    [41, 40, 39, 38, 37, 36, 35, 34],  # Row 5
    [33, 32, 31, 30, 29, 28, 27, 26],  # Row 6
    [25, 24, 23, 22, 21, 20, 19, 18],  # Row 7
    [17, 16, 15, 14, 12, 11, 10,  9],  # Row 8 (12/13 share col 4)
    [ 8,  7,  6,  5,  4,  3,  2,  1],  # Row 9
]
# Row Y bounds in Level-2 pixels (dividing L0 Y by 4):
# Overview showed rows evenly spaced from L0 Y=5000..111000 -> L2 Y=1250..27750 (10 rows, step ~2650 px)
# Cols evenly spaced from L0 X=3500..59500 -> L2 X=875..14875 (8 cols, step ~1750 px)
y_edges = np.linspace(1250, 27850, 11).astype(int)
x_edges = np.linspace(900, 14900, 9).astype(int)

pos_to_rc = {}
for r in range(10):
    for c in range(8):
        pos_to_rc[GRID_MAP[r][c]] = (r, c)
pos_to_rc[13] = (8, 4)

def morans_i_grid(mat, mask):
    """Fast Rook-neighbor Moran's I on 2D tile grid restricted to tissue mask."""
    valid = mask & np.isfinite(mat)
    n = int(valid.sum())
    if n < 20:
        return np.nan
    x = mat[valid]
    xm = x - x.mean()
    denom = float(np.sum(xm ** 2))
    if denom <= 1e-12:
        return np.nan
    zmat = np.zeros_like(mat, dtype=np.float64)
    zmat[valid] = xm
    # Rook neighbors (4-connectivity)
    num = 0.0
    W = 0
    # Horizontal pairs
    vh = valid[:, :-1] & valid[:, 1:]
    num += 2.0 * float(np.sum(zmat[:, :-1][vh] * zmat[:, 1:][vh]))
    W += 2 * int(vh.sum())
    # Vertical pairs
    vv = valid[:-1, :] & valid[1:, :]
    num += 2.0 * float(np.sum(zmat[:-1, :][vv] * zmat[1:, :][vv]))
    W += 2 * int(vv.sum())
    if W == 0:
        return np.nan
    return (n / W) * (num / denom)

core_rows = []
# Load Level-2 channels once in chunks per row (very fast, ~15s total!)
# Tile size = 20 px at L2 = 26 um x 26 um spatial micro-niche tile!
TILE = 20

for r in range(10):
    y0, y1 = y_edges[r], y_edges[r + 1]
    # Read full row strip across all 7 channels: (7, ~2660, 14000) -> ~260 MB
    strip = np.asarray(arr2[:, y0:y1, x_edges[0]:x_edges[-1]], dtype=np.uint8)
    for c in range(8):
        pos = GRID_MAP[r][c]
        if pos not in set(inc["Position"].tolist()):
            continue
        cx0 = x_edges[c] - x_edges[0]
        cx1 = x_edges[c + 1] - x_edges[0]
        patch = strip[:, :, cx0:cx1]  # (7, H, W)
        # Trim to exact multiple of TILE
        H, W = (patch.shape[1] // TILE) * TILE, (patch.shape[2] // TILE) * TILE
        p = patch[:, :H, :W].astype(np.float32)
        nh, nw = H // TILE, W // TILE

        # Compute tile means (nh, nw) for each channel
        # Ch: 0=DAPI, 1=IBA1, 2=FCGR3B, 3=TMEM119, 4=C1QB, 5=CD68, 6=CD14
        tiles = p.reshape(7, nh, TILE, nw, TILE).mean(axis=(2, 4))  # (7, nh, nw)
        t_mask = tiles[0] > 4.0  # DAPI tissue presence (>4.0 mean uint8)
        n_tiles = int(t_mask.sum())
        if n_tiles < 30:
            continue

        # Moran's I on 26-um tissue tiles for each marker
        mi_c1qb   = morans_i_grid(tiles[4], t_mask)
        mi_cd68   = morans_i_grid(tiles[5], t_mask)
        mi_cd14   = morans_i_grid(tiles[6], t_mask)
        mi_tmem   = morans_i_grid(tiles[3], t_mask)
        mi_iba1   = morans_i_grid(tiles[1], t_mask)

        # Within-core spatial co-localization / segregation across 26-um tiles (Spearman r)
        # Also test INSIDE myeloid-enriched tiles (IBA1 > median of tissue tiles)
        iba1_v = tiles[1][t_mask]
        c1qb_v = tiles[4][t_mask]
        cd68_v = tiles[5][t_mask]
        cd14_v = tiles[6][t_mask]
        tmem_v = tiles[3][t_mask]
        fcg_v  = tiles[2][t_mask]

        r_cd68_cd14 = stats.spearmanr(cd68_v, cd14_v)[0]
        r_cd68_tmem = stats.spearmanr(cd68_v, tmem_v)[0]
        r_cd14_tmem = stats.spearmanr(cd14_v, tmem_v)[0]
        r_c1qb_cd68 = stats.spearmanr(c1qb_v, cd68_v)[0]
        r_c1qb_cd14 = stats.spearmanr(c1qb_v, cd14_v)[0]
        r_c1qb_tmem = stats.spearmanr(c1qb_v, tmem_v)[0]

        # Pixel-level (1.30 um) co-expression inside IBA1+C1QB+ myeloid mask
        mye_px = (p[1] > 12) & (p[4] > 10)
        n_mye_px = int(mye_px.sum())
        if n_mye_px >= 200:
            # Subsample up to 20,000 myeloid pixels for fast Spearman
            idx_m = np.flatnonzero(mye_px)
            if len(idx_m) > 20000:
                idx_m = idx_m[::len(idx_m)//20000][:20000]
            px_cd68 = p[5].ravel()[idx_m]
            px_cd14 = p[6].ravel()[idx_m]
            px_tmem = p[3].ravel()[idx_m]
            px_r_68_14 = stats.spearmanr(px_cd68, px_cd14)[0]
            px_r_68_tm = stats.spearmanr(px_cd68, px_tmem)[0]
            px_r_14_tm = stats.spearmanr(px_cd14, px_tmem)[0]
        else:
            px_r_68_14 = px_r_68_tm = px_r_14_tm = np.nan

        # Morphometrics: solidity/circularity of IBA1+C1QB+ connected components (size >= 15 px at 1.3 um/px)
        bin_mye = ndimage.binary_opening((p[1] > 15) & (p[4] > 12), iterations=1)
        lbl, n_cc = ndimage.label(bin_mye)
        circ_cd68_hi, circ_tmem_hi = [], []
        if n_cc > 0:
            slices = ndimage.find_objects(lbl)
            for ci, sl in enumerate(slices, start=1):
                if sl is None:
                    continue
                sub_m = (lbl[sl] == ci)
                area = int(sub_m.sum())
                if area < 15 or area > 400:
                    continue
                # Perimeter via 4-neighbor boundary pixels
                er = ndimage.binary_erosion(sub_m)
                perim = int((sub_m & ~er).sum())
                if perim == 0:
                    continue
                # Compactness / circularity proxy: 4*pi*A / P^2 (capped at 1)
                circ = min(1.0, 4.0 * np.pi * area / (perim ** 2))
                m68 = float(p[5][sl][sub_m].mean())
                mtm = float(p[3][sl][sub_m].mean())
                if m68 > 8.0 and mtm <= 5.0:
                    circ_cd68_hi.append(circ)
                elif mtm > 8.0 and m68 <= 5.0:
                    circ_tmem_hi.append(circ)

        core_rows.append({
            "Position": pos,
            "n_tiles": n_tiles,
            "MI_IBA1": mi_iba1, "MI_C1QB": mi_c1qb, "MI_CD68": mi_cd68, "MI_CD14": mi_cd14, "MI_TMEM119": mi_tmem,
            "Tile_r_CD68_CD14": r_cd68_cd14, "Tile_r_CD68_TMEM119": r_cd68_tmem, "Tile_r_CD14_TMEM119": r_cd14_tmem,
            "Tile_r_C1QB_CD68": r_c1qb_cd68, "Tile_r_C1QB_CD14": r_c1qb_cd14, "Tile_r_C1QB_TMEM119": r_c1qb_tmem,
            "Px_r_CD68_CD14": px_r_68_14, "Px_r_CD68_TMEM119": px_r_68_tm, "Px_r_CD14_TMEM119": px_r_14_tm,
            "Circ_CD68_med": np.median(circ_cd68_hi) if len(circ_cd68_hi) >= 5 else np.nan,
            "Circ_TMEM_med": np.median(circ_tmem_hi) if len(circ_tmem_hi) >= 5 else np.nan,
            "n_obj_CD68": len(circ_cd68_hi), "n_obj_TMEM": len(circ_tmem_hi),
        })

cdf = pd.DataFrame(core_rows).merge(inc[["Position", "Sample_ID", "WHO_grade"]], on="Position")
pdf = cdf.groupby(["Sample_ID", "WHO_grade"]).mean(numeric_only=True).reset_index()
pdf["Grade_num"] = pdf["WHO_grade"].map({"I": 1, "II": 2, "III": 3, "IV": 4})
pdf.to_csv(os.path.join(OUT_DIR, "tma_72pat_ome_spatial_proteomics.csv"), index=False)

print(f"Analyzed {len(pdf)} independent patients across {len(cdf)} cores.")

print("\n--- 2A. SPATIAL NICHE CLUSTERING (26-um Tile Moran's I) ACROSS WHO GRADES ---")
for col in ["MI_C1QB", "MI_CD68", "MI_CD14", "MI_TMEM119"]:
    sub = pdf.dropna(subset=[col])
    g = [sub.loc[sub["WHO_grade"] == k, col] for k in ["I", "II", "III", "IV"]]
    _, kw_p = stats.kruskal(*g)
    rho, sp_p = stats.spearmanr(sub["Grade_num"], sub[col])
    _, p41 = stats.mannwhitneyu(g[3], g[0])
    print(f"  {col:12s} | Med I/II/III/IV = {g[0].median():.3f} / {g[1].median():.3f} / {g[2].median():.3f} / {g[3].median():.3f} | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | IV vs I P={p41:.4g}")

print("\n--- 2B. SPATIAL NICHE CO-LOCALIZATION vs. SEGREGATION (26-um Tiles, Patient-Level Paired Comparison) ---")
for a, b in [("Tile_r_CD68_CD14", "Tile_r_CD68_TMEM119"), ("Tile_r_CD68_CD14", "Tile_r_CD14_TMEM119"),
             ("Tile_r_C1QB_CD68", "Tile_r_C1QB_TMEM119"), ("Tile_r_C1QB_CD14", "Tile_r_C1QB_TMEM119"),
             ("Px_r_CD68_CD14", "Px_r_CD68_TMEM119"), ("Px_r_CD68_CD14", "Px_r_CD14_TMEM119")]:
    sub = pdf.dropna(subset=[a, b])
    _, wp = stats.wilcoxon(sub[a], sub[b])
    print(f"  {a:20s} (med={sub[a].median():+.3f}) vs {b:20s} (med={sub[b].median():+.3f}) | n={len(sub)} | Paired Wilcoxon P={wp:.4g}")
    # Also inside WHO III-IV only
    hgg = sub[sub["Grade_num"] >= 3]
    _, wp_h = stats.wilcoxon(hgg[a], hgg[b])
    print(f"    [WHO III-IV n={len(hgg):2d}] {a:20s} (med={hgg[a].median():+.3f}) vs {b:20s} (med={hgg[b].median():+.3f}) | Paired P={wp_h:.4g}")

print("\n--- 2C. CELLULAR MORPHOMETRICS (Amoeboid Circularity: CD68+ vs TMEM119+ C1QB+IBA1+ Cells) ---")
m_sub = pdf.dropna(subset=["Circ_CD68_med", "Circ_TMEM_med"])
if len(m_sub) >= 5:
    _, wp_m = stats.wilcoxon(m_sub["Circ_CD68_med"], m_sub["Circ_TMEM_med"])
    n_hi = int((m_sub["Circ_CD68_med"] > m_sub["Circ_TMEM_med"]).sum())
    print(f"  Paired patients (n={len(m_sub)}): CD68+ med={m_sub['Circ_CD68_med'].median():.3f} vs TMEM119+ med={m_sub['Circ_TMEM_med'].median():.3f} | {n_hi}/{len(m_sub)} more amoeboid | Wilcoxon P={wp_m:.4g}")
else:
    print("  Too few paired patients with >=5 objects in both groups:", len(m_sub))
