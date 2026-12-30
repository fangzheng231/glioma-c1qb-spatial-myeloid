import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

XLSX_PATH = r"C:\Users\Adrien\.gemini\antigravity\brain\cfa66246-e999-4cf8-aa6a-37e0d646aea2\.user_uploaded\media_1798424896930_57fdfe7b.xlsx"
OME_PATH = r"E:\2024-2027_硕士_山东第一医科大学\0_课题\09.胶质瘤-TCGA\45HE\真实\slide-R7-S25-2026-08-29T17-24-06.ome.tiff"
OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit"
os.makedirs(OUT_DIR, exist_ok=True)

pat = pd.read_excel(XLSX_PATH, sheet_name="Patient_level_metrics")
cores = pd.read_excel(XLSX_PATH, sheet_name="Included_core_data")

# Aggregate core-level DAPI total cells and area-weighted MFI to patient level
core_agg = cores.groupby("Sample_ID").apply(
    lambda g: pd.Series({
        "Total_cell_count": g["Total_cell_count"].sum(),
        "C1QB_MFI_weighted": np.average(g["C1QB_MFI"], weights=g["Tissue_area_um2"]),
        "FCGR3B_MFI_weighted": np.average(g["FCGR3B_MFI"], weights=g["Tissue_area_um2"]),
        "FCGR3B_count": g["FCGR3B_count"].sum(),
        "Positions": ",".join(map(str, g["Position"].tolist())),
    })
).reset_index()

df = pat.merge(core_agg, on="Sample_ID", how="left")
grade_map = {"I": 1, "II": 2, "III": 3, "IV": 4}
df["Grade_num"] = df["WHO_grade"].map(grade_map)
df["High_vs_Low"] = np.where(df["Grade_num"] >= 3, "WHO III-IV", "WHO I-II")

# Derived metrics
df["C1QB_IBA1_in_DAPI_percent"] = 100.0 * df["IBA1_C1QB_count"] / df["Total_cell_count"]
df["CD68_C1QB_IBA1_cells_mm2"] = df["IBA1_C1QB_CD68_count"] / df["Tissue_area_mm2"]
df["CD14_C1QB_IBA1_cells_mm2"] = df["IBA1_C1QB_CD14_count"] / df["Tissue_area_mm2"]
df["TMEM119_C1QB_IBA1_cells_mm2"] = df["IBA1_TMEM119_C1QB_count"] / df["Tissue_area_mm2"]
df["CD14_vs_TMEM119_ratio"] = 100.0 * df["IBA1_C1QB_CD14_count"] / (df["IBA1_C1QB_CD14_count"] + df["IBA1_TMEM119_C1QB_count"] + 1e-6)
df["CD68_in_DAPI_percent"] = 100.0 * df["IBA1_C1QB_CD68_count"] / df["Total_cell_count"]
df["CD14_in_DAPI_percent"] = 100.0 * df["IBA1_C1QB_CD14_count"] / df["Total_cell_count"]
df["FCGR3B_cells_mm2"] = df["FCGR3B_count"] / df["Tissue_area_mm2"]

metrics = [
    ("CD68_positive_percent", "CD68+ among C1QB+IBA1+ (%)"),
    ("CD14_positive_percent", "CD14+ among C1QB+IBA1+ (%)"),
    ("TMEM119_positive_percent", "TMEM119+ among C1QB+IBA1+ (%)"),
    ("CD14_vs_TMEM119_ratio", "CD14 / (CD14+TMEM119) among C1QB+IBA1+ (%)"),
    ("CD68_C1QB_IBA1_cells_mm2", "CD68+C1QB+IBA1+ density (/mm2)"),
    ("CD14_C1QB_IBA1_cells_mm2", "CD14+C1QB+IBA1+ density (/mm2)"),
    ("CD68_in_DAPI_percent", "CD68+C1QB+IBA1+ / DAPI+ (%)"),
    ("C1QB_IBA1_cells_mm2", "C1QB+IBA1+ density (/mm2)"),
    ("C1QB_cells_mm2", "C1QB+ density (/mm2)"),
    ("C1QB_IBA1_in_IBA1_percent", "C1QB+IBA1+ / IBA1+ (%)"),
    ("C1QB_IBA1_in_DAPI_percent", "C1QB+IBA1+ / DAPI+ (%)"),
    ("C1QB_MFI_weighted", "C1QB MFI (area-weighted)"),
    ("FCGR3B_cells_mm2", "FCGR3B+ density (/mm2)"),
]

rows = []
print("=== 72-PATIENT 7-COLOR TMA mIF STATISTICAL SUMMARY ===")
for col, label in metrics:
    g1 = df.loc[df["WHO_grade"] == "I", col].dropna()
    g2 = df.loc[df["WHO_grade"] == "II", col].dropna()
    g3 = df.loc[df["WHO_grade"] == "III", col].dropna()
    g4 = df.loc[df["WHO_grade"] == "IV", col].dropna()
    kw_stat, kw_p = stats.kruskal(g1, g2, g3, g4)
    rho, sp_p = stats.spearmanr(df["Grade_num"], df[col])
    mwu_hgl, p_hgl = stats.mannwhitneyu(
        df.loc[df["Grade_num"] >= 3, col],
        df.loc[df["Grade_num"] <= 2, col],
        alternative="two-sided"
    )
    mwu_41, p_41 = stats.mannwhitneyu(g4, g1, alternative="two-sided")
    rows.append({
        "Metric": col, "Label": label,
        "Med_I": round(g1.median(), 2), "Med_II": round(g2.median(), 2),
        "Med_III": round(g3.median(), 2), "Med_IV": round(g4.median(), 2),
        "KW_H": round(kw_stat, 3), "KW_P": kw_p,
        "Spearman_r": round(rho, 3), "Spearman_P": sp_p,
        "High_vs_Low_P": p_hgl, "IV_vs_I_P": p_41
    })
    print(f"{label:45s} | Med I/II/III/IV = {g1.median():6.2f} / {g2.median():6.2f} / {g3.median():6.2f} / {g4.median():6.2f} | KW P={kw_p:.4g} | rho={rho:+.3f} (P={sp_p:.4g}) | III-IV vs I-II P={p_hgl:.4g} | IV vs I P={p_41:.4g}")

res_df = pd.DataFrame(rows)
res_df.to_csv(os.path.join(OUT_DIR, "tma_72patient_7color_stats.csv"), index=False)
df.to_csv(os.path.join(OUT_DIR, "tma_72patient_7color_full.csv"), index=False)

# Pick top candidate representative single-core samples per WHO grade
print("\n=== REPRESENTATIVE SINGLE-CORE CANDIDATES PER WHO GRADE ===")
for gr in ["I", "II", "III", "IV"]:
    sub = df[(df["WHO_grade"] == gr) & (df["Number_of_cores"] == 1) & (df["Tissue_area_mm2"] >= 4.5)].copy()
    m_cd68 = df.loc[df["WHO_grade"] == gr, "CD68_positive_percent"].median()
    m_cd14 = df.loc[df["WHO_grade"] == gr, "CD14_positive_percent"].median()
    m_dens = df.loc[df["WHO_grade"] == gr, "C1QB_IBA1_cells_mm2"].median()
    sub["dist_to_med"] = (
        np.abs(sub["CD68_positive_percent"] - m_cd68) / (df["CD68_positive_percent"].std() + 1e-6)
        + np.abs(sub["CD14_positive_percent"] - m_cd14) / (df["CD14_positive_percent"].std() + 1e-6)
        + 0.5 * np.abs(sub["C1QB_IBA1_cells_mm2"] - m_dens) / (df["C1QB_IBA1_cells_mm2"].std() + 1e-6)
    )
    top3 = sub.sort_values("dist_to_med").head(4)
    print(f"\nWHO {gr} (Grade Medians: CD68={m_cd68:.1f}%, CD14={m_cd14:.1f}%, Dens={m_dens:.1f}/mm2):")
    for _, r in top3.iterrows():
        print(f"  Pos {r['Positions']:2s} | {r['Sample_ID']:12s} | CD68={r['CD68_positive_percent']:5.1f}% | CD14={r['CD14_positive_percent']:5.1f}% | TMEM119={r['TMEM119_positive_percent']:5.1f}% | Dens={r['C1QB_IBA1_cells_mm2']:6.1f}/mm2 | Area={r['Tissue_area_mm2']:.2f}mm2")

# Inspect OME-TIFF metadata safely
print("\n=== OME-TIFF METADATA INSPECTION ===")
try:
    import tifffile
    with tifffile.TiffFile(OME_PATH) as tif:
        print(f"Series count: {len(tif.series)}")
        s0 = tif.series[0]
        print(f"Series 0 shape: {s0.shape}, dtype: {s0.dtype}, axes: {s0.axes}, levels: {len(s0.levels)}")
        for i, lv in enumerate(s0.levels):
            print(f"  Level {i}: shape={lv.shape}, dtype={lv.dtype}")
        if tif.ome_metadata:
            import xml.etree.ElementTree as ET
            root = ET.fromstring(tif.ome_metadata)
            ns = {"ome": root.tag.split("}")[0].strip("{")} if "}" in root.tag else {}
            pix = root.find(".//ome:Pixels", ns) if ns else root.find(".//Pixels")
            if pix is not None:
                print("Pixels attrs:", {k: pix.attrib.get(k) for k in ["SizeX", "SizeY", "SizeC", "PhysicalSizeX", "PhysicalSizeY", "PhysicalSizeXUnit"]})
            chans = root.findall(".//ome:Channel", ns) if ns else root.findall(".//Channel")
            for ci, ch in enumerate(chans):
                print(f"  Channel {ci}: {ch.attrib}")
except Exception as e:
    print("tifffile inspection error:", e)
