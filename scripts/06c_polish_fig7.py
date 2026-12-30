#!/usr/bin/env python3
"""Polish Fig7_drug2cell_C1QB_TAM_Therapeutics.png/.pdf to eliminate label overlap at y=300."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

OUT_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\05_liana_drug2cell"
df_c1qb = pd.read_csv(os.path.join(OUT_DIR, "drug2cell_C1QB_high_vs_low.csv"))
df_sub  = pd.read_csv(os.path.join(OUT_DIR, "drug2cell_by_myeloid_subtype.csv"), index_col=0)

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

def clean_drug_label(name):
    if "|" in name:
        return name.split("|", 1)[1].title()
    return name

present_subs = [
    "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
    "TAM_C1QB_Trans", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
    "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
]
present_subs = [c for c in present_subs if c in df_sub.columns]

fig = plt.figure(figsize=(18.8, 9.0), facecolor="white")
gs = gridspec.GridSpec(1, 2, width_ratios=[1.02, 1.33], wspace=0.35,
                       left=0.06, right=0.97, top=0.88, bottom=0.17)

# --- Panel A: Clean Volcano with non-overlapping curated + top unbiased labels ---
axA = fig.add_subplot(gs[0, 0])
df_plot = df_c1qb.copy()
df_plot["neg_log10_p"] = -np.log10(np.clip(df_plot["pvals_adj"].values, 1e-300, 1.0))
# Use Wilcoxon Z-score on y-axis (continuous, zero ceiling pile-up at 300!)
df_plot["short_name"] = [clean_drug_label(n) for n in df_plot["names"]]

hi_mask = (df_plot["delta_score"] > 0.05) & (df_plot["pvals_adj"] < 0.01)
lo_mask = (df_plot["delta_score"] < -0.05) & (df_plot["pvals_adj"] < 0.01)
ns_mask = ~(hi_mask | lo_mask)

axA.scatter(df_plot.loc[ns_mask, "delta_score"], df_plot.loc[ns_mask, "scores"],
            c="#CBD5E1", s=14, alpha=0.55, edgecolors="none", rasterized=True)
axA.scatter(df_plot.loc[lo_mask, "delta_score"], df_plot.loc[lo_mask, "scores"],
            c="#2563EB", s=22, alpha=0.75, edgecolors="none", label="Enriched in C1QB_low", rasterized=True)
axA.scatter(df_plot.loc[hi_mask, "delta_score"], df_plot.loc[hi_mask, "scores"],
            c="#DC2626", s=26, alpha=0.85, edgecolors="#7F1D1D", linewidths=0.3,
            label="Enriched in C1QB_high TAMs", rasterized=True)

axA.axvline(0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)
axA.axvline(-0.05, color="#9CA3AF", linestyle="--", linewidth=0.9)
axA.axhline(0, color="#E5E7EB", linestyle="-", linewidth=0.8)

# Highlight top biologically & statistically key hits with manual non-overlapping offsets
highlight_map = {
    "CHEMBL4298211|PEGCETACOPLAN": ("Pegcetacoplan (C3)", (-115, -4)),
    "CHEMBL1789843|BELIMUMAB": ("Belimumab (TNFSF13B)", (10, 4)),
    "CHEMBL65375|TIPIRACIL HYDROCHLORIDE": ("Tipiracil (TYMP)", (10, -2)),
    "CHEMBL1201575|EFALIZUMAB": ("Efalizumab (ITGAL/ITGB2)", (12, 8)),
    "CHEMBL325041|BORTEZOMIB": ("Bortezomib (PSMB/HIF1A)", (-125, 8)),
    "CHEMBL1703|METFORMIN HYDROCHLORIDE": ("Metformin (OXPHOS)", (-112, -10)),
    "CHEMBL436|TOLRESTAT": ("Tolrestat (AKR1B1)", (10, -2)),
    "CHEMBL3813873|PEXIDARTINIB": ("Pexidartinib (CSF1R)", (12, -2)),
    "CHEMBL521686|OLAPARIB": ("Olaparib (PARP1/2)", (-98, -12)),
    "CHEMBL1743029|IBALIZUMAB": ("Ibalizumab (CD4)", (10, -4)),
    "CHEMBL54349|ALPIDEM": ("Alpidem (TSPO)", (10, -4)),
    "CHEMBL1201182|TEMSIROLIMUS": ("Temsirolimus (mTOR/FKBP1A)", (12, -8)),
}

for chembl_key, (lbl, (ox, oy)) in highlight_map.items():
    sub = df_plot[df_plot["names"] == chembl_key]
    if len(sub) == 0:
        continue
    row = sub.iloc[0]
    axA.scatter([row["delta_score"]], [row["scores"]], c="#991B1B", s=46,
                edgecolors="white", linewidths=0.8, zorder=5)
    axA.annotate(
        lbl,
        xy=(row["delta_score"], row["scores"]),
        xytext=(ox, oy), textcoords="offset points",
        fontsize=7.8, fontweight="bold", color="#111827",
        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.75),
        arrowprops=dict(arrowstyle="-", color="#4B5563", lw=0.7)
    )

axA.set_xlabel("Mean Drug2Cell Score Difference (C1QB_high - C1QB_low)", fontsize=9.5, fontweight="bold")
axA.set_ylabel("Wilcoxon Rank-Sum Z-Score (C1QB_high vs C1QB_low)", fontsize=9.5, fontweight="bold")
axA.set_title("A. Single-Cell Drug Vulnerability in Tumor Myeloid Cells\n(drug2cell ChEMBL Screen, 2,158 Approved/Clinical Drugs)",
              fontsize=11, fontweight="bold", pad=10)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.2)

# --- Panel B: Subtype-Selective Drug Heatmap ---
axB = fig.add_subplot(gs[0, 1])
top24 = df_sub.head(24).copy()
mat = top24[present_subs].copy()
mat.index = [clean_drug_label(n) for n in mat.index]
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

fig.savefig(os.path.join(OUT_DIR, "Fig7_drug2cell_C1QB_TAM_Therapeutics.png"), dpi=300)
fig.savefig(os.path.join(OUT_DIR, "Fig7_drug2cell_C1QB_TAM_Therapeutics.pdf"))
plt.close(fig)
print("Polished Fig7 saved successfully.")
