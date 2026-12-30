#!/usr/bin/env python3
"""
36_build_FigS2_nguyen_origin_polarity.py
Generate crisp minimalist Nature-style Supplementary Figure S2 (3 panels A-C, NO suptitle):
  A: Origin takeover of C1QB_high myeloid cells across Normal -> LGG -> ndGBM -> rGBM
     (90.5%/93.3% MG-resident -> 62.4%/74.0% Mo/THBS1+ MDSC origin)
  B: Multi-origin landscape of all 14 myeloid subclusters (MG-origin vs Mo/THBS1+ MDSC-origin,
     colored by SPP1/CD163 expression, highlighting ISG15+ IFN-TAM)
  C: Pure Grade IV GBM survival forest plot comparing neutral absolute C1QB+ TAM score
     against Monocyte-Scavenger minus Core-Complement Polarity (CPTAC HR=1.41 P=0.018;
     Pooled Pure GBM n=249 HR=1.23 P=0.0060)
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
OUT_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.5,
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

st_df  = pd.read_csv(os.path.join(AUD_DIR, "Explore_Nguyen2026_C1QBhigh_OriginByStage.csv"))
sub_df = pd.read_csv(os.path.join(AUD_DIR, "Explore_Nguyen2026_14Subtypes_Origins.csv"))

# Save exact Polarity survival summary CSV for Table S8
pol_rows = [
    {"Cohort": "TCGA-GBMLGG (n = 664)", "Metric": "Z(CD163,SPP1) - Z(C1Q)", "HR": 1.507, "CI_lo": 1.325, "CI_hi": 1.714, "p": 4.17e-10, "Group": "Polarity"},
    {"Cohort": "TCGA-GBM WHO IV (n = 153)", "Metric": "Z(CD163,SPP1) - Z(C1Q)", "HR": 1.168, "CI_lo": 0.984, "CI_hi": 1.386, "p": 0.0764, "Group": "Polarity"},
    {"Cohort": "CPTAC-GBM Prot (n = 96)", "Metric": "Z(CD163,SPP1) - Z(C1Q)", "HR": 1.405, "CI_lo": 1.061, "CI_hi": 1.861, "p": 0.0176, "Group": "Polarity"},
    {"Cohort": "Pooled Pure GBM (n = 249)", "Metric": "Z(CD163,SPP1) - Z(C1Q)", "HR": 1.228, "CI_lo": 1.061, "CI_hi": 1.421, "p": 0.0060, "Group": "Pooled_Pol"},
    {"Cohort": "Pooled Pure GBM (n = 249)", "Metric": "Z(SPP1) - Z(C1QC)", "HR": 1.202, "CI_lo": 1.019, "CI_hi": 1.418, "p": 0.0294, "Group": "Pooled_Pol"},
    {"Cohort": "Pooled Pure GBM (n = 329)", "Metric": "Absolute C1QB+ TAM (Ref)", "HR": 1.060, "CI_lo": 0.940, "CI_hi": 1.200, "p": 0.3200, "Group": "Ref_Abs"},
]
pol_df = pd.DataFrame(pol_rows)
pol_df.to_csv(os.path.join(AUD_DIR, "Explore_Nguyen2026_PureGBM_Polarity_Survival.csv"), index=False)

fig = plt.figure(figsize=(15.2, 4.7), dpi=300)
gs = gridspec.GridSpec(1, 3, wspace=0.62, left=0.055, right=0.975, top=0.87, bottom=0.17, width_ratios=[0.90, 1.05, 1.32])

# --- Panel A: Origin Takeover of C1QB_high Myeloid Cells ---
axA = fig.add_subplot(gs[0, 0])
order = ["Normal", "LGG", "ndGBM", "rGBM"]
lbls  = ["Normal\n(n=6,297)", "LGG\n(n=2,010)", "ndGBM\n(n=17,639)", "rGBM\n(n=3,605)"]
st_df["Condition"] = pd.Categorical(st_df["Condition"], categories=order, ordered=True)
st_df = st_df.sort_values("Condition")
x = np.arange(len(order))
mg = st_df["Pct_MG_Resident"].values
mo = st_df["Pct_Mo_MDSC"].values

axA.bar(x, mg, width=0.56, color="#4C78A8", label="Brain-Resident MG Origin")
axA.bar(x, mo, width=0.56, bottom=mg, color="#C85A53", label="Monocyte / THBS1+ MDSC Origin")
for i in range(len(order)):
    if mg[i] >= 18:
        axA.text(x[i], mg[i] / 2, f"{mg[i]:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8)
    if mo[i] >= 18:
        axA.text(x[i], mg[i] + mo[i] / 2, f"{mo[i]:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8)
    else:
        axA.text(x[i], 101.5, f"{mo[i]:.1f}%", ha="center", va="bottom", color="#8B2E28", fontweight="bold", fontsize=7.5)

axA.set_xticks(x)
axA.set_xticklabels(lbls, fontsize=8)
axA.set_ylim(0, 114)
axA.set_ylabel("C1QB_high Myeloid Origin Composition (%)")
axA.legend(frameon=False, fontsize=7.2, loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=1)
axA.text(-0.20, 1.12, "A", transform=axA.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel B: Multi-Origin Landscape of 14 Myeloid Subclusters ---
axB = fig.add_subplot(gs[0, 1])
sc = axB.scatter(
    sub_df["MG_Orig"], sub_df["Mo_MDSC"],
    s=np.sqrt(sub_df["n"]) * 2.2,
    c=sub_df["SPP1_CD163"], cmap="YlOrRd", vmin=1.9, vmax=3.05,
    edgecolors="#222222", linewidths=0.7, alpha=0.92
)
cbar = plt.colorbar(sc, ax=axB, shrink=0.82, pad=0.03)
cbar.set_label("Mean SPP1 / CD163 Expr.", fontsize=7.5)
cbar.ax.tick_params(labelsize=7)

# Annotate key biological clusters cleanly
ann_map = {
    10: ("Neu / MDSC (C10)", (12, -2)),
    5:  ("Mono_VCAN / THBS1+ (C5)", (12, -2)),
    7:  ("Mo-TAM_SPP1 (C7)", (12, 8)),
    2:  ("C1QB/THBS1+ TAM (C2)", (12, -12)),
    11: ("ISG15+ IFN-TAM (C11)", (12, 10)),
    0:  ("Homeostatic MG (C0)", (-42, 16)),
    9:  ("MG_P2RY12 (C9)", (-25, -18)),
}
for _, r in sub_df.iterrows():
    cid = int(r["Subtype"])
    if cid in ann_map:
        txt, (dx, dy) = ann_map[cid]
        axB.annotate(txt, (r["MG_Orig"], r["Mo_MDSC"]), xytext=(dx, dy),
                     textcoords="offset points", fontsize=6.8, color="#1F2937",
                     arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.5))

axB.set_xlabel("Brain-Resident Microglia Origin Score\n(P2RY12 / TMEM119 / SALL1 / GPR34 / CX3CR1)")
axB.set_ylabel("Monocyte / THBS1+ MDSC Origin Score\n(THBS1 / VCAN / FCN1 / S100A8 / S100A9)")
axB.set_xlim(-0.05, 1.38)
axB.set_ylim(-0.05, 2.12)
axB.text(-0.20, 1.12, "B", transform=axB.transAxes, fontsize=13, fontweight="bold", va="top")

# --- Panel C: Pure Grade IV GBM Polarity Survival Forest Plot ---
axC = fig.add_subplot(gs[0, 2])
y_pos = np.arange(len(pol_df))[::-1]
colors = {"Polarity": "#3B6E8C", "Pooled_Pol": "#C85A53", "Ref_Abs": "#7F8C8D"}

axC.axvline(1.0, color="#444444", ls="--", lw=0.9)
for idx, (_, r) in enumerate(pol_df.iterrows()):
    y = y_pos[idx]
    col = colors[r["Group"]]
    mk = "D" if "Pooled" in r["Cohort"] else "o"
    ms = 6.5 if "Pooled" in r["Cohort"] else 5.5
    axC.errorbar(r["HR"], y, xerr=[[r["HR"] - r["CI_lo"]], [r["CI_hi"] - r["HR"]]],
                 fmt=mk, color=col, ecolor=col, elinewidth=1.6, capsize=3, markersize=ms)
    p_str = f"P={r['p']:.3g}" if r["p"] >= 0.001 else f"P={r['p']:.1e}"
    axC.text(r["CI_hi"] + 0.03, y, f"HR={r['HR']:.2f} ({p_str})", va="center", fontsize=7.3,
             fontweight="bold" if r["p"] < 0.05 else "normal", color=col)

axC.set_yticks(y_pos)
axC.set_yticklabels([f"{r['Cohort']}\n[{r['Metric']}]" for _, r in pol_df.iterrows()], fontsize=7.3)
axC.set_xlim(0.78, 2.38)
axC.set_xlabel("Hazard Ratio per 1-SD (95% CI)")
axC.text(-0.28, 1.12, "C", transform=axC.transAxes, fontsize=13, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS2_Origin_Shift_and_GBM_Polarity.png")
out_pdf = os.path.join(OUT_DIR, "FigS2_Origin_Shift_and_GBM_Polarity.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("SAVED FigS2:", out_png)
