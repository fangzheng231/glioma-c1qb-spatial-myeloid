#!/usr/bin/env python3
"""
39b_polish_FigS3_fast.py
Fast 2-second re-render of Fig S3 from saved CSVs with wide, zero-overlap spacing between
Panel B colorbar and Panel C y-labels.
"""

import os
import itertools
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
AUD_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")
OUT_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")

pat_grid = pd.read_csv(os.path.join(AUD_DIR, "V12_ShiftedGrid_SplitHalf_11Patients.csv"))
df_vasc  = pd.read_csv(os.path.join(AUD_DIR, "V12_Vascular_5to20_Matrix_11Patients.csv"))
sp_pat   = pd.read_csv(os.path.join(AUD_DIR, "V11_Visium_11Patients_AllSignatures.csv"))
gl_boot  = pd.read_csv(os.path.join(AUD_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv"))

signs = np.array(list(itertools.product([-1.0, 1.0], repeat=11)))
sf_dists = {}
for sig_name in ["MP3_Clean", "TAM_7"]:
    vals = pat_grid[pat_grid["Signature"] == sig_name].sort_values("patient")["SplitHalf_r"].values
    obs = float(np.mean(vals))
    null_means = (signs * vals[None, :]).mean(axis=1)
    p_sf = float(np.mean(np.abs(null_means) >= abs(obs) - 1e-12))
    sf_dists[sig_name] = (obs, null_means, p_sf, int((vals > 0).sum()))

vasc_piv = df_vasc.groupby(["Signature", "top_pct"])["r_dist"].mean().unstack()

rng = np.random.default_rng(42)
piv_sp = sp_pat.pivot(index="patient", columns="Signature", values="Adj_r")
contrast_rows = []
for a, b, lbl in [
    ("MP3", "CD163_SPP1", "Visium (n=11)\nMP3 − CD163/SPP1"),
    ("TAM_7", "CD163_SPP1", "Visium (n=11)\nTAM-7 − CD163/SPP1"),
    ("Comp_4g", "CD163_SPP1", "Visium (n=11)\nComp 4g − CD163/SPP1"),
    ("Curated_Scav", "MP3", "Visium (n=11)\nScavenger − MP3"),
]:
    d = (piv_sp[a] - piv_sp[b]).values
    obs = float(np.mean(d))
    boots = [np.mean(rng.choice(d, len(d), True)) for _ in range(5000)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    _, pv = wilcoxon(piv_sp[a].values, piv_sp[b].values)
    contrast_rows.append({"Label": lbl, "Scale": "Spatial (Visium)", "Diff": obs, "CI_lo": lo, "CI_hi": hi, "p": pv})

for _, r in gl_boot.iterrows():
    comp = r["Comparison"].replace("_", " ").replace(" - ", " − ")
    contrast_rows.append({"Label": f"GLASS (n=39)\n{comp}", "Scale": "Longitudinal (GLASS)", "Diff": r["Delta_r"],
                          "CI_lo": r["CI_lo"], "CI_hi": r["CI_hi"], "p": r["Boot_p"]})
df_con = pd.DataFrame(contrast_rows)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.4,
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig = plt.figure(figsize=(16.2, 5.0), dpi=300)
gs = gridspec.GridSpec(1, 3, wspace=0.68, left=0.055, right=0.98, top=0.86, bottom=0.17, width_ratios=[1.12, 0.98, 1.25])

# --- Panel A ---
axA = fig.add_subplot(gs[0, 0])
obs_m, null_m, p_m, npos_m = sf_dists["MP3_Clean"]
obs_t, null_t, p_t, npos_t = sf_dists["TAM_7"]
axA.hist(null_m, bins=26, color="#2B5C8F", alpha=0.74, edgecolor="white", lw=0.4, label="Exact 2¹¹ Sign-Flip Null (MP3-clean)")
axA.axvline(obs_m, color="#C85A53", lw=2.2, label=f"MP3-clean: r={obs_m:.2f} ({npos_m}/11, P={p_m:.4f})")
axA.axvline(obs_t, color="#2A9D8F", lw=2.0, ls="--", label=f"TAM-7: r={obs_t:.2f} ({npos_t}/11, P={p_t:.4f})")
axA.axvline(0, color="#666666", lw=0.7, ls=":")
axA.set_xlabel("Patient-Mean Shifted-Grid Split-Half Partial r\n(Out-of-Spot MES1 vs. Adj. Myeloid, 48 Shifts)")
axA.set_ylabel("Exact Sign-Flip Permutations (2¹¹ = 2,048)")
axA.set_xlim(-0.32, 0.36)
axA.legend(frameon=False, fontsize=7.2, loc="upper left", bbox_to_anchor=(-0.02, 1.17))
axA.text(-0.18, 1.14, "A", transform=axA.transAxes, fontsize=13.5, fontweight="bold", va="top")

# --- Panel B ---
axB = fig.add_subplot(gs[0, 1])
sig_ord = ["MP3_Clean", "NoC1Q_9g", "TAM_7", "Comp_4g", "C1QB"]
sig_lbl = ["MP3-clean (11g)", "No-C1Q (9g)", "TAM-7 (−CD163/SPP1)", "Comp. (4g)", "C1QB"]
mat_v = vasc_piv.loc[sig_ord, [5, 10, 15, 20]].values
sns.heatmap(
    mat_v, ax=axB, annot=True, fmt=".2f", cmap="GnBu_r", vmin=-0.25, vmax=0.0,
    xticklabels=["Top 5%", "Top 10%", "Top 15%", "Top 20%"],
    yticklabels=sig_lbl, linewidths=0.8, linecolor="white",
    cbar_kws={"label": "Mean r vs. Vascular Distance\n(Negative = Closer to Vessels)", "shrink": 0.85, "pad": 0.04},
    annot_kws={"fontsize": 8.0, "fontweight": "bold"}
)
axB.set_xlabel("Vascular Landmark Definition Cutoff\n(n = 11 Independent GBM Patients)")
axB.tick_params(axis="x", labelsize=7.8)
axB.tick_params(axis="y", labelsize=7.8, rotation=0)
axB.text(-0.44, 1.14, "B", transform=axB.transAxes, fontsize=13.5, fontweight="bold", va="top")

# --- Panel C ---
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
    axC.text(r["CI_hi"] + 0.025, y, f"Δr={r['Diff']:+.2f} ({p_txt})", va="center", fontsize=7.4,
             fontweight="bold" if r["p"] < 0.05 else "normal", color=col)
axC.axhline(1.5, color="#CBD5E1", lw=0.9, ls="-")
axC.set_yticks(y_c)
axC.set_yticklabels(df_con["Label"], fontsize=7.5)
axC.set_xlim(-0.28, 1.18)
axC.set_xlabel("Paired Difference in Adjusted Correlation Δr (95% Bootstrap CI)")
axC.text(-0.28, 1.14, "C", transform=axC.transAxes, fontsize=13.5, fontweight="bold", va="top")

out_png = os.path.join(OUT_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png")
out_pdf = os.path.join(OUT_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("RE-RENDERED POLISHED FigS3:", out_png)
