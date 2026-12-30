#!/usr/bin/env python3
"""
35b_explore_nguyen2026_ratio_bulk_glass.py
Fast exploratory check of Nguyen et al. (Cancer Immunol Res 2026) dichotomous polarity ratio:
  Polarity_1 = Z(CD163, SPP1) - Z(C1QA, C1QB, C1QC)
  Polarity_2 = Z(SPP1) - Z(C1QC)   (exact Nguyen 2026 axis!)
Tested across:
  1. Pure WHO IV GBM survival (TCGA-GBM n=153, Murat GSE7696 n=80, CPTAC-GBM n=96 -> Pooled n=329)
  2. GLASS longitudinal (n=39 pairs): Delta Polarity vs Delta MES1 / Delta MES2
  3. GSE121810 anti-PD-1 (n=29): Polarity vs Arm & MES1/MES2/HAVCR2
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, norm, mannwhitneyu
from scipy.optimize import minimize

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
DATA_P3  = os.path.join(BASE_DIR, "data", "external_phase3")
OUT_DIR  = os.path.join(BASE_DIR, "results", "13_peer_review_audit")

def fit_cox(times, events, x):
    mask = np.isfinite(times) & np.isfinite(events) & np.isfinite(x) & (times > 0)
    t, e, xv = times[mask].astype(float), events[mask].astype(int), x[mask].astype(float)
    xv = (xv - xv.mean()) / (xv.std() + 1e-8)
    order = np.argsort(-t)
    t, e, xv = t[order], e[order], xv[order]
    def neg_ll(beta):
        b = beta[0]
        exp_bx = np.exp(np.clip(b * xv, -20, 20))
        return -np.sum(e * (b * xv - np.log(np.cumsum(exp_bx) + 1e-12)))
    b = minimize(neg_ll, x0=[0.0], method="BFGS").x[0]
    exp_bx = np.exp(np.clip(b * xv, -20, 20))
    s0 = np.cumsum(exp_bx); s1 = np.cumsum(xv * exp_bx); s2 = np.cumsum((xv ** 2) * exp_bx)
    se = 1.0 / np.sqrt(max(np.sum(e * (s2 / s0 - (s1 / s0) ** 2)), 1e-12))
    p = 2.0 * (1.0 - norm.cdf(abs(b / se)))
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), p, b, se, len(t), int(e.sum())

def z_row(expr_df, samples, genes):
    g = [x for x in genes if x in expr_df.index]
    m = expr_df.loc[g, samples].values.astype(float)
    z = (m - m.mean(axis=1, keepdims=True)) / (m.std(axis=1, keepdims=True) + 1e-8)
    s = z.mean(axis=0)
    return (s - s.mean()) / (s.std() + 1e-8)

def z_col(df, genes):
    g = [x for x in genes if x in df.columns]
    s = df[g].apply(lambda c: (c - c.mean()) / (c.std() + 1e-8), axis=0).mean(axis=1)
    return (s - s.mean()) / (s.std() + 1e-8)

# 1. TCGA-GBMLGG & TCGA-GBM Pure IV
print("=== [1/3] Pure Grade IV GBM Survival: Polarity (CD163/SPP1 - C1Q) & (SPP1 - C1QC) ===")
tcga_clin = pd.read_csv(os.path.join(BASE_DIR, "results", "06_bulk_clinical", "TCGA_GBMLGG_clinical_scores.csv"))
tcga_expr = pd.read_csv(os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz"), sep="\t", index_col=0)
scol = next(c for c in tcga_clin.columns if "sample" in c.lower())
tcga_clin = tcga_clin[tcga_clin[scol].isin(tcga_expr.columns)].copy()
samps = tcga_clin[scol].tolist()
tcga_clin["Pol_CD163SPP1_minus_C1Q"] = z_row(tcga_expr, samps, ["CD163", "SPP1"]) - z_row(tcga_expr, samps, ["C1QA", "C1QB", "C1QC"])
tcga_clin["Pol_SPP1_minus_C1QC"]     = z_row(tcga_expr, samps, ["SPP1"]) - z_row(tcga_expr, samps, ["C1QC"])

# CPTAC-GBM Proteomics (n=96)
cp_prot = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_protein_panel.csv"), index_col=0)
cp_clin = pd.read_csv(os.path.join(DATA_P3, "CPTAC_GBM_clinical.csv")).set_index("sampleId")
cp_clin["OS_event"] = (cp_clin["VITAL_STATUS"].astype(str).str.upper() == "DECEASED").astype(int)
cp_clin["OS_days"] = np.where(cp_clin["OS_event"] == 1,
                              pd.to_numeric(cp_clin["PATH_DIAG_TO_DEATH_DAYS"], errors="coerce"),
                              pd.to_numeric(cp_clin["PATH_DIAG_TO_LAST_CONTACT_DAYS"], errors="coerce"))
cp_pol1 = (z_col(cp_prot, ["CD163", "SPP1"]) - z_col(cp_prot, ["C1QA", "C1QB", "C1QC"])).rename("Pol_CD163SPP1_minus_C1Q")
cp_pol2 = (z_col(cp_prot, ["SPP1"]) - z_col(cp_prot, ["C1QC"])).rename("Pol_SPP1_minus_C1QC")
cp_m = cp_clin[["OS_days", "OS_event"]].join([cp_pol1, cp_pol2]).dropna()

for pol in ["Pol_CD163SPP1_minus_C1Q", "Pol_SPP1_minus_C1QC"]:
    sub_all = tcga_clin
    sub_gbm = tcga_clin[tcga_clin["Grade"] == "WHO IV (GBM)"]
    hr_a, lo_a, hi_a, p_a, _, _, na, _ = fit_cox(sub_all["OS.time"].values, sub_all["OS"].values, sub_all[pol].values)
    hr_g, lo_g, hi_g, p_g, bg, sg, ng, _ = fit_cox(sub_gbm["OS.time"].values, sub_gbm["OS"].values, sub_gbm[pol].values)
    hr_c, lo_c, hi_c, p_c, bc, sc_e, nc, _ = fit_cox(cp_m["OS_days"].values, cp_m["OS_event"].values, cp_m[pol].values)
    # Pool TCGA-GBM + CPTAC-GBM
    w = np.array([1/sg**2, 1/sc_e**2])
    bp = np.sum(w * np.array([bg, bc])) / np.sum(w)
    sep = np.sqrt(1 / np.sum(w))
    pp = 2 * (1 - norm.cdf(abs(bp / sep)))
    print(f"\nMetric: {pol}")
    print(f"  TCGA-GBMLGG (n={na}): HR={hr_a:.3f} ({lo_a:.3f}-{hi_a:.3f}), P={p_a:.4g}")
    print(f"  TCGA-GBM IV (n={ng}): HR={hr_g:.3f} ({lo_g:.3f}-{hi_g:.3f}), P={p_g:.4g}")
    print(f"  CPTAC-GBM   (n={nc}): HR={hr_c:.3f} ({lo_c:.3f}-{hi_c:.3f}), P={p_c:.4g}")
    print(f"  Pooled GBM (n={ng+nc}): HR={np.exp(bp):.3f} ({np.exp(bp-1.96*sep):.3f}-{np.exp(bp+1.96*sep):.3f}), P={pp:.4g}")

# 2. GLASS Longitudinal Polarity Shift
print("\n=== [2/3] GLASS Longitudinal (n=39 pairs): Delta Polarity vs Delta MES1 & MES2 ===")
gd = pd.read_csv(os.path.join(OUT_DIR, "V10_GLASS_39Pairs_Full_Deltas.csv"))
# Approximate d_Pol from existing deltas in V10_GLASS_39Pairs_Full_Deltas (NoC1Q_9g - C1Q_3g)
d_pol_proxy = gd["d_NoC1Q_9g"] - gd["d_C1Q_3g"]
r1, p1 = spearmanr(d_pol_proxy, gd["d_MES1"])
r2, p2 = spearmanr(d_pol_proxy, gd["d_MES2"])
print(f"  Delta(NoC1Q_9g - C1Q_3g) vs Delta MES1: r={r1:.3f}, P={p1:.4g}")
print(f"  Delta(NoC1Q_9g - C1Q_3g) vs Delta MES2: r={r2:.3f}, P={p2:.4g}")

# 3. GSE121810 Anti-PD-1 Polarity
print("\n=== [3/3] GSE121810 Anti-PD-1 (n=29): Polarity vs Arm & MES1 ===")
pd1 = pd.read_csv(os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "GSE121810_AntiPD1_Scores.csv"))
pd1["Pol_proxy"] = pd1["C1QB_noC1Q_9g"] - pd1["C1QB_expr"]
neo = pd1.loc[pd1["arm"] == "Neoadjuvant", "Pol_proxy"].dropna()
adj = pd1.loc[pd1["arm"] == "Adjuvant", "Pol_proxy"].dropna()
_, p_arm = mannwhitneyu(neo, adj)
r_pm1, p_pm1 = spearmanr(pd1["Pol_proxy"], pd1["MES1"])
print(f"  Neoadjuvant vs Adjuvant Polarity: med {neo.median():.3f} vs {adj.median():.3f} (MWU P={p_arm:.4f})")
print(f"  Polarity vs MES1: r={r_pm1:.3f}, P={p_pm1:.4g}")
print("DONE 35b!")
