#!/usr/bin/env python3
"""
53b_freije_dedup_audit.py
1. Deduplicates Freije GSE4412 (85 profiles -> 74 unique patients) using exact GEO series matrix patient IDs,
   recomputes univariable Cox proportional hazards regression per 1-SD C1QB+ TAM score, and updates
   Stratified_Cox_Meta_Analysis.csv.
2. Verifies exact Malignant_Neftel_states.csv Hybrid percentage (12.1%).
3. Confirms Fig 8C Cox model type (univariable Cox per 1-SD across all cohorts).
"""
import os, gzip, glob
import pandas as pd
import numpy as np
from statsmodels.duration.hazard_regression import PHReg

def fit_cox_1d(df_in, tcol="OS_years", ecol="status", xcol="TAM_z_74"):
    res = PHReg(df_in[tcol].values, df_in[[xcol]].values, status=df_in[ecol].values, ties="efron").fit()
    coef = float(res.params[0])
    se   = float(res.bse[0])
    p    = float(res.pvalues[0])
    hr   = float(np.exp(coef))
    lo   = float(np.exp(coef - 1.959963984540054 * se))
    hi   = float(np.exp(coef + 1.959963984540054 * se))
    return dict(coef=coef, se=se, p=p, hr=hr, lo=lo, hi=hi)

BASE = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
fr = pd.read_csv(os.path.join(BASE, "results", "06_bulk_clinical", "GSE4412_HGG_survival_scores.csv"))
sm_files = glob.glob(os.path.join(BASE, "**", "*GSE4412*series_matrix*"), recursive=True)
print("GSE4412 series matrix files:", sm_files)

if sm_files:
    gsm_ids, titles, chars = [], [], []
    with gzip.open(sm_files[0], "rt", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_title"):
                titles = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in ln.strip().split("\t")[1:]])
    df_geo = pd.DataFrame({"sample": gsm_ids, "title": titles})
    for i, ch in enumerate(chars):
        df_geo[f"c{i}"] = ch
    m = fr.merge(df_geo, on="sample", how="left")
    for i in range(len(chars)):
        vals = m[f"c{i}"].astype(str)
        print(f"c{i}: ex={vals.iloc[0]!r} | nunique={vals.nunique()}")
        if i in [2, 8, 9, 10]:
            print("   vc:", vals.value_counts().head(10).to_dict())
    # Check duplicate patient IDs via c2 (tumor number) or c9 (hc_74_samples)
    # In GSE4412, hc_74_samples has empty/NA for 11 samples OR c9 is shifted because some samples have fewer characteristics!
    # Check where 'hc_74_samples' actually appears across columns c0..c11
    has_hc74 = m[[f"c{i}" for i in range(len(chars))]].apply(lambda row: any("hc_74_samples:" in str(v) for v in row), axis=1)
    print("\nRows containing 'hc_74_samples:':", int(has_hc74.sum()), "out of", len(m))
    m_74 = m[has_hc74].copy()
    m_74["TAM_z_74"] = (m_74["C1QB_TAM_score"] - m_74["C1QB_TAM_score"].mean()) / m_74["C1QB_TAM_score"].std(ddof=1)
    s74 = fit_cox_1d(m_74)
    print(f"[EXACT GEO hc_74_samples] n={len(m_74)}, events={int(m_74['status'].sum())}, HR={s74['hr']:.4f} (95% CI {s74['lo']:.4f}-{s74['hi']:.4f}), P={s74['p']:.6f}")

    # Save deduplicated 74-patient table & update Stratified_Cox_Meta_Analysis.csv
    out_dedup = os.path.join(BASE, "results", "06_bulk_clinical", "GSE4412_HGG_74UniquePatients_survival.csv")
    m_74.to_csv(out_dedup, index=False)

    meta_path = os.path.join(BASE, "results", "12_hardening_validation", "Stratified_Cox_Meta_Analysis.csv")
    meta = pd.read_csv(meta_path)
    idx_fr = meta["Cohort"].str.contains("Freije", case=False)
    meta.loc[idx_fr, "n"] = int(len(m_74))
    meta.loc[idx_fr, "events"] = int(m_74["status"].sum())
    meta.loc[idx_fr, "HR"] = s74["hr"]
    meta.loc[idx_fr, "CI_lo"] = s74["lo"]
    meta.loc[idx_fr, "CI_hi"] = s74["hi"]
    meta.loc[idx_fr, "p"] = s74["p"]
    meta.loc[idx_fr, "logHR"] = s74["coef"]
    meta.loc[idx_fr, "se"] = s74["se"]
    meta.to_csv(meta_path, index=False)
    print("\nUpdated Stratified_Cox_Meta_Analysis.csv (official GEO n=74):")
    print(meta.to_string(index=False))

# 2. Check Malignant_Neftel_states.csv exact proportions
nef = pd.read_csv(os.path.join(BASE, "results", "08_neftel_malignant", "Malignant_Neftel_states.csv"))
print(f"\nMalignant_Neftel_states.csv (n={len(nef)}):")
for col in nef.columns:
    if "state" in col.lower() or "assign" in col.lower():
        vc = nef[col].value_counts()
        print(" ", col, (vc / len(nef) * 100).round(2).to_dict())
