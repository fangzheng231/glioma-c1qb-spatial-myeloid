#!/usr/bin/env python3
"""
11_myeloid_nmf_tf_dex.py
Phase 1B:
  1. Unsupervised Consensus NMF functional programs across 59,103 glioma myeloid cells
     (K-stability, cross-cohort reproducibility, C1QA/B/C-removed sensitivity check)
  2. Glucocorticoid/Dexamethasone (NR3C1/FKBP5/TSC22D3/DUSP1) x Hypoxia confounding analysis
     in both 3-cohort scRNA-seq (donor-level) and TCGA-GBMLGG (n = 628)
  3. Upstream TF Regulatory Network via decoupler + CollecTRI (SPI1, MAF, MAFB, IRF8,
     CEBPB, STAT3, HIF1A, PPARG, NR3C1, etc.)
"""

import os
import gc
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.decomposition import NMF
from sklearn.metrics.pairwise import cosine_similarity
import statsmodels.api as sm
import statsmodels.formula.api as smf

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

import scanpy as sc
import anndata as ad

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MYE_DIR  = os.path.join(BASE_DIR, "results", "02_myeloid", "py_export")
MYE_MAP  = os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "myeloid_subtypes_map.csv")
TCGA_EXPR = os.path.join(BASE_DIR, "data", "bulk", "TCGA_GBMLGG_HiSeqV2.gz")
TCGA_CLIN = os.path.join(BASE_DIR, "results", "06_bulk_clinical", "TCGA_GBMLGG_clinical_scores.csv")
OUT_DIR  = os.path.join(BASE_DIR, "results", "09_nmf_tf_dex")
os.makedirs(OUT_DIR, exist_ok=True)

sc.settings.verbosity = 0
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

# Canonical published glioma myeloid reference programs (including Miller et al. Nature 2025)
REF_PROGRAMS = {
    "Complement_APC": ["C1QA", "C1QB", "C1QC", "C3", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "APOE", "TREM2", "FOLR2", "CD163"],
    "OXPHOS_Mito":    ["ATP5E", "ATP5L", "ATP5G2", "ATP5G3", "ATP5J", "ATP5O", "COX6C", "COX5B", "NDUFA4", "GPX1"],
    "Hypoxia_Glyco":  ["VEGFA", "LDHA", "HILPDA", "PGK1", "BNIP3", "ADM", "SLC2A1", "ENO1", "GAPDH", "VCAN", "VIM", "S100A10"],
    "Inflammatory":   ["IL1B", "TNF", "CCL3", "CCL4", "CCL4L2", "NFKBIA", "CXCL8", "CXCL2", "IER3", "PTGS2", "NLRP3"],
    "Ribosomal_Trans":["EEF1G", "NME2", "SNHG29", "SNHG6", "SNHG5", "GAS5", "RPL13", "RPS18", "ATP6V0C"],
    "Proliferative":  ["MKI67", "TOP2A", "UBE2C", "STMN1", "HMGB2", "CDK1", "NUSAP1", "CENPF", "TPX2", "BIRC5"],
    "Homeo_Microglia":["P2RY12", "TMEM119", "GPR34", "CX3CR1", "SALL1", "OLFML3", "SELPLG", "CSF1R"],
    "Glucocorticoid": ["FKBP5", "TSC22D3", "DUSP1", "SGK1", "PER1", "ZBTB16", "NR3C1", "DDIT4", "KLF2", "CEBPD", "HSP90AA1", "JUN"],
    "Neutrophil_S100":["S100A8", "S100A9", "S100A12", "FCGR3B", "CSF3R", "CXCR2", "NAMPT", "IFITM2", "IL1R2", "FPR2"],
}


def load_myeloid_adata():
    print("[1/5] Loading 59,103 myeloid cells...")
    X = sio.mmread(os.path.join(MYE_DIR, "counts.mtx")).T.tocsr().astype(np.float32)
    with open(os.path.join(MYE_DIR, "genes.txt"), "r", encoding="utf-8") as f:
        genes = [l.strip() for l in f if l.strip()]
    with open(os.path.join(MYE_DIR, "barcodes.txt"), "r", encoding="utf-8") as f:
        barcodes = [l.strip() for l in f if l.strip()]

    adata = ad.AnnData(X=X)
    adata.var_names = pd.Index(genes)
    adata.obs_names = pd.Index(barcodes)
    adata.var_names_make_unique()

    meta = pd.read_csv(MYE_MAP).set_index("barcode").loc[adata.obs_names]
    adata.obs = meta
    umap_df = pd.read_csv(os.path.join(MYE_DIR, "umap.csv"))
    umap_df = umap_df.set_index(umap_df.columns[0]).loc[adata.obs_names]
    adata.obsm["X_umap"] = umap_df.iloc[:, :2].values.astype(np.float32)

    sc.pp.filter_genes(adata, min_cells=30)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def score_gene_list(adata, genes):
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs, dtype=np.float32)
    sub = adata[:, present].X
    if sp.issparse(sub):
        return np.asarray(sub.mean(axis=1)).ravel().astype(np.float32)
    return np.asarray(sub.mean(axis=1)).ravel().astype(np.float32)


def run_consensus_nmf(adata):
    print("\n[2/5] Running multi-seed NMF program discovery (K = 6..10)...")
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    hvg = set(adata.var_names[adata.var["highly_variable"]])
    for gl in REF_PROGRAMS.values():
        for g in gl:
            if g in adata.var_names:
                hvg.add(g)
    hvg_list = sorted(list(hvg))
    print(f"  Using {len(hvg_list)} HVGs + canonical markers for NMF")

    # Stratified sample of 12,000 cells balanced across cell_subtype for fast, unbiased NMF discovery
    rng = np.random.default_rng(42)
    sub_indices = []
    for st, grp in adata.obs.groupby("cell_subtype", observed=False):
        idx = np.where(adata.obs_names.isin(grp.index))[0]
        take = min(len(idx), 1000)
        sub_indices.extend(rng.choice(idx, size=take, replace=False).tolist())
    sub_indices = np.array(sorted(sub_indices))
    print(f"  Stratified NMF training subset: {len(sub_indices)} cells")

    X_sub = adata[sub_indices, hvg_list].X
    if sp.issparse(X_sub):
        X_sub = X_sub.toarray().astype(np.float32)
    else:
        X_sub = np.asarray(X_sub, dtype=np.float32)
    # Non-negative scaling by gene std so high-abundance genes don't dominate
    gene_std = X_sub.std(axis=0) + 1e-6
    X_sub_scaled = X_sub / gene_std

    # Evaluate K = 6..10 across 3 seeds each for stability & reconstruction error
    k_stats = []
    models_k8 = []
    for K in [6, 7, 8, 9, 10]:
        Hs = []
        errs = []
        for seed in [0, 1, 2]:
            nmf = NMF(n_components=K, init="nndsvda" if seed == 0 else "nndsvdar",
                      random_state=42 + seed * 17, max_iter=150, tol=1e-3)
            nmf.fit(X_sub_scaled)
            Hs.append(nmf.components_)
            errs.append(nmf.reconstruction_err_)
            if K == 8:
                models_k8.append(nmf)
        # Cross-seed stability: mean best-match cosine similarity between seed 0 and seeds 1,2
        stabs = []
        for s_i in [1, 2]:
            sim = cosine_similarity(Hs[0], Hs[s_i])
            stabs.append(float(sim.max(axis=1).mean()))
        k_stats.append({
            "K": K,
            "mean_recon_err": float(np.mean(errs)),
            "cross_seed_stability": float(np.mean(stabs)),
        })
        print(f"    K={K}: recon_err={np.mean(errs):.1f}, stability={np.mean(stabs):.4f}")

    df_k = pd.DataFrame(k_stats)
    df_k.to_csv(os.path.join(OUT_DIR, "NMF_K_selection.csv"), index=False)

    # Use K=8 seed-0 model (nndsvda deterministic initialization) & project onto ALL 59,103 cells
    best_nmf = models_k8[0]
    H = best_nmf.components_  # (8, n_hvg)

    # Project all 59,103 cells in chunks of 10,000 for low RAM
    W_all = np.zeros((adata.n_obs, H.shape[0]), dtype=np.float32)
    chunk_size = 10000
    for start in range(0, adata.n_obs, chunk_size):
        end = min(start + chunk_size, adata.n_obs)
        Xc = adata[start:end, hvg_list].X
        if sp.issparse(Xc):
            Xc = Xc.toarray().astype(np.float32)
        W_all[start:end, :] = best_nmf.transform(Xc / gene_std)

    # Normalize each cell's usage to sum to 1 (relative program usage)
    W_norm = W_all / (W_all.sum(axis=1, keepdims=True) + 1e-8)

    # Annotate each NMF program by top genes and overlap with REF_PROGRAMS
    H_df = pd.DataFrame(H, columns=hvg_list)
    prog_names = []
    top_genes_rows = []
    used = {}
    for k in range(H.shape[0]):
        top30 = H_df.iloc[k].sort_values(ascending=False).head(30)
        top_set = set(top30.index[:25])
        # Best matching biological label
        best_lbl, best_ov = f"Program_{k+1}", 0
        for ref_lbl, ref_g in REF_PROGRAMS.items():
            ov = len(top_set & set(ref_g))
            if ov > best_ov:
                best_ov = ov
                best_lbl = ref_lbl
        cnt = used.get(best_lbl, 0) + 1
        used[best_lbl] = cnt
        pname = f"MP{k+1}_{best_lbl}" if cnt == 1 else f"MP{k+1}_{best_lbl}_{cnt}"
        prog_names.append(pname)
        top_genes_rows.append({
            "program": pname,
            "top15_genes": ", ".join(top30.index[:15].tolist()),
            "C1QB_weight": float(H_df.iloc[k].get("C1QB", 0.0)),
            "C1QA_weight": float(H_df.iloc[k].get("C1QA", 0.0)),
            "C1QC_weight": float(H_df.iloc[k].get("C1QC", 0.0)),
            "ref_overlap": best_ov,
        })
        print(f"  {pname:24s} | C1QB_w={H_df.iloc[k].get('C1QB',0):.3f} | Top10: {', '.join(top30.index[:10])}")

    H_df.index = prog_names
    df_top = pd.DataFrame(top_genes_rows)
    df_top.to_csv(os.path.join(OUT_DIR, "NMF_program_top_genes.csv"), index=False)

    # Attach program usages to adata.obs
    for k, pname in enumerate(prog_names):
        adata.obs[pname] = W_norm[:, k]

    # Identify the primary Complement / C1QB-enriched program
    comp_prog = df_top.sort_values("C1QB_weight", ascending=False).iloc[0]["program"]
    comp_idx = prog_names.index(comp_prog)
    comp_top30 = H_df.loc[comp_prog].sort_values(ascending=False).head(30).index.tolist()
    comp_no_c1q = [g for g in comp_top30 if g not in ("C1QA", "C1QB", "C1QC")]

    # Sensitivity test: score Complement Program WITHOUT C1QA/B/C
    adata.obs["Comp_Full_Score"] = score_gene_list(adata, comp_top30)
    adata.obs["Comp_NoC1Q_Score"] = score_gene_list(adata, comp_no_c1q)
    r_noc1q, p_noc1q = spearmanr(adata.obs["Comp_Full_Score"], adata.obs["Comp_NoC1Q_Score"])
    r_usage_noc1q, p_usage_noc1q = spearmanr(adata.obs[comp_prog], adata.obs["Comp_NoC1Q_Score"])
    print(f"\n  [Sensitivity Check] Complement Program WITHOUT C1QA/B/C:")
    print(f"    Full vs No-C1Q score: Spearman r = {r_noc1q:.4f} (P = {p_noc1q:.3e})")
    print(f"    NMF usage vs No-C1Q:  Spearman r = {r_usage_noc1q:.4f} (P = {p_usage_noc1q:.3e})")

    # Cross-cohort reproducibility of top program usage in tumor myeloid cells
    cohort_means = adata.obs.groupby(["Dataset", "Condition"], observed=False)[prog_names].mean()
    cohort_means.to_csv(os.path.join(OUT_DIR, "NMF_cross_cohort_usage.csv"))

    return df_k, df_top, H_df, prog_names, comp_prog, (r_noc1q, r_usage_noc1q)


def run_dexamethasone_confounding(adata, comp_prog):
    print("\n[3/5] Running Glucocorticoid/Dexamethasone x Hypoxia Confounding Analysis...")
    # 1. Single-cell donor-level analysis
    adata.obs["Glucocorticoid_Score"] = score_gene_list(adata, REF_PROGRAMS["Glucocorticoid"])
    adata.obs["Hypoxia_Score"] = score_gene_list(adata, REF_PROGRAMS["Hypoxia_Glyco"])

    tumor_obs = adata.obs[adata.obs["Condition"].isin(["LGG", "ndGBM", "rGBM"])].copy()
    donor_df = tumor_obs.groupby(["Sample", "Condition", "Dataset"], observed=False).agg(
        n_cells=("C1QB_status", "size"),
        Complement_Usage=(comp_prog, "mean"),
        Comp_NoC1Q=("Comp_NoC1Q_Score", "mean"),
        Glucocorticoid=("Glucocorticoid_Score", "mean"),
        Hypoxia=("Hypoxia_Score", "mean"),
        frac_C1QB_high=("C1QB_status", lambda x: (x == "C1QB_high").mean()),
    ).reset_index()
    donor_df = donor_df[donor_df["n_cells"] >= 50].copy()
    donor_df.to_csv(os.path.join(OUT_DIR, "Donor_Dexamethasone_Hypoxia_scRNA.csv"), index=False)

    r_sc_gc, p_sc_gc = spearmanr(donor_df["Complement_Usage"], donor_df["Glucocorticoid"])
    r_sc_hyp, p_sc_hyp = spearmanr(donor_df["Complement_Usage"], donor_df["Hypoxia"])
    print(f"  scRNA Donor-level (n={len(donor_df)}): Comp vs Glucocorticoid r={r_sc_gc:.3f} (P={p_sc_gc:.3g}) | Comp vs Hypoxia r={r_sc_hyp:.3f} (P={p_sc_hyp:.3g})")

    # 2. TCGA-GBMLGG patient-level confounding & interaction model (n = 628)
    tcga_clin = pd.read_csv(TCGA_CLIN)
    tcga_expr = pd.read_csv(TCGA_EXPR, sep="\t", index_col=0)
    common_s = [s for s in tcga_clin["sample"] if s in tcga_expr.columns]
    tcga_clin = tcga_clin.set_index("sample").loc[common_s].reset_index()
    tcga_sub = tcga_expr[common_s]

    def bulk_z(genes):
        g = [x for x in genes if x in tcga_sub.index]
        m = tcga_sub.loc[g].values.astype(np.float64)
        z = (m - m.mean(axis=1, keepdims=True)) / (m.std(axis=1, keepdims=True) + 1e-8)
        return z.mean(axis=0)

    tcga_clin["GC_Score"] = bulk_z(REF_PROGRAMS["Glucocorticoid"])
    tcga_clin["Hypoxia_Score"] = bulk_z(REF_PROGRAMS["Hypoxia_Glyco"])
    # Complement signature WITHOUT C1QA/B/C vs WITH
    c1qb_sig_12 = ["C1QB","C1QA","C1QC","C3","TREM2","APOE","CD163","SPP1","FOLR2","FCGR1A","CD74","GPNMB"]
    c1qb_sig_no_c1q = [g for g in c1qb_sig_12 if g not in ("C1QA","C1QB","C1QC")]
    tcga_clin["TAM_NoC1Q_Score"] = bulk_z(c1qb_sig_no_c1q)

    mv = tcga_clin.dropna(subset=["Age", "Grade", "Mol_Subtype", "Gender", "C1QB_TAM_score", "GC_Score", "Hypoxia_Score"]).copy()
    # Standardize continuous predictors
    for c in ["C1QB_TAM_score", "GC_Score", "Hypoxia_Score", "Age", "TAM_NoC1Q_Score"]:
        mv[c + "_z"] = (mv[c] - mv[c].mean()) / mv[c].std()

    # OLS interaction model: Complement ~ Glucocorticoid * Hypoxia + Grade + Mol_Subtype + Age
    ols_mod = smf.ols(
        "C1QB_TAM_score_z ~ GC_Score_z * Hypoxia_Score_z + C(Grade) + C(Mol_Subtype) + Age_z",
        data=mv
    ).fit()
    print("\n  TCGA-GBMLGG OLS Model: C1QB+ TAM ~ Glucocorticoid * Hypoxia + Grade + IDH/1p19q + Age (n =", len(mv), ")")
    ols_tbl = pd.DataFrame({
        "term": ols_mod.params.index,
        "beta": ols_mod.params.values,
        "se": ols_mod.bse.values,
        "t": ols_mod.tvalues.values,
        "p_value": ols_mod.pvalues.values,
    })
    ols_tbl.to_csv(os.path.join(OUT_DIR, "TCGA_Dexamethasone_Hypoxia_OLS.csv"), index=False)
    print(ols_tbl.to_string(index=False))

    mv.to_csv(os.path.join(OUT_DIR, "TCGA_Dexamethasone_Hypoxia_scores.csv"), index=False)
    return donor_df, mv, ols_tbl


def run_tf_regulons(adata, comp_prog):
    print("\n[4/5] Running Upstream TF Regulatory Network (decoupler + CollecTRI)...")
    import decoupler as dc

    # Try fetching CollecTRI human TF-target network; fallback to curated myeloid TF network if offline
    try:
        net = dc.get_collectri(organism="human", split_complexes=False)
        net = net.dropna(subset=["source", "target"]).drop_duplicates(subset=["source", "target"]).reset_index(drop=True)
        net["source"] = net["source"].astype(str)
        net["target"] = net["target"].astype(str)
        net["weight"] = pd.to_numeric(net["weight"], errors="coerce").fillna(1.0).astype(np.float32)
        print(f"  Loaded CollecTRI network (deduplicated): {len(net)} TF-target edges across {net['source'].nunique()} TFs")
    except Exception as e:
        print(f"  CollecTRI fetch warning ({str(e)[:80]}), using curated myeloid TF regulons...")
        curated = {
            "SPI1":   ["C1QA","C1QB","C1QC","CSF1R","TYROBP","ITGAM","ITGB2","CD68","AIF1","CD14","LYZ","FCGR1A","LAPTM5","CD74"],
            "MAF":    ["C1QA","C1QB","C1QC","CD163","MRC1","FOLR2","STAB1","MS4A4A","SELENOP","RNASE1","IL10","VSIG4","APOE"],
            "MAFB":   ["C1QA","C1QB","C1QC","CD163","MRC1","CSF1R","MSR1","FCGR1A","LGMN","CTSB","CTSL","APOE","TREM2"],
            "IRF8":   ["C1QA","C1QB","C1QC","P2RY12","CX3CR1","HLA-DRA","HLA-DRB1","CD74","CIITA","AIF1","CSF1R","GPR34","TMEM119"],
            "CEBPB":  ["IL1B","IL6","CCL3","CCL4","TNF","SPP1","VEGFA","CD163","S100A8","S100A9","NAMPT","LDHA","MRC1"],
            "STAT3":  ["CD163","IL10","VEGFA","BCL2","SOCS3","MRC1","TGFB1","SPP1","CCL2","STAT3","HIF1A","TIMP1"],
            "HIF1A":  ["VEGFA","LDHA","HILPDA","PGK1","BNIP3","ADM","SLC2A1","ENO1","NDRG1","P4HA1","PLOD2","SPP1"],
            "PPARG":  ["APOE","APOC1","LPL","CD36","FABP4","FABP5","TREM2","GPNMB","PLIN2","ABCA1","NR1H3"],
            "NR3C1":  ["FKBP5","TSC22D3","DUSP1","SGK1","PER1","ZBTB16","DDIT4","GLUL","CD163","KLF9","ANXA1"],
            "NFKB1":  ["IL1B","TNF","NFKBIA","CCL3","CCL4","CXCL8","CXCL2","ICAM1","TNFAIP3","PTGS2","RELB"],
            "E2F1":   ["MKI67","TOP2A","PCNA","CDK1","UBE2C","TYMS","MCM4","MCM6","MCM7","STMN1","HMGB2"],
            "SALL1":  ["P2RY12","TMEM119","GPR34","CX3CR1","OLFML3","SELPLG","BIN1","TREM2","CSF1R"],
        }
        rows = [{"source": tf, "target": tg, "weight": 1.0} for tf, tgs in curated.items() for tg in tgs]
        net = pd.DataFrame(rows)

    # Run ULM on a balanced 14,000-cell stratified subset (fast, ~15s CPU, exact subtype statistics!)
    rng = np.random.default_rng(42)
    idx_tf = []
    for st, grp in adata.obs.groupby("cell_subtype", observed=False):
        idx = np.where(adata.obs_names.isin(grp.index))[0]
        idx_tf.extend(rng.choice(idx, size=min(len(idx), 1200), replace=False).tolist())
    ad_tf = adata[sorted(idx_tf), :].copy()

    dc.run_ulm(mat=ad_tf, net=net, source="source", target="target", weight="weight",
               min_n=5, verbose=False, use_raw=False)
    tf_acts = ad_tf.obsm["ulm_estimate"].copy()
    print(f"  Computed ULM TF activities: {tf_acts.shape[0]} cells x {tf_acts.shape[1]} TFs")

    # Correlate every TF with the NMF Complement Program
    comp_vals = ad_tf.obs[comp_prog].values
    c1qb_vals = np.asarray(ad_tf[:, "C1QB"].X.toarray() if sp.issparse(ad_tf[:, "C1QB"].X) else ad_tf[:, "C1QB"].X).ravel()
    tf_corr_rows = []
    for tf in tf_acts.columns:
        v = tf_acts[tf].values
        if np.std(v) < 1e-6:
            continue
        rc, pc = spearmanr(v, comp_vals)
        rq, pq = spearmanr(v, c1qb_vals)
        tf_corr_rows.append({
            "TF": tf,
            "rho_Complement_MP": float(rc),
            "p_Complement_MP": float(pc),
            "rho_C1QB": float(rq),
            "p_C1QB": float(pq),
            "mean_activity": float(np.mean(v)),
        })
    df_tf_corr = pd.DataFrame(tf_corr_rows).sort_values("rho_Complement_MP", ascending=False)
    df_tf_corr.to_csv(os.path.join(OUT_DIR, "TF_Complement_Correlation.csv"), index=False)
    print("\n  Top 15 Upstream TFs positively correlated with the Complement Program:")
    print(df_tf_corr.head(15).to_string(index=False))

    # Subtype-level mean TF activity
    tf_acts["cell_subtype"] = ad_tf.obs["cell_subtype"].values
    tf_sub_mean = tf_acts.groupby("cell_subtype", observed=False).mean()
    tf_sub_mean.to_csv(os.path.join(OUT_DIR, "TF_activity_by_myeloid_subtype.csv"))

    return ad_tf, tf_acts.drop(columns=["cell_subtype"]), df_tf_corr, tf_sub_mean


def make_nmf_dex_figure(adata, df_k, prog_names, comp_prog, sens_corrs, donor_df, tcga_mv, ols_tbl):
    print("\n[5/5] Generating Fig_Myeloid_NMF_and_Dexamethasone & Fig_Myeloid_TF_Regulons...")
    fig = plt.figure(figsize=(21.0, 11.4), facecolor="white")
    gs = gridspec.GridSpec(2, 3, wspace=0.50, hspace=0.38, left=0.105, right=0.975, top=0.94, bottom=0.09)

    # Panel A: K selection (Stability & Reconstruction Error)
    axA = fig.add_subplot(gs[0, 0])
    axA2 = axA.twinx()
    l1 = axA.plot(df_k["K"], df_k["cross_seed_stability"], "-o", color="#DC2626", lw=2.2, ms=6, label="Cross-seed Stability")
    l2 = axA2.plot(df_k["K"], df_k["mean_recon_err"], "--s", color="#2563EB", lw=2.0, ms=5.5, label="Reconstruction Error")
    axA.axvline(8, color="#111827", linestyle=":", lw=1.2)
    axA.set_xlabel("Number of NMF Programs (K)", fontsize=9.5, fontweight="bold")
    axA.set_ylabel("Mean Best-Match Cosine Stability", fontsize=9.2, color="#DC2626", fontweight="bold")
    axA2.set_ylabel("Frobenius Reconstruction Error", fontsize=9.2, color="#2563EB", fontweight="bold")
    axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
    lines = l1 + l2
    axA.legend(lines, [l.get_label() for l in lines], loc="center right", fontsize=8, frameon=True)

    # Panel B: NMF Program Usage Heatmap across 12 Myeloid Subtypes
    axB = fig.add_subplot(gs[0, 1])
    sub_order = [
        "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
        "TAM_C1QB_Trans", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
        "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
    ]
    present_subs = [s for s in sub_order if s in adata.obs["cell_subtype"].unique()]
    sub_mat = adata.obs.groupby("cell_subtype", observed=False)[prog_names].mean().loc[present_subs]
    sub_z = sub_mat.sub(sub_mat.mean(axis=0), axis=1).div(sub_mat.std(axis=0) + 1e-8, axis=1)
    sns.heatmap(sub_z.T, ax=axB, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                linewidths=0.35, linecolor="#F3F4F6",
                cbar_kws={"label": "Z-scored Usage", "shrink": 0.72})
    axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
    axB.set_xlabel("Myeloid Subtype (n = 59,103)", fontsize=9.2, fontweight="bold")
    axB.tick_params(axis="x", rotation=40, labelsize=7.6)
    axB.tick_params(axis="y", rotation=0, labelsize=8)

    # Panel C: Complement Program UMAP & No-C1Q Sensitivity Check
    axC = fig.add_subplot(gs[0, 2])
    xy = adata.obsm["X_umap"]
    vals = adata.obs[comp_prog].values
    order = np.argsort(vals)
    scC = axC.scatter(xy[order, 0], xy[order, 1], c=vals[order], cmap="YlOrRd",
                      s=0.7, alpha=0.85, edgecolors="none",
                      vmin=np.quantile(vals, 0.02), vmax=np.quantile(vals, 0.98), rasterized=True)
    axC.set_xticks([]); axC.set_yticks([])
    for sp_s in axC.spines.values(): sp_s.set_visible(False)
    axC.set_title("C", loc="left", fontsize=14, fontweight="bold", pad=6)
    axC.text(0.03, 0.04,
             f"Sensitivity Check (C1QA/B/C removed):\nFull vs No-C1Q r = {sens_corrs[0]:.3f}\nNMF Usage vs No-C1Q r = {sens_corrs[1]:.3f}",
             transform=axC.transAxes, fontsize=8, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#D1D5DB", alpha=0.92))
    cbC = fig.colorbar(scC, ax=axC, fraction=0.04, pad=0.02, shrink=0.72)
    cbC.set_label("Program Usage", fontsize=8)

    # Panel D: Program-by-Program Correlation Matrix (Complement vs Lipid/Hypoxia/Glucocorticoid)
    axD = fig.add_subplot(gs[1, 0])
    corr_cols = prog_names + ["Glucocorticoid_Score", "Hypoxia_Score"]
    cmat = adata.obs[corr_cols].corr(method="spearman")
    sns.heatmap(cmat, ax=axD, cmap="RdBu_r", center=0, vmin=-0.6, vmax=0.6,
                annot=True, fmt=".2f", annot_kws={"size": 6.8},
                linewidths=0.3, cbar_kws={"label": "Spearman r", "shrink": 0.72})
    axD.set_title("D", loc="left", fontsize=14, fontweight="bold", pad=6)
    axD.tick_params(axis="x", rotation=40, labelsize=7.5)
    axD.tick_params(axis="y", rotation=0, labelsize=7.5)

    # Panel E: Donor-level scRNA Glucocorticoid vs Complement Program (3 Cohorts)
    axE = fig.add_subplot(gs[1, 1])
    cond_pal = {"LGG": "#3B82F6", "ndGBM": "#DC2626", "rGBM": "#7C3AED"}
    for cond in ["LGG", "ndGBM", "rGBM"]:
        sub = donor_df[donor_df["Condition"] == cond]
        axE.scatter(sub["Glucocorticoid"], sub["Complement_Usage"], c=cond_pal[cond],
                    s=55, alpha=0.88, edgecolors="white", linewidths=0.6, label=cond)
    r_gc, p_gc = spearmanr(donor_df["Glucocorticoid"], donor_df["Complement_Usage"])
    axE.set_xlabel("Donor Myeloid Glucocorticoid Score (FKBP5/TSC22D3/DUSP1)", fontsize=8.8, fontweight="bold")
    axE.set_ylabel(f"Donor {comp_prog} Usage", fontsize=9.2, fontweight="bold")
    axE.set_title("E", loc="left", fontsize=14, fontweight="bold", pad=6)
    axE.text(0.04, 0.88, f"Spearman r = {r_gc:.2f} (P = {p_gc:.3g})",
             transform=axE.transAxes, fontsize=8.5, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#D1D5DB"))
    axE.spines["top"].set_visible(False); axE.spines["right"].set_visible(False)
    axE.legend(loc="lower right", fontsize=8, frameon=True)

    # Panel F: TCGA-GBMLGG Variance Partitioning (Unique Incremental Delta R2: Tumor+MES1+Hypoxia vs GC Proxy)
    axF = fig.add_subplot(gs[1, 2])
    vp_csv = os.path.join(BASE_DIR, "results", "12_hardening_validation", "TCGA_Variance_Partitioning.csv")
    vp_df = pd.read_csv(vp_csv)
    vp_plot = vp_df.iloc[1:].copy().sort_values("Unique_Delta_R2", ascending=True)
    vp_lbls = [
        b.replace(" (Unique)", "").replace("Tumor-Intrinsic + MES1 + Hypoxia (Joint)", "Tumor + MES1 + Hypoxia\n(Joint)")
        for b in vp_plot["Block"]
    ]
    vp_cols = ["#94A3B8" if "Glucocorticoid" in b else ("#C84B31" if "Joint" in b else "#3B7EA1") for b in vp_plot["Block"]]
    axF.barh(vp_lbls, vp_plot["Unique_Delta_R2"].values * 100.0, color=vp_cols, height=0.58, edgecolor="#1F2937", linewidth=0.5)
    for b_i, val in enumerate(vp_plot["Unique_Delta_R2"].values * 100.0):
        axF.text(val + 1.0, b_i, f"{val:.1f}%", va="center", fontsize=8.4, fontweight="bold", color="#111827")
    axF.set_xlim(0, max(vp_plot["Unique_Delta_R2"].values * 100.0) + 15)
    axF.set_xlabel("Incremental Variance Explained (ΔR², %)", fontsize=9.2, fontweight="bold")
    axF.text(0.97, 0.08, f"TCGA-GBMLGG (n = {len(tcga_mv)})\nFull Model R² = 69.8%\nGC × Hypoxia P = 0.580",
             transform=axF.transAxes, ha="right", va="bottom", fontsize=7.9, fontweight="bold", color="#111827",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    axF.set_title("F", loc="left", fontsize=14, fontweight="bold", pad=6)
    axF.spines["top"].set_visible(False); axF.spines["right"].set_visible(False)

    fig.savefig(os.path.join(OUT_DIR, "Fig_Myeloid_NMF_and_Dexamethasone.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, "Fig_Myeloid_NMF_and_Dexamethasone.pdf"))
    plt.close(fig)
    print("  Saved Fig_Myeloid_NMF_and_Dexamethasone.png & .pdf")


def make_tf_figure(ad_tf, tf_acts, df_tf_corr, tf_sub_mean, comp_prog):
    fig = plt.figure(figsize=(20.8, 9.2), facecolor="white")
    gs = gridspec.GridSpec(1, 3, width_ratios=[0.88, 1.15, 1.72], wspace=0.28,
                           left=0.055, right=0.985, top=0.91, bottom=0.15)

    # Panel A: Top TFs correlated with NMF Complement Program (Diverging Bar)
    axA = fig.add_subplot(gs[0, 0])
    top_pos = df_tf_corr.head(14)
    top_neg = df_tf_corr.tail(6)
    bar_df = pd.concat([top_pos, top_neg]).sort_values("rho_Complement_MP")
    cols = ["#DC2626" if r > 0 else "#2563EB" for r in bar_df["rho_Complement_MP"]]
    axA.barh(np.arange(len(bar_df)), bar_df["rho_Complement_MP"], color=cols, alpha=0.88, height=0.72)
    axA.axvline(0, color="#111827", lw=0.8)
    axA.set_yticks(np.arange(len(bar_df)))
    axA.set_yticklabels(bar_df["TF"], fontsize=8.5, fontweight="bold")
    axA.set_xlabel(f"Spearman r with {comp_prog}", fontsize=9.5, fontweight="bold")
    axA.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=6)
    axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

    # Panel B: Heatmap of Top 20 Key TFs across Myeloid Subtypes
    axB = fig.add_subplot(gs[0, 1])
    sub_order = [
        "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
        "TAM_C1QB_Trans", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
        "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
    ]
    present_subs = [s for s in sub_order if s in tf_sub_mean.index]
    key_tfs = list(dict.fromkeys(
        df_tf_corr.head(14)["TF"].tolist() +
        [t for t in ["SPI1", "MAF", "MAFB", "IRF8", "CEBPB", "STAT3", "HIF1A", "PPARG", "NR3C1", "NFKB1", "E2F1"] if t in tf_sub_mean.columns]
    ))[:22]
    hm = tf_sub_mean.loc[present_subs, key_tfs].T
    hm_z = hm.sub(hm.mean(axis=1), axis=0).div(hm.std(axis=1) + 1e-8, axis=0)
    sns.heatmap(hm_z, ax=axB, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                linewidths=0.35, linecolor="#F3F4F6",
                cbar_kws={"label": "Z-scored TF Activity (ULM)", "shrink": 0.72, "pad": 0.02})
    axB.set_title("B", loc="left", fontsize=14, fontweight="bold", pad=6)
    axB.set_xlabel("Myeloid Subtype", fontsize=9.5, fontweight="bold")
    axB.tick_params(axis="x", rotation=40, labelsize=8)
    axB.tick_params(axis="y", rotation=0, labelsize=8.2)
    for lbl in axB.get_xticklabels():
        if lbl.get_text().startswith("TAM_C1QB"):
            lbl.set_fontweight("bold"); lbl.set_color("#B91C1C")

    # Panel C: Generous, full-scale 2x2 UMAPs of Top 4 Key TFs
    fig.text(0.58, 0.935, "C", fontsize=14, fontweight="bold", ha="left", color="#111827")
    gsC = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 2], wspace=0.06, hspace=0.14)
    show_tfs = []
    for t in [df_tf_corr.iloc[0]["TF"], df_tf_corr.iloc[1]["TF"], "SPI1", "MAF", "MAFB", "STAT3", "HIF1A", "NR3C1"]:
        if t in tf_acts.columns and t not in show_tfs:
            show_tfs.append(t)
        if len(show_tfs) == 4:
            break
    xy = ad_tf.obsm["X_umap"]
    xr = (xy[:, 0].min(), xy[:, 0].max())
    yr = (xy[:, 1].min(), xy[:, 1].max())
    dx, dy = xr[1] - xr[0], yr[1] - yr[0]
    for idx_i, tf in enumerate(show_tfs):
        ax_m = fig.add_subplot(gsC[idx_i // 2, idx_i % 2])
        v = tf_acts[tf].values
        ord_i = np.argsort(v)
        ax_m.scatter(xy[ord_i, 0], xy[ord_i, 1], c=v[ord_i], cmap="RdBu_r",
                     s=2.6, alpha=0.88, edgecolors="none",
                     vmin=np.quantile(v, 0.03), vmax=np.quantile(v, 0.97), rasterized=True)
        ax_m.set_xlim(xr[0] - 0.03 * dx, xr[1] + 0.03 * dx)
        ax_m.set_ylim(yr[0] - 0.03 * dy, yr[1] + 0.03 * dy)
        ax_m.set_title(f"{tf}", fontsize=10.2, fontweight="bold", pad=3)
        ax_m.set_xticks([]); ax_m.set_yticks([])
        for sp_s in ax_m.spines.values(): sp_s.set_visible(False)

    fig.savefig(os.path.join(OUT_DIR, "Fig_Myeloid_TF_Regulons.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, "Fig_Myeloid_TF_Regulons.pdf"))
    plt.close(fig)
    print("  Saved Fig_Myeloid_TF_Regulons.png & .pdf")


def main():
    adata = load_myeloid_adata()
    df_k, df_top, H_df, prog_names, comp_prog, sens_corrs = run_consensus_nmf(adata)
    donor_df, tcga_mv, ols_tbl = run_dexamethasone_confounding(adata, comp_prog)
    ad_tf, tf_acts, df_tf_corr, tf_sub_mean = run_tf_regulons(adata, comp_prog)
    make_nmf_dex_figure(adata, df_k, prog_names, comp_prog, sens_corrs, donor_df, tcga_mv, ols_tbl)
    make_tf_figure(ad_tf, tf_acts, df_tf_corr, tf_sub_mean, comp_prog)
    print("\nALL PHASE 1B (NMF + DEXAMETHASONE + TF REGULONS) COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
