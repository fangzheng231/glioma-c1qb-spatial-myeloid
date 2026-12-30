#!/usr/bin/env python3
"""
34_build_supplementary_tables_xlsx.py
Package all 8 verified Supplementary Tables (Table S1 - Table S8) plus a Table of Contents
sheet into a publication-ready, cleanly formatted multi-sheet Excel workbook:
  manuscript/Supplementary_Tables_S1_to_S8.xlsx
"""

import os
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
RES_DIR  = os.path.join(BASE_DIR, "results")
AUD_DIR  = os.path.join(RES_DIR, "13_peer_review_audit")
OUT_XLSX = os.path.join(BASE_DIR, "manuscript", "Supplementary_Tables_S1_to_S8.xlsx")

HEADER_FILL = PatternFill("solid", fgColor="1F3A5F")
SUBHDR_FILL = PatternFill("solid", fgColor="D9E2EC")
ZEBRA_FILL  = PatternFill("solid", fgColor="F8FAFC")
TITLE_FONT  = Font(name="Arial", size=12, bold=True, color="111827")
SUB_FONT    = Font(name="Arial", size=10, bold=True, color="1F3A5F")
HDR_FONT    = Font(name="Arial", size=9.5, bold=True, color="FFFFFF")
BODY_FONT   = Font(name="Arial", size=9.5, color="111827")
THIN_SIDE   = Side(style="thin", color="CBD5E1")
CELL_BORDER = Border(left=THIN_SIDE, right=THIN_SIDE, top=THIN_SIDE, bottom=THIN_SIDE)

def write_df_block(ws, start_row, section_title, df):
    ws.cell(row=start_row, column=1, value=section_title).font = SUB_FONT
    ws.cell(row=start_row, column=1).fill = SUBHDR_FILL
    for c in range(2, max(2, len(df.columns) + 1)):
        ws.cell(row=start_row, column=c).fill = SUBHDR_FILL
    hdr_row = start_row + 1
    for j, col in enumerate(df.columns, start=1):
        cell = ws.cell(row=hdr_row, column=j, value=str(col))
        cell.font = HDR_FONT
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = CELL_BORDER
    ws.row_dimensions[hdr_row].height = 24

    for i, (_, row) in enumerate(df.iterrows()):
        r_idx = hdr_row + 1 + i
        for j, val in enumerate(row, start=1):
            if pd.isna(val):
                v = ""
            elif isinstance(val, float):
                v = round(val, 6)
            else:
                v = val
            cell = ws.cell(row=r_idx, column=j, value=v)
            cell.font = BODY_FONT
            cell.border = CELL_BORDER
            cell.alignment = Alignment(horizontal="left" if j == 1 else "center", vertical="center")
            if i % 2 == 1:
                cell.fill = ZEBRA_FILL
    return hdr_row + 1 + len(df) + 2

def autofit_sheet(ws, freeze_cell="A3"):
    ws.freeze_panes = freeze_cell
    for col in ws.columns:
        max_len = 0
        col_letter = get_column_letter(col[0].column)
        for cell in col:
            if cell.row == 1:
                continue
            val_str = str(cell.value or "")
            if len(val_str) > max_len:
                max_len = len(val_str)
        ws.column_dimensions[col_letter].width = min(max(max_len + 3, 11), 46)

wb = Workbook()
ws_toc = wb.active
ws_toc.title = "Contents"
ws_toc["A1"] = "Supplementary Tables S1–S8: Spatial and Longitudinal Coupling of Complement-Associated Myeloid States with Mesenchymal Remodeling in Glioma"
ws_toc["A1"].font = TITLE_FONT

toc_df = pd.DataFrame([
    ["Table S1", "Exploratory In-House iTRAQ Proteomics 4-Tier Prioritization Funnel (with TCGA Multivariable Cox BH-FDR & Single-Cell Myeloid Specificity)"],
    ["Table S2", "Consensus NMF Myeloid Transcriptional Programs (K = 6–10 Stability Selection & K = 8 Top-Weighted Genes)"],
    ["Table S3", "Unified 5-Cohort Pan-Myeloid-Adjusted Effect-Size Matrix Across 12 Myeloid Signatures & Nested OLS Models (CD163/SPP1 vs. Complement/MP3)"],
    ["Table S4", "Overlap-Excluded Reference Program Alignment (0 Shared Genes) & Glucocorticoid Confounding (VIF, Variance Partitioning, Low-GC Sensitivity)"],
    ["Table S5", "Complete 6-Test Neftel Malignant State Donor-Level Coupling (95% CI, BH-FDR) & Bidirectional LIANA TME Crosstalk"],
    ["Table S6", "Dual-Center Visium Spatial Transcriptomics (11 Independent GBM Patients Across 12 Signatures with BH-FDR, Vascular 5–20% Sensitivity, MISTy Spatial-Block CV)"],
    ["Table S7", "GLASS Longitudinal Paired Primary-to-Recurrent Co-Variation (n = 39 Pairs, 12 Signatures, 3-Covariate BH-FDR & Paired Bootstrap Delta r)"],
    ["Table S8", "GBM Cell-Type-Specific HAVCR2 Cellular Origin (Raw UMI & log1p), GSE121810 6-Endpoint BH-FDR & Arm 95% CIs, and Deduplicated 914-Patient Survival Meta-Analysis"],
], columns=["Sheet / Table", "Description"])
write_df_block(ws_toc, 3, "Table of Contents", toc_df)
autofit_sheet(ws_toc, freeze_cell="A5")
ws_toc.column_dimensions["A"].width = 16
ws_toc.column_dimensions["B"].width = 115

# --- Table S1: iTRAQ 4-Tier Funnel ---
ws1 = wb.create_sheet("Table_S1_iTRAQ_Funnel")
ws1["A1"] = "Table S1. Exploratory In-House iTRAQ Proteomics 4-Tier Prioritization Funnel (n = 442 WHO IV UP; 420 Mapped in TCGA Multivariable Cox)"
ws1["A1"].font = TITLE_FONT
df_s1 = pd.read_csv(os.path.join(AUD_DIR, "Audit7_Funnel_with_Cox_BH_FDR.csv"))
write_df_block(ws1, 3, "Complete 4-Tier Proteomics-to-Single-Cell Candidate Table", df_s1)
autofit_sheet(ws1, freeze_cell="A5")

# --- Table S2: Consensus NMF ---
ws2 = wb.create_sheet("Table_S2_Consensus_NMF")
ws2["A1"] = "Table S2. Myeloid Consensus NMF Parameter Selection (K = 6–10) and K = 8 Program Top-Weighted Genes"
ws2["A1"].font = TITLE_FONT
df_k = pd.read_csv(os.path.join(RES_DIR, "09_nmf_tf_dex", "NMF_K_selection.csv"))
df_g = pd.read_csv(os.path.join(RES_DIR, "09_nmf_tf_dex", "NMF_program_top_genes.csv"))
r = write_df_block(ws2, 3, "S2A. Consensus NMF K-Selection (5 Random Seeds, Hungarian Cosine Stability & Frobenius Reconstruction Error)", df_k)
write_df_block(ws2, r, "S2B. K = 8 Consensus NMF Myeloid Programs (Top-15 Genes & C1QA/B/C Gene Weights)", df_g)
autofit_sheet(ws2, freeze_cell="A5")

# --- Table S3: Unified 5-Cohort Matrix & Nested OLS ---
ws3 = wb.create_sheet("Table_S3_5Cohort_NestedOLS")
ws3["A1"] = "Table S3. Unified 5-Cohort Pan-Myeloid-Adjusted Effect-Size Matrix (12 Signatures) and Nested OLS Models"
ws3["A1"].font = TITLE_FONT
df_m4 = pd.read_csv(os.path.join(AUD_DIR, "V11_CrossCohort_Unified_Matrix.csv"))
df_sc = pd.read_csv(os.path.join(AUD_DIR, "V11_scRNA_Donor_Full_Matrix.csv"))
df_no = pd.read_csv(os.path.join(AUD_DIR, "V11_Nested_OLS_CD163_SPP1_vs_Complement.csv"))
r = write_df_block(ws3, 3, "S3A. Unified 4-Cohort Pan-Myeloid-Adjusted Matrix (TCGA-GBM n=121, CPTAC-GBM n=99, Visium n=11 Patients, GLASS n=39 Pairs)", df_m4)
r = write_df_block(ws3, r, "S3B. Single-Cell Myeloid Pseudobulk Donor-Level Matrix (n = 23 Tumors, MES1 & MES2, Raw & Pan-Myeloid Adjusted)", df_sc)
write_df_block(ws3, r, "S3C. Nested OLS Models (Base: MES1 ~ PanMyeloid + CD163 + SPP1 vs. + C1QB / Comp_4g / MP3)", df_no)
autofit_sheet(ws3, freeze_cell="A5")

# --- Table S4: Overlap-Excluded Reference & Glucocorticoid Confounding ---
ws4 = wb.create_sheet("Table_S4_Ref_and_GC")
ws4["A1"] = "Table S4. Overlap-Excluded Reference Program Alignment (0 Shared Genes) and Glucocorticoid Confounding Analyses"
ws4["A1"].font = TITLE_FONT
df_ov = pd.read_csv(os.path.join(AUD_DIR, "V11_OverlapExcluded_Reference_Corrs.csv"))
df_vp = pd.read_csv(os.path.join(RES_DIR, "12_hardening_validation", "TCGA_Variance_Partitioning.csv"))
df_vf = pd.read_csv(os.path.join(AUD_DIR, "Audit6b_TCGA_OLS_VIF.csv"))
df_lg = pd.read_csv(os.path.join(RES_DIR, "12_hardening_validation", "Low_GC_Stratified_Sensitivity.csv"))
r = write_df_block(ws4, 3, "S4A. Overlap-Excluded Correlations Against Curated Complement & Scavenger Signatures (Adapted from Miller et al., Nature 2025)", df_ov)
r = write_df_block(ws4, r, "S4B. TCGA-GBMLGG Nested OLS Variance Partitioning (n = 628, Unique Incremental Delta R2)", df_vp)
r = write_df_block(ws4, r, "S4C. TCGA-GBMLGG OLS Multicollinearity Diagnostics (Variance Inflation Factors, VIF)", df_vf)
write_df_block(ws4, r, "S4D. Bottom-50% Low-Glucocorticoid Stratified Sensitivity Across TCGA, CPTAC-GBM, and GSE121810", df_lg)
autofit_sheet(ws4, freeze_cell="A5")

# --- Table S5: Neftel 6-Test Coupling & LIANA ---
ws5 = wb.create_sheet("Table_S5_Neftel_LIANA")
ws5["A1"] = "Table S5. Complete 6-Test Neftel Malignant State Donor-Level Coupling (95% CI, BH-FDR) and Bidirectional LIANA Crosstalk"
ws5["A1"].font = TITLE_FONT
df_nf = pd.read_csv(os.path.join(AUD_DIR, "Audit4_All_5_Neftel_States_Donor_Coupling_FDR.csv"))
df_li = pd.read_csv(os.path.join(RES_DIR, "12_hardening_validation", "Bidirectional_TAM_Glioma_LR_Circuit.csv"))
r = write_df_block(ws5, 3, "S5A. Donor-Level Spearman Correlations Across All 5 Neftel States + MES-like Fraction (n = 23 Tumors, 2,000-Resample Bootstrap 95% CI & BH-FDR)", df_nf)
write_df_block(ws5, r, "S5B. Top Bidirectional LIANA 5-Algorithm Consensus Ligand-Receptor Axes Between C1QB+ TAMs and Glioma Cells", df_li)
autofit_sheet(ws5, freeze_cell="A5")

# --- Table S6: Dual-Center Visium Spatial, Vascular Sensitivity & MISTy ---
ws6 = wb.create_sheet("Table_S6_Spatial_MISTy")
ws6["A1"] = "Table S6. Dual-Center Visium Spatial Transcriptomics (11 Independent GBM Patients, 12 Signatures, Vascular Threshold Sensitivity, MISTy CV)"
ws6["A1"].font = TITLE_FONT
df_sp12 = pd.read_csv(os.path.join(AUD_DIR, "V12_Visium_12Sig_FDR.csv"))
df_sp11 = pd.read_csv(os.path.join(AUD_DIR, "Audit8_Spatial_11Patients_Unified_9g_MES1.csv"))
df_vs   = pd.read_csv(os.path.join(AUD_DIR, "Audit9_Vascular_Threshold_Sensitivity.csv"))
df_mi   = pd.read_csv(os.path.join(RES_DIR, "10_spatial_niche_misty", "MISTy_SpatialBlockCV_R2.csv"))
r = write_df_block(ws6, 3, "S6A. Patient-Level Multi-Signature Spatial Coupling with MES1 Across 11 Independent GBM Patients (Raw & Pan-Myeloid Adjusted, 12-Signature BH-FDR)", df_sp12)
r = write_df_block(ws6, r, "S6B. Individual Patient-Level Unified C1Q-Removed 9-Gene Spatial Coupling (Zurich n = 4 + BWH/MGH n = 7 = 11 Patients)", df_sp11)
r = write_df_block(ws6, r, "S6C. Vascular Landmark Distance Gradient Sensitivity Across Top 5%, 10%, 15%, and 20% Thresholds (11 Independent GBM Patients)", df_vs)
r = write_df_block(ws6, r, "S6D. MISTy 5-Fold Geographic Spatial-Block Cross-Validation R2 Across Intraview, Juxtaview, and Paraview", df_mi)
df_sg = pd.read_csv(os.path.join(AUD_DIR, "V12_ShiftedGrid_SignFlip_Summary.csv"))
r = write_df_block(ws6, r, "S6E. Shifted-Grid Split-Half Out-of-Spot Spatial Autocorrelation Control (48 Shifts) & Exact 2^11 Sign-Flip Test (n = 11 Patients)", df_sg)
df_imc = pd.read_csv(os.path.join(AUD_DIR, "V12_Karimi_IMC_Distance_Bins.csv"))
write_df_block(ws6, r, "S6F. Independent Karimi et al. (Nature 2023) IMC Single-Cell Spatial Proteomics Distance Gradients from CD31+ Endothelium (n = 106 GBM Patients, 616,561 Cells)", df_imc)
autofit_sheet(ws6, freeze_cell="A5")

# --- Table S7: GLASS Longitudinal ---
ws7 = wb.create_sheet("Table_S7_GLASS_Longitudinal")
ws7["A1"] = "Table S7. GLASS Longitudinal Paired Primary-to-Recurrent Co-Variation (n = 39 Pairs, 12 Signatures, 3-Covariate BH-FDR & Paired Bootstrap)"
ws7["A1"].font = TITLE_FONT
df_gl12 = pd.read_csv(os.path.join(AUD_DIR, "V12_GLASS_12Sig_FDR.csv"))
df_glb  = pd.read_csv(os.path.join(AUD_DIR, "V12_GLASS_Paired_Bootstrap_DeltaR.csv"))
r = write_df_block(ws7, 3, "S7A. GLASS Longitudinal Within-Patient Deltas Across All 12 Signatures (Raw, Delta-PanMye, and 3-Covariate Adjusted with 12-Signature BH-FDR)", df_gl12)
write_df_block(ws7, r, "S7B. Direct Patient-Level Paired Bootstrap Comparison of Longitudinal Delta r (2,000 Resamples, 3-Covariate Adjusted)", df_glb)
autofit_sheet(ws7, freeze_cell="A5")

# --- Table S8: HAVCR2 Origin, GSE121810 Anti-PD-1, & Survival Meta-Analysis ---
ws8 = wb.create_sheet("Table_S8_HAVCR2_PD1_Surv")
ws8["A1"] = "Table S8. Cell-Type-Specific HAVCR2 Origin (Raw UMI & log1p), GSE121810 Anti-PD-1 6-Endpoint BH-FDR, and 914-Patient Survival Meta-Analysis"
ws8["A1"].font = TITLE_FONT
df_umi = pd.read_csv(os.path.join(AUD_DIR, "V11_HAVCR2_RawUMI_Stratified.csv"))
df_log = pd.read_csv(os.path.join(AUD_DIR, "V10_HAVCR2_Lineage_Stratified.csv"))
df_pd1 = pd.read_csv(os.path.join(AUD_DIR, "V11_GSE121810_6Endpoints_BH_FDR.csv"))
df_arm = pd.read_csv(os.path.join(AUD_DIR, "Audit5b_GSE121810_Arm_EffectSize_95CI.csv"))
df_srv = pd.read_csv(os.path.join(RES_DIR, "12_hardening_validation", "Stratified_Cox_Meta_Analysis.csv"))
df_g74 = pd.read_csv(os.path.join(AUD_DIR, "V10_GSE4412_Exact74_Cox.csv"))
r = write_df_block(ws8, 3, "S8A. Stage-Stratified HAVCR2 Cellular Origin Using Summed Raw UMI Counts (122,591 Clean Single Cells)", df_umi)
r = write_df_block(ws8, r, "S8B. Stage-Stratified HAVCR2 Cellular Origin Using Summed log1p-Normalized Expression", df_log)
r = write_df_block(ws8, r, "S8C. GSE121810 Anti-PD-1 Cohort (n = 29): 6-Endpoint Partial Spearman Correlations (df = 25 & df = 24) with BH-FDR", df_pd1)
r = write_df_block(ws8, r, "S8D. GSE121810 Neoadjuvant (n = 14) vs. Adjuvant-Only (n = 15) Arm Comparison (Median Difference, Bootstrap 95% CI, Mann-Whitney P)", df_arm)
r = write_df_block(ws8, r, "S8E. Multi-Cohort Stratified Survival Meta-Analysis & Pure Grade IV GBM Pooled Inverse-Variance Effect", df_srv)
r = write_df_block(ws8, r, "S8F. Deduplicated Freije GSE4412 Primary-Patient Survival Validation (n = 74 Unique Patients, 48 Deaths via hc_74_samples)", df_g74)
df_ori = pd.read_csv(os.path.join(AUD_DIR, "Explore_Nguyen2026_C1QBhigh_OriginByStage.csv"))
df_pol = pd.read_csv(os.path.join(AUD_DIR, "Explore_Nguyen2026_PureGBM_Polarity_Survival.csv"))
r = write_df_block(ws8, r, "S8G. Multi-Origin Lineage Takeover of C1QB_high Myeloid Cells Across Normal, LGG, ndGBM, and rGBM (Adapted from Nguyen et al., 2026)", df_ori)
write_df_block(ws8, r, "S8H. Pure Grade IV GBM Survival Stratification Using Monocyte-Scavenger minus Core-Complement Polarity vs. Absolute C1QB+ TAM Score", df_pol)
autofit_sheet(ws8, freeze_cell="A5")

wb.save(OUT_XLSX)
print(f"SAVED PUBLICATION-READY SUPPLEMENTARY WORKBOOK: {OUT_XLSX} ({os.path.getsize(OUT_XLSX)/1024:.1f} KB)")
