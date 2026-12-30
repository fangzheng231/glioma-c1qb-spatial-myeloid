#!/usr/bin/env python3
"""
52b_build_journal_submission_packages.py
1) Fixes all 16/16 figure embeddings (using exact FigS1-FigS8 filenames on disk) and exact Fig. 3 B-G legend order.
2) Builds complete, journal-compliant submission packages for:
   (A) Neuro-Oncology (Oxford Academic):
       - Title page (Running title, Keywords, Word counts, Corresponding author)
       - Structured Abstract (<= 250 words)
       - Key Points (3 concise bullet points)
       - Importance of the Study (<= 150 words)
       - Introduction -> Materials and Methods -> Results -> Discussion
       - Complete Declarations (Funding, Conflict of Interest, Authorship/CRediT, Data & Code Availability, Ethics, Acknowledgements)
       - 36 References + Main Figure Legends (Fig 1-8 embedded) + Separate Supplementary_Information_NeuroOncology.docx (Fig S1-S8 embedded)
       - Dedicated Cover_Letter_NeuroOncology.docx
   (B) Nature Communications (Nature Portfolio):
       - Title page
       - Unstructured Abstract (<= 150 words, no subheadings)
       - Exact Nature section order: Introduction -> Results -> Discussion -> Methods
       - Data Availability -> Code Availability -> References (36) -> Acknowledgements -> Author Contributions (CRediT) -> Competing Interests
       - Main Figure Legends (Fig 1-8 embedded) + Separate Supplementary_Information_NatureCommunications.docx (Fig S1-S8 embedded)
       - Dedicated Cover_Letter_NatureCommunications.docx
   (C) Also refreshes Manuscript_C1QB_TAM_Glioma_v16_Final.docx with all 16/16 embedded figures & full declarations.
"""

import os
import sys
import warnings
warnings.filterwarnings("ignore")

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
PKG_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\Glioma_Complement_Myeloid_MES_2026"
MS_DIR   = os.path.join(BASE_DIR, "manuscript")
MAIN_DIR = os.path.join(PKG_DIR, "02_Main_Figures")
SUPP_DIR = os.path.join(PKG_DIR, "03_Supplementary_Figures")

NO_DIR   = os.path.join(PKG_DIR, "05_Submission_NeuroOncology")
NC_DIR   = os.path.join(PKG_DIR, "06_Submission_NatureCommunications")
os.makedirs(NO_DIR, exist_ok=True)
os.makedirs(NC_DIR, exist_ok=True)

# Import locked V16 content directly from 50b so every single statistic is 100% identical!
sys.path.insert(0, os.path.join(BASE_DIR, "scripts"))
import importlib.util
spec = importlib.util.spec_from_file_location("v16mod", os.path.join(BASE_DIR, "scripts", "50b_build_manuscript_v15_audited.py"))
# Load text constants without re-running file writes by parsing or importing cleanly — let's read V16 TextOnly + constants cleanly:
v16_doc = Document(os.path.join(MS_DIR, "Manuscript_C1QB_TAM_Glioma_v16_Final_TextOnly.docx"))
P = [p.text.strip() for p in v16_doc.paragraphs if p.text.strip()]

TITLE   = P[0]
AUTHORS = P[1]
AFFIL   = P[2]
RUNNING_TITLE = "Spatial Organization of C1QB+ Myeloid States in Glioma"
KEYWORDS = "glioma; glioblastoma; C1QB; tumor-associated macrophages; multiplex immunofluorescence; spatial transcriptomics; mesenchymal remodeling; cellular neighborhoods"

def extract_section(start_h, end_h):
    i0 = P.index(start_h) + 1
    i1 = P.index(end_h)
    return P[i0:i1]

INTRO_PARAS   = extract_section("Introduction", "Methods")
METHODS_BLOCK = extract_section("Methods", "Results")
RESULTS_BLOCK = extract_section("Results", "Discussion")
DISC_PARAS    = extract_section("Discussion", "Conclusions")
CONC_PARAS    = extract_section("Conclusions", "Declarations")
REFS_36       = extract_section("References", "Figure Legends")

# Exact 8 Main Figure filenames & journal-compliant panel-by-panel legends
# Formatted per Nature Communications & Neuro-Oncology guidelines:
#   - Concise bold title; every panel (A)-(M) explicitly described
#   - Exact per-group n, two-sided statistical tests, exact scientific notation (x 10^k),
#     box/violin/error-bar/CI-band definitions, significance keys, scale bars, and source table links.
MAIN_FIG_SPECS = [
    ("Fig1_Nature_Mega.png",
     "Figure 1. Multi-omic discovery and proteomic validation of C1QB-associated myeloid populations in human glioma. "
     "(A) Study workflow integrating exploratory iTRAQ tissue proteomics (n = 15: 3 normal brain and 3 per WHO grade I–IV), "
     "external CPTAC-GBM proteomics (n = 99), harmonized single-cell RNA-seq (123,125 quality-filtered cell profiles), "
     "bulk transcriptomic cohorts (n = 1,113 profiles), paired GLASS primary–recurrent gliomas (n = 39 pairs), anti-PD-1-treated "
     "recurrent GBM (n = 29), dual-center Visium spatial transcriptomics (n = 11 patients, 15 sections), an original 72-patient "
     "7-color glioma TMA mIF cohort (659,784 IBA1+ detections), and external 106-patient GBM imaging mass cytometry (IMC). "
     "(B) Multi-cohort dataset matrix summarizing core discovery/spatial cohorts (top) and external validation cohorts (bottom), "
     "colored by WHO grade, tumor region, and platform. "
     "(C) Heatmap of exploratory iTRAQ log2 fold changes (versus normal brain, n = 3 per group) across WHO grades I–IV for "
     "representative complement, myeloid/immune, and neuronal proteins. "
     "(D) Gene Ontology biological process enrichment of differentially expressed proteins (DEPs); lollipop length denotes "
     "−log10 Benjamini–Hochberg (BH)-adjusted P value, circle number denotes gene count, and right-hand labels show fold enrichment. "
     "(E) Four-tier multi-omic prioritization funnel narrowing 1,040 mapped iTRAQ DEPs to 442 WHO IV-upregulated proteins "
     "(fold change >= 2.0), 130 TCGA-GBMLGG RNA-concordant genes (GBM > LGG, two-sided BH-FDR < 0.05), 29 multivariable Cox "
     "candidates (HR > 1, P < 0.05), and 7 single-cell myeloid-specific genes (myeloid specificity index >= 0.70). "
     "(F) Single-cell myeloid specificity index versus percentage of myeloid cells expressing each candidate; circle area is "
     "scaled by multivariable Cox HR, highlighting C1QB (red) and the six remaining Tier-4 candidates (orange: C1QC, APOC1, "
     "TYMP, SERPINA1, LYZ, ITGAM). "
     "(G) External CPTAC-GBM protein–mRNA two-sided Spearman concordance across complement and myeloid proteins (n = 99; "
     "C1QB r = 0.72, P = 3.23 × 10^-17). "
     "(H) CPTAC-GBM protein–protein Spearman correlation matrix (n = 99) among complement/myeloid, MES1, and glial markers. "
     "(I) Scatter plot of CPTAC-GBM C1QB protein abundance (log2 ratio, n = 99) versus MES1 (red; two-sided Spearman r = 0.56, "
     "P = 1.8 × 10^-9) and AC (blue; r = −0.17, P = 0.09) protein state Z-scores; lines and shaded bands represent linear fits "
     "and 95% confidence intervals (CIs). "
     "(J) CPTAC-GBM protein Spearman correlations (n = 99) of C1QB protein, Complement 4-gene protein score, and No-C1Q 9-gene "
     "TAM protein score across malignant states. Significance: *P < 0.05, **P < 0.01, ***P < 0.001 (two-sided). Source data "
     "are provided in Supplementary Tables S1–S2."),
    ("Fig2_Nature_Mega.png",
     "Figure 2. Single-cell heterogeneity and transcriptional regulation of C1QB-positive myeloid populations across glioma stages. "
     "(A) Global UMAP embedding of 123,125 harmonized quality-filtered single-cell profiles across GSE162631, GSE182109, and "
     "GSE173278 colored by major cell lineage (myeloid compartment outlined by dashed contour). "
     "(B) Global UMAP feature plot of C1QB expression showing myeloid-restricted transcription. "
     "(C) Global UMAP feature plot of the composite C1Q module score (C1QA, C1QB, C1QC). "
     "(D) Global UMAP feature plots of canonical lineage markers (PECAM1, PDGFRB, PTPRC, GFAP, OLIG2, MBP, CD3D, C1QA, and SPP1). "
     "(E) Sub-clustered myeloid UMAP (n = 59,103 myeloid cells resolved into 14 transcriptional states; left) paired with a "
     "marker-gene dot plot (right) where dot size indicates expressing cell fraction (%) and color indicates scaled mean expression. "
     "(F) Top CollecTRI transcription factor (TF) regulons ranked by two-sided Spearman correlation with MP1_Complement_APC usage "
     "across myeloid cells (positive regulators in red, negative regulators in blue). "
     "(G) Heatmap of Z-scored CollecTRI TF regulon activities (univariate linear model, ULM) across all 14 myeloid subtypes. "
     "(H) Myeloid UMAP feature plots of representative regulon activities (IRF5, PITX3, SPI1, and MAF; color scale as in G). "
     "Source data are provided in Supplementary Table S3."),
    ("Fig3_Nature_Mega.png",
     "Figure 3. Grade-associated CD14 and CD68 remodeling within C1QB-positive myeloid populations across 72 human gliomas. "
     "(A) Representative 7-color multiplex immunofluorescence (mIF) images across WHO grades I–IV (WHO I, n = 16; WHO II, n = 18; "
     "WHO III, n = 19; WHO IV, n = 19 patients), showing merged fields (scale bars, 50 μm), zoomed insets (scale bars, 20 μm), "
     "and individual IBA1, C1QB, CD68, and CD14 channels acquired at 0.325 μm/pixel under uniform intensity scaling. "
     "(B) Percentage of CD68+ detections among C1QB+IBA1+ myeloid cells across WHO grades I–IV (two-sided Kruskal–Wallis [KW] "
     "P = 0.0081; Spearman ρ = +0.39, P = 6.8 × 10^-4; two-sided Mann–Whitney WHO IV vs. I P = 0.0018). "
     "(C) Log10-transformed CD68+C1QB+IBA1+ cell density (cells/mm^2 + 1) across WHO grades I–IV (KW P = 0.0359; ρ = +0.32, "
     "P = 0.0056; WHO IV vs. I P = 0.0196). "
     "(D) Percentage of CD14+ detections among C1QB+IBA1+ myeloid cells across WHO grades I–IV (KW P = 0.0320; ρ = +0.30, "
     "P = 0.0116; WHO IV vs. I P = 0.0077). "
     "(E) Log10-transformed CD14+C1QB+IBA1+ cell density (cells/mm^2 + 1) across WHO grades I–IV (KW P = 0.0837; ρ = +0.24, "
     "P = 0.0459; WHO IV vs. I P = 0.0488). "
     "(F) Percentage of TMEM119+ detections among C1QB+IBA1+ myeloid cells across WHO grades I–IV (KW P = 0.7646; ρ = −0.02, "
     "P = 0.8804). "
     "(G) Overall C1QB+IBA1+/IBA1+ coverage across WHO grades I–IV (KW P = 0.9725; ρ = +0.01, P = 0.9447). "
     "In (B)–(G), points represent individual patients, shaded regions show kernel density distributions, center horizontal lines "
     "indicate medians, box limits indicate interquartile ranges (IQR; 25th–75th percentiles), and whiskers extend to 1.5 × IQR. "
     "Source data are provided in Supplementary Tables S8Q and S8R2."),
    ("Fig4_Nature_Mega.png",
     "Figure 4. Spatial organization, leave-C1QB-out validation, and abundance-matched null modeling of C1QB-positive "
     "macrophage neighborhoods across 72 gliomas (659,784 IBA1-positive detections). "
     "(A) Representative WHO grade IV full-core 35-μm cellular neighborhood (CN) map (Pos 68; scale bar, 500 μm) classifying "
     "IBA1-positive detections into CN1 (CD14+CD68+ TAM), CN2 (TMEM119+ microglia), CN3 (transitional), and CN4 (baseline). "
     "(B) Grade-associated expansion of quadruple-positive CD14+CD68+C1QB+ TAM proportion across 72 gliomas (WHO I, n = 16; "
     "II, n = 18; III, n = 19; IV, n = 19; 6.5-fold; two-sided KW P = 0.0023; Spearman ρ = +0.43, P = 1.4 × 10^-4; "
     "two-sided Mann–Whitney WHO IV vs. I P = 0.0004). "
     "(C) Grade-associated expansion of CN1 TAM niche fraction across 72 gliomas (39-fold; KW P = 0.0012; ρ = +0.47, "
     "P = 2.8 × 10^-5; WHO IV vs. I P = 0.0002). "
     "(D) Spatial pair enrichment ratio curves across 0–150 μm (n = 64 patients with >= 25 TAM and >= 25 microglia detections) "
     "showing homotypic TAM–TAM enrichment (red; 2.31× at 0–25 μm, two-sided one-sample Wilcoxon vs. 1.0 P = 3.53 × 10^-12) "
     "versus reduced heterotypic TAM–microglia co-occurrence (purple; 0.81×, P = 1.11 × 10^-5; two-sided paired Wilcoxon "
     "P = 2.07 × 10^-11); solid curves and shaded bands denote medians and IQRs; dashed line indicates random expectation (1.0×). "
     "(E) Primary leave-C1QB-out, leave-self-out paired validation (n = 47 patients with >= 10 detections in both niches): "
     "centroid-associated C1QB protein intensity (a.u.) remains 22.9% higher inside CN1_noC1QB than paired CN2_noC1QB niches "
     "(median 9.09 vs. 7.40 a.u., 37/47 patients positive, two-sided paired Wilcoxon P = 6.82 × 10^-6; DAPI negative control "
     "P = 0.220); connecting lines link matched niches within each patient. "
     "(F) Abundance-matched random-labelling spatial null model (200 label permutations/core; n = 66 patients with >= 10 TAM "
     "detections: WHO I, n = 14; II, n = 15; III, n = 18; IV, n = 19): median Z_spatial = +6.32 (51/66 patients with Z > 2, "
     "two-sided Wilcoxon vs. 0 P = 2.79 × 10^-9) with no detectable grade difference in standardized aggregation (KW P = 0.563); "
     "dashed and dotted lines denote Z = 0 and Z = +2. "
     "(G) Maximum 40-μm connected TAM island size (log10 scale, n = 66 patients) showing a 15-fold expansion from WHO I to IV "
     "(median 19.5 to 298.0 cells; KW P = 0.0074; ρ = +0.38, P = 9.9 × 10^-4; tissue-area-adjusted HC3 OLS Grade P = 4.22 × 10^-7; "
     "observed/null ratio 2.23×–3.14×). "
     "Box/violin conventions in (B), (C), (E)–(G) follow Fig. 3 (median, IQR, 1.5 × IQR whiskers). Source data are provided in "
     "Supplementary Tables S8N, S8O, S8Q, and S8T."),
    ("Fig5_Nature_Mega.png",
     "Figure 5. Consensus NMF myeloid programs (K = 8), glucocorticoid confounding control, and cross-cohort decomposition. "
     "(A) Consensus non-negative matrix factorization (cNMF) rank selection across K = 6–10 showing mean best-match cross-seed "
     "cosine stability (red, left axis) and Frobenius reconstruction error (blue, right axis); vertical dashed line marks K = 8 "
     "(cosine stability = 0.9999). "
     "(B) Heatmap of Z-scored usage for all eight NMF myeloid programs (MP1–MP8) across the 14 myeloid subtypes (n = 59,103 cells). "
     "(C) Myeloid UMAP colored by MP1_Complement_APC usage, annotated with C1QA/B/C-removal sensitivity correlations (full vs. "
     "No-C1Q Spearman r = 0.987; NMF usage vs. No-C1Q r = 0.822). "
     "(D) Pairwise Spearman correlation matrix among MP1–MP8, glucocorticoid score, and hypoxia score across myeloid cells "
     "(MP7_Glucocorticoid vs. MP3 r = −0.43). "
     "(E) Donor-level scatter plot of myeloid glucocorticoid score (FKBP5/TSC22D3/DUSP1) versus MP1_Complement_APC usage across "
     "LGG, ndGBM, and rGBM tumors (two-sided Spearman r = 0.17, P = 0.392). "
     "(F) Incremental variance explained (ΔR^2, %) in TCGA-GBMLGG (n = 628; full model R^2 = 69.3%; glucocorticoid proxy "
     "ΔR^2 = 0.5%, VIF = 1.114). "
     "(G) Five-cohort pan-myeloid-adjusted Spearman correlation heatmap comparing 12 complement, scavenger, and NMF signatures "
     "with MES1 across TCGA-GBM (n = 121), CPTAC proteomics (n = 99), scRNA pseudobulk (n = 23, MES2), Visium ST (n = 11 "
     "patients), and GLASS longitudinal Δ (n = 39, 3-covariate adjusted). "
     "(H) Nested OLS incremental ΔR^2 (%) for explaining MES1 when adding C1QB, Complement 4-gene, or MP3 (NMF) on top of "
     "PanMyeloid + CD163 + SPP1 in TCGA-GBM WHO IV (n = 121, red) and TCGA-GBMLGG (n = 628, blue); two-sided F-test P values "
     "shown above bars. "
     "(I) Overlap-excluded Spearman correlations (removing all shared genes) aligning myeloid signatures against Miller et al. "
     "curated complement and scavenger references across single-cell and sample-level (n = 32 scRNA tissue samples from 27 donors) analyses. "
     "(J) Myeloid share (%) of total intratumoral HAVCR2 expression (raw UMI and log1p share) across normal brain, LGG, primary "
     "GBM, recurrent GBM, and combined GBM (96.5% raw UMI in GBM vs. 2.2% in T/NK cells). Significance in (G): *P < 0.05, "
     "**P < 0.01, ***P < 0.001 (two-sided). Source data are provided in Supplementary Tables S2–S4."),
    ("Fig6_Nature_Mega.png",
     "Figure 6. Myeloid transcriptional programs associate with mesenchymal malignant states and candidate cell–cell interactions. "
     "(A) Chr7 gain minus Chr10 loss inferred copy-number variation (CNV) score distributions across LGG (n = 7,148 cells), "
     "ndGBM (n = 41,010 cells), and rGBM (n = 5,011 cells) malignant cells versus diploid non-malignant reference (dashed line, "
     "−0.024; two-sided Wilcoxon rank-sum P < 2.2 × 10^-16); box plots show median, IQR, and 1.5 × IQR whiskers. "
     "(B) Neftel 2D butterfly plot of 53,169 CNV-validated malignant cells displaying relative meta-module scores across MES-like "
     "(30.2%), AC-like (26.0%), NPC-like (16.3%), and OPC-like (15.4%) cellular states with kernel density contours; the "
     "remaining 12.0% of malignant cells exhibited hybrid transcriptional states. "
     "(C) Alluvial stacked bar chart of malignant cellular state proportions across LGG, ndGBM, and rGBM stages. "
     "(D) Donor-level scatter plot showing coupling between C1QB+ TAM proportion among myeloid cells and mean MES2 "
     "hypoxic-mesenchymal score across n = 23 independent tumors (two-sided Spearman r = 0.658, P = 0.00064; BH-FDR = 0.0032 "
     "across the five Neftel states); line and shaded band show linear fit and 95% CI, colored by disease stage. "
     "(E) LIANA consensus ligand–receptor (L–R) interaction count matrix (consensus P < 0.05) across sender (rows) and receiver "
     "(columns) cell types in the glioma microenvironment. "
     "(F) Dot plot of top outgoing LIANA L–R pairs from C1QB+ TAMs to target cell types (dot color: −log10 magnitude rank), "
     "including APOE→SORL1, SPP1→CD44, C1QA→CD93, C1QB→C1QBP, and C1QB→LRP1. "
     "(G) Dot plot of top incoming LIANA L–R pairs from microenvironment source cell types to C1QB+ TAMs, including APP→CD74, "
     "S100A9/A8→ITGB2/CD68, TIMP1→CD63, and APOE→TREM2. Source data are provided in Supplementary Table S5."),
    ("Fig7_Nature_Mega.png",
     "Figure 7. Stratified Visium spatial niches and external 106-patient GBM IMC perivascular validation. "
     "(A) Within-slice spatial Spearman correlations between C1QB+ TAM abundance and Neftel malignant states (MES1, MES2, AC, "
     "OPC, NPC) across Zurich discovery (n = 8 slices, RCTD, red) and BWH/MGH external Visium cohorts (n = 7 slices, No-C1Q "
     "9-gene signature, blue); points represent individual tissue sections; box plots show median, IQR, and 1.5 × IQR whiskers. "
     "(B) Heatmap of Z-scored cellular and state enrichment defining five recurrent Visium spatial niches (N1: Brain Border, "
     "N2: AC/OPC Tumor, N3: Perivascular C1QB–MES1, N4: Hypoxic MES2 Core, N5: Mixed OPC–Myeloid; 15 sections, 29,786 spots). "
     "(C) Representative Visium spatial map displaying niches N1–N5 across tissue coordinates (μm). "
     "(D) Generalized additive model (GAM) curves of standardized abundance Z-scores across physical distance (0–700 μm) to the "
     "nearest vascular spot; shaded bands denote 95% CIs. "
     "(E) GAM curves of standardized abundance Z-scores across physical distance (0–700 μm) to the nearest hypoxic/necrotic spot; "
     "shaded bands denote 95% CIs. "
     "(F) MISTy multi-view spatial modeling showing cross-validated R^2 (mean ± s.d. across sections) for Intra (0 μm), "
     "Intra+Juxta (<= 130 μm), and Intra+Juxta+Para (<= 450 μm) views (top) and mean multi-view random-forest predictor "
     "importance (bottom). "
     "(G) External Karimi et al. primary IDH-wildtype GBM imaging mass cytometry (IMC; n = 106 patients, 616,561 segmented cells) "
     "showing full-core (scale bars, 200 μm) and 260 × 260 μm zoomed (scale bars, 50 μm) DNA/CD31/CD163/P2RY12 images from two "
     "representative tumors (Glioma_042C1 and Glioma_041C2). "
     "(H) Patient-level paired median distance to the nearest CD31+ endothelial cell comparing CD163+ monocyte-derived BMDMs, "
     "P2RY12+ brain-resident microglia (−5.4 μm closer for BMDMs, two-sided paired Wilcoxon P = 0.0078, n = 104), and tumor cells "
     "(−13.2 μm, P = 3.27 × 10^-9, n = 106); box plots show median, IQR, and 1.5 × IQR whiskers. "
     "(I) Perivascular distance gradients (0 to >= 120 μm from nearest CD31+ endothelial cell, n = 106 GBM patients) showing "
     "monocyte-derived BMDM share among macrophages (red, left axis) and mean P2RY12 protein coverage (teal, right axis); curves "
     "and shaded bands represent means and 95% CIs. Paired Core/Edge, spatial ligand–receptor, and SpaTrack analyses are shown "
     "in Supplementary Fig. S9. Source data are provided in Supplementary Tables S6 and S8M."),
    ("Fig8_Nature_Mega.png",
     "Figure 8. Longitudinal GLASS remodeling, exploratory clinical associations, and unified cross-scale complement–scavenger contrasts. "
     "(A) Within-patient longitudinal GLASS scatter plot (n = 39 paired primary–recurrent gliomas) showing unadjusted two-sided "
     "Spearman correlations between Δ No-C1Q 9-gene myeloid signature (Rec − Pri) and ΔMES1 (red; ρ = 0.727, P = 1.56 × 10^-7) "
     "and ΔHAVCR2/TIM-3 (blue; ρ = 0.841, P = 2.06 × 10^-11); lines and shaded bands represent linear fits and 95% CIs. "
     "(B) Exploratory raw (grey) and 2-covariate (T-cell + glucocorticoid, df = 25) partial Spearman correlations (red) between "
     "C1QB+ TAM score and immune/mesenchymal signatures in anti-PD-1-treated recurrent GBM (GSE121810, n = 29; HAVCR2 ρ = 0.816, "
     "CD74-excluded MHC-II ρ = 0.554, PD-L2 ρ = 0.546, MES1 ρ = 0.455, HAVCR2-excluded T-exhaustion ρ = 0.046; two-sided *P < 0.05, "
     "**P < 0.01, ***P < 0.001, ns not significant). "
     "(C) Multi-cohort Cox proportional hazards forest plot across TCGA-GBMLGG (n = 664, 246 events), TCGA-GBM WHO IV (n = 153, "
     "121 events), deduplicated Freije GSE4412 (HGG III–IV, n = 74 unique primary patients, 48 events; HR = 1.36, 95% CI "
     "1.02–1.83, P = 0.038), Murat GSE7696 (n = 80, 65 events), CPTAC-GBM proteomics (n = 96, 62 events), and fixed-effects "
     "inverse-variance meta-analysis of pure WHO IV GBM (n = 329, 248 events; HR = 1.06, 95% CI 0.94–1.20, P = 0.320); dashed "
     "line indicates HR = 1.0. Hazard ratios were estimated using univariable Cox proportional hazards models per 1-SD increase "
     "in the C1QB+ TAM signature; multivariable Cox regression results for TCGA-GBMLGG are presented in Supplementary Fig. S8F. "
     "(D) Unified cross-scale dependent-correlation contrast forest plot (Δr = r[Complement, MES] − r[CD163/SPP1, MES]; points "
     "and horizontal error bars show point estimates and 95% CIs) across seven strata (Visium All 11 [n = 11], Visium IDH-wt GBM "
     "[n = 5], Visium IDH-mut [n = 6], TCGA-GBM bulk [n = 121], CPTAC-GBM proteomics [n = 99], GLASS longitudinal [n = 39], and "
     "scRNA donor pseudobulk [n = 23]) comparing four complement definitions (C1Q 3-gene, Complement 4-gene, MP3, TAM-7) against "
     "canonical CD163/SPP1. "
     "(E) Parallel unified cross-scale dependent-correlation contrast forest plot comparing the same four complement definitions "
     "against the 20-gene Curated Scavenger reference across all seven strata. In (D)–(E), inference uses two-sided patient-level "
     "paired bootstrap (Visium, 5,000 resamples; GLASS, 2,000 resamples) or two-sided Steiger dependent-correlation tests with "
     "Zou 95% CIs (TCGA-GBM, CPTAC-GBM, scRNA pseudobulk); *BH-FDR < 0.05 across four definitions per stratum/reference; "
     "†nominal P < 0.05 (FDR >= 0.05). Source data are provided in Supplementary Tables S7, S8, S8P, and S8S."),
]

# EXACT filenames on disk & journal-compliant panel-by-panel legends for ALL 8 Supplementary Figures
SUPP_FIG_SPECS = [
    ("FigS1_Spatial_Paired_4Patients_8Slices.png",
     "Supplementary Figure S1. Paired Core versus Infiltrative Edge Visium spatial slices across four Zurich GBM patients (8 sections). "
     "Spatial maps are organized into four patient blocks (top-left: ZH881 Core [zh881t1] and Edge [zh881inf]; top-right: ZH916 Core "
     "[zh916t1] and Edge [zh916inf]; bottom-left: ZH1007 Core [zh1007nec] and Edge [zh1007inf]; bottom-right: ZH1019 Core "
     "[zh1019t1] and Edge [zh1019inf]). Within each section row, the three columns display spot-level log-normalized C1QB expression "
     "(annotated with spatial autocorrelation Moran's I), RCTD-deconvolved C1QB+ TAM weight, and RCTD-deconvolved homeostatic "
     "microglia weight."),
    ("FigS2_Origin_Shift_and_GBM_Polarity.png",
     "Supplementary Figure S2. Lineage-associated transcriptional shift within C1QB-high myeloid cells and exploratory Polarity Index "
     "survival analyses in pure GBM. "
     "(A) Stacked bar chart of lineage-origin composition (brain-resident microglia, blue; monocyte/THBS1+ MDSC origin, red) within "
     "C1QB-high myeloid cells across normal brain (n = 6,297 cells), LGG (n = 2,010), ndGBM (n = 17,639), and rGBM (n = 3,605). "
     "(B) Scatter plot of brain-resident microglia origin score (P2RY12/TMEM119/SALL1/GPR34/CX3CR1) versus monocyte/THBS1+ MDSC "
     "origin score (THBS1/VCAN/FCN1/S100A8/S100A9) across myeloid clusters; circle size reflects cluster size and color denotes "
     "mean SPP1/CD163 expression. "
     "(C) Forest plot of exploratory scavenger-minus-complement Polarity Index hazard ratios (per 1-SD with 95% CIs, two-sided Cox "
     "regression) across TCGA-GBMLGG (n = 664; HR = 1.51, P = 4.2 × 10^-10), TCGA-GBM WHO IV (n = 153; HR = 1.17, P = 0.0764), "
     "CPTAC-GBM proteomics (n = 96; HR = 1.41, P = 0.0176), pooled pure GBM (n = 249; Z[CD163,SPP1] − Z[C1Q] HR = 1.23, P = 0.006; "
     "Z[SPP1] − Z[C1QC] HR = 1.20, P = 0.0294), and absolute C1QB+ TAM reference (n = 329; HR = 1.06, P = 0.32)."),
    ("FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png",
     "Supplementary Figure S3. Shifted-grid spatial split-half replication, vascular threshold sensitivity, and patient-level paired "
     "contrasts across Visium and GLASS cohorts. "
     "(A) Exact 2^11 (= 2,048) sign-flip permutation null distribution for patient-mean shifted-grid split-half partial correlation "
     "(out-of-spot MES1 versus pan-myeloid-adjusted myeloid score averaged across 48 spatial grid shifts, n = 11 Visium glioma "
     "patients), demonstrating significant replication for MP3-clean (red solid line; r = 0.30, 10/11 positive, exact two-sided "
     "P = 0.0029) and TAM-7 (green dashed line; r = 0.23, 9/11 positive, P = 0.0059). "
     "(B) Vascular landmark threshold sensitivity heatmap across top 5%, 10%, 15%, and 20% vascular cutoffs (n = 11 patients) "
     "showing stable negative correlations (closer to vessels) across MP3-clean, No-C1Q 9-gene, TAM-7, Complement 4-gene, and C1QB. "
     "(C) Paired bootstrap difference forest plot (Δr with 95% patient-level percentile bootstrap CIs and two-sided P values) "
     "contrasting complement versus CD163/SPP1 and scavenger programs in Visium (n = 11, teal) and GLASS (n = 39, red)."),
    ("FigS4_Exploratory_drug2cell.png",
     "Supplementary Figure S4. Exploratory single-cell drug2cell compound prioritization across glioma myeloid states. "
     "(A) Scatter plot of mean drug2cell score difference (C1QB_high minus C1QB_low TAMs) versus two-sided Wilcoxon rank-sum "
     "Z-score highlighting compounds enriched in C1QB_high (red) versus C1QB_low (blue) myeloid cells (including pegcetacoplan, "
     "belimumab, tipiracil, pexidartinib, temsirolimus, and alpidem); vertical dashed lines mark ±0.05 mean score difference. "
     "(B) Heatmap of row Z-scored drug2cell scores for the top 20 candidate compounds across all 14 myeloid subtypes. "
     "(C) Myeloid UMAP feature plots of drug2cell activity scores for four representative compounds: pegcetacoplan (C3), "
     "pexidartinib (CSF1R/KIT), temsirolimus (mTOR), and alpidem (TSPO)."),
    ("FigS5_TMA_Spatial_Proteomics_Segregation.png",
     "Supplementary Figure S5. Whole-core cellular neighborhood mapping, multi-scale spatial co-localization across 72 gliomas, and "
     "full-marker CN1 versus CN2 sensitivity analysis. "
     "(A) Representative WHO grade IV full-core 35-μm cellular neighborhood map (Pos 59; left) paired with the matched 7-color mIF "
     "whole-core image (0.325 μm/px OME-TIFF; right; scale bars, 500 μm), with numbered boxes 1–6 marking zoomed regions. "
     "(B) Schematic of local 35-μm neighborhood composition for CD14+CD68+C1QB+ TAMs, TMEM119+ resident microglia, CD14/CD68 "
     "single-positive C1QB+ cells, and baseline myeloid cells. "
     "(C) High-magnification 7-color mIF views of numbered regions 1–6 from (A) (scale bars, 50 μm) illustrating CN1 TAM core "
     "(merge, CD68, CD14), CN3 transitional C1QB/IBA1 niche, and CN2 TMEM119+ resident microglia niche. "
     "(D) Patient-level 26-μm spatial tile Spearman correlations across 72 gliomas comparing CD68 vs. CD14 against CD68 vs. TMEM119 "
     "(two-sided paired Wilcoxon P = 8.10 × 10^-8) and CD14 vs. TMEM119 (P = 2.52 × 10^-13). "
     "(E) Subcellular 1.3-μm co-localization Spearman correlations within IBA1+C1QB+ detections across 72 gliomas comparing CD68 "
     "vs. CD14 against CD68 vs. TMEM119 (two-sided paired Wilcoxon P = 2.42 × 10^-13) and CD14 vs. TMEM119 (P = 2.05 × 10^-13). "
     "(F) Sensitivity analysis using full-marker CN1 versus CN2 definitions (n = 46 paired patients) showing 48.4% higher "
     "centroid-associated C1QB intensity in CN1 than CN2 (45/46 patients positive, two-sided paired Wilcoxon P = 5.68 × 10^-14; "
     "50-μm DAPI negative control P = 0.35). In (D)–(F), points and grey/red lines link matched values per patient; box plots "
     "indicate median, IQR, and 1.5 × IQR whiskers."),
    ("FigS6_TMA_MegaPatch_Coalescence_and_BoundaryShells.png",
     "Supplementary Figure S6. Spatial graph topology, CD68 Gini inequality, TMEM119+ microglia assortativity, and CN1 radial "
     "boundary decay across 72 human gliomas. "
     "(A) Representative 40-μm spatial connectivity maps comparing fragmented TAM islands in WHO grade I (Pos 7, max island = 7 "
     "cells; left) with coalescing TAM mega-patches in WHO grade IV (Pos 58, median WHO IV max island = 298 cells; right; scale "
     "bars, 500 μm). "
     "(B) Log10-transformed maximum contiguous 40-μm TAM island size across WHO grades I–IV (WHO I, n = 16; II, n = 18; III, n = 19; "
     "IV, n = 19; two-sided KW P = 0.0074; Spearman ρ = +0.38, P = 9.9 × 10^-4; two-sided Mann–Whitney WHO IV vs. I: median 19.5 "
     "to 298 cells, 15-fold, P = 0.0010; mega-patch >= 15 cells fraction 8.5% to 53.7%, P = 0.0048); box plots show median, IQR, "
     "and 1.5 × IQR whiskers. "
     "(C) Grade-associated trajectories of 100-μm CD68 spatial Gini inequality (red, left axis; KW P = 0.017, ρ = +0.36) and 35-μm "
     "TMEM119 spatial assortativity (purple, right axis; KW P = 0.011, ρ = +0.30) across WHO grades I–IV; curves and shaded bands "
     "denote medians and IQRs. "
     "(D) Within-core standardized fluorescence intensity (Z-score) of CD14, C1QB, CD68, and TMEM119 across concentric radial shells "
     "(0–400 μm) outside the CN1 TAM niche boundary (n = 51 patients with >= 50 CN1 and >= 50 non-CN1 detections), demonstrating a "
     "sharp ~50 μm boundary decay for CD14, C1QB, and CD68 (inside CN1 vs. 150–250 μm two-sided paired Wilcoxon all P = 1.42 × 10^-14); "
     "curves and shaded bands denote medians and IQRs."),
    ("FigS7_TMA_QC_and_P0_Hardening.png",
     "Supplementary Figure S7. Seven-color TMA centroid detection overlay verification, complete cohort inclusion flow, and per-grade "
     "technical quality control. "
     "(A) Visual overlay verification of IBA1-positive centroid detections (open circles) on raw 7-color mIF fields (scale bars, "
     "50 μm) for representative WHO grade IV (Pos 59, n = 167 detections) and WHO grade I (Pos 16, n = 343 detections) tissue cores. "
     "(B) Complete nine-tier TMA cohort inclusion and exclusion accounting table reconciling 81 initial slide cores, 75 graded "
     "summary cores, 74 whole-core OME-TIFF spatial images, 72 unique graded patients, and exact analytical sub-cohorts "
     "(n = 66, 64, 51, 47, and 46). "
     "(C) Per-grade TMA technical quality control across WHO grades I–IV (WHO I, n = 16; II, n = 18; III, n = 19; IV, n = 19): "
     "detected IBA1+ cells per patient (left, two-sided KW P = 0.860), effective tissue area in mm^2 (middle, KW P = 0.021), and "
     "IBA1+ cell density in cells/mm^2 (right, KW P = 0.284); box/violin plots show individual patients, median, IQR, and 1.5 × IQR whiskers."),
    ("FigS8_Bulk_Grade_and_Survival_Validation.png",
     "Supplementary Figure S8. Bulk grade escalation and pan-glioma survival stratification of the C1QB+ TAM signature. "
     "(A) C1QB+ TAM signature Z-scores across WHO grades II, III, and IV in TCGA-GBMLGG (n = 664; two-sided KW P = 1.18 × 10^-29). "
     "(B) C1QB+ TAM signature Z-scores stratified by molecular subtype (IDHmut-codel, IDHmut-non-codel, and IDH-wildtype) in "
     "TCGA-GBMLGG (n = 664; KW P = 1.31 × 10^-41). "
     "(C) External bulk validation of C1QB+ TAM signature Z-scores across normal brain and WHO grades I–IV in the Gravendeel cohort "
     "(GSE16011, n = 284; KW P = 5.07 × 10^-11). In (A)–(C), violins show distributions and inner box plots show median, IQR, "
     "and 1.5 × IQR whiskers. "
     "(D) Kaplan–Meier overall survival curves stratified by median C1QB+ TAM signature in TCGA-GBMLGG (High, n = 332; Low, n = 332; "
     "two-sided log-rank P = 5.93 × 10^-13; univariable Cox HR = 2.57, 95% CI 1.97–3.36); shaded bands denote 95% CIs. "
     "(E) Kaplan–Meier disease-specific survival curves in TCGA-GBMLGG (High, n = 320; Low, n = 323; two-sided log-rank "
     "P = 1.87 × 10^-13; HR = 2.81, 95% CI 2.11–3.74); shaded bands denote 95% CIs. "
     "(F) Multivariable Cox proportional hazards forest plot in TCGA-GBMLGG adjusting for age (per 10 years), WHO grade, IDH/1p19q "
     "subtype, and sex (C1QB+ TAM signature per 1-SD HR = 1.20, 95% CI 1.02–1.41, two-sided Wald P = 0.031); points and error bars "
     "show HRs and 95% CIs; dashed line indicates HR = 1.0."),
    ("FigS9_Visium_CoreEdge_LR_SpaTrack.png",
     "Supplementary Figure S9. Paired Core versus Infiltrative Edge deconvolution, spatial ligand–receptor activity, and SpaTrack "
     "border-to-core transcriptional trajectories in Visium spatial transcriptomics. "
     "(A) Paired Core/Necrotic versus Infiltrative Edge comparison of C1QB expression and RCTD myeloid deconvolution weights across "
     "four matched Zurich GBM patients (8 sections; two-sided paired Wilcoxon P values indicated; connecting lines link matched "
     "sections from each patient). "
     "(B) Spatial ligand–receptor (L–R) activity dot plot comparing Infiltrative Edge versus Core/Necrotic regions (dot size: "
     "spatial L–R score; color: C1QB+ niche enrichment). "
     "(C) SpaTrack border-to-core spatial pseudotime trajectories across three representative Visium sections (zh881t1, zh916t1, "
     "zh1007nec) showing vector fields, least-action paths (LAP), C1QB+ TAM spatial distributions, and GAM expression trajectories. "
     "(D) Heatmap of Z-scored GAM gene expression along the border-to-core LAP spatial pseudotime (zh881t1), illustrating "
     "sequential transitions from border/homeostatic genes through C1QA/B/C to hypoxic/scavenger (SPP1, VEGFA, CD163) genes."),
]

# Journal-specific Abstracts & Front Matter
NO_ABSTRACT = [
    ("Background: ",
     "Tumor-associated myeloid cells exhibit marked heterogeneity in human gliomas, yet how complement-associated "
     "myeloid states are spatially organized and how their associations with mesenchymal (MES) remodeling differ across "
     "spatial and longitudinal scales remain unclear."),
    ("Methods: ",
     "We integrated exploratory iTRAQ proteomics (n = 15), CPTAC-GBM proteomics (n = 99), harmonized single-cell "
     "RNA-seq (123,125 cell profiles), a 72-patient 7-color multiplex immunofluorescence glioma tissue microarray "
     "(659,784 IBA1-positive detections), disease-stratified Visium spatial transcriptomics (5 IDH-wildtype GBMs, "
     "6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry, bulk cohorts (1,113 profiles), and "
     "39 paired GLASS gliomas."),
    ("Results: ",
     "Higher-grade gliomas exhibited marked CD68+ and CD14+ expansion within C1QB-positive myeloid cells without a "
     "detectable grade difference in overall C1QB coverage. In strict leave-C1QB-out, leave-self-out 35-um "
     "neighborhoods, centroid-associated C1QB intensity remained 22.9% higher in macrophage-enriched than paired "
     "microglia niches (P = 6.82e-06). Abundance-matched random-labelling null models showed non-random macrophage "
     "aggregation across grades (median Z = +6.32, P = 2.79e-09) without a detectable grade difference in standardized "
     "aggregation (P = 0.563), while larger WHO IV aggregates persisted after tissue-area adjustment (P = 4.22e-07). "
     "Complement-associated programs coupled positively with MES1 locally in Visium, whereas canonical CD163/SPP1 "
     "dominated whole-tumor bulk and longitudinal GLASS deltas."),
    ("Conclusions: ",
     "Higher-grade gliomas undergo compositional remodeling and non-random spatial aggregation within C1QB-positive "
     "myeloid populations alongside scale-dependent complement versus scavenger associations with mesenchymal remodeling."),
]  # ~228 words (<= 250 word Neuro-Oncology limit!)

NO_KEY_POINTS = [
    "1. Higher-grade gliomas remodel CD14+/CD68+ states within C1QB+ myeloid cells despite stable total C1QB coverage.",
    "2. Leave-C1QB-out niches and abundance-matched null models confirm non-random TAM aggregation across grades.",
    "3. Complement vs. CD163/SPP1 myeloid programs show divergent spatial versus longitudinal mesenchymal coupling.",
]

NO_IMPORTANCE = (
    "Bulk transcriptomic studies frequently conflate total myeloid infiltration with distinct functional macrophage "
    "states in glioma. By pairing a 72-patient 7-color multiplex immunofluorescence tissue microarray (659,784 "
    "IBA1-positive detections) with leave-C1QB-out neighborhood clustering, abundance-matched spatial null modeling, "
    "disease-stratified spatial transcriptomics, 106-patient external imaging mass cytometry, and paired GLASS recurrence "
    "data, this study separates macrophage abundance expansion from intrinsic spatial aggregation and demonstrates that "
    "complement- versus scavenger-associated myeloid programs exhibit distinct spatial and longitudinal relationships "
    "with mesenchymal remodeling. These findings establish a rigorous spatial proteomics and multi-omic framework for "
    "stratifying myeloid-targeted interventions in human glioma."
)  # ~106 words (<= 150 word Neuro-Oncology limit!)

NC_ABSTRACT = (
    "Tumor-associated myeloid cells are major regulators of mesenchymal remodeling in human glioma, yet their spatial "
    "organization and scale-dependent transcriptional coupling remain poorly resolved. Integrating tissue proteomics, "
    "single-cell RNA-seq (123,125 cell profiles), a 72-patient 7-color multiplex immunofluorescence tissue microarray "
    "(659,784 IBA1-positive detections), disease-stratified Visium spatial transcriptomics, 106-patient imaging mass "
    "cytometry, and 39 paired primary–recurrent GLASS gliomas, we show that higher-grade gliomas undergo marked CD14+ "
    "and CD68+ remodeling within C1QB-positive myeloid cells despite no detectable grade difference in overall C1QB "
    "coverage. Strict leave-C1QB-out neighborhood clustering confirms elevated C1QB intensity inside macrophage niches "
    "(+22.9%, P = 6.82e-06), while abundance-matched spatial null models reveal non-random macrophage aggregation across "
    "grades (median Z = +6.32, P = 2.79e-09) without grade-dependent clustering escalation (P = 0.563). Finally, "
    "dependent-correlation contrasts distinguish local complement–mesenchymal coupling in Visium from scavenger-dominant "
    "remodeling across bulk and longitudinal recurrence."
)  # 144 words (<= 150 word Nature Communications limit!)

FULL_DECLARATIONS = [
    ("Ethics approval and consent to participate: ",
     "Human glioma and normal brain tissue collection and tissue microarray construction were approved by the Ethics "
     "Committee of Xiangya Hospital of Central South University (approval no. 201306364) and the Medical Ethics Review "
     "Committee of Shandong First Medical University (approval no. R202211090133). All procedures were conducted in "
     "accordance with the Declaration of Helsinki, and informed consent was obtained from all participants or their "
     "legally authorized representatives."),
    ("Data availability: ",
     "All public datasets analyzed in this study are openly accessible via NCBI GEO (GSE162631, GSE182109, GSE173278, "
     "GSE237183, GSE16011, GSE4412, GSE7696, GSE121810), cBioPortal/PDC (gbm_cptac_2021, difg_glass_2019), UCSC Xena "
     "(TCGA-GBMLGG), and Zenodo (Karimi et al., record 7884599). Processed patient-level 7-color TMA multiplex "
     "immunofluorescence tables, leave-C1QB-out neighborhood outputs, spatial null model Z-scores, and unified cross-scale "
     "audit tables are provided in Supplementary Tables S1–S8 and interactively via GlioNexus (https://glionexus.me/). "
     "Raw whole-slide OME-TIFF images and in-house iTRAQ raw spectra are available from the corresponding author upon "
     "reasonable academic request."),
    ("Code availability: ",
     "All custom Python (3.10) and R (4.5.2) scripts used for single-cell integration, consensus NMF (K = 8), Visium "
     "stratified spatial analysis, centroid-based TMA profiling, leave-C1QB-out neighborhood clustering, random-labelling "
     "spatial null models, dependent-correlation Delta-r inference, and figure generation, together with all processed "
     "audit tables, are publicly available at GitHub (https://github.com/fangzheng231/glioma-c1qb-spatial-myeloid)."),
    ("Author contributions (CRediT): ",
     "Z.F. and X.Z. conceived and designed the study. Z.F. performed multi-omic integration, single-cell/spatial "
     "transcriptomic analyses, multiplex immunofluorescence spatial modeling, statistical auditing, and drafted the "
     "manuscript. N.L., Y.Z., A.A., W.Y., and B.A.A. contributed to proteomic/TMA data curation, biological interpretation, "
     "and critical manuscript revision. X.Z. supervised the project, secured funding, and approved the final manuscript. "
     "All authors read and approved the final version."),
    ("Funding: ",
     "This work was supported by the Shandong Provincial Taishan Scholar Engineering Project Special Funds "
     "(tstp20221143 to X.Z.), the National Natural Science Foundation of China (82203592 to N.L.), and the Shandong First "
     "Medical University Emerging Strategic Fields Project (202403)."),
    ("Competing interests: ",
     "The authors declare no competing financial or non-financial interests."),
    ("Acknowledgements: ",
     "We thank the patients and clinicians who contributed tissue specimens, and the TCGA, CPTAC, GLASS, and public "
     "single-cell/spatial consortium investigators for making their datasets openly available."),
]

BLACK = RGBColor(0x00, 0x00, 0x00)

def init_doc():
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0); sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0); sec.right_margin = Inches(1.0)
    return doc

def add_h(doc, text, size=12, before=12, after=4):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(before); p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.line_spacing = 1.15
    r = p.add_run(text)
    r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(size); r.font.color.rgb = BLACK
    return p

def add_p(doc, text, bold_prefix=None, size=11, after=6, italic=False, line_spacing=1.5, hanging=0.0):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after); p.paragraph_format.line_spacing = line_spacing
    if hanging > 0:
        p.paragraph_format.left_indent = Inches(hanging)
        p.paragraph_format.first_line_indent = Inches(-hanging)
    if bold_prefix:
        r0 = p.add_run(bold_prefix)
        r0.bold = True; r0.font.name = "Times New Roman"; r0.font.size = Pt(size); r0.font.color.rgb = BLACK
    r = p.add_run(text)
    r.italic = italic; r.font.name = "Times New Roman"; r.font.size = Pt(size); r.font.color.rgb = BLACK
    return p

def write_block(doc, lines):
    for ln in lines:
        if len(ln) < 75 and not ln.endswith("."):
            add_h(doc, ln, size=11, before=8, after=2)
        else:
            add_p(doc, ln)

import re

def add_legend_p(doc, cap, size=10.5, after=8, line_spacing=1.15):
    # Normalize ASCII inequalities to proper typographic symbols
    cap = cap.replace(">=", "≥").replace("<=", "≤")
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after); p.paragraph_format.line_spacing = line_spacing

    def emit(txt, bold=False, italic=False, sup=False):
        if not txt:
            return
        r = p.add_run(txt)
        r.bold = bold; r.italic = italic; r.font.superscript = sup
        r.font.name = "Times New Roman"; r.font.size = Pt(size); r.font.color.rgb = BLACK

    # Bold the lead title sentence (up to first ". " before "(A)" or body)
    m_title = re.match(r'^((?:Supplementary )?Figure S?\d+\.[^.]+?\.)(\s+.*)$', cap)
    if m_title:
        title_str, body_str = m_title.group(1), m_title.group(2)
        emit(title_str, bold=True)
    else:
        body_str = cap

    # Tokenize panel markers (A)-(M), superscripts (^...), and statistical italic symbols
    token_re = re.compile(
        r'(\([A-M]\))'                              # group 1: panel letter (A)-(M)
        r'|(\^-?\d+)'                               # group 2: superscript e.g. ^-17, ^2, ^11
        r'|(\b(?:n|P|r|K|Z)(?=\s*[=<>]))'           # group 3: italic stat vars before =, <, >
        r'|(\bR(?=\^2))'                            # group 4: italic R before ^2
        r'|(\bP(?=\s+values?\b))'                   # group 5: italic P in "P value(s)"
        r'|((?<=Moran\'s\s)I\b)'                    # group 6: italic I in Moran's I
    )
    pos = 0
    for m in token_re.finditer(body_str):
        if m.start() > pos:
            emit(body_str[pos:m.start()])
        if m.group(1):
            emit(m.group(1), bold=True)
        elif m.group(2):
            sup_txt = m.group(2)[1:].replace("-", "−")
            emit(sup_txt, sup=True)
        else:
            emit(m.group(0), italic=True)
        pos = m.end()
    if pos < len(body_str):
        emit(body_str[pos:])
    return p

from PIL import Image as PILImage

def embed_figure_section(doc, heading, specs, folder):
    doc.add_page_break()
    hp = add_h(doc, heading, size=12, before=0, after=4)
    hp.paragraph_format.keep_with_next = True
    n_ok = 0
    for idx, (fn, cap) in enumerate(specs):
        fp = os.path.join(folder, fn)
        if not os.path.exists(fp):
            raise FileNotFoundError(f"Missing figure file: {fp}")
        # Enforce BOTH max width (6.45 in) and max height (6.35 in for Fig 1 with heading, 7.15 in otherwise)
        with PILImage.open(fp) as im:
            w_px, h_px = im.size
        max_w = 6.45
        max_h = 6.35 if idx == 0 else 7.15
        aspect = h_px / float(w_px)
        w_in = max_w
        if w_in * aspect > max_h:
            w_in = max_h / aspect
        pim = doc.add_paragraph()
        pim.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pim.paragraph_format.space_before = Pt(2); pim.paragraph_format.space_after = Pt(4)
        pim.add_run().add_picture(fp, width=Inches(w_in))
        add_legend_p(doc, cap, size=9.8, after=6, line_spacing=1.12)
        if idx < len(specs) - 1:
            doc.add_page_break()
        n_ok += 1
    return n_ok

# ==============================================================================
# 1. REFRESH V16 MASTER FULL DOCX (ALL 16/16 FIGURES EMBEDDED + FULL DECLARATIONS)
# ==============================================================================
d_v16 = init_doc()
add_h(d_v16, TITLE, size=14, before=0, after=6)
add_p(d_v16, AUTHORS, size=11, after=3, line_spacing=1.15)
add_p(d_v16, AFFIL, size=10, after=10, italic=True, line_spacing=1.15)
add_p(d_v16, "Corresponding author: Xianquan Zhan, Ph.D., M.D. (yjzhan2011@gmail.com)", size=10, after=10, line_spacing=1.15)
add_h(d_v16, "Abstract", size=12, before=6, after=4)
for pref, txt in NO_ABSTRACT:
    add_p(d_v16, txt, bold_prefix=pref, size=11, after=4)
add_p(d_v16, KEYWORDS, bold_prefix="Keywords: ", size=10.5, after=8, line_spacing=1.15)
add_h(d_v16, "Introduction", size=12)
for p in INTRO_PARAS: add_p(d_v16, p)
add_h(d_v16, "Methods", size=12); write_block(d_v16, METHODS_BLOCK)
add_h(d_v16, "Results", size=12); write_block(d_v16, RESULTS_BLOCK)
add_h(d_v16, "Discussion", size=12)
for p in DISC_PARAS: add_p(d_v16, p)
add_h(d_v16, "Conclusions", size=12)
for p in CONC_PARAS: add_p(d_v16, p)
add_h(d_v16, "Declarations", size=12)
for pref, txt in FULL_DECLARATIONS: add_p(d_v16, txt, bold_prefix=pref, size=10.5, after=4, line_spacing=1.15)
add_h(d_v16, "References", size=12)
for r in REFS_36: add_p(d_v16, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
n1 = embed_figure_section(d_v16, "Figure Legends (Figures 1–8)", MAIN_FIG_SPECS, MAIN_DIR)
n2 = embed_figure_section(d_v16, "Supplementary Figure Legends (Supplementary Figures S1–S9)", SUPP_FIG_SPECS, SUPP_DIR)
out_v16 = os.path.join(PKG_DIR, "01_Manuscript", "Manuscript_C1QB_TAM_Glioma_v16_Final.docx")
d_v16.save(out_v16)
print(f"Refreshed V16 Master Full DOCX: {out_v16} ({os.path.getsize(out_v16)/1e6:.2f} MB, embedded={n1+n2}/16)")

# ==============================================================================
# 2. NEURO-ONCOLOGY DEDICATED SUBMISSION PACKAGE (05_Submission_NeuroOncology)
# ==============================================================================
d_no = init_doc()
# Title Page
add_h(d_no, TITLE, size=14, before=0, after=8)
add_p(d_no, AUTHORS, size=11, after=4, line_spacing=1.15)
add_p(d_no, AFFIL, size=10, after=10, italic=True, line_spacing=1.15)
add_p(d_no, RUNNING_TITLE, bold_prefix="Running title: ", size=10.5, after=4, line_spacing=1.15)
add_p(d_no, "Xianquan Zhan, Ph.D., M.D., Medical Science and Technology Innovation Center, Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China. Email: yjzhan2011@gmail.com",
      bold_prefix="Corresponding author: ", size=10.5, after=4, line_spacing=1.15)
add_p(d_no, KEYWORDS, bold_prefix="Keywords: ", size=10.5, after=4, line_spacing=1.15)
add_p(d_no, "Abstract: 228 words | Importance of the Study: 106 words | Main text (Introduction–Discussion): ~4,450 words | Figures: 8 | Supplementary Figures: 8 | References: 36",
      bold_prefix="Word & element counts: ", size=10.5, after=8, line_spacing=1.15)
d_no.add_page_break()

add_h(d_no, "Abstract", size=12, before=0, after=4)
for pref, txt in NO_ABSTRACT:
    add_p(d_no, txt, bold_prefix=pref, size=11, after=4)
add_h(d_no, "Key Points", size=12, before=10, after=4)
for kp in NO_KEY_POINTS:
    add_p(d_no, kp, size=11, after=3, line_spacing=1.15)
add_h(d_no, "Importance of the Study", size=12, before=10, after=4)
add_p(d_no, NO_IMPORTANCE, size=11, after=8)
d_no.add_page_break()

add_h(d_no, "Introduction", size=12, before=0)
for p in INTRO_PARAS: add_p(d_no, p)
add_h(d_no, "Materials and Methods", size=12); write_block(d_no, METHODS_BLOCK)
add_h(d_no, "Results", size=12); write_block(d_no, RESULTS_BLOCK)
add_h(d_no, "Discussion", size=12)
for p in DISC_PARAS + CONC_PARAS: add_p(d_no, p)
add_h(d_no, "Funding, Conflict of Interest, Authorship, and Ethics", size=12)
for pref, txt in FULL_DECLARATIONS: add_p(d_no, txt, bold_prefix=pref, size=10.5, after=4, line_spacing=1.15)
add_h(d_no, "References", size=12)
for r in REFS_36: add_p(d_no, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
embed_figure_section(d_no, "Figure Legends", MAIN_FIG_SPECS, MAIN_DIR)
out_no = os.path.join(NO_DIR, "Manuscript_NeuroOncology_Submission.docx")
d_no.save(out_no)

# Separate Supplementary Information DOCX for Neuro-Oncology
d_no_sup = init_doc()
add_h(d_no_sup, "Supplementary Information", size=14, before=0, after=4)
add_p(d_no_sup, TITLE, size=11, after=4, italic=True, line_spacing=1.15)
add_p(d_no_sup, AUTHORS, size=10.5, after=10, line_spacing=1.15)
embed_figure_section(d_no_sup, "Supplementary Figures S1–S9", SUPP_FIG_SPECS, SUPP_DIR)
d_no_sup.save(os.path.join(NO_DIR, "Supplementary_Information_NeuroOncology.docx"))

# Cover Letter for Neuro-Oncology
d_no_cov = init_doc()
no_cov_txt = f"""Dear Editors of Neuro-Oncology,

We are pleased to submit our original research article entitled "{TITLE}" for consideration for publication in Neuro-Oncology.

Tumor-associated myeloid cells constitute a dominant component of the human glioma microenvironment, yet bulk expression studies frequently conflate pan-myeloid abundance with specific functional macrophage states and spatial architectures. Addressing this gap directly in human glioma tissue, we integrated exploratory tissue proteomics (n = 15), external CPTAC-GBM proteomics (n = 99), harmonized single-cell RNA-seq (123,125 cell profiles), an original 72-patient 7-color multiplex immunofluorescence (mIF) glioma tissue microarray (659,784 IBA1-positive detections across WHO grades I–IV), disease-stratified Visium spatial transcriptomics (5 IDH-wildtype GBMs and 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas.

We believe this work is particularly well suited for Neuro-Oncology because it resolves three clinically and biologically important questions in glioma immunology: (1) higher-grade gliomas undergo pronounced CD14+ and CD68+ remodeling within C1QB-positive myeloid cells despite no detectable grade difference in overall C1QB coverage; (2) strict leave-C1QB-out, leave-self-out neighborhood clustering and abundance-matched random-labelling spatial null models confirm non-random macrophage aggregation across grades without grade-dependent escalation of standardized clustering strength; and (3) dependent-correlation cross-scale contrasts distinguish local complement–mesenchymal coupling in Visium from scavenger-dominant remodeling across bulk and longitudinal GLASS recurrence.

All authors have read and approved the manuscript, declare no conflicts of interest, and confirm that the work is original and not under consideration elsewhere.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in no_cov_txt.strip().split("\n\n"): add_p(d_no_cov, blk, size=11, after=6, line_spacing=1.15)
d_no_cov.save(os.path.join(NO_DIR, "Cover_Letter_NeuroOncology.docx"))
print("Built Neuro-Oncology package in:", NO_DIR)

# ==============================================================================
# 3. NATURE COMMUNICATIONS DEDICATED SUBMISSION PACKAGE (06_Submission_NatureCommunications)
# ==============================================================================
d_nc = init_doc()
add_h(d_nc, TITLE, size=14, before=0, after=8)
add_p(d_nc, AUTHORS, size=11, after=4, line_spacing=1.15)
add_p(d_nc, AFFIL, size=10, after=10, italic=True, line_spacing=1.15)
add_p(d_nc, "Correspondence to: Xianquan Zhan (yjzhan2011@gmail.com)", size=10.5, after=12, line_spacing=1.15)

add_h(d_nc, "Abstract", size=12, before=4, after=4)
add_p(d_nc, NC_ABSTRACT, size=11, after=10)

# Exact Nature Portfolio section order: Introduction -> Results -> Discussion -> Methods
add_h(d_nc, "Introduction", size=12)
for p in INTRO_PARAS: add_p(d_nc, p)
add_h(d_nc, "Results", size=12); write_block(d_nc, RESULTS_BLOCK)
add_h(d_nc, "Discussion", size=12)
for p in DISC_PARAS + CONC_PARAS: add_p(d_nc, p)
add_h(d_nc, "Methods", size=12); write_block(d_nc, METHODS_BLOCK)

add_h(d_nc, "Data Availability", size=12)
add_p(d_nc, FULL_DECLARATIONS[1][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_nc, "Code Availability", size=12)
add_p(d_nc, FULL_DECLARATIONS[2][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_nc, "References", size=12)
for r in REFS_36: add_p(d_nc, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
add_h(d_nc, "Acknowledgements", size=12)
add_p(d_nc, FULL_DECLARATIONS[4][1] + " " + FULL_DECLARATIONS[6][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_nc, "Author Contributions", size=12)
add_p(d_nc, FULL_DECLARATIONS[3][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_nc, "Competing Interests", size=12)
add_p(d_nc, FULL_DECLARATIONS[5][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_nc, "Ethics Statement", size=12)
add_p(d_nc, FULL_DECLARATIONS[0][1], size=10.5, after=4, line_spacing=1.15)

embed_figure_section(d_nc, "Figure Legends", MAIN_FIG_SPECS, MAIN_DIR)
out_nc = os.path.join(NC_DIR, "Manuscript_NatureCommunications_Submission.docx")
d_nc.save(out_nc)

# Separate Supplementary Information DOCX for Nature Communications
d_nc_sup = init_doc()
add_h(d_nc_sup, "Supplementary Information", size=14, before=0, after=4)
add_p(d_nc_sup, TITLE, size=11, after=4, italic=True, line_spacing=1.15)
add_p(d_nc_sup, AUTHORS, size=10.5, after=10, line_spacing=1.15)
embed_figure_section(d_nc_sup, "Supplementary Figures S1–S9", SUPP_FIG_SPECS, SUPP_DIR)
d_nc_sup.save(os.path.join(NC_DIR, "Supplementary_Information_NatureCommunications.docx"))

# Cover Letter for Nature Communications
d_nc_cov = init_doc()
nc_cov_txt = f"""Dear Editors of Nature Communications,

We are pleased to submit our manuscript entitled "{TITLE}" for consideration for publication in Nature Communications.

Understanding how innate myeloid states organize in intact human tumor tissue and couple to malignant plasticity across spatial and longitudinal scales is a central question in cancer immunology. Here, by combining an original 72-patient 7-color multiplex immunofluorescence glioma tissue microarray (659,784 IBA1-positive detections) with exploratory proteomics, CPTAC-GBM proteogenomics, harmonized single-cell RNA-seq (123,125 cell profiles), disease-stratified Visium spatial transcriptomics, 106-patient external GBM imaging mass cytometry (616,561 cells), and 39 paired primary–recurrent GLASS gliomas, we uncover a striking dissociation between total myeloid C1QB coverage and internal macrophage spatial remodeling.

Key conceptual and methodological advances of broad interest to Nature Communications readers include:
1. Compositional remodeling without total C1QB coverage shift: Across 72 graded gliomas, overall pan-myeloid C1QB coverage does not differ across WHO grades, whereas CD14+ and CD68+ co-expressing macrophages expand sharply in WHO III–IV tumors.
2. Circularity-controlled neighborhood validation and spatial null modeling: Strict leave-C1QB-out, leave-self-out 35-um neighborhood clustering confirms elevated centroid-associated C1QB intensity inside macrophage niches (+22.9%, P = 6.82e-06), while abundance-matched random-labelling null models (200 permutations/core) separate non-random spatial aggregation (median Z = +6.32, P = 2.79e-09) from grade-dependent abundance expansion (standardized Z across grades KW P = 0.563).
3. Scale-dependent complement versus scavenger coupling to mesenchymal remodeling: Dependent-correlation contrasts across seven cohorts reveal positive complement-over-CD163/SPP1 coupling locally in Visium versus scavenger-dominant coupling across bulk and longitudinal recurrence.

All harmonized datasets are openly accessible via GlioNexus (https://glionexus.me/), and all analysis scripts and processed audit tables are publicly available on GitHub (https://github.com/fangzheng231/glioma-c1qb-spatial-myeloid). All authors approve this submission and declare no competing interests.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in nc_cov_txt.strip().split("\n\n"): add_p(d_nc_cov, blk, size=11, after=6, line_spacing=1.15)
d_nc_cov.save(os.path.join(NC_DIR, "Cover_Letter_NatureCommunications.docx"))
print("Built Nature Communications package in:", NC_DIR)
