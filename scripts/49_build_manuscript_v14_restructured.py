#!/usr/bin/env python3
"""
49_build_manuscript_v14_restructured.py
Build the completely restructured, zero-patch V14 Peer-Review-Hardened Manuscript:
  - Title: Spatial Organization of C1QB-Positive Myeloid States and Their Association with Mesenchymal Remodeling in Glioma
  - Clean 8-section Results (3.1 - 3.8) matching reorganized Main Figures 1 - 8 (Plan A):
      3.1 / Fig. 1: Proteomic discovery & CPTAC replication
      3.2 / Fig. 2: Single-cell heterogeneity of C1QB-positive myeloid populations
      3.3 / Fig. 3: Grade-associated CD14/CD68 remodeling in 72-patient 7-color TMA
      3.4 / Fig. 4: Non-random TAM spatial neighborhoods, Leave-C1QB-out (+22.9% primary), & Spatial Null Models (Z=+6.32, KW P=0.563)
      3.5 / Fig. 5: Complement- and scavenger-associated NMF myeloid programs
      3.6 / Fig. 6: Myeloid programs, mesenchymal malignant states, & myeloid-dominant HAVCR2
      3.7 / Fig. 7: Stratified Visium spatial niches (5 IDH-wt GBM + 6 IDH-mut) & 106-patient external IMC perivascular validation
      3.8 / Fig. 8: Longitudinal GLASS remodeling, Unified Cross-Scale Delta-r (95% CIs & BH-FDR), & exploratory clinical associations
  - Zero patch-like "Re-Audit" section, zero 5,800-char mega-paragraphs, zero legacy contradictions:
      * Fixes Conclusions "11 independent Visium GBM patients" -> 11 glioma patients (5 IDH-wt GBM, 6 IDH-mut)
      * Fixes TAM-7 5/6 vs 6/6 direction consistency in IDH-mutant gliomas
      * Resolves 75 table cores vs 74 OME-TIFF cores (both covering exact same 72 patients) + full 72->66->64->51->47->46 inclusion flow
      * Replaces "segmented IBA1-positive cells" -> "IBA1-positive cell detections (centroid-based local intensity measurements)"
      * Reports IBA1+ cell count (KW P=0.860), IBA1+ density (KW P=0.284), and effective tissue area (KW P=0.021) objectively
      * Leads with Leave-C1QB-out (+22.9%, P=6.82e-06) as primary result and full-marker (+48.4%) as sensitivity
      * Reports standardized aggregation Z=+6.32 (P=2.79e-09) with no detectable grade difference (KW P=0.563)
  - Embeds reorganized V14 Main Figs 1-8 + Supplementary Figs S1-S8 (300 DPI)
  - Appends Table_S8R_TMA_Cohort_Flow & Table_S8S_DeltaR_Full_CI_FDR to Supplementary_Tables_S1_to_S8.xlsx
  - Generates Cover_Letter_Submission_v14.docx & .md
"""

import os
import warnings
warnings.filterwarnings("ignore")

import pandas as pd
import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MS_DIR   = os.path.join(BASE_DIR, "manuscript")
FIG_DIR  = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
V14_FIG  = os.path.join(FIG_DIR, "v14_main")
V14_AUD  = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v14_hardening")

V13_TXT  = os.path.join(MS_DIR, "Manuscript_C1QB_TAM_Glioma_v13_NatureLayout_TextOnly.docx")
OUT_FULL = os.path.join(MS_DIR, "Manuscript_C1QB_TAM_Glioma_v14_NatureLayout.docx")
OUT_TXT  = os.path.join(MS_DIR, "Manuscript_C1QB_TAM_Glioma_v14_NatureLayout_TextOnly.docx")
XLSX_SUP = os.path.join(MS_DIR, "Supplementary_Tables_S1_to_S8.xlsx")
COV_DOCX = os.path.join(MS_DIR, "Cover_Letter_Submission_v14.docx")
COV_MD   = os.path.join(MS_DIR, "Cover_Letter_Submission_v14.md")

# Extract verified author block, declarations, and 32 PubMed-verified references from V13
src_doc = Document(V13_TXT)
AUTHORS_TEXT = src_doc.paragraphs[1].text.strip()
AFFIL_TEXT   = src_doc.paragraphs[2].text.strip()
DECL_PARAS   = [src_doc.paragraphs[i].text.strip() for i in range(62, 66) if src_doc.paragraphs[i].text.strip()]
REF_PARAS    = [src_doc.paragraphs[i].text.strip() for i in range(67, 99) if src_doc.paragraphs[i].text.strip()]

TITLE = "Spatial Organization of C1QB-Positive Myeloid States and Their Association with Mesenchymal Remodeling in Glioma"

ABSTRACT_ITEMS = [
    ("Background: ",
     "Tumor-associated myeloid cells exhibit pronounced molecular and spatial heterogeneity in human gliomas, yet how "
     "complement-associated myeloid states are organized in tissue and how their associations with mesenchymal (MES) "
     "malignant remodeling vary across spatial and longitudinal scales remain incompletely defined."),
    ("Methods: ",
     "We integrated exploratory in-house iTRAQ tissue proteomics (n = 15) and external CPTAC-GBM proteomics (n = 99), "
     "single-cell RNA sequencing (123,125 cells across 27 donors; 59,103 myeloid and 53,169 malignant cells), 7-color "
     "multiplex immunofluorescence (mIF) tissue microarrays (72 graded gliomas; 659,784 IBA1-positive cell detections), "
     "stratified dual-center Visium spatial transcriptomics (11 glioma patients: 5 IDH-wildtype glioblastoma [GBM] and "
     "6 IDH-mutant gliomas; 15 sections, 29,786 spots), external imaging mass cytometry (IMC; 106 GBM patients, 616,561 "
     "cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas."),
    ("Results: ",
     "Proteomics and single-cell analyses prioritized C1QB as a broadly expressed myeloid marker (CPTAC protein–mRNA "
     "r = 0.722, P = 3.23e-17) spanning distinct transcriptional programs. In the 72-patient 7-color TMA, overall "
     "C1QB+IBA1+/IBA1+ coverage showed no detectable grade-associated difference (Kruskal–Wallis P = 0.973), whereas "
     "CD68+ (8.4% to 28.7%, P = 0.0081), CD14+ (to 52.5%, P = 0.0320), and quadruple-positive CD14+CD68+C1QB+ myeloid "
     "proportions (4.0% to 25.9%, P = 0.0023) expanded markedly in WHO III–IV gliomas. Unsupervised 35-um neighborhood "
     "profiling identified macrophage-enriched CN1 niches expanding 39-fold in WHO IV GBM (0.5% to 19.6%, P = 0.0012); "
     "in strict leave-C1QB-out, leave-self-out neighborhoods defined solely by CD14, CD68, and TMEM119, single-cell C1QB "
     "intensity remained 22.9% higher inside CN1 than paired CN2 microglia niches (9.09 vs. 7.40 a.u., 37/47 patients, "
     "paired Wilcoxon P = 6.82e-06; DAPI control P = 0.220). Abundance-matched random-labelling null models (200 "
     "permutations/core, n = 66) demonstrated that TAM aggregation exceeded random expectations across tumor grades "
     "(median Z_spatial = +6.32, 51/66 Z > 2, P = 2.79e-09) with no detectable grade-associated difference in standardized "
     "aggregation (Kruskal–Wallis P = 0.563), indicating that larger WHO IV connected aggregates (15-fold expansion, "
     "P = 0.0074) reflect baseline homotypic clustering amplified by increased TAM abundance. Across stratified Visium "
     "sections, pan-myeloid-adjusted complement-associated programs remained directionally positive with MES1 in 5/5 "
     "IDH-wildtype GBMs (exact sign-flip P = 0.0625) and 6/6 IDH-mutant gliomas (P = 0.0313 for C1Q 3-gene, Complement "
     "4-gene, and MP3; 5/6 for TAM-7), while 106-patient IMC supported perivascular enrichment of CD163+ macrophages over "
     "P2RY12+ microglia around CD31+ endothelium (-5.4 um, P = 0.0078). Unified cross-scale contrasts (Delta r = r[Complement] "
     "- r[CD163/SPP1]) shifted from positive locally in Visium (+0.047 to +0.170) to negative in TCGA-GBM (-0.329 to -0.688, "
     "FDR <= 0.0014), CPTAC-GBM (-0.218 to -0.424), and 3-covariate GLASS longitudinal deltas (-0.315 to -0.592, FDR <= "
     "0.0157 for C1Q/Comp/MP3), whereas a broader 20-gene scavenger signature remained stronger across both scales."),
    ("Conclusions: ",
     "Human glioma progression is accompanied by marked compositional remodeling and abundance-amplified spatial "
     "aggregation within the C1QB-positive myeloid compartment rather than uniform expansion of total C1QB coverage, and "
     "complement- versus scavenger-associated myeloid programs exhibit distinct scale-dependent associations with "
     "mesenchymal remodeling."),
]

INTRO_PARAS = [
    "Gliomas—particularly IDH-wildtype glioblastoma (GBM)—remain among the most lethal primary brain malignancies, "
    "characterized by profound cellular plasticity and an immunologically complex tumor microenvironment (TME) [1,2]. "
    "Tumor-associated myeloid cells (TAMs), comprising both brain-resident microglia and infiltrating monocyte-lineage "
    "macrophages, frequently constitute 30%–50% of the tumor mass and are closely linked to mesenchymal (MES) malignant "
    "states, angiogenesis, and therapy resistance [3–7]. However, bulk transcriptomic studies often conflate total myeloid "
    "infiltration with specific functional programs, leaving unresolved how distinct myeloid transcriptional states are "
    "spatially organized in intact human glioma tissue and how their coupling to MES states differs between local "
    "microenvironmental niches and whole-tumor longitudinal recurrence.",
    "Complement component C1q (encoded by C1QA, C1QB, and C1QC) is classically associated with synaptic pruning and myeloid "
    "homeostasis in the central nervous system, yet its expression is widespread across both homeostatic microglia and "
    "activated tumor-associated macrophages [8–11]. Recent single-cell and spatial studies have highlighted both complement- "
    "and scavenger-associated (CD163, SPP1, MARCO, GPNMB) macrophage programs in GBM [12–16], as well as myeloid-enriched "
    "expression of the immune checkpoint HAVCR2 (TIM-3) [17,18]. Whether C1QB marks a uniform pro-tumor myeloid population "
    "or instead spans transcriptionally and spatially distinct myeloid compartments that remodel across WHO grades and "
    "recurrence has not been systematically resolved across proteomics, single-cell transcriptomics, multiplex spatial "
    "proteomics, and longitudinal cohorts.",
    "Here, we address a central question: how are the internal molecular heterogeneity and single-cell spatial organization "
    "of C1QB-positive myeloid populations related to mesenchymal tumor-cell states and longitudinal recurrence in human "
    "glioma? Integrating exploratory tissue proteomics, single-cell RNA-seq, a 72-patient 7-color multiplex "
    "immunofluorescence (mIF) tissue microarray with leave-C1QB-out neighborhood validation and abundance-matched spatial "
    "null modeling, disease-stratified Visium spatial transcriptomics, 106-patient external imaging mass cytometry (IMC), "
    "and 39 paired primary–recurrent GLASS gliomas, we establish three linked findings: (i) higher-grade gliomas exhibit "
    "pronounced CD14 and CD68 compositional remodeling within C1QB-positive myeloid cells despite no detectable grade "
    "difference in overall C1QB coverage; (ii) CD14+CD68+C1QB+ macrophages form non-random spatial aggregates exceeding "
    "abundance-matched random expectations across grades, with larger WHO IV aggregates reflecting baseline homotypic "
    "clustering amplified by expanded TAM abundance; and (iii) complement-associated programs versus the canonical "
    "CD163/SPP1 scavenger axis display divergent associations with mesenchymal remodeling across local spatial versus "
    "bulk and longitudinal scales.",
]

METHODS_SECTIONS = [
    ("Proteomics and external bulk cohorts",
     "Exploratory quantitative proteomics was performed on 15 snap-frozen human brain and glioma tissues (normal brain "
     "and WHO grades I–IV; n = 3 per group) using 8-plex iTRAQ labeling coupled with LC–MS/MS as previously described "
     "[19]. Differentially expressed proteins (DEPs; n = 1,040, including 442 upregulated in WHO IV GBM) were prioritized "
     "using a sequential funnel combining grade escalation, external CPTAC-GBM protein–mRNA concordance (n = 99 tumor "
     "proteomes; LinkedOmics/PDC), single-cell myeloid specificity, and exploratory univariate Cox screening (with "
     "Benjamini–Hochberg FDR correction; Table S1–S2). External bulk transcriptomic validation integrated TCGA-GBMLGG "
     "(n = 664), TCGA-GBM (n = 153 survival; n = 121 IDH-wildtype/complete covariates), Gravendeel GSE16011 (n = 284), "
     "deduplicated primary Freije GSE4412 (n = 74 primary patients), Murat GSE7696 (n = 80), and anti-PD-1-treated "
     "recurrent GBM (GSE121810; n = 29) [20–24]."),
    ("Single-cell RNA-seq and NMF analysis",
     "Three public human glioma single-cell cohorts (GSE182109, GSE131928, and normal/glioma controls; 27 donors, "
     "123,125 quality-controlled cells) were harmonized using Harmony (Seurat v5/Scanpy) [25–27]. Lineage annotation "
     "resolved 59,103 myeloid cells (14 fine-grained clusters) and 53,169 malignant cells. Transcription factor regulon "
     "activity was inferred via CollecTRI/decoupleR, and candidate ligand–receptor interactions via LIANA consensus "
     "ranking. Non-negative matrix factorization (cNMF, k = 10) within myeloid cells decomposed partially distinct "
     "transcriptional programs—including complement/antigen-presentation (MP3), scavenger/hypoxia-associated (MP1), "
     "and interferon-response programs—and overlap-controlled signatures were constructed to prevent mechanical gene-sharing "
     "confounding: Core C1Q 3-gene (C1QA/B/C), Complement 4-gene (C1QA/B/C, VSIG4), CD163/SPP1-excluded TAM-7, "
     "C1Q-excluded No-C1Q 9-gene, CD163/SPP1 2-gene, 20-gene Curated Complement, and 20-gene Curated Scavenger modules "
     "(Table S3–S5). Malignant cells were scored for Neftel meta-modules (MES1, MES2, AC, OPC, NPC) [28], and donor-level "
     "pseudobulk coupling (n = 23 tumor donors) was tested with pan-myeloid abundance adjustment."),
    ("Multiplex immunofluorescence TMA and centroid profiling",
     "A human glioma tissue microarray (TMA; 81 initial cores spanning WHO grades I–IV; DAPI, IBA1, FCGR3B, TMEM119, "
     "C1QB, CD68, CD14) was stained by Opal 7-color multiplex immunofluorescence and scanned at 0.325 um/px (OME-TIFF). "
     "Excluding 6 cores lacking WHO grade annotation yielded 75 graded cores in the patient-level summary table (merging "
     "3 duplicate core pairs into 72 independent patients: WHO I n = 16, II n = 18, III n = 19, IV n = 19). In the "
     "whole-core OME-TIFF spatial imaging export, 1 redundant duplicate core (Grid Position 13) was absent from the "
     "80-position slide map, yielding 74 graded whole-core OME-TIFFs (2 duplicate pairs merged) covering the exact same "
     "72 independent graded patients (Fig. S7B; Table S8R). All tissue proportions used explicit denominators: overall "
     "C1QB coverage = C1QB+IBA1+/IBA1+; CD68+, CD14+, and TMEM119+ shares = marker+C1QB+IBA1+/C1QB+IBA1+; quadruple-positive "
     "TAM share = CD14+CD68+C1QB+IBA1+/IBA1+; CN1 niche share = CN1 detections/all IBA1+ detections; and mega-patch share = "
     "TAM detections inside >=15-cell 40-um connected components/all TAM detections. Whole-core spatial profiling operated "
     "at pyramid level 2 (1.30 um/px) within DAPI tissue masks. Individual IBA1-positive cell detections (n = 659,784; "
     "median 8,325/patient) were identified by Gaussian-smoothed local maxima (sigma = 1.6 px, minimum separation 6.5 um) "
     "with centroid-based local 6.5 x 6.5 um channel intensity measurements (visual verification overlaid on raw mIF in "
     "Fig. S7A). Because centroid-based local sampling does not delineate full plasma-membrane boundaries, multi-marker "
     "co-expression in densely packed regions may partially reflect signal overlap from immediately adjacent cells, which "
     "we note explicitly as a technical limitation."),
    ("Cellular neighborhoods and spatial null models",
     "To test whether macrophage-enriched neighborhoods harbor elevated C1QB protein levels while reducing the potential "
     "for circularity arising from C1QB-dependent neighborhood definitions, our primary analysis performed strict "
     "leave-C1QB-out, leave-self-out 35-um cellular neighborhood (CN) clustering across all 659,784 IBA1-positive "
     "detections: cell phenotypes and 35-um neighbor composition vectors (explicitly excluding the center cell itself) "
     "were built solely from {CD14, CD68, TMEM119}, clustered by MiniBatchKMeans (k = 4), and evaluated for within-patient "
     "paired single-cell C1QB intensity between macrophage-enriched CN1_noC1QB and microglia-enriched CN2_noC1QB niches "
     "(n = 47 patients with >=10 detections in both niches; Wilcoxon signed-rank test, with DAPI intensity as a negative "
     "control; full-marker CN1 vs. CN2 in n = 46 patients retained as sensitivity). To separate non-random spatial "
     "aggregation from TAM abundance effects, we implemented per-patient abundance-matched random-labelling null models "
     "(200 permutations/core across n = 66 patients with >=10 TAM detections; fixing exact cell coordinates and TAM counts "
     "within each core and merging multi-core patients before Z-score aggregation) to compute standardized spatial Z-scores "
     "(Z_spatial = [T_obs - mu_null]/sigma_null; cores with zero null variance excluded from Z normalization) for 40-um "
     "maximum connected TAM island size and mega-patch share. Short-range 0–150 um pair correlation enrichment (n = 64 "
     "patients with >=25 TAMs and >=25 TMEM119+ microglia) was evaluated by separate two-sided one-sample Wilcoxon tests "
     "of homotypic TAM–TAM and heterotypic TAM–microglia ratios against random expectation (1.0), alongside paired "
     "homotypic-versus-heterotypic comparison. Radial CN1 boundary decay (0–250 um) was assessed in n = 51 patients with "
     ">=50 CN1 and >=50 non-CN1 detections (complete inclusion criteria in Fig. S7B and Table S8R)."),
    ("Spatial transcriptomics and external IMC",
     "Dual-center Visium spatial transcriptomics (GSE237183; 15 sections, 29,786 quality-controlled spots) was audited "
     "against NCBI GEO metadata and stratified into three tiers: all 11 glioma patients, 5 pure IDH-wildtype GBM patients "
     "(ZH881, ZH916, ZH1007, ZH1019, MGH258; 9 sections), and 6 IDH-mutant glioma patients (BWH23, BWH24, BWH25, BWH28, "
     "BWH35, MGH259; 6 sections; Table S8M) [29]. Spot-level deconvolution used RCTD, spatial niches (N1–N5) were resolved "
     "by unsupervised clustering, multi-view spatial prediction used MISTy, and spatial ordering used SpaTrack. Within-patient "
     "pan-myeloid-adjusted partial correlations with MES1, shifted-grid spatial split-half replication, and top-5%–20% "
     "vascular/hypoxic landmark distance gradients were aggregated at the patient level (exact two-sided sign-flip "
     "permutation P-values; theoretical minimum P = 0.0625 for n = 5 and 0.0313 for n = 6). External single-cell spatial "
     "proteomics validation reanalyzed Karimi et al. (Nature 2023) primary IDH-wildtype GBM IMC data (106 patients, 192 "
     "cores, 616,561 cells) using DNA, CD31, CD163, and P2RY12 masks to quantify patient-level paired median distances to "
     "the nearest CD31+ endothelial cell and 0–120+ um distance-bin gradients [32]."),
    ("Longitudinal GLASS and statistical analyses",
     "In 39 paired primary and recurrent gliomas from the GLASS consortium [30], within-patient deltas (Recurrent minus "
     "Primary) of myeloid programs were correlated against Delta MES1 using partial Pearson correlation adjusted for "
     "three covariates: Delta pan-myeloid abundance (AIF1/TYROBP/CSF1R/CD68/ITGAM), Delta tumor-cell transcriptional proxy, "
     "and Delta glucocorticoid-response signature (FKBP5/TSC22D3/ZBTB16/SGK1/PER1). To rigorously compare complement versus "
     "scavenger associations across scales, we constructed a unified cross-scale contrast matrix computing Delta r = "
     "r(Complement program, MES) - r(Scavenger reference, MES) across seven strata (Visium All 11, IDH-wt GBM 5, IDH-mut 6, "
     "TCGA-GBM n = 121, CPTAC-GBM n = 99, GLASS 3-covariate n = 39, and scRNA donor pseudobulk n = 23) using both "
     "CD163/SPP1 and the 20-gene Curated Scavenger signature as references. Visium 95% confidence intervals (CIs) and P-values "
     "used patient-level paired bootstrap (5,000 resamples) and exact sign-flip tests; bulk and longitudinal cohorts used "
     "two-sided Fisher-z tests with delta-method 95% CIs and Benjamini–Hochberg FDR correction across the five complement "
     "definitions per cohort (Table S8S). Exploratory survival analyses (univariate/multivariable Cox models, pure-GBM "
     "fixed-effects meta-analysis, and exploratory monocyte-scavenger minus core-complement Polarity Index) are reported "
     "with full negative controls. All two-sided statistical tests were performed in Python 3.10 and R 4.5.2."),
]

RESULTS_SECTIONS = [
    ("Proteomic prioritization of C1QB",
     "Quantitative iTRAQ tissue proteomics across 15 human normal brain and WHO grade I–IV glioma specimens identified "
     "1,040 differentially expressed proteins, of which 442 were upregulated in WHO IV GBM (Fig. 1A–D; Table S1). Applying "
     "our multi-omic prioritization funnel—requiring grade-associated protein escalation, external protein–mRNA concordance "
     "in CPTAC-GBM (n = 99), and myeloid lineage specificity—prioritized complement component C1QB (CPTAC protein–mRNA "
     "r = 0.722, P = 3.23e-17; Fig. 1E–J; Table S2). Notably, after Benjamini–Hochberg correction across discovery "
     "candidates, raw bulk C1QB abundance was not independently prognostic within pure GBM (FDR = 0.267), prompting us "
     "to investigate whether bulk C1QB levels obscure biologically distinct myeloid states and spatial architectures."),

    ("Single-cell myeloid heterogeneity",
     "Harmonized single-cell RNA-seq of 123,125 cells from 27 donors confirmed that C1QB is restricted almost exclusively "
     "to the myeloid compartment (59,103 cells; Fig. 2A–B) and is regulated by myeloid transcription factors including "
     "SPI1, IRF5, and MAF (Fig. 2F–H). Fine-grained subclustering resolved 14 distinct myeloid states spanning homeostatic "
     "microglia (P2RY12/TMEM119+), complement-enriched macrophages, lipid/scavenger-associated TAMs (CD163/SPP1/GPNMB+), "
     "hypoxic VEGFA+ macrophages, and an ISG15+ interferon-TAM cluster (n = 527; Fig. 2C–E). Scoring microglia-associated "
     "(P2RY12/TMEM119/SALL1/GPR34/CX3CR1) versus monocyte/MDSC-associated (THBS1/VCAN/FCN1/S100A8/S100A9) transcriptional "
     "programs within C1QB-high myeloid cells revealed a marked shift in lineage-associated profiles from predominantly "
     "microglia-like in normal brain (90.5%) and LGG (93.3%) to monocyte/MDSC-like in primary GBM (62.4%; THBS1 increasing "
     "72-fold from 0.005 to 0.342) and recurrent GBM (74.0%; Fig. S2A–B)."),

    ("Grade-associated TMA remodeling",
     "To directly test whether this internal myeloid remodeling occurs at the protein level in intact human glioma tissue, "
     "we analyzed an independent 72-patient 7-color mIF TMA spanning WHO grades I–IV (WHO I n = 16, II n = 18, III n = 19, "
     "IV n = 19; Fig. 3A–G; Table S8I). Crucially, overall C1QB coverage within IBA1+ myeloid cells (C1QB+IBA1+/IBA1+; "
     "medians 49.6%–64.5%, Kruskal–Wallis P = 0.973), total C1QB+IBA1+ tissue density (P = 0.557), and the TMEM119+ "
     "fraction within C1QB+IBA1+ cells (medians 3.0%–8.2%, P = 0.765) showed no detectable grade-associated differences "
     "(Fig. 3B–D). In sharp contrast, within the C1QB+IBA1+ compartment, the CD68+ proportion rose markedly from WHO I "
     "(median 8.4%) and II (14.9%) to WHO III (38.5%) and IV (28.7%; Kruskal–Wallis P = 0.0081, Spearman rho = +0.391, "
     "P = 0.00068, WHO IV vs. I P = 0.0018), accompanied by a nearly four-fold increase in CD68+C1QB+IBA1+ density (27.3 "
     "to 101.5 cells/mm2, Kruskal–Wallis P = 0.0359, rho = +0.323, P = 0.0056; Fig. 3E). In parallel, the CD14+ proportion "
     "within C1QB+IBA1+ cells escalated to 52.5% in WHO IV GBM (Kruskal–Wallis P = 0.0320, rho = +0.296, P = 0.0116, IV "
     "vs. I P = 0.0077; density 185.4 cells/mm2, rho = +0.236, P = 0.0459; Fig. 3F–G). Quality-control audits across all "
     "74 whole-core OME-TIFFs (covering all 72 patients; Fig. S7A–C; Table S8Q–R) showed no significant grade difference in "
     "detected IBA1+ cell counts (Kruskal–Wallis P = 0.860) or IBA1+ density (P = 0.284), with modest variation in effective "
     "tissue area (P = 0.021)."),

    ("Spatial neighborhoods and null modeling",
     "Whole-core spatial profiling of 659,784 IBA1-positive cell detections across all 72 patients (centroid-based local "
     "intensity measurements; visual overlay QC in Fig. S7A) showed that quadruple-positive CD14+CD68+C1QB+ TAMs expanded "
     "6.5-fold from WHO I (median 4.0%) and II (3.9%) to WHO III (15.7%) and IV (25.9%; Kruskal–Wallis P = 0.0023, "
     "rho = +0.434, P = 0.00014, IV vs. I P = 0.00042; Fig. 4A–B; Table S8K). Whole-core 26-um tile and 1.30-um subcellular "
     "correlations confirmed tight CD68–CD14 co-localization (26-um r = +0.717; 1.30-um r = +0.442) and spatial separation "
     "from TMEM119+ microglia (CD14–TMEM119 r = +0.268 vs. +0.717, paired Wilcoxon P = 2.52e-13; Fig. S5; Table S8J). "
     "Unsupervised 35-um cellular neighborhood (CN) clustering resolved four spatial niches, with macrophage-enriched CN1 "
     "expanding 39-fold from WHO I (0.5%) to WHO IV (19.6%; Kruskal–Wallis P = 0.0012, rho = +0.472, P = 2.84e-05; Fig. 4C).",
     "To rigorously test whether CN1 macrophage niches exhibit higher single-cell C1QB protein levels while reducing "
     "potential circularity from C1QB-dependent clustering, we first evaluated our primary leave-C1QB-out, leave-self-out "
     "neighborhood model defined strictly by {CD14, CD68, TMEM119} (n = 47 paired patients; Fig. 4E; Table S8N). Single-cell "
     "C1QB intensity remained 22.9% higher inside CN1_noC1QB macrophage niches than paired CN2_noC1QB microglia niches on the "
     "same patient tissue (median 9.09 vs. 7.40 a.u., 37/47 patients CN1 > CN2, paired Wilcoxon P = 6.82e-06; DAPI negative "
     "control P = 0.220). Sensitivity analysis using full-marker CN1 vs. CN2 definitions (n = 46) yielded a consistent "
     "direction (+48.4%, 10.02 vs. 6.75 a.u., 45/46, P = 5.68e-14; Fig. S5F).",
     "Across 64 patients meeting inclusion criteria (>=25 TAMs and >=25 TMEM119+ microglia), 0–150 um pair enrichment "
     "curves demonstrated significant short-range homotypic TAM–TAM enrichment above random expectation (0–25 um: 2.31x, "
     "one-sample Wilcoxon vs. 1.0 P = 3.53e-12) alongside reduced heterotypic TAM–microglia spatial co-occurrence below "
     "random expectation (0–25 um: 0.81x, one-sample Wilcoxon vs. 1.0 P = 1.11e-05; paired homotypic vs. heterotypic "
     "P = 2.07e-11; Fig. 4D). In 40-um spatial graphs, maximum contiguous TAM aggregate size expanded 15-fold from WHO I "
     "(19.5 cells) to WHO IV (298.0 cells; Kruskal–Wallis P = 0.0074, rho = +0.380, P = 0.00099; >=15-cell aggregate share "
     "8.5% to 53.7%, IV vs. I P = 0.0048; Fig. 4G; Fig. S6; Table S8L), accompanied by heightened CD68 spatial Gini "
     "inequality (P = 0.0167), higher TMEM119+ microglia assortativity (P = 0.0106), and a ~50-um radial decay shell "
     "outside CN1 (n = 51, P = 1.42e-14). Crucially, abundance-matched random-labelling null models (200 permutations/core, "
     "n = 66; Fig. 4F; Table S8O) revealed that TAM aggregation exceeded random expectations across all grades (median "
     "Z_spatial = +6.32, IQR 2.12–10.03, 51/66 Z > 2, one-sample Wilcoxon P = 2.79e-09; observed/null 2.23x–3.14x; excess "
     "mega-patch share P = 3.11e-08), with no detectable grade-associated difference in standardized aggregation "
     "(Kruskal–Wallis P = 0.563). Thus, the larger connected TAM aggregates observed in WHO IV GBM reflect non-random "
     "homotypic clustering amplified by the 6.5-fold expansion in TAM abundance rather than a detectable grade-dependent "
     "increase in standardized clustering strength."),

    ("Complement and scavenger programs",
     "To dissect the transcriptional architecture underlying C1QB-positive myeloid heterogeneity, we applied consensus NMF "
     "across the 59,103 single-cell myeloid profiles (Fig. 5A–J; Table S4–S5). NMF resolved a complement/antigen-presentation "
     "program (MP3) distinct from a hypoxia/scavenger-enriched program (MP1; CD163, SPP1, VEGFA, GPNMB). Overlap-controlled "
     "module comparisons and pan-myeloid-adjusted regressions confirmed that core complement genes (C1Q 3-gene, Complement "
     "4-gene, and CD163/SPP1-excluded TAM-7) and scavenger modules (CD163/SPP1 and 20-gene Curated Scavenger) represent "
     "partially overlapping yet separable axes along the glioma myeloid continuum."),

    ("Mesenchymal coupling and HAVCR2",
     "Across 53,169 malignant cells scored for Neftel meta-states (MES1, MES2, AC, OPC, NPC; Fig. 6A–D), donor-level "
     "pseudobulk proportions of C1QB-high myeloid cells correlated positively with mesenchymal malignant states (MES2 and "
     "MES1) across 23 glioma donors after controlling for total myeloid abundance (Fig. 6E–G; Table S3). Candidate LIANA "
     "cell–cell communication prioritized myeloid–malignant ligand–receptor pairs (including SPP1–CD44, APOE–LRP1, "
     "MIF–CD74, and LGALS9–HAVCR2; hypothesis-generating; Fig. 6H). Lineage-stratified UMI quantification further confirmed "
     "that HAVCR2 (TIM-3) transcripts in human glioma derive predominantly from myeloid cells rather than exhausted CD8+ T "
     "cells (Fig. 6I; exploratory drug2cell prioritization in Fig. S4)."),

    ("Stratified spatial transcriptomics and IMC",
     "In dual-center Visium spatial transcriptomics (GSE237183; 15 sections, 29,786 spots), unsupervised clustering "
     "resolved five reproducible spatial niches including a perivascular C1QB–MES1 niche (N3) and a hypoxic MES2 core "
     "(N4), with MISTy confirming local juxtacrine/paracrine predictive importance and SpaTrack ordering microenvironmental "
     "transcriptional gradients from tumor border to hypoxic core (Fig. 7A–J; Fig. S1). Auditing GSE237183 against GEO "
     "metadata separated the 11 patients into 5 IDH-wildtype GBMs (ZH881, ZH916, ZH1007, ZH1019, MGH258; 9 sections) and "
     "6 IDH-mutant gliomas (BWH23, BWH24, BWH25, BWH28, BWH35, MGH259; 6 sections; Table S8M). Pan-myeloid-adjusted "
     "spatial coupling with MES1 was directionally consistent across both disease subtypes: C1Q 3-gene (GBM mean r = +0.160 "
     "vs. IDH-mut +0.185, Mann–Whitney P = 0.662), Complement 4-gene (+0.175 vs. +0.208, P = 0.931), and MP3 (+0.198 vs. "
     "+0.378) showed positive associations in all 5/5 IDH-wildtype GBMs (exact two-sided sign-flip P = 0.0625, theoretical "
     "minimum for n = 5) and all 6/6 IDH-mutant gliomas (P = 0.0313); CD163/SPP1-excluded TAM-7 was positive in 5/5 GBMs "
     "(+0.158) and 5/6 IDH-mutant gliomas (+0.262, MW P = 0.247), replicating across shifted-grid spatial split-half tests "
     "(Fig. S3). Perivascular enrichment (top-10% vascular landmarks) was likewise preserved in pure IDH-wildtype GBM for "
     "Complement 4-gene (mean r = -0.202, 4/5 negative) and MP3-clean (-0.187, 4/5). Independently, reanalysis of Karimi "
     "et al. primary IDH-wildtype GBM IMC (106 patients, 192 cores, 616,561 cells; Fig. 7K–M) supported physical "
     "perivascular enrichment of CD163+ macrophages over P2RY12+ microglia around CD31+ endothelial cells (paired median "
     "distance difference -5.4 um, P = 0.0078, n = 104; vs. tumor cells -13.2 um, P = 3.27e-09, n = 106), with macrophage "
     "share peaking within 0–15 um of CD31+ vessels."),

    ("Longitudinal GLASS and cross-scale contrasts",
     "In 39 longitudinally paired primary and recurrent gliomas from the GLASS consortium (Fig. 8A; Table S7), unadjusted "
     "within-patient changes in C1QB+ TAM scores correlated with Delta MES1 (r = 0.72, P = 1.8e-07) and Delta HAVCR2 "
     "(r = 0.84, P = 2.2e-11). However, after rigorous 3-covariate adjustment for pan-myeloid abundance, tumor-cell "
     "transcriptional proxy, and glucocorticoid-response changes, longitudinal Delta MES1 remained strongly associated "
     "with scavenger-enriched CD163/SPP1 changes whereas core complement associations were attenuated. To test this "
     "scale divergence systematically, we evaluated unified cross-scale contrasts (Delta r = r[Complement] - r[Scavenger]; "
     "Fig. 8D–E; Table S8P, S8S) with 95% CIs and BH-FDR across seven cohorts. Relative to CD163/SPP1 (Fig. 8D), all "
     "complement-associated definitions showed positive Delta r locally in Visium across all three strata (All 11: +0.047 "
     "to +0.170, MP3 P = 0.0146, 95% CI [+0.059, +0.272]; pure GBM 5: +0.064 to +0.137; IDH-mut 6: +0.031 to +0.224), "
     "but shifted to uniformly negative Delta r across bulk and longitudinal cohorts—including TCGA-GBM (n = 121; C1Q "
     "3-gene Delta r = -0.412, 95% CI [-0.618, -0.206], FDR = 2.05e-04; Comp 4-gene -0.345, FDR = 0.0012; TAM-7 -0.688, "
     "FDR = 5.84e-09), CPTAC-GBM proteomics (n = 99; TAM-7 -0.424, FDR = 0.0096), 3-covariate GLASS longitudinal deltas "
     "(n = 39; C1Q 3-gene -0.592, 95% CI [-0.985, -0.198], FDR = 0.0157; Comp 4-gene -0.533, FDR = 0.0157; MP3 -0.540, "
     "FDR = 0.0157), and scRNA donor pseudobulk (n = 23; Comp 4-gene -0.564, FDR = 0.0432). By contrast, when benchmarked "
     "against the broader 20-gene Curated Scavenger signature (Fig. 8E), Delta r remained negative across both spatial "
     "(Visium All 11 C1Q 3-gene: -0.168, 95% CI [-0.230, -0.113], FDR = 0.0049) and longitudinal scales (GLASS C1Q 3-gene: "
     "-0.609, FDR = 0.0114), showing that the scale-dependent shift applies specifically to Complement versus canonical "
     "CD163/SPP1 rather than an absolute reversal across all scavenger genes.",
     "In exploratory clinical analyses (Fig. 8B–C; Fig. S2C; Fig. S8), C1QB+ TAM scores correlated with HAVCR2 and MHC-II "
     "in anti-PD-1-treated recurrent GBM (GSE121810, n = 29; partial r = 0.82 and 0.61 controlling for T-cell and "
     "glucocorticoid proxies; Fig. 8B), escalated with WHO grade across bulk cohorts (TCGA-GBMLGG P = 1.18e-29; "
     "Gravendeel P = 5.07e-11; Fig. S8A–C), and stratified pan-glioma overall survival (TCGA-GBMLGG univariate HR = 1.84, "
     "multivariable HR = 1.20, P = 0.031; Freije n = 74 HR = 1.36, P = 0.038; Fig. S8D–F), but were neutral in pooled "
     "pure grade IV GBM (n = 329, HR = 1.06, 95% CI 0.94–1.20, P = 0.320; Fig. 8C). An exploratory scavenger-minus-complement "
     "Polarity Index (Z[CD163, SPP1] - Z[C1QA/B/C]) was associated with pure-GBM overall survival in CPTAC-GBM proteomics "
     "(n = 96, HR = 1.41, P = 0.0176) and pooled TCGA+CPTAC GBM (n = 249, HR = 1.23, P = 0.0060; noting that CPTAC is "
     "included within the pooled cohort and requires independent prospective validation; Fig. S2C). All harmonized datasets "
     "are accessible via GlioNexus (https://glionexus.me/)."),
]

DISCUSSION_PARAS = [
    "By integrating tissue proteomics, single-cell transcriptomics, a 72-patient 7-color multiplex immunofluorescence TMA, "
    "disease-stratified spatial transcriptomics, 106-patient external IMC, and longitudinal GLASS profiling, our study "
    "redefines the role of C1QB-positive myeloid populations in human glioma. Rather than representing a uniform grade-escalating "
    "myeloid population, overall pan-myeloid C1QB coverage showed no detectable difference across WHO grades I–IV (P = 0.973), "
    "whereas the internal composition and spatial organization of C1QB-positive myeloid cells underwent profound remodeling, "
    "marked by expansion of CD14+ and CD68+ co-expressing macrophages and 39-fold expansion of macrophage-enriched CN1 "
    "neighborhoods in WHO IV GBM.",
    "Two methodological findings directly strengthen and refine the biological interpretation of TAM spatial architecture. "
    "First, strict leave-C1QB-out, leave-self-out neighborhood clustering—defining niches solely from CD14, CD68, and "
    "TMEM119—confirmed a 22.9% higher single-cell C1QB protein intensity inside macrophage-enriched niches compared with "
    "paired microglia niches on the same tissue (P = 6.82e-06; DAPI control P = 0.220), reducing circularity concerns "
    "inherent to full-marker clustering. Second, abundance-matched random-labelling null models demonstrated that TAMs "
    "form non-random spatial aggregates exceeding random expectations across all tumor grades (median Z_spatial = +6.32, "
    "P = 2.79e-09), yet standardized aggregation did not differ significantly across WHO grades (P = 0.563). This "
    "distinction resolves a common confounder in spatial pathology: larger contiguous TAM aggregates in WHO IV GBM "
    "(15-fold larger maximum islands) arise from baseline homotypic spatial clustering amplified by a 6.5-fold expansion "
    "in TAM abundance rather than a detectable grade-dependent increase in standardized clustering propensity.",
    "Equally important, our unified cross-scale contrast analysis clarifies why complement- and scavenger-associated "
    "myeloid programs appear discordant across prior studies. Relative to canonical CD163/SPP1, complement-associated "
    "programs exhibit modestly stronger local spatial coupling with MES1 across both IDH-wildtype GBM and IDH-mutant "
    "gliomas in Visium, whereas CD163/SPP1 dominates at the whole-tumor bulk and longitudinal recurrence scales after "
    "pan-myeloid and glucocorticoid adjustment. Because the broader 20-gene Curated Scavenger signature remained stronger "
    "across both scales, these programs should be viewed as a partially overlapping complement–scavenger myeloid continuum "
    "whose relative dominance depends on spatial scale, gene-set breadth, and longitudinal treatment context.",
    "Several limitations merit explicit consideration. First, all spatial, longitudinal, and cell-communication analyses "
    "are observational and do not establish causal mechanisms or physical cell migration (SpaTrack orders transcriptional "
    "gradients rather than proving cell migration). Second, whole-core TMA single-cell profiling relied on centroid-based "
    "local 6.5 x 6.5 um intensity sampling around IBA1-positive local maxima rather than full plasma-membrane segmentation; "
    "while overlaid raw mIF inspection supports centroid localization (Fig. S7A), adjacent-cell signal overlap in densely "
    "packed myeloid aggregates may contribute to apparent multi-marker co-expression and warrants future membrane-segmented "
    "validation. Third, while random-labelling null models rigorously control for core-level TAM abundance and cell "
    "coordinates, they do not exclude shared spatial aggregation driven by underlying vascular or necrotic tissue anatomy. "
    "Fourth, our 72-patient TMA did not include endothelial (CD31/CD34) or mesenchymal tumor (CD44/CHI3L1) markers, and "
    "the external Karimi IMC panel did not include C1QB; direct histological co-staining linking C1QB+ myeloid niches, "
    "endothelium, and MES tumor cells in the same section remains an important next step. Fifth, glucocorticoid confounding "
    "was adjusted using transcriptional proxies rather than perioperative dexamethasone records, and survival associations "
    "of the Polarity Index are strictly exploratory pending prospective independent validation.",
]

CONCLUSIONS_TEXT = (
    "In summary, C1QB broadly marks heterogeneous myeloid populations across human gliomas without detectable grade-associated "
    "differences in overall pan-myeloid coverage, whereas higher-grade gliomas undergo pronounced CD14 and CD68 compositional "
    "remodeling and abundance-amplified non-random spatial aggregation within C1QB-positive macrophage neighborhoods. Across "
    "11 independent glioma patients (five IDH-wildtype GBMs and six IDH-mutant gliomas), 106 external GBM IMC tumors, and "
    "39 paired longitudinal GLASS gliomas, complement-associated and canonical CD163/SPP1 scavenger programs display "
    "scale-dependent associations with mesenchymal remodeling, providing a rigorous spatial and longitudinal framework "
    "for dissecting myeloid heterogeneity in human glioma."
)

MAIN_FIG_SPECS = [
    ("Fig1_Nature_Mega.png",
     "Figure 1. Multi-omic identification of C1QB-associated myeloid populations in human glioma. "
     "(A) Study workflow integrating in-house iTRAQ proteomics (n = 15), external CPTAC-GBM proteomics (n = 99), "
     "single-cell RNA-seq (123,125 cells), 72-patient 7-color TMA mIF, stratified Visium spatial transcriptomics, "
     "106-patient external IMC, bulk cohorts, and paired GLASS recurrence. (B) Multi-cohort dataset matrix. "
     "(C–D) Exploratory iTRAQ DEP heatmap and WHO IV escalation volcano/funnel. (E–J) External CPTAC-GBM protein–mRNA "
     "concordance (C1QB r = 0.722, P = 3.23e-17) and myeloid lineage prioritization."),
    ("Fig2_Nature_Mega.png",
     "Figure 2. Single-cell heterogeneity of C1QB-positive myeloid populations across glioma stages. "
     "(A–B) Global UMAP of 123,125 harmonized single cells and myeloid-restricted C1QB expression density. "
     "(C–E) Fine-grained UMAP of 59,103 myeloid cells resolving 14 distinct subclusters, marker dot plot, and disease-stage "
     "composition. (F–H) CollecTRI transcription factor regulon activity highlighting SPI1, IRF5, and MAF."),
    ("Fig3_Nature_Mega.png",
     "Figure 3. Grade-associated CD14 and CD68 remodeling within C1QB-positive myeloid populations across 72 human gliomas. "
     "(A) Representative 7-color mIF merge, zoomed fields, and single-channel images (IBA1, C1QB, CD68, CD14, TMEM119) "
     "across WHO grades I–IV under uniform intensity scaling (0.325 um/px). (B–D) No detectable grade-associated "
     "differences in overall C1QB+IBA1+/IBA1+ coverage (Kruskal–Wallis P = 0.973), total C1QB+IBA1+ density (P = 0.557), "
     "or TMEM119+ fraction (P = 0.765). (E–G) Marked WHO III–IV escalation of CD68+ (P = 0.0081) and CD14+ (P = 0.0320) "
     "proportions and densities within C1QB+IBA1+ myeloid cells."),
    ("Fig4_Nature_Mega.png",
     "Figure 4. Spatial organization, leave-C1QB-out validation, and abundance-matched null modeling of C1QB-positive "
     "macrophage neighborhoods across 72 gliomas (659,784 IBA1-positive detections). "
     "(A) Representative WHO IV full-core 35-um cellular neighborhood (CN1–CN4) map. (B–C) Grade-associated expansion of "
     "quadruple-positive CD14+CD68+C1QB+ TAMs (6.5-fold, KW P = 0.0023) and CN1 niches (39-fold, KW P = 0.0012). "
     "(D) 0–150 um pair enrichment curves (n = 64) showing homotypic TAM–TAM enrichment (2.31x, one-sample vs. 1.0 "
     "P = 3.53e-12) and reduced heterotypic TAM–microglia co-occurrence (0.81x, one-sample vs. 1.0 P = 1.11e-05; paired "
     "P = 2.07e-11). (E) Primary leave-C1QB-out, leave-self-out paired validation (n = 47): single-cell C1QB intensity "
     "remains 22.9% higher inside CN1_noC1QB than CN2_noC1QB (9.09 vs. 7.40 a.u., 37/47, P = 6.82e-06; DAPI P = 0.220). "
     "(F) Abundance-matched random-labelling null model (200 perms/core, n = 66): median Z_spatial = +6.32 (51/66 Z > 2, "
     "P = 2.79e-09) with no detectable grade difference in standardized aggregation (KW P = 0.563). (G) 15-fold expansion "
     "in 40-um maximum connected TAM island size (19.5 to 298.0 cells, KW P = 0.0074; observed/null 2.23x–3.14x)."),
    ("Fig5_Nature_Mega.png",
     "Figure 5. Complement- and scavenger-associated NMF transcriptional programs in glioma myeloid cells. "
     "(A–J) Consensus NMF decomposition of 59,103 myeloid cells distinguishing complement/antigen-presentation (MP3) "
     "and hypoxia/scavenger-associated (MP1) axes, gene-overlap control, and pan-myeloid-adjusted program specificity."),
    ("Fig6_Nature_Mega.png",
     "Figure 6. Myeloid transcriptional programs associate with mesenchymal malignant states and myeloid-dominant HAVCR2. "
     "(A–D) Neftel 2D butterfly density of 53,169 malignant cells and stage-dependent state transitions. (E–G) Donor-level "
     "coupling between C1QB-high myeloid states and MES1/MES2 malignant programs across 23 donors. (H) Candidate LIANA "
     "myeloid–malignant ligand–receptor interactions. (I) Lineage-stratified UMI origin of HAVCR2 (TIM-3)."),
    ("Fig7_Nature_Mega.png",
     "Figure 7. Stratified Visium spatial niches and external 106-patient GBM IMC perivascular validation. "
     "(A–J) Dual-center Visium spatial transcriptomics (11 glioma patients: 5 IDH-wildtype GBM, 6 IDH-mutant glioma; "
     "15 sections, 29,786 spots): spatial niche mapping (N1–N5), vascular and hypoxic distance GAM curves, MISTy "
     "multi-view importance, paired Core vs. Edge deconvolution, and SpaTrack border-to-core transcriptional ordering. "
     "(K–M) External Karimi et al. primary IDH-wildtype GBM IMC (106 patients, 616,561 cells): multi-channel DNA/CD31/"
     "CD163/P2RY12 imaging (K), patient-level paired median distance to nearest CD31+ endothelium (-5.4 um for CD163+ "
     "macrophages vs. P2RY12+ microglia, P = 0.0078; L), and 0–120+ um perivascular distance gradients (M)."),
    ("Fig8_Nature_Mega.png",
     "Figure 8. Longitudinal GLASS remodeling, exploratory clinical associations, and unified cross-scale complement–scavenger "
     "contrasts. (A) Within-patient GLASS longitudinal trajectories (n = 39 paired primary–recurrent gliomas). "
     "(B) Exploratory partial correlations in anti-PD-1-treated recurrent GBM (GSE121810, n = 29). (C) Multi-cohort "
     "C1QB+ TAM hazard ratio forest plot (pan-glioma vs. pure GBM pooled HR = 1.06, P = 0.320). (D–E) Unified cross-scale "
     "contrast forest plots (Delta r = r[Complement] - r[Scavenger]) with 95% CIs and BH-FDR across 7 strata comparing "
     "four complement definitions against canonical CD163/SPP1 (D) and the 20-gene Curated Scavenger reference (E)."),
]

SUPP_FIG_SPECS = [
    ("FigS1_Spatial_Cohort_Sensitivity.png",
     "Supplementary Figure S1. Spatial deconvolution, patient-level Visium niche stability, and vascular sensitivity."),
    ("FigS2_Origin_Shift_and_Polarity_Survival.png",
     "Supplementary Figure S2. Lineage-associated transcriptional shift within C1QB-high myeloid cells and exploratory "
     "scavenger-minus-complement Polarity Index survival analyses in pure GBM (CPTAC-GBM and pooled TCGA+CPTAC)."),
    ("FigS3_ShiftedGrid_SplitHalf_and_VascularMatrix.png",
     "Supplementary Figure S3. Shifted-grid spatial split-half replication and 5%–20% vascular threshold sensitivity "
     "matrix across all 11 Visium glioma patients."),
    ("FigS4_Exploratory_Drug2Cell_and_GlioNexus.png",
     "Supplementary Figure S4. Exploratory single-cell drug2cell prioritization and GlioNexus web portal overview."),
    ("FigS5_TMA_Spatial_Proteomics_CoLocalization.png",
     "Supplementary Figure S5. Whole-core 26-um tile and 1.30-um subcellular co-localization across 72 gliomas and "
     "full-marker CN1 vs. CN2 C1QB intensity sensitivity analysis (n = 46)."),
    ("FigS6_TMA_MegaPatch_Topology_and_Boundary.png",
     "Supplementary Figure S6. Spatial graph topology, CD68 Gini inequality, TMEM119+ microglia assortativity, and "
     "0–250 um CN1 radial boundary decay shell (n = 51)."),
    ("FigS7_TMA_QC_and_P0_Hardening.png",
     "Supplementary Figure S7. 7-color TMA centroid detection visual overlay verification (WHO IV Pos 59 and WHO I Pos 16), "
     "complete cohort inclusion flow (81 -> 75 table / 74 OME-TIFF -> 72 patients -> 66/64/51/47/46), and per-grade QC "
     "(IBA1+ cell count KW P = 0.860; effective tissue area P = 0.021; IBA1+ density P = 0.284)."),
    ("FigS8_Bulk_Grade_and_Survival_Validation.png",
     "Supplementary Figure S8. Bulk grade escalation (TCGA-GBMLGG, IDH/1p19q subtypes, Gravendeel GSE16011) and "
     "pan-glioma overall/disease-specific survival stratification (TCGA-GBMLGG, n = 664)."),
]

def build_docx(embed_images: bool, out_path: str):
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)

    BLACK = RGBColor(0x00, 0x00, 0x00)

    def add_heading_custom(text, size=12, before=12, after=4):
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(before)
        p.paragraph_format.space_after = Pt(after)
        p.paragraph_format.line_spacing = 1.15
        r = p.add_run(text)
        r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(size)
        r.font.color.rgb = BLACK
        return p

    def add_body(text, bold_prefix=None, size=11, after=6, italic=False, line_spacing=1.5, hanging=0.0):
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(after)
        p.paragraph_format.line_spacing = line_spacing
        if hanging > 0:
            p.paragraph_format.left_indent = Inches(hanging)
            p.paragraph_format.first_line_indent = Inches(-hanging)
        if bold_prefix:
            r0 = p.add_run(bold_prefix)
            r0.bold = True; r0.font.name = "Times New Roman"; r0.font.size = Pt(size)
            r0.font.color.rgb = BLACK
        r = p.add_run(text)
        r.italic = italic; r.font.name = "Times New Roman"; r.font.size = Pt(size)
        r.font.color.rgb = BLACK
        return p

    # Title & Authors (pure black, standard journal format)
    pt = doc.add_paragraph()
    pt.paragraph_format.space_after = Pt(8)
    pt.paragraph_format.line_spacing = 1.15
    rt = pt.add_run(TITLE)
    rt.bold = True; rt.font.name = "Times New Roman"; rt.font.size = Pt(14)
    rt.font.color.rgb = BLACK

    add_body(AUTHORS_TEXT, size=11, after=4, line_spacing=1.15)
    add_body(AFFIL_TEXT, size=10, after=12, italic=True, line_spacing=1.15)

    # Abstract
    add_heading_custom("Abstract", size=12, before=6, after=4)
    for pref, txt in ABSTRACT_ITEMS:
        add_body(txt, bold_prefix=pref, size=11, after=4, line_spacing=1.5)

    # Introduction
    add_heading_custom("Introduction", size=12, before=12, after=4)
    for para in INTRO_PARAS:
        add_body(para)

    # Methods
    add_heading_custom("Methods", size=12, before=12, after=4)
    for sub_h, sub_txt in METHODS_SECTIONS:
        add_heading_custom(sub_h, size=11, before=8, after=2)
        add_body(sub_txt)

    # Results
    add_heading_custom("Results", size=12, before=12, after=4)
    for item in RESULTS_SECTIONS:
        sub_h = item[0]
        add_heading_custom(sub_h, size=11, before=8, after=2)
        for para in item[1:]:
            add_body(para)

    # Discussion
    add_heading_custom("Discussion", size=12, before=12, after=4)
    for para in DISCUSSION_PARAS:
        add_body(para)

    # Conclusions
    add_heading_custom("Conclusions", size=12, before=12, after=4)
    add_body(CONCLUSIONS_TEXT)

    # Declarations
    add_heading_custom("Declarations", size=12, before=12, after=4)
    for dp in DECL_PARAS:
        if ":" in dp:
            pref, rest = dp.split(":", 1)
            add_body(rest.strip(), bold_prefix=pref + ": ", size=10.5, after=4, line_spacing=1.15)
        else:
            add_body(dp, size=10.5, after=4, line_spacing=1.15)

    # References
    add_heading_custom("References", size=12, before=12, after=4)
    for ref in REF_PARAS:
        add_body(ref, size=10, after=3, line_spacing=1.15, hanging=0.25)

    # Main Figures (1-8)
    doc.add_page_break()
    add_heading_custom("Figure Legends", size=12, before=4, after=6)
    for fname, cap in MAIN_FIG_SPECS:
        fpath = os.path.join(V14_FIG, fname)
        if embed_images and os.path.exists(fpath):
            p_im = doc.add_paragraph()
            p_im.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_im.paragraph_format.space_before = Pt(4)
            p_im.paragraph_format.space_after = Pt(4)
            p_im.add_run().add_picture(fpath, width=Inches(6.45))
        add_body(cap, size=10.5, after=8, line_spacing=1.15)
        if embed_images:
            doc.add_page_break()

    # Supplementary Figures (S1-S8)
    add_heading_custom("Supplementary Figure Legends", size=12, before=4, after=6)
    for fname, cap in SUPP_FIG_SPECS:
        fpath = os.path.join(FIG_DIR, fname)
        if embed_images and os.path.exists(fpath):
            p_im = doc.add_paragraph()
            p_im.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_im.paragraph_format.space_before = Pt(4)
            p_im.paragraph_format.space_after = Pt(4)
            p_im.add_run().add_picture(fpath, width=Inches(6.45))
        add_body(cap, size=10.5, after=8, line_spacing=1.15)
        if embed_images:
            doc.add_page_break()

    doc.save(out_path)
    sz_mb = os.path.getsize(out_path) / (1024 * 1024)
    print(f"Saved {out_path} ({sz_mb:.2f} MB)")

build_docx(embed_images=True,  out_path=OUT_FULL)
build_docx(embed_images=False, out_path=OUT_TXT)

# ==============================================================================
# APPEND V14 AUDIT SHEETS (Table_S8R & Table_S8S) TO Supplementary_Tables_S1_to_S8.xlsx
# ==============================================================================
df_flow = pd.read_csv(os.path.join(V14_AUD, "V14_TMA_Cohort_Flow_and_Inclusion.csv"))
df_gqc  = pd.read_csv(os.path.join(V14_AUD, "V14_TMA_Grade_Area_Density_QC.csv"))
df_drci = pd.read_csv(os.path.join(V14_AUD, "V14_Unified_DeltaR_Full_CI_FDR.csv"))

with pd.ExcelWriter(XLSX_SUP, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
    df_flow.to_excel(writer, sheet_name="Table_S8R_TMA_Cohort_Flow", index=False)
    df_gqc.to_excel(writer, sheet_name="Table_S8R2_TMA_Grade_QC", index=False)
    df_drci.to_excel(writer, sheet_name="Table_S8S_DeltaR_Full_CI_FDR", index=False)
print(f"Updated Supplementary Tables with S8R/S8R2/S8S: {XLSX_SUP} ({os.path.getsize(XLSX_SUP)/1024:.1f} KB)")

# ==============================================================================
# BUILD UPDATED COVER LETTER V14 (.md and .docx)
# ==============================================================================
cov_text = f"""Dear Editors,

We are pleased to submit our original research manuscript entitled "{TITLE}" for consideration for publication in your journal.

Tumor-associated myeloid cells (TAMs) are major constituents of the glioma microenvironment, yet bulk expression studies frequently conflate pan-myeloid infiltration with functionally distinct macrophage programs and spatial tissue architectures. In this study, we integrated exploratory tissue proteomics (n = 15), external CPTAC-GBM proteomics (n = 99), single-cell RNA sequencing (123,125 cells across 27 donors), an original 72-patient 7-color multiplex immunofluorescence (mIF) glioma tissue microarray (659,784 IBA1-positive cell detections across WHO grades I–IV), disease-stratified Visium spatial transcriptomics (11 glioma patients: 5 IDH-wildtype GBMs and 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas.

Our study establishes three tightly connected findings of broad interest to neuro-oncology and cancer immunology:
1. Compositional remodeling within C1QB-positive myeloid cells: Across 72 graded human gliomas, overall pan-myeloid C1QB coverage showed no detectable grade difference (Kruskal–Wallis P = 0.973), whereas CD68+ (8.4% to 28.7%, P = 0.0081), CD14+ (to 52.5%, P = 0.0320), and quadruple-positive CD14+CD68+C1QB+ macrophage proportions (4.0% to 25.9%, P = 0.0023) expanded sharply in WHO III–IV gliomas.
2. Non-random spatial organization validated by leave-C1QB-out and abundance-matched null modeling: Using strict leave-C1QB-out, leave-self-out 35-um neighborhood clustering (defined solely by CD14, CD68, and TMEM119), single-cell C1QB protein intensity remained 22.9% higher inside macrophage-enriched niches than paired resident microglia niches (n = 47, P = 6.82e-06; DAPI control P = 0.220). Per-patient abundance-matched random-labelling null models (200 permutations/core, n = 66) demonstrated that TAM aggregation exceeded random expectations across all grades (median Z_spatial = +6.32, P = 2.79e-09) without a detectable grade difference in standardized aggregation (KW P = 0.563), showing that larger WHO IV connected TAM aggregates (15-fold expansion) reflect baseline homotypic clustering amplified by TAM abundance.
3. Scale-dependent complement versus scavenger associations with mesenchymal remodeling: Unified cross-scale contrasts (Delta r = r[Complement] - r[CD163/SPP1] with 95% CIs and BH-FDR) shifted from positive locally in stratified Visium sections (+0.047 to +0.170 across both IDH-wildtype GBM and IDH-mutant gliomas) to uniformly negative in TCGA-GBM, CPTAC-GBM, and 3-covariate longitudinal GLASS recurrence (-0.218 to -0.688), whereas a broader 20-gene scavenger signature remained stronger across both scales.

All authors have approved the manuscript, declare no conflicts of interest, and confirm that this work is original and not under consideration elsewhere. All harmonized single-cell, spatial, and proteomic resources are openly accessible via GlioNexus (https://glionexus.me/).

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
On behalf of all co-authors
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
with open(COV_MD, "w", encoding="utf-8") as f:
    f.write(cov_text)

cdoc = Document()
for sec in cdoc.sections:
    sec.top_margin = Inches(1.0); sec.bottom_margin = Inches(1.0)
    sec.left_margin = Inches(1.0); sec.right_margin = Inches(1.0)
for block in cov_text.strip().split("\n\n"):
    p = cdoc.add_paragraph()
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.line_spacing = 1.15
    r = p.add_run(block)
    r.font.name = "Times New Roman"; r.font.size = Pt(11)
cdoc.save(COV_DOCX)
print("Saved V14 Cover Letter:", COV_DOCX)
