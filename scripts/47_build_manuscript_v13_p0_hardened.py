#!/usr/bin/env python3
"""
47_build_manuscript_v13_p0_hardened.py
Build the V13 Peer-Review-Hardened Manuscript (Full with 300-DPI Figs 1-8 & S1-S7 + TextOnly)
and append P0 Hardening audit tables (S8M-S8Q) to Supplementary_Tables_S1_to_S8.xlsx.

Implements ALL P0/P1 peer-review hardening upgrades:
  - P0-1: Corrects GSE237183 to 11 glioma patients (5 IDH-wildtype GBM + 6 IDH-mutant gliomas)
          with 3-stratum reporting (All 11 / Pure GBM 5 / IDH-mut 6; 5/5 positive in pure GBM).
  - P0-2: Integrates Leave-C1QB-out & Leave-self-out CN validation (n=47, +22.9%, 37/47, P=6.82e-06; DAPI P=0.220).
  - P0-3: Integrates per-patient abundance-matched Random Labelling spatial null model (n=66, median Z=+6.32,
          51/66 Z>2, P=2.79e-09; conserved 2.23-3.14x intrinsic clustering across grades KW P=0.563) and
          separate one-sample PCF tests vs 1.0 (homotypic 2.31x P=3.53e-12; heterotypic 0.81x P=1.11e-05).
  - P0-4: Integrates unified 5-cohort Complement minus Scavenger Delta-r matrix across scales.
  - P0-5: Adds complete Spatial Proteomics Methods (segmentation, denominators, Leave-C1QB-out, null models,
          Karimi IMC reanalysis), TMA QC (KW P=0.860), and Supplementary Figure S7.
  - P1-7: Systematically replaces overclaiming biological phrasing with rigorous observational language,
          elevates 72-patient 7-color TMA discovery in Title & Abstract, and labels Polarity Index exploratory.
"""

import os
import importlib.util
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MAN_DIR  = os.path.join(BASE_DIR, "manuscript")
MEGA_DIR = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")
P0_DIR   = os.path.join(BASE_DIR, "results", "13_peer_review_audit", "v13_p0_hardening")
PKG_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\Glioma_Complement_Myeloid_MES_2026"

spec = importlib.util.spec_from_file_location("m12", os.path.join(BASE_DIR, "scripts", "29_build_manuscript_v12_final_locked.py"))
m12 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m12)

MEGA_PATHS = {
    "Fig1": os.path.join(MEGA_DIR, "Fig1_Nature_Mega.png"),
    "Fig2": os.path.join(MEGA_DIR, "Fig2_Nature_Mega.png"),
    "Fig3": os.path.join(MEGA_DIR, "Fig3_Nature_Mega.png"),
    "Fig4": os.path.join(MEGA_DIR, "Fig4_Nature_Mega.png"),
    "Fig5": os.path.join(MEGA_DIR, "Fig5_Nature_Mega.png"),
    "Fig6": os.path.join(MEGA_DIR, "Fig6_Nature_Mega.png"),
    "Fig7": os.path.join(MEGA_DIR, "Fig7_Nature_Mega.png"),
    "Fig8": os.path.join(MEGA_DIR, "Fig8_Nature_Mega.png"),
    "FigS1": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Paired_4Patients_Combined.png"),
    "FigS2": os.path.join(MEGA_DIR, "FigS2_Origin_Shift_and_GBM_Polarity.png"),
    "FigS3": os.path.join(MEGA_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png"),
    "FigS4": os.path.join(MEGA_DIR, "FigS4_Exploratory_drug2cell.png"),
    "FigS5": os.path.join(MEGA_DIR, "FigS5_TMA_Spatial_Proteomics_Segregation.png"),
    "FigS6": os.path.join(MEGA_DIR, "FigS6_TMA_MegaPatch_Coalescence_and_BoundaryShells.png"),
    "FigS7": os.path.join(MEGA_DIR, "FigS7_TMA_QC_and_P0_Hardening.png"),
}

# Build base text document from V12, then upgrade systematically to V13
tmp_base = os.path.join(MAN_DIR, "_tmp_v13_base.docx")
m12.build_v12(tmp_base, include_images=False)
doc = Document(tmp_base)

# 1. Strip old Main/Supplementary figure blocks at end so we can append clean V13 Fig 1-8 + S1-S7
cut_idx = None
for i, p in enumerate(doc.paragraphs):
    if p.text.strip().startswith("Main Figures"):
        cut_idx = i
        break
if cut_idx is not None:
    for p in list(doc.paragraphs[cut_idx:]):
        p._element.getparent().remove(p._element)

# 2. Upgrade Title (paragraph 0) to Reviewer-recommended title
p0 = doc.paragraphs[0]
for r in p0.runs:
    r.text = ""
p0.runs[0].text = "Spatial Organization of C1QB-Positive Myeloid States and Their Association with Mesenchymal Remodeling in Glioma"

# 3. Upgrade Abstract paragraphs (Background, Methods, Results, Conclusions)
NEW_ABS = {
    "Background: ": (
        "Tumor-associated myeloid cells exhibit pronounced heterogeneity in human gliomas, yet the relationship between "
        "complement-associated myeloid states, spatial tissue organization, and mesenchymal remodeling remains incompletely defined."
    ),
    "Methods: ": (
        "We integrated exploratory in-house iTRAQ and external CPTAC-GBM proteomics (n = 99), single-cell transcriptomes "
        "(123,125 cells), dual-center Visium spatial transcriptomics across 11 glioma patients (5 IDH-wildtype GBM and 6 "
        "IDH-mutant gliomas; 15 sections, 29,786 spots), 39 paired primary–recurrent GLASS gliomas, a pembrolizumab-treated "
        "cohort (GSE121810, n = 29), multicohort bulk data (1,113 profiles; 914 unique survival patients), in-house 7-color "
        "tissue microarray multiplex immunofluorescence (TMA mIF; 72 gliomas, 659,784 segmented IBA1-positive cells), and "
        "external imaging mass cytometry (IMC; 106 GBM patients, 616,561 cells)."
    ),
    "Results: ": (
        "Proteomic and single-cell analyses prioritized C1QB as a broadly expressed myeloid marker (CPTAC protein–mRNA "
        "r = 0.722, P = 3.23e-17) encompassing transcriptionally distinct myeloid states. Across 72 gliomas profiled by "
        "7-color TMA mIF, higher-grade tumors exhibited marked expansion of CD68-positive (P = 0.0081) and CD14-positive "
        "(P = 0.0320) cells and CD14+CD68+C1QB+ macrophage neighborhoods (CN1: 0.5% to 19.6%, P = 0.0012) within the "
        "C1QB-positive myeloid compartment without a detectable grade-associated difference in overall myeloid C1QB coverage "
        "(P = 0.973). Leave-C1QB-out, leave-self-out neighborhood clustering confirmed higher single-cell C1QB intensity "
        "inside CD14+CD68+ neighborhoods (+22.9%, 37/47 patients, P = 6.82e-06; DAPI P = 0.220), and per-patient random-"
        "labelling null models confirmed spatial TAM self-aggregation exceeding abundance expectation (median Z = +6.32, "
        "P = 2.79e-09; 0–25 um homotypic 2.31x, P = 3.53e-12; heterotypic TAM–microglia 0.81x, P = 1.11e-05). External IMC "
        "supported perivascular enrichment of CD163-positive macrophages around CD31-positive endothelium (-5.41 um vs. "
        "P2RY12-positive microglia, P = 0.0078). Spatially, pan-myeloid-adjusted complement–MES1 coupling was consistent "
        "across all 5 IDH-wildtype GBM and 6 IDH-mutant patients (11/11 positive for C1Q 3-gene, Complement 4-gene, and "
        "MP3), whereas longitudinal GLASS changes correlated most strongly with scavenger-associated programs (partial "
        "r = 0.590, FDR = 0.0016). Captured myeloid cells accounted for 96.5% of raw UMI HAVCR2 transcripts in GBM."
    ),
    "Conclusions: ": (
        "Higher-grade gliomas undergo compositional and spatial reorganization within the C1QB-positive myeloid compartment, "
        "and complement- versus scavenger-associated myeloid programs show distinct scale-dependent associations with "
        "mesenchymal remodeling. Harmonized resources are accessible via GlioNexus (https://glionexus.me/)."
    ),
}

for p in doc.paragraphs:
    if len(p.runs) >= 2 and p.runs[0].bold and p.runs[0].text in NEW_ABS:
        p.runs[1].text = NEW_ABS[p.runs[0].text]
        for r in p.runs[2:]:
            r.text = ""

# 4. Systematic V13 text & phrasing hardening replacements across body paragraphs
TEXT_REPLACEMENTS = [
    # Figure cross-reference alignment
    ("Fig. 6A–B", "Fig. 1G–H"),
    ("Fig. 6C", "Fig. 1I"),
    ("Fig. 6D and Fig. S8A", "Fig. 6A and Fig. 3G"),
    ("Fig. 6E", "Fig. 6B"),
    ("Fig. 6F", "Fig. 6C"),
    ("Fig. S1", "Fig. 2F–H"),
    ("Fig. S2–S3", "Fig. 5G–H and Fig. S1"),
    ("Fig. S5–S6", "Fig. 4E–G and Fig. S4"),
    ("Fig. S7", "Fig. 6D–I"),
    ("Fig. S8A–B", "Fig. 3G–H"),
    ("Fig. S8A", "Fig. 3G"),
    ("Fig. S8B", "Fig. 3H"),
    ("Fig. S8C", "Fig. 3I"),
    ("Fig. S8D", "Fig. 3J"),
    # P0-1: GSE237183 disease classification correction
    ("11 independent GBM patients", "11 independent glioma patients (5 IDH-wildtype GBM and 6 IDH-mutant gliomas)"),
    ("11 Independent GBM Patients", "11 Independent Glioma Patients (IDH-wt GBM & IDH-mut)"),
    ("11 GBM patients", "11 glioma patients (5 IDH-wildtype GBM and 6 IDH-mutant gliomas)"),
    ("across 11 independent GBM", "across 11 independent glioma"),
    # P1-7: Conservative biological phrasing (avoid overclaiming)
    ("monocyte-derived CD14-positive", "CD14-positive myeloid"),
    ("Monocyte-derived CD14-positive", "CD14-positive myeloid"),
    ("monocyte-derived CD14+", "CD14+"),
    ("phagocytic CD68-positive TAMs", "CD68-positive TAMs"),
    ("Phagocytic CD68-positive TAMs", "CD68-positive TAMs"),
    ("phagocytic CD68+", "CD68+"),
    ("CD14+CD68+C1QB+ monocyte-derived phagocytic TAMs", "CD14+CD68+C1QB+ TAMs"),
    ("CN1 monocyte-derived TAM niches", "CN1 CD14+CD68+C1QB+ TAM niches"),
    ("active heterotypic exclusion", "reduced heterotypic spatial co-occurrence"),
    ("Active heterotypic exclusion", "Reduced heterotypic spatial co-occurrence"),
    ("lineage takeover", "a shift in lineage-associated transcriptional profiles"),
    ("Lineage takeover", "A shift in lineage-associated transcriptional profiles"),
    ("stable pan-myeloid C1QB coverage", "no detectable grade-associated difference in pan-myeloid C1QB coverage"),
    ("flat TMEM119-positive resident microglia share", "no significant grade-associated difference in the TMEM119-positive fraction"),
    ("dramatic TAM mega-patch coalescence", "larger connected TAM aggregates"),
    ("unlocked significant survival stratification", "was associated with overall survival in exploratory analyses"),
    ("confirmed physical perivascular enrichment of C1QB TAMs", "supported perivascular enrichment of CD163-positive macrophages"),
    ("confirmed physical perivascular enrichment of CD163+ monocyte-derived BMDMs", "supported physical perivascular enrichment of CD163+ macrophages"),
]

for p in doc.paragraphs:
    txt = p.text
    changed = False
    for old, new in TEXT_REPLACEMENTS:
        if old in txt:
            txt = txt.replace(old, new)
            changed = True
    if changed:
        if len(p.runs) >= 2 and p.runs[0].bold:
            pref = p.runs[0].text
            rest = txt[len(pref):] if txt.startswith(pref) else txt
            p.runs[0].text = pref
            p.runs[1].text = rest
            for r in p.runs[2:]:
                r.text = ""
        elif len(p.runs) >= 1:
            p.runs[0].text = txt
            for r in p.runs[1:]:
                r.text = ""

# 5. Insert dedicated V13 P0 Hardening subsections right before "3. Results" (Methods 2.8) and before "4. Discussion" (Results 3.6)
def insert_para_before(ref_para, text, bold=False, heading_level=None):
    new_p = ref_para.insert_paragraph_before()
    if heading_level == 2:
        new_p.paragraph_format.space_before = Pt(10)
        new_p.paragraph_format.space_after = Pt(4)
        r = new_p.add_run(text)
        r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(12)
        r.font.color.rgb = RGBColor(0x1E, 0x3A, 0x5F)
    else:
        new_p.paragraph_format.space_after = Pt(6)
        new_p.paragraph_format.line_spacing = 1.15
        r = new_p.add_run(text)
        r.bold = bold; r.font.name = "Times New Roman"; r.font.size = Pt(10.5)
    return new_p

for p in list(doc.paragraphs):
    t = p.text.strip()
    if t.startswith("3. Results"):
        insert_para_before(
            p,
            "2.8 Single-Cell TMA Proteomics, Leave-C1QB-Out Neighborhoods, Spatial Null Models, and External IMC Reanalysis",
            heading_level=2,
        )
        insert_para_before(
            p,
            "Whole-slide 7-color TMA OME-TIFF images (0.325 um/px; 74 tumor cores from 72 independent graded glioma patients "
            "after excluding 6 non-graded cores and merging duplicate cores per patient) were analyzed at pyramid level 2 "
            "(1.30 um/px) within single-core DAPI tissue masks. Individual IBA1-positive myeloid centroids (n = 659,784 cells; "
            "median 8,325 cells/patient; Kruskal–Wallis across WHO I–IV P = 0.860, excluding cellularity bias; Fig. S7A; Supplementary Table S8Q) were "
            "detected by Gaussian-smoothed local maxima (sigma = 1.6 px, minimum separation 6.5 um), extracting local 6.5 x 6.5 um "
            "channel intensities (DAPI, IBA1, TMEM119, C1QB, CD68, CD14). All reported tissue proportions used explicit denominators: "
            "overall C1QB coverage = C1QB+IBA1+/IBA1+; CD68+, CD14+, and TMEM119+ shares = marker+C1QB+IBA1+/C1QB+IBA1+; "
            "quadruple-positive TAM share = CD14+CD68+C1QB+IBA1+/IBA1+; CN1 niche share = CN1 cells/all segmented IBA1+ cells; "
            "and mega-patch share = TAMs in >=15-cell 40-um connected components/all TAMs. To eliminate circularity in testing "
            "niche-level C1QB enrichment, we performed a strict leave-C1QB-out, leave-self-out sensitivity analysis in which cell "
            "phenotypes and 35-um neighborhood composition vectors (excluding the center cell itself) were constructed using only "
            "{CD14, CD68, TMEM119}, clustered via MiniBatchKMeans (k = 4), and evaluated for within-patient paired single-cell "
            "C1QB intensity (Wilcoxon signed-rank test, with DAPI intensity as a negative control). To separate genuine spatial "
            "self-organization from TAM abundance effects, we ran per-patient abundance-matched random-labelling null models "
            "(200 permutations/core fixing exact cell coordinates and TAM counts) to compute standardized spatial Z-scores "
            "(Z_spatial = [T_obs - mu_null]/sigma_null) for 40-um maximum connected TAM island size and mega-patch share, "
            "alongside separate one-sample Wilcoxon tests of 0–25 um homotypic TAM–TAM and heterotypic TAM–microglia pair "
            "enrichment ratios against random expectation (1.0). External single-cell spatial proteomics validation reanalyzed "
            "publicly available Karimi et al. (Nature 2023) primary IDH-wildtype GBM IMC data (106 patients, 192 cores, 616,561 "
            "cells) using DNA, CD31, CD163, and P2RY12 masks to quantify patient-level paired median distances to the nearest "
            "CD31-positive endothelial cell and 0–120+ um distance-bin gradients."
        )
    elif t.startswith("4. Discussion"):
        insert_para_before(
            p,
            "3.6 Stratified Spatial Re-Audit, Leave-C1QB-Out Neighborhood Validation, Abundance-Matched Null Models, and Unified Cross-Scale Contrasts",
            heading_level=2,
        )
        insert_para_before(
            p,
            "To ensure strict disease-type transparency in GSE237183, we stratified the 11 Visium patients into 5 pure "
            "IDH-wildtype GBM patients (ZH881, ZH916, ZH1007, ZH1019, MGH258; 9 sections) and 6 IDH-mutant glioma patients "
            "(BWH23, BWH24, BWH25, BWH28, BWH35, MGH259; 6 sections; Supplementary Table S8M). Pan-myeloid-adjusted spatial "
            "coupling with MES1 remained 100% directionally concordant within pure IDH-wildtype GBM (5/5 positive, exact "
            "two-sided sign-flip P = 0.0625, the theoretical minimum for n = 5) and IDH-mutant gliomas (6/6 positive, "
            "P = 0.0313) for C1Q 3-gene (GBM mean r = +0.160 vs. IDH-mut +0.185, Mann–Whitney P = 0.662), Complement 4-gene "
            "(+0.175 vs. +0.208, P = 0.931), MP3 (+0.198 vs. +0.378), and CD163/SPP1-excluded TAM-7 (+0.158, 5/5 in GBM vs. "
            "+0.262, 5/6 in IDH-mut, P = 0.247). Perivascular enrichment (top-10% vascular landmarks) was likewise preserved "
            "within pure IDH-wildtype GBM for Complement 4-gene (mean r = -0.202, 4/5 negative) and MP3-clean (-0.187, 4/5). "
            "Across a unified cross-scale contrast matrix (Delta r = r[Complement] - r[CD163/SPP1]; Fig. S7D; Table S8P), all "
            "five complement-associated definitions (C1Q 3-gene, Complement 4-gene, TAM-7, MP3, Curated Complement) showed "
            "positive Delta r at the local Visium spatial scale across all three strata (All 11: +0.047 to +0.170; pure GBM 5: "
            "+0.064 to +0.137; IDH-mut 6: +0.031 to +0.224) but uniformly negative Delta r across bulk and longitudinal cohorts "
            "(TCGA-GBM: -0.134 to -0.688; CPTAC-GBM: -0.140 to -0.424; GLASS 3-cov: -0.246 to -0.592; scRNA pseudobulk: "
            "-0.279 to -0.879). By contrast, the broader 20-gene curated scavenger signature remained stronger across both spatial "
            "and longitudinal scales, refining our model to a partially overlapping complement–scavenger myeloid continuum."
        )
        insert_para_before(
            p,
            "In our 72-patient 7-color TMA cohort, leave-C1QB-out, leave-self-out neighborhood clustering (excluding C1QB from "
            "both cell phenotyping and 35-um neighborhood clustering, and excluding the center cell itself) confirmed that "
            "single-cell C1QB protein intensity remained significantly elevated inside CD14+CD68+ TAM neighborhoods (CN1_noC1QB) "
            "compared with paired TMEM119+ microglia neighborhoods (CN2_noC1QB) within the same tumor core (median 9.09 vs. "
            "7.40 a.u., +22.9%, 37/47 paired patients CN1 > CN2, paired Wilcoxon P = 6.82e-06; DAPI cellularity control "
            "P = 0.220, NS; Fig. S7B; Table S8N), ruling out circularity. Furthermore, per-patient random-labelling spatial null "
            "models (200 permutations/core fixing exact coordinates and TAM counts across n = 66 patients; Fig. S7C; Table S8O) "
            "demonstrated that observed maximum 40-um TAM island sizes exceeded abundance-matched random expectations by a median "
            "Z_spatial of +6.32 (IQR 2.12–10.03; 51/66 patients Z > 2; one-sample Wilcoxon P = 2.79e-09; 2.23x–3.14x over null "
            "across all WHO grades; excess mega-patch share P = 3.11e-08). Notably, abundance-normalized Z_spatial did not differ "
            "significantly across grades (Kruskal–Wallis P = 0.563), indicating that intrinsic homotypic TAM self-clustering is "
            "conserved across grades and combines with 6.5-fold TAM expansion in WHO IV GBM to generate larger contiguous TAM "
            "aggregates. Direct one-sample Wilcoxon tests of 0–25 um pair enrichment ratios against random expectation (1.0) "
            "independently confirmed both short-range homotypic TAM–TAM enrichment (median 2.31x, P = 3.53e-12) and reduced "
            "heterotypic TAM–microglia spatial co-occurrence (median 0.81x, P = 1.11e-05; n = 64 patients). In exploratory "
            "survival sensitivity analyses within pure grade IV GBM, monocyte-scavenger minus core-complement polarity scores "
            "(Fig. S2C) showed nominal association with overall survival (pooled n = 249, HR = 1.23, P = 0.0060), whereas "
            "absolute C1QB-associated TAM abundance remained prognostically neutral (HR = 1.06, P = 0.320), supporting a primary "
            "role in microenvironmental spatial organization rather than standalone GBM prognostication."
        )

def append_v13_figures(target_doc, include_images=True):
    fp = MEGA_PATHS if include_images else {}
    target_doc.add_page_break()
    m12.add_heading_1(target_doc, "Main Figures (Figures 1–8)")

    m12.add_figure_block(
        target_doc, fp, "Fig1",
        "Figure 1. Multi-omic study architecture, exploratory iTRAQ proteomics prioritization, and external CPTAC-GBM replication (A–J). ",
        "(A–B) Study design (in-house proteomic discovery, public multi-omic/spatial dissection, and dual-cohort spatial proteomics validation) and complete cohort inventory. (C) WHO I–IV vs. normal iTRAQ log2FC heatmap across complement, myeloid/immune, and neuronal protein modules. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442; bubble size = gene count, label = fold enrichment). (E–F) Four-tier prioritization funnel converging on seven myeloid-enriched candidates led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753). (G–J) External CPTAC-GBM LC-MS/MS proteomics (n = 99): protein–mRNA concordance (C1QB r = 0.722, P = 3.23e-17), 19-protein Complement–Myeloid–MES1 co-variation module, C1QB vs. MES1/AC protein coupling (MES1 r = 0.559, P = 1.84e-09), and multi-axis protein correlation profile across all Neftel malignant states and glucocorticoid-response proteins.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig2",
        "Figure 2. Three-cohort single-cell atlas (123,125 cells), myeloid subclustering (59,103 cells), and upstream transcription factor regulons (A–H). ",
        "(A–D) Global UMAP across six major lineages, C1QB expression density, C1Q score, and nine canonical lineage markers. (E) Myeloid UMAP and marker dot plot resolving 14 states and GBM expansion of C1QB_high myeloid cells. (F–H) Upstream CollecTRI transcription factor activities (682 TFs via decoupler ULM): top TFs correlated with MP1_Complement_APC, Z-scored regulon activity heatmap across 12 myeloid states contrasting IRF5/CEBPD/NFKB/SPI1/MAF/MAFB in C1QB+ TAMs against IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes, and single-cell UMAP projections of IRF5, PITX3, SPI1, and MAF.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig3",
        "Figure 3. Consensus NMF myeloid programs, glucocorticoid confounding, cross-cohort decomposition, nested OLS models, and GBM HAVCR2 origin (A–J). ",
        "(A–C) Consensus NMF (K = 8, cosine stability = 0.9999), subtype usage heatmap, and MP1 UMAP with C1QA/B/C-removal sensitivity (r = 0.987, P < 1e-16). (D–F) Inter-program correlations, donor-level glucocorticoid check (n = 27, P = 0.392), and TCGA-GBMLGG variance partitioning (n = 628, GC VIF = 1.114): Tumor+MES1+Hypoxia 63.4% vs. GC proxy 0.45% unique Delta R2. (G) Unified five-cohort pan-myeloid-adjusted Spearman r matrix across all 12 myeloid signatures in TCGA-GBM (n = 121), CPTAC-GBM proteomics (n = 99), scRNA myeloid pseudobulk (n = 23, MES2), Visium spatial transcriptomics (11 glioma patients: 5 IDH-wildtype GBM + 6 IDH-mutant gliomas; all 12/12 FDR <= 0.0244), and GLASS longitudinal deltas (n = 39 pairs, 3-covariate adjusted). (H) Nested OLS incremental Delta R2 (%) for MES1 adding C1QB, Complement 4-gene, or MP3 on top of PanMyeloid + CD163 + SPP1 in TCGA-GBM (n = 121) and TCGA-GBMLGG (n = 628). (I) Overlap-excluded Spearman correlations (0 shared genes) against curated complement- and scavenger-associated signatures adapted from Miller et al. [24]. (J) Stage-stratified share of captured intratumoral HAVCR2 transcripts attributable to myeloid and T/NK cells using both summed raw UMI counts (96.5% myeloid in GBM) and log-normalized expression (94.6%).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig4",
        "Figure 4. Malignant glioma Neftel state coupling and five-algorithm LIANA tumor microenvironment crosstalk (A–G). ",
        "(A) Horizontal raincloud of Chr7+/Chr10- CNV proxy vs. diploid reference (P < 2.2e-16). (B) Neftel 2D butterfly plot with 2D KDE contours across 53,169 malignant cells. (C) Smooth alluvial state transitions across LGG -> ndGBM -> rGBM. (D) Donor-level coupling across 23 independent tumors linking C1QB+ TAM proportion to mean MES2 score (r = 0.658, FDR = 0.0052; MES1 r = 0.586, FDR = 0.0078; OPC r = -0.548, FDR = 0.0114). (E–G) Five-algorithm LIANA consensus TME crosstalk network (19,981 GBM cells): intercellular interaction matrix across 13 TME lineages, outgoing signaling axes from C1QB+ TAMs (including C1QB->C1QBP/LRP1, SPP1->CD44), and incoming signals recruiting/polarizing C1QB+ TAMs (APP->CD74, S100A8/A9).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig5",
        "Figure 5. Dual-center spatial niches (15 slices, 11 glioma patients: 5 IDH-wildtype GBM + 6 IDH-mutant gliomas), distance gradients, MISTy modeling, paired regional quantification, and SpaTrack ordering (A–J). ",
        "(A) Dual-center spatial coupling across Zurich (8 slices / 4 IDH-wildtype GBM patients) and BWH/MGH (7 slices: 1 IDH-wildtype GBM + 6 IDH-mutant glioma patients; all 12/12 signatures BH-FDR <= 0.0244 across all 11 patients; 5/5 positive in pure IDH-wildtype GBM for C1Q 3g, Comp 4g, MP3, and TAM-7). (B–C) Five multicellular niches and zh881t1 spatial map. (D–E) 0–700 um GAM distance gradients relative to transcriptionally inferred vascular and hypoxic regions. (F) MISTy 5-fold spatial-block CV predicting TAM_C1QB_total (RF Delta R2 = +0.034; Ridge Delta R2 = +0.091) and view-level predictor importance. (G–H) Paired Zurich Core-vs-Edge regional shifts (homeostatic microglia decreased in 4/4 patients, paired t-test P = 0.029) and local proximity L–R signaling (<=130 um). (I–J) SpaTrack spatial optimal-transport vector fields, least-action paths, GAM curves across three GBM cores, and three-wave transcriptional gradient heatmap.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig6",
        "Figure 6. GLASS longitudinal co-variation, GSE121810 anti-PD-1 cohort, and multi-cohort clinical survival analyses (A–I). ",
        "(A) GLASS matched primary-to-recurrent longitudinal co-variation (n = 39 pairs: Delta MES1 raw r = 0.727, P = 1.60e-07, 3-cov FDR = 0.0025; Delta HAVCR2 raw r = 0.841, P = 2.07e-11, 3-cov FDR = 0.0029). (B) GSE121810 covariate-adjusted partial Spearman correlations (df = 25) confirming association with myeloid-associated HAVCR2 (0.816, 3-cov FDR = 0.0005), CD74-excluded MHC-II (0.554), PD-L2 (0.546), and MES1 (0.455) but not HAVCR2-excluded T-cell exhaustion (0.046). (C) Multi-cohort survival meta-analysis across 914 unique patients (pooled grade IV GBM n = 329, HR = 1.06, P = 0.320). (D–I) Pan-glioma WHO grade and IDH/1p19q escalation (TCGA-GBMLGG n = 664, Gravendeel GSE16011 n = 284), median-split OS/DSS Kaplan–Meier curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig7",
        "Figure 7. Seven-color tissue microarray multiplex immunofluorescence validation across 72 human gliomas (A–G). ",
        "(A) Representative 7-color TMA mIF fields (WHO I Pos7, WHO II Pos18, WHO III Pos46, WHO IV Pos61) rendered directly from the whole-slide OME-TIFF (0.325 um/px) using uniform global per-channel intensity scaling across all grades: Merge (50 um scale bar with dashed ROI), high-magnification Zoom (20 um scale bar), and single-channel IBA1 (cyan), C1QB (gold), CD68 (magenta), and CD14 (green). (B–E) Patient-level quantification across 72 independent gliomas (WHO I: n = 16, II: n = 18, III: n = 19, IV: n = 19) showing significant grade-associated escalation in CD68+ proportion among C1QB+IBA1+ myeloid cells (Kruskal–Wallis P = 0.0081, Spearman rho = +0.39, P = 6.8e-04; WHO IV vs. I P = 0.0018), CD68+C1QB+IBA1+ tissue density (Kruskal–Wallis P = 0.0359, rho = +0.32, P = 0.0056), CD14+ proportion among C1QB+IBA1+ cells (Kruskal–Wallis P = 0.0320, rho = +0.30, P = 0.0116; WHO IV vs. I P = 0.0077), and CD14+C1QB+IBA1+ tissue density (rho = +0.24, P = 0.0459; WHO IV vs. I P = 0.0488). (F–G) No detectable grade-associated difference in TMEM119+ fraction (P = 0.765) or overall pan-myeloid C1QB+IBA1+/IBA1+ coverage (P = 0.973), indicating compositional remodeling within the C1QB+IBA1+ myeloid compartment in higher-grade gliomas. Harmonized interactive resources are available via GlioNexus (https://glionexus.me/).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig8",
        "Figure 8. Dual-cohort human glioma spatial proteomics validation across 178 patients: 72-patient in-house TMA single-cell cellular neighborhoods (659,784 IBA1+ cells) and 106-patient external IMC perivascular CD31+ gradients (616,561 cells) (A–G). ",
        "(A) Single-cell 35-um cellular neighborhood (CN1–CN4) spatial map of a representative full-width WHO IV GBM core (Pos 68, 202422149A1; scale bar 500 um) illustrating spatially segregated CN1 (CD14+CD68+C1QB+ TAM niche, red) and CN2 (TMEM119+ microglia niche, purple) domains. (B) Quadruple-positive CD14+CD68+C1QB+ TAM fraction among IBA1+ myeloid cells across 72 glioma patients (WHO I 4.0% to WHO IV 25.9%; Kruskal–Wallis P = 0.0023, Spearman rho = +0.43, P = 1.4e-04; IV vs. I P = 0.0004). (C) Patient-level expansion of CN1 (CD14+CD68+C1QB+ TAM niche) from WHO I (0.5%) to WHO IV GBM (19.6%; 39-fold; Kruskal–Wallis P = 0.0012, rho = +0.47, P = 2.8e-05; IV vs. I P = 0.0002). (D) 0–150 um physical-distance spatial pair enrichment curves across 64 patients (>=25 TAMs and >=25 microglia; medians and 95% bootstrap CIs) demonstrating short-range homotypic TAM–TAM self-clustering (0–25 um: 2.31x, one-sample vs. 1.0 P = 3.53e-12) versus reduced heterotypic spatial co-occurrence with TMEM119+ microglia (0–25 um: 0.81x, one-sample vs. 1.0 P = 1.11e-05; paired Wilcoxon P = 2.07e-11). (E) Representative non-overlapping external Karimi et al. (Nature 2023) IMC GBM cores (Glioma_042C1 and Glioma_041C2; full cores 200-um and zoomed insets 50-um scale bars) displaying DNA (blue), CD31 endothelium (cyan), CD163+ macrophages (magenta), and P2RY12+ microglia (green). (F) Patient-level paired median distance to nearest CD31+ endothelial cell supporting perivascular enrichment of CD163+ macrophages relative to P2RY12+ microglia (-5.41 um, P = 0.0078, n = 104) and tumor cells (-13.18 um, P = 3.27e-09, n = 106). (G) Reciprocal CD31+ distance-bin gradients (0–15 to >=120 um) of BMDM share (84.2% to 72.8%) and P2RY12 protein coverage (13.5% to 20.9%).",
        width_in=6.4,
    )

    target_doc.add_page_break()
    m12.add_heading_1(target_doc, "Supplementary Figures (Figures S1–S7)")
    m12.add_figure_block(
        target_doc, fp, "FigS1",
        "Supplementary Figure S1. Pixel-aligned paired Core-vs-Edge Visium spatial atlas across all four Zurich IDH-wildtype GBM patients (8 slices). ",
        "Moran's I spatial clustering of C1QB alongside full-mode RCTD TAM_C1QB_total and Mg_Homeostatic spatial weights across paired Core and Infiltrative Edge sections of zh881, zh916, zh1007, and zh1019.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS2",
        "Supplementary Figure S2. Shifts in lineage-associated transcriptional profiles of C1QB_high myeloid cells and exploratory polarity survival stratification within pure grade IV GBM (A–C). ",
        "(A) Lineage-associated transcriptional composition of C1QB_high myeloid cells shifting from brain-resident microglia signatures in Normal (90.5%) and LGG (93.3%) to monocyte/THBS1+ MDSC profiles in ndGBM (62.4%) and rGBM (74.0%). (B) Resident microglia versus monocyte/THBS1+ MDSC profile landscape across all 14 myeloid subclusters (59,103 cells), colored by mean SPP1/CD163 expression. (C) Exploratory hazard ratio forest plot showing that monocyte-scavenger minus core-complement polarity scores were nominally associated with overall survival in pure WHO IV GBM (CPTAC-GBM proteomics HR = 1.41, P = 0.0176; pooled pure GBM n = 249, HR = 1.23, P = 0.0060), compared with prognostically neutral absolute C1QB+ TAM abundance (HR = 1.06, P = 0.320).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS3",
        "Supplementary Figure S3. Shifted-grid split-half spatial autocorrelation control, vascular threshold sensitivity matrix, and direct cross-scale paired contrasts (A–C). ",
        "(A) Out-of-spot shifted-grid split-half validation (5-spot spatial grid shifted 48 times across 11 glioma patients: 5 IDH-wildtype GBM + 6 IDH-mutant gliomas) overlaid on the exact 2^11 = 2,048 patient-level sign-flip permutation null (MP3-clean: mean r = 0.297, 10/11 positive, exact P = 0.0029; TAM-7: mean r = 0.229, 9/11 positive, exact P = 0.0059). (B) Vascular landmark threshold sensitivity matrix across top 5%, 10%, 15%, and 20% vascular cutoffs for five myeloid signatures across 11 glioma patients (all 20 cells consistently negative). (C) Direct paired differences (Delta r with 95% patient-bootstrap CIs) contrasting complement–APC vs. CD163/SPP1 scavenger modules across Visium spatial (MP3 vs. CD163/SPP1: +0.170, P = 0.0186) and GLASS longitudinal (CD163/SPP1 vs. Complement 4g: +0.533, P = 0.011) scales.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS4",
        "Supplementary Figure S4. Exploratory single-cell drug2cell ChEMBL prioritization across C1QB+ myeloid states (A–C). ",
        "(A) Volcano ranking across 2,158 ChEMBL compounds comparing C1QB_high versus C1QB_low myeloid cells. (B) Top-20 compound activity heatmap across 14 myeloid subtypes. (C) Single-cell UMAP activity projections of pegcetacoplan (C3), pexidartinib (CSF1R/KIT), temsirolimus (mTOR), and alpidem (TSPO); hypothesis-generating computational predictions requiring experimental validation.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS5",
        "Supplementary Figure S5. Whole-core 7-color mIF spatial architecture, single-cell phenotype loupes, numbered high-resolution niche zooms, and niche-conditioned C1QB protein intensity across 72 human gliomas (A–F). ",
        "(A) Matched 35-um cellular neighborhood map (left) and full-core 7-color real mIF image (right; Pos 59, 202231796A9, WHO IV GBM; 0.325 um/px OME-TIFF; scale bars 500 um) with six numbered ROI boxes (1–6). (B) Circular single-cell phenotype loupes illustrating local spatial organization of the four segmented myeloid protein states. (C) Six numbered 50-um high-resolution fluorescence zooms corresponding to boxes 1–6 in Panel A. (D) Patient-level paired 26-um spatial micro-niche correlations across 72 gliomas confirming tighter CD68–CD14 spatial co-localization (+0.717) versus CD68–TMEM119 (+0.433, P = 8.10e-08) and CD14–TMEM119 (+0.268, P = 2.52e-13). (E) Subcellular 1.30-um pixel-level co-expression strictly inside IBA1+C1QB+ myeloid cells (n = 72) confirming CD68–CD14 coupling (+0.442) versus near-orthogonal decoupling from TMEM119 (+0.123, P = 2.42e-13; +0.090, P = 2.05e-13). (F) Within-patient paired comparison across 46 gliomas harboring both CN1 and CN2 niches demonstrating 48.4% higher single-cell C1QB protein intensity inside CN1 TAM niches than paired CN2 microglia niches (10.02 vs. 6.75 a.u., 45/46 CN1 > CN2, paired Wilcoxon P = 5.68e-14; independently replicated via leave-C1QB-out, leave-self-out clustering in Fig. S7B: +22.9%, P = 6.82e-06).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS6",
        "Supplementary Figure S6. Spatial graph topology across 72 human gliomas revealing larger connected TAM aggregates in WHO IV GBM, macro-scale CD68 spatial inequality, TMEM119+ assortativity, and ~50-um CN1 boundary decay shells (A–D). ",
        "(A) Representative 40-um spatial connected-component TAM island maps contrasting small islands in WHO I (Pos 7, max island = 7 cells) against an exact WHO IV cohort-median connected TAM aggregate in an independent GBM core (Pos 58, 202231487A1, max island = 298 cells; scale bars 500 um). (B) Patient-level maximum contiguous TAM island size across 72 gliomas expanding 15-fold from WHO I (median 19.5 cells) to WHO IV GBM (298.0 cells; Kruskal–Wallis P = 0.0074, Spearman rho = +0.38, P = 9.9e-04; IV vs. I P = 0.0010), with >=15-cell aggregate share rising from 8.5% to 53.7% (P = 0.0048). (C) Grade-associated escalation of 100-um CD68 spatial Gini inequality (KW P = 0.017, rho = +0.36) alongside 35-um TMEM119 spatial assortativity (KW P = 0.011, rho = +0.30). (D) Multi-layered distance-from-CN1-boundary protein decay shells (0–400 um across 51 patients; medians and 95% bootstrap CIs) showing sharp ~50-um boundary attenuation of CD14, C1QB, and CD68 (Inside CN1 vs. 150–250 um all paired Wilcoxon P = 1.42e-14).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS7",
        "Supplementary Figure S7. TMA quality control, leave-C1QB-out cellular neighborhood validation, abundance-matched spatial null models, and unified cross-scale complement–scavenger contrasts (A–D). ",
        "(A) Patient-level segmented IBA1+ myeloid cell counts across WHO I–IV gliomas (n = 72 patients, 74 cores, 659,784 cells; Kruskal–Wallis P = 0.860, NS), excluding cellularity or core-area confounding. (B) Strict leave-C1QB-out, leave-self-out 35-um cellular neighborhood validation (excluding C1QB from both phenotyping and clustering, and excluding center cells): paired within-patient single-cell C1QB intensity remains +22.9% higher in CD14+CD68+ TAM neighborhoods (CN1_noC1QB) than paired TMEM119+ microglia neighborhoods (CN2_noC1QB; 9.09 vs. 7.40 a.u., 37/47 CN1 > CN2, paired Wilcoxon P = 6.82e-06; DAPI control P = 0.220, NS). (C) Per-patient abundance-matched random-labelling spatial null model (200 permutations/core fixing exact coordinates and TAM counts across n = 66 patients) confirming intrinsic TAM spatial self-clustering above abundance expectation (median Z_spatial = +6.32, 51/66 Z > 2, one-sample Wilcoxon P = 2.79e-09; conserved across WHO I–IV, KW P = 0.563). (D) Unified cross-scale Delta r = r(Complement) - r(CD163/SPP1) heatmap showing positive spatial contrasts across All 11 gliomas (+0.05 to +0.17), pure IDH-wildtype GBM (n = 5, +0.06 to +0.14), and IDH-mutant gliomas (n = 6, +0.03 to +0.22) versus uniformly negative contrasts across bulk and longitudinal cohorts (TCGA-GBM, CPTAC-GBM, GLASS 3-cov, and scRNA pseudobulk; -0.13 to -0.88).",
        width_in=6.4,
    )

doc.save(tmp_base)

out_full = os.path.join(MAN_DIR, "Manuscript_C1QB_TAM_Glioma_v13_NatureLayout.docx")
out_text = os.path.join(MAN_DIR, "Manuscript_C1QB_TAM_Glioma_v13_NatureLayout_TextOnly.docx")

doc_full = Document(tmp_base)
append_v13_figures(doc_full, include_images=True)
doc_full.save(out_full)
print(f"Saved V13 Full: {out_full} ({os.path.getsize(out_full)/1e6:.2f} MB)")

doc_text = Document(tmp_base)
append_v13_figures(doc_text, include_images=False)
doc_text.save(out_text)
print(f"Saved V13 TextOnly: {out_text} ({os.path.getsize(out_text)/1e6:.2f} MB)")
os.remove(tmp_base)

# 6. Append P0 Hardening Audit Sheets (S8M-S8Q) to Supplementary_Tables_S1_to_S8.xlsx
xlsx_path = os.path.join(PKG_DIR, "04_Scripts_and_Audit_Tables", "Supplementary_Tables_S1_to_S8.xlsx")
if not os.path.exists(xlsx_path):
    xlsx_path = os.path.join(MAN_DIR, "Supplementary_Tables_S1_to_S8.xlsx")

if os.path.exists(xlsx_path):
    new_sheets = {
        "Table_S8M_Visium_3Stratum":  os.path.join(P0_DIR, "P0_1_GSE237183_3Stratum_12Signatures.csv"),
        "Table_S8N_LeaveC1QBout_CN":  os.path.join(P0_DIR, "P0_2_LeaveC1QBout_CN1_vs_CN2_Paired.csv"),
        "Table_S8O_SpatialNull_Z":    os.path.join(P0_DIR, "P0_3_TMA_RandomLabelling_SpatialNull_Zscores.csv"),
        "Table_S8P_CrossScale_DeltaR":os.path.join(P0_DIR, "P0_4_Unified_Complement_minus_Scavenger_DeltaR.csv"),
        "Table_S8Q_TMA_Core_QC":      os.path.join(P0_DIR, "P0_5_TMA_Core_Level_QC.csv"),
    }
    with pd.ExcelWriter(xlsx_path, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
        for sh_name, csv_p in new_sheets.items():
            pd.read_csv(csv_p).to_excel(writer, sheet_name=sh_name, index=False)
    print(f"Updated Supplementary Tables with S8M-S8Q: {xlsx_path} ({os.path.getsize(xlsx_path)/1024:.1f} KB)")
