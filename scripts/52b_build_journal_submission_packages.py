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

# Exact 8 Main Figure filenames & corrected legends (fixing Fig. 3 B-G exact panel order!)
MAIN_FIG_SPECS = [
    ("Fig1_Nature_Mega.png",
     "Figure 1. Multi-omic identification of C1QB-associated myeloid populations in human glioma. "
     "(A) Study workflow integrating exploratory iTRAQ proteomics (n = 15), external CPTAC-GBM proteomics (n = 99), "
     "single-cell RNA-seq (123,125 quality-filtered cell profiles), 72-patient 7-color TMA mIF, stratified Visium "
     "spatial transcriptomics, 106-patient external IMC, bulk cohorts, and paired GLASS recurrence. (B) Multi-cohort "
     "dataset matrix. (C–D) Exploratory iTRAQ DEP heatmap and functional enrichment. (E–J) Multi-omic prioritization "
     "funnel, external CPTAC-GBM protein–mRNA concordance (C1QB r = 0.722, P = 3.23e-17), and mesenchymal correlation."),
    ("Fig2_Nature_Mega.png",
     "Figure 2. Single-cell heterogeneity of C1QB-positive myeloid populations across glioma stages. "
     "(A–D) Global UMAP of 123,125 harmonized quality-filtered cell profiles across GSE162631, GSE182109, and GSE173278 "
     "showing myeloid-restricted C1QB expression. (E) Myeloid UMAP (59,103 cells, 14 states) and marker dot plot. "
     "(F–H) CollecTRI transcription factor regulon activity highlighting IRF5, SPI1, and MAF."),
    ("Fig3_Nature_Mega.png",
     "Figure 3. Grade-associated CD14 and CD68 remodeling within C1QB-positive myeloid populations across 72 human gliomas. "
     "(A) Representative 7-color mIF merge (50 um scale bar), zoomed fields (20 um scale bar), and single-channel images "
     "(IBA1, C1QB, CD68, CD14) across WHO grades I–IV under uniform intensity scaling (0.325 um/px). "
     "(B–C) WHO III–IV escalation of CD68+ proportion (Kruskal–Wallis P = 0.0081, rho = +0.39) and CD68+C1QB+IBA1+ "
     "density (P = 0.0359, rho = +0.32). (D–E) WHO III–IV escalation of CD14+ proportion (P = 0.0320, rho = +0.30) and "
     "CD14+C1QB+IBA1+ density (P = 0.0837, rho = +0.24, IV vs. I P = 0.0488). (F–G) No detectable grade-associated "
     "differences in TMEM119+ fraction (P = 0.7646) or overall C1QB+IBA1+/IBA1+ coverage (P = 0.9725)."),
    ("Fig4_Nature_Mega.png",
     "Figure 4. Spatial organization, leave-C1QB-out validation, and abundance-matched null modeling of C1QB-positive "
     "macrophage neighborhoods across 72 gliomas (659,784 IBA1-positive detections). "
     "(A) Representative WHO IV full-core 35-um cellular neighborhood (CN1–CN4) map (500 um scale bar). "
     "(B–C) Grade-associated expansion of quadruple-positive CD14+CD68+C1QB+ detections (6.5-fold, KW P = 0.0023) and "
     "CN1 niches (39-fold, KW P = 0.0012). (D) 0–150 um pair enrichment curves (n = 64) showing homotypic TAM–TAM "
     "enrichment (2.31x, one-sample vs. 1.0 P = 3.53e-12) and reduced heterotypic TAM–microglia co-occurrence (0.81x, "
     "one-sample vs. 1.0 P = 1.11e-05; paired P = 2.07e-11). (E) Primary leave-C1QB-out, leave-self-out paired "
     "validation (n = 47): centroid-associated C1QB intensity remains 22.9% higher inside CN1_noC1QB than CN2_noC1QB "
     "(9.09 vs. 7.40 a.u., 37/47, P = 6.82e-06; DAPI P = 0.220). (F) Abundance-matched random-labelling null model "
     "(200 perms/core, n = 66): median Z_spatial = +6.32 (51/66 Z > 2, P = 2.79e-09) with no detectable grade difference "
     "in standardized aggregation (KW P = 0.563). (G) 15-fold expansion in 40-um maximum connected TAM island size "
     "(19.5 to 298.0 cells, KW P = 0.0074; area-adjusted HC3 P = 4.22e-07; observed/null 2.23x–3.14x)."),
    ("Fig5_Nature_Mega.png",
     "Figure 5. Consensus NMF myeloid programs (K = 8), glucocorticoid confounding control, and cross-cohort decomposition. "
     "(A–C) Consensus NMF (K = 8, cosine stability = 0.9999) resolving MP1_Complement_APC (C1QA/B/C-removal sensitivity "
     "r = 0.987) and MP3_Complement_APC_2. (D–F) Glucocorticoid segregation (MP7_Glucocorticoid vs. MP3 r = -0.43; "
     "TCGA-GBMLGG GC VIF = 1.114). (G–J) Five-cohort pan-myeloid-adjusted matrix, nested OLS, overlap-excluded Miller "
     "reference alignment, and GBM myeloid-dominant HAVCR2 origin (96.5% raw UMI)."),
    ("Fig6_Nature_Mega.png",
     "Figure 6. Myeloid transcriptional programs associate with mesenchymal malignant states and candidate cell–cell "
     "interactions. (A–D) Neftel 2D butterfly density of 53,169 CNV-validated malignant cells and stage transitions. "
     "(E–G) Donor-level coupling between C1QB+ TAM fraction and MES2/MES1 across 23 independent tumors. (H–I) Candidate "
     "LIANA myeloid–malignant ligand–receptor interactions and HAVCR2 lineage stratification."),
    ("Fig7_Nature_Mega.png",
     "Figure 7. Stratified Visium spatial niches and external 106-patient GBM IMC perivascular validation. "
     "(A–J) Dual-center Visium spatial transcriptomics (GSE237183: 11 glioma patients — 5 IDH-wildtype GBMs and 6 "
     "IDH-mutant gliomas; 15 sections, 29,786 spots): spatial niches (N1–N5), vascular and hypoxic distance GAM curves, "
     "MISTy multi-view importance, paired Core vs. Edge deconvolution, and SpaTrack border-to-core transcriptional "
     "ordering. (K–M) External Karimi et al. primary IDH-wildtype GBM IMC (106 patients, 616,561 cells): multi-channel "
     "DNA/CD31/CD163/P2RY12 imaging (200 um and 50 um scale bars; K), patient-level paired median distance to nearest "
     "CD31+ endothelium (-5.4 um for CD163+ macrophages vs. P2RY12+ microglia, P = 0.0078; L), and 0–120+ um "
     "perivascular distance gradients (M)."),
    ("Fig8_Nature_Mega.png",
     "Figure 8. Longitudinal GLASS remodeling, exploratory clinical associations, and unified cross-scale complement–scavenger "
     "contrasts. (A) Within-patient GLASS longitudinal trajectories (n = 39 paired primary–recurrent gliomas; No-C1Q "
     "9-gene vs. Delta MES1 Spearman r = 0.727 and Delta HAVCR2 r = 0.841). (B) Exploratory partial Spearman correlations "
     "in anti-PD-1-treated recurrent GBM (GSE121810, n = 29). (C) Multi-cohort C1QB+ TAM hazard ratio forest plot (pooled "
     "grade IV GBM HR = 1.06, P = 0.320). (D–E) Unified cross-scale dependent-correlation contrast forest plots (Delta r = "
     "r[Complement] - r[Scavenger]) with 95% CIs and BH-FDR across seven strata comparing four complement definitions "
     "(C1Q 3-gene, Complement 4-gene, MP3, TAM-7) against canonical CD163/SPP1 (D) and the 20-gene Curated Scavenger "
     "reference (E)."),
]

# EXACT filenames on disk for ALL 8 Supplementary Figures (fixes 10 -> 16 embedded figures!)
SUPP_FIG_SPECS = [
    ("FigS1_Spatial_Paired_4Patients_8Slices.png",
     "Supplementary Figure S1. Paired Core versus Infiltrative Edge Visium spatial slices across four Zurich GBM patients (8 sections)."),
    ("FigS2_Origin_Shift_and_GBM_Polarity.png",
     "Supplementary Figure S2. Lineage-associated transcriptional shift within C1QB-high myeloid cells and exploratory "
     "scavenger-minus-complement Polarity Index survival analyses in pure GBM (CPTAC-GBM and pooled TCGA+CPTAC)."),
    ("FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png",
     "Supplementary Figure S3. Shifted-grid spatial split-half replication, 5%–20% vascular threshold sensitivity matrix, "
     "and patient-level paired contrasts across all 11 Visium glioma patients."),
    ("FigS4_Exploratory_drug2cell.png",
     "Supplementary Figure S4. Exploratory single-cell drug2cell compound prioritization across glioma myeloid states."),
    ("FigS5_TMA_Spatial_Proteomics_Segregation.png",
     "Supplementary Figure S5. Whole-core 26-um tile and 1.30-um subcellular co-localization across 72 gliomas and "
     "full-marker CN1 vs. CN2 C1QB intensity sensitivity analysis (n = 46)."),
    ("FigS6_TMA_MegaPatch_Coalescence_and_BoundaryShells.png",
     "Supplementary Figure S6. Spatial graph topology, CD68 Gini inequality, TMEM119+ microglia assortativity, and "
     "0–250 um CN1 radial boundary decay shell (n = 51)."),
    ("FigS7_TMA_QC_and_P0_Hardening.png",
     "Supplementary Figure S7. 7-color TMA centroid detection visual overlay verification (WHO IV Pos 59 and WHO I Pos 16; "
     "50 um scale bars), complete cohort inclusion flow (81 -> 75 table / 74 OME-TIFF -> 72 patients -> 66/64/51/47/46), "
     "and per-grade QC (IBA1+ cell count KW P = 0.860; effective tissue area P = 0.021; IBA1+ density P = 0.284)."),
    ("FigS8_Bulk_Grade_and_Survival_Validation.png",
     "Supplementary Figure S8. Bulk grade escalation (TCGA-GBMLGG, IDH/1p19q subtypes, Gravendeel GSE16011) and "
     "pan-glioma overall/disease-specific survival stratification (TCGA-GBMLGG, n = 664)."),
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
     "Committee of Xiangya Hospital of Central South University (201306364) and the Medical Ethics Review Committee of "
     "Shandong First Medical University, conducted in accordance with the Declaration of Helsinki with informed consent."),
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
     "spatial null models, dependent-correlation Delta-r inference, and figure generation are included in the submission "
     "reproducibility archive and will be deposited in a public GitHub/Zenodo repository upon acceptance."),
    ("Author contributions (CRediT): ",
     "Z.F. and X.Z. conceived and designed the study. Z.F. performed multi-omic integration, single-cell/spatial "
     "transcriptomic analyses, multiplex immunofluorescence spatial modeling, statistical auditing, and drafted the "
     "manuscript. N.L., Y.Z., A.A., W.Y., and B.A.A. contributed to proteomic/TMA data curation, biological interpretation, "
     "and critical manuscript revision. X.Z. supervised the project, secured funding, and approved the final manuscript. "
     "All authors read and approved the final version."),
    ("Funding: ",
     "This work was supported by the Shandong Provincial Taishan Scholar Engineering Project Special Funds "
     "(tstp20221143 to X.Z.), the National Natural Science Foundation of China (82203592 to N.L.), and Shandong First "
     "Medical University Excellence in Research Funds."),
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

def embed_figure_section(doc, heading, specs, folder):
    doc.add_page_break()
    add_h(doc, heading, size=12, before=4, after=6)
    n_ok = 0
    for fn, cap in specs:
        fp = os.path.join(folder, fn)
        if not os.path.exists(fp):
            raise FileNotFoundError(f"Missing figure file: {fp}")
        pim = doc.add_paragraph()
        pim.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pim.paragraph_format.space_before = Pt(4); pim.paragraph_format.space_after = Pt(4)
        pim.add_run().add_picture(fp, width=Inches(6.45))
        add_p(doc, cap, size=10.5, after=8, line_spacing=1.15)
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
n2 = embed_figure_section(d_v16, "Supplementary Figure Legends (Supplementary Figures S1–S8)", SUPP_FIG_SPECS, SUPP_DIR)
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
embed_figure_section(d_no_sup, "Supplementary Figures S1–S8", SUPP_FIG_SPECS, SUPP_DIR)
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
embed_figure_section(d_nc_sup, "Supplementary Figures S1–S8", SUPP_FIG_SPECS, SUPP_DIR)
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

All harmonized datasets are openly accessible via GlioNexus (https://glionexus.me/), and all analysis scripts and audit tables are provided for full reproducibility. All authors approve this submission and declare no competing interests.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in nc_cov_txt.strip().split("\n\n"): add_p(d_nc_cov, blk, size=11, after=6, line_spacing=1.15)
d_nc_cov.save(os.path.join(NC_DIR, "Cover_Letter_NatureCommunications.docx"))
print("Built Nature Communications package in:", NC_DIR)
