#!/usr/bin/env python3
"""
52c_build_cas_q1_submission_packages.py
Builds journal-compliant submission packages for the three top CAS Q1 target journals:
  (1) Acta Neuropathologica Communications (BMC / Springer Nature; IF 6.5, CAS Medicine Q1)
      - Unstructured Abstract (<= 350 words) + Keywords
      - Introduction -> Materials and methods -> Results -> Discussion -> Conclusions
      - BMC Declarations (Ethics approval, Consent for publication, Availability of data and materials,
        Competing interests, Funding, Authors' contributions, Acknowledgements) -> References -> Figure Legends (Fig 1-8)
      - Separate Supplementary_Information_ActaNeuropatholCommun.docx (Fig S1-S8) + Cover Letter
  (2) Journal of Neuroinflammation (BMC / Springer Nature; IF 11.5, CAS Medicine Q1)
      - Structured Abstract (Background / Methods / Results / Conclusions, <= 350 words) + Keywords
      - Background -> Methods -> Results -> Discussion -> Conclusions
      - BMC Declarations -> References -> Figure Legends (Fig 1-8)
      - Separate Supplementary_Information_JNeuroinflammation.docx (Fig S1-S8) + Cover Letter
  (3) Communications Biology (Nature Portfolio; IF 5.8, CAS Biology Q1)
      - Unstructured Abstract (<= 150 words)
      - Nature order: Introduction -> Results -> Discussion -> Methods
      - Data Availability -> Code Availability -> References -> Acknowledgements -> Author Contributions
        -> Competing Interests -> Ethics Statement -> Figure Legends (Fig 1-8)
      - Separate Supplementary_Information_CommunicationsBiology.docx (Fig S1-S8) + Cover Letter
"""

import os
import sys
import warnings
warnings.filterwarnings("ignore")

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
PKG_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\Glioma_Complement_Myeloid_MES_2026"
sys.path.insert(0, os.path.join(BASE_DIR, "scripts"))

# Import locked V16 text, standardized 16 figure legends, and rich-text helpers from 52b
import importlib.util
spec = importlib.util.spec_from_file_location("pkg52b", os.path.join(BASE_DIR, "scripts", "52b_build_journal_submission_packages.py"))
# Parse 52b cleanly by executing only up to the first build banner so we don't rewrite NO/NC files unnecessarily
with open(os.path.join(BASE_DIR, "scripts", "52b_build_journal_submission_packages.py"), "r", encoding="utf-8") as f:
    src = f.read()
cutoff = src.index("# 1. REFRESH V16 MASTER FULL DOCX")
ns = {}
exec(compile(src[:cutoff], "52b_defs", "exec"), ns)

TITLE            = ns["TITLE"]
AUTHORS          = ns["AUTHORS"]
AFFIL            = ns["AFFIL"]
KEYWORDS         = ns["KEYWORDS"]
INTRO_PARAS      = ns["INTRO_PARAS"]
METHODS_BLOCK    = ns["METHODS_BLOCK"]
RESULTS_BLOCK    = ns["RESULTS_BLOCK"]
DISC_PARAS       = ns["DISC_PARAS"]
CONC_PARAS       = ns["CONC_PARAS"]
REFS_36          = ns["REFS_36"]
MAIN_FIG_SPECS   = ns["MAIN_FIG_SPECS"]
SUPP_FIG_SPECS   = ns["SUPP_FIG_SPECS"]
NO_ABSTRACT      = ns["NO_ABSTRACT"]
NC_ABSTRACT      = ns["NC_ABSTRACT"]
FULL_DECLARATIONS = ns["FULL_DECLARATIONS"]
MAIN_DIR         = ns["MAIN_DIR"]
SUPP_DIR         = ns["SUPP_DIR"]
init_doc         = ns["init_doc"]
add_h            = ns["add_h"]
add_p            = ns["add_p"]
write_block      = ns["write_block"]
embed_figure_section = ns["embed_figure_section"]

BMC_ABBREVIATIONS = (
    "AC: Astrocyte-like; APC: Antigen-presenting cell; BH-FDR: Benjamini–Hochberg false discovery rate; "
    "BMDM: Bone marrow-derived macrophage; CI: Confidence interval; CN: Cellular neighborhood; "
    "CNV: Copy-number variation; CPTAC: Clinical Proteomic Tumor Analysis Consortium; DEP: Differentially expressed protein; "
    "GAM: Generalized additive model; GBM: Glioblastoma; GC: Glucocorticoid; GLASS: Glioma Longitudinal Analysis Consortium; "
    "HGG: High-grade glioma; HR: Hazard ratio; IDH: Isocitrate dehydrogenase; IMC: Imaging mass cytometry; "
    "IQR: Interquartile range; iTRAQ: Isobaric tags for relative and absolute quantitation; KW: Kruskal–Wallis; "
    "LAP: Least-action path; LGG: Lower-grade glioma; L–R: Ligand–receptor; MDSC: Myeloid-derived suppressor cell; "
    "MES: Mesenchymal; MG: Microglia; mIF: Multiplex immunofluorescence; MP: Myeloid program; ndGBM: Newly diagnosed glioblastoma; "
    "NMF: Non-negative matrix factorization; NPC: Neural progenitor cell-like; OLS: Ordinary least squares; "
    "OPC: Oligodendrocyte progenitor cell-like; OS: Overall survival; RCTD: Robust cell type decomposition; "
    "rGBM: Recurrent glioblastoma; scRNA-seq: Single-cell RNA sequencing; ST: Spatial transcriptomics; "
    "TAM: Tumor-associated macrophage; TCGA: The Cancer Genome Atlas; TF: Transcription factor; TMA: Tissue microarray; "
    "TME: Tumor microenvironment; ULM: Univariate linear model; UMAP: Uniform manifold approximation and projection; "
    "VIF: Variance inflation factor; WHO: World Health Organization."
)

# BMC-specific Declarations (adds mandatory "Consent for publication" & BMC headings)
BMC_DECLARATIONS = [
    ("Ethics approval and consent to participate: ", FULL_DECLARATIONS[0][1]),
    ("Consent for publication: ",
     "Not applicable. No individual-level identifiable patient images or personal clinical details are included."),
    ("Availability of data and materials: ",
     FULL_DECLARATIONS[1][1] + " " + FULL_DECLARATIONS[2][1]),
    ("Competing interests: ", FULL_DECLARATIONS[5][1]),
    ("Funding: ", FULL_DECLARATIONS[4][1]),
    ("Authors' contributions: ", FULL_DECLARATIONS[3][1]),
    ("Acknowledgements: ", FULL_DECLARATIONS[6][1]),
]

# Unstructured Abstract for Acta Neuropathologica Communications (<= 350 words; ~248 words)
ANC_ABSTRACT = (
    "Tumor-associated myeloid cells exhibit pronounced molecular and spatial heterogeneity in human gliomas, yet how "
    "complement-associated myeloid states organize within intact tumor tissue and relate to mesenchymal (MES) remodeling "
    "across spatial and longitudinal scales remains incompletely understood. Here, we integrated exploratory iTRAQ tissue "
    "proteomics (n = 15), external CPTAC-GBM proteomics (n = 99), harmonized single-cell RNA-seq (123,125 quality-filtered "
    "cell profiles), an original 72-patient 7-color multiplex immunofluorescence (mIF) glioma tissue microarray spanning "
    "WHO grades I–IV (659,784 IBA1-positive detections), disease-stratified Visium spatial transcriptomics (5 IDH-wildtype "
    "GBMs and 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk transcriptomic "
    "cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas. Across 72 graded human gliomas, higher-grade "
    "tumors exhibited marked expansion of CD68+ and CD14+ phenotypes within C1QB-positive myeloid cells despite no detectable "
    "grade-associated difference in overall C1QB+IBA1+/IBA1+ coverage (P = 0.9725). In strict leave-C1QB-out, leave-self-out "
    "35-μm cellular neighborhoods (n = 47), centroid-associated C1QB protein intensity remained 22.9% higher in macrophage-enriched "
    "than paired microglia niches (P = 6.82 × 10⁻⁶; DAPI control P = 0.220). Abundance-matched random-labelling spatial null "
    "models (200 permutations/core, n = 66) revealed non-random macrophage aggregation across grades (median Z = +6.32, "
    "P = 2.79 × 10⁻⁹) with no detectable grade difference in standardized aggregation (P = 0.563), whereas larger WHO IV "
    "aggregates persisted after tissue-area adjustment (P = 4.22 × 10⁻⁷). Dependent-correlation cross-scale contrasts further "
    "distinguished positive local complement–MES1 coupling in Visium from scavenger-dominant (CD163/SPP1) coupling across "
    "whole-tumor bulk and longitudinal GLASS recurrence. These findings define the spatial tissue pathology of C1QB-positive "
    "myeloid remodeling in human glioma."
)

# ==============================================================================
# 1. ACTA NEUROPATHOLOGICA COMMUNICATIONS (07_Submission_ActaNeuropatholCommun)
# ==============================================================================
ANC_DIR = os.path.join(PKG_DIR, "07_Submission_ActaNeuropatholCommun")
os.makedirs(ANC_DIR, exist_ok=True)

d_anc = init_doc()
add_h(d_anc, TITLE, size=14, before=0, after=8)
add_p(d_anc, AUTHORS, size=11, after=4, line_spacing=1.15)
add_p(d_anc, AFFIL, size=10, after=8, italic=True, line_spacing=1.15)
add_p(d_anc, "Xianquan Zhan, Ph.D., M.D. (yjzhan2011@gmail.com)", bold_prefix="Correspondence: ", size=10.5, after=10, line_spacing=1.15)

add_h(d_anc, "Abstract", size=12, before=4, after=4)
add_p(d_anc, ANC_ABSTRACT, size=11, after=6)
add_p(d_anc, KEYWORDS, bold_prefix="Keywords: ", size=10.5, after=10, line_spacing=1.15)

add_h(d_anc, "Introduction", size=12)
for p in INTRO_PARAS: add_p(d_anc, p)
add_h(d_anc, "Materials and methods", size=12); write_block(d_anc, METHODS_BLOCK)
add_h(d_anc, "Results", size=12); write_block(d_anc, RESULTS_BLOCK)
add_h(d_anc, "Discussion", size=12)
for p in DISC_PARAS: add_p(d_anc, p)
add_h(d_anc, "Conclusions", size=12)
for p in CONC_PARAS: add_p(d_anc, p)
add_h(d_anc, "List of abbreviations", size=12)
add_p(d_anc, BMC_ABBREVIATIONS, size=10.5, after=6, line_spacing=1.15)
add_h(d_anc, "Declarations", size=12)
for pref, txt in BMC_DECLARATIONS: add_p(d_anc, txt, bold_prefix=pref, size=10.5, after=4, line_spacing=1.15)
add_h(d_anc, "References", size=12)
for r in REFS_36: add_p(d_anc, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
embed_figure_section(d_anc, "Figure Legends", MAIN_FIG_SPECS, MAIN_DIR)
d_anc.save(os.path.join(ANC_DIR, "Manuscript_ActaNeuropatholCommun_Submission.docx"))

d_anc_sup = init_doc()
add_h(d_anc_sup, "Additional File 1: Supplementary Figures S1–S9", size=14, before=0, after=4)
add_p(d_anc_sup, TITLE, size=11, after=4, italic=True, line_spacing=1.15)
add_p(d_anc_sup, AUTHORS, size=10.5, after=10, line_spacing=1.15)
embed_figure_section(d_anc_sup, "Supplementary Figures S1–S9", SUPP_FIG_SPECS, SUPP_DIR)
d_anc_sup.save(os.path.join(ANC_DIR, "Supplementary_Information_ActaNeuropatholCommun.docx"))

d_anc_cov = init_doc()
anc_cov_txt = f"""Dear Editors of Acta Neuropathologica Communications,

We are pleased to submit our original research article entitled "{TITLE}" for consideration for publication in Acta Neuropathologica Communications.

Understanding how innate myeloid populations organize spatially across human glioma grades and couple to mesenchymal remodeling is a central neuropathological question. By pairing an original 72-patient 7-color multiplex immunofluorescence (mIF) glioma tissue microarray spanning WHO grades I–IV (659,784 IBA1-positive cell detections) with exploratory iTRAQ proteomics (n = 15), CPTAC-GBM proteomics (n = 99), harmonized single-cell RNA-seq (123,125 cell profiles), disease-stratified Visium spatial transcriptomics (5 IDH-wildtype GBMs and 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas, we establish three key neuropathological findings:

1. Internal phenotypic remodeling without total C1QB coverage change: Across 72 graded human gliomas, overall C1QB+IBA1+/IBA1+ coverage does not differ across WHO grades (P = 0.9725), whereas CD68+ and CD14+ macrophage states expand markedly within C1QB-positive myeloid cells in WHO III–IV tumors.
2. Circularity-controlled tissue niches and spatial null modeling: Strict leave-C1QB-out, leave-self-out 35-μm neighborhood clustering confirms elevated centroid-associated C1QB protein intensity inside macrophage niches (+22.9%, P = 6.82 × 10⁻⁶), while abundance-matched random-labelling null models (200 permutations/core) confirm non-random macrophage aggregation across grades (median Z = +6.32, P = 2.79 × 10⁻⁹) without grade-dependent escalation of standardized clustering strength (P = 0.563).
3. Scale-dependent myeloid–mesenchymal coupling: Dependent-correlation contrasts distinguish positive local complement–MES1 coupling in Visium from scavenger-dominant (CD163/SPP1) remodeling in bulk and longitudinal GLASS recurrence.

All reproducibility scripts and processed audit tables are publicly available on GitHub (https://github.com/fangzheng231/glioma-c1qb-spatial-myeloid). All authors have approved the manuscript, declare no competing interests, and confirm that this work is not under consideration elsewhere.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in anc_cov_txt.strip().split("\n\n"): add_p(d_anc_cov, blk, size=11, after=6, line_spacing=1.15)
d_anc_cov.save(os.path.join(ANC_DIR, "Cover_Letter_ActaNeuropatholCommun.docx"))
print("Built Acta Neuropathologica Communications package in:", ANC_DIR)

# ==============================================================================
# 2. JOURNAL OF NEUROINFLAMMATION (08_Submission_JNeuroinflammation)
# ==============================================================================
JNI_DIR = os.path.join(PKG_DIR, "08_Submission_JNeuroinflammation")
os.makedirs(JNI_DIR, exist_ok=True)

d_jni = init_doc()
add_h(d_jni, TITLE, size=14, before=0, after=8)
add_p(d_jni, AUTHORS, size=11, after=4, line_spacing=1.15)
add_p(d_jni, AFFIL, size=10, after=8, italic=True, line_spacing=1.15)
add_p(d_jni, "Xianquan Zhan, Ph.D., M.D. (yjzhan2011@gmail.com)", bold_prefix="Correspondence: ", size=10.5, after=10, line_spacing=1.15)

add_h(d_jni, "Abstract", size=12, before=4, after=4)
for pref, txt in NO_ABSTRACT:
    add_p(d_jni, txt, bold_prefix=pref, size=11, after=4)
add_p(d_jni, KEYWORDS, bold_prefix="Keywords: ", size=10.5, after=10, line_spacing=1.15)

add_h(d_jni, "Background", size=12)
for p in INTRO_PARAS: add_p(d_jni, p)
add_h(d_jni, "Methods", size=12); write_block(d_jni, METHODS_BLOCK)
add_h(d_jni, "Results", size=12); write_block(d_jni, RESULTS_BLOCK)
add_h(d_jni, "Discussion", size=12)
for p in DISC_PARAS: add_p(d_jni, p)
add_h(d_jni, "Conclusions", size=12)
for p in CONC_PARAS: add_p(d_jni, p)
add_h(d_jni, "List of abbreviations", size=12)
add_p(d_jni, BMC_ABBREVIATIONS, size=10.5, after=6, line_spacing=1.15)
add_h(d_jni, "Declarations", size=12)
for pref, txt in BMC_DECLARATIONS: add_p(d_jni, txt, bold_prefix=pref, size=10.5, after=4, line_spacing=1.15)
add_h(d_jni, "References", size=12)
for r in REFS_36: add_p(d_jni, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
embed_figure_section(d_jni, "Figure Legends", MAIN_FIG_SPECS, MAIN_DIR)
d_jni.save(os.path.join(JNI_DIR, "Manuscript_JNeuroinflammation_Submission.docx"))

d_jni_sup = init_doc()
add_h(d_jni_sup, "Additional File 1: Supplementary Figures S1–S9", size=14, before=0, after=4)
add_p(d_jni_sup, TITLE, size=11, after=4, italic=True, line_spacing=1.15)
add_p(d_jni_sup, AUTHORS, size=10.5, after=10, line_spacing=1.15)
embed_figure_section(d_jni_sup, "Supplementary Figures S1–S9", SUPP_FIG_SPECS, SUPP_DIR)
d_jni_sup.save(os.path.join(JNI_DIR, "Supplementary_Information_JNeuroinflammation.docx"))

d_jni_cov = init_doc()
jni_cov_txt = f"""Dear Editors of Journal of Neuroinflammation,

We are pleased to submit our original research article entitled "{TITLE}" for consideration for publication in Journal of Neuroinflammation.

Innate neuroimmune remodeling driven by brain-resident microglia and infiltrating monocyte-derived macrophages is a defining hallmark of malignant glioma, yet bulk expression studies routinely conflate pan-myeloid infiltration with distinct complement- versus scavenger-associated myeloid states. Addressing this neuroimmunological question directly across human glioma tissue and multi-omic cohorts, we integrated exploratory iTRAQ proteomics (n = 15), CPTAC-GBM proteomics (n = 99), harmonized single-cell RNA-seq (123,125 cell profiles), an original 72-patient 7-color multiplex immunofluorescence glioma tissue microarray (659,784 IBA1-positive detections), disease-stratified Visium spatial transcriptomics (11 patients), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas.

This work directly aligns with the scope of Journal of Neuroinflammation by demonstrating: (1) pronounced CD14+ and CD68+ macrophage remodeling within C1QB-positive myeloid populations in higher-grade gliomas despite stable total C1QB coverage; (2) spatial segregation between homotypic CD14+CD68+C1QB+ macrophage aggregates and TMEM119+ resident microglia, confirmed via leave-C1QB-out neighborhood validation (+22.9%, P = 6.82 × 10⁻⁶), abundance-matched spatial null models (median Z = +6.32, P = 2.79 × 10⁻⁹), and external 106-patient perivascular IMC; and (3) distinct spatial versus longitudinal coupling of complement versus CD163/SPP1 scavenger myeloid programs to mesenchymal remodeling.

All custom scripts and processed audit tables are openly available on GitHub (https://github.com/fangzheng231/glioma-c1qb-spatial-myeloid). All authors approve this submission and declare no competing interests.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in jni_cov_txt.strip().split("\n\n"): add_p(d_jni_cov, blk, size=11, after=6, line_spacing=1.15)
d_jni_cov.save(os.path.join(JNI_DIR, "Cover_Letter_JNeuroinflammation.docx"))
print("Built Journal of Neuroinflammation package in:", JNI_DIR)

# ==============================================================================
# 3. COMMUNICATIONS BIOLOGY (09_Submission_CommunicationsBiology)
# ==============================================================================
CB_DIR = os.path.join(PKG_DIR, "09_Submission_CommunicationsBiology")
os.makedirs(CB_DIR, exist_ok=True)

d_cb = init_doc()
add_h(d_cb, TITLE, size=14, before=0, after=8)
add_p(d_cb, AUTHORS, size=11, after=4, line_spacing=1.15)
add_p(d_cb, AFFIL, size=10, after=10, italic=True, line_spacing=1.15)
add_p(d_cb, "Correspondence to: Xianquan Zhan (yjzhan2011@gmail.com)", size=10.5, after=12, line_spacing=1.15)

add_h(d_cb, "Abstract", size=12, before=4, after=4)
add_p(d_cb, NC_ABSTRACT, size=11, after=10)

# Exact Nature Portfolio section order: Introduction -> Results -> Discussion -> Methods
add_h(d_cb, "Introduction", size=12)
for p in INTRO_PARAS: add_p(d_cb, p)
add_h(d_cb, "Results", size=12); write_block(d_cb, RESULTS_BLOCK)
add_h(d_cb, "Discussion", size=12)
for p in DISC_PARAS + CONC_PARAS: add_p(d_cb, p)
add_h(d_cb, "Methods", size=12); write_block(d_cb, METHODS_BLOCK)

add_h(d_cb, "Data Availability", size=12)
add_p(d_cb, FULL_DECLARATIONS[1][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_cb, "Code Availability", size=12)
add_p(d_cb, FULL_DECLARATIONS[2][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_cb, "References", size=12)
for r in REFS_36: add_p(d_cb, r, size=10, after=3, line_spacing=1.15, hanging=0.25)
add_h(d_cb, "Acknowledgements", size=12)
add_p(d_cb, FULL_DECLARATIONS[4][1] + " " + FULL_DECLARATIONS[6][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_cb, "Author Contributions", size=12)
add_p(d_cb, FULL_DECLARATIONS[3][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_cb, "Competing Interests", size=12)
add_p(d_cb, FULL_DECLARATIONS[5][1], size=10.5, after=4, line_spacing=1.15)
add_h(d_cb, "Ethics Statement", size=12)
add_p(d_cb, FULL_DECLARATIONS[0][1], size=10.5, after=4, line_spacing=1.15)

embed_figure_section(d_cb, "Figure Legends", MAIN_FIG_SPECS, MAIN_DIR)
d_cb.save(os.path.join(CB_DIR, "Manuscript_CommunicationsBiology_Submission.docx"))

d_cb_sup = init_doc()
add_h(d_cb_sup, "Supplementary Information", size=14, before=0, after=4)
add_p(d_cb_sup, TITLE, size=11, after=4, italic=True, line_spacing=1.15)
add_p(d_cb_sup, AUTHORS, size=10.5, after=10, line_spacing=1.15)
embed_figure_section(d_cb_sup, "Supplementary Figures S1–S9", SUPP_FIG_SPECS, SUPP_DIR)
d_cb_sup.save(os.path.join(CB_DIR, "Supplementary_Information_CommunicationsBiology.docx"))

d_cb_cov = init_doc()
cb_cov_txt = f"""Dear Editors of Communications Biology,

We are pleased to submit our manuscript entitled "{TITLE}" for consideration for publication in Communications Biology.

Resolving how myeloid transcriptional states map onto spatial tissue architecture and malignant plasticity across analytical scales is a major challenge in tumor systems biology. Here, we integrate exploratory tissue proteomics (n = 15), CPTAC-GBM proteogenomics (n = 99), harmonized single-cell RNA-seq (123,125 cell profiles), an original 72-patient 7-color multiplex immunofluorescence glioma tissue microarray (659,784 IBA1-positive detections), disease-stratified Visium spatial transcriptomics (5 IDH-wildtype GBMs and 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (616,561 cells), bulk cohorts (1,113 profiles), and 39 paired primary–recurrent GLASS gliomas.

We believe this multi-omic and spatial biology study is an ideal fit for Communications Biology because it provides: (1) a rigorous quantitative spatial framework pairing leave-C1QB-out, leave-self-out neighborhood clustering (+22.9% C1QB intensity, P = 6.82 × 10⁻⁶) with abundance-matched random-labelling null models (median Z = +6.32, P = 2.79 × 10⁻⁹; across grades P = 0.563) that separates abundance expansion from intrinsic spatial clustering; (2) cross-scale dependent-correlation contrasts (patient-level bootstrap and Steiger/Zou inference) revealing how complement- versus scavenger-associated myeloid programs diverge between local spatial niches and whole-tumor/longitudinal scales; and (3) complete open reproducibility via GitHub (https://github.com/fangzheng231/glioma-c1qb-spatial-myeloid).

All authors have read and approved the manuscript and declare no competing interests.

Sincerely,
Xianquan Zhan, Ph.D., M.D. (Corresponding Author)
Medical Science and Technology Innovation Center,
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
for blk in cb_cov_txt.strip().split("\n\n"): add_p(d_cb_cov, blk, size=11, after=6, line_spacing=1.15)
d_cb_cov.save(os.path.join(CB_DIR, "Cover_Letter_CommunicationsBiology.docx"))
print("Built Communications Biology package in:", CB_DIR)
