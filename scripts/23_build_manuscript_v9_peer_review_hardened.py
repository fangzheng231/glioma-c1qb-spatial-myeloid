#!/usr/bin/env python3
"""
23_build_manuscript_v9_peer_review_hardened.py
Build the peer-review-hardened final Word manuscript (v9) + updated Cover Letter (.docx & .md),
resolving every single P0 & P1 peer-review comment:
  - Title upgraded to: "Spatial and Longitudinal Coupling of Complement-Enriched Myeloid Programs
    and Mesenchymal States in Glioma"
  - Complete signature gene lists & definitions (Table 1)
  - Exact HAVCR2 cellular origin (96.5% myeloid vs 1.64% T/NK) + pure CD8+ T-cell exhaustion check
  - Exact df=25 partial correlations in GSE121810 + arm effect sizes & 95% CIs (zero "resistant/refractory")
  - Total myeloid abundance control in TCGA/CPTAC + VIFs + honest glucocorticoid caveat
  - All 5 Neftel states with 95% CI & BH-FDR (MES1 + MES2 + OPC inverse, dropping "MES1-specific")
  - Spatial anti-pseudoreplication (11 independent patients unified 9g, LOPO, LMM, 5-20% vascular sensitivity)
  - Exact sample sizes (n=1,113 bulk expression vs n=925 survival meta; GSE4412 85 specimens / 74 patients)
  - Tier-3 Cox BH-FDR reported transparently; zero "P = 0"; Ridge absolute Delta R2 = +0.091; GLASS "longitudinal co-variation"
"""

import os
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "manuscript")
os.makedirs(OUT_DIR, exist_ok=True)
OUT_DOCX    = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_v9_PeerReviewHardened.docx")
OUT_CL_DOCX = os.path.join(OUT_DIR, "Cover_Letter_Submission_v9.docx")
OUT_CL_MD   = os.path.join(OUT_DIR, "Cover_Letter_Submission_v9.md")

FIG_PATHS = {
    "Fig1": os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Fig1_Overview_and_Proteomics_Combined.png"),
    "Fig2": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig2_Global_and_Myeloid_Atlas_Combined.png"),
    "Fig3": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_NMF_and_Dexamethasone.png"),
    "Fig4": os.path.join(BASE_DIR, "results", "08_neftel_malignant", "Fig_Neftel_Malignant_Coupling.png"),
    "Fig5": os.path.join(BASE_DIR, "results", "10_spatial_niche_misty", "Fig_Spatial_Niche_Distance_MISTy.png"),
    "Fig6": os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png"),
    "FigS1": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_TF_Regulons.png"),
    "FigS2": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Paired_4Patients_Combined.png"),
    "FigS3": os.path.join(BASE_DIR, "results", "04_spatial", "Fig4_Spatial_Niche_and_LR.png"),
    "FigS4": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "FigS5_SpaTrack_Combined.png"),
    "FigS5": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig6_LIANA_TME_Crosstalk.png"),
    "FigS6": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "FigS9_drug2cell_Combined.png"),
    "FigS7": os.path.join(BASE_DIR, "results", "06_bulk_clinical", "Fig8_Bulk_Clinical_Validation.png"),
}


def set_cell_shading(cell, fill_hex):
    cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))


def set_table_borders(table):
    table._tbl.tblPr.append(parse_xml(f'''
        <w:tblBorders {nsdecls("w")}>
            <w:top w:val="single" w:sz="12" w:space="0" w:color="111827"/>
            <w:bottom w:val="single" w:sz="12" w:space="0" w:color="111827"/>
            <w:insideH w:val="single" w:sz="4" w:space="0" w:color="D1D5DB"/>
            <w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>
        </w:tblBorders>
    '''))


def add_heading_1(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14); p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text); r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(13.5)
    r.font.color.rgb = RGBColor(0x11, 0x18, 0x27)
    return p


def add_heading_2(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(10); p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text); r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(11.8)
    r.font.color.rgb = RGBColor(0x1F, 0x29, 0x37)
    return p


def add_body(doc, text, bold_prefix=None, space_after=6, italic=False):
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 1.45; p.paragraph_format.space_after = Pt(space_after)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    if bold_prefix:
        rb = p.add_run(bold_prefix); rb.bold = True; rb.font.name = "Times New Roman"; rb.font.size = Pt(11)
    r = p.add_run(text); r.italic = italic; r.font.name = "Times New Roman"; r.font.size = Pt(11)
    return p


def add_academic_table(doc, title, headers, rows):
    pt = doc.add_paragraph()
    pt.paragraph_format.space_before = Pt(10); pt.paragraph_format.space_after = Pt(4)
    pt.paragraph_format.keep_with_next = True
    rt = pt.add_run(title); rt.bold = True; rt.font.name = "Times New Roman"; rt.font.size = Pt(10.5)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)

    for j, h in enumerate(headers):
        cell = tbl.rows[0].cells[j]; cell.text = ""
        p = cell.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(h); r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(9.2)
        set_cell_shading(cell, "F3F4F6"); cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = tbl.rows[i + 1].cells[j]; cell.text = ""
            p = cell.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(str(val)); r.font.name = "Times New Roman"; r.font.size = Pt(8.8)
            if i % 2 == 1:
                set_cell_shading(cell, "FAFAFA")
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    p_sp = doc.add_paragraph(); p_sp.paragraph_format.space_after = Pt(6)


def add_figure_block(doc, fig_key, title_prefix, caption_body, width_in=6.4):
    path = FIG_PATHS.get(fig_key)
    if path and os.path.exists(path):
        p_img = doc.add_paragraph(); p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(8); p_img.paragraph_format.space_after = Pt(3)
        p_img.paragraph_format.keep_with_next = True
        p_img.add_run().add_picture(path, width=Inches(width_in))
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.line_spacing = 1.25; p_cap.paragraph_format.space_after = Pt(10)
    p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    r1 = p_cap.add_run(title_prefix); r1.bold = True; r1.font.name = "Times New Roman"; r1.font.size = Pt(10)
    r2 = p_cap.add_run(caption_body); r2.font.name = "Times New Roman"; r2.font.size = Pt(10)


def build_v9():
    doc = Document()
    for s in doc.sections:
        s.top_margin = Inches(0.85); s.bottom_margin = Inches(0.85)
        s.left_margin = Inches(0.95); s.right_margin = Inches(0.95)

    # TITLE
    p_t = doc.add_paragraph(); p_t.paragraph_format.space_after = Pt(10)
    rt = p_t.add_run(
        "Spatial and Longitudinal Coupling of Complement-Enriched Myeloid Programs "
        "and Mesenchymal States in Glioma"
    )
    rt.bold = True; rt.font.name = "Times New Roman"; rt.font.size = Pt(16)
    rt.font.color.rgb = RGBColor(0x11, 0x18, 0x27)

    add_body(
        doc,
        "Zhiwei Fang1,2,3,4, Na Li1,2,3,4, Yong Zhang1,2,3,4, Abdullahi Abubakar1,2,3,4, "
        "Wei Yang1,2,3,4, Bashir Ahmad Aliyu1,2,3,4, and Xianquan Zhan1,2,3,4*",
        space_after=4,
    )
    add_body(
        doc,
        "1Medical Science and Technology Innovation Center, Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China; "
        "2Shandong Key Laboratory of Radiation Oncology, Shandong First Medical University, Jinan, Shandong, China; "
        "3Department of Oncology, Shandong Cancer Hospital and Institute, Shandong First Medical University, Jinan, Shandong, China; "
        "4University of South China / Central South University Collaborative Research Program, China. "
        "*Corresponding author: Xianquan Zhan (yjzhan2011@gmail.com).",
        space_after=8, italic=True,
    )

    # ABSTRACT
    add_heading_1(doc, "Abstract")
    add_body(
        doc,
        "Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) microenvironment, yet whether complement-enriched "
        "myeloid transcriptional programs exhibit reproducible spatial and longitudinal coupling with mesenchymal glioma states "
        "beyond total myeloid abundance and transcriptional glucocorticoid responses remains incompletely defined.",
        bold_prefix="Background: ",
    )
    add_body(
        doc,
        "We integrated exploratory WHO grade I–IV iTRAQ proteomics (1,040 mapped proteins), external CPTAC-GBM LC-MS/MS "
        "proteomics (n = 99), harmonized three-cohort single-cell RNA-seq (123,125 singlets; 59,103 myeloid; 53,169 malignant), "
        "dual-center Visium spatial transcriptomics across 15 sections from 11 GBM patients (29,786 spots; Zurich paired "
        "core/edge and BWH/MGH external sections), longitudinal paired primary–recurrent GLASS gliomas (n = 39 pairs), a "
        "recurrent GBM anti-PD-1 trial (GSE121810, n = 29), pan-glioma expression cohorts (n = 1,113 across TCGA-GBMLGG, "
        "GSE16011, GSE4412, and GSE7696; survival meta-analysis n = 925 including CPTAC-GBM), and 72-patient glioma tissue "
        "microarray multiplex immunofluorescence (TMA mIF).",
        bold_prefix="Methods: ",
    )
    add_body(
        doc,
        "An exploratory four-tier proteomics-to-single-cell funnel prioritized seven myeloid-enriched biomarkers, led by C1QB "
        "(95.3% myeloid coverage; specificity index 0.753; CPTAC-GBM protein–mRNA r = 0.722, P = 3.23e-17). Consensus NMF "
        "(K = 8, cosine stability = 0.9999) resolved complement–antigen-presentation programs (MP1/MP3) robust to C1QA/B/C "
        "removal (r = 0.987, P < 1e-16) and associated with IRF5, CEBPD, NFKB, SPI1, MAF, and MAFB regulons. In TCGA-GBMLGG "
        "(n = 628), complement–TAM scores retained strong partial correlation with MES1 after adjusting for pan-myeloid "
        "abundance (AIF1/CD68/CSF1R/TYROBP/PTPRC), WHO grade, IDH/1p19q, and glucocorticoid-response signatures (partial "
        "r = 0.415, P < 1e-16; glucocorticoid VIF = 1.114, unique Delta R2 = 0.45%), although residual confounding by actual "
        "corticosteroid exposure cannot be excluded. Across 23 single-cell tumors, C1QB+ TAM fraction coupled positively to "
        "both MES2 (r = 0.658, FDR = 0.0052) and MES1 (r = 0.586, FDR = 0.0078) mesenchymal states and inversely to OPC-like "
        "cells (r = -0.548, FDR = 0.0114), replicating at the CPTAC-GBM protein level (C1QB vs. MES1 protein r = 0.559, "
        "P = 1.84e-09). Across all 11/11 independent Visium GBM patients using a unified C1Q-removed 9-gene score, spatial "
        "coupling with MES1 was consistently positive (mean r = 0.389, patient-level Wilcoxon P = 9.77e-04; leave-one-patient-"
        "out range 0.371–0.404; MISTy spatial-block CV Ridge R2 gain +0.091), enriched near transcriptionally inferred "
        "vascular-associated regions (0–150 um). In paired GLASS gliomas (n = 39 pairs), within-patient longitudinal changes "
        "in C1Q-removed TAM scores co-varied strongly with Delta MES1 (r = 0.725, P = 1.79e-07) and Delta HAVCR2 (r = 0.840, "
        "P = 2.25e-11). Single-cell lineage mapping revealed that 96.5% of intratumoral HAVCR2 (TIM-3) derives from myeloid "
        "cells rather than T/NK cells (1.64%), and in GSE121810 (exact df = 25), C1Q-removed TAM scores independently tracked "
        "myeloid-linked HAVCR2 (partial r = 0.816, P < 1e-06), PD-L2 (partial r = 0.546, P = 0.0032), and MHC-II (partial "
        "r = 0.611, P = 0.0007) but not HAVCR2-excluded T-cell exhaustion (partial r = 0.046, P = 0.819); no significant "
        "difference was detected between neoadjuvant and adjuvant pembrolizumab arms (P = 0.711). Survival meta-analysis "
        "(n = 925) confirmed pan-glioma prognostic escalation (TCGA multivariable HR = 1.20, P = 0.031) alongside neutral "
        "stratification within pure WHO IV GBM (pooled n = 329, HR = 1.06, P = 0.320), while 72-patient TMA mIF verified "
        "grade-dependent C1QB/IBA1/CD68 enrichment (P = 0.008).",
        bold_prefix="Results: ",
    )
    add_body(
        doc,
        "Complement-enriched myeloid programs exhibit reproducible spatial and longitudinal coupling with mesenchymal glioma "
        "states and a myeloid-centered HAVCR2/PD-L2/MHC-II immunoregulatory microenvironment. All harmonized resources are "
        "accessible via GlioNexus (https://glionexus.me/).",
        bold_prefix="Conclusions: ",
    )
    add_body(
        doc,
        "Glioma; Glioblastoma; C1QB; Complement myeloid program; Mesenchymal glioma states; Spatial transcriptomics; "
        "GLASS longitudinal co-variation; CPTAC proteomics; HAVCR2.",
        bold_prefix="Keywords: ",
    )

    # 1. INTRODUCTION
    add_heading_1(doc, "1. Introduction")
    add_body(
        doc,
        "Diffuse gliomas—culminating in isocitrate dehydrogenase (IDH)-wildtype glioblastoma (GBM, WHO grade IV)—remain "
        "among the most aggressive human malignancies despite maximal resection and chemoradiotherapy [1–3]. Myeloid cells, "
        "comprising brain-resident microglia and monocyte-derived tumor-associated macrophages (TAMs), constitute up to half "
        "of the GBM cellular mass and are tightly linked to mesenchymal tumor plasticity and immune remodeling [4–6]. Recent "
        "single-cell and spatial atlases—including Miller et al. (Nature 2025) [25] and Greenwald et al. (Cell 2024) [15]—"
        "demonstrated that glioma myeloid cells organize into shared transcriptional programs spanning complement activation, "
        "lipid metabolism, hypoxia, and corticosteroid-responsive immunomodulation."
    )
    add_body(
        doc,
        "Although C1q components (C1QA, C1QB, C1QC) are broadly expressed across brain myeloid cells [7–9], translating "
        "complement-associated myeloid states into biologically grounded insights requires resolving three core questions: "
        "(i) What transcriptional program and upstream regulatory network does C1QB anchor, and to what extent does its "
        "association with mesenchymal glioma states persist after controlling for overall myeloid infiltration and "
        "transcriptional glucocorticoid-response signatures? (ii) How do complement-enriched myeloid programs co-distribute "
        "spatially with malignant cell states across independent medical centers and vascular/hypoxic microregions? "
        "(iii) Do complement-enriched myeloid programs longitudinally co-vary with mesenchymal states and HAVCR2-linked "
        "immunoregulatory features from primary tumor to recurrence within the same patients? We address these questions "
        "through an integrated proteomic, single-cell, dual-center spatial, longitudinal, and clinical framework."
    )

    # 2. MATERIALS AND METHODS
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Signature Definitions, Proteomics Discovery Funnel, and CPTAC-GBM Validation")
    add_body(
        doc,
        "To ensure full reproducibility and eliminate terminological ambiguity, all gene signatures and computational scores "
        "used across modalities are explicitly defined in Table 1. Exploratory iTRAQ proteomics profiled WHO grade I–IV "
        "gliomas versus normal brain (n = 3/group; 1,040 mapped proteins) [11]. An exploratory four-tier prioritization filter "
        "sequentially applied: Tier 1 WHO IV protein upregulation (FC >= 2.0 vs. normal; n = 442; clusterProfiler GO-BP); "
        "Tier 2 TCGA-GBMLGG RNA upregulation (WHO IV vs. II, log2FC >= 0.5, BH-adjusted P < 0.01; n = 130); Tier 3 nominal "
        "adverse overall survival in complete-case TCGA-GBMLGG multivariable Cox models (n = 628, adjusted for age, WHO "
        "grade, IDH/1p19q subtype, and sex; HR > 1.0, nominal P < 0.05, with Benjamini–Hochberg FDR across all 420 tested "
        "Tier-1 proteins reported transparently; n = 29); and Tier 4 single-cell myeloid specificity across 122,591 clean "
        "cells (excluding 534 Myeloid_Endo_mix doublets; myeloid coverage >= 50%, SpecIdx >= 0.50; n = 7). External LC-MS/MS "
        "proteomic replication used CPTAC-GBM (Wang et al., Cancer Cell 2021 [26]; n = 99 matched TMT proteomics, RNA-seq, "
        "and clinical follow-up via cBioPortal gbm_cptac_2021)."
    )

    add_academic_table(
        doc,
        "Table 1. Explicit definitions and gene compositions of all transcriptional and proteomic signatures.",
        ["Signature / Metric", "Exact Gene Set / Operational Definition", "Scoring Formula"],
        [
            ["C1QB+ TAM (12-gene)", "C1QB, C1QA, C1QC, C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB", "Mean of gene-wise Z-scores (bulk) or log1p mean (Visium)"],
            ["C1Q-removed (9-gene)", "C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB (excluding C1QA/B/C)", "Mean of gene-wise Z-scores / log1p mean (sensitivity control)"],
            ["Complement (4-gene)", "C1QA, C1QB, C1QC, C3", "Mean of gene-wise Z-scores"],
            ["Pan-Myeloid Control (5-gene)", "AIF1, CD68, CSF1R, TYROBP, PTPRC (CPTAC prot: AIF1, CD68, CSF1R, ITGAM, ITGB2)", "Mean of gene-wise Z-scores (abundance covariate)"],
            ["Glucocorticoid Proxy (7-gene)", "FKBP5, TSC22D3, DUSP1, ZBTB16, PER1, SGK1, ERRFI1", "Mean of gene-wise Z-scores (exploratory transcriptional proxy)"],
            ["T-Cell Total / T-Exh (no HAVCR2)", "T-Total: CD3D, CD3E, CD8A | T-Exh (no HAVCR2): PDCD1, LAG3, TIGIT, TOX, ENTPD1, CXCL13", "Mean of gene-wise Z-scores / single-cell log1p mean in CD8A+ T"],
            ["Vascular / Hypoxia Landmarks", "Vasc: PECAM1, CLDN5, VWF, RGS5, COL4A1, PDGFRB, ACTA2, CDH5, ENG, MCAM | Hypox: VEGFA, LDHA, HILPDA, ADM, BNIP3, ENO1, PGK1, SLC2A1, CA9, NDRG1", "Top 10% spots per slice (sensitivity tested at 5%, 10%, 15%, 20%)"],
            ["Single-Cell Myeloid Thresholds", "C1QB_high: log1p(C1QB) > median across all 59,103 myeloid cells | TAM_C1QB_total: sum of RCTD weights for TAM_C1QB_CD163 + TAM_C1QB_SPP1 + TAM_C1QB_MKI67", "Exact single-cell / RCTD definitions"],
        ],
    )

    add_heading_2(doc, "2.2 Single-Cell Harmonization, NMF, Confounding, HAVCR2 Lineage Audit, and Neftel States")
    add_body(
        doc,
        "Three public human glioma scRNA-seq cohorts (GSE162631 [12], GSE182109 [13], GSE173278 tissue-only [14]) were "
        "harmonized via Seurat v5.3 and Harmony [21] (123,125 singlets; 122,591 clean cells after excluding 534 doublets; "
        "59,103 myeloid cells across 14 subclusters; 53,169 malignant glioma cells validated by Chr7+/Chr10- CNV proxy vs. "
        "diploid reference lineages, Wilcoxon P < 2.2e-16). Malignant cells were scored for all canonical Neftel states "
        "(MES1, MES2, AC-like, OPC-like, NPC-like) [27], and donor-level Spearman correlations with bootstrap 95% CIs (2,000 "
        "resamples) and Benjamini–Hochberg FDR were computed across all 23 tumors with >=50 myeloid and >=50 malignant cells. "
        "Consensus NMF (K = 6–10 across 5 random seeds on 2,034 HVGs plus canonical markers; cosine stability = mean best-match "
        "Hungarian cosine similarity across seeds = 0.9999 at K = 8) resolved eight myeloid programs. Upstream TF activities "
        "(682 TFs) were inferred with decoupler ULM against CollecTRI (40,634 deduplicated edges [30]). Cellular origins of "
        "HAVCR2 (TIM-3) and classic T-cell exhaustion markers were quantified across all six clean lineages, and intrinsic "
        "CD8+ T-cell exhaustion (excluding HAVCR2) was evaluated inside CD8A+ T cells. Glucocorticoid confounding was "
        "evaluated via donor correlation (n = 27), TCGA-GBMLGG multivariable OLS with Variance Inflation Factors (VIFs) and "
        "nested Delta R2 variance partitioning (n = 628), and low-glucocorticoid (bottom-50%) stratified checks."
    )

    add_heading_2(doc, "2.3 Dual-Center Spatial Transcriptomics, Anti-Pseudoreplication, MISTy, and SpaTrack")
    add_body(
        doc,
        "We analyzed 15 Visium sections from 11 independent GBM patients across two medical centers in GSE237183 [15]: Zurich "
        "(4 patients, 8 paired Core/Edge slices, 13,311 spots, full-mode spacexr RCTD [16]) and BWH/MGH external sections "
        "(7 independent patients, 7 slices, 16,475 spots). To prevent spot-level or slice-level pseudoreplication, we "
        "(i) applied a unified C1Q-removed 9-gene score across all 11 independent patients, aggregating paired slices to the "
        "patient level and evaluating patient-level Wilcoxon tests and leave-one-patient-out (LOPO) stability; (ii) verified "
        "Zurich Core-vs-Edge Mg_Homeostatic depletion via both patient-level paired tests (paired t-test and exact paired "
        "Wilcoxon signed-rank test on n = 4 pairs) and spot-level linear mixed-effects models (LMM) with patient random "
        "intercepts; and (iii) tested vascular distance gradients across top 5%, 10%, 15%, and 20% vascular landmark "
        "thresholds. MISTy multi-view modeling [28] used 5-fold geographic spatial-block CV across Intraview (0 um), "
        "Juxtaview (<=130 um), and Paraview (130–450 um). Spatial trajectories used SpaTrack [17]."
    )

    add_heading_2(doc, "2.4 GLASS Longitudinal Pairing, Anti-PD-1 Exact Partial Correlation, Meta-Analysis, and TMA mIF")
    add_body(
        doc,
        "Longitudinal primary-to-recurrent co-variation was assessed in GLASS (difg_glass_2019 via cBioPortal [31]; n = 39 "
        "patients with strictly matched Primary [-TP] and Recurrent [-R1/-R2] RNA-seq). In GSE121810 (Cloughesy et al., "
        "Nature Medicine 2019 [29]; 14 neoadjuvant vs. 15 adjuvant-only pembrolizumab rGBM patients; log2-CPM), group "
        "comparisons report medians, median differences with bootstrap 95% CIs, and two-sided Mann–Whitney P-values, while "
        "rank-based partial Spearman correlations enforce exact covariate-adjusted degrees of freedom (df = n - 2 - k; "
        "df = 25 for k = 2 covariates [T-cell total + GC] and df = 24 for k = 3 covariates [+ Total Myeloid]). LIANA "
        "five-algorithm crosstalk [18] and drug2cell ChEMBL screening [19] were performed as exploratory nominations. "
        "Bulk expression/grade validation spanned n = 1,113 glioma samples across four cohorts (TCGA-GBMLGG n = 664, "
        "Gravendeel GSE16011 n = 284 [WHO grade validation], Freije GSE4412 n = 85 tumor specimens from 74 HGG patients, and "
        "Murat GSE7696 n = 80 GBM) [20, 22–24], whereas survival meta-analysis spanned n = 925 samples across TCGA-GBMLGG "
        "(n = 664; WHO IV subset n = 153), Freije GSE4412 (n = 85), Murat GSE7696 (n = 80), and CPTAC-GBM proteomics (n = 96). "
        "Tissue validation used our 72-patient WHO I–IV TMA mIF cohort (DAPI, IBA1, C1QB, CD68)."
    )

    # 3. RESULTS
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Study Architecture, Exploratory Proteomics Funnel, and CPTAC-GBM Replication")
    add_body(
        doc,
        "Our multi-omic design and complete discovery/validation cohort inventory are summarized in Fig. 1A–B. Across 1,040 "
        "mapped proteins in our exploratory WHO I–IV iTRAQ dataset, 442 proteins were upregulated in WHO IV GBM (FC >= 2.0), "
        "strongly enriched for humoral immune response (adjusted P = 6.64e-12) and classical complement activation (adjusted "
        "P = 4.90e-10; Fig. 1C–D). Sequential exploratory filtering with TCGA-GBMLGG RNA concordance (n = 130), nominal "
        "multivariable Cox risk (n = 29; C1QB nominal P = 0.0199, exploratory BH-FDR across 420 Tier-1 genes = 0.267), and "
        "single-cell myeloid specificity (122,591 clean cells) prioritized seven myeloid-enriched candidates (C1QB, C1QC, "
        "APOC1, TYMP, SERPINA1, LYZ, ITGAM), with C1QB showing the highest myeloid coverage (95.3%, SpecIdx = 0.753; "
        "Fig. 1E–F). In external CPTAC-GBM LC-MS/MS proteomics (n = 99; Fig. 6A–B), C1QB exhibited strong protein–mRNA "
        "concordance (r = 0.722, P = 3.23e-17) alongside GPNMB (r = 0.870), CD163 (r = 0.870), ITGAM (r = 0.867), TYMP "
        "(r = 0.832), SPP1 (r = 0.744), LYZ (r = 0.692), and C1QC (r = 0.615), forming a synchronized Complement–Myeloid–"
        "MES1 protein co-variation module."
    )

    add_heading_2(doc, "3.2 Single-Cell Myeloid Programs, Total Myeloid Control, and Glucocorticoid Confounding")
    add_body(
        doc,
        "Across 123,125 harmonized single cells (Fig. 2A–D), C1QB localized predominantly to the myeloid lineage. Subclustering "
        "59,103 myeloid cells resolved 14 states (Fig. 2E), with C1QB_high myeloid cells doubling from Normal (30.5%) and LGG "
        "(31.1%) to ndGBM (61.0%) and rGBM (55.5%). Consensus NMF (K = 8, cosine stability = 0.9999; Fig. 3A–C) resolved "
        "reproducible complement–APC programs (MP1_Complement_APC and MP3_Complement_APC_2) that remained intact after "
        "removing C1QA/B/C (full vs. C1Q-removed r = 0.987, P < 1e-16; NMF usage vs. C1Q-removed r = 0.822, P < 1e-16) and "
        "aligned with IRF5 (r = 0.684), CEBPD (r = 0.633), NFKB (r = 0.590), SPI1, MAF, and MAFB CollecTRI regulons "
        "(Fig. S1), contrasting with IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes."
    )
    add_body(
        doc,
        "Because C1QB is expressed in 95.3% of myeloid cells, we explicitly tested whether complement–TAM scores carry "
        "information beyond total myeloid abundance (Table 2). In TCGA-GBMLGG (n = 628), controlling simultaneously for "
        "pan-myeloid abundance (AIF1/CD68/CSF1R/TYROBP/PTPRC), WHO grade, IDH/1p19q status, and glucocorticoid-response "
        "scores preserved highly significant partial correlations with MES1 for C1QB alone (partial r = 0.306, P < 1e-14), "
        "Complement 4-gene (partial r = 0.388, P < 1e-16), C1QB+ TAM 12-gene (partial r = 0.415, P < 1e-16), and C1Q-removed "
        "9-gene (partial r = 0.395, P < 1e-16). In pure-GBM CPTAC proteomics (n = 99), controlling for pan-myeloid proteins "
        "attenuated the partial correlation (C1QB partial r = 0.131, P = 0.199; Complement 4-gene partial r = 0.185, "
        "P = 0.069), indicating that within established GBM, complement protein abundance partially co-varies with overall "
        "macrophage density. Regarding corticosteroid confounding [25], MP7_Glucocorticoid segregated from complement "
        "programs at single-cell resolution (MP3 vs. GC r = -0.43; donor-level n = 27, r = 0.172, P = 0.392; Fig. 3D–E), "
        "all TCGA OLS VIFs were modest (GC VIF = 1.114; Pan-Myeloid VIF = 2.197; Grade VIF = 2.049; Hypoxia VIF = 2.852; "
        "MES1 VIF = 5.431), and nested variance partitioning assigned 63.4% unique Delta R2 to Tumor+MES1+Hypoxia versus "
        "0.45% to the glucocorticoid proxy (GC x Hypoxia P = 0.580; Fig. 3F), with persistence in bottom-50% low-GC strata "
        "(TCGA r = 0.765; CPTAC r = 0.477; GSE121810 TIM-3 r = 0.925). Nevertheless, the observed associations persisted "
        "after adjustment for transcriptional glucocorticoid-response signatures, although residual confounding by actual "
        "corticosteroid exposure cannot be excluded."
    )

    add_heading_2(doc, "3.3 Multimodal and Longitudinal Coupling with Mesenchymal Glioma States")
    add_body(
        doc,
        "Across 53,169 CNV-validated malignant glioma cells (Chr7+/Chr10- proxy +0.182 vs. -0.024 diploid reference, "
        "Wilcoxon P < 2.2e-16; Fig. 4A–C), complete five-state donor-level analysis across 23 independent tumors (with "
        "bootstrap 95% CIs and BH-FDR; Table 2) demonstrated strong positive coupling of C1QB+ TAM fraction with both "
        "mesenchymal states—MES2 score (r = 0.658, 95% CI 0.293–0.870, P = 0.00086, FDR = 0.0052; Fig. 4D), MES1 score "
        "(r = 0.586, 95% CI 0.172–0.851, P = 0.0039, FDR = 0.0078), and total MES-like fraction (r = 0.578, 95% CI "
        "0.130–0.852, P = 0.0039, FDR = 0.0078)—contrasting with significant inverse coupling to OPC-like cells (r = -0.548, "
        "95% CI -0.821 to -0.091, P = 0.0076, FDR = 0.0114) and null associations with AC-like (r = 0.239, FDR = 0.271) and "
        "NPC-like (r = -0.315, FDR = 0.171) states. Within-myeloid pan-myeloid-normalized pseudobulk C1QB showed a weaker "
        "positive direction (r = 0.253, P = 0.243). In external CPTAC-GBM proteomics (n = 99; Fig. 6C), C1QB protein coupled "
        "positively to MES1 (r = 0.559, P = 1.84e-09) and MES2 (r = 0.217, P = 0.031) proteins and inversely to NPC proteins "
        "(r = -0.281, P = 0.0048). In paired primary-to-recurrent GLASS gliomas (n = 39 pairs; Fig. 6D), cohort-wide medians "
        "did not shift uniformly at recurrence (paired Wilcoxon P = 0.90), whereas within-patient longitudinal changes in "
        "C1Q-removed TAM scores co-varied strongly with Delta MES1 (r = 0.725, P = 1.79e-07) and Delta HAVCR2 (r = 0.840, "
        "P = 2.25e-11)."
    )

    add_heading_2(doc, "3.4 Dual-Center Spatial Coupling Across 11 Independent GBM Patients, Distance Gradients, and MISTy")
    add_body(
        doc,
        "To prevent spot- or slice-level pseudoreplication, we evaluated all 15 Visium sections from 11 independent GBM "
        "patients (Zurich: 4 patients / 8 paired slices; BWH/MGH: 7 independent patients / 7 slices; Fig. 5A and Fig. S2–S3) "
        "using a unified C1Q-removed 9-gene score. At the independent patient level (Table 2), 11/11 patients exhibited "
        "positive spatial coupling with MES1 (mean r = 0.389, median = 0.365, patient-level Wilcoxon vs. 0: P = 9.77e-04; "
        "leave-one-patient-out mean r range 0.371–0.404; Zurich RCTD TAM_C1QB_total mean r = +0.136). In Zurich paired "
        "Core-vs-Edge sections, homeostatic microglia decreased in 4/4 patients (paired t-test t = -3.945, P = 0.029; exact "
        "paired Wilcoxon P = 0.125 [minimum possible for n = 4]; spot-level LMM with patient random intercept P = 3.10e-287). "
        "Unsupervised clustering across 13,311 Zurich spots resolved five multicellular spatial niches, with Niche N3 "
        "(vascular-associated C1QB+ TAM–MES1) enriched 2.5-fold in tumor cores (24.9% vs. 9.9% Edge; Fig. 5B–C)."
    )
    add_body(
        doc,
        "Distance GAM curves relative to transcriptionally inferred vascular landmarks (0–700 um; Fig. 5D–E) showed "
        "consistent enrichment of MES1 and complement-enriched TAMs within 0–150 um across both centers, robust across "
        "vascular landmark thresholds from top 5% to 20% (11-patient median C1QB r = -0.106 at 5%, -0.140 at 10%, -0.159 at "
        "15%, and -0.121 at 20%), whereas MES2 peaked inside hypoxic/necrotic cores (0–100 um) and SpaTrack resolved a "
        "border -> complement-vascular transition (C1QB GAM R2 = 0.173, FDR = 7.75e-16) -> hypoxic core cascade (Fig. S4). "
        "In 5-fold spatial-block CV MISTy modeling across 4 GBM cores (Fig. 5F), adding Juxtaview (<=130 um) and Paraview "
        "(130–450 um) context improved out-of-fold R2 from 0.240 to 0.274 (RF, absolute Delta R2 = +0.034) and from 0.196 "
        "to 0.287 (Ridge, absolute Delta R2 = +0.091, +46.1% relative), with >75% of MES1 importance arising from "
        "neighborhood views. Exploratory LIANA crosstalk and drug2cell screening nominated C1QB->C1QBP/LRP1, SPP1->CD44, "
        "APP->CD74, pegcetacoplan (C3), and pexidartinib (CSF1R) as candidate hypotheses (Fig. S5–S6)."
    )

    add_academic_table(
        doc,
        "Table 2. Summary of peer-review statistical audits: total myeloid control, 5-state Neftel coupling, HAVCR2 cellular origin, and 11-patient spatial validation.",
        ["Audit Domain", "Cohort / Unit", "Statistical Method", "Key Quantitative Result"],
        [
            ["Total Myeloid Control", "TCGA-GBMLGG (n = 628)", "Partial r (ctrl PanMye+Grade+IDH+GC)", "12g r=0.415; 9g r=0.395; C1QB r=0.306 (all P<1e-14)"],
            ["Total Myeloid Control", "CPTAC-GBM Prot (n = 99)", "Partial r (ctrl PanMye+GC)", "Comp 4g r=0.185 (P=0.069); C1QB r=0.131 (P=0.199)"],
            ["All 5 Neftel States", "scRNA Donors (n = 23)", "Spearman r (95% CI, BH-FDR)", "MES2 0.658 (FDR=0.005); MES1 0.586 (0.008); OPC -0.548 (0.011)"],
            ["11-Patient Unified Spatial", "Zurich (4) + BWH/MGH (7)", "Patient-level Wilcoxon & LOPO", "11/11 pos; mean r=0.389 (P=9.77e-4); LOPO [0.371, 0.404]"],
            ["HAVCR2 Cellular Origin", "122,591 Clean Single Cells", "Lineage transcript share (%)", "Myeloid 96.5% (68.5% pos) vs. T/NK 1.64% (18.6% pos)"],
            ["Anti-PD-1 Exact Partial r", "GSE121810 (n = 29, df = 25)", "Partial r (ctrl T-Total + GC)", "HAVCR2 0.816 (P<1e-6); PD-L2 0.546 (0.003); T-Exh no-HAVCR2 0.046 (0.819)"],
            ["Anti-PD-1 Arm Comparison", "GSE121810 (14 Neo vs 15 Adj)", "Median diff (95% CI), MWU P", "12g diff +0.312 (-0.839 to +0.844), P=0.711 (no sig. diff.)"],
            ["Survival Meta-Analysis", "4 Cohorts (n = 925 total)", "Univariate / IV-Pooled Cox HR", "TCGA Pan-Glioma HR=1.84 (P<1e-16); Pooled GBM (n=329) HR=1.06 (0.320)"],
        ],
    )

    add_heading_2(doc, "3.5 HAVCR2 Myeloid Origin, Anti-PD-1 Cohort Audit, Survival Meta-Analysis, and 72-Patient TMA mIF")
    add_body(
        doc,
        "Single-cell lineage mapping across 122,591 clean cells revealed that 96.51% of total intratumoral HAVCR2 (TIM-3) "
        "expression derives from myeloid cells (68.5% positive, mean 0.964), whereas T/NK cells account for only 1.64% "
        "(18.6% positive, mean 0.233; Table 2). Consistently, within pure CD8A+ T cells (1,238 cells; n = 10 donors with "
        ">=15 CD8+ T cells), an HAVCR2-excluded T-cell exhaustion score (PDCD1, LAG3, TIGIT, TOX, ENTPD1, CXCL13) showed no "
        "significant donor-level association with C1QB+ TAMs (r = 0.164, P = 0.657). Likewise, in GSE121810 (n = 29; exact "
        "df = 25 adjusting for T-cell total + GC; Fig. 6E), C1Q-removed TAM scores did not correlate with HAVCR2-excluded "
        "T-cell exhaustion (partial r = 0.046, P = 0.819), yet remained strongly associated with HAVCR2 (partial r = 0.816, "
        "P < 1e-06; even after additionally adjusting for total myeloid abundance: partial r = 0.731, df = 24, P < 1e-04), "
        "MHC-II/APC (partial r = 0.611, P = 0.0007), PD-L2/PDCD1LG2 (partial r = 0.546, P = 0.0032), and MES1 (partial "
        "r = 0.455, P = 0.0170). Between neoadjuvant (n = 14) and adjuvant-only (n = 15) pembrolizumab arms, no statistically "
        "significant difference was detected in C1QB+ TAM 12-gene scores (median 0.403 vs. 0.091; diff +0.312, 95% CI -0.839 "
        "to +0.844, Mann–Whitney P = 0.711) or C1Q-removed 9-gene scores (diff +0.272, 95% CI -0.611 to +0.808, P = 0.647)."
    )
    add_body(
        doc,
        "Across bulk pan-glioma expression cohorts (n = 1,113; Fig. S7), C1QB+ TAM scores escalated strongly with WHO grade "
        "in TCGA-GBMLGG (n = 664, P = 1.18e-29) and Gravendeel GSE16011 (n = 284, P = 5.07e-11). In the four-cohort survival "
        "meta-analysis (n = 925; Fig. 6F), C1QB+ TAMs predicted adverse OS across pan-glioma progression (TCGA-GBMLGG "
        "univariate HR = 1.84/SD, P < 1e-16; multivariable HR = 1.20, P = 0.031, C-index = 0.865; Freije GSE4412 [85 HGG "
        "specimens from 74 patients] HR = 1.30, P = 0.058), whereas within pure WHO IV GBM (TCGA-GBM n = 153, Murat GSE7696 "
        "n = 80, CPTAC-GBM proteomics n = 96; pooled n = 329, 248 deaths), the inverse-variance pooled hazard ratio was "
        "neutral (HR = 1.06, 95% CI 0.94–1.20, P = 0.320). Finally, 72-patient glioma TMA mIF confirmed progressive "
        "C1QB/IBA1/CD68 enrichment across WHO grades I–IV (Kruskal–Wallis P = 0.008; Dunn's BH-adjusted P = 0.020 for WHO "
        "III/IV vs. I; Fig. 7), with interactive exploration available via GlioNexus (https://glionexus.me/)."
    )

    # 4. DISCUSSION
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "Our multi-omic, dual-center spatial, and longitudinal study establishes three rigorously audited findings while "
        "delineating clear interpretive boundaries. First, complement-enriched myeloid programs (anchored by C1QB and "
        "preserved after C1QA/B/C removal) consistently couple with mesenchymal glioma states (both MES1 and MES2, inversely "
        "with OPC-like cells) across single-cell donors (n = 23, FDR <= 0.0078), external CPTAC-GBM proteomics (n = 99, "
        "r = 0.559), all 11/11 independent Visium GBM patients using a unified 9-gene score (P = 9.77e-04; LOPO 0.371–0.404), "
        "and matched primary-to-recurrent GLASS gliomas (n = 39 pairs, longitudinal co-variation r = 0.725). In TCGA-GBMLGG, "
        "this coupling persists strongly after adjusting for pan-myeloid abundance (partial r = 0.415, P < 1e-16), whereas "
        "attenuation in pure-GBM CPTAC proteomics indicates that within grade IV tumors, complement protein levels partially "
        "reflect overall macrophage infiltration."
    )
    add_body(
        doc,
        "Second, our single-cell lineage audit resolves an important immunobiological pitfall: 96.5% of intratumoral HAVCR2 "
        "(TIM-3) in human GBM is expressed by myeloid cells rather than T cells (1.64%), and removing HAVCR2 abolishes the "
        "apparent bulk correlation with T-cell exhaustion in GSE121810 (partial r = 0.046, P = 0.819). Rather than marking "
        "intrinsic CD8+ T-cell exhaustion, complement-enriched TAMs define a myeloid-centered HAVCR2/PD-L2/MHC-II "
        "immunoregulatory microenvironment (all persisting after adjusting for T-cell, glucocorticoid, and total myeloid "
        "abundance). Furthermore, because GSE121810 is a small cohort (14 neoadjuvant vs. 15 adjuvant patients), the absence "
        "of a statistically significant difference between arms (P = 0.711) should not be interpreted as proof of anti-PD-1 "
        "resistance, and exploratory drug2cell nominations (pegcetacoplan, pexidartinib) remain hypothesis-generating."
    )
    add_body(
        doc,
        "Several limitations must be transparently noted. First, all spatial, longitudinal, and communication analyses are "
        "observational; within-patient GLASS delta correlations represent longitudinal co-variation that may still be "
        "influenced by changes in tumor purity, sampling region, or chemoradiotherapy rather than direct causal co-evolution. "
        "Second, vascular microregion enrichment was inferred from transcriptional vascular signatures and RCTD endothelial/"
        "pericyte weights; our 72-patient TMA mIF validated WHO grade escalation of C1QB/IBA1/CD68 but did not include "
        "CD31/CD34 or CD44/CHI3L1 co-staining, which will be required for direct histological confirmation of perivascular "
        "co-localization. Third, glucocorticoid confounding was assessed via transcriptional proxies (VIF = 1.114), so "
        "residual confounding by actual perioperative dexamethasone dosing cannot be excluded. Fourth, survival meta-analysis "
        "confirms that C1QB+ TAM prognostic stratification operates across pan-glioma grade progression rather than within "
        "homogeneous WHO IV GBM alone (pooled HR = 1.06, P = 0.320), and Freije GSE4412 includes 85 tumor specimens from 74 "
        "patients."
    )

    # 5. CONCLUSIONS & DECLARATIONS
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "Complement-enriched myeloid programs exhibit reproducible spatial coupling across 11 independent GBM patients and "
        "longitudinal primary-to-recurrent co-variation with mesenchymal glioma states and a myeloid-centered HAVCR2/PD-L2/"
        "MHC-II immunoregulatory microenvironment. Together with the open-access GlioNexus platform, these audited "
        "multi-omic resources establish a rigorous foundation for future histological and functional studies of complement–"
        "myeloid remodeling in glioma."
    )

    add_heading_1(doc, "Declarations")
    add_body(
        doc,
        "Approved by the Ethics Committee of Xiangya Hospital of Central South University (201306364) and Shandong First "
        "Medical University (R202211090133) in accordance with the Declaration of Helsinki; written informed consent was "
        "obtained from all participants.",
        bold_prefix="Ethics approval and consent to participate: ",
    )
    add_body(
        doc,
        "Public datasets are available from NCBI GEO (GSE162631, GSE182109, GSE173278, GSE237183, GSE16011, GSE4412, GSE7696, "
        "GSE121810), cBioPortal/PDC (gbm_cptac_2021, difg_glass_2019), UCSC Xena (TCGA-GBMLGG), and GlioNexus "
        "(https://glionexus.me/).",
        bold_prefix="Availability of data and materials: ",
    )
    add_body(doc, "The authors declare that they have no competing interests.", bold_prefix="Competing interests: ")
    add_body(
        doc,
        "Supported by Shandong Provincial Taishan Scholar Engineering Project Special Funds (tstp20221143 to X.Z.), NSFC "
        "(82203592 to N.L.), and Shandong First Medical University Emerging Strategic Fields Project (202403).",
        bold_prefix="Funding: ",
    )

    # REFERENCES
    add_heading_1(doc, "References")
    refs = [
        "1. Ostrom QT, Price M, Neff C, et al. CBTRUS Statistical Report. Neuro Oncol. 2023;25(Suppl 4):iv1–iv99.",
        "2. Louis DN, Perry A, Wesseling P, et al. The 2021 WHO Classification of Tumors of the CNS. Neuro Oncol. 2021;23(8):1231–1251.",
        "3. Ceccarelli M, Barthel FP, Malta TM, et al. Molecular profiling of diffuse glioma. Cell. 2016;164(3):550–563.",
        "4. Klemm F, Maas RR, Bowman RL, et al. Interrogation of the microenvironmental landscape in brain tumors. Cell. 2020;181(7):1643–1660.",
        "5. Friebel E, Kapolou K, Unger S, et al. Single-cell mapping of human brain cancer immune cells. Cell. 2020;181(7):1626–1642.",
        "6. Hambardzumyan D, Gutmann DH, Kettenmann H. Microglia and macrophages in glioma. Nat Neurosci. 2016;19(1):20–27.",
        "7. Roumenina LT, Daugan MV, Petitprez F, et al. Context-dependent roles of complement in cancer. Nat Rev Cancer. 2019;19(12):698–715.",
        "8. Bulla R, Tripodo C, Rami D, et al. C1q acts as a cancer-promoting factor. Nat Commun. 2016;7:10346.",
        "9. Reis ES, Mastellos DC, Ricklin D, et al. Complement in cancer. Nat Rev Immunol. 2018;18(1):5–18.",
        "10. Ghoshdastider U, Sendoel A. Pan-cancer posttranscriptional regulation. Cell Rep. 2023;42(10):113172.",
        "11. Rauniyar N, Yates JR 3rd. Isobaric labeling quantitative proteomics. J Proteome Res. 2014;13(12):5293–5309.",
        "12. Xie Y, He L, Lugano R, et al. Endothelial cells in human glioblastoma. JCI Insight. 2021;6(15):e150861.",
        "13. Abdelfattah N, Kumar P, Wang C, et al. Single-cell analysis of human glioma and immune cells. Nat Commun. 2022;13(1):767.",
        "14. LeBlanc VG, Trinh DL, Aslanpour S, et al. Single-cell landscapes of primary glioblastomas. Cancer Cell. 2022;40(4):379–392.",
        "15. Greenwald AC, Darnell NG, Hoefflin R, et al. Multi-layered spatial organization of glioblastoma. Cell. 2024;187(10):2485–2501.",
        "16. Cable DM, Murray E, Zou LS, et al. Robust decomposition of cell type mixtures (RCTD). Nat Biotechnol. 2022;40(4):517–526.",
        "17. Shen X, Zuo L, Ye Z, et al. Spatial trajectories via optimal transport (SpaTrack). Cell Syst. 2024;15(6):521–535.",
        "18. Dimitrov D, Turei D, Garrido-Rodriguez M, et al. Comparison of cell-cell communication methods (LIANA). Nat Commun. 2022;13(1):3224.",
        "19. Kanemaru K, Cranley J, Muraro D, et al. Spatially resolved multiomics and drug2cell. Nature. 2023;619(7971):801–810.",
        "20. Liu J, Lichtenberg T, Hoadley KA, et al. TCGA pan-cancer clinical data resource. Cell. 2018;173(2):400–416.",
        "21. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for scalable single-cell analysis (Seurat v5). Nat Biotechnol. 2024;42(2):293–304.",
        "22. Gravendeel LA, Kouwenhoven MC, Gevaert O, et al. Intrinsic gene expression profiles of gliomas. Cancer Res. 2009;69(23):9065–9072.",
        "23. Freije WA, Castro-Vargas FE, Fang Z, et al. Gene expression profiling of gliomas. Cancer Res. 2004;64(18):6503–6510.",
        "24. Murat A, Migliavacca E, Gorlia T, et al. Self-renewal signature in glioblastoma. J Clin Oncol. 2008;26(18):3015–3024.",
        "25. Miller TE, El Farran CA, Couturier CP, et al. Programs, origins and immunomodulatory functions of myeloid cells in glioma. Nature. 2025;640(8060):1072–1082.",
        "26. Wang LB, Karpova A, Gritsenko MA, et al. Proteogenomic characterization of human glioblastoma (CPTAC). Cancer Cell. 2021;39(4):509–528.",
        "27. Neftel C, Laffy J, Filbin MG, et al. Cellular states, plasticity, and genetics for glioblastoma. Cell. 2019;178(4):835–849.",
        "28. Tanevski J, Flores ROR, Gabor A, et al. Explainable multiview spatial framework (MISTy). Genome Biol. 2022;23(1):97.",
        "29. Cloughesy TF, Mochizuki AY, Orpilla JR, et al. Neoadjuvant anti-PD-1 immunotherapy in recurrent glioblastoma. Nat Med. 2019;25(3):477–486.",
        "30. Muller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding regulons with CollecTRI. Nucleic Acids Res. 2023;51(20):10934–10949.",
        "31. Barthel FP, Johnson KC, Varn FS, et al. Longitudinal molecular trajectories of diffuse glioma in adults (GLASS). Nature. 2019;576(7785):112–120.",
    ]
    for ref in refs:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.2; p.paragraph_format.space_after = Pt(2.2)
        p.paragraph_format.left_indent = Inches(0.25); p.paragraph_format.first_line_indent = Inches(-0.25)
        r = p.add_run(ref); r.font.name = "Times New Roman"; r.font.size = Pt(9.8)

    # 7 MAIN FIGURES
    doc.add_page_break()
    add_heading_1(doc, "Main Figures (Figures 1–7)")
    add_figure_block(doc, "Fig1", "Figure 1. Multi-omic study architecture, cohort inventory, and exploratory four-tier proteomics convergence. ",
                     "(A–B) Study design and discovery/validation cohort inventory. (C) WHO I–IV vs. normal iTRAQ log2FC heatmap. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442). (E–F) Four-tier prioritization funnel converging on seven myeloid-enriched candidates led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753).")
    add_figure_block(doc, "Fig2", "Figure 2. Three-cohort global single-cell atlas (123,125 cells) and myeloid subclustering (59,103 cells). ",
                     "(A–D) Global UMAP across six lineages, C1QB density, C1Q score, and nine lineage markers. (E) Myeloid UMAP and marker dot plot resolving 14 states and GBM expansion of C1QB_high myeloid cells.")
    add_figure_block(doc, "Fig3", "Figure 3. Consensus NMF myeloid programs (K = 8), C1Q-removal sensitivity, and glucocorticoid variance partitioning. ",
                     "(A–C) Cross-seed stability (0.9999), subtype usage heatmap, and MP1_Complement_APC UMAP with C1QA/B/C-removal sensitivity (r = 0.987, P < 1e-16). (D–E) Inter-program correlations and donor-level GC check (n = 27, P = 0.392). (F) TCGA-GBMLGG variance partitioning (n = 628, GC VIF = 1.114, GC x Hypoxia P = 0.580): Tumor+MES1+Hypoxia 63.4% vs. GC proxy 0.45% unique Delta R2.")
    add_figure_block(doc, "Fig4", "Figure 4. Malignant glioma Neftel state architecture and donor-level mesenchymal coupling. ",
                     "(A) Horizontal raincloud of Chr7+/Chr10- CNV proxy vs. diploid reference (P < 2.2e-16). (B) Neftel 2D butterfly plot with 2D KDE contours (53,169 malignant cells). (C) Smooth alluvial flow across LGG -> ndGBM -> rGBM. (D) Donor-level coupling across 23 tumors linking C1QB+ TAM proportion to mean MES2 score (r = 0.658, FDR = 0.0052; MES1 r = 0.586, FDR = 0.0078; OPC r = -0.548, FDR = 0.0114).")
    add_figure_block(doc, "Fig5", "Figure 5. Dual-center spatial niches (15 slices, 11 patients), vascular/hypoxic distance gradients, and MISTy modeling. ",
                     "(A) Dual-center spatial coupling across Zurich (8 slices / 4 patients) and BWH/MGH (7 slices / 7 patients; unified 9-gene 11/11 patients positive, mean r = 0.389, P = 9.77e-04, LOPO 0.371–0.404). (B–C) Five multicellular niches and zh881t1 spatial map. (D–E) 0–700 um GAM distance gradients (robust across 5–20% vascular thresholds). (F) MISTy 5-fold spatial-block CV (RF Delta R2 = +0.034; Ridge Delta R2 = +0.091) and multi-view importance.")
    add_figure_block(doc, "Fig6", "Figure 6. External CPTAC-GBM proteomics, GLASS longitudinal co-variation, GSE121810 exact partial correlation, and stratified survival meta-analysis. ",
                     "(A–C) CPTAC-GBM (n = 99) protein–mRNA concordance (C1QB r = 0.722), Complement–Myeloid–MES1 protein module, and C1QB vs. MES1 protein coupling (r = 0.559, P = 1.84e-09). (D) GLASS matched primary-to-recurrent longitudinal co-variation (n = 39 pairs: Delta MES1 r = 0.725, P = 1.79e-07; Delta HAVCR2 r = 0.840, P = 2.25e-11). (E) GSE121810 exact partial correlations (df = 25, controlling for T-cell total + GC) confirming strong association with myeloid-derived HAVCR2 (0.816, P < 1e-06), MHC-II (0.611), PD-L2 (0.546), and MES1 (0.455) but not HAVCR2-excluded T-cell exhaustion (0.046, P = 0.819). (F) Stratified survival meta-analysis (n = 925 total; pooled pure WHO IV GBM n = 329, HR = 1.06, P = 0.320).")

    p_f7 = doc.add_paragraph(); p_f7.paragraph_format.space_before = Pt(10); p_f7.paragraph_format.space_after = Pt(4)
    r_f7 = p_f7.add_run("[INSERT ORIGINAL HIGH-RESOLUTION 72-PATIENT TMA MULTIPLEX IMMUNOFLUORESCENCE & GLIONEXUS PANELS HERE]")
    r_f7.bold = True; r_f7.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C); r_f7.font.size = Pt(10.5)
    add_body(
        doc,
        "(A–B) Representative mIF images (DAPI, IBA1, C1QB, CD68) across WHO I–IV gliomas. (C) Patient-level quantification "
        "across 72 TMA specimens (Kruskal–Wallis P = 0.008; Dunn's BH-adjusted P = 0.020 for WHO III/IV vs. I). (D–E) "
        "GlioNexus web platform (https://glionexus.me/).",
        bold_prefix="Figure 7. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform. ",
        space_after=10,
    )

    # 7 SUPPLEMENTARY FIGURES
    doc.add_page_break()
    add_heading_1(doc, "Supplementary Figures (Figures S1–S7)")
    for fk, tp, cb in [
        ("FigS1", "Supplementary Figure S1. Upstream CollecTRI transcription factor regulons across myeloid states (682 TFs). ", "ULM activity profiles contrasting IRF5/CEBPD/NFKB/SPI1/MAF/MAFB in C1QB+ TAMs against IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes."),
        ("FigS2", "Supplementary Figure S2. Pixel-aligned paired Core-vs-Edge Visium spatial atlas across all four Zurich GBM patients (8 slices). ", "Moran's I spatial clustering of C1QB alongside RCTD TAM_C1QB_total and Mg_Homeostatic weights."),
        ("FigS3", "Supplementary Figure S3. Paired regional quantification, cellular co-localization, and proximity L–R enrichment (<=130 um). ", "Core depletion of homeostatic microglia (4/4 patients; paired t-test P = 0.029; exact paired Wilcoxon P = 0.125; LMM P = 3.10e-287) and local proximity signaling."),
        ("FigS4", "Supplementary Figure S4. SpaTrack spatial optimal-transport trajectories and three-wave transcriptional cascade. ", "Left: spatial velocity streamlines, LAPs, and GAM curves across zh881t1, zh916t1, and zh1007nec. Right: narrowed three-wave cascade heatmap."),
        ("FigS5", "Supplementary Figure S5. Five-algorithm LIANA consensus TME crosstalk network (19,981 GBM TME cells). ", "Exploratory outgoing/incoming consensus signaling axes across 13 TME populations."),
        ("FigS6", "Supplementary Figure S6. Exploratory single-cell drug2cell ChEMBL prioritization and UMAP activity projections (59,103 myeloid cells). ", "Differential vulnerability across 2,158 ChEMBL drugs, top-20 subtype heatmap, and diverging UMAP activity projections."),
        ("FigS7", "Supplementary Figure S7. Multi-cohort pan-glioma expression and survival validation (TCGA-GBMLGG n = 664; Gravendeel GSE16011 n = 284). ", "WHO grade, IDH/1p19q stratification, pre-specified median-split OS/DSS curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865)."),
    ]:
        add_figure_block(doc, fk, tp, cb, width_in=6.2)

    doc.save(OUT_DOCX)
    print(f"Saved peer-review-hardened Word v9: {OUT_DOCX} ({os.path.getsize(OUT_DOCX)/1e6:.2f} MB)")


def build_cover_letter_v9():
    cl = """Dear Editor-in-Chief and Editorial Board,

We are pleased to submit our original research article entitled "Spatial and Longitudinal Coupling of Complement-Enriched Myeloid Programs and Mesenchymal States in Glioma" for consideration for publication in Journal of Translational Medicine [or: Journal of Neuroinflammation].

Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) immune microenvironment and have recently been mapped into shared functional programs across single-cell and spatial atlases (e.g., Miller et al., Nature 2025; Greenwald et al., Cell 2024). However, key translational questions remain: whether complement-enriched myeloid programs (anchored by C1QB) carry spatial and longitudinal coupling with mesenchymal glioma states beyond total myeloid infiltration and transcriptional glucocorticoid responses, and which cell lineages actually drive HAVCR2 (TIM-3) expression within this microenvironment.

To address these questions rigorously without relying on Mendelian randomization or overstated causal claims, we integrated exploratory WHO I–IV iTRAQ proteomics (1,040 mapped proteins), external CPTAC-GBM LC-MS/MS proteomics (n = 99), harmonized three-cohort scRNA-seq (123,125 singlets), dual-center Visium spatial transcriptomics across 11 independent GBM patients (15 slices, 29,786 spots), longitudinal paired primary–recurrent GLASS gliomas (n = 39 pairs), a recurrent GBM anti-PD-1 trial (GSE121810, n = 29), pan-glioma bulk validation (n = 1,113 expression; n = 925 survival meta-analysis), and 72-patient TMA multiplex immunofluorescence:

1. Cross-Platform Protein & Program Integrity: Exploratory four-tier filtering prioritized myeloid-enriched C1QB (CPTAC protein–mRNA r = 0.722, P = 3.23e-17), while consensus NMF (K = 8, stability = 0.9999) confirmed complement–APC programs robust to C1QA/B/C removal (r = 0.987) that retained independent MES1 association in TCGA-GBMLGG after adjusting for pan-myeloid abundance, grade, IDH/1p19q, and glucocorticoid proxies (partial r = 0.415, P < 1e-16; GC VIF = 1.114).
2. Patient-Level Dual-Center Spatial & Longitudinal Coupling: C1QB+ TAMs coupled positively to both MES2 (r = 0.658, FDR = 0.0052) and MES1 (r = 0.586, FDR = 0.0078) states and inversely to OPC-like cells (r = -0.548, FDR = 0.0114), replicated at the CPTAC-GBM protein level (r = 0.559, P = 1.84e-09), persisted across 11/11 independent Visium GBM patients using a unified C1Q-removed 9-gene score (mean r = 0.389, P = 9.77e-04; LOPO 0.371–0.404; MISTy Ridge Delta R2 = +0.091), and co-varied longitudinally within matched GLASS primary-to-recurrent pairs (n = 39 pairs: Delta MES1 r = 0.725; Delta HAVCR2 r = 0.840).
3. Myeloid Origin of HAVCR2 & Transparent Clinical Scope: Single-cell lineage mapping established that 96.5% of intratumoral HAVCR2 derives from myeloid cells (vs. 1.64% T/NK), clarifying that complement-enriched TAMs mark a myeloid-centered HAVCR2/PD-L2/MHC-II immunoregulatory microenvironment rather than intrinsic CD8+ T-cell exhaustion. Stratified survival meta-analysis (n = 925) and 72-patient TMA mIF (P = 0.008) define pan-glioma progression significance alongside transparent reporting of neutral pure-GBM OS (HR = 1.06, P = 0.320). All resources are openly accessible via GlioNexus (https://glionexus.me/).

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors approve the submission and declare no competing interests.

Sincerely,

Xianquan Zhan, M.D., Ph.D. (Corresponding Author)
Medical Science and Technology Innovation Center
Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
    with open(OUT_CL_MD, "w", encoding="utf-8") as f:
        f.write(cl.strip() + "\n")
    doc = Document()
    for s in doc.sections:
        s.top_margin = Inches(0.9); s.bottom_margin = Inches(0.9)
        s.left_margin = Inches(1.0); s.right_margin = Inches(1.0)
    for para in cl.strip().split("\n\n"):
        p = doc.add_paragraph(); p.paragraph_format.line_spacing = 1.35; p.paragraph_format.space_after = Pt(6)
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY if len(para) > 120 else WD_ALIGN_PARAGRAPH.LEFT
        r = p.add_run(para); r.font.name = "Times New Roman"; r.font.size = Pt(11)
    doc.save(OUT_CL_DOCX)
    print(f"Saved updated Cover Letter v9:\n  {OUT_CL_DOCX}\n  {OUT_CL_MD}")


if __name__ == "__main__":
    build_v9()
    build_cover_letter_v9()
