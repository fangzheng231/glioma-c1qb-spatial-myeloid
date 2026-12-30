#!/usr/bin/env python3
"""
09_build_manuscript_docx.py
Generate the complete, upgraded, publication-ready Word (.docx) manuscript
(MR-free, 4-tier proteomics-to-C1QB funnel + 3-cohort scRNA + paired Visium/RCTD +
SpaTrack + LIANA + drug2cell + multi-cohort bulk Cox + 72-patient TMA mIF + GlioNexus).
"""

import os
import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR  = os.path.join(BASE_DIR, "manuscript")
os.makedirs(OUT_DIR, exist_ok=True)
OUT_DOCX = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_Upgraded_v2.docx")

FIG_PATHS = {
    "Fig1": os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Fig1_Proteomics_Discovery_Funnel.png"),
    "Fig2": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig1_Global_Atlas_Style.png"),
    "Fig3": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig2_Myeloid_Style.png"),
    "Fig4A": os.path.join(BASE_DIR, "results", "04_spatial", "Fig3_Spatial_Core_vs_Edge_Paired.png"),
    "Fig4B": os.path.join(BASE_DIR, "results", "04_spatial", "Fig4_Spatial_Niche_and_LR.png"),
    "Fig5A": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "Fig5_SpaTrack_Spatial_Trajectory.png"),
    "Fig5B": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "Fig5B_SpaTrack_Gene_Cascade_Heatmap.png"),
    "Fig6": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig6_LIANA_TME_Crosstalk.png"),
    "Fig7A": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig7_drug2cell_C1QB_TAM_Therapeutics.png"),
    "Fig7B": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig7B_drug2cell_UMAP.png"),
    "Fig8": os.path.join(BASE_DIR, "results", "06_bulk_clinical", "Fig8_Bulk_Clinical_Validation.png"),
    "FigS3": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Validation_Paired.png"),
}


def set_cell_shading(cell, fill_hex):
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_table_borders(table):
    """Academic three-line table style (top/header bottom/table bottom borders)."""
    tblPr = table._tbl.tblPr
    borders = parse_xml(f'''
        <w:tblBorders {nsdecls("w")}>
            <w:top w:val="single" w:sz="12" w:space="0" w:color="111827"/>
            <w:bottom w:val="single" w:sz="12" w:space="0" w:color="111827"/>
            <w:insideH w:val="single" w:sz="4" w:space="0" w:color="D1D5DB"/>
            <w:left w:val="none"/>
            <w:right w:val="none"/>
            <w:insideV w:val="none"/>
        </w:tblBorders>
    ''')
    tblPr.append(borders)


def add_heading_1(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14)
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    r.bold = True
    r.font.name = "Times New Roman"
    r.font.size = Pt(13.5)
    r.font.color.rgb = RGBColor(0x11, 0x18, 0x27)
    return p


def add_heading_2(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(10)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    r.bold = True
    r.font.name = "Times New Roman"
    r.font.size = Pt(12)
    r.font.color.rgb = RGBColor(0x1F, 0x29, 0x37)
    return p


def add_body(doc, text, bold_prefix=None, space_after=6, italic=False):
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 1.5
    p.paragraph_format.space_after = Pt(space_after)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    if bold_prefix:
        rb = p.add_run(bold_prefix)
        rb.bold = True
        rb.font.name = "Times New Roman"
        rb.font.size = Pt(11.5)
    r = p.add_run(text)
    r.italic = italic
    r.font.name = "Times New Roman"
    r.font.size = Pt(11.5)
    return p


def add_academic_table(doc, title, headers, rows):
    pt = doc.add_paragraph()
    pt.paragraph_format.space_before = Pt(10)
    pt.paragraph_format.space_after = Pt(4)
    pt.paragraph_format.keep_with_next = True
    rt = pt.add_run(title)
    rt.bold = True
    rt.font.name = "Times New Roman"
    rt.font.size = Pt(10.5)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)

    # Header row
    hdr_cells = tbl.rows[0].cells
    for j, h in enumerate(headers):
        hdr_cells[j].text = ""
        p = hdr_cells[j].paragraphs[0]
        p.paragraph_format.space_before = Pt(3)
        p.paragraph_format.space_after = Pt(3)
        r = p.add_run(h)
        r.bold = True
        r.font.name = "Times New Roman"
        r.font.size = Pt(9.5)
        set_cell_shading(hdr_cells[j], "F3F4F6")
        hdr_cells[j].vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    # Data rows
    for i, row_data in enumerate(rows):
        cells = tbl.rows[i + 1].cells
        for j, val in enumerate(row_data):
            cells[j].text = ""
            p = cells[j].paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            r = p.add_run(str(val))
            r.font.name = "Times New Roman"
            r.font.size = Pt(9.0)
            if i % 2 == 1:
                set_cell_shading(cells[j], "FAFAFA")
            if str(val).startswith("C1QB"):
                r.bold = True
            cells[j].vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    sp = doc.add_paragraph()
    sp.paragraph_format.space_after = Pt(6)


def add_figure_block(doc, fig_key, caption_prefix, caption_text, width_in=6.3):
    path = FIG_PATHS.get(fig_key)
    if path and os.path.exists(path):
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(8)
        p_img.paragraph_format.space_after = Pt(4)
        p_img.paragraph_format.keep_with_next = True
        run = p_img.add_run()
        run.add_picture(path, width=Inches(width_in))

    p_cap = doc.add_paragraph()
    p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p_cap.paragraph_format.line_spacing = 1.25
    p_cap.paragraph_format.space_after = Pt(10)
    r1 = p_cap.add_run(caption_prefix)
    r1.bold = True
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(10)
    r2 = p_cap.add_run(caption_text)
    r2.font.name = "Times New Roman"
    r2.font.size = Pt(10)


def build_manuscript():
    doc = Document()

    # Page margins (1 inch)
    for section in doc.sections:
        section.top_margin = Inches(0.9)
        section.bottom_margin = Inches(0.9)
        section.left_margin = Inches(0.95)
        section.right_margin = Inches(0.95)

    # Default style
    normal_style = doc.styles["Normal"]
    normal_style.font.name = "Times New Roman"
    normal_style.font.size = Pt(11.5)

    # =========================================================================
    # TITLE PAGE
    # =========================================================================
    p_title = doc.add_paragraph()
    p_title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_title.paragraph_format.space_after = Pt(10)
    r_title = p_title.add_run(
        "Spatially Organized C1QB+ Tumor-Associated Macrophages Drive Glioma Progression, "
        "Microenvironmental Remodeling, and Therapeutic Vulnerability: An Integrative Multi-Omics "
        "and Multiplex Immunofluorescence Study"
    )
    r_title.bold = True
    r_title.font.name = "Times New Roman"
    r_title.font.size = Pt(15.5)
    r_title.font.color.rgb = RGBColor(0x11, 0x18, 0x27)

    add_body(doc, "Zheng Fang1,2, Na Li1, Yanjun Zhang1, Arshad Ali1,2, Wenqian Yin1,2,3, Bose Allben Akash1,2, Xianquan Zhan1,2,3*", space_after=4)
    add_body(doc, "1 Shandong Provincial Key Laboratory of Precision Oncology, Shandong Cancer Hospital and Institute, Shandong First Medical University & Shandong Academy of Medical Sciences, 440 Jiyan Road, Jinan 250117, China", space_after=2)
    add_body(doc, "2 Shandong Provincial Key Medical and Health Laboratory of Ovarian Cancer Multiomics, & Jinan Key Laboratory of Cancer Multiomics, School of Pharmaceutical Sciences, Shandong First Medical University & Shandong Academy of Medical Sciences, 6699 Qingdao Road, Jinan 250117, China", space_after=2)
    add_body(doc, "3 Laboratory of Cancer Proteoformics, School of Pharmaceutical Sciences, Shandong First Medical University & Shandong Academy of Medical Sciences, 6699 Qingdao Road, Jinan 250117, P.R. China", space_after=6)

    add_body(doc, "Spatially organized C1QB+ macrophages in glioma", bold_prefix="Running title: ", space_after=4)
    add_body(
        doc,
        "Xianquan Zhan, Shandong Provincial Key Laboratory of Precision Oncology, Shandong Cancer Hospital and Institute, "
        "Shandong First Medical University & Shandong Academy of Medical Sciences, 440 Jiyan Road, Jinan 250117, China. "
        "Email: yjzhan2011@gmail.com.",
        bold_prefix="*Corresponding author: ",
        space_after=4,
    )
    add_body(
        doc,
        "Zheng Fang (fangzheng5078@163.com); Na Li (qianshoulina@163.com); Yanjun Zhang (zyjj8890@163.com); "
        "Arshad Ali (aliarshad@sdfmu.edu.cn); Wenqian Yin (2628322674@qq.com); Bose Allben Akash (allbenakash46@gmail.com); "
        "Xianquan Zhan (yjzhan2011@gmail.com).",
        bold_prefix="Author emails: ",
        space_after=10,
    )

    # =========================================================================
    # ABSTRACT
    # =========================================================================
    add_heading_1(doc, "Abstract")
    add_body(
        doc,
        "Glioma progression is accompanied by profound myeloid remodeling within the tumor microenvironment (TME), "
        "yet bulk transcriptomic studies cannot resolve protein-level concordance, cellular lineage specificity, or spatial organization. "
        "Here, we established an unbiased, four-tier multi-omics convergence framework integrating in-house WHO grade I–IV iTRAQ "
        "quantitative proteomics, multi-cohort bulk clinical transcriptomics, three-cohort single-cell RNA sequencing (scRNA-seq), "
        "paired Visium spatial transcriptomics, spatial trajectory modeling, consensus ligand–receptor inference, single-cell "
        "pharmacogenomics, and tissue-level multiplex immunofluorescence (mIF).",
        bold_prefix="Background: ",
    )
    add_body(
        doc,
        "Grade-stratified iTRAQ proteomics (1,040 mapped differentially expressed proteins across WHO grades I–IV vs. normal brain) "
        "was intersected with TCGA-GBMLGG RNA-seq (n = 664), multivariable Cox regression adjusting for age, WHO grade, IDH/1p19q "
        "molecular subtype, and sex (n = 628), and a harmonized three-cohort glioma scRNA-seq atlas (GSE162631, GSE182109, GSE173278; "
        "123,125 singlet cells; 59,103 myeloid cells). Spatial architecture and dynamics were mapped across four paired glioblastoma "
        "patients (eight core/necrotic vs. infiltrative edge Visium sections; GSE237183) using RCTD deconvolution, exact hexagonal "
        "Moran's I, proximity signaling (<=130 um), and SpaTrack optimal-transport trajectories. TME crosstalk and single-cell drug "
        "vulnerabilities were evaluated via LIANA (five-algorithm rank aggregate) and drug2cell (2,158 ChEMBL agents), followed by "
        "external validation in Gravendeel (GSE16011, n = 284) and 72-patient glioma tissue microarray (TMA) mIF.",
        bold_prefix="Methods: ",
    )
    add_body(
        doc,
        "WHO grade IV upregulated proteins (n = 442) were predominantly enriched in humoral immunity (adjusted P = 6.64 x 10^-12) "
        "and classical complement activation (adjusted P = 4.90 x 10^-10). Sequential convergence across proteome upregulation (n = 442), "
        "RNA concordance (n = 130), independent multivariable Cox mortality risk (n = 29), and single-cell myeloid specificity (n = 7) "
        "unambiguously prioritized C1QB (WHO IV protein fold change = 6.83x; multivariable HR = 1.21, 95% CI: 1.03–1.42, P = 0.020; "
        "95.3% myeloid cell coverage). Within 59,103 myeloid cells (14 subclusters), C1QB_high cells expanded sharply from normal brain "
        "(30.5%) and LGG (31.1%) to newly diagnosed (61.0%) and recurrent GBM (55.5%), defining C1QB+ tumor-associated macrophage (TAM) "
        "states (CD163+, SPP1+, TREM2+, APOE+, MKI67+). Paired Visium analysis revealed universal spatial clustering of C1QB (8/8 sections, "
        "BH-adjusted P < 0.01) and depletion of homeostatic microglia from edge to core (paired P = 0.029). SpaTrack least-action-path "
        "reconstruction uncovered a three-wave spatial cascade from MBP+/PLP1+ brain border through a mid-trajectory perivascular "
        "complement wave (C1QA/B/C and COL4A1/COL3A1; C1QB GAM R^2 = 0.173, FDR = 7.75 x 10^-16) into a VEGFA+/LDHA+/SPP1+ hypoxic core. "
        "Critically, single-cell and spatial co-localization (r = 0.29) together with LIANA consensus signaling (C1QA->CD93, "
        "C1QB->C1QBP/LRP1, neutrophil S100A8/A9->ITGB2/CD68) demonstrated that bulk C1QB–FCGR3B co-expression reflects spatial immune-niche "
        "co-infiltration rather than cell-intrinsic binding. Single-cell drug2cell screening ranked the FDA-approved complement C3 inhibitor "
        "pegcetacoplan #1 overall (Wilcoxon Z = 62.04, P_adj < 10^-300) and prioritized pexidartinib (CSF1R), temsirolimus (mTOR/FKBP1A), "
        "and alpidem (TSPO) with selective activity in C1QB+ TAMs while sparing homeostatic microglia. A single-cell-derived 12-gene "
        "C1QB+ TAM signature rose stepwise across WHO grades (TCGA P = 1.18 x 10^-29; GSE16011 P = 5.07 x 10^-11) and IDH-wildtype "
        "subtypes (P = 1.31 x 10^-41), stratified overall survival (HR = 2.57, P = 5.93 x 10^-13) and disease-specific survival "
        "(HR = 2.81, P = 1.87 x 10^-13), and remained independently prognostic after multivariable adjustment (HR = 1.20, P = 0.031; "
        "C-index = 0.865). Finally, 72-patient TMA mIF confirmed C1QB localization in IBA1+ myeloid cells with significantly higher "
        "CD68+ proportions in WHO grades III–IV versus grade I (Kruskal–Wallis P = 0.008; Dunn adjusted P = 0.020), and all core "
        "analyses were deployed in the GlioNexus web platform (https://glionexus.me/).",
        bold_prefix="Results: ",
    )
    add_body(
        doc,
        "C1QB defines a spatially structured, perivascular-to-perinecrotic complement-enriched TAM niche that independently predicts "
        "adverse glioma outcomes and exposes actionable single-cell therapeutic vulnerabilities, providing a rigorous translational "
        "framework for targeting the glioma myeloid microenvironment.",
        bold_prefix="Conclusions: ",
    )
    add_body(
        doc,
        "glioma; glioblastoma; C1QB; tumor-associated macrophages; spatial transcriptomics; SpaTrack; single-cell RNA sequencing; "
        "drug2cell; multiplex immunofluorescence; GlioNexus",
        bold_prefix="Keywords: ",
        space_after=10,
    )

    doc.add_page_break()

    # =========================================================================
    # 1. INTRODUCTION
    # =========================================================================
    add_heading_1(doc, "1. Introduction")
    add_body(
        doc,
        "Diffuse gliomas—spanning lower-grade gliomas (WHO grades II–III) and glioblastoma (GBM, WHO grade IV)—remain among the most "
        "lethal primary central nervous system malignancies [1]. While the fifth edition of the World Health Organization Classification "
        "of Tumors of the Central Nervous System (WHO CNS5) established IDH mutation and 1p/19q codeletion as foundational diagnostic "
        "and prognostic determinants [2, 3], patients within identical molecular strata still exhibit marked heterogeneity in clinical "
        "trajectory and therapeutic response. Increasingly, this heterogeneity is recognized to be driven not only by tumor-cell-intrinsic "
        "alterations, but also by dynamic remodeling of the glioma tumor microenvironment (TME), in which myeloid cells—comprising "
        "brain-resident microglia and infiltrating monocyte-derived tumor-associated macrophages (TAMs)—can account for 30% to 50% of the "
        "entire cellular mass [4–6]."
    )
    add_body(
        doc,
        "Within this myeloid compartment, the classical complement cascade—initiated by the C1q complex (C1QA, C1QB, and C1QC)—has "
        "emerged as a critical regulator of synaptic pruning, phagocytic clearance, angiogenesis, and immunosuppressive polarization [7–9]. "
        "Although elevated complement expression has been reported in bulk glioma transcriptomes, three major methodological barriers "
        "have hindered translational clarity. First, mRNA abundance frequently diverges from steady-state protein expression due to "
        "post-transcriptional regulation and protein turnover [10], necessitating protein-level discovery across histologic grades. "
        "Second, bulk profiling conflates malignant cells, lost normal brain parenchyma, and infiltrating immune populations, leaving "
        "unresolved whether candidate prognostic markers reflect active myeloid remodeling or passive parenchymal displacement. "
        "Third, single-cell dissociation destroys histological architecture, obscuring how C1QB+ TAMs are spatially positioned relative "
        "to infiltrative borders, tumor vasculature, hypoxic/necrotic cores, and neighboring immune effectors, as well as which "
        "therapeutic agents selectively target pathogenic TAM states without damaging homeostatic brain microglia."
    )
    add_body(
        doc,
        "To resolve these questions without relying on unvalidated genetic-instrument assumptions, we constructed an integrated, "
        "multi-scale discovery and validation framework. Starting from in-house grade-stratified iTRAQ quantitative proteomics "
        "(normal brain vs. WHO grades I–IV) as an exploratory protein-level discovery layer, we applied a strict four-tier "
        "multi-omics convergence funnel combining proteome upregulation, TCGA-GBMLGG transcriptomic concordance, multivariable Cox "
        "independence (adjusting for age, WHO grade, IDH/1p19q subtype, and sex), and single-cell lineage specificity across 123,125 "
        "harmonized glioma single cells. This unbiased convergence pinpointed C1QB as the lead myeloid-specific complement marker. "
        "We then dissected C1QB+ TAM heterogeneity across 59,103 myeloid cells, mapped their regional architecture and optimal-transport "
        "spatial trajectories across paired GBM core and infiltrative edge Visium sections, reconstructed five-algorithm consensus "
        "cell–cell communication networks, performed single-cell ChEMBL drug repurposing, validated clinical stratification across "
        "independent bulk cohorts and a 72-patient glioma tissue microarray (TMA) by multiplex immunofluorescence (mIF), and made the "
        "integrative analytical resource accessible via GlioNexus (https://glionexus.me/)."
    )

    # =========================================================================
    # 2. MATERIALS AND METHODS
    # =========================================================================
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Study Design and Multi-Omics Cohorts")
    add_body(
        doc,
        "An overview of all proteomic, bulk transcriptomic, single-cell, spatial transcriptomic, and tissue validation cohorts "
        "integrated in this study is summarized in Table 1. Collection and use of in-house human glioma and non-tumor brain specimens "
        "were approved by the Ethics Committee of Xiangya Hospital of Central South University (approval no. 201306364) and the Medical "
        "Ethics Review Committee of Shandong First Medical University (approval no. R202211090133) in accordance with the Declaration "
        "of Helsinki, with written informed consent obtained from all participants or their legally authorized representatives. "
        "Publicly available datasets were analyzed in compliance with their respective access policies."
    )

    add_academic_table(
        doc,
        "Table 1. Summary of Multi-Omics and Tissue Cohorts Integrated in This Study",
        ["Modality", "Dataset / Cohort", "Sample / Cell Scale", "Primary Analytical Role"],
        [
            ["Quantitative Proteomics", "In-house iTRAQ (Normal + WHO I–IV)", "15 tissues (n = 3/group); 1,077 DEPs (1,040 genes)", "Exploratory protein-level discovery & GO enrichment (Fig. 1)"],
            ["scRNA-seq (Cohort 1)", "GSE162631 (Xie et al.)", "8 paired tissues (4 Normal, 4 ndGBM)", "Harmonized 3-cohort single-cell atlas (123,125 cells; Fig. 2–3)"],
            ["scRNA-seq (Cohort 2)", "GSE182109 (Abdelfattah et al.)", "14 tumors (4 LGG, 6 ndGBM, 4 rGBM)", "Harmonized 3-cohort single-cell atlas & LIANA / drug2cell"],
            ["scRNA-seq (Cohort 3)", "GSE173278 (LeBlanc et al., tissue only)", "10 primary GBM patient tissues", "Harmonized 3-cohort single-cell atlas (organoids excluded)"],
            ["Spatial Transcriptomics", "GSE237183 (Greenwald & Tirosh, Cell 2024)", "4 paired GBM patients (8 Visium slices; 13,311 spots)", "Paired Core vs. Edge RCTD, Moran's I, proximity L-R, SpaTrack (Fig. 4–5)"],
            ["Bulk RNA-seq (Primary)", "TCGA-GBMLGG (UCSC Xena + PanCanAtlas)", "664 primary tumors (628 complete multivariable)", "Tier 2–3 discovery, OS/DSS KM, Multivariable Cox (Fig. 1, 8)"],
            ["Bulk Microarray (Ext. 1)", "Gravendeel GSE16011 (GPL8542)", "284 samples (8 Normal, 276 WHO I–IV)", "External WHO grade I–IV expression validation (Fig. 8C)"],
            ["Bulk Microarray (Ext. 2–3)", "Freije GSE4412 & Murat GSE7696", "85 HGG & 80 TMZ+RT GBM patients", "Sensitivity analysis in homogeneous high-grade cohorts"],
            ["Protein In Situ Validation", "In-house Glioma TMA mIF", "72 patients (WHO I:16, II:18, III:19, IV:19)", "Protein-level C1QB/IBA1/CD68 colocalization across grades (Fig. 9)"],
        ],
    )

    add_heading_2(doc, "2.2 Exploratory Grade-Stratified iTRAQ Proteomics and Four-Tier Convergence Funnel")
    add_body(
        doc,
        "Previously generated differential protein abundance tables from an in-house iTRAQ quantitative proteomics dataset [11] "
        "comprising normal brain (n = 3) and WHO grades I–IV astrocytic gliomas (n = 3 per grade) were utilized strictly as an "
        "exploratory protein-level discovery resource. Across the four grade-versus-normal comparisons, 1,077 differential entries "
        "were consolidated into 1,040 unique official human gene symbols (retaining the entry with largest absolute WHO IV fold change "
        "for duplicated isoforms). Signed IPA-style fold changes were transformed to signed log2(FC) for grade-progression visualization. "
        "Gene Ontology Biological Process (GO-BP) enrichment of WHO grade IV upregulated proteins (Tier 1: FC_IV >= 2.0, n = 442) "
        "was performed using clusterProfiler (v4.18) with org.Hs.eg.db (Benjamini–Hochberg adjusted P < 0.05)."
    )
    add_body(
        doc,
        "To prioritize robust, lineage-resolved drivers without Mendelian randomization, Tier 1 proteins were passed through three "
        "independent quantitative filters: (i) Tier 2 (Proteome–Transcriptome Concordance): significant RNA upregulation in WHO IV GBM "
        "versus WHO II–III LGG in TCGA-GBMLGG (Wilcoxon BH-adjusted P < 0.05 and mean log2 expression difference >= 0.5); "
        "(ii) Tier 3 (Clinical Multivariable Independence): significant adverse association with overall survival (OS; per-SD HR > 1.0, "
        "P < 0.05) in complete-case multivariable Cox models in TCGA-GBMLGG (n = 628) adjusting for age (per 10 years), WHO grade "
        "(II, III, IV), WHO 2021 IDH/1p19q molecular subtype (IDHmut-codel, IDHmut-non-codel, IDH-wildtype), and sex; and "
        "(iii) Tier 4 (Single-Cell Myeloid Specificity): projection onto our clean six-lineage glioma single-cell atlas (122,591 cells, "
        "excluding 534 Myeloid_Endo_mix doublets) requiring Myeloid as the dominant lineage, Myeloid Specificity Index "
        "[mean_Myeloid / (mean_Myeloid + max_other_lineage)] >= 0.70, and expression in >= 25% of myeloid cells."
    )

    add_heading_2(doc, "2.3 Three-Cohort Single-Cell RNA-seq Integration and Myeloid Subclustering")
    add_body(
        doc,
        "Raw UMI count matrices were assembled from three independent human glioma scRNA-seq cohorts: GSE162631 (4 paired normal brain "
        "and 4 newly diagnosed GBM tissues) [12], GSE182109 (4 LGG, 6 ndGBM, and 4 recurrent GBM tissues) [13], and GSE173278 "
        "(10 primary GBM patient tissues strictly filtered to source == 'tis', excluding organoids and cell lines) [14]. "
        "Using Seurat (v5.3) in R (v4.5.2), each sample underwent independent quality control (500 <= nFeature_RNA <= 6,000; "
        "percent.mt < 15%; percent.HB < 5%) and dynamic-rate doublet removal via DoubletFinder (v2.0.4; paramSweep, find.pK, "
        "modelHomotypic). To prevent single-sample dominance while preserving cross-patient diversity, samples exceeding 5,000 "
        "singlets were randomly downsampled to 5,000 cells prior to merging. Batch effects across Dataset and Sample were corrected "
        "with Harmony (v2.0.5) on the top 30 principal components, yielding 123,125 singlet cells across 36,147 genes. Major cell "
        "lineages were annotated by canonical markers (Myeloid: PTPRC, C1QB, AIF1, CD68; Glioma: EGFR, SOX2, GFAP, OLIG2; T/NK: "
        "CD3D, CD3E, NKG7; Endothelial: PECAM1, VWF, CLDN5; Pericyte/SMC: RGS5, PDGFRB, ACTA2; Oligodendrocyte: MBP, PLP1, MOG). "
        "Pure myeloid cells (n = 59,103; excluding 534 Myeloid_Endo_mix doublets) were re-normalized, re-integrated via Harmony, "
        "and subclustered into 14 objective subclusters. Tissue enrichment across Normal, LGG, ndGBM, and rGBM was quantified using "
        "the observed-to-expected ratio (Ro/e), and myeloid cells were stratified into C1QB_high versus C1QB_low states."
    )

    add_heading_2(doc, "2.4 Paired Visium Spatial Transcriptomics, RCTD Deconvolution, and SpaTrack Trajectories")
    add_body(
        doc,
        "Eight paired 10x Genomics Visium sections from four GBM patients in GSE237183 (Greenwald & Tirosh, Cell 2024) [15]—comprising "
        "paired Tumor Core/Necrotic and Infiltrative Edge regions from ZH881 (zh881t1 vs. zh881inf), ZH916 (zh916t1 vs. zh916inf), "
        "ZH1007 (zh1007nec vs. zh1007inf), and ZH1019 (zh1019t1 vs. zh1019inf; total 13,311 QC-passed spots)—were loaded directly from "
        "HDF5 matrices and Visium spatial coordinates. Spatial autocorrelation of key complement and myeloid genes was evaluated using "
        "exact analytical hexagonal-neighborhood Moran's I with Benjamini–Hochberg FDR correction. Cell-type proportions per spot were "
        "inferred via Bioconductor spacexr RCTD in full mode (runRctd, rctd_mode = 'full') [16] using a balanced 12-cell-type "
        "reference (500 cells per type; 6,000 reference cells) derived from our three-cohort single-cell atlas. Paired Core-versus-Edge "
        "changes were tested via paired t-tests across patients; spot-level cellular co-localization was quantified by Spearman "
        "correlation across all eight sections; and local ligand–receptor co-expression was measured across physical spot pairs "
        "within <= 130 um (immediate hexagonal neighborhood) comparing C1QB+ TAM-enriched niches against background."
    )
    add_body(
        doc,
        "Spatial cell-state dynamics were reconstructed on three core/necrotic sections exhibiting strong C1QB spatial organization "
        "(zh881t1, zh916t1, and zh1007nec) using SpaTrack (v1.0.2) [17] in Python 3.9. Spatial microenvironment domains were defined by "
        "Leiden clustering (resolution 0.45–0.50) and objectively annotated by RCTD weights and marker expression (Border_Mg_Oligo, "
        "Glioma_Cellular, Vascular_C1QB, C1QB_TAM_Core, Hypoxic_Necrotic). Optimal-transport transition matrices (get_ot_matrix, "
        "alpha1 = 0.6 expression, alpha2 = 0.4 spatial distance), spatial pseudotime (get_ptime) rooted at the Border_Mg_Oligo spatial "
        "medoid, gridded velocity streamlines (get_velocity), and Least Action Paths (LAP; least_action, EM_steps = 5, n_points = 20) "
        "connecting Border_Mg_Oligo to C1QB_TAM_Core/Hypoxic_Necrotic targets were computed. Dynamic gene cascades along LAP-mapped "
        "corridor spots (map_cell_to_LAP) were modeled with generalized additive models (pyGAM LinearGAM, 6 splines) and Spearman rank "
        "correlation with BH-FDR correction."
    )

    add_heading_2(doc, "2.5 Consensus Cell–Cell Communication (LIANA) and Single-Cell Drug Repurposing (drug2cell)")
    add_body(
        doc,
        "To resolve multi-lineage TME signaling in GBM, a stratified tumor subset (ndGBM + rGBM; 19,981 cells across 13 TME cell "
        "populations, capped at 2,000 cells per population) was analyzed with LIANA (v1.5.0) [18] using rank_aggregate across five "
        "independent methods (CellPhoneDB, NATMI, SingleCellSignalR, Connectome, and LogFC) against the consensus ligand–receptor "
        "resource (expr_prop = 0.10, 100 permutations; significance threshold specificity_rank < 0.05 and magnitude_rank < 0.05). "
        "Single-cell pharmacogenomic screening was performed across all 59,103 myeloid cells using drug2cell (v0.1.2) [19] against "
        "2,158 ChEMBL clinically approved and investigational drugs. Differential drug vulnerability between C1QB_high and C1QB_low "
        "tumor myeloid cells was tested via two-sided Wilcoxon rank-sum tests (BH-adjusted P), and TAM-versus-microglia selectivity "
        "was defined as the mean drug2cell score difference between C1QB+ TAM subclusters (CD163+, SPP1+, TREM2+, APOE+, MKI67+) and "
        "homeostatic microglia (Mg_P2RY12, Mg_Homeostatic_1/2)."
    )

    add_heading_2(doc, "2.6 Multi-Cohort Bulk Clinical Validation")
    add_body(
        doc,
        "TCGA-GBMLGG HiSeqV2 RNA-seq, curated Liu et al. TCGA-CDR clinical outcomes (OS, DSS) [20], clinical metadata, and PanCanAtlas "
        "molecular subtypes [21] were retrieved from UCSC Xena (664 primary gliomas with valid OS; 628 complete multivariable cases). "
        "External validation cohorts—Gravendeel (GSE16011; n = 284, Normal + WHO I–IV) [22], Freije (GSE4412; n = 85 HGG) [23], and "
        "Murat (GSE7696; n = 80 TMZ+RT GBM) [24]—were obtained from NCBI GEO and mapped via org.Hs.eg.db, GPL96, and GPL570. "
        "A 12-gene single-cell-defined C1QB+ TAM core signature (C1QB, C1QA, C1QC, C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, "
        "CD74, GPNMB) was scored per patient as the mean of gene-wise Z-scores. To eliminate threshold overfitting, all Kaplan–Meier "
        "analyses used strictly pre-specified median splits with log-rank tests, complemented by continuous per-SD multivariable Cox "
        "proportional hazards models and Harrell's C-index."
    )

    add_heading_2(doc, "2.7 Multiplex Immunofluorescence (mIF) and GlioNexus Platform")
    add_body(
        doc,
        "Multiplex immunofluorescence staining was performed on a 72-patient glioma TMA (WHO grade I, n = 16; grade II, n = 18; "
        "grade III, n = 19; grade IV, n = 19) using antibodies against IBA1, C1QB, and CD68 with DAPI counterstaining. Whole-slide "
        "images were acquired on a Pannoramic slide scanner (20x Plan-Apochromat objective, pco.edge 4.2 camera) and quantified in "
        "QuPath after aggregating replicate cores at the patient level. Group differences in the proportion of CD68+ cells among "
        "C1QB+/IBA1+ cells across WHO grades were evaluated by Kruskal–Wallis and Dunn's BH-adjusted post hoc tests. "
        "To facilitate reproducible exploration, the GlioNexus web platform (v0.1.1; https://glionexus.me/) was implemented using "
        "Django 4.2.30, Celery 5.5.3, Redis, and R 4.5.1 with asynchronous execution and SHA-256 verification manifests."
    )

    # =========================================================================
    # 3. RESULTS
    # =========================================================================
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Grade-Stratified Proteomics and a Four-Tier Multi-Omics Funnel Prioritize Myeloid-Specific C1QB")
    add_body(
        doc,
        "To identify glioma progression drivers anchored at the protein level, we first analyzed our exploratory grade-stratified "
        "iTRAQ quantitative proteomics dataset comprising 1,040 uniquely mapped differentially expressed proteins across WHO grades I–IV "
        "relative to normal brain (Fig. 1A). While neuronal and synaptic proteins (SYN1, SYN2, SNAP25, SYP, SLC1A2, VSNL1) declined "
        "sharply with increasing histologic grade, complement cascade components (C1QB: +1.69x to +6.83x; C1QC: +7.45x; C3: +1.70x "
        "to +19.10x; C4A/B: +23.54x; C9: +16.84x) and myeloid/immune-activation proteins (ITGAM: +31.09x; ITGB2: +14.43x; CD14: "
        "+5.95x; S100A8: +22.15x; S100A9: +43.24x; TYMP: +14.78x; B2M: +24.30x) exhibited pronounced grade-dependent upregulation. "
        "GO Biological Process enrichment of all 442 WHO grade IV upregulated proteins (Tier 1: FC_IV >= 2.0) ranked humoral immune "
        "response (n = 35, BH-adjusted P = 6.64 x 10^-12), complement activation (n = 16, adjusted P = 2.98 x 10^-10), leukocyte "
        "mediated immunity (n = 40, adjusted P = 4.31 x 10^-10), and classical complement activation (n = 13, adjusted P = 4.90 x 10^-10) "
        "among the most strongly enriched biological programs (Fig. 1B)."
    )
    add_body(
        doc,
        "We next applied a rigorous four-tier multi-omics convergence funnel to isolate myeloid-specific, clinically independent "
        "drivers without genetic-instrument assumptions (Fig. 1C). Of 420 Tier 1 proteins detected in TCGA-GBMLGG RNA-seq, 130 "
        "exhibited concordant mRNA upregulation in GBM versus LGG (Tier 2: mean log2 difference >= 0.5, FDR < 0.05). Screening all "
        "130 concordant genes in complete-case multivariable Cox models (n = 628, adjusting for age, WHO grade, IDH/1p19q molecular "
        "subtype, and sex) narrowed candidates to 29 independent adverse prognostic predictors (Tier 3: HR > 1.0, P < 0.05). "
        "Finally, projecting these 29 candidates onto our six clean single-cell lineages (122,591 cells) separated glioma-intrinsic "
        "or stromal markers (e.g., CHI3L1, PTX3, TNC, HSPB1) from seven myeloid-specific independent prognostic proteins "
        "(Tier 4: C1QB, C1QC, APOC1, TYMP, SERPINA1, LYZ, and ITGAM; Table 2, Fig. 1D). Among these seven finalists, C1QB occupied "
        "the top-right apex with the highest myeloid expression coverage (95.3% of all myeloid cells), strong lineage specificity "
        "(Specificity Index = 0.753), stronger multivariable prognostic significance than C1QC (HR = 1.21, P = 0.020 vs. P = 0.030), "
        "and direct membership in the top-enriched classical complement pathway, nominating C1QB as our lead target for deep "
        "cellular, spatial, and therapeutic dissection."
    )

    add_academic_table(
        doc,
        "Table 2. Seven Myeloid-Specific, Independent-Prognosis Candidates Emerging from the Four-Tier Discovery Funnel",
        ["Gene", "iTRAQ WHO IV FC", "TCGA RNA Diff (GBM vs LGG)", "Multivar. Cox HR (P)", "Myeloid Spec. Index", "Myeloid Cells Expressing (%)"],
        [
            ["C1QB (Lead)", "+6.83x", "+1.44", "1.21 (0.020)", "0.753", "95.3% (#1)"],
            ["C1QC", "+7.45x", "+1.27", "1.19 (0.030)", "0.791", "91.7%"],
            ["APOC1", "+13.42x", "+0.58", "1.19 (0.013)", "0.712", "89.9%"],
            ["TYMP", "+14.78x", "+2.27", "1.22 (0.037)", "0.706", "73.1%"],
            ["SERPINA1", "+44.07x", "+2.36", "1.24 (0.023)", "0.854", "63.6%"],
            ["LYZ", "+28.51x", "+2.70", "1.25 (0.014)", "0.770", "56.1%"],
            ["ITGAM", "+31.09x", "+0.54", "1.21 (0.023)", "0.814", "36.2%"],
        ],
    )

    add_heading_2(doc, "3.2 Three-Cohort Single-Cell Atlas Resolves 14 Myeloid States and C1QB+ TAM Expansion in GBM")
    add_body(
        doc,
        "Integration of GSE162631, GSE182109, and tissue-derived GSE173278 after per-sample QC, DoubletFinder singlet filtering, and "
        "Harmony correction produced a comprehensive 123,125-cell glioma atlas spanning normal brain, LGG, newly diagnosed GBM (ndGBM), "
        "and recurrent GBM (rGBM) across six major lineages: Myeloid (n = 59,103), Glioma (n = 53,250), T/NK (n = 4,171), Endothelial "
        "(n = 2,062), Pericyte/SMC (n = 2,041), and Oligodendrocyte (n = 1,964) (Fig. 2). C1QB expression was restricted almost "
        "exclusively to the Myeloid compartment, with negligible expression in malignant glioma, lymphoid, or vascular cells."
    )
    add_body(
        doc,
        "High-resolution re-integration and subclustering of the 59,103 pure myeloid cells (Normal = 19,075; LGG = 5,796; "
        "ndGBM = 27,922; rGBM = 6,310) resolved 14 transcriptionally distinct myeloid states (Fig. 3): homeostatic microglia "
        "(Mg_P2RY12, Mg_Homeostatic_1, Mg_Homeostatic_2), LGG-enriched microglia (Mg_C1QB_LGG), transitional macrophages "
        "(TAM_C1QB_Trans, TAM_CD14_CX3CR1), five GBM-enriched C1QB+ TAM programs (TAM_C1QB_CD163, TAM_C1QB_SPP1, TAM_C1QB_TREM2, "
        "TAM_C1QB_APOE, and proliferative TAM_C1QB_MKI67), mixed APOE macrophages (TAM_APOE_Mix), hypoxic/angiogenic monocytes "
        "(Mono_VCAN_VEGFA), and neutrophils (Neu_FCGR3B). Notably, the proportion of C1QB_high myeloid cells nearly doubled from "
        "normal brain (30.5%) and LGG (31.1%) to ndGBM (61.0%) and rGBM (55.5%), accompanied by strong Ro/e enrichment of "
        "TAM_C1QB_CD163, TAM_C1QB_SPP1, TAM_C1QB_TREM2, and TAM_C1QB_MKI67 in GBM. Crucially, single-cell resolution uncovered a "
        "strict lineage separation between C1QA/B/C (macrophages/microglia) and FCGR3B (restricted to C1QB-low Neu_FCGR3B neutrophils), "
        "challenging naive bulk co-expression interpretations."
    )

    add_heading_2(doc, "3.3 Paired Visium Spatial Transcriptomics Reveals Regional Organization and Niche Co-Localization")
    add_body(
        doc,
        "To map how C1QB+ TAMs organize in intact GBM tissue, we analyzed four paired GBM patients (eight Visium slices: paired "
        "Core/Necrotic vs. Infiltrative Edge; 13,311 spots) from GSE237183 (Fig. 4A, Fig. S3). Exact hexagonal Moran's I demonstrated "
        "highly significant spatial clustering of C1QB in 8/8 sections (all BH-adjusted P < 0.01), with the strongest regional "
        "structuring in tumor cores (zh881t1: I = 0.346, P_adj = 3.17 x 10^-223; zh916t1: I = 0.266, P_adj = 5.31 x 10^-131; "
        "zh1007nec: I = 0.209, P_adj = 1.15 x 10^-29). Full-mode RCTD deconvolution confirmed consistent depletion of homeostatic "
        "microglia (Mg_Homeostatic) from Infiltrative Edge to Core/Necrotic regions across 4/4 patients (paired t-test P = 0.029), "
        "concomitant with core enrichment of TAM_C1QB_SPP1, TAM_C1QB_MKI67, and Mono_VCAN_VEGFA (Fig. 4A–B)."
    )
    add_body(
        doc,
        "Cross-slice spatial co-localization analysis across all 13,311 spots resolved the bulk C1QB–FCGR3B paradox: although "
        "expressed in distinct single-cell lineages, TAM_C1QB_CD163 spatially co-localized with Neu_FCGR3B (Spearman r = 0.29), "
        "Mono_VCAN_VEGFA (r = 0.22), and T/NK cells (r = 0.17) within shared immune-infiltrated niches (Fig. 4B). Moreover, spatial "
        "proximity signaling analysis across spot pairs within <= 130 um revealed >2.0-fold enrichment of LGALS9–TIM3 (HAVCR2) and "
        "CCL2–CCR2, alongside enriched complement (C1QB–LAIR1, C1QB–CD93, C1QA–CD93), immunosuppressive (TGFB1–TGFBR1), and "
        "matrix/lipid-remodeling (SPP1–CD44/ITGAV/ITGB1, APOE–LRP1/TREM2) axes inside C1QB+ TAM core niches (Fig. 4B)."
    )

    add_heading_2(doc, "3.4 SpaTrack Reconstructs a Three-Wave Spatial Cascade from Brain Border to Hypoxic Core")
    add_body(
        doc,
        "To infer directional spatial transitions, we applied SpaTrack optimal-transport trajectory and Least Action Path (LAP) "
        "modeling to three core/necrotic sections (zh881t1, zh916t1, zh1007nec; Fig. 5A). In zh881t1 (2,791 spots; 525 LAP corridor "
        "spots), spatial velocity streamlines and the optimal LAP swept cleanly from Border_Mg_Oligo through Vascular_C1QB and "
        "C1QB_TAM_Core into Hypoxic_Necrotic zones. Generalized additive modeling along LAP spatial pseudotime uncovered a striking "
        "three-wave transcriptional cascade (Fig. 5B): (i) an early border wave (ptime 0.0–0.25) marked by myelin/parenchymal and "
        "homeostatic microglia genes (MBP: r = -0.76, GAM R^2 = 0.56; PLP1: r = -0.68, R^2 = 0.44; CX3CR1: r = -0.21); "
        "(ii) a sharp mid-trajectory perivascular-complement wave (ptime 0.35–0.65) in which the entire C1q complex—C1QB "
        "(GAM R^2 = 0.173, FDR = 7.75 x 10^-16, peak ptime = 0.48), C1QA (R^2 = 0.148, peak = 0.54), and C1QC (R^2 = 0.139, "
        "peak = 0.45)—peaked synchronously with vascular basement-membrane collagens (COL4A1, COL3A1); and (iii) a late "
        "hypoxic/necrotic wave (ptime 0.75–1.0) dominated by LDHA (r = +0.61, R^2 = 0.36), VEGFA (r = +0.54, R^2 = 0.32), FN1 "
        "(r = +0.39), SPP1 (r = +0.38), and CD163 (r = +0.21)."
    )
    add_body(
        doc,
        "Cross-patient validation confirmed this biphasic spatial architecture: in zh916t1 (Border_Mg_Oligo -> C1QB_TAM_Core; "
        "2,708 spots), C1QC (r = +0.48, R^2 = 0.33), C1QB (r = +0.27, R^2 = 0.15), C1QA (r = +0.22), TREM2 (r = +0.51), CD163 "
        "(r = +0.50), and APOE (r = +0.30) climbed monotonically to peak in the C1QB_TAM_Core while Mg_Homeostatic declined "
        "(r = -0.29). Conversely, within the necrotic core section zh1007nec (955 spots), as extreme hypoxia surged toward the "
        "necrotic center (VEGFA r = +0.49, LDHA r = +0.46), C1QB peaked in the surrounding peri-necrotic ring and declined inside "
        "the acellular necrotic center (r = -0.34, FDR = 8.97 x 10^-6), pinpointing C1QB+ TAMs to the viable perivascular and "
        "peri-necrotic transition zone."
    )

    add_heading_2(doc, "3.5 Five-Algorithm Consensus Communication (LIANA) Maps C1QB+ TAM Signaling Hubs")
    add_body(
        doc,
        "Across 19,981 GBM TME cells spanning 13 populations, LIANA five-algorithm rank aggregation identified TAM_C1QB_CD163, "
        "TAM_C1QB_TREM2, TAM_C1QB_APOE, Pericyte_SMC, and Neu_FCGR3B as dominant signaling hubs (Fig. 6A). Outgoing consensus "
        "interactions from C1QB+ TAMs targeted multiple TME compartments (Fig. 6B), including complement-vascular/tumor axes "
        "(C1QA->CD93 toward Endothelial and Neu_FCGR3B; C1QB->C1QBP and C1QB->LRP1 toward Glioma, Endothelial, and Pericyte_SMC; "
        "C3->CD81), extracellular matrix and checkpoint axes (SPP1->CD44 and SPP1->ITGAV_ITGB1; APOE->LRP1/SDC2/SORL1; "
        "LGALS1->PTPRC/ITGB1), and lymphoid-modulatory interactions (HLA-B->CD3D and B2M->KLRD1 toward T/NK cells). "
        "Reciprocally, incoming TME signals driving C1QB+ TAM recruitment and polarization included APP->CD74 from Glioma, "
        "Endothelial, and Pericyte_SMC, TIMP1->CD63, HMGB1->CXCR4, and APOE->TREM2, together with potent neutrophil-derived "
        "paracrine activation via S100A8/S100A9->ITGB2/CD68/CD69 from Neu_FCGR3B (Fig. 6C)—directly corroborating both our "
        "in-house proteomics (S100A8 +22.15x, S100A9 +43.24x, ITGB2 +14.43x) and spatial co-localization findings."
    )

    add_heading_2(doc, "3.6 Single-Cell drug2cell Screening Nominates Complement, CSF1R, mTOR, and TSPO Inhibitors")
    add_body(
        doc,
        "Unbiased single-cell screening of 2,158 ChEMBL approved and clinical-stage drugs across all 59,103 myeloid cells revealed "
        "profoundly distinct pharmacogenomic vulnerabilities in C1QB_high versus C1QB_low tumor myeloid cells (Fig. 7A). Strikingly, "
        "the #1 ranked compound across the entire database was pegcetacoplan, an FDA-approved complement C3 inhibitor (Wilcoxon "
        "Z = 62.04, score difference = +0.783, P_adj < 10^-300), directly aligning with our proteomic C3 surge (+19.10x). "
        "Additional top clinically actionable hits included belimumab (anti-TNFSF13B/BAFF; Z = 48.91), tipiracil (TYMP inhibitor; "
        "Z = 45.10, matching proteomic TYMP +14.78x), efalizumab/lifitegrast (ITGAL/ITGB2 adhesion blockade; Z = 43.98/40.83), "
        "bortezomib (proteasome/HIF1A; Z = 42.85), metformin (mitochondrial complex I/OXPHOS; Z = 41.14), and pexidartinib "
        "(FDA-approved CSF1R/KIT/FLT3 inhibitor for TAM depletion; Z = 34.85, P_adj = 4.70 x 10^-264)."
    )
    add_body(
        doc,
        "Crucially, subtype-level selectivity profiling comparing C1QB+ TAMs against homeostatic microglia (Mg_P2RY12, "
        "Mg_Homeostatic_1/2) identified alpidem (TSPO ligand; selectivity = +0.816) and the mTOR/FKBP1A inhibitor class "
        "(temsirolimus, sirolimus, everolimus; selectivity = +0.620 to +0.314) as highly TAM-selective agents (Fig. 7B). "
        "Single-cell UMAP activity projections visually confirmed that pegcetacoplan, pexidartinib, temsirolimus, and alpidem "
        "concentrated intensely within tumor-associated C1QB+ TAM territories while largely sparing homeostatic microglia "
        "(Fig. 7C / Fig. 7B_UMAP)."
    )

    add_heading_2(doc, "3.7 Multi-Cohort Bulk Clinical Validation Confirms Independent Prognostic Value")
    add_body(
        doc,
        "To translate our single-cell findings to patient cohorts, we constructed a 12-gene C1QB+ TAM core signature (C1QB, C1QA, "
        "C1QC, C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB). In TCGA-GBMLGG, the C1QB+ TAM signature increased "
        "stepwise from WHO grade II to III to IV GBM (n = 663, Kruskal–Wallis P = 1.18 x 10^-29; Fig. 8A) and peaked in "
        "IDH-wildtype gliomas relative to IDHmut-non-codel and IDHmut-codel subtypes (n = 629, Kruskal–Wallis P = 1.31 x 10^-41; "
        "Fig. 8B). External validation in the European Gravendeel cohort (GSE16011; n = 284, spanning Normal brain and WHO grades "
        "I–IV) replicated this grade-dependent progression for both the 12-gene signature (Kruskal–Wallis P = 5.07 x 10^-11; Fig. 8C) "
        "and C1QB alone (P = 7.27 x 10^-10)."
    )
    add_body(
        doc,
        "Using strictly pre-specified median splits without cutpoint optimization, patients with high C1QB+ TAM signature scores "
        "experienced markedly shorter overall survival (n = 664; HR = 2.57, 95% CI: 1.97–3.36, log-rank P = 5.93 x 10^-13; Fig. 8D) "
        "and disease-specific survival (n = 643; HR = 2.81, 95% CI: 2.11–3.74, log-rank P = 1.87 x 10^-13; Fig. 8E). "
        "In complete-case multivariable Cox regression (n = 628, 213 events; Table 3, Fig. 8F) adjusting for age, WHO grade, "
        "IDH/1p19q molecular subtype, and sex, both the C1QB+ TAM signature (per-SD HR = 1.20, 95% CI: 1.02–1.41, P = 0.031; "
        "Harrell's C-index = 0.865) and C1QB single-gene expression (per-SD HR = 1.21, 95% CI: 1.03–1.42, P = 0.020; C-index = 0.865) "
        "remained statistically significant independent predictors of mortality. In smaller homogeneous high-grade validation cohorts "
        "(Freije GSE4412, n = 85: median-split HR = 1.54, P = 0.101; Murat GSE7696 TMZ+RT GBM, n = 80: HR = 1.03, P = 0.920, where "
        "MGMT promoter unmethylation dominated prognosis, HR = 3.88, P = 2.45 x 10^-6), single-marker effects were attenuated as "
        "expected within narrow grade-restricted strata."
    )

    add_academic_table(
        doc,
        "Table 3. Multivariable Cox Proportional Hazards Models for Overall Survival in TCGA-GBMLGG (n = 628, 213 Events)",
        ["Covariate", "Model 1: C1QB+ TAM Signature HR (95% CI)", "Model 1 P", "Model 2: C1QB Single Gene HR (95% CI)", "Model 2 P"],
        [
            ["C1QB+ TAM Signature / C1QB (per SD)", "1.20 (1.02–1.41)", "0.031*", "1.21 (1.03–1.42)", "0.020*"],
            ["Age (per 10 years)", "1.49 (1.32–1.69)", "2.16e-10***", "1.50 (1.32–1.69)", "1.77e-10***"],
            ["WHO Grade III (vs. II)", "2.07 (1.37–3.11)", "5.31e-04***", "2.00 (1.33–3.03)", "9.74e-04***"],
            ["WHO Grade IV GBM (vs. II)", "3.48 (2.05–5.91)", "3.91e-06***", "3.39 (1.99–5.77)", "7.10e-06***"],
            ["IDHmut-non-codel (vs. codel)", "1.72 (1.00–2.97)", "0.052", "1.71 (0.99–2.94)", "0.053"],
            ["IDH-wildtype (vs. codel)", "5.05 (2.86–8.92)", "2.46e-08***", "5.01 (2.84–8.84)", "2.58e-08***"],
            ["Sex: Male (vs. Female)", "1.20 (0.90–1.59)", "0.214", "1.21 (0.91–1.60)", "0.193"],
            ["Model Harrell's C-index (SE)", "0.865 (0.012)", "—", "0.865 (0.012)", "—"],
        ],
    )

    add_heading_2(doc, "3.8 Multiplex Immunofluorescence Validation (n = 72 TMA) and GlioNexus Platform")
    add_body(
        doc,
        "To validate our proteomic and single-cell findings directly in situ at the protein level, we performed multiplex "
        "immunofluorescence staining (DAPI, IBA1, C1QB, CD68) across a 72-patient glioma TMA spanning WHO grades I–IV (grade I, "
        "n = 16; grade II, n = 18; grade III, n = 19; grade IV, n = 19; Fig. 9A–C). C1QB protein localized consistently within "
        "IBA1+ myeloid cells across all grades, with prominent C1QB/IBA1/CD68 triple colocalization in high-grade gliomas. "
        "Patient-level quantification demonstrated that the proportion of CD68+ cells among C1QB+/IBA1+ myeloid cells differed "
        "significantly across WHO grades (Kruskal–Wallis P = 0.008), rising from a median of 8.4% in grade I and 14.9% in grade II "
        "to 38.5% in grade III and 28.7% in grade IV (Dunn's BH-adjusted P = 0.020 for both grade III vs. I and grade IV vs. I). "
        "These tissue-level protein data close the loop from our exploratory iTRAQ proteomics discovery to large-sample in situ "
        "validation. Finally, to promote transparent reuse, we deployed the GlioNexus web platform (https://glionexus.me/; Fig. 9D–E), "
        "providing interactive bulk-expression, survival, immune-infiltration, single-cell, protein, and spatial exploration with "
        "downloadable tables and SHA-256 verification manifests."
    )

    # =========================================================================
    # 4. DISCUSSION
    # =========================================================================
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "In this study, we resolved the cellular identity, spatial architecture, dynamic transition trajectory, signaling crosstalk, "
        "clinical independence, and single-cell therapeutic vulnerability of C1QB+ tumor-associated macrophages in human glioma. "
        "By anchoring candidate discovery in grade-stratified quantitative proteomics and applying a strict four-tier multi-omics "
        "convergence funnel—requiring concordant RNA upregulation, multivariable survival independence beyond WHO grade and IDH/1p19q "
        "status, and single-cell myeloid lineage specificity—we established an empirically grounded rationale for prioritizing C1QB "
        "that avoids the pitfalls of weak genetic-instrument inference or bulk-only correlation."
    )
    add_body(
        doc,
        "A central biological advance of our work is the spatial-dynamic mapping of C1QB+ TAMs across intact GBM microenvironments. "
        "Prior single-cell studies established broad myeloid plasticity in glioma [12–14, 25], yet how complement-expressing TAMs "
        "position themselves along the border-to-necrosis gradient remained poorly defined. Our paired Visium and SpaTrack "
        "least-action-path reconstructions reveal a conserved three-wave spatial progression: as infiltrating tumor disrupts "
        "MBP+/PLP1+/Mg_Homeostatic brain parenchyma, C1QA/B/C+ TAMs surge synchronously with vascular basement-membrane collagens "
        "(COL4A1/COL3A1) to form a mid-trajectory perivascular and peri-necrotic complement ring before transitioning into "
        "VEGFA+/LDHA+/SPP1+ hypoxic/necrotic cores. This spatial compartmentalization also explains a major discrepancy observed in "
        "bulk glioma analyses: while C1QB and FCGR3B correlate strongly in bulk RNA-seq, our 59,103-cell myeloid atlas proves they "
        "mark mutually exclusive lineages (C1QB+ TAMs vs. FCGR3B+ neutrophils). Paired Visium deconvolution (spatial r = 0.29) and "
        "LIANA consensus signaling (C1QA->CD93 and neutrophil S100A8/A9->ITGB2/CD68) demonstrate that this association reflects "
        "organized spatial niche co-infiltration and paracrine myeloid–neutrophil crosstalk rather than cell-intrinsic co-expression "
        "or direct protein binding."
    )
    add_body(
        doc,
        "From a translational perspective, replacing bulk cancer-cell-line IC50 extrapolation with single-cell ChEMBL pharmacogenomics "
        "(drug2cell) directly on 59,103 myeloid cells yielded mechanistically coherent, clinically testable hypotheses. The #1 ranking "
        "of pegcetacoplan (a complement C3 inhibitor) aligns with our proteomic C3 upregulation (+19.10x) and suggests that upstream "
        "complement blockade may attenuate C1q/C3-driven immunosuppressive remodeling. Equally compelling, pexidartinib (CSF1R), "
        "temsirolimus/everolimus (mTOR/FKBP1A), and alpidem (TSPO) displayed marked selectivity for C1QB+ TAMs over homeostatic "
        "microglia—a critical safety criterion for CNS-directed immunotherapy aimed at preserving normal brain-resident microglia."
    )
    add_body(
        doc,
        "Several limitations merit transparent acknowledgment. First, the in-house iTRAQ proteomics dataset included three biological "
        "replicates per WHO grade and was therefore used exclusively as an exploratory candidate-generation layer, substantiated by "
        "large-scale bulk cohorts (n = 948 across TCGA and Gravendeel) and 72-patient TMA mIF. Second, while the C1QB+ TAM signature "
        "and C1QB single gene independently predicted mortality in the large molecularly annotated TCGA-GBMLGG cohort (n = 628, "
        "C-index = 0.865), single-marker prognostic separation was attenuated in smaller homogeneous GBM cohorts (GSE7696, n = 80) "
        "dominated by MGMT promoter methylation, highlighting the value of integrating myeloid signatures alongside standard molecular "
        "biomarkers. Third, CD68 in TMA mIF is a pan-lysosomal myeloid activation marker and cannot alone distinguish ontogeny "
        "(microglia vs. monocyte-derived macrophages). Prospective functional perturbation of C1QB/C3 signaling in syngeneic or "
        "patient-derived glioma-macrophage co-culture models, together with preclinical testing of pegcetacoplan, pexidartinib, or "
        "mTOR-inhibitor combinations, will be essential next steps."
    )

    # =========================================================================
    # 5. CONCLUSIONS
    # =========================================================================
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "Through multi-scale integration of grade-stratified proteomics, three-cohort scRNA-seq, paired Visium spatial transcriptomics, "
        "SpaTrack trajectory modeling, LIANA consensus crosstalk, single-cell drug2cell repurposing, multi-cohort clinical Cox "
        "modeling, and 72-patient TMA multiplex immunofluorescence, we establish C1QB as a robust, independent marker of a spatially "
        "organized perivascular-to-perinecrotic TAM state in glioma. Together with the publicly accessible GlioNexus platform, these "
        "findings provide a rigorous mechanistic and therapeutic roadmap for targeting complement-enriched myeloid niches in glioma."
    )

    # =========================================================================
    # DECLARATIONS
    # =========================================================================
    add_heading_1(doc, "Declarations")
    add_body(
        doc,
        "Collection and use of human glioma and non-tumor brain specimens were approved by the Ethics Committee of Xiangya Hospital "
        "of Central South University (approval no. 201306364) and the Medical Ethics Review Committee of Shandong First Medical "
        "University (approval no. R202211090133) in accordance with the Declaration of Helsinki. Written informed consent was obtained "
        "from all participants or their legally authorized representatives.",
        bold_prefix="Ethics approval and consent to participate: ",
    )
    add_body(doc, "Not applicable.", bold_prefix="Consent for publication: ")
    add_body(
        doc,
        "Public scRNA-seq (GSE162631, GSE182109, GSE173278), Visium spatial transcriptomics (GSE237183), and bulk microarray "
        "(GSE16011, GSE4412, GSE7696) datasets are available from NCBI GEO. TCGA-GBMLGG expression, survival, and molecular subtype "
        "data are available via UCSC Xena. Interactive exploration is provided through GlioNexus (https://glionexus.me/). "
        "Processed analysis scripts and summary tables are available from the corresponding author upon reasonable request.",
        bold_prefix="Availability of data and materials: ",
    )
    add_body(doc, "The authors declare that they have no competing interests.", bold_prefix="Competing interests: ")
    add_body(
        doc,
        "This work was supported by the Shandong Provincial Taishan Scholar Engineering Project Special Funds (No. tstp20221143 to "
        "X.Z.), the National Natural Science Foundation of China (82203592 to N.L.), and the Shandong First Medical University "
        "Scientific Research Cultivation Project in Emerging Strategic Fields (202403).",
        bold_prefix="Funding: ",
    )
    add_body(
        doc,
        "Z.F. and X.Z. conceived and designed the study. Z.F., N.L., and Y.Z. performed multi-omics bioinformatics, spatial "
        "transcriptomics, and statistical analyses. A.A., W.Y., and B.A.A. contributed to tissue microarray validation, platform "
        "engineering, and manuscript revision. X.Z. supervised the project and acquired funding. All authors read and approved the "
        "final manuscript.",
        bold_prefix="Authors' contributions: ",
    )

    # =========================================================================
    # REFERENCES
    # =========================================================================
    add_heading_1(doc, "References")
    refs = [
        "1. Ostrom QT, Price M, Neff C, et al. CBTRUS Statistical Report: Primary Brain and Other Central Nervous System Tumors Diagnosed in the United States. Neuro Oncol. 2023;25(Suppl 4):iv1–iv99.",
        "2. Louis DN, Perry A, Wesseling P, et al. The 2021 WHO Classification of Tumors of the Central Nervous System: a summary. Neuro Oncol. 2021;23(8):1231–1251.",
        "3. Ceccarelli M, Barthel FP, Malta TM, et al. Molecular profiling reveals biologically discrete subsets and pathways of progression in diffuse glioma. Cell. 2016;164(3):550–563.",
        "4. Klemm F, Maas RR, Bowman RL, et al. Interrogation of the microenvironmental landscape in brain tumors reveals disease-specific alterations of immune cells. Cell. 2020;181(7):1643–1660.",
        "5. Friebel E, Kapolou K, Unger S, et al. Single-cell mapping of human brain cancer reveals tumor-specific instruction of tissue-invading leukocytes. Cell. 2020;181(7):1626–1642.",
        "6. Hambardzumyan D, Gutmann DH, Kettenmann H. The role of microglia and macrophages in glioma maintenance and progression. Nat Neurosci. 2016;19(1):20–27.",
        "7. Roumenina LT, Daugan MV, Petitprez F, et al. Context-dependent roles of complement in cancer. Nat Rev Cancer. 2019;19(12):698–715.",
        "8. Bulla R, Tripodo C, Rami D, et al. C1q acts in the tumour microenvironment as a cancer-promoting factor independently of complement activation. Nat Commun. 2016;7:10346.",
        "9. Reis ES, Mastellos DC, Ricklin D, Mantovani A, Lambris JD. Complement in cancer: untangling an intricate relationship. Nat Rev Immunol. 2018;18(1):5–18.",
        "10. Ghoshdastider U, Sendoel A. Exploring the pan-cancer landscape of posttranscriptional regulation. Cell Rep. 2023;42(10):113172.",
        "11. Rauniyar N, Yates JR 3rd. Isobaric labeling-based relative quantification in shotgun proteomics. J Proteome Res. 2014;13(12):5293–5309.",
        "12. Xie Y, He L, Lugano R, et al. Key molecular alterations in endothelial cells in human glioblastoma uncovered through single-cell RNA sequencing. JCI Insight. 2021;6(15):e150861.",
        "13. Abdelfattah N, Kumar P, Wang C, et al. Single-cell analysis of human glioma and immune cells identifies S100A4 as an immunotherapy target. Nat Commun. 2022;13(1):767.",
        "14. LeBlanc VG, Trinh DL, Aslanpour S, et al. Single-cell landscapes of primary glioblastomas and matched explants and cell lines show variable retention of inter- and intratumor heterogeneity. Cancer Cell. 2022;40(4):379–392.",
        "15. Greenwald AC, Darnell NG, Hoefflin R, et al. Integrative spatial analysis reveals a multi-layered organization of glioblastoma. Cell. 2024;187(10):2485–2501.",
        "16. Cable DM, Murray E, Zou LS, et al. Robust decomposition of cell type mixtures in spatial transcriptomics. Nat Biotechnol. 2022;40(4):517–526.",
        "17. Shen X, Zuo L, Ye Z, et al. Inferring cell trajectories of spatial transcriptomics via optimal transport analysis. Cell Syst. 2024;15(6):521–535.",
        "18. Dimitrov D, Turei D, Garrido-Rodriguez M, et al. Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nat Commun. 2022;13(1):3224.",
        "19. Kanemaru K, Cranley J, Muraro D, et al. Spatially resolved multiomics of human cardiac niches. Nature. 2023;619(7971):801–810.",
        "20. Liu J, Lichtenberg T, Hoadley KA, et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. Cell. 2018;173(2):400–416.",
        "21. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42(2):293–304.",
        "22. Gravendeel LA, Kouwenhoven MC, Gevaert O, et al. Intrinsic gene expression profiles of gliomas are a better predictor of survival than histology. Cancer Res. 2009;69(23):9065–9072.",
        "23. Freije WA, Castro-Vargas FE, Fang Z, et al. Gene expression profiling of gliomas strongly predicts survival. Cancer Res. 2004;64(18):6503–6510.",
        "24. Murat A, Migliavacca E, Gorlia T, et al. Stem cell-related 'self-renewal' signature and high epidermal growth factor receptor expression associated with resistance to concomitant chemoradiotherapy in glioblastoma. J Clin Oncol. 2008;26(18):3015–3024.",
        "25. Miller TE, El Farran CA, Couturier CP, et al. Programs, origins and immunomodulatory functions of myeloid cells in glioma. Nature. 2025;640(8060):1072–1082.",
    ]
    for ref in refs:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.25
        p.paragraph_format.space_after = Pt(3)
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)
        r = p.add_run(ref)
        r.font.name = "Times New Roman"
        r.font.size = Pt(10)

    # =========================================================================
    # FIGURES AND FIGURE LEGENDS
    # =========================================================================
    doc.add_page_break()
    add_heading_1(doc, "Figures and Figure Legends")

    add_figure_block(
        doc, "Fig1",
        "Figure 1. Grade-stratified proteomics and four-tier multi-omics convergence prioritize myeloid-specific C1QB in glioma. ",
        "(A) Signed log2 fold-change heatmap of representative complement, myeloid-activation, and neuronal/synaptic proteins across "
        "WHO grades I–IV versus normal brain from the exploratory in-house iTRAQ proteomics dataset (1,040 mapped proteins). "
        "(B) Top 10 GO Biological Process terms enriched among WHO grade IV upregulated proteins (Tier 1: n = 442, FC >= 2.0), "
        "highlighting humoral immunity and classical complement activation in red. "
        "(C) Unbiased four-tier multi-omics discovery funnel sequentially integrating WHO IV protein upregulation (n = 442), "
        "TCGA-GBMLGG RNA concordance (n = 130), independent multivariable Cox mortality risk (n = 29), and single-cell myeloid "
        "specificity across 122,591 clean cells (n = 7). "
        "(D) Lineage-resolved prioritization of the 29 Tier 3 candidates plotting single-cell Myeloid Specificity Index against "
        "myeloid expression coverage (%) and multivariable Cox HR (point size), positioning C1QB at the top-right apex."
    )

    add_figure_block(
        doc, "Fig2",
        "Figure 2. Three-cohort single-cell atlas localizes C1QB specifically to the glioma myeloid compartment. ",
        "Harmonized UMAP embedding of 123,125 singlet cells integrated from GSE162631, GSE182109, and GSE173278 (tissue only) "
        "across six major lineages (Myeloid, Glioma, T/NK, Endothelial, Pericyte/SMC, and Oligodendrocyte), accompanied by "
        "density-contoured C1QB and lineage marker expression profiles confirming myeloid-restricted C1QB transcription."
    )

    add_figure_block(
        doc, "Fig3",
        "Figure 3. High-resolution myeloid subclustering resolves 14 states and GBM-specific expansion of C1QB+ TAMs. ",
        "UMAP architecture, C1QB expression stratification (Normal 30.5%, LGG 31.1%, ndGBM 61.0%, rGBM 55.5%), Ro/e tissue "
        "enrichment, and marker dot plot across 59,103 pure myeloid cells, demonstrating expansion of TAM_C1QB_CD163, "
        "TAM_C1QB_SPP1, TAM_C1QB_TREM2, TAM_C1QB_APOE, and TAM_C1QB_MKI67 in GBM and strict lineage separation between C1QB+ "
        "macrophages and FCGR3B+ neutrophils (Neu_FCGR3B)."
    )

    add_figure_block(
        doc, "Fig4A",
        "Figure 4A. Paired Visium spatial transcriptomics reveals regional organization of C1QB+ TAMs in glioblastoma (GSE237183). ",
        "Spatial distribution of C1QB expression, exact hexagonal Moran's I spatial autocorrelation, and full-mode RCTD "
        "deconvolution weights comparing paired Tumor Core/Necrotic and Infiltrative Edge sections across GBM patients."
    )

    add_figure_block(
        doc, "Fig4B",
        "Figure 4B. Spatial co-localization and proximity ligand–receptor signaling (<=130 um) within C1QB+ TAM core niches. ",
        "Paired Core-versus-Edge quantification (homeostatic microglia depletion, paired P = 0.029), cross-slice cellular "
        "co-localization (TAM_C1QB_CD163 with Neu_FCGR3B, r = 0.29), and local proximity L-R enrichment highlighting "
        "LGALS9–TIM3, CCL2–CCR2, C1QA/B–CD93/LAIR1, SPP1–CD44/ITGAV, and APOE–LRP1/TREM2."
    )

    add_figure_block(
        doc, "Fig5A",
        "Figure 5A. SpaTrack spatial velocity streamlines and Least Action Path (LAP) reconstruction in GBM core sections. ",
        "Spatial microenvironment domains with optimal-transport velocity streamlines (Col 1), SpaTrack pseudotime with LAP "
        "trajectories from Border_Mg_Oligo to Core/Hypoxic niches (Col 2), C1QB expression along LAP corridors (Col 3), and "
        "smoothed GAM gene dynamics along spatial pseudotime (Col 4) across zh881t1, zh916t1, and zh1007nec."
    )

    add_figure_block(
        doc, "Fig5B",
        "Figure 5B. Three-wave spatial transcriptional cascade along the Border-to-Core Least Action Path (zh881t1). ",
        "Z-scored GAM-smoothed expression heatmap of significant spatial-trajectory driver genes ordered by peak pseudotime, "
        "revealing sequential transitions from brain border (MBP, PLP1, CX3CR1) through a mid-trajectory perivascular complement "
        "wave (C1QC, C1QB, C1QA, COL4A1, COL3A1) into a hypoxic/necrotic core (SPP1, LDHA, FN1, VEGFA, CD163)."
    )

    add_figure_block(
        doc, "Fig6",
        "Figure 6. Five-algorithm consensus cell–cell communication network of C1QB+ TAMs in GBM (LIANA). ",
        "(A) Interaction count heatmap across 13 GBM TME populations (19,981 cells; specificity_rank < 0.05 and magnitude_rank < 0.05). "
        "(B) Top outgoing consensus signaling axes from C1QB+ TAMs to T/NK, Glioma, Endothelial, Pericyte_SMC, and Neu_FCGR3B. "
        "(C) Top incoming TME signals recruiting and activating C1QB+ TAMs, including APP->CD74 and neutrophil S100A8/A9->ITGB2/CD68."
    )

    add_figure_block(
        doc, "Fig7A",
        "Figure 7A. Single-cell drug2cell ChEMBL repurposing identifies C1QB+ TAM-selective therapeutic vulnerabilities. ",
        "(A) Differential drug vulnerability (Wilcoxon Z-score vs. mean score difference) comparing C1QB_high versus C1QB_low tumor "
        "myeloid cells across 2,158 ChEMBL drugs, ranking pegcetacoplan (C3 inhibitor) #1 alongside belimumab, tipiracil, "
        "efalizumab, bortezomib, metformin, and pexidartinib (CSF1R). (B) Row Z-scored drug activity heatmap of top 24 TAM-selective "
        "drugs across 12 myeloid subtypes demonstrating high activity in C1QB+ TAMs and sparing of homeostatic microglia."
    )

    add_figure_block(
        doc, "Fig7B",
        "Figure 7B. Single-cell UMAP activity maps of lead C1QB+ TAM-targeting drugs across 59,103 myeloid cells. ",
        "Diverging blue–white–rose drug2cell score projections for pegcetacoplan (C3), pexidartinib (CSF1R/KIT/FLT3), "
        "temsirolimus (mTOR/FKBP1A), and alpidem (TSPO), illustrating selective enrichment in tumor-associated myeloid states "
        "versus homeostatic microglia."
    )

    add_figure_block(
        doc, "Fig8",
        "Figure 8. Multi-cohort clinical validation of the single-cell-defined 12-gene C1QB+ TAM signature. ",
        "(A–B) Stepwise elevation of the C1QB+ TAM signature across WHO grades II–IV (P = 1.18 x 10^-29) and IDH/1p19q molecular "
        "subtypes (P = 1.31 x 10^-41) in TCGA-GBMLGG. (C) Independent validation across normal brain and WHO grades I–IV in "
        "Gravendeel GSE16011 (n = 284, P = 5.07 x 10^-11). (D–E) Pre-specified median-split Kaplan–Meier curves for overall survival "
        "(HR = 2.57, P = 5.93 x 10^-13) and disease-specific survival (HR = 2.81, P = 1.87 x 10^-13) in TCGA-GBMLGG. "
        "(F) Complete-case multivariable Cox forest plot (n = 628, C-index = 0.865) confirming independent prognostic significance "
        "after adjusting for age, WHO grade, IDH/1p19q subtype, and sex (HR = 1.20, P = 0.031)."
    )

    # Placeholder block for Author's Existing High-Res Fig 9 (TMA mIF + GlioNexus)
    p_f9 = doc.add_paragraph()
    p_f9.paragraph_format.space_before = Pt(10)
    p_f9.paragraph_format.space_after = Pt(4)
    r_f9b = p_f9.add_run("[INSERT ORIGINAL HIGH-RESOLUTION MULTIPLEX IMMUNOFLUORESCENCE (72-PATIENT TMA) & GLIONEXUS PANELS HERE]")
    r_f9b.bold = True
    r_f9b.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C)
    r_f9b.font.size = Pt(10.5)
    add_body(
        doc,
        "(A) Representative multiplex immunofluorescence images showing DAPI (blue), IBA1 (cyan), C1QB (orange), and merged signals "
        "across WHO grade I–IV glioma specimens (scale bar, 50 um). (B) Higher-magnification images of WHO grade I and IV specimens "
        "showing C1QB/IBA1/CD68 colocalization (scale bar, 20 um). (C) Patient-level proportions of CD68+ cells among C1QB+/IBA1+ "
        "myeloid cells across 72 glioma TMA specimens (WHO I: n = 16; II: n = 18; III: n = 19; IV: n = 19; Kruskal–Wallis P = 0.008; "
        "Dunn's BH-adjusted P = 0.020 for WHO III and IV vs. I). (D–E) System architecture and interactive web interface of the "
        "GlioNexus multi-omics platform (https://glionexus.me/).",
        bold_prefix="Figure 9. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform. ",
        space_after=10,
    )

    add_figure_block(
        doc, "FigS3",
        "Supplementary Figure S3. Paired spatial validation across additional GSE237183 GBM patients (ZH1007 and ZH1019). ",
        "Spatial C1QB expression, RCTD TAM_C1QB_total, and Mg_Homeostatic distributions comparing paired necrotic/core and "
        "infiltrative edge Visium sections."
    )

    doc.save(OUT_DOCX)
    print(f"Manuscript saved cleanly to: {OUT_DOCX}")
    print(f"File size: {os.path.getsize(OUT_DOCX) / 1e6:.2f} MB")


if __name__ == "__main__":
    build_manuscript()
