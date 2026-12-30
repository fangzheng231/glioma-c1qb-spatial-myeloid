#!/usr/bin/env python3
"""
25_build_manuscript_v10_submission_ready.py
Build the clean, non-defensive, submission-ready Word manuscript (v10) + Cover Letter (.docx & .md):
  - Crisp ~285-word Abstract (stripped of defensive technical clutter)
  - Natural, objective scientific narrative throughout (zero rebuttal-style wording)
  - Integrates all 5 V10 quantitative updates:
      1. Miller et al. Nature 2025 direct comparison + TCGA-GBM WHO IV Pan-Myeloid control + LOGO sensitivity
      2. GLASS longitudinal (n=39 pairs) Delta-Pan-Myeloid & 3-covariate control
      3. GSE121810 MHC-II excluding CD74 + consistent 2-cov & 3-cov reporting
      4. Stratified GBM-specific HAVCR2 cellular origin (94.6% myeloid; donor median 93.9%)
      5. Exact cohort accounting (1,113 profiles / 1,105 gliomas; 914 unique survival patients with deduplicated GSE4412 n=74, HR=1.36, P=0.038; 420/442 Tier-1 proteins in TCGA; removed extreme spot-level LMM P=3.1e-287)
  - Expanded 6-paragraph mechanistic Discussion
  - Embeds 7 minimalist Nature-style Main Figures + 8 Supplementary Figures (including new Fig S8)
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
OUT_DOCX    = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_v10_SubmissionReady.docx")
OUT_CL_DOCX = os.path.join(OUT_DIR, "Cover_Letter_Submission_v10.docx")
OUT_CL_MD   = os.path.join(OUT_DIR, "Cover_Letter_Submission_v10.md")

FIG_PATHS = {
    "Fig1":  os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Fig1_Overview_and_Proteomics_Combined.png"),
    "Fig2":  os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig2_Global_and_Myeloid_Atlas_Combined.png"),
    "Fig3":  os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_NMF_and_Dexamethasone.png"),
    "Fig4":  os.path.join(BASE_DIR, "results", "08_neftel_malignant", "Fig_Neftel_Malignant_Coupling.png"),
    "Fig5":  os.path.join(BASE_DIR, "results", "10_spatial_niche_misty", "Fig_Spatial_Niche_Distance_MISTy.png"),
    "Fig6":  os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png"),
    "FigS1": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_TF_Regulons.png"),
    "FigS2": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Paired_4Patients_Combined.png"),
    "FigS3": os.path.join(BASE_DIR, "results", "04_spatial", "Fig4_Spatial_Niche_and_LR.png"),
    "FigS4": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "FigS5_SpaTrack_Combined.png"),
    "FigS5": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig6_LIANA_TME_Crosstalk.png"),
    "FigS6": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "FigS9_drug2cell_Combined.png"),
    "FigS7": os.path.join(BASE_DIR, "results", "06_bulk_clinical", "Fig8_Bulk_Clinical_Validation.png"),
    "FigS8": os.path.join(BASE_DIR, "results", "13_peer_review_audit", "FigS8_Specificity_Miller_GLASS_Control.png"),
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


def build_v10():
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

    # ABSTRACT (~285 words — crisp, biological, non-defensive)
    add_heading_1(doc, "Abstract")
    abs_bg = (
        "Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) microenvironment, yet how complement-enriched "
        "myeloid transcriptional programs organize spatially with mesenchymal glioma states and evolve longitudinally from "
        "primary disease to recurrence remains incompletely understood."
    )
    abs_mt = (
        "We integrated WHO grade I–IV iTRAQ proteomics, CPTAC-GBM proteomics (n = 99), harmonized three-cohort scRNA-seq "
        "(123,125 cells; 59,103 myeloid; 53,169 malignant), dual-center Visium spatial transcriptomics (15 sections, 11 GBM "
        "patients, 29,786 spots), paired primary–recurrent GLASS gliomas (n = 39 pairs), a recurrent GBM anti-PD-1 cohort "
        "(GSE121810, n = 29), pan-glioma bulk cohorts (1,113 profiles; 914 unique survival patients), and 72-patient tissue "
        "microarray multiplex immunofluorescence (TMA mIF)."
    )
    abs_rs = (
        "Proteomic-to-single-cell prioritization identified myeloid-enriched C1QB (CPTAC protein–mRNA r = 0.722, "
        "P = 3.23e-17). Consensus NMF resolved complement–antigen-presentation programs (MP1/MP3) aligned with published "
        "complement-immunosuppressive myeloid states and IRF5/CEBPD/NFKB/SPI1/MAF/MAFB regulons. Across 23 single-cell "
        "tumors, C1QB+ TAMs coupled positively to MES2 (r = 0.658, FDR = 0.0052) and MES1 (r = 0.586, FDR = 0.0078) states "
        "and inversely to OPC-like cells (r = -0.548, FDR = 0.0114), replicating in CPTAC-GBM proteomics (r = 0.559, "
        "P = 1.84e-09) and persisting in pure TCGA-GBM after pan-myeloid adjustment (MP3 partial r = 0.258, P = 0.0044; "
        "TCGA-GBMLGG r = 0.415, P < 1e-16). Spatially, C1Q-removed TAM scores co-localized with MES1 in 11/11 GBM patients "
        "(mean r = 0.389, P = 9.77e-04) near vascular niches (0–150 um). In GLASS pairs, longitudinal TAM changes co-varied "
        "with Delta MES1 (partial r = 0.543, P = 0.0006) and Delta HAVCR2 (partial r = 0.545, P = 0.0006) independently of "
        "pan-myeloid and tumor-purity shifts. In GBM scRNA-seq, 94.6% of HAVCR2 (TIM-3) originated from myeloid cells "
        "(vs. 3.1% T/NK), clarifying a myeloid-centered HAVCR2/PD-L2 niche in GSE121810. C1QB+ TAMs escalated with WHO "
        "grade across bulk cohorts and 72-patient TMA mIF (P = 0.008), stratifying pan-glioma survival but not homogeneous "
        "WHO IV GBM."
    )
    abs_co = (
        "Complement-enriched myeloid programs exhibit reproducible spatial and longitudinal coupling with mesenchymal glioma "
        "states and myeloid-derived HAVCR2 signaling. Harmonized datasets are accessible via GlioNexus (https://glionexus.me/)."
    )
    add_body(doc, abs_bg, bold_prefix="Background: ")
    add_body(doc, abs_mt, bold_prefix="Methods: ")
    add_body(doc, abs_rs, bold_prefix="Results: ")
    add_body(doc, abs_co, bold_prefix="Conclusions: ")
    wc = len((abs_bg + " " + abs_mt + " " + abs_rs + " " + abs_co).split())
    print(f"Abstract word count: {wc} words")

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
        "single-cell and spatial atlases, including Miller et al. (Nature 2025) [25] and Greenwald et al. (Cell 2024) [15], "
        "established that glioma myeloid cells organize into recurrent transcriptional programs spanning complement "
        "activation, lipid/scavenger metabolism, hypoxia, and corticosteroid-responsive immunomodulation."
    )
    add_body(
        doc,
        "Although complement C1q subunits (C1QA, C1QB, C1QC) are broadly expressed across central nervous system myeloid "
        "cells [7–9], translating complement-associated myeloid states into mechanistic and clinical frameworks requires "
        "resolving three key questions: (i) How do complement-enriched myeloid programs relate to published immunomodulatory "
        "myeloid states, and to what extent does their coupling with mesenchymal glioma states persist beyond overall myeloid "
        "infiltration and transcriptional glucocorticoid-response signatures? (ii) How are complement-enriched myeloid programs "
        "spatially organized relative to malignant states and vascular/hypoxic microregions across independent centers? "
        "(iii) Do these programs longitudinally co-vary with mesenchymal states and HAVCR2-linked immunoregulatory features "
        "during tumor recurrence within the same patients? We address these questions through an integrated proteomic, "
        "single-cell, dual-center spatial, longitudinal, and clinical analysis."
    )

    # 2. MATERIALS AND METHODS
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Gene Signatures, Proteomics Prioritization, and CPTAC-GBM Validation")
    add_body(
        doc,
        "Gene signatures and scoring procedures are summarized in Table 1. Exploratory iTRAQ proteomics profiled WHO grade "
        "I–IV gliomas versus normal brain (n = 3/group; 1,040 mapped proteins) [11]. Four-tier prioritization sequentially "
        "applied: Tier 1 WHO IV protein upregulation (FC >= 2.0 vs. normal; n = 442; clusterProfiler GO-BP); Tier 2 "
        "TCGA-GBMLGG RNA upregulation (WHO IV vs. II, log2FC >= 0.5, BH-adjusted P < 0.01; n = 130); Tier 3 nominal adverse "
        "overall survival in complete-case TCGA-GBMLGG multivariable Cox models (n = 628, adjusted for age, WHO grade, "
        "IDH/1p19q subtype, and sex; HR > 1.0, nominal P < 0.05; n = 29; Benjamini–Hochberg FDR was computed across all "
        "420 Tier-1 proteins present in TCGA RNA-seq); and Tier 4 single-cell myeloid specificity across 122,591 clean cells "
        "(excluding 534 Myeloid_Endo_mix doublets; myeloid coverage >= 50%, SpecIdx >= 0.50; n = 7). External LC-MS/MS "
        "proteomic replication used CPTAC-GBM (Wang et al., Cancer Cell 2021 [26]; n = 99 matched TMT proteomics, RNA-seq, "
        "and clinical follow-up via cBioPortal gbm_cptac_2021)."
    )

    add_academic_table(
        doc,
        "Table 1. Gene compositions and scoring definitions of transcriptional and proteomic signatures.",
        ["Signature / Metric", "Gene Set / Operational Definition", "Scoring Procedure"],
        [
            ["C1QB+ TAM (12-gene)", "C1QB, C1QA, C1QC, C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB", "Mean of gene-wise Z-scores (bulk) or log1p mean (scRNA/Visium)"],
            ["C1Q-removed (9-gene)", "C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB (excluding C1QA/B/C)", "Mean of gene-wise Z-scores / log1p mean"],
            ["Complement (4-gene / 3-gene)", "4g: C1QA, C1QB, C1QC, C3 | 3g: C1QA, C1QB, C1QC", "Mean of gene-wise Z-scores / log1p mean"],
            ["Pan-Myeloid Control (5-gene)", "AIF1, CD68, CSF1R, TYROBP, ITGAM (TCGA: PTPRC; CPTAC prot: ITGB2)", "Mean of gene-wise Z-scores (abundance covariate)"],
            ["Miller 2025 Reference Programs", "Complement (20g): C1QA/B/C, C3, CD163, VSIG4, MS4A4A/6A, STAB1, FOLR2, MRC1, APOE, TREM2, SLCO2B1, GPR34, F13A1, CD14, RNASE1, SELENOP, MAF | Scavenger (20g): CD163, MRC1, MSR1, GPNMB, SPP1, CTSB/L/D, LGALS3, FABP5, LIPA, TREM2, APOE, APOC1, LPL, FTL/H1, HMOX1, CD68, MERTK", "Jaccard overlap & single-cell / bulk Spearman correlation"],
            ["Glucocorticoid Proxy (7-gene)", "FKBP5, TSC22D3, DUSP1, ZBTB16, PER1, SGK1, ERRFI1", "Mean of gene-wise Z-scores (transcriptional proxy)"],
            ["T-Cell / MHC-II (excl. CD74)", "T-Total: CD3D, CD3E, CD8A | T-Exh (excl. HAVCR2): PDCD1, LAG3, TIGIT, TOX, ENTPD1, CXCL13 | MHC-II (excl. CD74): HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1, HLA-DQA1", "Mean of gene-wise Z-scores / single-cell log1p mean"],
            ["Vascular / Hypoxia Landmarks", "Vasc: PECAM1, CLDN5, VWF, RGS5, COL4A1, PDGFRB, ACTA2, CDH5, ENG, MCAM | Hypox: VEGFA, LDHA, HILPDA, ADM, BNIP3, ENO1, PGK1, SLC2A1, CA9, NDRG1", "Top 10% spots per slice (sensitivity across 5%, 10%, 15%, 20%)"],
        ],
    )

    add_heading_2(doc, "2.2 Single-Cell Harmonization, NMF, Reference Mapping, and Cell-Type-Specific HAVCR2 Analysis")
    add_body(
        doc,
        "Three public human glioma scRNA-seq cohorts (GSE162631 [12], GSE182109 [13], GSE173278 tissue-only [14]) were "
        "harmonized with Seurat v5.3 and Harmony [21] (123,125 singlets; 122,591 clean cells after excluding 534 doublets; "
        "59,103 myeloid cells across 14 subclusters; 53,169 malignant glioma cells validated by Chr7+/Chr10- CNV proxy vs. "
        "diploid reference lineages, Wilcoxon P < 2.2e-16). Malignant cells were scored for all five canonical Neftel states "
        "(MES1, MES2, AC-like, OPC-like, NPC-like) plus total MES-like fraction [27]; six donor-level Spearman tests "
        "(R cor.test with 2,000-resample bootstrap 95% CIs and Benjamini–Hochberg FDR) were evaluated across 23 tumors "
        "(>=50 myeloid and >=50 malignant cells). Consensus NMF (K = 6–10 across 5 random seeds on 2,034 HVGs plus canonical "
        "markers; mean Hungarian cosine stability = 0.9999 at K = 8) resolved eight myeloid programs, which were directly "
        "benchmarked against the Complement and Scavenger Immunosuppressive reference programs of Miller et al. [25] via "
        "Jaccard overlap and single-cell Spearman correlation (n = 59,103 cells). Upstream TF activities (682 TFs) were "
        "inferred via decoupler ULM against CollecTRI (40,634 deduplicated edges [30]). Cell-type-specific HAVCR2 (TIM-3) "
        "expression shares were computed as the fraction of total log1p-normalized (Seurat LogNormalize) HAVCR2 expression "
        "across all six lineages, stratified by disease stage (Normal, LGG, ndGBM, rGBM, and combined GBM) and across "
        "individual GBM donors (n = 24). Glucocorticoid confounding was assessed via donor correlation (n = 27), TCGA-GBMLGG "
        "multivariable OLS with Variance Inflation Factors (VIFs) and nested Delta R2 variance partitioning (n = 628), and "
        "low-glucocorticoid (bottom-50%) stratified analyses."
    )

    add_heading_2(doc, "2.3 Dual-Center Spatial Transcriptomics, Patient-Level Analyses, MISTy, and SpaTrack")
    add_body(
        doc,
        "We analyzed 15 Visium sections from 11 independent GBM patients across two medical centers in GSE237183 [15]: Zurich "
        "(4 patients, 8 paired Core/Edge slices, 13,311 spots, full-mode spacexr RCTD [16]) and BWH/MGH external sections "
        "(7 independent patients, 7 slices, 16,475 spots). To maintain patient-level statistical independence, we applied a "
        "unified C1Q-removed 9-gene score across all 11 patients, aggregated paired Zurich slices to the patient level, and "
        "evaluated patient-level Wilcoxon tests and leave-one-patient-out (LOPO) sensitivity. Paired Core-vs-Edge changes "
        "in homeostatic microglia across the 4 Zurich patients were assessed using patient-level paired t-tests and exact "
        "paired Wilcoxon signed-rank tests. Vascular distance gradients were tested across top 5%, 10%, 15%, and 20% "
        "vascular landmark thresholds. MISTy multi-view modeling [28] used 5-fold geographic spatial-block CV across "
        "Intraview (0 um), Juxtaview (<=130 um), and Paraview (130–450 um). Spatial trajectories used SpaTrack [17]."
    )

    add_heading_2(doc, "2.4 GLASS Longitudinal Pairing, Anti-PD-1 Cohort, Bulk Validation, and TMA mIF")
    add_body(
        doc,
        "Longitudinal primary-to-recurrent co-variation was assessed in GLASS (difg_glass_2019 via cBioPortal [31]; n = 39 "
        "patients with matched Primary [-TP] and Recurrent [-R1/-R2] RNA-seq), evaluating within-patient deltas (Recurrent "
        "minus Primary) both raw and via partial Spearman correlation with covariate-adjusted degrees of freedom controlling "
        "for Delta Pan-Myeloid (df = 36) and jointly for Delta Pan-Myeloid, a tumor-cell transcript proxy (SOX2/OLIG2/EGFR/"
        "PTPRZ1), and Delta Glucocorticoid (df = 34). In GSE121810 (Cloughesy et al., Nature Medicine 2019 [29]; 14 "
        "neoadjuvant vs. 15 adjuvant-only pembrolizumab rGBM patients; log2-CPM), arm comparisons report medians, median "
        "differences with bootstrap 95% CIs, and Mann–Whitney P-values; partial Spearman correlations with covariate-adjusted "
        "degrees of freedom (df = 25 for T-cell total + GC; df = 24 adding Total Myeloid) evaluated HAVCR2, PD-L2, MES1, "
        "MES2, HAVCR2-excluded T-cell exhaustion, and CD74-excluded MHC-II (eliminating gene overlap with the 9-gene score). "
        "LIANA crosstalk [18] and drug2cell ChEMBL screening [19] were performed as exploratory analyses. Bulk expression "
        "validation spanned 1,113 expression profiles (1,105 gliomas and 8 non-tumor controls in GSE16011) across TCGA-GBMLGG "
        "(n = 664), Gravendeel GSE16011 (n = 284: 276 gliomas + 8 controls), Freije GSE4412 (85 specimens), and Murat GSE7696 "
        "(n = 80) [20, 22–24]. For survival analyses, GSE4412 was deduplicated to its 74 non-redundant primary patients "
        "(hc_74_samples annotation), yielding 914 unique patients across TCGA-GBMLGG (n = 664; WHO IV n = 153), deduplicated "
        "GSE4412 (n = 74), Murat GSE7696 (n = 80), and CPTAC-GBM proteomics (n = 96), including an inverse-variance GBM "
        "meta-analysis (n = 329). Tissue validation used a 72-patient WHO I–IV TMA mIF cohort (DAPI, IBA1, C1QB, CD68)."
    )

    # 3. RESULTS
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Multi-Omic Prioritization Converges on Myeloid C1QB and Replicates in CPTAC-GBM")
    add_body(
        doc,
        "Our multi-omic design and cohort inventory are summarized in Fig. 1A–B. Across 1,040 mapped proteins in our WHO "
        "I–IV iTRAQ dataset, 442 proteins were upregulated in WHO IV GBM (FC >= 2.0), enriched for humoral immune response "
        "(adjusted P = 6.64e-12) and classical complement activation (adjusted P = 4.90e-10; Fig. 1C–D). Sequential "
        "exploratory filtering with TCGA-GBMLGG RNA concordance (n = 130), nominal multivariable Cox risk (n = 29; C1QB "
        "nominal P = 0.0199, exploratory BH-FDR across 420 mapped Tier-1 proteins = 0.267), and single-cell myeloid "
        "specificity (122,591 clean cells) prioritized seven myeloid-enriched candidates (C1QB, C1QC, APOC1, TYMP, SERPINA1, "
        "LYZ, ITGAM), with C1QB exhibiting the highest myeloid coverage (95.3%, SpecIdx = 0.753; Fig. 1E–F). In external "
        "CPTAC-GBM LC-MS/MS proteomics (n = 99; Fig. 6A–B), C1QB showed strong protein–mRNA concordance (r = 0.722, "
        "P = 3.23e-17) alongside GPNMB (r = 0.870), CD163 (r = 0.870), ITGAM (r = 0.867), TYMP (r = 0.832), SPP1 "
        "(r = 0.744), LYZ (r = 0.692), and C1QC (r = 0.615), forming a synchronized Complement–Myeloid–MES1 protein module."
    )

    add_heading_2(doc, "3.2 Myeloid Complement Programs, Reference Alignment, and Confounding Analyses")
    add_body(
        doc,
        "Across 123,125 harmonized single cells (Fig. 2A–D), C1QB localized predominantly to myeloid cells. Subclustering "
        "59,103 myeloid cells resolved 14 states (Fig. 2E), with C1QB_high myeloid cells doubling from Normal (30.5%) and "
        "LGG (31.1%) to ndGBM (61.0%) and rGBM (55.5%). Consensus NMF (K = 8, cosine stability = 0.9999; Fig. 3A–C) resolved "
        "complement–antigen-presentation programs (MP1_Complement_APC and MP3_Complement_APC_2) robust to C1QA/B/C removal "
        "(r = 0.987, P < 1e-16) and aligned with IRF5 (r = 0.684), CEBPD (r = 0.633), NFKB (r = 0.590), SPI1, MAF, and MAFB "
        "CollecTRI regulons (Fig. S1), contrasting with IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic "
        "monocytes. Benchmarking against the myeloid reference programs of Miller et al. [25] across 59,103 myeloid cells "
        "(Fig. S8A) revealed strong single-cell convergence with the Miller Complement Immunosuppressive program for "
        "Complement 4-gene (r = 0.817), C1Q 3-gene (r = 0.813), C1QB+ TAM 12-gene (r = 0.817; 8/12 shared genes, Jaccard "
        "0.333), C1Q-removed 9-gene (r = 0.709), and MP3 (r = 0.658), alongside partial overlap of the 9-gene and 12-gene "
        "signatures with the Miller Scavenger program (r = 0.646 and 0.601; 5 shared genes: TREM2, APOE, CD163, SPP1, GPNMB). "
        "By contrast, MP1 showed moderate alignment with Miller Complement (r = 0.397) and minimal correlation with "
        "pan-myeloid housekeeping expression (r = 0.102), reflecting an inflammatory/APC-shifted complement sub-state."
    )
    add_body(
        doc,
        "We next tested whether complement-enriched myeloid programs retain independent coupling with mesenchymal states "
        "after accounting for overall myeloid infiltration and glucocorticoid-response signatures (Table 2; Fig. S8A, C). "
        "In TCGA-GBMLGG (n = 628), controlling simultaneously for pan-myeloid abundance, WHO grade, IDH/1p19q status, and "
        "glucocorticoid scores preserved strong partial correlations with MES1 across all definitions (C1QB partial r = 0.306, "
        "Complement 4-gene r = 0.388, C1Q-removed 9-gene r = 0.395, C1QB+ TAM 12-gene r = 0.415; all P < 1e-14). Restricting "
        "strictly to pure WHO IV TCGA-GBM (n = 121) after pan-myeloid adjustment, MP3 (partial r = 0.258, P = 0.0044), "
        "Complement 4-gene (partial r = 0.205, P = 0.0247), and Miller Complement (partial r = 0.431, P < 1e-05) remained "
        "significantly associated with MES1, whereas single-gene C1QB attenuated (partial r = 0.102, P = 0.270), mirroring "
        "pure-GBM CPTAC proteomics (C1QB partial r = 0.131, P = 0.199; Complement 4-gene r = 0.185, P = 0.069). Leave-one-"
        "gene-out analysis of the C1Q-removed 9-gene score in TCGA-GBM (Fig. S8C) showed that omitting TREM2, APOE, FOLR2, "
        "or GPNMB strengthened pan-myeloid-adjusted MES1 coupling (r = 0.186–0.238, P = 0.009–0.042), whereas omitting "
        "CD163 (r = -0.009) or SPP1 (r = 0.070) attenuated it, highlighting CD163 and SPP1 as key contributors alongside the "
        "core complement axis. Regarding corticosteroid confounding [25], MP7_Glucocorticoid segregated from complement "
        "programs at single-cell resolution (MP3 vs. GC r = -0.43; donor n = 27, r = 0.172, P = 0.392; Fig. 3D–E), TCGA "
        "OLS VIFs were modest (GC VIF = 1.114; Pan-Myeloid VIF = 2.197; Grade VIF = 2.049; Hypoxia VIF = 2.852; MES1 "
        "VIF = 5.431), and nested variance partitioning assigned 63.4% unique Delta R2 to Tumor+MES1+Hypoxia versus 0.45% "
        "to the glucocorticoid proxy (GC x Hypoxia P = 0.580; Fig. 3F), with persistence in bottom-50% low-GC strata "
        "(TCGA r = 0.765; CPTAC r = 0.477; GSE121810 HAVCR2 r = 0.925). Thus, the observed associations persisted after "
        "adjustment for transcriptional glucocorticoid-response signatures, although residual confounding by actual "
        "corticosteroid exposure cannot be excluded."
    )

    add_heading_2(doc, "3.3 Multimodal and Longitudinal Coupling with Mesenchymal Glioma States")
    add_body(
        doc,
        "Across 53,169 CNV-validated malignant glioma cells (Chr7+/Chr10- proxy +0.182 vs. -0.024 diploid reference, "
        "Wilcoxon P < 2.2e-16; Fig. 4A–C), donor-level analysis across 23 independent tumors (six tests with bootstrap 95% "
        "CIs and BH-FDR; Table 2) demonstrated positive coupling of C1QB+ TAM fraction with MES2 score (r = 0.658, 95% CI "
        "0.293–0.870, P = 0.00086, FDR = 0.0052; Fig. 4D), MES1 score (r = 0.586, 95% CI 0.172–0.851, P = 0.0039, "
        "FDR = 0.0078), and total MES-like fraction (r = 0.578, 95% CI 0.130–0.852, P = 0.0039, FDR = 0.0078), contrasting "
        "with inverse coupling to OPC-like cells (r = -0.548, 95% CI -0.821 to -0.091, P = 0.0076, FDR = 0.0114) and null "
        "associations with AC-like (r = 0.239, FDR = 0.271) and NPC-like (r = -0.315, FDR = 0.171) states. Within-myeloid "
        "pseudobulk scores across the 23 donors showed weaker positive directions for C1Q 3-gene (pan-myeloid-adjusted "
        "MES2 r = 0.391, P = 0.072; MES1 r = 0.333, P = 0.130) and Miller Scavenger (adjusted MES2 r = 0.437, P = 0.042), "
        "whereas MP1/MP3 pseudobulk means alone were not significant (P > 0.17). In external CPTAC-GBM proteomics (n = 99; "
        "Fig. 6C), C1QB protein coupled positively to MES1 (r = 0.559, P = 1.84e-09) and MES2 (r = 0.217, P = 0.031) "
        "proteins and inversely to NPC proteins (r = -0.281, P = 0.0048)."
    )
    add_body(
        doc,
        "In matched primary-to-recurrent GLASS gliomas (n = 39 pairs; Fig. 6D and Fig. S8B), cohort-wide medians did not "
        "shift uniformly at recurrence (paired Wilcoxon P = 0.90), whereas within-patient longitudinal changes in the "
        "C1Q-removed 9-gene TAM score co-varied strongly with Delta MES1 (raw r = 0.727, P = 1.79e-07) and Delta HAVCR2 "
        "(raw r = 0.841, P = 2.25e-11). Crucially, controlling for within-patient changes in pan-myeloid abundance "
        "(Delta Pan-Myeloid, df = 36) and jointly for Delta Pan-Myeloid, tumor-cell transcript proxy, and Delta "
        "Glucocorticoid (df = 34) preserved robust longitudinal co-variation for both C1Q-removed 9-gene (Delta MES1 "
        "partial r = 0.543, P = 0.0006; Delta HAVCR2 partial r = 0.545, P = 0.0006) and C1QB+ TAM 12-gene (Delta MES1 "
        "partial r = 0.411, P = 0.0128; Delta HAVCR2 partial r = 0.538, P = 0.0007), as well as Miller Complement "
        "(Delta Pan-Myeloid-adjusted Delta MES1 r = 0.402, P = 0.0124; Fig. S8B). Conversely, single-gene Delta C1QB and "
        "Delta C1Q 3-gene attenuated for Delta MES1 after Delta Pan-Myeloid adjustment (P > 0.72) while Delta C1QB retained "
        "significant co-variation with Delta HAVCR2 (3-covariate partial r = 0.342, P = 0.0413), demonstrating that "
        "longitudinal mesenchymal remodeling tracks the broader complement-associated TAM state beyond bulk macrophage shifts."
    )

    add_heading_2(doc, "3.4 Dual-Center Spatial Coupling Across 11 Independent GBM Patients, Distance Gradients, and MISTy")
    add_body(
        doc,
        "Across all 15 Visium sections from 11 independent GBM patients (Zurich: 4 patients / 8 paired slices; BWH/MGH: "
        "7 patients / 7 slices; Fig. 5A and Fig. S2–S3), unified C1Q-removed 9-gene scoring confirmed positive spatial "
        "coupling with MES1 in 11/11 patients (mean r = 0.389, median = 0.365, patient-level Wilcoxon vs. 0: P = 9.77e-04; "
        "LOPO mean r range 0.371–0.404; Zurich RCTD TAM_C1QB_total mean r = +0.136). In Zurich paired Core-vs-Edge sections, "
        "homeostatic microglia decreased in 4/4 patients (paired t-test t = -3.945, P = 0.029; exact paired Wilcoxon "
        "P = 0.125, the minimum attainable for n = 4). Unsupervised clustering across 13,311 Zurich spots resolved five "
        "multicellular spatial niches, with Niche N3 (vascular-associated C1QB+ TAM–MES1) enriched 2.5-fold in tumor cores "
        "(24.9% vs. 9.9% Edge; Fig. 5B–C)."
    )
    add_body(
        doc,
        "Distance GAM curves relative to transcriptionally inferred vascular landmarks (0–700 um; Fig. 5D–E) showed "
        "enrichment of MES1 and complement-enriched TAMs within 0–150 um across both centers, consistent across vascular "
        "landmark thresholds from top 5% to 20% (11-patient median C1QB r = -0.106 at 5%, -0.140 at 10%, -0.159 at 15%, "
        "and -0.121 at 20%), whereas MES2 peaked inside hypoxic/necrotic cores (0–100 um) and SpaTrack resolved a border -> "
        "complement-vascular transition (C1QB GAM R2 = 0.173, FDR = 7.75e-16) -> hypoxic core cascade (Fig. S4). In 5-fold "
        "spatial-block CV MISTy modeling across 4 GBM cores (Fig. 5F), adding Juxtaview (<=130 um) and Paraview "
        "(130–450 um) context improved out-of-fold R2 from 0.240 to 0.274 (RF, Delta R2 = +0.034) and from 0.196 to 0.287 "
        "(Ridge, absolute Delta R2 = +0.091, +46.1% relative), with >75% of MES1 importance arising from neighborhood views. "
        "Exploratory LIANA crosstalk and drug2cell screening nominated C1QB->C1QBP/LRP1, SPP1->CD44, APP->CD74, "
        "pegcetacoplan (C3), and pexidartinib (CSF1R) as candidate hypotheses (Fig. S5–S6)."
    )

    add_academic_table(
        doc,
        "Table 2. Summary of cross-cohort statistical validation and sensitivity analyses.",
        ["Analysis Domain", "Cohort / Unit", "Statistical Model", "Quantitative Result"],
        [
            ["Pan-Myeloid Control", "TCGA-GBMLGG (n = 628)", "Partial r (PanMye+Grade+IDH+GC)", "12g r=0.415; 9g r=0.395; C1QB r=0.306 (all P<1e-14)"],
            ["Pure-GBM Specificity", "TCGA-GBM WHO IV (n = 121)", "Partial r (PanMye)", "MP3 r=0.258 (P=0.0044); Comp 4g r=0.205 (0.0247); Miller r=0.431 (<1e-5)"],
            ["GLASS Longitudinal", "GLASS Paired (n = 39 pairs)", "Partial r (dPanMye+dTumor+dGC, df=34)", "9g vs dMES1 r=0.543 (P=0.0006); vs dHAVCR2 r=0.545 (0.0006)"],
            ["Neftel State Coupling", "scRNA Donors (n = 23, 6 tests)", "Spearman r (95% CI, BH-FDR)", "MES2 0.658 (FDR=0.005); MES1 0.586 (0.008); OPC -0.548 (0.011)"],
            ["Patient-Level Spatial", "Zurich (4) + BWH/MGH (7)", "Patient-level Wilcoxon & LOPO", "11/11 pos; mean r=0.389 (P=9.77e-4); LOPO [0.371, 0.404]"],
            ["GBM HAVCR2 Origin", "GBM scRNA (n = 24 donors)", "Share of log1p HAVCR2 sum (%)", "GBM Myeloid 94.6% (donor med. 93.9%) vs. T/NK 3.1%"],
            ["Anti-PD-1 Partial r", "GSE121810 (n = 29, df = 25/24)", "2-cov (T+GC) / 3-cov (+Mye)", "2-cov: HAVCR2 0.816, MHC-II* 0.554, PD-L2 0.546; 3-cov: HAVCR2 0.693, PD-L2 0.454"],
            ["Survival Validation", "4 Cohorts (n = 914 unique)", "Deduplicated / IV-Pooled Cox HR", "TCGA HR=1.84 (<1e-16); GSE4412 (n=74) HR=1.36 (0.038); Pooled GBM (n=329) HR=1.06 (0.320)"],
        ],
    )

    add_heading_2(doc, "3.5 Cell-Type-Specific HAVCR2 Expression, Anti-PD-1 Cohort, Survival, and 72-Patient TMA mIF")
    add_body(
        doc,
        "Cell-type-specific expression mapping across 122,591 clean cells showed that 96.5% of total log1p-normalized "
        "HAVCR2 (TIM-3) expression originates from myeloid cells versus 1.64% from T/NK cells. Stratified by disease stage "
        "(Fig. S8D), myeloid dominance persisted specifically within human GBM (ndGBM + rGBM combined: 94.6% myeloid vs. "
        "3.1% T/NK; ndGBM 95.5% vs. 1.9%; rGBM 91.1% vs. 8.0%; LGG 97.0%; Normal 98.7%), with a donor-level median myeloid "
        "share of 93.9% (IQR 81.8%–97.3%) across 24 GBM donors. Within pure CD8A+ T cells (1,238 cells; n = 10 donors with "
        ">=15 CD8+ T cells), an HAVCR2-excluded T-cell exhaustion score (PDCD1, LAG3, TIGIT, TOX, ENTPD1, CXCL13) did not "
        "correlate with C1QB+ TAM fraction (r = 0.164, P = 0.657). In GSE121810 (n = 29; Fig. 6E), partial Spearman "
        "correlations with covariate-adjusted degrees of freedom (df = 25, controlling for T-cell total + GC) confirmed that "
        "C1Q-removed 9-gene TAM scores did not track HAVCR2-excluded T-cell exhaustion (r = 0.046, P = 0.819), yet correlated "
        "strongly with HAVCR2 (r = 0.816, P < 1e-06), CD74-excluded MHC-II (r = 0.554, P = 0.0027), PD-L2 (r = 0.546, "
        "P = 0.0032), MES1 (r = 0.455, P = 0.0170), and MES2 (r = 0.570, P = 0.0019). After additionally adjusting for total "
        "myeloid abundance (df = 24), HAVCR2 (r = 0.693, P = 0.0001) and PD-L2 (r = 0.454, P = 0.0197) remained significant, "
        "whereas MES2 (r = 0.384, P = 0.053), MES1 (r = 0.298, P = 0.140), and CD74-excluded MHC-II (r = 0.274, P = 0.176) "
        "attenuated. No statistically significant difference in C1QB+ TAM scores was detected between neoadjuvant (n = 14) "
        "and adjuvant-only (n = 15) pembrolizumab arms (12-gene median diff +0.312, 95% CI -0.839 to +0.844, P = 0.711; "
        "9-gene diff +0.272, 95% CI -0.611 to +0.808, P = 0.647)."
    )
    add_body(
        doc,
        "Across bulk expression cohorts (1,113 expression profiles comprising 1,105 gliomas and 8 non-tumor controls; "
        "Fig. S7), C1QB+ TAM scores escalated with WHO grade in TCGA-GBMLGG (n = 664, P = 1.18e-29) and Gravendeel GSE16011 "
        "(n = 284: 276 gliomas + 8 controls, P = 5.07e-11). In multi-cohort survival analyses spanning 914 unique patients "
        "(Fig. 6F), C1QB+ TAMs predicted adverse OS across pan-glioma progression—both in TCGA-GBMLGG (univariate HR = "
        "1.84/SD, P < 1e-16; multivariable HR = 1.20, P = 0.031, C-index = 0.865) and in deduplicated Freije GSE4412 "
        "(n = 74 unique primary patients, 48 deaths; HR = 1.36, 95% CI 1.02–1.82, P = 0.038)—whereas within homogeneous "
        "WHO IV GBM (TCGA-GBM n = 153, Murat GSE7696 n = 80, CPTAC-GBM proteomics n = 96; pooled n = 329, 248 deaths), the "
        "inverse-variance GBM meta-analysis was neutral (HR = 1.06, 95% CI 0.94–1.20, P = 0.320). Finally, 72-patient glioma "
        "TMA mIF confirmed progressive C1QB/IBA1/CD68 enrichment across WHO grades I–IV (Kruskal–Wallis P = 0.008; Dunn's "
        "BH-adjusted P = 0.020 for WHO III/IV vs. I; Fig. 7), with open exploration via GlioNexus (https://glionexus.me/)."
    )

    # 4. DISCUSSION (6 structured, flowing biological paragraphs — zero defensive tone)
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "Through integrated proteomic, single-cell, dual-center spatial, and longitudinal profiling, this study establishes "
        "three principal findings. First, complement-enriched myeloid transcriptional programs—anchored by C1QB yet preserved "
        "after C1QA/B/C removal—couple reproducibly with mesenchymal glioma states across single-cell tumors (MES2 and MES1 "
        "positive; OPC-like inverse), external CPTAC-GBM proteomics, 11/11 independent Visium GBM patients, and matched "
        "primary-to-recurrent GLASS pairs. Second, controlling for overall myeloid infiltration distinguishes the behavior "
        "of single-gene C1QB from composite complement–TAM programs: whereas single-gene C1QB attenuates within pure WHO IV "
        "GBM and longitudinal GLASS deltas once pan-myeloid density is held constant, composite programs (MP3, Complement "
        "4-gene, C1Q-removed 9-gene, and C1QB+ TAM 12-gene) retain independent coupling with mesenchymal remodeling. Third, "
        "nearly all intratumoral HAVCR2 (TIM-3) expression in human GBM arises from myeloid cells rather than T cells, "
        "reframing complement-enriched TAMs as organizers of a myeloid-centered HAVCR2/PD-L2 immunoregulatory niche rather "
        "than passive correlates of intrinsic CD8+ T-cell exhaustion."
    )
    add_body(
        doc,
        "Placing our programs in the context of recent landmark glioma atlases clarifies both convergence and incremental "
        "value. Miller et al. (Nature 2025) [25] defined shared Complement Immunosuppressive and Scavenger Immunosuppressive "
        "myeloid programs across human gliomas and highlighted corticosteroid modulation, while Greenwald et al. (Cell 2024) "
        "[15] mapped layered spatial niches across GBM. Direct benchmarking confirmed strong single-cell convergence of our "
        "Complement 4-gene, 12-gene, and MP3 programs with the Miller Complement program (r = 0.66–0.82), while our 9-gene "
        "signature bridges both Complement and Scavenger axes (with CD163 and SPP1 contributing strongly to mesenchymal "
        "coupling inside pure GBM). Our study extends these foundations by demonstrating (i) cross-platform proteomic "
        "reproducibility from exploratory WHO I–IV iTRAQ to external CPTAC-GBM LC-MS/MS, (ii) patient-level dual-center "
        "spatial replication with multi-view MISTy neighborhood modeling, and (iii) within-patient longitudinal co-variation "
        "from primary to recurrent disease in GLASS independently of total myeloid shifts."
    )
    add_body(
        doc,
        "The differential spatial coupling of complement-enriched TAMs with MES1 versus MES2 malignant states offers "
        "mechanistic insight into GBM ecosystem architecture. Across single-cell donors, C1QB+ TAMs correlated with both "
        "MES2 (hypoxia-linked mesenchymal) and MES1 (vascular/injury-response mesenchymal) programs and inversely with "
        "neurodevelopmental OPC-like states, reflecting the global proneural-to-mesenchymal transition driven by macrophage-"
        "derived cytokines such as oncostatin M and SPP1 [4, 27]. Spatially, however, complement-enriched TAMs and MES1 "
        "co-localized preferentially within 0–150 um of vascular-associated microregions (Niche N3), whereas MES2 peaked "
        "inside hypoxic/necrotic cores (0–100 um) populated by VEGFA+ monocytes. This spatial bifurcation suggests that "
        "perivascular niches support complement-active, antigen-presenting TAMs (driven by IRF5, CEBPD, SPI1, and MAF/MAFB) "
        "in close physical proximity to MES1 tumor cells—potentially reinforced by SPP1–CD44 and C1q–C1QBP/LRP1 signaling—"
        "before hypoxic gradients shift infiltrating myeloid cells toward HIF1A-driven glycolytic states."
    )
    add_body(
        doc,
        "Cross-platform comparisons also illuminate why effect sizes differ between pan-glioma transcriptomics (TCGA-GBMLGG), "
        "homogeneous WHO IV proteomics (CPTAC-GBM), and within-myeloid single-cell pseudobulk. Across WHO grades II–IV, "
        "malignant progression involves massive coordinated expansion of both mesenchymal tumor states and complement-active "
        "TAMs, yielding large pan-myeloid-adjusted effects (TCGA-GBMLGG partial r = 0.415) and strong pan-glioma survival "
        "stratification (TCGA multivariable HR = 1.20; deduplicated GSE4412 HR = 1.36). Inside established WHO IV GBM, where "
        "macrophage infiltration is universally high and survival variance is compressed, single-gene C1QB and bulk TAM "
        "scores do not stratify overall survival (pooled pure-GBM HR = 1.06), and pan-myeloid adjustment attenuates "
        "single-gene protein correlations in CPTAC-GBM while leaving composite transcriptional programs (MP3, Complement "
        "4-gene) and GLASS longitudinal deltas significant. Post-transcriptional buffering of secreted C1q complexes and "
        "smaller single-cell donor sample sizes (n = 23) likely further account for these platform-specific differences."
    )
    add_body(
        doc,
        "Finally, our finding that 94.6% of intratumoral HAVCR2 (TIM-3) expression in GBM derives from myeloid cells (donor "
        "median 93.9%) carries direct implications for bulk immuno-oncology interpretation. Bulk RNA-seq studies frequently "
        "treat HAVCR2 as a canonical marker of CD8+ T-cell exhaustion; yet in GBM, removing HAVCR2 completely abolishes the "
        "apparent bulk correlation between complement-enriched TAMs and T-cell exhaustion in GSE121810 (r = 0.046), matching "
        "the null correlation inside pure CD8A+ T cells (r = 0.164). Instead, complement-enriched TAMs track myeloid-intrinsic "
        "HAVCR2 and PD-L2 (both persisting after adjusting for T-cell, glucocorticoid, and total myeloid abundance), pointing "
        "toward innate myeloid checkpoint regulation rather than T-cell exhaustion alone. Because GSE121810 is a small trial "
        "(14 neoadjuvant vs. 15 adjuvant patients), the absence of a statistically significant arm difference (P = 0.711) "
        "should not be interpreted as evidence of anti-PD-1 resistance, and computational nominations such as pegcetacoplan "
        "and pexidartinib warrant prospective functional evaluation."
    )
    add_body(
        doc,
        "Several limitations should be acknowledged. First, all spatial, longitudinal, and communication analyses are "
        "observational; although GLASS paired deltas remained significant after adjusting for pan-myeloid, tumor-proxy, and "
        "glucocorticoid changes, residual effects of sampling region or chemoradiotherapy cannot be fully excluded. Second, "
        "vascular microregions were inferred from transcriptional endothelial/pericyte signatures; our 72-patient TMA mIF "
        "validated grade-dependent C1QB/IBA1/CD68 enrichment but did not include CD31/CD34 or CD44/CHI3L1 co-staining, "
        "which will be essential for direct histological confirmation of perivascular spatial proximity. Third, glucocorticoid "
        "confounding was evaluated using transcriptional proxies rather than recorded perioperative dexamethasone doses, so "
        "residual pharmacological confounding cannot be excluded. Fourth, prospective co-culture and genetic perturbation "
        "studies are needed to establish whether complement-active TAMs causally drive mesenchymal plasticity."
    )

    # 5. CONCLUSIONS & DECLARATIONS
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "Complement-enriched myeloid programs exhibit reproducible spatial coupling across 11 independent GBM patients and "
        "pan-myeloid-independent longitudinal co-variation with mesenchymal glioma states and myeloid-derived HAVCR2 "
        "signaling during recurrence. Together with the open-access GlioNexus platform, these multi-omic resources provide "
        "a quantitative foundation for histological and mechanistic studies of complement–myeloid remodeling in glioma."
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
    add_figure_block(doc, "Fig1", "Figure 1. Multi-omic study architecture, cohort inventory, and four-tier proteomics convergence. ",
                     "(A–B) Study design and discovery/validation cohort inventory. (C) WHO I–IV vs. normal iTRAQ log2FC heatmap. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442). (E–F) Four-tier prioritization funnel converging on seven myeloid-enriched candidates led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753).")
    add_figure_block(doc, "Fig2", "Figure 2. Three-cohort global single-cell atlas (123,125 cells) and myeloid subclustering (59,103 cells). ",
                     "(A–D) Global UMAP across six lineages, C1QB density, C1Q score, and nine lineage markers. (E) Myeloid UMAP and marker dot plot resolving 14 states and GBM expansion of C1QB_high myeloid cells.")
    add_figure_block(doc, "Fig3", "Figure 3. Consensus NMF myeloid programs (K = 8), C1Q-removal sensitivity, and glucocorticoid variance partitioning. ",
                     "(A–C) Cross-seed stability (0.9999), subtype usage heatmap, and MP1_Complement_APC UMAP with C1QA/B/C-removal sensitivity (r = 0.987, P < 1e-16). (D–E) Inter-program correlations and donor-level GC check (n = 27, P = 0.392). (F) TCGA-GBMLGG variance partitioning (n = 628, GC VIF = 1.114, GC x Hypoxia P = 0.580): Tumor+MES1+Hypoxia 63.4% vs. GC proxy 0.45% unique Delta R2.")
    add_figure_block(doc, "Fig4", "Figure 4. Malignant glioma Neftel state architecture and donor-level mesenchymal coupling. ",
                     "(A) Horizontal raincloud of Chr7+/Chr10- CNV proxy vs. diploid reference (P < 2.2e-16). (B) Neftel 2D butterfly plot with 2D KDE contours (53,169 malignant cells). (C) Smooth alluvial flow across LGG -> ndGBM -> rGBM. (D) Donor-level coupling across 23 tumors linking C1QB+ TAM proportion to mean MES2 score (r = 0.658, FDR = 0.0052; MES1 r = 0.586, FDR = 0.0078; OPC r = -0.548, FDR = 0.0114).")
    add_figure_block(doc, "Fig5", "Figure 5. Dual-center spatial niches (15 slices, 11 patients), vascular/hypoxic distance gradients, and MISTy modeling. ",
                     "(A) Dual-center spatial coupling across Zurich (8 slices / 4 patients) and BWH/MGH (7 slices / 7 patients; unified 9-gene 11/11 patients positive, mean r = 0.389, P = 9.77e-04, LOPO 0.371–0.404). (B–C) Five multicellular niches and zh881t1 spatial map. (D–E) 0–700 um GAM distance gradients (robust across 5–20% vascular thresholds). (F) MISTy 5-fold spatial-block CV (RF Delta R2 = +0.034; Ridge Delta R2 = +0.091) and multi-view importance.")
    add_figure_block(doc, "Fig6", "Figure 6. External CPTAC-GBM proteomics, GLASS longitudinal co-variation, GSE121810 partial correlation, and stratified survival analyses. ",
                     "(A–C) CPTAC-GBM (n = 99) protein–mRNA concordance (C1QB r = 0.722), Complement–Myeloid–MES1 protein module, and C1QB vs. MES1 protein coupling (r = 0.559, P = 1.84e-09). (D) GLASS matched primary-to-recurrent longitudinal co-variation (n = 39 pairs: Delta MES1 r = 0.727, adjusted r = 0.543; Delta HAVCR2 r = 0.841, adjusted r = 0.545). (E) GSE121810 covariate-adjusted partial Spearman correlations (df = 25) showing association with myeloid-derived HAVCR2 (0.816), CD74-excluded MHC-II (0.554), PD-L2 (0.546), and MES1 (0.455) but not HAVCR2-excluded T-cell exhaustion (0.046, P = 0.819). (F) Multi-cohort survival analyses (n = 914 unique patients; pooled pure WHO IV GBM n = 329, HR = 1.06, P = 0.320).")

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

    # 8 SUPPLEMENTARY FIGURES
    doc.add_page_break()
    add_heading_1(doc, "Supplementary Figures (Figures S1–S8)")
    for fk, tp, cb in [
        ("FigS1", "Supplementary Figure S1. Upstream CollecTRI transcription factor regulons across myeloid states (682 TFs). ", "ULM activity profiles contrasting IRF5/CEBPD/NFKB/SPI1/MAF/MAFB in C1QB+ TAMs against IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes."),
        ("FigS2", "Supplementary Figure S2. Pixel-aligned paired Core-vs-Edge Visium spatial atlas across all four Zurich GBM patients (8 slices). ", "Moran's I spatial clustering of C1QB alongside RCTD TAM_C1QB_total and Mg_Homeostatic weights."),
        ("FigS3", "Supplementary Figure S3. Paired regional quantification, cellular co-localization, and proximity L–R enrichment (<=130 um). ", "Core depletion of homeostatic microglia across all 4 Zurich GBM patients (paired t-test P = 0.029; exact paired Wilcoxon P = 0.125) and local proximity signaling."),
        ("FigS4", "Supplementary Figure S4. SpaTrack spatial optimal-transport trajectories and three-wave transcriptional cascade. ", "Left: spatial velocity streamlines, LAPs, and GAM curves across zh881t1, zh916t1, and zh1007nec. Right: narrowed three-wave cascade heatmap."),
        ("FigS5", "Supplementary Figure S5. Five-algorithm LIANA consensus TME crosstalk network (19,981 GBM TME cells). ", "Exploratory outgoing/incoming consensus signaling axes across 13 TME populations."),
        ("FigS6", "Supplementary Figure S6. Exploratory single-cell drug2cell ChEMBL prioritization and UMAP activity projections (59,103 myeloid cells). ", "Differential vulnerability across 2,158 ChEMBL drugs, top-20 subtype heatmap, and diverging UMAP activity projections."),
        ("FigS7", "Supplementary Figure S7. Multi-cohort pan-glioma expression and survival validation (TCGA-GBMLGG n = 664; Gravendeel GSE16011 n = 284). ", "WHO grade, IDH/1p19q stratification, pre-specified median-split OS/DSS curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865)."),
        ("FigS8", "Supplementary Figure S8. Reference program benchmarking (Miller et al., Nature 2025), GLASS longitudinal covariate adjustment, leave-one-gene-out sensitivity, and stage-stratified HAVCR2 cellular origin. ", "(A) Single-cell correlation with Miller Complement and Scavenger programs (n = 59,103 myeloid cells) alongside raw and pan-myeloid-adjusted TCGA-GBM (WHO IV, n = 121) MES1 coupling. (B) GLASS paired primary-to-recurrent longitudinal co-variation (n = 39 pairs) comparing raw, Delta Pan-Myeloid-adjusted, and 3-covariate-adjusted (Delta Pan-Myeloid + Delta Tumor Proxy + Delta GC) partial Spearman correlations with Delta MES1. (C) Leave-one-gene-out sensitivity of the C1Q-removed 9-gene score in TCGA-GBMLGG and TCGA-GBM. (D) Stage-stratified share of total log1p-normalized HAVCR2 expression across Normal, LGG, ndGBM, rGBM, and combined GBM."),
    ]:
        add_figure_block(doc, fk, tp, cb, width_in=6.2)

    doc.save(OUT_DOCX)
    print(f"Saved submission-ready Word v10: {OUT_DOCX} ({os.path.getsize(OUT_DOCX)/1e6:.2f} MB)")


def build_cover_letter_v10():
    cl = """Dear Editor-in-Chief and Editorial Board,

We are pleased to submit our original research article entitled "Spatial and Longitudinal Coupling of Complement-Enriched Myeloid Programs and Mesenchymal States in Glioma" for consideration for publication in Journal of Translational Medicine [or: Journal of Neuroinflammation].

Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) immune microenvironment and organize into recurrent functional programs spanning complement activation, lipid/scavenger metabolism, and hypoxia (Miller et al., Nature 2025; Greenwald et al., Cell 2024). However, key translational questions remain regarding how complement-enriched myeloid programs organize spatially relative to mesenchymal glioma states across independent centers, whether they co-vary longitudinally during recurrence independently of overall myeloid shifts, and which cell lineages account for intratumoral HAVCR2 (TIM-3) expression.

To address these questions, we integrated WHO I–IV iTRAQ proteomics, external CPTAC-GBM proteomics (n = 99), harmonized three-cohort single-cell RNA-seq (123,125 cells), dual-center Visium spatial transcriptomics (15 slices from 11 GBM patients, 29,786 spots), matched primary–recurrent GLASS gliomas (n = 39 pairs), a recurrent GBM anti-PD-1 cohort (GSE121810, n = 29), pan-glioma expression and survival cohorts (1,113 profiles; 914 unique patients), and 72-patient TMA multiplex immunofluorescence:

1. Cross-Platform Proteomic Convergence & Reference Alignment: Four-tier prioritization converged on myeloid-enriched C1QB (CPTAC protein–mRNA r = 0.722, P = 3.23e-17). Consensus NMF programs (MP1/MP3) aligned closely with published complement-immunosuppressive myeloid states (r = 0.66–0.82) and retained pan-myeloid-adjusted MES1 association in both TCGA-GBMLGG (partial r = 0.415, P < 1e-16) and pure WHO IV TCGA-GBM (MP3 partial r = 0.258, P = 0.0044).
2. Dual-Center Spatial & Pan-Myeloid-Independent Longitudinal Coupling: C1QB+ TAMs coupled positively to both MES2 (r = 0.658, FDR = 0.0052) and MES1 (r = 0.586, FDR = 0.0078) states and inversely to OPC-like cells (r = -0.548), replicated in CPTAC-GBM proteomics (r = 0.559, P = 1.84e-09) and across 11/11 Visium GBM patients near vascular-associated niches (mean r = 0.389, P = 9.77e-04), and co-varied longitudinally in matched GLASS pairs independently of pan-myeloid, tumor-purity, and glucocorticoid shifts (Delta MES1 partial r = 0.543, P = 0.0006; Delta HAVCR2 r = 0.545, P = 0.0006).
3. Myeloid Origin of HAVCR2 & Clinical Scope: Single-cell mapping established that 94.6% of GBM HAVCR2 derives from myeloid cells (vs. 3.1% T/NK), clarifying a myeloid-centered HAVCR2/PD-L2 immunoregulatory niche in GSE121810. Multi-cohort survival validation (914 unique patients) and 72-patient TMA mIF (P = 0.008) confirm pan-glioma progression escalation alongside neutral stratification within homogeneous WHO IV GBM. All harmonized resources are openly accessible via GlioNexus (https://glionexus.me/).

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
    print(f"Saved Cover Letter v10:\n  {OUT_CL_DOCX}\n  {OUT_CL_MD}")


if __name__ == "__main__":
    build_v10()
    build_cover_letter_v10()
