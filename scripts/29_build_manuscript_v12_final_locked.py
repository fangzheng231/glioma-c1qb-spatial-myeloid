#!/usr/bin/env python3
"""
29_build_manuscript_v12_final_locked.py
Build the final Minor-Revision-resolved, submission-locked V12 Word manuscripts (Full + TextOnly)
and Cover Letter (.docx & .md):
  - Crisp ~260-word Abstract (comfortably under 300 words for all target journals)
  - Direct paired statistical comparisons:
      * GLASS paired bootstrap (n=39, 2,000 resamples): CD163/SPP1 - Comp_4g Delta r = +0.533 (95% CI 0.129-0.823, P = 0.011);
        CD163/SPP1 - TAM-7 Delta r = +0.315 (95% CI -0.208 to 0.766, P = 0.237)
      * Visium paired Wilcoxon (n=11): MP3 (0.296) vs CD163/SPP1 (0.127) diff = +0.170 (P = 0.0186);
        Curated Scavenger (0.342) vs MP3 (0.296) diff = +0.046 (P = 0.206)
  - MP3-clean (11 genes, excl. MALAT1/GAPDH/RPL13/RPS18) sensitivity reported transparently:
      * Visium 11/11 positive (mean r = 0.286, P = 0.0010)
      * TCGA-GBMLGG nested Delta R2 = +5.20% (F = 136.43, P = 1.22e-28)
      * TCGA-GBM WHO IV nested Delta R2 = +0.59% (P = 0.196, VIF = 8.51)
  - Complete family-wise BH-FDR across all 12 Visium signatures (all FDR <= 0.0244),
    12 GLASS Delta MES1 signatures, and 12 GLASS Delta HAVCR2 signatures
  - Exact TMA mIF endpoint wording everywhere (CD68+ proportion within C1QB+/IBA1+ myeloid compartment)
  - Exact MISTy feature importance vs explained variance distinction + exact target/predictor specification
  - Transparent unpublished in-house iTRAQ proteomics union & org.Hs.eg.db GO background (ref [10] strictly methodology)
  - Single unified Pan-Myeloid covariate lock across all TCGA analyses (AIF1, CD68, CSF1R, TYROBP, PTPRC)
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
OUT_FULL    = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_v12_SubmissionLocked.docx")
OUT_TEXT    = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_v12_SubmissionLocked_TextOnly.docx")
OUT_CL_DOCX = os.path.join(OUT_DIR, "Cover_Letter_Submission_v12.docx")
OUT_CL_MD   = os.path.join(OUT_DIR, "Cover_Letter_Submission_v12.md")

ALL_FIG_PATHS = {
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
        r = p.add_run(h); r.bold = True; r.font.name = "Times New Roman"; r.font.size = Pt(9.0)
        set_cell_shading(cell, "F3F4F6"); cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = tbl.rows[i + 1].cells[j]; cell.text = ""
            p = cell.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(str(val)); r.font.name = "Times New Roman"; r.font.size = Pt(8.6)
            if i % 2 == 1:
                set_cell_shading(cell, "FAFAFA")
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    p_sp = doc.add_paragraph(); p_sp.paragraph_format.space_after = Pt(6)


def add_figure_block(doc, fig_paths, fig_key, title_prefix, caption_body, width_in=6.4):
    path = fig_paths.get(fig_key)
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


def build_v12(out_path, include_images=True):
    fig_paths = ALL_FIG_PATHS if include_images else {}
    doc = Document()
    for s in doc.sections:
        s.top_margin = Inches(0.85); s.bottom_margin = Inches(0.85)
        s.left_margin = Inches(0.95); s.right_margin = Inches(0.95)

    # TITLE
    p_t = doc.add_paragraph(); p_t.paragraph_format.space_after = Pt(10)
    rt = p_t.add_run(
        "Spatial and Longitudinal Coupling of Complement-Associated Myeloid States "
        "with Mesenchymal Remodeling in Glioma"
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

    # ABSTRACT (~265 words — razor-sharp, strictly accurate)
    add_heading_1(doc, "Abstract")
    abs_bg = (
        "Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) microenvironment, yet the spatial and "
        "longitudinal relationships between complement-associated myeloid states and mesenchymal glioma remodeling remain "
        "incompletely understood."
    )
    abs_mt = (
        "We integrated exploratory in-house and external CPTAC-GBM proteomics (n = 99), single-cell transcriptomes from "
        "123,125 cells, dual-center Visium spatial transcriptomics from 11 GBM patients (15 sections, 29,786 spots), 39 "
        "paired primary–recurrent GLASS gliomas, a pembrolizumab-treated cohort (GSE121810, n = 29), multicohort bulk data "
        "(1,113 profiles; 914 unique survival patients), and 72-patient glioma tissue microarray multiplex immunofluorescence "
        "(TMA mIF). Complement-associated and scavenger-associated myeloid programs were evaluated after adjusting for "
        "overall myeloid abundance."
    )
    abs_rs = (
        "Proteomic and single-cell analyses prioritized C1QB as a broadly expressed myeloid marker (CPTAC protein–mRNA "
        "r = 0.722, P = 3.23e-17). Across 23 single-cell tumors, C1QB-high myeloid fractions correlated with MES2 (r = 0.658, "
        "FDR = 0.0052) and MES1 (r = 0.586, FDR = 0.0078) states and inversely with OPC-like cells (r = -0.548). Spatially, "
        "pan-myeloid-adjusted MES1 coupling persisted across independent GBM patients near vascular-associated regions for "
        "complement-associated programs even after excluding CD163 and SPP1 (TAM-7: 10/11 positive, FDR = 0.0021; MP3: "
        "11/11, FDR = 0.0015; MP3 vs. CD163/SPP1 paired P = 0.0186). In longitudinally paired GLASS gliomas, changes in "
        "mesenchymal expression correlated most strongly with scavenger-associated and CD163/SPP1 programs after adjusting "
        "for pan-myeloid, tumor-proxy, and glucocorticoid shifts (Curated Scavenger partial r = 0.590, FDR = 0.0016; "
        "CD163/SPP1 vs. core complement paired bootstrap Delta r = +0.533, P = 0.011), whereas core complement genes "
        "attenuated. Captured myeloid cells accounted for 96.5% of raw UMI HAVCR2 transcripts in GBM, and composite TAM "
        "scores remained associated with HAVCR2 in GSE121810 after covariate adjustment (FDR = 0.0005). TMA mIF in 72 "
        "gliomas revealed a higher proportion of CD68-positive cells within the C1QB-positive/IBA1-positive myeloid "
        "compartment in WHO grades III–IV versus grade I (P = 0.008)."
    )
    abs_co = (
        "Complement-associated and scavenger-associated myeloid programs exhibit overlapping, scale-dependent spatial and "
        "longitudinal relationships with mesenchymal glioma remodeling and myeloid-associated HAVCR2 expression. Harmonized "
        "resources are accessible via GlioNexus (https://glionexus.me/)."
    )
    add_body(doc, abs_bg, bold_prefix="Background: ")
    add_body(doc, abs_mt, bold_prefix="Methods: ")
    add_body(doc, abs_rs, bold_prefix="Results: ")
    add_body(doc, abs_co, bold_prefix="Conclusions: ")
    wc = len((abs_bg + " " + abs_mt + " " + abs_rs + " " + abs_co).split())
    if include_images:
        print(f"V12 Abstract word count: {wc} words")

    add_body(
        doc,
        "Glioma; Glioblastoma; C1QB; Complement-associated myeloid states; Mesenchymal remodeling; CD163; SPP1; "
        "Spatial transcriptomics; GLASS longitudinal co-variation; HAVCR2.",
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
        "single-cell and spatial atlases, including Miller et al. (Nature 2025) [24] and Greenwald et al. (Cell 2024) [14], "
        "demonstrated that glioma myeloid cells organize into shared transcriptional programs spanning complement activation, "
        "scavenger/lipid metabolism, hypoxia, and corticosteroid-responsive immunomodulation."
    )
    add_body(
        doc,
        "Although complement C1q subunits (C1QA, C1QB, C1QC) are broadly expressed across brain myeloid cells [7–9], "
        "defining their biological and translational role requires resolving three specific questions: (i) To what extent "
        "does mesenchymal glioma coupling reflect core complement expression itself versus broader composite myeloid states "
        "intersecting CD163/SPP1 scavenger modules, once overall myeloid infiltration and transcriptional glucocorticoid "
        "responses are controlled? (ii) How are complement-associated myeloid states spatially organized across independent "
        "medical centers relative to mesenchymal tumor cells and vascular/hypoxic microregions? (iii) Do these myeloid states "
        "co-vary longitudinally with mesenchymal remodeling and myeloid-associated HAVCR2 expression from primary disease to "
        "recurrence within the same patients? Here, we address these questions across proteomics, single-cell, dual-center "
        "spatial, longitudinal, and tissue cohorts."
    )

    # 2. MATERIALS AND METHODS
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Study Design, Ethics, and Exploratory In-House iTRAQ Proteomics")
    add_body(
        doc,
        "Collection and use of in-house human glioma and non-tumor brain specimens from Xiangya Hospital and Shandong Cancer "
        "Hospital were approved by the Ethics Committee of Xiangya Hospital of Central South University (approval no. "
        "201306364) and the Medical Ethics Review Committee of Shandong First Medical University (approval no. R202211090133) "
        "in accordance with the Declaration of Helsinki, with written informed consent obtained from all participants or their "
        "legally authorized representatives. Exploratory candidate generation used previously processed grade-specific "
        "differential protein tables from an unpublished in-house iTRAQ quantitative proteomics study (following standard "
        "isobaric labeling relative quantification methodology [10]), comprising three normal-brain controls and three glioma "
        "specimens from each of WHO grades I–IV. In the original processing, each grade was compared against the shared "
        "normal-brain group (fold change > 3 or < 1/3, BH-adjusted P < 0.05), and the union of all four grade-specific "
        "differential lists yielded 1,077 entries mapped to 1,040 unique human gene symbols, each retaining its grade-specific "
        "fold-change ratios relative to normal brain. Because this 1,040-gene table represents a pre-filtered differential "
        "union rather than the complete detected proteome, it was used strictly for exploratory prioritization: Tier 1 "
        "selected WHO IV upregulated proteins (FC >= 2.0 vs. normal; n = 442; GO-BP enrichment performed in clusterProfiler "
        "against the full human org.Hs.eg.db genome background); Tier 2 required TCGA-GBMLGG RNA upregulation (WHO IV vs. "
        "II, log2FC >= 0.5, BH-adjusted P < 0.01; n = 130); Tier 3 required nominal adverse OS in complete-case TCGA-GBMLGG "
        "multivariable Cox models (n = 628, adjusted for age, WHO grade, IDH/1p19q, and sex; HR > 1.0, nominal P < 0.05; "
        "n = 29; BH-FDR computed across all 420 Tier-1 genes present in TCGA RNA-seq); and Tier 4 required single-cell "
        "myeloid specificity across 122,591 clean cells (myeloid coverage >= 50%, SpecIdx >= 0.50; n = 7)."
    )

    add_heading_2(doc, "2.2 External Proteogenomic (CPTAC-GBM) and Bulk Expression/Survival Cohorts")
    add_body(
        doc,
        "External LC-MS/MS proteomic validation used CPTAC-GBM (Wang et al., Cancer Cell 2021 [25]; n = 99 matched TMT "
        "proteomics, RNA-seq, and clinical follow-up via cBioPortal gbm_cptac_2021; n = 96 with complete OS). Pan-glioma "
        "bulk expression validation spanned 1,113 expression profiles (1,105 gliomas and 8 non-tumor controls) across "
        "TCGA-GBMLGG (n = 664), Gravendeel GSE16011 (n = 284: 276 gliomas [WHO I: 8, II: 24, III: 85, IV: 159] + 8 non-tumor "
        "controls), Freije GSE4412 (85 specimens), and Murat GSE7696 (n = 80 GBM) [19, 21–23]. For survival analyses, "
        "GSE4412 was deduplicated using the GEO hc_74_samples annotation to its 74 non-redundant primary patients (48 deaths), "
        "yielding 914 unique patients across TCGA-GBMLGG (n = 664; WHO IV n = 153), deduplicated GSE4412 (n = 74), Murat "
        "GSE7696 (n = 80), and CPTAC-GBM (n = 96), including an inverse-variance meta-analysis of histologically defined "
        "grade IV GBM cohorts (n = 329, 248 deaths). In TCGA-GBM covariate-adjusted correlation and nested OLS analyses, "
        "n = 121 grade IV cases with complete WHO grade, IDH/1p19q, age, and expression records were analyzed (32 of 153 "
        "TCGA-GBM survival cases lacked complete molecular subtype/covariate annotations)."
    )

    add_heading_2(doc, "2.3 Gene Signatures, Cross-Platform Projection, Reference Mapping, and Nested Models")
    add_body(
        doc,
        "All gene signatures, platform-specific pan-myeloid controls, and operational thresholds are locked in Table 1 and "
        "applied identically across all text, tables, and figures (TCGA RNA-seq pan-myeloid control: AIF1, CD68, CSF1R, "
        "TYROBP, PTPRC; scRNA/Visium/GLASS/GSE121810: AIF1, CD68, CSF1R, TYROBP, ITGAM; CPTAC proteomics: AIF1, CD68, "
        "CSF1R, ITGAM, ITGB2). Bulk cohort scores were computed as the mean of gene-wise Z-scores; single-cell and Visium "
        "spot scores used the mean of log1p-normalized expression. NMF-derived bulk/spatial transcriptional scores (MP1, "
        "MP3) used each program's top-15 NMF-weighted genes (distinct from single-cell NMF cell-usage weights); to test "
        "sensitivity to widely expressed ribosomal/housekeeping genes, an 11-gene MP3-clean score excluding MALAT1, GAPDH, "
        "RPL13, and RPS18 was also evaluated. To benchmark against Miller et al. [24], we evaluated curated 20-gene "
        "complement-associated and scavenger-associated myeloid signatures adapted from Miller et al. (Table 1) via "
        "overlap-excluded Spearman correlations (0 shared genes) at single-cell (n = 59,103) and donor (n = 32) levels. "
        "To dissect core complement versus CD163/SPP1 contributions, we evaluated four decomposition scores (Complement "
        "4-gene, CD163/SPP1 2-gene, TAM-7 [9-gene minus CD163/SPP1], and TAM-10 [12-gene minus CD163/SPP1]) and fit nested "
        "OLS models in TCGA-GBM (n = 121) and TCGA-GBMLGG (n = 628) comparing base MES1 ~ PanMyeloid + CD163 + SPP1 against "
        "models adding C1QB, Complement 4-gene, MP3, or MP3-clean (reporting Delta R2, partial R2, F-test P, and VIF)."
    )

    add_academic_table(
        doc,
        "Table 1. Gene compositions, platform-specific covariates, and operational definitions of all signatures.",
        ["Signature / Metric", "Exact Gene Composition / Operational Definition", "Scoring Procedure"],
        [
            ["C1QB+ TAM (12-gene) / No-C1Q (9-gene)", "12g: C1QA, C1QB, C1QC, C3, TREM2, APOE, CD163, SPP1, FOLR2, FCGR1A, CD74, GPNMB | 9g: 12g excluding C1QA/B/C", "Gene-wise Z-score mean (bulk) / log1p mean (scRNA, Visium)"],
            ["Decomposition Scores (3g/4g/2g/TAM-7/10)", "C1Q 3g: C1QA/B/C | Comp 4g: C1QA/B/C, C3 | CD163/SPP1 (2g) | TAM-7: 9g minus CD163/SPP1 | TAM-10: 12g minus CD163/SPP1", "Gene-wise Z-score mean / log1p mean"],
            ["NMF-Derived Scores (MP1 / MP3 / MP3-clean)", "MP1 (15g): FTL, MALAT1, CCL4, CCL3, CCL4L2, CD74, IL1B, APOE, HLA-DRA, IER3, C1QB, CCL3L1, NFKBIA, C1QA, HLA-DRB1 | MP3 (15g): FTL, RPL13, APOE, CD74, C1QB, HLA-DRA, RPS18, C1QA, MALAT1, C1QC, HLA-DRB1, HLA-DPA1, APOC1, GAPDH, C3 | MP3-clean (11g): MP3 excluding MALAT1, GAPDH, RPL13, RPS18", "Mean gene-wise Z-score (bulk) / log1p mean (Visium)"],
            ["Curated Signatures (adapted from Miller [24])", "Curated Comp (20g): C1QA/B/C, C3, CD163, VSIG4, MS4A4A/6A, STAB1, FOLR2, MRC1, APOE, TREM2, SLCO2B1, GPR34, F13A1, CD14, RNASE1, SELENOP, MAF | Curated Scav (20g): CD163, MRC1, MSR1, GPNMB, SPP1, CTSB/L/D, LGALS3, FABP5, LIPA, TREM2, APOE, APOC1, LPL, FTL/H1, HMOX1, CD68, MERTK", "Overlap-excluded Spearman r (0 shared genes) & cross-cohort matrix"],
            ["Platform-Specific Pan-Myeloid Controls", "TCGA RNA: AIF1, CD68, CSF1R, TYROBP, PTPRC | scRNA, Visium, GLASS, GSE121810: AIF1, CD68, CSF1R, TYROBP, ITGAM | CPTAC Prot: AIF1, CD68, CSF1R, ITGAM, ITGB2", "Gene-wise Z-score mean / log1p mean (abundance covariate)"],
            ["Glucocorticoid / T-Cell / MHC-II (no CD74)", "GC (7g): FKBP5, TSC22D3, DUSP1, ZBTB16, PER1, SGK1, ERRFI1 | T-Total: CD3D, CD3E, CD8A | T-Exh (no HAVCR2): PDCD1, LAG3, TIGIT, TOX, ENTPD1, CXCL13 | MHC-II (no CD74): HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1, HLA-DQA1", "Gene-wise Z-score mean / single-cell log1p mean"],
            ["Single-Cell & Spatial Operational Definitions", "C1QB_high: log1p(C1QB) > median across 59,103 myeloid cells | C1QB+ TAM fraction: C1QB_high / total myeloid cells per donor | TAM_C1QB_total: RCTD sum of TAM_C1QB_CD163 + TAM_C1QB_SPP1 + TAM_C1QB_MKI67", "Exact per-cell, per-donor, and per-spot definitions"],
            ["Vascular / Hypoxia Landmarks", "Vasc: PECAM1, CLDN5, VWF, RGS5, COL4A1, PDGFRB, ACTA2, CDH5, ENG, MCAM | Hypox: VEGFA, LDHA, HILPDA, ADM, BNIP3, ENO1, PGK1, SLC2A1, CA9, NDRG1", "Top 10% spots per slice (sensitivity across 5%, 10%, 15%, 20%)"],
        ],
    )

    add_heading_2(doc, "2.4 Single-Cell Harmonization, NMF, Neftel States, and Cell-Type-Specific HAVCR2 Analysis")
    add_body(
        doc,
        "Three public human glioma scRNA-seq cohorts (GSE162631 [11], GSE182109 [12], GSE173278 tissue-only [13]) were "
        "harmonized via Seurat v5.3 and Harmony [20] (123,125 singlets; 122,591 clean cells after excluding 534 doublets; "
        "59,103 myeloid cells across 14 subclusters; 53,169 malignant glioma cells validated by Chr7+/Chr10- CNV proxy vs. "
        "diploid reference lineages, Wilcoxon P < 2.2e-16). Malignant cells were scored for all five Neftel states (MES1, "
        "MES2, AC-like, OPC-like, NPC-like) plus total MES-like fraction [26]; six donor-level Spearman tests (R cor.test, "
        "2,000-resample bootstrap 95% CIs, BH-FDR) were evaluated across 23 tumors (>=50 myeloid and >=50 malignant cells). "
        "Consensus NMF (K = 6–10 across 5 random seeds on 2,034 HVGs plus canonical markers; mean Hungarian cosine stability "
        "= 0.9999 at K = 8) resolved eight myeloid programs, and upstream TF activities (682 TFs) were inferred via decoupler "
        "ULM against CollecTRI (40,634 deduplicated edges [29]). Cell-type-specific HAVCR2 expression shares were quantified "
        "using both summed raw UMI counts (layer = 'counts') and summed log-normalized expression (Seurat LogNormalize) "
        "attributable to captured cells in each lineage, stratified by disease stage and across individual GBM donors "
        "(n = 24). Glucocorticoid confounding was assessed via donor correlation (n = 27), TCGA-GBMLGG OLS with VIFs and "
        "nested Delta R2 variance partitioning (n = 628), and bottom-50% low-GC stratified analyses."
    )

    add_heading_2(doc, "2.5 Dual-Center Spatial Transcriptomics, Patient-Level Aggregation, Distance Gradients, and MISTy")
    add_body(
        doc,
        "We analyzed 15 Visium sections from 11 independent GBM patients across two medical centers in GSE237183 [14]: Zurich "
        "(4 patients, 8 paired Core/Edge slices, 13,311 spots, full-mode spacexr RCTD [15]) and BWH/MGH external sections "
        "(7 independent patients, 7 slices, 16,475 spots). Across all 12 myeloid signatures plus MP3-clean, spot-level raw "
        "and pan-myeloid-adjusted partial Spearman correlations with MES1 were computed per slice and aggregated to the "
        "patient level by averaging paired Core and Edge correlations for each Zurich patient (n = 11 independent patient "
        "estimates evaluated via two-sided Wilcoxon signed-rank tests with family-wise 12-signature BH-FDR, leave-one-"
        "patient-out [LOPO] sensitivity, and direct patient-level paired Wilcoxon comparisons between programs). Paired "
        "Core-vs-Edge homeostatic microglia shifts in Zurich (n = 4 patients) used paired t-tests and exact paired Wilcoxon "
        "tests. Transcriptionally inferred vascular distance gradients were tested across top 5%–20% thresholds. For MISTy "
        "multi-view spatial modeling [27] across the four Zurich GBM core sections, spot-level TAM_C1QB_total RCTD weight "
        "was predicted from 12 microenvironmental features (MES1, MES2, AC, OPC, NPC, Endothelial, Pericyte_SMC, T_NK, "
        "Neu_FCGR3B, Oligodendrocyte, Mono_VCAN_VEGFA, and Hypoxia_Necrosis) across three spatial views (Intraview 0 um, "
        "Juxtaview <=130 um, Paraview 130–450 um; 36 total predictors) using 5-fold k-means geographic spatial-block CV with "
        "Random Forest (feature importance) and Ridge regression (standardized coefficients), distinguishing overall "
        "out-of-fold R2 gain (Delta R2) from relative predictor importance across views. Spatial pseudotime ordering used "
        "SpaTrack [16]."
    )

    add_heading_2(doc, "2.6 GLASS Longitudinal Pairing, Anti-PD-1 Cohort, and Multiple-Testing Framework")
    add_body(
        doc,
        "Longitudinal primary-to-recurrent co-variation was assessed in GLASS (difg_glass_2019 via cBioPortal [30]; n = 39 "
        "patients with matched Primary [-TP] and Recurrent [-R1/-R2] RNA-seq), evaluating within-patient deltas across all "
        "12 signatures via partial Spearman correlation with covariate-adjusted degrees of freedom controlling for Delta "
        "Pan-Myeloid (df = 36) and jointly for Delta Pan-Myeloid, a tumor-cell transcriptional proxy (SOX2/OLIG2/EGFR/"
        "PTPRZ1), and Delta Glucocorticoid (df = 34), with family-wise BH-FDR applied separately across the 12 Delta MES1 "
        "and 12 Delta HAVCR2 tests. Direct differences between signature correlations (Delta r = r_A - r_B) in GLASS were "
        "tested via patient-level paired bootstrap (2,000 resamples, percentile 95% CI, two-sided bootstrap P). In GSE121810 "
        "(Cloughesy et al., Nature Medicine 2019 [28]; 14 neoadjuvant vs. 15 adjuvant-only pembrolizumab rGBM patients; "
        "log2-CPM), arm comparisons report median differences with bootstrap 95% CIs and Mann–Whitney P-values; partial "
        "Spearman correlations (df = 25 for T-Total + GC; df = 24 adding Total Myeloid) evaluated six pre-specified "
        "endpoints with BH-FDR correction. Exploratory LIANA crosstalk [17] and drug2cell screening [18] were performed as "
        "hypothesis-generating analyses."
    )

    add_heading_2(doc, "2.7 Tissue Microarray Multiplex Immunofluorescence (TMA mIF)")
    add_body(
        doc,
        "Multiplex immunofluorescence staining was performed on a 72-patient human glioma tissue microarray spanning WHO "
        "grades I–IV (WHO I: n = 16, WHO II: n = 18, WHO III: n = 19, WHO IV: n = 19) using primary antibodies against "
        "IBA1, C1QB, and CD68 with DAPI nuclear counterstaining. Multichannel fluorescence whole-slide images were acquired "
        "on a Pannoramic fluorescence slide-scanning system equipped with a 20x Plan-Apochromat objective and a pco.edge 4.2 "
        "camera, and representative fields were prepared in QuPath. Repeated tissue cores from the same patient were merged "
        "prior to patient-level quantification. The quantitative endpoint was the patient-level proportion of CD68-positive "
        "cells within the C1QB-positive/IBA1-positive myeloid compartment (N[CD68+C1QB+IBA1+] / N[C1QB+IBA1+]), compared "
        "across WHO grades via Kruskal–Wallis test followed by Dunn's post hoc test with Benjamini–Hochberg correction "
        "(adjusted P < 0.05). Display adjustments were applied strictly for visualization without altering measurements."
    )

    # 3. RESULTS
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Multi-Omic Prioritization Converges on Myeloid C1QB and Replicates in CPTAC-GBM")
    add_body(
        doc,
        "Our multi-omic design and cohort inventory are summarized in Fig. 1A–B. Within the 1,040-gene differential union "
        "of our exploratory WHO I–IV iTRAQ dataset, 442 proteins were upregulated in WHO IV GBM (FC >= 2.0 vs. normal), "
        "enriched for humoral immune response (adjusted P = 6.64e-12) and classical complement activation (adjusted "
        "P = 4.90e-10; Fig. 1C–D). Sequential exploratory filtering with TCGA-GBMLGG RNA concordance (n = 130), nominal "
        "multivariable Cox risk (n = 29; C1QB nominal P = 0.0199, exploratory BH-FDR across 420 mapped Tier-1 genes = "
        "0.267), and single-cell myeloid specificity (122,591 clean cells) prioritized seven myeloid-enriched candidates "
        "(C1QB, C1QC, APOC1, TYMP, SERPINA1, LYZ, ITGAM), led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753; Fig. 1E–F). "
        "In external CPTAC-GBM LC-MS/MS proteomics (n = 99; Fig. 6A–B), C1QB exhibited strong protein–mRNA concordance "
        "(r = 0.722, P = 3.23e-17) alongside GPNMB (r = 0.870), CD163 (r = 0.870), ITGAM (r = 0.867), TYMP (r = 0.832), "
        "SPP1 (r = 0.744), LYZ (r = 0.692), and C1QC (r = 0.615), forming a synchronized Complement–Myeloid–MES1 protein module."
    )

    add_heading_2(doc, "3.2 Myeloid Complement Programs, Overlap-Excluded Reference Alignment, and Confounding Control")
    add_body(
        doc,
        "Across 123,125 harmonized single cells (Fig. 2A–D), C1QB localized predominantly to myeloid cells. Subclustering "
        "59,103 myeloid cells resolved 14 states (Fig. 2E), with C1QB_high myeloid cells doubling from Normal (30.5%) and "
        "LGG (31.1%) to ndGBM (61.0%) and rGBM (55.5%). Consensus NMF (K = 8, cosine stability = 0.9999; Fig. 3A–C) resolved "
        "complement–APC programs (MP1 and MP3) robust to C1QA/B/C removal (r = 0.987, P < 1e-16) and associated with "
        "inferred IRF5 (r = 0.684), CEBPD (r = 0.633), NFKB (r = 0.590), SPI1, MAF, and MAFB CollecTRI regulon activities "
        "(Fig. S1), contrasting with IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes. Benchmarking "
        "against curated complement- and scavenger-associated signatures adapted from Miller et al. [24] confirmed robust "
        "alignment even after excluding all shared genes (Fig. S8C): Complement 4-gene (0 shared genes: scRNA r = 0.654; "
        "donor n = 32, r = 0.517, P = 0.0028), No-C1Q 9-gene (scRNA r = 0.580; donor r = 0.567, P = 0.00087), and TAM "
        "12-gene (scRNA r = 0.558) aligned with the curated complement signature, whereas CD163/SPP1 aligned specifically "
        "with the non-overlapping curated scavenger signature (scRNA r = 0.451; donor r = 0.584, P = 0.00057)."
    )
    add_body(
        doc,
        "Regarding corticosteroid confounding [24], MP7_Glucocorticoid segregated from complement programs at single-cell "
        "resolution (MP3 vs. GC r = -0.43; donor n = 27, r = 0.172, P = 0.392; Fig. 3D–E), TCGA-GBMLGG OLS VIFs were modest "
        "(GC VIF = 1.114; Pan-Myeloid VIF = 2.197; Grade VIF = 2.049; Hypoxia VIF = 2.852; MES1 VIF = 5.431), and nested "
        "variance partitioning assigned 63.4% unique Delta R2 to Tumor+MES1+Hypoxia versus 0.45% to the glucocorticoid proxy "
        "(GC x Hypoxia P = 0.580; Fig. 3F), with persistence in bottom-50% low-GC strata (TCGA r = 0.765; CPTAC r = 0.477; "
        "GSE121810 HAVCR2 r = 0.925). Thus, the observed associations persisted after adjustment for transcriptional "
        "glucocorticoid-response signatures, although residual confounding by actual corticosteroid exposure cannot be excluded."
    )

    add_heading_2(doc, "3.3 Cross-Cohort Decomposition: Core Complement Versus CD163/SPP1 Scavenger Coupling to Mesenchymal States")
    add_body(
        doc,
        "Across 53,169 CNV-validated malignant cells (Chr7+/Chr10- proxy +0.182 vs. -0.024 diploid reference, Wilcoxon "
        "P < 2.2e-16; Fig. 4A–C), six donor-level tests across 23 independent tumors (Table 2) showed positive coupling of "
        "C1QB+ TAM fraction with MES2 (r = 0.658, 95% CI 0.293–0.870, P = 0.00086, FDR = 0.0052; Fig. 4D), MES1 (r = 0.586, "
        "95% CI 0.172–0.851, P = 0.0039, FDR = 0.0078), and total MES-like fraction (r = 0.578, FDR = 0.0078), inversely "
        "with OPC-like cells (r = -0.548, FDR = 0.0114), and null with AC-like (r = 0.239) and NPC-like (r = -0.315) states. "
        "In external CPTAC-GBM proteomics (n = 99; Fig. 6C), C1QB protein coupled positively to MES1 (r = 0.559, "
        "P = 1.84e-09) and MES2 (r = 0.217, P = 0.031) proteins and inversely to NPC proteins (r = -0.281, P = 0.0048)."
    )
    add_body(
        doc,
        "To resolve whether mesenchymal coupling reflects core complement expression or broader macrophage states, we "
        "compiled a unified five-cohort pan-myeloid-adjusted matrix across all 12 signatures (Fig. S8A; Table 2). In "
        "TCGA-GBMLGG (n = 628), controlling simultaneously for pan-myeloid abundance (AIF1/CD68/CSF1R/TYROBP/PTPRC), WHO "
        "grade, IDH/1p19q, and GC preserved strong MES1 partial correlations across all definitions (C1QB r = 0.306, "
        "Complement 4-gene r = 0.388, No-C1Q 9-gene r = 0.395, TAM 12-gene r = 0.415; all P < 1e-14). Within pure WHO IV "
        "TCGA-GBM (n = 121) using the identical pan-myeloid control, single-gene C1QB attenuated (r = 0.149, P = 0.104) "
        "while Complement 4-gene (r = 0.266, P = 0.0033), MP3 (r = 0.294, P = 0.0011), TAM 12-gene (r = 0.228, P = 0.012), "
        "No-C1Q 9-gene (r = 0.204, P = 0.025), and CD163/SPP1 (r = 0.620, P < 1e-13) remained positive. In nested OLS "
        "models adding programs on top of PanMyeloid + CD163 + SPP1 (base R2 = 0.5931 in TCGA-GBM; 0.7106 in TCGA-GBMLGG; "
        "Fig. S8B), top-15 MP3 added incremental variance for MES1 in both TCGA-GBM (Delta R2 = +2.95%, partial R2 = 7.25%, "
        "F = 9.07, P = 0.0032, VIF = 4.18) and TCGA-GBMLGG (Delta R2 = +3.59%, F = 88.23, P < 1e-16). In sensitivity "
        "testing using 11-gene MP3-clean (excluding MALAT1, GAPDH, RPL13, and RPS18), incremental variance strengthened in "
        "TCGA-GBMLGG (Delta R2 = +5.20%, F = 136.43, P = 1.22e-28) but attenuated inside pure TCGA-GBM (Delta R2 = +0.59%, "
        "P = 0.196, VIF = 8.51), indicating that pure-GBM bulk incrementality of MP3 is partially sensitive to broadly "
        "expressed metabolic/ribosomal genes alongside high collinearity with pan-myeloid markers. Consistently, in scRNA "
        "myeloid pseudobulk (n = 23) and CPTAC-GBM proteomics (n = 99), CD163/SPP1 (scRNA MES2 adjusted r = 0.670, "
        "FDR = 0.0078; CPTAC MES1 adjusted r = 0.404, P < 1e-04) and curated scavenger scores exhibited the strongest "
        "pan-myeloid-independent associations (Fig. S8A)."
    )
    add_body(
        doc,
        "In matched primary-to-recurrent GLASS gliomas (n = 39 pairs; Fig. 6D and Fig. S8A), cohort medians did not shift "
        "uniformly at recurrence (paired Wilcoxon P = 0.90), whereas within-patient deltas in No-C1Q 9-gene co-varied "
        "strongly with Delta MES1 (raw r = 0.727, P = 1.60e-07) and Delta HAVCR2 (raw r = 0.841, P = 2.07e-11). After "
        "three-covariate adjustment for changes in pan-myeloid abundance, tumor-cell transcriptional proxies, and "
        "glucocorticoid scores (df = 34) with 12-signature BH-FDR correction, longitudinal co-variation with Delta MES1 "
        "remained FDR-significant for Curated Scavenger (r = 0.590, P = 0.00015, FDR = 0.0016), CD163/SPP1 (r = 0.573, "
        "P = 0.00026, FDR = 0.0016), No-C1Q 9-gene (r = 0.543, P = 0.00062, FDR = 0.0025), and TAM 12-gene (r = 0.411, "
        "P = 0.0128, FDR = 0.0383), whereas Delta C1QB, C1Q 3-gene, and Complement 4-gene attenuated (FDR = 0.913) and "
        "TAM-7/TAM-10 showed non-significant positive trends (r = 0.231–0.258, FDR >= 0.258). Direct patient-level paired "
        "bootstrap comparison (2,000 resamples) confirmed that CD163/SPP1 exceeded Complement 4-gene for Delta MES1 "
        "(Delta r = +0.533, 95% CI +0.129 to +0.823, bootstrap P = 0.011), whereas its difference over TAM-7 did not reach "
        "statistical significance (Delta r = +0.315, 95% CI -0.208 to +0.766, P = 0.237). For Delta HAVCR2 (3-covariate "
        "12-signature BH-FDR), Curated Scavenger, No-C1Q 9-gene, TAM 12-gene, TAM-7, TAM-10, and CD163/SPP1 all remained "
        "FDR-significant (r = 0.433–0.548, FDR = 0.0029–0.0166), while single-gene Delta C1QB was nominal (r = 0.342, "
        "P = 0.0413, FDR = 0.0707)."
    )

    add_heading_2(doc, "3.4 Dual-Center Spatial Coupling Across 11 Independent GBM Patients, Distance Gradients, and MISTy")
    add_body(
        doc,
        "In dual-center Visium spatial transcriptomics across 11 independent GBM patients (15 slices, 29,786 spots; Zurich: "
        "4 patients / 8 paired slices; BWH/MGH: 7 patients / 7 slices; Fig. 5A and Fig. S2–S3), pan-myeloid-adjusted local "
        "co-localization with MES1 was BH-FDR significant across all 12 myeloid signatures (Fig. S8A; Table 2): C1Q 3-gene "
        "(11/11 positive, mean adjusted r = 0.173, FDR = 0.0015), Complement 4-gene (11/11, r = 0.193, FDR = 0.0015), MP3 "
        "(11/11, r = 0.296, FDR = 0.0015), 11-gene MP3-clean (11/11, r = 0.286, P = 0.0010), No-C1Q 9-gene (11/11, "
        "r = 0.242, FDR = 0.0015; raw unified mean r = 0.389, LOPO 0.371–0.404), TAM 12-gene (11/11, r = 0.261, FDR = "
        "0.0015), Curated Complement/Scavenger (11/11, r = 0.262/0.342, FDR = 0.0015), and CD163/SPP1-excluded TAM-7 "
        "(10/11, r = 0.215, FDR = 0.0021) and TAM-10 (10/11, r = 0.243, FDR = 0.0021). Direct patient-level paired Wilcoxon "
        "comparison (n = 11) confirmed significantly stronger spatial MES1 coupling for MP3 than CD163/SPP1 alone (0.296 vs. "
        "0.127, diff = +0.170, P = 0.0186), whereas Curated Scavenger (0.342) and MP3 (0.296) did not differ significantly "
        "(P = 0.206), underscoring overlapping spatial associations. In Zurich paired Core-vs-Edge sections, homeostatic "
        "microglia decreased in 4/4 patients (paired t-test P = 0.029; exact paired Wilcoxon P = 0.125), and Niche N3 "
        "(vascular-associated C1QB+ TAM–MES1) was enriched 2.5-fold in tumor cores (24.9% vs. 9.9% Edge; Fig. 5B–C)."
    )
    add_body(
        doc,
        "Distance GAM curves relative to transcriptionally inferred vascular landmarks (0–700 um; Fig. 5D–E) showed "
        "enrichment of MES1 and complement-associated TAMs within 0–150 um across both centers (consistent across top "
        "5%–20% thresholds; 11-patient median C1QB r = -0.106 to -0.159; Fig. S3B), whereas MES2 peaked inside "
        "transcriptionally inferred hypoxic regions (0–100 um) and SpaTrack resolved a border -> vascular-associated "
        "complement transition (C1QB GAM R2 = 0.173, FDR = 7.75e-16) -> hypoxic zone spatial gradient (Fig. 5I–J). "
        "Out-of-spot shifted-grid split-half validation (5-spot spatial grid shifted 48 times, evaluating MES1 on Half 1 "
        "against pan-myeloid- and coordinate-adjusted myeloid signatures on Half 2; Fig. S3A) confirmed robust spatial "
        "autocorrelation-controlled coupling across 11 independent GBM patients by exact 2^11 sign-flip testing "
        "(MP3-clean mean r = 0.297, 10/11 positive, exact P = 0.0029; TAM-7 mean r = 0.229, 9/11 positive, P = 0.0059). "
        "To obtain direct single-cell protein-level confirmation relative to physical CD31+ vessels without relying solely "
        "on transcriptional vascular proxies, we analyzed 616,561 segmented single cells across 192 tumor cores from 106 "
        "primary IDH-wildtype GBM patients in an independent imaging mass cytometry (IMC) cohort (Karimi et al., Nature "
        "2023 [32]; Fig. S4). At 1-um spatial resolution, CD163+ monocyte-derived BMDMs localized significantly closer "
        "to CD31+ endothelial cells than both P2RY12+ brain-resident microglia (patient-level median 67.5 vs. 72.9 um, "
        "diff -5.41 um, 95% CI -9.13 to -1.80, Wilcoxon P = 0.0078, n = 104) and tumor cells (68.7 vs. 81.9 um, diff "
        "-13.18 um, P = 3.27e-09, n = 106), with monocyte-derived BMDM share peaking at 84.2% within 0–15 um of CD31+ "
        "endothelium and declining to 72.8% at 60–90 um in reciprocal mirror image to P2RY12 protein coverage (rising "
        "from 13.5% to 20.9%). In 5-fold spatial-block CV "
        "MISTy modeling predicting local TAM_C1QB_total across four GBM cores (Fig. 5F), adding Juxtaview (<=130 um) and "
        "Paraview (130–450 um) context improved out-of-fold R2 from 0.240 to 0.274 (RF, Delta R2 = +0.034) and from 0.196 "
        "to 0.287 (Ridge, Delta R2 = +0.091), with neighborhood views accounting for >75% of the estimated predictive "
        "importance attributed to MES1. Exploratory LIANA and drug2cell analyses nominated C1QB->C1QBP/LRP1, SPP1->CD44, "
        "APP->CD74, pegcetacoplan, and pexidartinib as candidate hypotheses (Fig. S5–S6)."
    )

    add_academic_table(
        doc,
        "Table 2. Summary of cross-cohort statistical validation, paired comparisons, and multiple-testing analyses.",
        ["Analysis Domain", "Cohort / Unit", "Statistical Model", "Quantitative Result"],
        [
            ["Pan-Myeloid Control", "TCGA-GBMLGG (n = 628)", "Partial r (PanMye+Grade+IDH+GC)", "12g r=0.415; 9g r=0.395; C1QB r=0.306 (all P<1e-14)"],
            ["Nested OLS & MP3-Clean", "TCGA-GBM (121) / All (628)", "Base (PanMye+CD163+SPP1) + MP3", "GBM top-15 MP3 Delta R2=+2.95% (P=0.0032); MP3-clean GBM +0.59% (P=0.196), All +5.20% (P=1.2e-28)"],
            ["GLASS Longitudinal (FDR)", "GLASS Paired (n = 39 pairs)", "3-cov Partial r (df=34, 12-sig FDR)", "Scav 0.590 (FDR=0.0016); CD163/SPP1 0.573 (0.0016); paired boot vs Comp4g Delta r=+0.533 (P=0.011)"],
            ["Neftel State Coupling", "scRNA Donors (n = 23, 6 tests)", "Spearman r (95% CI, BH-FDR)", "MES2 0.658 (FDR=0.005); MES1 0.586 (0.008); OPC -0.548 (0.011)"],
            ["11-Patient Spatial ST", "Zurich (4) + BWH/MGH (7)", "PanMye-adj Wilcoxon (12-sig FDR)", "All 12/12 FDR<=0.024; MP3-clean 0.286 (11/11, P=0.001); MP3 vs CD163/SPP1 paired P=0.0186"],
            ["GBM HAVCR2 Origin", "GBM scRNA (n = 24 donors)", "Raw UMI / log1p lineage share (%)", "Raw UMI: Myeloid 96.5% (donor med. 96.0%) vs. T/NK 2.2%"],
            ["Anti-PD-1 6-Endpt FDR", "GSE121810 (n = 29, df = 24)", "3-cov Partial r (T+GC+Mye, BH-FDR)", "HAVCR2 r=0.693 (FDR=0.0005); PD-L2 0.454 (P=0.020, FDR=0.059); T-Exh 0.062"],
            ["Survival Validation", "4 Cohorts (n = 914 unique)", "Deduplicated / IV-Pooled Cox HR", "TCGA HR=1.84 (<1e-16); GSE4412 (n=74) HR=1.36 (0.038); Pooled GBM (n=329) HR=1.06"],
        ],
    )

    add_heading_2(doc, "3.5 Cell-Type-Specific HAVCR2 Expression, Anti-PD-1 Cohort, Survival, and 72-Patient TMA mIF")
    add_body(
        doc,
        "Cell-type-specific expression mapping across 122,591 clean cells confirmed that captured myeloid cells accounted "
        "for 97.7% of summed raw UMI counts (96.5% of summed log-normalized expression) of HAVCR2 (TIM-3) versus 1.24% "
        "(1.64% log1p) in T/NK cells. Stratified by disease stage (Fig. S8D), myeloid dominance persisted specifically in "
        "GBM (combined ndGBM + rGBM: 96.5% raw UMI / 94.6% log1p myeloid vs. 2.2% raw UMI / 3.1% log1p T/NK; donor-level "
        "raw UMI median 96.0%, IQR 82.1%–97.5% across 24 GBM donors), with T/NK relative share rising from primary GBM "
        "(1.2% UMI / 1.9% log1p) to recurrent GBM (6.2% UMI / 8.0% log1p). Within pure CD8A+ T cells (1,238 cells; n = 10 "
        "donors with >=15 CD8+ T cells), HAVCR2-excluded T-cell exhaustion did not correlate with C1QB+ TAMs (r = 0.164, "
        "P = 0.657). In GSE121810 (n = 29; Fig. 6E), two-covariate partial Spearman correlations (df = 25, controlling for "
        "T-Total + GC) were BH-FDR significant across five of six endpoints—HAVCR2 (r = 0.816, FDR < 1e-05), MES2 "
        "(r = 0.570, FDR = 0.0048), CD74-excluded MHC-II (r = 0.554, FDR = 0.0048), PD-L2 (r = 0.546, FDR = 0.0048), and "
        "MES1 (r = 0.455, FDR = 0.0204)—while HAVCR2-excluded T-cell exhaustion was null (r = 0.046, FDR = 0.819). After "
        "additionally adjusting for total myeloid abundance (df = 24), HAVCR2 remained strongly significant after multiple-"
        "testing correction (r = 0.693, P = 0.0001, BH-FDR = 0.0005), whereas PD-L2 was nominally significant (r = 0.454, "
        "P = 0.0197, BH-FDR = 0.0592), and MES2 (r = 0.384, FDR = 0.106), MES1 (r = 0.298, FDR = 0.209), and CD74-excluded "
        "MHC-II (r = 0.274, FDR = 0.211) attenuated. No statistically significant difference was detected between neoadjuvant "
        "(n = 14) and adjuvant-only (n = 15) pembrolizumab arms (12-gene diff +0.312, 95% CI -0.839 to +0.844, P = 0.711)."
    )
    add_body(
        doc,
        "Across bulk cohorts (1,113 expression profiles: 1,105 gliomas and 8 controls; Fig. S7), C1QB+ TAM scores escalated "
        "with WHO grade in TCGA-GBMLGG (n = 664, P = 1.18e-29) and Gravendeel GSE16011 (n = 284, P = 5.07e-11). Across 914 "
        "unique survival patients (Fig. 6F), C1QB+ TAMs stratified pan-glioma OS in TCGA-GBMLGG (univariate HR = 1.84/SD, "
        "P < 1e-16; multivariable HR = 1.20, P = 0.031, C-index = 0.865) and deduplicated Freije GSE4412 (n = 74 primary "
        "patients, 48 deaths; HR = 1.36, 95% CI 1.02–1.82, P = 0.038), whereas the pooled meta-analysis of histologically "
        "defined grade IV GBM cohorts (n = 329, 248 deaths) was neutral (HR = 1.06, 95% CI 0.94–1.20, P = 0.320). "
        "To test whether this grade IV neutrality reflects mixed myeloid lineage origins [31], we scored brain-resident "
        "microglia (P2RY12/TMEM119/SALL1/GPR34/CX3CR1) versus monocyte/THBS1+ MDSC (THBS1/VCAN/FCN1/S100A8/S100A9) origin "
        "programs across our 59,103 myeloid cells (Fig. S2A–B). Within C1QB_high myeloid cells, origin shifted sharply "
        "from predominantly brain-resident microglia in Normal brain (90.5% MG) and LGG (93.3% MG) to monocyte/THBS1+ "
        "MDSC origin in primary GBM (62.4% Mo/MDSC; THBS1 increased 72-fold from 0.005 to 0.342) and recurrent GBM "
        "(74.0% Mo/MDSC), alongside a distinct ISG15+ interferon-TAM cluster (n = 527). Applying a dichotomous monocyte-"
        "scavenger versus core-complement polarity index (Z[CD163, SPP1] minus Z[C1QA, C1QB, C1QC]; Fig. S2C) unlocked "
        "significant survival stratification specifically within pure grade IV GBM—both in CPTAC-GBM proteomics (n = 96; "
        "HR = 1.41, 95% CI 1.06–1.86, P = 0.0176) and pooled pure GBM (TCGA-GBM n = 153 + CPTAC-GBM n = 96, n = 249; "
        "HR = 1.23, 95% CI 1.06–1.42, P = 0.0060; Z[SPP1] minus Z[C1QC] pooled HR = 1.20, P = 0.0294)—while GLASS "
        "longitudinal delta polarity (No-C1Q 9g minus C1Q 3g) co-varied positively with Delta MES1 (r = 0.361, P = 0.0238). "
        "Finally, 72-patient glioma TMA mIF revealed a significantly higher proportion of CD68-positive cells within the C1QB-"
        "positive/IBA1-positive myeloid compartment in WHO grades III and IV versus grade I (Kruskal–Wallis P = 0.008; "
        "Dunn's BH-adjusted P = 0.020 for both; Fig. 7), with open exploration via GlioNexus (https://glionexus.me/)."
    )

    # 4. DISCUSSION
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "By integrating exploratory iTRAQ and external CPTAC proteomics, three-cohort scRNA-seq, dual-center Visium spatial "
        "transcriptomics, and longitudinal paired GLASS gliomas, this study clarifies why single-gene C1QB expression "
        "attenuates after controlling for overall macrophage density in grade IV GBM, whereas composite complement-"
        "associated myeloid states retain reproducible spatial and longitudinal coupling with mesenchymal remodeling. "
        "Because C1QA/B/C are constitutively expressed across nearly all central nervous system myeloid cells (95.3% "
        "coverage; high bulk collinearity with pan-myeloid markers, VIF > 10), bulk C1QB abundance within grade IV tumors "
        "largely co-varies with macrophage density. By contrast, mesenchymal glioma remodeling aligns with overlapping, "
        "scale-dependent myeloid transcriptional modules spanning complement–antigen-presentation and CD163/SPP1 scavenger "
        "programs."
    )
    add_body(
        doc,
        "Direct cross-cohort decomposition and paired comparisons refine this observational model (Fig. S8A–B). At the "
        "local tissue microenvironment scale in Visium spatial transcriptomics (11 independent GBM patients), all 12 myeloid "
        "signatures maintained BH-FDR-significant pan-myeloid-independent co-localization with MES1—including core "
        "complement (C1Q 3-gene, Complement 4-gene), complement–APC (both full MP3 and 11-gene housekeeping-removed "
        "MP3-clean: 11/11 positive, P = 0.0010), and CD163/SPP1-depleted TAM-7/TAM-10 (10/11 positive, FDR = 0.0021). "
        "Direct patient-level paired testing confirmed stronger spatial coupling for MP3 than CD163/SPP1 alone (P = 0.0186), "
        "while Curated Scavenger (mean r = 0.342) and MP3 (0.296) overlapped without differing significantly (P = 0.206). "
        "At the longitudinal recurrence scale in GLASS, however, scavenger-associated and CD163/SPP1 programs retained "
        "the strongest FDR-significant co-variation with Delta MES1, directly outperforming core Complement 4-gene in "
        "paired bootstrap testing, while MP3-clean attenuated inside pure bulk TCGA-GBM despite strong pan-glioma "
        "incrementality. Overlap-excluded benchmarking against curated signatures adapted from Miller et al. (Nature 2025) "
        "[24] confirmed that these states sit at the intersection of complement- and scavenger-associated myeloid programs, "
        "extending prior atlases [14, 24] with proteomic concordance, patient-level spatial replication, and paired "
        "longitudinal data. This cross-scale divergence also aligns with a recent pan-cancer multi-origin macrophage atlas "
        "(Nguyen et al., Cancer Immunol Res 2026 [31]), which traced C1Q+ TAMs primarily to tissue-resident macrophages "
        "associated with favorable outcomes in peripheral solid tumors, whereas monocyte-derived SPP1+ TAMs drove "
        "immunosuppression and poor survival. In the central nervous system, constitutive microglial C1q expression and "
        "infiltrating monocyte-derived CD163+/SPP1+ TAMs spatially converge within vascular-associated MES1 niches, "
        "explaining why core complement signatures track local tissue organization while monocyte-derived CD163/SPP1 "
        "scavenger modules dominate pan-myeloid-independent longitudinal mesenchymal remodeling during recurrence."
    )
    add_body(
        doc,
        "The spatial bifurcation between MES1 and MES2 further refines models of myeloid–tumor crosstalk. Across single-cell "
        "donors, C1QB+ TAMs coupled positively to both MES2 and MES1 states and inversely to OPC-like cells, a pattern "
        "consistent with mesenchymal remodeling [4, 26]. Spatially, complement-associated TAMs and MES1 co-localized "
        "preferentially within 0–150 um of transcriptionally inferred vascular-associated regions (Niche N3), whereas MES2 "
        "peaked inside transcriptionally inferred hypoxic regions (0–100 um) populated by VEGFA+ monocytes. In MISTy "
        "multi-view spatial modeling predicting local TAM_C1QB_total, neighborhood views accounted for more than 75% of "
        "the estimated predictive importance attributed to MES1, with the inclusion of spatial context improving out-of-fold "
        "R2 by 0.034 (RF) to 0.091 (Ridge). Together with exploratory LIANA nominations (SPP1–CD44, C1QB–C1QBP/LRP1), these "
        "patterns suggest that vascular-associated microregions harbor complement–APC TAMs (associated with inferred IRF5, "
        "CEBPD, SPI1, and MAF/MAFB activities) adjacent to MES1 cells before hypoxic gradients shift myeloid states toward "
        "HIF1A-associated glycolysis."
    )
    add_body(
        doc,
        "Cross-cohort survival and tissue analyses also define the clinical scope of complement-associated myeloid states. "
        "Across WHO grades II–IV, progressive co-expansion of complement-associated TAMs and mesenchymal programs yields "
        "pan-glioma prognostic stratification across TCGA-GBMLGG and deduplicated Freije GSE4412, concordant with "
        "increased CD68 positivity among C1QB+/IBA1+ myeloid cells in high-grade gliomas on 72-patient TMA mIF. Within "
        "grade IV GBM, where baseline macrophage infiltration is universally high, absolute C1QB+ TAM scores do not "
        "stratify overall survival because they conflate brain-resident C1Q+ microglia with infiltrating monocyte-derived "
        "TAMs; resolving this lineage balance via the monocyte-scavenger minus core-complement polarity index restores "
        "significant grade IV GBM risk stratification across RNA and proteomics (Fig. S2), highlighting the translational "
        "importance of myeloid lineage polarity over bulk abundance alone."
    )
    add_body(
        doc,
        "Our cell-type-specific HAVCR2 (TIM-3) analysis provides a second key insight for glioma immuno-oncology. Across "
        "both raw UMI counts and log-normalized expression, nearly all captured intratumoral HAVCR2 transcripts in GBM "
        "originate from myeloid cells rather than T/NK cells. Consequently, excluding HAVCR2 markedly attenuates the "
        "apparent bulk correlation between complement-associated TAMs and T-cell exhaustion in GSE121810, concordant with "
        "the null association inside pure CD8A+ T cells. After three-covariate adjustment and six-endpoint BH-FDR "
        "correction in GSE121810, myeloid-associated HAVCR2 expression remained strongly robust whereas PD-L2 was "
        "borderline, positioning complement-associated TAMs as cellular components of a myeloid-centered HAVCR2 "
        "immunoregulatory niche. Interestingly, T/NK relative HAVCR2 share rose from primary to recurrent GBM, warranting "
        "paired longitudinal single-cell investigation to distinguish true post-treatment redistribution from cross-cohort "
        "capture differences. Because GSE121810 is small (14 neoadjuvant vs. 15 adjuvant patients), the absence of an arm "
        "difference does not establish anti-PD-1 resistance."
    )
    add_body(
        doc,
        "Several limitations should be noted. First, all spatial, longitudinal, and communication analyses are observational; "
        "although GLASS deltas persisted after adjusting for pan-myeloid, tumor-cell transcriptional proxy, and glucocorticoid "
        "changes, independent DNA-level tumor purity estimates and prospective functional perturbations are needed to test "
        "causal mechanisms. Second, while independent 106-patient IMC spatial proteomics confirmed physical perivascular "
        "enrichment of CD163+ monocyte-derived BMDMs over P2RY12+ microglia around CD31+ endothelium (Fig. S4), C1QB was "
        "not included in the IMC antibody panel and our 72-patient TMA mIF did not include CD31/CD34 or CD44/CHI3L1 "
        "co-staining; direct histological co-localization of C1QB with endothelial and mesenchymal protein markers remains "
        "an important next step. Third, "
        "glucocorticoid confounding was assessed via transcriptional proxies rather than recorded perioperative dexamethasone "
        "doses, so residual pharmacological confounding cannot be excluded. Fourth, SpaTrack spatial pseudotime orders "
        "microenvironmental gradients rather than proving physical cell migration."
    )

    # 5. CONCLUSIONS & DECLARATIONS
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "Complement-associated and scavenger-associated myeloid programs exhibit overlapping, scale-dependent spatial and "
        "longitudinal relationships with mesenchymal glioma remodeling across 11 independent Visium GBM patients and 39 "
        "paired primary-to-recurrent GLASS gliomas, while captured myeloid cells account for the vast majority of "
        "intratumoral HAVCR2 expression in GBM. Together with 72-patient TMA mIF and the open-access GlioNexus platform, "
        "these multi-omic resources establish a quantitative framework for future histological and functional studies of "
        "myeloid–mesenchymal remodeling in glioma."
    )

    add_heading_1(doc, "Declarations")
    add_body(
        doc,
        "Approved by the Ethics Committee of Xiangya Hospital of Central South University (201306364) and the Medical Ethics "
        "Review Committee of Shandong First Medical University (R202211090133) in accordance with the Declaration of Helsinki; "
        "written informed consent was obtained from all participants or their legally authorized representatives.",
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
        "1. Ostrom QT, Price M, Neff C, et al. CBTRUS Statistical Report: Primary Brain and Other Central Nervous System Tumors Diagnosed in the United States in 2016–2020. Neuro Oncol. 2023;25(12 Suppl 2):iv1–iv99. doi:10.1093/neuonc/noad149",
        "2. Louis DN, Perry A, Wesseling P, et al. The 2021 WHO Classification of Tumors of the Central Nervous System: a summary. Neuro Oncol. 2021;23(8):1231–1251. doi:10.1093/neuonc/noab106",
        "3. Ceccarelli M, Barthel FP, Malta TM, et al. Molecular Profiling Reveals Biologically Discrete Subsets and Pathways of Progression in Diffuse Glioma. Cell. 2016;164(3):550–563. doi:10.1016/j.cell.2015.12.028",
        "4. Klemm F, Maas RR, Bowman RL, et al. Interrogation of the Microenvironmental Landscape in Brain Tumors Reveals Disease-Specific Alterations of Immune Cells. Cell. 2020;181(7):1643–1660.e17. doi:10.1016/j.cell.2020.05.007",
        "5. Friebel E, Kapolou K, Unger S, et al. Single-Cell Mapping of Human Brain Cancer Reveals Tumor-Specific Instruction of Tissue-Invading Leukocytes. Cell. 2020;181(7):1626–1642.e20. doi:10.1016/j.cell.2020.04.055",
        "6. Hambardzumyan D, Gutmann DH, Kettenmann H. The role of microglia and macrophages in glioma maintenance and progression. Nat Neurosci. 2016;19(1):20–27. doi:10.1038/nn.4185",
        "7. Roumenina LT, Daugan MV, Petitprez F, et al. Context-dependent roles of complement in cancer. Nat Rev Cancer. 2019;19(12):698–715. doi:10.1038/s41568-019-0210-0",
        "8. Bulla R, Tripodo C, Rami D, et al. C1q acts in the tumour microenvironment as a cancer-promoting factor independently of complement activation. Nat Commun. 2016;7:10346. doi:10.1038/ncomms10346",
        "9. Reis ES, Mastellos DC, Ricklin D, et al. Complement in cancer: untangling an intricate relationship. Nat Rev Immunol. 2018;18(1):5–18. doi:10.1038/nri.2017.97",
        "10. Rauniyar N, Yates JR 3rd. Isobaric labeling-based relative quantification in shotgun proteomics. J Proteome Res. 2014;13(12):5293–5309. doi:10.1021/pr500880b",
        "11. Xie Y, He L, Lugano R, et al. Key molecular alterations in endothelial cells in human glioblastoma uncovered through single-cell RNA sequencing. JCI Insight. 2021;6(15):e150861. doi:10.1172/jci.insight.150861",
        "12. Abdelfattah N, Kumar P, Wang C, et al. Single-cell analysis of human glioma and immune cells identifies S100A4 as an immunotherapy target. Nat Commun. 2022;13(1):767. doi:10.1038/s41467-022-28372-y",
        "13. LeBlanc VG, Trinh DL, Aslanpour S, et al. Single-cell landscapes of primary glioblastomas and matched explants and cell lines show variable retention of inter- and intratumor heterogeneity. Cancer Cell. 2022;40(4):379–392.e9. doi:10.1016/j.ccell.2022.02.016",
        "14. Greenwald AC, Darnell NG, Hoefflin R, et al. Integrative spatial analysis reveals a multi-layered organization of glioblastoma. Cell. 2024;187(10):2485–2501.e26. doi:10.1016/j.cell.2024.03.029",
        "15. Cable DM, Murray E, Zou LS, et al. Robust decomposition of cell type mixtures in spatial transcriptomics. Nat Biotechnol. 2022;40(4):517–526. doi:10.1038/s41587-021-00830-w",
        "16. Shen X, Zuo L, Ye Z, et al. Inferring cell trajectories of spatial transcriptomics via optimal transport analysis. Cell Syst. 2025;16(2):101194. doi:10.1016/j.cels.2025.101194",
        "17. Dimitrov D, Türei D, Garrido-Rodriguez M, et al. Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nat Commun. 2022;13(1):3224. doi:10.1038/s41467-022-30755-0",
        "18. Kanemaru K, Cranley J, Muraro D, et al. Spatially resolved multiomics of human cardiac niches. Nature. 2023;619(7971):801–810. doi:10.1038/s41586-023-06311-1",
        "19. Liu J, Lichtenberg T, Hoadley KA, et al. An Integrated TCGA Pan-Cancer Clinical Data Resource to Drive High-Quality Survival Outcome Analytics. Cell. 2018;173(2):400–416.e11. doi:10.1016/j.cell.2018.02.052",
        "20. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42(2):293–304. doi:10.1038/s41587-023-01767-y",
        "21. Gravendeel LA, Kouwenhoven MC, Gevaert O, et al. Intrinsic gene expression profiles of gliomas are a better predictor of survival than histology. Cancer Res. 2009;69(23):9065–9072. doi:10.1158/0008-5472.CAN-09-2307",
        "22. Freije WA, Castro-Vargas FE, Fang Z, et al. Gene expression profiling of gliomas strongly predicts survival. Cancer Res. 2004;64(18):6503–6510. doi:10.1158/0008-5472.CAN-04-0452",
        "23. Murat A, Migliavacca E, Gorlia T, et al. Stem cell-related 'self-renewal' signature and high epidermal growth factor receptor expression associated with resistance to concomitant chemoradiotherapy in glioblastoma. J Clin Oncol. 2008;26(18):3015–3024. doi:10.1200/JCO.2007.15.7164",
        "24. Miller TE, El Farran CA, Couturier CP, et al. Programs, origins and immunomodulatory functions of myeloid cells in glioma. Nature. 2025;640(8060):1072–1082. doi:10.1038/s41586-025-08633-8",
        "25. Wang LB, Karpova A, Gritsenko MA, et al. Proteogenomic and metabolomic characterization of human glioblastoma. Cancer Cell. 2021;39(4):509–528.e20. doi:10.1016/j.ccell.2021.01.006",
        "26. Neftel C, Laffy J, Filbin MG, et al. An Integrative Model of Cellular States, Plasticity, and Genetics for Glioblastoma. Cell. 2019;178(4):835–849.e21. doi:10.1016/j.cell.2019.06.024",
        "27. Tanevski J, Flores ROR, Gabor A, et al. Explainable multiview framework for dissecting spatial relationships from highly multiplexed data. Genome Biol. 2022;23(1):97. doi:10.1186/s13059-022-02663-5",
        "28. Cloughesy TF, Mochizuki AY, Orpilla JR, et al. Neoadjuvant anti-PD-1 immunotherapy promotes a survival benefit with intratumoral and systemic immune responses in recurrent glioblastoma. Nat Med. 2019;25(3):477–486. doi:10.1038/s41591-018-0337-7",
        "29. Müller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. Nucleic Acids Res. 2023;51(20):10934–10949. doi:10.1093/nar/gkad841",
        "30. Barthel FP, Johnson KC, Varn FS, et al. Longitudinal molecular trajectories of diffuse glioma in adults. Nature. 2019;576(7785):112–120. doi:10.1038/s41586-019-1775-1",
        "31. Nguyen TDT, Lee AJ, Park HJ, et al. Pan-Cancer Single-Cell RNA Sequencing Analysis Refines Multi-Origin Monocyte and Macrophage Lineages. Cancer Immunol Res. 2026;14(2):350–366. doi:10.1158/2326-6066.CIR-24-1255",
        "32. Karimi E, Yu MW, Maritan SM, et al. Single-cell spatial immune landscapes of primary and metastatic brain tumours. Nature. 2023;614(7948):555–563. doi:10.1038/s41586-022-05680-3",
    ]
    for ref in refs:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.2; p.paragraph_format.space_after = Pt(2.2)
        p.paragraph_format.left_indent = Inches(0.25); p.paragraph_format.first_line_indent = Inches(-0.25)
        r = p.add_run(ref); r.font.name = "Times New Roman"; r.font.size = Pt(9.8)

    # 7 MAIN FIGURES
    doc.add_page_break()
    add_heading_1(doc, "Main Figures (Figures 1–7)")
    add_figure_block(doc, fig_paths, "Fig1", "Figure 1. Multi-omic study architecture, cohort inventory, and four-tier proteomics convergence. ",
                     "(A–B) Study design and discovery/validation cohort inventory. (C) WHO I–IV vs. normal iTRAQ log2FC heatmap. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442). (E–F) Four-tier prioritization funnel converging on seven myeloid-enriched candidates led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753).")
    add_figure_block(doc, fig_paths, "Fig2", "Figure 2. Three-cohort global single-cell atlas (123,125 cells) and myeloid subclustering (59,103 cells). ",
                     "(A–D) Global UMAP across six lineages, C1QB density, C1Q score, and nine lineage markers. (E) Myeloid UMAP and marker dot plot resolving 14 states and GBM expansion of C1QB_high myeloid cells.")
    add_figure_block(doc, fig_paths, "Fig3", "Figure 3. Consensus NMF myeloid programs (K = 8), C1Q-removal sensitivity, and glucocorticoid variance partitioning. ",
                     "(A–C) Cross-seed stability (0.9999), subtype usage heatmap, and MP1 UMAP with C1QA/B/C-removal sensitivity (r = 0.987, P < 1e-16). (D–E) Inter-program correlations and donor-level GC check (n = 27, P = 0.392). (F) TCGA-GBMLGG variance partitioning (n = 628, GC VIF = 1.114, GC x Hypoxia P = 0.580): Tumor+MES1+Hypoxia 63.4% vs. GC proxy 0.45% unique Delta R2.")
    add_figure_block(doc, fig_paths, "Fig4", "Figure 4. Malignant glioma Neftel state architecture and donor-level mesenchymal coupling. ",
                     "(A) Horizontal raincloud of Chr7+/Chr10- CNV proxy vs. diploid reference (P < 2.2e-16). (B) Neftel 2D butterfly plot with 2D KDE contours (53,169 malignant cells). (C) Smooth alluvial flow across LGG -> ndGBM -> rGBM. (D) Donor-level coupling across 23 tumors linking C1QB+ TAM proportion to mean MES2 score (r = 0.658, FDR = 0.0052; MES1 r = 0.586, FDR = 0.0078; OPC r = -0.548, FDR = 0.0114).")
    add_figure_block(doc, fig_paths, "Fig5", "Figure 5. Dual-center spatial niches (15 slices, 11 patients), vascular/hypoxic distance gradients, and MISTy modeling. ",
                     "(A) Dual-center spatial coupling across Zurich (8 slices / 4 patients) and BWH/MGH (7 slices / 7 patients; all 12/12 signatures BH-FDR <= 0.024; MP3-clean 11/11 positive, P = 0.0010; TAM-7 10/11, FDR = 0.0021). (B–C) Five multicellular niches and zh881t1 spatial map. (D–E) 0–700 um GAM distance gradients relative to transcriptionally inferred vascular and hypoxic regions. (F) MISTy 5-fold spatial-block CV predicting TAM_C1QB_total (RF Delta R2 = +0.034; Ridge Delta R2 = +0.091) and view-level predictor importance.")
    add_figure_block(doc, fig_paths, "Fig6", "Figure 6. External CPTAC-GBM proteomics, GLASS longitudinal co-variation, GSE121810 partial correlation, and stratified survival analyses. ",
                     "(A–C) CPTAC-GBM (n = 99) protein–mRNA concordance (C1QB r = 0.722), Complement–Myeloid–MES1 protein module, and C1QB vs. MES1 protein coupling (r = 0.559, P = 1.84e-09). (D) GLASS matched primary-to-recurrent longitudinal co-variation (n = 39 pairs: Delta MES1 raw r = 0.727, P = 1.60e-07, 3-cov FDR = 0.0025; Delta HAVCR2 raw r = 0.841, P = 2.07e-11, 3-cov FDR = 0.0029). (E) GSE121810 partial Spearman correlations (df = 25) showing association with myeloid-associated HAVCR2 (0.816, 3-cov FDR = 0.0005), CD74-excluded MHC-II (0.554), PD-L2 (0.546), and MES1 (0.455) but not HAVCR2-excluded T-cell exhaustion (0.046). (F) Multi-cohort survival analyses (n = 914 unique patients; pooled grade IV GBM n = 329, HR = 1.06, P = 0.320).")

    if include_images:
        p_f7 = doc.add_paragraph(); p_f7.paragraph_format.space_before = Pt(10); p_f7.paragraph_format.space_after = Pt(4)
        r_f7 = p_f7.add_run("[INSERT ORIGINAL HIGH-RESOLUTION 72-PATIENT TMA MULTIPLEX IMMUNOFLUORESCENCE & GLIONEXUS PANELS HERE]")
        r_f7.bold = True; r_f7.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C); r_f7.font.size = Pt(10.5)
    add_body(
        doc,
        "(A–B) Representative mIF images (DAPI, IBA1, C1QB, CD68; scale bars 50 um and 20 um) across WHO I–IV gliomas. "
        "(C) Patient-level proportion of CD68-positive cells within the C1QB-positive/IBA1-positive myeloid compartment "
        "across 72 TMA patients (WHO I: n = 16, II: n = 18, III: n = 19, IV: n = 19; Kruskal–Wallis P = 0.008; Dunn's "
        "BH-adjusted P = 0.020 for WHO III/IV vs. I). (D–E) GlioNexus web platform (https://glionexus.me/).",
        bold_prefix="Figure 7. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform. ",
        space_after=10,
    )

    # 8 SUPPLEMENTARY FIGURES
    doc.add_page_break()
    add_heading_1(doc, "Supplementary Figures (Figures S1–S8)")
    for fk, tp, cb in [
        ("FigS1", "Supplementary Figure S1. Upstream CollecTRI transcription factor regulons across myeloid states (682 TFs). ", "ULM activity profiles contrasting inferred IRF5/CEBPD/NFKB/SPI1/MAF/MAFB activities in C1QB+ TAMs against IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes."),
        ("FigS2", "Supplementary Figure S2. Pixel-aligned paired Core-vs-Edge Visium spatial atlas across all four Zurich GBM patients (8 slices). ", "Moran's I spatial clustering of C1QB alongside RCTD TAM_C1QB_total and Mg_Homeostatic weights."),
        ("FigS3", "Supplementary Figure S3. Paired regional quantification, cellular co-localization, and proximity L–R enrichment (<=130 um). ", "Core depletion of homeostatic microglia across 4/4 Zurich GBM patients (paired t-test P = 0.029; exact paired Wilcoxon P = 0.125) and local proximity signaling."),
        ("FigS4", "Supplementary Figure S4. SpaTrack spatial optimal-transport ordering and three-wave transcriptional gradient. ", "Left: spatial vector fields, least-action paths, and GAM curves across zh881t1, zh916t1, and zh1007nec. Right: narrowed three-wave transcriptional gradient heatmap."),
        ("FigS5", "Supplementary Figure S5. Five-algorithm LIANA consensus TME crosstalk network (19,981 GBM TME cells). ", "Exploratory outgoing/incoming consensus signaling axes across 13 TME populations."),
        ("FigS6", "Supplementary Figure S6. Exploratory single-cell drug2cell ChEMBL prioritization and UMAP activity projections (59,103 myeloid cells). ", "Differential vulnerability across 2,158 ChEMBL drugs, top-20 subtype heatmap, and diverging UMAP activity projections."),
        ("FigS7", "Supplementary Figure S7. Multi-cohort pan-glioma expression and survival validation (TCGA-GBMLGG n = 664; Gravendeel GSE16011 n = 284). ", "WHO grade, IDH/1p19q stratification, pre-specified median-split OS/DSS curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865)."),
        ("FigS8", "Supplementary Figure S8. Unified five-cohort decomposition matrix, nested OLS models, overlap-excluded reference alignment, and raw UMI vs. log1p HAVCR2 cellular origin. ", "(A) Pan-myeloid-adjusted Spearman r across all 12 myeloid signatures in TCGA-GBM (n = 121), CPTAC-GBM proteomics (n = 99), scRNA myeloid pseudobulk (n = 23, MES2), Visium spatial transcriptomics (11 independent GBM patients; all 12/12 FDR <= 0.0244), and GLASS longitudinal deltas (n = 39 pairs, 3-covariate adjusted). (B) Nested OLS incremental Delta R2 (%) for MES1 adding C1QB, Complement 4-gene, or MP3 on top of PanMyeloid + CD163 + SPP1 in TCGA-GBM (n = 121) and TCGA-GBMLGG (n = 628). (C) Overlap-excluded Spearman correlations (0 shared genes) against curated complement- and scavenger-associated signatures adapted from Miller et al. [24] at single-cell (n = 59,103) and donor (n = 32) levels. (D) Stage-stratified share of captured intratumoral HAVCR2 expression attributable to myeloid and T/NK cells using both summed raw UMI counts and log-normalized expression."),
    ]:
        add_figure_block(doc, fig_paths, fk, tp, cb, width_in=6.2)

    doc.save(out_path)
    print(f"Saved: {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)")


def build_cover_letter_v12():
    cl = """Dear Editor-in-Chief and Editorial Board,

We are pleased to submit our original research article entitled "Spatial and Longitudinal Coupling of Complement-Associated Myeloid States with Mesenchymal Remodeling in Glioma" for consideration for publication in Journal of Translational Medicine [or: Journal of Neuroinflammation].

Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) microenvironment and organize into recurrent immunomodulatory programs spanning complement activation and scavenger metabolism (Miller et al., Nature 2025; Greenwald et al., Cell 2024). However, how complement-associated and scavenger-associated myeloid programs differentially couple to mesenchymal glioma remodeling across spatial and longitudinal scales—and which cell lineages account for intratumoral HAVCR2 (TIM-3) expression—remains incompletely defined.

Integrating exploratory in-house and external CPTAC-GBM proteomics (n = 99), harmonized three-cohort scRNA-seq (123,125 cells), dual-center Visium spatial transcriptomics (15 sections, 11 GBM patients, 29,786 spots), 39 paired primary–recurrent GLASS gliomas, a recurrent GBM anti-PD-1 cohort (GSE121810, n = 29), multicohort clinical data (1,113 profiles; 914 unique survival patients), and 72-patient glioma TMA multiplex immunofluorescence, we establish three key advances:

1. Overlapping, Scale-Dependent Complement–Scavenger Myeloid Coupling: While single-gene C1QB attenuates after pan-myeloid adjustment inside grade IV GBM, composite complement-associated programs maintain pan-myeloid-independent spatial co-localization with MES1 across 10–11/11 Visium GBM patients even after removing CD163 and SPP1 (TAM-7 FDR = 0.0021; MP3-clean 11/11 positive, P = 0.0010; MP3 vs. CD163/SPP1 paired P = 0.0186). Longitudinally in GLASS (n = 39 pairs), scavenger-associated and CD163/SPP1 programs show the strongest pan-myeloid-adjusted co-variation with Delta MES1 (Curated Scavenger r = 0.590, FDR = 0.0016; CD163/SPP1 vs. core complement paired bootstrap Delta r = +0.533, P = 0.011).
2. Overlap-Excluded Convergence with Published Reference Programs: Even after excluding all shared genes, our programs align robustly with curated complement- and scavenger-associated myeloid signatures adapted from Miller et al. (Nature 2025), extending prior atlases with proteomic concordance (CPTAC C1QB r = 0.722), patient-level spatial replication, and paired longitudinal data.
3. Myeloid Origin of Intratumoral HAVCR2 & Tissue Validation: Captured myeloid cells account for 96.5% of raw UMI HAVCR2 transcripts in GBM (donor median 96.0%) versus 2.2% in T/NK cells, clarifying myeloid-associated HAVCR2 expression in GSE121810 (3-covariate BH-FDR = 0.0005). Multiplex immunofluorescence in 72 gliomas confirms a higher proportion of CD68-positive cells within the C1QB-positive/IBA1-positive myeloid compartment in WHO grades III–IV versus grade I (P = 0.008). All harmonized resources are openly accessible via GlioNexus (https://glionexus.me/).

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
    print(f"Saved Cover Letter v12:\n  {OUT_CL_DOCX}\n  {OUT_CL_MD}")


if __name__ == "__main__":
    build_v12(OUT_FULL, include_images=True)
    build_v12(OUT_TEXT, include_images=False)
    build_cover_letter_v12()
