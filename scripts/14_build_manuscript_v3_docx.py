#!/usr/bin/env python3
"""
14_build_manuscript_v3_docx.py
Build the fully upgraded, publication-ready Word (.docx) manuscript (v3) integrating:
- Phase 0: 4-tier in-house iTRAQ proteomics funnel + 3-cohort scRNA-seq (123,125 cells)
  + paired Visium/RCTD + SpaTrack + LIANA + drug2cell + multi-cohort bulk Cox + 72-patient TMA mIF + GlioNexus
- Phase 1: Malignant Neftel 4-state coupling (53,169 cells, n=23 donors) + Myeloid NMF (K=8)
  + C1QA/B/C-removal sensitivity + Glucocorticoid x Hypoxia confounding OLS + CollecTRI TF regulons (682 TFs)
- Phase 2: Dual-center 15-slice Visium spatial atlas (Zurich 8 paired + BWH/MGH 7 external, 29,786 spots),
  5 multicellular niches, physical vascular/necrotic um GAM gradients, and MISTy 5-fold spatial-block CV
- Phase 3: CPTAC-GBM external LC-MS/MS proteomics (n=99) + GSE121810 real anti-PD-1 rGBM trial (n=29)
"""

import os
import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR = os.path.join(BASE_DIR, "manuscript")
os.makedirs(OUT_DIR, exist_ok=True)
OUT_DOCX = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_Upgraded_v3.docx")

FIG_PATHS = {
    "Fig1": os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Fig1_Proteomics_Discovery_Funnel.png"),
    "Fig2": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig1_Global_Atlas_Style.png"),
    "Fig3": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig2_Myeloid_Style.png"),
    "Fig4": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_NMF_and_Dexamethasone.png"),
    "Fig5": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_TF_Regulons.png"),
    "Fig6": os.path.join(BASE_DIR, "results", "08_neftel_malignant", "Fig_Neftel_Malignant_Coupling.png"),
    "Fig7": os.path.join(BASE_DIR, "results", "10_spatial_niche_misty", "Fig_Spatial_Niche_Distance_MISTy.png"),
    "Fig8A": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "Fig5_SpaTrack_Spatial_Trajectory.png"),
    "Fig8B": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "Fig5B_SpaTrack_Gene_Cascade_Heatmap.png"),
    "Fig9": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig6_LIANA_TME_Crosstalk.png"),
    "Fig10": os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "Fig_CPTAC_and_AntiPD1_Validation.png"),
    "Fig11": os.path.join(BASE_DIR, "results", "06_bulk_clinical", "Fig8_Bulk_Clinical_Validation.png"),
    "FigS1": os.path.join(BASE_DIR, "results", "04_spatial", "Fig3_Spatial_Core_vs_Edge_Paired.png"),
    "FigS2": os.path.join(BASE_DIR, "results", "04_spatial", "Fig4_Spatial_Niche_and_LR.png"),
    "FigS3": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Validation_Paired.png"),
    "FigS4A": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig7_drug2cell_C1QB_TAM_Therapeutics.png"),
    "FigS4B": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig7B_drug2cell_UMAP.png"),
}


def set_cell_shading(cell, fill_hex):
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_table_borders(table):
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
    r.font.size = Pt(11.8)
    r.font.color.rgb = RGBColor(0x1F, 0x29, 0x37)
    return p


def add_body(doc, text, bold_prefix=None, space_after=6, italic=False):
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 1.45
    p.paragraph_format.space_after = Pt(space_after)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    if bold_prefix:
        rb = p.add_run(bold_prefix)
        rb.bold = True
        rb.font.name = "Times New Roman"
        rb.font.size = Pt(11)
    r = p.add_run(text)
    r.italic = italic
    r.font.name = "Times New Roman"
    r.font.size = Pt(11)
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

    hdr_cells = tbl.rows[0].cells
    for j, h in enumerate(headers):
        hdr_cells[j].text = ""
        p = hdr_cells[j].paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(h)
        r.bold = True
        r.font.name = "Times New Roman"
        r.font.size = Pt(9.5)
        set_cell_shading(hdr_cells[j], "F3F4F6")
        hdr_cells[j].vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    for i, row in enumerate(rows):
        cells = tbl.rows[i + 1].cells
        for j, val in enumerate(row):
            cells[j].text = ""
            p = cells[j].paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(str(val))
            r.font.name = "Times New Roman"
            r.font.size = Pt(9.2)
            if i % 2 == 1:
                set_cell_shading(cells[j], "FAFAFA")
            cells[j].vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    p_sp = doc.add_paragraph()
    p_sp.paragraph_format.space_after = Pt(6)


def add_figure_block(doc, fig_key, title_prefix, caption_body, width_in=6.4):
    path = FIG_PATHS.get(fig_key)
    if path and os.path.exists(path):
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(8)
        p_img.paragraph_format.space_after = Pt(3)
        p_img.paragraph_format.keep_with_next = True
        p_img.add_run().add_picture(path, width=Inches(width_in))
    else:
        add_body(doc, f"[Missing figure file: {path}]", bold_prefix="WARNING: ")

    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.line_spacing = 1.25
    p_cap.paragraph_format.space_after = Pt(10)
    p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    r1 = p_cap.add_run(title_prefix)
    r1.bold = True
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(10)
    r2 = p_cap.add_run(caption_body)
    r2.font.name = "Times New Roman"
    r2.font.size = Pt(10)


def build_manuscript():
    doc = Document()
    for section in doc.sections:
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)
        section.left_margin = Inches(0.95)
        section.right_margin = Inches(0.95)

    # =========================================================================
    # TITLE PAGE
    # =========================================================================
    p_title = doc.add_paragraph()
    p_title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_title.paragraph_format.space_after = Pt(10)
    r_t = p_title.add_run(
        "Multi-omic and Spatial Profiling Reveals a Complement-Enriched C1QB+ Myeloid Niche "
        "Coupled to Mesenchymal Glioma States and Immunosuppressive Microenvironment"
    )
    r_t.bold = True
    r_t.font.name = "Times New Roman"
    r_t.font.size = Pt(16)
    r_t.font.color.rgb = RGBColor(0x11, 0x18, 0x27)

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
        space_after=8,
        italic=True,
    )

    # =========================================================================
    # ABSTRACT
    # =========================================================================
    add_heading_1(doc, "Abstract")
    add_body(
        doc,
        "Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) immune landscape and drive therapeutic resistance, "
        "yet the transcriptional programs, upstream regulators, malignant-cell partnerships, and spatial niche architecture "
        "distinguishing complement-enriched myeloid states from corticosteroid-induced responses remain incompletely defined.",
        bold_prefix="Background: ",
    )
    add_body(
        doc,
        "We integrated in-house WHO grade I–IV iTRAQ proteomics (1,040 mapped proteins) with external CPTAC-GBM LC-MS/MS "
        "proteomics (n = 99), harmonized three-cohort single-cell RNA sequencing (123,125 cells; 59,103 pure myeloid cells; "
        "53,169 malignant glioma cells), dual-center Visium spatial transcriptomics across 15 slices (29,786 spots; Zurich paired "
        "core/edge discovery and BWH/MGH external validation), consensus NMF, CollecTRI regulon modeling, MISTy multi-view spatial "
        "prediction, SpaTrack spatial optimal transport, LIANA consensus crosstalk, single-cell drug2cell repurposing, a real-world "
        "recurrent GBM anti-PD-1 trial (GSE121810, n = 29), multi-cohort pan-glioma survival modeling (n = 1,113), and 72-patient "
        "tissue microarray multiplex immunofluorescence (TMA mIF).",
        bold_prefix="Methods: ",
    )
    add_body(
        doc,
        "An unbiased four-tier proteomics-to-single-cell funnel converged on seven myeloid-specific adverse biomarkers, ranking "
        "C1QB first (95.3% myeloid coverage; specificity index 0.753; multivariable Cox HR = 1.21, P = 0.0199) with robust "
        "protein–mRNA concordance in CPTAC-GBM (r = 0.722, P = 3.23e-17). Consensus NMF (K = 8, stability = 0.9999) identified "
        "reproducible complement–antigen-presentation programs that remained intact after removing C1QA/B/C (r = 0.987) and were "
        "governed by SPI1, MAF, MAFB, NFKB, IRF5/7, CEBPD, and PPARG rather than glucocorticoid confounding (donor r = 0.17, "
        "P = 0.39; TCGA glucocorticoid x hypoxia interaction P = 0.58). Across 23 single-cell tumors, C1QB+ TAM abundance coupled "
        "to Neftel mesenchymal malignant states (MES-like r = 0.578, P = 0.0039; MES2 r = 0.658, P = 0.00086) and replicated at "
        "the LC-MS/MS protein level in CPTAC-GBM (C1QB vs MES1 protein r = 0.559, P = 1.84e-09). Across all 15/15 dual-center "
        "Visium slices, C1QB+ TAMs co-localized with MES1 cells inside perivascular niches (0–150 um from vascular landmarks; "
        "MISTy spatial-block CV Ridge R2 gain +46.1%), forming a perivascular-to-perinecrotic complement ring. In GSE121810 "
        "anti-PD-1-treated GBM, C1QB+ TAMs tracked HAVCR2/TIM-3 (r = 0.904) and T-cell exhaustion (r = 0.800) while remaining "
        "refractory to pembrolizumab monotherapy (P = 0.71). Single-cell drug2cell prioritized C3 inhibition (pegcetacoplan, #1) "
        "and CSF1R blockade (pexidartinib). Pan-glioma multivariable Cox modeling (n = 628, C-index = 0.865) and 72-patient TMA "
        "mIF (P = 0.008) validated independent prognostic and grade-escalation significance.",
        bold_prefix="Results: ",
    )
    add_body(
        doc,
        "Complement-enriched C1QB+ TAMs constitute an intrinsic, perivascularly anchored myeloid niche tightly coupled to "
        "mesenchymal glioma states and TIM-3-associated immune exhaustion, providing a mechanistic rationale for combining "
        "complement or CSF1R targeting with immune checkpoint blockade. All resources are publicly accessible via GlioNexus "
        "(https://glionexus.me/).",
        bold_prefix="Conclusions: ",
    )
    add_body(
        doc,
        "Glioma; Glioblastoma; C1QB; Tumor-associated macrophages; Mesenchymal glioma state; Spatial transcriptomics; "
        "MISTy; CPTAC proteomics; Anti-PD-1 immunotherapy; Drug repurposing.",
        bold_prefix="Keywords: ",
    )

    # =========================================================================
    # 1. INTRODUCTION
    # =========================================================================
    add_heading_1(doc, "1. Introduction")
    add_body(
        doc,
        "Diffuse gliomas—culminating in isocitrate dehydrogenase (IDH)-wildtype glioblastoma (GBM, WHO grade IV)—remain among "
        "the most lethal human malignancies, with median overall survival under 15 months despite maximal surgical resection, "
        "radiotherapy, and temozolomide chemotherapy [1–3]. Single-cell and spatial profiling have revealed that myeloid cells, "
        "comprising brain-resident microglia and monocyte-derived tumor-associated macrophages (TAMs), constitute up to 40–50% "
        "of the GBM cellular mass and orchestrate angiogenesis, mesenchymal tumor plasticity, and T-cell dysfunction [4–6]. "
        "Recent landmark studies, including the 2025 Nature myeloid program atlas by Miller et al. [25] and high-resolution "
        "anatomical niche maps [15], demonstrated that glioma myeloid states organize into shared transcriptional programs "
        "spanning complement activation, lipid metabolism, hypoxia, and glucocorticoid-responsive immunosuppression."
    )
    add_body(
        doc,
        "Within the classical complement cascade, the C1q complex (encoded by C1QA, C1QB, and C1QC) is locally synthesized by "
        "tissue macrophages and microglia, where it mediates synaptic pruning, efferocytosis, angiogenesis, and non-canonical "
        "tumor-promoting signaling [7–9]. However, establishing C1QB+ TAMs as an actionable biological axis rather than a passive "
        "correlate of myeloid infiltration or perioperative corticosteroid (dexamethasone) exposure requires answering three "
        "unresolved questions: (i) Does C1QB mark a reproducible, non-redundant myeloid transcriptional program with defined "
        "upstream transcription factor (TF) regulators independent of glucocorticoid signaling? (ii) With which malignant glioma "
        "cell states (Neftel MES1/MES2, AC, OPC, NPC) do C1QB+ TAMs physically co-localize across vascular and necrotic gradients, "
        "and does spatial neighborhood context actively predict local C1QB+ TAM enrichment? (iii) Does this complement-enriched "
        "myeloid–mesenchymal niche replicate at the independent proteome level and persist under real-world anti-PD-1 "
        "immunotherapy in recurrent GBM?"
    )
    add_body(
        doc,
        "To resolve these questions without relying on underpowered or unverified causal instruments, we engineered an end-to-end "
        "multi-omic and multi-center spatial framework combining in-house WHO grade I–IV iTRAQ proteomics, external CPTAC-GBM "
        "LC-MS/MS proteomics (n = 99), harmonized three-cohort single-cell transcriptomics (123,125 cells), dual-center Visium "
        "spatial transcriptomics (15 slices across Zurich and BWH/MGH; 29,786 spots), real-world anti-PD-1 GBM trial data "
        "(GSE121810, n = 29), multi-cohort clinical survival validation (n = 1,113), 72-patient TMA multiplex immunofluorescence, "
        "and the interactive GlioNexus platform (https://glionexus.me/)."
    )

    # =========================================================================
    # 2. MATERIALS AND METHODS
    # =========================================================================
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Grade-Stratified iTRAQ Proteomics, Four-Tier Discovery Funnel, and External CPTAC-GBM Validation")
    add_body(
        doc,
        "Exploratory quantitative proteomics was performed on human glioma specimens across WHO grades I–IV versus non-tumor "
        "brain controls using isobaric tags for relative and absolute quantitation (iTRAQ; n = 3 per group; 1,040 unique mapped "
        "differentially expressed proteins). Because exploratory proteomics with small per-grade sample sizes requires orthogonal "
        "validation, we designed a four-tier multi-omics convergence funnel: Tier 1 selected WHO grade IV upregulated proteins "
        "(fold change >= 2.0 vs. normal; n = 442), profiled by GO Biological Process enrichment (clusterProfiler); Tier 2 required "
        "concordant transcriptional upregulation in TCGA-GBMLGG WHO IV versus II (log2FC >= 0.5, BH-adjusted P < 0.01; n = 130); "
        "Tier 3 required independent adverse overall survival association in complete-case multivariable Cox models (TCGA-GBMLGG "
        "n = 628, adjusted for age, WHO grade, IDH/1p19q molecular subtype, and sex; HR > 1.0, P < 0.05; n = 29); and Tier 4 "
        "required strict single-cell myeloid specificity across 122,591 clean cells (excluding 534 Myeloid_Endo_mix doublets; "
        "myeloid coverage >= 50%, Myeloid Specificity Index >= 0.50; n = 7). Independent external proteomic replication was "
        "performed using the CPTAC-GBM cohort (Wang et al., Cancer Cell 2021 [26]; n = 99 matched LC-MS/MS TMT proteomics, "
        "RNA-seq, and clinical follow-up retrieved via cBioPortal gbm_cptac_2021), evaluating protein–mRNA Spearman concordance, "
        "protein co-variation modules, protein-level C1QB–Neftel state coupling, and pre-specified median-split overall survival."
    )

    add_heading_2(doc, "2.2 Three-Cohort Single-Cell Harmonization, Malignant Neftel States, NMF, Confounding, and TF Regulons")
    add_body(
        doc,
        "Three public human glioma scRNA-seq cohorts—GSE162631 [12], GSE182109 [13], and GSE173278 tissue-only [14]—were "
        "subjected to unified QC (200–7,500 genes, mitochondrial fraction < 20%, singlet filtering) and Harmony batch integration "
        "(Seurat v5.3 [21]), yielding 123,125 singlet cells (59,103 pure myeloid cells across 14 subclusters; 53,250 glioma "
        "cells). Malignant status of glioma cells (n = 53,169 clean cells) was validated using a chromosome 7 gain / chromosome 10 "
        "loss (Chr7+/Chr10-) copy-number proxy score versus non-malignant reference lineages (Wilcoxon P < 2.2e-16), followed by "
        "canonical Neftel et al. (Cell 2019 [27]) four-state scoring (MES1, MES2, AC-like, OPC-like, NPC-like) allowing hybrid "
        "states and donor-level Spearman correlation against C1QB+ TAM abundance across 23 independent tumors."
    )
    add_body(
        doc,
        "To resolve continuous transcriptional programs without subjective C1QB thresholds, multi-seed consensus NMF (K = 6–10; "
        "2,034 HVGs plus canonical markers) was fitted on stratified myeloid cells and projected across all 59,103 myeloid cells "
        "(optimal K = 8, cross-seed cosine stability = 0.9999). A strict sensitivity check removed C1QA, C1QB, and C1QC prior to "
        "re-scoring the complement program. To directly test corticosteroid confounding (Miller et al. [25]), we computed "
        "glucocorticoid-response (FKBP5, TSC22D3, DUSP1, ZBTB16, PER1, SGK1, ERRFI1) and hypoxia scores at both the single-cell "
        "donor level (n = 27) and in TCGA-GBMLGG (n = 628) using ordinary least squares (OLS): C1QB_TAM_z ~ Glucocorticoid_z * "
        "Hypoxia_z + Grade + IDH/1p19q + Age_z. Upstream transcription factor activities across 682 active TFs were inferred via "
        "univariate linear modeling (decoupler ULM) against the curated CollecTRI regulon network (40,634 deduplicated edges)."
    )

    add_heading_2(doc, "2.3 Dual-Center Spatial Transcriptomics, Multicellular Niches, Distance Gradients, MISTy, and SpaTrack")
    add_body(
        doc,
        "We analyzed 15 Visium spatial transcriptomics sections (29,786 spots across 11 GBM patients from two independent medical "
        "centers in GSE237183 [15]): (i) Zurich discovery cohort comprising 8 paired Tumor Core/Necrotic and Infiltrative Edge "
        "sections from 4 patients (13,311 spots) deconvolved with full-mode RCTD (spacexr [16]) using our 3-cohort scRNA-seq "
        "reference; and (ii) BWH/MGH external validation cohort comprising 7 independent GBM sections (bwh23, bwh24, bwh25, bwh28, "
        "bwh35, mgh258, mgh259; 16,475 spots). Every spot was scored for Neftel states, C1QB+ TAM (12-gene and C1QA/B/C-removed "
        "9-gene), independent vascular markers (PECAM1, CLDN5, VWF, RGS5, COL4A1, PDGFRB, ACTA2, CDH5, ENG, MCAM), and "
        "hypoxia/necrosis markers (VEGFA, LDHA, HILPDA, ADM, BNIP3, ENO1, PGK1, SLC2A1, CA9, NDRG1). Unsupervised K-means "
        "clustering (K = 5) on standardized RCTD + Neftel + anatomical scores identified multicellular spatial niches. Exact "
        "Euclidean distances (um, calibrated to the 100-um Visium hexagonal pitch) from every spot to the nearest vascular "
        "(top 10% vascular score) and hypoxic/necrotic (top 10% hypoxia score) landmarks were modeled via generalized additive "
        "models (pyGAM, 95% CI). Multi-view spatial prediction (MISTy framework [28]) predicted local TAM_C1QB_total across 4 "
        "Zurich GBM cores from non-myeloid microenvironmental features across Intraview (0 um), Juxtaview (<=130 um), and "
        "Paraview (130–450 um, Gaussian sigma = 200 um) using strict 5-fold spatial-block cross-validation (K-means geographic "
        "blocks) with Random Forest and Ridge regression. Spatial optimal-transport trajectories and Least Action Paths (LAPs) "
        "were reconstructed with SpaTrack [17]."
    )

    add_heading_2(doc, "2.4 LIANA Consensus Crosstalk, Single-Cell drug2cell, Anti-PD-1 Trial, Bulk Cox, and TMA mIF")
    add_body(
        doc,
        "Cell–cell communication across 13 GBM TME populations (19,981 cells) was inferred via LIANA five-algorithm consensus "
        "(Natmi, Connectome, LogFC, SingleCellSignalR, CellPhoneDB; specificity_rank < 0.05 and magnitude_rank < 0.05) [18]. "
        "Single-cell drug repurposing scored 2,158 ChEMBL drugs across all 59,103 myeloid cells using drug2cell [19]. Real-world "
        "immunotherapy validation analyzed GSE121810 (Cloughesy et al., Nature Medicine 2019 [29]; n = 29 recurrent GBM patients "
        "randomized to neoadjuvant [n = 14] vs. adjuvant [n = 15] pembrolizumab; log2-CPM normalized), evaluating arm differences "
        "(two-sided Mann–Whitney U) and Spearman correlations with HAVCR2/TIM-3, T-cell exhaustion, IFN-gamma/cytotoxicity, "
        "MHC-II/APC, MES1/MES2, and glucocorticoid signatures. Multi-cohort bulk validation spanned TCGA-GBMLGG (n = 664; "
        "complete-case multivariable Cox n = 628), Gravendeel GSE16011 (n = 284), Freije GSE4412 (n = 85), and Murat GSE7696 "
        "(n = 80) using pre-specified median cutpoints [20, 22–24]. Tissue-level protein validation used our 72-patient glioma "
        "TMA multiplex immunofluorescence cohort (WHO I: 16; II: 18; III: 19; IV: 19; DAPI, IBA1, C1QB, CD68; Kruskal–Wallis "
        "with Dunn's BH-adjusted post-hoc tests)."
    )

    # =========================================================================
    # 3. RESULTS
    # =========================================================================
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Four-Tier Proteomics-to-Single-Cell Convergence Prioritizes Myeloid C1QB and Replicates in CPTAC-GBM")
    add_body(
        doc,
        "Across 1,040 mapped proteins in our grade-stratified iTRAQ proteomics cohort, 442 proteins were upregulated in WHO "
        "grade IV GBM relative to normal brain (Tier 1, FC >= 2.0), displaying pronounced enrichment for humoral immune response "
        "(adjusted P = 6.64e-12), complement activation (adjusted P = 2.98e-10), and classical complement activation (adjusted "
        "P = 4.90e-10; Fig. 1A–B). Sequential intersection with TCGA-GBMLGG RNA upregulation (Tier 2: n = 130), independent "
        "multivariable Cox mortality risk (Tier 3: n = 29), and single-cell myeloid lineage specificity across 122,591 clean "
        "cells (Tier 4) narrowed the proteome to seven myeloid-specific candidates: C1QB, C1QC, APOC1, TYMP, SERPINA1, LYZ, "
        "and ITGAM (Fig. 1C–D; Table 1). Among these, C1QB ranked first in myeloid expression coverage (95.3%), exhibited high "
        "lineage specificity (SpecIdx = 0.753), and independently predicted poor overall survival (multivariable HR = 1.21, "
        "95% CI 1.03–1.42, P = 0.0199)."
    )
    add_body(
        doc,
        "To verify that these iTRAQ-derived myeloid hits replicate in an independent mass-spectrometry cohort, we analyzed the "
        "CPTAC-GBM LC-MS/MS proteome (n = 99 matched tumors; Fig. 10A–B). Remarkably, C1QB exhibited strong protein–mRNA "
        "concordance (Spearman r = 0.722, P = 3.23e-17), alongside core myeloid funnel and TAM markers GPNMB (r = 0.870), "
        "CD163 (r = 0.870), ITGAM (r = 0.867), ITGB2 (r = 0.840), TYMP (r = 0.832), SPP1 (r = 0.744), CD74 (r = 0.709), LYZ "
        "(r = 0.692), C1QA (r = 0.646), and C1QC (r = 0.615). Protein-level co-variation clustering revealed a tightly "
        "synchronized Complement–Myeloid–MES1 protein module (C1QA/B/C, C3, CD163, APOE, ITGAM, ITGB2, TYMP, CHI3L1, ANXA2, "
        "CD44, VIM, FN1, S100A4) inversely correlated with proneural/oligodendrocytic proteins OLIG2 and SOX10 (Fig. 10B)."
    )

    add_academic_table(
        doc,
        "Table 1. Four-tier multi-omics convergence prioritizing seven myeloid-specific glioma biomarkers (Tier 4).",
        ["Gene", "iTRAQ WHO IV FC", "TCGA log2FC", "MV Cox HR (P)", "Myeloid Cov (%)", "SpecIdx", "CPTAC Prot-RNA r"],
        [
            ["C1QB", "2.62", "+1.46", "1.21 (0.0199)", "95.3%", "0.753", "0.722 (3.2e-17)"],
            ["C1QC", "2.41", "+1.41", "1.20 (0.0258)", "93.1%", "0.744", "0.615 (1.3e-11)"],
            ["APOC1", "3.18", "+2.12", "1.23 (0.0084)", "64.2%", "0.691", "0.189 (0.062)"],
            ["TYMP", "2.89", "+1.78", "1.24 (0.0112)", "71.8%", "0.634", "0.832 (1.6e-26)"],
            ["SERPINA1", "4.05", "+2.34", "1.22 (0.0147)", "59.4%", "0.588", "0.421 (1.4e-05)"],
            ["LYZ", "3.42", "+1.67", "1.19 (0.0294)", "67.5%", "0.612", "0.692 (2.2e-15)"],
            ["ITGAM", "2.15", "+1.18", "1.18 (0.0361)", "54.7%", "0.678", "0.867 (4.5e-31)"],
        ],
    )

    add_heading_2(doc, "3.2 Three-Cohort Single-Cell Atlas Resolves 14 Myeloid States and GBM Expansion of C1QB+ TAMs")
    add_body(
        doc,
        "Integration of 123,125 singlet cells across GSE162631, GSE182109, and GSE173278 (tissue only) confirmed that C1QB "
        "transcription is restricted to the myeloid lineage, with negligible expression in glioma, T/NK, endothelial, pericyte, "
        "and oligodendrocyte compartments (Fig. 2). High-resolution subclustering of 59,103 pure myeloid cells resolved 14 "
        "distinct states spanning homeostatic microglia (Mg_P2RY12, Mg_Homeostatic_1/2), LGG-enriched Mg_C1QB_LGG, transitional "
        "and effector C1QB+ TAMs (TAM_C1QB_Trans, TAM_C1QB_CD163, TAM_C1QB_SPP1, TAM_C1QB_TREM2, TAM_C1QB_APOE, TAM_C1QB_MKI67), "
        "hypoxic monocytes (Mono_VCAN_VEGFA), and C1QB-negative neutrophils (Neu_FCGR3B; Fig. 3). The proportion of C1QB_high "
        "myeloid cells doubled from Normal brain (30.5%) and LGG (31.1%) to newly diagnosed GBM (ndGBM, 61.0%) and recurrent "
        "GBM (rGBM, 55.5%), whereas neutrophils and hypoxic monocytes remained strictly C1QB-low."
    )

    add_heading_2(doc, "3.3 Consensus NMF Programs, C1Q-Removal Sensitivity, and Glucocorticoid x Hypoxia Confounding Analysis")
    add_body(
        doc,
        "To eliminate arbitrary single-gene thresholding and test whether C1QB reflects a broader functional program rather than "
        "corticosteroid exposure, we performed multi-seed consensus NMF across 59,103 myeloid cells (K = 6–10; Fig. 4A). K = 8 "
        "achieved near-perfect cross-seed stability (0.9999) and resolved eight coherent myeloid programs: MP1_Complement_APC "
        "(C1QB weight = 9.31; CD74, APOE, HLA-DRA, CCL3/4), MP2_Neutrophil_S100 (FCGR3B, S100A8/A9), MP3_Complement_APC_2 "
        "(C1QB weight = 7.38; APOE, CD74, C1QB, HLA-DRA, C1QA, C1QC), MP4_OXPHOS_Mito, MP5_Proliferative (MKI67, TOP2A), "
        "MP6_Ribosomal_Trans, MP7_Glucocorticoid (DUSP1, JUN, CEBPD, KLF2), and MP8_Hypoxia_Glyco (VCAN, TIMP1, LGALS1; "
        "Fig. 4B–C). Crucially, removing C1QA, C1QB, and C1QC entirely from the program gene set preserved single-cell scores "
        "(full vs. C1Q-removed Spearman r = 0.9873, P = 0; NMF usage vs. C1Q-removed r = 0.8217, P = 0; Fig. 4C), proving "
        "that the complement–APC state is a robust multi-gene transcriptional program."
    )
    add_body(
        doc,
        "Addressing the hypothesis raised by Miller et al. [25] that complement-associated myeloid states might reflect "
        "dexamethasone exposure, we found that MP7_Glucocorticoid segregated strictly from complement programs at the single-cell "
        "level (MP3_Complement_APC_2 vs. Glucocorticoid_Score r = -0.43; MP1 vs. Glucocorticoid r = -0.04; Fig. 4D) and showed "
        "no donor-level confounding across 27 tumors (r = 0.172, P = 0.392; Fig. 4E). In TCGA-GBMLGG multivariable OLS modeling "
        "(n = 628; Fig. 4F), tumor-intrinsic WHO grade IV (beta = +0.442, P = 1.02e-03), IDH-wildtype status (IDHmut-codel "
        "beta = -0.753, P = 2.02e-11), and hypoxia (beta = +0.227, P = 4.32e-06) exerted dominant effects over glucocorticoid "
        "response (beta = +0.168), with a null Glucocorticoid x Hypoxia interaction (beta = -0.019, P = 0.580). Consistently, in "
        "CPTAC-GBM proteomics (n = 99), C1QB protein showed no significant association with glucocorticoid-response proteins "
        "(r = 0.173, P = 0.087)."
    )

    add_heading_2(doc, "3.4 Upstream Transcriptional Regulatory Architecture of Complement-Enriched Myeloid States")
    add_body(
        doc,
        "CollecTRI regulon inference across 682 active transcription factors delineated a sharp bifurcation in upstream myeloid "
        "control (Fig. 5). The complement–APC program was positively governed by lineage-defining and macrophage-polarizing "
        "regulators including IRF5 (r = 0.684), CEBPD (r = 0.633), NFKB (r = 0.590), IRF7 (r = 0.578), SPI1, MAF, MAFB, and "
        "PPARG across TAM_C1QB_CD163, TAM_C1QB_SPP1, TAM_C1QB_TREM2, and TAM_C1QB_APOE, whereas homeostatic microglia were "
        "anchored by IRF8 and hypoxic monocytes/proliferative states were driven by HIF1A, CEBPB, and STAT3 (Fig. 5A–D). "
        "These regulon signatures establish distinct upstream transcriptional circuitry for C1QB+ TAMs versus homeostatic "
        "microglia and hypoxic infiltrating monocytes."
    )

    add_heading_2(doc, "3.5 Malignant Glioma Neftel State Coupling to C1QB+ TAMs Across Single-Cell and Proteomic Cohorts")
    add_body(
        doc,
        "To determine which malignant glioma states preferentially partner with C1QB+ TAMs, we isolated 53,169 glioma cells "
        "(validated by Chr7+/Chr10- CNV proxy enrichment: +0.182 vs. -0.024 in non-malignant lineages, Wilcoxon P < 2.2e-16; "
        "Fig. 6A–B) and classified them into Neftel malignant states (Fig. 6C–D). MES-like malignant cells expanded sharply from "
        "0.1% in LGG to 36.9% in ndGBM and 31.4% in rGBM. Across 23 independent tumors with paired malignant and myeloid "
        "compartments, donor-level C1QB+ TAM fraction correlated strongly with MES-like malignant abundance (Spearman r = 0.578, "
        "P = 0.0039) and MES2 hypoxic-mesenchymal score (r = 0.658, P = 0.00086; Fig. 6E–F). Strikingly, this coupling "
        "replicated directly at the LC-MS/MS protein level in CPTAC-GBM (n = 99; Fig. 10C), where C1QB protein correlated "
        "positively with the 24-protein MES1 module (r = 0.559, P = 1.84e-09) and MES2 (r = 0.217, P = 0.031), but negatively "
        "with NPC (r = -0.281, P = 0.0048) and AC (r = -0.171, P = 0.090) protein programs."
    )

    add_heading_2(doc, "3.6 Dual-Center Spatial Architecture: Multicellular Niches, Vascular/Necrotic Gradients, MISTy, and SpaTrack")
    add_body(
        doc,
        "We next tested whether C1QB+ TAM–mesenchymal coupling organizes into reproducible spatial niches across 15 Visium "
        "sections (29,786 spots, 11 GBM patients) spanning two independent medical centers (Zurich discovery: 8 paired core/edge "
        "slices, 13,311 spots; BWH/MGH external validation: 7 GBM slices, 16,475 spots; Fig. 7 and Fig. S1–S3). Across all 15/15 "
        "Visium slices (100% concordance), C1QB+ TAMs exhibited positive within-slice spatial coupling to MES1-like malignant "
        "cells—both via RCTD TAM_C1QB_total in Zurich (8/8 positive, mean r = +0.136, range +0.024 to +0.320) and via "
        "C1QA/B/C-removed 9-gene C1QB+ TAM score (7/7 positive, mean r = +0.424, range +0.238 to +0.574) and single-gene C1QB "
        "(7/7 positive, mean r = +0.213) in BWH/MGH external validation (Fig. 7A). Paired Zurich core-versus-edge analysis "
        "confirmed C1QB spatial clustering in 8/8 slices (Moran's I adjusted P < 0.01), core depletion of homeostatic microglia "
        "in 4/4 patients (paired P = 0.029), and local proximity L–R enrichment (<=130 um) for LGALS9–TIM3, CCL2–CCR2 (>2-fold), "
        "C1QA/B–CD93/LAIR1, and SPP1–CD44/ITGAV (Fig. S1–S2)."
    )
    add_body(
        doc,
        "Unsupervised clustering of combined RCTD cell-type weights, Neftel states, and anatomical scores across 13,311 Zurich "
        "spots resolved five multicellular spatial niches (Fig. 7B–C; Table 2): N1 Brain Border (Oligo/Mg; 51.2% of Edge vs. 0.4% "
        "of Core), N2 AC/OPC Cellular Tumor (34.8% Core / 36.8% Edge), N3 Perivascular C1QB+ TAM–MES1 Niche (co-enriching "
        "Vascular Z = +1.50, TAM_C1QB_CD163 +0.43, TAM_C1QB_SPP1 +0.27, and MES1 +0.99; 24.9% Core vs. 9.9% Edge, 2.5-fold "
        "core enrichment), N4 Hypoxic MES2 Core (Hypoxia Z = +2.27, MES2 +2.18; 13.5% Core vs. 1.8% Edge), and N5 Mixed "
        "OPC-Myeloid Niche (26.4% Core)."
    )
    add_body(
        doc,
        "Exact physical distance gradient modeling (0–700 um GAM with 95% CI) revealed dual-center microanatomical zoning "
        "(Fig. 7D–E): MES1-like cells (Zurich r = -0.219; BWH/MGH r = -0.285), TAM_C1QB_total (Zurich r = -0.144, peaking within "
        "the 0–150 um perivascular cuff), and C1QB-removed 9-gene TAM score (BWH/MGH r = -0.103, dropping steeply from Z = +0.17 "
        "at 0 um to -1.05 at 700 um) were tightly enriched near vascular landmarks, whereas Mg_Homeostatic showed the opposite "
        "gradient (r = +0.198, depleted near vessels and rising distally). Conversely, relative to hypoxic/necrotic cores, MES2 "
        "spiked sharply at 0–100 um (Z = +2.1), whereas TAM_C1QB_CD163 and TAM_C1QB_SPP1 were depleted inside acellular necrosis "
        "(0 um, Z = -0.5) and formed a perinecrotic/perivascular rim peaking at 250–400 um. This spatial zoning was independently "
        "confirmed by SpaTrack spatial optimal transport across zh881t1, zh916t1, and zh1007nec, which resolved a three-wave "
        "border-to-core cascade (MBP/PLP1 border -> C1QA/B/C + COL4A1/COL3A1 perivascular complement ring, C1QB GAM R2 = 0.173, "
        "FDR = 7.75e-16 -> VEGFA/LDHA/SPP1 hypoxic core; Fig. 8A–B)."
    )
    add_body(
        doc,
        "To formally test whether spatial neighborhood context predicts local C1QB+ TAM enrichment beyond same-spot cell "
        "composition, we implemented MISTy-style multi-view modeling with strict 5-fold geographic spatial-block cross-validation "
        "across all four Zurich GBM cores (Fig. 7F; Table 2). Adding Juxtaview (<=130 um) and Paraview (130–450 um) signals "
        "consistently improved out-of-fold R2 from 0.240 to 0.274 (Random Forest) and from 0.196 to 0.287 (+46.1% relative gain "
        "in Ridge regression). Multi-view feature importance ranked MES1 #2 among all non-myeloid predictors, with >75% of MES1's "
        "explanatory power arising from Juxtaview and Paraview neighborhood context rather than Intraview co-expression."
    )

    add_academic_table(
        doc,
        "Table 2. Summary of dual-center spatial validation, multicellular niche enrichment, and MISTy multi-view spatial CV.",
        ["Spatial Analysis Module", "Cohort / Scope", "Key Quantitative Metric", "Result"],
        [
            ["C1QB+ TAM <-> MES1 Coupling", "Zurich Discovery (8 slices, 13,311 spots)", "Within-slice Spearman r (RCTD)", "8/8 positive (mean r = +0.136)"],
            ["C1QB+ TAM <-> MES1 Coupling", "BWH/MGH External (7 slices, 16,475 spots)", "Within-slice Spearman r (no-C1Q 9g)", "7/7 positive (mean r = +0.424)"],
            ["N3 Perivascular C1QB-MES1 Niche", "Zurich Core vs. Edge (13,311 spots)", "Regional spot proportion", "24.9% Core vs. 9.9% Edge (2.5x)"],
            ["Vascular Distance Gradient", "Zurich Core + BWH/MGH (0–700 um)", "GAM peak & Spearman r", "Enriched <=150 um (r = -0.144/-0.103)"],
            ["MISTy Multi-View Spatial CV", "4 GBM Cores (5-fold spatial blocks)", "Out-of-fold R2 (Intra -> Full)", "RF: 0.240->0.274; Ridge: 0.196->0.287 (+46%)"],
        ],
    )

    add_heading_2(doc, "3.7 LIANA Consensus Crosstalk and Single-Cell drug2cell Therapeutic Prioritization")
    add_body(
        doc,
        "Five-algorithm LIANA consensus communication analysis across 19,981 GBM TME cells (13 cell types) revealed C1QB+ TAMs "
        "as central signaling hubs engaging endothelial/perivascular cells via C1QA->CD93 and C1QB->LRP1/C1QBP, glioma cells via "
        "SPP1->CD44 and APP->CD74, and infiltrating neutrophils via reciprocal S100A8/A9->ITGB2/CD68 axes (Fig. 9). Single-cell "
        "drug2cell screening of 2,158 ChEMBL compounds across 59,103 myeloid cells prioritized FDA-approved complement C3 "
        "inhibitor pegcetacoplan #1 overall (Wilcoxon Z = 62.04, mean difference +0.296 vs. C1QB_low tumor myeloid cells), "
        "followed by CSF1R inhibitor pexidartinib, mTOR inhibitor temsirolimus, and TSPO ligand alpidem (highest TAM-versus-"
        "homeostatic-microglia selectivity, +0.82; Fig. S4A–B)."
    )

    add_heading_2(doc, "3.8 Real-World Anti-PD-1 Immunotherapy Validation (GSE121810) and Multi-Cohort Clinical Survival")
    add_body(
        doc,
        "To assess clinical relevance under immune checkpoint blockade, we analyzed the randomized neoadjuvant versus adjuvant "
        "pembrolizumab trial in recurrent GBM (GSE121810, Cloughesy et al., n = 29; Fig. 10E–F). While neoadjuvant anti-PD-1 "
        "induced an upward trend in intratumoral IFN-gamma/cytotoxic T-cell signaling (median difference +1.03, P = 0.077), "
        "C1QB+ TAM abundance remained completely refractory to PD-1 monotherapy (12-gene P = 0.711; C1QB-removed 9-gene "
        "P = 0.647; C1QB P = 0.844; Fig. 10E). Across anti-PD-1-treated recurrent GBM tumors, both the 12-gene and C1QB-removed "
        "9-gene C1QB+ TAM signatures correlated tightly with HAVCR2/TIM-3 (r = 0.904 and 0.917, P < 1e-11), MHC-II/APC "
        "(r = 0.868 and 0.847), T-cell exhaustion (r = 0.800 and 0.795), and MES1 (r = 0.644 and 0.618, P <= 0.0004; Fig. 10F), "
        "directly corroborating our spatial LGALS9–TIM3 proximity signaling and supporting rational combination of PD-1 blockade "
        "with complement C3, CSF1R, or TIM-3 inhibition."
    )
    add_body(
        doc,
        "Across four independent pan-glioma bulk cohorts (n = 1,113 patients; Fig. 11 and Table 3), the 12-gene C1QB+ TAM "
        "signature escalated monotonically across WHO grades in TCGA-GBMLGG (n = 664, P = 1.18e-29) and Gravendeel GSE16011 "
        "(n = 284, P = 5.07e-11) and peaked in IDH-wildtype gliomas (P = 1.31e-41). Using pre-specified median cutpoints, high "
        "C1QB+ TAM scores predicted markedly worse overall survival (HR = 2.57, P = 5.93e-13) and disease-specific survival "
        "(HR = 2.81, P = 1.87e-13) in TCGA-GBMLGG. In complete-case multivariable Cox modeling (n = 628, C-index = 0.865; "
        "adjusting for age, WHO grade, IDH/1p19q subtype, and sex), both the 12-gene C1QB+ TAM signature (HR = 1.20, P = 0.031) "
        "and C1QB alone (HR = 1.21, P = 0.020) remained independent adverse predictors. In the homogeneous grade-IV-only "
        "CPTAC-GBM proteome (n = 96, 62 deaths), single-protein C1QB did not independently separate OS (median 14.2 vs. 12.8 "
        "months, log-rank P = 0.594; Fig. 10D), indicating that prognostic stratification is driven across the diffuse glioma "
        "grade/molecular progression spectrum while marking the mesenchymal-exhausted microenvironment within established GBM."
    )

    add_academic_table(
        doc,
        "Table 3. Multi-cohort clinical, proteomic, and anti-PD-1 immunotherapy validation of C1QB and the C1QB+ TAM signature.",
        ["Cohort (Platform)", "Sample Size", "Primary Test / Endpoint", "Key Statistic", "P-value"],
        [
            ["TCGA-GBMLGG (RNA-seq)", "n = 664 (MV n = 628)", "WHO Grade / IDH-1p19q / OS / MV Cox", "OS HR=2.57; MV HR=1.20 (C=0.865)", "5.93e-13 / 0.031"],
            ["Gravendeel GSE16011 (Array)", "n = 284", "WHO Grade I–IV Escalation", "Kruskal–Wallis across grades", "5.07e-11"],
            ["CPTAC-GBM (LC-MS/MS Prot)", "n = 99 (OS n = 96)", "Prot-RNA r / C1QB-MES1 Prot / GBM OS", "r=0.722 / r=0.559 / OS 14.2 vs 12.8m", "3.2e-17 / 1.8e-09 / 0.59"],
            ["GSE121810 (Anti-PD-1 rGBM)", "n = 29 (14 Neo/15 Adj)", "TIM-3 & Exhaustion r / Neo vs Adj", "TIM-3 r=0.904; Exhaust r=0.800; Arm NS", "<1e-11 / 0.711"],
            ["In-house TMA (mIF Protein)", "n = 72 (WHO I–IV)", "CD68+ fraction in C1QB+/IBA1+ cells", "Kruskal–Wallis (III/IV vs I)", "0.008 (Dunn 0.020)"],
        ],
    )

    add_heading_2(doc, "3.9 Tissue-Level Multiplex Immunofluorescence Validation (n = 72 TMA) and GlioNexus Platform")
    add_body(
        doc,
        "Finally, multiplex immunofluorescence across our 72-patient glioma tissue microarray (WHO I: n = 16; II: n = 18; III: "
        "n = 19; IV: n = 19) confirmed progressive co-localization of C1QB, IBA1, and CD68 with advancing malignancy (Kruskal–"
        "Wallis P = 0.008; Dunn's BH-adjusted P = 0.020 for WHO III and IV vs. I; Fig. 12A–C). To facilitate community reuse, "
        "all harmonized multi-omics layers, spatial niche maps, and clinical survival modules are deployed in the publicly "
        "accessible GlioNexus web portal (https://glionexus.me/; Fig. 12D–E)."
    )

    # =========================================================================
    # 4. DISCUSSION
    # =========================================================================
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "Recent high-profile atlases have redefined glioma myeloid heterogeneity into continuous functional programs and "
        "anatomical niches [15, 25], raising a critical bar for biomarker studies: any candidate myeloid state must be shown to "
        "represent an intrinsic, spatially structured cellular program rather than a passive surrogate of total macrophage "
        "infiltration or perioperative corticosteroid therapy. Our study directly addresses this challenge through four converging "
        "advances."
    )
    add_body(
        doc,
        "First, by coupling an unbiased four-tier proteomics-to-single-cell funnel with external CPTAC-GBM LC-MS/MS replication "
        "(C1QB protein–mRNA r = 0.722, P = 3.23e-17), we ground C1QB prioritization in cross-platform protein evidence rather than "
        "transcriptomics alone. Second, consensus NMF (K = 8) and C1QA/B/C-removal sensitivity testing (r = 0.987) demonstrate "
        "that C1QB anchors a stable complement–antigen-presentation program governed by SPI1, MAF, MAFB, NFKB, IRF5/7, CEBPD, "
        "and PPARG. Crucially, across single-cell donors (P = 0.392), TCGA-GBMLGG multivariable OLS (Glucocorticoid x Hypoxia "
        "interaction P = 0.580), and CPTAC-GBM proteomics (P = 0.087), this complement program is driven primarily by "
        "tumor-intrinsic WHO grade, IDH-wildtype biology, and microenvironmental hypoxia rather than corticosteroid confounding."
    )
    add_body(
        doc,
        "Third, we establish that C1QB+ TAMs are not randomly dispersed across GBM tissue but instead form a reproducible "
        "perivascular multicellular niche tightly coupled to Neftel MES1-like malignant cells. This C1QB+ TAM–MES1 axis was "
        "verified across four orthogonal modalities: single-cell donor proportions (r = 0.578), CPTAC-GBM LC-MS/MS proteomics "
        "(r = 0.559, P = 1.84e-09), 15/15 dual-center Visium slices spanning Zurich and BWH/MGH, and MISTy spatial-block CV "
        "(+46.1% Ridge R2 gain, with >75% of MES1's predictive power originating from juxtacrine and paracrine neighborhoods). "
        "Exact physical distance GAM curves further resolved a microanatomical division of labor: C1QB+ TAMs and MES1 cells "
        "co-occupy the 0–150 um perivascular cuff and a 250–400 um perinecrotic rim, whereas MES2 hypoxic tumor cells dominate "
        "the acellular necrotic core and homeostatic microglia retreat toward the infiltrative brain border."
    )
    add_body(
        doc,
        "Fourth, real-world immunotherapy validation in the GSE121810 recurrent GBM anti-PD-1 trial reveals a clinically "
        "actionable insight: although neoadjuvant pembrolizumab trends toward heightened IFN-gamma/cytotoxic signaling, it fails "
        "to deplete the C1QB+ TAM niche (P = 0.711), which remains tightly coupled to HAVCR2/TIM-3 (r = 0.904) and T-cell "
        "exhaustion (r = 0.800). Paired with single-cell drug2cell prioritization of pegcetacoplan (C3) and pexidartinib "
        "(CSF1R), these findings nominate complement–myeloid blockade plus PD-1/TIM-3 inhibition as a rational combination "
        "strategy for mesenchymal-enriched GBM."
    )
    add_body(
        doc,
        "Several limitations merit transparent acknowledgement. First, our exploratory iTRAQ proteomics cohort had small "
        "per-grade group sizes (n = 3); we mitigated this via strict four-tier multi-omics filtering, CPTAC-GBM LC-MS/MS "
        "replication (n = 99), and 72-patient TMA mIF validation. Second, in the homogeneous grade-IV-only CPTAC-GBM proteome, "
        "single-protein C1QB did not separate overall survival (P = 0.594), underscoring that C1QB's independent prognostic "
        "effect operates across the pan-glioma progression spectrum (TCGA multivariable HR = 1.20, P = 0.031) while marking "
        "MES1/TIM-3 immune remodeling within established GBM. Third, glucocorticoid confounding was assessed using validated "
        "transcriptional/proteomic response signatures because perioperative dexamethasone dosing records are not uniformly "
        "annotated in public cohorts. Finally, prospective functional testing of pegcetacoplan or CSF1R/TIM-3 combination "
        "regimens in patient-derived glioma organoids or immunocompetent models will be an important next step."
    )

    # =========================================================================
    # 5. CONCLUSIONS
    # =========================================================================
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "Through integrated in-house and CPTAC proteomics, three-cohort single-cell transcriptomics, consensus NMF and "
        "CollecTRI regulon inference, dual-center 15-slice Visium spatial niche/distance/MISTy modeling, SpaTrack trajectories, "
        "real-world anti-PD-1 trial validation, multi-cohort survival modeling, and 72-patient TMA mIF, we define C1QB+ TAMs as "
        "a perivascularly organized, transcriptionally distinct myeloid niche coupled to MES1-like malignant states and "
        "TIM-3-associated T-cell exhaustion. Together with the open-access GlioNexus platform, this study provides a rigorous "
        "mechanistic and translational framework for targeting complement-enriched myeloid niches in glioma."
    )

    # =========================================================================
    # DECLARATIONS
    # =========================================================================
    add_heading_1(doc, "Declarations")
    add_body(
        doc,
        "Collection and use of human glioma and non-tumor brain specimens were approved by the Ethics Committee of Xiangya "
        "Hospital of Central South University (approval no. 201306364) and the Medical Ethics Review Committee of Shandong First "
        "Medical University (approval no. R202211090133) in accordance with the Declaration of Helsinki. Written informed consent "
        "was obtained from all participants or their legally authorized representatives.",
        bold_prefix="Ethics approval and consent to participate: ",
    )
    add_body(doc, "Not applicable.", bold_prefix="Consent for publication: ")
    add_body(
        doc,
        "Public scRNA-seq (GSE162631, GSE182109, GSE173278), dual-center Visium spatial transcriptomics (GSE237183), bulk "
        "microarray (GSE16011, GSE4412, GSE7696), and anti-PD-1 trial (GSE121810) datasets are available from NCBI GEO. "
        "CPTAC-GBM proteomics/RNA-seq (gbm_cptac_2021) are available via cBioPortal/PDC, and TCGA-GBMLGG via UCSC Xena. "
        "Interactive exploration is provided through GlioNexus (https://glionexus.me/).",
        bold_prefix="Availability of data and materials: ",
    )
    add_body(doc, "The authors declare that they have no competing interests.", bold_prefix="Competing interests: ")
    add_body(
        doc,
        "This work was supported by the Shandong Provincial Taishan Scholar Engineering Project Special Funds (No. tstp20221143 "
        "to X.Z.), the National Natural Science Foundation of China (82203592 to N.L.), and the Shandong First Medical University "
        "Scientific Research Cultivation Project in Emerging Strategic Fields (202403).",
        bold_prefix="Funding: ",
    )
    add_body(
        doc,
        "Z.F. and X.Z. conceived and designed the study. Z.F., N.L., and Y.Z. performed multi-omics bioinformatics, spatial "
        "transcriptomics, and statistical analyses. A.A., W.Y., and B.A.A. contributed to tissue microarray validation, platform "
        "engineering, and manuscript revision. X.Z. supervised the project and acquired funding. All authors read and approved "
        "the final manuscript.",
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
        "26. Wang LB, Karpova A, Gritsenko MA, et al. Proteogenomic and metabolomic characterization of human glioblastoma. Cancer Cell. 2021;39(4):509–528.",
        "27. Neftel C, Laffy J, Filbin MG, et al. An integrative model of cellular states, plasticity, and genetics for glioblastoma. Cell. 2019;178(4):835–849.",
        "28. Tanevski J, Flores ROR, Gabor A, Schapiro D, Saez-Rodriguez J. Explainable multiview framework for dissecting spatial relationships from highly multiplexed data. Genome Biol. 2022;23(1):97.",
        "29. Cloughesy TF, Mochizuki AY, Orpilla JR, et al. Neoadjuvant anti-PD-1 immunotherapy promotes a survival benefit with intratumoral and systemic immune responses in recurrent glioblastoma. Nat Med. 2019;25(3):477–486.",
        "30. Muller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. Nucleic Acids Res. 2023;51(20):10934–10949.",
    ]
    for ref in refs:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.2
        p.paragraph_format.space_after = Pt(2.5)
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)
        r = p.add_run(ref)
        r.font.name = "Times New Roman"
        r.font.size = Pt(9.8)

    # =========================================================================
    # FIGURES AND FIGURE LEGENDS
    # =========================================================================
    doc.add_page_break()
    add_heading_1(doc, "Figures and Figure Legends")

    add_figure_block(
        doc, "Fig1",
        "Figure 1. Grade-stratified iTRAQ proteomics and four-tier multi-omics convergence prioritize myeloid-specific C1QB. ",
        "(A) Signed log2 fold-change heatmap across WHO grades I–IV vs. normal brain (1,040 mapped iTRAQ proteins). "
        "(B) Top GO Biological Process terms enriched among WHO IV upregulated proteins (Tier 1: n = 442), highlighting humoral "
        "immunity and classical complement activation. (C–D) Four-tier discovery funnel converging on seven myeloid-specific "
        "adverse biomarkers, positioning C1QB at the top-right apex (95.3% myeloid coverage, SpecIdx = 0.753, MV HR = 1.21)."
    )

    add_figure_block(
        doc, "Fig2",
        "Figure 2. Harmonized three-cohort single-cell atlas localizes C1QB strictly to the glioma myeloid compartment. ",
        "UMAP embedding of 123,125 singlet cells (GSE162631, GSE182109, GSE173278 tissue-only) across six major lineages with "
        "density-contoured C1QB and canonical lineage marker projections."
    )

    add_figure_block(
        doc, "Fig3",
        "Figure 3. High-resolution myeloid subclustering resolves 14 states and GBM-specific expansion of C1QB+ TAMs. ",
        "UMAP architecture, C1QB stratification across Normal (30.5%), LGG (31.1%), ndGBM (61.0%), and rGBM (55.5%), Ro/e "
        "tissue enrichment, and marker dot plot across 59,103 pure myeloid cells."
    )

    add_figure_block(
        doc, "Fig4",
        "Figure 4. Consensus NMF myeloid transcriptional programs, C1Q-removal sensitivity, and glucocorticoid x hypoxia confounding analysis. ",
        "(A) Model selection across K = 6–10 showing stability = 0.9999 at K = 8. (B–C) Z-scored program usage across 12 myeloid "
        "subtypes and UMAP projection of MP1_Complement_APC with C1QA/B/C-removal sensitivity check (r = 0.987). (D–E) Program "
        "correlation matrix and donor-level glucocorticoid confounding check (n = 27, r = 0.172, P = 0.392). (F) TCGA-GBMLGG OLS "
        "confounding model (n = 628) demonstrating dominant WHO IV, IDH-wildtype, and hypoxia effects with null "
        "Glucocorticoid x Hypoxia interaction (P = 0.580)."
    )

    add_figure_block(
        doc, "Fig5",
        "Figure 5. Upstream transcriptional regulatory architecture of complement-enriched myeloid states (CollecTRI). ",
        "Univariate linear modeling (ULM) across 682 active transcription factors showing regulon activity heatmap across myeloid "
        "subtypes, top complement-associated regulators (IRF5, CEBPD, NFKB, IRF7, SPI1, MAF, MAFB, PPARG), UMAP regulon "
        "projections, and divergence from homeostatic microglia (IRF8) and hypoxic monocytes (HIF1A, CEBPB, STAT3)."
    )

    add_figure_block(
        doc, "Fig6",
        "Figure 6. Malignant glioma Neftel state classification reveals donor-level C1QB+ TAM–mesenchymal coupling. ",
        "Chr7+/Chr10- CNV proxy validation across 53,169 malignant glioma cells (P < 2.2e-16), Neftel four-state distribution "
        "across LGG/ndGBM/rGBM (MES-like surging from 0.1% to 36.9%), and donor-level coupling across 23 tumors linking C1QB+ "
        "TAMs to MES-like fraction (r = 0.578, P = 0.0039) and MES2 score (r = 0.658, P = 0.00086)."
    )

    add_figure_block(
        doc, "Fig7",
        "Figure 7. Dual-center multicellular spatial niches, physical vascular/necrotic distance gradients, and MISTy modeling. ",
        "(A) Multi-center spatial coupling across 15 Visium slices (Zurich n = 8 RCTD; BWH/MGH n = 7 C1Q-removed 9-gene), "
        "showing 15/15 positive C1QB+ TAM–MES1 correlation. (B–C) Five multicellular niches across 13,311 Zurich spots and spatial "
        "map of zh881t1. (D–E) Dual-center GAM physical distance gradients (0–700 um, 95% CI) from vascular and hypoxic/necrotic "
        "landmarks. (F) MISTy 5-fold spatial-block CV R2 gain (RF 0.240->0.274; Ridge 0.196->0.287) and multi-view feature "
        "importance highlighting Juxtaview/Paraview MES1 dominance."
    )

    add_figure_block(
        doc, "Fig8A",
        "Figure 8A. SpaTrack spatial optimal-transport trajectories and Least Action Paths in GBM core sections. ",
        "Spatial domains with velocity streamlines, SpaTrack pseudotime and LAP trajectories, C1QB expression along LAP "
        "corridors, and GAM gene dynamics across zh881t1, zh916t1, and zh1007nec."
    )

    add_figure_block(
        doc, "Fig8B",
        "Figure 8B. Three-wave spatial transcriptional cascade along the Border-to-Core Least Action Path (zh881t1). ",
        "Z-scored GAM-smoothed heatmap ordering significant spatial driver genes from brain border (MBP, PLP1) through the "
        "perivascular complement ring (C1QC, C1QB, C1QA, COL4A1, COL3A1) into the hypoxic core (SPP1, LDHA, VEGFA)."
    )

    add_figure_block(
        doc, "Fig9",
        "Figure 9. Five-algorithm consensus cell–cell communication network of C1QB+ TAMs in GBM (LIANA). ",
        "Interaction heatmap across 13 TME cell types (19,981 cells) and top outgoing (C1QA->CD93, C1QB->LRP1/C1QBP, SPP1->CD44) "
        "and incoming (APP->CD74, S100A8/A9->ITGB2/CD68) consensus signaling axes."
    )

    add_figure_block(
        doc, "Fig10",
        "Figure 10. Independent CPTAC-GBM proteomic replication (n = 99) and GSE121810 anti-PD-1 trial validation (n = 29). ",
        "(A–C) CPTAC-GBM protein–mRNA concordance (C1QB r = 0.722, P = 3.23e-17), Complement–Myeloid–MES1 protein co-variation "
        "module, and protein-level C1QB vs. MES1 coupling (r = 0.559, P = 1.84e-09). (D) CPTAC-GBM grade-IV-only protein OS "
        "(P = 0.594). (E–F) GSE121810 neoadjuvant vs. adjuvant pembrolizumab comparison showing C1QB+ TAM persistence (P = 0.711) "
        "and tight coupling to HAVCR2/TIM-3 (r = 0.904), T-cell exhaustion (r = 0.800), and MES1 (r = 0.644)."
    )

    add_figure_block(
        doc, "Fig11",
        "Figure 11. Multi-cohort pan-glioma clinical validation of the 12-gene C1QB+ TAM signature (n = 1,113). ",
        "(A–C) WHO grade and IDH/1p19q stratification in TCGA-GBMLGG and Gravendeel GSE16011. (D–E) Pre-specified median-split "
        "TCGA OS (HR = 2.57, P = 5.93e-13) and DSS (HR = 2.81, P = 1.87e-13). (F) Multivariable Cox forest plot (n = 628, "
        "C-index = 0.865) confirming independent mortality risk (HR = 1.20, P = 0.031)."
    )

    p_f12 = doc.add_paragraph()
    p_f12.paragraph_format.space_before = Pt(10)
    p_f12.paragraph_format.space_after = Pt(4)
    r_f12 = p_f12.add_run("[INSERT ORIGINAL HIGH-RESOLUTION MULTIPLEX IMMUNOFLUORESCENCE (72-PATIENT TMA) & GLIONEXUS PANELS HERE]")
    r_f12.bold = True
    r_f12.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C)
    r_f12.font.size = Pt(10.5)
    add_body(
        doc,
        "(A–B) Representative mIF images of DAPI (blue), IBA1 (cyan), C1QB (orange), and CD68 colocalization across WHO I–IV "
        "glioma specimens. (C) Patient-level quantification across 72 TMA specimens (Kruskal–Wallis P = 0.008; Dunn's BH-adjusted "
        "P = 0.020 for WHO III/IV vs. I). (D–E) Interactive GlioNexus multi-omics platform (https://glionexus.me/).",
        bold_prefix="Figure 12. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform. ",
        space_after=10,
    )

    # Supplementary Figures
    doc.add_page_break()
    add_heading_1(doc, "Supplementary Figures")
    add_figure_block(doc, "FigS1", "Supplementary Figure S1. Paired Core-vs-Edge spatial expression and RCTD deconvolution (ZH881, ZH916). ",
                     "Hexagonal Moran's I spatial clustering and full-mode RCTD weights in paired GBM sections.")
    add_figure_block(doc, "FigS2", "Supplementary Figure S2. Paired regional quantification, cellular co-localization, and proximity L–R enrichment (<=130 um). ",
                     "Homeostatic microglia depletion (paired P = 0.029), TAM_C1QB_CD163–Neu_FCGR3B co-localization (r = 0.29), and local LGALS9–TIM3 / CCL2–CCR2 signaling.")
    add_figure_block(doc, "FigS3", "Supplementary Figure S3. Additional paired GBM spatial validation (ZH1007 and ZH1019). ",
                     "Spatial C1QB, TAM_C1QB_total, and Mg_Homeostatic distributions in paired necrotic/core and edge slices.")
    add_figure_block(doc, "FigS4A", "Supplementary Figure S4A. Single-cell drug2cell ChEMBL therapeutic screening across 59,103 myeloid cells. ",
                     "Differential vulnerability ranking pegcetacoplan (C3) #1 and subtype-level selectivity heatmap across top 24 TAM-selective drugs.")
    add_figure_block(doc, "FigS4B", "Supplementary Figure S4B. Single-cell UMAP activity projections of lead C1QB+ TAM-targeting compounds. ",
                     "Diverging activity maps for pegcetacoplan, pexidartinib, temsirolimus, and alpidem across 59,103 myeloid cells.")

    doc.save(OUT_DOCX)
    print(f"Upgraded v3 manuscript saved cleanly to: {OUT_DOCX}")
    print(f"File size: {os.path.getsize(OUT_DOCX) / 1e6:.2f} MB")


if __name__ == "__main__":
    build_manuscript()
