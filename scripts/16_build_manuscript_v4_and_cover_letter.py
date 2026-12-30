#!/usr/bin/env python3
"""
16_build_manuscript_v4_and_cover_letter.py
Build the final, streamlined 8-Main-Figure Word manuscript (v4) + Submission Cover Letter (.docx & .md),
integrating all Phases 0-3 + the 5 Hardening Modules (Variance Partitioning, Low-GC Sensitivity,
GSE121810 Partial Correlation, GLASS Paired Primary->Recurrent Longitudinal Evolution,
Bidirectional LIANA Circuit, and Stratified Pan-Glioma vs Pure-GBM Survival Meta-Analysis)
with strict non-causal scientific phrasing.
"""

import os
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
OUT_DIR = os.path.join(BASE_DIR, "manuscript")
os.makedirs(OUT_DIR, exist_ok=True)
OUT_DOCX = os.path.join(OUT_DIR, "Manuscript_C1QB_TAM_Glioma_Final_7Main_7Supp.docx")
OUT_CL_DOCX = os.path.join(OUT_DIR, "Cover_Letter_Submission.docx")
OUT_CL_MD = os.path.join(OUT_DIR, "Cover_Letter_Submission.md")

FIG_PATHS = {
    # 7 Tightly Consolidated Main Figures (zero redundancy)
    "Fig1": os.path.join(BASE_DIR, "results", "07_proteomics_funnel", "Fig1_Overview_and_Proteomics_Combined.png"),
    "Fig2": os.path.join(BASE_DIR, "results", "03_pub_figures", "Fig2_Global_and_Myeloid_Atlas_Combined.png"),
    "Fig3": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_NMF_and_Dexamethasone.png"),
    "Fig4": os.path.join(BASE_DIR, "results", "08_neftel_malignant", "Fig_Neftel_Malignant_Coupling.png"),
    "Fig5": os.path.join(BASE_DIR, "results", "10_spatial_niche_misty", "Fig_Spatial_Niche_Distance_MISTy.png"),
    "Fig6": os.path.join(BASE_DIR, "results", "11_cptac_immunotherapy", "Fig6_External_Proteomic_GLASS_AntiPD1_Meta.png"),
    # Fig 7 = Author's existing 72-patient TMA mIF + GlioNexus placeholder

    # 7 Supplementary Figures (tightly merged thematic plates)
    "FigS1": os.path.join(BASE_DIR, "results", "09_nmf_tf_dex", "Fig_Myeloid_TF_Regulons.png"),
    "FigS2": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Paired_4Patients_Combined.png"),
    "FigS3": os.path.join(BASE_DIR, "results", "04_spatial", "Fig4_Spatial_Niche_and_LR.png"),
    "FigS4": os.path.join(BASE_DIR, "results", "04_spatial", "spatrack", "FigS5_SpaTrack_Combined.png"),
    "FigS5": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "Fig6_LIANA_TME_Crosstalk.png"),
    "FigS6": os.path.join(BASE_DIR, "results", "05_liana_drug2cell", "FigS9_drug2cell_Combined.png"),
    "FigS7": os.path.join(BASE_DIR, "results", "06_bulk_clinical", "Fig8_Bulk_Clinical_Validation.png"),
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


def build_manuscript_v4():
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
        "Multi-omic and Spatial Profiling Reveals a Perivascular C1QB+ Myeloid Niche "
        "Co-Evolving with Mesenchymal Glioma States and TIM-3-Associated Exhaustion"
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
        "Tumor-associated macrophages (TAMs) dominate the glioblastoma (GBM) immune microenvironment, yet whether "
        "complement-enriched myeloid states represent a structured perivascular niche co-evolving with mesenchymal tumor "
        "plasticity or merely reflect myeloid abundance and perioperative corticosteroid exposure remains unclear.",
        bold_prefix="Background: ",
    )
    add_body(
        doc,
        "We integrated in-house WHO grade I–IV iTRAQ proteomics (1,040 mapped proteins), external CPTAC-GBM LC-MS/MS "
        "proteomics (n = 99), harmonized three-cohort single-cell RNA-seq (123,125 cells; 59,103 myeloid; 53,169 malignant), "
        "dual-center Visium spatial transcriptomics across 15 slices (29,786 spots; Zurich discovery and BWH/MGH external "
        "validation), longitudinal paired primary–recurrent GLASS gliomas (n = 39 pairs), a randomized recurrent GBM anti-PD-1 "
        "trial (GSE121810, n = 29), multi-cohort survival meta-analysis (n = 1,113), and 72-patient tissue microarray multiplex "
        "immunofluorescence (TMA mIF).",
        bold_prefix="Methods: ",
    )
    add_body(
        doc,
        "A four-tier proteomics-to-single-cell funnel prioritized seven myeloid-specific adverse biomarkers, ranking C1QB first "
        "(95.3% myeloid coverage; specificity index 0.753; pan-glioma multivariable HR = 1.21, P = 0.0199) with high CPTAC-GBM "
        "protein–mRNA concordance (r = 0.722, P = 3.23e-17). Consensus NMF (K = 8, stability = 0.9999) resolved complement–"
        "antigen-presentation programs robust to C1QA/B/C removal (r = 0.987) and associated with SPI1, MAF, MAFB, NFKB, "
        "IRF5/7, CEBPD, and PPARG regulons. Variance partitioning in TCGA-GBMLGG (n = 628; full R2 = 69.8%) showed that tumor "
        "grade, IDH/1p19q status, MES1 state, and hypoxia jointly explained 63.4% unique variance in C1QB+ TAMs versus only "
        "0.45% for glucocorticoid-response proxies, and all key associations persisted within low-glucocorticoid tumors (TCGA "
        "r = 0.765; CPTAC protein r = 0.477; GSE121810 TIM-3 r = 0.925). C1QB+ TAMs coupled specifically to Neftel MES1 "
        "malignant states across single-cell donors (r = 0.578, P = 0.0039), CPTAC-GBM proteomics (r = 0.559, P = 1.84e-09), "
        "15/15 dual-center Visium slices (perivascular 0–150 um cuff; MISTy spatial-block CV Ridge R2 gain +46.1%), and "
        "within-patient GLASS longitudinal recurrence (Delta C1QB+ TAM vs. Delta MES1 r = 0.725, P = 1.79e-07; Delta "
        "HAVCR2/TIM-3 r = 0.840, P = 2.25e-11). In GSE121810 anti-PD-1 GBM, C1QB+ TAMs remained unaltered by pembrolizumab "
        "monotherapy (P = 0.711) and independently tracked HAVCR2/TIM-3 (partial r = 0.791, P < 1e-6) and exhaustion (partial "
        "r = 0.409, P = 0.027) after adjusting for total T-cell infiltration and glucocorticoid response. Stratified meta-"
        "analysis confirmed strong pan-glioma prognostic risk (TCGA HR = 1.84/SD, P < 1e-16) and grade escalation on 72-patient "
        "TMA mIF (P = 0.008), whereas pure WHO IV GBM survival was neutral (pooled n = 329, HR = 1.06, P = 0.320).",
        bold_prefix="Results: ",
    )
    add_body(
        doc,
        "C1QB+ TAMs define a perivascularly anchored, transcriptionally distinct myeloid niche that longitudinally co-evolves "
        "with mesenchymal glioma states and TIM-3-associated immune exhaustion, nominating combined complement/CSF1R and "
        "checkpoint blockade for further functional testing. Interactive exploration is available at GlioNexus "
        "(https://glionexus.me/).",
        bold_prefix="Conclusions: ",
    )
    add_body(
        doc,
        "Glioma; Glioblastoma; C1QB; Tumor-associated macrophages; Mesenchymal glioma state; Spatial transcriptomics; "
        "MISTy; GLASS longitudinal evolution; CPTAC proteomics; Anti-PD-1 immunotherapy.",
        bold_prefix="Keywords: ",
    )

    # =========================================================================
    # 1. INTRODUCTION
    # =========================================================================
    add_heading_1(doc, "1. Introduction")
    add_body(
        doc,
        "Diffuse gliomas—culminating in isocitrate dehydrogenase (IDH)-wildtype glioblastoma (GBM, WHO grade IV)—carry a "
        "dismal prognosis despite maximal resection, chemoradiotherapy, and emerging immunotherapies [1–3]. Tumor-associated "
        "macrophages and microglia (TAMs) account for up to half of the GBM cellular mass and are closely associated with "
        "angiogenesis, mesenchymal plasticity, and T-cell dysfunction [4–6]. Recent landmark single-cell and spatial atlases, "
        "notably Miller et al. (Nature 2025) [25] and Greenwald et al. (Cell 2024) [15], demonstrated that glioma myeloid cells "
        "organize into shared functional programs spanning complement activation, lipid metabolism, hypoxia, and "
        "corticosteroid-responsive immunomodulation."
    )
    add_body(
        doc,
        "Within the classical complement cascade, the C1q complex (C1QA, C1QB, C1QC) is locally produced by macrophages and "
        "microglia and has been implicated in tumor progression and immune modulation [7–9]. However, rigorous evaluation of "
        "C1QB+ TAMs in glioma requires addressing four critical questions: (i) Does C1QB anchor a reproducible myeloid "
        "transcriptional program and upstream transcription factor (TF) network whose variance is primarily explained by "
        "tumor-intrinsic biology rather than glucocorticoid exposure? (ii) With which Neftel malignant cell states do C1QB+ "
        "TAMs spatially co-localize across vascular and necrotic microanatomy, and do they longitudinally co-evolve within the "
        "same patients from primary tumor to recurrence? (iii) In real-world anti-PD-1-treated GBM, is the association between "
        "C1QB+ TAMs and immune exhaustion merely a byproduct of higher overall T-cell infiltration, or does it persist after "
        "adjusting for total T-cell abundance? (iv) How does C1QB+ TAM prognostic utility differ across the pan-glioma "
        "progression spectrum versus within homogeneous WHO grade IV GBM?"
    )
    add_body(
        doc,
        "Here, we address these four questions through a unified multi-omic, multi-center spatial, longitudinal, and "
        "proteogenomic framework combining in-house WHO I–IV iTRAQ proteomics, external CPTAC-GBM LC-MS/MS proteomics (n = 99), "
        "harmonized three-cohort scRNA-seq (123,125 cells), dual-center Visium spatial transcriptomics (15 slices, 29,786 "
        "spots), paired primary–recurrent GLASS gliomas (n = 39 pairs), the GSE121810 anti-PD-1 trial (n = 29), multi-cohort "
        "survival meta-analysis (n = 1,113), 72-patient TMA multiplex immunofluorescence, and the GlioNexus platform."
    )

    # =========================================================================
    # 2. MATERIALS AND METHODS
    # =========================================================================
    add_heading_1(doc, "2. Materials and Methods")

    add_heading_2(doc, "2.1 Proteomics Discovery Funnel (iTRAQ) and External CPTAC-GBM Proteogenomic Validation")
    add_body(
        doc,
        "Exploratory iTRAQ quantitative proteomics profiled WHO grades I–IV gliomas versus non-tumor brain (n = 3/group; 1,040 "
        "mapped proteins). To safeguard against small-sample discovery noise, we applied a sequential four-tier filter: Tier 1 "
        "WHO IV protein upregulation (FC >= 2.0 vs. normal; n = 442; clusterProfiler GO-BP); Tier 2 concordant TCGA-GBMLGG RNA "
        "upregulation (WHO IV vs. II, log2FC >= 0.5, adjusted P < 0.01; n = 130); Tier 3 independent adverse overall survival in "
        "complete-case multivariable Cox modeling (TCGA-GBMLGG n = 628, adjusted for age, WHO grade, IDH/1p19q, sex; HR > 1.0, "
        "P < 0.05; n = 29); and Tier 4 single-cell myeloid specificity across 122,591 clean cells (excluding 534 Myeloid_Endo_mix "
        "doublets; myeloid coverage >= 50%, SpecIdx >= 0.50; n = 7). External protein replication used CPTAC-GBM (Wang et al., "
        "Cancer Cell 2021 [26]; n = 99 matched LC-MS/MS TMT proteomics, RNA-seq, and clinical follow-up via cBioPortal "
        "gbm_cptac_2021)."
    )

    add_heading_2(doc, "2.2 Single-Cell Harmonization, Malignant Neftel States, Consensus NMF, Confounding, and TF Regulons")
    add_body(
        doc,
        "Three public human glioma scRNA-seq cohorts (GSE162631 [12], GSE182109 [13], GSE173278 tissue-only [14]) were "
        "harmonized with Seurat v5.3 and Harmony [21] (123,125 singlet cells; 59,103 pure myeloid cells in 14 subclusters; "
        "53,169 clean malignant glioma cells validated by Chr7+/Chr10- CNV proxy vs. reference lineages, Wilcoxon P < 2.2e-16). "
        "Malignant cells were scored for canonical Neftel et al. [27] states (MES1, MES2, AC, OPC, NPC), and donor-level "
        "coupling to C1QB+ TAMs was tested across 23 independent tumors. Consensus NMF (K = 6–10; 2,034 HVGs plus canonical "
        "markers) identified K = 8 stable myeloid programs (cosine stability = 0.9999), validated by removing C1QA/B/C from "
        "program scoring. Upstream TF activities (682 active TFs) were inferred via decoupler ULM against CollecTRI (40,634 "
        "deduplicated edges [30]). Glucocorticoid confounding was quantified using: (i) single-cell donor correlation (n = 27), "
        "(ii) TCGA-GBMLGG multivariable OLS with Glucocorticoid x Hypoxia interaction and nested variance partitioning (unique "
        "incremental Delta R2, n = 628), and (iii) stratified sensitivity checks restricted to the bottom-50% low-glucocorticoid "
        "patients in TCGA-GBMLGG (n = 314), CPTAC-GBM proteomics (n = 50), and GSE121810 (n = 15)."
    )

    add_heading_2(doc, "2.3 Dual-Center Visium Spatial Transcriptomics, Distance GAMs, MISTy, and SpaTrack")
    add_body(
        doc,
        "We analyzed 15 Visium slices (29,786 spots, 11 GBM patients across two medical centers in GSE237183 [15]): Zurich "
        "discovery (8 paired Core/Edge slices, 13,311 spots, full-mode spacexr RCTD deconvolution [16]) and BWH/MGH external "
        "validation (7 independent GBM slices, 16,475 spots). K-means clustering (K = 5) on standardized RCTD + Neftel + "
        "vascular/hypoxia scores identified five multicellular niches. Exact Euclidean distances (um, calibrated to 100-um spot "
        "pitch) to independent vascular (top 10% PECAM1/CLDN5/VWF/RGS5/COL4A1/PDGFRB/ACTA2/CDH5/ENG/MCAM) and hypoxic/necrotic "
        "(top 10% VEGFA/LDHA/HILPDA/ADM/BNIP3/ENO1/PGK1/SLC2A1/CA9/NDRG1) landmarks were modeled with pyGAM (95% CI). MISTy-"
        "style multi-view modeling [28] predicted local TAM_C1QB_total across 4 Zurich GBM cores from non-myeloid features "
        "across Intraview (0 um), Juxtaview (<=130 um), and Paraview (130–450 um) using strict 5-fold geographic spatial-block "
        "cross-validation (Random Forest and Ridge). Spatial optimal-transport trajectories used SpaTrack [17]."
    )

    add_heading_2(doc, "2.4 GLASS Longitudinal Pairing, Anti-PD-1 Partial Correlation, LIANA/drug2cell, Meta-Analysis, and TMA mIF")
    add_body(
        doc,
        "Longitudinal primary-to-recurrent evolution was evaluated in the GLASS consortium cohort (difg_glass_2019 via "
        "cBioPortal [31]; n = 39 patients with strictly matched Primary [-TP] and Recurrent [-R1/-R2] RNA-seq), computing "
        "paired Wilcoxon tests and within-patient delta Spearman correlations (Recurrent minus Primary). In the GSE121810 "
        "neoadjuvant versus adjuvant pembrolizumab rGBM trial (n = 29; log2-CPM [29]), rank-based partial Spearman correlations "
        "tested C1QB+ TAM associations with HAVCR2/TIM-3, MHC-II/APC, PD-L2, MES1, and T-cell exhaustion while controlling for "
        "total T-cell infiltration (CD3D, CD3E, CD8A) and glucocorticoid response. Five-algorithm LIANA consensus crosstalk "
        "(19,981 GBM TME cells [18]) and single-cell drug2cell repurposing (2,158 ChEMBL drugs across 59,103 myeloid cells [19]) "
        "nominated candidate ligand–receptor circuits and compounds. Stratified Cox meta-analysis integrated TCGA-GBMLGG "
        "(n = 664; WHO IV subset n = 153), Freije GSE4412 (n = 85), Murat GSE7696 (n = 80), and CPTAC-GBM proteomics (n = 96) "
        "using inverse-variance pooling. Tissue-level validation used our 72-patient WHO I–IV glioma TMA mIF cohort."
    )

    # =========================================================================
    # 3. RESULTS
    # =========================================================================
    add_heading_1(doc, "3. Results")

    add_heading_2(doc, "3.1 Cross-Platform Proteomics Funnel and External CPTAC-GBM Replication Prioritize Myeloid C1QB")
    add_body(
        doc,
        "In our exploratory WHO I–IV iTRAQ proteome (1,040 mapped proteins; study design and cohort inventory in Fig. 1A–B), "
        "442 proteins were upregulated in WHO IV GBM (Tier 1, FC >= 2.0), strongly enriched for humoral immune response "
        "(adjusted P = 6.64e-12) and classical complement activation (adjusted P = 4.90e-10; Fig. 1C–D). Sequential intersection "
        "with TCGA-GBMLGG RNA upregulation (n = 130), multivariable Cox mortality risk (n = 29), and single-cell myeloid "
        "specificity (122,591 clean cells) converged on seven myeloid-specific candidates (C1QB, C1QC, APOC1, TYMP, SERPINA1, "
        "LYZ, ITGAM), with C1QB ranking first in myeloid coverage (95.3%, SpecIdx = 0.753, multivariable HR = 1.21, P = 0.0199; "
        "Fig. 1E–F; Table 1). In external CPTAC-GBM "
        "LC-MS/MS proteomics (n = 99; Fig. 6A–B), C1QB showed strong protein–mRNA concordance (r = 0.722, P = 3.23e-17), "
        "accompanied by GPNMB (r = 0.870), CD163 (r = 0.870), ITGAM (r = 0.867), TYMP (r = 0.832), SPP1 (r = 0.744), LYZ "
        "(r = 0.692), and C1QC (r = 0.615), forming a synchronized Complement–Myeloid–MES1 protein module inversely correlated "
        "with OLIG2 and SOX10."
    )

    add_academic_table(
        doc,
        "Table 1. Four-tier proteomics-to-single-cell convergence and external CPTAC-GBM protein–mRNA replication.",
        ["Gene", "iTRAQ WHO IV FC", "TCGA log2FC", "MV Cox HR (P)", "Myeloid Cov (%)", "SpecIdx", "CPTAC Prot–RNA r"],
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

    add_heading_2(doc, "3.2 Single-Cell Myeloid Programs (NMF), Upstream Regulons, and Glucocorticoid Variance Partitioning")
    add_body(
        doc,
        "Across 123,125 harmonized single cells (Fig. 2A–D), C1QB transcription localized strictly to the myeloid lineage. "
        "Subclustering 59,103 pure myeloid cells resolved 14 states, with C1QB_high myeloid cells doubling from Normal (30.5%) "
        "and LGG (31.1%) to ndGBM (61.0%) and rGBM (55.5%), whereas neutrophils (Neu_FCGR3B) and hypoxic monocytes "
        "(Mono_VCAN_VEGFA) remained C1QB-low (Fig. 2E). Consensus NMF (K = 8, cosine stability = 0.9999) resolved reproducible "
        "complement–APC programs (MP1_Complement_APC and MP3_Complement_APC_2) that remained intact after removing C1QA, C1QB, "
        "and C1QC (full vs. C1Q-removed r = 0.9873; NMF usage vs. C1Q-removed r = 0.8217, P = 0; Fig. 3A–C). CollecTRI regulon "
        "modeling (682 active TFs; Fig. S1) linked the complement program to IRF5 (r = 0.684), CEBPD (r = 0.633), NFKB "
        "(r = 0.590), IRF7 (r = 0.578), SPI1, MAF, MAFB, and PPARG, distinct from homeostatic microglia (IRF8) and hypoxic "
        "monocytes (HIF1A, CEBPB, STAT3)."
    )
    add_body(
        doc,
        "Crucially, MP7_Glucocorticoid segregated from complement programs at single-cell resolution (MP3 vs. Glucocorticoid "
        "r = -0.43; donor-level n = 27, r = 0.172, P = 0.392; Fig. 3D–E) and showed no Glucocorticoid x Hypoxia interaction in "
        "TCGA-GBMLGG OLS (n = 628, P = 0.580). Nested variance partitioning (Fig. 3F) demonstrated that while the full "
        "model explained 69.8% of C1QB+ TAM variance, tumor-intrinsic WHO grade, IDH/1p19q status, MES1 state, and hypoxia "
        "jointly accounted for 63.4% unique incremental Delta R2 (MES1 alone: 29.5%; Grade + IDH: 9.1%), whereas the "
        "glucocorticoid-response proxy contributed only 0.45% unique Delta R2. Furthermore, within the bottom-50% "
        "low-glucocorticoid patient strata, C1QB+ TAM–MES1 and TIM-3 associations persisted robustly across "
        "TCGA-GBMLGG (n = 314, r = 0.766; C1Q-removed r = 0.765, P < 1e-60), CPTAC-GBM proteomics (n = 50, r = 0.477, "
        "P = 0.0005), and GSE121810 anti-PD-1 GBM (n = 15, TIM-3 r = 0.925, P < 1e-6; MES1 r = 0.611, P = 0.0156)."
    )

    add_heading_2(doc, "3.3 Multimodal and Longitudinal Co-Evolution of C1QB+ TAMs with Neftel MES1 Malignant States")
    add_body(
        doc,
        "Among 53,169 CNV-validated malignant glioma cells (Chr7+/Chr10- proxy +0.182 vs. -0.024, P < 2.2e-16; Fig. 4A–C), "
        "MES-like cells expanded from 0.1% in LGG to 36.9% in ndGBM and correlated strongly at the donor level (n = 23 tumors) "
        "with C1QB+ TAM abundance (MES2 score r = 0.658, P = 0.0006; MES-like fraction r = 0.578, P = 0.0039; Fig. 4D). This coupling "
        "replicated at the LC-MS/MS protein level in CPTAC-GBM (n = 99; C1QB vs. MES1 protein r = 0.559, P = 1.84e-09; vs. NPC "
        "r = -0.281, P = 0.0048; Fig. 6C). Most importantly, in the longitudinal GLASS cohort (n = 39 patients with matched "
        "primary and recurrent RNA-seq; Fig. 6D), although cohort-wide medians did not shift uniformly at recurrence (paired "
        "Wilcoxon P = 0.90), within-patient longitudinal changes in C1QB-removed TAM score co-evolved tightly with matched "
        "changes in MES1 (Delta r = 0.725, P = 1.79e-07) and HAVCR2/TIM-3 (Delta r = 0.840, P = 2.25e-11), ruling out "
        "inter-patient germline or baseline confounding."
    )

    add_heading_2(doc, "3.4 Dual-Center Spatial Architecture: Perivascular C1QB–MES1 Niches, Distance Gradients, and MISTy")
    add_body(
        doc,
        "Across all 15/15 Visium sections from two independent centers (Zurich 8 paired slices, 13,311 spots; BWH/MGH 7 "
        "external GBM slices, 16,475 spots; Fig. 5A and Fig. S2–S3), C1QB+ TAMs exhibited 100% consistent positive within-slice "
        "spatial coupling to MES1-like malignant cells (Zurich RCTD mean r = +0.136; BWH/MGH C1Q-removed 9-gene mean r = +0.424, "
        "range +0.238 to +0.574). Unsupervised niche clustering across Zurich spots resolved five multicellular domains, "
        "highlighting Niche N3 (Perivascular C1QB+ TAM–MES1; co-enriching Vascular Z = +1.50, TAM_C1QB_CD163 +0.43, "
        "TAM_C1QB_SPP1 +0.27, and MES1 +0.99; 24.9% Core vs. 9.9% Edge, 2.5-fold enrichment; Fig. 5B–C; Table 2)."
    )
    add_body(
        doc,
        "Physical distance GAM curves (0–700 um; Fig. 5D–E) showed dual-center enrichment of MES1, TAM_C1QB_total (Zurich "
        "r = -0.144), and C1Q-removed 9-gene TAM scores (BWH/MGH r = -0.103) within the 0–150 um perivascular cuff, directly "
        "opposing homeostatic microglia (r = +0.198). Relative to necrotic cores, MES2 peaked at 0–100 um (Z = +2.1), whereas "
        "C1QB+ TAMs formed a perinecrotic rim at 250–400 um—corroborated by SpaTrack optimal-transport trajectories revealing "
        "a three-wave border -> perivascular complement ring (C1QB GAM R2 = 0.173, FDR = 7.75e-16) -> hypoxic core cascade "
        "(Fig. S4). Strict 5-fold spatial-block CV MISTy modeling across 4 GBM cores confirmed that adding Juxtaview "
        "(<=130 um) and Paraview (130–450 um) context improved out-of-fold R2 from 0.240 to 0.274 (RF) and 0.196 to 0.287 "
        "(+46.1% in Ridge; Fig. 5F), with >75% of MES1's predictive contribution arising from neighborhood views. Five-algorithm "
        "LIANA consensus crosstalk nominated a bidirectional TAM <-> Glioma circuit led by C1QB->C1QBP/LRP1, APOE->LRP1, and "
        "SPP1->CD44/ITGAV_ITGB1 (outgoing) and APP->CD74 and TIMP1->CD63 (incoming; Fig. S5), while single-cell "
        "drug2cell prioritized pegcetacoplan (C3, #1) and pexidartinib (CSF1R; Fig. S6)."
    )

    add_academic_table(
        doc,
        "Table 2. Quantitative summary of dual-center spatial, longitudinal GLASS, anti-PD-1 partial correlation, and meta-analysis checks.",
        ["Validation Axis", "Cohort / Design", "Statistical Test", "Key Quantitative Result"],
        [
            ["Glucocorticoid Variance Partitioning", "TCGA-GBMLGG (n = 628)", "Nested OLS Unique Delta R2", "Tumor+MES1+Hypoxia 63.4% vs. GC Proxy 0.45%"],
            ["Low-GC Stratified Sensitivity", "TCGA / CPTAC / GSE121810 (Bot 50%)", "Spearman r (Low-GC stratum)", "r = 0.765 / 0.477 / 0.925 (all P <= 0.0005)"],
            ["Dual-Center Spatial Coupling", "Zurich (8) + BWH/MGH (7) Visium", "Within-slice Spearman r", "15/15 slices positive (BWH/MGH mean r = 0.424)"],
            ["MISTy Spatial Block CV", "4 GBM Cores (5-fold spatial CV)", "Intra -> Intra+Juxta+Para R2", "RF 0.240->0.274; Ridge 0.196->0.287 (+46.1%)"],
            ["GLASS Paired Longitudinal", "difg_glass_2019 (n = 39 pairs)", "Within-patient Delta r (R - P)", "Delta MES1 r = 0.725 (1.8e-7); TIM-3 r = 0.840 (2.2e-11)"],
            ["Anti-PD-1 Partial Correlation", "GSE121810 rGBM (n = 29)", "Partial r ctrl T-cell + GC", "TIM-3 r = 0.791 (<1e-6); PD-L2 r = 0.499; Exhaust r = 0.409"],
            ["Stratified Survival Meta-Analysis", "4 Cohorts (Pan-Glioma vs. GBM)", "Univariate / IV-Pooled Cox HR", "TCGA Pan-Glioma HR = 1.84 (<1e-16); Pooled GBM HR = 1.06 (0.32)"],
        ],
    )

    add_heading_2(doc, "3.5 Anti-PD-1 Partial Correlation, Stratified Survival Meta-Analysis, and 72-Patient TMA mIF")
    add_body(
        doc,
        "In the GSE121810 recurrent GBM pembrolizumab trial (n = 29), neoadjuvant anti-PD-1 showed a trend toward "
        "higher IFN-gamma/cytotoxicity (P = 0.077) but did not reduce C1QB+ TAM abundance (P = 0.711). Because C1QB+ TAM-high "
        "tumors exhibited elevated both T-cell exhaustion (r = 0.795) and cytotoxicity (r = 0.764)—characteristic of "
        "immune-inflamed yet exhausted mesenchymal GBMs—we performed rank-based partial correlations adjusting simultaneously "
        "for total T-cell infiltration (CD3D, CD3E, CD8A) and glucocorticoid response (Fig. 6E). Remarkably, C1QB-removed "
        "9-gene TAM scores remained strongly and independently associated with HAVCR2/TIM-3 (partial r = 0.791, P < 1e-6), "
        "MHC-II/APC (partial r = 0.583, P = 0.0009), PD-L2/PDCD1LG2 (partial r = 0.499, P = 0.0059), MES1 (partial r = 0.434, "
        "P = 0.0187), and T-cell exhaustion (partial r = 0.409, P = 0.0274)."
    )
    add_body(
        doc,
        "Stratified survival meta-analysis clarified the clinical scope of C1QB+ TAMs (Fig. 6F and Fig. S7): across diffuse "
        "glioma progression, C1QB+ TAMs strongly predicted mortality in TCGA-GBMLGG (univariate HR = 1.84/SD, P < 1e-16; "
        "median-split OS HR = 2.57, P = 5.93e-13; multivariable Cox adjusting for age, grade, IDH/1p19q, and sex: HR = 1.20, "
        "P = 0.031, C-index = 0.865) with a concordant trend in Freije HGG (HR = 1.30, P = 0.058) and strong WHO grade "
        "escalation in Gravendeel GSE16011 (P = 5.07e-11). By contrast, within homogeneous WHO IV GBM alone, inverse-variance "
        "meta-analysis across TCGA-GBM (n = 153), Murat GSE7696 (n = 80), and CPTAC-GBM proteomics (n = 96; total n = 329, "
        "248 deaths) yielded a neutral pooled hazard ratio (HR = 1.06, 95% CI 0.94–1.20, P = 0.320; Fig. 6F). "
        "Finally, 72-patient TMA multiplex immunofluorescence confirmed progressive C1QB/IBA1/CD68 enrichment across WHO "
        "grades I–IV (Kruskal–Wallis P = 0.008; Dunn's BH-adjusted P = 0.020 for WHO III/IV vs. I), with all resources "
        "deployed in GlioNexus (https://glionexus.me/; Fig. 7)."
    )

    # =========================================================================
    # 4. DISCUSSION
    # =========================================================================
    add_heading_1(doc, "4. Discussion")
    add_body(
        doc,
        "Building on recent myeloid program and anatomical niche atlases [15, 25], our multi-omic study establishes four "
        "robust, cross-validated findings while transparently delineating their interpretive boundaries. First, grounding "
        "target discovery in in-house iTRAQ proteomics, external CPTAC-GBM LC-MS/MS replication (r = 0.722), and 72-patient "
        "TMA mIF provides three-layer protein evidence rarely achieved in transcriptomic biomarker studies. Second, nested "
        "variance partitioning (63.4% unique Delta R2 for tumor/MES1/hypoxia vs. 0.45% for glucocorticoid proxies) and "
        "low-glucocorticoid stratified persistence across TCGA, CPTAC, and GSE121810 demonstrate that while corticosteroid "
        "signaling can co-occur in clinical cohorts, C1QB+ TAM enrichment cannot be reduced to a dexamethasone artifact."
    )
    add_body(
        doc,
        "Third, we reveal a reproducible perivascular C1QB+ TAM–MES1 spatial niche verified across 15/15 dual-center Visium "
        "slices, MISTy spatial-block CV (+46.1% Ridge R2 gain), CPTAC-GBM proteomics (r = 0.559), and—critically—within-patient "
        "GLASS longitudinal primary-to-recurrent evolution (n = 39 pairs: Delta MES1 r = 0.725; Delta TIM-3 r = 0.840). "
        "Fourth, partial correlation analysis in the GSE121810 anti-PD-1 trial resolves an important immunobiological nuance: "
        "C1QB+ TAM-rich GBMs are not immune deserts but rather immune-inflamed, TIM-3/PD-L2-exhausted mesenchymal tumors in "
        "which C1QB+ TAMs independently predict HAVCR2/TIM-3 (partial r = 0.791) beyond total T-cell density and resist "
        "pembrolizumab monotherapy (P = 0.711). Together with single-cell drug2cell prioritization of pegcetacoplan (C3) and "
        "pexidartinib (CSF1R), these data support evaluating complement–myeloid blockade alongside PD-1/TIM-3 inhibition."
    )
    add_body(
        doc,
        "Important limitations warrant candid acknowledgment. First, our study is observational and multi-omic rather than "
        "perturbational; bidirectional LIANA/CollecTRI circuits and drug2cell rankings represent prioritized mechanistic "
        "hypotheses requiring functional validation in patient-derived co-cultures or immunocompetent models. Second, "
        "stratified meta-analysis shows that C1QB+ TAM prognostic stratification operates across the diffuse glioma "
        "grade/molecular progression spectrum (pan-glioma multivariable HR = 1.20) rather than independently separating "
        "survival within homogeneous WHO IV GBM alone (pooled HR = 1.06, P = 0.320), where it instead marks mesenchymal-immune "
        "remodeling and anti-PD-1-refractory niches. Third, glucocorticoid confounding was assessed via validated transcriptional "
        "and proteomic response proxies because quantitative perioperative dexamethasone dosing is rarely captured in public "
        "cohorts. Fourth, exploratory iTRAQ discovery used small per-grade groups (n = 3), mitigated here via CPTAC-GBM "
        "(n = 99) and 72-patient TMA mIF replication."
    )

    # =========================================================================
    # 5. CONCLUSIONS & DECLARATIONS
    # =========================================================================
    add_heading_1(doc, "5. Conclusions")
    add_body(
        doc,
        "C1QB+ TAMs constitute a perivascularly organized, transcriptionally distinct myeloid niche that co-evolves with "
        "mesenchymal glioma states across longitudinal recurrence, persists independently of total T-cell density and "
        "glucocorticoid proxies, and marks a TIM-3-exhausted microenvironment refractory to anti-PD-1 monotherapy. Together "
        "with the open-access GlioNexus platform, these findings provide a rigorous multi-omic foundation for translational "
        "targeting of complement-enriched myeloid niches in glioma."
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

    # =========================================================================
    # REFERENCES (31)
    # =========================================================================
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
        p.paragraph_format.line_spacing = 1.2
        p.paragraph_format.space_after = Pt(2.2)
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)
        r = p.add_run(ref)
        r.font.name = "Times New Roman"
        r.font.size = Pt(9.8)

    # =========================================================================
    # 7 MAIN FIGURES (TIGHTLY CONSOLIDATED)
    # =========================================================================
    doc.add_page_break()
    add_heading_1(doc, "Main Figures (Figures 1–7)")

    add_figure_block(doc, "Fig1", "Figure 1. Multi-omic study architecture, cohort inventory, and four-tier proteomics convergence prioritizing myeloid-specific C1QB. ",
                     "(A–B) Study design across glioma microanatomical niches, multi-omic platforms, and complete discovery/validation cohort inventory (n > 1,300 patients). "
                     "(C) In-house WHO I–IV vs. normal iTRAQ log2FC heatmap. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442). (E–F) Four-tier discovery funnel converging on seven myeloid-specific adverse markers with C1QB ranked #1 (95.3% myeloid coverage, SpecIdx = 0.753, MV HR = 1.21).")
    add_figure_block(doc, "Fig2", "Figure 2. Three-cohort global single-cell atlas (123,125 cells) and high-resolution myeloid subclustering (59,103 cells). ",
                     "(A–D) Harmonized global UMAP across six major lineages, density-contoured C1QB expression, C1Q score, and nine canonical lineage markers confirming myeloid-restricted C1QB transcription. (E) High-resolution UMAP and marker dot plot resolving 14 myeloid states and GBM-specific expansion of C1QB+ TAMs (Normal 30.5%, LGG 31.1%, ndGBM 61.0%, rGBM 55.5%).")
    add_figure_block(doc, "Fig3", "Figure 3. Consensus NMF programs (K = 8), C1Q-removal sensitivity, and glucocorticoid confounding variance partitioning. ",
                     "(A–C) Model stability (0.9999), subtype usage heatmap, and MP1_Complement_APC UMAP with C1QA/B/C-removal sensitivity (r = 0.987). (D–E) Inter-program correlations and donor-level GC check (n = 27, P = 0.392). (F) TCGA-GBMLGG nested variance partitioning (n = 628, full R2 = 69.8%, GC x Hypoxia P = 0.580) showing 63.4% unique Delta R2 for Tumor+MES1+Hypoxia vs. 0.45% for GC proxy.")
    add_figure_block(doc, "Fig4", "Figure 4. Malignant glioma Neftel state architecture and donor-level C1QB+ TAM–mesenchymal coupling. ",
                     "(A) Horizontal raincloud of Chr7+/Chr10- CNV proxy across LGG, ndGBM, and rGBM vs. diploid reference (P < 2.2e-16). (B) Neftel 2D butterfly plot with 2D KDE contours and quadrant percentages across 53,169 malignant cells. (C) Smooth alluvial ribbon flow across LGG -> ndGBM -> rGBM. (D) Donor-level coupling across 23 tumors linking C1QB+ TAM proportion to mean MES2 hypoxic-mesenchymal score (r = 0.66, P = 0.0006; MES-like fraction r = 0.58, P = 0.0039).")
    add_figure_block(doc, "Fig5", "Figure 5. Dual-center multicellular spatial niches, physical vascular/necrotic distance gradients, and MISTy modeling. ",
                     "(A) 15/15 Visium slices across Zurich (n = 8) and BWH/MGH (n = 7) showing positive C1QB+ TAM–MES1 coupling. (B–C) Five multicellular niches and spatial map of zh881t1. (D–E) Dual-center 0–700 um GAM distance gradients. (F) MISTy 5-fold spatial-block CV R2 gain (+46.1% Ridge) and multi-view importance.")
    add_figure_block(doc, "Fig6", "Figure 6. Independent CPTAC-GBM proteomic replication, GLASS longitudinal evolution, anti-PD-1 partial correlation, and stratified survival meta-analysis. ",
                     "(A–C) CPTAC-GBM (n = 99) protein–mRNA concordance (C1QB r = 0.722, P = 3.23e-17), Complement–Myeloid–MES1 protein co-variation module, and protein-level C1QB vs. MES1 coupling (r = 0.559, P = 1.84e-09). (D) GLASS longitudinal paired primary-to-recurrent co-evolution (n = 39 pairs: Delta MES1 r = 0.725, P = 1.8e-07; Delta HAVCR2/TIM-3 r = 0.840, P = 2.2e-11). (E) GSE121810 anti-PD-1 rGBM partial correlations controlling for total T-cell infiltration and GC (TIM-3 partial r = 0.791, P < 1e-6). (F) Stratified Cox meta-analysis contrasting pan-glioma progression against pure WHO IV GBM (pooled n = 329, HR = 1.06, P = 0.320).")

    p_f7 = doc.add_paragraph()
    p_f7.paragraph_format.space_before = Pt(10)
    p_f7.paragraph_format.space_after = Pt(4)
    r_f7 = p_f7.add_run("[INSERT ORIGINAL HIGH-RESOLUTION 72-PATIENT TMA MULTIPLEX IMMUNOFLUORESCENCE & GLIONEXUS PANELS HERE]")
    r_f7.bold = True
    r_f7.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C)
    r_f7.font.size = Pt(10.5)
    add_body(
        doc,
        "(A–B) Representative mIF images (DAPI, IBA1, C1QB, CD68) across WHO I–IV gliomas. (C) Patient-level quantification "
        "across 72 TMA specimens (Kruskal–Wallis P = 0.008; Dunn's BH-adjusted P = 0.020 for WHO III/IV vs. I). (D–E) "
        "GlioNexus web platform (https://glionexus.me/).",
        bold_prefix="Figure 7. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform. ",
        space_after=10,
    )

    # =========================================================================
    # 7 SUPPLEMENTARY FIGURES
    # =========================================================================
    doc.add_page_break()
    add_heading_1(doc, "Supplementary Figures (Figures S1–S7)")
    supp_meta = [
        ("FigS1", "Supplementary Figure S1. Upstream CollecTRI transcription factor regulons across myeloid states. ", "ULM activity profiles of 682 active TFs contrasting IRF5/CEBPD/NFKB/SPI1/MAF/MAFB in C1QB+ TAMs against IRF8 in homeostatic microglia and HIF1A/CEBPB/STAT3 in hypoxic monocytes."),
        ("FigS2", "Supplementary Figure S2. Complete paired Core-vs-Edge Visium spatial atlas across all four Zurich GBM patients (ZH881, ZH916, ZH1007, ZH1019). ", "Hexagonal Moran's I spatial clustering of C1QB alongside full-mode RCTD TAM_C1QB_total and Mg_Homeostatic deconvolution weights across all 8 paired sections."),
        ("FigS3", "Supplementary Figure S3. Paired regional quantification, cellular co-localization, and proximity L–R enrichment (<=130 um). ", "Homeostatic microglia depletion (paired P = 0.029), TAM_C1QB_CD163–Neu_FCGR3B co-localization (r = 0.29), and local LGALS9–TIM3 / CCL2–CCR2 signaling."),
        ("FigS4", "Supplementary Figure S4. SpaTrack spatial optimal-transport trajectories and three-wave transcriptional cascade. ", "Left: spatial velocity streamlines, pseudotime Least Action Paths (LAPs), and GAM gene curves across zh881t1, zh916t1, and zh1007nec. Right: Z-scored GAM-smoothed heatmap resolving border (MBP/PLP1) -> perivascular complement ring (C1QA/B/C, COL4A1) -> hypoxic core (VEGFA/LDHA/SPP1)."),
        ("FigS5", "Supplementary Figure S5. Complete five-algorithm LIANA consensus TME crosstalk network (19,981 cells). ", "Interaction count matrix and top outgoing/incoming signaling axes across 13 GBM TME populations."),
        ("FigS6", "Supplementary Figure S6. Single-cell drug2cell ChEMBL therapeutic prioritization and UMAP activity projections (59,103 myeloid cells). ", "Top: differential vulnerability across 2,158 ChEMBL drugs ranking pegcetacoplan (C3) #1 and subtype-level selectivity heatmap across top 20 TAM-selective drugs. Bottom: diverging blue–white–rose single-cell UMAP activity projections for pegcetacoplan (C3), pexidartinib (CSF1R/KIT), temsirolimus (mTOR), and alpidem (TSPO)."),
        ("FigS7", "Supplementary Figure S7. Multi-cohort pan-glioma clinical validation (TCGA-GBMLGG and Gravendeel GSE16011). ", "WHO grade, IDH/1p19q, pre-specified median-split OS/DSS Kaplan–Meier curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865)."),
    ]
    for fk, tp, cb in supp_meta:
        add_figure_block(doc, fk, tp, cb, width_in=6.2)

    doc.save(OUT_DOCX)
    print(f"Saved streamlined 8-main-figure manuscript v4: {OUT_DOCX} ({os.path.getsize(OUT_DOCX)/1e6:.2f} MB)")


def build_cover_letter():
    cl_text = """Dear Editor-in-Chief and Editorial Board,

We are pleased to submit our original research article entitled "Multi-omic and Spatial Profiling Reveals a Perivascular C1QB+ Myeloid Niche Co-Evolving with Mesenchymal Glioma States and TIM-3-Associated Exhaustion" for consideration for publication in Journal of Translational Medicine [or: Journal of Neuroinflammation].

Tumor-associated macrophages (TAMs) constitute the dominant immune compartment in glioblastoma (GBM) and contribute substantially to therapeutic resistance. While recent landmark atlases (e.g., Miller et al., Nature 2025; Greenwald et al., Cell 2024) have mapped shared glioma myeloid programs and anatomical niches, critical translational questions remain unresolved: whether complement-enriched C1QB+ TAMs represent an intrinsic, spatially organized myeloid niche co-evolving with mesenchymal tumor plasticity rather than a byproduct of corticosteroid exposure or total immune infiltration, and how this niche behaves under real-world anti-PD-1 immunotherapy.

To address these questions rigorously—without relying on Mendelian randomization or underpowered single-cohort correlations—we integrated nine orthogonal multi-omic, spatial, longitudinal, and clinical validation layers:

1. Three-Layer Cross-Platform Protein Evidence: Starting from our exploratory WHO I–IV iTRAQ proteome (1,040 mapped proteins) through an unbiased four-tier multi-omics funnel, we prioritized myeloid-specific C1QB (#1 in myeloid coverage, 95.3%; SpecIdx = 0.753), replicated its protein–mRNA concordance (r = 0.722, P = 3.23e-17) and protein-level MES1 coupling (r = 0.559, P = 1.84e-09) in external CPTAC-GBM LC-MS/MS proteomics (n = 99), and confirmed WHO grade escalation in our 72-patient glioma tissue microarray multiplex immunofluorescence cohort (P = 0.008).

2. Resolution of Corticosteroid Confounding and Upstream Regulons: Across 59,103 harmonized myeloid cells (123,125 total singlets), consensus NMF (K = 8, stability = 0.9999) identified complement–APC programs robust to C1QA/B/C removal (r = 0.987) and linked to SPI1, MAF, MAFB, NFKB, IRF5/7, CEBPD, and PPARG regulons. Nested variance partitioning in TCGA-GBMLGG (n = 628) demonstrated that tumor grade, IDH/1p19q status, MES1 state, and hypoxia jointly explain 63.4% unique variance in C1QB+ TAMs versus only 0.45% for glucocorticoid-response proxies, with all core associations persisting within low-glucocorticoid patient strata across TCGA, CPTAC, and GSE121810.

3. Dual-Center Spatial Architecture & Longitudinal Within-Patient Co-Evolution: Across 15/15 Visium sections from two independent centers (Zurich discovery and BWH/MGH external validation; 29,786 spots), C1QB+ TAMs co-localized with Neftel MES1 cells inside a 0–150 um perivascular cuff (MISTy 5-fold spatial-block CV Ridge R2 gain +46.1%). Crucially, in matched primary-to-recurrent GLASS gliomas (n = 39 pairs), within-patient longitudinal changes in C1QB+ TAMs co-evolved tightly with Delta MES1 (r = 0.725, P = 1.79e-07) and Delta HAVCR2/TIM-3 (r = 0.840, P = 2.25e-11).

4. Real-World Anti-PD-1 Trial & Translational Prioritization: In the GSE121810 randomized recurrent GBM pembrolizumab trial (n = 29), C1QB+ TAMs remained refractory to anti-PD-1 monotherapy (P = 0.711) and independently tracked HAVCR2/TIM-3 (partial r = 0.791, P < 1e-6) and T-cell exhaustion (partial r = 0.409) after controlling for total T-cell infiltration and glucocorticoid response. Single-cell drug2cell screening prioritized complement C3 inhibition (pegcetacoplan, #1) and CSF1R blockade (pexidartinib), while stratified survival meta-analysis transparently defined pan-glioma prognostic value (multivariable HR = 1.20, P = 0.031) versus GBM-specific niche remodeling. All resources are openly accessible via GlioNexus (https://glionexus.me/).

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have read and approved the final manuscript and declare no competing interests.

Thank you for your time and consideration. We look forward to the opportunity to have our work reviewed by your journal.

Sincerely,

Xianquan Zhan, M.D., Ph.D. (Corresponding Author)
Medical Science and Technology Innovation Center
Shandong First Medical University & Shandong Academy of Medical Sciences
Jinan, Shandong, China
Email: yjzhan2011@gmail.com
"""
    with open(OUT_CL_MD, "w", encoding="utf-8") as f:
        f.write(cl_text.strip() + "\n")

    doc = Document()
    for s in doc.sections:
        s.top_margin = Inches(0.9)
        s.bottom_margin = Inches(0.9)
        s.left_margin = Inches(1.0)
        s.right_margin = Inches(1.0)
    for para in cl_text.strip().split("\n\n"):
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.35
        p.paragraph_format.space_after = Pt(6)
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY if len(para) > 120 else WD_ALIGN_PARAGRAPH.LEFT
        r = p.add_run(para)
        r.font.name = "Times New Roman"
        r.font.size = Pt(11)
    doc.save(OUT_CL_DOCX)
    print(f"Saved Cover Letter:\n  {OUT_CL_DOCX}\n  {OUT_CL_MD}")


if __name__ == "__main__":
    build_manuscript_v4()
    build_cover_letter()
