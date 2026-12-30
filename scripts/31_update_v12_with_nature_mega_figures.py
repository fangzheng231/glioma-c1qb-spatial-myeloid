#!/usr/bin/env python3
"""
31_update_v12_with_nature_mega_figures.py
Update the submission-locked V12 manuscript with the 6 Full-Page Portrait Nature-Density
Mega-Figures (Fig 1–6, 7–12 panels each) + Fig 7 (72-patient TMA mIF) + 1 clean Supplementary
Figure (Fig S1: Complete 4-Patient / 8-Slice Zurich Visium Spatial Atlas), updating all in-text
figure references and figure legends cleanly.
"""

import os
import re
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
MAN_DIR  = os.path.join(BASE_DIR, "manuscript")
MEGA_DIR = os.path.join(BASE_DIR, "results", "14_nature_mega_figures")

# Import V12 text-only builder and swap in the 6 Nature Mega-Figures + updated references & legends
import importlib.util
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
    "FigS1": os.path.join(BASE_DIR, "results", "04_spatial", "FigS3_Spatial_Paired_4Patients_Combined.png"),
    "FigS2": os.path.join(MEGA_DIR, "FigS2_Origin_Shift_and_GBM_Polarity.png"),
    "FigS3": os.path.join(MEGA_DIR, "FigS3_ShiftedGrid_VascularSensitivity_PairedContrasts.png"),
    "FigS4": os.path.join(MEGA_DIR, "FigS4_IMC_CD31_Perivascular_CD163_vs_P2RY12.png"),
}

# Build clean text-only base first, then transform in-text figure citations and replace figure section
tmp_base = os.path.join(MAN_DIR, "_tmp_v12_base.docx")
m12.build_v12(tmp_base, include_images=False)

doc = Document(tmp_base)

# 1. Remove everything from "Main Figures (Figures 1–7)" onward so we can append the clean Nature Mega-Figure section
cut_idx = None
for i, p in enumerate(doc.paragraphs):
    if p.text.strip().startswith("Main Figures"):
        cut_idx = i
        break
if cut_idx is not None:
    # Remove trailing paragraphs & page breaks from cut_idx onward
    for p in list(doc.paragraphs[cut_idx:]):
        p._element.getparent().remove(p._element)

# 2. Update in-text figure citations in the body paragraphs to match the new consolidated Fig 1-6 + Fig S1 layout
REF_REPLACEMENTS = [
    ("Fig. 6A–B", "Fig. 1G–H"),
    ("Fig. 6C", "Fig. 1I"),
    ("Fig. 6D and Fig. S8A", "Fig. 6A and Fig. 3G"),
    ("Fig. 6E", "Fig. 6B"),
    ("Fig. 6F", "Fig. 6C"),
    ("Fig. S1", "Fig. 2F–H"),
    ("Fig. S2–S3", "Fig. 5G–H and Fig. S1"),
    ("Fig. S5–S6", "Fig. 4E–G and Fig. 6J–L"),
    ("Fig. S7", "Fig. 6D–I"),
    ("Fig. S8A–B", "Fig. 3G–H"),
    ("Fig. S8A", "Fig. 3G"),
    ("Fig. S8B", "Fig. 3H"),
    ("Fig. S8C", "Fig. 3I"),
    ("Fig. S8D", "Fig. 3J"),
]

for p in doc.paragraphs:
    txt = p.text
    changed = False
    for old, new in REF_REPLACEMENTS:
        if old in txt:
            txt = txt.replace(old, new)
            changed = True
    if changed:
        # Preserve bold prefix if present (e.g. "Results: ")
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

def append_mega_figures(target_doc, include_images=True):
    fp = MEGA_PATHS if include_images else {}
    target_doc.add_page_break()
    m12.add_heading_1(target_doc, "Main Figures (Figures 1–7)")

    m12.add_figure_block(
        target_doc, fp, "Fig1",
        "Figure 1. Multi-omic study architecture, exploratory iTRAQ proteomics prioritization, and external CPTAC-GBM replication (A–I). ",
        "(A–B) Study design and complete discovery/validation cohort inventory. (C) WHO I–IV vs. normal iTRAQ log2FC heatmap across the 1,040-gene differential union. (D) GO-BP enrichment of WHO IV upregulated proteins (n = 442). (E–F) Four-tier prioritization funnel converging on seven myeloid-enriched candidates led by C1QB (95.3% myeloid coverage, SpecIdx = 0.753). (G–I) External CPTAC-GBM LC-MS/MS proteomics (n = 99): protein–mRNA concordance (C1QB r = 0.722, P = 3.23e-17), Complement–Myeloid–MES1 protein co-variation module, and C1QB vs. MES1 protein coupling (r = 0.559, P = 1.84e-09).",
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
        "(A–C) Consensus NMF (K = 8, cosine stability = 0.9999), subtype usage heatmap, and MP1 UMAP with C1QA/B/C-removal sensitivity (r = 0.987, P < 1e-16). (D–F) Inter-program correlations, donor-level glucocorticoid check (n = 27, P = 0.392), and TCGA-GBMLGG variance partitioning (n = 628, GC VIF = 1.114): Tumor+MES1+Hypoxia 63.4% vs. GC proxy 0.45% unique Delta R2. (G) Unified five-cohort pan-myeloid-adjusted Spearman r matrix across all 12 myeloid signatures in TCGA-GBM (n = 121), CPTAC-GBM proteomics (n = 99), scRNA myeloid pseudobulk (n = 23, MES2), Visium spatial transcriptomics (11 independent GBM patients; all 12/12 FDR <= 0.0244), and GLASS longitudinal deltas (n = 39 pairs, 3-covariate adjusted). (H) Nested OLS incremental Delta R2 (%) for MES1 adding C1QB, Complement 4-gene, or MP3 on top of PanMyeloid + CD163 + SPP1 in TCGA-GBM (n = 121) and TCGA-GBMLGG (n = 628). (I) Overlap-excluded Spearman correlations (0 shared genes) against curated complement- and scavenger-associated signatures adapted from Miller et al. [24]. (J) Stage-stratified share of captured intratumoral HAVCR2 transcripts attributable to myeloid and T/NK cells using both summed raw UMI counts (96.5% myeloid in GBM) and log-normalized expression (94.6%).",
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
        "Figure 5. Dual-center spatial niches (15 slices, 11 GBM patients), distance gradients, MISTy modeling, paired regional quantification, and SpaTrack ordering (A–J). ",
        "(A) Dual-center spatial coupling across Zurich (8 slices / 4 patients) and BWH/MGH (7 slices / 7 patients; all 12/12 signatures BH-FDR <= 0.0244; MP3-clean 11/11 positive, P = 0.0010; TAM-7 10/11, FDR = 0.0021). (B–C) Five multicellular niches and zh881t1 spatial map. (D–E) 0–700 um GAM distance gradients relative to transcriptionally inferred vascular and hypoxic regions. (F) MISTy 5-fold spatial-block CV predicting TAM_C1QB_total (RF Delta R2 = +0.034; Ridge Delta R2 = +0.091) and view-level predictor importance. (G–H) Paired Zurich Core-vs-Edge regional shifts (homeostatic microglia decreased in 4/4 patients, paired t-test P = 0.029) and local proximity L–R signaling (<=130 um). (I–J) SpaTrack spatial optimal-transport vector fields, least-action paths, GAM curves across three GBM cores, and three-wave transcriptional gradient heatmap.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "Fig6",
        "Figure 6. GLASS longitudinal co-variation, GSE121810 anti-PD-1 cohort, multi-cohort survival analyses, and single-cell drug2cell prioritization (A–L). ",
        "(A) GLASS matched primary-to-recurrent longitudinal co-variation (n = 39 pairs: Delta MES1 raw r = 0.727, P = 1.60e-07, 3-cov FDR = 0.0025; Delta HAVCR2 raw r = 0.841, P = 2.07e-11, 3-cov FDR = 0.0029). (B) GSE121810 covariate-adjusted partial Spearman correlations (df = 25) confirming association with myeloid-associated HAVCR2 (0.816, 3-cov FDR = 0.0005), CD74-excluded MHC-II (0.554), PD-L2 (0.546), and MES1 (0.455) but not HAVCR2-excluded T-cell exhaustion (0.046). (C) Multi-cohort survival meta-analysis across 914 unique patients (pooled grade IV GBM n = 329, HR = 1.06, P = 0.320). (D–I) Pan-glioma WHO grade and IDH/1p19q escalation (TCGA-GBMLGG n = 664, Gravendeel GSE16011 n = 284), median-split OS/DSS Kaplan–Meier curves, and complete-case multivariable Cox forest plot (n = 628, C-index = 0.865). (J–L) Exploratory single-cell drug2cell ChEMBL prioritization across 2,158 compounds, top-20 subtype vulnerability heatmap, and UMAP activity projections of pegcetacoplan (C3), pexidartinib (CSF1R/KIT), temsirolimus (mTOR), and alpidem (TSPO).",
        width_in=6.4,
    )

    if include_images:
        p_f7 = target_doc.add_paragraph(); p_f7.paragraph_format.space_before = Pt(10); p_f7.paragraph_format.space_after = Pt(4)
        r_f7 = p_f7.add_run("[INSERT ORIGINAL HIGH-RESOLUTION 72-PATIENT TMA MULTIPLEX IMMUNOFLUORESCENCE & GLIONEXUS PANELS HERE]")
        r_f7.bold = True; r_f7.font.color.rgb = RGBColor(0xB9, 0x1C, 0x1C); r_f7.font.size = Pt(10.5)
    m12.add_body(
        target_doc,
        "(A–B) Representative mIF images (DAPI, IBA1, C1QB, CD68; scale bars 50 um and 20 um) across WHO I–IV gliomas. "
        "(C) Patient-level proportion of CD68-positive cells within the C1QB-positive/IBA1-positive myeloid compartment "
        "across 72 TMA patients (WHO I: n = 16, II: n = 18, III: n = 19, IV: n = 19; Kruskal–Wallis P = 0.008; Dunn's "
        "BH-adjusted P = 0.020 for WHO III/IV vs. I). (D–E) GlioNexus web platform (https://glionexus.me/).",
        bold_prefix="Figure 7. Tissue-level multiplex immunofluorescence validation (n = 72 TMA) and GlioNexus web platform (A–E). ",
        space_after=10,
    )

    target_doc.add_page_break()
    m12.add_heading_1(target_doc, "Supplementary Figures (Figures S1–S4)")
    m12.add_figure_block(
        target_doc, fp, "FigS1",
        "Supplementary Figure S1. Pixel-aligned paired Core-vs-Edge Visium spatial atlas across all four Zurich GBM patients (8 slices). ",
        "Moran's I spatial clustering of C1QB alongside full-mode RCTD TAM_C1QB_total and Mg_Homeostatic spatial weights across paired Core and Infiltrative Edge sections of zh881, zh916, zh1007, and zh1019.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS2",
        "Supplementary Figure S2. Multi-origin lineage takeover of C1QB_high myeloid cells and dichotomous polarity survival stratification within pure grade IV GBM (A–C). ",
        "(A) Origin composition of C1QB_high myeloid cells shifting from brain-resident microglia in Normal (90.5%) and LGG (93.3%) to monocyte/THBS1+ MDSC origin in ndGBM (62.4%) and rGBM (74.0%). (B) Brain-resident microglia versus monocyte/THBS1+ MDSC origin landscape across all 14 myeloid subclusters (59,103 cells), colored by mean SPP1/CD163 expression and highlighting ISG15+ IFN-TAMs (Cluster 11). (C) Hazard ratio forest plot demonstrating that monocyte-scavenger minus core-complement polarity (Z[CD163, SPP1] - Z[C1Q] and Z[SPP1] - Z[C1QC]) restores significant survival stratification inside pure WHO IV GBM (CPTAC-GBM proteomics HR = 1.41, P = 0.0176; pooled pure GBM n = 249, HR = 1.23, P = 0.0060) compared with neutral absolute C1QB+ TAM abundance (HR = 1.06, P = 0.320).",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS3",
        "Supplementary Figure S3. Shifted-grid split-half spatial autocorrelation control, vascular threshold sensitivity matrix, and direct cross-scale paired contrasts (A–C). ",
        "(A) Out-of-spot shifted-grid split-half validation (5-spot spatial grid shifted 48 times; MES1 evaluated on Half 1 vs. pan-myeloid- and coordinate-adjusted myeloid signatures on Half 2 across 11 independent GBM patients) overlaid on the exact 2^11 = 2,048 patient-level sign-flip permutation null (MP3-clean: mean r = 0.297, 10/11 positive, exact P = 0.0029; TAM-7: mean r = 0.229, 9/11 positive, exact P = 0.0059). (B) Vascular landmark threshold sensitivity matrix across top 5%, 10%, 15%, and 20% vascular cutoffs for five myeloid signatures across 11 GBM patients (all 20 cells consistently negative). (C) Direct paired differences (Delta r with 95% patient-bootstrap CIs) contrasting complement–APC vs. CD163/SPP1 scavenger modules across Visium spatial (MP3 vs. CD163/SPP1: +0.170, P = 0.0186) and GLASS longitudinal (CD163/SPP1 vs. Complement 4g: +0.533, P = 0.011) scales.",
        width_in=6.4,
    )
    m12.add_figure_block(
        target_doc, fp, "FigS4",
        "Supplementary Figure S4. Independent single-cell spatial proteomics validation of perivascular CD163+ BMDM versus P2RY12+ microglia organization around CD31+ endothelium (Karimi et al., Nature 2023 IMC; 106 primary IDHwt GBM patients, 192 cores, 616,561 cells) (A–C). ",
        "(A) Representative non-overlapping GBM cores (Glioma_042C1 and Glioma_041C2; full cores with 200-um scale bars and 260 x 260-um zoomed insets with 50-um scale bars) displaying DNA (blue), CD31 endothelium (cyan), CD163+ monocyte-derived BMDMs (magenta), and P2RY12+ brain-resident microglia (green). (B) Patient-level paired median physical distance to the nearest CD31+ endothelial cell confirming closer perivascular localization of CD163+ BMDMs relative to both P2RY12+ microglia (-5.41 um, Wilcoxon P = 0.0078, n = 104) and tumor cells (-13.18 um, P = 3.27e-09, n = 106). (C) Distance-bin gradients from CD31+ endothelium (0–15 to >=120 um, patient-weighted means with 95% bootstrap CIs) showing reciprocal perivascular enrichment of monocyte-derived BMDM share (84.2% to 72.8%) and parenchymal enrichment of P2RY12 protein coverage (13.5% to 20.9%).",
        width_in=6.4,
    )

# Save BOTH Full (with embedded 300-DPI Nature Mega-Figures) and TextOnly versions
out_full = os.path.join(MAN_DIR, "Manuscript_C1QB_TAM_Glioma_v12_NatureLayout.docx")
out_text = os.path.join(MAN_DIR, "Manuscript_C1QB_TAM_Glioma_v12_NatureLayout_TextOnly.docx")

# Save intermediate clean text doc before appending figures
doc.save(tmp_base)

doc_full = Document(tmp_base)
append_mega_figures(doc_full, include_images=True)
doc_full.save(out_full)
print(f"Saved NatureLayout Full: {out_full} ({os.path.getsize(out_full)/1e6:.2f} MB)")

doc_text = Document(tmp_base)
append_mega_figures(doc_text, include_images=False)
doc_text.save(out_text)
print(f"Saved NatureLayout TextOnly: {out_text} ({os.path.getsize(out_text)/1e6:.2f} MB)")

os.remove(tmp_base)
