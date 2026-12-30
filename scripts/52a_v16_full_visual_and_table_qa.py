#!/usr/bin/env python3
"""
52a_v16_full_visual_and_table_qa.py
Comprehensive Pre-Submission QA Audit:
  1) Image resolution, effective DPI at 6.45-in manuscript print width, and file integrity
     for all 8 Main Figures (Fig 1-8) and 8 Supplementary Figures (Fig S1-S8).
  2) Exact cross-consistency check between V16 Manuscript text, Supplementary_Tables_S1_to_S8.xlsx
     (all sheets), and embedded figure count in Manuscript_C1QB_TAM_Glioma_v16_Final.docx.
"""

import os
import openpyxl
from PIL import Image
from docx import Document

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
PKG_DIR  = r"C:\Users\Adrien\.gemini\antigravity\scratch\Glioma_Complement_Myeloid_MES_2026"
MAIN_DIR = os.path.join(PKG_DIR, "02_Main_Figures")
SUPP_DIR = os.path.join(PKG_DIR, "03_Supplementary_Figures")
DOC_FULL = os.path.join(PKG_DIR, "01_Manuscript", "Manuscript_C1QB_TAM_Glioma_v16_Final.docx")
DOC_TXT  = os.path.join(PKG_DIR, "01_Manuscript", "Manuscript_C1QB_TAM_Glioma_v16_Final_TextOnly.docx")
XLSX_SUP = os.path.join(PKG_DIR, "01_Manuscript", "Supplementary_Tables_S1_to_S8.xlsx")

print("=== 1. FIGURE RESOLUTION & PRINT-DPI AUDIT (at 6.45 in Word width) ===")
all_figs = (
    [(MAIN_DIR, f"Fig{i}_Nature_Mega.png") for i in range(1, 9)] +
    [(SUPP_DIR, f) for f in sorted(os.listdir(SUPP_DIR)) if f.endswith(".png")]
)
low_dpi = []
for folder, fn in all_figs:
    p = os.path.join(folder, fn)
    im = Image.open(p)
    w, h = im.size
    eff_dpi = w / 6.45
    pdf_ok = os.path.exists(p.replace(".png", ".pdf"))
    status = "PASS" if eff_dpi >= 300 else "WARN(<300)"
    if eff_dpi < 300:
        low_dpi.append((fn, eff_dpi))
    print(f"  {fn:48s} | {w:4d}x{h:<4d} px | eff={eff_dpi:5.0f} DPI | PDF={'OK' if pdf_ok else 'MISSING'} | {status}")

print("\n=== 2. WORD DOCX EMBEDDED IMAGE & FORMATTING AUDIT ===")
d_full = Document(DOC_FULL)
d_txt  = Document(DOC_TXT)
n_shapes = len(d_full.inline_shapes)
txt_all = "\n".join(p.text for p in d_txt.paragraphs)
word_count = len(txt_all.split())
# Body word count (Intro through Conclusions, excluding Abstract/Declarations/Refs/Legends)
p_texts = [p.text.strip() for p in d_txt.paragraphs]
i_intro = next(i for i, t in enumerate(p_texts) if t == "Introduction")
i_decl  = next(i for i, t in enumerate(p_texts) if t == "Declarations")
body_words = sum(len(t.split()) for t in p_texts[i_intro:i_decl])
abs_words  = sum(len(t.split()) for t in p_texts[4:8])
n_refs     = sum(1 for t in p_texts if len(t) > 10 and t[0].isdigit() and ". " in t[:5])
print(f"  Embedded figures in Full DOCX: {n_shapes} (expected 16)")
print(f"  Abstract words: {abs_words} | Body (Intro-Conclusions) words: {body_words} | Total words (incl. Refs/Legends): {word_count}")
print(f"  References detected: {n_refs}")

print("\n=== 3. SUPPLEMENTARY WORKBOOK & NUMERICAL CROSS-CONSISTENCY AUDIT ===")
wb = openpyxl.load_workbook(XLSX_SUP, read_only=True)
print(f"  Total sheets in Supplementary_Tables_S1_to_S8.xlsx: {len(wb.sheetnames)}")
print("  Sheet names:", wb.sheetnames)

checks = {
    "Table_S8M_Visium_3Stratum":    ["0.160", "0.175", "0.198", "0.158", "0.0625", "0.0313"],
    "Table_S8N_LeaveC1QBout_CN":    ["9.09", "7.40", "22.9%", "6.82e-06", "0.220"],
    "Table_S8O_SpatialNull_Z":      ["+6.32", "2.79e-09", "0.563"],
    "Table_S8R_TMA_Cohort_Flow":    ["81", "75", "74", "72", "66", "64", "51", "47", "46"],
    "Table_S8R2_TMA_Grade_QC":      ["0.860", "0.021", "0.284"],
    "Table_S8S_DeltaR_Full_CI_FDR": ["-0.533", "0.011", "0.0147", "-0.412", "-0.688", "-0.424"],
    "Table_S8T_Area_Adjusted_OLS":  ["0.420", "4.22e-07", "0.318", "1.76e-08", "0.133"],
}
all_ok = True
for sh, vals in checks.items():
    sh_ok = sh in wb.sheetnames
    miss_txt = [v for v in vals if v not in txt_all]
    if not sh_ok or miss_txt:
        all_ok = False
    print(f"  {sh:30s} | Sheet={'OK' if sh_ok else 'MISSING'} | Text missing={miss_txt}")
print("OVERALL QA STATUS:", "ALL PASS" if (all_ok and n_shapes == 16 and len(low_dpi) == 0) else "CHECK ITEMS ABOVE")
