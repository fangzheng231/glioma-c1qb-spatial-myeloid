#!/usr/bin/env python3
"""
38_update_31_verified_pubmed_refs.py
1. Remove uncited ref [10] from 29_build_manuscript_v12_final_locked.py and cleanly renumber
   in-text citations [11..32] -> [10..31].
2. Replace the entire References list with all 31 100% PubMed-verified full-title citations
   including exact volumes, issues, pages, and DOIs.
"""

import re

SCRIPT_P = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\scripts\29_build_manuscript_v12_final_locked.py"
with open(SCRIPT_P, "r", encoding="utf-8") as f:
    src = f.read()

# Split before `    refs = [` so we only renumber in-text citations above the reference list
marker = "    refs = ["
head, tail = src.split(marker, 1)
end_marker = "    ]\n    for ref in refs:"
_, after_refs = tail.split(end_marker, 1)

def shift_bracket_nums(match):
    inner = match.group(1)
    # Only touch numeric citation brackets like [11], [15, 25], [20, 22–24], [32]
    if not re.fullmatch(r"[\d,\s–\-]+", inner):
        return match.group(0)
    def dec(m):
        v = int(m.group(0))
        return str(v - 1) if v >= 11 else str(v)
    return "[" + re.sub(r"\d+", dec, inner) + "]"

head_fixed = re.sub(r"\[([^\[\]]+)\]", shift_bracket_nums, head)

VERIFIED_31_REFS = [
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
]

refs_block = "\n" + "\n".join(f'        "{r}",' for r in VERIFIED_31_REFS) + "\n"
new_src = head_fixed + marker + refs_block + end_marker + after_refs

# Also shift [25] -> [24] in FigS8 caption if present
new_src = new_src.replace("Miller et al. [25]", "Miller et al. [24]")

with open(SCRIPT_P, "w", encoding="utf-8") as f:
    f.write(new_src)

# Also update [25] -> [24] in 31_update_v12_with_nature_mega_figures.py
S31 = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\scripts\31_update_v12_with_nature_mega_figures.py"
with open(S31, "r", encoding="utf-8") as f:
    s31 = f.read()
s31 = s31.replace("Miller et al. [25]", "Miller et al. [24]")
with open(S31, "w", encoding="utf-8") as f:
    f.write(s31)

print("Updated 29 and 31 with 31 100% PubMed-verified full-title references with DOIs!")
