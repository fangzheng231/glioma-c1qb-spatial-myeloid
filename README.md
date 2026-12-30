# Spatial Organization of C1QB-Positive Myeloid States and Their Association with Mesenchymal Remodeling in Glioma

Reproducibility code, processed single-cell/spatial audit tables, and figure-generation scripts accompanying the manuscript:

> **Spatial Organization of C1QB-Positive Myeloid States and Their Association with Mesenchymal Remodeling in Glioma**  
> Zhiwei Fang, Na Li, Yong Zhang, Abdullahi Abubakar, Wei Yang, Bashir Ahmad Aliyu, and Xianquan Zhan*  
> Medical Science and Technology Innovation Center, Shandong First Medical University & Shandong Academy of Medical Sciences, Jinan, Shandong, China  
> Interactive data portal: **[GlioNexus](https://glionexus.me/)**

---

## Key Findings

1. **Compositional remodeling within C1QB-positive myeloid cells**: Across an independent 72-patient 7-color multiplex immunofluorescence (mIF) glioma tissue microarray (WHO grades I–IV), overall pan-myeloid C1QB coverage shows no detectable grade-associated difference (`Kruskal–Wallis P = 0.973`), whereas `CD68+` (`8.4% → 28.7%, P = 0.0081`), `CD14+` (`to 52.5%, P = 0.0320`), and quadruple-positive `CD14+CD68+C1QB+` myeloid detections (`4.0% → 25.9%, P = 0.0023`) expand markedly in WHO III–IV gliomas.
2. **Non-random spatial organization validated by circularity-controlled neighborhoods and spatial null models**: Across `659,784` `IBA1+` centroid detections, strict **leave-C1QB-out, leave-self-out** 35-μm cellular neighborhood clustering (defined solely by `{CD14, CD68, TMEM119}`) confirms `22.9%` higher centroid-associated C1QB protein intensity inside macrophage-enriched niches (`CN1_noC1QB`) than paired resident microglia niches (`CN2_noC1QB`; `n = 47, P = 6.82e-06`; DAPI control `P = 0.220`). Abundance-matched random-labelling null models (`200 permutations/core`, `n = 66`) show non-random macrophage aggregation across all tumor grades (`median Z_spatial = +6.32, P = 2.79e-09`) with no detectable grade difference in standardized clustering strength (`KW P = 0.563`), while larger connected WHO IV aggregates persist after effective tissue-area adjustment (`HC3 P = 4.22e-07`).
3. **Scale-dependent complement vs. scavenger associations with mesenchymal remodeling**: Across disease-stratified Visium spatial transcriptomics (`GSE237183`: 5 IDH-wildtype GBMs + 6 IDH-mutant gliomas), external 106-patient GBM imaging mass cytometry (`616,561` cells), bulk cohorts (`1,113` standard bulk profiles + `29` anti-PD-1 rGBMs), and `39` paired primary–recurrent GLASS gliomas, dependent-correlation contrasts (`Δr = r[Complement, MES] − r[CD163/SPP1, MES]`) shift from positive locally in Visium (`+0.047` to `+0.170`) to negative across TCGA-GBM, CPTAC-GBM, and 3-covariate longitudinal GLASS recurrence (`−0.218` to `−0.688`), whereas a broader 20-gene curated scavenger signature remains stronger across both scales.

---

## Repository Structure

```text
glioma-c1qb-spatial-myeloid/
├── README.md
├── LICENSE
├── requirements.txt
├── scripts/                         # Complete Python (3.10) & R (4.5.2) analysis & figure pipelines
│   ├── 46a_v13_p0_visium_and_cross_cohort.py       # GSE237183 3-stratum audit & cross-scale Delta-r
│   ├── 46b_v13_p0_tma_leaveC1QBout_and_nullmodel.py # Leave-C1QB-out CN & 200x spatial null model
│   ├── 48a_v14_audit_flow_and_deltaR_ci.py         # TMA cohort flow (81->75/74->72->66/64/51/47/46)
│   ├── 48b_build_FigS7_TMA_QC_Centroid_Overlay.py  # Fig. S7 centroid verification, 3-line table & QC
│   ├── 48c_build_v14_reorganized_main_figures.py   # Reorganized Main Figures 1–8 & Fig. S8
│   ├── 50a_v15_dependent_deltaR_and_area_adj.py    # Steiger/Zou dependent Delta-r & HC3 area-adjusted OLS
│   ├── 51a_v16_final_checks.py                     # GLASS provenance & HC3 categorical WHO sensitivity
│   └── ...                                         # Upstream scRNA, NMF (K=8), Visium, IMC, & TMA scripts
└── data/
    └── processed_audit_tables/      # All processed CSV audit outputs & Supplementary_Tables_S1_to_S8.xlsx
```

---

## Public Datasets Used

- **Single-cell RNA-seq (`123,125` quality-filtered cell profiles; `122,591` clean cells)**: NCBI GEO `GSE162631`, `GSE182109`, `GSE173278` (tissue-only)
- **Visium Spatial Transcriptomics (`15` sections, `29,786` spots; `5` IDH-wt GBM + `6` IDH-mut glioma)**: NCBI GEO `GSE237183`
- **External GBM Imaging Mass Cytometry (`106` patients, `616,561` cells)**: Zenodo `7884599` (Karimi et al., *Nature* 2023)
- **Proteogenomics & Bulk Cohorts**: CPTAC-GBM (`gbm_cptac_2021`, `n = 99`), GLASS (`difg_glass_2019`, `n = 39` paired), TCGA-GBMLGG (`n = 664`), Gravendeel `GSE16011` (`n = 284`), Freije `GSE4412` (`n = 85` profiles / `74` primary survival), Murat `GSE7696` (`n = 80`), anti-PD-1 rGBM `GSE121810` (`n = 29`)
- **In-house 7-color TMA mIF (`72` graded patients) & iTRAQ proteomics (`n = 15`)**: Processed patient-level and spatial audit tables are included in `data/processed_audit_tables/Supplementary_Tables_S1_to_S8.xlsx`. Raw whole-slide OME-TIFF images and raw MS spectra are available from the corresponding author (`yjzhan2011@gmail.com`) upon reasonable academic request.

---

## Environment Setup

```bash
python -m venv .venv
source .venv/bin/activate  # or .venv\Scripts\activate on Windows
pip install -r requirements.txt
```

## License

This project is released under the MIT License (see `LICENSE`).
