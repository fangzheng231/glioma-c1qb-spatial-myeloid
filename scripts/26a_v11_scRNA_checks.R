#!/usr/bin/env Rscript
# 26a_v11_scRNA_checks.R
# V11 Single-Cell Final Checks:
#  1. Raw UMI counts share of HAVCR2 across lineages (All clean + GBM combined + ndGBM + rGBM + donor median/IQR)
#  2. Overlap-excluded correlations with curated complement/scavenger signatures (single-cell & donor level)
#  3. Complete scRNA donor-level matrix across ALL 10 signatures (C1QB, C1Q_3g, Comp_4g, CD163_SPP1, TAM_7, TAM_10, NoC1Q_9g, TAM_12g, MP1, MP3, Curated_Comp, Curated_Scav) vs MES1 & MES2 (raw & Pan-Myeloid adjusted, with BH-FDR)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

BASE_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
OUT_DIR  <- file.path(BASE_DIR, "results/13_peer_review_audit")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1/3] Loading scRNA objects ===\n")
seu_all  <- readRDS(file.path(BASE_DIR, "results/01_qc_merge/scRNA_all_annotated.rds"))
seu_mye  <- readRDS(file.path(BASE_DIR, "results/02_myeloid/myeloid_processed.rds"))
full_don <- read.csv(file.path(OUT_DIR, "Audit3_Donor_Complete_Pseudobulk_Neftel.csv"))
nmf_top  <- read.csv(file.path(BASE_DIR, "results/09_nmf_tf_dex/NMF_program_top_genes.csv"))

ct_col <- if ("celltype" %in% colnames(seu_all@meta.data)) "celltype" else "major_celltype"
seu_clean <- subset(seu_all, cells = colnames(seu_all)[seu_all@meta.data[[ct_col]] != "Myeloid_Endo_mix"])

# --- 1. Raw UMI Counts HAVCR2 Cellular Origin ---
cat("\n=== [2/3] Raw UMI Counts HAVCR2 Origin ===\n")
hav_umi <- FetchData(seu_clean, vars = c(ct_col, "Sample", "Condition", "HAVCR2"), layer = "counts")
colnames(hav_umi)[1] <- "Lineage"
hav_umi$Stage <- as.character(hav_umi$Condition)

calc_umi_share <- function(df, label) {
  tot <- sum(df$HAVCR2)
  df %>%
    group_by(Lineage) %>%
    summarise(Stratum = label, n_cells = n(), UMI_sum = sum(HAVCR2),
              UMI_share_pct = if (tot > 0) 100 * sum(HAVCR2) / tot else NA_real_, .groups = "drop")
}

umi_list <- list(
  calc_umi_share(hav_umi, "All_Clean"),
  calc_umi_share(hav_umi %>% filter(grepl("GBM", Stage, ignore.case = TRUE)), "GBM_Combined"),
  calc_umi_share(hav_umi %>% filter(Stage == "ndGBM"), "ndGBM"),
  calc_umi_share(hav_umi %>% filter(Stage == "rGBM"), "rGBM"),
  calc_umi_share(hav_umi %>% filter(Stage == "LGG"), "LGG"),
  calc_umi_share(hav_umi %>% filter(Stage == "Normal"), "Normal")
)
umi_tbl <- bind_rows(umi_list)
write.csv(umi_tbl, file.path(OUT_DIR, "V11_HAVCR2_RawUMI_Stratified.csv"), row.names = FALSE)
print(as.data.frame(umi_tbl %>% filter(Lineage %in% c("Myeloid", "T/NK"))), row.names = FALSE)

gbm_umi_don <- hav_umi %>%
  filter(grepl("GBM", Stage, ignore.case = TRUE)) %>%
  group_by(Sample) %>%
  summarise(tot = sum(HAVCR2), mye = sum(HAVCR2[Lineage == "Myeloid"]),
            mye_umi_pct = ifelse(tot > 0, 100 * mye / tot, NA_real_), .groups = "drop")
cat(sprintf("GBM donor-level (n=%d) RAW UMI Myeloid HAVCR2 share: median=%.2f%% (IQR=%.2f%%-%.2f%%)\n",
            nrow(gbm_umi_don),
            median(gbm_umi_don$mye_umi_pct, na.rm = TRUE),
            quantile(gbm_umi_don$mye_umi_pct, 0.25, na.rm = TRUE),
            quantile(gbm_umi_don$mye_umi_pct, 0.75, na.rm = TRUE)))

# --- 2 & 3. Overlap-Excluded Reference Correlations + Full Donor Matrix ---
cat("\n=== [3/3] Overlap-Excluded Reference Correlations & Full Donor Signature Matrix ===\n")
parse_g <- function(s) trimws(unlist(strsplit(as.character(s), ",")))
mp1_g <- parse_g(nmf_top$top15_genes[nmf_top$program == "MP1_Complement_APC"])
mp3_g <- parse_g(nmf_top$top15_genes[nmf_top$program == "MP3_Complement_APC_2"])

gene_sets <- list(
  C1QB          = c("C1QB"),
  C1Q_3g        = c("C1QA", "C1QB", "C1QC"),
  Comp_4g       = c("C1QA", "C1QB", "C1QC", "C3"),
  CD163_SPP1    = c("CD163", "SPP1"),
  TAM_7         = c("C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  TAM_10        = c("C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  NoC1Q_9g      = c("C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  TAM_12g       = c("C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  MP1           = mp1_g,
  MP3           = mp3_g,
  Curated_Comp  = c("C1QA", "C1QB", "C1QC", "C3", "CD163", "VSIG4", "MS4A4A", "MS4A6A", "STAB1", "FOLR2", "MRC1", "APOE", "TREM2", "SLCO2B1", "GPR34", "F13A1", "CD14", "RNASE1", "SELENOP", "MAF"),
  Curated_Scav  = c("CD163", "MRC1", "MSR1", "GPNMB", "SPP1", "CTSB", "CTSL", "CTSD", "LGALS3", "FABP5", "LIPA", "TREM2", "APOE", "APOC1", "LPL", "FTL", "FTH1", "HMOX1", "CD68", "MERTK"),
  Pan_Myeloid   = c("AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM")
)

all_g <- intersect(unique(unlist(gene_sets)), rownames(seu_mye))
mye_mat <- FetchData(seu_mye, vars = c("Sample", all_g))

score_vec <- function(df, gs) {
  gs2 <- intersect(gs, colnames(df))
  rowMeans(df[, gs2, drop = FALSE])
}

# Overlap-excluded single-cell & donor correlations with Curated_Comp & Curated_Scav
ov_rows <- list()
for (sig in c("MP1", "MP3", "Comp_4g", "NoC1Q_9g", "TAM_12g", "TAM_7", "CD163_SPP1")) {
  for (ref in c("Curated_Comp", "Curated_Scav")) {
    gs_sig <- gene_sets[[sig]]
    gs_ref_no_ov <- setdiff(gene_sets[[ref]], gs_sig)
    s_sig <- score_vec(mye_mat, gs_sig)
    s_ref <- score_vec(mye_mat, gs_ref_no_ov)
    r_sc <- cor(s_sig, s_ref, method = "spearman")
    tmp_d <- data.frame(Sample = mye_mat$Sample, x = s_sig, y = s_ref) %>%
      group_by(Sample) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
    ct_d <- suppressWarnings(cor.test(tmp_d$x, tmp_d$y, method = "spearman"))
    ov_rows[[length(ov_rows) + 1]] <- data.frame(
      Signature = sig, Reference = ref,
      n_shared = length(intersect(gs_sig, gene_sets[[ref]])),
      n_ref_unique = length(gs_ref_no_ov),
      sc_r_noOverlap = r_sc,
      donor_n = nrow(tmp_d), donor_r_noOverlap = unname(ct_d$estimate), donor_p = ct_d$p.value
    )
  }
}
ov_df <- bind_rows(ov_rows)
write.csv(ov_df, file.path(OUT_DIR, "V11_OverlapExcluded_Reference_Corrs.csv"), row.names = FALSE)
print(ov_df, row.names = FALSE)

# Full donor-level matrix across all signatures (raw & Pan-Myeloid adjusted)
sc_df <- data.frame(Sample = mye_mat$Sample)
for (nm in names(gene_sets)) sc_df[[nm]] <- score_vec(mye_mat, gene_sets[[nm]])
don_sc <- sc_df %>% group_by(Sample) %>% summarise(across(all_of(names(gene_sets)), mean), .groups = "drop")
don_m  <- inner_join(full_don, don_sc, by = "Sample")

partial_sp1 <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z)
  r <- cor(resid(lm(rx ~ rz)), resid(lm(ry ~ rz)))
  df <- length(x) - 3
  p <- 2 * (1 - pt(abs(r * sqrt(df / max(1 - r^2, 1e-12))), df = df))
  c(r = r, p = p)
}

don_rows <- list()
for (nm in setdiff(names(gene_sets), "Pan_Myeloid")) {
  for (st in c("mean_MES1", "mean_MES2")) {
    ct <- suppressWarnings(cor.test(don_m[[nm]], don_m[[st]], method = "spearman"))
    pc <- partial_sp1(don_m[[nm]], don_m[[st]], don_m$Pan_Myeloid)
    don_rows[[length(don_rows) + 1]] <- data.frame(
      Cohort = "scRNA_Donor_PB", Signature = nm, State = st, n = nrow(don_m),
      Raw_r = unname(ct$estimate), Raw_p = ct$p.value,
      Adj_r = unname(pc["r"]), Adj_p = unname(pc["p"])
    )
  }
}
don_tbl <- bind_rows(don_rows) %>%
  group_by(State) %>%
  mutate(Adj_FDR = p.adjust(Adj_p, method = "BH")) %>%
  ungroup()
write.csv(don_tbl, file.path(OUT_DIR, "V11_scRNA_Donor_Full_Matrix.csv"), row.names = FALSE)
print(as.data.frame(don_tbl %>% filter(State == "mean_MES2")), row.names = FALSE)
cat("DONE 26a_v11_scRNA_checks.R!\n")
