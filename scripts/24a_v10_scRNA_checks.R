#!/usr/bin/env Rscript
# 24a_v10_scRNA_checks.R
# V10 Final Scientific Checks (Single-Cell):
#  1. HAVCR2 cellular origin stratified by Normal / LGG / ndGBM / rGBM / GBM-combined + donor-level share
#  2. Direct quantitative comparison of MP1, MP3, Comp_4g, TAM_12g, NoC1Q_9g with Miller et al. Nature 2025 programs
#  3. Donor-level coupling of NMF MP1 & MP3 (and multi-signatures) with MES1/MES2 (raw & Pan-Myeloid adjusted)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

BASE_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
OUT_DIR  <- file.path(BASE_DIR, "results/13_peer_review_audit")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1/3] Loading scRNA objects & metadata ===\n")
seu_all <- readRDS(file.path(BASE_DIR, "results/01_qc_merge/scRNA_all_annotated.rds"))
seu_mye <- readRDS(file.path(BASE_DIR, "results/02_myeloid/myeloid_processed.rds"))
full_don <- read.csv(file.path(OUT_DIR, "Audit3_Donor_Complete_Pseudobulk_Neftel.csv"))
nmf_top  <- read.csv(file.path(BASE_DIR, "results/09_nmf_tf_dex/NMF_program_top_genes.csv"))

ct_col <- if ("celltype" %in% colnames(seu_all@meta.data)) "celltype" else "major_celltype"
seu_clean <- subset(seu_all, cells = colnames(seu_all)[seu_all@meta.data[[ct_col]] != "Myeloid_Endo_mix"])

# --- CHECK 1: Stratified HAVCR2 Lineage Share (GBM-only, ndGBM, rGBM, LGG, Normal) ---
cat("\n=== [2/3] Stratified HAVCR2 Cellular Origin (log1p expression sum share) ===\n")
hav_df <- FetchData(seu_clean, vars = c(ct_col, "Sample", "Condition", "HAVCR2"))
colnames(hav_df)[1] <- "Lineage"

# Standardize Condition labels
hav_df$Stage <- as.character(hav_df$Condition)
cat("Unique Condition labels:", paste(unique(hav_df$Stage), collapse = ", "), "\n")

calc_share <- function(df, label) {
  tot <- sum(df$HAVCR2)
  df %>%
    group_by(Lineage) %>%
    summarise(
      Stratum = label,
      n_cells = n(),
      HAVCR2_pct_pos = 100 * mean(HAVCR2 > 0),
      HAVCR2_sum_share_pct = if (tot > 0) 100 * sum(HAVCR2) / tot else NA_real_,
      .groups = "drop"
    )
}

strata_list <- list(calc_share(hav_df, "All_Clean"))
for (st in unique(hav_df$Stage)) {
  strata_list[[length(strata_list) + 1]] <- calc_share(hav_df %>% filter(Stage == st), st)
}
# Combined GBM (any condition containing GBM)
gbm_df <- hav_df %>% filter(grepl("GBM", Stage, ignore.case = TRUE))
if (nrow(gbm_df) > 0) {
  strata_list[[length(strata_list) + 1]] <- calc_share(gbm_df, "GBM_Combined")
}
hav_strata <- bind_rows(strata_list)
write.csv(hav_strata, file.path(OUT_DIR, "V10_HAVCR2_Lineage_Stratified.csv"), row.names = FALSE)
print(as.data.frame(hav_strata %>% filter(Lineage %in% c("Myeloid", "T/NK"))), row.names = FALSE)

# Patient-level HAVCR2 myeloid share across GBM donors
gbm_donor_share <- gbm_df %>%
  group_by(Sample) %>%
  summarise(
    n_cells = n(),
    tot_hav = sum(HAVCR2),
    mye_hav = sum(HAVCR2[Lineage == "Myeloid"]),
    tnk_hav = sum(HAVCR2[Lineage == "T/NK"]),
    mye_share_pct = ifelse(tot_hav > 0, 100 * mye_hav / tot_hav, NA_real_),
    tnk_share_pct = ifelse(tot_hav > 0, 100 * tnk_hav / tot_hav, NA_real_),
    .groups = "drop"
  )
write.csv(gbm_donor_share, file.path(OUT_DIR, "V10_HAVCR2_GBM_Donor_Shares.csv"), row.names = FALSE)
cat(sprintf("GBM donor-level (n=%d) Myeloid HAVCR2 share: median=%.2f%% (IQR=%.2f%%-%.2f%%)\n",
            nrow(gbm_donor_share),
            median(gbm_donor_share$mye_share_pct, na.rm = TRUE),
            quantile(gbm_donor_share$mye_share_pct, 0.25, na.rm = TRUE),
            quantile(gbm_donor_share$mye_share_pct, 0.75, na.rm = TRUE)))

# --- CHECK 2 & 3: Miller Nature 2025 Comparison + MP1/MP3 Donor Coupling ---
cat("\n=== [3/3] Miller Nature 2025 Comparison & MP1/MP3 Donor Coupling ===\n")
parse_genes <- function(s) trimws(unlist(strsplit(as.character(s), ",")))

mp1_g <- parse_genes(nmf_top$top15_genes[nmf_top$program == "MP1_Complement_APC"])
mp3_g <- parse_genes(nmf_top$top15_genes[nmf_top$program == "MP3_Complement_APC_2"])

# Reference gene sets (Miller et al. Nature 2025 Complement & Scavenger Immunosuppressive programs)
gene_sets <- list(
  MP1_Complement_APC   = mp1_g,
  MP3_Complement_APC_2 = mp3_g,
  C1Q_3g               = c("C1QA", "C1QB", "C1QC"),
  Comp_4g              = c("C1QA", "C1QB", "C1QC", "C3"),
  TAM_12g              = c("C1QA", "C1QB", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  NoC1Q_9g             = c("C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"),
  Miller_Complement    = c("C1QA", "C1QB", "C1QC", "C3", "CD163", "VSIG4", "MS4A4A", "MS4A6A", "STAB1", "FOLR2", "MRC1", "APOE", "TREM2", "SLCO2B1", "GPR34", "F13A1", "CD14", "RNASE1", "SELENOP", "MAF"),
  Miller_Scavenger     = c("CD163", "MRC1", "MSR1", "GPNMB", "SPP1", "CTSB", "CTSL", "CTSD", "LGALS3", "FABP5", "LIPA", "TREM2", "APOE", "APOC1", "LPL", "FTL", "FTH1", "HMOX1", "CD68", "MERTK"),
  Pan_Myeloid          = c("AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM")
)

# Jaccard similarity matrix against Miller programs
jac_rows <- list()
for (nm in c("MP1_Complement_APC", "MP3_Complement_APC_2", "C1Q_3g", "Comp_4g", "TAM_12g", "NoC1Q_9g")) {
  for (ref in c("Miller_Complement", "Miller_Scavenger")) {
    a <- gene_sets[[nm]]; b <- gene_sets[[ref]]
    inter <- intersect(a, b)
    jac <- length(inter) / length(union(a, b))
    jac_rows[[length(jac_rows) + 1]] <- data.frame(
      Signature = nm, Reference = ref,
      n_sig = length(a), n_ref = length(b), n_overlap = length(inter),
      jaccard = jac, overlap_genes = paste(inter, collapse = ",")
    )
  }
}
jac_df <- bind_rows(jac_rows)
write.csv(jac_df, file.path(OUT_DIR, "V10_Miller2025_Jaccard_Overlap.csv"), row.names = FALSE)
print(jac_df[, c("Signature", "Reference", "n_overlap", "jaccard", "overlap_genes")], row.names = FALSE)

# Fetch all genes in myeloid object (59,103 cells) and compute mean log-normalized program scores
all_g <- intersect(unique(unlist(gene_sets)), rownames(seu_mye))
mye_mat <- FetchData(seu_mye, vars = c("Sample", "Condition", all_g))

sc_scores <- data.frame(Sample = mye_mat$Sample, Condition = mye_mat$Condition)
for (nm in names(gene_sets)) {
  gs <- intersect(gene_sets[[nm]], colnames(mye_mat))
  sc_scores[[nm]] <- rowMeans(mye_mat[, gs, drop = FALSE])
}

# Single-cell Spearman correlations (n=59,103 cells) with Miller programs
sc_cor_rows <- list()
for (nm in c("MP1_Complement_APC", "MP3_Complement_APC_2", "C1Q_3g", "Comp_4g", "TAM_12g", "NoC1Q_9g")) {
  r_mc <- cor(sc_scores[[nm]], sc_scores$Miller_Complement, method = "spearman")
  r_ms <- cor(sc_scores[[nm]], sc_scores$Miller_Scavenger, method = "spearman")
  r_pm <- cor(sc_scores[[nm]], sc_scores$Pan_Myeloid, method = "spearman")
  sc_cor_rows[[length(sc_cor_rows) + 1]] <- data.frame(
    Signature = nm, n_cells = nrow(sc_scores),
    r_Miller_Complement = r_mc, r_Miller_Scavenger = r_ms, r_Pan_Myeloid = r_pm
  )
}
sc_cor_df <- bind_rows(sc_cor_rows)
write.csv(sc_cor_df, file.path(OUT_DIR, "V10_Miller2025_scRNA_Correlations.csv"), row.names = FALSE)
print(sc_cor_df, row.names = FALSE)

# Donor-level pseudobulk coupling of MP1, MP3, C1Q_3g, Comp_4g, TAM_12g, NoC1Q_9g, Miller_Complement with MES1/MES2
don_prog <- sc_scores %>%
  group_by(Sample) %>%
  summarise(across(all_of(names(gene_sets)), mean), .groups = "drop")

don_all <- inner_join(full_don, don_prog, by = "Sample")
write.csv(don_all, file.path(OUT_DIR, "V10_Donor_All_Programs_Neftel.csv"), row.names = FALSE)

partial_spearman_1cov <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z)
  ex <- resid(lm(rx ~ rz)); ey <- resid(lm(ry ~ rz))
  r <- cor(ex, ey)
  df <- length(x) - 3
  t_val <- r * sqrt(df / max(1 - r^2, 1e-12))
  p_val <- 2 * (1 - pt(abs(t_val), df = df))
  c(r = r, p = p_val)
}

don_cor_rows <- list()
for (nm in c("MP1_Complement_APC", "MP3_Complement_APC_2", "C1Q_3g", "Comp_4g", "TAM_12g", "NoC1Q_9g", "Miller_Complement", "Miller_Scavenger")) {
  for (st in c("mean_MES1", "mean_MES2", "frac_MES")) {
    ct <- suppressWarnings(cor.test(don_all[[nm]], don_all[[st]], method = "spearman"))
    pc <- partial_spearman_1cov(don_all[[nm]], don_all[[st]], don_all$Pan_Myeloid)
    don_cor_rows[[length(don_cor_rows) + 1]] <- data.frame(
      Program = nm, State = st, n_donors = nrow(don_all),
      raw_r = unname(ct$estimate), raw_p = ct$p.value,
      adj_PanMye_r = unname(pc["r"]), adj_PanMye_p = unname(pc["p"])
    )
  }
}
don_cor_df <- bind_rows(don_cor_rows)
write.csv(don_cor_df, file.path(OUT_DIR, "V10_Donor_MP1_MP3_Neftel_Coupling.csv"), row.names = FALSE)
print(as.data.frame(don_cor_df %>% filter(State %in% c("mean_MES1", "mean_MES2"))), row.names = FALSE)
cat("DONE 24a_v10_scRNA_checks.R!\n")
