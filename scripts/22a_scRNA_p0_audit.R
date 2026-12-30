#!/usr/bin/env Rscript
# 22a_scRNA_p0_audit.R
# Peer-review P0 Single-Cell Audit:
#  1. HAVCR2 (TIM-3) expression across all 6 clean lineages (Myeloid vs T/NK vs Glioma)
#  2. Pure CD8+ T-cell intrinsic exhaustion (excluding HAVCR2) vs donor C1QB+ TAM
#  3. Within-myeloid patient-level pseudobulk C1QB/Complement vs malignant MES states
#  4. Complete 5-state Neftel donor correlations (MES1, MES2, MES-like, AC, OPC, NPC) with 95% CI & BH-FDR

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

BASE_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
OUT_DIR  <- file.path(BASE_DIR, "results/13_peer_review_audit")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1/4] Loading 123,125-cell global atlas & 59,103-cell myeloid object ===\n")
seu_all <- readRDS(file.path(BASE_DIR, "results/01_qc_merge/scRNA_all_annotated.rds"))
seu_mye <- readRDS(file.path(BASE_DIR, "results/02_myeloid/myeloid_processed.rds"))
don_df  <- read.csv(file.path(BASE_DIR, "results/08_neftel_malignant/Donor_C1QB_TAM_vs_Neftel_coupling.csv"))
mal_df  <- read.csv(file.path(BASE_DIR, "results/08_neftel_malignant/Malignant_Neftel_states.csv"))

# Filter out 534 Myeloid_Endo_mix doublets
ct_col <- if ("celltype" %in% colnames(seu_all@meta.data)) "celltype" else "major_celltype"
seu_clean <- subset(seu_all, cells = colnames(seu_all)[seu_all@meta.data[[ct_col]] != "Myeloid_Endo_mix"])
cat("Clean single cells:", ncol(seu_clean), "\n")

# --- AUDIT 1: HAVCR2 (TIM-3) & Checkpoint Expression Across All 6 Clean Lineages ---
cat("\n=== [2/4] Audit 1: HAVCR2 (TIM-3) Cellular Origin Across 6 Lineages ===\n")
chk_genes <- intersect(c("HAVCR2", "C1QB", "LGALS9", "PDCD1", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCL13", "CD8A", "CD3D", "AIF1", "CD68"), rownames(seu_clean))
expr_chk <- FetchData(seu_clean, vars = c(ct_col, "Sample", "Condition", chk_genes))
colnames(expr_chk)[1] <- "Lineage"

hav_summary <- expr_chk %>%
  group_by(Lineage) %>%
  summarise(
    n_cells = n(),
    HAVCR2_pct_pos = 100 * mean(HAVCR2 > 0),
    HAVCR2_mean = mean(HAVCR2),
    HAVCR2_sum_share_pct = 100 * sum(HAVCR2) / sum(expr_chk$HAVCR2),
    C1QB_pct_pos = 100 * mean(C1QB > 0),
    C1QB_mean = mean(C1QB),
    PDCD1_pct_pos = if ("PDCD1" %in% chk_genes) 100 * mean(PDCD1 > 0) else NA_real_,
    LAG3_pct_pos  = if ("LAG3"  %in% chk_genes) 100 * mean(LAG3 > 0) else NA_real_,
    TIGIT_pct_pos = if ("TIGIT" %in% chk_genes) 100 * mean(TIGIT > 0) else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(desc(HAVCR2_sum_share_pct))

print(as.data.frame(hav_summary), row.names = FALSE)
write.csv(hav_summary, file.path(OUT_DIR, "Audit1_HAVCR2_Lineage_Origin.csv"), row.names = FALSE)

# --- AUDIT 2: Pure CD8+ T-Cell Intrinsic Exhaustion (Excluding HAVCR2) ---
cat("\n=== [3/4] Audit 2: Pure CD8+ T-Cell Intrinsic Exhaustion (Excluding HAVCR2) ===\n")
t_cells <- expr_chk %>% filter(Lineage == "T/NK")
cd8_cells <- t_cells %>% filter(CD8A > 0)
cat("Total T/NK cells:", nrow(t_cells), "| CD8A+ T cells:", nrow(cd8_cells), "\n")
exh_genes <- intersect(c("PDCD1", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCL13"), colnames(cd8_cells))
cd8_cells$T_intrinsic_exh <- rowMeans(cd8_cells[, exh_genes, drop = FALSE])
cd8_cells$T_HAVCR2 <- cd8_cells$HAVCR2

cd8_donor <- cd8_cells %>%
  group_by(Sample) %>%
  summarise(
    n_cd8 = n(),
    cd8_exh_noHAVCR2 = mean(T_intrinsic_exh),
    cd8_HAVCR2 = mean(T_HAVCR2),
    cd8_PDCD1 = mean(PDCD1),
    cd8_LAG3  = mean(LAG3),
    cd8_TIGIT = mean(TIGIT),
    .groups = "drop"
  ) %>%
  filter(n_cd8 >= 15)

cd8_merged <- inner_join(don_df, cd8_donor, by = "Sample")
cat("Donors with >=15 CD8+ T cells & paired myeloid/malignant:", nrow(cd8_merged), "\n")
cd8_res <- lapply(c("cd8_exh_noHAVCR2", "cd8_HAVCR2", "cd8_PDCD1", "cd8_LAG3", "cd8_TIGIT"), function(col) {
  ct <- suppressWarnings(cor.test(cd8_merged$frac_C1QB_TAM, cd8_merged[[col]], method = "spearman"))
  data.frame(Metric = col, n_donors = nrow(cd8_merged), spearman_r = unname(ct$estimate), p_value = ct$p.value)
}) %>% bind_rows()
print(cd8_res, row.names = FALSE)
write.csv(cd8_res, file.path(OUT_DIR, "Audit2_CD8_Intrinsic_Exhaustion_vs_C1QB_TAM.csv"), row.names = FALSE)

# --- AUDIT 3: Within-Myeloid Patient-Level Pseudobulk & Complete 5-State Neftel Table ---
cat("\n=== [4/4] Audit 3 & 4: Within-Myeloid Pseudobulk & All 5 Neftel States (95% CI + FDR) ===\n")
# Compute donor mean MES1_raw, MES2_raw, AC_score, OPC_score, NPC_score from mal_df
mal_donor <- mal_df %>%
  group_by(Sample) %>%
  summarise(
    mean_MES1 = mean(MES1_raw, na.rm = TRUE),
    mean_MES2 = mean(MES2_raw, na.rm = TRUE),
    mean_AC   = mean(AC_score, na.rm = TRUE),
    mean_OPC  = mean(OPC_score, na.rm = TRUE),
    mean_NPC  = mean(NPC_score, na.rm = TRUE),
    .groups = "drop"
  )

# Within-myeloid pseudobulk: C1QB, C1Q-removed 9g, and pan-myeloid housekeeping (AIF1, CD68, CSF1R, TYROBP)
mye_genes <- intersect(c("C1QB", "C1QA", "C1QC", "C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB",
                         "AIF1", "CD68", "CSF1R", "TYROBP", "ITGAM"), rownames(seu_mye))
mye_expr <- FetchData(seu_mye, vars = c("Sample", mye_genes))
noC1Q_g  <- intersect(c("C3", "TREM2", "APOE", "CD163", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB"), colnames(mye_expr))
panMye_g <- intersect(c("AIF1", "CD68", "CSF1R", "TYROBP"), colnames(mye_expr))

mye_pb <- mye_expr %>%
  group_by(Sample) %>%
  summarise(
    pb_C1QB = mean(C1QB),
    pb_noC1Q_9g = mean(rowMeans(across(all_of(noC1Q_g)))),
    pb_panMyeloid = mean(rowMeans(across(all_of(panMye_g)))),
    pb_C1QB_norm_panMye = mean(C1QB) - mean(rowMeans(across(all_of(panMye_g)))),
    .groups = "drop"
  )

full_don <- don_df %>%
  inner_join(mal_donor, by = "Sample") %>%
  inner_join(mye_pb, by = "Sample")
write.csv(full_don, file.path(OUT_DIR, "Audit3_Donor_Complete_Pseudobulk_Neftel.csv"), row.names = FALSE)

# Bootstrap 95% CI helper for Spearman r
boot_spearman_ci <- function(x, y, B = 2000) {
  set.seed(42)
  n <- length(x)
  rs <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  })
  quantile(rs, c(0.025, 0.975), na.rm = TRUE)
}

state_cols <- c("mean_MES1", "mean_MES2", "frac_MES", "mean_AC", "mean_OPC", "mean_NPC")
neftel_rows <- list()
for (xcol in c("frac_C1QB_TAM", "pb_C1QB", "pb_noC1Q_9g", "pb_C1QB_norm_panMye")) {
  for (ycol in state_cols) {
    ct <- suppressWarnings(cor.test(full_don[[xcol]], full_don[[ycol]], method = "spearman"))
    ci <- boot_spearman_ci(full_don[[xcol]], full_don[[ycol]])
    neftel_rows[[length(neftel_rows) + 1]] <- data.frame(
      Myeloid_Metric = xcol, Malignant_State = ycol, n_donors = nrow(full_don),
      spearman_r = unname(ct$estimate), ci_lo = unname(ci[1]), ci_hi = unname(ci[2]),
      p_value = ct$p.value
    )
  }
}
neftel_tbl <- bind_rows(neftel_rows) %>%
  group_by(Myeloid_Metric) %>%
  mutate(fdr_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup()

print(as.data.frame(neftel_tbl %>% filter(Myeloid_Metric %in% c("frac_C1QB_TAM", "pb_C1QB_norm_panMye"))), row.names = FALSE)
write.csv(neftel_tbl, file.path(OUT_DIR, "Audit4_All_5_Neftel_States_Donor_Coupling_FDR.csv"), row.names = FALSE)
cat("DONE 22a_scRNA_p0_audit.R!\n")
