#!/usr/bin/env Rscript
# 35a_explore_nguyen2026_origins_scRNA.R
# Fast exploratory check inspired by Nguyen et al. (Cancer Immunol Res 2026):
#  1. MG-origin (P2RY12/TMEM119/SALL1/GPR34/CX3CR1) vs Mo/THBS1+ MDSC-origin (THBS1/VCAN/FCN1/S100A8/S100A9)
#     and ISG15+ TAM (ISG15/IFIT1/IFIT2/IFIT3/MX1/CXCL10) across our 14 myeloid subclusters (59,103 cells)
#  2. Origin composition of C1QB_high myeloid cells across Normal -> LGG -> ndGBM -> rGBM

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

BASE_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
OUT_DIR  <- file.path(BASE_DIR, "results/13_peer_review_audit")

seu_mye <- readRDS(file.path(BASE_DIR, "results/02_myeloid/myeloid_processed.rds"))
sub_col <- if ("myeloid_subtype" %in% colnames(seu_mye@meta.data)) "myeloid_subtype" else "seurat_clusters"

genes_need <- intersect(c(
  "P2RY12", "TMEM119", "SALL1", "GPR34", "CX3CR1",
  "THBS1", "VCAN", "FCN1", "S100A8", "S100A9",
  "C1QA", "C1QB", "C1QC", "SPP1", "CD163", "GPNMB",
  "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "CXCL10"
), rownames(seu_mye))

df <- FetchData(seu_mye, vars = c(sub_col, "Condition", "Sample", genes_need))
colnames(df)[1] <- "Subtype"

smean <- function(d, gs) {
  gs2 <- intersect(gs, colnames(d))
  if (length(gs2) == 0) return(rep(NA_real_, nrow(d)))
  rowMeans(d[, gs2, drop = FALSE])
}

df$MG_Origin    <- smean(df, c("P2RY12", "TMEM119", "SALL1", "GPR34", "CX3CR1"))
df$Mo_MDSC_Orig <- smean(df, c("THBS1", "VCAN", "FCN1", "S100A8", "S100A9"))
df$C1Q_Score    <- smean(df, c("C1QA", "C1QB", "C1QC"))
df$SPP1_CD163   <- smean(df, c("SPP1", "CD163"))
df$ISG15_TAM    <- smean(df, c("ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "CXCL10"))
df$THBS1_expr   <- if ("THBS1" %in% colnames(df)) df$THBS1 else NA_real_

# Standardize origin scores to classify each cell as MG-skewed vs Mo/MDSC-skewed
df$Origin_Axis <- scale(df$Mo_MDSC_Orig)[,1] - scale(df$MG_Origin)[,1]
df$Origin_Class <- ifelse(df$Origin_Axis > 0, "Mo_MDSC_Origin", "MG_Resident_Origin")
df$C1QB_high <- df$C1QB > median(df$C1QB)

cat("=== [1/2] Nguyen 2026 Multi-Origin Scores Across Our 14 Myeloid Subclusters (n=59,103) ===\n")
sub_sum <- df %>%
  group_by(Subtype) %>%
  summarise(
    n = n(),
    MG_Orig = mean(MG_Origin),
    Mo_MDSC = mean(Mo_MDSC_Orig),
    THBS1 = mean(THBS1_expr, na.rm = TRUE),
    C1Q = mean(C1Q_Score),
    SPP1_CD163 = mean(SPP1_CD163),
    ISG15 = mean(ISG15_TAM),
    Pct_Mo_Origin = 100 * mean(Origin_Class == "Mo_MDSC_Origin"),
    .groups = "drop"
  ) %>%
  arrange(desc(Pct_Mo_Origin))
print(as.data.frame(sub_sum), row.names = FALSE, digits = 3)
write.csv(sub_sum, file.path(OUT_DIR, "Explore_Nguyen2026_14Subtypes_Origins.csv"), row.names = FALSE)

cat("\n=== [2/2] Origin Shift of C1QB_high Myeloid Cells Across Disease Stages ===\n")
st_sum <- df %>%
  filter(C1QB_high) %>%
  group_by(Condition) %>%
  summarise(
    n_C1QB_high = n(),
    Pct_MG_Resident = 100 * mean(Origin_Class == "MG_Resident_Origin"),
    Pct_Mo_MDSC     = 100 * mean(Origin_Class == "Mo_MDSC_Origin"),
    Mean_SPP1_CD163 = mean(SPP1_CD163),
    Mean_THBS1      = mean(THBS1_expr, na.rm = TRUE),
    Mean_ISG15      = mean(ISG15_TAM),
    .groups = "drop"
  )
print(as.data.frame(st_sum), row.names = FALSE, digits = 3)
write.csv(st_sum, file.path(OUT_DIR, "Explore_Nguyen2026_C1QBhigh_OriginByStage.csv"), row.names = FALSE)
cat("DONE 35a!\n")
