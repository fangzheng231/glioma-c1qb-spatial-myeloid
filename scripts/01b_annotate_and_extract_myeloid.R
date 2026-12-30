# ==============================================================================
# 01b_annotate_and_extract_myeloid.R (3-Cohort Version: 123,125 cells)
# 根据 03_DotPlot_major_markers_3cohorts.png 写入大群注释并提取纯净髓系子集
# ==============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

OUT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA/results/01_qc_merge"
scRNA <- readRDS(file.path(OUT_DIR, "scRNA_all_integrated.rds"))

cat("Cluster counts:\n")
print(table(scRNA$seurat_clusters))

cluster_to_celltype <- c(
  "0"  = "Myeloid",
  "1"  = "Glioma",
  "2"  = "Myeloid",
  "3"  = "Glioma",
  "4"  = "Glioma",
  "5"  = "Myeloid",
  "6"  = "T/NK",
  "7"  = "Myeloid",
  "8"  = "Endothelial",
  "9"  = "Pericyte/SMC",
  "10" = "Oligodendrocyte",
  "11" = "Glioma",
  "12" = "Glioma",
  "13" = "Myeloid_Endo_mix",
  "14" = "Glioma"
)

scRNA$celltype <- unname(cluster_to_celltype[as.character(scRNA$seurat_clusters)])
stopifnot(!any(is.na(scRNA$celltype)))

scRNA$Condition <- factor(scRNA$Condition, levels = c("Normal", "LGG", "ndGBM", "rGBM"))
cat("\nAnnotated Celltype x Condition (3 cohorts, n = 123,125):\n")
print(table(scRNA$celltype, scRNA$Condition))

saveRDS(scRNA, file.path(OUT_DIR, "scRNA_all_annotated.rds"), compress = FALSE)

# 提取纯净 Myeloid 子集（clusters 0, 2, 5, 7；排除少量内皮混杂 cluster 13）
myeloid <- subset(scRNA, subset = celltype == "Myeloid")
cat(sprintf("\nExtracted 3-Cohort Myeloid subset: %d genes x %d cells\n", nrow(myeloid), ncol(myeloid)))
print(table(myeloid$Dataset, myeloid$Condition))
saveRDS(myeloid, file.path(OUT_DIR, "scRNA_myeloid_raw.rds"), compress = FALSE)
message("[完成] 已保存三队列 scRNA_all_annotated.rds 与 scRNA_myeloid_raw.rds")
