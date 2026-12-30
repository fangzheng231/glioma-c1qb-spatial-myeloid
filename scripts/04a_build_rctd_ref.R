# ==============================================================================
# 04a_build_rctd_ref.R
# 构建用于 Visium 空间反卷积 (RCTD) 的三队列单细胞参考对象
# 将大群 (Glioma, T/NK, Oligodendrocyte, Endothelial, Pericyte/SMC) 与
# 髓系核心亚群整合，每类细胞上限 500 个（总计 ~7,000 细胞，RCTD 速度快且零爆内存）
# ==============================================================================

rm(list = ls())
gc()

PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
IN_ALL      <- file.path(PROJECT_DIR, "results", "01_qc_merge", "scRNA_all_annotated.rds")
IN_MYE      <- file.path(PROJECT_DIR, "results", "02_myeloid", "myeloid_processed.rds")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "04_spatial")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(Matrix)
})

sc_all <- readRDS(IN_ALL)
sc_mye <- readRDS(IN_MYE)

# 非髓系大群（排除 Myeloid 与少量混杂 Myeloid_Endo_mix）
sc_other <- subset(sc_all, subset = !(celltype %in% c("Myeloid", "Myeloid_Endo_mix")))
sc_other$rctd_type <- gsub("[/ -]", "_", as.character(sc_other$celltype))

# 髓系聚焦合并为生物学最清晰、空间反卷积可分辨的 7 个核心状态（避免过细导致 RCTD 共线性）
mye_to_rctd <- c(
  "Mg_P2RY12"        = "Mg_Homeostatic",
  "Mg_Homeostatic_1" = "Mg_Homeostatic",
  "Mg_Homeostatic_2" = "Mg_Homeostatic",
  "Mg_C1QB_LGG"      = "Mg_C1QB_LGG",
  "TAM_C1QB_Trans"   = "TAM_C1QB_CD163",
  "TAM_CD14_CX3CR1"  = "TAM_C1QB_CD163",
  "TAM_C1QB_CD163"   = "TAM_C1QB_CD163",
  "TAM_C1QB_TREM2"   = "TAM_C1QB_CD163",
  "TAM_C1QB_APOE"    = "TAM_C1QB_CD163",
  "TAM_APOE_Mix"     = "TAM_C1QB_CD163",
  "TAM_C1QB_SPP1"    = "TAM_C1QB_SPP1",
  "TAM_C1QB_MKI67"   = "TAM_C1QB_MKI67",
  "Mono_VCAN_VEGFA"  = "Mono_VCAN_VEGFA",
  "Neu_FCGR3B"       = "Neu_FCGR3B"
)
sc_mye$rctd_type <- unname(mye_to_rctd[as.character(sc_mye$cell_subtypes)])
stopifnot(!any(is.na(sc_mye$rctd_type)))

# 合并并每类抽样 <= 500 细胞
set.seed(123)
sample_cells_by_group <- function(obj, col, n_max = 500) {
  md <- obj@meta.data %>% rownames_to_column("bc")
  keep_bc <- md %>%
    group_by(.data[[col]]) %>%
    slice_sample(n = n_max, replace = FALSE) %>%
    pull(bc)
  subset(obj, cells = keep_bc)
}

sc_other_sub <- sample_cells_by_group(sc_other, "rctd_type", 500)
sc_mye_sub   <- sample_cells_by_group(sc_mye, "rctd_type", 500)
rm(sc_all, sc_mye, sc_other); gc()

sc_ref <- merge(sc_other_sub, y = sc_mye_sub)
if (inherits(sc_ref[["RNA"]], "Assay5")) {
  sc_ref[["RNA"]] <- JoinLayers(sc_ref[["RNA"]])
}
cat("RCTD 参考数据集细胞数分布:\n")
print(table(sc_ref$rctd_type))

saveRDS(sc_ref, file.path(OUT_DIR, "sc_ref_for_RCTD.rds"), compress = FALSE)
message("[完成] 已保存 RCTD 参考对象: ", file.path(OUT_DIR, "sc_ref_for_RCTD.rds"))
