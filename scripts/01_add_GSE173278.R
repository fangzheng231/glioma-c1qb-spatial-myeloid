# ==============================================================================
# 01_add_GSE173278.R
# 增量读取 GSE173278 原发 GBM 组织 (source == "tis", 10 位患者)，
# 执行同样严格 QC + DoubletFinder，并与已缓存的 GSE162631(8例) + GSE182109(14例)
# 合并为三队列 (32 样本) 统一 Harmony 整合图谱
# ==============================================================================

rm(list = ls())
gc()

PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
G173_DIR    <- file.path(PROJECT_DIR, "data", "sc", "GSE173278")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "01_qc_merge")
TMP_DIR     <- file.path(OUT_DIR, "tmp_per_sample")
dir.create(TMP_DIR, recursive = TRUE, showWarnings = FALSE)

options(future.globals.maxSize = 8 * 1024^3)

QC_MIN_FEATURES      <- 500
QC_MAX_FEATURES      <- 6000
QC_MAX_MT            <- 15
QC_MAX_HB            <- 5
MAX_CELLS_PER_SAMPLE <- 5000

estimate_doublet_rate <- function(n_cells) {
  if (n_cells < 1500) return(0.025)
  if (n_cells < 3000) return(0.04)
  if (n_cells < 6000) return(0.06)
  if (n_cells < 8000) return(0.08)
  return(0.09)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(tidyverse)
  library(data.table)
  library(harmony)
  library(DoubletFinder)
  library(patchwork)
})

# ---------- 1. 读取 GSE173278 并仅保留 source == "tis" ----------
meta <- fread(file.path(G173_DIR, "metadata.csv.gz"), data.table = FALSE)
barcodes <- readLines(gzfile(file.path(G173_DIR, "barcodes.tsv.gz")))
features <- fread(file.path(G173_DIR, "features.tsv.gz"), header = FALSE, data.table = FALSE)

message(sprintf("GSE173278 metadata=%d rows, barcodes=%d, features=%d",
                nrow(meta), length(barcodes), nrow(features)))
stopifnot(nrow(meta) == length(barcodes))

tis_idx <- which(meta$source == "tis")
message(sprintf("筛选原发肿瘤组织 (source == 'tis'): %d / %d 细胞", length(tis_idx), nrow(meta)))

# 检查是否 10 位患者都已缓存，若是则跳过读 745 MB MTX
patients <- sort(unique(meta$patient[tis_idx]))
expected_rds <- file.path(TMP_DIR, paste0("GSE173278__", patients, ".rds"))

if (!all(file.exists(expected_rds))) {
  message(">>> 读取 GSE173278 稀疏矩阵 (约 20-40 秒)...")
  mat <- readMM(gzfile(file.path(G173_DIR, "GSE173278_scRNAseq_all_cells_counts_matrix.mtx.gz")))
  mat <- as(mat, "CsparseMatrix")

  # 判断行列方向（基因 × 细胞）
  if (nrow(mat) == length(barcodes) && ncol(mat) == nrow(features)) {
    mat <- Matrix::t(mat)
  }
  stopifnot(nrow(mat) == nrow(features), ncol(mat) == length(barcodes))

  # 仅保留 tis 列，立即释放 60% 内存
  mat <- mat[, tis_idx, drop = FALSE]
  meta_tis <- meta[tis_idx, , drop = FALSE]
  bc_tis   <- barcodes[tis_idx]

  # 处理基因符号并去重
  gene_sym <- make.unique(as.character(features[[2]]))
  rownames(mat) <- gene_sym
  colnames(mat) <- make.unique(paste0("GSE173278_", meta_tis$sample, "_", bc_tis))
  rm(barcodes, features, meta); gc()

  # 按患者逐例 QC + DoubletFinder
  for (pat in patients) {
    out_rds <- file.path(TMP_DIR, paste0("GSE173278__", pat, ".rds"))
    if (file.exists(out_rds)) {
      message("[跳过已完成] ", out_rds)
      next
    }
    p_cols <- which(meta_tis$patient == pat)
    message(sprintf("\n>>> 处理样本: GSE173278 / %s (raw=%d)", pat, length(p_cols)))
    seu <- CreateSeuratObject(
      counts       = mat[, p_cols, drop = FALSE],
      project      = paste0("GSE173278_", pat),
      min.cells    = 3,
      min.features = 200
    )
    seu$Dataset   <- "GSE173278"
    seu$Sample    <- paste0("GSE173278_", pat)
    seu$Condition <- "ndGBM"

    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
    hb_genes <- intersect(
      c("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ"),
      rownames(seu)
    )
    seu[["percent.HB"]] <- if (length(hb_genes) > 0) PercentageFeatureSet(seu, features = hb_genes) else 0

    n_raw <- ncol(seu)
    seu <- subset(
      seu,
      subset = nFeature_RNA > QC_MIN_FEATURES &
        nFeature_RNA < QC_MAX_FEATURES &
        percent.mt < QC_MAX_MT &
        percent.HB < QC_MAX_HB
    )
    message(sprintf("  QC: %d -> %d 细胞", n_raw, ncol(seu)))
    if (ncol(seu) < 200) {
      rm(seu); gc(); next
    }

    dbr <- estimate_doublet_rate(ncol(seu))
    seu_tmp <- NormalizeData(seu, verbose = FALSE)
    seu_tmp <- FindVariableFeatures(seu_tmp, nfeatures = 2000, verbose = FALSE)
    seu_tmp <- ScaleData(seu_tmp, verbose = FALSE)
    seu_tmp <- RunPCA(seu_tmp, npcs = 15, verbose = FALSE)
    seu_tmp <- FindNeighbors(seu_tmp, dims = 1:15, verbose = FALSE)
    seu_tmp <- FindClusters(seu_tmp, resolution = 0.4, verbose = FALSE)

    sweep_res <- paramSweep(seu_tmp, PCs = 1:15, sct = FALSE)
    sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
    bcmvn <- find.pK(sweep_stats)
    best_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

    homotypic_prop <- modelHomotypic(seu_tmp$seurat_clusters)
    nExp_adj <- round(dbr * ncol(seu_tmp) * (1 - homotypic_prop))

    seu_tmp <- doubletFinder(seu_tmp, PCs = 1:15, pN = 0.25, pK = best_pK,
                             nExp = nExp_adj, reuse.pANN = NULL, sct = FALSE)
    df_col <- grep("^DF\\.classifications_", colnames(seu_tmp@meta.data), value = TRUE)[1]
    seu$DF_class <- as.character(seu_tmp@meta.data[[df_col]])
    rm(seu_tmp, sweep_res, sweep_stats, bcmvn); gc()

    n_pre <- ncol(seu)
    seu <- subset(seu, subset = DF_class == "Singlet")
    message(sprintf("  DoubletFinder (dbr=%.3f, pK=%.3f): %d -> %d Singlets",
                    dbr, best_pK, n_pre, ncol(seu)))

    if (ncol(seu) > MAX_CELLS_PER_SAMPLE) {
      set.seed(123)
      seu <- subset(seu, cells = sample(colnames(seu), MAX_CELLS_PER_SAMPLE))
      message(sprintf("  下采样至 %d 细胞", MAX_CELLS_PER_SAMPLE))
    }

    saveRDS(seu, out_rds, compress = FALSE)
    rm(seu); gc()
  }
  rm(mat, meta_tis, bc_tis); gc()
}

# ---------- 2. 合并全部 3 个队列（32 个清洗后样本） ----------
all_rds <- sort(list.files(TMP_DIR, pattern = "\\.rds$", full.names = TRUE))
message(sprintf("\n>>> 合并三队列全部 %d 个清洗后样本...", length(all_rds)))
seu_list <- lapply(all_rds, readRDS)
scRNA <- merge(x = seu_list[[1]], y = seu_list[-1], add.cell.ids = NULL)
rm(seu_list); gc()

if (inherits(scRNA[["RNA"]], "Assay5")) {
  scRNA[["RNA"]] <- JoinLayers(scRNA[["RNA"]])
}

scRNA$Condition <- factor(scRNA$Condition, levels = c("Normal", "LGG", "ndGBM", "rGBM"))
message(sprintf("三队列合并完成: %d 基因 × %d 细胞", nrow(scRNA), ncol(scRNA)))
print(table(scRNA$Dataset, scRNA$Condition))

# ---------- 3. 标准化 + Harmony (Dataset + Sample) + 聚类 + UMAP ----------
scRNA <- NormalizeData(scRNA, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
scRNA <- FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA), npcs = 40, verbose = FALSE)
scRNA <- RunHarmony(scRNA, group.by.vars = c("Dataset", "Sample"), reduction.use = "pca")
scRNA <- FindNeighbors(scRNA, reduction = "harmony", dims = 1:25, verbose = FALSE)
scRNA <- FindClusters(scRNA, resolution = 0.3, verbose = FALSE)
scRNA <- RunUMAP(scRNA, reduction = "harmony", dims = 1:25, verbose = FALSE)

saveRDS(scRNA, file.path(OUT_DIR, "scRNA_all_integrated.rds"), compress = FALSE)

# ---------- 4. 输出三队列整合验证图与大群 Marker 气泡图 ----------
glioma_markers <- list(
  "Myeloid/TAM"     = c("PTPRC", "CD68", "CD163", "LYZ", "C1QA", "C1QB", "P2RY12", "TMEM119", "S100A9"),
  "T/NK"            = c("CD3D", "CD3E", "CD8A", "CD4", "NKG7", "GNLY"),
  "B/Plasma"        = c("CD79A", "MS4A1", "MZB1", "JCHAIN"),
  "Tumor/Astrocytic"= c("GFAP", "SOX2", "EGFR", "AQP4", "OLIG1", "OLIG2", "PDGFRA", "BCAN"),
  "Oligodendrocyte" = c("MBP", "PLP1", "MOG", "CLDN11"),
  "Endothelial"     = c("PECAM1", "VWF", "CLDN5", "FLT1"),
  "Pericyte/SMC"    = c("PDGFRB", "RGS5", "ACTA2", "NOTCH3"),
  "Prolif"          = c("MKI67", "TOP2A", "CDK1")
)

p_qc <- VlnPlot(scRNA, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"),
                group.by = "Dataset", pt.size = 0, ncol = 4, raster = FALSE)
ggsave(file.path(OUT_DIR, "01_QC_after_filter_3cohorts.png"), p_qc, width = 14, height = 4.5, dpi = 300)

p1 <- DimPlot(scRNA, reduction = "umap", group.by = "seurat_clusters", label = TRUE, pt.size = 0.05, raster = FALSE)
p2 <- DimPlot(scRNA, reduction = "umap", group.by = "Dataset", pt.size = 0.05, raster = FALSE)
p3 <- DimPlot(scRNA, reduction = "umap", group.by = "Condition", pt.size = 0.05, raster = FALSE)
ggsave(file.path(OUT_DIR, "02_UMAP_clusters_batch_3cohorts.png"), p1 | p2 | p3, width = 18, height = 5.5, dpi = 300)

p_dot <- DotPlot(scRNA, features = glioma_markers, group.by = "seurat_clusters") +
  RotatedAxis() + theme(axis.text.x = element_text(size = 8))
ggsave(file.path(OUT_DIR, "03_DotPlot_major_markers_3cohorts.png"), p_dot, width = 16, height = 7, dpi = 300)
ggsave(file.path(OUT_DIR, "03_DotPlot_major_markers_3cohorts.pdf"), p_dot, width = 16, height = 7)

message("\n[三队列整合完成] 请查看 03_DotPlot_major_markers_3cohorts.png 核对大群注释。")
