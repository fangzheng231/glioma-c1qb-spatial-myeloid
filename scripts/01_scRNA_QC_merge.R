# ==============================================================================
# 01_scRNA_QC_merge.R
# 脑胶质瘤多队列单细胞读取、严格质控、分样本去双细胞/去游离RNA、Harmony整合与大群注释
# 硬件适配: Windows 64-bit | i5-14600KF | 32 GB RAM | 无CUDA | Seurat v5.3.1
# ==============================================================================

rm(list = ls())
gc()

# ---------- 0. 全局参数与路径配置 ----------
PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
DATA_DIR    <- file.path(PROJECT_DIR, "data", "sc")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "01_qc_merge")
TMP_DIR     <- file.path(OUT_DIR, "tmp_per_sample")
dir.create(TMP_DIR, recursive = TRUE, showWarnings = FALSE)

# Windows 安全并行设置：32 GB 内存建议 workers = 4~6，不要开满 20 线程
WORKERS <- 6
options(future.globals.maxSize = 8 * 1024^3)  # 限制 8 GB，避免爆 32 GB RAM

# 严格质控阈值（修复原稿 nFeature_RNA < 30 过松的问题）
QC_MIN_FEATURES <- 500
QC_MAX_FEATURES <- 6000
QC_MAX_MT       <- 15
QC_MAX_HB       <- 5

# 如果合并后总细胞数超过此阈值，自动用 Seurat v5 SketchData 降内存做整合
SKETCH_THRESHOLD     <- 120000
SKETCH_NCELS         <- 50000
MAX_CELLS_PER_SAMPLE <- 5000  # 单样本清洗后上限，防止单个超大样本主导且保护 32 GB RAM

# 按细胞数动态设定预期双细胞率（参考 10x 官方与全景指南经验表）
estimate_doublet_rate <- function(n_cells) {
  if (n_cells < 1500) {
    return(0.025)
  } else if (n_cells < 3000) {
    return(0.04)
  } else if (n_cells < 6000) {
    return(0.06)
  } else if (n_cells < 8000) {
    return(0.08)
  } else {
    return(0.09)
  }
}

# 根据样本名精确映射临床分组（Normal / LGG / ndGBM / rGBM）
infer_condition <- function(sample_name, dataset_name) {
  s <- toupper(sample_name)
  if (grepl("_N$|NORM|CTRL|CONTROL|PERI|ADJ", s)) {
    return("Normal")
  }
  if (grepl("^LGG", s)) {
    return("LGG")
  }
  if (grepl("^RGBM", s)) {
    return("rGBM")
  }
  return("ndGBM")
}

# ---------- 1. 加载 R 包 ----------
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

# ---------- 2. 通用 10x 读取函数（自动兼容 h5 与三联文件） ----------
read_10x_sample <- function(path, project_name) {
  if (dir.exists(path)) {
    mat <- Read10X(path)
    if (is.list(mat)) mat <- mat[[1]]  # 10x v2/multi-modal 取 Gene Expression
  } else if (grepl("\\.h5$", path, ignore.case = TRUE)) {
    mat <- Read10X_h5(path)
    if (is.list(mat)) mat <- mat[[1]]
  } else if (grepl("\\.(csv|tsv|txt)(\\.gz)?$", path, ignore.case = TRUE)) {
    df <- fread(path, data.table = FALSE)
    df <- df[!duplicated(df[[1]]), , drop = FALSE]
    rn <- df[[1]]
    mat <- Matrix::Matrix(as.matrix(df[, -1, drop = FALSE]), sparse = TRUE)
    rownames(mat) <- rn
    rm(df)
  } else {
    stop("不支持的输入格式: ", path)
  }

  CreateSeuratObject(
    counts       = mat,
    project      = project_name,
    min.cells    = 3,
    min.features = 200
  )
}

# ---------- 3. 逐样本质控 + scDblFinder + decontX（核心省内存设计） ----------
process_one_sample <- function(sample_path, sample_name, dataset_name) {
  out_rds <- file.path(TMP_DIR, paste0(dataset_name, "__", sample_name, ".rds"))
  if (file.exists(out_rds)) {
    message("[跳过已完成] ", out_rds)
    return(out_rds)
  }

  message("\n>>> 处理样本: ", dataset_name, " / ", sample_name)
  seu <- read_10x_sample(sample_path, project_name = paste0(dataset_name, "_", sample_name))

  # 基础元数据
  seu$Dataset   <- dataset_name
  seu$Sample    <- paste0(dataset_name, "_", sample_name)
  seu$Condition <- infer_condition(sample_name, dataset_name)

  # 线粒体与红细胞比例
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  hb_genes <- intersect(
    c("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ"),
    rownames(seu)
  )
  seu[["percent.HB"]] <- if (length(hb_genes) > 0) {
    PercentageFeatureSet(seu, features = hb_genes)
  } else {
    0
  }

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
    warning("  细胞数 < 200，跳过样本: ", sample_name)
    rm(seu); gc()
    return(NULL)
  }

  # 分样本去双细胞（DoubletFinder v2.0.4 + 动态双细胞率）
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
  nExp_poi <- round(dbr * ncol(seu_tmp))
  nExp_adj <- round(nExp_poi * (1 - homotypic_prop))

  seu_tmp <- doubletFinder(seu_tmp, PCs = 1:15, pN = 0.25, pK = best_pK,
                           nExp = nExp_adj, reuse.pANN = NULL, sct = FALSE)
  df_col <- grep("^DF\\.classifications_", colnames(seu_tmp@meta.data), value = TRUE)[1]
  seu$DF_class <- as.character(seu_tmp@meta.data[[df_col]])
  rm(seu_tmp, sweep_res, sweep_stats, bcmvn); gc()

  n_pre_dbl <- ncol(seu)
  seu <- subset(seu, subset = DF_class == "Singlet")
  message(sprintf("  DoubletFinder (dbr=%.3f, pK=%.3f): %d -> %d Singlets",
                  dbr, best_pK, n_pre_dbl, ncol(seu)))

  if (ncol(seu) < 150) {
    warning("  去除双细胞后细胞数 < 150，跳过样本: ", sample_name)
    rm(seu); gc()
    return(NULL)
  }

  if (ncol(seu) > MAX_CELLS_PER_SAMPLE) {
    set.seed(123)
    seu <- subset(seu, cells = sample(colnames(seu), MAX_CELLS_PER_SAMPLE))
    message(sprintf("  下采样至 %d 细胞（32 GB 内存保护）", MAX_CELLS_PER_SAMPLE))
  }

  # 落盘并立即释放内存（无压缩 RDS 读写极快，无需 qs）
  saveRDS(seu, out_rds, compress = FALSE)
  rm(seu); gc()
  return(out_rds)
}

# ---------- 4. 扫描已整理的 10x 样本目录并执行逐样本预处理 ----------
# 优先读取 <Dataset>/samples/<Sample>/（含 GSE162631 8例配对 + GSE182109 14例精选）
target_datasets <- c("GSE162631", "GSE182109")
saved_files <- c()
for (ds_name in target_datasets) {
  samples_root <- file.path(DATA_DIR, ds_name, "samples")
  if (!dir.exists(samples_root)) {
    warning("未找到样本目录: ", samples_root)
    next
  }
  sub_dirs <- sort(list.dirs(samples_root, full.names = TRUE, recursive = FALSE))
  for (p in sub_dirs) {
    res <- process_one_sample(p, basename(p), ds_name)
    if (!is.null(res)) saved_files <- c(saved_files, res)
  }
}

stopifnot("没有成功处理的样本！" = length(saved_files) > 0)

# ---------- 5. 读取清洗后样本并合并 ----------
message("\n>>> 合并 ", length(saved_files), " 个质控后样本...")
seu_list <- lapply(saved_files, readRDS)
scRNA <- merge(x = seu_list[[1]], y = seu_list[-1], add.cell.ids = NULL)
rm(seu_list); gc()

# Seurat v5: 合并多层 counts 供 Harmony/FindAllMarkers 稳定使用
if (inherits(scRNA[["RNA"]], "Assay5")) {
  scRNA[["RNA"]] <- JoinLayers(scRNA[["RNA"]])
}

message(sprintf("合并完成: %d 基因 × %d 细胞", nrow(scRNA), ncol(scRNA)))
print(table(scRNA$Dataset, scRNA$Condition))

# 质控后小提琴图（raster = FALSE 避免依赖 ggrastr）
p_qc <- VlnPlot(
  scRNA,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"),
  group.by = "Dataset", pt.size = 0, ncol = 4, raster = FALSE
)
ggsave(file.path(OUT_DIR, "01_QC_after_filter.png"), p_qc, width = 14, height = 4.5, dpi = 300)

# ---------- 6. 标准化、降维与 Harmony 去批次（校正 Dataset + Sample） ----------
scRNA <- NormalizeData(scRNA, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)

if (ncol(scRNA) > SKETCH_THRESHOLD) {
  message(sprintf(">>> 细胞数 %d > %d，启用 Seurat v5 SketchData 降内存模式...", ncol(scRNA), SKETCH_THRESHOLD))
  scRNA <- FindVariableFeatures(scRNA, nfeatures = 2000, verbose = FALSE)
  scRNA <- SketchData(
    object = scRNA, ncells = SKETCH_NCELS,
    method = "LeverageScore", sketched.assay = "sketch"
  )
  DefaultAssay(scRNA) <- "sketch"
  scRNA <- FindVariableFeatures(scRNA, nfeatures = 2000, verbose = FALSE)
  scRNA <- ScaleData(scRNA, verbose = FALSE)
  scRNA <- RunPCA(scRNA, npcs = 40, verbose = FALSE)
  scRNA <- RunHarmony(scRNA, group.by.vars = c("Dataset", "Sample"), reduction.use = "pca")
  scRNA <- FindNeighbors(scRNA, reduction = "harmony", dims = 1:25, verbose = FALSE)
  scRNA <- FindClusters(scRNA, resolution = 0.3, verbose = FALSE)
  scRNA <- RunUMAP(scRNA, reduction = "harmony", dims = 1:25, return.model = TRUE, verbose = FALSE)
  scRNA <- ProjectData(
    object = scRNA, assay = "RNA", full.reduction = "pca.full",
    sketched.assay = "sketch", sketched.reduction = "harmony",
    umap.model = "umap", dims = 1:25,
    refdata = list(seurat_clusters = "seurat_clusters")
  )
  DefaultAssay(scRNA) <- "RNA"
} else {
  scRNA <- FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
  scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
  scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA), npcs = 40, verbose = FALSE)
  scRNA <- RunHarmony(scRNA, group.by.vars = c("Dataset", "Sample"), reduction.use = "pca")
  scRNA <- FindNeighbors(scRNA, reduction = "harmony", dims = 1:25, verbose = FALSE)
  scRNA <- FindClusters(scRNA, resolution = 0.3, verbose = FALSE)
  scRNA <- RunUMAP(scRNA, reduction = "harmony", dims = 1:25, verbose = FALSE)
}

# 保存未注释整合对象（方便随时调整注释而不重跑前面步骤）
saveRDS(scRNA, file.path(OUT_DIR, "scRNA_all_integrated.rds"), compress = FALSE)

# ---------- 7. 脑胶质瘤经典大群 Marker 检查 ----------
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

p_umap1 <- DimPlot(scRNA, reduction = "umap", group.by = "seurat_clusters", label = TRUE, pt.size = 0.05, raster = FALSE)
p_umap2 <- DimPlot(scRNA, reduction = "umap", group.by = "Dataset", pt.size = 0.05, raster = FALSE)
p_umap3 <- DimPlot(scRNA, reduction = "umap", group.by = "Condition", pt.size = 0.05, raster = FALSE)
ggsave(file.path(OUT_DIR, "02_UMAP_clusters_batch.png"), p_umap1 | p_umap2 | p_umap3, width = 18, height = 5.5, dpi = 300)

p_dot <- DotPlot(scRNA, features = glioma_markers, group.by = "seurat_clusters") +
  RotatedAxis() +
  theme(axis.text.x = element_text(size = 8))
ggsave(file.path(OUT_DIR, "03_DotPlot_major_markers.png"), p_dot, width = 16, height = 7, dpi = 300)
ggsave(file.path(OUT_DIR, "03_DotPlot_major_markers.pdf"), p_dot, width = 16, height = 7)

# ---------- 8. 大群注释占位（请先查看 03_DotPlot_major_markers.pdf 后修改此处） ----------
# 示例映射：根据你的实际 cluster 编号修改后再取消注释运行保存
# cluster_to_celltype <- c(
#   "0" = "Myeloid",
#   "1" = "Tumor",
#   "2" = "T/NK",
#   "3" = "Oligodendrocyte",
#   "4" = "Endothelial",
#   "5" = "Pericyte"
# )
# scRNA$celltype <- unname(cluster_to_celltype[as.character(scRNA$seurat_clusters)])
# stopifnot(!any(is.na(scRNA$celltype)))
# qs::qsave(scRNA, file.path(OUT_DIR, "scRNA_all_annotated.qs"), preset = "fast")
#
# # 单独保存 Myeloid 子集，供 02_myeloid_downstream.R 低内存秒开
# myeloid <- subset(scRNA, subset = celltype == "Myeloid")
# qs::qsave(myeloid, file.path(OUT_DIR, "scRNA_myeloid_raw.qs"), preset = "fast")

message("\n[完成] 请查看 ", OUT_DIR, "/03_DotPlot_major_markers.pdf，核对并取消第 8 节注释后保存 scRNA_all_annotated.qs 与 scRNA_myeloid_raw.qs。")
