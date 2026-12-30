# ==============================================================================
# 02_myeloid_downstream.R
# 脑胶质瘤髓系精细分群、C1QB+/- 单基因分层、R_o/e + 样本级Wilcoxon、
# MiloR、Augur、irGSEA、Monocle2(稀疏raw counts)、Top30签名导出 & h5ad导出
# 硬件适配: Windows 64-bit | i5-14600KF | 32 GB RAM | 无CUDA | Seurat v5.3.1
# ==============================================================================

rm(list = ls())
gc()

# ---------- 0. 路径与全局参数 ----------
PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
IN_DIR      <- file.path(PROJECT_DIR, "results", "01_qc_merge")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "02_myeloid")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

options(future.globals.maxSize = 8 * 1024^3)
set.seed(123)

# ---------- 1. 加载核心包 ----------
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(tidyverse)
  library(data.table)
  library(harmony)
  library(ComplexHeatmap)
  library(circlize)
  library(ggpubr)
  library(patchwork)
})

# ---------- 2. 读取髓系子集并重新降维整合 ----------
mye_path <- file.path(IN_DIR, "scRNA_myeloid_raw.rds")
stopifnot("请先在 01_scRNA_QC_merge.R 完成大群注释并保存 scRNA_myeloid_raw.rds" = file.exists(mye_path))

mye <- readRDS(mye_path)
if (inherits(mye[["RNA"]], "Assay5")) {
  mye[["RNA"]] <- JoinLayers(mye[["RNA"]])
}
mye$Sample <- as.character(mye$Sample)
message(sprintf("读取髓系细胞: %d 基因 × %d 细胞", nrow(mye), ncol(mye)))
print(table(mye$Dataset, mye$Condition))

# 过滤细胞数过少的样本（避免单样本比例检验噪声）
keep_samples <- names(which(table(mye$Sample) >= 30))
mye <- subset(mye, subset = Sample %in% keep_samples)

mye <- NormalizeData(mye, verbose = FALSE)
mye <- FindVariableFeatures(mye, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
mye <- ScaleData(mye, features = VariableFeatures(mye), verbose = FALSE)
mye <- RunPCA(mye, features = VariableFeatures(mye), npcs = 30, verbose = FALSE)
mye <- RunHarmony(mye, group.by.vars = c("Dataset", "Sample"), reduction.use = "pca")
mye <- FindNeighbors(mye, reduction = "harmony", dims = 1:20, verbose = FALSE)
mye <- FindClusters(mye, resolution = 0.4, verbose = FALSE)
mye <- RunUMAP(mye, reduction = "harmony", dims = 1:20, verbose = FALSE)

# ---------- 3. 脑胶质瘤髓系经典 Marker 气泡图（客观命名依据） ----------
glioma_myeloid_markers <- list(
  "Microglia_Homeostatic" = c("P2RY12", "TMEM119", "CX3CR1", "NAV3", "SALL1"),
  "TAM_Complement"        = c("C1QA", "C1QB", "C1QC", "APOE", "TREM2", "MSR1", "CD163", "MRC1"),
  "TAM_Hypoxia_Angio"     = c("SPP1", "VEGFA", "BNIP3", "ADM", "LGALS3", "GPNMB"),
  "Monocyte"              = c("VCAN", "FCN1", "S100A8", "S100A9", "S100A12", "CD14"),
  "Neutrophil"            = c("FCGR3B", "CXCR2", "CSF3R", "G0S2"),
  "cDC"                   = c("CD1C", "FCER1A", "CLEC9A", "LAMP3", "CCR7"),
  "pDC"                   = c("LILRA4", "GZMB", "CLEC4C"),
  "Prolif_Myeloid"        = c("MKI67", "TOP2A", "STMN1")
)

p_dot <- DotPlot(mye, features = glioma_myeloid_markers, group.by = "seurat_clusters") +
  RotatedAxis() + theme(axis.text.x = element_text(size = 8))
ggsave(file.path(OUT_DIR, "01_myeloid_markers_dotplot.png"), p_dot, width = 16, height = 6.5, dpi = 300)
ggsave(file.path(OUT_DIR, "01_myeloid_markers_dotplot.pdf"), p_dot, width = 16, height = 6.5)

p_c1qb <- FeaturePlot(mye, features = c("C1QA", "C1QB", "C1QC", "FCGR3B", "P2RY12", "SPP1"),
                      ncol = 3, pt.size = 0.05, raster = FALSE)
ggsave(file.path(OUT_DIR, "02_myeloid_key_genes_featureplot.png"), p_c1qb, width = 13, height = 8, dpi = 300)

# ---------- 4. C1QB+ vs C1QB- 单基因分层（对接 LIANA / 空间 / drug2cell） ----------
# 注：使用 log-normalized data，表达量 > 0 或高分位数定义；可同时保留两种列便于敏感性检验
c1qb_expr <- GetAssayData(mye, assay = "RNA", layer = "data")["C1QB", ]
mye$C1QB_expr   <- as.numeric(c1qb_expr)
mye$C1QB_binary <- ifelse(mye$C1QB_expr > 0, "C1QB_pos", "C1QB_neg")
c1qb_med <- median(mye$C1QB_expr[mye$C1QB_expr > 0])
mye$C1QB_status <- case_when(
  mye$C1QB_expr == 0       ~ "C1QB_neg",
  mye$C1QB_expr <= c1qb_med ~ "C1QB_low",
  TRUE                      ~ "C1QB_high"
)
print(table(mye$C1QB_status, mye$Condition))

# ---------- 5. 查找各髓系亚群 Marker 并导出 Top30 签名（供 Bulk / RCTD 使用） ----------
badterm <- "^MT-|^RPL|^RPS|^MRPS|^MRPL|^LINC|^ENSG"
keep_genes <- rownames(mye)[!grepl(badterm, rownames(mye))]

markers <- FindAllMarkers(
  object          = subset(mye, downsample = 500),
  features        = keep_genes,
  only.pos        = TRUE,
  min.pct         = 0.2,
  logfc.threshold = 0.25
)
markers <- markers %>% filter(!is.infinite(avg_log2FC), p_val_adj < 0.05)
fwrite(markers, file.path(OUT_DIR, "myeloid_cluster_markers.csv"))

top30 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 30) %>%
  ungroup() %>%
  select(gene, cluster, avg_log2FC, pct.1, pct.2, p_val_adj)
fwrite(top30, file.path(OUT_DIR, "myeloid_top30_signatures.csv"))

# 单独导出 C1QB_high vs C1QB_low/neg 差异基因（可作为 C1QB+ 髓系状态签名）
Idents(mye) <- "C1QB_status"
deg_c1qb <- FindMarkers(
  mye, ident.1 = "C1QB_high", ident.2 = "C1QB_neg",
  features = keep_genes, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5
) %>%
  rownames_to_column("gene") %>%
  filter(p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))
fwrite(deg_c1qb, file.path(OUT_DIR, "C1QB_high_vs_neg_DEG.csv"))

# 保存处理后的髓系对象（供后续检查与重启接续）
Idents(mye) <- "seurat_clusters"
saveRDS(mye, file.path(OUT_DIR, "myeloid_processed.rds"), compress = FALSE)

# ---------- 6. R_{o/e} 组织富集偏好热图 + 样本级比例 Wilcoxon 检验 ----------
if (length(unique(mye$Condition)) >= 2) {
  # 固定 Condition 演进顺序
  cond_levels <- intersect(c("Normal", "LGG", "ndGBM", "rGBM"), unique(mye$Condition))
  mye$Condition <- factor(mye$Condition, levels = cond_levels)
  obs <- as.matrix(table(mye$seurat_clusters, mye$Condition))
  exp_mat <- outer(rowSums(obs), colSums(obs)) / sum(obs)
  roe <- obs / exp_mat
  roe_cap <- pmin(roe, 3)

  cell_fun <- function(j, i, x, y, w, h, fill) {
    v <- roe_cap[i, j]
    sym <- if (v < 1) "±" else if (v < 1.5) "+" else if (v < 2) "++" else "+++"
    grid.text(sprintf("%s\n(%.2f)", sym, roe[i, j]), x, y, gp = gpar(fontsize = 8))
  }
  png(file.path(OUT_DIR, "03_myeloid_Roe_heatmap.png"), width = 1800, height = 2100, res = 300)
  hm <- Heatmap(
    roe_cap, name = "Ro/e",
    col = colorRamp2(c(0, 1, 1.5, 2.5), c("#FFF5EB", "#FDC08C", "#F5904B", "#E6550D")),
    cluster_rows = FALSE, cluster_columns = FALSE, cell_fun = cell_fun
  )
  draw(hm)
  dev.off()
  pdf(file.path(OUT_DIR, "03_myeloid_Roe_heatmap.pdf"), width = 6, height = 7)
  draw(hm)
  dev.off()

  # 样本级比例箱线图 + Kruskal-Wallis 检验
  prop_df <- mye@meta.data %>%
    count(Sample, Condition, seurat_clusters) %>%
    group_by(Sample) %>%
    mutate(pct = n / sum(n)) %>%
    ungroup()

  p_prop <- ggplot(prop_df, aes(x = Condition, y = pct, fill = Condition)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.2, size = 1.2) +
    facet_wrap(~ seurat_clusters, scales = "free_y") +
    stat_compare_means(method = "kruskal.test", label = "p.format", size = 3) +
    theme_bw() + labs(y = "Proportion within myeloid cells", x = "")
  ggsave(file.path(OUT_DIR, "04_myeloid_sample_proportions.png"), p_prop, width = 12, height = 8, dpi = 300)
  ggsave(file.path(OUT_DIR, "04_myeloid_sample_proportions.pdf"), p_prop, width = 12, height = 8)
}

# ---------- 7. MiloR 连续邻域差异丰度分析（可选，自动检测安装） ----------
if (requireNamespace("miloR", quietly = TRUE) && length(unique(mye$Condition)) >= 2) {
  message(">>> 运行 MiloR...")
  suppressPackageStartupMessages(library(miloR))
  # 32 GB 内存稳跑：最多抽样 12,000 个髓系细胞
  mye_milo_obj <- if (ncol(mye) > 12000) subset(mye, cells = sample(colnames(mye), 12000)) else mye
  sce_milo <- as.SingleCellExperiment(mye_milo_obj, assay = "RNA")
  reducedDim(sce_milo, "HARMONY") <- Embeddings(mye_milo_obj, "harmony")[, 1:20]
  reducedDim(sce_milo, "UMAP")    <- Embeddings(mye_milo_obj, "umap")

  milo <- Milo(sce_milo)
  milo <- buildGraph(milo, k = 30, d = 20, reduced.dim = "HARMONY")
  milo <- makeNhoods(milo, prop = 0.1, k = 30, d = 20, refined = TRUE, reduced_dims = "HARMONY")
  milo <- countCells(milo, meta.data = data.frame(colData(milo)), sample = "Sample")

  design_df <- data.frame(colData(milo))[, c("Sample", "Condition", "Dataset")] %>% distinct()
  rownames(design_df) <- design_df$Sample
  design_df <- design_df[colnames(nhoodCounts(milo)), , drop = FALSE]

  da_res <- testNhoods(milo, design = ~ Dataset + Condition, design.df = design_df)
  fwrite(da_res, file.path(OUT_DIR, "miloR_DA_results.csv"))

  milo <- buildNhoodGraph(milo)
  p_milo <- plotNhoodGraphDA(milo, da_res, alpha = 0.1)
  ggsave(file.path(OUT_DIR, "05_miloR_nhood_DA.pdf"), p_milo, width = 7, height = 6)
  rm(milo, sce_milo, mye_milo_obj); gc()
} else {
  message("[跳过] 未安装 miloR 或 Condition 少于 2 组。")
}

# ---------- 8. Augur 扰动优先排序（可选，需恰好 2 个主要比较组） ----------
if (requireNamespace("Augur", quietly = TRUE) && length(unique(mye$Condition)) == 2) {
  message(">>> 运行 Augur...")
  suppressPackageStartupMessages(library(Augur))
  mye_aug <- if (ncol(mye) > 10000) subset(mye, cells = sample(colnames(mye), 10000)) else mye
  aug_res <- calculate_auc(
    GetAssayData(mye_aug, assay = "RNA", layer = "counts"),
    meta = mye_aug@meta.data,
    cell_type_col = "seurat_clusters",
    label_col = "Condition",
    n_threads = 4
  )
  fwrite(aug_res$AUC, file.path(OUT_DIR, "augur_AUC.csv"))
  rm(mye_aug, aug_res); gc()
} else {
  message("[跳过] 未安装 Augur 或 Condition 不等于 2 组。")
}

# ---------- 9. irGSEA 多算法富集整合（Windows 强制 ncores = 1） ----------
if (requireNamespace("irGSEA", quietly = TRUE)) {
  message(">>> 运行 irGSEA (下采样至每簇 <= 400 细胞以保护 32 GB RAM)...")
  suppressPackageStartupMessages(library(irGSEA))
  Idents(mye) <- "seurat_clusters"
  mye_gsea <- subset(mye, downsample = 400)
  mye_gsea <- irGSEA.score(
    object = mye_gsea, assay = "RNA", slot = "data",
    seeds = 123, ncores = 1,
    min.cells = 3, min.feature = 0,
    msigdb = TRUE, species = "Homo sapiens", category = "H",
    geneid = "symbol",
    method = c("AUCell", "UCell", "singscore", "ssgsea")
  )
  res_dge <- irGSEA.integrate(
    object = mye_gsea, group.by = "seurat_clusters",
    method = c("AUCell", "UCell", "singscore", "ssgsea")
  )
  p_irgsea <- irGSEA.heatmap(object = res_dge, method = "RRA", top = 20)
  ggsave(file.path(OUT_DIR, "06_irGSEA_RRA_heatmap.pdf"), p_irgsea, width = 9, height = 8)
  rm(mye_gsea, res_dge); gc()
} else {
  message("[跳过] 未安装 irGSEA。")
}

# ---------- 10. Monocle2 拟时序（raw counts 稀疏矩阵 + 抽样 5,000 细胞，严禁 as.matrix()） ----------
if (requireNamespace("monocle", quietly = TRUE)) {
  message(">>> 运行 Monocle2（抽样 5,000 细胞，稀疏矩阵）...")
  suppressPackageStartupMessages(library(monocle))
  n_sub <- min(5000, ncol(mye))
  mye_sub <- subset(mye, cells = sample(colnames(mye), n_sub))

  expr_sp <- GetAssayData(mye_sub, assay = "RNA", layer = "counts")
  pd <- new("AnnotatedDataFrame", data = mye_sub@meta.data)
  fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(expr_sp), row.names = rownames(expr_sp)))

  cds <- newCellDataSet(
    expr_sp, phenoData = pd, featureData = fd,
    lowerDetectionLimit = 0.5,
    expressionFamily = negbinomial.size()
  )
  cds <- estimateSizeFactors(cds)
  cds <- estimateDispersions(cds, cores = 1, relative_expr = TRUE)  # Windows 必须 cores = 1

  disp_tbl <- dispersionTable(cds)
  ord_genes <- disp_tbl %>%
    filter(mean_expression >= 0.1, dispersion_empirical >= 1 * dispersion_fit) %>%
    pull(gene_id)
  cds <- setOrderingFilter(cds, ord_genes)
  cds <- reduceDimension(cds, max_components = 2, num_dim = 10,
                         residualModelFormulaStr = "~Dataset",
                         reduction_method = "DDRTree")
  cds <- orderCells(cds)

  p_pt1 <- plot_cell_trajectory(cds, color_by = "Pseudotime", cell_size = 0.8)
  p_pt2 <- plot_cell_trajectory(cds, color_by = "C1QB_status", cell_size = 0.8)
  ggsave(file.path(OUT_DIR, "07_monocle2_trajectory.pdf"), p_pt1 + p_pt2, width = 12, height = 5.5)

  pt_df <- data.frame(
    cell_id    = rownames(pData(cds)),
    pseudotime = pData(cds)$Pseudotime,
    state      = pData(cds)$State
  )
  fwrite(pt_df, file.path(OUT_DIR, "myeloid_monocle2_pseudotime.csv"))
  rm(cds, mye_sub, expr_sp); gc()
} else {
  message("[跳过] 未安装 monocle。")
}

# ---------- 11. 导出稀疏矩阵供 Python (LIANA / CellOracle / drug2cell) 使用 ----------
message(">>> 导出稀疏矩阵至 ", OUT_DIR, "/py_export/ ...")
py_dir <- file.path(OUT_DIR, "py_export")
dir.create(py_dir, showWarnings = FALSE)
Matrix::writeMM(GetAssayData(mye, assay = "RNA", layer = "counts"), file.path(py_dir, "counts.mtx"))
writeLines(rownames(mye), file.path(py_dir, "genes.txt"))
writeLines(colnames(mye), file.path(py_dir, "barcodes.txt"))
fwrite(mye@meta.data %>% rownames_to_column("barcode"), file.path(py_dir, "metadata.csv"))
write.csv(Embeddings(mye, "umap"), file.path(py_dir, "umap.csv"))

message("\n[全部完成] 输出已保存至: ", OUT_DIR)
