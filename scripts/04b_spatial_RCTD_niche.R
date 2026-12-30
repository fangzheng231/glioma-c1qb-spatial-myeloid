# ==============================================================================
# 04b_spatial_RCTD_niche.R
# GSE237183 (Greenwald & Tirosh, Cell 2024) 4 例配对患者 × 2 解剖区域 (8 张 Visium 切片):
#   - 肿瘤核心/坏死区 (zh881t1, zh916t1, zh1007nec, zh1019t1)
#   - 浸润边缘区     (zh881inf, zh916inf, zh1007inf, zh1019inf)
# 全流程避开 Seurat 5.3 Load10X_Spatial 槽位报错，手动加载 H5 + 空间坐标 + 缩放因子：
#   1) 空间 QC + LogNormalize
#   2) 精确空间自相关 Moran's I (k=6 六边形邻域)
#   3) spacexr::RCTD (doublet_mode = "full") 全细胞比例反卷积
#   4) 配对核心 vs 浸润边缘生态位统计 + 空间共定位热图 + 近端配体-受体互作检验
#   5) 出版级矢量图与高清 PNG 输出
# ==============================================================================

rm(list = ls())
gc()

PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
SP_ROOT     <- file.path(PROJECT_DIR, "data", "sp", "GSE237183", "samples")
REF_RDS     <- file.path(PROJECT_DIR, "results", "04_spatial", "sc_ref_for_RCTD.rds")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "04_spatial")
CACHE_DIR   <- file.path(OUT_DIR, "rctd_cache")
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(tidyverse)
  library(data.table)
  library(jsonlite)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(spacexr)
  library(ComplexHeatmap)
  library(circlize)
  library(patchwork)
  library(RColorBrewer)
  library(ggpubr)
})

# 4 对配对患者切片定义
slice_meta <- tibble::tribble(
  ~slice,      ~patient, ~region,
  "zh881t1",   "ZH881",  "Core_Necrotic",
  "zh881inf",  "ZH881",  "Infiltrative_Edge",
  "zh916t1",   "ZH916",  "Core_Necrotic",
  "zh916inf",  "ZH916",  "Infiltrative_Edge",
  "zh1007nec", "ZH1007", "Core_Necrotic",
  "zh1007inf", "ZH1007", "Infiltrative_Edge",
  "zh1019t1",  "ZH1019", "Core_Necrotic",
  "zh1019inf", "ZH1019", "Infiltrative_Edge"
)

# ---------- 1. 构建 RCTD Reference (SingleCellExperiment) ----------
message(">>> 加载三队列单细胞参考对象用于 RCTD...")
sc_ref <- readRDS(REF_RDS)
ref_counts <- GetAssayData(sc_ref, assay = "RNA", layer = "counts")
ref_sce <- SingleCellExperiment(
  assays  = list(counts = ref_counts),
  colData = data.frame(rctd_type = as.character(sc_ref$rctd_type), row.names = colnames(sc_ref))
)
rm(sc_ref, ref_counts); gc()

# ---------- 2. 精确 Visium 六边形邻域 Moran's I 函数 ----------
compute_morans_i <- function(x, coords_xy, k = 6) {
  n <- length(x)
  if (n < 20 || sd(x) == 0) return(list(I = NA_real_, z = NA_real_, p = NA_real_))
  dmat <- as.matrix(dist(coords_xy))
  W <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    nn <- order(dmat[i, ])[2:(k + 1)]
    W[i, nn] <- 1 / k
  }
  W <- 0.5 * (W + t(W))  # 对称化
  S0 <- sum(W)
  z_vec <- x - mean(x)
  denom <- sum(z_vec^2)
  I_obs <- (n / S0) * as.numeric(t(z_vec) %*% W %*% z_vec) / denom

  # 解析正态近似方差（随机化假设）
  EI <- -1 / (n - 1)
  S1 <- 0.5 * sum((W + t(W))^2)
  S2 <- sum((rowSums(W) + colSums(W))^2)
  b2 <- n * sum(z_vec^4) / (denom^2)
  A  <- n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2)
  B  <- b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)
  C  <- (n - 1) * (n - 2) * (n - 3) * S0^2
  varI <- (A - B) / C - EI^2
  z_stat <- (I_obs - EI) / sqrt(max(varI, 1e-12))
  p_val  <- 2 * pnorm(-abs(z_stat))
  list(I = I_obs, z = z_stat, p = p_val)
}

# ---------- 3. 读取 Visium 切片函数（绕开 Seurat 5.3 VisiumV2 槽位 bug） ----------
load_visium_manual <- function(slice_name) {
  sdir <- file.path(SP_ROOT, slice_name)
  h5_file  <- file.path(sdir, "filtered_feature_bc_matrix.h5")
  pos_file <- file.path(sdir, "spatial", "tissue_positions_list.csv")
  sf_file  <- file.path(sdir, "spatial", "scalefactors_json.json")

  counts <- Read10X_h5(h5_file)
  if (is.list(counts)) counts <- counts[[1]]

  # 读取坐标（自动判断有无表头）
  first_line <- readLines(pos_file, n = 1)
  has_header <- grepl("barcode", first_line, ignore.case = TRUE)
  pos <- fread(pos_file, header = has_header, data.table = FALSE)
  colnames(pos)[1:6] <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres")
  pos <- pos %>% filter(barcode %in% colnames(counts))
  rownames(pos) <- pos$barcode

  common_bc <- intersect(colnames(counts), pos$barcode)
  counts <- counts[, common_bc, drop = FALSE]
  pos <- pos[common_bc, , drop = FALSE]

  # 过滤极低质量 spot (nFeature < 200 或 nCount < 500)
  keep <- Matrix::colSums(counts > 0) >= 200 & Matrix::colSums(counts) >= 500
  counts <- counts[, keep, drop = FALSE]
  pos    <- pos[keep, , drop = FALSE]

  sf <- jsonlite::fromJSON(sf_file)
  # 转换为微米坐标 (10x Visium spot 直径 = 55 um, 中心距 100 um)
  um_per_px <- 55 / sf$spot_diameter_fullres
  pos$x_um <- pos$pxl_col_in_fullres * um_per_px
  pos$y_um <- -pos$pxl_row_in_fullres * um_per_px

  # Log-normalized 表达矩阵
  lib_size <- Matrix::colSums(counts)
  norm_mat <- log1p(Matrix::t(Matrix::t(counts) / lib_size) * 1e4)

  list(counts = counts, norm = norm_mat, pos = pos, sf = sf)
}

# ---------- 4. 逐张切片运行 Moran's I + RCTD (full mode) + 近端 L-R 互作 ----------
moran_genes <- c("C1QB", "C1QA", "C1QC", "SPP1", "CD163", "APOE", "TREM2", "VEGFA", "P2RY12", "FCGR3B")

lr_pairs <- tibble::tribble(
  ~ligand,  ~receptor, ~pathway,
  "SPP1",   "CD44",    "SPP1-CD44",
  "SPP1",   "ITGAV",   "SPP1-ITGAV",
  "SPP1",   "ITGB1",   "SPP1-ITGB1",
  "C1QB",   "CD93",    "C1QB-CD93",
  "C1QB",   "LAIR1",   "C1QB-LAIR1",
  "C1QA",   "CD93",    "C1QA-CD93",
  "MIF",    "CD74",    "MIF-CD74",
  "MIF",    "CD44",    "MIF-CD44",
  "APOE",   "TREM2",   "APOE-TREM2",
  "APOE",   "LRP1",    "APOE-LRP1",
  "LGALS9", "HAVCR2",  "LGALS9-TIM3",
  "CCL2",   "CCR2",    "CCL2-CCR2",
  "TGFB1",  "TGFBR1",  "TGFB1-TGFBR1",
  "VEGFA",  "FLT1",    "VEGFA-FLT1"
)

all_spot_df  <- list()
moran_list   <- list()
cor_list     <- list()
lr_list      <- list()

for (i in seq_len(nrow(slice_meta))) {
  sl  <- slice_meta$slice[i]
  pat <- slice_meta$patient[i]
  reg <- slice_meta$region[i]
  message(sprintf("\n>>> [%d/8] 处理切片: %s (%s - %s)", i, sl, pat, reg))

  sp <- load_visium_manual(sl)
  n_spots <- ncol(sp$counts)
  message(sprintf("  有效 spots: %d", n_spots))

  # (A) Moran's I 空间自相关
  xy <- as.matrix(sp$pos[, c("x_um", "y_um")])
  for (g in moran_genes) {
    if (g %in% rownames(sp$norm)) {
      mi <- compute_morans_i(as.numeric(sp$norm[g, ]), xy, k = 6)
      moran_list[[length(moran_list) + 1]] <- tibble(
        slice = sl, patient = pat, region = reg, gene = g,
        morans_I = mi$I, z_score = mi$z, p_value = mi$p
      )
    }
  }

  # (B) RCTD 反卷积 (Bioconductor spacexr full mode，带缓存)
  cache_file <- file.path(CACHE_DIR, paste0("rctd_weights_", sl, ".rds"))
  if (file.exists(cache_file)) {
    message("  [读取缓存 RCTD 权重]")
    w_mat <- readRDS(cache_file)
  } else {
    coords_mat <- as.matrix(sp$pos[, c("x_um", "y_um")])
    rownames(coords_mat) <- rownames(sp$pos)
    colnames(coords_mat) <- c("x", "y")
    spe <- SpatialExperiment(
      assays        = list(counts = sp$counts),
      spatialCoords = coords_mat
    )
    rctd_data <- createRctd(spe, ref_sce, cell_type_col = "rctd_type")
    rctd_res  <- runRctd(rctd_data, rctd_mode = "full", max_cores = 6)
    w_raw <- as.matrix(assay(rctd_res, "weights"))
    # Bioconductor spacexr 返回 cell_type × spots，转置为 spots × cell_type 并行归一化
    if (nrow(w_raw) < ncol(w_raw)) w_raw <- t(w_raw)
    w_mat <- w_raw / pmax(rowSums(w_raw), 1e-8)
    saveRDS(w_mat, cache_file, compress = FALSE)
    rm(spe, rctd_data, rctd_res, w_raw); gc()
  }

  # 整合 spot 级表
  common_s <- intersect(rownames(sp$pos), rownames(w_mat))
  df_s <- sp$pos[common_s, c("barcode", "x_um", "y_um")] %>%
    mutate(slice = sl, patient = pat, region = reg)
  w_df <- as.data.frame(w_mat[common_s, , drop = FALSE])
  df_s <- cbind(df_s, w_df)
  for (g in c("C1QB", "C1QA", "SPP1", "CD163", "VEGFA", "P2RY12", "FCGR3B")) {
    df_s[[paste0("expr_", g)]] <- if (g %in% rownames(sp$norm)) as.numeric(sp$norm[g, common_s]) else 0
  }
  df_s$TAM_C1QB_total <- df_s$TAM_C1QB_CD163 + df_s$TAM_C1QB_SPP1 + df_s$TAM_C1QB_MKI67
  all_spot_df[[sl]] <- df_s

  # (C) 空间共定位 Spearman 相关矩阵（12 细胞类型权重）
  ct_cols <- colnames(w_df)
  cmat <- suppressWarnings(cor(w_df[, ct_cols], method = "spearman"))
  cor_list[[sl]] <- cmat

  # (D) 近端空间配体-受体互作得分（<= 130 um 紧邻 Visium spots 几何均值）
  xy_c <- as.matrix(df_s[, c("x_um", "y_um")])
  dmat <- as.matrix(dist(xy_c))
  adj  <- (dmat > 0 & dmat <= 130)
  deg  <- pmax(rowSums(adj), 1)
  adj_norm <- adj / deg  # 行归一化邻域平均

  # 仅在 C1QB+ TAM 富集 spot（前 25% TAM_C1QB_total）检验近端互作强度
  hi_idx <- which(df_s$TAM_C1QB_total >= quantile(df_s$TAM_C1QB_total, 0.75))
  for (r in seq_len(nrow(lr_pairs))) {
    lig <- lr_pairs$ligand[r]
    rec <- lr_pairs$receptor[r]
    if (lig %in% rownames(sp$norm) && rec %in% rownames(sp$norm)) {
      lv <- as.numeric(sp$norm[lig, common_s])
      rv <- as.numeric(sp$norm[rec, common_s])
      rv_nb <- as.numeric(adj_norm %*% rv)
      score_all <- sqrt(lv * rv_nb)
      lr_list[[length(lr_list) + 1]] <- tibble(
        slice = sl, patient = pat, region = reg,
        pathway = lr_pairs$pathway[r], ligand = lig, receptor = rec,
        mean_score_C1QB_niche = mean(score_all[hi_idx]),
        mean_score_other      = mean(score_all[-hi_idx]),
        enrichment_ratio      = (mean(score_all[hi_idx]) + 1e-4) / (mean(score_all[-hi_idx]) + 1e-4)
      )
    }
  }
  rm(sp, dmat, adj, adj_norm); gc()
}

# ---------- 5. 保存全部定量汇总表 ----------
spots_all <- bind_rows(all_spot_df)
moran_df  <- bind_rows(moran_list) %>% mutate(p_adj = p.adjust(p_value, method = "BH"))
lr_df     <- bind_rows(lr_list)

fwrite(spots_all, file.path(OUT_DIR, "GSE237183_8slices_spots_RCTD.csv"))
fwrite(moran_df,  file.path(OUT_DIR, "GSE237183_MoransI_results.csv"))
fwrite(lr_df,     file.path(OUT_DIR, "GSE237183_spatial_LR_niche.csv"))

cat("\n=== Moran's I Summary for C1QB across 8 slices ===\n")
print(moran_df %>% filter(gene == "C1QB") %>% select(slice, region, morans_I, p_adj))

# ---------- 6. 出版级图 Fig3：4 例配对患者空间映射 (C1QB + TAM_C1QB_total + Mg_Homeostatic) ----------
plot_sp_panel <- function(df, col_name, title_txt, palette_cols, lims = NULL) {
  vals <- df[[col_name]]
  if (is.null(lims)) {
    q98 <- quantile(vals, 0.98, na.rm = TRUE)
    lims <- c(0, max(q98, 0.05))
  }
  df$v <- pmin(pmax(vals, lims[1]), lims[2])
  ggplot(df, aes(x = x_um, y = y_um, color = v)) +
    geom_point(size = 0.85) +
    coord_fixed() +
    scale_color_gradientn(colours = palette_cols, limits = lims, name = NULL) +
    ggtitle(title_txt) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 9, face = "bold"),
      legend.key.width = unit(0.25, "cm"),
      legend.key.height = unit(0.8, "cm"),
      legend.text = element_text(size = 7),
      plot.margin = margin(2, 2, 2, 2)
    )
}

pal_red   <- c("#F2F2F2", "#F3D1DC", "#E6557C", "#C21846", "#8B0029")
pal_blue  <- c("#FFFFD9", "#7FCDBB", "#1D91C0", "#225EA8", "#081D58")
pal_green <- c("#F7FCF5", "#A1D99B", "#41AB5D", "#006D2C")

# 精选 2 对最典型配对患者（ZH881 与 ZH1007，共 4 张切片 × 3 指标 = 12 子图）做主图，全部 8 张另存补充图
make_grid_fig <- function(slice_vec, out_prefix, w_in, h_in) {
  row_plots <- list()
  for (sl in slice_vec) {
    df_sl <- spots_all %>% filter(slice == sl)
    reg_lbl <- unique(df_sl$region)
    mi_c1qb <- moran_df %>% filter(slice == sl, gene == "C1QB") %>% pull(morans_I)
    p1 <- plot_sp_panel(df_sl, "expr_C1QB",
                        sprintf("%s (%s)\nC1QB (I=%.2f)", sl, ifelse(reg_lbl == "Core_Necrotic", "Core", "Edge"), mi_c1qb),
                        pal_red)
    p2 <- plot_sp_panel(df_sl, "TAM_C1QB_total", "C1QB+ TAM (RCTD)", pal_blue, lims = c(0, 0.55))
    p3 <- plot_sp_panel(df_sl, "Mg_Homeostatic", "Homeostatic Mg (RCTD)", pal_green, lims = c(0, 0.55))
    row_plots[[length(row_plots) + 1]] <- (p1 | p2 | p3)
  }
  fig <- wrap_plots(row_plots, ncol = 1)
  ggsave(file.path(OUT_DIR, paste0(out_prefix, ".png")), fig, width = w_in, height = h_in, dpi = 300, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(out_prefix, ".pdf")), fig, width = w_in, height = h_in, bg = "white")
}

make_grid_fig(c("zh881t1", "zh881inf", "zh1007nec", "zh1007inf"), "Fig3_Spatial_Core_vs_Edge_Paired", 10.5, 12.5)
make_grid_fig(c("zh916t1", "zh916inf", "zh1019t1", "zh1019inf"),  "FigS3_Spatial_Validation_Paired",  10.5, 12.5)

# ---------- 7. 出版级图 Fig4：核心 vs 浸润边缘定量对比 + 空间共定位热图 + 近端 L-R 气泡图 ----------
# (A) 4 例配对患者 Core vs Edge 细胞比例配对图
slice_summary <- spots_all %>%
  group_by(slice, patient, region) %>%
  summarise(
    C1QB_expr       = mean(expr_C1QB),
    TAM_C1QB_total  = mean(TAM_C1QB_total),
    TAM_C1QB_CD163  = mean(TAM_C1QB_CD163),
    TAM_C1QB_SPP1   = mean(TAM_C1QB_SPP1),
    TAM_C1QB_MKI67  = mean(TAM_C1QB_MKI67),
    Mg_Homeostatic  = mean(Mg_Homeostatic),
    Mono_VCAN_VEGFA = mean(Mono_VCAN_VEGFA),
    .groups = "drop"
  )
fwrite(slice_summary, file.path(OUT_DIR, "GSE237183_slice_paired_summary.csv"))

pair_long <- slice_summary %>%
  select(patient, region, C1QB_expr, TAM_C1QB_total, TAM_C1QB_CD163, TAM_C1QB_SPP1, Mg_Homeostatic, Mono_VCAN_VEGFA) %>%
  pivot_longer(-c(patient, region), names_to = "metric", values_to = "value") %>%
  mutate(region = factor(region, levels = c("Infiltrative_Edge", "Core_Necrotic"),
                         labels = c("Infiltrative\nEdge", "Core /\nNecrotic")))

p4A <- ggplot(pair_long, aes(x = region, y = value, color = region)) +
  geom_line(aes(group = patient), color = "grey65", linewidth = 0.6) +
  geom_point(size = 2.8) +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  scale_color_manual(values = c("#3B9AB2", "#C21846")) +
  stat_compare_means(method = "t.test", paired = TRUE, label = "p.format", size = 3) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    strip.background = element_rect(fill = "#F5F5F5", color = "black"),
    strip.text = element_text(face = "bold", size = 8.5),
    axis.title.x = element_blank()
  ) +
  labs(y = "Mean RCTD Weight / Expression", title = "Paired Core/Necrotic vs. Infiltrative Edge (n = 4 GBM patients)")

# (B) 8 切片平均空间共定位 Spearman 热图
mean_cor <- Reduce("+", cor_list) / length(cor_list)
png(file.path(OUT_DIR, "Fig4B_Spatial_Colocalization_Heatmap.png"), width = 2000, height = 1800, res = 300)
hm_cor <- Heatmap(
  mean_cor, name = "Mean\nSpearman r",
  col = colorRamp2(c(-0.5, 0, 0.5), c("#2166AC", "white", "#B2182B")),
  rect_gp = gpar(col = "white", lwd = 0.8),
  row_names_gp = gpar(fontsize = 9),
  column_names_gp = gpar(fontsize = 9),
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.text(sprintf("%.2f", mean_cor[i, j]), x, y, gp = gpar(fontsize = 7))
  }
)
draw(hm_cor)
dev.off()

# (C) 近端空间配体-受体互作在 C1QB+ TAM 生态位的富集气泡图（黑描边 YlGnBu 参考图风格）
lr_sum <- lr_df %>%
  group_by(pathway, region) %>%
  summarise(
    mean_score = mean(mean_score_C1QB_niche),
    mean_enrich = mean(enrichment_ratio),
    .groups = "drop"
  ) %>%
  mutate(
    region = factor(region, levels = c("Infiltrative_Edge", "Core_Necrotic"),
                    labels = c("Infiltrative Edge", "Core / Necrotic"))
  )

p4C <- ggplot(lr_sum, aes(x = region, y = reorder(pathway, mean_score))) +
  geom_point(aes(size = mean_score, fill = mean_enrich), shape = 21, color = "black", stroke = 0.4) +
  scale_fill_gradientn(
    colours = c("#FFFFD9", "#7FCDBB", "#1D91C0", "#081D58"),
    name = "C1QB+ Niche\nEnrichment"
  ) +
  scale_size_continuous(range = c(2.5, 7), name = "Spatial L-R\nScore") +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.title = element_blank(),
    axis.text.y = element_text(color = "black", size = 9),
    axis.text.x = element_text(color = "black", size = 9, face = "bold")
  ) +
  ggtitle("Spatial Proximity L-R Signaling\nin C1QB+ TAM Niches (<=130 um)")

fig4_comb <- (p4A | p4C) + plot_layout(widths = c(1.55, 1.0)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13, face = "bold"))

ggsave(file.path(OUT_DIR, "Fig4_Spatial_Niche_and_LR.png"), fig4_comb, width = 15, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Fig4_Spatial_Niche_and_LR.pdf"), fig4_comb, width = 15, height = 6.5, bg = "white")

message("\n[空转全流程完成] 全部结果与图表已保存至: ", OUT_DIR)
