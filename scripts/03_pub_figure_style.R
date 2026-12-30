# ==============================================================================
# 03_pub_figure_style.R
# 严格按参考图视觉风格绘制出版级单细胞主图（不改变我们的脑胶质瘤 C1QB+ 分析主线）：
#   - 风格1: 纯白无框 UMAP + 左下角 L 形箭头轴 + 虚线轮廓圈出髓系区域
#   - 风格2: 浅灰底 + 灰线密度等高线勾边 + 绯红/洋红渐变 FeaturePlot (Panel B & D)
#   - 风格3: Spectral (0-1) 连续评分 UMAP (Panel C)
#   - 风格4: 左侧髓系细分 UMAP + 右侧黑边矩形 + shape=21 黑描边 YlGnBu 气泡图 (Panel E)
# ==============================================================================

rm(list = ls())
gc()

PROJECT_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
IN_ALL      <- file.path(PROJECT_DIR, "results", "01_qc_merge", "scRNA_all_annotated.rds")
IN_MYE      <- file.path(PROJECT_DIR, "results", "02_myeloid", "myeloid_processed.rds")
OUT_DIR     <- file.path(PROJECT_DIR, "results", "03_pub_figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(RColorBrewer)
  library(scales)
})

# ---------- 通用工具：左下角迷你 L 形箭头 UMAP 坐标轴 ----------
add_corner_axes <- function(p, umap_df, x_col = "umap_1", y_col = "umap_2",
                            frac = 0.16, text_size = 3.0) {
  xr <- range(umap_df[[x_col]], na.rm = TRUE)
  yr <- range(umap_df[[y_col]], na.rm = TRUE)
  dx <- diff(xr)
  dy <- diff(yr)
  x0 <- xr[1] - 0.04 * dx
  y0 <- yr[1] - 0.04 * dy
  x1 <- x0 + frac * dx
  y1 <- y0 + frac * dy

  p +
    annotate("segment", x = x0, xend = x1, y = y0, yend = y0,
             linewidth = 0.5, color = "black",
             arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
    annotate("segment", x = x0, xend = x0, y = y0, yend = y1,
             linewidth = 0.5, color = "black",
             arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
    annotate("text", x = (x0 + x1) / 2, y = y0 - 0.035 * dy, label = "UMAP1",
             size = text_size, color = "black") +
    annotate("text", x = x0 - 0.035 * dx, y = (y0 + y1) / 2, label = "UMAP2",
             size = text_size, angle = 90, color = "black") +
    coord_cartesian(
      xlim = c(x0 - 0.06 * dx, xr[2] + 0.03 * dx),
      ylim = c(y0 - 0.06 * dy, yr[2] + 0.03 * dy),
      clip = "off"
    ) +
    theme_void() +
    theme(plot.margin = margin(6, 6, 10, 10))
}

# ---------- 通用工具：灰线密度等高线 + 绯红/洋红渐变 FeaturePlot ----------
plot_contour_feature <- function(df_umap, expr_vec, gene_title, pt_size = 0.12,
                                 show_legend = FALSE, min_expr = 0.6) {
  df <- df_umap
  df$expr <- as.numeric(expr_vec)
  pos_vals <- df$expr[df$expr > min_expr]
  q99 <- if (length(pos_vals) > 10) quantile(pos_vals, 0.99, na.rm = TRUE) else max(df$expr, 1)
  if (is.na(q99) || q99 <= min_expr) q99 <- max(df$expr, 1)
  df$expr_cap <- pmin(pmax(df$expr - min_expr, 0) / (q99 - min_expr + 1e-6), 1)
  df_pos <- df %>% filter(expr_cap > 0.05) %>% arrange(expr_cap)

  p <- ggplot(df, aes(x = umap_1, y = umap_2)) +
    geom_point(color = "#E5E5E5", size = pt_size, alpha = 0.85) +
    stat_density_2d(color = "#C4C4C4", linewidth = 0.22, bins = 6, h = c(2.0, 2.0)) +
    geom_point(data = df_pos, aes(color = expr_cap), size = pt_size * 1.15) +
    scale_color_gradientn(
      colours = c("#F3D1DC", "#E6557C", "#C21846", "#8B0029"),
      limits = c(0, 1),
      breaks = c(0.05, 0.95),
      labels = c("Min", "Max"),
      name = NULL
    ) +
    ggtitle(gene_title) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10, margin = margin(b = 2)),
      legend.position = if (show_legend) "bottom" else "none",
      legend.key.width = unit(1.0, "cm"),
      legend.key.height = unit(0.22, "cm"),
      legend.text = element_text(size = 8),
      plot.margin = margin(2, 6, 4, 2)
    )
  p
}

# ==============================================================================
# PART 1: 全图谱 Fig1 (Panel A + B + C + D)
# ==============================================================================
message(">>> 读取三队列全图谱对象...")
scRNA <- readRDS(IN_ALL)

# 过滤掉极少量混杂簇用于干净展示
sc_plot <- subset(scRNA, subset = celltype != "Myeloid_Endo_mix")
sc_plot$celltype <- factor(
  sc_plot$celltype,
  levels = c("Myeloid", "Glioma", "T/NK", "Oligodendrocyte", "Endothelial", "Pericyte/SMC")
)

# 计算补体/髓系不良预后程序评分（0-1 归一化，用于 Panel C）
comp_genes <- list(c("C1QA", "C1QB", "C1QC", "APOE", "TREM2", "CD163", "MSR1", "SPP1"))
sc_plot <- AddModuleScore(sc_plot, features = comp_genes, name = "C1Q_Program")

umap_all <- as.data.frame(Embeddings(sc_plot, "umap"))
colnames(umap_all) <- c("umap_1", "umap_2")
umap_all$celltype <- sc_plot$celltype
umap_all$C1Q_score <- scales::rescale(sc_plot$C1Q_Program1, to = c(0, 1))

# 提取用于绘图的表达量（123k 细胞抽样 45k 细胞画散点以保证 PDF/PNG 丝滑清晰且无损分布）
set.seed(123)
idx_plot <- sample(seq_len(nrow(umap_all)), min(45000, nrow(umap_all)))
umap_sub <- umap_all[idx_plot, , drop = FALSE]
data_mat <- GetAssayData(sc_plot, assay = "RNA", layer = "data")

# 高级低饱和度配色（参考图风格：焦点髓系用通透蓝青色，其余大群柔和红/绿/紫/橙）
pal_major <- c(
  "Myeloid"         = "#3B9AB2",
  "Glioma"          = "#D64541",
  "T/NK"            = "#E69F45",
  "Oligodendrocyte" = "#7B68A8",
  "Endothelial"     = "#4DAF6A",
  "Pericyte/SMC"    = "#9C7A97"
)

# 计算 Myeloid 岛的凸包虚线轮廓（只取核心 97% 密度的点避免离群点拉扯虚线）
mye_pts <- umap_sub %>% filter(celltype == "Myeloid")
qx <- quantile(mye_pts$umap_1, c(0.01, 0.99))
qy <- quantile(mye_pts$umap_2, c(0.01, 0.99))
mye_core <- mye_pts %>% filter(umap_1 >= qx[1], umap_1 <= qx[2], umap_2 >= qy[1], umap_2 <= qy[2])
hull_idx <- chull(mye_core$umap_1, mye_core$umap_2)
mye_hull <- mye_core[c(hull_idx, hull_idx[1]), , drop = FALSE]

# Panel A: 全局 UMAP + 虚线勾出 Myeloid 区域
pA_base <- ggplot(umap_sub, aes(x = umap_1, y = umap_2, color = celltype)) +
  geom_point(size = 0.18, alpha = 0.85) +
  geom_path(data = mye_hull, aes(x = umap_1, y = umap_2),
            inherit.aes = FALSE, linetype = "dashed", color = "#222222", linewidth = 0.6) +
  scale_color_manual(values = pal_major, name = "Cell Type") +
  guides(color = guide_legend(override.aes = list(size = 3.2, alpha = 1)))
pA <- add_corner_axes(pA_base, umap_sub) +
  theme(
    legend.position = c(0.88, 0.16),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9)
  )

# Panel B: C1QB 等高线绯红表达图
pB <- plot_contour_feature(umap_sub, data_mat["C1QB", idx_plot], "C1QB", pt_size = 0.14, show_legend = FALSE)

# Panel C: C1Q+ 髓系程序连续评分 (Spectral 0-1)
pC_base <- ggplot(umap_sub %>% arrange(C1Q_score), aes(x = umap_1, y = umap_2, color = C1Q_score)) +
  geom_point(size = 0.15, alpha = 0.9) +
  scale_color_gradientn(
    colours = rev(brewer.pal(11, "Spectral")),
    limits = c(0, 1),
    name = "C1Q\nScore"
  )
pC <- add_corner_axes(pC_base, umap_sub, frac = 0.18, text_size = 2.6) +
  theme(
    legend.position = "right",
    legend.key.width = unit(0.28, "cm"),
    legend.key.height = unit(1.4, "cm"),
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 7.5)
  )

# Panel D: 3x3 经典大群 Marker 等高线绯红表达图
genes_D <- c("PECAM1", "PDGFRB", "PTPRC", "GFAP", "OLIG2", "MBP", "CD3D", "C1QA", "SPP1")
plots_D <- lapply(seq_along(genes_D), function(i) {
  g <- genes_D[i]
  plot_contour_feature(umap_sub, data_mat[g, idx_plot], g, pt_size = 0.10, show_legend = (i == 8))
})
pD <- wrap_plots(plots_D, ncol = 3)

fig1 <- (pA | (pB / pC) | pD) +
  plot_layout(widths = c(1.35, 0.72, 1.25)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D"))) &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(file.path(OUT_DIR, "Fig1_Global_Atlas_Style.png"), fig1, width = 16, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Fig1_Global_Atlas_Style.pdf"), fig1, width = 16, height = 7.5, bg = "white")
rm(scRNA, sc_plot, data_mat, umap_all, umap_sub); gc()

# ==============================================================================
# PART 2: 髓系细分 Fig2 (Panel E 左 UMAP + 右黑框 YlGnBu 气泡图)
# ==============================================================================
message(">>> 读取三队列髓系细分对象...")
mye <- readRDS(IN_MYE)

# 基于三队列髓系 DotPlot + Ro/e 的客观生物学命名（双/特征基因命名法）
mye_map <- c(
  "0"  = "Mg_P2RY12",
  "1"  = "Mg_C1QB_LGG",
  "2"  = "TAM_C1QB_CD163",
  "3"  = "TAM_C1QB_Trans",
  "4"  = "TAM_CD14_CX3CR1",
  "5"  = "Mono_VCAN_VEGFA",
  "6"  = "TAM_C1QB_SPP1",
  "7"  = "TAM_C1QB_MKI67",
  "8"  = "Mg_Homeostatic_1",
  "9"  = "Mg_Homeostatic_2",
  "10" = "Neu_FCGR3B",
  "11" = "TAM_C1QB_TREM2",
  "12" = "TAM_APOE_Mix",
  "13" = "TAM_C1QB_APOE"
)
mye$cell_subtypes <- factor(
  unname(mye_map[as.character(mye$seurat_clusters)]),
  levels = c(
    "Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2", "Mg_C1QB_LGG",
    "TAM_C1QB_Trans", "TAM_CD14_CX3CR1", "TAM_C1QB_CD163", "TAM_C1QB_SPP1",
    "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "TAM_APOE_Mix",
    "Mono_VCAN_VEGFA", "Neu_FCGR3B"
  )
)
saveRDS(mye, IN_MYE, compress = FALSE)

grp_col <- "cell_subtypes"
Idents(mye) <- grp_col
grps <- levels(mye$cell_subtypes)

# 优雅多色板（参考图 Panel E 风格）
pal_mye <- colorRampPalette(c(
  "#66C2C7", "#3B8EA5", "#2B5C8F", "#5FB878", "#C84B59",
  "#8C6BB1", "#E69F45", "#4393C3", "#A6D854", "#D95F02",
  "#7570B3", "#E7298A", "#66A61E", "#666666"
))(length(grps))
names(pal_mye) <- grps

umap_mye <- as.data.frame(Embeddings(mye, "umap"))
colnames(umap_mye) <- c("umap_1", "umap_2")
umap_mye$group <- factor(mye@meta.data[[grp_col]], levels = grps)

set.seed(123)
idx_m <- sample(seq_len(nrow(umap_mye)), min(35000, nrow(umap_mye)))
umap_mye_sub <- umap_mye[idx_m, , drop = FALSE]

pE_left_base <- ggplot(umap_mye_sub, aes(x = umap_1, y = umap_2, color = group)) +
  geom_point(size = 0.22, alpha = 0.85) +
  scale_color_manual(values = pal_mye) +
  theme(legend.position = "none")
pE_left <- add_corner_axes(pE_left_base, umap_mye_sub) + theme(legend.position = "none")

# Panel E 右侧：参考图风格的黑框 + 黑描边圆点 + YlGnBu (0-1) DotPlot
dot_genes <- c(
  "P2RY12", "TMEM119", "CX3CR1", "NAV3",
  "C1QA", "C1QB", "C1QC", "APOE", "TREM2", "MSR1", "CD163", "MRC1",
  "SPP1", "VEGFA", "BNIP3", "ADM", "GPNMB",
  "VCAN", "FCN1", "S100A8", "S100A9", "CD14",
  "FCGR3B", "CXCR2", "CSF3R",
  "CD1C", "FCER1A", "CLEC9A",
  "MKI67", "TOP2A", "STMN1"
)
dot_genes <- intersect(dot_genes, rownames(mye))

dp_raw <- DotPlot(mye, features = dot_genes, group.by = grp_col)$data
dp_df <- dp_raw %>%
  group_by(features.plot) %>%
  mutate(mean_norm = scales::rescale(avg.exp, to = c(0, 1))) %>%
  ungroup() %>%
  mutate(
    id = factor(id, levels = rev(grps)),
    features.plot = factor(features.plot, levels = dot_genes)
  )

# 左侧对齐的彩色圆点标签列
lbl_df <- data.frame(
  id = factor(grps, levels = rev(grps)),
  x = 1
)
pE_dots <- ggplot(lbl_df, aes(x = x, y = id, color = id)) +
  geom_point(size = 3.2) +
  scale_color_manual(values = pal_mye, guide = "none") +
  theme_void() +
  theme(
    axis.text.y = element_text(size = 9.5, hjust = 1, color = "black", margin = margin(r = 4)),
    plot.margin = margin(5, 0, 5, 5)
  )

pE_right <- ggplot(dp_df, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = mean_norm), shape = 21, color = "black", stroke = 0.35) +
  scale_fill_gradientn(
    colours = c("#FFFFD9", "#EDF8B1", "#7FCDBB", "#1D91C0", "#225EA8", "#081D58"),
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    name = "Mean expression\nin group"
  ) +
  scale_size_continuous(
    range = c(0.6, 5.2),
    breaks = c(20, 40, 60, 80),
    name = "Fraction of cells\nin group (%)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8.5, color = "black"),
    legend.position = "right",
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8)
  )

fig2 <- (pE_left | pE_dots | pE_right) +
  plot_layout(widths = c(1.10, 0.55, 2.35))

ggsave(file.path(OUT_DIR, "Fig2_Myeloid_Style.png"), fig2, width = 17.5, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Fig2_Myeloid_Style.pdf"), fig2, width = 17.5, height = 6.5, bg = "white")

message("\n[出版级风格出图完成] 输出目录: ", OUT_DIR)
