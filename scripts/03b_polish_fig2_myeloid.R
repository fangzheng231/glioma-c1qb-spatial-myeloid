#!/usr/bin/env Rscript
# 03b_polish_fig2_myeloid.R
# Upgrade Fig2_Myeloid_Style with a refined Nature/Cell biological color palette
# and a wider, well-proportioned UMAP layout.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

BASE_DIR <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
IN_MYE   <- file.path(BASE_DIR, "results/02_myeloid/myeloid_processed.rds")
OUT_DIR  <- file.path(BASE_DIR, "results/03_pub_figures")

mye <- readRDS(IN_MYE)
grp_col <- "cell_subtypes"
Idents(mye) <- grp_col
grps <- levels(mye$cell_subtypes)

# Curated Nature/Cell biological color families:
# Homeostatic Microglia (Cool Sky-Blue-Mint) | C1QB+ TAM Continuum (Warm Apricot-Coral-Crimson-Rose-Violet) | Mono/Neu (Teal/Slate)
pal_mye <- c(
  "Mg_P2RY12"        = "#8ECAE6",
  "Mg_Homeostatic_1" = "#4EA8DE",
  "Mg_Homeostatic_2" = "#2B6CB0",
  "Mg_C1QB_LGG"      = "#52B788",
  "TAM_C1QB_Trans"   = "#F4A261",
  "TAM_CD14_CX3CR1"  = "#9D8DF1",
  "TAM_C1QB_CD163"   = "#E76F51",
  "TAM_C1QB_SPP1"    = "#D62828",
  "TAM_C1QB_TREM2"   = "#E56B6F",
  "TAM_C1QB_APOE"    = "#B56576",
  "TAM_C1QB_MKI67"   = "#7B2CBF",
  "TAM_APOE_Mix"     = "#E9C46A",
  "Mono_VCAN_VEGFA"  = "#2A9D8F",
  "Neu_FCGR3B"       = "#64748B"
)
pal_mye <- pal_mye[grps]

add_corner_axes <- function(p, df_xy) {
  xr <- range(df_xy$umap_1, na.rm = TRUE)
  yr <- range(df_xy$umap_2, na.rm = TRUE)
  dx <- diff(xr); dy <- diff(yr)
  x0 <- xr[1] - 0.03 * dx; y0 <- yr[1] - 0.03 * dy
  p +
    annotate("segment", x = x0, xend = x0 + 0.16 * dx, y = y0, yend = y0,
             arrow = arrow(length = unit(0.16, "cm"), type = "closed"), linewidth = 0.65, color = "#111827") +
    annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + 0.16 * dy,
             arrow = arrow(length = unit(0.16, "cm"), type = "closed"), linewidth = 0.65, color = "#111827") +
    annotate("text", x = x0 + 0.08 * dx, y = y0 - 0.042 * dy, label = "UMAP1", size = 3.2, fontface = "bold", color = "#111827") +
    annotate("text", x = x0 - 0.045 * dx, y = y0 + 0.08 * dy, label = "UMAP2", size = 3.2, fontface = "bold", angle = 90, color = "#111827") +
    coord_cartesian(xlim = c(xr[1] - 0.09 * dx, xr[2] + 0.03 * dx),
                    ylim = c(yr[1] - 0.09 * dy, yr[2] + 0.03 * dy), clip = "off") +
    theme_void()
}

umap_mye <- as.data.frame(Embeddings(mye, "umap"))
colnames(umap_mye) <- c("umap_1", "umap_2")
umap_mye$group <- factor(mye@meta.data[[grp_col]], levels = grps)

set.seed(123)
idx_m <- sample(seq_len(nrow(umap_mye)), min(40000, nrow(umap_mye)))
umap_mye_sub <- umap_mye[idx_m, , drop = FALSE]

pE_left_base <- ggplot(umap_mye_sub, aes(x = umap_1, y = umap_2, color = group)) +
  geom_point(size = 0.30, alpha = 0.88) +
  scale_color_manual(values = pal_mye) +
  theme(legend.position = "none")
pE_left <- add_corner_axes(pE_left_base, umap_mye_sub) +
  theme(legend.position = "none", plot.margin = margin(8, 10, 8, 8))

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

lbl_df <- data.frame(id = factor(grps, levels = rev(grps)), x = 1)
pE_dots <- ggplot(lbl_df, aes(x = x, y = id, color = id)) +
  geom_point(size = 3.6) +
  scale_color_manual(values = pal_mye, guide = "none") +
  theme_void() +
  theme(
    axis.text.y = element_text(size = 9.5, hjust = 1, color = "#111827", margin = margin(r = 5)),
    plot.margin = margin(5, 2, 5, 2)
  )

pE_right <- ggplot(dp_df, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = mean_norm), shape = 21, color = "#1F2937", stroke = 0.35) +
  scale_fill_gradientn(
    colours = c("#FFFFD9", "#EDF8B1", "#7FCDBB", "#1D91C0", "#225EA8", "#081D58"),
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    name = "Mean expression\nin group"
  ) +
  scale_size_continuous(
    range = c(0.7, 5.2),
    breaks = c(20, 40, 60, 80),
    name = "Fraction of cells\nin group (%)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "#111827", fill = NA, linewidth = 0.8),
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8.6, color = "#111827"),
    legend.position = "right",
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8)
  )

# Wider UMAP proportion (1.65 vs 0.52 vs 2.25) so UMAP is spacious and natural
fig2 <- (pE_left | pE_dots | pE_right) +
  plot_layout(widths = c(1.65, 0.50, 2.25))

ggsave(file.path(OUT_DIR, "Fig2_Myeloid_Style.png"), fig2, width = 19.2, height = 6.6, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Fig2_Myeloid_Style.pdf"), fig2, width = 19.2, height = 6.6, bg = "white")
message("Saved upgraded Fig2_Myeloid_Style.png & .pdf successfully.")
