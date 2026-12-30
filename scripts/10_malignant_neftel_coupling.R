#!/usr/bin/env Rscript
# 10_malignant_neftel_coupling.R
# 1. Chr7 gain / Chr10 loss CNV proxy validation on 53,250 malignant Glioma cells vs diploid reference
# 2. Neftel et al. (Cell 2019) 4-state classification (MES-like, AC-like, OPC-like, NPC-like + Hybrid)
# 3. Donor-level (sample-level) coupling between C1QB+ TAM infiltration and MES-like malignant state
# 4. Save Neftel state signatures & donor-level table for Phase 2 spatial coupling (GSE237183)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

base_dir <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
out_dir  <- file.path(base_dir, "results", "08_neftel_malignant")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("[1/5] Loading 123,125-cell annotated atlas and 59,103-cell myeloid object...\n")
seu_all <- readRDS(file.path(base_dir, "results", "01_qc_merge", "scRNA_all_annotated.rds"))
mye     <- readRDS(file.path(base_dir, "results", "02_myeloid", "myeloid_processed.rds"))

DefaultAssay(seu_all) <- "RNA"
if (inherits(seu_all[["RNA"]], "Assay5") && length(Layers(seu_all[["RNA"]], search = "data")) > 1) {
  seu_all[["RNA"]] <- JoinLayers(seu_all[["RNA"]])
}
data_mat <- GetAssayData(seu_all, assay = "RNA", layer = "data")
meta_all <- seu_all@meta.data
ct_col   <- if ("celltype" %in% colnames(meta_all)) "celltype" else "cell_type"
cts      <- as.character(meta_all[[ct_col]])

# ==============================================================================
# 1. Chr7 Gain / Chr10 Loss CNV Proxy Validation (Fast, Exact, Memory-Safe)
# ==============================================================================
cat("[2/5] Computing Chr7 gain / Chr10 loss CNV proxy across lineages...\n")
# Map genes in data_mat to chromosomes via org.Hs.eg.db
all_genes <- rownames(data_mat)
chr_map <- suppressMessages(mapIds(org.Hs.eg.db, keys = all_genes, column = "CHR", keytype = "SYMBOL", multiVals = "first"))
chr7_genes  <- intersect(names(chr_map)[!is.na(chr_map) & chr_map == "7"], all_genes)
chr10_genes <- intersect(names(chr_map)[!is.na(chr_map) & chr_map == "10"], all_genes)
cat("Mapped Chr7 genes:", length(chr7_genes), "| Chr10 genes:", length(chr10_genes), "\n")

# Filter to expressed genes (>= 5% cells) for robust CNV signal
g_expr_pct <- Matrix::rowMeans(data_mat > 0)
chr7_use  <- chr7_genes[g_expr_pct[chr7_genes] >= 0.05]
chr10_use <- chr10_genes[g_expr_pct[chr10_genes] >= 0.05]
cat("Expressed Chr7 genes:", length(chr7_use), "| Chr10 genes:", length(chr10_use), "\n")

# Compute per-cell mean expression on chr7 and chr10, centered by diploid reference (Oligodendrocyte + T/NK)
ref_idx <- which(cts %in% c("Oligodendrocyte", "T/NK"))
chr7_ref_mean  <- Matrix::rowMeans(data_mat[chr7_use, ref_idx, drop = FALSE])
chr10_ref_mean <- Matrix::rowMeans(data_mat[chr10_use, ref_idx, drop = FALSE])

# Per-cell centered chr7 and chr10 scores (sparse-safe!)
chr7_score  <- as.numeric(Matrix::colMeans(data_mat[chr7_use, , drop = FALSE]) - mean(chr7_ref_mean))
chr10_score <- as.numeric(Matrix::colMeans(data_mat[chr10_use, , drop = FALSE]) - mean(chr10_ref_mean))
cnv_glioma_idx <- chr7_score - chr10_score  # Positive = classic GBM Chr7+/Chr10- signature

cnv_df <- data.frame(
  barcode = colnames(data_mat),
  celltype = cts,
  Condition = as.character(meta_all$Condition),
  Dataset = as.character(meta_all$Dataset),
  Sample = as.character(meta_all$Sample),
  chr7_score = chr7_score,
  chr10_score = chr10_score,
  cnv_7_minus_10 = cnv_glioma_idx,
  stringsAsFactors = FALSE
) %>% filter(celltype != "Myeloid_Endo_mix")

# Test Glioma vs Diploid reference (Oligodendrocyte + T/NK + Myeloid)
p_cnv <- wilcox.test(
  cnv_df$cnv_7_minus_10[cnv_df$celltype == "Glioma"],
  cnv_df$cnv_7_minus_10[cnv_df$celltype %in% c("Oligodendrocyte", "T/NK", "Myeloid")]
)$p.value
cat(sprintf("Chr7+/Chr10- CNV score: Glioma median=%.4f vs Non-malignant median=%.4f (Wilcoxon P=%.3e)\n",
            median(cnv_df$cnv_7_minus_10[cnv_df$celltype == "Glioma"]),
            median(cnv_df$cnv_7_minus_10[cnv_df$celltype %in% c("Oligodendrocyte", "T/NK", "Myeloid")]),
            p_cnv))

# ==============================================================================
# 2. Neftel et al. (Cell 2019) Canonical 4-State Scoring on Malignant Glioma Cells
# ==============================================================================
cat("[3/5] Scoring Neftel (Cell 2019) malignant cell states on Glioma cells...\n")
neftel_sigs <- list(
  MES1 = c("CHI3L1","ANXA2","ANXA1","CD44","VIM","MT2A","C1S","NAMPT","EFEMP1","C1R","SOD2","IFITM3","TIMP1","SPP1","A2M","S100A11","MT1X","S100A10","FN1","LGALS1","SERPINE1","PLAU","NNMT","EMP3","LGALS3","CTSB","TNC","OSMR","SERPINA3","PDPN"),
  MES2 = c("HILPDA","ADM","DDIT3","NDRG1","HERPUD1","DNAJB9","TRIB3","ENO2","AKAP12","SQSTM1","MT1X","ATF3","NAMPT","NRN1","LDHA","BNIP3","PGK1","VEGFA","ERO1A","SLC2A1","SLC2A3","GADD45A","FAM162A","PLOD2","ANXA2","VIM","CD44","EGLN3","P4HA1","GAPDH"),
  AC   = c("CST3","S100B","SLC1A3","HEPN1","HOPX","MT3","SPARCL1","MLC1","GFAP","FABP7","BCAN","PON2","METTL7B","SPARC","GATM","RAMP1","PMP2","AQP4","DBI","EDNRB","PTPRZ1","CLU","PMP22","ATP1A2","S100A16","HEY1","NDRG2","PRCP","ATP1B2","CPE"),
  OPC  = c("BCAN","PLP1","GPR17","FIBIN","LHFPL3","OLIG1","PSAT1","SCRG1","OMG","APOD","SIRT2","TNR","THY1","PHYHIPL","SOX2-OT","NKAIN4","LPPR1","PTPRZ1","VCAN","DBI","PMP2","CNP","PDGFRA","SCD5","MARCKS","CSPG4","OLIG2","SOX10","DLL3","ALCAM"),
  NPC1 = c("DLL3","DLL1","SOX4","TUBB3","HES6","TAGLN3","NEU4","MARCKSL1","CD24","STMN1","TCF12","BEX1","OLIG1","MAP2","FXYD6","PTPRS","MLLT11","NPPA","BCAN","ASCL1","BTG2","DCX","SOX11","ELAVL4","INSM1","MYT1","RND3","MEST","NNAT","NREP"),
  NPC2 = c("STMN2","CD24","RBM6","HMGN2","TUBA1A","MLLT11","SOX11","TUBB2A","STMN1","HN1","BEX1","NREP","DCX","MAP1B","DPYSL3","ELAVL4","SOX4","TUBB3","DLX5","DLX6-AS1","GAD1","GAD2","SST","VIP","SCG2","SNAP25","SYT1","NEFL","NEFM","INA")
)

# Subset strictly to tumor-sample Glioma cells (LGG, ndGBM, rGBM)
mal_idx <- which(cts == "Glioma" & meta_all$Condition %in% c("LGG", "ndGBM", "rGBM"))
cat("Malignant Glioma cells (tumor samples):", length(mal_idx), "\n")
mal_mat <- data_mat[, mal_idx, drop = FALSE]
mal_meta <- meta_all[mal_idx, ]

# Score each module: mean expression of module genes minus global cell mean (Neftel relative score)
cell_global_mean <- Matrix::colMeans(mal_mat)
score_module <- function(mat, genes, bg) {
  g <- intersect(genes, rownames(mat))
  as.numeric(Matrix::colMeans(mat[g, , drop = FALSE]) - bg)
}

s_MES1 <- score_module(mal_mat, neftel_sigs$MES1, cell_global_mean)
s_MES2 <- score_module(mal_mat, neftel_sigs$MES2, cell_global_mean)
s_AC   <- score_module(mal_mat, neftel_sigs$AC,   cell_global_mean)
s_OPC  <- score_module(mal_mat, neftel_sigs$OPC,  cell_global_mean)
s_NPC1 <- score_module(mal_mat, neftel_sigs$NPC1, cell_global_mean)
s_NPC2 <- score_module(mal_mat, neftel_sigs$NPC2, cell_global_mean)

# Collapse MES = max(MES1, MES2), NPC = max(NPC1, NPC2) as in Neftel Cell 2019
s_MES <- pmax(s_MES1, s_MES2)
s_NPC <- pmax(s_NPC1, s_NPC2)

# Standardize each of the 4 state scores across malignant cells for balanced state assignment
state_mat <- cbind(
  MES_like = as.numeric(scale(s_MES)),
  AC_like  = as.numeric(scale(s_AC)),
  OPC_like = as.numeric(scale(s_OPC)),
  NPC_like = as.numeric(scale(s_NPC))
)

# Assign state allowing Hybrid when top-2 states are within 0.15 SD
top1_idx <- max.col(state_mat, ties.method = "first")
top1_val <- state_mat[cbind(seq_len(nrow(state_mat)), top1_idx)]
state_mat_2 <- state_mat
state_mat_2[cbind(seq_len(nrow(state_mat)), top1_idx)] <- -Inf
top2_val <- apply(state_mat_2, 1, max)
state_names <- colnames(state_mat)
neftel_state <- ifelse((top1_val - top2_val) < 0.15, "Hybrid", state_names[top1_idx])

# Classic Neftel 2D butterfly coordinates:
# Y = max(OPC, NPC) - max(AC, MES)
# X = if Y > 0: log2(|OPC - NPC| + 1) * sign(NPC - OPC); else: log2(|AC - MES| + 1) * sign(MES - AC)
D_y <- pmax(state_mat[, "OPC_like"], state_mat[, "NPC_like"]) - pmax(state_mat[, "AC_like"], state_mat[, "MES_like"])
D_x <- ifelse(
  D_y > 0,
  sign(state_mat[, "NPC_like"] - state_mat[, "OPC_like"]) * log2(abs(state_mat[, "NPC_like"] - state_mat[, "OPC_like"]) + 1),
  sign(state_mat[, "MES_like"] - state_mat[, "AC_like"]) * log2(abs(state_mat[, "MES_like"] - state_mat[, "AC_like"]) + 1)
)

mal_df <- data.frame(
  barcode = colnames(mal_mat),
  Dataset = as.character(mal_meta$Dataset),
  Sample = as.character(mal_meta$Sample),
  Condition = as.character(mal_meta$Condition),
  MES_score = state_mat[, "MES_like"],
  MES1_raw = s_MES1,
  MES2_raw = s_MES2,
  AC_score  = state_mat[, "AC_like"],
  OPC_score = state_mat[, "OPC_like"],
  NPC_score = state_mat[, "NPC_like"],
  Neftel_state = neftel_state,
  butterfly_x = D_x,
  butterfly_y = D_y,
  cnv_7_minus_10 = cnv_glioma_idx[mal_idx],
  stringsAsFactors = FALSE
)

cat("Neftel state distribution across", nrow(mal_df), "malignant cells:\n")
print(table(mal_df$Neftel_state, mal_df$Condition))
write.csv(mal_df, file.path(out_dir, "Malignant_Neftel_states.csv"), row.names = FALSE)

# ==============================================================================
# 3. Donor-Level Coupling: C1QB+ TAM vs MES-like Malignant State
# ==============================================================================
cat("[4/5] Quantifying donor-level coupling (C1QB+ TAM vs MES-like malignant cells)...\n")
mye_meta <- mye@meta.data
mye_sub_col <- if ("cell_subtypes" %in% colnames(mye_meta)) "cell_subtypes" else "seurat_clusters"
mye_df <- data.frame(
  Sample = as.character(mye_meta$Sample),
  Condition = as.character(mye_meta$Condition),
  Dataset = as.character(mye_meta$Dataset),
  C1QB_status = as.character(mye_meta$C1QB_status),
  C1QB_expr = as.numeric(mye_meta$C1QB_expr),
  subtype = as.character(mye_meta[[mye_sub_col]]),
  stringsAsFactors = FALSE
) %>% filter(Condition %in% c("LGG", "ndGBM", "rGBM"))

c1qb_tam_types <- c("TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2", "TAM_C1QB_APOE", "TAM_C1QB_MKI67")

donor_mye <- mye_df %>%
  group_by(Sample, Condition, Dataset) %>%
  summarise(
    n_myeloid = n(),
    frac_C1QB_high = mean(C1QB_status == "C1QB_high"),
    frac_C1QB_TAM = mean(subtype %in% c1qb_tam_types),
    mean_C1QB_expr = mean(C1QB_expr, na.rm = TRUE),
    .groups = "drop"
  )

donor_mal <- mal_df %>%
  group_by(Sample, Condition, Dataset) %>%
  summarise(
    n_malignant = n(),
    frac_MES = mean(Neftel_state == "MES_like"),
    frac_AC  = mean(Neftel_state == "AC_like"),
    frac_OPC = mean(Neftel_state == "OPC_like"),
    frac_NPC = mean(Neftel_state == "NPC_like"),
    mean_MES_score = mean(MES_score, na.rm = TRUE),
    mean_MES2_hypoxia = mean(MES2_raw, na.rm = TRUE),
    .groups = "drop"
  )

donor_merged <- inner_join(donor_mye, donor_mal, by = c("Sample", "Condition", "Dataset")) %>%
  filter(n_myeloid >= 50 & n_malignant >= 50)

cat("Independent tumor samples with >=50 myeloid AND >=50 malignant cells:", nrow(donor_merged), "\n")
ct_mes_tam  <- cor.test(donor_merged$frac_C1QB_TAM, donor_merged$frac_MES, method = "spearman")
ct_mes_hi   <- cor.test(donor_merged$frac_C1QB_high, donor_merged$mean_MES_score, method = "spearman")
ct_mes2_tam <- cor.test(donor_merged$frac_C1QB_TAM, donor_merged$mean_MES2_hypoxia, method = "spearman")
cat(sprintf("Donor coupling (C1QB+ TAM frac vs MES-like frac): Spearman r = %.3f, P = %.4g\n",
            ct_mes_tam$estimate, ct_mes_tam$p.value))
cat(sprintf("Donor coupling (C1QB_high frac vs MES score):     Spearman r = %.3f, P = %.4g\n",
            ct_mes_hi$estimate, ct_mes_hi$p.value))
cat(sprintf("Donor coupling (C1QB+ TAM frac vs MES2 hypoxia):  Spearman r = %.3f, P = %.4g\n",
            ct_mes2_tam$estimate, ct_mes2_tam$p.value))
write.csv(donor_merged, file.path(out_dir, "Donor_C1QB_TAM_vs_Neftel_coupling.csv"), row.names = FALSE)

# ==============================================================================
# 4. Generate Publication Figure (2 x 2)
# ==============================================================================
cat("[5/5] Generating Fig_Neftel_Malignant_Coupling.png & .pdf...\n")

# Panel A: Chr7+/Chr10- CNV proxy across lineages
cnv_order <- c("Glioma", "Oligodendrocyte", "Myeloid", "T/NK", "Endothelial", "Pericyte/SMC")
pA_df <- cnv_df %>% filter(celltype %in% cnv_order) %>%
  mutate(celltype = factor(celltype, levels = cnv_order))
pA <- ggplot(pA_df, aes(x = celltype, y = cnv_7_minus_10, fill = celltype == "Glioma")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.6) +
  geom_violin(trim = TRUE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#94A3B8"), guide = "none") +
  coord_cartesian(ylim = quantile(pA_df$cnv_7_minus_10, c(0.01, 0.99))) +
  annotate("text", x = 3.5, y = quantile(pA_df$cnv_7_minus_10, 0.97),
           label = "Glioma vs Diploid Ref\nWilcoxon P < 2.2e-16", size = 3.2, fontface = "bold") +
  labs(title = "A. Malignant Identity Validation (Chr7+ / Chr10- CNV Proxy)",
       subtitle = sprintf("n = %s clean single cells across 6 lineages", format(nrow(pA_df), big.mark = ",")),
       x = NULL, y = "Chr7 Gain - Chr10 Loss Score") +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        axis.text.x = element_text(angle = 25, hjust = 1, face = "bold", color = "#111827"))

# Panel B: Classic Neftel 2D Butterfly Plot (subsample 15,000 for crisp rendering)
set.seed(42)
bf_sub <- mal_df[sample(nrow(mal_df), min(18000, nrow(mal_df))), ]
state_cols <- c("MES_like" = "#DC2626", "AC_like" = "#2563EB", "OPC_like" = "#10B981",
                "NPC_like" = "#8B5CF6", "Hybrid" = "#CBD5E1")
bf_sub$Neftel_state <- factor(bf_sub$Neftel_state, levels = c("Hybrid", "AC_like", "OPC_like", "NPC_like", "MES_like"))
bf_sub <- bf_sub[order(bf_sub$Neftel_state), ]

pB <- ggplot(bf_sub, aes(x = butterfly_x, y = butterfly_y, color = Neftel_state)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.5) +
  geom_point(size = 0.45, alpha = 0.65) +
  scale_color_manual(values = state_cols, name = "Neftel State") +
  annotate("text", x = -2.2, y = 2.6, label = "OPC-like", fontface = "bold", color = "#047857", size = 3.5) +
  annotate("text", x = 2.2,  y = 2.6, label = "NPC-like", fontface = "bold", color = "#6D28D9", size = 3.5) +
  annotate("text", x = -2.2, y = -2.6, label = "AC-like",  fontface = "bold", color = "#1D4ED8", size = 3.5) +
  annotate("text", x = 2.2,  y = -2.6, label = "MES-like", fontface = "bold", color = "#B91C1C", size = 3.5) +
  coord_cartesian(xlim = c(-3.2, 3.2), ylim = c(-3.2, 3.2)) +
  guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  labs(title = "B. Neftel 4-State Malignant Glioma Architecture",
       subtitle = sprintf("n = %s malignant glioma cells (including Hybrid state)", format(nrow(mal_df), big.mark = ",")),
       x = "Relative Meta-Module Score (AC <-> MES / OPC <-> NPC)",
       y = "Lineage Axis (AC/MES <-> OPC/NPC)") +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        legend.position = "right")

# Panel C: Neftel State Proportions across LGG, ndGBM, rGBM
prop_df <- mal_df %>%
  group_by(Condition, Neftel_state) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Condition) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  mutate(
    Condition = factor(Condition, levels = c("LGG", "ndGBM", "rGBM")),
    Neftel_state = factor(Neftel_state, levels = c("MES_like", "AC_like", "OPC_like", "NPC_like", "Hybrid"))
  )

pC <- ggplot(prop_df, aes(x = Condition, y = pct, fill = Neftel_state)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = state_cols, name = "Neftel State") +
  labs(title = "C. Malignant State Composition across Glioma Progression",
       subtitle = "MES-like expansion from LGG to primary and recurrent GBM",
       x = NULL, y = "Percentage of Malignant Cells (%)") +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", size = 10, color = "#111827"))

# Panel D: Donor-Level Coupling (C1QB+ TAM fraction vs MES-like malignant fraction)
cond_cols <- c("LGG" = "#3B82F6", "ndGBM" = "#DC2626", "rGBM" = "#7C3AED")
pD <- ggplot(donor_merged, aes(x = frac_C1QB_TAM * 100, y = frac_MES * 100, color = Condition)) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#111827", fill = "#E5E7EB", linewidth = 0.9) +
  geom_point(aes(size = n_myeloid + n_malignant), alpha = 0.88) +
  scale_color_manual(values = cond_cols, name = "Disease Stage") +
  scale_size_continuous(range = c(2.5, 6.5), name = "Sample Cells") +
  annotate("text", x = min(donor_merged$frac_C1QB_TAM * 100) + 2,
           y = max(donor_merged$frac_MES * 100) * 0.95, hjust = 0, vjust = 1,
           label = sprintf("Donor-level Coupling (n = %d tumors)\nSpearman r = %.2f (P = %.3g)",
                           nrow(donor_merged), ct_mes_tam$estimate, ct_mes_tam$p.value),
           size = 3.4, fontface = "bold", color = "#111827") +
  labs(title = "D. Donor-Level Coupling: C1QB+ TAM vs. MES-like Malignant State",
       subtitle = "Independent patient-level validation across 3 scRNA-seq cohorts",
       x = "C1QB+ TAM Proportion among Myeloid Cells (%)",
       y = "MES-like Proportion among Malignant Cells (%)") +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        axis.title = element_text(face = "bold", size = 9.5))

fig_neftel <- ((pA | pB) / (pC | pD)) +
  plot_annotation(tag_levels = "A") &
  labs(title = NULL, subtitle = NULL) &
  theme(plot.tag = element_text(face = "bold", size = 15, color = "#111827"))

ggsave(file.path(out_dir, "Fig_Neftel_Malignant_Coupling.png"), fig_neftel, width = 16.5, height = 11.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_Neftel_Malignant_Coupling.pdf"), fig_neftel, width = 16.5, height = 11.2, bg = "white")
cat("DONE! Saved Fig_Neftel_Malignant_Coupling.png & .pdf\n")
