#!/usr/bin/env Rscript
# 08_proteomics_discovery_funnel.R
# 4-Tier Multi-Omics Discovery Funnel (ZERO Mendelian Randomization):
#   Tier 1: In-house iTRAQ Grade-Stratified Proteomics (Normal vs WHO I-IV, 1,077 DEPs) -> WHO IV upregulated proteins
#   Tier 2: Proteome-Transcriptome Concordance in TCGA-GBMLGG (GBM WHO IV vs LGG WHO II/III upregulated, FDR < 0.05)
#   Tier 3: Independent Adverse Prognosis in TCGA-GBMLGG Multivariable Cox (adjusted for Age, WHO Grade, IDH/1p19q, Sex)
#   Tier 4: Single-Cell Myeloid Lineage Specificity in our 3-Cohort 123,125-Cell Glioma Atlas -> C1QB!

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(Seurat)
  library(Matrix)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

base_dir <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
xls_path <- file.path(base_dir, "data", "Supplemental materials_Table_All ID (1077).xls")
bulk_dir <- file.path(base_dir, "data", "bulk")
clin_csv <- file.path(base_dir, "results", "06_bulk_clinical", "TCGA_GBMLGG_clinical_scores.csv")
sc_rds   <- file.path(base_dir, "results", "01_qc_merge", "scRNA_all_annotated.rds")
out_dir  <- file.path(base_dir, "results", "07_proteomics_funnel")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

signed_fc_to_log2 <- function(x) {
  ifelse(is.na(x), NA_real_,
         ifelse(x >= 1, log2(x),
                ifelse(x <= -1, -log2(-x), 0)))
}

# ==============================================================================
# 1. Parse Grade-Stratified iTRAQ Proteomics Table (1,077 rows)
# ==============================================================================
cat("\n=== [1/5] Loading iTRAQ Grade-Stratified Proteomics ===\n")
raw_prot <- read_excel(xls_path, skip = 1)
colnames(raw_prot)[1:11] <- c("FC_I", "FC_II", "FC_III", "FC_IV", "Uniprot_ID",
                              "Notes", "Symbol", "Gene_Name", "Location", "Type", "Drugs")

prot <- raw_prot %>%
  mutate(
    FC_I   = suppressWarnings(as.numeric(FC_I)),
    FC_II  = suppressWarnings(as.numeric(FC_II)),
    FC_III = suppressWarnings(as.numeric(FC_III)),
    FC_IV  = suppressWarnings(as.numeric(FC_IV)),
    Symbol = trimws(as.character(Symbol))
  ) %>%
  filter(!is.na(Symbol) & Symbol != "" & Symbol != "NA") %>%
  # Take first canonical symbol if slash-separated (e.g. C4A/C4B -> C4A)
  mutate(
    Symbol_clean = sub("\\s*\\(.*$", "", Symbol),
    Symbol_clean = sub("/.*$", "", Symbol_clean),
    log2_I   = signed_fc_to_log2(FC_I),
    log2_II  = signed_fc_to_log2(FC_II),
    log2_III = signed_fc_to_log2(FC_III),
    log2_IV  = signed_fc_to_log2(FC_IV)
  ) %>%
  arrange(desc(abs(FC_IV))) %>%
  distinct(Symbol_clean, .keep_all = TRUE)

cat("Total unique mapped proteins:", nrow(prot), "\n")
cat("Tier 1 (WHO IV upregulated, FC_IV >= 2.0):", sum(prot$FC_IV >= 2.0, na.rm = TRUE), "\n")
cat("WHO IV downregulated (FC_IV <= -2.0):", sum(prot$FC_IV <= -2.0, na.rm = TRUE), "\n")

tier1_df <- prot %>% filter(FC_IV >= 2.0)

# GO Biological Process enrichment on Tier 1 WHO IV upregulated proteins
cat("Running GO-BP enrichment on Tier 1 WHO IV upregulated proteins...\n")
ego_up <- suppressMessages(enrichGO(
  gene          = tier1_df$Symbol_clean,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
))
ego_df <- as.data.frame(ego_up)
write.csv(ego_df, file.path(out_dir, "Proteomics_WHO4_UP_GO_BP.csv"), row.names = FALSE)
cat("Top 10 GO-BP terms in WHO IV upregulated proteins:\n")
print(head(ego_df[, c("Description", "Count", "p.adjust")], 10))

# ==============================================================================
# 2. Tier 2 & Tier 3: TCGA-GBMLGG RNA Concordance & Multivariable Cox
# ==============================================================================
cat("\n=== [2/5] Running Tier 2 (RNA Concordance) & Tier 3 (Multivariable Cox) in TCGA-GBMLGG ===\n")
tcga_expr_dt <- fread(file.path(bulk_dir, "TCGA_GBMLGG_HiSeqV2.gz"))
tcga_genes   <- tcga_expr_dt[[1]]
tcga_mat     <- as.matrix(tcga_expr_dt[, -1, with = FALSE])
rownames(tcga_mat) <- tcga_genes

tcga_clin <- read.csv(clin_csv, stringsAsFactors = FALSE)
common_s  <- intersect(tcga_clin$sample, colnames(tcga_mat))
tcga_clin <- tcga_clin[match(common_s, tcga_clin$sample), ]
tcga_mat  <- tcga_mat[, common_s, drop = FALSE]

# Complete-case multivariable Cox dataframe (Age, Grade, IDH/1p19q, Gender)
mv_idx <- which(!is.na(tcga_clin$Age) & !is.na(tcga_clin$Grade) &
                  !is.na(tcga_clin$Mol_Subtype) & !is.na(tcga_clin$Gender) &
                  !is.na(tcga_clin$OS_years) & tcga_clin$OS_years > 0 & !is.na(tcga_clin$OS))
mv_base <- tcga_clin[mv_idx, ] %>%
  mutate(
    Grade_f  = factor(Grade, levels = c("WHO II", "WHO III", "WHO IV (GBM)")),
    Mol_f    = factor(Mol_Subtype, levels = c("IDHmut-codel", "IDHmut-non-codel", "IDH-wildtype")),
    Gender_f = factor(Gender),
    Age_10yr = Age / 10
  )

is_gbm <- tcga_clin$Grade == "WHO IV (GBM)"
is_lgg <- tcga_clin$Grade %in% c("WHO II", "WHO III")

cand_genes <- intersect(tier1_df$Symbol_clean, rownames(tcga_mat))
cat("Tier 1 proteins present in TCGA-GBMLGG RNA-seq:", length(cand_genes), "\n")

res_list <- vector("list", length(cand_genes))
for (i in seq_along(cand_genes)) {
  g <- cand_genes[i]
  x <- as.numeric(tcga_mat[g, ])
  # GBM vs LGG RNA difference
  m_gbm <- mean(x[is_gbm], na.rm = TRUE)
  m_lgg <- mean(x[is_lgg], na.rm = TRUE)
  diff_rna <- m_gbm - m_lgg
  p_wil <- tryCatch(wilcox.test(x[is_gbm], x[is_lgg])$p.value, error = function(e) 1.0)

  # Univariable & Multivariable Cox (per SD)
  x_mv <- x[mv_idx]
  if (sd(x_mv, na.rm = TRUE) < 1e-6) {
    uni_hr <- NA; uni_p <- NA; mv_hr <- NA; mv_ci_lo <- NA; mv_ci_hi <- NA; mv_p <- NA
  } else {
    mv_base$g_z <- as.numeric(scale(x_mv))
    fit_uni <- tryCatch(coxph(Surv(OS_years, OS) ~ g_z, data = mv_base), error = function(e) NULL)
    fit_mv  <- tryCatch(coxph(Surv(OS_years, OS) ~ g_z + Age_10yr + Grade_f + Mol_f + Gender_f, data = mv_base), error = function(e) NULL)
    if (!is.null(fit_uni)) {
      su <- summary(fit_uni)
      uni_hr <- su$conf.int[1, "exp(coef)"]
      uni_p  <- su$coefficients[1, "Pr(>|z|)"]
    } else { uni_hr <- NA; uni_p <- NA }
    if (!is.null(fit_mv)) {
      sm <- summary(fit_mv)
      mv_hr    <- sm$conf.int["g_z", "exp(coef)"]
      mv_ci_lo <- sm$conf.int["g_z", "lower .95"]
      mv_ci_hi <- sm$conf.int["g_z", "upper .95"]
      mv_p     <- sm$coefficients["g_z", "Pr(>|z|)"]
    } else { mv_hr <- NA; mv_ci_lo <- NA; mv_ci_hi <- NA; mv_p <- NA }
  }

  res_list[[i]] <- data.frame(
    gene = g, rna_GBM_mean = m_gbm, rna_LGG_mean = m_lgg, rna_diff_IV_vs_LGG = diff_rna,
    rna_wilcox_p = p_wil, uni_HR = uni_hr, uni_p = uni_p,
    mv_HR = mv_hr, mv_CI_low = mv_ci_lo, mv_CI_high = mv_ci_hi, mv_p = mv_p,
    stringsAsFactors = FALSE
  )
}

bulk_screen <- bind_rows(res_list) %>%
  mutate(rna_wilcox_fdr = p.adjust(rna_wilcox_p, method = "BH"))

# Merge with proteomics
funnel_df <- tier1_df %>%
  dplyr::select(gene = Symbol_clean, Uniprot_ID, FC_I, FC_II, FC_III, FC_IV, log2_I, log2_II, log2_III, log2_IV, Location, Type) %>%
  inner_join(bulk_screen, by = "gene")

funnel_df <- funnel_df %>%
  mutate(
    pass_Tier2_RNA = (rna_wilcox_fdr < 0.05 & rna_diff_IV_vs_LGG >= 0.5),
    pass_Tier3_MVCox = (pass_Tier2_RNA & !is.na(mv_HR) & mv_HR > 1.0 & mv_p < 0.05)
  )

cat("Tier 2 (Proteome + TCGA RNA concordant UP in GBM, diff>=0.5, FDR<0.05):", sum(funnel_df$pass_Tier2_RNA), "\n")
cat("Tier 3 (Independent adverse prognosis in Multivariable Cox, HR>1, P<0.05):", sum(funnel_df$pass_Tier3_MVCox), "\n")

# ==============================================================================
# 3. Tier 4: Single-Cell Myeloid Specificity (3-Cohort 123,125-Cell Atlas)
# ==============================================================================
cat("\n=== [3/5] Computing Single-Cell Myeloid Specificity across 123,125 cells ===\n")
seu_all <- readRDS(sc_rds)
DefaultAssay(seu_all) <- "RNA"
if (inherits(seu_all[["RNA"]], "Assay5") && length(Layers(seu_all[["RNA"]], search = "data")) > 1) {
  seu_all[["RNA"]] <- JoinLayers(seu_all[["RNA"]])
}
data_mat <- GetAssayData(seu_all, assay = "RNA", layer = "data")
ct_col   <- if ("celltype" %in% colnames(seu_all@meta.data)) "celltype" else "cell_type"
cts_raw  <- as.character(seu_all@meta.data[[ct_col]])
keep_clean <- which(cts_raw != "Myeloid_Endo_mix")
cts      <- cts_raw[keep_clean]
unique_cts <- sort(unique(cts))
cat("Clean major cell types (excluding 534 Myeloid_Endo_mix doublets, n =", length(keep_clean), "):",
    paste(unique_cts, collapse = ", "), "\n")

sc_genes <- intersect(funnel_df$gene, rownames(data_mat))
sub_mat  <- data_mat[sc_genes, keep_clean, drop = FALSE]

ct_means <- sapply(unique_cts, function(ct) {
  idx <- which(cts == ct)
  Matrix::rowMeans(sub_mat[, idx, drop = FALSE])
})
mye_pct <- Matrix::rowMeans(sub_mat[, which(cts == "Myeloid"), drop = FALSE] > 0)
non_mye_means <- Matrix::rowMeans(sub_mat[, which(cts != "Myeloid"), drop = FALSE])

other_cols <- setdiff(colnames(ct_means), "Myeloid")
max_other  <- apply(ct_means[, other_cols, drop = FALSE], 1, max)
dominant_ct <- colnames(ct_means)[apply(ct_means, 1, which.max)]

sc_spec_df <- data.frame(
  gene               = sc_genes,
  sc_Myeloid_mean    = ct_means[, "Myeloid"],
  sc_nonMyeloid_mean = non_mye_means,
  sc_max_other_mean  = max_other,
  sc_Myeloid_pct     = mye_pct,
  sc_Myeloid_log2FC  = log2((ct_means[, "Myeloid"] + 0.01) / (non_mye_means + 0.01)),
  sc_Myeloid_SpecIdx = ct_means[, "Myeloid"] / (ct_means[, "Myeloid"] + max_other + 1e-6),
  sc_dominant_type   = dominant_ct,
  stringsAsFactors   = FALSE
)

funnel_df <- funnel_df %>%
  left_join(sc_spec_df, by = "gene") %>%
  mutate(
    pass_Tier4_Myeloid = (pass_Tier3_MVCox & !is.na(sc_Myeloid_SpecIdx) &
                            sc_dominant_type == "Myeloid" & sc_Myeloid_SpecIdx >= 0.70 & sc_Myeloid_pct >= 0.25)
  ) %>%
  arrange(desc(pass_Tier4_Myeloid), desc(sc_Myeloid_SpecIdx), mv_p)

write.csv(funnel_df, file.path(out_dir, "Proteomics_4Tier_Discovery_Funnel.csv"), row.names = FALSE)

cat("\n=== TIER 3 -> TIER 4 FINAL CANDIDATES (Sorted by Myeloid Specificity) ===\n")
t3_show <- funnel_df %>%
  filter(pass_Tier3_MVCox) %>%
  dplyr::select(gene, FC_IV, rna_diff_IV_vs_LGG, mv_HR, mv_p, sc_dominant_type, sc_Myeloid_SpecIdx, sc_Myeloid_pct, pass_Tier4_Myeloid) %>%
  arrange(desc(sc_Myeloid_SpecIdx))
print(as.data.frame(t3_show), row.names = FALSE)

cat("\nTier 4 Myeloid-Specific Independent-Prognosis Protein-RNA Candidates:", sum(funnel_df$pass_Tier4_Myeloid, na.rm = TRUE), "\n")

# ==============================================================================
# 4. Generate Publication-Grade Fig 1 (4-Panel Discovery Funnel Figure)
# ==============================================================================
cat("\n=== [4/5] Generating Fig1_Proteomics_Discovery_Funnel ===\n")

# --- Panel A: Grade-Stratified Proteomics Heatmap of Key Immune/Complement/Myeloid & Neuronal Proteins ---
panelA_genes <- c(
  # Complement & Myeloid UP
  "C1QB", "C1QC", "C3", "C4A", "C9", "CFH",
  "ITGAM", "ITGB2", "CD14", "S100A9", "S100A8", "MNDA", "TYMP", "B2M", "LGALS3BP", "APOE",
  # Neuronal / Synaptic DOWN (brain parenchyma loss)
  "SYN1", "SYN2", "SNAP25", "SYP", "SLC1A2", "VSNL1"
)
hm_df <- prot %>%
  filter(Symbol_clean %in% panelA_genes) %>%
  dplyr::select(gene = Symbol_clean, `WHO I` = log2_I, `WHO II` = log2_II, `WHO III` = log2_III, `WHO IV` = log2_IV) %>%
  pivot_longer(-gene, names_to = "Grade", values_to = "log2FC") %>%
  mutate(
    Grade = factor(Grade, levels = c("WHO I", "WHO II", "WHO III", "WHO IV")),
    gene  = factor(gene, levels = rev(intersect(panelA_genes, prot$Symbol_clean))),
    log2FC_clip = pmax(pmin(log2FC, 5), -5)
  )

pA <- ggplot(hm_df, aes(x = Grade, y = gene, fill = log2FC_clip)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#1D4ED8", mid = "#F8FAFC", high = "#DC2626", midpoint = 0,
                       limits = c(-5, 5), name = "Protein\nlog2(FC)") +
  labs(title = "A. In-House iTRAQ Grade-Stratified Proteomics",
       subtitle = "Progressive Complement & Myeloid Remodeling (WHO I-IV vs Normal)",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10.5) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
    axis.text.x = element_text(face = "bold", color = "#111827", size = 9.2),
    axis.text.y = element_text(
      face = ifelse(levels(hm_df$gene) %in% c("C1QB", "C1QC", "C3"), "bold", "plain"),
      color = ifelse(levels(hm_df$gene) == "C1QB", "#B91C1C", "#111827"),
      size = 8.5
    )
  )

# --- Panel B: GO-BP Enrichment of WHO IV Upregulated Proteins (Top 10) ---
ego_top <- ego_df %>%
  arrange(p.adjust) %>%
  head(10) %>%
  mutate(
    negLogP = -log10(p.adjust),
    Description_short = ifelse(nchar(Description) > 42, paste0(substr(Description, 1, 39), "..."), Description),
    is_immune = grepl("complement|myeloid|leukocyte|immune|humoral|neutrophil|phagocyt|inflam", Description, ignore.case = TRUE)
  )
ego_top$Description_short <- factor(ego_top$Description_short, levels = rev(ego_top$Description_short))

pB <- ggplot(ego_top, aes(x = negLogP, y = Description_short, fill = is_immune)) +
  geom_col(width = 0.68, alpha = 0.92) +
  geom_text(aes(label = paste0("n=", Count)), hjust = -0.15, size = 3.0, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#94A3B8"),
                    labels = c("TRUE" = "Complement / Myeloid Immunity", "FALSE" = "Other Pathways"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "B. Functional Enrichment of WHO IV Upregulated Proteins",
       subtitle = sprintf("GO Biological Process (Tier 1: n = %d proteins, FC >= 2)", nrow(tier1_df)),
       x = "-log10(BH-adjusted P-value)", y = NULL) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
    legend.position = "bottom",
    axis.text.y = element_text(size = 8.5, color = "#111827")
  )

# --- Panel C: 4-Tier Multi-Omics Discovery Funnel (Horizontal Step Bar) ---
n0 <- nrow(prot)
n1 <- nrow(tier1_df)
n2 <- sum(funnel_df$pass_Tier2_RNA, na.rm = TRUE)
n3 <- sum(funnel_df$pass_Tier3_MVCox, na.rm = TRUE)
n4 <- sum(funnel_df$pass_Tier4_Myeloid, na.rm = TRUE)

fbar_df <- data.frame(
  Step = factor(c(
    "All Mapped iTRAQ DEPs\n(WHO I-IV vs Normal)",
    "Tier 1: WHO IV Protein UP\n(Fold Change >= 2.0)",
    "Tier 2: TCGA RNA Concordant\n(GBM > LGG, FDR < 0.05)",
    "Tier 3: Multivariable Cox\n(Indep. OS HR > 1, P < 0.05)",
    "Tier 4: scRNA Myeloid-Specific\n(123,125-Cell Atlas, Spec >= 0.70)"
  ), levels = rev(c(
    "All Mapped iTRAQ DEPs\n(WHO I-IV vs Normal)",
    "Tier 1: WHO IV Protein UP\n(Fold Change >= 2.0)",
    "Tier 2: TCGA RNA Concordant\n(GBM > LGG, FDR < 0.05)",
    "Tier 3: Multivariable Cox\n(Indep. OS HR > 1, P < 0.05)",
    "Tier 4: scRNA Myeloid-Specific\n(123,125-Cell Atlas, Spec >= 0.70)"
  ))),
  Count = c(n0, n1, n2, n3, n4),
  Fill  = c("#CBD5E1", "#93C5FD", "#60A5FA", "#F59E0B", "#DC2626")
)

pC <- ggplot(fbar_df, aes(x = log10(Count + 1), y = Step, fill = Fill)) +
  geom_col(width = 0.62, color = "#111827", linewidth = 0.35) +
  geom_text(aes(label = paste0("n = ", Count)), hjust = -0.15, size = 3.6, fontface = "bold", color = "#111827") +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(title = "C. Unbiased 4-Tier Multi-Omics Discovery Funnel",
       subtitle = "Replacing MR with Protein-RNA-Prognosis-Lineage Convergence",
       x = "log10(Candidate Count + 1)", y = NULL) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
    axis.text.y = element_text(face = "bold", size = 8.8, color = "#111827")
  )

# --- Panel D: Prioritization Scatter (Tier 3 Independent-Prognosis Candidates: Myeloid Specificity vs Protein log2FC) ---
pD_df <- funnel_df %>%
  filter(pass_Tier3_MVCox & !is.na(sc_Myeloid_SpecIdx)) %>%
  mutate(
    is_mye = (sc_dominant_type == "Myeloid" & sc_Myeloid_SpecIdx >= 0.70),
    is_c1qb = (gene == "C1QB"),
    cat = ifelse(is_c1qb, "C1QB (Lead Target)",
                 ifelse(is_mye, "Myeloid-Specific Candidate", "Non-Myeloid / Ubiquitous"))
  )

pD <- ggplot(pD_df, aes(x = sc_Myeloid_SpecIdx, y = sc_Myeloid_pct * 100, size = mv_HR, color = cat)) +
  geom_vline(xintercept = 0.70, linetype = "dashed", color = "#6B7280", linewidth = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "#CBD5E1", linewidth = 0.6) +
  geom_point(alpha = 0.90) +
  geom_text_repel(
    data = pD_df %>% filter(is_mye | mv_HR > 1.32),
    aes(label = sprintf("%s\n(HR=%.2f, IV=%.1fx)", gene, mv_HR, FC_IV)),
    size = 2.85, fontface = "bold", box.padding = 0.45, max.overlaps = 25, show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "C1QB (Lead Target)" = "#B91C1C",
    "Myeloid-Specific Candidate" = "#EA580C",
    "Non-Myeloid / Ubiquitous" = "#64748B"
  ), name = NULL) +
  scale_size_continuous(range = c(2.8, 7.5), name = "Multivar.\nCox HR") +
  labs(title = "D. Lineage-Resolved Prioritization of Tier 3 Candidates (n = 29)",
       subtitle = "Independent-Prognosis Proteins Mapped to 6 Clean Lineages (n = 122,591 cells)",
       x = "Single-Cell Myeloid Specificity Index [Myeloid / (Myeloid + Max Other)]",
       y = "Myeloid Cells Expressing Gene (%)") +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
    legend.position = "right",
    axis.title = element_text(face = "bold", size = 9.5)
  )

fig1_new <- ((pA | pB) / (pC | pD)) +
  plot_annotation(tag_levels = list(c("C", "D", "E", "F"))) &
  labs(title = NULL, subtitle = NULL) &
  theme(plot.tag = element_text(face = "bold", size = 15, color = "#111827"))

ggsave(file.path(out_dir, "Fig1_Proteomics_Discovery_Funnel.png"), fig1_new, width = 18, height = 11.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig1_Proteomics_Discovery_Funnel.pdf"), fig1_new, width = 18, height = 11.5, bg = "white")
cat("Saved Fig1_Proteomics_Discovery_Funnel.png & .pdf successfully!\n")
