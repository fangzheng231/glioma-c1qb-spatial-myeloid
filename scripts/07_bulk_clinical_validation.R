#!/usr/bin/env Rscript
# 07_bulk_clinical_validation.R
# Multi-Cohort Bulk Clinical Validation of C1QB & Single-Cell-Defined C1QB+ TAM Signature
# Cohorts:
#   1. TCGA-GBMLGG (Primary RNA-seq, n ~ 660): Grade/IDH/1p19q expression, Median-split KM (OS & DSS),
#      Multivariable Cox (adjusting Age, Grade, IDH/1p19q Subtype, Gender), Harrell's C-index
#   2. GSE16011 (Gravendeel, n ~ 284): Normal vs WHO Grade I-IV expression validation (paralleling 72-patient TMA mIF)
#   3. GSE7696 (Murat JCO, TMZ+RT GBM, n ~ 80): Independent GBM survival validation (OS, MGMT/Age-adjusted Cox)
#   4. GSE4412 (Freije, High-Grade Glioma, n ~ 85): Independent Grade III/IV survival validation (OS, Grade/Age-adjusted Cox)
#
# Strict statistical rigor: pre-specified Median split (no p-hacked surv_cutpoint) + continuous per-SD Cox HR.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(ggplot2)
  library(patchwork)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

base_dir <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
bulk_dir <- file.path(base_dir, "data", "bulk")
out_dir  <- file.path(base_dir, "results", "06_bulk_clinical")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Single-cell-defined 12-gene C1QB+ TAM Core Signature (from 59,103 myeloid cells)
C1QB_TAM_SIG <- c(
  "C1QB", "C1QA", "C1QC", "C3",
  "TREM2", "APOE", "CD163", "SPP1",
  "FOLR2", "FCGR1A", "CD74", "GPNMB"
)

compute_sig_zscore <- function(expr_mat, genes) {
  present <- intersect(genes, rownames(expr_mat))
  cat("  Signature genes present:", length(present), "/", length(genes),
      "(", paste(present, collapse = ", "), ")\n")
  sub <- expr_mat[present, , drop = FALSE]
  # Z-score each gene across samples, then average
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

# Helper: clean publication-grade KM curve with ggplot2 (zero survminer dependency)
plot_km_gg <- function(df, time_col, status_col, group_col, title_txt, subtitle_txt = "",
                       xlab_txt = "Overall Survival (Years)", palette = c("#2563EB", "#DC2626")) {
  d <- df[!is.na(df[[time_col]]) & !is.na(df[[status_col]]) & !is.na(df[[group_col]]), ]
  d$t_yr <- as.numeric(d[[time_col]])
  d$ev   <- as.numeric(d[[status_col]])
  d$grp  <- factor(d[[group_col]], levels = c("Low", "High"))

  fit <- survfit(Surv(t_yr, ev) ~ grp, data = d)
  sd  <- survdiff(Surv(t_yr, ev) ~ grp, data = d)
  p_lr <- 1 - pchisq(sd$chisq, df = 1)
  cx  <- coxph(Surv(t_yr, ev) ~ grp, data = d)
  hr  <- exp(coef(cx)[1])
  ci  <- exp(confint(cx)[1, ])

  # Build step dataframe
  s_fit <- summary(fit, extend = TRUE)
  km_df <- data.frame(
    time  = fit$time,
    surv  = fit$surv,
    lower = fit$lower,
    upper = fit$upper,
    group = rep(gsub("^grp=", "", names(fit$strata)), fit$strata)
  )
  # Add t=0 origin
  origin_df <- data.frame(
    time = 0, surv = 1, lower = 1, upper = 1,
    group = c("Low", "High")
  )
  km_df <- rbind(origin_df, km_df)
  km_df$group <- factor(km_df$group, levels = c("Low", "High"))

  n_lo <- sum(d$grp == "Low")
  n_hi <- sum(d$grp == "High")
  p_txt <- ifelse(p_lr < 1e-4, sprintf("Log-rank P = %.2e", p_lr), sprintf("Log-rank P = %.4f", p_lr))
  hr_txt <- sprintf("HR = %.2f (95%% CI: %.2f-%.2f)", hr, ci[1], ci[2])

  p <- ggplot(km_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
    geom_step(linewidth = 1.15) +
    scale_color_manual(
      values = c("Low" = palette[1], "High" = palette[2]),
      labels = c(paste0("Low (n=", n_lo, ")"), paste0("High (n=", n_hi, ")")),
      name = NULL
    ) +
    scale_fill_manual(values = c("Low" = palette[1], "High" = palette[2]), guide = "none") +
    annotate("text", x = max(km_df$time) * 0.03, y = 0.14, hjust = 0, vjust = 0,
             label = paste0(p_txt, "\n", hr_txt), size = 3.3, fontface = "bold", color = "#111827") +
    coord_cartesian(ylim = c(0, 1.03)) +
    labs(title = title_txt, subtitle = subtitle_txt, x = xlab_txt, y = "Survival Probability") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 11.5, hjust = 0),
      plot.subtitle = element_text(size = 9, color = "#4B5563"),
      legend.position = c(0.74, 0.86),
      legend.background = element_rect(fill = alpha("white", 0.85), color = "#E5E7EB", linewidth = 0.4),
      legend.text = element_text(size = 8.8, face = "bold"),
      axis.title = element_text(face = "bold", size = 10),
      axis.text = element_text(color = "#111827")
    )
  list(plot = p, hr = hr, ci_low = ci[1], ci_high = ci[2], p_lr = p_lr, n = nrow(d))
}

# ==============================================================================
# 1. TCGA-GBMLGG (Primary RNA-seq Cohort)
# ==============================================================================
cat("\n=== [1/4] Processing TCGA-GBMLGG ===\n")
tcga_expr_dt <- fread(file.path(bulk_dir, "TCGA_GBMLGG_HiSeqV2.gz"))
tcga_genes   <- tcga_expr_dt[[1]]
tcga_mat     <- as.matrix(tcga_expr_dt[, -1, with = FALSE])
rownames(tcga_mat) <- tcga_genes
cat("TCGA-GBMLGG HiSeqV2 dim:", nrow(tcga_mat), "x", ncol(tcga_mat), "\n")

tcga_surv <- fread(file.path(bulk_dir, "TCGA_GBMLGG_survival.txt"))
tcga_clin <- fread(file.path(bulk_dir, "TCGA_GBMLGG_clinicalMatrix.tsv"))
tcga_sub  <- fread(file.path(bulk_dir, "TCGA_Pancan_Subtype.tsv.gz"))

# Keep primary tumors only (-01)
primary_samples <- colnames(tcga_mat)[grepl("-01$", colnames(tcga_mat))]
tcga_mat <- tcga_mat[, primary_samples, drop = FALSE]

tcga_sig <- compute_sig_zscore(tcga_mat, C1QB_TAM_SIG)
tcga_df <- data.frame(
  sample          = colnames(tcga_mat),
  C1QB_expr       = as.numeric(tcga_mat["C1QB", ]),
  C1QB_TAM_score  = as.numeric(tcga_sig),
  stringsAsFactors = FALSE
)

# Merge survival
tcga_df <- merge(tcga_df, tcga_surv[, .(sample, OS, OS.time, DSS, DSS.time, PFI, PFI.time)], by = "sample", all.x = TRUE)
# Merge clinical
clin_keep <- tcga_clin[, .(
  sample = sampleID,
  Age = as.numeric(age_at_initial_pathologic_diagnosis),
  Gender = gender,
  Grade_raw = neoplasm_histologic_grade,
  Disease = `_primary_disease`
)]
tcga_df <- merge(tcga_df, clin_keep, by = "sample", all.x = TRUE)

# Merge PanCan molecular subtype (sampleID is 12-char or 15-char; normalize to 15-char)
tcga_sub[, sample15 := substr(sampleID, 1, 15)]
tcga_df$sample15 <- substr(tcga_df$sample, 1, 15)
tcga_df <- merge(tcga_df, unique(tcga_sub[, .(sample15, Subtype_Selected, Subtype_DNAmeth)]), by = "sample15", all.x = TRUE)

# Clean WHO Grade (GBM = G4, LGG = G2/G3)
tcga_df$Grade <- ifelse(
  grepl("glioblastoma", tcga_df$Disease, ignore.case = TRUE), "WHO IV (GBM)",
  ifelse(tcga_df$Grade_raw == "G3", "WHO III",
         ifelse(tcga_df$Grade_raw == "G2", "WHO II", NA))
)
tcga_df$Grade_num <- ifelse(tcga_df$Grade == "WHO IV (GBM)", 4,
                            ifelse(tcga_df$Grade == "WHO III", 3,
                                   ifelse(tcga_df$Grade == "WHO II", 2, NA)))

# Clean IDH / 1p19q molecular subtype from PanCanAtlas Subtype_Selected / Subtype_DNAmeth
# PanCan labels for LGG/GBM: "LGG.IDHmut-codel", "LGG.IDHmut-non-codel", "LGG.IDHwt", "GBM.IDHwt", "GBM.IDHmut-non-codel"
sub_str <- paste(tcga_df$Subtype_Selected, tcga_df$Subtype_DNAmeth)
tcga_df$IDH_status <- ifelse(
  grepl("IDHwt|Classic-like|Mesenchymal-like|LGm4|LGm5|LGm6", sub_str, ignore.case = TRUE), "IDH-wildtype",
  ifelse(grepl("IDHmut|Codel|G-CIMP", sub_str, ignore.case = TRUE), "IDH-mutant", NA)
)
tcga_df$Mol_Subtype <- ifelse(
  grepl("codel", sub_str, ignore.case = TRUE) & !grepl("non-codel", sub_str, ignore.case = TRUE), "IDHmut-codel",
  ifelse(grepl("IDHmut|G-CIMP", sub_str, ignore.case = TRUE), "IDHmut-non-codel",
         ifelse(tcga_df$IDH_status == "IDH-wildtype", "IDH-wildtype", NA))
)

tcga_df$OS_years  <- as.numeric(tcga_df$OS.time) / 365.25
tcga_df$DSS_years <- as.numeric(tcga_df$DSS.time) / 365.25
tcga_df <- tcga_df[!is.na(tcga_df$OS_years) & tcga_df$OS_years > 0 & !is.na(tcga_df$OS), ]

# Strict pre-specified Median split (NO surv_cutpoint!)
tcga_df$TAM_group  <- ifelse(tcga_df$C1QB_TAM_score >= median(tcga_df$C1QB_TAM_score), "High", "Low")
tcga_df$C1QB_group <- ifelse(tcga_df$C1QB_expr >= median(tcga_df$C1QB_expr), "High", "Low")
tcga_df$TAM_z      <- as.numeric(scale(tcga_df$C1QB_TAM_score))
tcga_df$C1QB_z     <- as.numeric(scale(tcga_df$C1QB_expr))

cat("TCGA-GBMLGG clean primary tumors with OS:", nrow(tcga_df), "\n")
print(table(tcga_df$Grade, useNA = "ifany"))
print(table(tcga_df$Mol_Subtype, useNA = "ifany"))

# Kruskal-Wallis across WHO Grades & IDH subtypes
kw_grade <- kruskal.test(C1QB_TAM_score ~ Grade, data = tcga_df)
kw_mol   <- kruskal.test(C1QB_TAM_score ~ Mol_Subtype, data = tcga_df)
cat(sprintf("TCGA C1QB+ TAM score across WHO Grade KW p = %.3e | Mol_Subtype KW p = %.3e\n",
            kw_grade$p.value, kw_mol$p.value))

# Multivariable Cox in TCGA-GBMLGG (complete cases for Age, Grade, Mol_Subtype, Gender)
mv_df <- tcga_df %>%
  filter(!is.na(Age) & !is.na(Grade) & !is.na(Mol_Subtype) & !is.na(Gender)) %>%
  mutate(
    Grade_f   = factor(Grade, levels = c("WHO II", "WHO III", "WHO IV (GBM)")),
    Mol_f     = factor(Mol_Subtype, levels = c("IDHmut-codel", "IDHmut-non-codel", "IDH-wildtype")),
    Gender_f  = factor(Gender),
    Age_10yr  = Age / 10
  )

cat("TCGA Multivariable Cox complete cases:", nrow(mv_df), "\n")
cox_mv_tam <- coxph(Surv(OS_years, OS) ~ TAM_z + Age_10yr + Grade_f + Mol_f + Gender_f, data = mv_df)
cox_mv_c1qb <- coxph(Surv(OS_years, OS) ~ C1QB_z + Age_10yr + Grade_f + Mol_f + Gender_f, data = mv_df)
cox_mv_base <- coxph(Surv(OS_years, OS) ~ Age_10yr + Grade_f + Mol_f + Gender_f, data = mv_df)

cat("\n--- TCGA-GBMLGG Multivariable Cox (C1QB+ TAM Signature per SD) ---\n")
print(summary(cox_mv_tam))
cat("\n--- TCGA-GBMLGG Multivariable Cox (C1QB Single Gene per SD) ---\n")
print(summary(cox_mv_c1qb))
cat(sprintf("Harrell C-index: Base=%.4f | +C1QB+TAM=%.4f | +C1QB=%.4f\n",
            summary(cox_mv_base)$concordance[1],
            summary(cox_mv_tam)$concordance[1],
            summary(cox_mv_c1qb)$concordance[1]))

# Save multivariable Cox table
extract_cox_df <- function(fit, model_name) {
  s <- summary(fit)
  data.frame(
    model    = model_name,
    variable = rownames(s$coefficients),
    HR       = s$conf.int[, "exp(coef)"],
    CI_low   = s$conf.int[, "lower .95"],
    CI_high  = s$conf.int[, "upper .95"],
    p_value  = s$coefficients[, "Pr(>|z|)"],
    c_index  = s$concordance[1],
    n        = fit$n,
    events   = fit$nevent,
    stringsAsFactors = FALSE
  )
}
mv_table <- rbind(
  extract_cox_df(cox_mv_tam, "TCGA_GBMLGG_C1QB_TAM_Sig"),
  extract_cox_df(cox_mv_c1qb, "TCGA_GBMLGG_C1QB_SingleGene")
)

# ==============================================================================
# 2. GSE16011 (Gravendeel — Normal vs WHO Grade I-IV Expression Validation)
# ==============================================================================
cat("\n=== [2/4] Processing GSE16011 (Gravendeel, WHO Grade I-IV) ===\n")
gse16_lines <- readLines(gzfile(file.path(bulk_dir, "GSE16011_series_matrix.txt.gz")))
hdr_idx <- grep("^!series_matrix_table_begin", gse16_lines)
end_idx <- grep("^!series_matrix_table_end", gse16_lines)
char_lines <- gse16_lines[grep("^!Sample_characteristics_ch1", gse16_lines)]
title_line <- gse16_lines[grep("^!Sample_title", gse16_lines)][1]

parse_geo_row <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
titles16 <- parse_geo_row(title_line)
n16 <- length(titles16)
hist16 <- rep(NA_character_, n16)
for (cl in char_lines) {
  vals <- parse_geo_row(cl)
  if (length(vals) == n16) {
    is_h <- grepl("^histology:", vals, ignore.case = TRUE)
    hist16[is_h] <- sub("^histology:\\s*", "", vals[is_h], ignore.case = TRUE)
  }
}

mat16_dt <- fread(text = paste(gse16_lines[(hdr_idx + 1):(end_idx - 1)], collapse = "\n"))
probes16 <- gsub('"', "", mat16_dt[[1]])
entrez16 <- sub("_at$", "", probes16)
sym16 <- suppressMessages(mapIds(org.Hs.eg.db, keys = entrez16, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"))
mat16 <- as.matrix(mat16_dt[, -1, with = FALSE])
keep16 <- !is.na(sym16)
mat16 <- mat16[keep16, , drop = FALSE]
rownames(mat16) <- sym16[keep16]
# Collapse duplicate symbols by mean if any
if (any(duplicated(rownames(mat16)))) {
  mat16 <- rowsum(mat16, group = rownames(mat16)) / as.vector(table(rownames(mat16))[unique(rownames(mat16))])
}

sig16 <- compute_sig_zscore(mat16, C1QB_TAM_SIG)
gse16_df <- data.frame(
  sample = colnames(mat16),
  histology = hist16,
  C1QB_expr = as.numeric(mat16["C1QB", ]),
  C1QB_TAM_score = as.numeric(sig16),
  stringsAsFactors = FALSE
)
gse16_df$WHO_Grade <- ifelse(
  grepl("control", gse16_df$histology, ignore.case = TRUE), "Normal",
  ifelse(grepl("grade I\\)", gse16_df$histology), "WHO I",
         ifelse(grepl("grade II\\)", gse16_df$histology), "WHO II",
                ifelse(grepl("grade III\\)", gse16_df$histology), "WHO III",
                       ifelse(grepl("grade IV\\)|GBM", gse16_df$histology), "WHO IV", NA))))
)
gse16_df <- gse16_df[!is.na(gse16_df$WHO_Grade), ]
gse16_df$WHO_Grade <- factor(gse16_df$WHO_Grade, levels = c("Normal", "WHO I", "WHO II", "WHO III", "WHO IV"))
cat("GSE16011 Grade breakdown:\n")
print(table(gse16_df$WHO_Grade))
kw16 <- kruskal.test(C1QB_TAM_score ~ WHO_Grade, data = gse16_df)
kw16_c1qb <- kruskal.test(C1QB_expr ~ WHO_Grade, data = gse16_df)
cat(sprintf("GSE16011 KW p: C1QB+ TAM sig = %.3e | C1QB = %.3e\n", kw16$p.value, kw16_c1qb$p.value))

# Helper to load GPL annot (probe -> symbol)
load_gpl_map <- function(annot_gz) {
  lines <- readLines(gzfile(annot_gz))
  b <- grep("^!platform_table_begin", lines)
  e <- grep("^!platform_table_end", lines)
  dt <- fread(text = paste(lines[(b + 1):(e - 1)], collapse = "\n"), sep = "\t", quote = "")
  sym_col <- intersect(c("Gene symbol", "Gene Symbol", "Symbol"), colnames(dt))[1]
  map <- setNames(sub("///.*$", "", trimws(dt[[sym_col]])), dt$ID)
  map[map != "" & !is.na(map)]
}

collapse_probes_to_gene <- function(mat, probe_to_sym) {
  syms <- probe_to_sym[rownames(mat)]
  keep <- !is.na(syms) & syms != ""
  mat <- mat[keep, , drop = FALSE]
  syms <- syms[keep]
  # Keep highest mean-expression probe per gene (standard microarray best practice)
  means <- rowMeans(mat, na.rm = TRUE)
  ord <- order(means, decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]
  syms <- syms[ord]
  first_idx <- !duplicated(syms)
  mat <- mat[first_idx, , drop = FALSE]
  rownames(mat) <- syms[first_idx]
  mat
}

# ==============================================================================
# 3. GSE7696 (Murat JCO — TMZ/RT GBM Independent Survival Validation)
# ==============================================================================
cat("\n=== [3/4] Processing GSE7696 (Murat JCO, TMZ+RT GBM) ===\n")
gpl570_map <- load_gpl_map(file.path(bulk_dir, "GPL570.annot.gz"))
g76_lines <- readLines(gzfile(file.path(bulk_dir, "GSE7696_series_matrix.txt.gz")))
b76 <- grep("^!series_matrix_table_begin", g76_lines)
e76 <- grep("^!series_matrix_table_end", g76_lines)
c76 <- g76_lines[grep("^!Sample_characteristics_ch1", g76_lines)]

dt76 <- fread(text = paste(g76_lines[(b76 + 1):(e76 - 1)], collapse = "\n"))
mat76 <- as.matrix(dt76[, -1, with = FALSE])
rownames(mat76) <- gsub('"', "", dt76[[1]])
if (max(mat76, na.rm = TRUE) > 50) mat76 <- log2(pmax(mat76, 0) + 1)
mat76 <- collapse_probes_to_gene(mat76, gpl570_map)

n76 <- ncol(mat76)
meta76 <- data.frame(sample = colnames(mat76), status = NA_real_, months = NA_real_,
                     disease = NA_character_, age = NA_real_, mgmt = NA_character_, stringsAsFactors = FALSE)
for (cl in c76) {
  vals <- parse_geo_row(cl)
  if (length(vals) != n76) next
  if (any(grepl("^survival status:", vals))) meta76$status <- suppressWarnings(as.numeric(sub("^survival status:\\s*", "", vals)))
  if (any(grepl("^survival time in months:", vals))) meta76$months <- suppressWarnings(as.numeric(sub("^survival time in months:\\s*", "", vals)))
  if (any(grepl("^disease status:", vals))) meta76$disease <- sub("^disease status:\\s*", "", vals)
  if (any(grepl("^age:", vals))) meta76$age <- suppressWarnings(as.numeric(sub("^age:\\s*", "", vals)))
  if (any(grepl("^mgmt status:", vals))) meta76$mgmt <- sub("^mgmt status:\\s*", "", vals)
}

sig76 <- compute_sig_zscore(mat76, C1QB_TAM_SIG)
meta76$C1QB_expr <- as.numeric(mat76["C1QB", ])
meta76$C1QB_TAM_score <- as.numeric(sig76)
meta76$OS_years <- meta76$months / 12.0
g76_df <- meta76 %>% filter(grepl("GBM", disease, ignore.case = TRUE) & !is.na(OS_years) & OS_years > 0 & !is.na(status))
g76_df$TAM_group  <- ifelse(g76_df$C1QB_TAM_score >= median(g76_df$C1QB_TAM_score), "High", "Low")
g76_df$C1QB_group <- ifelse(g76_df$C1QB_expr >= median(g76_df$C1QB_expr), "High", "Low")
g76_df$TAM_z      <- as.numeric(scale(g76_df$C1QB_TAM_score))
cat("GSE7696 GBM patients with OS:", nrow(g76_df), "\n")
cox76_mv <- coxph(Surv(OS_years, status) ~ TAM_z + age + mgmt, data = g76_df %>% filter(!is.na(age) & mgmt %in% c("M", "U")))
print(summary(cox76_mv))

# ==============================================================================
# 4. GSE4412 (Freije — Independent High-Grade Glioma Survival Validation)
# ==============================================================================
cat("\n=== [4/4] Processing GSE4412 (Freije, High-Grade Glioma) ===\n")
gpl96_map <- load_gpl_map(file.path(bulk_dir, "GPL96.annot.gz"))
g44_lines <- readLines(gzfile(file.path(bulk_dir, "GSE4412_GPL96_series_matrix.txt.gz")))
b44 <- grep("^!series_matrix_table_begin", g44_lines)
e44 <- grep("^!series_matrix_table_end", g44_lines)
c44 <- g44_lines[grep("^!Sample_characteristics_ch1", g44_lines)]

dt44 <- fread(text = paste(g44_lines[(b44 + 1):(e44 - 1)], collapse = "\n"))
mat44 <- as.matrix(dt44[, -1, with = FALSE])
rownames(mat44) <- gsub('"', "", dt44[[1]])
if (max(mat44, na.rm = TRUE) > 50) mat44 <- log2(pmax(mat44, 0) + 1)
mat44 <- collapse_probes_to_gene(mat44, gpl96_map)

n44 <- ncol(mat44)
meta44 <- data.frame(sample = colnames(mat44), living = NA_character_, days = NA_real_,
                     grade = NA_character_, age = NA_real_, stringsAsFactors = FALSE)
for (cl in c44) {
  vals <- parse_geo_row(cl)
  if (length(vals) != n44) next
  if (any(grepl("^living:", vals))) meta44$living <- sub("^living:\\s*", "", vals)
  if (any(grepl("^survival time:", vals))) meta44$days <- suppressWarnings(as.numeric(sub("^survival time:\\s*", "", vals)))
  if (any(grepl("^grade:", vals))) meta44$grade <- sub("^grade:\\s*", "", vals)
  if (any(grepl("^age:", vals))) meta44$age <- suppressWarnings(as.numeric(sub("^age:\\s*", "", vals)))
}

sig44 <- compute_sig_zscore(mat44, C1QB_TAM_SIG)
meta44$C1QB_expr <- as.numeric(mat44["C1QB", ])
meta44$C1QB_TAM_score <- as.numeric(sig44)
meta44$status <- ifelse(toupper(meta44$living) == "DECEASED", 1, ifelse(toupper(meta44$living) == "ALIVE", 0, NA))
meta44$OS_years <- meta44$days / 365.25
g44_df <- meta44 %>% filter(!is.na(OS_years) & OS_years > 0 & !is.na(status))
g44_df$TAM_group  <- ifelse(g44_df$C1QB_TAM_score >= median(g44_df$C1QB_TAM_score), "High", "Low")
g44_df$C1QB_group <- ifelse(g44_df$C1QB_expr >= median(g44_df$C1QB_expr), "High", "Low")
g44_df$TAM_z      <- as.numeric(scale(g44_df$C1QB_TAM_score))
cat("GSE4412 High-Grade Glioma patients with OS:", nrow(g44_df), "\n")
cox44_mv <- coxph(Surv(OS_years, status) ~ TAM_z + age + grade, data = g44_df %>% filter(!is.na(age) & !is.na(grade)))
print(summary(cox44_mv))

# Save all survival tables & multivariable Cox results
mv_table <- rbind(
  mv_table,
  extract_cox_df(cox76_mv, "GSE7696_GBM_C1QB_TAM_Sig"),
  extract_cox_df(cox44_mv, "GSE4412_HGG_C1QB_TAM_Sig")
)
write.csv(mv_table, file.path(out_dir, "Multivariable_Cox_Summary.csv"), row.names = FALSE)
write.csv(tcga_df, file.path(out_dir, "TCGA_GBMLGG_clinical_scores.csv"), row.names = FALSE)
write.csv(gse16_df, file.path(out_dir, "GSE16011_grade_scores.csv"), row.names = FALSE)
write.csv(g76_df, file.path(out_dir, "GSE7696_GBM_survival_scores.csv"), row.names = FALSE)
write.csv(g44_df, file.path(out_dir, "GSE4412_HGG_survival_scores.csv"), row.names = FALSE)

# ==============================================================================
# 5. PUBLICATION-GRADE FIGURE 8: MULTI-COHORT CLINICAL VALIDATION (2 x 3)
# ==============================================================================
cat("\n=== [5/5] Generating Publication Figure 8 ===\n")

# Panel A: TCGA-GBMLGG C1QB+ TAM Score by WHO Grade & Molecular Subtype
pA_df <- tcga_df %>% filter(!is.na(Grade)) %>%
  mutate(Grade = factor(Grade, levels = c("WHO II", "WHO III", "WHO IV (GBM)")))
pA <- ggplot(pA_df, aes(x = Grade, y = C1QB_TAM_score, fill = Grade)) +
  geom_violin(trim = FALSE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.24, outlier.size = 0.6, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("WHO II" = "#60A5FA", "WHO III" = "#F59E0B", "WHO IV (GBM)" = "#DC2626")) +
  annotate("text", x = 1.5, y = max(pA_df$C1QB_TAM_score) * 1.02,
           label = sprintf("Kruskal-Wallis P = %.2e", kw_grade$p.value),
           size = 3.3, fontface = "bold") +
  labs(title = "A. TCGA-GBMLGG (n = 661)",
       subtitle = "C1QB+ TAM Signature by WHO Grade",
       x = NULL, y = "C1QB+ TAM Signature Score (Z)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", color = "#111827"))

# Panel B: GSE16011 Gravendeel Normal vs WHO I-IV (Parallels 72-patient TMA!)
pB <- ggplot(gse16_df, aes(x = WHO_Grade, y = C1QB_TAM_score, fill = WHO_Grade)) +
  geom_violin(trim = FALSE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.26, outlier.size = 0.6, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("Normal" = "#94A3B8", "WHO I" = "#93C5FD", "WHO II" = "#60A5FA",
                               "WHO III" = "#F59E0B", "WHO IV" = "#DC2626")) +
  annotate("text", x = 2.6, y = max(gse16_df$C1QB_TAM_score) * 1.03,
           label = sprintf("Kruskal-Wallis P = %.2e", kw16$p.value),
           size = 3.3, fontface = "bold") +
  labs(title = sprintf("B. Gravendeel GSE16011 (n = %d)", nrow(gse16_df)),
       subtitle = "Validation across Normal & WHO Grades I-IV",
       x = NULL, y = "C1QB+ TAM Signature Score (Z)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", color = "#111827"))

# Panel C: TCGA-GBMLGG Median-Split KM (OS)
km_tcga <- plot_km_gg(tcga_df, "OS_years", "OS", "TAM_group",
                      "C. TCGA-GBMLGG Overall Survival",
                      "Pre-specified Median Split (C1QB+ TAM Signature)")
pC <- km_tcga$plot

# Panel D: TCGA-GBMLGG Multivariable Cox Forest Plot
fp_df <- extract_cox_df(cox_mv_tam, "TCGA") %>%
  mutate(
    label = recode(variable,
      "TAM_z" = "C1QB+ TAM Signature (per SD)",
      "Age_10yr" = "Age (per 10 years)",
      "Grade_fWHO III" = "WHO Grade III (vs II)",
      "Grade_fWHO IV (GBM)" = "WHO Grade IV GBM (vs II)",
      "Mol_fIDHmut-non-codel" = "IDHmut-non-codel (vs codel)",
      "Mol_fIDH-wildtype" = "IDH-wildtype (vs codel)",
      "Gender_fMALE" = "Male (vs Female)"
    ),
    sig = p_value < 0.05,
    p_lbl = ifelse(p_value < 0.001, sprintf("%.2e", p_value), sprintf("%.3f", p_value)),
    hr_lbl = sprintf("%.2f (%.2f-%.2f)", HR, CI_low, CI_high)
  )
fp_df$label <- factor(fp_df$label, levels = rev(fp_df$label))

pD <- ggplot(fp_df, aes(x = HR, y = label, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.22, linewidth = 0.85) +
  geom_point(size = 3.2) +
  geom_text(aes(x = max(CI_high) * 1.08, label = paste0(hr_lbl, "  P=", p_lbl)),
            hjust = 0, size = 2.8, color = "#111827", fontface = "bold") +
  scale_color_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#64748B")) +
  scale_x_log10(expand = expansion(mult = c(0.05, 0.58))) +
  labs(title = sprintf("D. TCGA-GBMLGG Multivariable Cox (n = %d)", cox_mv_tam$n),
       subtitle = sprintf("Adjusted for Age, Grade, IDH/1p19q & Sex (C-index = %.3f)", summary(cox_mv_tam)$concordance[1]),
       x = "Hazard Ratio (95% CI, log scale)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        axis.text.y = element_text(face = "bold", size = 8.8, color = "#111827"))

# Panel E: GSE4412 Independent Validation KM (High-Grade Glioma)
km_44 <- plot_km_gg(g44_df, "OS_years", "status", "TAM_group",
                    sprintf("E. Independent Validation: GSE4412 (n = %d)", nrow(g44_df)),
                    "High-Grade Glioma (Median Split, C1QB+ TAM Sig)")
pE <- km_44$plot

# Panel F: GSE7696 Independent Validation KM (TMZ+RT GBM)
km_76 <- plot_km_gg(g76_df, "OS_years", "status", "TAM_group",
                    sprintf("F. Independent Validation: GSE7696 (n = %d)", nrow(g76_df)),
                    "TMZ+RT Glioblastoma (Median Split, C1QB+ TAM Sig)")
pF <- km_76$plot

fig8 <- (pA | pB | pC) / (pD | pE | pF) +
  plot_annotation(
    title = "Multi-Cohort Clinical Validation of the Single-Cell-Defined C1QB+ TAM Signature in Glioma",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5, color = "#111827"))
  )

ggsave(file.path(out_dir, "Fig8_Bulk_Clinical_Validation.png"), fig8, width = 18.5, height = 10.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig8_Bulk_Clinical_Validation.pdf"), fig8, width = 18.5, height = 10.5, bg = "white")
cat("Saved Fig8_Bulk_Clinical_Validation.png & .pdf successfully!\n")
