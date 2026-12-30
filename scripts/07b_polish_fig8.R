#!/usr/bin/env Rscript
# 07b_polish_fig8.R — Upgraded 2x3 Publication Figure 8 (WHO Grade, IDH/1p19q, GSE16011, OS, DSS, Multivariable Cox)

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

out_dir  <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA/results/06_bulk_clinical"
tcga_df  <- read.csv(file.path(out_dir, "TCGA_GBMLGG_clinical_scores.csv"), stringsAsFactors = FALSE)
gse16_df <- read.csv(file.path(out_dir, "GSE16011_grade_scores.csv"), stringsAsFactors = FALSE)
mv_all   <- read.csv(file.path(out_dir, "Multivariable_Cox_Summary.csv"), stringsAsFactors = FALSE)

plot_km_gg <- function(df, time_col, status_col, group_col, title_txt, subtitle_txt = "",
                       xlab_txt = "Survival Time (Years)", palette = c("#2563EB", "#DC2626")) {
  d <- df[!is.na(df[[time_col]]) & !is.na(df[[status_col]]) & !is.na(df[[group_col]]) & df[[time_col]] > 0, ]
  d$t_yr <- as.numeric(d[[time_col]])
  d$ev   <- as.numeric(d[[status_col]])
  d$grp  <- factor(d[[group_col]], levels = c("Low", "High"))

  fit <- survfit(Surv(t_yr, ev) ~ grp, data = d)
  sd  <- survdiff(Surv(t_yr, ev) ~ grp, data = d)
  p_lr <- 1 - pchisq(sd$chisq, df = 1)
  cx  <- coxph(Surv(t_yr, ev) ~ grp, data = d)
  hr  <- exp(coef(cx)[1])
  ci  <- exp(confint(cx)[1, ])

  km_df <- data.frame(
    time  = fit$time, surv = fit$surv, lower = fit$lower, upper = fit$upper,
    group = rep(gsub("^grp=", "", names(fit$strata)), fit$strata)
  )
  km_df <- rbind(data.frame(time = 0, surv = 1, lower = 1, upper = 1, group = c("Low", "High")), km_df)
  km_df$group <- factor(km_df$group, levels = c("Low", "High"))

  n_lo <- sum(d$grp == "Low")
  n_hi <- sum(d$grp == "High")
  p_txt <- ifelse(p_lr < 1e-4, sprintf("Log-rank P = %.2e", p_lr), sprintf("Log-rank P = %.4f", p_lr))
  hr_txt <- sprintf("HR = %.2f (95%% CI: %.2f-%.2f)", hr, ci[1], ci[2])
  cat(sprintf("%s: n=%d | HR=%.2f (%.2f-%.2f) | P=%.3e\n", title_txt, nrow(d), hr, ci[1], ci[2], p_lr))

  ggplot(km_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
    geom_step(linewidth = 1.15) +
    scale_color_manual(
      values = c("Low" = palette[1], "High" = palette[2]),
      labels = c(paste0("Low (n=", n_lo, ")"), paste0("High (n=", n_hi, ")")),
      name = NULL
    ) +
    scale_fill_manual(values = c("Low" = palette[1], "High" = palette[2]), guide = "none") +
    annotate("text", x = max(km_df$time) * 0.03, y = 0.12, hjust = 0, vjust = 0,
             label = paste0(p_txt, "\n", hr_txt), size = 3.3, fontface = "bold", color = "#111827") +
    coord_cartesian(ylim = c(0, 1.03)) +
    labs(title = title_txt, subtitle = subtitle_txt, x = xlab_txt, y = "Survival Probability") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 11.5, hjust = 0),
      plot.subtitle = element_text(size = 9, color = "#4B5563"),
      legend.position = c(0.75, 0.86),
      legend.background = element_rect(fill = alpha("white", 0.88), color = "#E5E7EB", linewidth = 0.4),
      legend.text = element_text(size = 8.8, face = "bold"),
      axis.title = element_text(face = "bold", size = 10),
      axis.text = element_text(color = "#111827")
    )
}

# Panel A: TCGA WHO Grade
pA_df <- tcga_df %>% filter(!is.na(Grade)) %>%
  mutate(Grade = factor(Grade, levels = c("WHO II", "WHO III", "WHO IV (GBM)")))
kw_g <- kruskal.test(C1QB_TAM_score ~ Grade, data = pA_df)$p.value
pA <- ggplot(pA_df, aes(x = Grade, y = C1QB_TAM_score, fill = Grade)) +
  geom_violin(trim = FALSE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.24, outlier.size = 0.6, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("WHO II" = "#60A5FA", "WHO III" = "#F59E0B", "WHO IV (GBM)" = "#DC2626")) +
  annotate("text", x = 1.6, y = max(pA_df$C1QB_TAM_score) * 1.03,
           label = sprintf("Kruskal-Wallis P = %.2e", kw_g), size = 3.3, fontface = "bold") +
  labs(title = sprintf("A. TCGA-GBMLGG by WHO Grade (n = %d)", nrow(pA_df)),
       subtitle = "Stepwise enrichment of C1QB+ TAM signature",
       x = NULL, y = "C1QB+ TAM Signature Score (Z)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", color = "#111827"))

# Panel B: TCGA WHO 2021 IDH / 1p19q Molecular Subtype
pB_df <- tcga_df %>% filter(!is.na(Mol_Subtype)) %>%
  mutate(Mol_Subtype = factor(Mol_Subtype, levels = c("IDHmut-codel", "IDHmut-non-codel", "IDH-wildtype")))
kw_m <- kruskal.test(C1QB_TAM_score ~ Mol_Subtype, data = pB_df)$p.value
pB <- ggplot(pB_df, aes(x = Mol_Subtype, y = C1QB_TAM_score, fill = Mol_Subtype)) +
  geom_violin(trim = FALSE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.24, outlier.size = 0.6, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("IDHmut-codel" = "#34D399", "IDHmut-non-codel" = "#F59E0B", "IDH-wildtype" = "#DC2626")) +
  annotate("text", x = 1.6, y = max(pB_df$C1QB_TAM_score) * 1.03,
           label = sprintf("Kruskal-Wallis P = %.2e", kw_m), size = 3.3, fontface = "bold") +
  labs(title = sprintf("B. TCGA-GBMLGG by IDH/1p19q Subtype (n = %d)", nrow(pB_df)),
       subtitle = "Highest infiltration in IDH-wildtype glioma",
       x = NULL, y = "C1QB+ TAM Signature Score (Z)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", size = 9, color = "#111827"))

# Panel C: Gravendeel GSE16011 Normal + WHO I-IV
gse16_df$WHO_Grade <- factor(gse16_df$WHO_Grade, levels = c("Normal", "WHO I", "WHO II", "WHO III", "WHO IV"))
kw16 <- kruskal.test(C1QB_TAM_score ~ WHO_Grade, data = gse16_df)$p.value
pC <- ggplot(gse16_df, aes(x = WHO_Grade, y = C1QB_TAM_score, fill = WHO_Grade)) +
  geom_violin(trim = FALSE, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.26, outlier.size = 0.6, alpha = 0.9, color = "#111827") +
  scale_fill_manual(values = c("Normal" = "#94A3B8", "WHO I" = "#93C5FD", "WHO II" = "#60A5FA",
                               "WHO III" = "#F59E0B", "WHO IV" = "#DC2626")) +
  annotate("text", x = 2.6, y = max(gse16_df$C1QB_TAM_score) * 1.04,
           label = sprintf("Kruskal-Wallis P = %.2e", kw16), size = 3.3, fontface = "bold") +
  labs(title = sprintf("C. External Cohort: Gravendeel GSE16011 (n = %d)", nrow(gse16_df)),
       subtitle = "Independent validation across Normal & WHO Grades I-IV",
       x = NULL, y = "C1QB+ TAM Signature Score (Z)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "#4B5563"),
        axis.text.x = element_text(face = "bold", color = "#111827"))

# Panel D: TCGA OS
pD <- plot_km_gg(tcga_df, "OS_years", "OS", "TAM_group",
                 "D. TCGA-GBMLGG Overall Survival (OS)",
                 "Pre-specified Median Split (C1QB+ TAM Signature)",
                 xlab_txt = "Overall Survival (Years)")

# Panel E: TCGA DSS
pE <- plot_km_gg(tcga_df, "DSS_years", "DSS", "TAM_group",
                 "E. TCGA-GBMLGG Disease-Specific Survival (DSS)",
                 "Pre-specified Median Split (C1QB+ TAM Signature)",
                 xlab_txt = "Disease-Specific Survival (Years)")

# Panel F: TCGA Multivariable Cox Forest Plot
fp_df <- mv_all %>% filter(model == "TCGA_GBMLGG_C1QB_TAM_Sig") %>%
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

pF <- ggplot(fp_df, aes(x = HR, y = label, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.7) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.22, linewidth = 0.85, orientation = "y") +
  geom_point(size = 3.2) +
  geom_text(aes(x = max(CI_high) * 1.10, label = paste0(hr_lbl, "  P=", p_lbl)),
            hjust = 0, size = 2.8, color = "#111827", fontface = "bold") +
  scale_color_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#64748B")) +
  scale_x_log10(expand = expansion(mult = c(0.05, 0.62))) +
  labs(title = sprintf("F. TCGA-GBMLGG Multivariable Cox (n = %d)", fp_df$n[1]),
       subtitle = sprintf("Adjusted for Age, Grade, IDH/1p19q & Sex (C-index = %.3f)", fp_df$c_index[1]),
       x = "Hazard Ratio (95% CI, log scale)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 8.8, color = "#4B5563"),
        axis.text.y = element_text(face = "bold", size = 8.8, color = "#111827"))

fig8 <- ((pA | pB | pC) / (pD | pE | pF)) +
  plot_annotation(tag_levels = "A") &
  labs(title = NULL, subtitle = NULL) &
  theme(plot.tag = element_text(face = "bold", size = 15, color = "#111827"))

ggsave(file.path(out_dir, "Fig8_Bulk_Clinical_Validation.png"), fig8, width = 19, height = 10.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig8_Bulk_Clinical_Validation.pdf"), fig8, width = 19, height = 10.6, bg = "white")
cat("Upgraded Fig8 saved!\n")
