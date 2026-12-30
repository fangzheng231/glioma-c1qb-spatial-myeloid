#!/usr/bin/env Rscript
# 06a_export_tme_for_liana.R
# Export stratified GBM TME (ndGBM + rGBM) sparse counts & metadata for LIANA CCC,
# and update myeloid subtype mapping for drug2cell.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

base_dir <- "C:/Users/Adrien/.gemini/antigravity/scratch/glioma_c1qb_scRNA"
out_dir  <- file.path(base_dir, "results", "05_liana_drug2cell", "tme_export")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("[1/4] Loading annotated global atlas and processed myeloid object...\n")
seu_all <- readRDS(file.path(base_dir, "results", "01_qc_merge", "scRNA_all_annotated.rds"))
mye     <- readRDS(file.path(base_dir, "results", "02_myeloid", "myeloid_processed.rds"))

# 1. Save updated myeloid subtype table (matching Fig 2 exact labels) for drug2cell
mye_meta <- mye@meta.data
mye_sub_col <- if ("cell_subtypes" %in% colnames(mye_meta)) "cell_subtypes" else "seurat_clusters"
mye_export_meta <- data.frame(
  barcode      = rownames(mye_meta),
  cell_subtype = as.character(mye_meta[[mye_sub_col]]),
  C1QB_status  = as.character(mye_meta$C1QB_status),
  Condition    = as.character(mye_meta$Condition),
  Dataset      = as.character(mye_meta$Dataset),
  Sample       = as.character(mye_meta$Sample),
  stringsAsFactors = FALSE
)
write.csv(mye_export_meta,
          file.path(base_dir, "results", "05_liana_drug2cell", "myeloid_subtypes_map.csv"),
          row.names = FALSE)
cat("Saved myeloid_subtypes_map.csv with", nrow(mye_export_meta), "cells.\n")
print(table(mye_export_meta$cell_subtype))

# 2. Map fine-grained myeloid subtypes onto global atlas for GBM TME (ndGBM + rGBM)
cat("[2/4] Building stratified GBM TME subset for LIANA...\n")
meta_all <- seu_all@meta.data
major_col <- if ("celltype" %in% colnames(meta_all)) "celltype" else if ("cell_type" %in% colnames(meta_all)) "cell_type" else "major_type"
tme_label <- as.character(meta_all[[major_col]])
names(tme_label) <- rownames(meta_all)

# Replace Myeloid with fine-grained subtypes
common_mye <- intersect(rownames(meta_all), rownames(mye_meta))
mye_fine <- as.character(mye_meta[common_mye, mye_sub_col])
# Collapse homeostatic microglia subtypes into Mg_Homeostatic for clean CCC
mye_fine[mye_fine %in% c("Mg_P2RY12", "Mg_Homeostatic_1", "Mg_Homeostatic_2")] <- "Mg_Homeostatic"
tme_label[common_mye] <- mye_fine
tme_label[tme_label == "T/NK"] <- "T_NK"
tme_label[tme_label == "Pericyte/SMC"] <- "Pericyte_SMC"

seu_all$tme_celltype <- tme_label

# Keep GBM tumor samples (ndGBM + rGBM) and core TME populations
keep_types <- c(
  "Glioma", "T_NK", "Endothelial", "Pericyte_SMC", "Oligodendrocyte",
  "Mg_Homeostatic", "TAM_C1QB_CD163", "TAM_C1QB_SPP1", "TAM_C1QB_TREM2",
  "TAM_C1QB_APOE", "TAM_C1QB_MKI67", "Mono_VCAN_VEGFA", "Neu_FCGR3B"
)
gbm_cells <- rownames(meta_all)[
  meta_all$Condition %in% c("ndGBM", "rGBM") &
    seu_all$tme_celltype %in% keep_types
]

set.seed(42)
sel_cells <- unlist(lapply(keep_types, function(ct) {
  pool <- gbm_cells[seu_all$tme_celltype[gbm_cells] == ct]
  if (length(pool) > 2000) sample(pool, 2000) else pool
}))

cat("Selected GBM TME cells:", length(sel_cells), "\n")
print(table(seu_all$tme_celltype[sel_cells]))

# 3. Extract raw counts (Seurat v5 JoinLayers safe)
cat("[3/4] Extracting sparse raw counts...\n")
seu_sub <- subset(seu_all, cells = sel_cells)
if ("RNA" %in% Assays(seu_sub)) {
  DefaultAssay(seu_sub) <- "RNA"
  if (inherits(seu_sub[["RNA"]], "Assay5") && length(Layers(seu_sub[["RNA"]], search = "counts")) > 1) {
    seu_sub[["RNA"]] <- JoinLayers(seu_sub[["RNA"]])
  }
}
counts_mat <- GetAssayData(seu_sub, assay = "RNA", layer = "counts")
# Filter genes expressed in >= 15 cells to keep matrix compact
keep_genes <- Matrix::rowSums(counts_mat > 0) >= 15
counts_mat <- counts_mat[keep_genes, ]
cat("Export matrix dim (genes x cells):", nrow(counts_mat), "x", ncol(counts_mat), "\n")

# 4. Write sparse MatrixMarket + metadata
cat("[4/4] Writing MatrixMarket files...\n")
writeMM(counts_mat, file.path(out_dir, "counts.mtx"))
writeLines(rownames(counts_mat), file.path(out_dir, "genes.txt"))
writeLines(colnames(counts_mat), file.path(out_dir, "barcodes.txt"))

sub_meta <- seu_sub@meta.data
out_meta <- data.frame(
  barcode      = rownames(sub_meta),
  tme_celltype = as.character(sub_meta$tme_celltype),
  Condition    = as.character(sub_meta$Condition),
  Dataset      = as.character(sub_meta$Dataset),
  Sample       = as.character(sub_meta$Sample),
  stringsAsFactors = FALSE
)
write.csv(out_meta, file.path(out_dir, "metadata.csv"), row.names = FALSE)
cat("DONE exporting GBM TME for LIANA!\n")
