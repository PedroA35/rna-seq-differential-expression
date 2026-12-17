# ==============================================================================
# Script: 03_qc_and_deseq2.R
# Phase 5: Sample-level Quality Control (PCA & Sample Distance Clustering)
# (Phase 6: Differential Expression with DESeq2 will be added in the next phase)
# ==============================================================================

# 1. Load required packages ----------------------------------------------------
required_pkgs <- c("DESeq2", "ggplot2", "pheatmap", "RColorBrewer")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing R packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install them in R with:\n",
    "  install.packages(c('BiocManager', 'ggplot2', 'pheatmap', 'RColorBrewer'))\n",
    "  BiocManager::install('DESeq2')"
  )
}

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 2. Load count matrix and metadata --------------------------------------------
counts_df <- read.delim(
  "results/03_quant/counts_matrix.tsv",
  row.names = 1,
  check.names = FALSE
)
metadata <- read.csv("data/metadata/samplesheet.csv", stringsAsFactors = FALSE)

# Ensure processing_batch is tracked so we can verify there is no batch effect
metadata$processing_batch <- ifelse(
  metadata$patient_id %in% c("Patient1", "Patient2"),
  "batch1",
  "batch2"
)

# Reorder count columns to match metadata row order (critical sanity check!)
stopifnot(all(metadata$sample_id %in% colnames(counts_df)))
counts_mat <- as.matrix(counts_df[, metadata$sample_id])
stopifnot(identical(colnames(counts_mat), metadata$sample_id))

rownames(metadata) <- metadata$sample_id
metadata$condition <- factor(metadata$condition, levels = c("Normal", "Tumor"))
metadata$patient_id <- factor(metadata$patient_id)
metadata$processing_batch <- factor(metadata$processing_batch)

cat("Loaded count matrix:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")
print(table(metadata$condition, metadata$processing_batch))

# 3. Create DESeqDataSet and pre-filter lowly expressed genes ------------------
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData = metadata,
  design = ~ patient_id + condition
)

# Remove genes with very low total counts across all samples
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes retained after low-count filtering (>= 10 total counts):", nrow(dds), "\n")

# 4. Variance Stabilizing Transformation (VST) for QC --------------------------
# blind = TRUE ensures the transformation does not use the design formula (unbiased QC)
vsd <- vst(dds, blind = TRUE)

# 5. PCA Plot (condition, patient_id, processing_batch) ------------------------
pca_data <- plotPCA(
  vsd,
  intgroup = c("condition", "patient_id", "processing_batch"),
  returnData = TRUE
)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, shape = processing_batch)) +
  geom_point(size = 4.5, alpha = 0.9) +
  geom_text(
    aes(label = patient_id),
    vjust = -1.2,
    size = 3.5,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c("Normal" = "#2B6CB0", "Tumor" = "#C53030")) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("Sample QC — PCA (VST-transformed counts)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave("figures/01_pca_qc.png", plot = p_pca, width = 7.5, height = 5.5, dpi = 300)
cat("Saved PCA plot: figures/01_pca_qc.png\n")

# 6. Sample-to-sample distance heatmap -----------------------------------------
sample_dists <- dist(t(assay(vsd)))
sample_dist_mat <- as.matrix(sample_dists)

annotation_col <- data.frame(
  Condition = metadata$condition,
  Patient = metadata$patient_id,
  Batch = metadata$processing_batch,
  row.names = rownames(metadata)
)
annotation_colors <- list(
  Condition = c(Normal = "#2B6CB0", Tumor = "#C53030"),
  Batch = c(batch1 = "#4A5568", batch2 = "#D69E2E")
)

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pheatmap(
  sample_dist_mat,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  col = colors,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  main = "Sample-to-Sample Euclidean Distances (VST)",
  filename = "figures/02_sample_distance_heatmap.png",
  width = 8,
  height = 6.5
)
cat("Saved distance heatmap: figures/02_sample_distance_heatmap.png\n")

# ==============================================================================
# Phase 6: Normalization & Differential Expression Analysis (DESeq2)
# ==============================================================================

dir.create("results/04_de_analysis", showWarnings = FALSE, recursive = TRUE)

cat("\n>>> Running DESeq2 with paired design (~ patient_id + condition)...\n")
dds <- DESeq(dds)

# 7. Size factors (median-of-ratios normalization) -----------------------------
cat("\nDESeq2 Size Factors:\n")
print(round(sizeFactors(dds), 3))

# 8. Dispersion diagnostic plot ------------------------------------------------
png("figures/03_dispersion_plot.png", width = 1800, height = 1400, res = 250)
plotDispEsts(dds, main = "DESeq2 Dispersion Estimates")
dev.off()
cat("Saved dispersion plot: figures/03_dispersion_plot.png\n")

# 9. Extract results (Tumor vs Normal) & LFC shrinkage -------------------------
res_raw <- results(dds, contrast = c("condition", "Tumor", "Normal"), alpha = 0.05)
cat("\nRaw DESeq2 summary (alpha = 0.05):\n")
summary(res_raw)

# Shrink log2FoldChange to reduce noise from low-count genes
if (requireNamespace("apeglm", quietly = TRUE)) {
  cat("Applying apeglm LFC shrinkage...\n")
  res_shrunk <- lfcShrink(dds, coef = "condition_Tumor_vs_Normal", type = "apeglm")
} else if (requireNamespace("ashr", quietly = TRUE)) {
  cat("Applying ashr LFC shrinkage...\n")
  res_shrunk <- lfcShrink(dds, contrast = c("condition", "Tumor", "Normal"), type = "ashr")
} else {
  cat("Note: Neither 'apeglm' nor 'ashr' installed; using 'normal' LFC shrinkage.\n")
  res_shrunk <- lfcShrink(dds, contrast = c("condition", "Tumor", "Normal"), type = "normal")
}

png("figures/04_ma_plot.png", width = 1800, height = 1400, res = 250)
plotMA(res_shrunk, ylim = c(-8, 8), main = "MA Plot — Tumor vs Normal (Shrunk LFC)")
dev.off()
cat("Saved MA plot: figures/04_ma_plot.png\n")

# 10. Annotate Entrez Gene IDs -> Gene Symbols ---------------------------------
res_df <- as.data.frame(res_shrunk)
res_df$entrez_id <- rownames(res_df)
res_df$lfc_unshrunk <- res_raw[rownames(res_df), "log2FoldChange"]

if (requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {
  res_df$symbol <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = res_df$entrez_id,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )
  res_df$gene_name <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = res_df$entrez_id,
    column = "GENENAME",
    keytype = "ENTREZID",
    multiVals = "first"
  )
} else {
  warning("Packages 'org.Hs.eg.db' / 'AnnotationDbi' not installed; skipping symbol mapping.")
  res_df$symbol <- NA_character_
  res_df$gene_name <- NA_character_
}

# Order by adjusted p-value
res_df <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]
cols_order <- c(
  "entrez_id", "symbol", "gene_name",
  "baseMean", "log2FoldChange", "lfc_unshrunk", "lfcSE", "pvalue", "padj"
)
res_df <- res_df[, intersect(cols_order, colnames(res_df))]

# 11. Filter significant DEGs (padj < 0.05 & |log2FC| >= 1) --------------------
sig_df <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1)
up_df <- subset(sig_df, log2FoldChange >= 1)
down_df <- subset(sig_df, log2FoldChange <= -1)

cat(sprintf(
  "\n=== Differential Expression Summary (padj < 0.05 & |log2FC| >= 1) ===\n"
))
cat("Total significant DEGs:", nrow(sig_df), "\n")
cat("  Up-regulated in Tumor:  ", nrow(up_df), "\n")
cat("  Down-regulated in Tumor:", nrow(down_df), "\n")

cat("\nTop 10 Up-regulated genes:\n")
print(head(up_df[, c("entrez_id", "symbol", "baseMean", "log2FoldChange", "padj")], 10), row.names = FALSE)

cat("\nTop 10 Down-regulated genes:\n")
print(head(down_df[, c("entrez_id", "symbol", "baseMean", "log2FoldChange", "padj")], 10), row.names = FALSE)

# 12. Save outputs -------------------------------------------------------------
write.csv(res_df, "results/04_de_analysis/deseq2_results_all.csv", row.names = FALSE)
write.csv(sig_df, "results/04_de_analysis/deseq2_results_sig.csv", row.names = FALSE)

norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts, "results/04_de_analysis/normalized_counts.csv")
saveRDS(dds, "results/04_de_analysis/dds_object.rds")

cat("\nSaved DESeq2 outputs to results/04_de_analysis/\n")
