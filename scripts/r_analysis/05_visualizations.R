# ==============================================================================
# Script: 05_visualizations.R
# Phase 8: Publication-ready Volcano Plot and Top DEGs Z-score Heatmap
# ==============================================================================

required_pkgs <- c("DESeq2", "ggplot2", "pheatmap", "RColorBrewer")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop("Missing R packages: ", paste(missing_pkgs, collapse = ", "))
}

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 1. Load DESeq2 results and saved dds object ----------------------------------
res_all <- read.csv("results/04_de_analysis/deseq2_results_all.csv", stringsAsFactors = FALSE)
dds <- readRDS("results/04_de_analysis/dds_object.rds")

# 2. Volcano Plot --------------------------------------------------------------
volc <- res_all[!is.na(res_all$padj) & !is.na(res_all$log2FoldChange), ]
volc$padj_capped <- pmax(volc$padj, 1e-60) # cap extreme p-values for clean plotting
volc$neg_log10_padj <- -log10(volc$padj_capped)

volc$regulation <- "Not significant"
volc$regulation[volc$padj < 0.05 & volc$log2FoldChange >= 1]  <- "Up in Tumor"
volc$regulation[volc$padj < 0.05 & volc$log2FoldChange <= -1] <- "Down in Tumor"
volc$regulation <- factor(
  volc$regulation,
  levels = c("Up in Tumor", "Down in Tumor", "Not significant")
)

n_up <- sum(volc$regulation == "Up in Tumor")
n_down <- sum(volc$regulation == "Down in Tumor")

# Select top 10 Up and top 10 Down genes with valid symbols to label
top_up <- head(volc[volc$regulation == "Up in Tumor" & !is.na(volc$symbol) & volc$symbol != "", ], 10)
top_down <- head(volc[volc$regulation == "Down in Tumor" & !is.na(volc$symbol) & volc$symbol != "", ], 10)
label_df <- rbind(top_up, top_down)

p_volcano <- ggplot(volc, aes(x = log2FoldChange, y = neg_log10_padj, color = regulation)) +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  scale_color_manual(
    values = c(
      "Up in Tumor" = "#C53030",
      "Down in Tumor" = "#2B6CB0",
      "Not significant" = "grey75"
    )
  ) +
  labs(
    title = "Differential Expression — LUAD Tumor vs. Adjacent Normal",
    subtitle = sprintf("padj < 0.05 & |log2FC| >= 1  |  Up: %d  |  Down: %d", n_up, n_down),
    x = expression(log[2]~Fold~Change~(shrunk)),
    y = expression(-log[10]~(adjusted~p-value)),
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

if (has_ggrepel) {
  p_volcano <- p_volcano +
    ggrepel::geom_text_repel(
      data = label_df,
      aes(label = symbol),
      size = 3.2,
      max.overlaps = 20,
      box.padding = 0.35,
      show.legend = FALSE
    )
} else {
  p_volcano <- p_volcano +
    geom_text(
      data = label_df,
      aes(label = symbol),
      size = 3.0,
      vjust = -0.6,
      check_overlap = TRUE,
      show.legend = FALSE
    )
}

ggsave("figures/07_volcano_plot.png", plot = p_volcano, width = 8.5, height = 6.5, dpi = 300)
cat("Saved Volcano plot: figures/07_volcano_plot.png\n")

# 3. Heatmap of Top 40 DEGs (Top 20 Up + Top 20 Down, VST Z-score) -------------
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

top20_up <- head(volc[volc$regulation == "Up in Tumor" & !is.na(volc$symbol), ], 20)
top20_down <- head(volc[volc$regulation == "Down in Tumor" & !is.na(volc$symbol), ], 20)
top40 <- rbind(top20_up, top20_down)

# Match by entrez_id (rownames of vst_mat)
selected_ids <- as.character(top40$entrez_id)
heat_mat <- vst_mat[selected_ids, , drop = FALSE]
rownames(heat_mat) <- ifelse(
  duplicated(top40$symbol) | is.na(top40$symbol),
  selected_ids,
  top40$symbol
)

# Row-wise Z-score scaling so each gene's relative pattern across samples is clear
heat_z <- t(scale(t(heat_mat)))

meta <- as.data.frame(colData(dds))
annotation_col <- data.frame(
  Condition = meta$condition,
  Patient = meta$patient_id,
  row.names = rownames(meta)
)
annotation_colors <- list(
  Condition = c(Normal = "#2B6CB0", Tumor = "#C53030")
)

pheatmap(
  heat_z,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  fontsize_row = 8.5,
  fontsize_col = 10,
  main = "Top 40 Differentially Expressed Genes (VST Z-score)",
  filename = "figures/08_top_degs_heatmap.png",
  width = 8.5,
  height = 9.5
)
cat("Saved Top DEGs heatmap: figures/08_top_degs_heatmap.png\n")
