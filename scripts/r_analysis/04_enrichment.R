# ==============================================================================
# Script: 04_enrichment.R
# Phase 7: Functional Enrichment Analysis (ORA: GO & KEGG; GSEA: GO & KEGG)
# ==============================================================================

required_pkgs <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "ggplot2", "patchwork")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing R packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install them in R with:\n",
    "  install.packages(c('ggplot2', 'patchwork'))\n",
    "  BiocManager::install(c('clusterProfiler', 'org.Hs.eg.db', 'enrichplot'))"
  )
}

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(patchwork)

set.seed(42)

dir.create("results/05_enrichment", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 1. Load DESeq2 results -------------------------------------------------------
res_all <- read.csv("results/04_de_analysis/deseq2_results_all.csv", stringsAsFactors = FALSE)
res_all$entrez_id <- as.character(res_all$entrez_id)

# Background universe = all genes tested in DESeq2 (avoids tissue-expression bias)
universe_ids <- unique(res_all$entrez_id[!is.na(res_all$entrez_id)])

sig_up <- unique(res_all$entrez_id[
  !is.na(res_all$padj) & res_all$padj < 0.05 & res_all$log2FoldChange >= 1
])
sig_down <- unique(res_all$entrez_id[
  !is.na(res_all$padj) & res_all$padj < 0.05 & res_all$log2FoldChange <= -1
])

cat("Background universe genes:", length(universe_ids), "\n")
cat("Significant Up-regulated (ORA):", length(sig_up), "\n")
cat("Significant Down-regulated (ORA):", length(sig_down), "\n\n")

# 2. Over-Representation Analysis (ORA) — GO Biological Process ----------------
cat(">>> Running GO Biological Process ORA (Up & Down separately)...\n")
ego_up <- enrichGO(
  gene          = sig_up,
  universe      = universe_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

ego_down <- enrichGO(
  gene          = sig_down,
  universe      = universe_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

write.csv(as.data.frame(ego_up), "results/05_enrichment/go_bp_up.csv", row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/05_enrichment/go_bp_down.csv", row.names = FALSE)

p_go_up <- dotplot(ego_up, showCategory = 10) +
  ggtitle("GO BP — Up-regulated in Tumor") +
  theme(plot.title = element_text(face = "bold", size = 11))

p_go_down <- dotplot(ego_down, showCategory = 10) +
  ggtitle("GO BP — Down-regulated in Tumor") +
  theme(plot.title = element_text(face = "bold", size = 11))

p_go_combined <- p_go_up + p_go_down
ggsave("figures/05_go_bp_ora_dotplot.png", plot = p_go_combined, width = 14, height = 6.5, dpi = 300)
cat("Saved GO ORA dotplot: figures/05_go_bp_ora_dotplot.png\n")

# 3. Over-Representation Analysis (ORA) — KEGG Pathways ------------------------
cat(">>> Running KEGG ORA (Up & Down separately)...\n")
tryCatch({
  ekegg_up <- enrichKEGG(
    gene          = sig_up,
    universe      = universe_ids,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  ekegg_down <- enrichKEGG(
    gene          = sig_down,
    universe      = universe_ids,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  write.csv(as.data.frame(ekegg_up), "results/05_enrichment/kegg_up.csv", row.names = FALSE)
  write.csv(as.data.frame(ekegg_down), "results/05_enrichment/kegg_down.csv", row.names = FALSE)
  cat("Saved KEGG ORA tables.\n")
}, error = function(e) {
  warning("KEGG ORA failed (check internet connection): ", conditionMessage(e))
})

# 4. Gene Set Enrichment Analysis (GSEA) — threshold-free ----------------------
cat(">>> Running GSEA (ranked by shrunk log2FoldChange)...\n")
ranked_df <- res_all[!is.na(res_all$log2FoldChange) & !is.na(res_all$entrez_id), ]
# Ensure unique Entrez IDs and deterministic decreasing sort with tiny tie-breaker
ranked_df <- ranked_df[!duplicated(ranked_df$entrez_id), ]
gene_list <- ranked_df$log2FoldChange
names(gene_list) <- ranked_df$entrez_id
gene_list <- sort(gene_list, decreasing = TRUE)

gsea_go <- gseGO(
  geneList      = gene_list,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  minGSSize     = 15,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  seed          = TRUE,
  verbose       = FALSE
)
gsea_go_readable <- setReadable(gsea_go, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
write.csv(as.data.frame(gsea_go_readable), "results/05_enrichment/gsea_go_bp.csv", row.names = FALSE)

tryCatch({
  gsea_kegg <- gseKEGG(
    geneList      = gene_list,
    organism      = "hsa",
    minGSSize     = 15,
    maxGSSize     = 500,
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    seed          = TRUE,
    verbose       = FALSE
  )
  gsea_kegg_readable <- setReadable(gsea_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(gsea_kegg_readable), "results/05_enrichment/gsea_kegg.csv", row.names = FALSE)

  p_gsea <- dotplot(gsea_kegg, showCategory = 10, split = ".sign") +
    facet_grid(. ~ .sign) +
    ggtitle("GSEA KEGG Pathways (Activated vs. Suppressed in Tumor)") +
    theme(plot.title = element_text(face = "bold"))
  ggsave("figures/06_gsea_kegg_dotplot.png", plot = p_gsea, width = 12, height = 6.5, dpi = 300)
  cat("Saved GSEA KEGG dotplot: figures/06_gsea_kegg_dotplot.png\n")
}, error = function(e) {
  warning("GSEA KEGG failed (check internet connection): ", conditionMessage(e))
})

# 5. Print concise summary -----------------------------------------------------
cat("\n=== Enrichment Summary ===\n")
cat("Top 5 GO BP Up-regulated (ORA):\n")
print(head(as.data.frame(ego_up)[, c("Description", "GeneRatio", "p.adjust", "Count")], 5), row.names = FALSE)

cat("\nTop 5 GO BP Down-regulated (ORA):\n")
print(head(as.data.frame(ego_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 5), row.names = FALSE)

cat("\nTop 5 GSEA GO BP (by |NES|):\n")
gsea_df <- as.data.frame(gsea_go_readable)
if (nrow(gsea_df) > 0) {
  gsea_df <- gsea_df[order(-abs(gsea_df$NES)), ]
  print(head(gsea_df[, c("Description", "NES", "p.adjust", "setSize")], 5), row.names = FALSE)
}
