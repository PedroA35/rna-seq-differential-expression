# ==============================================================================
# Script: run_analysis.R
# Purpose: Reproduce all downstream statistical, enrichment, and visualization
#          steps from results/03_quant/counts_matrix.tsv with a single command.
# Usage:   Rscript scripts/run_analysis.R
# ==============================================================================

cat(">>> [1/3] Running Sample QC & DESeq2 Differential Expression...\n")
source("scripts/r_analysis/03_qc_and_deseq2.R", local = new.env())

cat("\n>>> [2/3] Running GO & KEGG Functional Enrichment (ORA + GSEA)...\n")
source("scripts/r_analysis/04_enrichment.R", local = new.env())

cat("\n>>> [3/3] Generating Volcano Plot & Top DEGs Heatmap...\n")
source("scripts/r_analysis/05_visualizations.R", local = new.env())

if (requireNamespace("quarto", quietly = TRUE) && nzchar(Sys.which("quarto"))) {
  cat("\n>>> Rendering Quarto report...\n")
  quarto::quarto_render("reports/report.qmd")
} else {
  cat("\nNote: Quarto CLI not detected on PATH. Open reports/report.qmd in RStudio and click 'Render' to build the HTML report.\n")
}

cat("\n>>> Pipeline completed successfully!\n")
