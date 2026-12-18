FROM bioconductor/bioconductor_docker:RELEASE_3_20

# Install Quarto CLI for rendering reports/report.qmd
RUN apt-get update && apt-get install -y --no-install-recommends curl gdebi-core \
    && curl -LO https://quarto.org/download/latest/quarto-linux-amd64.deb \
    && gdebi --non-interactive quarto-linux-amd64.deb \
    && rm -f quarto-linux-amd64.deb \
    && rm -rf /var/lib/apt/lists/*

# Install required CRAN and Bioconductor packages
RUN Rscript -e "install.packages(c('ggplot2', 'pheatmap', 'RColorBrewer', 'patchwork', 'ggrepel', 'quarto'), repos='https://cloud.r-project.org')" \
    && Rscript -e "BiocManager::install(c('DESeq2', 'apeglm', 'clusterProfiler', 'enrichplot', 'org.Hs.eg.db', 'AnnotationDbi'), update=FALSE, ask=FALSE)"

WORKDIR /project
CMD ["Rscript", "scripts/run_analysis.R"]
