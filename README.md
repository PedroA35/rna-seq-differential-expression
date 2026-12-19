# Differential Expression Analysis of RNA-seq Data in Lung Adenocarcinoma (LUAD)

A reproducible, end-to-end bioinformatics portfolio project investigating transcriptional alterations between **lung adenocarcinoma (LUAD)** and **paired adjacent normal lung tissue** using public bulk RNA-seq data (**GSE140343** / `SRP229747`).

**Tech Stack:**
- **Python (`bioblend`)**: Automated upstream cloud orchestration on Galaxy (`usegalaxy.org`), SRA data import, QC (`FastQC`, `fastp`, `MultiQC`), `hg38` alignment/quantification (`RNA STAR` + `featureCounts`), and count-matrix merging.
- **R & Quarto (`DESeq2`, `clusterProfiler`, `ggplot2`)**: Exploratory sample QC (PCA, clustering), paired differential expression modeling, GO/KEGG enrichment (ORA & GSEA), publication-ready plots, and automated HTML reporting.
- **Reproducibility**: Containerized downstream execution via **Docker** (`Dockerfile`), Conda (`environment.yml`), and Windows one-click launcher (`run.bat`).

## Biological Question
> *What are the key transcriptional changes and molecular pathways that drive the transition from normal lung epithelium to adenocarcinoma, and to what extent do they recapitulate established hallmarks of epithelial tumorigenesis?*

*(Note: Bulk RNA-seq measures transcript abundance and generates biological hypotheses; it does not by itself establish causal driver mutations.)*

---

## Key Results Summary

- **Dataset:** 4 paired patients (8 paired-end Illumina `HiSeq X Ten` samples: 4 Tumor vs. 4 Adjacent Normal) curated from `GSE140343` (`data/metadata/samplesheet.csv`).
- **Alignment & Quantification (`RNA STAR` + `featureCounts` on `hg38`):** `86.98%`–`92.47%` uniquely mapped reads and `24.9M`–`38.6M` assigned fragments per sample.
- **Sample QC:** PCA (`PC1 = 51%` variance) cleanly separates Normal vs. Tumor with **no technical batch effect** between cloud processing batches.
- **Differential Expression (`DESeq2`, `~ patient_id + condition`, `padj < 0.05` & `|log2FC| >= 1`):**
  - **3,483 significant DEGs** (**1,394 up-regulated**, **2,089 down-regulated** in Tumor).
  - **Activated in Tumor:** Proliferation and mitotic cell cycle (`MKI67`, `TOP2A`, `PLK1`, `TPX2`, `CENPF`), DNA replication/repair (*Homologous recombination*, *Base excision repair*), and ECM remodeling (`MMP13`, `COL11A1`, `SPP1`).
  - **Suppressed in Tumor:** Alveolar surfactant markers (`SFTPC` `log2FC = -10.71`, `SFTPA1`), lung tumor suppressors (`TCF21`), and normal vascular/smooth-muscle signatures (`CLEC3B`, `FHL1`, `DES`), while LUAD lineage factor `NKX2-1` remains unchanged (`padj = 0.74`).
  - **Testable Hypotheses:** Strongly dysregulated but less-characterized candidates such as `FRMD5` (`+6.78`), `REEP6` (`+3.35`), and `MAMDC2` (`-4.75`).

---

## Key Visualizations

### Sample Quality Control (PCA)
![Sample QC PCA](figures/01_pca_qc.png)

### Differential Expression (Volcano Plot & Top 40 DEGs Heatmap)
![Volcano Plot](figures/07_volcano_plot.png)
![Top 40 DEGs Heatmap](figures/08_top_degs_heatmap.png)

### Functional Enrichment (GO Biological Process & GSEA KEGG)
![GO BP ORA](figures/05_go_bp_ora_dotplot.png)
![GSEA KEGG](figures/06_gsea_kegg_dotplot.png)

---

## Repository Structure

```text
.
├── .gitignore               # Ignores raw FASTQs/BAMs, credentials (.env), and local caches
├── Dockerfile               # Self-contained R, Bioconductor, and Quarto runtime
├── README.md                # Project overview, results, and reproduction instructions
├── environment.yml          # Conda environment specification (Python + R + Quarto)
├── run.bat                  # Windows one-click launcher for R analysis
├── data/
│   └── metadata/            # Curated samplesheet.csv and SRA Run Table (SraRunTable.csv)
├── figures/                 # High-resolution QC, DE, and enrichment plots (.png)
├── reports/
│   └── report.qmd           # Full reproducible Quarto report with open-access references
├── results/
│   ├── 01_fastqc/           # MultiQC reports (raw & post-fastp)
│   ├── 03_quant/            # Merged count matrix (counts_matrix.tsv), STAR logs & summaries
│   ├── 04_de_analysis/      # DESeq2 results (all/significant), normalized counts & RDS object
│   └── 05_enrichment/       # GO BP and KEGG (ORA & GSEA) result tables
└── scripts/
    ├── run_analysis.R       # Single-command runner for all R analyses and plots
    ├── run_galaxy_pipeline.py # Single-command runner for full Galaxy preprocessing
    ├── galaxy/              # BioBlend API automation scripts for cloud preprocessing (Galaxy)
    ├── local_cli/           # Reference bash/Nextflow scripts for local/HPC execution
    └── r_analysis/          # Modular R scripts (QC/DESeq2, enrichment, visualizations)
```

---

## Reproduce Everything with One Command

### Option A — Docker Container (Zero manual R/Quarto setup, recommended for non-technical users)
Everything (R, Bioconductor packages, and Quarto) is pre-packaged in the [Dockerfile](Dockerfile):
```bash
docker build -t luad-rnaseq .
docker run --rm -v "${PWD}:/project" luad-rnaseq
```

### Option B — Local R Installation (Windows / Linux / macOS)
On **Windows**, simply double-click `run.bat` or run it from the terminal (automatically locates `Rscript.exe` without full paths):
```bat
run.bat
```
On **Linux / macOS** (or Windows if `Rscript` is in `PATH`):
```bash
Rscript scripts/run_analysis.R
```

To render the full HTML report ([reports/report.qmd](reports/report.qmd)) manually if Quarto is not on `PATH`:
```bash
quarto render reports/report.qmd
```
*(Or open `reports/report.qmd` in RStudio and click **Render**.)*

### Upstream Cloud Preprocessing (FASTQ → Count Matrix via Galaxy API)
Raw FASTQ trimming (`fastp`) and `hg38` alignment (`RNA STAR` + `featureCounts`) can be reproduced end-to-end with **one command** via `usegalaxy.org` (`pip install bioblend`):
```bash
export GALAXY_API_KEY="your_galaxy_api_key"
python scripts/run_galaxy_pipeline.py
```

---

## Open-Access References
- **TCGA Research Network (2014).** *Comprehensive molecular profiling of lung adenocarcinoma.* Nature, 511, 543–550. [doi:10.1038/nature13385](https://doi.org/10.1038/nature13385) (`PMC4231481`)
- **Xu, J.-Y. et al. (2020).** *Integrative Proteomic Characterization of Human Lung Adenocarcinoma.* Cell, 182(1), 245–261. [doi:10.1016/j.cell.2020.05.043](https://doi.org/10.1016/j.cell.2020.05.043) (`PMID: 32649877`)

## Author
- **Pedro A.** — Bioinformatics Student, Faculty of Sciences of the University of Porto (FCUP)
