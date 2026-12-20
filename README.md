# Differential Expression Analysis of RNA-seq Data in Lung Adenocarcinoma (LUAD)

A reproducible, end-to-end bioinformatics portfolio project investigating transcriptional alterations between **lung adenocarcinoma (LUAD)** and **paired adjacent normal lung tissue** using public bulk RNA-seq data (**GSE140343** / `SRP229747`).

**Tech Stack:**
- **Python (`bioblend`)**: Automated upstream cloud orchestration on Galaxy (`usegalaxy.org`), SRA data import, QC (`FastQC`, `fastp`, `MultiQC`), `hg38` alignment/quantification (`RNA STAR` + `featureCounts`), and count-matrix merging.
- **R & Quarto (`DESeq2`, `clusterProfiler`, `ggplot2`)**: Exploratory sample QC (PCA, clustering), paired differential expression modeling (Negative Binomial GLM), GO/KEGG enrichment (ORA & GSEA), publication-ready plots, and automated HTML reporting.
- **Reproducibility**: Conda (`environment.yml`), Docker (`Dockerfile`), and Windows one-click launcher (`run.bat`).

---

## Biological Question
> *What are the key transcriptional changes and molecular pathways that drive the transition from normal lung epithelium to adenocarcinoma, and to what extent do they recapitulate established hallmarks of epithelial tumorigenesis?*

*(Note: Bulk RNA-seq measures steady-state transcript abundance and generates biological hypotheses; it does not by itself establish causal driver mutations.)*

---

## Study & Results Overview

| Component | Details / Outcome |
| :--- | :--- |
| **Dataset** | `GSE140343` (`SRP229747`) — 4 paired patients (8 Illumina `HiSeq X Ten` paired-end samples: 4 Tumor vs. 4 Adjacent Normal) |
| **Alignment (`RNA STAR`, `hg38`)** | `86.98%`–`92.47%` uniquely mapped reads across all 8 samples |
| **Quantification (`featureCounts`)** | `24.9M`–`38.6M` assigned fragments per sample (`28,395` genes) |
| **Sample QC (PCA)** | `PC1` (51% variance) cleanly separates Normal vs. Tumor; **no batch effect** between processing batches |
| **Differential Expression (`DESeq2`)** | Paired GLM (`~ patient_id + condition`, `apeglm` shrinkage, `padj < 0.05` & `\|log2FC\| >= 1`) |
| **Significant DEGs** | **3,483 genes** (**1,394 up-regulated**, **2,089 down-regulated** in Tumor) |

### Key Biological Markers & Literature Alignment

| Gene(s) | Direction (`log2FC`) | `padj` | Biological Role & Validation |
| :--- | :---: | :---: | :--- |
| `MKI67`, `TOP2A`, `PLK1`, `TPX2`, `CENPF` | Up (`+3.7` to `+4.6`) | `< 1e-22` | Mitotic cell cycle & proliferation (classic LUAD hallmark) |
| `MMP13`, `COL11A1`, `SPP1` | Up (`+7.0` to `+10.6`) | `< 1e-23` | Extracellular matrix (ECM) remodeling & tumor invasion |
| `SFTPC`, `SFTPA1` | Down (`-10.7`, `-1.7`) | `4.0e-13`, `0.028` | Loss of differentiated Type II pneumocyte surfactant program |
| `TCF21`, `CLEC3B`, `FHL1`, `DES` | Down (`-4.9` to `-7.5`) | `< 1e-35` | Loss of lung tumor suppressor (`TCF21`) & normal vascular stroma |
| `NKX2-1` (TTF-1) | Unchanged (`-0.20`) | `0.74` | Preserved LUAD lineage marker (expected vs. squamous LUSC) |
| `FRMD5`, `REEP6`, `MAMDC2` | `+6.78`, `+3.35`, `-4.75` | `< 1e-24` | Less-characterized candidates for follow-up validation |

---

## Key Visualizations

### 1. Sample Quality Control (PCA)
![Sample QC PCA](figures/01_pca_qc.png)
* **Figure 1 — Principal Component Analysis (VST-transformed counts, `blind = TRUE`).** `PC1` (51% of total variance) separates normal lung tissue (blue) from LUAD tumors (red). Samples processed in `batch1` (circles) and `batch2` (triangles) intermix within each condition, confirming no technical batch effect. `PC2` (18% variance) captures expected inter-patient tumor heterogeneity.

### 2. Differential Expression (Volcano Plot & Heatmap)
![Volcano Plot](figures/07_volcano_plot.png)
* **Figure 2 — Volcano Plot (`DESeq2` with `apeglm` shrinkage).** Displays statistical significance (`-log10(padj)`) against effect size (`log2FoldChange`). Dashed lines mark `|log2FC| = 1` and `padj = 0.05`, highlighting **1,394 up-regulated** (red) and **2,089 down-regulated** (blue) genes, including canonical proliferation (`MKI67`, `CENPF`) and normal lung/vascular markers (`DES`, `TCF21`, `CLEC3B`).

![Top 40 DEGs Heatmap](figures/08_top_degs_heatmap.png)
* **Figure 3 — Top 40 Differentially Expressed Genes (VST Z-score).** Hierarchical clustering of the top 20 up- and 20 down-regulated genes across all 8 samples. Normal and tumor tissues form two distinct clades with consistent transcriptional inversion across all four donors.

### 3. Functional Enrichment (GO Biological Process & GSEA KEGG)
![GO BP ORA](figures/05_go_bp_ora_dotplot.png)
* **Figure 4 — GO Biological Process Over-Representation Analysis (ORA).** Separate enrichment of up-regulated (left) and down-regulated (right) DEGs against the expressed gene universe. Tumors strongly enrich mitotic division and chromosome segregation terms, whereas normal lung samples enrich vascular and smooth-muscle processes.

![GSEA KEGG](figures/06_gsea_kegg_dotplot.png)
* **Figure 5 — Threshold-Free GSEA on KEGG Pathways.** Ranks all tested genes by shrunk `log2FoldChange`. Activated pathways in LUAD include *Cell cycle* (`NES = +2.48`), *Homologous recombination* (`NES = +2.25`), *DNA replication*, and *p53 signaling*; suppressed pathways reflect loss of normal alveolar-capillary architecture (*Vascular smooth muscle contraction*, *Calcium signaling*).

---

## Repository Structure

```text
.
├── .gitattributes           # Ensures GitHub Linguist properly detects R/Quarto and Python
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

## Reproduce Everything

### Option A — Conda Environment *(Recommended for local Python/R users)*
Create and activate the cross-platform Conda environment from [environment.yml](environment.yml), then run the downstream R pipeline from `results/03_quant/counts_matrix.tsv`:
```bash
conda env create -f environment.yml
conda activate rnaseq-luad
Rscript scripts/run_analysis.R
```

### Option B — Docker Container *(Zero manual R/Quarto setup)*
Everything (R, Bioconductor packages, and Quarto) is pre-packaged in the [Dockerfile](Dockerfile):
```bash
docker build -t luad-rnaseq .
docker run --rm -v "${PWD}:/project" luad-rnaseq
```

### Option C — Local R Installation (Windows / Linux / macOS)
On **Windows**, double-click `run.bat` or run `.\run.bat` (automatically locates `Rscript.exe` without full paths). On **Linux / macOS**, run `Rscript scripts/run_analysis.R`.

To render the HTML report ([reports/report.qmd](reports/report.qmd)) manually if Quarto is not on `PATH`:
```bash
quarto render reports/report.qmd
```
*(Or open `reports/report.qmd` in RStudio and click **Render**.)*

### Upstream Cloud Preprocessing (FASTQ → Count Matrix via Galaxy API)
Raw FASTQ trimming (`fastp`) and `hg38` alignment (`RNA STAR` + `featureCounts`) can be reproduced end-to-end with **one command** via `usegalaxy.org` (inside the `rnaseq-luad` Conda env or with `pip install bioblend`):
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
