#!/usr/bin/env bash
# ==============================================================================
# Script: 00_download_data.sh
# Purpose: Download raw paired-end RNA-seq FASTQ files from SRA using fasterq-dump
# ==============================================================================

set -euo pipefail

METADATA="data/metadata/samplesheet.csv"
OUTPUT_DIR="data/raw"
THREADS=4

mkdir -p "${OUTPUT_DIR}"

echo ">>> Starting RNA-seq data acquisition from SRA..."

# Skip header and read SRA run accessions
tail -n +2 "${METADATA}" | while IFS=',' read -r sample_id run_accession patient_id condition tissue layout; do
    echo "--------------------------------------------------------"
    echo "Processing: Sample=${sample_id} | SRA Run=${run_accession}"
    echo "--------------------------------------------------------"
    
    # Check if files already exist to ensure idempotency
    if [[ -f "${OUTPUT_DIR}/${run_accession}_1.fastq.gz" && -f "${OUTPUT_DIR}/${run_accession}_2.fastq.gz" ]]; then
        echo "Files for ${run_accession} already exist. Skipping download."
        continue
    fi

    # Download paired FASTQ files
    echo "Downloading ${run_accession} via fasterq-dump..."
    fasterq-dump "${run_accession}" \
        --outdir "${OUTPUT_DIR}" \
        --split-files \
        --threads "${THREADS}" \
        --progress

    # Compress FASTQ files immediately to save disk space
    echo "Compressing FASTQ files for ${run_accession}..."
    gzip -f "${OUTPUT_DIR}/${run_accession}_1.fastq"
    gzip -f "${OUTPUT_DIR}/${run_accession}_2.fastq"

    echo "Completed ${run_accession}."
done

echo ">>> All samples successfully downloaded to ${OUTPUT_DIR}/."
