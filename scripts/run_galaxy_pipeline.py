#!/usr/bin/env python3
"""
Single-command orchestrator for the upstream Galaxy preprocessing pipeline.

Runs Batch 1 (Patient1, Patient2) and Batch 2 (Patient3, Patient4) sequentially
with automatic history cleanup between batches:
  1. Import raw paired-end FASTQ files from NCBI SRA into Galaxy (scratch storage)
  2. Run FastQC + MultiQC (raw reads)
  3. Run fastp + MultiQC (trimmed reads)
  4. Run RNA STAR (hg38) + featureCounts (PE_fragments)
  5. Merge batch1 + batch2 counts into results/03_quant/counts_matrix.tsv

Usage:
  export GALAXY_API_KEY="your_galaxy_api_key"
  python scripts/run_galaxy_pipeline.py
"""

import csv
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SAMPLESHEET = REPO_ROOT / "data/metadata/samplesheet.csv"
QUANT_DIR = REPO_ROOT / "results/03_quant"

BATCHES = [
    ("batch1", ["Patient1", "Patient2"]),
    ("batch2", ["Patient3", "Patient4"]),
]


def run_step(cmd: list[str]) -> None:
    print(f"\n>>> Running: {' '.join(cmd)}")
    subprocess.run(cmd, cwd=REPO_ROOT, check=True)


def merge_batch_counts() -> None:
    """Merge counts_batch1.tsv and counts_batch2.tsv and rename SRRs to sample_id."""
    with SAMPLESHEET.open(newline="", encoding="utf-8") as f:
        srr_to_sample = {row["run_accession"]: row["sample_id"] for row in csv.DictReader(f)}

    merged: dict[str, dict[str, str]] = {}
    gene_order: list[str] = []
    col_order: list[str] = []

    for batch_name, _ in BATCHES:
        bpath = QUANT_DIR / f"counts_{batch_name}.tsv"
        if not bpath.exists():
            sys.exit(f"Error: Expected batch count file not found: {bpath}")
        with bpath.open(encoding="utf-8") as f:
            header = f.readline().rstrip("\n").split("\t")
            srrs = header[1:]
            col_order.extend(srrs)
            for line in f:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                gid = parts[0]
                if gid not in merged:
                    merged[gid] = {}
                    gene_order.append(gid)
                for srr, val in zip(srrs, parts[1:]):
                    merged[gid][srr] = val

    out_path = QUANT_DIR / "counts_matrix.tsv"
    sample_headers = [srr_to_sample.get(srr, srr) for srr in col_order]
    with out_path.open("w", encoding="utf-8") as out_f:
        out_f.write("Geneid\t" + "\t".join(sample_headers) + "\n")
        for gid in gene_order:
            out_f.write(gid + "\t" + "\t".join(merged[gid].get(srr, "0") for srr in col_order) + "\n")

    print(f"\n>>> Merged count matrix saved to: {out_path} ({len(gene_order)} genes x {len(col_order)} samples)")


def main() -> None:
    py = sys.executable
    for batch_name, patients in BATCHES:
        print(f"\n============================================================")
        print(f"Starting Galaxy Pipeline for {batch_name}: {', '.join(patients)}")
        print(f"============================================================")
        run_step([py, "scripts/galaxy/00_galaxy_import.py", "--reset-history", "--patients", *patients])
        run_step([py, "scripts/galaxy/01_galaxy_qc.py", "--batch", batch_name])
        run_step([py, "scripts/galaxy/01_galaxy_fastp.py", "--batch", batch_name])
        run_step([py, "scripts/galaxy/02_galaxy_align_quant.py", "--batch", batch_name])

    merge_batch_counts()
    print("\n>>> Upstream Galaxy pipeline completed! Next run: Rscript scripts/run_analysis.R")


if __name__ == "__main__":
    main()
