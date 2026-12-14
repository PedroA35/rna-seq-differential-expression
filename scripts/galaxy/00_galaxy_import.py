#!/usr/bin/env python3
"""
Phase 2: Import raw paired-end RNA-seq runs from NCBI SRA directly into Galaxy
using BioBlend, based on data/metadata/samplesheet.csv.

Usage:
  export GALAXY_API_KEY="your_key"
  python scripts/galaxy/00_galaxy_import.py --patients Patient1 Patient2
"""

import argparse
import csv
import sys

try:
    from .utils import (
        GALAXY_URL,
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_or_create_history,
        reset_history,
    )
except ImportError:
    from utils import (
        GALAXY_URL,
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_or_create_history,
        reset_history,
    )

SAMPLESHEET_PATH = REPO_ROOT / "data/metadata/samplesheet.csv"


def main() -> None:
    parser = argparse.ArgumentParser(description="Import SRA runs into Galaxy.")
    parser.add_argument(
        "--patients",
        nargs="+",
        help="Optional list of patient_id values to import (e.g. --patients Patient1 Patient2).",
    )
    parser.add_argument(
        "--reset-history",
        action="store_true",
        help="Delete and permanently purge existing history before creating a fresh one.",
    )
    args = parser.parse_args()

    if not SAMPLESHEET_PATH.exists():
        sys.exit(f"Error: Samplesheet not found at {SAMPLESHEET_PATH}")

    gi = get_galaxy_client()
    if args.reset_history:
        reset_history(gi)
    history_id = get_or_create_history(gi)
    tool_id = find_tool_id(gi, "Faster Download and Extract Reads in FASTQ")
    print(f"Using Galaxy tool: {tool_id}")

    with SAMPLESHEET_PATH.open(newline="", encoding="utf-8") as f:
        samples = list(csv.DictReader(f))

    if args.patients:
        wanted = set(args.patients)
        samples = [row for row in samples if row["patient_id"] in wanted]
        if not samples:
            sys.exit(f"Error: No samples matched --patients {args.patients}")

    accessions = [row["run_accession"] for row in samples]
    print(f"Submitting {len(accessions)} SRA runs to Galaxy: {', '.join(accessions)}")

    submitted_jobs = 0
    for row in samples:
        acc = row["run_accession"]
        sample_id = row["sample_id"]
        result = gi.tools.run_tool(
            history_id=history_id,
            tool_id=tool_id,
            tool_inputs={
                "input|input_select": "accession_number",
                "input|accession": acc,
            },
        )
        jobs = result.get("jobs", [])
        submitted_jobs += len(jobs)
        print(f"  - Submitted {sample_id} ({acc}) -> {len(jobs)} job(s)")

    print(f"\nDone! Total jobs submitted: {submitted_jobs}")
    print("Check progress in your Galaxy history:", f"{GALAXY_URL}/histories/list")


if __name__ == "__main__":
    main()
