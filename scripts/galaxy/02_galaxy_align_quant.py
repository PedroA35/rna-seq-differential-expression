#!/usr/bin/env python3
"""
Phase 4: Align trimmed paired-end reads against hg38 using RNA STAR and quantify
gene-level fragment counts with featureCounts on Galaxy.

Usage:
  export GALAXY_API_KEY="your_key"
  python scripts/galaxy/02_galaxy_align_quant.py --batch batch2
"""

import argparse
import re
import sys

try:
    from .utils import (
        REPO_ROOT,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )
except ImportError:
    from utils import (
        REPO_ROOT,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )

STAR_TOOL_ID = "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.11b+galaxy1"
FC_TOOL_ID = "toolshed.g2.bx.psu.edu/repos/iuc/featurecounts/featurecounts/2.1.1+galaxy4"
OUT_DIR = REPO_ROOT / "results/03_quant"


def get_trimmed_pairs_from_fastp(gi, history_id: str) -> list[tuple[str, str, str]]:
    """Find active fastp ok jobs and return (srr_name, trimmed_r1_id, trimmed_r2_id)."""
    jobs = gi.jobs.get_jobs(history_id=history_id, state="ok")
    fastp_jobs = [j for j in jobs if "fastp" in j.get("tool_id", "").lower()]
    if not fastp_jobs:
        sys.exit("Error: No completed 'fastp' jobs found in this history.")

    pairs = []
    seen_srr = set()
    for j in fastp_jobs:
        details = gi.jobs.show_job(j["id"], full_details=False)
        inputs = details.get("inputs", {})
        outputs = details.get("outputs", {})
        in1_id = inputs.get("single_paired|in1", {}).get("id") or inputs.get("in1", {}).get("id")
        out1 = outputs.get("out1", {})
        out2 = outputs.get("out2", {})
        if not (in1_id and out1.get("id") and out2.get("id")):
            continue

        ds1 = gi.histories.show_dataset(history_id, out1["id"])
        ds2 = gi.histories.show_dataset(history_id, out2["id"])
        if ds1.get("deleted") or ds2.get("deleted"):
            continue

        in1_info = gi.histories.show_dataset(history_id, in1_id)
        match = re.search(r"(SRR\d+)", in1_info.get("name", ""))
        srr = match.group(1) if match else f"sample_{out1['id'][:6]}"
        if srr in seen_srr:
            continue
        seen_srr.add(srr)
        pairs.append((srr, out1["id"], out2["id"]))

    if not pairs:
        sys.exit("Error: No active trimmed FASTQ pairs found from fastp jobs.")
    return sorted(pairs, key=lambda x: x[0])


def get_existing_star_jobs(
    gi, history_id: str, expected_srrs: set[str]
) -> tuple[list[str], list[tuple[str, str]], list[tuple[str, str]]]:
    """Find active (non-error, non-deleted) RNA STAR jobs already in the history."""
    jobs = gi.jobs.get_jobs(history_id=history_id)
    star_jobs = [
        j for j in jobs
        if "rna_star" in j.get("tool_id", "").lower()
        and j.get("state") not in {"error", "deleted", "deleting"}
    ]
    job_ids = []
    bam_entries = []
    log_entries = []
    seen_srr = set()

    for j in star_jobs:
        details = gi.jobs.show_job(j["id"], full_details=False)
        inputs = details.get("inputs", {})
        in1_id = inputs.get("singlePaired|input1", {}).get("id") or inputs.get("input1", {}).get("id")
        if not in1_id:
            continue
        in1_info = gi.histories.show_dataset(history_id, in1_id)
        if in1_info.get("deleted"):
            continue
        match = re.search(r"(SRR\d+)", in1_info.get("name", ""))
        srr = match.group(1) if match else None
        outputs = details.get("outputs", {})
        bam_out = outputs.get("mapped_reads", {})
        log_out = outputs.get("output_log", {})
        if not bam_out.get("id"):
            continue
        bam_ds = gi.histories.show_dataset(history_id, bam_out["id"])
        if bam_ds.get("deleted"):
            continue
        if not srr:
            m2 = re.search(r"(SRR\d+)", bam_ds.get("name", ""))
            srr = m2.group(1) if m2 else f"sample_{bam_out['id'][:6]}"
        if srr not in expected_srrs or srr in seen_srr:
            continue
        seen_srr.add(srr)
        job_ids.append(j["id"])
        bam_entries.append((srr, bam_out["id"]))
        if log_out.get("id"):
            log_entries.append((srr, log_out["id"]))

    return job_ids, bam_entries, log_entries


def main() -> None:
    parser = argparse.ArgumentParser(description="Run RNA STAR + featureCounts on Galaxy.")
    parser.add_argument(
        "--batch",
        default="batch1",
        help="Batch label for output filenames (e.g. batch1, batch2).",
    )
    args = parser.parse_args()

    gi = get_galaxy_client()
    history_id = get_history_id(gi)

    trimmed_pairs = get_trimmed_pairs_from_fastp(gi, history_id)
    print(f"Found {len(trimmed_pairs)} trimmed sample(s): {[p[0] for p in trimmed_pairs]}")

    expected_srrs = {p[0] for p in trimmed_pairs}
    existing_jobs, bam_entries, log_entries = get_existing_star_jobs(gi, history_id, expected_srrs)

    if len(existing_jobs) >= len(trimmed_pairs):
        print(f"\nFound {len(existing_jobs)} existing RNA STAR job(s). Reusing them.")
        wait_for_jobs(gi, existing_jobs, "RNA STAR", interval=30)
    else:
        print(f"\nSubmitting RNA STAR ({STAR_TOOL_ID}) against hg38...")
        star_job_ids = []
        bam_entries = []
        log_entries = []

        for srr, r1_id, r2_id in trimmed_pairs:
            res = gi.tools.run_tool(
                history_id=history_id,
                tool_id=STAR_TOOL_ID,
                tool_inputs={
                    "singlePaired|sPaired": "paired",
                    "singlePaired|input1": {"src": "hda", "id": r1_id},
                    "singlePaired|input2": {"src": "hda", "id": r2_id},
                    "refGenomeSource|geneSource": "indexed",
                    "refGenomeSource|GTFconditional|GTFselect": "without-gtf",
                    "refGenomeSource|GTFconditional|genomeDir": "hg38",
                },
            )
            star_job_ids.extend(j["id"] for j in res.get("jobs", []))
            for out in res.get("outputs", []):
                if out.get("file_ext") == "bam" or "mapped.bam" in out.get("name", ""):
                    bam_entries.append((srr, out["id"]))
                elif "log" in out.get("name", "").lower():
                    log_entries.append((srr, out["id"]))
            print(f"  - Submitted RNA STAR for {srr}")

        wait_for_jobs(gi, star_job_ids, "RNA STAR", interval=30)

    if not bam_entries:
        sys.exit("Error: No BAM outputs returned by RNA STAR.")

    for srr, bam_id in bam_entries:
        gi.histories.update_dataset(history_id, bam_id, name=f"{srr}.bam")

    print(f"\nSubmitting featureCounts ({FC_TOOL_ID}) for {len(bam_entries)} BAM(s)...")
    fc_job_ids = []
    fc_outputs_by_srr = {}

    for srr, bam_id in sorted(bam_entries):
        fc_res = gi.tools.run_tool(
            history_id=history_id,
            tool_id=FC_TOOL_ID,
            tool_inputs={
                "alignment": {"src": "hda", "id": bam_id},
                "strand_specificity": "0",
                "anno|anno_select": "builtin",
                "anno|bgenome": "hg38",
                "pe_parameters|paired_end_status": "PE_fragments",
            },
        )
        fc_job_ids.extend(j["id"] for j in fc_res.get("jobs", []))
        fc_outputs_by_srr[srr] = {}
        for out in fc_res.get("outputs", []):
            out_name = out.get("name", "").lower()
            if "summary" in out_name:
                fc_outputs_by_srr[srr]["summary"] = out["id"]
            elif "counts" in out_name:
                fc_outputs_by_srr[srr]["counts"] = out["id"]
        print(f"  - Submitted featureCounts for {srr}")

    wait_for_jobs(gi, fc_job_ids, "featureCounts", interval=20)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    star_log_dir = OUT_DIR / "star_logs"
    per_sample_dir = OUT_DIR / "per_sample"
    star_log_dir.mkdir(parents=True, exist_ok=True)
    per_sample_dir.mkdir(parents=True, exist_ok=True)

    for srr, log_id in sorted(log_entries):
        gi.datasets.download_dataset(
            log_id,
            file_path=str(star_log_dir / f"{srr}_Log.final.out"),
            use_default_filename=False,
        )

    merged_counts: dict[str, dict[str, str]] = {}
    gene_order: list[str] = []
    srr_order = sorted(fc_outputs_by_srr.keys())

    for srr in srr_order:
        outs = fc_outputs_by_srr[srr]
        if "summary" in outs:
            gi.datasets.download_dataset(
                outs["summary"],
                file_path=str(per_sample_dir / f"{srr}_fc_summary.tsv"),
                use_default_filename=False,
            )
        if "counts" in outs:
            cpath = per_sample_dir / f"{srr}_counts.tsv"
            gi.datasets.download_dataset(
                outs["counts"],
                file_path=str(cpath),
                use_default_filename=False,
            )
            with cpath.open(encoding="utf-8") as f:
                f.readline()  # skip header
                for line in f:
                    if not line.strip() or line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    gene_id, count_val = parts[0], parts[-1]
                    if gene_id not in merged_counts:
                        merged_counts[gene_id] = {}
                        gene_order.append(gene_id)
                    merged_counts[gene_id][srr] = count_val

    merged_path = OUT_DIR / f"counts_{args.batch}.tsv"
    with merged_path.open("w", encoding="utf-8") as out_f:
        out_f.write("Geneid\t" + "\t".join(srr_order) + "\n")
        for gid in gene_order:
            row_vals = [merged_counts[gid].get(srr, "0") for srr in srr_order]
            out_f.write(f"{gid}\t" + "\t".join(row_vals) + "\n")

    print(f"Saved merged count matrix: {merged_path}")
    print(f"Saved per-sample counts & summaries to: {per_sample_dir}")
    print(f"Saved {len(log_entries)} STAR log(s) to: {star_log_dir}")


if __name__ == "__main__":
    main()
