#!/usr/bin/env python3
"""
Phase 3 (Step 3.2): Run fastp trimming on all active 'Pair-end data' collections
in Galaxy, then aggregate fastp JSON reports with MultiQC and download
results/01_fastqc/multiqc_fastp[_batch].html.

Usage:
  export GALAXY_API_KEY="your_key"
  python scripts/galaxy/01_galaxy_fastp.py --batch batch2
"""

import argparse
import sys

try:
    from .utils import (
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )
except ImportError:
    from utils import (
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )


def extract_paired_hdas(gi, history_id: str, collection_id: str) -> list[tuple[str, str, str]]:
    """Return list of (element_name, forward_hda_id, reverse_hda_id) from a list:paired collection."""
    col = gi.histories.show_dataset_collection(history_id, collection_id)
    pairs = []
    for elem in col.get("elements", []):
        elem_name = elem.get("element_identifier", "sample")
        obj = elem.get("object", {})
        sub_elements = obj.get("elements", [])
        fwd = next((e["object"]["id"] for e in sub_elements if e.get("element_identifier") == "forward"), None)
        rev = next((e["object"]["id"] for e in sub_elements if e.get("element_identifier") == "reverse"), None)
        if fwd and rev:
            pairs.append((elem_name, fwd, rev))
    return pairs


def main() -> None:
    parser = argparse.ArgumentParser(description="Run fastp + MultiQC on Galaxy.")
    parser.add_argument("--batch", default=None, help="Optional batch suffix (e.g. batch2).")
    args = parser.parse_args()

    suffix = f"_{args.batch}" if args.batch else ""
    output_html = REPO_ROOT / f"results/01_fastqc/multiqc_fastp{suffix}.html"

    gi = get_galaxy_client()
    history_id = get_history_id(gi)
    contents = gi.histories.show_history(history_id, contents=True)

    paired_collections = [
        item for item in contents
        if item["history_content_type"] == "dataset_collection"
        and not item.get("deleted", False)
        and "Pair-end data" in item["name"]
        and item.get("element_count", 0) > 0
    ]
    if not paired_collections:
        sys.exit("Error: No non-empty 'Pair-end data' collections found in history.")

    sample_pairs = []
    for col in paired_collections:
        sample_pairs.extend(extract_paired_hdas(gi, history_id, col["id"]))

    if not sample_pairs:
        sys.exit("Error: Could not extract forward/reverse FASTQ pairs from collections.")
    print(f"Found {len(sample_pairs)} paired-end sample(s): {[p[0] for p in sample_pairs]}")

    existing_jsons = [
        item for item in contents
        if item["history_content_type"] == "dataset"
        and not item.get("deleted", False)
        and item.get("extension") == "json"
        and "fastp" in item.get("name", "").lower()
        and item.get("state") == "ok"
    ]

    if len(existing_jsons) >= len(sample_pairs):
        print(f"Found {len(existing_jsons)} existing fastp JSON report(s). Skipping fastp submission.")
        json_hda_ids = [item["id"] for item in existing_jsons]
    else:
        fastp_id = find_tool_id(gi, "fastp")
        print(f"Using fastp tool: {fastp_id}")

        fastp_job_ids = []
        json_hda_ids = []

        for sample_name, fwd_id, rev_id in sample_pairs:
            res = gi.tools.run_tool(
                history_id=history_id,
                tool_id=fastp_id,
                tool_inputs={
                    "single_paired|single_paired_selector": "paired",
                    "single_paired|in1": {"src": "hda", "id": fwd_id},
                    "single_paired|in2": {"src": "hda", "id": rev_id},
                    "filter_options|quality_filtering_options|qualified_quality_phred": 20,
                    "filter_options|length_filtering_options|length_required": 36,
                    "output_options|report_json": True,
                    "output_options|report_html": False,
                },
            )
            fastp_job_ids.extend(j["id"] for j in res.get("jobs", []))
            for out in res.get("outputs", []):
                if out.get("file_ext") == "json" or "JSON" in out.get("name", ""):
                    json_hda_ids.append(out["id"])
            print(f"  - Submitted fastp for {sample_name}")

        wait_for_jobs(gi, fastp_job_ids, "fastp")

    if not json_hda_ids:
        sys.exit("Error: Could not locate fastp JSON outputs.")

    multiqc_id = find_tool_id(gi, "MultiQC")
    print(f"Using MultiQC tool: {multiqc_id}")

    mqc_res = gi.tools.run_tool(
        history_id=history_id,
        tool_id=multiqc_id,
        tool_inputs={
            "results_0|software_cond|software": "fastp",
            "results_0|software_cond|input": [
                {"src": "hda", "id": hid} for hid in json_hda_ids
            ],
        },
    )
    mqc_jobs = [j["id"] for j in mqc_res.get("jobs", [])]
    wait_for_jobs(gi, mqc_jobs, "MultiQC (fastp)")

    html_outputs = [
        out for out in mqc_res.get("outputs", [])
        if out.get("file_ext") == "html" or "Webpage" in out.get("name", "")
    ]
    if not html_outputs:
        sys.exit("Error: MultiQC HTML output not found.")

    output_html.parent.mkdir(parents=True, exist_ok=True)
    gi.datasets.download_dataset(
        html_outputs[0]["id"],
        file_path=str(output_html),
        use_default_filename=False,
    )
    print(f"\nSaved post-trimming MultiQC report to: {output_html}")


if __name__ == "__main__":
    main()
