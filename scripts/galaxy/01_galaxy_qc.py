#!/usr/bin/env python3
"""
Phase 3 (Step 3.1): Run FastQC and MultiQC on all active 'Pair-end data'
collections in Galaxy, then download results/01_fastqc/multiqc_raw[_batch].html.

Usage:
  export GALAXY_API_KEY="your_key"
  python scripts/galaxy/01_galaxy_qc.py --batch batch2
"""

import argparse
import sys
import time

try:
    from .utils import (
        BioBlendConnectionError,
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )
except ImportError:
    from utils import (
        BioBlendConnectionError,
        REPO_ROOT,
        find_tool_id,
        get_galaxy_client,
        get_history_id,
        wait_for_jobs,
    )


def wait_for_collections_ready(gi, history_id: str, collection_ids: list[str]) -> None:
    """Ensure all datasets inside the given collections have finished running."""
    print(f"Checking status of {len(collection_ids)} existing FastQC RawData collection(s)...")
    while True:
        not_ready = 0
        for cid in collection_ids:
            try:
                col = gi.histories.show_dataset_collection(history_id, cid)
            except BioBlendConnectionError:
                not_ready += 1
                continue
            for elem in col.get("elements", []):
                sub = elem.get("object", {})
                for sub_elem in sub.get("elements", [sub]):
                    obj = sub_elem.get("object", sub_elem)
                    state = obj.get("state")
                    if state in {"error", "deleted"}:
                        sys.exit(f"Error: A FastQC dataset in collection {cid} failed (state={state}).")
                    if state and state != "ok":
                        not_ready += 1
        if not_ready == 0:
            print("All FastQC RawData collections are ready!")
            return
        print(f"  ... {not_ready} FastQC dataset(s) still running (checking again in 20s)")
        time.sleep(20)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run FastQC + MultiQC on Galaxy.")
    parser.add_argument("--batch", default=None, help="Optional batch suffix (e.g. batch2).")
    args = parser.parse_args()

    suffix = f"_{args.batch}" if args.batch else ""
    output_html = REPO_ROOT / f"results/01_fastqc/multiqc_raw{suffix}.html"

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

    existing_rawdata = [
        item for item in contents
        if item["history_content_type"] == "dataset_collection"
        and not item.get("deleted", False)
        and "FastQC" in item["name"]
        and "RawData" in item["name"]
    ]

    if len(existing_rawdata) >= len(paired_collections):
        print(
            f"Found {len(existing_rawdata)} existing FastQC RawData collections "
            f"for {len(paired_collections)} samples. Skipping FastQC submission."
        )
        rawdata_collection_ids = [c["id"] for c in existing_rawdata]
        wait_for_collections_ready(gi, history_id, rawdata_collection_ids)
    else:
        print(f"Found {len(paired_collections)} paired-end sample collections.")
        fastqc_id = find_tool_id(gi, "FastQC")
        print(f"Using FastQC tool: {fastqc_id}")

        fastqc_job_ids = []
        rawdata_collection_ids = []

        for col in paired_collections:
            res = gi.tools.run_tool(
                history_id=history_id,
                tool_id=fastqc_id,
                tool_inputs={
                    "input_file": {
                        "batch": True,
                        "values": [{"src": "hdca", "id": col["id"]}],
                    }
                },
            )
            fastqc_job_ids.extend(j["id"] for j in res.get("jobs", []))
            for out_col in res.get("output_collections", []):
                if "RawData" in out_col.get("name", ""):
                    rawdata_collection_ids.append(out_col["id"])

        print(f"Submitted {len(fastqc_job_ids)} FastQC job(s).")
        wait_for_jobs(gi, fastqc_job_ids, "FastQC")

    if not rawdata_collection_ids:
        sys.exit("Error: Could not locate FastQC RawData output collections.")

    multiqc_id = find_tool_id(gi, "MultiQC")
    print(f"Using MultiQC tool: {multiqc_id}")

    mqc_res = gi.tools.run_tool(
        history_id=history_id,
        tool_id=multiqc_id,
        tool_inputs={
            "results_0|software_cond|software": "fastqc",
            "results_0|software_cond|output_0|type": "data",
            "results_0|software_cond|output_0|input": [
                {"src": "hdca", "id": cid} for cid in rawdata_collection_ids
            ],
        },
    )
    mqc_jobs = [j["id"] for j in mqc_res.get("jobs", [])]
    wait_for_jobs(gi, mqc_jobs, "MultiQC")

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
    print(f"\nSaved MultiQC report to: {output_html}")


if __name__ == "__main__":
    main()
