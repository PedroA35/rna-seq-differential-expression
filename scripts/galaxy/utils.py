#!/usr/bin/env python3
"""Shared BioBlend helpers and paths for Galaxy Europe/US orchestration."""

import os
import sys
import time
from pathlib import Path

try:
    from bioblend import ConnectionError as BioBlendConnectionError
    from bioblend.galaxy import GalaxyInstance
except ImportError:
    sys.exit("Error: 'bioblend' is not installed. Run: pip install bioblend")

REPO_ROOT = Path(__file__).resolve().parents[2]
GALAXY_URL = os.environ.get("GALAXY_URL", "https://usegalaxy.org")
HISTORY_NAME = os.environ.get("GALAXY_HISTORY", "LUAD_RNAseq_GSE140343")


def get_galaxy_client() -> GalaxyInstance:
    """Authenticate against Galaxy using GALAXY_API_KEY env var."""
    api_key = os.environ.get("GALAXY_API_KEY")
    if not api_key:
        sys.exit(
            "Error: GALAXY_API_KEY environment variable is not set.\n"
            "Set it with: export GALAXY_API_KEY='your_key_here'"
        )
    return GalaxyInstance(url=GALAXY_URL, key=api_key)


def set_scratch_storage(gi: GalaxyInstance, history_id: str) -> None:
    """Set the history's preferred storage to scratch/30-day storage if available."""
    try:
        resp = gi.make_get_request(f"{gi.url}/api/object_stores?selectable=true")
        stores = resp.json() if hasattr(resp, "json") else resp
        scratch_id = None
        if isinstance(stores, list):
            for s in stores:
                if not isinstance(s, dict):
                    continue
                sid = s.get("object_store_id") or s.get("id") or ""
                sname = s.get("name") or ""
                sdesc = s.get("description") or ""
                if any(kw in txt.lower() for txt in (sid, sname, sdesc) for kw in ("scratch", "30-day")):
                    scratch_id = sid
                    break
        if not scratch_id:
            print("Note: No scratch/30-day object store available on this Galaxy server; keeping default.")
            return
        updated = gi.histories.update_history(
            history_id, preferred_object_store_id=scratch_id
        )
        confirmed = updated.get("preferred_object_store_id", scratch_id)
        print(f"Configured history storage to '{confirmed}'.")
    except Exception as exc:
        print(f"Warning: Could not set scratch storage automatically ({exc}).")


def reset_history(gi: GalaxyInstance, name: str = HISTORY_NAME) -> None:
    """Delete and permanently purge any active history with the given name."""
    existing = gi.histories.get_histories(name=name, deleted=False)
    for hist in existing:
        hid = hist["id"]
        gi.histories.delete_history(hid, purge=True)
        print(f"Deleted and purged previous Galaxy history: {name} ({hid})")


def get_or_create_history(gi: GalaxyInstance, name: str = HISTORY_NAME) -> str:
    """Return existing active history ID by name or create a new one on scratch."""
    existing = gi.histories.get_histories(name=name, deleted=False)
    if existing:
        history_id = existing[0]["id"]
        print(f"Using existing Galaxy history: {name} ({history_id})")
        set_scratch_storage(gi, history_id)
        return history_id
    created = gi.histories.create_history(name=name)
    history_id = created["id"]
    print(f"Created Galaxy history: {name} ({history_id})")
    set_scratch_storage(gi, history_id)
    return history_id


def get_history_id(gi: GalaxyInstance, name: str = HISTORY_NAME) -> str:
    """Return existing active history ID by name or exit with an error."""
    histories = gi.histories.get_histories(name=name, deleted=False)
    if not histories:
        sys.exit(f"Error: Galaxy history '{name}' not found.")
    return histories[0]["id"]


def find_tool_id(gi: GalaxyInstance, name: str) -> str:
    """Look up a tool ID on Galaxy by exact or partial name."""
    tools = gi.tools.get_tools(name=name)
    if not tools:
        sys.exit(f"Error: Tool '{name}' not found on {GALAXY_URL}.")
    exact = [t for t in tools if t.get("name", "").lower() == name.lower()]
    return exact[0]["id"] if exact else tools[0]["id"]


def wait_for_jobs(
    gi: GalaxyInstance, job_ids: list[str], label: str, interval: int = 20
) -> None:
    """Poll Galaxy until all given job IDs reach a terminal state."""
    terminal_ok = {"ok"}
    terminal_err = {"error", "deleted"}
    pending = set(job_ids)
    print(f"Waiting for {len(pending)} {label} job(s) to finish...")

    while pending:
        still_running = set()
        for jid in list(pending):
            try:
                state = gi.jobs.get_state(jid)
            except BioBlendConnectionError as exc:
                print(f"  ! Network hiccup checking job {jid} ({exc}). Will retry...")
                still_running.add(jid)
                continue

            if state in terminal_ok:
                continue
            if state in terminal_err:
                details = gi.jobs.show_job(jid, full_details=True)
                msg = details.get("tool_stderr") or details.get("job_messages") or ""
                sys.exit(f"Error: {label} job {jid} ended with state '{state}'.\nDetails: {msg}")
            still_running.add(jid)

        pending = still_running
        if pending:
            print(f"  ... {len(pending)} {label} job(s) still running (checking again in {interval}s)")
            time.sleep(interval)
    print(f"All {label} jobs completed successfully!")
