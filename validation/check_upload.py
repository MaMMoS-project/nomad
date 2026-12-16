"""Read-only upload checker for all MaMMoS NOMAD projects (nomad-lab 2.0.1 API).

Checks each configured upload/project and reports PASS/WARN/FAIL per rule,
grouped into MAJOR (errors, failed entries, missing required files, reserved
folder names) and MINOR (cosmetic warnings, missing optional metadata).

Never writes to NOMAD; token is read only from ~/.config/to-nomad/token
(chmod 600) or the NOMAD_CLIENT_ACCESS_TOKEN env var.

Usage:
    python validation/check_upload.py                 # all projects in projects.yaml
    python validation/check_upload.py _6xvsS7rRPWIqZETGEAtuQ   # one project id
"""

import os
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "upload_UU_DFT+MC/local_tools"))
from upload_uu_datasets_with_retries import load_token  # noqa: E402

os.environ.setdefault("NOMAD_CLIENT_URL", "https://nomad-lab.eu/backend/api")
os.environ["NOMAD_CLIENT_ACCESS_TOKEN"] = load_token(Path.home() / ".config/to-nomad/token")

from nomad.client import api  # noqa: E402
import yaml  # noqa: E402

HERE = Path(__file__).resolve().parent


def get(path, params=None, retries=8):
    last = None
    for i in range(retries):
        try:
            r = api.get(path, params=params, auth=AUTH)
            if r.status_code == 200:
                return r.json()
            last = r
            if r.status_code == 404:
                return None
        except Exception as exc:  # read-only, safe to retry
            last = exc
        time.sleep(min(30, 2 * (i + 1)))
    raise RuntimeError(f"GET {path} failed: {last}")


AUTH = api.Auth()

RESERVED_DIRS = {"datasets"}  # reserved graph-API token -> DatasetReader error


def list_raw(pid, prefix="", depth=0, out=None):
    out = out if out is not None else {}
    page, page_size = 1, 100
    while True:
        resp = get(f"uploads/{pid}/rawdir/{prefix}", params={"page": page, "page_size": page_size})
        if resp is None:
            return out
        for f in resp.get("directory_metadata", {}).get("content", []):
            n = f.get("name")
            if not n:
                continue
            if f.get("is_file"):
                out[prefix + n] = f.get("size")
            elif depth < 4:
                list_raw(pid, prefix + n + "/", depth + 1, out)
        if page * page_size >= resp.get("pagination", {}).get("total", 0):
            return out
        page += 1


def list_entries(pid):
    entries = []
    page, page_size = 1, 100
    while True:
        resp = get(f"uploads/{pid}/entries", params={"page": page, "page_size": page_size})
        if resp is None:
            return entries
        entries.extend(resp.get("data", []))
        if page * page_size >= resp.get("pagination", {}).get("total", 0):
            return entries
        page += 1


def check_project(pid):
    major, minor = [], []

    up = get(f"uploads/{pid}")
    if up is None:
        return {"error": "upload not found (404)"}, major, minor
    d = up["data"]
    name = d.get("upload_name")
    status = d.get("process_status")

    raw = list_raw(pid)
    root_yamls = [k for k in raw if k.endswith(".archive.yaml") and "/" not in k]
    sub_yamls = [k for k in raw if k.endswith(".archive.yaml") and "/" in k]
    dirs = {k.split("/")[0] + "/" for k in raw if "/" in k}

    # --- MAJOR ---
    if status not in ("SUCCESS", "READY"):
        major.append(f"upload process_status={status} (running={d.get('process_running')})")
    if "README.md" not in raw:
        major.append("no README.md at raw root")
    for rd in sorted(dirs):
        if rd.rstrip("/") in RESERVED_DIRS:
            major.append(f"reserved raw folder name '{rd}' (graph-API token, GUI error)")
    entries = list_entries(pid)
    st = Counter(e.get("process_status") for e in entries)
    failed = [e for e in entries if e.get("process_status") not in ("SUCCESS", None)]
    if failed:
        major.append(f"{len(failed)} entries not SUCCESS: "
                     + "; ".join(f"{e.get('mainfile')} ({e.get('process_status')})" for e in failed[:5]))
    if root_yamls and len(entries) != len(root_yamls):
        major.append(f"entry count {len(entries)} != root yaml count {len(root_yamls)}")
    for e in failed:
        if e.get("errors"):
            major.append(f"entry {e.get('mainfile')} errors: {e['errors'][:1]}")
    if sub_yamls:
        major.append(f"{len(sub_yamls)} .archive.yaml inside subfolders also become entries "
                     f"(e.g. {sub_yamls[:2]}) — templates must not use the .archive.yaml suffix")

    # --- MINOR ---
    if not any(k.startswith("hdf_datasets/") and k.endswith((".hdf5", ".h5")) for k in raw):
        minor.append("no .hdf5/.h5 in hdf_datasets/")
    if not any(k.startswith("packages/") for k in raw):
        minor.append("no packages/ folder (converter code)")
    warns = Counter(tuple(e.get("warnings") or []) for e in entries)
    for w, c in warns.items():
        if w:
            minor.append(f"entry warning on {c} entries: {w[0][:90]}")
    # metadata spot check on up to 3 entries
    sample = [e for e in entries[:2]] + ([e for e in entries if "0_0" in (e.get("mainfile") or "")][:1])
    for e in sample[:3]:
        em = (get(f"uploads/{pid}/entries/{e['entry_id']}") or {}).get("data", {}).get("entry_metadata", {})
        if not em.get("comment"):
            minor.append(f"entry {e.get('mainfile')}: metadata.comment empty ('no comment' on Overview)")
        if not em.get("references"):
            minor.append(f"entry {e.get('mainfile')}: no references")
        break  # one representative entry is enough for the minor check
    if d.get("published") is False:
        minor.append("upload is unpublished (expected for WIP)")

    return {"name": name, "status": status, "files": len(raw), "root_yamls": len(root_yamls),
            "entries": dict(st)}, major, minor


def main():
    only = sys.argv[1] if len(sys.argv) > 1 else None
    cfg = yaml.safe_load((HERE / "projects.yaml").read_text())
    for group, projects in cfg["projects"].items():
        for label, pid in projects.items():
            if only and only != pid:
                continue
            print(f"\n=== [{group}] {label} ({pid}) ===", flush=True)
            try:
                summary, major, minor = check_project(pid)
            except Exception as exc:
                print(f"  ERROR: {exc}")
                continue
            if "error" in summary:
                print(f"  {summary['error']}")
                continue
            print(f"  upload '{summary['name']}' status={summary['status']} | files={summary['files']} "
                  f"root_yamls={summary['root_yamls']} entries={summary['entries']}")
            for m in major:
                print(f"  MAJOR: {m}")
            for m in minor:
                print(f"  minor: {m}")
            if not major and not minor:
                print("  all checks PASS")


if __name__ == "__main__":
    main()
