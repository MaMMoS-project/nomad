"""Read-only upload checker for all MaMMoS NOMAD projects (nomad-lab REST API).

Self-contained: needs only `requests` and `pyyaml` (see requirements.txt) —
no nomad-lab client and no imports from other upload_* folders.

Checks each configured upload/project and reports MAJOR (errors, failed entries,
missing required acknowledgment) and MINOR (cosmetic warnings, missing optional
metadata). Never writes to NOMAD; the token is read only from
~/.config/to-nomad/token (chmod 600) or the NOMAD_CLIENT_ACCESS_TOKEN env var.

Usage:
    python validation/check_upload.py                 # all projects in projects.yaml
    python validation/check_upload.py _6xvsS7rRPWIqZETGEAtuQ   # one project id
    python validation/check_upload.py --report my.md  # write markdown report to my.md
    python validation/check_upload.py --no-report     # stdout only

A markdown report is written by default to /tmp/nomad_check_report_<timestamp>.md
(kept out of the repo on purpose).
"""

import os
import sys
import time
from collections import Counter
from pathlib import Path

import requests
import yaml

HERE = Path(__file__).resolve().parent
BASE_URL = os.environ.get("NOMAD_CLIENT_URL", "https://nomad-lab.eu/backend/api/v1").rstrip("/")


def load_token():
    """Token from env var or the token file outside the repo; never logged/argv."""
    tok = os.environ.get("NOMAD_CLIENT_ACCESS_TOKEN")
    if tok:
        return tok.strip()
    token_file = Path.home() / ".config/to-nomad/token"
    if not token_file.exists():
        raise RuntimeError(
            f"no NOMAD token: set NOMAD_CLIENT_ACCESS_TOKEN or create {token_file} "
            "(chmod 600) with a token from https://nomad-lab.eu (see validation/README.md)")
    return token_file.read_text().strip()


_AUTH = None


def auth_header():
    """Lazy: token is only read on first actual request, so --help works without one."""
    global _AUTH
    if _AUTH is None:
        _AUTH = {"Authorization": f"Bearer {load_token()}"}
    return _AUTH


def http_get(path, params=None, retries=8):
    """Read-only GET with retry/backoff (429 rate limiting); None on 404."""
    last = None
    for i in range(retries):
        wait = min(30, 2 * (i + 1))
        try:
            r = requests.get(f"{BASE_URL}/{path.lstrip('/')}", headers=auth_header(),
                             params=params, timeout=60)
            if r.status_code == 200:
                return r
            if r.status_code == 404:
                return None
            if r.status_code in (401, 403):
                raise RuntimeError(
                    f"GET {path}: HTTP {r.status_code} — NOMAD token missing/invalid/expired. "
                    "Set NOMAD_CLIENT_ACCESS_TOKEN or ~/.config/to-nomad/token (chmod 600); "
                    "get a token from https://nomad-lab.eu (see validation/README.md)")
            last = r
            print(f"  … working: HTTP {r.status_code} on GET {path}, "
                  f"retry {i + 1}/{retries} in {wait}s", flush=True)
        except Exception as exc:  # read-only, safe to retry
            last = exc
            print(f"  … working: GET {path} raised {type(exc).__name__}, "
                  f"retry {i + 1}/{retries} in {wait}s", flush=True)
        time.sleep(wait)
    raise RuntimeError(f"GET {path} failed: {last}")


def get(path, params=None, retries=8):
    r = http_get(path, params=params, retries=retries)
    return r.json() if r is not None else None


def get_text(path, retries=8):
    """Read-only GET of a raw file's text content (README.md, mainfile yaml)."""
    r = http_get(path, retries=retries)
    return r.text if r is not None else None


RESERVED_DIRS = {"datasets"}  # reserved graph-API token -> DatasetReader error

# server-side failure signatures already known on the NOMAD discord -> KNOWN, not actionable
KNOWN_FAILURE_SIGNATURES = (
    "_edit_metadata failed",
    "Edit metadata failed",
    "'str' object has no attribute 'm_resolved'",
)

GRANT_NO = "101135546"  # MaMMoS grant agreement number, required in README/comment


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


DEFAULT_ACK_STRINGS = ("MaMMoS", GRANT_NO)  # project name + grant number
DEFAULT_PROJECT_LINKS = ("mammos-project.github.io", "github.com/mammos")


def check_project(pid, expect_subfolder_entries=True,
                  ack_strings=DEFAULT_ACK_STRINGS, project_links=DEFAULT_PROJECT_LINKS):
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
        msg = d.get("last_status_message") or ""
        known = any(s in msg for s in KNOWN_FAILURE_SIGNATURES)
        tag = " [KNOWN server-side, see NOMAD discord]" if known else ""
        major.append(f"upload process_status={status}{tag} (running={d.get('process_running')})")
    readme_key = next((k for k in raw if k == "README.md"),
                      next((k for k in raw if k.endswith("/README.md")), None))
    rd_text = get_text(f"uploads/{pid}/raw/{readme_key}") if readme_key else None
    if rd_text is None:
        minor.append("no README.md in the raw upload (root or subfolders)")
    # published uploads may be bundled in a group dataset ("dataset on top"); a v2.x
    # published upload already has its own upload DOI, so no-dataset is only a note
    doi = d.get("doi")
    doi_id = doi.get("id") if isinstance(doi, dict) else doi
    ds_list = d.get("datasets") or []
    if (d.get("published") or doi) and not ds_list:
        if doi_id:
            minor.append(f"published with own upload DOI {doi_id} but not bundled in a "
                         "group dataset (bundle optional; needed for the partner dataset plan)")
        else:
            major.append("published upload without DOI belongs to no dataset — "
                         "bundle it in the group dataset (old UI)")
    for rd in sorted(dirs):
        if rd.rstrip("/") in RESERVED_DIRS:
            major.append(f"reserved raw folder name '{rd}' (graph-API token, GUI error)")
    entries = list_entries(pid)
    st = Counter(e.get("process_status") for e in entries)
    failed = [e for e in entries if e.get("process_status") not in ("SUCCESS", None)]
    if failed:
        major.append(f"{len(failed)} entries not SUCCESS: "
                     + "; ".join(f"{e.get('mainfile')} ({e.get('process_status')})" for e in failed[:5]))
    # entries come from ALL .archive.yaml files (root and subfolders) — layout is not mandatory
    total_yamls = len(root_yamls) + len(sub_yamls)
    if total_yamls and len(entries) != total_yamls:
        major.append(f"entry count {len(entries)} != yaml count {total_yamls} "
                     f"(root {len(root_yamls)} + subfolders {len(sub_yamls)})")
    for e in failed:
        if e.get("errors"):
            major.append(f"entry {e.get('mainfile')} errors: {e['errors'][:1]}")
    if sub_yamls and not expect_subfolder_entries:
        # every .archive.yaml (any depth) becomes an entry mainfile — by default we assume
        # subfolder yamls are intended; set expect_subfolder_entries: false in projects.yaml
        # to get a note (unintended templates fail on placeholders; use another suffix)
        minor.append(f"note: {len(sub_yamls)} .archive.yaml in subfolders became entries "
                     f"(e.g. {sub_yamls[:1]}) — check these are intended; templates must "
                     "not use the .archive.yaml suffix")

    # --- MINOR ---
    # hdf5 location is project-specific (NEEL: hdf_datasets/, UU: root / raw_datasets/)
    if not any(k.endswith((".hdf5", ".h5")) for k in raw):
        minor.append("no .hdf5/.h5 anywhere in the raw upload")
    if not any(k.startswith("packages/") for k in raw):
        minor.append("no packages/ folder (converter code)")
    # example/reuse code may live in examples/ or at root (e.g. UU Evaluation*.ipynb)
    if not any(k.endswith((".py", ".ipynb")) for k in raw):
        minor.append("no example code (.py/.ipynb) anywhere in the raw upload")
    OPEN_LICENSES = {"CC BY 4.0", "CC BY-SA 4.0", "CC0", "CC BY 3.0", "MIT", "Apache-2.0",
                    "BSD-2-Clause", "BSD-3-Clause", "LGPL-3.0", "GPL-3.0"}
    lic = d.get("license")
    if not lic:
        minor.append("no license set (FAIR requires one, e.g. CC BY 4.0)")
    elif lic not in OPEN_LICENSES:
        minor.append(f"license '{lic}' is not a recognized open license")
    if d.get("with_embargo"):
        minor.append("upload is under embargo — flag for open-access review")
    warns = Counter(tuple(e.get("warnings") or []) for e in entries)
    for w, c in warns.items():
        if w:
            minor.append(f"entry warning on {c} entries: {w[0][:90]}")
    # metadata spot check on up to 3 entries; collect acknowledgment text + references
    ack_parts = [d.get("description") or "", rd_text or ""]
    all_refs = []
    sample = [e for e in entries[:2]] + ([e for e in entries if "0_0" in (e.get("mainfile") or "")][:1])
    for e in sample[:3]:
        em = (get(f"uploads/{pid}/entries/{e['entry_id']}") or {}).get("data", {}).get("entry_metadata", {})
        if not em.get("comment"):
            minor.append(f"entry {e.get('mainfile')}: metadata.comment empty ('no comment' on Overview)")
        if not em.get("references"):
            minor.append(f"entry {e.get('mainfile')}: no references")
        # lab_id/institute live in the entry's data section (raw yaml), not in entry_metadata
        mf_text = get_text(f"uploads/{pid}/raw/{e.get('mainfile')}") or ""
        if not ("lab_id" in mf_text or "institute" in mf_text):
            minor.append(f"entry {e.get('mainfile')}: no institutional info (lab_id/institute in yaml)")
        ack_parts.append(em.get("comment") or "")
        all_refs.extend(em.get("references") or [])
        break  # one representative entry is enough for the minor checks
    # MAJOR: acknowledgment strings (default: project name + grant number) must appear in
    # README, description or comments; configurable via top-level `ack_strings` in projects.yaml
    ack = " ".join(ack_parts)
    missing_ack = [t for t in ack_strings if t not in ack]
    if missing_ack:
        major.append(f"project acknowledgment missing ({missing_ack} not found in README.md, "
                     "upload description or entry comments)")
    # MINOR: link to the project web page / repo (configurable via `project_links`)
    link_haystack = [str(r) for r in all_refs] + [rd_text or "", d.get("description") or ""]
    if not any(any(link in t for link in project_links) for t in link_haystack):
        minor.append(f"no link to the project web page/repo ({', '.join(project_links)}) in "
                     "entry references, README.md or upload description")
    if d.get("published") is False:
        minor.append("upload is unpublished (expected for WIP)")

    return {"name": name, "status": status, "doi": doi_id, "files": len(raw),
            "root_yamls": len(root_yamls), "entries": dict(st)}, major, minor


def write_report(results, path):
    """Write a grouped markdown report (MAJOR/minor per project) with a summary table."""
    lines = [f"# NOMAD upload check report — {time.strftime('%Y-%m-%d %H:%M:%S')}",
             "", "Read-only check (`validation/check_upload.py`); nothing on NOMAD was changed.",
             "",
             "| Partner | Label | Upload | Status | Entries | DOI | MAJOR | minor | Result |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in results:
        s = r["summary"]
        if "error" in s:
            lines.append(f"| {r['group']} | {r['label']} | `{r['pid']}` | ERROR | - | - | - | - | ERROR |")
            continue
        doi = s.get("doi") or ""
        doi_cell = f"[{doi}](https://doi.org/{doi})" if doi else "-"
        result = "FAIL" if r["major"] else ("WARN" if r["minor"] else "PASS")
        lines.append(f"| {r['group']} | {r['label']} | "
                     f"[`{r['pid']}`](https://nomad-lab.eu/prod/v1/gui/user/uploads/upload/id/{r['pid']})"
                     f" | {s['status']} | {s['entries']} | {doi_cell} "
                     f"| {len(r['major'])} | {len(r['minor'])} | {result} |")
    lines.append("")
    lines.append("## Details")
    lines.append("")
    for r in results:
        lines.append(f"## [{r['group']}] {r['label']} (`{r['pid']}`)")
        if "error" in r["summary"]:
            lines.append(f"- ERROR: {r['summary']['error']}")
        else:
            s = r["summary"]
            lines.append(f"- upload '{s['name']}' status={s['status']} | files={s['files']} "
                         f"root_yamls={s['root_yamls']} entries={s['entries']}")
        for m in r["major"]:
            lines.append(f"- **MAJOR**: {m}")
        for m in r["minor"]:
            lines.append(f"- minor: {m}")
        if not r["major"] and not r["minor"]:
            lines.append("- all checks PASS")
        lines.append("")
    Path(path).write_text("\n".join(lines))


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="Read-only NOMAD upload checker (GET only; never modifies NOMAD).",
        epilog="Config: copy projects.yaml.template to projects.yaml and add upload ids "
               "(projects.yaml is gitignored). An upload id given as argument is checked "
               "even if not listed there (ad-hoc).")
    parser.add_argument("upload_id", nargs="?",
                        help="check only this upload (ad-hoc; need not be in projects.yaml)")
    parser.add_argument("--report", metavar="FILE", default=None,
                        help="write markdown report to FILE (default: /tmp/nomad_check_report_<ts>.md)")
    parser.add_argument("--no-report", action="store_true", help="stdout only, no report file")
    parser.add_argument("--strict", action="store_true",
                        help="exit with code 1 if any MAJOR finding (for CI gating)")
    # upload ids may start with '-' (e.g. '-DtVO...'); argparse would treat them as
    # options, so collect leftovers and use them as the id (or use '--' separator)
    args, extra = parser.parse_known_args()
    only = args.upload_id or (extra[0] if extra else None)
    report_path = args.report or f"/tmp/nomad_check_report_{time.strftime('%Y%m%d_%H%M%S')}.md"
    write_md = not args.no_report
    cfg_path = HERE / "projects.yaml"
    cfg = None
    if not cfg_path.exists():
        if not only:
            sys.exit(f"error: {cfg_path} not found.\n"
                     "Copy projects.yaml.template to projects.yaml and add your upload ids "
                     "(see validation/README.md). Run with --help for usage.")
        print(f"note: {cfg_path} not found — running ad-hoc check of {only} only", flush=True)
    else:
        try:
            cfg = yaml.safe_load(cfg_path.read_text())
            if not isinstance(cfg, dict) or not isinstance(cfg.get("projects"), dict):
                raise ValueError("top-level key 'projects:' with a mapping is required")
        except Exception as exc:
            sys.exit(f"error: {cfg_path} could not be parsed: {exc}\n"
                     "Start from projects.yaml.template (see validation/README.md).")
    n_projects = sum(len(p) for p in (cfg or {}).get("projects", {}).values())
    if only is None and n_projects:
        print(f"Read-only check of {n_projects} uploads (GET only, nothing on NOMAD is changed). "
              "A full run can take many minutes because nomad-lab.eu rate-limits (HTTP 429) and "
              "the checker backs off on retries; single-project runs finish in seconds.",
              flush=True)
    results = []
    ack_strings = tuple((cfg or {}).get("ack_strings") or DEFAULT_ACK_STRINGS)
    project_links = tuple((cfg or {}).get("project_links") or DEFAULT_PROJECT_LINKS)
    todo = []
    if cfg:
        for g, projects in cfg["projects"].items():
            for l, p in projects.items():
                if only and only != p and only != l:
                    continue
                opts = {}
                if isinstance(p, dict):
                    opts = p
                    p = p.get("id")
                todo.append((g, l, p, opts))
    if only and not any(t[2] == only or t[1] == only for t in todo):
        todo.append(("ad-hoc", only, only, {}))  # upload id not in projects.yaml: check directly
    for k, (group, label, pid, opts) in enumerate(todo, 1):
        print(f"\n=== [{k}/{len(todo)}] [{group}] {label} ({pid}) ===", flush=True)
        try:
            summary, major, minor = check_project(
                pid, expect_subfolder_entries=opts.get("expect_subfolder_entries", True),
                ack_strings=ack_strings, project_links=project_links)
        except Exception as exc:
            print(f"  ERROR: {exc}")
            results.append({"group": group, "label": label, "pid": pid,
                            "summary": {"error": str(exc)}, "major": [], "minor": []})
            continue
        if "error" in summary:
            print(f"  {summary['error']}")
            results.append({"group": group, "label": label, "pid": pid,
                            "summary": summary, "major": major, "minor": minor})
            continue
        print(f"  upload '{summary['name']}' status={summary['status']} | files={summary['files']} "
              f"root_yamls={summary['root_yamls']} entries={summary['entries']}")
        for m in major:
            print(f"  MAJOR: {m}")
        for m in minor:
            print(f"  minor: {m}")
        if not major and not minor:
            print("  all checks PASS")
        results.append({"group": group, "label": label, "pid": pid,
                        "summary": summary, "major": major, "minor": minor})
    if write_md:
        write_report(results, report_path)
        print(f"\nreport written to {report_path}")
    if args.strict and any(r["major"] for r in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
