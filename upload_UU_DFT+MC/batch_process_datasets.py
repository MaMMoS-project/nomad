#!/usr/bin/env python3
"""
Batch processing script for UU datasets.

Runs run_convert_UU_data_to_h5_and_creat_yaml.process_dataset() IN-PROCESS for
each dataset (the heavy mammos_entity/ontology import happens once per worker
process, not once per dataset like the old subprocess-per-dataset approach).

Progress reporting (for detached/background runs — no fixed timeouts needed):
- every dataset prints a flushed line:  [i/N] name OK 12.3s (total 4m01s)
- .batch_progress.json next to the datasets dir is rewritten after each
  dataset: {started, total, done[], failed[], current, elapsed_s}
- at the end a summary with per-dataset timings is printed.

Skip-if-unchanged: datasets whose .h5/.archive.yaml/zip are newer than the
source folder and the generating scripts are skipped (--force rebuilds all).
"""

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import List

from run_convert_UU_data_to_h5_and_creat_yaml import (
    process_dataset,
    resolve_datasets_dir,
)

# Small default set for quick test rebuilds (--quick): covers a plain folder
# name, a '_suffix' name and a multi-MC dataset.
QUICK_DATASETS = ["Al2Fe6C", "Fe16N2_exp_str", "Co3Mn2Ge"]


def _worker(payload):
    """Top-level worker so ProcessPoolExecutor can pickle it."""
    name, datasets_dir, make_zip, skip_if_unchanged = payload
    t0 = time.time()
    try:
        process_dataset(
            name,
            datasets_dir,
            cif="off",
            validate=False,
            make_zip=make_zip,
            skip_if_unchanged=skip_if_unchanged,
        )
        return name, True, time.time() - t0, ""
    except Exception as e:  # noqa: BLE001 — record and continue with the rest
        return name, False, time.time() - t0, str(e)


def main():
    """Process multiple UU datasets in-process, one after another (or --jobs N)."""
    sys.stdout.reconfigure(line_buffering=True)

    parser = argparse.ArgumentParser(
        description="Batch-process datasets: runs process_dataset() for each subfolder "
        "of the datasets directory (one .h5 + .archive.yaml + upload zip each), "
        "in-process with progress reporting.",
        epilog="""examples:
  %(prog)s
      process ALL subfolders of the default datasets directory
  %(prog)s --datasets_dir ./uppsala-data/data
      process all subfolders of an explicit datasets directory
  %(prog)s --only Fe12Co4N2,Co2Fe2H4
      process only the listed datasets (comma-separated)
  %(prog)s --quick
      quick test rebuild: only the small QUICK_DATASETS set
  %(prog)s --jobs 4 --no-zip
      4 parallel workers, skip building the upload zips
  Run detached and watch progress:
  setsid nohup python batch_process_datasets.py > /tmp/regen.log 2>&1 &
  tail -f /tmp/regen.log   /   cat uppsala-data/data/.batch_progress.json
""",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Quick test rebuild: process only the small QUICK_DATASETS set "
        f"({', '.join(QUICK_DATASETS)}); --only overrides this when both are given",
    )
    parser.add_argument(
        "--datasets_dir",
        nargs="?",
        default=None,
        help="Directory whose subfolders are the datasets (default: ./uppsala-data/data if present, else ./datasets)",
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help="Comma-separated subset of dataset names to process (default: all subfolders)",
    )
    parser.add_argument(
        "--no-zip",
        action="store_true",
        help="Do not build the upload zips (the NOMAD uploader sends .h5/.archive.yaml directly)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Rebuild even when outputs look up to date (default: skip unchanged)",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Number of parallel worker processes (each imports the ontology once; default 1 = sequential in-process)",
    )
    args = parser.parse_args()

    datasets_dir = resolve_datasets_dir(args.datasets_dir)
    if not os.path.isdir(datasets_dir):
        print(f"Error: Datasets directory '{datasets_dir}' not found.")
        sys.exit(1)

    datasets_to_process: List[str] = sorted(
        d for d in os.listdir(datasets_dir) if os.path.isdir(os.path.join(datasets_dir, d))
    )
    if args.only:
        only = {name.strip() for name in args.only.split(",") if name.strip()}
        datasets_to_process = [d for d in datasets_to_process if d in only]
    elif args.quick:
        quick = [d for d in QUICK_DATASETS if d in datasets_to_process]
        missing = [d for d in QUICK_DATASETS if d not in datasets_to_process]
        if missing:
            print(f"Warning: QUICK_DATASETS not present in {datasets_dir}: {missing}")
        datasets_to_process = quick

    if not datasets_to_process:
        print(f"Error: no datasets found in {datasets_dir}")
        sys.exit(1)

    progress_path = os.path.join(datasets_dir, ".batch_progress.json")
    state = {
        "started": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "total": len(datasets_to_process),
        "done": [],
        "failed": [],
        "current": None,
        "elapsed_s": 0.0,
    }

    def write_progress():
        state["elapsed_s"] = round(time.time() - t0, 1)
        tmp = progress_path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(state, f, indent=1)
        os.replace(tmp, progress_path)

    n = len(datasets_to_process)
    print(f"Starting batch processing of {n} datasets (jobs={args.jobs}, zip={not args.no_zip}, force={args.force})")
    print(f"Datasets directory: {os.path.abspath(datasets_dir)}")
    print(f"Progress file: {progress_path}")
    print("-" * 60, flush=True)

    t0 = time.time()
    payloads = [
        (d, datasets_dir, not args.no_zip, not args.force) for d in datasets_to_process
    ]
    results = []
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(_worker, p): p[0] for p in payloads}
            for i, fut in enumerate(as_completed(futures), 1):
                name, ok, elapsed, err = fut.result()
                state["current"] = None
                (state["done"] if ok else state["failed"]).append(name)
                write_progress()
                results.append((name, ok, elapsed, err))
                status = "OK" if ok else f"FAIL ({err})"
                print(f"[{i}/{n}] {name} {status} {elapsed:.1f}s (total {time.time()-t0:.0f}s)", flush=True)
    else:
        for i, payload in enumerate(payloads, 1):
            name = payload[0]
            state["current"] = name
            write_progress()
            print(f"[{i}/{n}] Processing dataset: {name}", flush=True)
            name, ok, elapsed, err = _worker(payload)
            state["current"] = None
            (state["done"] if ok else state["failed"]).append(name)
            write_progress()
            results.append((name, ok, elapsed, err))
            status = "OK" if ok else f"FAIL ({err})"
            print(f"[{i}/{n}] {name} {status} {elapsed:.1f}s (total {time.time()-t0:.0f}s)", flush=True)

    ok_list = [r for r in results if r[1]]
    fail_list = [r for r in results if not r[1]]
    state["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    write_progress()

    print("\n" + "=" * 60)
    print("BATCH PROCESSING SUMMARY")
    print("=" * 60)
    print(f"Total datasets: {n}")
    print(f"Successful: {len(ok_list)}")
    print(f"Failed: {len(fail_list)}")
    print(f"Wall time: {time.time()-t0:.0f}s")
    if ok_list:
        print("\nOK:")
        for name, _ok, elapsed, _err in sorted(ok_list, key=lambda r: r[0]):
            print(f"  - {name} ({elapsed:.1f}s)")
    if fail_list:
        print("\nFAILED:")
        for name, _ok, _elapsed, err in fail_list:
            print(f"  - {name}: {err}")
    if fail_list:
        sys.exit(1)
    print("\nAll datasets processed successfully!")


if __name__ == "__main__":
    main()
