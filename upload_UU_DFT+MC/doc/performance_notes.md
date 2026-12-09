# Performance notes — local regeneration and upload (measured 2026-12-09)

Status snapshot so future improvements have a baseline. All numbers measured on
this machine, pixi env `default` (python 3.13, h5py, mammos_entity).

## Where the time went (before)

- `import mammos_entity` alone: **~22 s** (it parses the EMMO ontology with
  rdflib on import: `load_offline_ontology` -> `notation3.parse`).
- The old batch ran one subprocess per dataset, and each subprocess re-paid
  that import: **~55 s per dataset**, ~30 min for all 31 datasets
  (cProfile: 48 s of a 61 s run inside the ontology parse).
- Real work per dataset is only ~10–20 s: h5 mirror of the raw tree + zip
  (deflate) + yaml. Light imports (h5py/numpy/yaml) take 0.7 s.

## What changed (2026-12-09)

- `convert_UU_data_to_h5.py`: module-level code wrapped into
  `convert(source_dir, output_file=...)` — import-safe, callable in-process.
- `run_convert_..._yaml.py`: `process_dataset(...)` callable in-process;
  builds the h5 via `convert()` directly (no subprocess); new flags
  `--no-zip` and `--skip-if-unchanged`; `outputs_up_to_date()` compares output
  mtimes against the source tree AND the generating scripts.
- `batch_process_datasets.py`: calls `process_dataset()` in-process (ontology
  imported once per worker), `--jobs N` for a process pool, flushed
  `[i/N] name OK 12.3s` progress lines, and `.batch_progress.json`
  (`{started, total, done[], failed[], current, elapsed_s}`) rewritten after
  each dataset. Run detached: `setsid nohup python batch_process_datasets.py
  --jobs 4 > /tmp/regen.log 2>&1 &` — no fixed timeout needed.

## After

- 2 datasets: 80 s total (first includes the one-time ~22 s import).
- Skip-if-unchanged rerun: 0.0 s per dataset.
- Full 31 datasets with `--jobs 4`: expect ~3–5 min (log: /tmp/regen_bg.log).

## Upload side

- The uploader (`local_tools/upload_uu_datasets_with_retries.py`) has no
  fixed work timeout: `--idle-timeout` (default 1800 s) is only a safety net
  for waiting until the project leaves PENDING/RUNNING between PUTs, and now
  prints a heartbeat every 30 s while waiting. `--max-retries 5` per file.
  Success is judged by server-side size/sha256, not HTTP status (the proxy
  can 504 after the body landed).

### Upload size/reliability test (2026-12-09, test upload 5GZQjwUORbWYBQrgKbXz1A)

25 multipart PUTs (5 reps x 1/10/50/100/200 MB, zeros) to the **backend**
ingress `https://nomad-lab.eu/backend/api/v1`: **25/25 verified OK** by
server-side size; HTTP 200 mostly, occasional 504 where the body still
landed (retry once; verify by size, not status); throughput ~1-8 MB/s.
Findings:

- The public edge `https://nomad-lab.eu/prod/v1/api/v1` caps request bodies
  at ~1,000,000 bytes (nginx 413; 1.000 MB decimal passed, 1.049 MB failed).
  Always use the backend ingress for file PUTs.
- The backend also drops some slow transfers (connection reset / 504) —
  retry; PUT is idempotent (`overwrite_if_exists=true`).
- `DELETE raw/<name>` returns 400 "upload is currently blocked by another
  process" while the project is PENDING/RUNNING — wait for idle, then retry.
- All sizetest_*/probe_* files were deleted again after the test.
