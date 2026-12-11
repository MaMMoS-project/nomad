# Repo cleanup plan and output determinism (UU upload pipeline)

Status: research done 2026-12-11; **no cleanup executed yet** — changes only after explicit
approval. This document records what was found and how to prove that uploads stay
identical before/after any cleanup.

## 1. Findings (what is legacy / duplicated / unused)

- **Two data clones in `upload_UU_DFT+MC/`**: `uppsala-data/` (old layout, gitignored)
  and `uppsala-data-v1.0.0/` (current 1.0.0, untracked). The batch/run scripts default
  to `./uppsala-data/data`, so the old clone is a real mix-up risk. Plan: keep exactly
  one clone, named `uppsala-data/` (rename/replace `uppsala-data-v1.0.0` content into it,
  or point defaults at the v1.0.0 name and delete the old one); the old clone's content
  was already emptied by the user.
- **`data_preview/` at repo root**: tracked legacy folder with old copies of the scripts
  (old GS/JiJ/MC layout README). Superseded by `upload_UU_DFT+MC/`. Plan: remove.
- **`upload_UU_DFT+MC/Evaluation_dataset_UU.py`**: old-format analysis script, referenced
  nowhere, not shipped in the upload zips (zips contain only the `.ipynb`). Plan: remove
  or move to an `examples/legacy/` folder.
- **Old-layout structure check** in `packages/check_file_and_folder_structure.py`
  (`check_structure`, GS/Jij/MC): only reachable via `check_dataset_structure` for legacy
  folders and used by `test_check_file_and_folder_structure.py` + the old `.py` above.
  Current datasets (all 37) are uppsala layout and validated by mammos-parser. Plan: once
  the legacy script is removed, decide whether to keep the old check + its tests.
- **Unused helpers in `packages/data_tests_functions.py`** (no caller in the current
  pipeline, only self/tests): `read_2_col_data`, `spontaneous_magnetization`,
  `get_energy_from_file`, `compute_magnetization`, `extract_values_from_readme`,
  `interpolate_thermal_property`. Live path: `read_intrinsic_properties`,
  `read_thermal_csv`, `find_line_val_dict`, `compute_anisotropy_constant`,
  `compute_exchange_and_anisotropy_constants`, `get_unit_cell_volume`,
  `round_to_significant_digits`, `get_mammos_data` (via `convert_UU_data_to_h5.py`,
  which IS still imported in-process by `run_convert_UU_data_to_h5_and_creat_yaml.py`).
- **Example folders** `example_hdf5_repeating_link/`, `example_nexus/`,
  `example_cif_for_solving_the_issue/`: not imported by tests/scripts; referenced from
  docs as evidence (the repeating-subsection decision). Plan: group under `examples/`,
  keep (do not delete the hdf5_repeating_link evidence).
- **Markdown placement rule**: `doc/` = official, final documentation only;
  `local_docs/` (gitignored) = working research notes; root-level `AI_*.md` in
  `upload_UU_DFT+MC/` are gitignored and must be distilled into `doc/` (if still valid)
  or `local_docs/` before any cleanup, else they are lost. `doc/AI_antigravity_classification_tags.md`
  and `doc/AI_copilot_nomad_classification_tags.md` are tracked but unreferenced —
  fold still-valid content into `doc/open_questions_and_findings.md`, then remove.
- `Metadata for upload - comment_UU.md` is the source note for the entry comment; the
  template now carries the text inline — keep as reference or move to `doc/`.

## 2. Output determinism — how to prove uploads stay identical

- `.archive.yaml` files are deterministic (no timestamps) → byte-compare with sha256.
- `.h5` files are **not** byte-deterministic: `convert_UU_data_to_h5.py:92` writes
  `creator.attrs["date"] = datetime.datetime.now().isoformat()`. Compare h5 with all
  datasets and attributes equal except that one attribute (size stays constant, so the
  uploader's size check is unaffected).
- `.zip` files: compare member lists + per-member sha256, not zip bytes (zip metadata
  varies).

Verification procedure around any cleanup:

1. Commit before cleanup (git history is the safety net).
2. Run the unit tests before and after:
   `.pixi/envs/default/bin/python -m unittest test_nomad_archive_extras test_data_tests_functions test_check_file_and_folder_structure`
3. Record hashes: `sha256sum uppsala-data[-v1.0.0]/data/*.archive.yaml`, per-member zip
   hashes, and h5 comparison ignoring `/creator` `date`.
4. After cleanup, regenerate all (`batch_process_datasets.py --force`) and re-compare
   hashes; validate samples with `run_convert_...py --validate`
   (`scripts/validate_archive_locally.py`).
5. Server-side: `local_tools/upload_uu_datasets_with_retries.py --verify-only` against
   the test upload `5GZQjwUORbWYBQrgKbXz1A` (size-based), 37/37 entries SUCCESS, spot-check
   figures (e.g. Co3Mn2Ge: 18/18 with data).

## 3. Order of work (recommendation)

The UU branch `uu-validation-testing` is feature-complete and tested; merge it into
`main` first so the work is protected and IFW colleagues can build on it. UU cleanup is
isolated to `upload_UU_DFT+MC/` and does not conflict with `uploads_IFW/`, so it can
be postponed and done afterwards as its own small change — do not mix cleanup with IFW
feature work in one branch.
