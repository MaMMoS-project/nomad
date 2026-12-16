# NEEL Data Processing for NOMAD Upload

This repository contains code to process HDF5 datasets from NEEL and generate NOMAD-compatible YAML schemas for data publication.

## Overview

The script extracts metadata and measurement data from NEEL's HDF5 files, including:
- Sample positions on the wafer (x, y coordinates)
- Chemical/elemental composition from EDX analysis
- Coercivity measurements from MOKE analysis
- Atomic fractions with recalculated values including Boron

## Directory Structure

The script expects and creates the following directory structure:

```
project_root/
├── src/
│   ├── run_convert_NEEL_data_from_hdf5_and_create_schemas.py  # Main processing script
│   └── NEEL_template.archive.yaml.tmp                             # YAML template file
├── docs/                                                  # Documentation (format reference, guides, drafts)
│   ├── HT_datasets_structure_and_versions.md              # HDF5 format versions, field reference, NOMAD DOIs
│   └── ...                                                # guides, TODO, email drafts
├── examples/
│   └── read_hdf5_example.py                              # minimal h5py reader for the v0.99 files
├── datasets/                                              # INPUT: Original HDF5 files (gitignored except README.md)
│   ├── README.md                                          # upload README for NOMAD (keeps the name README.md, upload as-is to raw root)
│   ├── NdCeFeB_2-5/                                       # dataset used for the MaMMoS initial NOMAD dataset
│   ├── SmFeV_3378/                                        # also shared on NOMAD (doi:10.17172/nomad.8wfe-0shj)
│   ├── prior_20261211/ and 20261211_0945/                # versions of NdCeFeB_4_6.hdf5
│   └── ...                                                # Other HDF5 files (obtained from NEEL, not in git)
├── datasets/<version>/generated_schemas/                  # OUTPUT: Generated YAML schemas (per dataset version)
│   ├── NdCeFeB_4_6_EDX_MOKE_xpos=0_0_ypos=0_0.archive.yaml
│   └── ...                                                # One YAML per sample position
└── uploads/                                               # OUTPUT: Optional zip files
    ├── NdCeFeB_2-5_20250627_143022.zip                   # Contains HDF5 + YAML files
    └── ...                                                # Timestamped zip files
```

## Usage

### Basic Workflow

1. **Place original HDF5 datasets** from NEEL into the `datasets/` subfolder
2. **Run the processing script** (no arguments = process all HDF5 files in `datasets/`):
   ```bash
   python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py
   ```
3. **Find generated YAML schemas** in the `generated_schemas/` folder below the folder that contains the `.hdf5` file
4. **Optionally create zip files** for NOMAD upload (when `--create-zip` is used)

### Command-Line Options

```bash
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py            # all datasets in datasets/
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -f 20261211_0945/NdCeFeB_4_6.hdf5   # one file (subfolder path)
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -m         # include mass_fraction
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -z         # create upload zip (can be several GB)
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -q         # quiet (summary only)
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -h         # help: examples + available datasets
```

### Script Options (Python API)

The script provides several functions with different options:

```python
# No argument processes ALL files in datasets/
process_single_file()                                        # All files, no zip
process_single_file("filename.hdf5")                         # Specific file
process_single_file("filename.hdf5", create_zip=True)        # With zip file

# Process all files in datasets/
process_all_files()                                          # All files, no zip
process_all_files(create_zip=True)                           # All files with zip
process_all_files(include_mass_fraction=True)                # Include mass fractions

# Direct function calls
main(single_file="filename.hdf5")                            # Specific file
main(single_file="", create_zip=True)                        # All files with zip
```

## Output Files

### Generated YAML Schemas
- Location: `generated_schemas/` folder
- Format: One YAML file per sample position
- Naming: `{dataset}_{datatype}_xpos={x}_ypos={y}.archive.yaml`
- Content: NOMAD-compatible metadata and measurement data

### Optional Zip Files
- Location: `uploads/` folder
- Contains: Original HDF5 files + generated YAML schemas
- Created: Only when `create_zip=True` parameter is used
- Naming: Timestamped for uniqueness

## Companion Libraries from NEEL (upstream MaMMoS-project repos)

All authored at Institut Néel, CNRS; field names match the ones used here (see
`docs/HT_datasets_structure_and_versions.md`):

- **`Advanced_Data_Visualization`** (williamrigaut) — reader library `neel_data_vis`
  (`neel_data_vis.readers.read_hdf5`) plus demo notebook. Reads both the old flat
  layout and the new v0.9 `positions/` layout: verified `get_all_positions` and
  `get_full_dataset` on all four datasets in `datasets/` (289 EDX + 225 MOKE
  positions each; 17x17 xarray Dataset with EDX compositions and MOKE coercivity).
  Known gap: on v0.9 files XRD is skipped because the reader matches
  `HT_type == 'xrd'` while new files use `xrd_wafer` (one-line alias fix).
  The experimental xarray-based conversion script
  (`run_convert_..._xarray_ADV.py`) and the ADV notebook are NOT needed by the
  main h5py-based script and were moved to the branch **`adv-xarray-variant`**;
  see `ADV_xarray_variant.md` there for how to make them work (install/clone the
  ADV package).
- **`DaHU`** (Escouflenfer) — Dash visualization app; its `modules/hdf5_compilers/`
  are writers that compile raw instrument files into the OLD flat HDF5 format
  (`HT_class='HTroot'`, no `positions/`) — they do not read the v0.9 layout of
  e.g. `NdCeFeB_4_6.hdf5`.
- **`ht-data-parser`** (Escouflenfer) — newer (2026) parser/writer exporting
  NeXus-inspired HDF5 with the MaMMoS ontology; defines the canonical `HtType`
  enum (`xrd, edx, moke, sem, profil`) in `src/enums.py`.

## Important Notes

### Requirements
- **Original datasets from NEEL MUST be placed in the `datasets/` subfolder**
  (the folder ships with a `README.md` at checkout — it doubles as the NOMAD upload
  README; the multi-GB
  `.hdf5` files themselves are gitignored and must be copied in by the user)
- The `NEEL_template.archive.yaml.tmp` template file must be present
- Python with h5py library is required (use the repo's pixi env)

### File Size Considerations
- **ZIP files can become very large** (several GB) if original HDF5 datasets are large
- Zip file creation is **disabled by default** to prevent accidentally creating huge files
- Only enable zip creation (`create_zip=True`) when specifically needed for NOMAD upload

### Data Processing Features
- Automatic coordinate extraction and verification
- Measurement groups (EDX, MOKE) are detected via their `HT_type` attribute; both the
  old flat layout (coordinate groups directly under the measurement group) and the
  new v0.9 layout (`positions/` sub-group) are supported — see
  `docs/HT_datasets_structure_and_versions.md` for details and format versions
- Chemical element identification and atomic fraction calculation
- Recalculation of atomic fractions including Boron for NdCeFeB compounds
- MOKE coercivity data integration when available (converted from T to A/m)
- Mass fraction support (optional, off by default; `-m`/`--mass-fraction`)

### Known Limitations
- **Single template for all datasets**: all generated YAML files — for every dataset
  in `datasets/` — are rendered from one hard-coded template,
  `NEEL_template.archive.yaml.tmp`. In particular its `data.description` is one fixed
  text, so the description is only correct for one dataset (currently the SmFeV
  film) and wrong for the others (e.g. NdCeFeB_2-5, NdCeFeB_4_6, NdCeFeB_3_13).
  Per-dataset templates (e.g. `templates/<dataset>_template.archive.yaml` or a
  `$$description$$` placeholder filled from the HDF5 `sample`/`experiment_info`
  metadata) are a known missing feature — see the TODO in the script and
  `docs/HT_datasets_structure_and_versions.md`. The CLI `--help` also prints this warning.
- **Never create a raw folder named exactly `datasets` on NOMAD**: `datasets` is a
  reserved token in NOMAD's graph API (`Token.DATASETS` -> `DatasetReader`,
  `nomad/graph/graph_reader.py`), so opening such a folder in the 2.0 GUI fails with
  "Limiting result depth is not supported in DatasetReader @ datasets". Use another
  name (e.g. `datasets_`, `raw_data`). Verified against nomad-lab 2.0.1 source
  (2026-12-11).
- **Template suffix `.archive.yaml.tmp` on purpose**: on NOMAD every raw file ending
  in `.archive.yaml` is parsed as an entry mainfile, so the YAML template with its
  `$$...$$` placeholders fails processing under that suffix (observed as a FAILURE entry
  for `packages/NEEL_template.archive.yaml`, 2026-12-16). The template is therefore kept
  and uploaded as `NEEL_template.archive.yaml.tmp` (in `packages/`).

## Dataset versions

See `datasets/prior_20261211_local_notes.md` and `datasets/20261211_0945_local_notes.md` for the
two versions of `NdCeFeB_4_6.hdf5` (files live in `datasets/prior_20261211/` and
`datasets/20261211_0945/`; the `datasets` dir is gitignored including the
`*_local_notes.md` files (explicit pattern in the root `.gitignore`).

## The local datasets/ folder

`datasets/` is the local input folder (its `README.md` doubles as the NOMAD upload
README — only that file is tracked, everything else in `datasets/` is gitignored):

```bash
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py        # processes all *.hdf5 in datasets/ (recursive)
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -f 20261211_0945/NdCeFeB_4_6.hdf5
python src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py -h   # help
```

Folder structure:

- Versioned subfolders for datasets that exist in more than one version, named
  after the export date: `prior_20261211/`, `20261211_0945/`, ... Each holds the
  `.hdf5` (+ companion files) of that version.
- `<folder>_local_notes.md` next to each versioned subfolder — human notes about
  that version (differences, open questions). Local only; matched by the
  `*_local_notes.md` gitignore pattern.
- `generated_schemas_prior_20261211/` — backup of the YAML schemas generated
  from the prior_20261211 version (before the v0.99 parser update). New runs write
  to `generated_schemas/` below the folder of the .hdf5 being processed.

The `.hdf5` files themselves are gitignored (several GB each) and must be
obtained from NEEL.

## Local datasets folder vs NOMAD upload layout

Locally, input `.hdf5` files live in `datasets/` (one subfolder per dataset/version).
On NOMAD the same content is uploaded into ONE project
with this layout (never name a raw folder exactly `datasets` — reserved API token,
see Known Limitations):

```
raw/
├── README.md               # upload readme shown in the NOMAD 2.0 overview (locally: datasets/README.md, uploaded as-is)
├── packages/               # shared analysis code, identical for all datasets
├── hdf_datasets/           # raw .hdf5 files (locally: datasets/)
└── *.archive.yaml          # one per wafer position -> one NOMAD entry each
```

The `.archive.yaml` files carry the values inline, so they do not reference the
hdf5 path; the hdf5 files are reference raw data kept in `hdf_datasets/`.

## File Structure Details

Each generated YAML file contains:
- Sample identification and coordinates
- Elemental composition with atomic fractions
- Optional coercivity measurements from MOKE
- Metadata for NOMAD compatibility
- Recalculated atomic fractions including Boron (for applicable compounds)