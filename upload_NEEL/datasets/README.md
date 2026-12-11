# Input datasets (local working folder — gitignored except this README)

Place the original NEEL HDF5 datasets here, then run from the parent folder:

```bash
python run_convert_NEEL_data_from_hdf5_and_create_schemas.py        # processes all *.hdf5 directly in this folder
python run_convert_NEEL_data_from_hdf5_and_create_schemas.py -f NdCeFeB_4_6.hdf5
python run_convert_NEEL_data_from_hdf5_and_create_schemas.py -h         # help
```

## Folder structure

- `*.hdf5` directly in this folder — processed by the default run (flat list).
- Versioned subfolders for datasets that exist in more than one version, named
  after the export date: `prior_20261211/`, `20261211_0945/`, ... Each holds the
  `.hdf5` (+ companion files) of that version.
- `<folder>_local_notes.md` next to each versioned subfolder — human notes about
  that version (differences, open questions). Local only; matched by the
  `*_local_notes.md` gitignore pattern.
- `generated_schemas_prior_20261211/` — backup of the YAML schemas generated
  from the prior_20261211 version (before the v0.99 parser update). New runs write
  to `generated_schemas/` below the folder of the .hdf5 being processed.

Example: `prior_20261211/NdCeFeB_4_6.hdf5` + `prior_20261211_local_notes.md`.

## NOMAD upload layout (different from this local folder on purpose)

On NOMAD, never use a raw folder named exactly `datasets` (reserved API token —
the GUI fails with "Limiting result depth is not supported in DatasetReader").
Convention for one NEEL upload/project:

```
raw/
├── README.md                  # upload readme (shown in the NOMAD 2.0 overview)
├── packages/                  # shared analysis code (same for all datasets)
├── hdf_datasets/              # the raw .hdf5 files (was: 'datasets')
│   └── NdCeFeB_4_6.hdf5
└── *.archive.yaml             # one per wafer position, at raw root
```

The `.archive.yaml` files must sit at the raw root (or a non-reserved subfolder)
so each becomes one NOMAD entry; the `.hdf5` files are reference raw data in
`hdf_datasets/`. See the parent README ("Known Limitations") for the
single-template limitation and the `datasets` reserved-name issue.

This README is only a placeholder so the folder exists at checkout; the `.hdf5`
files themselves are gitignored (several GB each) and must be obtained from NEEL.
