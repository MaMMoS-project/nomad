# Dataset notes: NdCeFeB_4_6 — prior_20261211 (old version)

Human notes about this dataset version. NOT the upload README — a README.md in
this folder would be uploaded to NOMAD together with the data; this file is only
for us. See `datasets/20261211_0945_local_notes.md` for the differences to the new version.

## Files
- `NdCeFeB_4_6.hdf5` — 4.9 GB on disk, ~9.2 GB logical (uncompressed content)
- `NdCeFeB_4_6.csv` — small companion csv
- File mtime: 2025-07-28. HDF5 writer versions: root 0.1, measurement groups 0.9

## Internal names / layout
- Root attr `HT_type='dataset'`; measurement groups carry prefixed CamelCase names:
  `NdCeFeB_3_9_EDX`, `NdCeFeB_4_6_ESRF`, `NdCeFeB_4_6_MOKE`, `NdCeFeB_4_8_PROFIL`, plus
  `sample` and an empty `samples` group. Groups are identified by their `HT_type`
  attribute (edx / xrd_wafer / moke / profil), not by name.
- Position groups sit directly under each measurement group, named like
  `(-10.0,-10.0)` (no space). EDX: 289 positions (full 17x17 wafer incl. the
  +/-40 mm edge ring). MOKE: 225 positions.
- Per-position: `instrument/`, `measurement/`, `results/`. Elements are groups
  `Element Nd` etc. with `Element` (atomic number) and `AtomPercent`/`MassPercent`
  datasets. Coercivity at `results/coercivity_m0/mean` (unit attr `units`).
- XRD 2D images are gzip-compressed (249 datasets); this group is the bulk of the
  file (9.03 GB logical). No heatmaps, no `HTClass`/`ontology`/`iri` attributes.
