# NEEL dataset upload on NOMAD — MaMMoS

This README is uploaded to the raw root of the NOMAD project, where the NOMAD 2.0
interface shows it in the upload overview.

This upload contains high-throughput experimental data on compositionally
graded hard-magnet films, produced at **CNRS Institut Néel** (Micro et
Nanomagnétisme team) within the EU Horizon Europe project **MaMMoS**
(grant agreement No 101135546, https://mammos-project.github.io/).

Disclaimer: Funded by the European Union. Views and opinions expressed are
however those of the author(s) only and do not necessarily reflect those of
the European Union or the European Health and Digital Executive Agency
(HADEA). Neither the European Union nor the granting authority can be held
responsible for them.

## Contacts (CNRS Institut Néel)

- Pierre Le Berre <pierre.le-berre@neel.cnrs.fr>
- William Rigaut <william.rigaut@neel.cnrs.fr>
- Nora Dempsey <nora.dempsey@neel.cnrs.fr>
- Thibaut Devillers <thibaut.devillers@neel.cnrs.fr>

Team page: https://neel.cnrs.fr/en/equipes-poles-et-services/micro-et-nanomagnetisme-mnm

## Files in this upload

- `hdf_datasets/<name>.hdf5` — the original HDF5 dataset (writer version 0.99).
  It can be browsed directly in NOMAD with the H5view previewer.
  Note: never name a raw folder exactly `datasets` — that name is reserved by
  the NOMAD graph API and fails with "Limiting result depth is not supported in
  DatasetReader @ datasets"; we use `hdf_datasets/` instead.
- `<name>_EDX_MOKE_xpos=..._ypos=....archive.yaml` (one per wafer position, at
  the raw root) — the NOMAD entry for that position: wafer coordinates,
  elemental composition, and MOKE coercivity.
- `README.md` — this file (general, identical for all NEEL uploads).
- `packages/` — the conversion code that generated the YAML entries
  (`src/run_convert_NEEL_data_from_hdf5_and_create_schemas.py`).
- `examples/read_hdf5_example.py` — minimal h5py-only example showing how to
  read positions, compositions, coercivity and heatmaps from the HDF5 files.

## Where to find what inside the .hdf5 (v0.99 layout)

- Root attribute `HT_type='library'`; one group per characterization
  technique at the root, identified by its `HT_type` attribute:
  `edx`, `moke`, `esrf` (XRD), `profil`, plus the `sample` group.
- `sample/` — wafer metadata as datasets: `sample_name`, `operator`,
  `fabrication_date`, and `description` (full wafer description, used as the
  NOMAD entry description); plus `layer_1..n` (element/thickness/power/
  distance/time/type) and `anneal/`.
- `<technique>/positions/"(x, y)"/` — one group per measured wafer position
  (name is the `"(x, y)"` coordinate pair in mm). Each position has an
  `ignored` bool attribute (flawed points). Inside a position:
  - `instrument/` — x_pos, y_pos, index (traceability)
  - `measurement/` — raw 1D traces; datasets carry `HTClass` (`HTaxis`/
    `HTsignal`), `unit`, `ontology` and `iri` attributes
  - `results/` — treated data; main scalars are tagged `HTClass='HTresult'`
    (e.g. `element_nd/atom_percent` with ontology `LocalAtomPercent`,
    unit `%`; `coercivity/mean` with ontology `CoercivityHcExternal`, unit
    `A / m`)
- `<technique>/heatmaps/` — 2D (17x17) array per main result showing the
  position-dependent distribution (e.g. `moke/heatmaps/coercivity`, unit
  attr `A / m`; `edx/heatmaps/element_nd.atom_percent`, unit `%`). Note: the
  H5view first render does not show the units — use "Inspect" to see them.
- `<technique>/additional_scans/` — scans that are not main wafer positions
  (alignment, calibration, ...).
- `dataset_structure.md` next to the HDF5 — the format description from NEEL
  (deliverable D3.4).

## Chemical composition in the YAML entries

EDX cannot quantify boron, so the published `elemental_composition` is the
recalculated (Nd,Ce)2Fe14B composition (all Fe assigned to the 2-14-1 phase,
Fe/B = 14, measured Nd:Ce:Fe ratio kept), using the same method as the MaMMoS
initial dataset (NdCeFeB_2-5 wafer, 2025-06-29).

## Related NOMAD datasets

- MaMMoS initial dataset (NdCeFeB_2-5 wafer, 2025-06-29): entry
  `zlVvJhk1XNdxNPIm8_XJ7TZeZNsF`, upload `cnvBsYuvR6a1A9N7Y1xMyA`
- SmFeV film: doi:10.17172/nomad.8wfe-0shj

## Libraries to read the HDF5 files

- **DaHU** — the only app confirmed to support the v0.99 format of this upload
  (root-level snakecase groups, ontology/iri attributes):
  https://github.com/Combinatorials-Neel/DaHU
  (note: the v0.99-compatible DaHU version reaches its main branch by 2026-01-04;
  mirror: https://github.com/MaMMoS-project/DaHU)
- ht-data-parser — parser/writer with the MaMMoS ontology (older layouts):
  https://github.com/MaMMoS-project/ht-data-parser
- Advanced_Data_Visualization (`neel_data_vis.readers.read_hdf5`) — reader
  library + demo notebook: https://github.com/MaMMoS-project/Advanced_Data_Visualization

A dependency-free alternative is `examples/read_hdf5_example.py` (h5py only).
The full HDF5 file is browsable directly in the NOMAD H5view previewer; no
separate "lite" file is provided (decision confirmed with NEEL, 2026-12-17).

