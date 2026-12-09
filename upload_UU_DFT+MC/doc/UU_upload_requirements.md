# UU upload to NOMAD — what we build and why (working spec)

This file is the single reference for how UU datasets are turned into NOMAD
uploads. Keep it short and factual. Change it only when we explicitly decide to.

Checked against: official upload `UU_data_2026` (`0soXVx2wRO-d2km1nWLQHA`,
2026-11-17) and test upload `UU_data_test` (`5GZQjwUORbWYBQrgKbXz1A`).

## What is inside each `<name>.h5` (checked 2026-12-05 on Al2Fe6C.h5)

- Root attributes: `H5MD_version`, `conversion_script_filename`,
  `conversion_script_version`, `description`, `mammos_entity_version`.
- `creator` group attributes: `author`, `date`, `name`, `version`.
- `intrinsic_properties/` — scalar datasets `Js`, `Ku`, `Tc`, `Ms`, each with
  `unit`, `ontology_label`, `ontology_iri`, `description` attributes; group has
  the `description` "Intrinsic magnetic properties computed with RSPt and UppASD."
- `thermal_MC_<n>/` — one group per UppASD run (`MC_1`, `MC_2`, ...), each with
  array datasets `T`, `Ms`, `Js`, `E`, `Cv`, `chi`, `U_L` (same ontology attrs);
  group `description` = "Temperature-dependent quantities computed with UppASD".
- `raw_data/` — the complete original dataset folder tree (RSPt/, UppASD/,
  structure.cif, metadata.yaml, intrinsic_properties.yaml) as plain h5 datasets.

## Words we use

- **file reference**: `data_file: <name>.h5` in the yaml's `data:` part. It only
  says which h5 file sits next to the entry in the upload.
- **value link**: a quantity in `definitions:` has `m_annotations.hdf5.path`
  (e.g. `/intrinsic_properties/Js`). The value is then NOT in `data:`; NOMAD
  reads it from the h5 when processing the entry.
- **inline**: the value is written directly in `data:`.

## Rules for every `<name>.archive.yaml` + `<name>.h5`

1. `data_file` is always set.
2. Js, Ku, Tc, Ms are always value-linked (they exist in the h5 as
   `/intrinsic_properties/...`). They are never inline.
3. Values that are not in the h5 are left out. Decision 2026-12-05: drop
   `Js_300` (it was computed by us, not stored in the h5). We only upload what
   the mammos-entity collections contain. Implemented: the runner no longer
   emits `Js_300` at all.
4. The temperature curves are FLAT value-linked quantities: one quantity
   `MC_<n>_<column>` per UppASD run and csv column (e.g. `MC_1_Js`), each with
   its own `m_annotations.hdf5.path: /thermal_MC_<n>/<column>`. Nothing is
   inline in `data:`. Decision 2026-12-05, because we tested both options with
   minimal examples (`example_hdf5_repeating_link/`):
   - repeating subsection + one shared hdf5 path: BROKEN. NOMAD fills only the
     last repeating instance (`nomad/datamodel/util.py:141`,
     `m_get_sub_section(sub_section, -1)`), so with several MC runs every block
     would show the same curve.
   - flat quantities with per-run paths: WORKS. Each `MC_<n>_<column>` gets its
     own curve from the h5 (verified locally with the real NOMAD normalizer:
     Co3Mn2Ge, 3 runs, all three `MC_*_Js` arrays filled with their own values).
   Flat also keeps a single source of truth (the h5) — no duplicated arrays in
   the yaml — and the processed archive is identical in shape for every
   dataset, so users and scripts can rely on `MC_<n>_<column>` names.
5. Grouping for display: intrinsic values are labeled by the entry description
   "Intrinsic magnetic properties computed with RSPt and UppASD"; the flat
   `MC_<n>_<column>` quantities are the temperature-dependent values (run name
   and column in the quantity name); `mammos_entities` lists ontology
   label/IRI/unit for every quantity, intrinsic and thermal.
6. `elements` is a comma-separated string ("Al, C, Fe"), never a list
   (nomad-lab 2.0.1 crashes on a list and fills nothing).
7. `name` = `UU-DFT+MC-<name>`, `short_name` = `UU-<name>`,
   `chemical_formula` from the folder name.
8. Before uploading: run local validation (`--validate`), all value-linked
   quantities must be filled. After uploading: entry must be SUCCESS and its
   archive must show the h5 values (re-PUT the yaml after the h5 so processing
   sees both).

## What changed compared to the official upload

- Official upload (2026-11-17): Js/Ku/Tc/Ms value-linked, `Js_300` inline,
  no temperature curves, no `elements`, made by this repo's runner
  (`run_convert_UU_data_to_h5_and_creat_yaml.py`), not by to-nomad.
- Now (2026-12-05): same value links for Js/Ku/Tc/Ms, `Js_300` dropped,
  `elements` added, temperature curves as flat value-linked `MC_<n>_<column>`
  quantities. Zip layout: `<name>_structure.cif` and `raw_datasets/<name>/`.

## If the value links ever break

They are set in `packages/nomad_archive_extras.py` (`H5_RESULT_ALIASES`,
`h5_results_map`) and applied in `run_convert_UU_data_to_h5_and_creat_yaml.py`
(the `data.pop(q)` branch for intrinsics, the flat `MC_<n>_<column>` block for
thermal curves). A unit test should assert: Js/Ku/Tc/Ms and every `MC_<n>_*`
quantity have `m_annotations.hdf5.path` and no inline value in `data:`.
