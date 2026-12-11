# UU upload to NOMAD — what we build and why (working spec)

This file is the single reference for how UU datasets are turned into NOMAD
uploads. Keep it short and factual. Change it only when we explicitly decide to.

Checked against: official upload `UU_data_2026` (`0soXVx2wRO-d2km1nWLQHA`,
2026-11-17) and test upload `UU_data_test` (`5GZQjwUORbWYBQrgKbXz1A`).

## mammos-entity / uppsala-data versioning (migrated 2026-12-09)

- pixi pins `mammos-entity = ">=0.15,<0.16"` (was `>=0.14.0,<0.15`); the env
  also resolved mammos-parser 0.2.0. mammos-entity 0.15.0 cannot be combined
  with pre-1.0.0 uppsala-data and vice versa: 0.14.0 cannot read the new
  files, so bump the pin and pull the data in the same step.
- uppsala-data 1.0.0 (github tag `1.0.0`): same `dataset-schema.yaml`, 37
  datasets (31 previous + Fe12V4N2, Fe4ReW, Mn2CrB4, Mn2CrMoB4, Mn3Sn2Sb,
  YAlFe3B), `metadata.yaml` now `mammos_parser_version: 0.2.0`.
- File formats: yaml v2 -> v3 (`ontology_label`->`label`,
  `ontology_iri`->`iri`, new `ontology` key); csv v3 -> v4 (all metadata rows
  `#`-commented, extra ontology-IRI row; row order label, description,
  ontology IRI, entity IRI, unit; short-name row and data stay plain).
  Entity IRIs of magnetic-materials entities now carry a `MagMO_` hash
  prefix. Values in the 1.0.0 files are rounded (e.g. Js 1.777 vs
  1.7770862...).
- Our parsers accept both versions: `read_thermal_csv` detects
  `# mammos csv v4`, `read_intrinsic_properties` reads `label`/`iri` with
  fallback to `ontology_label`/`ontology_iri`.
- h5 layout is UNCHANGED by 0.15.0: groups `/intrinsic_properties`,
  `/thermal_MC_<n>`, datasets `Js` etc. (verified by writing a collection with
  0.15.0). Only the h5 ATTRIBUTE keys changed (`label`/`iri`/`ontology`);
  NOMAD only reads dataset paths, so value links keep working.
- `me.Js`/`me.Ku` convenience classes are gone in 0.15.0; use
  `me.Entity("SpontaneousMagneticPolarization", value, "T")` (Entity attrs
  `ontology_label`/`ontology_iri` unchanged). Fixed in
  `records_for_computed` (old-layout path only).

## What is inside each `<name>.h5` (checked 2026-12-05 on Al2Fe6C.h5)

- Root attributes: `H5MD_version`, `conversion_script_filename`,
  `conversion_script_version`, `description`, `mammos_entity_version`.
- `creator` group attributes: `author`, `date`, `name`, `version`.
- `intrinsic_properties/` — scalar datasets `Js`, `Ku`, `Tc`, `Ms`, each with
  `unit` + ontology attributes (`ontology_label`/`ontology_iri` with
  mammos-entity 0.14, `label`/`iri`/`ontology` with 0.15); group has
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
4. Value links only work per unique sub-section instance: NOMAD resolves a
   sub-section path with `m_get_sub_section(sub_section, -1)`
   (`nomad/datamodel/util.py:141`), so a REPEATING sub-section with an hdf5
   path gets only its LAST instance filled (tested 2026-12-05 with the minimal
   example in `example_hdf5_repeating_link/`). Therefore all value-linked
   groups are NON-REPEATING sub-sections:
   - `intrinsic_properties` (repeats: false) holds Js, Ku, Tc, Ms, each with
     `m_annotations.hdf5.path: /intrinsic_properties/<Q>`.
   - one `thermal_MC_<n>` sub-section (repeats: false) per UppASD run
     (`MC_1`, `MC_2`, ...; template pre-declares MC_1..3, the runner adds more
     slots dynamically), each column quantity with its own path
     `/thermal_MC_<n>/<column>`. Nothing is inline in `data:` — the h5 stays
     the single source of truth. Verified locally with the real NOMAD
     normalizer: Co3Mn2Ge, 3 runs, all three `thermal_MC_*` cards filled with
     their own curves (2026-12-09).
5. Grouping for display is exactly these sub-sections: the Data tab shows one
   card for `intrinsic_properties` and one per `thermal_MC_<n>`; the entry
   description labels the intrinsics ("Intrinsic magnetic properties computed
   with RSPt and UppASD"); `mammos_entities` lists ontology label/IRI/unit for
   every quantity (intrinsic and thermal, named `MC_<n>_<column>`).
6. Plots (working, verified 2026-12-10 locally and server-side in UU_data_test):
   the TOP-LEVEL section carries the `PlotSection` base section listed BEFORE
   `HDF5Normalizer`, plus ONE `plotly_express` annotation PER VARIABLE per MC
   run — one figure per column, never all columns in one figure, because a
   shared y-axis would mislabel every trace except one (e.g. an Ms curve under
   a "Js (T)" legend). Each annotation: method "line", x `#thermal_MC_<n>/T`,
   y `#thermal_MC_<n>/<col>`, title `MC_<n> — <col> vs T`, xaxis "T (K)",
   yaxis "<col> (<unit>)", `open: true` only on the first figure of a run; the
   `data:` part instantiates each `thermal_MC_<n>: {}` as in the to-nomad
   advanced_curves example). Ordering is essential: `PlotSection.normalize`
   must run after the h5 fill — within one section the base-class chain runs
   via super() and the fill happens at the END of HDF5Normalizer.normalize, so
   PlotSection before HDF5Normalizer in base_sections gives figures with real
   data; a PlotSection on a SUB-section always runs before the parent fill
   (children normalize first) and yields empty traces. Server-side result for
   Co3Mn2Ge (upload 5GZQjwUORbWYBQrgKbXz1A): 18 figures = 3 runs x 6 variables,
   1 trace each, 17 real data points each, per-variable y-axis labels. For
   plots inside the raw h5 (H5view) see example_nexus/ (per-column NXdata
   groups).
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
- Now (2026-12-09): same value links, but grouped for display — intrinsics in
  a non-repeating `intrinsic_properties` sub-section, temperature curves in
  non-repeating `thermal_MC_<n>` sub-sections (repeating sub-sections cannot
  be value-linked: only the last instance is filled). `Js_300` dropped,
  `elements` added. Zip layout: `<name>_structure.cif` and `raw_datasets/<name>/`.

## If the value links ever break

They are set in `packages/nomad_archive_extras.py` (`H5_RESULT_ALIASES`,
`h5_results_map`) and applied in `run_convert_UU_data_to_h5_and_creat_yaml.py`
(intrinsics into the `intrinsic_properties` sub-section, thermal curves into
the `thermal_MC_<n>` sub-sections). A unit test should assert: Js/Ku/Tc/Ms and
every `thermal_MC_<n>` column quantity have `m_annotations.hdf5.path` and no
inline value in `data:`.
