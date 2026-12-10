# Open questions & findings — UU uploads to NOMAD (status 2026-12-10)

Prepared for hand-off: another AI (or a person) should research the questions
in §2 and report back; §1 lists findings already verified so they are not
re-derived.

## 1. Verified findings (do not re-investigate)

- mammos-entity 0.15.0 + uppsala-data 1.0.0 work end-to-end: parsers accept
  yaml v2/v3 and csv v3/v4; h5 group/dataset names are unchanged, so all
  `m_annotations.hdf5.path` value links keep working. 0.14.0 cannot read the
  1.0.0 files. All 37 datasets upload to the test upload
  (`5GZQjwUORbWYBQrgKbXz1A`) with 38/38 entries SUCCESS.
- Plots: one `plotly_express` figure per variable per `thermal_MC_<n>` run,
  declared on the TOP-level section with `PlotSection` listed BEFORE
  `HDF5Normalizer` in `base_sections` (ordering is essential; sub-section
  PlotSections normalize before the h5 fill and yield empty traces).
- `<name>_structure.cif` is uploaded as a raw file next to h5/yaml by both
  upload scripts (and is inside the zip).
- The repeating `MetainfoNormalizer` warning "The truth value of an array with
  more than one element is ambiguous" is a cosmetic nomad-lab 2.0.1 bug in
  `nomad/datamodel/metainfo/plot.py::resolve_plot_references`
  (`if resolved_value` on an array). Harmless: the value is still used and
  figures contain real data. One warning per array-valued `#` plot reference.
  Upstream fix: `is not None` / `len()` guard. Candidate for a NOMAD
  GitHub issue / Discord post.
- Backend ingress `https://nomad-lab.eu/backend/api/v1` can 504/drop large
  PUT bodies while still storing them; the uploader verifies by server-side
  size, not HTTP status, and retries (PUT is idempotent).

## 2. Questions to research (with needed answers)

1. **NOMAD classification fields/tags.** NOMAD (nomad-lab.eu) uses fields
   like `method`/`tags` to classify entries. We currently only set
   `method: 'DFT'`. What other standard fields exist in nomad-lab 2.0
   (`EntryMetadata`: e.g. `entry_type`, `domain`, `tags`, `comment`,
   `references`, `contributors`...) that fit simulation data, and which does
   the 2.0 UI actually display/filter on? Needed answer: a minimal set of
   yaml fields we should add to `UU_template.archive.yaml` + example values.
   Domain-expert input already collected (put into the fields if a mapping
   exists): program names RSPt (DFT, atom-centered orbitals, full
   all-electron, scalar-relativistic; XC: GGA_X_PBE + GGA_C_PBE for most
   datasets, LDA_X + LDA_C_PW for some) and UppASD (Monte Carlo
   spin dynamics).
2. **CIF on the entry overview page.** With `--cif auto` the runner embeds
   an inline `run` section (parsed with ASE) + `metadata.domain: dft` and
   omits `chemical_formula`/`elements` (otherwise ResultsNormalizer fails
   with "elements is already defined"). A single-dataset test upload of
   Co3Mn2Ge with the cif embedded is running on the test upload — check the
   entry's overview for a 3-D structure preview and for errors/warnings.
   Needed answer: does the 2.0 UI render the structure, and are there any
   errors (vs only the known cosmetic warnings)? If it works, decide whether
   to switch the default to `--cif auto` for all datasets (reversible).
3. **`.cif` referenced from the yaml schema** (instead of embedded): the
   `Nomad_cif demo_xVP6STRzQ-aYY1sSr-2cLg` example pattern. Known to be
   unreliable on nomad-lab 2.0. Needed answer: is there a working
   quantity/annotation (e.g. a file quantity + structure viewer component)
   on 2.0.1 that shows an uploaded `.cif` without embedding? If yes, prefer
   it (smaller archives); if no, keep the embedded run section.
4. **NeXus NXdata in the h5 for H5view plots** (`example_nexus/` pattern:
   per-column NXdata sub-groups). Needed answer: does H5view in the current
   2.0 UI render NXdata at group level as expected, and is there any NOMAD
   guidance on NXdata vs PlotSection for curve display?
5. **Upload flakiness report.** Needed answer: is the observed
   504-after-stored / truncated-PUT behavior on the backend ingress a known
   issue with a status page or recommended retry policy we should cite in
   the deliverable report?

## 3. Parked / not now

- Official upload `UU_data_2026` (`0soXVx2wRO-d2km1nWLQHA`) — untouched;
  needs explicit approval + partner review first.
- mammos-parser 0.2.0 for generating derived files of NEW datasets
  (per Martin Lang) — we only consume uppsala-data, so not needed here.
