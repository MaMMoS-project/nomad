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

1. **NOMAD classification fields/tags — ANSWERED 2026-12-10** (verified
   against nomad-lab 2.0.1 source in `.pixi/envs/nomad-test` + live API):
   - `data.method: 'DFT'` was **orphaned** (no `method` quantity declared →
     dropped at parse) — removed from the template.
   - `tags` is not an `EntryMetadata` field; a section-level `tags` quantity
     is mapped to `results.eln.tags` by `ElnBaseSection.normalize` and is a
     search quantity in the 2.0 Entries app (`config/defaults.yaml`). Because
     2.0.1 crashes on list-valued quantities in our section (HDF5Normalizer
     `re.match` + `apply_archive_metadata` `if not values`), `tags` is a
     **scalar comma-separated string**: `"MaMMoS, DFT, RSPt, UppASD, Monte
     Carlo, spin dynamics"`. Verified in the processed archive server-side.
   - `metadata.comment` (EditableUserMetadata) carries the MaMMoS method
     summary + grant 101135546 — verified searchable via API
     (`POST /entries/query`, flat path `comment`, 532 hits globally).
   - `metadata.references` = mammos-project.github.io + uppsala-data repo;
     `metadata.domain: dft` is valid for all UU entries (MEnum
     dft/ems/nexus); API search on `domain` works globally.
   - `entry_type` is auto-derived from the data section name — do not set it.
   - Standard `results.method.*` UI filters need a real `run` section
     (MethodNormalizer requires `archive.run`); UppASD has no standard
     schema (only `kMC`), so MC classification stays in tags/comment.
   - Remaining nuance: API `match` on `results.eln.tags` returned 0 hits for
     the new entry (possible keyword analysis/indexing lag); the field is
     in the archive and in the 2.0 search-quantity list, so the UI filter
     should work — re-check after the next index refresh.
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
