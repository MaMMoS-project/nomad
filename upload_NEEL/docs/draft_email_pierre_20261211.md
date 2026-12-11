# Draft email to Pierre (NEEL) — to be sent by the user, not by the AI

Subject: MaMMoS NEEL upload on NOMAD (MaMMoS_NEEL_final_dataset_2026) — questions about the new NdCeFeB_4_6.hdf5 (v0.99) and what we still need from you

Dear Pierre (cc William),

we are preparing the NEEL dataset upload on NOMAD. Current status:

- Project **MaMMoS_NEEL_final_dataset_2026**, upload ID `_6xvsS7rRPWIqZETGEAtuQ` on nomad-lab.eu.
- The new export **`NdCeFeB_4_6.hdf5`** (keeper deliverables/D3.4, 2026-12-11 09:45, writer 0.99, 2.8 GB) is uploaded in the raw folder `hdf_datasets/` — good news confirmed: it can be opened and browsed there with the H5view previewer.
- From it we generated one NOMAD entry (`.archive.yaml`) per wafer position — 249 EDX/MOKE positions — using the sample metadata stored in the file (`sample_name`, `operator`, `fabrication_date`, and the full wafer text in `sample/description`, which we now use as the entry description).
- For reference: the earlier version of this wafer is the MaMMoS initial dataset (NOMAD entry `zlVvJhk1XNdxNPIm8_XJ7TZeZNsF`, upload `cnvBsYuvR6a1A9N7Y1xMyA`, 29 June 2025).

**What we would like you (or William) to check:**

1. **Chemical composition:** EDX quantifies Nd, Ce, Fe (B cannot be measured), and the new file additionally lists C, O, Si, Ta as `element_*` results. We publish the recalculated (Nd,Ce)2Fe14B composition (all Fe assigned to the 2-14-1 phase, Fe/B = 14, measured Nd:Ce:Fe ratio kept), exactly as in the 2025 initial upload — the values at identical positions match. **Is this the intended published composition, or should C/O/Si/Ta be included in the formula calculation?**
2. **Descriptions:** is the `sample/description` text (Ta/NdCeFeB/Ta trilayer, sputtering/annealing parameters, contacts, MaMMoS acknowledgement) sufficient and correct as the NOMAD entry description? Anything to add or remove?
3. **Positions:** the new export has **249 EDX positions instead of 289** — the outer +/-40 mm edge ring is absent (not flagged `ignored`). Were those edge positions deliberately removed? And are `ignored=True` flags ever used in the new format, or are flawed points removed entirely?
4. **Same wafer:** both NdCeFeB_4_6 files carry identical EDX/MOKE values at the same positions; the new one adds the sample metadata. Can you confirm both files are the same wafer and that this metadata (sample_name = NdCeFeB_4_6, operator = William Rigaut, fabrication_date = 17/11/2025) is correct?
5. **XRD size:** the esrf data shrank from ~9.0 to ~2.3 GB logical. Fewer shots, lower resolution, or only selected images?
6. **Format doc:** your `dataset_structure.md` says characterization groups live under `measurement/` with attribute `HT_class`; the actual file has them at the root (`edx`, `moke`, `esrf`, `profil`) with attribute `HTClass` (capital C), and `xrd_wafer` vs `xrdwafer` is used inconsistently. Which is canonical for v0.99?

**What we still need from you:**

7. **Lite file:** do we still need a light/smaller version of the hdf5 for this upload (for faster H5view browsing), and will it keep the `heatmaps/`? Or is the full 2.8 GB file fine as is?
8. **Libraries:** which library should we point dataset users to for reading the v0.99 files — ht-data-parser, or an updated Advanced_Data_Visualization (`neel_data_vis`) / DaHU? Do they support the v0.99 root-level layout and the `HTClass`/`ontology`/`iri` attributes? Please send the links we should list in the upload README.

One NOMAD-side note (no action needed from you, posting to their Discord separately): a raw folder named exactly `datasets` is rejected with "Limiting result depth is not supported in DatasetReader @ datasets", hence we use `hdf_datasets/`.

Thanks a lot for your help — happy to jump on a call if easier.

Best regards
