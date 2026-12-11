# Draft email to Pierre (NEEL) — to be sent by the user, not by the AI

Subject: MaMMoS NEEL upload on NOMAD (MaMMoS_NEEL_final_dataset_2026) — questions about the new NdCeFeB_4_6.hdf5 (v0.99) and what we still need from you

Dear Pierre (cc William),

Now I am further preparing the NEEL dataset upload, and the current status is as follows:

I updated the files in the project called MaMMoS_NEEL_final_dataset_2026 with upload ID _6xvsS7rRPWIqZETGEAtuQ which i had already shared with you on nomad-lab.eu.

The new export NdCeFeB_4_6.hdf5 (keeper deliverables/D3.4, writer 0.99, 2.8 GB) is uploaded in the raw folder hdf_datasets/ — it can be opened and browsed there with the H5view previewer. Just for clarification: this file is now the 'large' version, right?

From the .hdf file we generated one NOMAD entry (.archive.yaml) per wafer position — 249 entries (249 EDX positions, 225 with MOKE) — using the metadata stored in the file (`sample_name` and the full wafer text in `sample/description` as the entry description). We understand both NdCeFeB_4_6 exports are the same wafer, the new one correcting issues of the old: EDX values are bit-identical at all 249 common positions, MOKE coercivity was recomputed (differs by up to ~5%), and the +/-40 mm edge positions are no longer included. Please confirm that the new sample metadata (operator = William Rigaut, fabrication_date = 17/11/2025) is correct. (Side note: in the old file the EDX group is named `NdCeFeB_3_9_EDX`.)

What we would like you (or William) to check:

- Chemical composition: EDX quantifies Nd, Ce, Fe (B cannot be measured), and the new file additionally lists C, O, Si, Ta as `element_*` results. We publish the recalculated (Nd,Ce)2Fe14B composition (Fe/B = 14, measured Nd:Ce:Fe ratio kept), using the same method as in the 2025 MaMMoS initial upload (NdCeFeB_2-5 wafer). Is this the intended published composition, or should C/O/Si/Ta be included in the formula calculation?
- Descriptions: is the `sample/description` text (Ta/NdCeFeB/Ta trilayer, sputtering/annealing parameters, contacts, MaMMoS acknowledgement) sufficient and correct as the NOMAD entry description? Anything to add or remove?
- Positions: the new export has 249 EDX positions instead of 289 — the outer +/-40 mm edge ring is absent (not flagged `ignored`). Were those edge positions deliberately removed? And are `ignored=True` flags ever used in the new format, or are flawed points removed entirely? (not all .yaml files were uploaded yet, due to time constraints, but will come)
- Format doc: your `dataset_structure.md` says characterization groups live under `measurement/` with attribute `HT_class`; the actual file has them at the root (`edx`, `moke`, `esrf`, `profil`) with attribute `HTClass` (capital C), and `xrd_wafer` vs `xrdwafer` is used inconsistently. Which is canonical for v0.99?

What we still need from you:

- There was an update of mammos-entity lately; if possible, please update and re-run the export.
- Lite file: do we still need a light/smaller version of the hdf5 for this upload (for faster H5view browsing), and will it keep the heatmaps/? Or is the full 2.8 GB file fine as is?
- Libraries: which library should we point dataset users to for reading the v0.99 files — ht-data-parser, or an updated Advanced_Data_Visualization (`neel_data_vis`) / DaHU? Do they support the v0.99 root-level layout and the `HTClass`/`ontology`/`iri` attributes? Please send the links we should list in the upload README.

Thank you in advance,
Best regards
