"""Minimal example: two array collections in one h5 + a repeating yaml section.

Purpose: show what happens when a REPEATING subsection quantity is value-linked
(m_annotations.hdf5.path) instead of inline. Expected result (nomad-lab 2.0.1):
only the LAST repeating block receives the h5 value. See
doc/UU_upload_requirements.md rule 4.

Run:  ./.pixi/envs/default/bin/python example_hdf5_repeating_link/make_example.py
Then: validate locally with
  ./.pixi/envs/nomad-test/bin/python scripts/validate_archive_locally.py \
      example_hdf5_repeating_link/example.archive.yaml --json example.validated.json
and inspect example.validated.json: runs[0].Js is empty, runs[1].Js = 42.
"""

import os

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    """Write example.h5 (two me-collections) and example.archive.yaml next to it."""
    import mammos_entity as me

    # --- the h5: same layout as the real dataset h5 files ---
    # intrinsic_properties: scalars; thermal_MC_1 / thermal_MC_2: array collections
    intrinsic = me.EntityCollection(
        description="Intrinsic magnetic properties computed with RSPt and UppASD."
    )
    intrinsic["Tc"] = me.Entity("CurieTemperature", 760.0, unit="K")
    mc1 = me.EntityCollection(description="Temperature-dependent quantities computed with UppASD")
    mc1["T"] = me.Entity("ThermodynamicTemperature", np.arange(0, 100, 10, dtype=np.float32), unit="K")
    mc1["Js"] = me.Entity("SpontaneousMagneticPolarization", np.linspace(1.0, 0.1, 10, dtype=np.float32), unit="T")
    mc2 = me.EntityCollection(description="Temperature-dependent quantities computed with UppASD (run 2)")
    mc2["T"] = me.Entity("ThermodynamicTemperature", np.arange(0, 100, 10, dtype=np.float32), unit="K")
    mc2["Js"] = me.Entity("SpontaneousMagneticPolarization", np.linspace(2.0, 0.2, 10, dtype=np.float32), unit="T")

    collection = me.EntityCollection()
    collection["intrinsic_properties"] = intrinsic
    collection["thermal_MC_1"] = mc1
    collection["thermal_MC_2"] = mc2

    h5_path = os.path.join(HERE, "example.h5")
    with h5py.File(h5_path, "w") as h5f:
        h5f.attrs["description"] = "minimal example: repeating-subsection hdf5 link"
        collection.to_hdf5(h5f, name=None)
    print("wrote", h5_path)

    # --- the yaml: repeating runs, array value-linked to thermal_MC_1/Js ---
    yaml_text = """definitions:
  name: Example for repeating hdf5 links
  sections:
    Example:
      base_sections:
        - nomad.datamodel.data.EntryData
        - nomad.datamodel.metainfo.basesections.HDF5Normalizer
      quantities:
        data_file: {type: str}
      sub_sections:
        runs:
          repeats: true
          section:
            quantities:
              name: {type: str}
              T:
                type: np.float32
                shape: ['*']
                unit: K
              Js:
                type: np.float32
                shape: ['*']
                unit: T
                m_annotations:
                  hdf5:
                    path: /thermal_MC_1/Js
data:
  m_def: Example
  data_file: example.h5
  runs:
    - name: MC_1
      T: [0, 10, 20, 30, 40, 50, 60, 70, 80, 90]
    - name: MC_2
      T: [0, 10, 20, 30, 40, 50, 60, 70, 80, 90]
"""
    yaml_path = os.path.join(HERE, "example.archive.yaml")
    with open(yaml_path, "w") as f:
        f.write(yaml_text)
    print("wrote", yaml_path)


if __name__ == "__main__":
    main()
