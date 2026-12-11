"""Minimal NeXus example: does NOMAD's H5view plot NXdata groups from an h5?

Writes example_nexus.h5 (thermal_MC_1/thermal_MC_2 groups marked as NXdata:
NX_class="NXdata", signal="Js", axes=["T"], auxiliary_signals=[...]) and a
matching example_nexus.archive.yaml (non-repeating thermal_MC_<n> sub-sections,
value-linked) next to it.

Run:  ./.pixi/envs/default/bin/python example_nexus/make_example_nexus.py
Validate locally:
  ./.pixi/envs/nomad-test/bin/python scripts/validate_archive_locally.py \
      example_nexus/example_nexus.archive.yaml --json example_nexus/example_nexus.validated.json
Upload both files to a NOMAD test upload and open the entry's raw h5 in H5view.
"""

import os

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    """Write example_nexus.h5 (NXdata-marked thermal groups) + example_nexus.archive.yaml."""
    import mammos_entity as me

    intrinsic = me.EntityCollection(
        description="Intrinsic magnetic properties computed with RSPt and UppASD."
    )
    intrinsic["Tc"] = me.Entity("CurieTemperature", 760.0, unit="K")

    cols = ["T", "Ms", "Js", "E", "Cv", "chi", "U_L"]
    t = np.arange(0, 100, 10, dtype=np.float32)
    runs = {}
    for n, js0 in [(1, 1.0), (2, 2.0)]:
        mc = me.EntityCollection(
            description="Temperature-dependent quantities computed with UppASD"
        )
        mc["T"] = me.Entity("ThermodynamicTemperature", t, unit="K")
        mc["Ms"] = me.Entity("SpontaneousMagnetization", np.linspace(900, 100, 10, dtype=np.float32) * n, unit="kA/m")
        mc["Js"] = me.Entity("SpontaneousMagneticPolarization", np.linspace(js0, js0 / 10, 10, dtype=np.float32), unit="T")
        mc["E"] = me.Entity("HelmholtzEnergy", -np.linspace(0.8, 0.2, 10, dtype=np.float32), unit="eV")
        mc["Cv"] = me.Entity("IsochoricHeatCapacity", np.full(10, 0.0005, dtype=np.float32), unit="eV/K")
        mc["chi"] = me.Entity("MagneticSusceptibility", np.linspace(0.001, 0.02, 10, dtype=np.float32))
        mc["U_L"] = me.Entity("BinderCumulant", np.linspace(0.66, 0.44, 10, dtype=np.float32))
        runs[f"thermal_MC_{n}"] = mc

    collection = me.EntityCollection()
    collection["intrinsic_properties"] = intrinsic
    for name, mc in runs.items():
        collection[name] = mc

    h5_path = os.path.join(HERE, "example_nexus.h5")
    with h5py.File(h5_path, "w") as h5f:
        h5f.attrs["description"] = "minimal example: per-column NXdata groups for H5view plots"
        collection.to_hdf5(h5f, name=None)
        # NeXus marking, added after mammos to_hdf5 (which writes plain groups):
        # - the run group itself stays a PLAIN group (no plot at file root / on the group)
        # - each column gets its own NXdata sub-group 'plot_<col>' with soft links to
        #   the datasets, so clicking plot_Ms shows ONLY Ms vs T
        # - datasets also carry a NeXus-style 'units' attr (mammos writes 'unit')
        for name in runs:
            g = h5f[name]
            for col in cols:
                if col in g and "unit" in g[col].attrs:
                    g[col].attrs["units"] = g[col].attrs["unit"]
                if col == "T":
                    continue
                pg = g.create_group(f"plot_{col}")
                pg.attrs["NX_class"] = "NXdata"
                pg.attrs["signal"] = col
                pg.attrs["axes"] = np.array(["T"], dtype=h5py.string_dtype())
                h5f[f"{name}/plot_{col}/{col}"] = h5py.SoftLink(f"/{name}/{col}")
                h5f[f"{name}/plot_{col}/T"] = h5py.SoftLink(f"/{name}/T")
    print("wrote", h5_path)

    yaml_text = """definitions:
  name: Example for NXdata in h5 (H5view plots)
  sections:
    ExampleNexus:
      base_sections:
        - nomad.datamodel.data.EntryData
        - nomad.datamodel.metainfo.basesections.HDF5Normalizer
      quantities:
        data_file: {type: str}
      sub_sections:
        intrinsic_properties:
          repeats: false
          section:
            quantities:
              Tc:
                type: np.float32
                unit: K
                m_annotations: {hdf5: {path: /intrinsic_properties/Tc}}
        thermal_MC_1:
          repeats: false
          section:
            quantities:
              T: {type: np.float32, shape: ['*'], unit: K, m_annotations: {hdf5: {path: /thermal_MC_1/T}}}
              Js: {type: np.float32, shape: ['*'], unit: T, m_annotations: {hdf5: {path: /thermal_MC_1/Js}}}
        thermal_MC_2:
          repeats: false
          section:
            quantities:
              T: {type: np.float32, shape: ['*'], unit: K, m_annotations: {hdf5: {path: /thermal_MC_2/T}}}
              Js: {type: np.float32, shape: ['*'], unit: T, m_annotations: {hdf5: {path: /thermal_MC_2/Js}}}
data:
  m_def: ExampleNexus
  data_file: example_nexus.h5
"""
    yaml_path = os.path.join(HERE, "example_nexus.archive.yaml")
    with open(yaml_path, "w") as f:
        f.write(yaml_text)
    print("wrote", yaml_path)


if __name__ == "__main__":
    main()
