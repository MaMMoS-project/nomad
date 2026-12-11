"""Minimal example: read a NEEL v0.99 HDF5 dataset with h5py only.

Shows how to list the characterization techniques and wafer positions, read the
EDX composition and MOKE coercivity of one position, and load a heatmap with
its unit. Run from the upload_NEEL folder:

    python examples/read_hdf5_example.py datasets/20261211_0945/NdCeFeB_4_6.hdf5

Only requires h5py (and numpy for printing the heatmap).
"""

import sys

import h5py
import numpy as np


def main(path):
    with h5py.File(path, "r") as f:
        # Wafer-level metadata
        sample = f["sample"]
        for key in ("sample_name", "operator", "fabrication_date"):
            if key in sample:
                v = sample[key][()]
                print(f"sample/{key}: {v.decode() if isinstance(v, bytes) else v}")

        # Characterization groups live at the root, identified by HT_type
        techniques = [
            name for name in f.keys()
            if isinstance(f[name], h5py.Group)
            and f[name].attrs.get("HT_type") not in (None, "sample", "library")
        ]
        print("techniques:", techniques)

        # Positions of the EDX measurement; name is the "(x, y)" pair in mm
        positions = f["edx/positions"]
        names = [n for n in positions.keys() if not positions[n].attrs.get("ignored", False)]
        print(f"edx positions: {len(names)} (e.g. {names[:3]})")

        # Composition of one position: results/element_<el>/atom_percent
        pos = positions["(-10.0, -10.0)"]
        print("\nEDX composition at (-10.0, -10.0) [unit: %]:")
        for el in ("nd", "ce", "fe"):
            d = pos[f"results/element_{el}/atom_percent"]
            print(f"  {el}: {float(d[()]):.6f} {d.attrs.get('unit', '')}"
                  f"  (ontology: {d.attrs.get('ontology', '')})")

        # MOKE coercivity of the same position: results/coercivity/mean [A / m]
        moke_pos = f["moke/positions"]["(-10.0, -10.0)"]
        hc = moke_pos["results/coercivity/mean"]
        print(f"\nMOKE coercivity at (-10.0, -10.0): {float(hc[()]):.1f} {hc.attrs.get('unit', '')}")

        # Heatmap: 2D position-dependent distribution, unit in the attrs
        hm = f["moke/heatmaps/coercivity"]
        print(f"\nheatmap moke/heatmaps/coercivity: shape {hm.shape}, unit '{hm.attrs.get('unit', '')}'")
        print("corner values [A/m]:\n", np.array(hm[:2, :3]))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "datasets/20261211_0945/NdCeFeB_4_6.hdf5")
