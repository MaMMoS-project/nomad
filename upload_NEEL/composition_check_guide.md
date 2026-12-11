# How the chemical composition in the YAML files is computed — and how to check it by hand

## Why a recalculation is needed at all

EDX cannot quantify boron (B is too light for the EDX detector). The raw EDX
`atom_percent` values therefore only cover Nd, Ce, Fe (plus small amounts of
substrate/contamination elements such as C, O, Si, Ta). The magnetic main phase
of these wafers is the 2-14-1 phase `(Nd,Ce)2Fe14B`, so the script assumes:

- all measured Fe sits in the 2-14-1 phase (Fe : B = 14 : 1 in that phase),
- the measured Nd/Ce ratio carries over unchanged.

From the normalized EDX fractions `f_Nd`, `f_Ce`, `f_Fe = 1 - f_Nd - f_Ce` it computes

```
a = 14 * f_Nd / f_Fe        (Nd coefficient)
b = 14 * f_Ce / f_Fe        (Ce coefficient)
c = 14                      (Fe coefficient, fixed)
```

and then the atomic fractions *including* boron for the formula `Nd_a Ce_b Fe14 B`:

```
x_Nd = a / (a + b + 14 + 1)
x_Ce = b / (a + b + 14 + 1)
x_Fe = 14 / (a + b + 14 + 1)
x_B  = 1  / (a + b + 14 + 1)
```

These four values are what the YAML files list under `elemental_composition`
(the B entry is marked `# Added from computed formula Nd_aCe_bFe_14B`, the
others `# Recalculated from formula Nd_aCe_bFe_14B`).

The gate that triggers this is in `check_for_nd_ce_fe_only()`: it requires Fe
plus at least one of Nd/Ce to be present. Any other measured elements
(C/O/Si/Ta from the substrate or contamination) are ignored for the 2-14-1
recalculation — they do not enter the formula. If you additionally want only
Nd/Ce/Fe/B listed in the YAML, run the converter with
`--drop-substrate-elements` (default: off).

## Reference values (from the original 2025 NOMAD upload)

The first upload of this wafer (6/29/2025, NOMAD entry
`zlVvJhk1XNdxNPIm8_XJ7TZeZNsF`, upload `cnvBsYuvR6a1A9N7Y1xMyA`, MaMMoS initial
dataset) used the same math. Its published composition is:

| element | atomic_fraction |
|---------|-----------------|
| Ce      | 0.047621        |
| Fe      | 0.817631        |
| Nd      | 0.076346        |
| B       | 0.058402        |

(Fe/B = 14.0; Nd+Ce : Fe : B = 2 : 14 : 1 for the 2-14-1 phase.)

## Step-by-step manual check for any wafer position

1. Pick a position, e.g. `x=-10 mm, y=-10 mm` → YAML file
   `NdCeFeB_4_6_EDX_MOKE_xpos=neg10_0_ypos=neg10_0.archive.yaml`.
2. Read the raw EDX values for that position from the HDF5 file
   (positions live under `measurement/edx/positions/...` in the v0.99 file;
   each position group has `element_<el>/atom_percent` datasets):

   ```python
   import h5py
   with h5py.File("datasets/20261211_0945/NdCeFeB_4_6.hdf5", "r") as f:
       pos = f["measurement/edx/positions/neg10_0_neg10_0"]  # group name = coords
       nd = pos["element_nd/atom_percent"][()]
       ce = pos["element_ce/atom_percent"][()]
       fe = pos["element_fe/atom_percent"][()]
   ```

   (List the available position groups with
   `list(f["measurement/edx/positions"].keys())` if the name differs.)
3. Normalize: `f_Nd = nd/(nd+ce+fe)`, `f_Ce = ce/(nd+ce+fe)`,
   `f_Fe = fe/(nd+ce+fe)` — note the denominator uses only Nd+Ce+Fe,
   i.e. substrate elements are excluded here, too.
4. Compute `a`, `b` as above and the four expected fractions including B.
5. Open the YAML file for the same position and compare its
   `elemental_composition` entries (6 decimal places) with your hand-computed
   values. They should match to ~1e-6.
6. Sanity check of the phase: `x_Fe / x_B` must equal 14, and
   `(x_Nd + x_Ce) / x_B` must equal 2 — if not, the recalculation did not run
   for that position (check the console output for
   "Using recalculated atomic fractions including B").

## What was verified for the current datasets

- `datasets/prior_20261211/NdCeFeB_4_6.hdf5` (old format): the converter output
  is byte-identical to the previously generated/backup YAML schemas
  (289 files, 0 differences), i.e. no behavior change for old files.
- `datasets/20261211_0945/NdCeFeB_4_6.hdf5` (new v0.99 format): 249 YAML files;
  at position (0, 0) the composition is Ce 0.053017 / Fe 0.803759 /
  Nd 0.085813 / B 0.057411, and at (-10, -10) Ce 0.046953 / Fe 0.799482 /
  Nd 0.096458 / B 0.057106 — consistent with the 2-14-1 reference values above
  (the wafer is compositionally graded, so small position-to-position
  differences are expected).
