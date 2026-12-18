import h5py
import os
import re
import zipfile
import argparse
from datetime import datetime

"""
NEEL Data Processing Script for NOMAD Schema Generation

VERSION SUPPORT (confirmed with NEEL, 2026-12-17): works with both old and v0.99
files. First-level groups are detected via the 'HT_type' attribute, falling back
to key-name matching for old files without it (see get_ht_type/find_groups), so
both root-level v0.99 groups (edx, moke, esrf, profil, xrd_wafer — snakecase) and
old flat layouts are handled. The class attribute ('HT_class' in the next export,
'HTClass' in the current NdCeFeB_4_6 file) is metadata only — this script never
requires it for parsing.

DIRECTORY STRUCTURE:
This script expects and creates the following directory structure:

    project_root/
    ├── run_convert_NEEL_data_from_hdf5_and_create_schemas.py  (this script)
    ├── NEEL_template.archive.yaml.tmp                             (template file)
    ├── datasets/                                              (INPUT: place original .hdf5 files here)
    │   ├── NdCeFeB_2-5.hdf5                                   (example dataset from NEEL)
    │   ├── NdFeB.hdf5                                         (example dataset from NEEL)
    │   └── ...                                                (other .hdf5 files)
    ├── generated_schemas/                                      (OUTPUT: generated YAML schemas)
    │   ├── NdCeFeB_2-5_EDX_MOKE_xpos=0_0_ypos=0_0.archive.yaml
    │   ├── NdCeFeB_2-5_EDX_MOKE_xpos=0_0_ypos=10_0.archive.yaml
    │   └── ...                                                (one YAML per sample position)
    └── uploads/                                               (OUTPUT: optional zip files for NOMAD upload)
        ├── NdCeFeB_2-5_20250627_143022.zip                   (contains .hdf5 + .yaml files)
        └── ...                                                (timestamped zip files)

WORKFLOW:
1. Place original HDF5 datasets from NEEL into the 'datasets/' subfolder
2. Run this script: python run_convert_NEEL_data_from_hdf5_and_create_schemas.py
3. Generated YAML schemas for NOMAD entries will be created in 'generated_schemas/'
4. Optionally (if create_zip=True), zip files containing all data will be created in 'uploads/'

IMPORTANT NOTES:
- Original datasets from NEEL MUST be placed in a subfolder called 'datasets/'
- The generated YAML schemas can be found under 'generated_schemas/' after running the script
- ZIP files for NOMAD upload are created in 'uploads/' only when create_zip=True
- ZIP files can become very large, especially if the original HDF5 datasets are large
- Each YAML file corresponds to one sample position with EDX/MOKE measurement data

FILE SIZE WARNING:
The zip files in 'uploads/' can grow quite large (several GB) if the original HDF5 
datasets are large, as they contain both the original data and generated schemas.
"""

# Note: Chemical formula calculation is implemented but not exported to YAML
#       (atomic fractions are recalculated including B and exported instead)
# DONE: HT_type attribute (e.g. "edx", "moke") of first-level groups is now used to
#       detect measurement groups (see find_groups_by_ht_type); older files without
#       the attribute fall back to a case-insensitive name match. Per-position groups
#       are found under '<group>/positions/' in newer files or directly under '<group>'
#       in older files (see get_position_group_paths).
# TODO: after new description was provided 20250626: insert new description of the data set (raw / filtered data)
# TODO: after new .pdfs are accessible 20250626: reference to the chada-docu as .pdf on mammos-project on github
# TODO: per-dataset templates (missing feature) — main() hard-codes
#       NEEL_template.archive.yaml.tmp and its data.description is one fixed text
#       (currently the SmFeV film), but we now process multiple datasets
#       (NdCeFeB_2-5, SmFeV_3378, NdCeFeB_4_6, NdCeFeB_3_13). Need to select a
#       template per input file (e.g. templates/<dataset>_template.archive.yaml
#       with fallback to NEEL_template.archive.yaml.tmp) and/or make the description
#       a $$description$$ placeholder filled per dataset (material, raw vs
#       filtered ESRF, film name from the HDF5 'sample' group / experiment_info).


def compute_stoichiometric_coefficients_from_fractions(nd_fraction, ce_fraction):
    """
    Compute stoichiometric coefficients for Nd_a Ce_b Fe_c B compound from atomic fractions.

    Based on the assumption that Fe only is in the main phase (Nd,Ce)2Fe14B: c = 14
    nd_fraction = a/(a+b+14)
    ce_fraction = b/(a+b+14)
    fe_fraction = 14/(a+b+14)

    Therefore:
    a = (14*nd_fraction)/fe_fraction
    b = (14*ce_fraction)/fe_fraction
    where fe_fraction = 1-nd_fraction-ce_fraction

    Parameters:
    nd_fraction (float): Atomic fraction of Nd from EDX analysis.
    ce_fraction (float): Atomic fraction of Ce from EDX analysis.

    Returns:
    tuple: (a, b, c) - stoichiometric coefficients for Nd_a Ce_b Fe_c B compound
    """
    # NdCeFeB Composition conversion from EDX (without B) to 2:14:1 (including B)
    fe_fraction = 1 - nd_fraction - ce_fraction
    if fe_fraction <= 0:
        # Invalid input - Fe fraction must be positive
        return None, None, None

    a = (14 * nd_fraction) / fe_fraction
    b = (14 * ce_fraction) / fe_fraction
    c = 14  # Assuming Fe is only in the main phase

    return a, b, c


def calculate_atomic_fractions_with_boron(a, b, c=14):
    """
    Calculate atomic fractions including Boron from stoichiometric coefficients.

    For compound Nd_a Ce_b Fe_c B, the atomic fractions are:
    - Nd: a / (a + b + c + 1)
    - Ce: b / (a + b + c + 1)
    - Fe: c / (a + b + c + 1)
    - B:  1 / (a + b + c + 1)

    Parameters:
    a (float): Stoichiometric coefficient for Nd
    b (float): Stoichiometric coefficient for Ce
    c (float): Stoichiometric coefficient for Fe (default 14)

    Returns:
    dict: Dictionary with atomic fractions for each element
    """
    total = a + b + c + 1  # +1 for the single B atom

    return {
        "Nd": a / total,
        "Ce": b / total,
        "Fe": c / total,
        "B": 1 / total,
    }


def update_elements_with_recalculated_fractions(elements, recalculated_fractions):
    """
    Update the elements dictionary with recalculated atomic fractions.

    Parameters:
    elements (dict): Original elements dictionary from EDX data
    recalculated_fractions (dict): Recalculated atomic fractions including B

    Returns:
    dict: Updated elements dictionary with recalculated fractions
    """
    updated_elements = elements.copy()

    # Update existing elements with recalculated fractions
    for element_symbol, new_fraction in recalculated_fractions.items():
        if element_symbol in updated_elements:
            # Update existing element
            updated_elements[element_symbol]["atom_percent"] = new_fraction * 100.0
            updated_elements[element_symbol]["recalculated"] = True
        elif element_symbol == "B":
            # Add Boron if it doesn't exist
            updated_elements["B"] = {
                "symbol_match": True,
                "atom_percent": new_fraction * 100.0,
                "mass_percent": None,  # We don't calculate mass percent for B
                "recalculated": True,
                "added_from_formula": True,
            }

    return updated_elements


def check_for_nd_ce_fe_only(elements):
    """
    Check if the elements contain only Nd, Ce, and Fe (and optionally B).

    Args:
        elements (dict): Dictionary of element data

    Returns:
        tuple: (is_nd_ce_fe_only, nd_fraction, ce_fraction, fe_fraction)
    """
    if not elements:
        return False, None, None, None

    # Get element symbols
    element_symbols = set(elements.keys())

    # Universal gate: Fe plus at least one of Nd/Ce must be present; any other
    # measured elements (e.g. C/O/Si/Ta from substrate/contamination) are ignored
    # for the 2-14-1 recalculation.
    if "Fe" not in element_symbols:
        return False, None, None, None

    if not ("Nd" in element_symbols or "Ce" in element_symbols):
        return False, None, None, None

    # Calculate atomic fractions (normalized)
    total_atom_percent = sum(
        elem_data["atom_percent"] for elem_data in elements.values()
    )

    if total_atom_percent <= 0:
        return False, None, None, None

    # Get normalized atomic fractions
    nd_fraction = elements.get("Nd", {}).get("atom_percent", 0) / total_atom_percent
    ce_fraction = elements.get("Ce", {}).get("atom_percent", 0) / total_atom_percent
    fe_fraction = elements.get("Fe", {}).get("atom_percent", 0) / total_atom_percent

    return True, nd_fraction, ce_fraction, fe_fraction


def get_ht_type(group):
    """
    Return the 'HT_type' attribute of an HDF5 group as a lowercase string, or None.

    Args:
        group (h5py.Group): HDF5 group to inspect

    Returns:
        str or None: Lowercase HT_type value (e.g. 'edx', 'moke') or None if absent
    """
    if "HT_type" in group.attrs:
        val = group.attrs["HT_type"]
        if isinstance(val, bytes):
            val = val.decode("utf-8")
        return str(val).lower()
    return None


def find_groups_by_ht_type(file_path, ht_type):
    """
    Find first-level groups whose 'HT_type' attribute matches ht_type (case-insensitive).

    Newer NEEL files (e.g. NdCeFeB_4_6.hdf5) carry an HT_type attribute on each
    measurement group (e.g. 'edx', 'moke'), and the group name does not necessarily
    start with the file name (e.g. 'NdCeFeB_3_9_EDX'). Older files lack the
    attribute, so as a fallback the group name is matched case-insensitively
    against the ht_type substring (e.g. 'edx' in '..._EDX').

    Args:
        file_path (str): Path to the HDF5 file
        ht_type (str): HT_type value to look for, e.g. 'edx' or 'moke'

    Returns:
        list: List of first-level group paths matching the requested HT_type
    """
    matched = []

    try:
        with h5py.File(file_path, "r") as f:
            # Only check first-level groups (direct children of root)
            for key in f.keys():
                item = f[key]
                if not isinstance(item, h5py.Group):
                    continue
                if get_ht_type(item) == ht_type.lower():
                    matched.append(key)
                elif "HT_type" not in item.attrs and ht_type.lower() in key.lower():
                    # Backward compatibility: old files have no HT_type attribute,
                    # match by name substring instead (e.g. 'edx' in '..._EDX')
                    matched.append(key)
    except Exception as e:
        print(f"Error reading file {file_path}: {e}")
        return []

    return matched


def find_edx_groups(file_path):
    """
    Find first-level EDX groups within an HDF5 file.

    Detection is via the HT_type attribute ('edx'); for older files without the
    attribute it falls back to a case-insensitive 'edx' substring in the group name.

    Args:
        file_path (str): Path to the HDF5 file

    Returns:
        list: List of first-level group paths containing EDX data
    """
    return find_groups_by_ht_type(file_path, "edx")


def list_group_entries(file_path, group_path, verbose=True):
    """
    List all entries (groups and datasets) within a specific group.

    Args:
        file_path (str): Path to the HDF5 file
        group_path (str): Path to the group within the HDF5 file
        verbose (bool): If True, print detailed output. If False, print minimal output.
    """
    try:
        with h5py.File(file_path, "r") as f:
            if group_path in f:
                group = f[group_path]
                if verbose:
                    print(f"\nEntries in group '{group_path}':")
                    print("-" * 50)

                    for key in group.keys():
                        item = group[key]
                        if isinstance(item, h5py.Group):
                            print(f"  [GROUP]   {key}")
                        elif isinstance(item, h5py.Dataset):
                            shape = item.shape
                            dtype = item.dtype
                            print(f"  [DATASET] {key} - Shape: {shape}, Type: {dtype}")
                        else:
                            print(f"  [OTHER]   {key}")

                    print(f"\nTotal entries: {len(group.keys())}")
                return len(group.keys())
            else:
                if verbose:
                    print(f"Group '{group_path}' not found in file.")
                return 0
    except Exception as e:
        if verbose:
            print(f"Error accessing group {group_path} in file {file_path}: {e}")
        return 0


def extract_coordinates_from_name(name):
    """
    Extract x and y coordinates from a group name like "(-10,25)".

    Args:
        name (str): Group name containing coordinates in parentheses

    Returns:
        tuple: (x, y) as floats, or (None, None) if pattern not found
    """
    # Pattern to match coordinates like (-10,25), (5.5, -3.2), etc.
    pattern = r"\((-?\d+(?:\.\d+)?),\s*(-?\d+(?:\.\d+)?)\)"
    match = re.search(pattern, name)

    if match:
        x = float(match.group(1))
        y = float(match.group(2))
        return x, y
    return None, None


def get_position_group_paths(file_path, group_path):
    """
    Return coordinate sample groups of a measurement group (e.g. EDX or MOKE).

    Newer NEEL files (e.g. NdCeFeB_4_6.hdf5) store the per-position groups under
    '<group>/positions/', e.g. 'NdCeFeB_3_9_EDX/positions/(-10.0,-10.0)'.
    Older files store them directly under '<group>', e.g. '<EDX group>/(-10,25)'.
    Both layouts are supported: if a 'positions' sub-group exists it is used,
    otherwise the direct children of the group are scanned.

    Args:
        file_path (str): Path to the HDF5 file
        group_path (str): Path to the measurement group (e.g. EDX or MOKE group)

    Returns:
        list: List of (sample_key, sample_group_path) tuples for groups whose name
              encodes coordinates, e.g. ('(-10.0,-10.0)', 'NdCeFeB_3_9_EDX/positions/(-10.0,-10.0)')
    """
    position_groups = []

    try:
        with h5py.File(file_path, "r") as f:
            if group_path not in f:
                return position_groups
            group = f[group_path]

            if "positions" in group and isinstance(group["positions"], h5py.Group):
                container = group["positions"]
                container_path = f"{group_path}/positions"
            else:
                container = group
                container_path = group_path

            for key in container.keys():
                item = container[key]
                if not isinstance(item, h5py.Group):
                    continue
                # v0.99 files tag flawed positions with ignored=True; skip them
                if bool(item.attrs.get("ignored", False)):
                    continue
                x_name, y_name = extract_coordinates_from_name(key)
                if x_name is not None and y_name is not None:
                    position_groups.append((key, f"{container_path}/{key}"))
    except Exception as e:
        print(f"Error reading position groups from {group_path} in {file_path}: {e}")

    return position_groups


def get_instrument_positions(file_path, group_path, verbose=True):
    """
    Get x_pos and y_pos values and their units from the 'instrument' subfolder.

    Args:
        file_path (str): Path to the HDF5 file
        group_path (str): Path to the parent group
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        tuple: (x_pos, y_pos, x_unit, y_unit) or (None, None, None, None) if not found
    """
    try:
        with h5py.File(file_path, "r") as f:
            instrument_path = f"{group_path}/instrument"

            if instrument_path in f:
                if verbose:
                    print(f"Reading instrument data from: {instrument_path}")
                instrument_group = f[instrument_path]

                x_pos = None
                y_pos = None
                x_unit = None
                y_unit = None

                if "x_pos" in instrument_group:
                    if verbose:
                        print("Found 'x_pos' in instrument group.")
                    x_pos_data = instrument_group["x_pos"]
                    # For scalar 64-bit integer dataset
                    x_pos = float(x_pos_data[()])
                    if verbose:
                        print(f"  x_pos value: {x_pos}")

                    # Extract unit attribute if it exists
                    if "units" in x_pos_data.attrs:
                        x_unit = x_pos_data.attrs["units"]
                        if isinstance(x_unit, bytes):
                            x_unit = x_unit.decode("utf-8")
                        if verbose:
                            print(f"  x_pos unit: {x_unit}")

                if "y_pos" in instrument_group:
                    if verbose:
                        print("Found 'y_pos' in instrument group.")
                    y_pos_data = instrument_group["y_pos"]
                    # For scalar 64-bit integer dataset
                    y_pos = float(y_pos_data[()])
                    if verbose:
                        print(f"  y_pos value: {y_pos}")

                    # Extract unit attribute if it exists
                    if "units" in y_pos_data.attrs:
                        y_unit = y_pos_data.attrs["units"]
                        if isinstance(y_unit, bytes):
                            y_unit = y_unit.decode("utf-8")
                        if verbose:
                            print(f"  y_pos unit: {y_unit}")

                return x_pos, y_pos, x_unit, y_unit

    except Exception as e:
        if verbose:
            print(f"Error reading instrument data from {group_path}: {e}")

    return None, None, None, None


def process_edx_coordinates(file_path, edx_group, verbose=True):
    """
    Process EDX group to extract coordinates from sub-group names and verify against instrument data.

    Args:
        file_path (str): Path to the HDF5 file
        edx_group (str): Path to the EDX group
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        dict: Dictionary with coordinate data and verification results
    """
    EDX_sample_coordinate_data = {}

    try:
        # Coordinate groups live under '<edx_group>/positions/' in newer files,
        # or directly under '<edx_group>' in older files
        for sample_key, sample_group_path in get_position_group_paths(
            file_path, edx_group
        ):
            # Extract coordinates from group name
            x_name, y_name = extract_coordinates_from_name(sample_key)
            if verbose:
                print(
                    f"Processing group: {sample_key} with coordinates ({x_name}, {y_name})"
                )
            if x_name is not None and y_name is not None:
                # Get instrument positions
                if verbose:
                    print(f"  - Found coordinates: ({x_name}, {y_name})")
                if verbose:
                    print(f"  - Sample-group path: {sample_group_path}")
                x_instrument, y_instrument, x_unit, y_unit = get_instrument_positions(
                    file_path, sample_group_path, verbose
                )

                # Get element data from results sub-group
                element_data = get_element_data(file_path, sample_group_path, verbose)

                # Store data
                EDX_sample_coordinate_data[sample_key] = {
                    "data_type": "edx",
                    "x_pos_EDX": x_name,
                    "y_pos_EDX": y_name,
                    "x_pos_instrument": x_instrument,
                    "y_pos_instrument": y_instrument,
                    "x_pos_unit": x_unit,
                    "y_pos_unit": y_unit,
                    "elements": element_data,
                    "x_match": x_instrument is not None
                    and abs(x_name - x_instrument) < 1e-6,
                    "y_match": y_instrument is not None
                    and abs(y_name - y_instrument) < 1e-6,
                }

    except Exception as e:
        if verbose:
            print(f"Error processing EDX coordinates for {edx_group}: {e}")

    return EDX_sample_coordinate_data


def get_element_data(file_path, sample_group_path, verbose=True):
    """
    Extract chemical elements from the 'results' sub-group and verify element names against atomic numbers.
    Only includes elements that have an 'AtomPercent' field.

    Args:
        file_path (str): Path to the HDF5 file
        sample_group_path (str): Path to the sample group
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        dict: Dictionary with element data and verification results (only for elements with AtomPercent)
    """
    element_data = {}

    try:
        with h5py.File(file_path, "r") as f:
            results_path = f"{sample_group_path}/results"

            if results_path in f:
                if verbose:
                    print(f"Reading results data from: {results_path}")
                results_group = f[results_path]

                for key in results_group.keys():
                    item = results_group[key]
                    if not isinstance(item, h5py.Group):
                        continue
                    if key.startswith("Element "):
                        # Extract element symbol from group name (e.g., 'Element C' -> 'C')
                        element_symbol = key.replace("Element ", "").strip()
                    elif key.startswith("element_"):
                        # v0.99 snakecase layout: 'element_nd' -> 'Nd'
                        element_symbol = key[len("element_"):].strip().capitalize()
                    else:
                        continue
                    if verbose:
                        print(
                            f"Found element group: {key} -> Symbol: {element_symbol}"
                        )

                    # Check if there's an 'Element' (old) or 'atom' (v0.99) dataset with atomic number
                    element_group = item
                    atomic_ds_name = None
                    for cand in ("Element", "atom"):
                        if cand in element_group:
                            atomic_ds_name = cand
                            break
                    if atomic_ds_name:
                        element_dataset = element_group[atomic_ds_name]
                        atomic_number = float(element_dataset[()])
                        if verbose:
                            print(f"  Atomic number from dataset: {atomic_number}")

                        # Verify if element symbol matches atomic number
                        expected_symbol = get_element_symbol_from_atomic_number(
                            int(atomic_number)
                        )
                        symbol_match = expected_symbol == element_symbol

                        # Get AtomPercent value if available
                        atom_percent = get_atom_percent_for_element(element_group)

                        # Get MassPercent value if available
                        mass_percent = get_mass_percent_for_element(element_group)

                        # Only include elements that have AtomPercent field
                        if atom_percent is not None:
                            element_data[element_symbol] = {
                                "group_name": key,
                                "element_symbol": element_symbol,
                                "atomic_number": int(atomic_number),
                                "expected_symbol": expected_symbol,
                                "symbol_match": symbol_match,
                                "atom_percent": atom_percent,
                                "mass_percent": mass_percent,  # Can be None if not available
                            }

                            if verbose:
                                print(
                                    f"  Expected symbol for atomic number {int(atomic_number)}: {expected_symbol}"
                                )
                                print(
                                    f"  Symbol match: {'✓' if symbol_match else '✗'}"
                                )
                                print(f"  AtomPercent: {atom_percent}")
                                if mass_percent is not None:
                                    print(f"  MassPercent: {mass_percent}")
                                else:
                                    print("  MassPercent: Not available")
                        else:
                            if verbose:
                                print(
                                    f"  Skipping element {element_symbol}: No AtomPercent field found"
                                )
            else:
                if verbose:
                    print(f"No 'results' group found in {sample_group_path}")

    except Exception as e:
        if verbose:
            print(f"Error reading element data from {sample_group_path}: {e}")

    # Check for Nd-Ce-Fe-B compound formula if verbose
    if verbose and element_data:
        is_nd_ce_fe_only, nd_fraction, ce_fraction, fe_fraction = (
            check_for_nd_ce_fe_only(element_data)
        )
        if is_nd_ce_fe_only:
            print("  Detected Nd-Ce-Fe composition for compound formula calculation")
            a, b, c = compute_stoichiometric_coefficients_from_fractions(
                nd_fraction, ce_fraction
            )
            if a is not None and b is not None and c is not None:
                compound_formula = f"Nd_{a:.2f}Ce_{b:.2f}Fe_{c:.2f}B"
                print(f"  Computed compound formula: {compound_formula}")
        else:
            present_elements = list(element_data.keys())
            print(
                f"  Elements present: {present_elements} - not suitable for Nd-Ce-Fe-B formula"
            )

    return element_data


def get_atom_percent_for_element(element_group):
    """
    Get AtomPercent value from an element group if present.

    Args:
        element_group (h5py.Group): HDF5 group for the element

    Returns:
        float or None: AtomPercent value if found, None otherwise
    """
    try:
        for name in ("atom_percent", "AtomPercent"):  # v0.99 snakecase first, old CamelCase fallback
            if name in element_group:
                atom_percent_dataset = element_group[name]
                atom_percent = float(atom_percent_dataset[()])
                return atom_percent
        return None
    except Exception as e:
        print(f"  Error reading AtomPercent: {e}")
        return None


def get_mass_percent_for_element(element_group):
    """
    Get MassPercent value from an element group if present.

    Args:
        element_group (h5py.Group): HDF5 group for the element

    Returns:
        float or None: MassPercent value if found, None otherwise
    """
    try:
        for name in ("mass_percent", "MassPercent"):  # v0.99 snakecase first, old CamelCase fallback
            if name in element_group:
                mass_percent_dataset = element_group[name]
                mass_percent = float(mass_percent_dataset[()])
                return mass_percent
        return None
    except Exception as e:
        print(f"  Error reading MassPercent: {e}")
        return None


def get_element_symbol_from_atomic_number(atomic_number):
    """
    Get element symbol from atomic number.

    Args:
        atomic_number (int): Atomic number

    Returns:
        str: Element symbol or 'Unknown' if not found
    """
    # Periodic table mapping (first 118 elements)
    periodic_table = {
        1: "H",
        2: "He",
        3: "Li",
        4: "Be",
        5: "B",
        6: "C",
        7: "N",
        8: "O",
        9: "F",
        10: "Ne",
        11: "Na",
        12: "Mg",
        13: "Al",
        14: "Si",
        15: "P",
        16: "S",
        17: "Cl",
        18: "Ar",
        19: "K",
        20: "Ca",
        21: "Sc",
        22: "Ti",
        23: "V",
        24: "Cr",
        25: "Mn",
        26: "Fe",
        27: "Co",
        28: "Ni",
        29: "Cu",
        30: "Zn",
        31: "Ga",
        32: "Ge",
        33: "As",
        34: "Se",
        35: "Br",
        36: "Kr",
        37: "Rb",
        38: "Sr",
        39: "Y",
        40: "Zr",
        41: "Nb",
        42: "Mo",
        43: "Tc",
        44: "Ru",
        45: "Rh",
        46: "Pd",
        47: "Ag",
        48: "Cd",
        49: "In",
        50: "Sn",
        51: "Sb",
        52: "Te",
        53: "I",
        54: "Xe",
        55: "Cs",
        56: "Ba",
        57: "La",
        58: "Ce",
        59: "Pr",
        60: "Nd",
        61: "Pm",
        62: "Sm",
        63: "Eu",
        64: "Gd",
        65: "Tb",
        66: "Dy",
        67: "Ho",
        68: "Er",
        69: "Tm",
        70: "Yb",
        71: "Lu",
        72: "Hf",
        73: "Ta",
        74: "W",
        75: "Re",
        76: "Os",
        77: "Ir",
        78: "Pt",
        79: "Au",
        80: "Hg",
        81: "Tl",
        82: "Pb",
        83: "Bi",
        84: "Po",
        85: "At",
        86: "Rn",
        87: "Fr",
        88: "Ra",
        89: "Ac",
        90: "Th",
        91: "Pa",
        92: "U",
        93: "Np",
        94: "Pu",
        95: "Am",
        96: "Cm",
        97: "Bk",
        98: "Cf",
        99: "Es",
        100: "Fm",
        101: "Md",
        102: "No",
        103: "Lr",
        104: "Rf",
        105: "Db",
        106: "Sg",
        107: "Bh",
        108: "Hs",
        109: "Mt",
        110: "Ds",
        111: "Rg",
        112: "Cn",
        113: "Nh",
        114: "Fl",
        115: "Mc",
        116: "Lv",
        117: "Ts",
        118: "Og",
    }

    return periodic_table.get(atomic_number, "Unknown")


def handle_mass_fraction_template(template_content, include_mass_fraction):
    """
    Handle mass_fraction related modifications in the template content.

    Args:
        template_content (str): The template content
        include_mass_fraction (bool): Whether to include mass_fraction in the output

    Returns:
        str: Modified template content
    """
    if include_mass_fraction:
        # Uncomment mass_fraction lines in the template
        # Uncomment in quantities section
        template_content = re.sub(
            r"(\s*)# mass_fraction:\s*\n(\s*)#\s*type:\s*np\.float64",
            r"\1mass_fraction:\n\2  type: np.float64",
            template_content,
            flags=re.MULTILINE,
        )
        # Uncomment in data section
        template_content = re.sub(
            r"(\s*)# mass_fraction:\s*\$\$mass_fraction\$\$",
            r"\1mass_fraction: $$mass_fraction$$",
            template_content,
        )
    else:
        # Ensure mass_fraction lines are commented out
        # Comment in quantities section if not already commented
        template_content = re.sub(
            r"(\s*)mass_fraction:\s*\n(\s*)type:\s*np\.float64",
            r"\1# mass_fraction:\n\2#   type: np.float64",
            template_content,
            flags=re.MULTILINE,
        )
        # Comment in data section if not already commented
        template_content = re.sub(
            r"(\s*)mass_fraction:\s*\$\$mass_fraction\$\$",
            r"\1# mass_fraction: $$mass_fraction$$",
            template_content,
        )

    return template_content


def get_sample_metadata(file_path):
    """
    Read wafer-level metadata from the hdf5 'sample' group (v0.99 files).

    Args:
        file_path (str): Path to the HDF5 file

    Returns:
        dict: {'description': str|None, 'sample_name': str|None, 'operator': str|None,
               'fabrication_date': str|None} — values are None if not present.
    """
    meta = {"description": None, "sample_name": None, "operator": None, "fabrication_date": None}
    try:
        with h5py.File(file_path, "r") as f:
            if "sample" not in f:
                return meta
            s = f["sample"]
            for key in ("description", "sample_name", "operator", "fabrication_date"):
                if key in s and isinstance(s[key], h5py.Dataset):
                    v = s[key][()]
                    if isinstance(v, bytes):
                        v = v.decode("utf-8")
                    meta[key] = v
    except Exception as e:
        print(f"  Could not read sample metadata from {file_path}: {e}")
    return meta


def create_yaml_from_template(
    template_path, output_path, sample_data, sample_key, include_mass_fraction=False,
    sample_meta=None, drop_substrate_elements=False,
):
    """
    Create a YAML file from template by replacing placeholders with actual data.

    Args:
        template_path (str): Path to the template YAML file
        output_path (str): Path for the output YAML file
        sample_data (dict): Sample data containing coordinates and elements
        sample_key (str): Sample key (coordinate group name)
        include_mass_fraction (bool): Whether to include mass_fraction in the output (default: False)
        sample_meta (dict, optional): Wafer-level metadata from get_sample_metadata()
                                       (description, sample_name, ...) used to fill
                                       template placeholders
        drop_substrate_elements (bool): Keep only Nd/Ce/Fe/B in the elemental
                                        composition (default: False)
    """
    try:
        # Read template file
        with open(template_path, "r", encoding="utf-8") as f:
            template_content = f.read()

        # Handle mass_fraction template modifications
        template_content = handle_mass_fraction_template(
            template_content, include_mass_fraction
        )

        # Fill wafer-level metadata from the hdf5 sample group when available.
        # Anchor to the data: block (exactly 2-space indent) so the section
        # definition quantities (deeper indent) are not touched.
        if sample_meta:
            if sample_meta.get("description"):
                template_content = re.sub(
                    r'^  description:\s*"[^"]*"',
                    lambda m: f'  description: "{sample_meta["description"]}"',
                    template_content,
                    count=1,
                    flags=re.MULTILINE,
                )
            if sample_meta.get("sample_name"):
                template_content = template_content.replace(
                    "$$NEEL-Sample-002$$", sample_meta["sample_name"]
                )
            for key in ("operator", "fabrication_date"):
                if sample_meta.get(key):
                    template_content = template_content.replace(
                        f"$${key}$$", f"'{sample_meta[key]}'"
                    )
                else:
                    # No value in this hdf5: drop the line so the yaml stays valid
                    template_content = re.sub(
                        rf"^  {key}:\s*\$\${key}\$\$\s*\n", "", template_content,
                        flags=re.MULTILINE,
                    )

        # Extract coordinate data
        x_pos = sample_data.get("x_pos_instrument") or sample_data.get("x_pos_EDX", 0.0)
        y_pos = sample_data.get("y_pos_instrument") or sample_data.get("y_pos_EDX", 0.0)

        # Convert units from μm to mm if needed
        x_unit = sample_data.get("x_pos_unit", "")
        y_unit = sample_data.get("y_pos_unit", "")

        if x_unit == "μm" or x_unit == "um":
            x_pos = x_pos / 1000.0  # Convert μm to mm
        if y_unit == "μm" or y_unit == "um":
            y_pos = y_pos / 1000.0  # Convert μm to mm

        # Replace coordinate placeholders
        template_content = template_content.replace("$$xpos$$", str(x_pos))
        template_content = template_content.replace("$$ypos$$", str(y_pos))

        # Handle MOKE coercivity data
        moke_data = sample_data.get("moke_data", {})
        if moke_data.get("data_available", False) and "coercivity_mean" in moke_data:
            coercivity_value = moke_data["coercivity_mean"]
            print(f"Using extracted MOKE coercivity: {coercivity_value}")
            if moke_data.get("coercivity_unit"):
                print(
                    f"Coercivity unit original in hdf5: {moke_data['coercivity_unit']}"
                )
            # Default: assume value is already in A/m
            coercivity_value_in_A_per_m = float(coercivity_value)
            if moke_data.get("coercivity_unit") == "T":
                print("Coercivity unit is Tesla, converting to A/m")
                m0 = 4 * 3.141592653589793 * 1e-7  # Vacuum permeability in T*m/A
                coercivity_value_in_A_per_m = (
                    float(coercivity_value) / m0
                )  # Convert T to A/m

            # Replace coercivity placeholder with actual value
            template_content = template_content.replace(
                "$$coercivity$$", str(coercivity_value_in_A_per_m)
            )
        else:
            print("No MOKE data available, removing coercivity field from template")
            # Remove the coercivity field entirely if no MOKE data
            template_content = re.sub(
                r"\s*CoercivityHcExternal:\s*\$\$coercivity\$\$\s*\n",
                "\n",
                template_content,
            )
            # Also remove from schema definition if present
            template_content = re.sub(
                r"\s*CoercivityHcExternal:\s*\n\s*type:\s*np\.float64\s*\n\s*unit:\s*A/m\s*\n\s*description:\s*\'Coercivity\s*from\s*MOKE\s*measurements\s*\(optional\)\'\s*\n",
                "\n",
                template_content,
            )

        # Handle elemental composition
        elements = sample_data.get("elements", {})

        # Check if we can recalculate atomic fractions with Boron
        recalculated_elements = elements
        if elements:
            is_nd_ce_fe_only, nd_fraction, ce_fraction, fe_fraction = (
                check_for_nd_ce_fe_only(elements)
            )
            if is_nd_ce_fe_only and nd_fraction is not None and ce_fraction is not None:
                # Compute stoichiometric coefficients
                a, b, c = compute_stoichiometric_coefficients_from_fractions(
                    nd_fraction, ce_fraction
                )
                if a is not None and b is not None and c is not None:
                    # Calculate recalculated atomic fractions including Boron
                    recalculated_fractions = calculate_atomic_fractions_with_boron(
                        a, b, c
                    )
                    # Update elements with recalculated fractions
                    recalculated_elements = update_elements_with_recalculated_fractions(
                        elements, recalculated_fractions
                    )
                    print(
                        f"Using recalculated atomic fractions including B for {sample_key}"
                    )

        if drop_substrate_elements and recalculated_elements:
            # Keep only the 2-14-1 phase elements (Nd/Ce/Fe plus computed B)
            recalculated_elements = {
                k: v
                for k, v in recalculated_elements.items()
                if k in ("Nd", "Ce", "Fe", "B")
            }

        if recalculated_elements:
            # Create elemental composition entries
            elemental_entries = []
            for element_symbol, element_info in recalculated_elements.items():
                if (
                    element_info.get("symbol_match", False)
                    and element_info.get("atom_percent") is not None
                ):  # Only include verified elements with AtomPercent
                    atom_percent = element_info.get("atom_percent", 0.0)
                    mass_percent = element_info.get("mass_percent")

                    # Convert atom percent to atomic fraction (divide by 100)
                    atomic_fraction = atom_percent / 100.0

                    # Add comment if this is a recalculated value
                    comment = ""
                    if element_info.get("recalculated", False):
                        if element_info.get("added_from_formula", False):
                            comment = "  # Added from computed formula Nd_aCe_bFe_14B"
                        else:
                            comment = "  # Recalculated from formula Nd_aCe_bFe_14B"

                    # Convert mass percent to mass fraction (divide by 100) if available and requested
                    if include_mass_fraction and mass_percent is not None:
                        mass_fraction = mass_percent / 100.0
                        entry = f"""    - element: {element_symbol}
      atomic_fraction: {atomic_fraction:.6f}
      mass_fraction: {mass_fraction:.6f}{comment}"""
                    else:
                        # If mass_percent is not available or not requested, omit mass_fraction
                        entry = f"""    - element: {element_symbol}
      atomic_fraction: {atomic_fraction:.6f}{comment}"""

                    elemental_entries.append(entry)

            if elemental_entries:
                # Replace the template elemental composition with actual data
                elemental_composition = "\n".join(elemental_entries)

                # Try to match template with mass_fraction first (both commented and uncommented)
                mass_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$\s*(#\s*)?mass_fraction:\s*\$\$mass_fraction\$\$"
                if re.search(
                    mass_fraction_pattern,
                    template_content,
                    flags=re.MULTILINE | re.DOTALL,
                ):
                    template_content = re.sub(
                        mass_fraction_pattern,
                        f"elemental_composition:\n{elemental_composition}",
                        template_content,
                        flags=re.MULTILINE | re.DOTALL,
                    )
                else:
                    # Try to match template without mass_fraction
                    atomic_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$"
                    template_content = re.sub(
                        atomic_fraction_pattern,
                        f"elemental_composition:\n{elemental_composition}",
                        template_content,
                        flags=re.MULTILINE | re.DOTALL,
                    )
            else:
                # No verified elements found, remove elemental composition
                mass_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$\s*(#\s*)?mass_fraction:\s*\$\$mass_fraction\$\$"
                if re.search(
                    mass_fraction_pattern,
                    template_content,
                    flags=re.MULTILINE | re.DOTALL,
                ):
                    template_content = re.sub(
                        mass_fraction_pattern,
                        "elemental_composition: []",
                        template_content,
                        flags=re.MULTILINE | re.DOTALL,
                    )
                else:
                    # Try to match template without mass_fraction
                    atomic_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$"
                    template_content = re.sub(
                        atomic_fraction_pattern,
                        "elemental_composition: []",
                        template_content,
                        flags=re.MULTILINE | re.DOTALL,
                    )
        else:
            # No elements found, remove elemental composition
            mass_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$\s*(#\s*)?mass_fraction:\s*\$\$mass_fraction\$\$"
            if re.search(
                mass_fraction_pattern, template_content, flags=re.MULTILINE | re.DOTALL
            ):
                template_content = re.sub(
                    mass_fraction_pattern,
                    "elemental_composition: []",
                    template_content,
                    flags=re.MULTILINE | re.DOTALL,
                )
            else:
                # Try to match template without mass_fraction
                atomic_fraction_pattern = r"elemental_composition:\s*-\s*element:\s*\$\$element\$\$\s*atomic_fraction:\s*\$\$atomic_fraction\$\$"
                template_content = re.sub(
                    atomic_fraction_pattern,
                    "elemental_composition: []",
                    template_content,
                    flags=re.MULTILINE | re.DOTALL,
                )

        # Update name and short_name to include sample coordinates (unique per entry)
        coords_str = sample_key.replace("(", "").replace(")", "").replace(",", "_")
        template_content = re.sub(
            r"(name|short_name):\s*'\$\$NEEL-Sample-001\$\$'",
            rf"\1: 'NEEL-Sample-{coords_str}'",
            template_content,
        )

        # Update the sample_name to include sample coordinates
        template_content = re.sub(
            r"sample_name:\s*'\$\$NEEL-Sample-002\$\$'",
            f"sample_name: 'NEEL-Sample-{coords_str}'",
            template_content,
        )

        # Remove chemical formula field from template (not exported)
        template_content = re.sub(
            r"\s*chemical_formula:\s*\$\$chemical_formula\$\$\s*\n",
            "",
            template_content,
        )

        # Handle mass_fraction related modifications in the template
        if include_mass_fraction:
            # Uncomment mass_fraction lines in the template
            # Uncomment in quantities section
            template_content = re.sub(
                r"(\s*)# mass_fraction:\s*\n(\s*)#\s*type:\s*np\.float64",
                r"\1mass_fraction:\n\2  type: np.float64",
                template_content,
                flags=re.MULTILINE,
            )
            # Uncomment in data section
            template_content = re.sub(
                r"(\s*)# mass_fraction:\s*\$\$mass_fraction\$\$",
                r"\1mass_fraction: $$mass_fraction$$",
                template_content,
            )
        else:
            # Ensure mass_fraction lines are commented out
            # Comment in quantities section if not already commented
            template_content = re.sub(
                r"(\s*)mass_fraction:\s*\n(\s*)type:\s*np\.float64",
                r"\1# mass_fraction:\n\2#   type: np.float64",
                template_content,
                flags=re.MULTILINE,
            )
            # Comment in data section if not already commented
            template_content = re.sub(
                r"(\s*)mass_fraction:\s*\$\$mass_fraction\$\$",
                r"\1# mass_fraction: $$mass_fraction$$",
                template_content,
            )

        # Write the output file
        with open(output_path, "w", encoding="utf-8") as f:
            f.write(template_content)

        print(f"Created YAML file: {output_path}")
        return True

    except Exception as e:
        print(f"Error creating YAML file {output_path}: {e}")
        return False


def process_all_samples_to_yaml(
    all_coordinate_data,
    template_path,
    output_dir,
    include_mass_fraction=False,
    verbose=True,
    file_metadata=None,
    drop_substrate_elements=False,
):
    """
    Process all samples and create individual YAML files.

    Args:
        all_coordinate_data (dict): All coordinate data from processed files
        template_path (str): Path to the template YAML file
        output_dir (str): Directory to save output YAML files
        include_mass_fraction (bool): Whether to include mass_fraction in the output (default: False)
        verbose (bool): If True, print detailed output. If False, print minimal output. (default: True)
        file_metadata (dict, optional): {filename: sample-metadata dict from get_sample_metadata()}
        drop_substrate_elements (bool): Keep only Nd/Ce/Fe/B in the elemental composition (default: False)
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    else:
        # Clean up existing YAML files in the output directory
        existing_yaml_files = [
            f
            for f in os.listdir(output_dir)
            if f.endswith(".yaml") or f.endswith(".yml")
        ]
        if existing_yaml_files:
            print(f"Cleaning up {len(existing_yaml_files)} existing YAML file(s)...")
            for yaml_file in existing_yaml_files:
                file_path = os.path.join(output_dir, yaml_file)
                try:
                    os.remove(file_path)
                    print(f"  Deleted: {yaml_file}")
                except Exception as e:
                    print(f"  Error deleting {yaml_file}: {e}")

    yaml_files_created = 0

    # Merge EDX and MOKE data by coordinates
    merged_data = merge_edx_and_moke_data(all_coordinate_data)

    for filename, file_data in merged_data.items():
        file_base = os.path.splitext(os.path.basename(filename))[0]  # Remove path + .hdf5 extension

        for combined_group, samples in file_data.items():
            for sample_key, sample_data in samples.items():
                # Extract coordinates for the filename
                x_pos = sample_data.get("x_pos_instrument", 0.0)
                y_pos = sample_data.get("y_pos_instrument", 0.0)

                # Create clean coordinate string for filename
                x_str = str(x_pos).replace(".", "_").replace("-", "neg")
                y_str = str(y_pos).replace(".", "_").replace("-", "neg")

                # Create combined filename indicating both EDX and MOKE data types
                data_types = []
                if sample_data.get("has_edx", False):
                    data_types.append("EDX")
                if sample_data.get("has_moke", False):
                    data_types.append("MOKE")

                data_type_str = "_".join(data_types) if data_types else "UNKNOWN"
                output_filename = f"{file_base}_{data_type_str}_xpos={x_str}_ypos={y_str}.archive.yaml"
                output_path = os.path.join(output_dir, output_filename)

                # Create YAML file from template
                if create_yaml_from_template(
                    template_path,
                    output_path,
                    sample_data,
                    sample_key,
                    include_mass_fraction,
                    sample_meta=(file_metadata or {}).get(filename),
                    drop_substrate_elements=drop_substrate_elements,
                ):
                    yaml_files_created += 1

    print(f"\nCreated {yaml_files_created} YAML files in {output_dir}")
    return yaml_files_created


def create_upload_zip(hdf5_files, script_dir, datasets_dir, output_dir, verbose=True):
    """
    Create a zip file containing the original HDF5 files and all generated YAML files.

    Args:
        hdf5_files (list): List of HDF5 filenames that were processed
        script_dir (str): Script directory path
        datasets_dir (str): Directory containing HDF5 files
        output_dir (str): Directory containing generated YAML files
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        str: Path to the created zip file, or None if creation failed
    """
    try:
        # Create uploads directory if it doesn't exist (at the package root,
        # one level above src/ where this script lives)
        uploads_dir = os.path.join(os.path.dirname(script_dir), "uploads")
        if not os.path.exists(uploads_dir):
            os.makedirs(uploads_dir)
            if verbose:
                print(f"Created uploads directory: {uploads_dir}")

        # Generate timestamp for unique zip filename
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

        # Determine zip filename based on processed files
        if len(hdf5_files) == 1:
            base_name = os.path.splitext(hdf5_files[0])[0]
            zip_filename = f"{base_name}_{timestamp}.zip"
        else:
            zip_filename = f"NEEL_data_batch_{timestamp}.zip"

        zip_path = os.path.join(uploads_dir, zip_filename)

        # Create the zip file
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            files_added = 0

            # Add HDF5 files
            for hdf5_file in hdf5_files:
                hdf5_path = os.path.join(datasets_dir, hdf5_file)
                if os.path.exists(hdf5_path):
                    zipf.write(hdf5_path, f"datasets/{hdf5_file}")
                    files_added += 1
                    if verbose:
                        print(f"Added HDF5 file: {hdf5_file}")

            # Add YAML files if output directory exists
            if os.path.exists(output_dir):
                yaml_files = [
                    f for f in os.listdir(output_dir) if f.endswith((".yaml", ".yml"))
                ]
                for yaml_file in yaml_files:
                    yaml_path = os.path.join(output_dir, yaml_file)
                    zipf.write(yaml_path, f"generated_schemas/{yaml_file}")
                    files_added += 1
                    if verbose:
                        print(f"Added YAML file: {yaml_file}")

            # Add README file with processing information
            readme_content = f"""# NEEL Data Processing Results

Generated on: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

## Contents:
- datasets/: Original HDF5 files
- generated_schemas/: Generated NOMAD schema YAML files

## Processed Files:
{chr(10).join([f"- {f}" for f in hdf5_files])}

## YAML Files Generated: {len([f for f in os.listdir(output_dir) if f.endswith((".yaml", ".yml"))]) if os.path.exists(output_dir) else 0}

This archive contains the original HDF5 data files and the corresponding NOMAD schema files
generated from EDX analysis data with atomic composition information.
"""
            zipf.writestr("README.md", readme_content)  # exact name: NOMAD GUI only displays raw/README.md
            files_added += 1

        if verbose:
            print(f"\nCreated zip file: {zip_filename}")
            print(f"Location: {zip_path}")
            print(f"Total files added: {files_added}")
        else:
            print(f"Created zip file: {zip_filename} ({files_added} files)")

        return zip_path

    except Exception as e:
        if verbose:
            print(f"Error creating zip file: {e}")
        return None


def process_single_file(
    filename=None,
    verbose=True,
    include_mass_fraction=False,
    create_zip=False,
    drop_substrate_elements=False,
):
    """
    Process a single HDF5 file.

    Args:
        filename (str, optional): Name of the HDF5 file to process (may include a
                                   subfolder, e.g. '20261211_0945/NdCeFeB_4_6.hdf5').
                                   If None, all HDF5 files in the datasets directory are processed.
        verbose (bool): If True, print detailed output. If False, print only summary.
        include_mass_fraction (bool): Whether to include mass_fraction in the output (default: False)
        create_zip (bool): Whether to create a zip file with HDF5 and YAML files (default: False)
        drop_substrate_elements (bool): Keep only Nd/Ce/Fe/B in the elemental composition (default: False)
    """
    main(
        single_file=filename,
        verbose=verbose,
        include_mass_fraction=include_mass_fraction,
        create_zip=create_zip,
        drop_substrate_elements=drop_substrate_elements,
    )


def process_all_files(verbose=True, include_mass_fraction=False, create_zip=False, drop_substrate_elements=False):
    """
    Process all HDF5 files in the datasets directory.

    Args:
        verbose (bool): If True, print detailed output. If False, print only summary.
        include_mass_fraction (bool): Whether to include mass_fraction in the output (default: False)
        create_zip (bool): Whether to create a zip file with HDF5 and YAML files (default: False)
        drop_substrate_elements (bool): Keep only Nd/Ce/Fe/B in the elemental composition (default: False)
    """
    main(
        single_file="",
        verbose=verbose,
        include_mass_fraction=include_mass_fraction,
        create_zip=create_zip,
        drop_substrate_elements=drop_substrate_elements,
    )  # Empty string to force processing all files


def main(single_file=None, verbose=True, include_mass_fraction=False, create_zip=False, output_dir=None, drop_substrate_elements=False):
    """
    Main function to process HDF5 files in the datasets subfolder.

    Args:
        single_file (str, optional): Specific filename to process (may include a
                                   subfolder, e.g. '20261211_0945/NdCeFeB_4_6.hdf5').
                                   If None or empty, all HDF5 files in the datasets
                                   directory are processed.
        verbose (bool): If True, print detailed output. If False, print only summary.
        include_mass_fraction (bool): Whether to include mass_fraction in the output (default: False)
        create_zip (bool): Whether to create a zip file with HDF5 and YAML files (default: False)
        output_dir (str, optional): Override the output directory for generated YAML files.
        drop_substrate_elements (bool): Keep only Nd/Ce/Fe/B in the elemental composition (default: False)
    """
    # If no file specified, process all HDF5 files in the datasets directory
    # (empty string forces the "process all" branch below)
    if single_file is None:
        single_file = ""

    # Define the datasets directory relative to the script location.
    # The script lives in src/, the datasets folder at the package root.
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    datasets_dir = os.path.join(project_dir, "datasets")

    if not os.path.exists(datasets_dir):
        print(f"Datasets directory not found: {datasets_dir}")
        return

    # Determine which files to process
    if single_file and single_file != "":
        # Process only the specified file
        single_file_path = os.path.join(datasets_dir, single_file)
        if os.path.exists(single_file_path) and single_file.endswith(".hdf5"):
            hdf5_files = [single_file]
            print(f"Processing single file: {single_file}")
        else:
            print(f"Single file not found or not an HDF5 file: {single_file}")
            print("Available HDF5 files in datasets directory:")
            available_files = []
            for root, _dirs, files in os.walk(datasets_dir):
                for f in files:
                    if f.endswith(".hdf5"):
                        available_files.append(
                            os.path.relpath(os.path.join(root, f), datasets_dir)
                        )
            available_files.sort()
            if available_files:
                for i, filename in enumerate(available_files, 1):
                    print(f"  {i}. {filename}")
            else:
                print("  No HDF5 files found.")
            return
    else:
        # Get all HDF5 files in the datasets directory (recursive: dataset versions
        # live in subfolders, e.g. datasets/20261211_0945/)
        hdf5_files = []
        for root, _dirs, files in os.walk(datasets_dir):
            for f in files:
                if f.endswith(".hdf5"):
                    hdf5_files.append(
                        os.path.relpath(os.path.join(root, f), datasets_dir)
                    )
        hdf5_files.sort()

        if not hdf5_files:
            print("No HDF5 files found in the datasets directory.")
            return

        print(f"Processing all files - Found {len(hdf5_files)} HDF5 file(s):")
        for i, filename in enumerate(hdf5_files, 1):
            print(f"  {i}. {filename}")

    # Process each HDF5 file
    # Dictionary to store all coordinate data
    all_coordinate_data = {}
    # Wafer-level metadata read from each file's 'sample' group (v0.99 files)
    file_metadata = {}
    total_groups_processed = 0
    total_coordinates_found = 0
    total_matches = 0
    total_mismatches = 0
    total_elements_found = 0
    total_element_matches = 0
    total_element_mismatches = 0

    for filename in hdf5_files:
        file_path = os.path.join(datasets_dir, filename)
        file_metadata[filename] = get_sample_metadata(file_path)
        if verbose:
            print(f"\n{'=' * 60}")
            print(f"Processing file: {filename}")
            print(f"{'=' * 60}")
        else:
            print(f"Processing file: {filename}")

        # Find groups containing 'EDX'
        edx_groups = find_edx_groups(file_path)

        if edx_groups:
            if verbose:
                print(f"\nFound {len(edx_groups)} group(s) containing 'EDX':")
                for group_path in edx_groups:
                    print(f"  - {group_path}")

            # Process coordinate data for each EDX group
            file_coordinate_data = {}
            for group_path in edx_groups:
                total_groups_processed += 1

                # List entries for each EDX group
                list_group_entries(file_path, group_path, verbose)

                # Process coordinates
                EDX_sample_coordinate_data = process_edx_coordinates(
                    file_path, group_path, verbose
                )
                if EDX_sample_coordinate_data:
                    file_coordinate_data[group_path] = EDX_sample_coordinate_data
                    total_coordinates_found += len(EDX_sample_coordinate_data)

                    # Print coordinate analysis
                    if verbose:
                        print(f"\n--- Coordinate Analysis for {group_path} ---")
                    for sample_group, data in EDX_sample_coordinate_data.items():
                        if verbose:
                            print(f"Sample-group: {sample_group}")
                            print(f"  x_pos_EDX: {data['x_pos_EDX']}")
                            print(f"  y_pos_EDX: {data['y_pos_EDX']}")
                            print(f"  x_pos_instrument: {data['x_pos_instrument']}")
                            print(f"  y_pos_instrument: {data['y_pos_instrument']}")
                            print(f"  x_pos_unit: {data['x_pos_unit']}")
                            print(f"  y_pos_unit: {data['y_pos_unit']}")

                        x_status = "✓" if data["x_match"] else "✗"
                        y_status = "✓" if data["y_match"] else "✗"
                        if verbose:
                            print(f"  X coordinate match: {x_status}")
                            print(f"  Y coordinate match: {y_status}")

                        # Display element data
                        if data.get("elements"):
                            if verbose:
                                print(f"  Elements found: {len(data['elements'])}")
                            total_elements_found += len(data["elements"])
                            for element_symbol, element_info in data[
                                "elements"
                            ].items():
                                element_status = (
                                    "✓" if element_info["symbol_match"] else "✗"
                                )
                                if verbose:
                                    print(
                                        f"    {element_symbol} (Z={element_info['atomic_number']}): {element_status}"
                                    )
                                if element_info["symbol_match"]:
                                    total_element_matches += 1
                                else:
                                    total_element_mismatches += 1
                        else:
                            if verbose:
                                print("  No elements found")

                        if data["x_match"] and data["y_match"]:
                            total_matches += 1
                        else:
                            total_mismatches += 1
                        if verbose:
                            print()

            if file_coordinate_data:
                all_coordinate_data[filename] = file_coordinate_data
        else:
            if verbose:
                print("\nNo groups containing 'EDX' found in this file.")

        # Find groups containing 'MOKE'
        moke_groups = find_moke_groups(file_path)

        if moke_groups:
            if verbose:
                print(f"\nFound {len(moke_groups)} group(s) containing 'MOKE':")
                for group_path in moke_groups:
                    print(f"  - {group_path}")

            # Process coordinate data for each MOKE group
            for group_path in moke_groups:
                total_groups_processed += 1

                # List entries for each MOKE group
                list_group_entries(file_path, group_path, verbose)

                # Process coordinates
                MOKE_sample_coordinate_data = process_moke_coordinates(
                    file_path, group_path, verbose
                )
                if MOKE_sample_coordinate_data:
                    # Merge MOKE data with existing coordinate data or create new entry
                    if filename not in all_coordinate_data:
                        all_coordinate_data[filename] = {}
                    all_coordinate_data[filename][group_path] = (
                        MOKE_sample_coordinate_data
                    )
                    total_coordinates_found += len(MOKE_sample_coordinate_data)

                    # Print coordinate analysis
                    if verbose:
                        print(f"\n--- MOKE Coordinate Analysis for {group_path} ---")
                    for sample_group, data in MOKE_sample_coordinate_data.items():
                        if verbose:
                            print(f"Sample-group: {sample_group}")
                            print(f"  x_pos_MOKE: {data['x_pos_MOKE']}")
                            print(f"  y_pos_MOKE: {data['y_pos_MOKE']}")
                            print(f"  x_pos_instrument: {data['x_pos_instrument']}")
                            print(f"  y_pos_instrument: {data['y_pos_instrument']}")
                            print(f"  x_pos_unit: {data['x_pos_unit']}")
                            print(f"  y_pos_unit: {data['y_pos_unit']}")

                        x_status = "✓" if data["x_match"] else "✗"
                        y_status = "✓" if data["y_match"] else "✗"
                        if verbose:
                            print(f"  X coordinate match: {x_status}")
                            print(f"  Y coordinate match: {y_status}")

                        # Display MOKE data
                        if data.get("moke_data", {}).get("data_available", False):
                            moke_info = data["moke_data"]
                            if verbose:
                                print(
                                    f"  Coercivity mean: {moke_info['coercivity_mean']}"
                                )
                                if moke_info.get("coercivity_unit"):
                                    print(
                                        f"  Coercivity unit: {moke_info['coercivity_unit']}"
                                    )
                        else:
                            if verbose:
                                error_msg = data.get("moke_data", {}).get(
                                    "error", "Unknown error"
                                )
                                print(f"  No MOKE data available: {error_msg}")

                        if data["x_match"] and data["y_match"]:
                            total_matches += 1
                        else:
                            total_mismatches += 1
                        if verbose:
                            print()
        else:
            if verbose:
                print("\nNo groups containing 'MOKE' found in this file.")

    # Print final summary
    if verbose:
        print(f"\n{'=' * 80}")
        print("FINAL SUMMARY")
        print(f"{'=' * 80}")
        print(f"Files processed: {len(hdf5_files)}")
        print(f"EDX groups processed: {total_groups_processed}")
        print(f"Coordinate pairs found: {total_coordinates_found}")
        print(f"Coordinate matches: {total_matches}")
        print(f"Coordinate mismatches: {total_mismatches}")
        print(f"Elements found: {total_elements_found}")
        print(f"Element symbol matches: {total_element_matches}")
        print(f"Element symbol mismatches: {total_element_mismatches}")

        if total_coordinates_found > 0:
            coord_success_rate = (total_matches / total_coordinates_found) * 100
            print(f"Coordinate success rate: {coord_success_rate:.1f}%")

            if total_matches == total_coordinates_found:
                print("✓ ALL COORDINATE CHECKS PASSED!")
            else:
                print("⚠ Some coordinate mismatches found.")
        else:
            print("No coordinate data found to verify.")

        if total_elements_found > 0:
            element_success_rate = (total_element_matches / total_elements_found) * 100
            print(f"Element verification success rate: {element_success_rate:.1f}%")

            if total_element_matches == total_elements_found:
                print("✓ ALL ELEMENT VERIFICATIONS PASSED!")
            else:
                print("⚠ Some element symbol mismatches found.")
        else:
            print("No element data found to verify.")

        print(f"{'=' * 80}")
    else:
        # Short summary
        print(
            f"\nSUMMARY: Processed {len(hdf5_files)} file(s), found {total_coordinates_found} coordinate pairs, {total_elements_found} elements"
        )
        if total_coordinates_found > 0:
            coord_success_rate = (total_matches / total_coordinates_found) * 100
            print(
                f"Coordinate success: {total_matches}/{total_coordinates_found} ({coord_success_rate:.1f}%)"
            )
        if total_elements_found > 0:
            element_success_rate = (total_element_matches / total_elements_found) * 100
            print(
                f"Element verification: {total_element_matches}/{total_elements_found} ({element_success_rate:.1f}%)"
            )

    # Generate YAML files from template if we have data
    if all_coordinate_data:
        if verbose:
            print("\n" + "=" * 80)
            print("GENERATING YAML FILES FROM TEMPLATE")
            print("=" * 80)
        else:
            print("\nGenerating YAML files...")

        # Define paths. Output goes to generated_schemas/ below the folder that
        # contains the .hdf5 (per-dataset output dirs avoid name clashes between
        # dataset versions); --output-dir overrides this for all files.
        template_path = os.path.join(script_dir, "NEEL_template.archive.yaml.tmp")  # template lives next to the script in src/
        output_dir = output_dir or os.path.join(
            os.path.dirname(file_path), "generated_schemas"
        )

        if os.path.exists(template_path):
            yaml_files_created = process_all_samples_to_yaml(
                all_coordinate_data,
                template_path,
                output_dir,
                include_mass_fraction,
                verbose,
                file_metadata=file_metadata,
                drop_substrate_elements=drop_substrate_elements,
            )
            print(f"Successfully generated {yaml_files_created} YAML schema files!")

            # Create upload zip file (optional)
            if create_zip:
                if verbose:
                    print("\n" + "=" * 40)
                    print("CREATING UPLOAD ZIP FILE")
                    print("=" * 40)
                else:
                    print("\nCreating upload zip file...")

                zip_file_path = create_upload_zip(
                    hdf5_files, script_dir, datasets_dir, output_dir, verbose
                )
                if zip_file_path:
                    if verbose:
                        print(
                            f"✓ Upload zip file ready: {os.path.basename(zip_file_path)}"
                        )
                    else:
                        print(f"✓ Upload zip ready: {os.path.basename(zip_file_path)}")
                else:
                    print("✗ Failed to create upload zip file.")
            else:
                if verbose:
                    print("\nSkipping zip file creation (create_zip=False)")
        else:
            print(f"Template file not found: {template_path}")
    else:
        if verbose:
            print("\nNo data available to generate YAML files.")


def find_moke_groups(file_path):
    """
    Find first-level MOKE groups within an HDF5 file.

    Detection is via the HT_type attribute ('moke'); for older files without the
    attribute it falls back to a case-insensitive 'moke' substring in the group name.

    Args:
        file_path (str): Path to the HDF5 file

    Returns:
        list: List of first-level group paths containing MOKE data
    """
    return find_groups_by_ht_type(file_path, "moke")


def process_moke_coordinates(file_path, moke_group, verbose=True):
    """
    Process MOKE group to extract coordinates from sub-group names and verify against instrument data.

    Args:
        file_path (str): Path to the HDF5 file
        moke_group (str): Path to the MOKE group
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        dict: Dictionary with coordinate data and verification results
    """
    MOKE_sample_coordinate_data = {}

    try:
        # Coordinate groups live under '<moke_group>/positions/' in newer files,
        # or directly under '<moke_group>' in older files
        for sample_key, sample_group_path in get_position_group_paths(
            file_path, moke_group
        ):
            # Extract coordinates from group name
            x_name, y_name = extract_coordinates_from_name(sample_key)
            if verbose:
                print(
                    f"Processing MOKE group: {sample_key} with coordinates ({x_name}, {y_name})"
                )
            if x_name is not None and y_name is not None:
                # Get instrument positions
                if verbose:
                    print(f"  - Found coordinates: ({x_name}, {y_name})")
                if verbose:
                    print(f"  - Sample-group path: {sample_group_path}")
                x_instrument, y_instrument, x_unit, y_unit = get_instrument_positions(
                    file_path, sample_group_path, verbose
                )

                # Get MOKE data from results sub-group
                moke_data = get_moke_data(file_path, sample_group_path, verbose)

                # Store data
                MOKE_sample_coordinate_data[sample_key] = {
                    "data_type": "moke",
                    "x_pos_MOKE": x_name,
                    "y_pos_MOKE": y_name,
                    "x_pos_instrument": x_instrument,
                    "y_pos_instrument": y_instrument,
                    "x_pos_unit": x_unit,
                    "y_pos_unit": y_unit,
                    "moke_data": moke_data,
                    "x_match": x_instrument is not None
                    and abs(x_name - x_instrument) < 1e-6,
                    "y_match": y_instrument is not None
                    and abs(y_name - y_instrument) < 1e-6,
                }

    except Exception as e:
        if verbose:
            print(f"Error processing MOKE coordinates for {moke_group}: {e}")

    return MOKE_sample_coordinate_data


def get_moke_data(file_path, sample_group_path, verbose=True):
    """
    Extract MOKE data from the 'results' sub-group, specifically the mean value of coercivity_m0.

    Args:
        file_path (str): Path to the HDF5 file
        sample_group_path (str): Path to the sample group
        verbose (bool): If True, print detailed output. If False, print minimal output.

    Returns:
        dict: Dictionary with MOKE data and verification results
    """
    moke_data = {}

    try:
        with h5py.File(file_path, "r") as f:
            results_path = f"{sample_group_path}/results"

            if results_path in f:
                if verbose:
                    print(f"Reading MOKE results data from: {results_path}")
                results_group = f[results_path]

                # Look for the coercivity group: old files use 'coercivity_m0',
                # v0.99 files use 'coercivity' (children tagged HT_class/HTClass + ontology;
                # both attribute spellings are accepted, see docstring)
                coercivity_name = None
                for cand in ("coercivity_m0", "coercivity"):
                    if cand in results_group:
                        coercivity_name = cand
                        break
                if coercivity_name:
                    coercivity_m0_group = results_group[coercivity_name]
                    if verbose:
                        print(f"Found '{coercivity_name}' in results group.")

                    # Get mean value if available
                    if "mean" in coercivity_m0_group:
                        mean_dataset = coercivity_m0_group["mean"]
                        mean_value = float(mean_dataset[()])
                        if verbose:
                            print(f"  Coercivity mean value: {mean_value}")

                        # Extract unit attribute if it exists (v0.99: 'unit', old files: 'units')
                        unit = None
                        for attr in ("unit", "units"):
                            if attr in mean_dataset.attrs:
                                unit = mean_dataset.attrs[attr]
                                break
                        if isinstance(unit, bytes):
                            unit = unit.decode("utf-8")
                        if verbose:
                            print(f"  Coercivity unit: {unit}")

                        moke_data = {
                            "coercivity_mean": mean_value,
                            "coercivity_unit": unit,
                            "data_available": True,
                        }
                    else:
                        if verbose:
                            print("  No 'mean' dataset found in coercivity_m0")
                        moke_data = {
                            "data_available": False,
                            "error": "No mean value found",
                        }
                else:
                    if verbose:
                        print("  No 'coercivity_m0'/'coercivity' found in results")
                    moke_data = {
                        "data_available": False,
                        "error": "No coercivity group found",
                    }
            else:
                if verbose:
                    print(f"No 'results' group found in {sample_group_path}")
                moke_data = {"data_available": False, "error": "No results group found"}

    except Exception as e:
        if verbose:
            print(f"Error reading MOKE data from {sample_group_path}: {e}")
        moke_data = {"data_available": False, "error": str(e)}

    return moke_data


def merge_edx_and_moke_data(all_coordinate_data):
    """
    Merge EDX and MOKE data for samples at the same coordinates.

    Args:
        all_coordinate_data (dict): Dictionary containing both EDX and MOKE data

    Returns:
        dict: Merged data organized by coordinates
    """
    merged_data = {}

    for filename, file_data in all_coordinate_data.items():
        file_base = os.path.splitext(filename)[0]
        merged_data[filename] = {}

        # Collect all coordinate data from EDX and MOKE groups
        coordinate_map = {}  # Maps (x, y) coordinates to combined data

        for group_name, samples in file_data.items():
            for sample_key, sample_data in samples.items():
                # Get coordinates (prefer instrument coordinates)
                x_pos = sample_data.get("x_pos_instrument")
                y_pos = sample_data.get("y_pos_instrument")

                # Fallback to group-specific coordinates if instrument coordinates not available
                if x_pos is None:
                    x_pos = sample_data.get("x_pos_EDX") or sample_data.get(
                        "x_pos_MOKE", 0.0
                    )
                if y_pos is None:
                    y_pos = sample_data.get("y_pos_EDX") or sample_data.get(
                        "y_pos_MOKE", 0.0
                    )

                coord_key = (x_pos, y_pos)

                # Initialize coordinate entry if not exists
                if coord_key not in coordinate_map:
                    coordinate_map[coord_key] = {
                        "x_pos_instrument": x_pos,
                        "y_pos_instrument": y_pos,
                        "x_pos_unit": sample_data.get("x_pos_unit", ""),
                        "y_pos_unit": sample_data.get("y_pos_unit", ""),
                        "has_edx": False,
                        "has_moke": False,
                        "sample_key": sample_key,
                        "group_names": [],
                    }

                # Merge data based on group type. Prefer the data_type tag set
                # during processing (from the HT_type attribute), because group
                # names are not reliable (e.g. the EDX group of NdCeFeB_3_13.hdf5
                # is named 'NdCeFeB_3_13' and contains no 'edx' substring).
                # Fall back to a case-insensitive name match for older data.
                data_type = sample_data.get("data_type")
                if data_type is None:
                    group_lower = group_name.lower()
                    if "edx" in group_lower:
                        data_type = "edx"
                    elif "moke" in group_lower:
                        data_type = "moke"
                if data_type == "edx":
                    coordinate_map[coord_key]["has_edx"] = True
                    coordinate_map[coord_key]["elements"] = sample_data.get(
                        "elements", {}
                    )
                    coordinate_map[coord_key]["x_pos_EDX"] = sample_data.get(
                        "x_pos_EDX"
                    )
                    coordinate_map[coord_key]["y_pos_EDX"] = sample_data.get(
                        "y_pos_EDX"
                    )
                    coordinate_map[coord_key]["x_match"] = sample_data.get(
                        "x_match", False
                    )
                    coordinate_map[coord_key]["y_match"] = sample_data.get(
                        "y_match", False
                    )

                elif data_type == "moke":
                    coordinate_map[coord_key]["has_moke"] = True
                    coordinate_map[coord_key]["moke_data"] = sample_data.get(
                        "moke_data", {}
                    )
                    coordinate_map[coord_key]["x_pos_MOKE"] = sample_data.get(
                        "x_pos_MOKE"
                    )
                    coordinate_map[coord_key]["y_pos_MOKE"] = sample_data.get(
                        "y_pos_MOKE"
                    )
                    # Update match status if not already set by EDX
                    if not coordinate_map[coord_key].get("x_match", False):
                        coordinate_map[coord_key]["x_match"] = sample_data.get(
                            "x_match", False
                        )
                    if not coordinate_map[coord_key].get("y_match", False):
                        coordinate_map[coord_key]["y_match"] = sample_data.get(
                            "y_match", False
                        )

                coordinate_map[coord_key]["group_names"].append(group_name)

        # Convert coordinate map back to group structure for compatibility
        combined_group_name = f"{file_base}_Combined"
        merged_data[filename][combined_group_name] = {}

        for coord_key, merged_sample_data in coordinate_map.items():
            x_pos, y_pos = coord_key
            # Create a new sample key based on coordinates
            sample_key = f"({x_pos},{y_pos})"
            merged_data[filename][combined_group_name][sample_key] = merged_sample_data

    return merged_data


if __name__ == "__main__":
    # Build the help epilog: usage examples plus the datasets currently
    # available in the datasets/ folder (so --help shows valid -f arguments)
    _script_name = os.path.basename(__file__)
    _datasets_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "datasets")
    _available = (
        sorted(f for f in os.listdir(_datasets_dir) if f.endswith(".hdf5"))
        if os.path.isdir(_datasets_dir)
        else []
    )
    _available_str = (
        "\n".join(f"  - {f}" for f in _available)
        if _available
        else "  (no .hdf5 files found in datasets/)"
    )
    _epilog = f"""examples:
  python {_script_name}                     process all HDF5 files in datasets/ (default)
  python {_script_name} -f NdCeFeB_4_6.hdf5   process a single file
  python {_script_name} -m                    include mass_fraction in the YAML output
  python {_script_name} -z                    also create an upload zip (can be several GB)
  python {_script_name} -q                    quiet output (summary only)
  python {_script_name} --drop-substrate-elements   keep only Nd/Ce/Fe/B in the composition
  python {_script_name} -h                    show this help and exit

available datasets in datasets/:
{_available_str}

outputs:
  generated_schemas/*.archive.yaml   one NOMAD archive YAML per wafer position
  uploads/*.zip                      only with -z/--create-zip
"""

    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description=(
            "Process NEEL HDF5 datasets and generate NOMAD schema YAML files. "
            "NOTE: all YAML files for ALL datasets are currently generated from "
            "one single template (NEEL_template.archive.yaml.tmp) — this can become "
            "a problem in the future when per-dataset descriptions/templates are "
            "needed (see TODO in this script and HT_datasets_structure_and_versions.md)."
        ),
        epilog=_epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-f",
        "--file",
        type=str,
        default=None,
        help="Process a specific HDF5 file from the datasets folder (e.g., 'NdCeFeB_4_6.hdf5'). "
        "If not specified, all HDF5 files in the datasets folder will be processed.",
    )
    parser.add_argument(
        "-m",
        "--mass-fraction",
        action="store_true",
        help="Include mass_fraction in the output YAML files",
    )
    parser.add_argument(
        "-z",
        "--create-zip",
        action="store_true",
        help="Create a zip file containing all HDF5 and generated YAML files",
    )
    parser.add_argument(
        "-q", "--quiet", action="store_true", help="Suppress verbose output"
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help="Write generated YAML schemas to this directory instead of "
        "'generated_schemas/' below each input .hdf5's folder",
    )
    parser.add_argument(
        "--drop-substrate-elements",
        action="store_true",
        help="Keep only Nd/Ce/Fe/B in the elemental_composition of the output "
        "YAML files (drops substrate/contamination elements such as C/O/Si/Ta)",
    )

    args = parser.parse_args()

    # Call main with parsed arguments
    main(
        single_file=args.file,
        verbose=not args.quiet,
        include_mass_fraction=args.mass_fraction,
        create_zip=args.create_zip,
        output_dir=args.output_dir,
        drop_substrate_elements=args.drop_substrate_elements,
    )
