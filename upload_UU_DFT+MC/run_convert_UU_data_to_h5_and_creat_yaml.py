import subprocess
import sys
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# DONE-TODO: allow to rund in nested folders and create a .yaml and .h5 file in the current folder
# TODO: check if the folder-name is a valid chemical formula (Co2Fe16Y6 vs. Fe3-xZnxY(x=0.22)) and make sure the formula is provided elsewhere


def resolve_datasets_dir(datasets_dir):
    """Default input is a clone of https://github.com/MaMMoS-project/uppsala-data
    (its data/ folder) next to this script; fall back to ./datasets (old layout)."""
    if datasets_dir:
        return datasets_dir
    candidates = [
        os.path.join(SCRIPT_DIR, "uppsala-data", "data"),
        "./uppsala-data/data",
        "./datasets",
    ]
    for candidate in candidates:
        if os.path.isdir(candidate):
            return candidate
    return "./datasets"


def _newest_mtime(path):
    """Newest mtime of `path` itself or any file below it (recursive)."""
    newest = os.path.getmtime(path)
    for root, _dirs, files in os.walk(path):
        for f in files:
            newest = max(newest, os.path.getmtime(os.path.join(root, f)))
    return newest


def outputs_up_to_date(datasets_dir, subfolder, make_zip=True):
    """True when <name>.h5 / <name>.archive.yaml (and zip) exist and are newer
    than every source file AND newer than the scripts/template that generate
    them — i.e. a rerun would not change anything."""
    src_mtime = _newest_mtime(os.path.join(datasets_dir, subfolder))
    deps = [
        os.path.join(SCRIPT_DIR, "run_convert_UU_data_to_h5_and_creat_yaml.py"),
        os.path.join(SCRIPT_DIR, "convert_UU_data_to_h5.py"),
        os.path.join(SCRIPT_DIR, "UU_template.archive.yaml"),
    ]
    dep_mtime = max(os.path.getmtime(p) for p in deps if os.path.exists(p))
    need = max(src_mtime, dep_mtime)
    h5 = os.path.join(datasets_dir, f"{subfolder}.h5")
    yml = os.path.join(datasets_dir, f"{subfolder}.archive.yaml")
    if not (os.path.isfile(h5) and os.path.getmtime(h5) >= need):
        return False
    if not (os.path.isfile(yml) and os.path.getmtime(yml) >= need):
        return False
    if make_zip:
        z = os.path.join(
            os.path.dirname(datasets_dir) or ".", "uploads", f"{subfolder}_archive.zip"
        )
        if not (os.path.isfile(z) and os.path.getmtime(z) >= need):
            return False
    return True


def _write_zip(zip_filename, h5_file, yaml_file, subfolder_path, subfolder):
    """Build the upload zip: .h5 + .archive.yaml + notebook + README.md +
    <name>_structure.cif + raw_datasets/<name>/ tree + packages/*.py."""
    import zipfile

    with zipfile.ZipFile(zip_filename, "w") as zipf:
        # Add .h5 and .yaml files to the root of the zip
        if os.path.exists(h5_file):
            zipf.write(h5_file, arcname=os.path.basename(h5_file))
        if os.path.exists(yaml_file):
            zipf.write(yaml_file, arcname=os.path.basename(yaml_file))

        # Add the Jupyter notebook to the root of the zip
        notebook_file = os.path.join(SCRIPT_DIR, "Evaluation_dataset_UU.ipynb")
        if os.path.exists(notebook_file):
            zipf.write(notebook_file, arcname=os.path.basename(notebook_file))

        # Add the general README.md at the zip root (exact name — this is what
        # the NOMAD GUI shows in the upload overview; UploadOverview.js fetches
        # exactly raw/README.md). It is dataset-agnostic and byte-identical in
        # every zip, so even a multi-zip upload (same-name raw files are
        # silently overwritten server-side) is harmless. The dataset-specific
        # names/values live in the entry's Data tab and in <name>.h5 /
        # <name>.archive.yaml / raw_datasets/<name>/ in this zip.
        general_readme = os.path.join(SCRIPT_DIR, "README_upload.md")
        if os.path.exists(general_readme):
            zipf.write(general_readme, arcname="README.md")

        # Add the crystal structure file to the root of the zip as raw data.
        # This is independent of --cif: the .cif is ALWAYS shipped in the zip
        # when present (raw data / provenance); --cif only controls whether
        # the .archive.yaml embeds the parsed run section (preview) or uses
        # chemical_formula instead.
        cif_path = os.path.join(subfolder_path, "structure.cif")
        if os.path.isfile(cif_path):
            # <name>_structure.cif so all per-dataset files sort together
            # (<name>.archive.yaml, <name>.h5, <name>_structure.cif)
            zipf.write(cif_path, arcname=f"{subfolder}_structure.cif")

        # Add all content from the original source_dir to a 'raw_datasets/[source_dir_name]' subfolder in the zip
        for root, dirs, files in os.walk(subfolder_path):
            for file in files:
                file_path = os.path.join(root, file)
                # Calculate the relative path from the subfolder_path
                relative_path = os.path.relpath(file_path, subfolder_path)
                # Add the file to the 'raw_datasets/[source_dir_name]' subfolder in the zip
                arcname = os.path.join("raw_datasets", subfolder, relative_path)
                zipf.write(file_path, arcname=arcname)

        # Add only .py files from the packages subfolder to the zip
        packages_dir = os.path.join(SCRIPT_DIR, "packages")
        if os.path.exists(packages_dir):
            for root, dirs, files in os.walk(packages_dir):
                for file in files:
                    if file.endswith(".py"):
                        file_path = os.path.join(root, file)
                        # Use the relative path from the script directory to maintain folder structure
                        arcname = os.path.relpath(file_path, SCRIPT_DIR)
                        zipf.write(file_path, arcname=arcname)
    print(
        f"Created {zip_filename} containing .h5, .yaml files, Jupyter notebook, all content from {subfolder} in 'raw_datasets/{subfolder}' subfolder, and .py files from packages folder.",
        flush=True,
    )


def _build_arg_parser():
    import argparse

    parser = argparse.ArgumentParser(
        description="Run convert_UU_data_to_h5.py for ONE dataset subfolder and create a "
        "matching .archive.yaml file + upload zip.",
        epilog="""examples:
  %(prog)s --source_dir Fe12Co4N2
      process a single dataset (datasets dir defaults to ./uppsala-data/data
      if present, else ./datasets)
  %(prog)s --source_dir Fe12Co4N2 --datasets_dir ./uppsala-data/data
      same with an explicit datasets directory. NOTE: --datasets_dir only
      locates the parent folder -- exactly one dataset (--source_dir) is
      processed per run, not all subfolders.
  python batch_process_datasets.py [--datasets_dir DIR] [--only A,B,C]
      batch mode: process ALL subfolders of the datasets directory (or a
      comma-separated subset with --only), in-process with progress reporting
""",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--source_dir",
        nargs="?",
        default="Fe12Co4N2",
        help="Subfolder name under the datasets directory; exactly this one dataset is processed (default: Fe12Co4N2)",
    )
    parser.add_argument(
        "--datasets_dir",
        nargs="?",
        default=None,
        help="Parent directory containing the dataset subfolders (default: ./uppsala-data/data "
        "if present, else ./datasets). Does NOT trigger batch processing -- use "
        "batch_process_datasets.py to process all subfolders",
    )
    parser.add_argument(
        "--cif",
        choices=["auto", "on", "off"],
        default="off",
        help="Embed structure.cif as inline NOMAD run section (3-D structure preview): "
        "'off' (default) = never embed it, chemical_formula from the folder name is used; "
        "'auto' = embed if structure.cif exists; 'on' = require it",
    )
    parser.add_argument(
        "--validate",
        action="store_true",
        help="After generating .h5 + .archive.yaml, validate them locally with the real "
        "NOMAD parser + normalizer chain (scripts/validate_archive_locally.py in the "
        "opt-in 'nomad-test' pixi env — first run: pixi install -e nomad-test). "
        "Stages a temp dir with just this dataset's .archive.yaml + .h5 (+ cif) so only "
        "this dataset is validated. Exits non-zero if validation fails.",
    )
    parser.add_argument(
        "--no-zip",
        action="store_true",
        help="Do not build the upload zip (the NOMAD uploader sends .h5/.archive.yaml "
        "directly; the zip duplicates the whole raw tree)",
    )
    parser.add_argument(
        "--skip-if-unchanged",
        action="store_true",
        help="Skip when .h5/.archive.yaml/zip are newer than the source folder and the "
        "generating scripts (rerun would not change anything)",
    )
    return parser


def process_dataset(subfolder, datasets_dir=None, cif="off", validate=False, make_zip=True, skip_if_unchanged=False):
    """Process ONE dataset subfolder: build <name>.h5 + <name>.archive.yaml (+ zip).

    Callable in-process (batch_process_datasets.py imports it), so the heavy
    mammos_entity/ontology import happens once per worker process instead of
    once per dataset when running as a subprocess.
    """
    datasets_dir = resolve_datasets_dir(datasets_dir)
    print(f"Datasets directory: {os.path.abspath(datasets_dir)}", flush=True)
    subfolder_path = os.path.join(datasets_dir, subfolder)
    if skip_if_unchanged and outputs_up_to_date(datasets_dir, subfolder, make_zip):
        print(f"Skip {subfolder}: .h5/.archive.yaml/zip are up to date", flush=True)
        return
    if not os.path.isdir(subfolder_path):
        raise RuntimeError(f"{subfolder_path} is not a valid directory.")

    from packages import check_file_and_folder_structure as cffs

    structure_ok = cffs.check_dataset_structure(subfolder_path)
    if structure_ok is False:
        raise RuntimeError(f"dataset '{subfolder_path}' failed the structure validation.")

    # Whether to embed the cif as an inline run section (structure preview)
    cif_path = os.path.join(subfolder_path, "structure.cif")
    use_cif = cif == "on" or (cif == "auto" and os.path.isfile(cif_path))
    if cif == "on" and not os.path.isfile(cif_path):
        raise RuntimeError(f"--cif on but no structure.cif in {subfolder_path}")
    if not use_cif:
        print(
            "cif not embedded (--cif off or no structure.cif): "
            "chemical_formula from the folder name will be used instead."
        )

    h5_file = os.path.join(datasets_dir, f"{subfolder}.h5")
    yaml_file = os.path.join(datasets_dir, f"{subfolder}.archive.yaml")

    # Create uploads directory at the same level as datasets
    uploads_dir = os.path.join(os.path.dirname(datasets_dir) or ".", "uploads")
    os.makedirs(uploads_dir, exist_ok=True)
    zip_filename = os.path.join(uploads_dir, f"{subfolder}_archive.zip")

    # Build the .h5 IN-PROCESS: convert_UU_data_to_h5.convert() is import-safe,
    # so the heavy mammos_entity/ontology import is paid once per process,
    # not once per dataset (was: subprocess per dataset, ~22 s import each).
    from convert_UU_data_to_h5 import convert

    print(f"Converting {subfolder_path} -> {h5_file}", flush=True)
    convert(subfolder_path, output_file=h5_file)

    # Compute the values for the archive fields
    from packages import data_tests_functions as dtf
    from packages import nomad_archive_extras as nae

    intrinsic_file = os.path.join(subfolder_path, "intrinsic_properties.yaml")
    props = None
    if cffs.is_uppsala_structure(subfolder_path) and os.path.isfile(intrinsic_file):
        # New uppsala-data layout: take the derived intrinsic properties
        # (Js, Ms, Ku, Tc) directly from intrinsic_properties.yaml, using the
        # mammos-entity names/labels/units as-is (Ku stays in MJ/m^3).
        props = dtf.read_intrinsic_properties(intrinsic_file)
        js = props.get("Js", {}).get("value")
        ku = props.get("Ku", {}).get("value")  # MJ/m^3
        tc = props.get("Tc", {}).get("value")
        ms = props.get("Ms", {}).get("value")
        print(
            f"From intrinsic_properties.yaml: Js={js} T, Ms={ms} kA/m, "
            f"Ku={ku} MJ/m^3, Tc={tc} K"
        )
    else:
        # Old GS/Jij/MC layout: compute the values from the raw output files.
        A_0, A_300, K_300, _js_300, Js_0 = dtf.compute_exchange_and_anisotropy_constants(
            os.path.join(subfolder_path, "MC"),
            dtf.find_line_val_dict(
                os.path.join(subfolder_path, "GS/x/out_last"),
                "Total moment [J=L+S] (mu_B):",
            ),
            dtf.compute_anisotropy_constant(
                os.path.join(subfolder_path, "GS"),
                [d for d in os.listdir(os.path.join(subfolder_path, "GS")) if len(d) == 1],
                dtf.get_unit_cell_volume(os.path.join(subfolder_path, "GS/x/out_last")),
            ),
            dtf.get_unit_cell_volume(os.path.join(subfolder_path, "GS/x/out_last")),
            plot_Js=False,
        )
        # Old layout computes K_300 in J/m^3; the template quantity Ku uses MJ/m^3
        js = Js_0
        ku = K_300 / 1e6 if K_300 is not None else None
        tc = None
        ms = None

    def rnd(value):
        if value is None or value == 0:
            return value
        return dtf.round_to_significant_digits(value, 4)

    # Create the archive.yaml from the template (structured fill)
    import yaml

    template = os.path.join(SCRIPT_DIR, "UU_template.archive.yaml")
    with open(template, "r") as f:
        doc = yaml.safe_load(f)
    data = doc["data"]
    if not use_cif:
        # No embedded structure: set the ELN Chemical base section's
        # chemical_formula (from the folder name). Its normalize() populates
        # results.material server-side (elements + formula formats), which
        # fills the Overview Material section and enables element search —
        # the same mechanism as in the original/initial UU uploads.
        # (Do NOT write `results` directly into the archive.)
        formula = nae.chemical_formula_from_name(subfolder)
        data["chemical_formula"] = formula
        import re

        if not re.fullmatch(r"([A-Z][a-z]?[0-9.]*)+", formula):
            print(
                f"Warning: folder name '{subfolder}' -> formula '{formula}' does not "
                "look like a plain chemical formula; NOMAD may not parse it."
            )
        # Elements alongside chemical_formula (both from the folder name; no
        # conflict — the ELN Chemical base only reads chemical_formula).
        # Written as a comma-separated STRING, not a list: nomad-lab 2.0.1
        # HDF5Normalizer.normalize() applies re.match to every str-typed
        # quantity value of this section and crashes on list values
        # ("expected string or bytes-like object, got 'list'"), which aborts
        # the whole section normalize (hdf5 fill + formula->material).
        try:
            data["elements"] = ", ".join(nae.elements_from_formula(formula))
        except ValueError as e:
            print(f"Warning: could not derive elements from '{formula}': {e}")
    data["name"] = f"UU-DFT+MC-{subfolder}"
    data["short_name"] = f"UU-{subfolder}"
    # UU-relevant classification tags only (mapped to results.eln.tags by
    # ElnBaseSection.normalize, searchable in the NOMAD 2.0 Entries app).
    # Scalar comma-separated string, NOT a list: nomad-lab 2.0.1 crashes on
    # list-valued quantities in this section (HDF5Normalizer re.match and
    # apply_archive_metadata `if not values`), which would abort the whole
    # section normalize.
    data["tags"] = "MaMMoS, DFT, RSPt, UppASD, Monte Carlo, spin dynamics"
    sub_sections = doc["definitions"]["sections"]["Simulation_data_from_UU"]["sub_sections"]
    intr_quantities = sub_sections["intrinsic_properties"]["section"]["quantities"]

    # Link the uploaded .h5 as data_file; intrinsic quantities present in the
    # h5 are referenced via m_annotations.hdf5.path (filled by the
    # HDF5Normalizer server-side) and get no inline value here. They live in
    # the non-repeating 'intrinsic_properties' sub-section (display grouping;
    # non-repeating is required for value links to hit the single instance).
    data["data_file"] = os.path.basename(h5_file)
    h5_map = nae.h5_results_map(h5_file)
    for q, val in {"Js": js, "Ku": ku, "Tc": tc, "Ms": ms}.items():
        if q in h5_map:
            intr_quantities[q]["m_annotations"] = {"hdf5": {"path": h5_map[q]}}
        else:
            data.setdefault("intrinsic_properties", {})[q] = rnd(val)
    if props is not None:
        data["mammos_entities"] = nae.mammos_entity_records(props)
    else:
        data["mammos_entities"] = nae.records_for_computed(js, ku)

    # Fill quantity descriptions and the entry description from the mammos
    # files / ontology (not hardcoded in the template).
    if props is not None:
        for q in ["Js", "Ku", "Tc", "Ms"]:
            entry = props.get(q, {})
            intr_quantities[q]["description"] = nae.ontology_description(
                entry.get("ontology_label") or "",
                entry.get("ontology_iri") or "",
                entry.get("description") or "",
            )
        yaml_desc = nae.mammos_yaml_description(intrinsic_file)
        if yaml_desc:
            data["description"] = f"{data.get('description') or ''}\n{yaml_desc}".strip()
    else:
        for r in data["mammos_entities"]:
            if r["value_key"] in intr_quantities:
                intr_quantities[r["value_key"]]["description"] = nae.ontology_description(
                    r["ontology_label"], r["ontology_iri"], r["description"]
                )

    # Temperature-dependent curves as value-linked quantities inside one
    # NON-REPEATING sub-section per UppASD run ('thermal_MC_<n>', declared in
    # the template; extra run slots are added dynamically here). Each column
    # quantity carries its own m_annotations.hdf5.path (/thermal_MC_<n>/<col>)
    # and no inline value. Non-repeating is required: create_custom_mapping()
    # resolves a sub-section path with m_get_sub_section(sub_section, -1),
    # which for a REPEATING sub-section is only the LAST instance — with
    # several MC runs a shared path would map every instance to the same
    # curve (verified with example_hdf5_repeating_link/). Non-repeating
    # sub-sections have exactly one instance, so each run's card is filled
    # from its own h5 path.
    uppasd_dir = os.path.join(subfolder_path, "UppASD")
    plot_annotations = []
    if os.path.isdir(uppasd_dir):
        for mc in sorted(os.listdir(uppasd_dir)):
            csv_path = os.path.join(uppasd_dir, mc, "thermal.csv")
            if not (mc.startswith("MC_") and os.path.isfile(csv_path)):
                continue
            _thermal_df, tmeta = dtf.read_thermal_csv(csv_path)
            slot = sub_sections.setdefault(
                f"thermal_{mc}", {"repeats": False, "section": {"quantities": {}}}
            )
            slot_quantities = slot["section"]["quantities"]
            # Instantiate the sub-section in data: (as in the to-nomad
            # advanced_curves example) so the 2.0 UI creates the card.
            data[f"thermal_{mc}"] = {}
            # One plot PER VARIABLE per run, declared on the TOP-LEVEL section
            # (PlotSection is listed before HDF5Normalizer there, so figures
            # are computed AFTER the h5 fill; references point into the
            # sub-section as '#thermal_<mc>/<col>'). Each figure has a single
            # y quantity, so its y-axis label names that quantity and unit —
            # plotting all columns into one figure would mislabel the shared
            # y-axis (e.g. "Js (T)" for an Ms trace).
            cols = list(tmeta["columns"])
            plot_cols = [c for c in cols if c != "T"]
            for i, col in enumerate(plot_cols):
                col_unit = tmeta["units"].get(col) or ""
                plot_annotations.append(
                    {
                        "method": "line",
                        "x": f"#thermal_{mc}/T",
                        "y": f"#thermal_{mc}/{col}",
                        "label": f"{mc}: {col} vs T",
                        "open": i == 0,
                        "layout": {
                            "title": {"text": f"{mc} — {col} vs T"},
                            "xaxis": {"title": {"text": "T (K)"}},
                            "yaxis": {
                                "title": {
                                    "text": f"{col} ({col_unit})" if col_unit else col
                                }
                            },
                        },
                    }
                )
            for col in cols:
                unit = tmeta["units"].get(col) or ""
                label = tmeta["ontology_labels"].get(col, "")
                iri = tmeta["ontology_iris"].get(col, "")
                desc = tmeta["descriptions"].get(col, "")
                q_def = {
                    "type": "np.float32",
                    "shape": ["*"],
                    "m_annotations": {"hdf5": {"path": f"/thermal_{mc}/{col}"}},
                    "description": nae.ontology_description(label, iri, desc),
                }
                if unit:
                    q_def["unit"] = unit
                    q_def["defaultDisplayUnit"] = unit
                slot_quantities[col] = q_def
                data.setdefault("mammos_entities", []).append(
                    {
                        "name": f"{mc}_{col}",
                        "value_key": f"{mc}_{col}",
                        "source_type": "Entity",
                        "ontology_label": label,
                        "ontology_iri": iri,
                        "unit": unit,
                        "description": desc,
                    }
                )

    if plot_annotations:
        doc["definitions"]["sections"]["Simulation_data_from_UU"]["m_annotations"] = {
            "plotly_express": plot_annotations
        }

    # Embed the crystal structure as an inline top-level run section (parsed
    # locally with ASE), so NOMAD shows a 3-D structure preview in the entry
    # overview (server-side OptimadeNormalizer via metadata.domain=dft).
    # The .cif itself is shipped in the zip as raw data (see below).
    if use_cif:
        doc["run"] = [nae.structure_run_section(cif_path)]
        # Do not clobber the template's metadata block (comment/references):
        # only ensure the domain hint is set.
        doc.setdefault("metadata", {})["domain"] = "dft"
        # Do NOT keep chemical_formula together with the inline run section:
        # the Chemical base section would derive `elements` from the formula,
        # colliding with the system-derived composition of the run section
        # (server-side ResultsNormalizer error: "Could not populate
        # compositional data as 'elements' is already defined"). The
        # composition is derived from the embedded structure instead.
        data.pop("chemical_formula", None)
        data.pop("elements", None)

    with open(yaml_file, "w") as f:
        yaml.safe_dump(doc, f, sort_keys=False, allow_unicode=True)
    print(f"Created {yaml_file}")
    print(
        f"Js: {rnd(js)} T, Ku: {rnd(ku)} MJ/m^3, "
        f"Tc: {rnd(tc)} K, Ms: {rnd(ms)} kA/m"
    )

    if validate:
        # Level-1 local validation with the REAL NOMAD parser + normalizer
        # chain (scripts/validate_archive_locally.py, opt-in nomad-test env).
        # Stage a temp dir with ONLY this dataset's files — the archive's
        # parent dir (uppsala-data/data) holds all 23 datasets and would be
        # staged wholesale otherwise.
        import shutil
        import tempfile

        nomad_test_python = os.path.join(
            SCRIPT_DIR, ".pixi", "envs", "nomad-test", "bin", "python"
        )
        if not os.path.exists(nomad_test_python):
            raise RuntimeError(
                "--validate needs the opt-in nomad-test pixi env. "
                "Run once: pixi install -e nomad-test"
            )
        with tempfile.TemporaryDirectory() as stage:
            staged_yaml = os.path.join(stage, os.path.basename(yaml_file))
            shutil.copy(yaml_file, staged_yaml)
            shutil.copy(h5_file, os.path.join(stage, os.path.basename(h5_file)))
            if use_cif and os.path.isfile(cif_path):
                shutil.copy(cif_path, os.path.join(stage, os.path.basename(cif_path)))
            validator = os.path.join(SCRIPT_DIR, "scripts", "validate_archive_locally.py")
            json_out = os.path.join(datasets_dir, f"{subfolder}.validated.json")
            cmd = [nomad_test_python, validator, staged_yaml, "--json", json_out]
            print(f"Local validation: {' '.join(cmd)}")
            result = subprocess.run(cmd)
        if result.returncode != 0:
            raise RuntimeError(f"Local validation FAILED for {subfolder} (normalized archive: {json_out})")
        print(f"Local validation OK for {subfolder} (normalized archive: {json_out})")

    if make_zip:
        _write_zip(zip_filename, h5_file, yaml_file, subfolder_path, subfolder)


def main():
    import sys as _sys

    try:
        _sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass
    args = _build_arg_parser().parse_args()
    try:
        process_dataset(
            args.source_dir,
            args.datasets_dir,
            cif=args.cif,
            validate=args.validate,
            make_zip=not args.no_zip,
            skip_if_unchanged=args.skip_if_unchanged,
        )
    except RuntimeError as e:
        print(f"Error: {e}")
        _sys.exit(1)


if __name__ == "__main__":
    main()
