# validation/ — read-only NOMAD upload checker

`check_upload.py` checks the MaMMoS uploads on nomad-lab.eu listed in
`projects.yaml` and reports findings grouped into **MAJOR** (errors, failed
entries, missing project acknowledgment) and **minor** (cosmetic / nice-to-have).

It is **strictly read-only**: only HTTP GET requests are made. It never uploads,
deletes, or modifies anything on NOMAD.

## Getting a NOMAD access token

1. Log in at https://nomad-lab.eu and create a personal access token (user menu → tokens).
2. Either save it to `~/.config/to-nomad/token` with `chmod 600`, or export it:
   `export NOMAD_CLIENT_ACCESS_TOKEN=...`

The token is never written to repo files, CLI args, or logs. `--help` works
without a token; the first real request fails fast with a clear message on
401/403 (missing/invalid/expired token).

## Setup (self-contained)

No other `upload_*` folder is needed. Either use the bundled pixi environment:

```bash
cd validation
pixi install                 # creates .pixi/envs/default (python + requests + pyyaml)
pixi run check               # = python check_upload.py  (all projects)
pixi run check-neel          # = python check_upload.py _6xvsS7rRPWIqZETGEAtuQ
```

or any Python 3.10+ environment with `requests` and `pyyaml`:

```bash
cd validation
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt   # same two packages as pixi.toml
```

## Usage

```bash
python check_upload.py                          # all projects in projects.yaml
python check_upload.py _6xvsS7rRPWIqZETGEAtuQ    # one upload (ad-hoc: works even if not in projects.yaml)
python check_upload.py --report findings.md     # markdown report (summary table + links) to findings.md
python check_upload.py --no-report              # stdout only
python check_upload.py --strict                 # exit code 1 if any MAJOR finding (CI gating)
python -m unittest test_check_upload.py         # offline unit tests (mocked HTTP, no token needed)
```

By default a markdown report is also written to
`/tmp/nomad_check_report_<timestamp>.md` (kept out of the repo on purpose).

## Configuration

`projects.yaml` is **gitignored** (personal). Create it from the template:

```bash
cp projects.yaml.template projects.yaml   # then edit the upload ids
```

It lists the uploads to check, grouped by partner (UU, IFW, NEEL, UWK):

```yaml
projects:
  UWK_example:
    UWK_NdCeFeB: t6zO-0ndQOmFZ3-6yvPBlQ   # published, doi:10.17172/nomad.m6xw-76fy
  IFW_example:
    IFW-4: i7GTVxXkSritS-G0b94q8g         # published, doi:10.17172/nomad.p7rx-pmxe
```

Uploads do **not** have to be published — any upload id works, the checker is
read-only and also reports unpublished/WIP uploads (the two template examples
just happen to be published). Per-project options are supported as a mapping,
e.g. `{id: <upload_id>, expect_subfolder_entries: false}`. If `projects.yaml`
is missing or invalid, the checker prints a help message pointing to the
template. Run `python check_upload.py --help` for usage.

Deliberately excluded uploads (test uploads, the 2025-06 initial-dataset batch,
already-published SmFeV, demos) are documented in comments at the bottom of the
template. Add new uploads (e.g. the planned UWK sensor-shapes upload,
placeholder `# UWK_sensor_shape`) by adding their upload id.

Current status of the MaMMoS uploads (checked 2026-12-17, read-only):
`MaMMoS_UU_final_dataset_2026` (`0soXVx2wRO-d2km1nWLQHA`) is published;
`MaMMoS_NEEL_final_dataset_2026` (`_6xvsS7rRPWIqZETGEAtuQ`) is processed and
unpublished pending NEEL's confirmation of the composition method.

## Scope / reuse by other projects and users

The checker is generic NOMAD tooling (read-only checks of any upload), but some
checks are currently **MaMMoS-specific by default**: the acknowledgment strings
`MaMMoS` + grant `101135546` and the project links `mammos-project.github.io` /
`github.com/mammos`. To reuse for another project, override them at the top of
`projects.yaml`:

```yaml
ack_strings: ["MyProject", "123456"]        # project name + grant/agreement id
project_links: ["myproject.org", "github.com/myproject"]
projects:
  ...
```

Everything else (status, entries vs yamls, README presence, reserved folder
`datasets`, `.archive.yaml` suffix rule, license, references, institutional
info, dataset bundling) is project-agnostic.

## What is checked

- upload `process_status`; known server-side failure signatures (Edit-metadata
  400s, see NOMAD discord) are tagged KNOWN, not actionable
- README.md present (minor) and containing the acknowledgment strings
  (default `MaMMoS` + grant `101135546`; major; also accepted in upload
  description or entry comments; configurable via `ack_strings`)
- published uploads bundled in a dataset (major if published but in no dataset)
- entry count vs root `.archive.yaml` count; `.archive.yaml` in subfolders
  (they become entries — templates must use another suffix, e.g. `.tmp`)
- reserved raw folder name `datasets` (graph-API token, GUI error)
- minor: hdf5 in `hdf_datasets/`, `packages/` converter code, `examples/`
  `.py`/`.ipynb`, license, entry comment/references, MaMMoS web/GitHub link,
  lab_id/institute in the entry yaml
