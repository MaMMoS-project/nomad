# nomad-lab 2.0.1: spurious "truth value of an array" warnings from PlotSection on h5-linked array quantities

Audience: NOMAD developers / community. Reported 2026-12-10 against
nomad-lab 2.0.1 (PyPI `nomad-lab==2.0.1`, deployed on nomad-lab.eu).

## Symptom

Every entry that uses a `plotly_express` annotation with `#...` references to
**array-valued** quantities (e.g. h5-linked curves) logs one warning per
resolved array reference during processing:

```json
{
  "normalizer": "MetainfoNormalizer",
  "event": "The truth value of an array with more than one element is ambiguous. Use a.any() or a.all()",
  "step": "MetainfoNormalizer",
  "level": "WARNING"
}
```

Example: an entry with 18 plot annotations (x and y each referencing a 17-point
array) logs 72 such warnings. Entries process successfully (SUCCESS, no
errors); the figures are stored correctly with real data.

## Root cause

`nomad/datamodel/metainfo/plot.py`, `resolve_plot_references()`:

```python
resolved_value = archive.m_resolve(f'{section.m_path()}/{value[1:]}')
if (
    resolved_value          # <-- bool() on a numpy array (size > 1) raises ValueError
    and resolved_value[0]
    and isinstance(resolved_value[0], datetime)
):
```

The `ValueError` is caught by the surrounding `except Exception as e:
logger.warning(e)` and logged. Because `resolved_value` is already assigned
when the exception is raised, `kwargs[key] = resolved_value` still runs
afterwards, so the plot data is unaffected — the warning is purely cosmetic.

## Reproduction

Minimal archive: a section with base sections
`nomad.datamodel.metainfo.plot.PlotSection` and
`nomad.datamodel.metainfo.basesections.HDF5Normalizer`, one array quantity
with `m_annotations.hdf5.path` pointing at a multi-point dataset in the
uploaded .h5, and one `plotly_express` annotation
`{"method": "line", "x": "#T", "y": "#Js"}`. Processing logs one warning per
array reference.

## Suggested fix

Guard with `is not None` / `len()` instead of truthiness, e.g.:

```python
if (
    resolved_value is not None
    and len(resolved_value) > 0
    and isinstance(resolved_value[0], datetime)
):
```

(same pattern appears twice in `resolve_plot_references`, once for list
values and once for `#`-string values).

## Impact

No functional impact — warnings only, figures contain the correct data.
Noise level scales with the number of plotted array points/references and
clutters the entry's warning list in the UI.
