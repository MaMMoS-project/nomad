import os
import tempfile
import unittest

from packages.data_tests_functions import (
    interpolate_thermal_property,
    read_intrinsic_properties,
    read_thermal_csv,
)

SAMPLE_CSV = """# mammos csv v3
#----------------------------------------
# Temperature-dependent quantities computed with UppASD
#----------------------------------------
ThermodynamicTemperature,SpontaneousMagneticPolarization
,Computed as derivative dE/dT.
https://w3id.org/emmo#EMMO_affe07e4_e9bc_4852_86c6_69e26182a17f,https://w3id.org/emmo/domain/magnetic-materials#EMMO_db6f7b13-1f1d-584f-9d73-47939b86a7cd
K,T
T,Js
0.0,1.0
300.0,0.9
600.0,0.6
"""

# mammos csv v4 (mammos-entity >= 0.15, uppsala-data 1.0.0): all metadata rows
# commented, with an extra ontology-IRI row: label, description, ontology IRI,
# entity IRI, unit.
SAMPLE_CSV_V4 = """# mammos csv v4
#----------------------------------------
# Temperature-dependent quantities computed with UppASD
#----------------------------------------
#ThermodynamicTemperature,SpontaneousMagneticPolarization
#,Computed as derivative dE/dT.
#https://w3id.org/emmo/domain/magnetic-materials/0.0.6,https://w3id.org/emmo/domain/magnetic-materials/0.0.6
#https://w3id.org/emmo#EMMO_affe07e4_e9bc_4852_86c6_69e26182a17f,https://w3id.org/emmo/domain/magnetic-materials#MagMO_db6f7b13-1f1d-584f-9d73-47939b86a7cd
#K,T
T,Js
0.0,1.0
300.0,0.9
600.0,0.6
"""

SAMPLE_YAML_V2 = """# mammos yaml v2
metadata: null
description: Intrinsic magnetic properties computed with RSPt and UppASD.
data:
  Js:
    ontology_label: SpontaneousMagneticPolarization
    description: ''
    ontology_iri: https://w3id.org/emmo/domain/magnetic-materials#EMMO_db6f7b13-1f1d-584f-9d73-47939b86a7cd
    unit: T
    value: 1.777
"""

SAMPLE_YAML_V3 = """# mammos yaml v3
metadata: null
description: Intrinsic magnetic properties computed with RSPt and UppASD.
data:
  Js:
    label: SpontaneousMagneticPolarization
    description: ''
    ontology: https://w3id.org/emmo/domain/magnetic-materials/0.0.6
    iri: https://w3id.org/emmo/domain/magnetic-materials#MagMO_db6f7b13-1f1d-584f-9d73-47939b86a7cd
    unit: T
    value: 1.777
"""


class TestReadThermalCsv(unittest.TestCase):
    def _write(self, tmp):
        path = os.path.join(tmp, "thermal.csv")
        with open(path, "w") as f:
            f.write(SAMPLE_CSV)
        return path

    def test_columns_and_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            df, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(meta["columns"], ["T", "Js"])
        self.assertEqual(list(df.columns), ["T", "Js"])
        self.assertEqual(len(df), 3)

    def test_ontology_meta(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(meta["ontology_labels"]["T"], "ThermodynamicTemperature")
        self.assertEqual(meta["ontology_labels"]["Js"], "SpontaneousMagneticPolarization")
        self.assertTrue(meta["ontology_iris"]["Js"].startswith("https://w3id.org/emmo"))
        self.assertEqual(meta["units"]["T"], "K")
        self.assertEqual(meta["units"]["Js"], "T")
        self.assertEqual(meta["descriptions"]["Js"], "Computed as derivative dE/dT.")

    def test_comment_strips_separator_lines(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(
            meta["comment"],
            "mammos csv v3\nTemperature-dependent quantities computed with UppASD",
        )

    def test_interpolate(self):
        with tempfile.TemporaryDirectory() as tmp:
            df, _ = read_thermal_csv(self._write(tmp))
        self.assertAlmostEqual(interpolate_thermal_property(df, "Js", 300.0), 0.9)
        self.assertAlmostEqual(interpolate_thermal_property(df, "Js", 450.0), 0.75)


class TestReadThermalCsvV4(unittest.TestCase):
    def _write(self, tmp, content=SAMPLE_CSV_V4):
        path = os.path.join(tmp, "thermal.csv")
        with open(path, "w") as f:
            f.write(content)
        return path

    def test_columns_and_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            df, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(meta["columns"], ["T", "Js"])
        self.assertEqual(list(df.columns), ["T", "Js"])
        self.assertEqual(len(df), 3)

    def test_ontology_meta(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(meta["ontology_labels"]["Js"], "SpontaneousMagneticPolarization")
        self.assertEqual(
            meta["ontology_iris"]["Js"],
            "https://w3id.org/emmo/domain/magnetic-materials#MagMO_db6f7b13-1f1d-584f-9d73-47939b86a7cd",
        )
        self.assertEqual(
            meta["ontologies"]["Js"],
            "https://w3id.org/emmo/domain/magnetic-materials/0.0.6",
        )
        self.assertEqual(meta["units"]["T"], "K")
        self.assertEqual(meta["descriptions"]["Js"], "Computed as derivative dE/dT.")

    def test_comment_excludes_metadata_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, meta = read_thermal_csv(self._write(tmp))
        self.assertEqual(
            meta["comment"],
            "mammos csv v4\nTemperature-dependent quantities computed with UppASD",
        )


class TestReadIntrinsicProperties(unittest.TestCase):
    def _check(self, content):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "intrinsic_properties.yaml")
            with open(path, "w") as f:
                f.write(content)
            props = read_intrinsic_properties(path)
        self.assertEqual(props["Js"]["value"], 1.777)
        self.assertEqual(props["Js"]["unit"], "T")
        self.assertEqual(props["Js"]["ontology_label"], "SpontaneousMagneticPolarization")
        self.assertTrue(props["Js"]["ontology_iri"].startswith("https://w3id.org/emmo"))

    def test_yaml_v2_keys(self):
        self._check(SAMPLE_YAML_V2)

    def test_yaml_v3_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "intrinsic_properties.yaml")
            with open(path, "w") as f:
                f.write(SAMPLE_YAML_V3)
            props = read_intrinsic_properties(path)
        self._check(SAMPLE_YAML_V3)
        self.assertEqual(
            props["Js"]["ontology"],
            "https://w3id.org/emmo/domain/magnetic-materials/0.0.6",
        )


if __name__ == "__main__":
    unittest.main()
