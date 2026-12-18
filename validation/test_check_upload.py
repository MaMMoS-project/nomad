"""Offline unit tests for check_upload.py — mocked HTTP, no token or network needed.

Run:  python -m unittest test_check_upload.py   (from validation/)
"""

import unittest
from unittest.mock import patch

import check_upload as cu


class FakeResp:
    def __init__(self, status_code, payload=None, text=""):
        self.status_code = status_code
        self._payload = payload
        self.text = text

    def json(self):
        return self._payload


class TestHttpGet(unittest.TestCase):
    def test_404_returns_none(self):
        with patch.object(cu.requests, "get", return_value=FakeResp(404)):
            self.assertIsNone(cu.http_get("uploads/x"))

    def test_401_fails_fast(self):
        with patch.object(cu.requests, "get", return_value=FakeResp(401)):
            with self.assertRaises(RuntimeError):
                cu.http_get("uploads/x", retries=8)

    def test_429_then_200(self):
        with patch.object(cu.requests, "get",
                          side_effect=[FakeResp(429), FakeResp(200, {"data": 1})]), \
                patch.object(cu.time, "sleep"):
            r = cu.http_get("uploads/x")
            self.assertEqual(r.json(), {"data": 1})

    def test_200(self):
        with patch.object(cu.requests, "get", return_value=FakeResp(200, {"ok": True})):
            self.assertEqual(cu.get("uploads/x"), {"ok": True})


class TestReport(unittest.TestCase):
    def test_summary_table_and_links(self):
        results = [{
            "group": "G", "label": "L", "pid": "abc123",
            "summary": {"name": "n", "status": "SUCCESS", "doi": "10.1/x",
                        "files": 3, "root_yamls": 1, "entries": {"SUCCESS": 1}},
            "major": ["something broke"], "minor": [],
        }]
        import tempfile, pathlib
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "r.md"
            cu.write_report(results, str(p))
            text = p.read_text()
        self.assertIn("| Partner | Label | Upload |", text)
        self.assertIn("https://nomad-lab.eu/prod/v1/gui/user/uploads/upload/id/abc123", text)
        self.assertIn("[10.1/x](https://doi.org/10.1/x)", text)
        self.assertIn("**MAJOR**: something broke", text)
        self.assertIn("| FAIL |", text)


if __name__ == "__main__":
    unittest.main()
