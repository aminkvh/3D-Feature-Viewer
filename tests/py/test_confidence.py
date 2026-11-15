import unittest

from test_core_baseline import core


class ConfidenceTests(unittest.TestCase):
    def test_default(self):
        self.assertEqual(core.PLDDT_FADE_DEFAULT, 70)

    def test_af_fades(self):
        self.assertTrue(core.is_low_confidence(55, "AlphaFold"))
        self.assertFalse(core.is_low_confidence(85, "AlphaFold"))
        self.assertFalse(core.is_low_confidence(70, "AlphaFold"))
        self.assertTrue(core.is_low_confidence(69.9, "alphafold"))
        self.assertTrue(core.is_low_confidence(60, "predicted"))
        self.assertFalse(core.is_low_confidence(60, "AlphaFold", 50))

    def test_no_fade_for_experimental(self):
        self.assertFalse(core.is_low_confidence(20, "PDB"))
        self.assertFalse(core.is_low_confidence(20, "custom"))
        self.assertFalse(core.is_low_confidence(None, "AlphaFold"))

    def test_facet(self):
        self.assertEqual(core.parse_plddt_facet("plddt:<70"), ("<", 70.0))
        self.assertEqual(core.parse_plddt_facet("plddt:>=70"), (">=", 70.0))
        self.assertIsNone(core.parse_plddt_facet("plddt:foo"))
        self.assertTrue(core.plddt_facet_match(("<", 70.0), 54))
        self.assertFalse(core.plddt_facet_match(("<", 70.0), 70))
        self.assertTrue(core.plddt_facet_match((">=", 70.0), 70))
        self.assertFalse(core.plddt_facet_match(("<", 70.0), None))
        self.assertFalse(core.plddt_facet_match((">=", 70.0), None))

    def test_tag(self):
        self.assertEqual(core.confidence_tag(54.2), "low confidence (pLDDT 54)")

    def test_effective_and_faded(self):
        pl = {1: 40.0, 2: 69.9, 3: 70.0, 4: 90.0}
        self.assertEqual(core.faded_positions(pl, "AlphaFold"), {1, 2})
        self.assertEqual(core.faded_positions(pl, "AlphaFold", {"on": True, "thr": 50}), {1})
        self.assertEqual(core.faded_positions(pl, "AlphaFold", {"on": False}), set())
        self.assertEqual(core.faded_positions(pl, "PDB"), set())
        self.assertEqual(core.faded_positions(pl, "custom", {"on": True}), {1, 2})      # explicit on = treat as predicted
        self.assertEqual(core.confidence_parse("on", "50"), (True, 50.0))
        self.assertEqual(core.confidence_parse("off"), (False, None))
        self.assertEqual(core.confidence_parse(), (None, None))
        with self.assertRaises(ValueError):
            core.confidence_parse("maybe")

    def test_explicit_on_refused_for_fetched_pdb(self):
        pl = {1: 40.0}
        self.assertEqual(core.faded_positions(pl, "PDB", {"on": True}), set())
        self.assertEqual(core.faded_positions(pl, "pdb", {"on": True}), set())
        self.assertIsNone(core.plddt_data_source("PDB", {"on": True}))
        self.assertEqual(core.faded_positions(pl, "custom", {"on": True}), {1})     # user file: B read as pLDDT
        self.assertEqual(core.faded_positions(pl, "custom"), set())

    def test_search_facet(self):
        rows = [{"id": "var:0", "cat": "var", "pos": 1, "end": 1, "pts": [1], "hay": "a", "label": "", "f": {}},
                {"id": "var:1", "cat": "var", "pos": 4, "end": 4, "pts": [4], "hay": "b", "label": "", "f": {}},
                {"id": "lig:ZN", "cat": "lig", "pos": None, "end": None, "pts": [], "hay": "zn", "label": "", "f": {}}]
        pl = {1: 40.0, 4: 90.0}
        self.assertEqual(core.ann_search(rows, "plddt:<70", pl), ["var:0"])
        self.assertEqual(core.ann_search(rows, "plddt:>=70", pl), ["var:1"])
        self.assertEqual(core.ann_search(rows, "plddt:<70", None), [])      # experimental: no pLDDT -> no match
        self.assertEqual(core.ann_search(rows, "plddt:>=70", None), [])

    def test_backend_op(self):
        geom = [{"uniPos": 1, "chain": "A", "resi": 1, "b": 40.0}, {"uniPos": 2, "chain": "A", "resi": 2, "b": 90.0}]
        r = core._op_confidence({"geom": geom, "source": "AlphaFold", "mode": "auto", "thr": "", "key": "t1"})
        self.assertEqual((r["faded"], r["enabled"], r["thr"]), ([1], True, 70))
        self.assertIn("t1", core._PLDDT_STORE)
        r = core._op_confidence({"geom": geom, "source": "PDB", "mode": "auto", "thr": "", "key": "t1"})
        self.assertEqual((r["faded"], r["enabled"]), ([], False))
        self.assertNotIn("t1", core._PLDDT_STORE)               # experimental: facet has nothing to match
        r = core._op_confidence({"geom": geom, "source": "custom", "mode": "on", "thr": "50", "key": "t1"})
        self.assertEqual(r["faded"], [1])

    def test_report_tag_line(self):
        rep = {"uid": "P", "pos": 5, "aa": "S", "ptms": [], "sites": [], "domains": [], "variants": [],
               "amMean": None, "amProfile": [], "confTag": core.confidence_tag(39.3)}
        self.assertIn("low confidence (pLDDT 39)", core.format_report(rep))


if __name__ == "__main__":
    unittest.main()
