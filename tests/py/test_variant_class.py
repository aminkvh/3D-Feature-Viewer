"""2.3.1 variant classification: conflicting submissions -> uncertain, the clinical flag (underlined labels), the hotspot
case set (clinical pathogenic only by default; + predicted deleterious with the switch) and its share-state key.
JS twin: tests/js/variant-class.test.js; tests/parity compares the classifier outputs."""
import json
import os
import unittest

from test_core_baseline import core, FIXTURE

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def sig(*ts):
    return {"clinicalSignificances": [{"type": t} for t in ts]}


class Consequence(unittest.TestCase):
    def test_conflicting_is_uncertain(self):
        f = core._classify_consequence
        self.assertEqual(f(sig("Pathogenic", "Benign")), "Uncertain significance")
        self.assertEqual(f(sig("Likely pathogenic", "Likely benign")), "Uncertain significance")
        self.assertEqual(f(sig("Conflicting interpretations of pathogenicity")), "Uncertain significance")
        self.assertEqual(f(sig("Pathogenic", "Variant of uncertain significance")), "Likely pathogenic or pathogenic")
        self.assertEqual(f(sig("Likely benign", "Variant of uncertain significance")), "Likely benign or benign")
        self.assertEqual(f({"predictions": [{"predictionValType": "deleterious"}]}), "Predicted deleterious")

    def test_clinical_flag(self):
        self.assertTrue(core._has_clinical_call(sig("Pathogenic")))
        self.assertTrue(core._has_clinical_call(sig("Variant of uncertain significance")))
        self.assertFalse(core._has_clinical_call(sig("Risk factor")))
        self.assertFalse(core._has_clinical_call({"predictions": [{"predictionValType": "deleterious"}]}))
        with open(FIXTURE, encoding="utf-8") as fh:
            vs = core._extract_variants(json.load(fh), None)
        self.assertTrue(all(isinstance(v["clinical"], bool) for v in vs))
        pred = [v for v in vs if v["consequence"] == "Predicted deleterious"]
        self.assertTrue(pred and not any(v["clinical"] for v in pred))

    def test_annotation_rows_carry_underline(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            vs = core._extract_variants(json.load(fh), None)
        rows = core._ann_build({"variants": vs}, "var")
        pub = [core._ann_public(r) for r in rows]
        self.assertEqual([r["u"] for r in pub], [int(v["clinical"]) for v in vs])


class HotspotCases(unittest.TestCase):
    VARS = [{"position": 1, "consequence": "Likely pathogenic or pathogenic"},
            {"position": 2, "consequence": "Predicted deleterious"},
            {"position": 3, "consequence": "Likely benign or benign"},
            {"position": 2, "consequence": "Likely benign or benign"}]

    def tearDown(self):
        core.HOTSPOT_SETTINGS["predicted"] = False

    def test_default_is_clinical_only(self):
        self.assertFalse(core.HOTSPOT_SETTINGS["predicted"])
        self.assertEqual(core._hotspot_classes(self.VARS), ([1], [3, 2]))

    def test_switch_adds_predicted(self):
        self.assertEqual(core._hotspot_classes(self.VARS, True), ([1, 2], [3]))
        core.HOTSPOT_SETTINGS["predicted"] = True
        self.assertEqual(core._hotspot_classes(self.VARS), ([1, 2], [3]))
        self.assertEqual(core._hotspot_classes(self.VARS, False), ([1], [3, 2]))


class StateKey(unittest.TestCase):
    def test_optional_true_only(self):
        base = {"v": 1, "acc": "P04637"}
        self.assertNotIn("hotspotPred", core.state_decode(core.state_encode(base)))
        self.assertTrue(core.state_decode(core.state_encode(dict(base, hotspotPred=True)))["hotspotPred"])
        self.assertEqual(core.state_encode(dict(base, hotspotPred=False)), core.state_encode(base))
        with self.assertRaises(Exception) as cm:
            core.state_encode(dict(base, hotspotPred="yes"))
        self.assertIn("hotspotPred", str(cm.exception))


class VmdWiring(unittest.TestCase):
    def test_command_registered_and_defined(self):
        rd = lambda n: open(os.path.join(ROOT, "plugins", "vmd", n), encoding="latin-1").read()
        self.assertIn("ufv_hotspot_pred", rd("ufv_vmd.tcl"))
        cmds = rd("ufv_commands.tcl")
        self.assertIn("proc ufv_hotspot_pred ", cmds)
        self.assertIn("dict set a hotspot_pred $::ufv::hotspot_pred", cmds)
        self.assertIn("hotspotPred", cmds)
        self.assertIn("::ufv::gui::on_hotpred", rd("ufv_gui.tcl"))


if __name__ == "__main__":
    unittest.main()
