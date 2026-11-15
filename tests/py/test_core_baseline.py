import importlib.util
import json
import os
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIXTURE = os.path.join(ROOT, "tests", "fixtures", "P04637_variation_slice.json")


def load_core():
    spec = importlib.util.spec_from_file_location("ufv_core", os.path.join(ROOT, "plugins", "ufv_core.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


core = load_core()


class CoreBaseline(unittest.TestCase):
    def test_classify_af_ultra_rare(self):
        self.assertEqual(core._classify_af(5e-5), "Ultra-rare (<0.01%)")

    def test_extract_variants_fixture(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        variants = core._extract_variants(variation, None)
        self.assertEqual(len(variants), 30)
        self.assertTrue(any(v["clinVarReview"] for v in variants))
        self.assertTrue(any(v["afBin"] != "No gnomAD frequency" for v in variants))


if __name__ == "__main__":
    unittest.main()
