"""2.3.4 reference check: variant records whose wild type disagrees with the canonical sequence are dropped
(P14867 has NCI-TCGA records such as "G139T" at a methionine, i.e. a nucleotide change in the amino-acid fields).
JS twin: tests/js/variant-refcheck.test.js."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "plugins"))
import ufv_core  # noqa: E402


def v(begin, wt, alt, end=None):
    return {"type": "VARIANT", "begin": str(begin), "end": str(end or begin), "wildType": wt, "alternativeSequence": alt}


FEATURES = [
    v(1, "M", "V"),          # matches: kept
    v(3, "G", "T"),          # T at 3, record says G: dropped
    v(4, "AY", "P", 5),      # two-residue wild type that matches: kept
    v(4, "AK", "P", 5),      # two-residue wild type that does not: dropped
    v(11, "*", "Q"),         # stop-loss past the end: left to the existing handling (kept)
    v(12, "G", "C"),         # outside the sequence: not checked (kept)
    {"type": "VARIANT", "begin": "6", "end": "6", "alternativeSequence": "L"},   # no wild type: kept
]


class TestVariantRefCheck(unittest.TestCase):
    def test_mismatches_dropped(self):
        got = ["%s%d%s" % (x["wildType"], x["position"], x["mutant"])
               for x in ufv_core._extract_variants({"sequence": "MKTAYIAKQR", "features": FEATURES}, None)]
        self.assertEqual(got, ["M1V", "AY4P", "*11Q", "G12C", "?6L"])

    def test_no_sequence_keeps_all(self):
        self.assertEqual(len(ufv_core._extract_variants({"features": FEATURES}, None)), len(FEATURES))


if __name__ == "__main__":
    unittest.main()
