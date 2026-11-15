import json
import os
import unittest

from test_core_baseline import core, FIXTURE


class ClinvarStars(unittest.TestCase):
    def test_official_scale(self):
        f = core._clinvar_stars
        self.assertEqual(f(["reviewed by expert panel"]), 3)
        self.assertEqual(f(["practice guideline"]), 4)
        self.assertEqual(f(["criteria provided, conflicting classifications"]), 1)
        self.assertEqual(f(["criteria provided, conflicting interpretations"]), 1)
        self.assertEqual(f(["criteria provided, single submitter"]), 1)
        self.assertEqual(f(["criteria provided, multiple submitters, no conflicts"]), 2)
        self.assertEqual(f(["no assertion criteria provided"]), 0)
        self.assertEqual(f(["no classification provided"]), 0)
        self.assertIsNone(f([]))

    def test_stars_max_over_assertions(self):
        self.assertEqual(core._clinvar_stars(["criteria provided, single submitter", "reviewed by expert panel"]), 3)

    def test_fixture_count(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        variants = core._extract_variants(variation, None)
        self.assertEqual(sum(1 for v in variants if (v["clinvarStars"] or 0) >= 2),
                         variation["expected"]["clinvarStars_ge2"])
        self.assertTrue(all(v["cvBin"] in core.CV_COLORS for v in variants))

    def test_cv_facet(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        ann = {"variants": core._extract_variants(variation, None)}
        rows = core.ann_rows(ann, "var")
        n = lambda q: len(core.ann_search(rows, q))
        self.assertEqual(n("cv:2+"), variation["expected"]["clinvarStars_ge2"])
        self.assertEqual(n("cv:3+"), 1)
        self.assertEqual(n("cv:3"), 1)
        self.assertEqual(n("cv:none") + n("cv:0|1|2|3|4"), len(rows))
        self.assertEqual(core.ann_query_facets("cv:3+")["cv"], {"3", "4"})
        self.assertEqual(core.ann_query_set("", "cv", {"none"}), "cv:none")
        self.assertEqual(core.ann_query_set("", "cv", set()), "cv:nil")


if __name__ == "__main__":
    unittest.main()
