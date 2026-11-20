"""Structure-list coverage (core structure_cov_pct, mirror of data.js structureCoveragePct; tests/js/coverage.test.js).

RCSB's modeled_residue_count is per chain: a chimeric chain also counts its fusion partner, so 6T58 chain A on
P04637 (393 aa) was listed at 133.3%. The figure is capped by the residues mapped to this protein and the length.
"""
import unittest

from test_core_baseline import core


class TestCoverage(unittest.TestCase):
    def test_same_numbers_as_js(self):
        self.assertEqual(core.structure_cov_pct(524, [(94, 312)], 393), 55.7)
        self.assertEqual(core.structure_cov_pct(200, [(94, 312)], 393), 50.9)
        self.assertEqual(core.structure_cov_pct(524, [(1, 200), (150, 393)], 393), 100.0)
        self.assertEqual(core.structure_cov_pct(524, [], 393), 100.0)
        self.assertEqual(core.structure_cov_pct(0, [(1, 10)], 393), 0)
        self.assertEqual(core.structure_cov_pct(10, [(1, 10)], 0), 0)

    def test_listing_uses_it(self):
        import inspect
        self.assertIn("structure_cov_pct(mc, [r[\"u\"]], seqlen)", inspect.getsource(core))


if __name__ == "__main__":
    unittest.main()
