import hashlib
import json
import math
import os
import subprocess
import unittest

from test_core_baseline import core, ROOT
from test_pae import decode_png

FX = os.path.join(ROOT, "tests", "fixtures")
SEQ = "MKRAS"
AM = {"R3H": 0.91, "R3A": 0.5, "M1A": 0.2, "K2R": 0.1, "A4A": 0.7, "S5W": float("nan"), "Q9X": 0.4}


class AmMatrixTests(unittest.TestCase):
    def test_shape_wt_and_value(self):
        rows, m = core.am_matrix(AM, SEQ)
        self.assertEqual(rows, "ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual((len(m), len(m[0])), (20, 5))
        r = rows.index
        self.assertEqual(m[r("H")][2], core._f32(0.91))               # matrix[row('H'), 2] = R3H
        self.assertEqual(m[r("A")][2], core._f32(0.5))
        for i, j in ((r("A"), 3), (r("R"), 2), (r("W"), 4), (r("C"), 0)):
            self.assertTrue(math.isnan(m[i][j]), (i, j))
        self.assertEqual(sum(1 for row in m for v in row if v == v), 4)
        self.assertEqual(sum(1 for row in core.am_matrix(None, SEQ)[1] for v in row if v == v), 0)

    def test_unit_and_constants(self):
        self.assertEqual((core.AM_BENIGN_MAX, core.AM_PATH_MIN), (0.34, 0.564))
        self.assertEqual([core.am_unit(x) for x in (0, 0.34, 0.564, 1, 2)], [0, 0.25, 0.75, 1, 1])
        self.assertIsNone(core.am_unit(float("nan")))
        self.assertIsNone(core.am_unit(None))
        self.assertEqual([core.am_class_key(x) for x in (0.3399, 0.34, 0.3401, 0.564, 0.5641, 1)],
                         ["benign", "benign", "ambiguous", "ambiguous", "pathogenic", "pathogenic"])
        self.assertEqual([core.am_class(0.34), core.am_class(0.5641), core.am_class(float("nan"))], ["likely benign", "likely pathogenic", ""])
        self.assertEqual(core.AM_HIGH_MIN, 0.78)
        self.assertEqual([core.am_band_color(x) for x in (0.2, 0.34, 0.5, 0.564, 0.5641, 0.779, 0.78, 0.9)],
                         ["#3d85c8", "#3d85c8", "#b9c2cf", "#b9c2cf", "#e06666", "#e06666", "#b71c1c", "#b71c1c"])
        self.assertEqual(core._am_color(0.34), "#4caf50")

    def test_class_matches_afdb_am_class_column(self):
        import csv
        with open(os.path.join(FX, "P04637_am_slice.csv"), encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreater(len(rows), 1000)
        names = {"LBen": "likely benign", "Amb": "ambiguous", "LPath": "likely pathogenic"}
        self.assertEqual([r["protein_variant"] for r in rows if core.am_class(float(r["am_pathogenicity"])) != names[r["am_class"]]], [])
        self.assertEqual(core.ramp_rgb(core.AM_RAMP, core.am_unit(0.564)), [0xe0, 0x66, 0x66])
        self.assertEqual((core.AM_CELL_W, core.AM_CELL_H, core.AM_MAX_COLS), (4, 10, 2500))

    def test_overlay_and_cell(self):
        variants = [
            {"position": 3, "wildType": "R", "mutant": "H", "consequenceColor": "#d55e00"},
            {"position": 3, "wildType": "R", "mutant": "H", "consequenceColor": "#0072b2"},
            {"position": 2, "wildType": "K", "mutant": "*", "consequenceColor": "#9e9e9e"},
            {"position": 9, "wildType": "Q", "mutant": "A", "consequenceColor": "#9e9e9e"},
            {"position": 4, "wildType": "A", "mutant": "A", "consequenceColor": "#9e9e9e"},
            {"position": 1, "wildType": "M", "mutant": "L", "consequenceColor": "#e6a817"},
            {"position": 1, "wildType": "M", "mutant": "DE", "consequenceColor": "#123456"},     # multi-letter: skipped
            {"position": 2, "wildType": "K", "mutant": "ST", "consequenceColor": "#123456"},
        ]
        rows = core.AM_AAS
        self.assertEqual(core.am_overlay(variants, SEQ), [{"i": rows.index("H"), "j": 2, "color": "#d55e00"},
                                                          {"i": rows.index("L"), "j": 0, "color": "#e6a817"}])
        self.assertEqual(core.am_cell(rows.index("H"), 2, SEQ), {"pos": 3, "aa": "R", "mut": "H", "wt": False})
        self.assertTrue(core.am_cell(rows.index("R"), 2, SEQ)["wt"])
        self.assertIsNone(core.am_cell(0, 5, SEQ))
        self.assertIsNone(core.am_cell(20, 0, SEQ))

    def test_heatmap_png_overlay_outline(self):
        # 2 x 2 cells at 8 x 8 px: cell (0, 1) = x 4..7, y 0..3
        w, h, px = decode_png(core.heatmap_png([[0, 0], [0, 0]], ["#000000", "#ffffff"], size=8, height=8,
                                               overlay=[{"i": 0, "j": 1, "color": "#ff0000"}]))
        at = lambda x, y: list(px[(y * 8 + x) * 3:(y * 8 + x) * 3 + 3])
        self.assertEqual((at(4, 0), at(7, 3), at(5, 1), at(3, 0), at(5, 4)),
                         ([255, 0, 0], [255, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]))
        # cells too small for an interior are filled
        w, h, px = decode_png(core.heatmap_png([[0, 0, 0, 0]], ["#000000", "#ffffff"], size=8, height=2,
                                               overlay=[{"i": 0, "j": 1, "color": "#00ff00"}]))
        self.assertEqual(list(px[(0 * 8 + 2) * 3:(0 * 8 + 2) * 3 + 3]), [0, 255, 0])

    def test_png_dimensions_and_truncation(self):
        png = core.am_heatmap_png({"A1C": 0.5}, "A" * 7, [], 3)
        w, h, _ = decode_png(png)
        self.assertEqual((w, h), (7 * 3, 20 * core.AM_CELL_H))
        self.assertEqual(core.am_png_cols(7), 7)
        self.assertEqual(core.am_png_cols(core.AM_MAX_COLS + 50), core.AM_MAX_COLS)


class AmParityTests(unittest.TestCase):
    """JS (am_heatmap_dump.js) and core agree on the P04637 matrix checksum, overlay and rasterised pixels."""

    @classmethod
    def setUpClass(cls):
        out = subprocess.run(["node", os.path.join(ROOT, "tests", "js", "am_heatmap_dump.js")], capture_output=True,
                             text=True, encoding="utf-8", check=True)
        cls.js = json.loads(out.stdout)
        with open(os.path.join(FX, "P04637_variation_slice.json"), encoding="utf-8") as fh:
            cls.seq = json.load(fh)["sequence"]
        with open(os.path.join(FX, "P04637_am_slice.csv"), encoding="utf-8") as fh:
            cls.am = core._parse_am_csv(fh.read())

    def test_matrix_checksum_equal(self):
        self.assertEqual(self.js["L"], len(self.seq))
        self.assertEqual(core.am_matrix_checksum(self.am, self.seq), self.js["matrixSha"])

    def test_overlay_equal_and_r273h(self):
        ov = core.am_overlay(self.js["variants"], self.seq)
        self.assertEqual(ov, self.js["overlay"])
        self.assertIn({"i": core.AM_AAS.index("H"), "j": 272, "color": "#d55e00"}, ov)

    def test_pixels_equal(self):
        png = core.am_heatmap_png(self.am, self.seq, self.js["variants"])
        w, h, px = decode_png(png)
        self.assertEqual((w, h), (self.js["W"], self.js["H"]))
        self.assertEqual(hashlib.sha256(px).hexdigest(), self.js["pixelSha"])


if __name__ == "__main__":
    unittest.main()
