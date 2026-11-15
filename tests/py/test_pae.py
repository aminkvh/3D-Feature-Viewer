import hashlib
import json
import os
import shutil
import struct
import subprocess
import unittest
import zlib

from test_core_baseline import core, ROOT

FIXTURE = os.path.join(ROOT, "tests", "fixtures", "P04637_pae_50.json")


def load_fx():
    with open(FIXTURE, encoding="utf-8") as fh:
        return json.load(fh)


def decode_png(b):
    """Minimal RGB8 / filter-0 PNG decoder (zlib + struct) -> (w, h, bytes of w*h*3)."""
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    pos, idat, w = 8, b"", None
    while pos < len(b):
        ln, typ = struct.unpack(">I4s", b[pos:pos + 8])
        body = b[pos + 8:pos + 8 + ln]
        crc = struct.unpack(">I", b[pos + 8 + ln:pos + 12 + ln])[0]
        assert crc == zlib.crc32(typ + body) & 0xFFFFFFFF
        if typ == b"IHDR":
            w, h, depth, ctype = struct.unpack(">IIBB", body[:10])
            assert (depth, ctype) == (8, 2)
        elif typ == b"IDAT":
            idat += body
        pos += 12 + ln
    raw = zlib.decompress(idat)
    stride = w * 3
    out = bytearray()
    for y in range(h):
        row = raw[y * (stride + 1):(y + 1) * (stride + 1)]
        assert row[0] == 0
        out += row[1:]
    return w, h, bytes(out)


class PaeTests(unittest.TestCase):
    def test_default(self):
        self.assertEqual(core.PAE_UNCERTAIN_DEFAULT, 15)

    def test_between_fixture(self):
        fx = load_fx()
        n, d = fx["n"], fx["data"]
        self.assertEqual(core.pae_between(fx, 3, 40), max(d[2 * n + 39], d[39 * n + 2]))
        self.assertEqual(core.pae_between(fx, 40, 3), core.pae_between(fx, 3, 40))

    def test_between_out_of_range(self):
        fx = load_fx()
        self.assertIsNone(core.pae_between(fx, 0, 5))
        self.assertIsNone(core.pae_between(fx, 5, 51))
        self.assertIsNone(core.pae_between(None, 1, 2))
        self.assertIsNone(core.pae_between(fx, 1.5, 2))

    def test_between_numpy_matrix(self):
        np = core._numpy()
        if np is None:
            self.skipTest("numpy")
        fx = load_fx()
        m = {"n": fx["n"], "data": np.array(fx["data"], dtype=np.float32).reshape(fx["n"], fx["n"])}
        self.assertEqual(core.pae_between(m, 3, 40), core.pae_between(fx, 3, 40))

    def _synthetic(self):
        n = 250
        data = [0.0] * (n * n)
        data[14 * n + 247] = 25.0                 # PAE[S15, R248] = 25 A (one direction: symmetric max)
        geom = [{"uniPos": 15, "x": 0.0, "y": 0.0, "z": 0.0}, {"uniPos": 248, "x": 4.0, "y": 0.0, "z": 0.0},
                {"uniPos": 100, "x": 0.0, "y": 5.0, "z": 0.0}]
        ptms = [{"position": 15, "category": "Phosphorylation"}]
        variants = [{"position": 248, "wildType": "R", "mutant": "W", "consequence": "Pathogenic"},
                    {"position": 100, "wildType": "K", "mutant": "E", "consequence": "Pathogenic"}]
        return {"n": n, "data": data}, geom, ptms, variants

    def test_residue_proximity_marks_uncertain(self):
        pae, geom, ptms, variants = self._synthetic()
        rp = core._residue_proximity(15, ptms + [{"position": 248}], variants, geom, 8, 12, pae)
        flags = {v["position"]: u for v, d, u in rp["variants"]}
        self.assertEqual(flags, {248: True, 100: False})
        self.assertEqual([(p["position"], u) for p, d, u in rp["ptms"]], [(248, True)])

    def test_residue_proximity_default_unchanged(self):                  # Ruling R4
        pae, geom, ptms, variants = self._synthetic()
        rp = core._residue_proximity(15, ptms + [{"position": 248}], variants, geom, 8, 12)
        self.assertTrue(all(len(t) == 2 for t in rp["variants"] + rp["ptms"]))

    def test_ptm_variant_proximity_marks_uncertain(self):
        pae, geom, ptms, variants = self._synthetic()
        r = core._ptm_variant_proximity(ptms, variants, geom, 8, 12, pae)[15]
        self.assertEqual({v["position"]: u for v, d, u in r["tier2"]}, {248: True, 100: False})
        r0 = core._ptm_variant_proximity(ptms, variants, geom, 8, 12)[15]
        self.assertTrue(all(len(t) == 2 for t in r0["tier2"]))

    def test_nearby_pae(self):
        pae, geom, ptms, variants = self._synthetic()
        self.assertEqual([(u, f) for u, d, f in core._residue_neighborhood(geom, 15, 8.0, pae)], [(248, True), (100, False)])
        self.assertTrue(all(len(t) == 2 for t in core._residue_neighborhood(geom, 15, 8.0)))
        self.assertEqual(core.annotate_nearby_pae(15, [248, 100], pae), [{"pos": 248, "paeUncertain": True}, {"pos": 100, "paeUncertain": False}])
        self.assertEqual(core.annotate_nearby_pae(15, [248], None), [{"pos": 248, "paeUncertain": False}])

    def test_ramp(self):
        self.assertEqual(core.ramp_rgb(core.PAE_RAMP, 0), [0x44, 0x01, 0x54])
        self.assertEqual(core.ramp_rgb(core.PAE_RAMP, 1), [0xfd, 0xe7, 0x25])
        self.assertEqual(core.ramp_rgb(core.PAE_RAMP, 2), core.ramp_rgb(core.PAE_RAMP, 1))
        self.assertEqual(core.pae_unit(15), 0.5)
        self.assertEqual(core.pae_unit(45), 1)
        self.assertIsNone(core.pae_unit(None))

    def test_heatmap_png_small(self):
        m = [[0, 0.5], [0.5, None]]
        w, h, px = decode_png(core.heatmap_png(m, ["#000000", "#ffffff"], size=4, nan_color="#ff0000"))
        self.assertEqual((w, h), (4, 4))
        at = lambda x, y: list(px[(y * 4 + x) * 3:(y * 4 + x) * 3 + 3])
        self.assertEqual(at(0, 0), [0, 0, 0])
        self.assertEqual(at(3, 0), [128, 128, 128])
        self.assertEqual(at(3, 3), [255, 0, 0])

    def test_pae_png_decodes_to_requested_size(self):
        fx = load_fx()
        b = core.pae_png(fx, 120)
        self.assertEqual(b[:4], b"\x89PNG")
        w, h, _ = decode_png(b)
        self.assertEqual((w, h), (120, 120))

    def test_pae_png_pixels_equal_ramp_output(self):
        fx = load_fx()
        n, d = fx["n"], fx["data"]
        size = 150
        w, h, px = decode_png(core.pae_png(fx, size))
        for y in range(0, h, 7):
            for x in range(0, w, 5):
                i, j = y * n // size, x * n // size
                exp = core.ramp_rgb(core.PAE_RAMP, core.pae_unit(d[i * n + j]))
                self.assertEqual(list(px[(y * w + x) * 3:(y * w + x) * 3 + 3]), exp)

    @unittest.skipUnless(shutil.which("node"), "node not on PATH")
    def test_ramp_identical_to_js(self):
        out = subprocess.run(["node", os.path.join(ROOT, "tests", "js", "pae_ramp_dump.js")], capture_output=True,
                             text=True, encoding="utf-8", check=True)
        js = json.loads(out.stdout)
        fx = load_fx()
        n, d = fx["n"], fx["data"]
        cells = [core.ramp_rgb(core.PAE_RAMP, core.pae_unit(v)) for v in d]
        self.assertEqual(js["cells"], cells)
        for size in (50, 150, 600):
            w, h, px = decode_png(core.pae_png(fx, size))
            self.assertEqual(hashlib.sha256(px).hexdigest(), js["hashes"][str(size)], "size %d" % size)
        nan_m = [[None if (i + j) % 4 == 3 else (i * 5 + j) / 14 for j in range(5)] for i in range(3)]
        w, h, px = decode_png(core.heatmap_png(nan_m, core.PAE_RAMP, size=40, nan_color="#e0e0e0", height=24))
        self.assertEqual((w, h), (40, 24))
        self.assertEqual(hashlib.sha256(px).hexdigest(), js["nanHash"])


if __name__ == "__main__":
    unittest.main()
