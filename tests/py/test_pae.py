import hashlib
import json
import os
import shutil
import struct
import threading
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


class PaeFetchTests(unittest.TestCase):
    """Negative cache + non-blocking fetch of the PAE (injected fetcher / clock: no network, no sleeping)."""

    def setUp(self):
        self._saved = (core._fetch_bytes, core._pae_clock, dict(core._PAE_CACHE))
        core._PAE_CACHE.clear()
        core._PAE_FAIL.clear()
        core._PAE_PENDING.clear()
        self.now = [1000.0]
        self.calls = []
        core._pae_clock = lambda: self.now[0]

    def tearDown(self):
        core._fetch_bytes, core._pae_clock = self._saved[0], self._saved[1]
        core._PAE_CACHE.clear()
        core._PAE_CACHE.update(self._saved[2])
        core._PAE_FAIL.clear()
        core._PAE_PENDING.clear()
        del core.PAE_LISTENERS[:]

    def _failing(self):
        def f(url, **kw):
            self.calls.append(url)
            return None                      # network error
        core._fetch_bytes = f

    def test_negative_cache(self):
        if core._numpy() is None:
            self.skipTest("numpy")
        self._failing()
        self.assertIsNone(core._pae_matrix("P99999", 6))
        n = len(self.calls)
        self.assertGreater(n, 0)
        self.assertIsNone(core._pae_matrix("P99999", 6))          # within the TTL: no new request
        self.assertEqual(len(self.calls), n)
        self.now[0] += core.PAE_FAIL_TTL + 1                       # TTL over: asked again
        self.assertIsNone(core._pae_matrix("P99999", 6))
        self.assertGreater(len(self.calls), n)

    def test_success_clears_failure(self):
        if core._numpy() is None:
            self.skipTest("numpy")
        core._PAE_FAIL["P99998"] = self.now[0]
        self.now[0] += core.PAE_FAIL_TTL + 1
        raw = json.dumps([{"predicted_aligned_error": [[0, 1], [1, 0]]}]).encode()
        core._fetch_bytes = lambda url, **kw: raw
        self.assertEqual(core._pae_matrix("P99998", 6)["n"], 2)
        self.assertNotIn("P99998", core._PAE_FAIL)

    def test_prefetch_does_not_block_and_notifies(self):
        if core._numpy() is None:
            self.skipTest("numpy")
        raw = json.dumps([{"predicted_aligned_error": [[0, 1], [1, 0]]}]).encode()
        gate = threading.Event()

        def slow(url, **kw):
            gate.wait(5)
            return raw
        core._fetch_bytes = slow
        landed = []
        core.PAE_LISTENERS.append(lambda: landed.append(1))
        t = core._pae_prefetch("P99997", 6)
        self.assertIsNotNone(t)
        self.assertIsNone(core._pae_peek("P99997", 6))             # caller got no PAE and did not wait
        self.assertIsNone(core._pae_prefetch("P99997", 6))         # already pending
        gate.set()
        t.join(5)
        self.assertEqual(core._pae_peek("P99997", 6)["n"], 2)
        self.assertEqual(landed, [1])

    def test_prefetch_skipped_while_failed(self):
        self._failing()
        core._PAE_FAIL["P99996"] = self.now[0]
        self.assertIsNone(core._pae_prefetch("P99996", 6))
        self.assertEqual(self.calls, [])


if __name__ == "__main__":
    unittest.main()
