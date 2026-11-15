"""PAE-derived predicted domains (core pae_domains) and its identity with data.js paeDomains (tests/js/pae_domains_dump.js)."""
import json
import math
import os
import random
import shutil
import subprocess
import unittest

from test_core_baseline import core, ROOT


def fx_read(name):
    with open(os.path.join(ROOT, "tests", "fixtures", name), encoding="utf-8") as fh:
        return json.load(fh)


def fixture60():
    n = 60
    blk = lambda i: 1 if i < 25 else 2 if i < 50 else 3
    return {"n": n, "data": [20.0 if blk(i) == 3 or blk(j) == 3 else 2.0 if blk(i) == blk(j) else 25.0
                             for i in range(n) for j in range(n)]}


def synthetic(L):
    """The same generator as tests/js/pae_domains_dump.js (31-bit LCG, values rounded to 2 decimals)."""
    s = 987654321
    size = int(math.ceil(L / 6.0))
    data = []
    for i in range(L):
        for j in range(L):
            s = (s * 1103515245 + 12345) & 0x7fffffff
            r = s / 0x7fffffff
            v = 1.5 + 3 * r if i // size == j // size else 12 + 18 * r
            data.append(math.floor(v * 100 + 0.5) / 100)
    return {"n": L, "data": data}


def naive(pae, cutoff, min_size):
    """Exact average linkage by brute force (O(n^3)), stop when the closest pair has mean D > cutoff."""
    n, d = pae["n"], pae["data"]
    D = lambda i, j: (d[i * n + j] + d[j * n + i]) / 2
    cl = [[i] for i in range(n)]
    while len(cl) > 1:
        best, bi, bj = float("inf"), -1, -1
        for a in range(len(cl)):
            for b in range(a + 1, len(cl)):
                m = sum(D(i, j) for i in cl[a] for j in cl[b]) / (len(cl[a]) * len(cl[b]))
                if m < best:
                    best, bi, bj = m, a, b
        if bi < 0 or best > cutoff:
            break
        cl[bi] = cl[bi] + cl[bj]
        del cl[bj]
    out = [0] * n
    for k, c in enumerate(sorted((c for c in cl if len(c) >= min_size), key=min)):
        for i in c:
            out[i] = k + 1
    return out


class PaeDomainTests(unittest.TestCase):
    def test_constants(self):
        self.assertEqual((core.PAE_DOMAIN_CUTOFF, core.PAE_DOMAIN_MIN_SIZE, core.PAE_DOMAIN_WINDOW_THRESHOLD, core.PAE_DOMAIN_WINDOW),
                         (5, 10, 1500, 2))
        self.assertEqual(core.PAE_DOMAIN_UNASSIGNED, "#b9c2cf")

    def test_fixture(self):
        lab = core.pae_domains(fixture60())
        self.assertEqual(lab, [1] * 25 + [2] * 25 + [0] * 10)
        self.assertEqual(core.pae_domains(fixture60(), cutoff=26), [1] * 60)
        self.assertEqual(core.pae_domains(fixture60(), cutoff=1), [0] * 60)
        self.assertEqual(core.pae_domains(fixture60(), min_size=30), [0] * 60)

    def test_symmetrised_and_numpy(self):
        fx = fixture60()
        half = {"n": 60, "data": [fx["data"][i * 60 + j] * 2 if j > i else 0.0 for i in range(60) for j in range(60)]}
        self.assertEqual(core.pae_domains(half), [1] * 25 + [2] * 25 + [0] * 10)
        try:
            import numpy as np
        except ImportError:
            return
        arr = {"n": 60, "data": np.asarray(fx["data"], dtype=np.float32).reshape(60, 60)}
        self.assertEqual(core.pae_domains(arr), [1] * 25 + [2] * 25 + [0] * 10)

    def test_empty(self):
        self.assertEqual(core.pae_domains(None), [])
        self.assertEqual(core.pae_domains({"n": 0, "data": []}), [])

    def test_matches_naive_average_linkage(self):
        rnd = random.Random(12345)
        for trial in range(8):
            n = 40 + trial * 3
            blocks = 2 + trial % 3
            size = -(-n // blocks)
            data = [(1 + 6 * rnd.random()) if i // size == j // size else (4 + 24 * rnd.random())
                    for i in range(n) for j in range(n)]
            for cutoff in (3, 5, 8, 12):
                self.assertEqual(core.pae_domains({"n": n, "data": data}, cutoff, 5),
                                 naive({"n": n, "data": data}, cutoff, 5), "trial %d cutoff %s" % (trial, cutoff))

    def test_windowed(self):
        n = 1601
        data = [2.0 if (i < 800) == (j < 800) else 25.0 for i in range(n) for j in range(n)]
        lab = core.pae_domains({"n": n, "data": data})
        self.assertEqual(lab, [1] * 800 + [2] * 801)
        self.assertTrue(core.pae_domain_windowed(1501))
        self.assertFalse(core.pae_domain_windowed(1500))
        self.assertIn("1500", core.PAE_DOMAIN_NOTE)
        self.assertIn("2-residue", core.PAE_DOMAIN_NOTE)

    def test_ranges_colours_legend(self):
        L = [0, 0, 1, 1, 1, 0, 2, 2, 1, 1, 0]
        self.assertEqual(core.pae_domain_ranges(L), [{"id": 1, "ranges": [[3, 5], [9, 10]], "size": 5},
                                                     {"id": 2, "ranges": [[7, 8]], "size": 2}])
        self.assertEqual(core.pae_domain_range_text([[3, 5], [9, 10]]), "3-5, 9-10")
        self.assertEqual(core.pae_domain_range_text([[7, 7]]), "7")
        cols = core.pae_domain_colours(L)
        self.assertEqual(len(cols), 7)
        self.assertEqual((cols[3], cols[7]), (core.PAE_DOMAIN_PALETTE[0], core.PAE_DOMAIN_PALETTE[1]))
        self.assertNotIn(1, cols)
        self.assertEqual(core.pae_domain_colour(len(core.PAE_DOMAIN_PALETTE) + 1), core.PAE_DOMAIN_PALETTE[0])
        feats = [{"position": 1, "endPosition": 4, "type": "Domain", "description": "Alpha (domain)"},
                 {"position": 7, "endPosition": 7, "type": "Domain", "description": "Beta"},
                 {"position": 20, "endPosition": 30, "type": "Domain", "description": "Far (domain)"},
                 {"position": 3, "endPosition": 9, "type": "Region", "description": "Not a domain feature"},
                 {"position": 5, "endPosition": 5, "type": "Domain", "description": "Domain"}]
        leg = core.pae_domain_legend(L, feats)
        self.assertEqual([r["id"] for r in leg], [1, 2])
        self.assertEqual(leg[0]["names"], ["Alpha", "Domain"])
        self.assertEqual(leg[0]["text"], u"3-5, 9-10 · Alpha; Domain")
        self.assertEqual(leg[1]["text"], u"7-8 · Beta")
        self.assertEqual(core.pae_domain_legend([0, 0, 0], feats), [])

    def test_report_and_lines(self):
        feats = [{"position": 1, "endPosition": 30, "type": "Domain", "description": "Alpha"}]
        rep = core.pae_domains_for(("P00000", 1), feats, pae=fixture60())
        self.assertEqual((rep["ok"], rep["n"], rep["unassigned"], rep["windowed"], rep["note"]), (1, 60, 10, False, ""))
        self.assertEqual(rep["legend"][0]["text"], u"1-25 · Alpha")
        self.assertEqual(rep["colours"], {core.PAE_DOMAIN_PALETTE[0]: list(range(1, 26)), core.PAE_DOMAIN_PALETTE[1]: list(range(26, 51))})
        lines = core.pae_domain_lines(rep)
        self.assertEqual(len(lines), 3)
        self.assertIn("cutoff 5 A", lines[0])
        self.assertIn("domain 1", lines[1])
        # a second call with the same model id / cutoff reuses the memoised labels
        self.assertIn(("P00000", 1, 5.0, 10), core._PAEDOM_MEMO)
        self.assertEqual(core.pae_domains_for(("P00000", 1), feats, pae=fixture60())["labels"], rep["labels"])
        # no PAE -> a refusal with a reason, not an exception
        core._PAE_FAIL["NOPE-F1"] = core._pae_clock()
        self.assertEqual(core.pae_domains_for(("NOPE-F1", 1))["ok"], 0)
        # windowed note comes with the report of a protein over the threshold
        n = 1502
        big = core.pae_domains_for(None, None, pae={"n": n, "data": [2.0 if (i < 750) == (j < 750) else 25.0 for i in range(n) for j in range(n)]})
        self.assertTrue(big["windowed"] and big["note"] == core.PAE_DOMAIN_NOTE)
        self.assertEqual(core.pae_domain_lines(big)[-1].strip(), core.PAE_DOMAIN_NOTE)

    def test_state_colour_and_cartoon(self):
        self.assertIn("paeDomains", core.STATE_COLOURS)
        self.assertEqual(core.STATE_CARTOON["paeDomains"], core.PAE_DOMAIN_CART)

    @unittest.skipUnless(shutil.which("node"), "node not on PATH")
    def test_js_identity(self):
        out = subprocess.run(["node", os.path.join(ROOT, "tests", "js", "pae_domains_dump.js")], capture_output=True,
                             text=True, encoding="utf-8", check=True)
        js = json.loads(out.stdout)
        runs = {"fixture": (fixture60(), {}), "ties-5-10": (fx_read("pae_domains_ties_72.json"), {}),
                "ties-3-1": (fx_read("pae_domains_ties_72.json"), {"cutoff": 3, "min_size": 1}),
                "ties-4.5-5": (fx_read("pae_domains_ties_72.json"), {"cutoff": 4.5, "min_size": 5}),
                "ties-6-10": (fx_read("pae_domains_ties_72.json"), {"cutoff": 6, "min_size": 10}),
                "p53": (fx_read("P04637_pae_393.json"), {}), "p53-8": (fx_read("P04637_pae_393.json"), {"cutoff": 8}),
                "p53-3-5": (fx_read("P04637_pae_393.json"), {"cutoff": 3, "min_size": 5}), "syn1600": (synthetic(1600), {})}
        for k, (pae, opt) in runs.items():
            self.assertEqual(core.pae_domains(pae, **opt), js["labels"][k], k)
        # the tie matrix really has ties and several domains (the test is not vacuous)
        self.assertGreaterEqual(max(js["labels"]["ties-5-10"]), 2)
        self.assertGreaterEqual(max(js["labels"]["syn1600"]), 2)
        feats = [{"position": 94, "endPosition": 292, "type": "Domain", "description": "Test DNA-binding (domain)"},
                 {"position": 1, "endPosition": 60, "type": "Region", "description": "Disordered"},
                 {"position": 325, "endPosition": 356, "type": "Domain", "description": "Tetramerisation"}]
        leg = core.pae_domain_legend(js["labels"]["p53"], feats)
        self.assertEqual(json.loads(json.dumps(leg)), js["legend"])


if __name__ == "__main__":
    unittest.main()
