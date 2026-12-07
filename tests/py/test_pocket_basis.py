"""Constraint clusters: the extension (algorithms.js computePockets) and the plugins (ufv_core._compute_pockets)
return the same residues, p and q values for both constraint bases: "burial" (default, residual vs the LOESS
burial curve) and "raw" (residual vs the protein mean, added in 2.3.3), with and without a PAE matrix.
Synthetic 80-residue protein (a compact helix bundle), deterministic AlphaMissense scores. Skipped without node."""
import json
import math
import os
import shutil
import subprocess
import sys
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "plugins"))
import ufv_core  # noqa: E402

AAS = "ACDEFGHIKLMNPQRSTVWY"
N = 80


def _protein():
    seq = "".join(AAS[(i * 7) % 20] for i in range(N))
    geom = []
    for i in range(N):
        h, k = divmod(i, 20)                                  # four 20-residue helices side by side
        a = k * 100 * math.pi / 180
        geom.append({"uniPos": i + 1, "chain": "A", "resi": i + 1,
                     "x": 2.3 * math.cos(a) + 10 * (h % 2), "y": 2.3 * math.sin(a) + 10 * (h // 2),
                     "z": 1.5 * k})
    am = {}
    for i in range(N):
        wt = seq[i]
        base = 0.15 + 0.7 * ((math.sin(i * 0.37) + 1) / 2) ** 2
        for j, mt in enumerate(AAS):
            if mt != wt:
                am["%s%d%s" % (wt, i + 1, mt)] = round(min(1.0, max(0.0, base + 0.05 * math.sin(i + j))), 4)
    pae = {"n": N, "data": [round(2 + 0.15 * abs(i - j) % 25, 3) for i in range(N) for j in range(N)]}
    return seq, geom, am, pae


JS = r"""
const fs = require('fs');
const code = fs.readFileSync(process.argv[1], 'utf8');
let UFVPocket; eval(code.replace('const UFVPocket', 'UFVPocket'));
const inp = JSON.parse(fs.readFileSync(0, 'utf8'));
const geometry = inp.geom.map(g => ({ uniPos: g.uniPos, chain: g.chain, resi: g.resi, ca: { x: g.x, y: g.y, z: g.z } }));
const am = new Map(Object.entries(inp.am));
const out = {};
for (const basis of ['burial', 'raw']) for (const usePae of [false, true]) {
    const pae = usePae ? { n: inp.pae.n, data: Float32Array.from(inp.pae.data) } : null;
    const r = UFVPocket.computePockets(geometry, am, inp.seq, pae, { basis });
    out[basis + (usePae ? '+pae' : '')] = { basis: r.basis, byPos: Object.fromEntries([...r.byPos].map(([k, v]) => [k, [v.p, v.q, v.score]])) };
}
process.stdout.write(JSON.stringify(out));
"""


@unittest.skipUnless(shutil.which("node"), "node not installed")
@unittest.skipIf(ufv_core._numpy() is None, "numpy not installed (constraint clusters need it)")
class TestPocketBasis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq, cls.geom, cls.am, cls.pae = _protein()
        p = subprocess.run(["node", "-e", JS, os.path.join(ROOT, "algorithms.js")],
                           input=json.dumps({"seq": cls.seq, "geom": cls.geom, "am": cls.am, "pae": cls.pae}),
                           capture_output=True, text=True, check=True)
        cls.js = json.loads(p.stdout)

    def _py(self, basis, use_pae):
        np = ufv_core._numpy()
        pae = {"n": N, "data": np.array(self.pae["data"], dtype=np.float32).reshape(N, N)} if use_pae else None
        return ufv_core._compute_pockets(self.geom, self.am, self.seq, pae, basis=basis)

    def test_js_and_python_agree(self):
        for basis in ("burial", "raw"):
            for use_pae in (False, True):
                key = basis + ("+pae" if use_pae else "")
                py = self._py(basis, use_pae)
                js = self.js[key]
                self.assertEqual(py["basis"], basis)
                self.assertEqual(js["basis"], basis)
                self.assertEqual(sorted(py["byPos"]), sorted(int(k) for k in js["byPos"]), key)
                self.assertTrue(py["byPos"], key + ": no candidates")
                for u, v in py["byPos"].items():
                    p, q, score = js["byPos"][str(u)]
                    self.assertAlmostEqual(v["p"], p, places=12, msg=key)
                    self.assertAlmostEqual(v["q"], q, places=12, msg=key)
                    self.assertAlmostEqual(v["score"], score, places=9, msg=key)

    def test_bases_differ_and_default_is_burial(self):
        burial, raw = self._py("burial", False), self._py("raw", False)
        self.assertNotEqual(sorted(burial["byPos"]), sorted(raw["byPos"]))
        default = ufv_core._compute_pockets(self.geom, self.am, self.seq, None)
        self.assertEqual(default["basis"], "burial")
        self.assertEqual(sorted(default["byPos"]), sorted(burial["byPos"]))
        # raw: candidates are exactly the residues above the protein-mean AlphaMissense score
        means = {u: ufv_core._am_mean_wt(self.am, self.seq, u) for u in range(1, N + 1)}
        mu = sum(means.values()) / N
        self.assertEqual(sorted(raw["byPos"]), sorted(u for u, m in means.items() if m > mu))


if __name__ == "__main__":
    unittest.main()
