import json
import os
import unittest

from test_core_baseline import core, FIXTURE, ROOT

GFIX = os.path.join(ROOT, "tests", "fixtures", "TP53_gnomad_r4_slice.json")


def _load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


class FakeNet:
    """Replaces the gnomAD POST and the throttle clock; no real sleeping."""

    def __init__(self, reply):
        self.reply, self.calls, self.sleeps, self.t = reply, [], [], 1000000.0

    def post(self, payload):
        self.calls.append(payload)
        r = self.reply
        if isinstance(r, Exception):
            raise r
        return r

    def install(self):
        core._gnomad_reset()
        core._GNOMAD_HOOKS.update(post=self.post, now=lambda: self.t, sleep=self._sleep)
        return self

    def _sleep(self, s):
        self.sleeps.append(s)
        self.t += s


class Gnomad(unittest.TestCase):
    def setUp(self):
        self.variation = _load(FIXTURE)
        self.envelope = _load(GFIX)
        self.seq = self.variation["sequence"]

    def tearDown(self):
        core._gnomad_reset()

    def _variants(self):
        # the variation slice only spans residues 1-14, so the hotspot variants are added as plain records
        return core._extract_variants(self.variation, None) + [
            {"position": 175, "wildType": "R", "mutant": "H"}, {"position": 273, "wildType": "R", "mutant": "H"}]

    def test_hgvsp_parser(self):
        p = core._gnomad_parse_hgvsp
        self.assertEqual(p("p.Arg273His"), ["R", 273, "H"])
        self.assertEqual(p("p.Arg213Ter"), ["R", 213, "*"])
        for h in ("p.Arg273=", "p.His283GlnfsTer54", "p.Glu326del", "p.Arg282_Arg283insGly",
                  "p.Ter394CysextTer9", "p.Pro390Pro", "p.Met1?", None):
            self.assertIsNone(p(h), h)

    def test_fetch_and_merge(self):
        net = FakeNet(self.envelope).install()
        res = core.fetch_gnomad_counts("TP53")
        self.assertEqual(res["version"], "gnomad_r4")
        q = net.calls[0]["query"]
        self.assertIn("reference_genome: GRCh38", q)
        self.assertIn("dataset: gnomad_r4", q)
        self.assertEqual(net.calls[0]["variables"], {"g": "TP53"})
        can = self.envelope["data"]["gene"]["canonical_transcript_id"]
        allv = self.envelope["data"]["gene"]["variants"]
        self.assertLess(sum(1 for v in allv if v["transcript_id"] == can), len(allv))
        self.assertEqual(len(res["variants"]), sum(1 for v in allv if v["transcript_id"] == can))
        core.fetch_gnomad_counts("TP53")
        self.assertEqual(len(net.calls), 1, "second call is a cache hit")

        variants = self._variants()
        out = core.merge_gnomad(variants, res, self.seq)
        self.assertEqual(out["status"], "ok")
        self.assertGreaterEqual(out["agreement"], 0.98)
        self.assertGreater(out["merged"], 0)
        raw = next(v for v in allv if v["hgvsp"] == "p.Arg273His")
        r273 = [v for v in variants if (v["position"], v["wildType"], v["mutant"]) == (273, "R", "H")]
        self.assertTrue(r273)
        for v in r273:
            g = v["gnomadCounts"]
            self.assertEqual(g["ac"], raw["exome"]["ac"] + raw["genome"]["ac"])
            self.assertEqual(g["an"], raw["exome"]["an"] + raw["genome"]["an"])
            self.assertEqual(g["af"], g["ac"] / g["an"])
            self.assertEqual((g["exomeAc"], g["genomeAc"]), (raw["exome"]["ac"], raw["genome"]["ac"]))
            self.assertEqual(g["version"], "gnomad_r4")
            self.assertEqual(v["gnomad"], g["af"])

    def test_duplicates_and_zero_an(self):
        dup = {"version": "gnomad_r4", "variants": [
            {"variant_id": "a", "hgvsp": "p.Arg273His", "exome": {"ac": 2, "an": 100, "homozygote_count": 1},
             "genome": {"ac": 1, "an": 50, "homozygote_count": 0}},
            {"variant_id": "b", "hgvsp": "p.Arg273His", "exome": {"ac": 4, "an": 90, "homozygote_count": 0}, "genome": None}]}
        one = [{"position": 273, "wildType": "R", "mutant": "H"}]
        core.merge_gnomad(one, dup, self.seq)
        g = one[0]["gnomadCounts"]
        self.assertEqual((g["ac"], g["hom"], g["an"]), (7, 1, 150))
        zero = [{"position": 273, "wildType": "R", "mutant": "H"}]
        core.merge_gnomad(zero, {"version": "gnomad_r4", "variants": [
            {"variant_id": "z", "hgvsp": "p.Arg273His", "exome": {"ac": 0, "an": 0, "homozygote_count": 0}, "genome": None}]}, self.seq)
        self.assertIsNone(zero[0]["gnomadCounts"]["af"])

    def test_gnomad_transcript_mismatch(self):
        FakeNet(self.envelope).install()
        res = core.fetch_gnomad_counts("TP53")
        bad = "".join(("G" if c == "A" else "A") if i % 20 == 0 else c for i, c in enumerate(self.seq))
        variants = self._variants()
        out = core.merge_gnomad(variants, res, bad)
        self.assertEqual(out["status"], "transcript_mismatch")
        self.assertEqual(out["merged"], 0)
        self.assertTrue(all("gnomadCounts" not in v for v in variants))
        out2 = core.merge_gnomad(core._extract_variants(self.variation, None), res, self.seq[:150])
        self.assertEqual(out2["status"], "transcript_mismatch")     # out-of-range positions disagree

    def test_gnomad_gene_not_found(self):
        FakeNet({"errors": [{"message": "Gene not found"}], "data": {"gene": None}}).install()
        res = core.fetch_gnomad_counts("NOPE")
        self.assertEqual(res, {"error": "not_found"})
        self.assertEqual(core.merge_gnomad([], res, self.seq)["status"], "not_found")

    def test_errors_do_not_raise(self):
        net = FakeNet(core._GnomadHttp(429)).install()
        self.assertEqual(core.fetch_gnomad_counts("RL"), {"error": "rate_limited"})
        net.reply = OSError("offline")
        self.assertEqual(core.fetch_gnomad_counts("NET"), {"error": "network"})
        net.reply = core._GnomadHttp(500)
        self.assertEqual(core.fetch_gnomad_counts("E500"), {"error": "network"})

    def test_throttle(self):
        net = FakeNet(self.envelope).install()
        core.fetch_gnomad_counts("AAA")
        core.fetch_gnomad_counts("BBB")
        self.assertEqual(len(net.calls), 2)
        self.assertTrue(net.sleeps and sum(net.sleeps) >= 5.0, net.sleeps)


if __name__ == "__main__":
    unittest.main()
