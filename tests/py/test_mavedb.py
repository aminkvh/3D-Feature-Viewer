"""MaveDB DMS layer, core side (mirror of tests/js/mavedb.test.js): search filter, scores parser, offset mapping,
aggregation, colours, session cache + negative cache, CSV column, loaded-layer state."""
import json
import os
import unittest

from test_core_baseline import core, FIXTURE, ROOT

FX = os.path.join(ROOT, "tests", "fixtures")
URN68, URN97 = "urn:mavedb:00000068-b-1", "urn:mavedb:00000097-a-1"


def _read(name):
    with open(os.path.join(FX, name), encoding="utf-8", newline="") as fh:
        return fh.read()


TP53_SEQ = json.loads(_read("P04637_variation_slice.json"))["sequence"]
BRCA1_SEQ = _read("P38398_sequence.txt").strip()
SEARCH = json.loads(_read("mavedb_TP53_search.json"))
INFO68 = json.loads(_read("mavedb_00000068-b-1_info.json"))
CSV68, CSV97 = _read("mavedb_00000068-b-1_scores_200.csv"), _read("mavedb_00000097-a-1_scores_200.csv")


def _median(a):
    s = sorted(a)
    m = len(s) // 2
    return s[m] if len(s) % 2 else (s[m - 1] + s[m]) / 2


class FakeNet:
    def __init__(self):
        self.calls, self.reply, self.now = [], None, 1000.0

    def get(self, url):
        self.calls.append(("GET", url, None))
        return self._r()

    def post(self, url, payload):
        self.calls.append(("POST", url, payload))
        return self._r()

    def _r(self):
        r = self.reply
        if isinstance(r, Exception):
            raise r
        return r if isinstance(r, bytes) else r.encode("utf-8") if isinstance(r, str) else json.dumps(r).encode("utf-8")

    def install(self):
        core._mave_reset()
        core._MAVE_HOOKS.update(get=self.get, post=self.post, clock=lambda: self.now)
        return self


class Mavedb(unittest.TestCase):
    def tearDown(self):
        core._mave_reset()

    def test_search_filter_and_cache(self):
        net = FakeNet().install()
        net.reply = SEARCH
        sets = core.mavedb_search("TP53", "P04637")
        self.assertEqual(net.calls[0][:2], ("POST", "https://api.mavedb.org/api/v1/score-sets/search"))
        self.assertEqual(net.calls[0][2], {"targets": ["TP53"]})
        expected = sorted(s["urn"] for s in SEARCH["scoreSets"] if any(t["mappedHgncName"] == "TP53" for t in s["targetGenes"]))
        self.assertGreaterEqual(len(expected), 2)
        self.assertLess(len(expected), len(SEARCH["scoreSets"]))
        self.assertEqual(sorted(s["urn"] for s in sets), expected)
        for s in sets:
            self.assertTrue(s["title"] and s["numVariants"] > 0 and s["license"] and "calibrations" in s)
        self.assertEqual([s for s in sets if s["urn"] == "urn:mavedb:00000068-0-1"][0]["license"], "CC0 (Public domain)")
        n_calls = len(net.calls)
        core.mavedb_search("TP53", "P04637")
        self.assertEqual(len(net.calls), n_calls)                 # session cache
        # accession rule
        tw = json.loads(json.dumps(SEARCH))
        [s for s in tw["scoreSets"] if s["urn"] == "urn:mavedb:00001213-a-1"][0]["targetGenes"][0]["uniprotIdFromMappedMetadata"] = "P04637"
        net = FakeNet().install()
        net.reply = tw
        self.assertIn("urn:mavedb:00001213-a-1", [s["urn"] for s in core.mavedb_search("TP53", "P04637")])
        core._mave_reset()
        self.assertNotIn("urn:mavedb:00001213-a-1", [s["urn"] for s in core.mavedb_search("TP53", "")])

    def test_search_merges_text_pages(self):
        """targets call + paged free-text call: merged, de-duplicated by URN, same keep-filter; text failure loses only extras."""
        def mk(urn, gene):
            return {"urn": urn, "title": "t " + urn, "numVariants": 5, "license": {"longName": "CC0 (Public domain)"},
                    "targetGenes": [{"mappedHgncName": gene, "uniprotIdFromMappedMetadata": None}]}
        by_targets = [mk("urn:mavedb:00000001-a-1", "TP53"), mk("urn:mavedb:00000002-a-1", "TP53")]
        pages = [[mk("urn:mavedb:00000002-a-1", "TP53"), mk("urn:mavedb:00000068-b-1", "TP53")],
                 [mk("urn:mavedb:00000099-a-1", "MDM2"), mk("urn:mavedb:00000003-a-1", "TP53")]]
        net = FakeNet().install()

        def post(url, payload):
            net.calls.append(("POST", url, payload))
            if "targets" in payload:
                return json.dumps({"scoreSets": by_targets, "numScoreSets": 2}).encode()
            return json.dumps({"scoreSets": pages[1 if payload.get("offset") else 0], "numScoreSets": 4}).encode()
        core._MAVE_HOOKS["post"] = post
        got = sorted(s["urn"] for s in core.mavedb_search("TP53", "P04637"))
        self.assertEqual(got, ["urn:mavedb:00000001-a-1", "urn:mavedb:00000002-a-1", "urn:mavedb:00000003-a-1", "urn:mavedb:00000068-b-1"])
        self.assertEqual([c[2] for c in net.calls], [{"targets": ["TP53"]}, {"text": "TP53"}, {"text": "TP53", "offset": 2}])
        core._mave_reset()

        def post2(url, payload):
            if "targets" in payload:
                return json.dumps({"scoreSets": by_targets, "numScoreSets": 2}).encode()
            raise OSError("x")
        core._MAVE_HOOKS["post"] = post2
        self.assertEqual(len(core.mavedb_search("TP53", "P04637")), 2)

    def test_errors_never_raise_and_negative_cache(self):
        net = FakeNet().install()
        net.reply = OSError("offline")
        self.assertEqual(core.mavedb_search("TP53", "P04637"), {"error": "network"})
        self.assertEqual(core.mavedb_search("TP53", "P04637"), {"error": "network"})
        self.assertEqual(len(net.calls), 1)                       # negative cache: not re-asked at once
        net.now += core.MAVE_FAIL_TTL + 1
        net.reply = SEARCH
        self.assertIsInstance(core.mavedb_search("TP53", "P04637"), list)
        self.assertEqual(len(net.calls), 3)                       # retry: targets + text calls

    def test_scores_parse(self):
        net = FakeNet().install()
        net.reply = CSV68
        rows = core.mavedb_scores(URN68)
        self.assertEqual(net.calls[0][:2], ("GET", "https://api.mavedb.org/api/v1/score-sets/%s/scores" % URN68))
        self.assertEqual(len(rows), 200)
        self.assertEqual(sorted(rows[0]), ["hgvsPro", "score"])
        self.assertTrue(any(r["hgvsPro"] == "p.Arg273His" and abs(r["score"] - 1.0778441621853183) < 1e-12 for r in rows))
        net.reply = CSV97
        rows97 = core.mavedb_scores(URN97)
        self.assertTrue(150 < len(rows97) < 200)
        self.assertTrue(any(r["hgvsPro"] == "NP_009225.1:p.Cys27Phe" for r in rows97))
        net = FakeNet().install()
        net.reply = "accession,hgvs_pro\nx#1,p.Arg1His\n"
        self.assertEqual(core.mavedb_scores("urn:mavedb:00000000-x-1"), {"error": "format"})
        net = FakeNet().install()
        net.reply = INFO68
        info = core.mavedb_set(URN68)
        self.assertEqual(info["license"], "CC0 (Public domain)")
        self.assertTrue(info["calibrations"])
        self.assertIn("TP53", info["genes"])
        self.assertIn("P04637", info["uniprotIds"])

    def test_hgvs(self):
        p = core.parse_mave_hgvs
        self.assertEqual(p("p.Arg273His"), {"wt": "R", "pos": 273, "mt": "H"})
        self.assertEqual(p("NP_009225.1:p.Cys27Phe"), {"wt": "C", "pos": 27, "mt": "F"})
        self.assertEqual(p("p.Arg273="), {"wt": "R", "pos": 273, "mt": "="})
        self.assertEqual(p("p.Arg273Ter"), {"wt": "R", "pos": 273, "mt": "*"})
        for h in ("p.[Arg273His;Ala276Val]", "p.Arg273_Ala276del", "p.Met1?", "NA", "", None, "p.Ter394Cys"):
            self.assertIsNone(p(h), h)

    def _rows(self, text):
        net = FakeNet().install()
        net.reply = text
        return core.mavedb_scores("urn:mavedb:00000000-x-1")

    def test_mave_offset_tp53(self):
        o = core.mave_offset(self._rows(CSV68), TP53_SEQ)
        self.assertEqual(o["offset"], 0)
        self.assertGreaterEqual(o["agreement"], 0.95)
        self.assertEqual(o["n"], 200)
        self.assertEqual(core.mave_offset([], TP53_SEQ), {"offset": 0, "agreement": 0, "n": 0})

    def test_mave_offset_partial_construct(self):
        rows = self._rows(CSV97)
        o = core.mave_offset(rows, BRCA1_SEQ)
        self.assertEqual(o["offset"], 0)
        self.assertGreaterEqual(o["agreement"], 0.95)
        self.assertEqual(o["n"], len(rows))
        a13 = {"R": "Arg"}
        shifted = []
        for r in rows:
            p = core.parse_mave_hgvs(r["hgvsPro"])
            mt = "=" if p["mt"] == "=" else "Ter" if p["mt"] == "*" else core._AA1_TO_3[p["mt"]]
            shifted.append({"hgvsPro": "p.%s%d%s" % (core._AA1_TO_3[p["wt"]], p["pos"] + 100, mt), "score": r["score"]})
        s = core.mave_offset(shifted, BRCA1_SEQ)
        self.assertEqual(s["offset"], -100)
        self.assertGreaterEqual(s["agreement"], 0.95)
        self.assertEqual(a13["R"], "Arg")

    def test_mave_reject_low_agreement(self):
        rows = self._rows(CSV68)
        wrong = core.mave_offset(rows, BRCA1_SEQ)
        self.assertLess(wrong["agreement"], 0.95)
        out = core.dms_layer(URN68, rows, BRCA1_SEQ, INFO68["scoreCalibrations"])
        self.assertFalse(out["ok"])
        self.assertEqual(out["error"], "low_agreement")
        self.assertIn(URN68, out["message"])
        self.assertIn("%.1f%%" % (wrong["agreement"] * 100), out["message"])
        self.assertNotIn("agg", out)
        self.assertEqual(core.DMS_MIN_AGREEMENT, 0.95)

    def test_aggregate_position_273(self):
        rows = self._rows(CSV68)
        agg = core.aggregate_dms(rows, 0, INFO68["scoreCalibrations"])
        hand = []
        for line in CSV68.splitlines():
            c = line.split(",")
            if len(c) > 4 and c[3].startswith("p.Arg273") and not c[3].endswith(("=", "Ter")):
                hand.append(float(c[4]))
        self.assertEqual(len(hand), 19)
        e = agg["byPos"][273]
        self.assertEqual((e["median"], e["min"], e["max"], e["n"]), (_median(hand), min(hand), max(hand), 19))
        self.assertEqual(agg["bySub"]["273:H"], 1.0778441621853183)
        self.assertFalse([k for k in agg["bySub"] if k.endswith((":*", ":="))])
        noisy = [{"hgvsPro": "p.Arg273His", "score": 2}, {"hgvsPro": "p.Arg273Trp", "score": float("nan")},
                 {"hgvsPro": "p.Arg273Gly", "score": None}, {"hgvsPro": "p.[Arg273His;Ala276Val]", "score": 9},
                 {"hgvsPro": "p.Arg273=", "score": 7}, {"hgvsPro": "p.Arg273Ter", "score": 8}, {"hgvsPro": "p.Arg273Ala", "score": 4}]
        na = core.aggregate_dms(noisy, 0, None)["byPos"][273]
        self.assertEqual((na["median"], na["min"], na["max"], na["n"]), (3, 2, 4, 2))
        self.assertEqual(agg["bands"], {"normal": [None, 0.10230735910464617], "abnormal": [0.5039427641373324, None]})
        for cal in (None, []):
            self.assertEqual(core.aggregate_dms(rows, 0, cal)["bands"], {"normal": None, "abnormal": None})
        self.assertEqual(core.dms_mode(agg["bands"]), "calibrated")
        self.assertEqual(core.dms_mode({"normal": None, "abnormal": None}), "uncalibrated")
        self.assertEqual(core.DMS_UNCALIBRATED_LABEL, "uncalibrated: higher = ? (see assay)")

    def test_colours(self):
        rows = self._rows(CSV68)
        agg = core.aggregate_dms(rows, 0, INFO68["scoreCalibrations"])
        units = core.dms_units(agg)
        self.assertGreater(units[273], 0.75)
        rgb = core.ramp_rgb(core.DMS_RAMP, units[273])
        self.assertEqual(core.dms_colours(agg)[273], "#%02x%02x%02x" % tuple(rgb))
        u0 = core.dms_units(core.aggregate_dms(rows, 0, None))
        self.assertLess(min(u0.values()), 0.05)
        self.assertGreater(max(u0.values()), 0.95)
        q = core.dms_units(core.aggregate_dms([{"hgvsPro": "p.Arg1His", "score": 1}, {"hgvsPro": "p.Lys2Glu", "score": 5},
                                               {"hgvsPro": "p.Pro3Ser", "score": 9}], 0, None))
        self.assertEqual([q[1], q[2], q[3]], [0.5 / 3, 0.5, 2.5 / 3])
        layer = core.dms_layer(URN68, rows, TP53_SEQ, INFO68["scoreCalibrations"])
        self.assertTrue(layer["ok"])
        self.assertEqual((layer["offset"], layer["mode"]), (0, "calibrated"))
        self.assertEqual(core.dms_sub_score(layer["agg"], 273, "H"), 1.0778441621853183)
        self.assertIsNone(core.dms_sub_score(layer["agg"], 273, "R"))
        self.assertEqual(core.dms_csv_column(URN68), "dms_urn_mavedb_00000068_b_1")

    def test_load_state_and_csv_column(self):
        """dms_load: fetch set info + scores, check gene / accession, map, keep the active layer per accession;
        the CSV gets a dms_<urn> column; dms_clear removes it."""
        net = FakeNet().install()
        replies = {"scores": CSV68, "info": INFO68}
        net.get = lambda url: (net.calls.append(("GET", url, None)) or
                               (replies["scores"] if url.endswith("/scores") else json.dumps(replies["info"])).encode("utf-8"))
        core._MAVE_HOOKS["get"] = net.get
        ann = {"uid": "P04637", "gene": "TP53", "sequence": TP53_SEQ}
        out = core.dms_load(ann, URN68)
        self.assertTrue(out["ok"], out)
        self.assertEqual(out["urn"], URN68)
        self.assertEqual(out["license"], "CC0 (Public domain)")
        self.assertEqual(out["title"], INFO68["title"])
        self.assertEqual(out["mode"], "calibrated")
        self.assertIs(core.dms_active("P04637"), out["layer"])
        hdr, col = core.dms_csv_values("P04637")
        self.assertEqual(hdr, "dms_urn_mavedb_00000068_b_1")
        self.assertEqual(col[273], core._js_fixed(out["layer"]["agg"]["byPos"][273]["median"], 4))
        core.dms_clear("P04637")
        self.assertIsNone(core.dms_active("P04637"))
        self.assertIsNone(core.dms_csv_values("P04637"))
        # wrong protein: refused with a message naming the URN and the agreement; nothing active
        bad = core.dms_load({"uid": "P38398", "gene": "BRCA1", "sequence": BRCA1_SEQ}, URN68)
        self.assertFalse(bad["ok"])
        self.assertEqual(bad["error"], "low_agreement")
        self.assertIn(URN68, bad["message"])
        self.assertRegex(bad["message"], r"only \d+\.\d%")
        self.assertIsNone(core.dms_active("P38398"))
        # a set mapped to another gene whose residues nevertheless agree (a homologue's numbering) is refused too
        sib = json.loads(json.dumps(INFO68))
        sib["targetGenes"][0].update(mappedHgncName="TP63", uniprotIdFromMappedMetadata="Q9H3D4")
        replies["info"] = sib
        core._mave_reset()
        core._MAVE_HOOKS["get"] = net.get
        other = core.dms_load(ann, URN68)
        self.assertFalse(other["ok"])
        self.assertEqual(other["error"], "wrong_protein")
        self.assertIn(URN68, other["message"])
        self.assertIsNone(core.dms_active("P04637"))

    def test_load_async_delivers_from_thread(self):
        """dms_load_async runs dms_load off the caller's thread (PyMOL panel: no freeze) and hands the result to done()."""
        import threading
        net = FakeNet().install()
        core._MAVE_HOOKS["get"] = lambda url: (CSV68 if url.endswith("/scores") else json.dumps(INFO68)).encode("utf-8")
        got = []
        t = core.dms_load_async({"uid": "P04637", "gene": "TP53", "sequence": TP53_SEQ}, URN68,
                                lambda res: got.append((res, threading.current_thread().name)), wait=True)
        self.assertFalse(t.is_alive())
        self.assertTrue(got[0][0]["ok"])
        self.assertEqual(got[0][1], "ufv-mavedb")
        core.dms_clear("P04637")
        del net

    def test_vmd_ops_groups(self):
        """The VMD backend ops: load returns {hex: positions} groups of the active layer; refusal returns ok 0 + message."""
        core._MAVE_HOOKS["get"] = lambda url: (CSV68 if url.endswith("/scores") else json.dumps(INFO68)).encode("utf-8")
        ann = {"uid": "P04637", "gene": "TP53", "sequence": TP53_SEQ}
        core._CACHE["P04637"] = ann
        try:
            out = core._SERVE_OPS["mavedb_scores"]({"uid": "P04637", "urn": URN68})
            self.assertEqual(out["ok"], 1)
            self.assertEqual(out["license"], "CC0 (Public domain)")
            flat = {p: h for h, ps in out["groups"].items() for p in ps}
            self.assertEqual(flat, core.dms_active("P04637")["colours"])
            self.assertEqual(core._SERVE_OPS["mavedb_groups"]({"uid": "P04637"})["groups"], out["groups"])
            core._SERVE_OPS["mavedb_clear"]({"uid": "P04637"})
            self.assertEqual(core._SERVE_OPS["mavedb_groups"]({"uid": "P04637"}), {"ok": 0, "groups": {}})
            core._CACHE["P38398"] = {"uid": "P38398", "gene": "BRCA1", "sequence": BRCA1_SEQ}
            bad = core._SERVE_OPS["mavedb_scores"]({"uid": "P38398", "urn": URN68})
            self.assertEqual(bad["ok"], 0)
            self.assertIn(URN68, bad["message"])
        finally:
            core._CACHE.pop("P04637", None)
            core._CACHE.pop("P38398", None)


class MavedbCsv(unittest.TestCase):
    def test_residue_csv_has_dms_column(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        ann = {"uid": "P04637", "sequence": "MEEPQSDPSVEPPL", "ptms": [], "variants": [], "sites": [], "mutagenesis": [], "burden": set(),
               "amMap": {}, "gene": "TP53"}
        base = core._residue_csv_text(ann)
        self.assertNotIn("dms_", [l for l in base.splitlines() if not l.startswith("#")][0])   # line 1 is the provenance comment
        core._DMS_ACTIVE["P04637"] = {"urn": URN68, "agg": {"byPos": {3: {"median": 1.23456, "min": 1, "max": 2, "n": 4}}}}
        try:
            text = core._residue_csv_text(ann)
        finally:
            core._DMS_ACTIVE.pop("P04637", None)
        lines = [l for l in text.splitlines() if not l.startswith("#")]
        self.assertTrue(lines[0].endswith(",dms_urn_mavedb_00000068_b_1"))
        self.assertTrue(lines[3].endswith(",1.2346"))        # position 3
        self.assertTrue(lines[1].endswith(","))              # position 1: no DMS value
        del variation


if __name__ == "__main__":
    unittest.main()
