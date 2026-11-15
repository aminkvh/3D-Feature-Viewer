"""Task 11: ClinVar link-outs and on-demand last-evaluated date (core clinvar_ids / clinvar_parse_summary / clinvar_summary)."""
import copy
import json
import os
import unittest

from test_core_baseline import core, FIXTURE, ROOT

FX = os.path.join(ROOT, "tests", "fixtures")


def _load(name):
    with open(os.path.join(FX, name), encoding="utf-8") as fh:
        return json.load(fh)


class Net:
    """Replaces the HTTP GET and the throttle clock: no network, no real sleeping."""

    def __init__(self, reply):
        self.reply, self.calls, self.sleeps, self.t = reply, [], [], 5000.0

    def get(self, url):
        self.calls.append((url, self.t))
        r = self.reply(url)
        if isinstance(r, Exception):
            raise r
        return json.dumps(r).encode("utf-8")

    def install(self):
        core._clinvar_reset()
        core._CLINVAR_HOOKS.update(get=self.get, now=lambda: self.t, sleep=self._sleep)
        return self

    def _sleep(self, s):
        self.sleeps.append(s)
        self.t += s


class ClinvarLink(unittest.TestCase):
    def setUp(self):
        self.esearch = _load("clinvar_esearch_RCV000013173.json")
        self.esummary = _load("clinvar_esummary_12374.json")
        core._PROVENANCE.clear()

    def tearDown(self):
        core._clinvar_reset()
        core._PROVENANCE.clear()

    def _live(self, url):
        return self.esearch if "esearch" in url else self.esummary

    def test_ids(self):
        vs = core._extract_variants(_load(os.path.basename(FIXTURE)), None)
        s9n = next(v for v in vs if v["position"] == 9 and v["mutant"] == "N")
        v10f = next(v for v in vs if v["position"] == 10 and v["mutant"] == "F")
        self.assertEqual(core.clinvar_ids(s9n), ["RCV000534258", "RCV004787847"])
        self.assertEqual(core.clinvar_ids(v10f), ["RCV001243833", "RCV003294139"])
        self.assertEqual(core.clinvar_ids(vs[0]), [])
        self.assertEqual(core.clinvar_ids({}), [])
        self.assertEqual(core.clinvar_ids({"xrefs": [
            {"name": "ClinVar", "id": "RCV000000001"}, {"name": "ClinVar", "id": "RCV000000001"},
            {"name": "clinvar", "id": "RCV000000002"}, {"name": "ClinVar", "id": "VCV000000009"},
            {"name": "ClinVar", "id": "junk"}, {"name": "ClinGen", "id": "RCV000000003"}]}),
            ["RCV000000001", "RCV000000002"])

    def test_parse_live_fixture(self):
        s = core.clinvar_parse_summary(self.esummary, "RCV000013173")
        self.assertEqual((s["rcv"], s["vcv"], s["reviewStatus"], s["lastEvaluated"], s["condition"]),
                         ("RCV000013173", "VCV000012374", "reviewed by expert panel", "2024-09-06", "Li-Fraumeni syndrome"))
        self.assertEqual(s["url"], "https://www.ncbi.nlm.nih.gov/clinvar/RCV000013173/")
        self.assertEqual(s["stars"], 3)
        self.assertEqual(s["stars"], core._clinvar_stars([s["reviewStatus"]]))
        self.assertIn("RCV000131301", s["rcvs"])

    def test_parse_old_shape_and_errors(self):
        old = {"result": {"uids": ["7"], "7": {"uid": "7", "accession": "VCV000000007", "clinical_significance": {
            "description": "Pathogenic", "last_evaluated": "2017/02/09 00:00", "review_status": "criteria provided, single submitter",
            "trait_set": [{"trait_name": "A"}, {"trait_name": "B"}, {"trait_name": "A"}]}}}}
        o = core.clinvar_parse_summary(old, "RCV000000007")
        self.assertEqual((o["reviewStatus"], o["lastEvaluated"], o["condition"], o["stars"]),
                         ("criteria provided, single submitter", "2017-02-09", "A; B", 1))
        both = copy.deepcopy(old)
        both["result"]["7"]["germline_classification"] = {"last_evaluated": "2025/01/02 00:00", "review_status": "practice guideline",
                                                           "trait_set": [{"trait_name": "G"}]}
        b = core.clinvar_parse_summary(both, "RCV000000007")
        self.assertEqual((b["lastEvaluated"], b["stars"]), ("2025-01-02", 4))
        self.assertEqual(core.clinvar_parse_summary({"result": {"uids": []}}, "RCV000000007")["error"], "not_found")
        self.assertEqual(core.clinvar_parse_summary(None, "RCV000000007")["error"], "not_found")
        n = core.clinvar_parse_summary({"result": {"uids": ["9"], "9": {"uid": "9", "accession": "VCV000000009"}}}, "RCV000000009")
        self.assertEqual((n["reviewStatus"], n["lastEvaluated"], n["condition"], n["stars"]), ("", "", "", None))

    def test_detail_text(self):
        s = core.clinvar_parse_summary(self.esummary, "RCV000013173")
        base = "ClinVar now: ★★★☆ (reviewed by expert panel), last evaluated 2024-09-06, Li-Fraumeni syndrome"
        self.assertEqual(core.clinvar_detail_text(s, 3), base)
        self.assertEqual(core.clinvar_detail_text(s, None), base)
        self.assertEqual(core.clinvar_detail_text(s, 2), base + "; UniProt/EBI: ★★☆☆")
        n = core.clinvar_parse_summary({"result": {"uids": ["9"], "9": {"uid": "9", "accession": "VCV000000009"}}}, "RCV000000009")
        self.assertTrue(core.clinvar_detail_text(n, 1).startswith("ClinVar now: no review status"))

    def test_fetch_throttle_cache_provenance(self):
        net = Net(self._live).install()
        self.assertEqual(core.CLINVAR_MIN_GAP_MS, 334)
        r = core.clinvar_summary("RCV000013173", "P04637")
        B = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
        self.assertEqual([c[0] for c in net.calls], [
            B + "/esearch.fcgi?db=clinvar&term=RCV000013173%5Brcvacc%5D&retmode=json&tool=3DFeatureViewer",
            B + "/esummary.fcgi?db=clinvar&id=12374&retmode=json&tool=3DFeatureViewer"])
        self.assertGreaterEqual(net.calls[1][1] - net.calls[0][1], 0.334 - 1e-6)
        self.assertEqual((r["rcv"], r["lastEvaluated"], r["reviewStatus"]), ("RCV000013173", "2024-09-06", "reviewed by expert panel"))
        prov = [p for p in core.provenance("P04637") if p["source"] == "ClinVar (NCBI)"]
        self.assertEqual(len(prov), 1)
        self.assertTrue(prov[0]["version"].startswith("VCV000012374"))
        self.assertEqual(prov[0]["url"], r["url"])
        core.clinvar_summary("RCV000013173", "P04637")
        sib = core.clinvar_summary("RCV000131301", "P04637")          # same variant: no further request
        self.assertEqual(len(net.calls), 2)
        self.assertEqual((sib["rcv"], sib["lastEvaluated"], sib["url"]),
                         ("RCV000131301", "2024-09-06", "https://www.ncbi.nlm.nih.gov/clinvar/RCV000131301/"))

    def test_no_accession_no_record_and_bad_rcv(self):
        net = Net(self._live).install()
        core.clinvar_summary("RCV000013173")
        self.assertEqual(core.provenance("P04637"), [])
        self.assertEqual(core.clinvar_summary("not-an-rcv")["error"], "accession")
        self.assertEqual(len(net.calls), 2)

    def test_spacing_between_all_requests(self):
        def reply(url):
            if "esearch" in url:
                return {"esearchresult": {"idlist": [str(100 + len(net.calls))]}}
            return {"result": {"uids": ["x"], "x": {"uid": "x", "accession": "VCV1", "germline_classification": {
                "review_status": "practice guideline", "last_evaluated": "2020/01/01 00:00"}}}}
        net = Net(reply).install()
        for a in ("RCV000000011", "RCV000000012", "RCV000000013"):
            core.clinvar_summary(a)
        ts = [c[1] for c in net.calls]
        self.assertEqual(len(ts), 6)
        for i in range(3, len(ts)):
            self.assertGreaterEqual(ts[i] - ts[i - 3], 1.0)

    def test_429_retried_once(self):
        err = OSError("429")
        err.code = 429
        net = Net(lambda url: err).install()
        self.assertEqual(core.clinvar_summary("RCV000000021")["error"], "rate_limited")
        self.assertEqual(len(net.calls), 2)
        self.assertGreaterEqual(net.calls[1][1] - net.calls[0][1], core.CLINVAR_RETRY_MS / 1000.0 - 1e-6)
        state = {"n": 0}

        def once(url):
            state["n"] += 1
            return err if state["n"] == 1 else self._live(url)
        Net(once).install()
        self.assertNotIn("error", core.clinvar_summary("RCV000013173"))

    def test_errors_are_results_and_failures_not_cached_but_negative_cached(self):
        net = Net(lambda url: OSError("offline")).install()
        self.assertEqual(core.clinvar_summary("RCV000000021")["error"], "network")
        n = len(net.calls)
        self.assertEqual(core.clinvar_summary("RCV000000021")["error"], "network")
        self.assertEqual(len(net.calls), n, "network failure is negative-cached")
        net.t += core.CLINVAR_FAIL_TTL_MS / 1000.0 + 1
        net.reply = lambda url: {"esearchresult": {"idlist": []}}
        self.assertEqual(core.clinvar_summary("RCV000000021")["error"], "not_found")
        net.reply = self._live
        self.assertNotIn("error", core.clinvar_summary("RCV000013173"))

    def test_position_rows_and_lines(self):
        net = Net(self._live).install()
        many = ["RCV%09d" % i for i in (13173, 131301, 204931, 213054, 239398, 421746, 785352)]
        ann = {"uid": "P04637", "variants": [
            {"position": 175, "wildType": "R", "mutant": "H", "clinvarStars": 3, "xrefs": [{"name": "ClinVar", "id": i} for i in many]},
            {"position": 175, "wildType": "R", "mutant": "C", "clinvarStars": None, "xrefs": []},
            {"position": 176, "wildType": "C", "mutant": "F", "xrefs": [{"name": "ClinVar", "id": "RCV000000099"}]}]}
        rows, stop = core.clinvar_position(ann, 175)
        self.assertIsNone(stop)
        self.assertEqual([r["change"] for r in rows], ["R175H"])
        self.assertEqual(rows[0]["rcvs"], many)
        self.assertEqual(len(net.calls), 2, "one request pair per variation")
        lines = core.clinvar_lines(rows, 175, stop)
        B = "https://www.ncbi.nlm.nih.gov/clinvar/"
        self.assertEqual(lines, [
            "R175H",
            "  RCVs (7): " + " ".join("%s%s/" % (B, i) for i in many[:5]) + " ... (all: " + B + "variation/12374/)",
            "  ClinVar now: \u2605\u2605\u2605\u2606 (reviewed by expert panel), last evaluated 2024-09-06, Li-Fraumeni syndrome"])
        short = [{"position": 1, "wildType": "A", "mutant": "B", "xrefs": [{"name": "ClinVar", "id": i} for i in many[:2]]}]
        sl = core.clinvar_lines(*core.clinvar_position({"uid": "P04637", "variants": short}, 1))
        self.assertEqual(sl[1], "  RCVs (2): %s%s/ %s%s/" % (B, many[0], B, many[1]))
        self.assertEqual(core.clinvar_lines([], 1), ["no ClinVar accessions at position 1."])

    def test_outage_one_attempt_for_many_rcvs(self):
        calls = []

        def boom(url):
            calls.append(url)
            return OSError("unreachable")
        net = Net(boom).install()
        ids = ["RCV%09d" % (500 + i) for i in range(21)]
        ann = {"uid": "P04637", "variants": [
            {"position": 175, "wildType": "R", "mutant": "H", "xrefs": [{"name": "ClinVar", "id": i} for i in ids]},
            {"position": 175, "wildType": "R", "mutant": "C", "xrefs": [{"name": "ClinVar", "id": "RCV000000777"}]}]}
        rows, stop = core.clinvar_position(ann, 175)
        self.assertEqual(stop, "network")
        self.assertEqual(len(net.calls), 1, "exactly one attempt for a 21-RCV position")
        lines = core.clinvar_lines(rows, 175, stop)
        self.assertEqual(lines[-1], core.CLINVAR_STOP_TEXT["network"])
        self.assertEqual(rows[1]["error"], "skipped")
        self.assertNotIn("ClinVar details unavailable", "\n".join(lines[3:]))   # the skipped variant is not reported as asked
        self.assertEqual(core.CLINVAR_TIMEOUT_MS, 15000)
        # the host-level negative cache also covers separate commands
        core.clinvar_position(ann, 175)
        self.assertEqual(len(net.calls), 1)

if __name__ == "__main__":
    unittest.main()
