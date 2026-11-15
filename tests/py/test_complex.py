"""Task 12: ProtVar predicted complexes (core protvar_* mirrors of data.js protvarComplexes / api.js getProtvar*)."""
import json
import os
import unittest

from test_core_baseline import core, ROOT

FX = os.path.join(ROOT, "tests", "fixtures")


def _json(name):
    with open(os.path.join(FX, name), encoding="utf-8") as fh:
        return json.load(fh)


def _text(name):
    with open(os.path.join(FX, name), encoding="utf-8", newline="") as fh:
        return fh.read()


ROWS = _json("protvar_interaction_P04637_175_trim.json")
GENES_TSV = _text("protvar_genes_P04637_partners.tsv")
MODEL_HEAD = _text("protvar_P04637_P12273_model_head.pdb")


class Net:
    """Replaces the HTTP GET and the throttle clock: no network, no real sleeping."""

    def __init__(self, reply):
        self.reply, self.calls, self.t = reply, [], 7000.0

    def get(self, url, timeout=None):
        self.calls.append((url, self.t))
        r = self.reply(url)
        if isinstance(r, Exception):
            raise r
        return r if isinstance(r, bytes) else json.dumps(r).encode("utf-8")

    def install(self):
        core._protvar_reset()
        core._PROTVAR_HOOKS.update(get=self.get, now=lambda: self.t, sleep=self._sleep)
        return self

    def _sleep(self, s):
        self.t += s


class NotFound(Exception):
    code = 404


def V(position, consequence):
    return {"position": position, "consequence": consequence}


class ProtvarComplexes(unittest.TestCase):
    def setUp(self):
        core._PROVENANCE.clear()
        self.genes = core.protvar_parse_genes(GENES_TSV)

    def tearDown(self):
        core._protvar_reset()
        core._PROVENANCE.clear()

    def test_constants(self):
        self.assertEqual(core.PROTVAR_PDOCKQ_MIN, 0.23)
        self.assertEqual(core.PROTVAR_GROUP, "Predicted complexes (ProtVar)")
        self.assertEqual(core.PROTVAR_LOW_GROUP, "low confidence")
        self.assertEqual(core.PROTVAR_QUERY_POSITIONS, 5)
        self.assertEqual(core.PROTVAR_MIN_GAP_MS, 300)

    def test_genes(self):
        self.assertEqual((self.genes["P12273"], self.genes["O75832"], self.genes["P04637"]), ("PIP", "PSMD10", "TP53"))
        self.assertEqual(core.protvar_parse_genes(""), {})
        self.assertEqual(core.protvar_parse_genes(None), {})

    def test_parse_sort_chains(self):
        cx = core.protvar_complexes("P04637", ROWS, self.genes, 393)
        self.assertEqual(len(cx), len(ROWS))
        self.assertTrue(all(isinstance(c["pdockq"], float) and c["source"] == "ProtVar-complex" for c in cx))
        for a, b in zip(cx, cx[1:]):
            self.assertGreaterEqual(a["pdockq"], b["pdockq"])
        top = cx[0]
        self.assertEqual((top["key"], top["partner"], top["chains"]),
                         ("protvar:P04637-P61964", {"acc": "P61964", "gene": "WDR5"}, {"A": "P04637", "B": "P61964"}))
        self.assertEqual(top["label"], "WDR5 (P61964) · pDockQ 0.67 · predicted")
        self.assertEqual(top["url"], "https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/P61964/model")
        sw = next(c for c in cx if c["key"] == "protvar:O75832-P04637")
        self.assertEqual((sw["chains"], sw["ourChain"], sw["partnerChain"]), ({"A": "O75832", "B": "P04637"}, "B", "A"))
        self.assertEqual((top["ourChain"], top["partnerChain"]), ("A", "B"))
        self.assertTrue(all(not c["lowConfidence"] for c in cx))

    def test_low_confidence_group(self):
        synth = ROWS + [
            {"a": "P04637", "b": "Q00001", "pdockq": 0.2299}, {"a": "Q00002", "b": "P04637", "pdockq": 0.23},
            {"a": "P04637", "b": "Q00003", "pdockq": 0.1}, {"a": "P04637", "b": "P61964", "pdockq": 0.9},
            {"a": "P61964", "b": "P04637", "pdockq": 0.2}, {"a": "P04637", "b": "Q00004", "pdockq": "x"},
            {"a": "P04637", "b": "bad acc", "pdockq": 0.5}, {"a": "Q1", "b": "Q2", "pdockq": 0.5}, None, {}]
        sc = core.protvar_complexes("P04637", synth, self.genes, 393)
        self.assertEqual(len(sc), len(ROWS) + 3)
        self.assertEqual((sc[0]["key"], sc[0]["pdockq"]), ("protvar:P04637-P61964", 0.9))
        self.assertEqual([c["key"] for c in sc if c["lowConfidence"]], ["protvar:P04637-Q00001", "protvar:P04637-Q00003"])
        first_low = next(i for i, c in enumerate(sc) if c["lowConfidence"])
        self.assertTrue(all(c["lowConfidence"] for c in sc[first_low:]))
        self.assertFalse(next(c for c in sc if c["key"] == "protvar:Q00002-P04637")["lowConfidence"])
        self.assertEqual([c["pdockq"] for c in sc[first_low:]], [0.2299, 0.1])
        self.assertEqual(next(c for c in sc if c["key"] == "protvar:P04637-Q00001")["label"],
                         "Q00001 · pDockQ 0.23 · predicted · low confidence")
        self.assertEqual(core.protvar_complexes("P04637", [], self.genes), [])
        self.assertEqual(core.protvar_complexes("P04637", None, self.genes), [])

    def test_load_mapping_identity(self):
        cx = core.protvar_complexes("P04637", ROWS, self.genes, 393)
        top, sw = cx[0], next(c for c in cx if c["key"] == "protvar:O75832-P04637")
        self.assertEqual(core.protvar_residue_accession(top, "B", 10), ["P61964", 10])
        self.assertEqual(core.protvar_residue_accession(top, "A", 175), ["P04637", 175])
        self.assertEqual(core.protvar_residue_accession(sw, "A", 10), ["O75832", 10])
        self.assertIsNone(core.protvar_residue_accession(top, "C", 10))
        self.assertIsNone(core.protvar_residue_accession(top, "B", 0))
        pm = top["partners"][0]
        self.assertEqual((pm["accession"], pm["chainId"], pm["uniprotStart"], pm["startAuthor"]), ("P61964", "B", 1, 1))
        self.assertEqual(pm["startAuthor"] + (10 - pm["uniprotStart"]), 10)
        self.assertEqual(top["numbering"], "protvar")
        # the shared partner-chain machinery resolves partner UniProt positions to chain residues unchanged
        self.assertEqual(core._partner_uni_to_author("", pm)(10), 10)

    def test_virtual_object_for_vmd(self):
        cx = core.protvar_complexes("P04637", ROWS, self.genes, 393)
        sw = next(c for c in cx if c["key"] == "protvar:O75832-P04637")
        vs = core._vmd_structure(sw)
        self.assertEqual((vs["source"], vs["ourChain"], vs["partnerChain"], vs["partnerAcc"], vs["partnerGene"]),
                         ("ProtVar-complex", "B", "A", "O75832", "PSMD10"))
        self.assertAlmostEqual(vs["pdockq"], 0.641777)
        vo = core._vmd_vobj({"map": {"mode": "identity", "exclude": ["A"]}, "struct": {k: str(v) for k, v in vs.items() if v not in ("", None, [])}}, "P04637")
        mp = core.UFV_MAPS[vo]
        self.assertEqual(mp["mode"], "identity")
        self.assertEqual(sorted(mp["exclude"]), ["A"])
        self.assertEqual([(p["accession"], p["chainId"]) for p in mp["partners"]], [("O75832", "A")])
        self.assertIsNone(core._resi_to_uni(vo, "A", 10))                 # the partner chain carries no UniProt position of ours
        self.assertEqual(core._resi_to_uni(vo, "B", 175), 175)
        self.assertEqual(core._partner_maps(vo)[0][0], "O75832")

    def test_plddt_fade(self):
        self.assertTrue(core.is_low_confidence(55, "ProtVar-complex"))
        self.assertFalse(core.is_low_confidence(85, "ProtVar-complex"))
        self.assertFalse(core.is_low_confidence(70, "protvar-complex"))
        self.assertFalse(core.is_low_confidence(55, "PDB"))
        self.assertEqual(core.confidence_effective("ProtVar-complex")[0], "ProtVar-complex")

    def test_query_positions(self):
        self.assertEqual(core.protvar_query_positions([V(30, "Pathogenic"), V(6, "Likely pathogenic"), V(6, "Pathogenic"), V(9, "Benign")]), [6, 30])
        self.assertEqual(core.protvar_query_positions([V(i + 1, "Pathogenic") for i in range(100)]), [1, 26, 51, 75, 100])
        self.assertEqual(core.protvar_query_positions([V(5, "Benign"), V(2, "Uncertain significance")]), [2, 5])
        self.assertEqual(core.protvar_query_positions([]), [])
        self.assertEqual(core.protvar_query_positions(None), [])
        self.assertEqual(core.protvar_query_positions([V(1, "Pathogenic"), V(2, "Pathogenic"), V(3, "Pathogenic")], 1), [1])
        # positions beyond the sequence length (variants of other isoforms in the feed) are not asked
        self.assertEqual(core.protvar_query_positions([V(6, "Pathogenic"), V(1022, "Pathogenic"), V(393, "Pathogenic")], None, 393), [6, 393])
        self.assertEqual(core.protvar_query_positions([V(6, "Pathogenic"), V(1022, "Pathogenic")], None, 0), [6, 1022])
        self.assertEqual(core.protvar_query_positions([V(500, "Pathogenic")], None, 393), [])

    def _live(self, url):
        B = "https://www.ebi.ac.uk/ProtVar/api/prediction/interaction"
        if url == B + "/P04637/175":
            return ROWS
        if url.startswith(B + "/P04637/") and url.endswith("/model"):
            return MODEL_HEAD.encode("utf-8")
        if url.startswith(B + "/P04637/"):
            return NotFound()
        if "rest.uniprot.org/uniprotkb/accessions" in url:
            return GENES_TSV.encode("utf-8")
        raise AssertionError("unexpected request " + url)

    def test_interactions_shape_throttle_cache(self):
        net = Net(self._live).install()
        r = core.protvar_interactions("P04637", 175)
        self.assertEqual([c[0] for c in net.calls], ["https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/175"])
        self.assertEqual((len(r["rows"]), r["positions"]), (len(ROWS), [175]))
        none = core.protvar_interactions("P04637", 6)           # 404: no interface at this position -> empty, not an error
        self.assertEqual((none["rows"], none.get("error")), ([], None))
        self.assertGreaterEqual(net.calls[1][1] - net.calls[0][1], 0.3 - 1e-6)
        core.protvar_interactions("P04637", 175)
        self.assertEqual(len(net.calls), 2)                      # session cache (also for the 404)
        core.protvar_interactions("P04637", 6)
        self.assertEqual(len(net.calls), 2)
        self.assertEqual(core.protvar_interactions("nope", 1)["error"], "accession")
        self.assertEqual(core.protvar_interactions("P04637", 0)["error"], "position")
        self.assertEqual(core.protvar_interactions("P04637", 1.5)["error"], "position")
        self.assertEqual(len(net.calls), 2)

    def test_list_complexes_dedupe_genes_provenance(self):
        net = Net(self._live).install()
        vars_ = [V(6, "Pathogenic"), V(175, "Pathogenic"), V(300, "Benign")]
        res = core.protvar_list_complexes("P04637", vars_, 393)
        inter = [c[0] for c in net.calls if "/model" not in c[0] and "rest.uniprot" not in c[0]]
        self.assertEqual(inter, ["https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/6",
                                 "https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/175"])
        self.assertEqual(len([c for c in net.calls if "rest.uniprot.org" in c[0]]), 1)
        self.assertEqual(len(res["complexes"]), len(ROWS))
        self.assertEqual(res["complexes"][0]["partner"]["gene"], "WDR5")
        prov = [p for p in core.provenance("P04637") if p["source"] == "ProtVar"]
        self.assertEqual(len(prov), 1)
        self.assertIn("prediction/interaction/P04637/", prov[0]["url"])
        self.assertEqual(core.provenance("P61964"), [])
        n = len(net.calls)
        core.protvar_list_complexes("P04637", vars_, 393)
        self.assertEqual(len(net.calls), n)                      # cached per session
        net = Net(self._live).install()                          # no variants -> no request
        self.assertEqual((core.protvar_list_complexes("P04637", [], 393)["complexes"], net.calls), ([], []))
        core._PROVENANCE.clear()
        net = Net(self._live).install()                          # nothing found: nothing recorded
        self.assertEqual(core.protvar_list_complexes("P04637", [V(6, "Pathogenic")], 393)["complexes"], [])
        self.assertEqual([p for p in core.provenance("P04637") if p["source"] == "ProtVar"], [])

    def test_gene_lookup_failure_still_lists(self):
        net = Net(lambda u: OSError("down") if "rest.uniprot.org" in u else self._live(u)).install()
        res = core.protvar_list_complexes("P04637", [V(175, "Pathogenic")], 393)
        self.assertEqual(len(res["complexes"]), len(ROWS))
        self.assertIsNone(res["complexes"][0]["partner"]["gene"])
        self.assertEqual(res["complexes"][0]["label"], "P61964 · pDockQ 0.67 · predicted")

    def test_errors_negative_cache_format(self):
        net = Net(lambda u: OSError("offline")).install()
        self.assertEqual(core.protvar_interactions("P04637", 175)["error"], "network")
        n = len(net.calls)
        self.assertEqual(core.protvar_interactions("P04637", 176)["error"], "network")
        self.assertEqual(core.protvar_list_complexes("P04637", [V(175, "Pathogenic")], 393)["error"], "network")
        self.assertEqual(len(net.calls), n)                      # negative cache window
        net.t += core.PROTVAR_FAIL_TTL_MS / 1000.0 + 1
        net.reply = self._live
        self.assertNotIn("error", core.protvar_interactions("P04637", 175))
        net = Net(lambda u: {"not": "an array"}).install()
        self.assertEqual(core.protvar_interactions("P04637", 175)["error"], "format")

    def test_partial_listing_is_not_cached(self):
        """One position answered, a later one failed: the rows that arrived are listed (partial) but not cached as the complete listing."""
        def reply(u):
            if u.endswith("/P04637/300"):
                return OSError("offline")
            return self._live(u)
        net = Net(reply).install()
        pv = [V(175, "Pathogenic"), V(300, "Pathogenic")]
        part = core.protvar_list_complexes("P04637", pv, 393)
        self.assertTrue(part.get("partial"))
        self.assertEqual(len(part["complexes"]), len(ROWS))
        net.t += core.PROTVAR_FAIL_TTL_MS / 1000.0 + 1
        net.reply = self._live
        n = len(net.calls)
        full = core.protvar_list_complexes("P04637", pv, 393)
        self.assertFalse(full.get("partial") or full.get("error"))
        self.assertGreater(len(net.calls), n)                    # asked again
        n = len(net.calls)
        core.protvar_list_complexes("P04637", pv, 393)
        self.assertEqual(len(net.calls), n)                      # the complete listing is cached

    def test_protvar_failure_does_not_stop_the_rest_of_the_list_being_cached(self):
        """list_structures: a ProtVar-only network failure still caches the PDBe / AlphaFold list; only ProtVar is asked again later."""
        net = Net(lambda u: OSError("offline")).install()
        saved = (core._alphafold_url, core._isoform_structures, core._experimental_structures, core._beacons_models, dict(core._CACHE))
        core._alphafold_url = lambda uid: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb"
        core._isoform_structures = lambda uid, n=0: []
        core._experimental_structures = lambda uid, n=0: []
        core._beacons_models = lambda uid, n=0: []
        core._CACHE["P04637"] = {"variants": [V(6, "Pathogenic"), V(175, "Pathogenic")], "sequence": "M" * 393}
        core._STRUCT_CACHE.pop("P04637", None)
        core._PV_RETRY.discard("P04637")
        try:
            out = core.list_structures("P04637", 393)
            self.assertEqual([s["source"] for s in out], ["AlphaFold"])
            self.assertIn("P04637", core._STRUCT_CACHE, "the AlphaFold list was cached although ProtVar failed")
            self.assertIn("ProtVar", core.structure_notice("P04637"))
            calls = len(net.calls)
            core.list_structures("P04637", 393)                  # inside the failure window: no new request, still the same list
            self.assertEqual(len(net.calls), calls)
            net.t += core.PROTVAR_FAIL_TTL_MS / 1000.0 + 1
            net.reply = self._live
            out = core.list_structures("P04637", 393)            # ProtVar is back: only ProtVar was asked, the complexes appear
            self.assertEqual(out[0]["source"], "AlphaFold")
            self.assertEqual(len(out) - 1, len(ROWS))
            self.assertEqual(core.structure_notice("P04637"), "")
        finally:
            core._alphafold_url, core._isoform_structures, core._experimental_structures, core._beacons_models = saved[:4]
            core._CACHE.clear()
            core._CACHE.update(saved[4])
            core._STRUCT_CACHE.pop("P04637", None)
            core._PV_RETRY.discard("P04637")
            core._PV_NOTICES.pop("P04637", None)

    def test_model(self):
        net = Net(self._live).install()
        m = core.protvar_complex_model("P04637", "P12273")
        self.assertEqual([c[0] for c in net.calls], ["https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/P12273/model"])
        self.assertEqual((m["url"], m["text"], m["chains"]), (net.calls[0][0], MODEL_HEAD, ["A", "B"]))
        self.assertEqual(core.protvar_complex_model("P04637", "x y")["error"], "accession")
        net = Net(lambda u: NotFound()).install()
        self.assertEqual(core.protvar_complex_model("P04637", "P12273")["error"], "not_found")
        net = Net(lambda u: b"<html>not a pdb</html>").install()
        self.assertEqual(core.protvar_complex_model("P04637", "P12273")["error"], "format")

    def test_list_structures_appends_complexes(self):
        """list_structures: AlphaFold, ..., then the ProtVar complexes (confident group first); the model downloads through protvar_complex_model."""
        net = Net(self._live).install()
        saved = (core._alphafold_url, core._isoform_structures, core._experimental_structures, core._beacons_models, dict(core._CACHE))
        core._alphafold_url = lambda uid: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb"
        core._isoform_structures = lambda uid, n=0: []
        core._experimental_structures = lambda uid, n=0: []
        core._beacons_models = lambda uid, n=0: []
        core._CACHE["P04637"] = {"variants": [V(6, "Pathogenic"), V(175, "Pathogenic")], "sequence": "M" * 393}
        core._STRUCT_CACHE.pop("P04637", None)
        try:
            out = core.list_structures("P04637", 393, force=False)
        finally:
            core._alphafold_url, core._isoform_structures, core._experimental_structures, core._beacons_models = saved[:4]
            core._CACHE.clear()
            core._CACHE.update(saved[4])
            core._STRUCT_CACHE.pop("P04637", None)
        self.assertEqual(out[0]["source"], "AlphaFold")
        self.assertTrue(all(s["source"] == "ProtVar-complex" for s in out[1:]))
        self.assertEqual(len(out) - 1, len(ROWS))
        self.assertEqual(out[1]["key"], "protvar:P04637-P61964")
        self.assertEqual(out[1]["label"], "WDR5 (P61964) · pDockQ 0.67 · predicted")
        # the loader downloads the model through the throttled, validated path (chain A / chain B of the key's accessions)
        net.calls.clear()
        data, ext = core._fetch_model_text(out[1])
        self.assertEqual((data, ext), (MODEL_HEAD, "pdb"))
        self.assertEqual([c[0] for c in net.calls], ["https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/P61964/model"])

    def test_listed_with_structures(self):
        """list_structures appends the complexes (source ProtVar-complex) after the computed models; _STRUCT_CACHE keeps them."""
        cx = core.protvar_complexes("P04637", ROWS, self.genes, 393)
        self.assertEqual(core._structure_rank(cx[0]), 3)
        self.assertEqual(core._structure_label(cx[0]), cx[0]["label"])
        v = core._vmd_structure(cx[0])
        self.assertEqual((v["key"], v["numbering"], v["source"]), ("protvar:P04637-P61964", "protvar", "ProtVar-complex"))


if __name__ == "__main__":
    unittest.main()
