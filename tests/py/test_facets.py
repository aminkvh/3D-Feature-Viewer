"""Share-link filters and the dms: facet, core side (mirror of tests/js/facets.test.js): the canonical queries the browser writes
(tests/fixtures/facet_queries.json, incl. EMPTY sets) select the right rows in core.ann_search; the dms: facet; the query that
reproduces the variants shown (ann_shared_query: ufv_state save / url in PyMOL and VMD); the CSV provenance header after a
gnomAD merge."""
import json
import os
import unittest

from test_core_baseline import core, FIXTURE, ROOT

FX = os.path.join(ROOT, "tests", "fixtures")
AF = list(core.AF_COLORS)
CVB = list(core.CV_COLORS)


def V(pos, wt, mt, cons, prov, dis=(), cv=None, af=None):
    return {"position": pos, "wildType": wt, "mutant": mt, "consequence": cons, "provenance": prov, "diseases": list(dis),
            "diseaseIds": [], "cvBin": CVB[-1] if cv is None else CVB[cv], "afBin": AF[0] if af is None else AF[af]}


PATH, DEL, BEN, UNC = list(core.CONSEQUENCE_COLORS)
UNI, CLV, CAN, POP, OTH = list(core.PROVENANCE_COLORS)
VARIANTS = [
    V(175, "R", "H", PATH, CLV, ["Li-Fraumeni syndrome"], cv=1),                          # var:0
    V(273, "R", "H", PATH, UNI, ["Li-Fraumeni syndrome", "Colorectal cancer"], cv=2),     # var:1
    V(72, "P", "R", BEN, POP, [], cv=None, af=3),                                         # var:2  (Not in ClinVar)
    V(245, "G", "S", DEL, CAN, [], cv=3),                                                 # var:3
    V(10, "V", "A", UNC, OTH, [], cv=4),                                                  # var:4
    V(11, "E", "K", PATH, CLV, [], cv=0),                                                 # var:5
]
ROWS = core.ann_rows({"variants": VARIANTS}, "var")
AGG_LOW = {"byPos": {175: {"median": -2.0}, 273: {"median": 0.1}, 72: {"median": 1.5}, 245: {"median": -0.5}},
           "bands": {"normal": [-0.3, None], "abnormal": [None, -1.2]}}
AGG_NONE = dict(AGG_LOW, bands={"normal": None, "abnormal": None})


def ids(q, dms=None, plddt=None):
    return core.ann_search(ROWS, q, plddt, dms)


def V_(*n):
    return ["var:%d" % i for i in n]


class Queries(unittest.TestCase):
    def test_table_is_the_browsers(self):
        """Every canonical query facetsToQuery writes (the JS test pins them) is understood by core.ann_search."""
        with open(os.path.join(FX, "facet_queries.json"), encoding="utf-8") as fh:
            queries = json.load(fh)
        self.assertEqual(len(queries), 16)
        want = {
            "cv:nil": [], "cons:none": [], "src:none": [], "af:none": [], "sub:none": [], "dis:none": [],        # EMPTY sets: nothing shown
            "cv:none": V_(2),                                                                                       # Not in ClinVar
            "cv:2+": [r["id"] for r in ROWS if r["f"]["cv"] in ("4", "3", "2")],
            "cons:pathogenic": V_(0, 1, 5), "cons:pathogenic|deleterious": V_(0, 1, 3, 5),
            "src:clinvar|population": V_(0, 2, 5),
            'dis:"Colorectal cancer"|"Li-Fraumeni syndrome"': V_(0, 1),
            "": [r["id"] for r in ROWS],
        }
        for q in queries:
            if q in want:
                self.assertEqual(ids(q), want[q], q)
        # dms terms need the layer
        self.assertEqual(ids("dms:abnormal", AGG_LOW), V_(0))
        self.assertEqual(ids("dms:>=-1.5", AGG_LOW), V_(1, 2, 3))
        self.assertEqual(ids("cons:benign src:uniprot plddt:<70 dms:<0.5", AGG_LOW, {72: 50}), [])    # AND of facets: no row is both

    def test_cv_nil_is_not_not_in_clinvar(self):
        self.assertNotEqual(ids("cv:nil"), ids("cv:none"))
        self.assertEqual(core.ann_query_set("", "cv", set()), "cv:nil")        # what the plugins write for an empty selection

    def test_empty_term_values_match_nothing(self):
        for q in ("cons:none", "src:none", "dis:none", "af:none", "sub:none", "cv:nil"):
            self.assertEqual(ids(q), [], q)


class DmsFacet(unittest.TestCase):
    def test_tokens(self):
        self.assertEqual(core.DMS_FACET_BANDS, ("abnormal", "normal", "intermediate"))
        self.assertEqual(core.parse_dms_facet("dms:abnormal"), ("band", "abnormal"))
        self.assertEqual(core.parse_dms_facet("DMS:Normal"), ("band", "normal"))
        self.assertEqual(core.parse_dms_facet("dms:>=-1.5"), (">=", -1.5))
        for bad in ("dms:foo", "dms:", "", "dms:<x", "dms:~1"):
            self.assertIsNone(core.parse_dms_facet(bad), bad)

    def test_bands(self):
        self.assertEqual(ids("dms:abnormal", AGG_LOW), V_(0))
        self.assertEqual(ids("dms:normal", AGG_LOW), V_(1, 2))
        self.assertEqual(ids("dms:intermediate", AGG_LOW), V_(3))
        self.assertEqual(ids("dms:abnormal|intermediate", AGG_LOW), V_(0, 3))
        self.assertEqual(ids("dms:abnormal", dict(AGG_LOW, bands={"normal": [None, 1.0], "abnormal": [2.0, None]})), [])

    def test_numeric(self):
        self.assertEqual(ids("dms:<0", AGG_LOW), V_(0, 3))
        self.assertEqual(ids("dms:>=0.1", AGG_LOW), V_(1, 2))
        self.assertEqual(ids("dms:<0", AGG_NONE), V_(0, 3))           # works without calibration

    def test_no_layer_matches_nothing_and_says_why(self):
        self.assertEqual(ids("dms:abnormal"), [])
        self.assertEqual(ids("dms:<0"), [])
        self.assertEqual(core.ann_facet_notes("dms:abnormal"), ["dms: needs an applied MaveDB score set"])
        self.assertEqual(core.ann_facet_notes("cons:pathogenic"), [])
        self.assertEqual(core.ann_facet_notes("dms:<0", dms=AGG_NONE), [])

    def test_uncalibrated_bands_match_nothing_and_say_why(self):
        self.assertEqual(ids("dms:abnormal", AGG_NONE), [])
        notes = core.ann_facet_notes("dms:abnormal|normal", dms=AGG_NONE)
        self.assertEqual(len(notes), 2)
        self.assertTrue(all("calibrated" in n for n in notes))

    def test_row_spanning_residues(self):
        rows = core.ann_rows({"domains": [{"position": 170, "endPosition": 180, "isRange": True, "description": "D", "type": "Domain"}]}, "dom")
        self.assertEqual(core.ann_search(rows, "dms:abnormal", None, AGG_LOW), ["dom:0"])
        self.assertEqual(core.ann_search(rows, "dms:abnormal", None, None), [])
        self.assertEqual(core.ann_search(rows, "dms:>100", None, AGG_LOW), [])

    def test_probe_matches_the_dump(self):
        r = core.dms_facet_probe("dms:abnormal", [[10, -2.0]], {"normal": [-0.3, None], "abnormal": [None, -1.2]}, 10, 10)
        self.assertEqual(r, [["band", "abnormal"], True])


class SharedQuery(unittest.TestCase):
    """The query ufv_state records: whatever is shown now (ufv_variants / panel filters / search), not only the last search text."""

    def shown(self, q):
        return set(core.ann_search(ROWS, q))

    def test_everything_or_nothing_shown(self):
        self.assertEqual(core.ann_shared_query(ROWS, {r["id"] for r in ROWS}), ("", None))
        self.assertEqual(core.ann_shared_query(ROWS, set()), ("", None))

    def test_ufv_variants_default_pathogenic(self):
        """`ufv_variants` (pathogenic only) with no search text: the old capture wrote "" and the link showed everything."""
        shown = {"var:%d" % i for i, v in enumerate(VARIANTS) if core._cons_token(v["consequence"]) == "pathogenic"}
        q, note = core.ann_shared_query(ROWS, shown, "")
        self.assertEqual((q, note), ("cons:pathogenic", None))
        self.assertEqual(set(core.ann_search(ROWS, q)), shown)

    def test_panel_filters_cons_and_src(self):
        shown = self.shown("cons:pathogenic src:clinvar")
        q, note = core.ann_shared_query(ROWS, shown, "")
        self.assertIsNone(note)
        self.assertEqual(set(core.ann_search(ROWS, q)), shown)

    def test_hint_used_when_it_reproduces_the_selection(self):
        shown = self.shown("cons:pathogenic")
        self.assertEqual(core.ann_shared_query(ROWS, shown, "cons:pathogenic"), ("cons:pathogenic", None))
        q, _ = core.ann_shared_query(ROWS, shown, "cons:benign")                 # stale hint: not what is shown
        self.assertEqual(q, "cons:pathogenic")

    def test_dms_and_plddt_hints_are_verified_with_their_data(self):
        shown = set(ids("dms:abnormal", AGG_LOW))
        self.assertEqual(core.ann_shared_query(ROWS, shown, "dms:abnormal", None, AGG_LOW), ("dms:abnormal", None))
        q, _ = core.ann_shared_query(ROWS, shown, "dms:abnormal", None, None)    # no layer any more: the hint no longer reproduces it
        self.assertNotEqual(q, "dms:abnormal")

    def test_hand_picked_selection_becomes_a_position_list(self):
        """Variants no facet can tell apart (same consequence / source / ...): a hand-picked set is written as positions."""
        same = core.ann_rows({"variants": [V(p, "A", "G", PATH, CLV, cv=1) for p in (10, 11, 20, 30)]}, "var")
        self.assertEqual(core.ann_shared_query(same, {"var:0", "var:2"}, ""), ("pos:10|20", None))
        self.assertEqual(core.ann_shared_query(same, {"var:0", "var:1"}, ""), ("pos:10-11", None))
        q, note = core.ann_shared_query(ROWS, {"var:0", "var:3"}, "")           # here a facet term is shorter and exact
        self.assertEqual((set(core.ann_search(ROWS, q)), note), ({"var:0", "var:3"}, None))

    def test_unencodable_selection_says_so(self):
        old = core.STATE_MAX_QUERY
        core.STATE_MAX_QUERY = 5
        try:
            q, note = core.ann_shared_query(ROWS, {"var:0", "var:3"}, "")
        finally:
            core.STATE_MAX_QUERY = old
        self.assertEqual(q, "")
        self.assertIn("2 of 6 variants are shown", note)

    def test_result_is_a_valid_state_query(self):
        for shown in ({"var:0", "var:1", "var:5"}, {"var:2"}, {"var:0", "var:3"}):
            q, _ = core.ann_shared_query(ROWS, shown, "")
            st = core.state_validate({"v": 1, "acc": "P04637", "layers": ["var"], "query": q}, lambda m: None)
            self.assertEqual(set(core.ann_search(ROWS, st["query"])), shown)


class HeaderAfterGnomadMerge(unittest.TestCase):
    def test_header_names_gnomad_after_a_merge(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        with open(os.path.join(FX, "TP53_gnomad_r4_slice.json"), encoding="utf-8") as fh:
            env = json.load(fh)
        gene = env["data"]["gene"]
        gn = {"version": "gnomad_r4", "variants": [v for v in gene["variants"] if v["transcript_id"] == gene["canonical_transcript_id"]]}
        variants = core._extract_variants(variation, None) + [{"position": 273, "wildType": "R", "mutant": "H"}]
        self.assertFalse(core.has_gnomad_counts(variants))
        out = core.merge_gnomad(variants, gn, variation["sequence"])
        self.assertEqual(out["status"], "ok")
        self.assertTrue(core.has_gnomad_counts(variants))
        E = lambda s, v, r: {"source": s, "version": v, "retrieved": r, "url": ""}
        entries = [E("UniProt", "2026_04", "2026-11-12"), E("gnomAD", "gnomad_r4", "2026-11-13"), E("MaveDB", "urn:mavedb:00000068-b-1", "2026-11-13")]
        # identical to tests/js/facets.test.js (the extension CSV header after mergeGnomad)
        self.assertEqual(core.provenance_header_text("P04637", entries, core.provenance_used(False, core.has_gnomad_counts(variants), False, False)),
                         "# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | gnomAD gnomad_r4 | retrieved 2026-11-13")
        self.assertEqual(core.provenance_header_text("P04637", entries, core.provenance_used(False, False, False, False)),
                         "# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | retrieved 2026-11-12")


if __name__ == "__main__":
    unittest.main()
