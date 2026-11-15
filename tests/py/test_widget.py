"""Jupyter widget (plugins/ufv3d_widget.py): the logic is plain Python and tested without anywidget; the traits are
tested on the real anywidget class when anywidget is importable (pip install anywidget)."""
import json
import os
import re
import sys
import tempfile
import unittest

from test_core_baseline import core

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PLUGINS = os.path.join(ROOT, "plugins")
sys.path.insert(0, PLUGINS)
sys.modules.setdefault("ufv_core", core)        # the widget must see the same core module object as these tests
import ufv3d_widget as W                        # noqa: E402  (must not need anywidget)

with open(os.path.join(ROOT, "tests", "fixtures", "P04637_variation_slice.json"), encoding="utf-8") as _fh:
    _VARIATION = json.load(_fh)


def _read(*parts):
    with open(os.path.join(*parts), encoding="utf-8") as fh:
        return fh.read()


def fake_ann(uid="P04637"):
    variants = core._extract_variants(_VARIATION, None)
    return {"uid": uid, "sequence": _VARIATION["sequence"], "variants": variants, "diseaseColors": {},
            "ptms": [{"position": 15, "endPosition": 15, "category": "Phosphorylation", "description": "p", "color": "#aa0000"}],
            "sites": [], "mutagenesis": [], "domains": [], "gene": "TP53"}


def fetch_stub(calls):
    def f(uid, force=False):
        calls.append(uid)
        return fake_ann(uid.upper())
    return f


class Logic(unittest.TestCase):
    def setUp(self):
        self.calls = []
        self._orig = W.fetch_annotations
        W.fetch_annotations = fetch_stub(self.calls)

    def tearDown(self):
        W.fetch_annotations = self._orig

    def test_cv2_filter_then_show_variants(self):
        v = W.FeatureViewer("p04637")
        self.assertEqual(self.calls, ["P04637"])
        self.assertEqual(v.layers, [])
        v.filter("cv:2+")
        v.show("variants")
        stars2 = {x["position"] for x in v._ann["variants"] if x["cvBin"][0] in "234"}
        got = {p for L in v.layers for p in L["positions"]}
        self.assertEqual(got, stars2)
        self.assertEqual(got, {2, 3, 4, 5})
        self.assertTrue(all(L["tag"] == "var" for L in v.layers))
        s = v.to_state()
        self.assertEqual(core.state_validate(s, lambda m: None), s)
        self.assertEqual((s["acc"], s["layers"], s["query"]), ("P04637", ["var"], "cv:2+"))
        self.assertEqual(v.state, s)

    def test_unfiltered_shows_all_and_colours_come_from_core(self):
        v = W.FeatureViewer("P04637")
        v.show("var")
        self.assertEqual({p for L in v.layers for p in L["positions"]}, {x["position"] for x in v._ann["variants"]})
        want = core.ann_variant_groups(v._ann, v._ann["variants"], "consequence")
        self.assertEqual({L["color"]: L["positions"] for L in v.layers}, {c: sorted(p) for c, p in want.items()})
        v.color("clinvar")
        want = core.ann_variant_groups(v._ann, v._ann["variants"], "clinvar")
        self.assertEqual({L["color"]: L["positions"] for L in v.layers}, {c: sorted(p) for c, p in want.items()})
        self.assertEqual(v.state["color"], "clinvar")
        v.color("plddt")                                 # a cartoon colouring: variants fall back to consequence colours
        self.assertEqual(v.state["color"], "plddt")
        want = core.ann_variant_groups(v._ann, v._ann["variants"], "consequence")
        self.assertEqual({L["color"] for L in v.layers}, set(want))

    def test_other_layers_hide_focus_and_errors(self):
        v = W.FeatureViewer("P04637")
        v.show("ptm")
        self.assertEqual(v.layers, [{"tag": "ptm", "color": "#aa0000", "positions": [15]}])
        v.show("var")
        self.assertEqual(v.state["layers"], ["ptm", "var"])
        v.hide("ptm")
        self.assertEqual(v.state["layers"], ["var"])
        v.focus(273)
        self.assertEqual(v.state["focus"], 273)
        v.focus(None)
        self.assertIsNone(v.state["focus"])
        for bad in (lambda: v.show("nope"), lambda: v.show("lig"), lambda: v.color("rainbow"),
                    lambda: v.focus(0), lambda: v.focus(10 ** 6), lambda: v.filter("é"), lambda: v.filter("x" * 300)):
            with self.assertRaises(ValueError):
                bad()
        self.assertEqual(v.state["layers"], ["var"])    # nothing changed by the failures

    def test_state_roundtrip_and_ufv_state_file(self):
        v = W.FeatureViewer("P04637", structure="AF-P04637-F1")
        v.show("variants")
        v.filter("cv:2+")
        v.color("clinvar")
        v.focus(175)
        s = v.to_state()
        self.assertEqual(s["structure"], {"source": "AlphaFold", "id": "AF-P04637-F1"})
        w = W.FeatureViewer.from_state(s)
        self.assertEqual(w.to_state(), s)
        self.assertEqual(w.layers, v.layers)
        with tempfile.TemporaryDirectory() as td:       # a file written by ufv_state save
            p = os.path.join(td, "view.json")
            core.state_save_file(p, s)
            x = W.FeatureViewer.from_state(p)
            self.assertEqual(x.to_state(), s)
        with self.assertRaises(ValueError):
            W.FeatureViewer.from_state({"v": 1, "acc": "nope"})

    def test_non_canonical_structures_and_isoforms_refused(self):
        for st in ("1TUP", {"source": "ProtVar-complex", "id": "P04637_P12273"}, "AF-P04637-F2", "AF-P38398",
                   {"source": "PDB", "id": "AF-P04637"}):
            with self.assertRaises(ValueError, msg=str(st)):
                W.FeatureViewer("P04637", structure=st)
        base = W.FeatureViewer("P04637").to_state()
        for bad in (dict(base, structure={"source": "PDB", "id": "1TUP"}), dict(base, isoform="P04637-2"),
                    dict(base, structure={"source": "ProtVar-complex", "id": "x"})):
            with self.assertRaises(ValueError):
                W.FeatureViewer.from_state(bad)

    def test_unpaintable_colours_and_facets_are_refused_not_drawn_grey(self):
        v = W.FeatureViewer("P04637", structure="AF-P04637-F1")
        for ok in ("default", "plddt", "clinvar", "consequence"):
            v.color(ok)
        for bad in ("dms", "alphaMissense", "hotspots"):
            with self.assertRaises(ValueError, msg=bad):
                v.color(bad)
        self.assertEqual(v.state["color"], "consequence")
        for q in ("plddt:<70", "cv:2+ dms:abnormal", "DMS:>0"):
            with self.assertRaises(ValueError, msg=q):
                v.filter(q)
        v.filter("cons:pathogenic dis:\"x dms: y\"")        # a quoted disease name containing the text is not a dms: term
        # a shared state with such terms / colours loads with a warning and keeps the rest
        s = dict(v.to_state(), query="cons:pathogenic plddt:<70 dms:abnormal", color="dms")
        import warnings
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            x = W.FeatureViewer.from_state(s)
        self.assertEqual(x.state["query"], "cons:pathogenic")
        self.assertEqual(x.state["color"], "default")
        self.assertEqual(len(w), 2)

    def test_annotations_can_be_passed_without_fetching(self):
        v = W.FeatureViewer("P04637", annotations=fake_ann())
        self.assertEqual(self.calls, [])
        self.assertEqual(v.to_state()["structure"], {"source": "AlphaFold", "id": "AF-P04637"})


class Assets(unittest.TestCase):
    def test_js_references_pinned_molstar_and_exports_render(self):
        js = _read(PLUGINS, "ufv3d_widget.js")
        self.assertEqual(os.path.normpath(W.JS_PATH), os.path.join(PLUGINS, "ufv3d_widget.js"))
        lib = _read(ROOT, "lib", "molstar.js")
        ver = re.search(r'var Rp="(\d+\.\d+\.\d+)"', lib).group(1)       # Mol* PLUGIN_VERSION of the bundled build
        self.assertEqual(W.MOLSTAR_VERSION, ver)
        self.assertIn("https://cdn.jsdelivr.net/npm/molstar@%s/build/viewer/molstar.js" % ver, js)
        self.assertIn("https://cdn.jsdelivr.net/npm/molstar@%s/build/viewer/molstar.css" % ver, js)
        self.assertRegex(js, r"export\s*\{[^}]*\brender\b[^}]*\}|export\s+(async\s+)?function\s+render\b|export\s+default")
        self.assertIn('model.get("layers")', js)
        self.assertIn("lastFocus", js)       # the camera moves only when the focus changed
        self.assertIn("canonical AlphaFold", js)

    def test_pyproject_extra_and_wheel_hook(self):
        t = _read(PLUGINS, "pyproject.toml")
        self.assertIn('notebook = ["anywidget>=0.9"]', t)
        self.assertIn('"ufv3d_widget"', t)
        self.assertIn("ufv3d_widget.js", _read(PLUGINS, "setup.py"))
        self.assertIn("ufv3d_widget.js", _read(PLUGINS, "MANIFEST.in"))


try:
    import anywidget  # noqa: F401
    HAVE_ANYWIDGET = True
except ImportError:
    HAVE_ANYWIDGET = False


@unittest.skipUnless(HAVE_ANYWIDGET, "anywidget not installed (pip install ufv3d[notebook])")
class Traits(unittest.TestCase):
    def test_real_widget_traits(self):
        orig = W.fetch_annotations
        W.fetch_annotations = lambda uid, force=False: fake_ann(uid)
        try:
            v = W.FeatureViewer("P04637")
            self.assertIsInstance(v, anywidget.AnyWidget)
            self.assertTrue(v.has_trait("state") and v.has_trait("layers"))
            self.assertTrue(v.trait_metadata("state", "sync") and v.trait_metadata("layers", "sync"))
            seen = []
            v.observe(lambda ch: seen.append(ch["name"]), names=["layers", "state"])
            v.filter("cv:2+")
            v.show("variants")
            self.assertIn("layers", seen)
            self.assertEqual({p for L in v.layers for p in L["positions"]}, {2, 3, 4, 5})
            self.assertEqual(core.state_validate(v.state, lambda m: None), v.state)
            esm = v._esm if isinstance(v._esm, str) else open(str(v._esm), encoding="utf-8").read()
            self.assertIn("render", esm)
        finally:
            W.fetch_annotations = orig


if __name__ == "__main__":
    unittest.main()
