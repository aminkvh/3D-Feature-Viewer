"""Constraint basis of the constraint-pocket overlay in the plugins: core validation and the share-state key, the
PyMOL commands (argument validation, the basis reaching _compute_pockets, per-basis cache), the VMD backend ops
(basis per request, memoised per basis) and the VMD Tcl / GUI wiring. JS twin: tests/js/pocket-basis.test.js."""
import io
import os
import sys
import unittest
from contextlib import redirect_stdout
from unittest import mock

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "plugins"))
import ufv_core as core  # noqa: E402
import ufv_pymol as pm  # noqa: E402

GEOM = [{"uniPos": i, "chain": "A", "resi": i, "x": float(i), "y": 0.0, "z": 0.0} for i in range(1, 6)]


def _read(*parts, enc="utf-8"):
    with open(os.path.join(ROOT, *parts), encoding=enc) as fh:
        return fh.read()


ANN = {"uid": "P04637", "amMap": {"A1C": 0.9}, "sequence": "AAAAA"}


def _fake_pockets(calls):
    def f(geom, am_map, sequence, pae=None, max_n=core.PRISM_MAXN, basis="burial"):
        calls.append(basis)
        return {"byPos": {2: {"q": 0.05, "cat": "pocket"}}, "reason": None, "hasPae": False, "n": 5, "basis": basis}
    return f


class Core(unittest.TestCase):
    def tearDown(self):
        core.POCKET_SETTINGS["basis"] = "burial"

    def test_validate(self):
        self.assertEqual(core.POCKET_SETTINGS["basis"], "burial")
        self.assertEqual(core._pocket_basis("RAW"), "raw")
        self.assertEqual(core._pocket_basis(" Burial "), "burial")
        self.assertEqual(core._pocket_basis(None), "burial")
        self.assertEqual(core._pocket_basis(""), "burial")
        for bad in ("loess", "raw1", 1):
            with self.assertRaises(ValueError) as cm:
                core._pocket_basis(bad)
            self.assertIn("'burial' or 'raw'", str(cm.exception))
        self.assertEqual(core._set_pocket_basis("Raw"), "raw")
        self.assertEqual(core._pocket_basis(None), "raw")        # None = the current setting

    def test_state_key_optional_raw_only(self):
        base = {"v": 1, "acc": "P04637"}
        self.assertNotIn("pocketBasis", core.state_decode(core.state_encode(base)))
        self.assertEqual(core.state_decode(core.state_encode(dict(base, pocketBasis="raw")))["pocketBasis"], "raw")
        self.assertEqual(core.state_encode(dict(base, pocketBasis="burial")), core.state_encode(base))
        self.assertEqual(core.state_encode(dict(base, pocketBasis=None)), core.state_encode(base))
        for bad in ("RAW", "loess", 1, True):
            with self.assertRaises(ValueError) as cm:
                core.state_encode(dict(base, pocketBasis=bad))
            self.assertIn("pocketBasis", str(cm.exception))

    def test_vmd_analysis_memoised_per_basis(self):
        calls = []
        core._VMD_AN.clear()
        with mock.patch.object(core, "_compute_pockets", _fake_pockets(calls)), \
                mock.patch.object(core, "_af_model_info", lambda v: None):
            r1 = core._vmd_analysis("vobj", "P04637", GEOM, "gh", "pockets", ANN)
            r2 = core._vmd_analysis("vobj", "P04637", GEOM, "gh", "pockets", ANN, basis="raw")
            core._vmd_analysis("vobj", "P04637", GEOM, "gh", "pockets", ANN, basis="raw")
            core._vmd_analysis("vobj", "P04637", GEOM, "gh", "pockets", ANN)
        self.assertEqual(calls, ["burial", "raw"])
        self.assertEqual((r1["basis"], r2["basis"]), ("burial", "raw"))
        self.assertEqual(core._vmd_pockets_reply(r2)["basis"], "raw")
        core._VMD_AN.clear()


class PyMOL(unittest.TestCase):
    def setUp(self):
        self._keys = set(pm._ANALYSIS_CACHE)

    def tearDown(self):
        core.POCKET_SETTINGS["basis"] = "burial"
        for k in set(pm._ANALYSIS_CACHE) - self._keys:
            pm._ANALYSIS_CACHE.pop(k, None)

    def test_command_registered_and_documented(self):
        src = _read("plugins", "ufv_pymol.py")
        self.assertIn('("ufv_pocket_basis", ufv_pocket_basis)', src)
        for fn in (pm.ufv_pockets, pm.ufv_pocket_q, pm.ufv_pocket_basis):
            self.assertIn("basis", fn.__doc__)
        self.assertIn("Raw AlphaMissense", pm.ufv_pocket_basis.__doc__)

    def test_pocket_basis_command_validation(self):
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertIsNone(pm.ufv_pocket_basis("loess"))
        self.assertIn("must be 'burial' or 'raw'", out.getvalue())
        self.assertEqual(core.POCKET_SETTINGS["basis"], "burial")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(pm.ufv_pocket_basis("RAW"), "raw")      # no object shows pockets: just set
            self.assertEqual(pm.ufv_pocket_basis(), "raw")
        self.assertEqual(core.POCKET_SETTINGS["basis"], "raw")

    def test_pockets_rejects_bad_basis_before_work(self):
        out = io.StringIO()
        with redirect_stdout(out), mock.patch.object(pm, "_resolve_object", side_effect=AssertionError("ran")):
            self.assertIsNone(pm.ufv_pockets("obj", "P04637", None, "Loess"))
        self.assertIn("must be 'burial' or 'raw'", out.getvalue())
        self.assertEqual(core.POCKET_SETTINGS["basis"], "burial")

    def test_basis_reaches_compute_and_is_cached_per_basis(self):
        calls = []
        with mock.patch.object(pm, "_compute_pockets", _fake_pockets(calls)), \
                mock.patch.object(pm, "_af_model_info", lambda o: None):
            r1 = pm._analysis("objB", "P04637", "pockets", GEOM, ANN)
            r2 = pm._analysis("objB", "P04637", "pockets", GEOM, ANN, basis="raw")
            pm._analysis("objB", "P04637", "pockets", GEOM, ANN, basis="raw")
            core.POCKET_SETTINGS["basis"] = "raw"
            r3 = pm._analysis("objB", "P04637", "pockets", GEOM, ANN)      # current basis: cached raw
        self.assertEqual(calls, ["burial", "raw"])
        self.assertEqual((r1["basis"], r2["basis"]), ("burial", "raw"))
        self.assertIs(r3, r2)
        self.assertIs(pm._analysis_cached("objB", "P04637", "pockets"), r2)
        self.assertIs(pm._analysis_cached("objB", "P04637", "pockets", "burial"), r1)

    def test_ufv_pockets_threads_basis(self):
        calls = []
        with mock.patch.object(pm, "_compute_pockets", _fake_pockets(calls)), \
                mock.patch.object(pm, "_af_model_info", lambda o: None), \
                mock.patch.object(pm, "_resolve_object", lambda o: o), \
                mock.patch.object(pm, "_resolve_uid", lambda u, o=None: u), \
                mock.patch.object(pm, "fetch_annotations", lambda u: ANN), \
                mock.patch.object(pm, "_ca_geometry", lambda o: GEOM), \
                mock.patch.object(pm, "_set_cartoon_layer", lambda *a, **k: None), \
                mock.patch.object(pm, "_color_tiers", lambda o, tiers, *a: len(tiers)):
            out = io.StringIO()
            with redirect_stdout(out):
                pm.ufv_pockets("objC", "P04637", None, "raw")
        self.assertEqual(calls, ["raw"])
        self.assertEqual(core.POCKET_SETTINGS["basis"], "raw")
        self.assertIn("Raw AlphaMissense basis", out.getvalue())

    def test_share_state_capture_and_apply_mention_basis(self):
        src = _read("plugins", "ufv_pymol.py")
        self.assertIn('{"pocketBasis": "raw"} if POCKET_SETTINGS["basis"] == "raw"', src)
        self.assertIn('_set_pocket_basis(st.get("pocketBasis") or "burial")', src)
        self.assertIn("self.basis_combo", src)


class VMD(unittest.TestCase):
    def test_tcl_wiring(self):
        rd = lambda n: _read("plugins", "vmd", n, enc="latin-1")
        cmds, gui = rd("ufv_commands.tcl"), rd("ufv_gui.tcl")
        self.assertIn("ufv_pocket_basis", rd("ufv_vmd.tcl"))
        self.assertIn("proc ufv_pocket_basis ", cmds)
        self.assertIn('proc ufv_pockets {{molid ""} {q ""} {basis ""}}', cmds)
        self.assertIn('proc ufv_pocket_q {{q ""} {molid ""} {basis ""}}', cmds)
        self.assertIn("dict set a basis $::ufv::pocket_basis", cmds)        # every backend op gets it
        self.assertIn("$::ufv::hotspot_pred $::ufv::pocket_basis]", cmds)    # analysis cache keyed by basis
        self.assertIn("pocketBasis", cmds)
        self.assertIn("::ufv::gui::on_basis", gui)
        self.assertIn('"Burial-adjusted" "Raw AlphaMissense"', gui)
        for name in ("ufv_commands.tcl", "ufv_gui.tcl", "ufv_vmd.tcl"):
            rd(name).encode("ascii")                                          # Tcl sources stay ASCII

    def test_tcl_basis_norm(self):
        try:
            import tkinter
            t = tkinter.Tcl()
        except Exception as e:
            self.skipTest(f"Tcl unavailable: {e}")
        import re
        src = _read("plugins", "vmd", "ufv_commands.tcl", enc="latin-1")
        t.eval("namespace eval ::ufv { variable pocket_basis burial }")
        for name in ("::ufv::pocket_basis_norm", "::ufv::pocket_basis_label"):
            t.eval(re.search(r"^proc " + re.escape(name) + r" .*?^\}\n", src, re.S | re.M).group(0))
        self.assertEqual(t.eval("::ufv::pocket_basis_norm RAW"), "raw")
        self.assertEqual(t.eval("::ufv::pocket_basis_norm { burial }"), "burial")
        self.assertEqual(t.eval("::ufv::pocket_basis_label raw"), "Raw AlphaMissense")
        self.assertEqual(t.eval("::ufv::pocket_basis_label"), "Burial-adjusted")
        with self.assertRaises(tkinter.TclError) as cm:
            t.eval("::ufv::pocket_basis_norm loess")
        self.assertIn("'burial' or 'raw'", str(cm.exception))


class BasisInCsvAndLabels(unittest.TestCase):
    """The per-residue CSV says which basis produced constraint_pocket_q / _class; residue-report labels follow it."""
    ANN = {"uid": "P04637", "sequence": "MEEPQ", "ptms": [], "variants": [], "sites": [], "mutagenesis": [],
           "burden": set(), "amMap": {}, "gene": "TP53"}
    POCKET = {2: {"q": 0.05, "cat": "pocket"}}

    def _rows(self, **kw):
        import csv
        text = core._residue_csv_text(dict(self.ANN), pocket=self.POCKET, **kw)
        lines = [l for l in text.splitlines() if not l.startswith("#")]
        return list(csv.DictReader(io.StringIO("\n".join(lines))))

    def test_csv_basis_column(self):
        for basis, want in ((None, "burial"), ("burial", "burial"), ("raw", "raw")):
            rows = self._rows(pocket_basis=basis)
            self.assertEqual(rows[1]["constraint_pocket_q"], "0.0500")
            self.assertEqual(rows[1]["constraint_pocket_class"], "pocket")
            self.assertEqual(rows[1]["constraint_pocket_basis"], want)
            self.assertEqual(rows[0]["constraint_pocket_basis"], "")      # non-candidates stay empty
            self.assertEqual(len(rows[0]), len(rows[1]))

    def test_js_csv_has_the_same_column_order(self):
        js = _read("export.js")
        self.assertEqual(js.count("'constraint_pocket_class',\n                'constraint_pocket_basis',"), 2)
        self.assertIn("burden, pocketQ, pocketClass, pocketBasisCol, ...proxVals", js)

    def test_flag_label_follows_basis(self):
        self.assertEqual(core._pocket_flag_label("raw"), "Raw AlphaMissense constraint cluster")
        self.assertEqual(core._pocket_flag_label(None), "Burial-adjusted constraint cluster")
        self.assertEqual(core._pocket_flag_label("burial"), "Burial-adjusted constraint cluster")


if __name__ == "__main__":
    unittest.main()
