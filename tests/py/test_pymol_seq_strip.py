"""PyMOL panel: the Sequence section (plugins/ufv_pymol.py).

- `_seq_colours(obj)`: the CA colour of each mapped residue read back from PyMOL (cmd.iterate colour index +
  cmd.get_color_tuple; RGB-encoded 0x40RRGGBB indices; an atom-level / object-level cartoon_color wins), per chain.
- `_seq_tracks(...)` / `_seq_strip_model(...)`: the per-chain track model (bg / fg / marks from core seq_marks).
- `_build_seq_strip_class(...)` -> `_SeqStrip`: the painted Qt widget (hit test, click callback, fixed height, speed).
  Needs a Qt binding (PyQt5 / PySide2 / PySide6); skipped without one (`py -3.12` here has none, PyMOL's python has PyQt5).
- Panel wiring: report_residue(chain=...), the strip click, the per-object colour cache.

Functions are extracted from plugins/ufv_pymol.py with ast and run against stubs (no PyMOL needed).
"""
import ast
import os
import sys
import textwrap
import time
import types
import unittest

from test_core_baseline import core, ROOT

SRC_PATH = os.path.join(ROOT, "plugins", "ufv_pymol.py")
SRC = open(SRC_PATH, encoding="utf-8").read()
TREE = ast.parse(SRC)


def _fn_src(name, top_only=True):
    nodes = TREE.body if top_only else ast.walk(TREE)
    node = next((n for n in nodes if isinstance(n, ast.FunctionDef) and n.name == name), None)
    assert node is not None, name
    return textwrap.dedent(ast.get_source_segment(SRC, node))


def _method_src(name):
    """A method of the panel class (nested in _build_panel_class), dedented to a plain function."""
    return _fn_src(name, top_only=False)


def _load(names, ns):
    for n in names:
        exec(_fn_src(n), ns)
    return ns


def _core_ns(**extra):
    ns = {"seq_marks": core.seq_marks, "seq_text_colour": core.seq_text_colour,
          "SEQ_MARK_COLOURS": core.SEQ_MARK_COLOURS}
    ns.update(extra)
    return ns


def _qt():
    for name in ("PyQt5", "PySide2", "PySide6"):
        try:
            mod = __import__(name, fromlist=["QtWidgets", "QtCore", "QtGui"])
            return mod.QtWidgets, mod.QtCore, mod.QtGui
        except Exception:
            continue
    return None


QT = _qt()


# ---- colour read-back -------------------------------------------------------------------------------------------
GREY80 = (0.808080792427063,) * 3       # PyMOL's gray80 tuple (measured, PyMOL 3.1)


class _Cmd:
    """cmd stub: iterate runs the expression once per CA row (chain, resv, color, s.cartoon_color)."""

    def __init__(self, rows, table, obj_cc="default"):
        self.rows, self.table, self.obj_cc, self.calls = rows, table, obj_cc, []

    def iterate(self, sel, expr, space=None):
        self.calls.append(("iterate", sel))
        for ch, resv, color, cc in self.rows:
            env = dict(space or {})
            env.update(chain=ch, resv=resv, resi=str(resv), color=color, s=types.SimpleNamespace(cartoon_color=cc))
            exec(expr, {}, env)

    def get_color_tuple(self, idx):
        self.calls.append(("tuple", idx))
        return self.table.get(idx)

    def get(self, name, obj=None):
        assert name == "cartoon_color"
        return self.obj_cc


def _colours_ns(cmd, geom):
    return _load(["_pymol_colour_hex", "_seq_colours"], {"cmd": cmd, "_ca_geometry": lambda o: geom})


class TestSeqColours(unittest.TestCase):
    GEOM = [{"uniPos": 10, "chain": "A", "resi": 1}, {"uniPos": 11, "chain": "A", "resi": 2},
            {"uniPos": 12, "chain": "A", "resi": 3}, {"uniPos": None, "chain": "A", "resi": 4},
            {"uniPos": 13, "chain": "A", "resi": 5}, {"uniPos": 10, "chain": "B", "resi": 1},
            {"uniPos": 11, "chain": "B", "resi": 2}]

    def test_hex_per_chain_and_position(self):
        rows = [("A", 1, 4236, None), ("A", 2, 4, None), ("A", 3, 0x40123456, None), ("A", 4, 4, None),
                ("A", 5, 5388, None), ("A", 5, 4, None),          # alt-loc copy of A5: the first one wins
                ("B", 1, 2, None), ("B", 2, 4236, 4)]              # B2: atom-level cartoon_color (red) wins
        cmd = _Cmd(rows, {4236: GREY80, 4: (1.0, 0.0, 0.0), 2: (0.0, 0.0, 1.0), 5388: (0.10000000149011612, 0.20000000298023224, 0.30000001192092896)})
        out = _colours_ns(cmd, self.GEOM)["_seq_colours"]("obj")
        self.assertEqual(out, {"A": {10: "#cecece", 11: "#ff0000", 12: "#123456", 13: "#1a334d"},
                               "B": {10: "#0000ff", 11: "#ff0000"}})
        self.assertNotIn(None, out["A"])          # resi 4 has no UniProt position: absent
        self.assertIn("name CA", cmd.calls[0][1])
        # one get_color_tuple per distinct index (RGB-encoded ones are decoded directly)
        tuples = [c[1] for c in cmd.calls if c[0] == "tuple"]
        self.assertEqual(len(tuples), len(set(tuples)))
        self.assertNotIn(0x40123456, tuples)

    def test_object_level_cartoon_colour(self):
        # PyMOL 3.1: s.cartoon_color is the colour TUPLE when the setting is object-level, an index when atom-level
        rows = [("A", 1, 4236, (0.0, 0.0, 1.0)), ("A", 2, 4236, -1)]
        cmd = _Cmd(rows, {4236: GREY80})
        out = _colours_ns(cmd, self.GEOM)["_seq_colours"]("obj")
        self.assertEqual(out, {"A": {10: "#0000ff", 11: "#cecece"}})

    def test_unknown_index_falls_back_to_grey(self):
        cmd = _Cmd([("A", 1, -1, None)], {})
        self.assertEqual(_colours_ns(cmd, self.GEOM)["_seq_colours"]("obj"), {"A": {10: "#cecece"}})

    def test_iterate_failure(self):
        cmd = _Cmd([], {})
        cmd.iterate = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("gone"))
        self.assertEqual(_colours_ns(cmd, self.GEOM)["_seq_colours"]("obj"), {})


# ---- track model ------------------------------------------------------------------------------------------------
SEQ = "MEEPQSDPSVEP"


def _tracks_ns():
    return _load(["_seq_blend", "_seq_tracks"], _core_ns())


class TestTrackModel(unittest.TestCase):
    def test_marks_and_colours(self):
        cols = {"A": {p: "#0053d6" for p in range(1, 11)}}
        cols["A"][2] = "#ffdb13"
        tr = _tracks_ns()["_seq_tracks"](SEQ, cols, [5], [3], [7], [6], 4, [8])
        self.assertEqual(len(tr), 1)
        self.assertEqual(tr[0]["chain"], "A")
        L = tr[0]["letters"]
        self.assertEqual([x["aa"] for x in L], list(SEQ))
        self.assertEqual([x["pos"] for x in L], list(range(1, 13)))
        self.assertEqual((L[0]["bg"], L[0]["fg"]), ("#0053d6", "#ffffff"))
        self.assertEqual((L[1]["bg"], L[1]["fg"]), ("#ffdb13", "#111827"))      # contrast rule from core
        self.assertIn("variant", L[2]["marks"])
        self.assertIn("selected", L[3]["marks"])
        self.assertIn("ptm", L[4]["marks"])
        self.assertIn("nearby", L[5]["marks"])
        self.assertIn("shown", L[6]["marks"])
        self.assertIn("faded", L[7]["marks"])
        self.assertEqual(L[7]["fg"], "#73a0e8")                                  # 55 % toward the cell (as VMD)
        for i in (10, 11):                                                       # not in the structure
            self.assertIn("missing", L[i]["marks"])
            self.assertEqual((L[i]["bg"], L[i]["fg"]), (core.SEQ_MARK_COLOURS["missing_bg"],
                                                         core.SEQ_MARK_COLOURS["missing_fg"]))
        self.assertFalse(L[0]["marks"])

    def test_no_structure_is_neutral_grey(self):
        tr = _tracks_ns()["_seq_tracks"](SEQ, {}, [5], [3], [], [], 4, [], base="#cecece")
        self.assertEqual(len(tr), 1)
        self.assertIsNone(tr[0]["chain"])
        self.assertTrue(all(x["bg"] == "#cecece" and "missing" not in x["marks"] for x in tr[0]["letters"]))
        self.assertIn("selected", tr[0]["letters"][3]["marks"])

    def test_clicked_chain_only(self):
        cols = {c: {p: "#0053d6" for p in range(1, 13)} for c in ("A", "B", "C")}
        tr = _tracks_ns()["_seq_tracks"](SEQ, cols, [], [], [], [5], 4, [], sel_chain="C")
        self.assertEqual([t["chain"] for t in tr], ["A", "B", "C"])
        for t in tr:
            sel = "selected" in t["letters"][3]["marks"]
            near = "nearby" in t["letters"][4]["marks"]
            self.assertEqual((sel, near), (t["chain"] == "C",) * 2, t["chain"])
        tr = _tracks_ns()["_seq_tracks"](SEQ, cols, [], [], [], [5], 4, [])      # selection from elsewhere
        self.assertTrue(all("selected" in t["letters"][3]["marks"] for t in tr))

    def test_incremental_cache_matches_a_full_build(self):
        fn = _tracks_ns()["_seq_tracks"]
        cols = {c: {p: "#0053d6" for p in range(1, 11)} for c in ("A", "B")}
        cache = {}
        steps = [([], [5], 4, [8], None), ([7], [2, 3], 9, [8], "B"), ([7], [], None, [], None),
                 ([], [11, 12], 12, [1, 2], "A")]
        prev = None
        for shown, near, sel, faded, only in steps:
            got = fn(SEQ, cols, [5], [3], shown, near, sel, faded, sel_chain=only, cache=cache)
            self.assertEqual(got, fn(SEQ, cols, [5], [3], shown, near, sel, faded, sel_chain=only))
            if prev is not None:      # unchanged letters are the very same objects (not rebuilt)
                self.assertIs(got[0]["letters"][5], prev[0]["letters"][5])
            prev = got
        cols2 = {"A": dict(cols["A"])}
        cols2["A"][1] = "#ff0000"          # new colours object: rebuilt, stale chain dropped
        got = fn(SEQ, cols2, [5], [3], [], [], None, [], cache=cache)
        self.assertEqual(got[0]["letters"][0]["bg"], "#ff0000")
        self.assertEqual(list(cache), ["A"])


class _ModelEnv:
    """Stubs for _seq_strip_model: one object 'o' with chains A, B; focus on 4 with neighbour 5."""

    def __init__(self):
        self.colours = {"A": {p: "#0053d6" for p in range(1, 11)}, "B": {p: "#0053d6" for p in range(1, 11)}}
        self.reads = 0
        self.focus = {"o": {"pos": 4, "nb": "nbsel"}}
        ns = _core_ns(
            _CACHE={"P04637": {"sequence": SEQ, "ptms": [{"position": 5}], "variants": [{"position": 3}]}},
            _object_set=lambda: {"o"}, _FOCUS_SHOWN=self.focus,
            _near_from_selection=lambda obj, sel: ([3, 4, 5], []),
            _displayed_positions=lambda obj: [7], _faded_set=lambda obj: {8},
            _seq_colours=self._read, _seq_base_grey=lambda: "#cecece", _STATE={})
        self.ns = _load(["_seq_blend", "_seq_tracks", "_seq_obj_matches", "_seq_strip_model"], ns)

    def _read(self, obj):
        self.reads += 1
        return {c: dict(d) for c, d in self.colours.items()}

    def model(self, *a, **k):
        return self.ns["_seq_strip_model"](*a, **k)


class TestStripModel(unittest.TestCase):
    def test_inputs(self):
        env = _ModelEnv()
        tr = env.model("o", "P04637")
        self.assertEqual([t["chain"] for t in tr], ["A", "B"])
        L = tr[0]["letters"]
        self.assertIn("selected", L[3]["marks"])
        self.assertIn("nearby", L[2]["marks"])
        self.assertIn("nearby", L[4]["marks"])
        self.assertNotIn("nearby", L[3]["marks"])         # the selected residue itself is not its own neighbour
        self.assertIn("variant", L[2]["marks"])
        self.assertIn("ptm", L[4]["marks"])
        self.assertIn("shown", L[6]["marks"])
        self.assertIn("faded", L[7]["marks"])
        self.assertIn("missing", L[10]["marks"])

    def test_selected_persists_after_a_colour_change(self):
        env = _ModelEnv()
        first = env.model("o", "P04637", click=("o", "B", 4))
        env.colours["B"][4] = "#ff0000"
        second = env.model("o", "P04637", click=("o", "B", 4))
        self.assertEqual(env.reads, 2)
        for tr in (first, second):
            self.assertNotIn("selected", tr[0]["letters"][3]["marks"])      # clicked on B: B only
            self.assertIn("selected", tr[1]["letters"][3]["marks"])
        self.assertEqual(second[1]["letters"][3]["bg"], "#ff0000")

    def test_cached_colours_are_used(self):
        env = _ModelEnv()
        env.model("o", "P04637", colours={"A": {1: "#000000"}})
        self.assertEqual(env.reads, 0)

    def test_report_selection_without_focus(self):
        env = _ModelEnv()
        env.focus.clear()
        tr = env.model("o", "P04637", ui_sel=9)
        self.assertIn("selected", tr[0]["letters"][8]["marks"])
        self.assertFalse(any("nearby" in x["marks"] for x in tr[0]["letters"]))

    def test_no_structure(self):
        env = _ModelEnv()
        tr = env.model(None, "P04637", ui_sel=2)
        self.assertEqual(env.reads, 0)
        self.assertEqual(len(tr), 1)
        self.assertIsNone(tr[0]["chain"])
        self.assertEqual({x["bg"] for x in tr[0]["letters"]}, {"#cecece"})
        self.assertIn("selected", tr[0]["letters"][1]["marks"])

    def test_not_fetched(self):
        self.assertEqual(_ModelEnv().model("o", "Q99999"), [])

    def test_object_of_another_protein_is_ignored(self):
        """The panel fetched a new protein while the active object still belongs to the old one (GUI check
        2026-11-20: titin's strip showed p53's PAE colours): the strip shows the sequence with no structure."""
        env = _ModelEnv()
        env.ns["_STATE"] = {"obj_uid": {"o": "Q8WZ42"}}
        tr = env.model("o", "P04637", ui_sel=2)
        self.assertEqual(env.reads, 0)
        self.assertEqual(len(tr), 1)
        self.assertIsNone(tr[0]["chain"])
        self.assertEqual({x["bg"] for x in tr[0]["letters"]}, {"#cecece"})
        env.ns["_STATE"] = {"obj_uid": {"o": "p04637"}}           # same accession (any case): the structure
        self.assertEqual([t["chain"] for t in env.model("o", "P04637")], ["A", "B"])


# ---- panel wiring -----------------------------------------------------------------------------------------------
class TestPanelWiring(unittest.TestCase):
    def test_report_residue_accepts_chain(self):
        node = next(n for n in ast.walk(TREE) if isinstance(n, ast.FunctionDef) and n.name == "report_residue")
        args = [a.arg for a in node.args.args]
        self.assertEqual(args, ["self", "uni_pos", "focus", "objs", "zoom", "chain"])
        self.assertIsNone(node.args.defaults[-1].value)

    def test_section_after_structures(self):
        init = ast.get_source_segment(SRC, next(
            n for n in ast.walk(TREE) if isinstance(n, ast.ClassDef) and n.name == "_UFVPanel"))
        i_struct = init.index('self._section("structures"')
        i_seq = init.index('self._section("sequence"')
        i_col = init.index('self._section("colour"')
        self.assertLess(i_struct, i_seq)
        self.assertLess(i_seq, i_col)

    def _report_env(self, objs_loaded=True):
        calls = []
        timer = types.SimpleNamespace(singleShot=lambda ms, fn: calls.append(("later", ms)))
        ns = {"QtCore": types.SimpleNamespace(QTimer=timer), "_no_undo": lambda: _Nop(),
              "ufv_focus": lambda o, p, u, zoom=1, declutter=1: calls.append(("focus", o, p, zoom)) or "fset_" + o,
              "_focus_zoom": lambda sel, buf=3: calls.append(("zoom", sel)),
              "_uni_to_resi": lambda o, ch, p: {"A": 104, "B": 204}.get(ch),
              "_resi_tok": lambda r: str(r), "NEARBY_SETTINGS": {"dist": 5.0}}
        exec(_method_src("report_residue"), ns)
        self_ = types.SimpleNamespace(
            target_objs=lambda: ["o"] if objs_loaded else [], cur_uid=lambda: "P04637",
            status=types.SimpleNamespace(setText=lambda t: calls.append(("status", t))),
            _build_report=lambda *a: None, _seq_sched=lambda: calls.append(("seq",)))
        return ns["report_residue"], self_, calls

    def test_report_residue_focuses_the_clicked_chain(self):
        fn, self_, calls = self._report_env()
        fn(self_, 4, focus=True, chain="B")
        self.assertIn(("focus", "o", 4, 0), calls)
        zooms = [c for c in calls if c[0] == "zoom"]
        self.assertEqual(len(zooms), 1)
        self.assertIn("chain B", zooms[0][1])
        self.assertIn("204", zooms[0][1])
        self.assertIn(("seq",), calls)

    def test_report_residue_without_chain_frames_every_copy(self):
        fn, self_, calls = self._report_env()
        fn(self_, 4, focus=True)
        self.assertEqual([c for c in calls if c[0] == "zoom"], [("zoom", "fset_o")])

    def test_report_without_structure(self):
        fn, self_, calls = self._report_env(objs_loaded=False)
        fn(self_, 4, focus=True, chain=None)
        self.assertFalse([c for c in calls if c[0] in ("focus", "zoom")])
        self.assertIn(("later", 0), calls)                 # the report is still built
        self.assertEqual(self_._sel, {"kind": "res", "pos": 4})

    def test_strip_click(self):
        exec(_method_src("_on_seq_click"), ns := {})
        got = []
        self_ = types.SimpleNamespace(_seq_obj=lambda: "o", report_residue=lambda *a, **k: got.append((a, k)))
        ns["_on_seq_click"](self_, 7, "B")
        self.assertEqual(got, [((7,), {"focus": True, "objs": ["o"], "chain": "B"})])
        self.assertEqual(self_._seq_click, ("o", "B", 7))
        got.clear()
        self_._seq_obj = lambda: None                      # no structure: the report only
        ns["_on_seq_click"](self_, 7, None)
        self.assertEqual(got, [((7,), {"focus": False, "objs": [], "chain": None})])

    def test_colour_cache(self):
        ns = {}
        exec(_method_src("_seq_cached"), ns)
        exec(_method_src("_seq_forget_colours"), ns)
        reads = []
        ns["_seq_colours"] = lambda o: reads.append(o) or {"A": {1: "#000000"}}
        ns["_faded_set"] = lambda o: reads.append("fade " + o) or {1}
        self_ = types.SimpleNamespace(_seq_cols={}, _seq_sched=lambda: None)
        for _ in range(3):                                  # focus / report redraws: one read
            self.assertEqual(ns["_seq_cached"](self_, "o"), ({"A": {1: "#000000"}}, {1}))
        self.assertEqual(reads, ["o", "fade o"])
        ns["_seq_forget_colours"](self_)                    # a layer / cartoon / confidence change
        ns["_seq_cached"](self_, "o")
        self.assertEqual(reads, ["o", "fade o", "o", "fade o"])

    def test_redraw_hooks(self):
        cls = ast.get_source_segment(SRC, next(n for n in ast.walk(TREE)
                                               if isinstance(n, ast.ClassDef) and n.name == "_UFVPanel"))
        self.assertTrue("self._layers_changed.connect(self._seq_forget_colours)" in cls)
        for meth in ("sync_layers", "after_fetch", "report_residue", "remove_structure"):
            self.assertIn("self._seq_sched()", _method_src(meth), meth)
        sched = _method_src("_seq_sched")
        self.assertIn("singleShot(0", sched)


class _Nop:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


# ---- the widget -------------------------------------------------------------------------------------------------
def _letters(seq, bg="#0053d6", missing=(), marks=None):
    out = []
    for i, aa in enumerate(seq):
        p = i + 1
        mk = set((marks or {}).get(p, ()))
        if p in missing:
            mk.add("missing")
        out.append({"aa": aa, "pos": p, "bg": "#eceff1" if p in missing else bg,
                    "fg": "#b0bec5" if p in missing else "#ffffff", "marks": frozenset(mk)})
    return out


@unittest.skipIf(QT is None, "no Qt binding (PyQt5 / PySide) importable")
class TestSeqStripWidget(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")     # no window flashes; the strip is shown below
        QtWidgets, QtCore, QtGui = QT
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(["test"])
        ns = _core_ns()
        exec(_fn_src("_build_seq_strip_class"), ns)
        cls.Strip = ns["_build_seq_strip_class"](QtWidgets, QtCore, QtGui)

    def _strip(self, tracks, cols):
        s = self.Strip()
        s.set_tracks(tracks)
        s.relayout(2 * s.pad + cols * s.cw)
        self.assertEqual(s.cols, cols)
        return s

    def test_pos_at_three_rows(self):
        s = self._strip([{"chain": "A", "letters": _letters("ABCDEFGHIJKL", missing={6})}], 5)   # 3 rows of 5
        self.assertEqual(len(s.rows), 3)
        for chain, pos in (("A", 1), ("A", 5), ("A", 7), ("A", 12)):
            x, y = s.xy_of(chain, pos)
            self.assertEqual(s.pos_at(x, y), (pos, chain))
        self.assertIsNone(s.pos_at(*s.xy_of("A", 6)))         # missing letter: not clickable
        self.assertIsNone(s.pos_at(s.pad + 2 * s.cw + 1, 2 * s.rh + 2))   # past the end of the last row (pos 13)
        self.assertIsNone(s.pos_at(-5, 2))

    def test_multi_chain_labels(self):
        tr = [{"chain": c, "letters": _letters("ABCDEFG")} for c in ("A", "B")]
        s = self._strip(tr, 5)
        self.assertEqual([r[0] for r in s.rows], ["label", "aa", "aa", "label", "aa", "aa"])
        self.assertIsNone(s.pos_at(s.pad + 1, 3 * s.rh + 2))  # the "Chain B" label row
        self.assertEqual(s.pos_at(*s.xy_of("B", 6)), (6, "B"))

    def test_click_calls_back(self):
        QtWidgets, QtCore, QtGui = QT
        s = self._strip([{"chain": "A", "letters": _letters("ABCDEFGHIJKL", missing={6})}], 5)
        got = []
        s.on_click = lambda pos, chain: got.append((pos, chain))
        for pos in (7, 6):
            x, y = s.xy_of("A", pos)
            ev = QtGui.QMouseEvent(QtCore.QEvent.MouseButtonPress, QtCore.QPointF(x, y), QtCore.Qt.LeftButton,
                                   QtCore.Qt.LeftButton, QtCore.Qt.NoModifier)
            s.mousePressEvent(ev)
        self.assertEqual(got, [(7, "A")])

    def test_fixed_height(self):
        s = self.Strip()
        h0 = s.area.height()
        self.assertEqual(s.area.minimumHeight(), s.area.maximumHeight())
        self.assertGreaterEqual(h0, 4 * s.rh)
        self.assertLess(h0, 5 * s.rh)
        for tr in ([{"chain": c, "letters": _letters("A" * 3000)} for c in "ABC"],
                   [{"chain": None, "letters": _letters("AC")}], []):
            s.set_tracks(tr)
            s.relayout(300)
            self.assertEqual(s.area.height(), h0)

    def test_cell_size_from_font_metrics(self):
        QtWidgets, QtCore, QtGui = QT
        s = self.Strip()
        fm = QtGui.QFontMetrics(s.mono)
        self.assertGreaterEqual(s.rh, fm.height())
        self.assertGreaterEqual(s.cw, fm.boundingRect("W").width())
        self.assertTrue(QtGui.QFontInfo(s.mono).fixedPitch() or s.mono.fixedPitch())

    def test_selection_scrolls_into_view_but_never_away(self):
        s = self.Strip()
        s.area.resize(300, s.area.height())
        tr = lambda sel: [{"chain": c, "letters": _letters("A" * 300, marks={sel: {"selected"}} if c == "C" else {})}
                          for c in ("A", "B", "C")]
        s.set_tracks(tr(None))
        s.relayout(2 * s.pad + 10 * s.cw)
        sb = s.area.verticalScrollBar()
        sb.setValue(0)
        s.set_tracks(tr(150))                                  # C150 is out of view: scrolled in
        y = s.xy_of("C", 150)[1]
        self.assertTrue(sb.value() <= y <= sb.value() + 4 * s.rh, (sb.value(), y))
        v = sb.value()
        s.set_tracks(tr(151))                                  # C151 already in view: the strip does not move
        self.assertEqual(sb.value(), v)

    def test_speed_10000_letters(self):
        QtWidgets, QtCore, QtGui = QT
        s = self.Strip()
        tr = [{"chain": None, "letters": _letters("ACDEFGHIKLMNPQRSTVWY" * 500,
                                                  marks={p: {"variant", "ptm"} for p in range(1, 10001, 7)})}]
        t0 = time.perf_counter()
        s.set_tracks(tr)
        s.relayout(400)
        pm = QtGui.QPixmap(400, s.area.height())
        s.render(pm, QtCore.QPoint(0, 0), QtGui.QRegion(0, 0, 400, s.area.height()))
        self.assertLess(time.perf_counter() - t0, 0.5)
        self.assertGreater(s.height(), 100 * s.rh)

    def test_paint_draws_marks(self):
        QtWidgets, QtCore, QtGui = QT
        s = self._strip([{"chain": "A", "letters": _letters("ABCDE", marks={2: {"variant"}, 3: {"selected"}})}], 5)
        img = s.grab().toImage()
        x, y = s.xy_of("A", 2)
        top = QtGui.QColor(img.pixel(int(x), int(y - s.ch / 2 + 1)))
        self.assertEqual(top.name(), "#ef5350")               # variant bar on top
        x, y = s.xy_of("A", 1)
        self.assertEqual(QtGui.QColor(img.pixel(int(x), int(y - s.ch / 2 + 1))).name(), "#0053d6")


if __name__ == "__main__":
    unittest.main()
