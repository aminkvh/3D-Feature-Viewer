"""VMD panel: the Sequence section (::ufv::seq::build / model / redraw / pos_at / click in plugins/vmd/ufv_seq.tcl).

The real procs run in Python's own Tcl/Tk (tkinter) with VMD stubbed: the per-residue colours (::ufv::seq::colours,
Task 3) are a stub table, the backend is bridged to the REAL core op `seq_marks` (plugins/ufv_core.py) through the real
JSON encoder of ufv_backend.tcl. As VMD runs here: `tk scaling 2.0` and VMD's app-wide pixel font option, so every
canvas text item must carry an explicit font. Skipped without a display.
"""
import json
import os
import re
import unittest

from test_core_baseline import core, ROOT

VMD = os.path.join(ROOT, "plugins", "vmd")


def _read(name):
    with open(os.path.join(VMD, name), encoding="latin-1") as fh:
        return fh.read()


def _proc(src, name):
    m = re.search(r"^proc " + re.escape(name) + r" .*?^\}\n", src, re.S | re.M)
    assert m, name
    return m.group(0)


SEQ12 = "MEEPQSDPSVEP"   # P04637 1-12

STUBS = r"""
namespace eval ::ufv {}; namespace eval ::ufv::st {}; namespace eval ::ufv::map {}; namespace eval ::ufv::conf {}
namespace eval ::ufv::palette {}; namespace eval ::ufv::gui { variable S; array set S {} }; namespace eval ::ufv::json {}
namespace eval ::ufv::backend {}
set ::ufv::uid P04637
set ::AMOL 0
set ::CHAINS {A}
set ::FOCUS {}
set ::FADED {}
set ::SHOWN {}
set ::CALLS {}
set ::OPS {}
array set ::COL {}
proc colorinfo {what args} {
    if {$what eq "rgb" && [lindex $args 0] == 6} { return {0.75 0.75 0.75} }
    error "colorinfo $what $args"
}
proc ::ufv::palette::base {} { return 6 }
proc ::ufv::gui::amol {} { return $::AMOL }
proc ::ufv::gui::uid_of {m} { return $::ufv::uid }
proc ::ufv::gui::summary {key text} { set ::SUMMARY [list $key $text] }
proc ::ufv::gui::zoom_residue {pos m {chain ""}} { lappend ::CALLS [list zoom_residue $pos $m $chain] }
proc ::ufv::gui::show_residue {pos {m ""}} { lappend ::CALLS [list show_residue $pos $m] }
proc ::ufv::gui::_wheel_any {w delta} {}
proc ::ufv::st::has {m} { return [expr {$m ne ""}] }
proc ::ufv::st::get {mol key {def ""}} { if {$key eq "focus"} { return $::FOCUS }; return $def }
proc ::ufv::map::chains {mol} { return $::CHAINS }
proc ::ufv::conf::faded {mol} { return $::FADED }
proc ::ufv::displayed_positions {mol {layer ""}} { return $::SHOWN }
proc ::ufv::backend::call {op {a {}} {timeout {}}} { lappend ::OPS $op; return [pyop $op [::ufv::json::obj $a]] }
"""


class _StripCase(unittest.TestCase):
    def setUp(self):
        try:
            import tkinter
            self.tk = tkinter.Tk()
        except Exception as e:  # no tkinter / no display
            self.skipTest(f"Tk unavailable: {e}")
        self.tk.withdraw()
        t = self.tk.tk
        t.createcommand("pyop", self._pyop)
        t.eval("tk scaling 2.0; option add *font {Helvetica -12} interactive")
        t.eval(STUBS)
        backend, layers, gui = _read("ufv_backend.tcl"), _read("ufv_layers.tcl"), _read("ufv_gui.tcl")
        for name in ("::ufv::json::str", "::ufv::json::raw", "::ufv::json::val", "::ufv::json::obj", "::ufv::json::arr"):
            t.eval(_proc(backend, name))
        for name in ("::ufv::hook", "::ufv::emit"):
            t.eval(_proc(layers, name))
        t.eval("namespace eval ::ufv::gui { variable C; array set C {sel #ddd fg #000} }")
        t.eval(_proc(gui, "::ufv::gui::fonts"))
        t.eval("::ufv::gui::fonts")
        t.eval(_read("ufv_seq.tcl"))
        # Task 3's colour read-back, stubbed: ::COL(chain) = dict pos -> hex
        t.eval("proc ::ufv::seq::colours {mol chain} { return [expr {[info exists ::COL($chain)] ? $::COL($chain) : {}}] }")
        self.annot(SEQ12, ptms=[5], variants=[3])
        t.eval("set ::COL(A) [dict create]; for {set i 1} {$i <= 12} {incr i} { dict set ::COL(A) $i #0053d6 }")
        t.eval("toplevel .ufv; wm geometry .ufv 420x300+0+0; frame .ufv.b; pack .ufv.b -fill both -expand 1")
        f = t.eval("::ufv::seq::build .ufv.b")
        t.eval(f"pack {f} -fill x")
        self.c = f + ".c"
        t.eval("update")

    def tearDown(self):
        if hasattr(self, "tk"):
            self.tk.destroy()

    @staticmethod
    def _pyop(op, js):
        return core._to_tcl(core._SERVE_OPS[op](json.loads(js)))

    def ev(self, s):
        return self.tk.tk.eval(s)

    def annot(self, seq, ptms=(), variants=()):
        p = " ".join("{pos %d color #ffab40}" % x for x in ptms)
        v = " ".join("{pos %d tok pathogenic color #ef5350}" % x for x in variants)
        self.ev(f"set ::ufv::ann(P04637) [dict create sequence {seq} ptms {{{p}}} variants {{{v}}}]")

    def redraw(self):
        self.ev("::ufv::seq::redraw $::AMOL; update")

    def tracks(self):
        t = self.tk.tk
        out = []
        for tr in t.splitlist(self.ev("::ufv::seq::model $::AMOL")):
            ch, letters = t.splitlist(tr)
            out.append((ch, [dict(zip(("aa", "pos", "bg", "fg", "marks"), t.splitlist(x))) for x in t.splitlist(letters)]))
        return out

    def letter(self, pos, chain=0):
        L = self.tracks()[chain][1][pos - 1]
        L["marks"] = self.tk.tk.splitlist(L["marks"])
        return L

    def xy(self, chain, pos):
        return [float(x) for x in self.tk.tk.splitlist(self.ev(f"::ufv::seq::xy_of {{{chain}}} {pos}"))]

    def calls(self):
        return [tuple(self.tk.tk.splitlist(x)) for x in self.tk.tk.splitlist(self.ev("set ::CALLS"))]


class TestModel(_StripCase):
    def test_p04637_model(self):
        tr = self.tracks()
        self.assertEqual(len(tr), 1)
        ch, letters = tr[0]
        self.assertEqual(ch, "A")
        self.assertEqual(len(letters), 12)
        self.assertEqual("".join(L["aa"] for L in letters), SEQ12)
        L3 = self.letter(3)
        self.assertEqual(L3["bg"], "#0053d6")
        self.assertIn("variant", L3["marks"])
        self.assertEqual(L3["fg"], "#ffffff")           # core seq_text_colour: white on a dark fill
        self.assertIn("ptm", self.letter(5)["marks"])
        self.assertEqual(self.letter(1)["marks"], ())
        self.assertIn("seq_marks", self.ev("set ::OPS"))

    def test_marks_from_focus_shown_faded(self):
        self.ev("set ::FOCUS [dict create kind residue pos 7 near {6 8}]; set ::SHOWN {2 3}; set ::FADED {10 1 11 1}")
        self.assertIn("sel", self.letter(7)["marks"])
        self.assertIn("nearby", self.letter(6)["marks"])
        self.assertIn("shown", self.letter(2)["marks"])
        L = self.letter(10)
        self.assertIn("faded", L["marks"])
        # faded text: 55 % of the way from the text colour (#ffffff) toward the cell colour (#0053d6)
        self.assertEqual(L["fg"], "#73a0e8")

    def test_missing_letter(self):
        self.ev("dict unset ::COL(A) 9")
        L = self.letter(9)
        self.assertIn("missing", L["marks"])
        self.assertEqual((L["bg"], L["fg"]), ("#eceff1", "#b0bec5"))

    def test_selected_from_report_without_focus(self):
        self.ev("set ::ufv::gui::S(curpos) 4; set ::ufv::gui::S(curlig) {}")
        self.assertIn("sel", self.letter(4)["marks"])

    def test_op_seq_marks(self):
        r = core._SERVE_OPS["seq_marks"]({"n": 6, "tracks": ["1-3+5", "*"], "ptm": "2", "variant": 3, "shown": "1+2",
                                          "nearby": "4-5", "selected": 5, "faded": "6", "bgs": ["#0053d6", "#ffffff"]})
        a, b = r["flags"]
        # bits: missing 1, ptm 2, variant 4, shown 8, nearby 16, selected 32, faded 64
        self.assertEqual(a, [8, 2 | 8, 4, 1 | 16, 16 | 32, 1 | 64])
        self.assertEqual(b, [8, 2 | 8, 4, 16, 16 | 32, 64])
        self.assertEqual(r["fg"], {"#0053d6": "#ffffff", "#ffffff": "#111827"})
        self.assertEqual(r["colours"], core.SEQ_MARK_COLOURS)
        self.assertEqual(core._SERVE_OPS["seq_marks"]({"n": 2, "tracks": ["*"], "selected": ""})["flags"], [[0, 0]])


class TestWidget(_StripCase):
    def test_section_after_structures(self):
        body = _proc(_read("ufv_gui.tcl"), "::ufv::gui::build")
        i_st, i_seq, i_col = (body.index('section structures "Structures"'), body.index('section sequence "Sequence"'),
                              body.index('section layers "Colouring"'))
        self.assertLess(i_st, i_seq)
        self.assertLess(i_seq, i_col)
        self.assertRegex(body[i_seq:i_col], r"::ufv::seq::build \$b")

    def test_selected_mark_survives_a_cartoon_event(self):
        self.ev("set ::FOCUS [dict create kind residue pos 7 near {}]")
        self.redraw()
        self.assertTrue(self.ev(f"{self.c} find withtag sel"))
        # recolour (as a cartoon change does) and let the hook redraw
        self.ev("for {set i 1} {$i <= 12} {incr i} { dict set ::COL(A) $i #ff7d45 }")
        self.ev("::ufv::emit cartoon 0 plddt; update")
        self.assertTrue(self.ev(f"{self.c} find withtag sel"))
        self.assertIn("sel", self.letter(7)["marks"])
        self.assertEqual(self.letter(7)["bg"], "#ff7d45")
        # the redraw itself took the new colours (the canvas cell of letter 7)
        x, y = self.xy("A", 7)
        cells = [i for i in self.ev(f"{self.c} find overlapping {x} {y} {x} {y}").split()
                 if self.ev(f"{self.c} type {i}") == "rectangle" and "bg" in self.ev(f"{self.c} gettags {i}").split()]
        self.assertEqual(self.ev(f"{self.c} itemcget {cells[0]} -fill"), "#ff7d45")

    def test_events_redraw(self):
        t = self.tk.tk
        for ev in ("cartoon", "layers", "annot", "focus", "report", "mapped", "loaded", "confidence"):
            cmds = [tuple(t.splitlist(x)) for x in t.splitlist(self.ev(f"::ufv::hook list {ev}"))]
            self.assertIn(("::ufv::seq::_on_event", ev), cmds, ev)

    def test_click_on_a_later_chain_keeps_the_view_and_marks_that_chain(self):
        # review fix: the click's focus -> redraw must not scroll to chain A's copy, and sel marks the clicked chain
        self.annot("ACDEFGHIKL" * 30)
        self.ev("set ::CHAINS {A B C}; foreach ch {A B C} { set ::COL($ch) [dict create]; "
                "for {set i 1} {$i <= 300} {incr i} { dict set ::COL($ch) $i #0053d6 } }")
        # the real zoom_residue focuses the residue (focus event); the stub does the same
        self.ev("proc ::ufv::gui::zoom_residue {pos m {chain {}}} { lappend ::CALLS [list zoom_residue $pos $m $chain]; "
                "set ::FOCUS [dict create kind residue pos $pos near [list [expr {$pos + 1}]]]; ::ufv::emit focus $m $pos }")
        self.redraw()
        x, y = self.xy("C", 150)
        rows = int(self.ev("llength $::ufv::seq::S(rows)"))
        rh = int(self.ev("set ::ufv::seq::S(rh)"))
        self.ev(f"{self.c} yview moveto {(y - rh) / (rows * rh)}; update")
        top = self.ev(f"{self.c} canvasy 0")
        self.assertEqual(self.ev(f"::ufv::seq::pos_at {x} {y}"), "C 150")
        self.ev(f"::ufv::seq::click {x} {y}; update")
        self.assertEqual(self.calls(), [("zoom_residue", "150", "0", "C")])
        self.assertEqual(self.ev(f"{self.c} canvasy 0"), top)
        tr = {ch: letters for ch, letters in self.tracks()}
        marks = lambda ch, p: self.tk.tk.splitlist(tr[ch][p - 1]["marks"])
        self.assertIn("sel", marks("C", 150))
        self.assertNotIn("sel", marks("A", 150))
        self.assertNotIn("sel", marks("B", 150))
        self.assertIn("nearby", marks("C", 151))
        self.assertNotIn("nearby", marks("A", 151))
        sel_items = self.ev(f"{self.c} find withtag sel").split()
        self.assertTrue(sel_items)
        for i in sel_items:
            x0, y0, x1, y1 = (float(v) for v in self.ev(f"{self.c} coords {i}").split())
            self.assertEqual(self.ev(f"::ufv::seq::pos_at {(x0 + x1) / 2} {(y0 + y1) / 2}"), "C 150")
        # a selection from elsewhere (another residue) marks every chain again
        self.ev("set ::FOCUS [dict create kind residue pos 20 near {}]")
        tr = {ch: letters for ch, letters in self.tracks()}
        self.assertTrue(all("sel" in self.tk.tk.splitlist(tr[ch][19]["marks"]) for ch in "ABC"))

    def test_selection_out_of_view_is_scrolled_in(self):
        self.annot("ACDEFGHIKL" * 30)
        self.ev("set ::COL(A) [dict create]; for {set i 1} {$i <= 300} {incr i} { dict set ::COL(A) $i #0053d6 }")
        self.redraw()
        self.assertEqual(float(self.ev(f"{self.c} canvasy 0")), 0.0)
        self.ev("set ::FOCUS [dict create kind residue pos 290 near {}]")
        self.redraw()
        x, y = self.xy("A", 290)
        top = float(self.ev(f"{self.c} canvasy 0"))
        self.assertGreater(top, 0)
        self.assertLessEqual(top, y)
        self.assertLess(y, top + float(self.ev(f"{self.c} cget -height")))

    def test_confidence_event_refreshes_faded(self):
        # review fix: ufv_confidence on/off with no marker layer drawn must still refresh the strip's faded marks
        self.redraw()
        self.assertNotIn("faded", self.letter(10)["marks"])
        self.ev("set ::FADED {10 1}; ::ufv::emit confidence 0; update")
        self.assertIn("faded", self.ev("lindex $::ufv::seq::S(tracks) 0 1 9 4"))
        self.ev("set ::FADED {}; ::ufv::emit confidence 0; update")
        self.assertNotIn("faded", self.ev("lindex $::ufv::seq::S(tracks) 0 1 9 4"))

    def test_colours_are_cached_until_a_recolour_event(self):
        self.ev("set ::CHAINS {A B}; set ::COL(B) $::COL(A); set ::NCOL {}")
        self.ev("rename ::ufv::seq::colours ::_colours; "
                "proc ::ufv::seq::colours {mol chain} { lappend ::NCOL $chain; return [::_colours $mol $chain] }")
        self.ev("::ufv::seq::forget_colours")
        self.ev("::ufv::emit focus 0 5; update; ::ufv::emit focus 0 6; update; ::ufv::emit report 6 x; update")
        self.assertEqual(sorted(self.tk.tk.splitlist(self.ev("set ::NCOL"))), ["A", "B"])
        self.ev("set ::NCOL {}; dict set ::COL(A) 1 #ff7d45; ::ufv::emit cartoon 0 plddt; update")
        self.assertEqual(sorted(self.tk.tk.splitlist(self.ev("set ::NCOL"))), ["A", "B"])
        self.assertEqual(self.letter(1)["bg"], "#ff7d45")
        for ev in ("layers 0", "mapped 0", "loaded 0 AlphaFold"):
            self.ev(f"set ::NCOL {{}}; ::ufv::emit {ev}; update")
            self.assertEqual(len(self.tk.tk.splitlist(self.ev("set ::NCOL"))), 2, ev)

    def test_click_letter_zooms_that_chain(self):
        self.redraw()
        x, y = self.xy("A", 5)
        self.assertEqual(self.ev(f"::ufv::seq::pos_at {x} {y}"), "A 5")
        self.assertTrue(self.ev(f"{self.c} bind hit <Button-1>"))
        self.ev("set ::CALLS {}")
        self.ev(f"::ufv::seq::click {x} {y}")
        self.assertEqual(self.calls(), [("zoom_residue", "5", "0", "A")])

    def test_missing_letter_has_no_click(self):
        self.ev("dict unset ::COL(A) 9")
        self.redraw()
        x, y = self.xy("A", 9)
        self.assertEqual(self.ev(f"::ufv::seq::pos_at {x} {y}"), "")
        for i in self.ev(f"{self.c} find overlapping {x} {y} {x} {y}").split():
            self.assertNotIn("hit", self.ev(f"{self.c} gettags {i}").split())
        self.ev("set ::CALLS {}")
        self.ev(f"::ufv::seq::click {x} {y}")
        self.assertEqual(self.calls(), [])

    def test_height_fixed(self):
        self.redraw()
        h0, r0 = self.ev(f"{self.c} cget -height"), self.ev(f"winfo reqheight [winfo parent {self.c}]")
        self.annot("ACDEFGHIKL" * 300, ptms=[5, 77], variants=[3])
        self.ev("set ::CHAINS {A B C}; foreach ch {A B C} { set ::COL($ch) [dict create 1 #0053d6 2 #ff7d45] }")
        self.redraw()
        self.assertEqual(self.ev(f"{self.c} cget -height"), h0)
        self.assertEqual(self.ev(f"winfo reqheight [winfo parent {self.c}]"), r0)
        self.annot("MA")
        self.redraw()
        self.assertEqual(self.ev(f"{self.c} cget -height"), h0)
        # four letter rows
        self.assertEqual(int(h0), 4 * int(self.ev("set ::ufv::seq::S(rh)")))

    def test_fonts_explicit(self):
        self.ev("set ::CHAINS {A B}; set ::COL(B) $::COL(A)")
        self.redraw()
        items = self.ev(f"{self.c} find withtag text").split()
        self.assertTrue(items)
        fonts = {self.ev(f"{self.c} itemcget {i} -font") for i in self.ev(f"{self.c} find all").split()
                 if self.ev(f"{self.c} type {i}") == "text"}
        self.assertTrue(fonts <= {"ufvMono", "ufvMonoB", "ufvSmall"}, fonts)
        self.assertIn("Chain A", [self.ev(f"{self.c} itemcget {i} -text") for i in self.ev(f"{self.c} find all").split()
                                  if self.ev(f"{self.c} type {i}") == "text"])
        self.assertEqual(self.ev("font configure ufvMono -size"), self.ev("font configure ufvNorm -size"))
        self.assertEqual(self.ev("font metrics ufvMono -fixed"), "1")

    def test_no_structure(self):
        self.ev("set ::AMOL {}")
        tr = self.tracks()
        self.assertEqual(len(tr), 1)
        self.assertEqual(tr[0][0], "")
        self.assertEqual({L["bg"] for L in tr[0][1]}, {"#bfbfbf"})     # the base colour id, read from the colour table
        self.assertFalse(any("missing" in self.tk.tk.splitlist(L["marks"]) for L in tr[0][1]))
        self.redraw()
        x, y = self.xy("", 5)
        self.ev("set ::CALLS {}")
        self.ev(f"::ufv::seq::click {x} {y}")
        self.assertEqual(self.calls(), [("show_residue", "5", "")])

    def test_multichain_click_focuses_that_chain(self):
        self.ev("set ::CHAINS {A B}; set ::COL(B) [dict create 4 #0053d6 5 #0053d6]")
        self.redraw()
        self.assertEqual([t[0] for t in self.tracks()], ["A", "B"])
        x, y = self.xy("B", 5)
        self.assertEqual(self.ev(f"::ufv::seq::pos_at {x} {y}"), "B 5")
        self.ev("set ::CALLS {}")
        self.ev(f"::ufv::seq::click {x} {y}")
        self.assertEqual(self.calls(), [("zoom_residue", "5", "0", "B")])
        x, y = self.xy("B", 9)
        self.assertEqual(self.ev(f"::ufv::seq::pos_at {x} {y}"), "")

    def test_only_rows_in_view_are_drawn_and_scrolling_draws_more(self):
        self.annot("ACDEFGHIKL" * 1000)
        self.ev("set ::COL(A) [dict create]; for {set i 1} {$i <= 10000} {incr i} { dict set ::COL(A) $i #0053d6 }")
        self.redraw()
        n = len(self.ev(f"{self.c} find withtag text").split())
        cols = int(self.ev("set ::ufv::seq::S(cols)"))
        self.assertLessEqual(n, 6 * cols)
        self.assertGreater(n, 0)
        self.ev(f"{self.c} yview moveto 1.0; update")
        x, y = self.xy("A", 10000)
        hits = [i for i in self.ev(f"{self.c} find overlapping {x} {y} {x} {y}").split()
                if self.ev(f"{self.c} type {i}") == "text"]
        self.assertTrue(hits)
        self.assertEqual(self.ev(f"{self.c} itemcget {hits[0]} -text"), "L")

    def test_10000_letters_fast(self):
        self.annot("ACDEFGHIKL" * 1000, ptms=list(range(1, 10000, 7)), variants=list(range(1, 10000, 3)))
        self.ev("set ::COL(A) [dict create]; for {set i 1} {$i <= 10000} {incr i} { dict set ::COL(A) $i #0053d6 }")
        us = int(self.ev("lindex [time { ::ufv::seq::redraw $::AMOL; update idletasks }] 0"))
        self.assertLess(us, 500000, f"{us / 1000:.0f} ms")

    def test_redraw_is_a_noop_when_closed(self):
        self.ev(f"destroy [winfo parent {self.c}]")
        self.ev("set ::OPS {}")
        self.ev("::ufv::seq::redraw 0")
        self.assertEqual(self.ev("set ::OPS"), "")
        self.ev("::ufv::emit cartoon 0 plddt; update")    # hooks removed / harmless


class TestZoomResidueChain(unittest.TestCase):
    def setUp(self):
        try:
            import tkinter
            self.tcl = tkinter.Tcl()
        except Exception as e:
            self.skipTest(f"Tcl unavailable: {e}")
        t = self.tcl
        t.eval(r"""
namespace eval ::ufv {}; namespace eval ::ufv::st {}; namespace eval ::ufv::map {}; namespace eval ::ufv::feat {}
namespace eval ::ufv::gui { variable S; array set S {} }
set ::ufv::nearby 5.0
set ::ufv::poly_base protein
set ::LOG {}
proc ::ufv::st::has {m} { return 1 }
proc ::ufv::map::chains {m} { return $::CHAINS }
proc ::ufv::map::resids {m ch positions} { return [lmap p $positions { expr {$p + 100} }] }
proc ::ufv::map::chain_token {ch} { return $ch }
proc ::ufv::map::compress {ints} { return $ints }
proc ::ufv::feat::notx {m} { return "" }
proc ::ufv::feat::focus {m pos {zoom 1} {declutter 1}} { lappend ::LOG [list focus $m $pos $zoom] }
proc ::ufv::zoom_to {m sel {buffer 3}} { lappend ::LOG [list zoom_to $m $sel] }
proc ::ufv::gui::show_residue {pos {m ""}} { lappend ::LOG [list show_residue $pos $m] }
proc ::ufv::gui::status {msg {err 0}} { lappend ::LOG [list status $msg] }
""")
        t.eval(_proc(_read("ufv_gui.tcl"), "::ufv::gui::zoom_residue"))

    def log(self):
        return [tuple(self.tcl.splitlist(x)) for x in self.tcl.splitlist(self.tcl.eval("set ::LOG"))]

    def test_without_chain_unchanged(self):
        self.tcl.eval("set ::CHAINS {A B}; ::ufv::gui::zoom_residue 5 0")
        self.assertEqual(self.log(), [("show_residue", "5", "0"), ("focus", "0", "5", "1")])

    def test_single_chain_unchanged(self):
        self.tcl.eval("set ::CHAINS {A}; ::ufv::gui::zoom_residue 5 0 A")
        self.assertEqual(self.log(), [("show_residue", "5", "0"), ("focus", "0", "5", "1")])

    def test_chain_of_several_zooms_onto_that_chain(self):
        self.tcl.eval("set ::CHAINS {A B}; ::ufv::gui::zoom_residue 5 0 B")
        log = self.log()
        self.assertEqual(log[:2], [("show_residue", "5", "0"), ("focus", "0", "5", "0")])
        self.assertEqual(log[2][:2], ("zoom_to", "0"))
        self.assertIn("chain B and resid 105", log[2][2])
        self.assertIn("within 5.0 of", log[2][2])


class TestConfidenceEvent(unittest.TestCase):
    def test_ufv_confidence_emits(self):
        try:
            import tkinter
            t = tkinter.Tcl()
        except Exception as e:
            self.skipTest(f"Tcl unavailable: {e}")
        t.eval(r"""
namespace eval ::ufv {}; namespace eval ::ufv::st {}; namespace eval ::ufv::conf {}
set ::LOG {}
proc ::ufv::resolve {m} { return 0 }
proc ::ufv::conf::get {mol} { return [dict create mode auto thr {}] }
proc ::ufv::st::put {mol key v} {}
proc ::ufv::conf::redraw {mol} { lappend ::LOG redraw }
proc ::ufv::conf::state {mol} { return [dict create faded {} enabled 0 thr 70] }
proc ::ufv::conf::source {mol} { return AlphaFold }
proc ::ufv::status {msg} {}
proc ::ufv::emit {event args} { lappend ::LOG [list emit $event {*}$args] }
""")
        t.eval(_proc(_read("ufv_commands.tcl"), "ufv_confidence"))
        t.eval("ufv_confidence off")
        self.assertIn("{emit confidence 0}", t.eval("set ::LOG"))
        t.eval("set ::LOG {}; ufv_confidence")          # status only: nothing changed, no event
        self.assertEqual(t.eval("set ::LOG"), "")


class TestSources(unittest.TestCase):
    def test_ascii(self):
        for name in ("ufv_seq.tcl", "ufv_gui.tcl"):
            with open(os.path.join(VMD, name), "rb") as fh:
                data = fh.read()
            self.assertTrue(all(b < 128 for b in data), name)


if __name__ == "__main__":
    unittest.main()
