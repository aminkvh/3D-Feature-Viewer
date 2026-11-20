"""VMD plugin: the AlphaMissense map window (ufv_am_heatmap). Regression (GUI check 2026-11-18, VMD 2.0): the first call
printed "ufv_am_heatmap: window not shown (bad window path name ".ufv_am")" because ::ufv::am::show bound <Destroy> on
.ufv_am before ::ufv::hm::show had created the toplevel.

The real procs are extracted from plugins/vmd/ufv_gui.tcl and run in Python's own Tcl/Tk interpreter (tkinter), with the
backend stubbed. Skipped when Tk has no display.
"""
import os
import re
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
GUI = os.path.join(ROOT, "plugins", "vmd", "ufv_gui.tcl")


def _proc(src, name):
    m = re.search(r"^proc " + re.escape(name) + r" .*?^\}\n", src, re.S | re.M)
    assert m, name
    return m.group(0)


class TestAmWindow(unittest.TestCase):
    def setUp(self):
        try:
            import tkinter
            self.tk = tkinter.Tk()
        except Exception as e:  # no tkinter / no display
            self.skipTest(f"Tk unavailable: {e}")
        self.tk.withdraw()
        src = open(GUI, encoding="latin-1").read()
        t = self.tk.tk
        t.eval("namespace eval ::ufv::hm { variable img; variable zoom }")
        t.eval("namespace eval ::ufv::am { variable W .ufv_am }")
        t.eval("namespace eval ::ufv::backend { variable calls {} }")
        t.eval("proc ::ufv::backend::call {op a} { lappend ::ufv::backend::calls $op; return [dict create ok 1] }")
        # as in VMD on a 150 % Windows display: Tk scaling 2 and VMD's app-wide pixel font option
        t.eval("tk scaling 2.0; option add *font {Helvetica -12} interactive")
        t.eval("namespace eval ::ufv::gui { variable C; array set C {sel #ddd fg #000} }")
        t.eval(_proc(src, "::ufv::gui::fonts"))
        t.eval("::ufv::gui::fonts")
        for name in ("::ufv::hm::show", "::ufv::hm::click", "::ufv::am::show", "::ufv::am::closed"):
            t.eval(_proc(src, name))
        self.png = os.path.join(tempfile.mkdtemp(), "am.png").replace("\\", "/")
        t.eval(f"set p [image create photo -width 8 -height 200]; $p put red -to 0 0 8 200; $p write {{{self.png}}} -format png")

    def tearDown(self):
        if hasattr(self, "tk"):
            self.tk.destroy()

    def _show(self):
        r = (f"dict create note {{}} cw 4 ch 10 path {{{self.png}}} w 8 h 200 rows ACDEFGHIKLMNPQRSTVWY "
             f"benign 0.34 path_min 0.564 n 2")
        return self.tk.tk.eval(f"::ufv::am::show 0 P04637 [{r}]")

    def test_first_open_creates_window(self):
        self.assertEqual(self._show(), ".ufv_am")
        self.assertEqual(self.tk.tk.eval("winfo exists .ufv_am"), "1")

    def test_closing_clears_the_pick_once(self):
        self._show()
        self._show()  # reopen replaces the window: the old one's close clears the pick
        self.tk.tk.eval("set ::ufv::backend::calls {}")
        self.tk.tk.eval("destroy .ufv_am")
        self.assertEqual(self.tk.tk.eval("set ::ufv::backend::calls"), "am_clear")


    def test_text_uses_panel_fonts(self):
        # regression (user screenshot 2026-11-18): header / status / row letters tiny or overlapping in VMD
        self._show()
        t = self.tk.tk
        self.assertEqual(t.eval(".ufv_am.t cget -font"), "ufvSmall")
        self.assertEqual(t.eval(".ufv_am.s cget -font"), "ufvSmall")

    def test_map_scales_with_the_display_and_letters_fit_their_rows(self):
        self._show()
        t = self.tk.tk
        items = t.eval(".ufv_am.l find all").split()
        self.assertEqual(len(items), 20)
        # 150 % display -> map drawn at 2x (not 3x: a 3x map filled the whole screen); rows 20 px
        self.assertEqual(int(t.eval(".ufv_am.c cget -height")), 400)
        self.assertEqual(int(t.eval(".ufv_am.l cget -height")), 400)
        f = t.eval(f".ufv_am.l itemcget {items[0]} -font")
        self.assertLessEqual(int(t.eval(f"font metrics {{{f}}} -linespace")), 20)

    def test_click_maps_back_to_image_pixels(self):
        self._show()
        t = self.tk.tk
        t.eval("set ::got {}; proc ::rec {args} { set ::got $args }")
        z = int(t.eval(".ufv_am.c cget -height")) // 200  # image is 200 px high
        t.eval(f"::ufv::hm::click .ufv_am ::rec {7 * z + z - 1} {13 * z}")
        x, y = (float(v) for v in t.eval("set ::got").split())
        self.assertEqual((int(x), int(y)), (7, 13))
        self.assertEqual(z, 2)


if __name__ == "__main__":
    unittest.main()
