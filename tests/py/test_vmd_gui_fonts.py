"""VMD panel look. Regression (GUI check 2026-11-18, VMD 2.0 on a high-DPI Windows display): the comboboxes, entries and
spinboxes had no -font, so they used TkDefaultFont, which Windows defines in pixels (not scaled with DPI) - visibly smaller
than the panel's point-sized fonts. The list row heights were fixed pixel numbers, so rows were cramped once fonts scale.

The real ::ufv::gui::fonts / ::ufv::gui::theme procs are run in Python's own Tcl/Tk (tkinter). Skipped without a display.
"""
import os
import re
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
GUI = os.path.join(ROOT, "plugins", "vmd", "ufv_gui.tcl")


def _proc(src, name):
    m = re.search(r"^proc " + re.escape(name) + r" .*?^\}\n", src, re.S | re.M)
    assert m, name
    return m.group(0)


class TestPanelFonts(unittest.TestCase):
    def setUp(self):
        try:
            import tkinter
            self.tk = tkinter.Tk()
        except Exception as e:
            self.skipTest(f"Tk unavailable: {e}")
        self.tk.withdraw()
        src = open(GUI, encoding="latin-1").read()
        t = self.tk.tk
        t.eval("namespace eval ::ufv::gui { variable C; array set C {sel #ddd fg #000} }")
        for name in ("::ufv::gui::fonts", "::ufv::gui::theme", "::ufv::gui::combo"):
            t.eval(_proc(src, name))
        t.eval("tk scaling 2.0")  # 144 dpi (150 % Windows display scaling), as VMD runs here
        # VMD sets an app-wide pixel font at a high priority (seen in VMD 2.0: option get -> "Helvetica -12"), which beats
        # widgetDefault option-database entries: the panel must set its input fonts explicitly.
        t.eval("option add *font {Helvetica -12} interactive")
        t.eval("::ufv::gui::fonts; ::ufv::gui::theme; toplevel .ufv")

    def tearDown(self):
        if hasattr(self, "tk"):
            self.tk.destroy()

    def _px(self, font):
        return int(self.tk.tk.eval(f"font metrics {{{font}}} -linespace"))

    def test_combo_and_its_popdown_use_the_panel_font(self):
        t = self.tk.tk
        # what VMD gives a plain widget: the pixel font
        t.eval("ttk::combobox .ufv.raw")
        self.assertEqual(t.eval(".ufv.raw cget -font"), "Helvetica -12")
        t.eval("::ufv::gui::combo .ufv.c -style Ufv.TCombobox")
        self.assertEqual(t.eval(".ufv.c cget -font"), "ufvNorm")
        pd = t.eval("ttk::combobox::PopdownWindow .ufv.c")
        self.assertEqual(t.eval(f"{pd}.f.l cget -font"), "ufvNorm")

    def test_every_input_is_created_with_an_explicit_font(self):
        for name in ("ufv_gui.tcl", "ufv_traj.tcl"):
            src = open(os.path.join(ROOT, "plugins", "vmd", name), encoding="latin-1").read()
            for line in src.splitlines():
                code = line.split("#", 1)[0]
                if re.search(r"ttk::(entry|spinbox|combobox) [$]", code):
                    self.assertIn("-font ", code, f"{name}: {line.strip()}")

    def test_rows_fit_their_font(self):
        t = self.tk.tk
        for style, font in (("Ufv.Treeview", "ufvSmall"), ("Ufv.Ann.Treeview", "ufvSymSmall"), ("Ufv.Struct.Treeview", "ufvSymSmall")):
            rh = int(t.eval(f"ttk::style lookup {style} -rowheight"))
            self.assertGreaterEqual(rh, self._px(font) + 6, style)


if __name__ == "__main__":
    unittest.main()
