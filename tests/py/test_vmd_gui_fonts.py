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
        for name in ("::ufv::gui::_dpi_from_reg", "::ufv::gui::_dpi_set", "::ufv::gui::k", "::ufv::gui::dpi_fix", "::ufv::gui::fonts", "::ufv::gui::theme",
                     "::ufv::gui::combo"):
            t.eval(_proc(src, name))
        t.eval("tk scaling 2.0")  # 144 dpi (150 % Windows display scaling), as ::ufv::gui::dpi_fix sets it in VMD 2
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


class TestDisplayScaling(unittest.TestCase):
    """2.3.2: VMD 2's Tk reports 96 dpi (tk scaling 1.33) on a 150 % Windows display although its windows are not
    enlarged by Windows, so the panel text was 2/3 of normal size. dpi_fix sets tk scaling from the display DPI."""

    def setUp(self):
        try:
            import tkinter
            self.tk = tkinter.Tk()
        except Exception as e:
            self.skipTest(f"Tk unavailable: {e}")
        self.tk.withdraw()
        src = open(GUI, encoding="latin-1").read()
        self.t = self.tk.tk
        self.t.eval("namespace eval ::ufv::gui {}")
        for name in ("::ufv::gui::_dpi_from_reg", "::ufv::gui::_dpi_set", "::ufv::gui::k", "::ufv::gui::dpi_fix"):
            self.t.eval(_proc(src, name))
        self._env = os.environ.pop("UFV_TK_SCALING", None)
        self.t.eval("catch {unset ::env(UFV_TK_SCALING)}; tk scaling 1.3333")

    def tearDown(self):
        if hasattr(self, "tk"):
            self.t.eval("catch {unset ::env(UFV_TK_SCALING)}")   # Tcl writes the process environment
            self.tk.destroy()
        if self._env is not None:
            os.environ["UFV_TK_SCALING"] = self._env

    def _scaling(self):
        return float(self.t.eval("tk scaling"))

    def test_reg_output_parsed(self):
        out = "\r\nHKEY_CURRENT_USER\\Control Panel\\Desktop\\WindowMetrics\r\n    AppliedDPI    REG_DWORD    0x90\r\n"
        self.assertEqual(self.t.call("::ufv::gui::_dpi_from_reg", out), 144)
        self.assertEqual(self.t.call("::ufv::gui::_dpi_from_reg", "ERROR: not found"), 0)

    def test_env_override(self):
        self.t.eval("set ::env(UFV_TK_SCALING) 2.0; ::ufv::gui::dpi_fix")
        self.assertAlmostEqual(self._scaling(), 2.0, places=2)

    def test_env_off_keeps_tk_value(self):
        self.t.eval("set ::env(UFV_TK_SCALING) off; ::ufv::gui::dpi_fix")
        self.assertAlmostEqual(self._scaling(), 1.3333, places=2)

    def test_not_vmd_2_left_alone(self):
        # no vmdinfo (plain Tk), or VMD 1.9.x, which Windows already enlarges: never changed
        self.t.eval("::ufv::gui::dpi_fix")
        self.assertAlmostEqual(self._scaling(), 1.3333, places=2)
        self.t.eval("unset ::ufv::gui::dpiDone; proc ::vmdinfo {args} { return 1.9.4a57 }; ::ufv::gui::dpi_fix")
        self.assertAlmostEqual(self._scaling(), 1.3333, places=2)

    @unittest.skipUnless(os.name == "nt", "Windows display DPI")
    def test_vmd_2_on_windows_follows_display_dpi(self):
        import subprocess
        out = subprocess.run(["reg", "query", r"HKCU\Control Panel\Desktop\WindowMetrics", "/v", "AppliedDPI"],
                             capture_output=True, text=True).stdout
        dpi = int(self.t.call("::ufv::gui::_dpi_from_reg", out))
        self.t.eval("proc ::vmdinfo {args} { return 2.0.0a6 }; ::ufv::gui::dpi_fix")
        want = dpi / 72.0 if dpi > 96 else 1.3333
        self.assertAlmostEqual(self._scaling(), want, places=2)

    def test_saved_panel_size_follows_scaling(self):
        # A size saved before 2.3.2 ("WxH", at Tk's 96-dpi default) is enlarged by the same factor as the text;
        # a size saved with its scaling ("WxH@s") is converted from that scaling.
        import tempfile
        src = open(GUI, encoding="latin-1").read()
        for name in ("::ufv::gui::geom_file", "::ufv::gui::geom_initial"):
            self.t.eval(_proc(src, name))
        d = tempfile.mkdtemp()
        self.t.eval(f"set ::env(UFV_CACHE_DIR) {{{d}}}; tk scaling 2.0; set ::ufv::gui::dpiRatio 1.5")
        self.t.eval("proc winfo {what args} { if {$what eq {screenheight}} { return 720 }; return 1280 }")
        with open(os.path.join(d, "ufv_vmd_panel.geom"), "w") as fh:
            fh.write("420x600\n")
        self.assertEqual(self.t.eval("::ufv::gui::geom_initial"), "630x900")
        self.t.eval("unset ::ufv::gui::geom")
        with open(os.path.join(d, "ufv_vmd_panel.geom"), "w") as fh:
            fh.write("630x900@" + self.t.eval("format %.4g [tk scaling]") + "\n")   # as _geom_write saves it
        self.assertEqual(self.t.eval("::ufv::gui::geom_initial"), "630x900")
        self.t.eval("unset ::env(UFV_CACHE_DIR)")
