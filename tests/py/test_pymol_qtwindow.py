"""PyMOL plugin: the PAE / AlphaMissense dialogs need PyMOL's Qt main window. cmd.get_qtwindow only exists in newer
PyMOL; PyMOL 2.x (e.g. Edu PyMOL 2.x) has pymol.gui.get_qtwindow instead. Regression (GUI check 2026-11-18, Edu PyMOL
2.x): ufv_pae saved a PNG and printed "saved to ...\\Temp" but never opened the dialog.

The function is extracted from plugins/ufv_pymol.py and run against stub modules (no PyMOL needed).
"""
import ast
import os
import sys
import types
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def _load_fn(name):
    src = open(os.path.join(ROOT, "plugins", "ufv_pymol.py"), encoding="utf-8").read()
    node = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == name)
    return ast.get_source_segment(src, node)


class TestQtWindow(unittest.TestCase):
    def _run(self, cmd, gui):
        saved = {k: sys.modules.get(k) for k in ("pymol", "pymol.gui")}
        try:
            if gui is None:
                sys.modules.pop("pymol.gui", None)
                pm = types.ModuleType("pymol")
                pm.__path__ = []
                sys.modules["pymol"] = pm
            else:
                pm = types.ModuleType("pymol")
                pm.__path__ = []
                pm.gui = gui
                sys.modules["pymol"], sys.modules["pymol.gui"] = pm, gui
            ns = {"cmd": cmd}
            exec(_load_fn("_pae_qt_window"), ns)
            return ns["_pae_qt_window"]()
        finally:
            for k, v in saved.items():
                if v is None:
                    sys.modules.pop(k, None)
                else:
                    sys.modules[k] = v

    def test_new_pymol(self):
        cmd = types.SimpleNamespace(get_qtwindow=lambda: "WIN3")
        self.assertEqual(self._run(cmd, None), "WIN3")

    def test_pymol2_falls_back_to_pymol_gui(self):
        gui = types.ModuleType("pymol.gui")
        gui.get_qtwindow = lambda: "WIN2"
        self.assertEqual(self._run(types.SimpleNamespace(), gui), "WIN2")

    def test_headless(self):
        gui = types.ModuleType("pymol.gui")
        gui.get_qtwindow = lambda: None
        self.assertIsNone(self._run(types.SimpleNamespace(), gui))
        self.assertIsNone(self._run(types.SimpleNamespace(), None))


class TestHeatmapLayout(unittest.TestCase):
    def test_row_letters_hug_the_image(self):
        # regression (GUI check 2026-11-18): the header line is wider than the AlphaMissense map, and the extra width went
        # into the letter column, leaving ~240 px between the A..Y letters and their rows
        src = _load_fn("_hm_dialog")
        self.assertIn("col.setFixedWidth(col.sizeHint().width())", src)
        self.assertLess(src.index("hl.addWidget(body)"), src.index("hl.addStretch(1)"))


if __name__ == "__main__":
    unittest.main()
