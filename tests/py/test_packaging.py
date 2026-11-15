"""pip-installable core (plugins/pyproject.toml, plugins/ufv3d_cli.py). Fast checks always run; the build+install
into a temporary venv needs network and runs only with UFV_SLOW=1 (it takes about a minute)."""
import ast
import os
import re
import socket
import subprocess
import sys
import tempfile
import unittest

from test_core_baseline import core

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PLUGINS = os.path.join(ROOT, "plugins")
sys.path.insert(0, PLUGINS)
sys.modules.setdefault("ufv_core", core)        # ufv3d_cli must see the same core module object as these tests


def _online():
    try:
        socket.create_connection(("pypi.org", 443), timeout=5).close()
        return True
    except OSError:
        return False


def _py312():
    for cmd in (["py", "-3.12"], [sys.executable]):
        try:
            subprocess.run(cmd + ["-c", "import venv"], check=True, capture_output=True)
            return cmd
        except Exception:
            pass
    return [sys.executable]


class Static(unittest.TestCase):
    def test_pyproject_exists_and_version_single_source(self):
        p = os.path.join(PLUGINS, "pyproject.toml")
        self.assertTrue(os.path.isfile(p), "plugins/pyproject.toml missing")
        t = open(p, encoding="utf-8").read()
        self.assertIn('name = "ufv3d"', t)
        self.assertIn("2.3.0", t)                       # documented; the value itself comes from TOOL_VERSION
        self.assertIn("ufv_core.TOOL_VERSION", t)
        self.assertIn('requires-python = ">=3.8"', t)
        self.assertIn("numpy", t)
        self.assertIn("ufv3d = ", t)
        self.assertEqual(core.TOOL_VERSION, "2.3.0")

    def test_cli_version_reads_core_constant(self):
        import ufv3d_cli
        self.assertEqual(ufv3d_cli.version_text(), core.TOOL_VERSION)
        r = subprocess.run([sys.executable, os.path.join(PLUGINS, "ufv3d_cli.py"), "--version"],
                           capture_output=True, text=True)
        self.assertEqual(r.stdout.strip(), "2.3.0")

    def test_annotate_writes_provenance_first_line(self):
        import ufv3d_cli
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_04", "u")
        ann = {"uid": "P04637", "sequence": "MEEPQ", "ptms": [], "variants": [], "sites": [], "mutagenesis": [],
               "burden": set(), "amMap": {}, "gene": "TP53"}
        with tempfile.TemporaryDirectory() as td:
            out = os.path.join(td, "o.csv")
            rc = ufv3d_cli.main(["annotate", "p04637", "--csv", out], fetch=lambda uid: ann)
            lines = open(out, encoding="utf-8").read().splitlines()
        core._PROVENANCE.clear()
        self.assertEqual(rc, 0)
        self.assertEqual(lines[0], "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_04 | retrieved 2026-11-14")
        self.assertTrue(lines[1].startswith("position,"))

    def test_serve_uses_core_entry(self):
        import ufv3d_cli
        calls = []
        self.assertEqual(ufv3d_cli.main(["serve"], serve=lambda: calls.append(1)), 0)
        self.assertEqual(calls, [1])

    def test_python38_syntax(self):
        for f in ("ufv_core.py", "ufv3d_cli.py"):
            src = open(os.path.join(PLUGINS, f), encoding="utf-8").read()
            try:
                ast.parse(src, feature_version=(3, 8))
            except SyntaxError as e:
                self.fail("%s is not Python 3.8 syntax: %s" % (f, e))


@unittest.skipUnless(os.environ.get("UFV_SLOW") == "1", "slow: set UFV_SLOW=1 to build and install in a temporary venv")
class BuildInstall(unittest.TestCase):
    def test_build_install_run(self):
        if not _online():
            self.skipTest("no network")
        py = _py312()
        with tempfile.TemporaryDirectory() as td:
            venv = os.path.join(td, "venv")
            subprocess.run(py + ["-m", "venv", venv], check=True)
            vpy = os.path.join(venv, "Scripts" if os.name == "nt" else "bin", "python")
            r = subprocess.run([vpy, "-m", "pip", "install", "--quiet", PLUGINS], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            exe = os.path.join(venv, "Scripts" if os.name == "nt" else "bin", "ufv3d")
            r = subprocess.run([exe, "--version"], capture_output=True, text=True, cwd=td)
            self.assertEqual(r.stdout.strip(), "2.3.0", r.stderr)
            r = subprocess.run([vpy, "-c", "import ufv_core; print(ufv_core.TOOL_VERSION)"], capture_output=True, text=True, cwd=td)
            self.assertEqual(r.stdout.strip(), "2.3.0", r.stderr)
            r = subprocess.run([vpy, "-m", "pip", "show", "ufv3d"], capture_output=True, text=True)
            self.assertIn("Version: 2.3.0", r.stdout)


if __name__ == "__main__":
    unittest.main()
