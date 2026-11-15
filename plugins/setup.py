"""Everything is declared in pyproject.toml; this hook only ships ufv3d_widget.js next to ufv3d_widget.py
(py-modules cannot carry package data, and the widget reads the JS relative to its own __file__)."""
import os
import shutil

from setuptools import setup
from setuptools.command.build_py import build_py

HERE = os.path.dirname(os.path.abspath(__file__))


class build_py_with_js(build_py):
    def run(self):
        super().run()
        if not self.dry_run:
            os.makedirs(self.build_lib, exist_ok=True)
            shutil.copy(os.path.join(HERE, "ufv3d_widget.js"), os.path.join(self.build_lib, "ufv3d_widget.js"))


setup(cmdclass={"build_py": build_py_with_js})
