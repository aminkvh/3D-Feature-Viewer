# Packaging the core (ufv3d)

`plugins/pyproject.toml` builds the shared Python core (`ufv_core`, `ufv3d_cli`) as the distribution `ufv3d`
(`ufv3d-core` would be the fallback name; `ufv3d` was free on PyPI on 2026-11-14). The version is not written
twice: setuptools reads `ufv_core.TOOL_VERSION`, which is also what `ufv3d --version` prints and what the CSV
provenance header uses. Nothing here uploads anything; publishing is your call.

## Build and check

```
py -3.12 -m venv .venv-build && .venv-build\Scripts\python -m pip install build twine
.venv-build\Scripts\python -m build plugins          # plugins/dist/ufv3d-<v>-py3-none-any.whl + .tar.gz (git-ignored)
.venv-build\Scripts\python -m twine check plugins/dist/*
```

Test the install: `UFV_SLOW=1 py -3.12 -m unittest discover tests/py -p test_packaging.py` (needs network, ~30 s).

## PyPI

1. Create an account and an API token at https://pypi.org (and optionally https://test.pypi.org first).
2. `python -m twine upload --repository testpypi plugins/dist/*`, check `pip install -i https://test.pypi.org/simple/ ufv3d`.
3. `python -m twine upload plugins/dist/*` once happy. A version can never be re-uploaded, so tag first.

## conda-forge

1. After the sdist is on PyPI, compute its hash: `sha256sum plugins/dist/ufv3d-<v>.tar.gz`, put it in `packaging/conda/meta.yaml`
   (`sha256`, `recipe-maintainers`). The recipe's `license_file: LICENSE` needs a LICENSE file inside the sdist: copy the
   repository `LICENSE` to `plugins/LICENSE` before the final build (or drop the line and ask staged-recipes).
2. Fork https://github.com/conda-forge/staged-recipes, add `recipes/ufv3d/meta.yaml` (this file), open a pull request,
   and follow the bot's checklist. After merge, conda-forge creates the `ufv3d-feedstock` and updates it from PyPI releases.

## PyMOL / VMD

Unchanged: the PyMOL plugin ships as the plugin-manager zip and the VMD plugin as its zip, both built by
`.github/workflows/release.yml` when the `v<version>` tag is pushed.
