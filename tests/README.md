# Tests

Run from the repo root (Windows: `py -3.12`, Node 20 on PATH).

- Parity (data.js vs `plugins/ufv_core.py` vs VMD GUI tokens): `py -3.12 tests/parity/check_parity.py`
- Python core baseline: `py -3.12 -m unittest discover tests/py`
- JS loaders (`tests/js/load.js`: `loadDataProcessor()`, `loadApi()`) are used by the parity dump and by JS tests: `node tests/parity/dump_js.js`

Add new shared tables, classifiers or token lists to the `PARITY`, `CLASSIFIERS` and `TOKEN_LISTS` registries in `tests/parity/check_parity.py`.
- gnomAD: `node tests/js/gnomad.test.js`
- MaveDB DMS (search filter, scores parser, offset mapping, aggregation, ramp, CSV column): `node tests/js/mavedb.test.js`; core side `tests/py/test_mavedb.py`; the `DMS_*` tables and the `maveOffset` / `dmsSummary` classifiers are in the parity registries
- Confidence fade: `node tests/js/confidence.test.js` (core side: `tests/py/test_confidence.py`, run by the unittest discover above)
- PAE (paeBetween, uncertain-pair flags, ramp, heatmap): `node tests/js/pae.test.js`; core side and the JS-vs-core ramp / pixel identity (runs `tests/js/pae_ramp_dump.js`): `tests/py/test_pae.py`
