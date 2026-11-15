# Tests

Run from the repo root (Windows: `py -3.12`, Node 20 on PATH).

- Parity (data.js vs `plugins/ufv_core.py` vs VMD GUI tokens): `py -3.12 tests/parity/check_parity.py`
- Python core baseline: `py -3.12 -m unittest discover tests/py`
- JS loaders (`tests/js/load.js`: `loadDataProcessor()`, `loadApi()`) are used by the parity dump and by JS tests: `node tests/parity/dump_js.js`

Add new shared tables, classifiers or token lists to the `PARITY`, `CLASSIFIERS` and `TOKEN_LISTS` registries in `tests/parity/check_parity.py`.
- gnomAD: `node tests/js/gnomad.test.js`
- MaveDB DMS (search filter, scores parser, offset mapping, aggregation, ramp, CSV column): `node tests/js/mavedb.test.js`; core side `tests/py/test_mavedb.py`; the `DMS_*` tables and the `maveOffset` / `dmsSummary` classifiers are in the parity registries
- Confidence fade: `node tests/js/confidence.test.js` (core side: `tests/py/test_confidence.py`, run by the unittest discover above)
- Data provenance (registry, header line, fetch-site recording, CSV helper): `node tests/js/provenance.test.js`; core side `tests/py/test_provenance.py`; the header text is a parity classifier (`provenanceHeader`) and `TOOL_VERSION` / `PROVENANCE_SOURCES` are parity tables. Record a new source with `UFVApi.provenance.record(uid, source, version, url)` / `provenance_record(uid, source, version, url)`.
- PAE (paeBetween, uncertain-pair flags, ramp, heatmap): `node tests/js/pae.test.js`; core side and the JS-vs-core ramp / pixel identity (runs `tests/js/pae_ramp_dump.js`): `tests/py/test_pae.py`
- Shareable state (schema v1; encode / decode / URL, strict validation, page check, query <-> facet sets): `node tests/js/share.test.js`; core side `tests/py/test_state.py`. The URL (or the refusal message) of a set of valid and invalid dicts is the `stateUrl` parity classifier (`state_url_or_error`), and `STATE_LAYERS` / `STATE_SOURCES` / `STATE_COLOURS` / the facet token lists are parity tables. Schema: `doc/state-schema.md`.
- PAE-derived predicted domains (`paeDomains`: exact average linkage by nearest-neighbour chain, 2-residue windows above 1500 residues, ranges / colours / legend rows): `node tests/js/pae_domains.test.js` (also checks the result against a naive O(n^3) average linkage); core side and the JS-vs-core label identity on the 60 x 60 fixture, a tie-heavy matrix, the frozen P04637 PAE (`tests/fixtures/P04637_pae_393.json`) and a 1,600-residue matrix (runs `tests/js/pae_domains_dump.js`, `--time` prints wall times): `tests/py/test_pae_domains.py`. `PAE_DOMAIN_*` tables and the `paeDomains` / `paeDomainLegend` / `paeDomainColour` classifiers are in the parity registries.
- AlphaMissense heatmap (amMatrix / amUnit / amOverlay / amCell, overlay outlines in heatmap.js): `node tests/js/am_heatmap.test.js`; core side and the JS-vs-core matrix checksum, overlay and pixel identity on P04637 (runs `tests/js/am_heatmap_dump.js`): `tests/py/test_am_heatmap.py`. `AM_*` tables (ramp, thresholds, PNG cell size / column cap) and the `amUnit` / `amClass` / `amMatrixSha` / `amOverlay` / `amCell` classifiers are in the parity registries.
