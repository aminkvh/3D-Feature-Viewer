"""Data provenance, core side (mirror of tests/js/provenance.test.js): registry (one entry per source, latest retrieved),
header line, fetch-site recording, header on the CSV writers. JS-vs-core header identity: tests/parity (provenanceHeader)."""
import csv
import io
import json
import os
import unittest

from test_core_baseline import core, FIXTURE

E = lambda source, version, retrieved, url="": {"source": source, "version": version, "retrieved": retrieved, "url": url}
HAND = [E("gnomAD", "gnomad_r4", "2026-11-13"), E("PDBe/SIFTS", None, "2026-11-14"), E("UniProt", "2026_04", "2026-11-12"),
        E("AlphaFold DB", "v6", "2026-11-14"), E("RCSB", None, "2026-11-14"), E("EBI variation", None, "2026-11-10")]
EXPECTED = "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | EBI variation (no version; retrieved 2026-11-10) | AlphaFold DB v6 | gnomAD gnomad_r4 | PDBe/SIFTS (no version; retrieved 2026-11-14) | RCSB (no version; retrieved 2026-11-14) | retrieved 2026-11-14"


class Header(unittest.TestCase):
    def test_exact_string(self):
        self.assertEqual(core.TOOL_VERSION, "2.3.2")
        self.assertEqual(core.provenance_header_text("P04637", HAND), EXPECTED)
        self.assertEqual(core.PROVENANCE_SOURCES, ["UniProt", "EBI variation", "AlphaFold DB", "AlphaMissense", "ProtVar", "gnomAD",
                                                   "MaveDB", "ClinVar (NCBI)", "PDBe/SIFTS", "RCSB", "AlphaFill",
                                                   "3D-Beacons", "PDBe-KB", "Open Targets", "PubChem"])
        self.assertEqual(core.provenance_header_text("P04637", [E("MaveDB", "urn:mavedb:00000068-b-1", "2026-01-02"),
                                                                 E("UniProt", "2026_04", "2026-01-01")]),
                         "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | MaveDB urn:mavedb:00000068-b-1 | retrieved 2026-01-02")
        self.assertEqual(core.provenance_header_text("P04637", [E("RCSB", None, "2026-05-05")]),
                         "# 3D Feature Viewer 2.3.2 | P04637 | RCSB (no version; retrieved 2026-05-05) | retrieved 2026-05-05")
        self.assertEqual(core.provenance_header_text("P04637", []), "# 3D Feature Viewer 2.3.2 | P04637")
        # `used`: only the sources whose data is in the export
        self.assertEqual(core.provenance_header_text("P04637", HAND, ["UniProt", "AlphaFold DB"]),
                         "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | AlphaFold DB v6 | retrieved 2026-11-14")
        self.assertEqual(core.provenance_header_text("P04637", HAND, ["UniProt"]),
                         "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | retrieved 2026-11-12")
        self.assertEqual(core.provenance_header_text("P04637", HAND, []), "# 3D Feature Viewer 2.3.2 | P04637")
        self.assertEqual(core.provenance_used(False, False, False, False), ["UniProt", "EBI variation"])
        self.assertEqual(sorted(core.provenance_used(True, True, True, True)), ["AlphaFold DB", "AlphaMissense", "EBI variation", "MaveDB", "UniProt", "gnomAD"])


class Registry(unittest.TestCase):
    def setUp(self):
        core._PROVENANCE.clear()
        self.day = "2026-11-13"
        core._PROV_HOOKS["today"] = lambda: self.day

    def tearDown(self):
        core._PROVENANCE.clear()

    def test_fetched_twice_keeps_one_entry_with_latest_retrieved(self):
        core.provenance_record("P04637", "UniProt", "2026_04", "https://rest.uniprot.org/uniprotkb/P04637.json")
        self.day = "2026-11-14"
        core.provenance_record("P04637", "UniProt", None, "https://rest.uniprot.org/uniprotkb/P04637.json")
        rows = core.provenance("P04637")
        self.assertEqual(rows, [E("UniProt", "2026_04", "2026-11-14", "https://rest.uniprot.org/uniprotkb/P04637.json")])
        self.day = "2026-11-01"                                            # an older date never replaces a later one
        core.provenance_record("P04637", "UniProt", None, "u")
        self.assertEqual(core.provenance("P04637")[0]["retrieved"], "2026-11-14")
        self.day = "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_05", "u")
        self.assertEqual(core.provenance("P04637")[0]["version"], "2026_05")
        core.provenance_record("P04637", "nonsense", "1", "u")
        self.assertEqual(len(core.provenance("P04637")), 1)
        self.assertEqual(core.provenance("Q00000"), [])
        core.provenance_record("P04637", "gnomAD", "gnomad_r4", "g")
        core.provenance_record("p04637", "RCSB", None, "r")
        core.provenance_record("P04637", "AlphaFold DB", "v6", "a")
        self.assertEqual([r["source"] for r in core.provenance("p04637")], ["UniProt", "AlphaFold DB", "gnomAD", "RCSB"])
        self.assertEqual(core.provenance_header("P04637"),
                         "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_05 | AlphaFold DB v6 | gnomAD gnomad_r4 | RCSB (no version; retrieved 2026-11-14) | retrieved 2026-11-14")


class FetchSites(unittest.TestCase):
    def setUp(self):
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        self.saved = (core._fetch_bytes, core._DISK_CACHE_ON)
        core._DISK_CACHE_ON = False
        core._CACHE.pop("P04637", None)

        def fake(url, cache=False, refresh=False, validate=None, cache_404=None):
            if "rest.uniprot.org/uniprotkb/P04637.json" in url:
                return json.dumps({"sequence": {"value": "MEEPQ"}, "genes": [{"geneName": {"value": "TP53"}}]}).encode()
            if "proteins/api/variation" in url or "proteins/api/features" in url:
                return json.dumps({"sequence": "MEEPQ", "features": []}).encode()
            if "aa-substitutions.csv" in url:
                return b"protein_variant,am_pathogenicity,am_class\nM1A,0.5,ambiguous\n"
            if "api/prediction/P04637" in url:
                return json.dumps([{"pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb", "latestVersion": 6}]).encode()
            return None
        core._fetch_bytes = fake

    def tearDown(self):
        core._fetch_bytes, core._DISK_CACHE_ON = self.saved
        core._PROVENANCE.clear()
        core._RELEASE_SEEN.clear()
        core._CACHE.pop("P04637", None)

    def by(self):
        return {r["source"]: r for r in core.provenance("P04637")}

    def test_fetch_annotations_records_uniprot_release_and_ebi(self):
        core._RELEASE_SEEN["https://rest.uniprot.org/uniprotkb/P04637.json"] = "2026_04"
        core.fetch_annotations("P04637", force=True)
        by = self.by()
        self.assertEqual(by["UniProt"]["version"], "2026_04")
        self.assertEqual(by["UniProt"]["retrieved"], "2026-11-14")
        self.assertIn("rest.uniprot.org/uniprotkb/P04637", by["UniProt"]["url"])
        self.assertIsNone(by["EBI variation"]["version"])
        self.assertIsNone(by["AlphaMissense"]["version"])

    def test_release_header_unavailable_stays_null(self):
        core.fetch_annotations("P04637", force=True)
        self.assertIsNone(self.by()["UniProt"]["version"])

    def test_alphafold_version(self):
        self.assertTrue(core._alphafold_url("P04637").endswith("model_v6.pdb"))
        self.assertEqual(self.by()["AlphaFold DB"]["version"], "v6")

    def test_ensure_alphafold_version(self):
        self.assertEqual(core.ensure_alphafold_version("P04637"), "v6")
        self.assertEqual(core.provenance_header("P04637", ["UniProt", "AlphaFold DB"]),
                         "# 3D Feature Viewer 2.3.2 | P04637 | AlphaFold DB v6 | retrieved 2026-11-14")

    def _ann(self, seq, variants):
        return {"uid": "P04637", "gene": "TP53", "sequence": seq, "variants": variants, "ptms": [], "sites": [], "amMap": {}}

    def test_gnomad_recorded_only_after_a_successful_merge(self):
        with open(FIXTURE, encoding="utf-8") as fh:
            variation = json.load(fh)
        with open(os.path.join(os.path.dirname(FIXTURE), "TP53_gnomad_r4_slice.json"), encoding="utf-8") as fh:
            envelope = json.load(fh)
        seq = variation["sequence"]
        saved = dict(core._GNOMAD_HOOKS)
        try:
            core._gnomad_reset()
            core._GNOMAD_HOOKS.update(post=lambda p: envelope, now=lambda: 1.0, sleep=lambda s: None)
            bad = "".join(("G" if c == "A" else "A") if i % 20 == 0 else c for i, c in enumerate(seq))
            core._CACHE["P04637"] = self._ann(bad, core._extract_variants(variation, None))
            self.assertEqual(core.gnomad_merge_for("P04637")["status"], "transcript_mismatch")
            self.assertNotIn("gnomAD", self.by())                     # fetched, but nothing merged: no entry
            core._CACHE["P04637"] = self._ann(seq, core._extract_variants(variation, None))
            self.assertEqual(core.gnomad_merge_for("P04637")["status"], "ok")
            self.assertEqual(self.by()["gnomAD"]["version"], "gnomad_r4")
        finally:
            core._GNOMAD_HOOKS.update(saved)
            core._gnomad_reset()

    def test_mavedb_recorded_only_when_the_layer_is_applied(self):
        fx = os.path.join(os.path.dirname(FIXTURE))
        rd = lambda n: open(os.path.join(fx, n), encoding="utf-8", newline="").read()
        with open(FIXTURE, encoding="utf-8") as fh:
            seq = json.load(fh)["sequence"]
        urn = "urn:mavedb:00000068-b-1"
        info, ok_csv, bad_csv = rd("mavedb_00000068-b-1_info.json").encode(), rd("mavedb_00000068-b-1_scores_200.csv").encode(), rd("mavedb_00000097-a-1_scores_200.csv").encode()
        ann = self._ann(seq, [])
        try:
            core._mave_reset()
            core._MAVE_HOOKS.update(get=lambda url: bad_csv if url.endswith("/scores") else info)
            self.assertFalse(core.dms_load(ann, urn)["ok"])           # scores of another protein: refused (low agreement)
            self.assertNotIn("MaveDB", self.by())
            core._mave_reset()
            core._MAVE_HOOKS.update(get=lambda url: ok_csv if url.endswith("/scores") else info)
            self.assertTrue(core.dms_load(ann, urn)["ok"])
            self.assertEqual(self.by()["MaveDB"]["version"], urn)
        finally:
            core.dms_clear("P04637")
            core._mave_reset()

    def test_uniprot_cache_entry_without_release_is_fetched_again_once(self):
        import tempfile
        url = "https://rest.uniprot.org/uniprotkb/P04637.json"
        saved = (core._DISK_CACHE_DIR, core._DISK_CACHE_ON, core._OFFLINE, core._http_get)
        calls = []

        def fake_get(u):
            calls.append(u)
            core._RELEASE_SEEN[u] = "2026_04"
            return b'{"a": 2}'
        with tempfile.TemporaryDirectory() as td:
            core._DISK_CACHE_DIR, core._DISK_CACHE_ON, core._OFFLINE, core._http_get = td, True, False, fake_get
            try:
                core._RECENT[:] = []
                core._cache_write(url, b'{"a": 1}')                   # an old entry: no stored release
                self.assertEqual(core._FETCH_BYTES_REAL(url, True), b'{"a": 2}')
                self.assertEqual(len(calls), 1)
                core._RELEASE_SEEN.clear()
                core._RECENT[:] = []
                self.assertEqual(core._FETCH_BYTES_REAL(url, True), b'{"a": 2}')   # now a cache hit
                self.assertEqual(len(calls), 1)
                self.assertEqual(core._uniprot_release(url), "2026_04")
            finally:
                core._DISK_CACHE_DIR, core._DISK_CACHE_ON, core._OFFLINE, core._http_get = saved
                core._RECENT[:] = []


class CsvHeader(unittest.TestCase):
    def test_residue_csv_starts_with_header(self):
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_04", "u")
        ann = {"uid": "P04637", "sequence": "MEEPQSDPSVEPPL", "ptms": [], "variants": [], "sites": [], "mutagenesis": [],
               "burden": set(), "amMap": {}, "gene": "TP53"}
        lines = core._residue_csv_text(ann).splitlines()
        core._PROVENANCE.clear()
        self.assertEqual(lines[0], "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | retrieved 2026-11-14")
        self.assertTrue(lines[1].startswith("position,"))
        self.assertEqual(len(lines), 2 + 14)

    def test_header_lists_only_sources_in_the_file(self):
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_04", "u")
        core.provenance_record("P04637", "gnomAD", "gnomad_r4", "g")        # fetched earlier, but no counts in this file
        core.provenance_record("P04637", "AlphaFold DB", "v6", "a")         # no structure given: the file is sequence-only
        ann = {"uid": "P04637", "sequence": "MEEPQ", "ptms": [], "variants": [], "sites": [], "mutagenesis": [], "burden": set(),
               "amMap": {}, "gene": "TP53"}
        line1 = core._residue_csv_text(ann).splitlines()[0]
        core._PROVENANCE.clear()
        self.assertEqual(line1, "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | retrieved 2026-11-14")

    def test_header_is_one_line(self):
        # data.js does the same (tests/js/provenance.test.js): CR/LF/tab in a version string collapse to one space
        e = [{"source": "UniProt", "version": "2026_04\r\nposition,x", "retrieved": "2026-01-01"},
             {"source": "MaveDB", "version": "a\tb", "retrieved": "2026-01-01"}]
        self.assertEqual(core.provenance_header_text("P04637", e),
                         "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 position,x | MaveDB a b | retrieved 2026-01-01")

    def test_skiprows_1_reads_the_table(self):
        # the documented reader recipe: skip exactly one line, then the CSV parses as a normal table
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_04", "u")
        ann = {"uid": "P04637", "sequence": "MEEPQ", "ptms": [], "variants": [], "sites": [], "mutagenesis": [], "burden": set(),
               "amMap": {}, "gene": "TP53"}
        text = core._residue_csv_text(ann)
        core._PROVENANCE.clear()
        rows = list(csv.DictReader(io.StringIO(text.split("\n", 1)[1])))
        self.assertEqual([r["position"] for r in rows], ["1", "2", "3", "4", "5"])

    def test_readers_skip_comment_line(self):
        text = "# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | retrieved 2026-11-14\nposition,label\n3,Foo\n"
        items, skipped = core.parse_custom_annotations(text, 10)
        self.assertEqual((len(items), skipped), (1, 0))


if __name__ == "__main__":
    unittest.main()
