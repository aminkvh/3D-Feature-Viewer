"""Data provenance, core side (mirror of tests/js/provenance.test.js): registry (one entry per source, latest retrieved),
header line, fetch-site recording, header on the CSV writers. JS-vs-core header identity: tests/parity (provenanceHeader)."""
import json
import os
import unittest

from test_core_baseline import core, FIXTURE

E = lambda source, version, retrieved, url="": {"source": source, "version": version, "retrieved": retrieved, "url": url}
HAND = [E("gnomAD", "gnomad_r4", "2026-11-13"), E("PDBe/SIFTS", None, "2026-11-14"), E("UniProt", "2026_04", "2026-11-12"),
        E("AlphaFold DB", "v6", "2026-11-14"), E("RCSB", None, "2026-11-14"), E("EBI variation", None, "2026-11-10")]
EXPECTED = "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_04 | AlphaFold DB v6 | gnomAD gnomad_r4 | retrieved 2026-11-14"


class Header(unittest.TestCase):
    def test_exact_string(self):
        self.assertEqual(core.TOOL_VERSION, "2.3.0")
        self.assertEqual(core.provenance_header_text("P04637", HAND), EXPECTED)
        self.assertEqual(core.PROVENANCE_SOURCES, ["UniProt", "EBI variation", "AlphaFold DB", "AlphaMissense", "ProtVar", "gnomAD",
                                                   "MaveDB", "ClinVar (NCBI)", "PDBe/SIFTS", "RCSB", "AlphaFill"])
        self.assertEqual(core.provenance_header_text("P04637", [E("MaveDB", "urn:mavedb:00000068-b-1", "2026-01-02"),
                                                                 E("UniProt", "2026_04", "2026-01-01")]),
                         "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_04 | MaveDB urn:mavedb:00000068-b-1 | retrieved 2026-01-02")
        self.assertEqual(core.provenance_header_text("P04637", [E("RCSB", None, "2026-05-05")]),
                         "# 3D Feature Viewer 2.3.0 | P04637 | retrieved 2026-05-05")
        self.assertEqual(core.provenance_header_text("P04637", []), "# 3D Feature Viewer 2.3.0 | P04637")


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
                         "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_05 | AlphaFold DB v6 | gnomAD gnomad_r4 | retrieved 2026-11-14")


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

    def test_gnomad_and_mavedb(self):
        saved = dict(core._GNOMAD_HOOKS)
        try:
            core._gnomad_reset()
            core._GNOMAD_HOOKS.update(post=lambda p: {"data": {"gene": {"canonical_transcript_id": "T", "variants": []}}},
                                      now=lambda: 1.0, sleep=lambda s: None)
            core.fetch_gnomad_counts("TP53", "P04637")
            self.assertEqual(self.by()["gnomAD"]["version"], "gnomad_r4")
        finally:
            core._GNOMAD_HOOKS.update(saved)
            core._gnomad_reset()
        core._mave_reset()
        core._MAVE_HOOKS.update(get=lambda url: b"accession,hgvs_pro,score\nx,p.Arg273His,1.5\n")
        try:
            core.mavedb_scores("urn:mavedb:00000068-b-1", "P04637")
        finally:
            core._mave_reset()
        self.assertEqual(self.by()["MaveDB"]["version"], "urn:mavedb:00000068-b-1")


class CsvHeader(unittest.TestCase):
    def test_residue_csv_starts_with_header(self):
        core._PROVENANCE.clear()
        core._PROV_HOOKS["today"] = lambda: "2026-11-14"
        core.provenance_record("P04637", "UniProt", "2026_04", "u")
        ann = {"uid": "P04637", "sequence": "MEEPQSDPSVEPPL", "ptms": [], "variants": [], "sites": [], "mutagenesis": [],
               "burden": set(), "amMap": {}, "gene": "TP53"}
        lines = core._residue_csv_text(ann).splitlines()
        core._PROVENANCE.clear()
        self.assertEqual(lines[0], "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_04 | retrieved 2026-11-14")
        self.assertTrue(lines[1].startswith("position,"))
        self.assertEqual(len(lines), 2 + 14)

    def test_readers_skip_comment_line(self):
        text = "# 3D Feature Viewer 2.3.0 | P04637 | UniProt 2026_04 | retrieved 2026-11-14\nposition,label\n3,Foo\n"
        items, skipped = core.parse_custom_annotations(text, 10)
        self.assertEqual((len(items), skipped), (1, 0))


if __name__ == "__main__":
    unittest.main()
