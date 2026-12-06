"""2.3.1 ufv_data save / load: one protein's responses + provenance in a dated file, replayed in place of the network
(offline: nothing else is fetched; a miss is named "not in bundle"); recorded 404s replay as 404s; provenance comes back
with the ORIGINAL download dates; a malformed file is refused with the problem named. No real network."""
import base64
import gzip
import io
import json
import os
import tempfile
import unittest
import urllib.error
from contextlib import redirect_stdout

from test_core_baseline import core
from test_source_failures import Base, FakeNet, http_error

VAR = json.dumps({"accession": "P04637", "sequence": "MEEPQ", "features": [
    {"type": "VARIANT", "begin": "2", "end": "2", "wildType": "E", "alternativeSequence": "K",
     "clinicalSignificances": [{"type": "Pathogenic"}]}]}).encode()
RULES = [("aa-substitutions", lambda u: http_error(u, 404)),
         ("rest.uniprot.org", b'{"sequence": {"value": "MEEPQ"}}'),
         ("/variation/", VAR)]


class Bundle(Base):
    def setUp(self):
        super().setUp()
        self.real_get = core._http_get_net
        core._http_get = core._HTTP_GET_REAL       # the journalling / replay wrapper; the network below it is faked
        self.tmp = tempfile.mkdtemp()
        core._JOURNAL.clear()
        core._JOURNAL_BYTES[0] = 0
        core.data_unload()
        self.saved_today = core._PROV_HOOKS["today"]

    def tearDown(self):
        core.data_unload()
        core._http_get_net = self.real_get
        core._PROV_HOOKS["today"] = self.saved_today
        super().tearDown()

    def _save(self):
        core._http_get_net = FakeNet(RULES)
        core._PROV_HOOKS["today"] = lambda: "2026-01-02"
        with redirect_stdout(io.StringIO()):
            ann = core.fetch_annotations("P04637", force=True)
        self.assertEqual(len(ann["variants"]), 1)
        path = os.path.join(self.tmp, "p.ufvdata")
        r = core.data_save(path, "P04637")
        return path, r

    def test_round_trip_offline(self):
        path, r = self._save()
        self.assertEqual(r["missing"], [])
        self.assertIn("EBI variation", r["sources"])
        core._PROV_HOOKS["today"] = lambda: "2026-03-04"          # a later day: provenance must keep the saved dates
        core._http_get_net = net = FakeNet([("", lambda u: urllib.error.URLError(ConnectionRefusedError()))])
        info = core.data_load(path, offline=True)
        self.assertEqual((info["uid"], info["offline"]), ("P04637", True))
        with redirect_stdout(io.StringIO()):
            ann = core.fetch_annotations("P04637", force=True)
        self.assertEqual(len(ann["variants"]), 1)
        self.assertEqual(ann["variants"][0]["consequence"], "Likely pathogenic or pathogenic")
        self.assertEqual(ann["failedSources"], [])
        self.assertEqual(net.calls, [])                           # nothing went to the network
        rows = {p["source"]: p["retrieved"] for p in core.provenance("P04637")}
        self.assertEqual(rows.get("EBI variation"), "2026-01-02")
        self.assertIn("offline", core.data_status())
        # a request that is not in the bundle: named, not fetched
        m = core.fail_mark()
        self.assertIsNone(core._fetch_bytes("https://www.ebi.ac.uk/pdbe/api/x/P04637", True))
        self.assertEqual(core.failures_since(m)[0]["kind"], "not in bundle")
        self.assertEqual(net.calls, [])

    def test_recorded_404_replays_as_404(self):
        path, _ = self._save()
        core.data_load(path, offline=True)
        with self.assertRaises(urllib.error.HTTPError) as cm:
            core._http_get("https://alphafold.ebi.ac.uk/files/AF-P04637-F1-aa-substitutions.csv")
        self.assertEqual(cm.exception.code, 404)

    def test_resave_after_load_keeps_everything(self):
        path, r = self._save()
        core._JOURNAL.clear()
        core.data_load(path, offline=True)
        with redirect_stdout(io.StringIO()):
            core.fetch_annotations("P04637", force=True)
        r2 = core.data_save(os.path.join(self.tmp, "again.ufvdata"), "P04637")
        self.assertEqual(r2["n"], r["n"])

    def test_unload_goes_back_to_network(self):
        path, _ = self._save()
        core.data_load(path, offline=True)
        self.assertEqual(core.data_unload(), "P04637")
        self.assertEqual(core.data_status(), "")
        core._http_get_net = net = FakeNet(RULES)
        with redirect_stdout(io.StringIO()):
            core.fetch_annotations("P04637", force=True)
        self.assertTrue(net.calls)

    def test_bad_files_are_refused_with_the_reason(self):
        def write(obj, gz=True):
            p = os.path.join(self.tmp, "bad.ufvdata")
            b = json.dumps(obj).encode() if not isinstance(obj, bytes) else obj
            open(p, "wb").write(gzip.compress(b) if gz else b)
            return p
        with self.assertRaisesRegex(ValueError, "not a 3D Feature Viewer data bundle"):
            core.data_read(write(b"not json", gz=False))
        with self.assertRaisesRegex(ValueError, r"format"):
            core.data_read(write({"format": "other"}))
        with self.assertRaisesRegex(ValueError, "unsupported bundle version"):
            core.data_read(write({"format": "ufv-data", "version": 99}))
        base = {"format": "ufv-data", "version": 1, "uid": "P04637", "entries": []}
        with self.assertRaisesRegex(ValueError, "invalid 'uid'"):
            core.data_read(write(dict(base, uid="../x")))
        with self.assertRaisesRegex(ValueError, "invalid entry 0"):
            core.data_read(write(dict(base, entries=[{"m": "GET", "url": "file:///etc/passwd", "data": ""}])))
        with self.assertRaisesRegex(ValueError, "entry 0 has no data"):
            core.data_read(write(dict(base, entries=[{"m": "GET", "url": "https://x.org/a"}])))
        with self.assertRaisesRegex(ValueError, "invalid data in entry 0"):
            core.data_read(write(dict(base, entries=[{"m": "GET", "url": "https://x.org/a", "data": "%%%"}])))
        ok = core.data_read(write(dict(base, entries=[{"m": "GET", "url": "https://x.org/a",
                                                       "data": base64.b64encode(b"hi").decode()}])))
        self.assertEqual(ok["entries"][0]["raw"], b"hi")

    def test_save_needs_a_fetched_protein(self):
        core._CACHE.pop("Q00000", None)
        with self.assertRaisesRegex(ValueError, "nothing fetched for Q00000"):
            core.data_save(os.path.join(self.tmp, "x"), "Q00000")


if __name__ == "__main__":
    unittest.main()
