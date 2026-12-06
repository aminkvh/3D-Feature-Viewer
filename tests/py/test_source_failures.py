"""2.3.1 graceful failure (core): timeouts, connection errors and HTTP 5xx / 429 are logged under the source's name (HTTP 404
is an answer); fetch_annotations names the unreachable sources, prints why a layer is missing and fetches the set again
later instead of keeping the hole for the session; list_structures names failed sources. JS twin:
tests/js/source-failures.test.js."""
import io
import socket
import unittest
import urllib.error
from contextlib import redirect_stdout

from test_core_baseline import core


def http_error(url, code):
    return urllib.error.HTTPError(url, code, "x", {}, None)


class FakeNet:
    """Replaces the HTTP layer and the disk cache; `rules` = [(substring, action)], action = bytes | exception factory."""

    def __init__(self, rules):
        self.rules = rules
        self.calls = []

    def __call__(self, url, timeout=60):
        self.calls.append(url)
        for sub, act in self.rules:
            if sub in url:
                if callable(act):
                    raise act(url)
                return act
        return b'{"features": [], "sequence": "MEEPQ"}'


class Base(unittest.TestCase):
    def setUp(self):
        self.saved = (core._http_get, core._cache_read, core._cache_write, core._fetch_bytes, dict(core._CACHE), core._http_head)
        core._http_head = lambda url, timeout=30: (_ for _ in ()).throw(http_error(url, 404))   # never the real network
        core._fetch_bytes = core._FETCH_BYTES_REAL
        core._cache_read = lambda *a, **k: None
        core._cache_write = lambda *a, **k: None
        core._RECENT[:] = []
        core._CACHE.clear()
        self.disk_on = core._DISK_CACHE_ON
        core._DISK_CACHE_ON = False        # never the user's ~/.ufv_cache (dates, bodies)

    def tearDown(self):
        core._http_get, core._cache_read, core._cache_write, core._fetch_bytes, c, core._http_head = self.saved
        core._CACHE.clear()
        core._CACHE.update(c)
        core._RECENT[:] = []
        core._DISK_CACHE_ON = self.disk_on


class Annotations(Base):
    RULES = [("/variation/", lambda u: urllib.error.URLError(socket.timeout("timed out"))),
             ("/proteomics-ptm/", lambda u: http_error(u, 503)),
             ("aa-substitutions", lambda u: http_error(u, 404)),
             ("rest.uniprot.org", b'{"sequence": {"value": "MEEPQ"}}')]

    def test_failed_sources_named_and_retried(self):
        core._http_get = net = FakeNet(self.RULES)
        buf = io.StringIO()
        with redirect_stdout(buf):
            ann = core.fetch_annotations("P04637")
        fails = {f["source"]: f["kind"] for f in ann["failedSources"]}
        self.assertEqual(fails, {"EBI variation": "timeout", "EBI proteomics-ptm": "http 503"})
        self.assertEqual(ann["variants"], [])
        self.assertIn("could not reach EBI variation (timed out), EBI proteomics-ptm (HTTP 503)", buf.getvalue())
        self.assertIn("missing, not empty", core.structure_notice("P04637"))
        # within ANN_RETRY_AFTER the set is served from memory (no request storm while a source is down) ...
        n = len(net.calls)
        with redirect_stdout(io.StringIO()):
            self.assertIs(core.fetch_annotations("P04637"), ann)
        self.assertEqual(len(net.calls), n)
        # ... after it, fetched again; once every source answers the failure is gone
        ann["_failedAt"] -= core.ANN_RETRY_AFTER + 1
        core._http_get = FakeNet([("aa-substitutions", lambda u: http_error(u, 404)),
                                  ("rest.uniprot.org", b'{"sequence": {"value": "MEEPQ"}}'),
                                  ("/variation/", b'{"features": []}')])
        with redirect_stdout(io.StringIO()):
            ann2 = core.fetch_annotations("P04637")
        self.assertIsNot(ann2, ann)
        self.assertEqual(ann2["failedSources"], [])
        self.assertNotIn("missing, not empty", core.structure_notice("P04637"))

    def test_404_is_not_a_failure(self):
        core._http_get = FakeNet([("aa-substitutions", lambda u: http_error(u, 404)),
                                  ("rest.uniprot.org", b'{"sequence": {"value": "MEEPQ"}}')])
        with redirect_stdout(io.StringIO()):
            ann = core.fetch_annotations("P04637")
        self.assertEqual(ann["failedSources"], [])


class Log(unittest.TestCase):
    def test_kinds_and_text(self):
        self.assertEqual(core._fail_kind(urllib.error.URLError(socket.timeout("timed out"))), "timeout")
        self.assertEqual(core._fail_kind(TimeoutError()), "timeout")
        self.assertEqual(core._fail_kind(urllib.error.URLError(ConnectionRefusedError())), "network")
        self.assertEqual(core._fail_kind(http_error("u", 503)), "http 503")
        self.assertEqual(core._fail_kind(http_error("u", 429)), "http 429")
        self.assertIsNone(core._fail_kind(http_error("u", 404)))
        self.assertEqual(core.failure_text([{"source": "A", "kind": "timeout"}, {"source": "B", "kind": "network"},
                                            {"source": "C", "kind": "http 502"}]),
                         "A (timed out), B (unreachable), C (HTTP 502)")

    def test_stale_copy_not_reported_by_default(self):
        m = core.fail_mark()
        core._note_fail("https://rest.uniprot.org/uniprotkb/P04637.json", TimeoutError(), stale=True)
        self.assertEqual(core.failures_since(m), [])
        self.assertEqual(core.failures_since(m, include_stale=True), [{"source": "UniProt", "kind": "timeout"}])

    def test_source_names(self):
        f = core.source_of
        self.assertEqual(f("https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/P04637.json"), "3D-Beacons")
        self.assertEqual(f("https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligand_sites/P04637"), "PDBe-KB")
        self.assertEqual(f("https://www.ebi.ac.uk/ProtVar/api/score/P04637/273"), "ProtVar")
        self.assertEqual(f("https://www.ebi.ac.uk/proteins/api/variation/P04637"), "EBI variation")
        self.assertEqual(f("https://api.mavedb.org/api/v1/score-sets/x"), "MaveDB")
        self.assertEqual(f("https://example.org/x"), "example.org")


class Structures(Base):
    def test_all_down_is_not_no_structures(self):
        core._http_get = FakeNet([("", lambda u: urllib.error.URLError(ConnectionRefusedError()))])
        core._http_head = lambda url, timeout=30: (_ for _ in ()).throw(urllib.error.URLError(ConnectionRefusedError()))
        core._JSON_MEMO.clear()
        core._CACHE["P04637"] = {"sequence": "M" * 393}
        with redirect_stdout(io.StringIO()):
            out = core.list_structures("P04637", 393, force=True)
        self.assertEqual(out, [])
        note = core.structure_notice("P04637")
        self.assertIn("Could not reach", note)
        self.assertIn("AlphaFold DB (unreachable)", note)
        self.assertIn('this is not "no structures"', note)
        self.assertNotIn("P04637", core._STRUCT_CACHE)        # an incomplete list is not kept


if __name__ == "__main__":
    unittest.main()
