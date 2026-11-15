"""Shareable state (schema v1): validation, canonical JSON, base64url payload, URL (tests/js/share.test.js is the JS twin;
tests/parity compares the URLs byte for byte)."""
import base64
import importlib.util
import json
import os
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
spec = importlib.util.spec_from_file_location("ufv_core", os.path.join(ROOT, "plugins", "ufv_core.py"))
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)

FX = {"v": 1, "acc": "P04637", "isoform": None, "structure": {"source": "AlphaFold", "id": "AF-P04637"}, "color": "dms",
      "layers": ["var"], "query": "cv:2+", "focus": 273, "nearby": 5, "pocketQ": 0.1, "confidenceFade": 70,
      "mavedb": "urn:mavedb:00000068-b-1"}


def b64u(o):
    return base64.urlsafe_b64encode(json.dumps(o).encode("utf-8")).rstrip(b"=").decode("ascii")


class StateTests(unittest.TestCase):
    def test_roundtrip_and_canonical(self):
        enc = core.state_encode(FX)
        self.assertTrue(enc.startswith("ufv="))
        self.assertEqual(core.state_decode(enc), FX)
        self.assertEqual(core.state_decode("#" + enc), FX)
        raw = base64.urlsafe_b64decode(enc[4:] + "=" * (-len(enc[4:]) % 4)).decode("utf-8")
        self.assertEqual(raw, '{"acc":"P04637","color":"dms","confidenceFade":70,"focus":273,"isoform":null,"layers":["var"],'
                              '"mavedb":"urn:mavedb:00000068-b-1","nearby":5,"pocketQ":0.1,"query":"cv:2+",'
                              '"structure":{"id":"AF-P04637","source":"AlphaFold"},"v":1}')
        self.assertNotIn("=", enc[4:])
        self.assertEqual(core.state_url(FX), "https://www.uniprot.org/uniprotkb/P04637/entry#" + enc)
        sparse = {"acc": "P04637", "v": 1, "focus": 273, "color": "dms", "layers": ["var"], "query": "cv:2+",
                  "mavedb": "urn:mavedb:00000068-b-1"}
        self.assertEqual(core.state_encode(sparse), enc)
        # floats that are whole numbers serialise as ints (JS has no 5.0)
        self.assertEqual(core.state_encode(dict(FX, nearby=5.0, confidenceFade=70.0)), enc)

    def test_version(self):
        with self.assertRaises(core.UnsupportedStateVersion):
            core.state_decode(b64u({"v": 2, "acc": "P04637"}))
        with self.assertRaises(core.UnsupportedStateVersion):
            core.state_decode(b64u({"acc": "P04637"}))
        self.assertTrue(issubclass(core.UnsupportedStateVersion, ValueError))

    def test_page_check(self):
        self.assertEqual(core.state_check_page(FX, "P04637"), (True, ""))
        self.assertEqual(core.state_check_page(FX, "P04637-2"), (True, ""))
        self.assertEqual(core.state_check_page(FX, "P38398"), (False, "this link is for P04637"))

    def test_bad_keys_named(self):
        def bad(d, key):
            with self.assertRaises(ValueError) as cm:
                core.state_validate(d)
            self.assertIn(key, str(cm.exception), d)
        base = {"v": 1, "acc": "P04637"}
        bad({"v": 1, "acc": "not-an-acc"}, "acc")
        bad({"v": 1}, "acc")
        bad(dict(base, focus=0), "focus")
        bad(dict(base, focus=1.5), "focus")
        bad(dict(base, focus=10 ** 9), "focus")
        bad(dict(base, focus=True), "focus")
        bad(dict(base, nearby=99), "nearby")
        bad(dict(base, pocketQ=0.9), "pocketQ")
        bad(dict(base, confidenceFade=101), "confidenceFade")
        bad(dict(base, confidenceFade=True), "confidenceFade")
        bad(dict(base, mavedb="urn:mavedb:evil"), "mavedb")
        bad(dict(base, query="x" * 201), "query")
        bad(dict(base, query="a\x00b"), "query")
        bad(dict(base, query=5), "query")
        bad(dict(base, layers="var"), "layers")
        bad(dict(base, layers=["var"] * 40), "layers")
        bad(dict(base, structure={"source": "Mystery", "id": "x"}), "structure.source")
        bad(dict(base, structure={"source": "PDB", "id": "<img src=x>"}), "structure.id")
        bad(dict(base, structure={"source": "PDB", "id": "1TUP", "chains": ["A", "<b>"]}), "structure.chains")
        bad(dict(base, isoform="P38398-2"), "isoform")
        bad([1, 2], "state")
        with self.assertRaises(ValueError) as cm:
            core.state_decode("!!!notbase64")
        self.assertIn("payload", str(cm.exception))
        with self.assertRaises(ValueError) as cm:
            core.state_decode(base64.urlsafe_b64encode(b"x" * 9000).decode().rstrip("="))
        self.assertIn("payload", str(cm.exception))
        with self.assertRaises(ValueError):
            core.state_decode(base64.urlsafe_b64encode(b"{not json").decode())
        self.assertEqual(core.STATE_MAX_PAYLOAD, 8192)

    def test_valid_edges(self):
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "structure": {"source": "ProtVar-complex", "id": "PVC-1"}})["structure"]["source"], "ProtVar-complex")
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "isoform": "P04637-2"})["isoform"], "P04637-2")
        self.assertIs(core.state_validate({"v": 1, "acc": "P04637", "confidenceFade": False})["confidenceFade"], False)
        self.assertEqual(core.state_validate({"v": 1, "acc": "A0A024R161"})["acc"], "A0A024R161")

    def test_unknown_names_dropped(self):
        d = core.state_validate({"v": 1, "acc": "P04637", "layers": ["var", "bogus", "ptm", "var"], "color": "rainbow", "extra": {"a": 1}})
        self.assertEqual(d["layers"], ["ptm", "var"])
        self.assertEqual(d["color"], "default")
        self.assertNotIn("extra", d)
        self.assertEqual(core.STATE_LAYERS, ("ptm", "var", "site", "mutag", "dom", "lig", "prt", "kb"))
        self.assertEqual(core.STATE_SOURCES, ("AlphaFold", "PDB", "ProtVar-complex"))
        self.assertIn("clinvar", core.STATE_COLOURS)

    def test_rounding_ties_like_tofixed(self):
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "pocketQ": 0.03125})["pocketQ"], 0.0313)
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "nearby": 3.03125})["nearby"], 3.0313)
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "confidenceFade": 1.005})["confidenceFade"], 1.005)
        self.assertEqual(core.state_validate({"v": 1, "acc": "P04637", "confidenceFade": 2.5})["confidenceFade"], 2.5)

    def test_hostile_input_is_valueerror(self):
        deep = base64.urlsafe_b64encode(b"[" * 6000).decode().rstrip("=")
        with self.assertRaises(ValueError) as cm:
            core.state_decode(deep)
        self.assertIn("payload", str(cm.exception))
        big = base64.urlsafe_b64encode(('{"v":' + "9" * 400 + ',"acc":"P04637"}').encode()).decode().rstrip("=")
        with self.assertRaises(core.UnsupportedStateVersion) as cm:
            core.state_decode(big)
        self.assertEqual(str(cm.exception), "unsupported state version (invalid) (this build reads version 1)")
        for v, shown in ((2.5, "(invalid)"), ("x", "(missing)"), (2, "2")):
            with self.assertRaises(core.UnsupportedStateVersion) as cm:
                core.state_validate({"v": v, "acc": "P04637"})
            self.assertEqual(str(cm.exception), "unsupported state version %s (this build reads version 1)" % shown)
        p = os.path.join(tempfile.mkdtemp(), "deep.json")
        with open(p, "w") as fh:
            fh.write("[" * 6000)
        with self.assertRaises(ValueError):
            core.state_load_file(p)
        with self.assertRaises(ValueError) as cm:
            core.state_validate({"v": 1, "acc": "P04637", "mavedb": "urn:mavedb:" + "٠" * 7 + "١-a-1"})
        self.assertIn("mavedb", str(cm.exception))

    def test_file_roundtrip(self):
        p = os.path.join(tempfile.mkdtemp(), "s.json")
        core.state_save_file(p, FX)
        with open(p, encoding="utf-8") as fh:
            self.assertEqual(json.load(fh), FX)
        self.assertEqual(core.state_load_file(p), FX)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write('{"v": 1, "acc": "bad"}')
        with self.assertRaises(ValueError):
            core.state_load_file(p)


if __name__ == "__main__":
    unittest.main()
