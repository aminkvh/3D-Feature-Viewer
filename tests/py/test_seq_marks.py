"""Sequence-strip shared rules (core seq_marks / seq_text_colour; mirror of data.js; tests/js/seq-marks.test.js)."""
import unittest

from test_core_baseline import core

KEYS = {"missing", "ptm", "variant", "shown", "nearby", "selected", "faded"}


def on(d):
    return {k for k, v in d.items() if v}


class TestSeqMarks(unittest.TestCase):
    def test_marks(self):
        m = core.seq_marks(5, [1, 2, 3], [2], [3], [1], [5], 3, [2])
        self.assertEqual(len(m), 5)
        for d in m:
            self.assertEqual(set(d), KEYS)
        self.assertEqual([on(d) for d in m], [{"shown"}, {"ptm", "faded"}, {"variant", "selected"}, {"missing"}, {"missing", "nearby"}])

    def test_nothing_missing(self):
        for m in (core.seq_marks(3, None, [], [], [], [], None, []), core.seq_marks(3, [1], [], [], [], [], None, [], whole=True)):
            self.assertEqual(len(m), 3)
            self.assertFalse(any(d["missing"] for d in m))

    def test_out_of_range_ignored(self):
        m = core.seq_marks(2, [1], [0, 9], [-1], [3], [99], 7, [5])
        self.assertEqual([on(d) for d in m], [set(), {"missing"}])
        self.assertEqual(core.seq_marks(0, [1], [1], [1], [1], [1], 1, [1]), [])

    def test_text_colour(self):
        self.assertEqual(core.seq_text_colour("#0053d6"), "#ffffff")
        self.assertEqual(core.seq_text_colour("#ffdb13"), "#111827")
        self.assertEqual(core.seq_text_colour("rgb(49,54,149)"), "#ffffff")
        self.assertEqual(core.seq_text_colour("rgb(247,247,247)"), "#111827")
        self.assertEqual(core.seq_text_colour("#FFDB13"), "#111827")
        self.assertEqual(core.seq_text_colour("rgb( 49 , 54 , 149 )"), "#ffffff")

    def test_tables(self):
        self.assertEqual(core.ramp_rgb(core.BFACTOR_RAMP, 0.5), [247, 247, 247])
        self.assertEqual(core.BFACTOR_MAX, 100)
        self.assertEqual(core.SEQ_MARK_COLOURS, {"variant": "#ef5350", "ptm": "#ffab40", "nearby": "#7b1fa2", "missing_bg": "#eceff1", "missing_fg": "#b0bec5"})


if __name__ == "__main__":
    unittest.main()
