"""VMD plugin: per-residue colour read-back for the sequence strip (::ufv::seq::colours) and the B-factor gradient
(scale method UFVBFACTOR = VMD's BWR scale repainted with core BFACTOR_RAMP through the backend op bfactor_ramp).

The real procs (plugins/vmd/ufv_seq.tcl, ufv_palette.tcl, parts of ufv_layers.tcl) run in Python's Tcl interpreter
(tkinter.Tcl, no display needed) with the VMD commands (colorinfo / color / atomselect / mol) and the backend stubbed.

Continuous colourings: VMD 2.0 picks the scale entry as trunc(float32((v - min) * float32((N-1) / (max - min)))),
clamped to 0..N-1 (verified headless against Tachyon scene exports, 406 random B-factors, two ranges: 0 mismatches;
rounding mismatched ~40 %). So B = 50 on 0..100 shows scale entry 511 = colour id 33 + 511 = 544.
"""
import os
import re
import unittest

from test_core_baseline import core, ROOT

VMD = os.path.join(ROOT, "plugins", "vmd")


def _read(name):
    with open(os.path.join(VMD, name), encoding="latin-1") as fh:
        return fh.read()


def _proc(src, name):
    m = re.search(r"^proc " + re.escape(name) + r" .*?^\}\n", src, re.S | re.M)
    assert m, name
    return m.group(0)


# colour table of the fake VMD: id -> "r g b" (floats as colorinfo prints them); unknown ids -> derived from the id
STUBS = r"""
namespace eval ::ufv {}; namespace eval ::ufv::st {}; namespace eval ::ufv::map {}; namespace eval ::ufv::cartoon {}
namespace eval ::ufv::palette {}
array set ::RGB {}
set ::LOG {}
proc colorinfo {what args} {
    switch -- $what {
        num { return 33 }
        max { return 1057 }
        rgb {
            set id [lindex $args 0]
            if {[info exists ::RGB($id)]} { return $::RGB($id) }
            # distinct per id, as VMD floats
            return [list [expr {($id % 256) / 255.0}] [expr {(($id / 256) % 256) / 255.0}] 0.5]
        }
        scale { if {[lindex $args 0] eq "method"} { return $::METHOD } }
    }
    error "colorinfo $what $args"
}
set ::METHOD RWB
proc color {what args} {
    lappend ::LOG [list color $what {*}$args]
    switch -- $what {
        scale { if {[lindex $args 0] eq "method"} { set ::METHOD [lindex $args 1] } }
        change { lassign $args _rgb id r g b; set ::RGB($id) [list $r $g $b] }
    }
}
# fake molecule: ::ATOMS = list of {chain resid insertion beta occupancy user}; selections are filtered by
# ::fake_match text atom (default: chain only)
set ::ATOMS {}
proc ::fake_match {text atom} {
    if {[regexp {chain '?([A-Za-z0-9]+)'?} $text -> ch] && [lindex $atom 0] ne $ch} { return 0 }
    if {[regexp {beta >= ([0-9.]+)} $text -> lo] && [lindex $atom 3] < $lo} { return 0 }
    if {[regexp {beta < ([0-9.]+)} $text -> hi] && [lindex $atom 3] >= $hi} { return 0 }
    return 1
}
set ::NSEL 0
proc atomselect {mol text} {
    set sel {}
    foreach a $::ATOMS { if {[::fake_match $text $a]} { lappend sel $a } }
    set name ::fakesel[incr ::NSEL]
    proc $name {cmd args} [format {
        set atoms {%s}
        switch -- $cmd {
            get {
                set keys [lindex $args 0]
                set idx [dict create chain 0 resid 1 insertion 2 beta 3 occupancy 4 user 5]
                set out {}
                foreach a $atoms {
                    if {[llength $keys] == 1} { lappend out [lindex $a [dict get $idx $keys]] } else {
                        set row {}
                        foreach k $keys { lappend row [lindex $a [dict get $idx $k]] }
                        lappend out $row
                    }
                }
                return $out
            }
            num { return [llength $atoms] }
            delete { rename [lindex [info level 0] 0] {} }
        }
    } [list {*}$sel]]
    return $name
}
set ::SMM {0.000000 100.000000}
proc mol {what args} {
    lappend ::LOG [list mol $what {*}$args]
    if {$what eq "scaleminmax" && [llength $args] == 2} { return $::SMM }
    return ""
}
proc ::ufv::emit {args} {}
"""


class _TclCase(unittest.TestCase):
    def setUp(self):
        try:
            import tkinter
            self.tcl = tkinter.Tcl()
        except Exception as e:  # no tkinter
            self.skipTest(f"Tcl unavailable: {e}")
        t = self.tcl
        t.eval(STUBS)
        layers = _read("ufv_layers.tcl")
        for name in ("::ufv::with_sel", "::ufv::st::init", "::ufv::st::get", "::ufv::st::put", "::ufv::st::remove",
                     "::ufv::map::chain_token"):
            t.eval(_proc(layers, name))
        t.eval("namespace eval ::ufv::map {}; namespace eval ::ufv::cartoon { variable style {NewCartoon} }")
        # identity numbering on chains A and B
        t.eval("proc ::ufv::map::r2u {mol ch resid} { if {$ch in {A B}} { return $resid }; return {} }")
        t.eval("proc ::ufv::cartoon::base_idx {mol} { return 0 }")

    def ev(self, s):
        return self.tcl.eval(s)

    def colours(self, chain, mol=0):
        return dict(_pairs(self.tcl.splitlist(self.ev(f"::ufv::seq::colours {mol} {chain}"))))

    def hex_of(self, cid):
        return self.ev(f"lassign [colorinfo rgb {cid}] r g b; format #%02x%02x%02x [expr {{round($r*255)}}] "
                       f"[expr {{round($g*255)}}] [expr {{round($b*255)}}]")


def _pairs(xs):
    it = iter(xs)
    return [(int(k), v) for k, v in zip(it, it)]


class TestSeqColours(_TclCase):
    def setUp(self):
        super().setUp()
        t = self.tcl
        t.eval("namespace eval ::ufv::palette { variable base_id 6 }")
        t.eval("proc ::ufv::palette::base {} { return 6 }")
        t.eval("proc ::ufv::palette::id {hex} { return [dict get {#e0e0e0 9 #123456 21} $hex] }")
        t.eval(_read("ufv_seq.tcl"))
        # chains A and B, residues 1-3, CA only; chain C unmapped; an insertion-code residue is skipped
        t.eval("set ::ATOMS {{A 1 {} 10 1 0} {A 2 {} 50 1 0} {A 3 {} 90 1 0} {A 3 A 70 1 0}"
               " {B 1 {} 0 1 0} {B 2 {} 100 1 0} {B 3 {} 120 1 0} {C 1 {} 5 1 0}}")
        # colour table: ids the reps use get recognisable values (as VMD floats)
        t.eval("set ::RGB(6) {0.75 0.75 0.75}; set ::RGB(17) {0.8352941274642944 0.3686274588108063 0.0}; "
               "set ::RGB(19) {0.0 0.4470588266849518 0.6980392336845398}; set ::RGB(9) {1.0 0.5 0.25}")

    def test_categorical_groups_are_read_per_chain(self):
        self.ev("::ufv::st::put 0 cartoon [dict create mode tiers kind categorical basehex {} "
                "groups {{17 {} {1 2}} {19 B {3}}}]")
        self.assertEqual(self.colours("A"), {1: "#d55e00", 2: "#d55e00", 3: "#bfbfbf"})
        self.assertEqual(self.colours("B"), {1: "#d55e00", 2: "#d55e00", 3: "#0072b2"})

    def test_categorical_base_uses_basehex_id(self):
        self.ev("::ufv::st::put 0 cartoon [dict create mode paedomains kind categorical basehex #e0e0e0 "
                "groups {{17 {} {2}}}]")
        self.assertEqual(self.colours("A"), {1: "#ff8040", 2: "#d55e00", 3: "#ff8040"})

    def test_colours_come_from_the_colour_table(self):
        # never a reimplemented palette: change the table, the read-back follows
        self.ev("::ufv::st::put 0 cartoon [dict create mode tiers kind categorical basehex {} groups {{17 {} {1}}}]")
        self.ev("set ::RGB(17) {0.0 1.0 0.0}")
        self.assertEqual(self.colours("A")[1], "#00ff00")

    def test_continuous_uses_scale_entry_of_vmd(self):
        self.ev("::ufv::st::put 0 cartoon [dict create mode bfactor kind continuous field Beta min 0 max 100]")
        a = self.colours("A")
        # trunc(float32((v-min) * float32(1023/(max-min)))): 10 -> 102, 50 -> 511, 90 -> 920
        self.assertEqual(a, {1: self.hex_of(33 + 102), 2: self.hex_of(544), 3: self.hex_of(33 + 920)})
        b = self.colours("B")
        # 100 -> 1022 (float32: 100 * 10.23f = 1022.99994), above max clamps to the last entry
        self.assertEqual(b, {1: self.hex_of(33), 2: self.hex_of(33 + 1022), 3: self.hex_of(1056)})
        # the range is the rep's current scaleminmax (auto ranges included), not the stored one
        self.assertIn(("mol", "scaleminmax", "0", "0"), [self.tcl.splitlist(x) for x in self.tcl.splitlist(self.ev("set ::LOG"))])

    def test_continuous_other_field_and_range(self):
        self.ev("set ::ATOMS {{A 1 {} 0 0.25 0} {A 2 {} 0 0.75 0}}; set ::SMM {0.000000 1.000000}")
        self.ev("::ufv::st::put 0 cartoon [dict create mode occ kind continuous field Occupancy min {} max {}]")
        # 0.25 * 1023 = 255.75 -> 255; 0.75 * 1023 = 767.25 -> 767
        self.assertEqual(self.colours("A"), {1: self.hex_of(33 + 255), 2: self.hex_of(33 + 767)})

    def test_scale_entry_zero_range(self):
        # VMD 2.0 (Tachyon export): min == max puts every value on the middle entry (n/2); min > max is refused by
        # `mol scaleminmax` (falls back to auto), so the queried range always has min <= max
        self.assertEqual(self.ev("list [::ufv::seq::scale_entry 0 50 50 1024] [::ufv::seq::scale_entry 120 50 50 1024]"), "512 512")

    def test_plain_and_unmapped(self):
        self.assertEqual(self.colours("A"), {1: "#bfbfbf", 2: "#bfbfbf", 3: "#bfbfbf"})
        self.assertEqual(self.colours("C"), {})

    def test_selection_groups(self):
        # pLDDT / chimera-style colourings store {colourid seltext} groups: read back through the same selections
        self.ev("::ufv::st::put 0 cartoon [dict create mode plddt kind categorical basehex {} "
                "selgroups {{17 {protein and beta >= 90}} {19 {protein and beta >= 50 and beta < 90}}}]")
        self.assertEqual(self.colours("A"), {1: "#bfbfbf", 2: "#0072b2", 3: "#d55e00"})


class TestCartoonStoresGroups(_TclCase):
    def setUp(self):
        super().setUp()
        t = self.tcl
        t.eval("namespace eval ::ufv::layers {}")
        t.eval("proc ::ufv::layers::batch {script} { uplevel 1 $script }")
        t.eval("proc ::ufv::layers::define {args} {}")
        t.eval("proc ::ufv::layers::exists {mol name} { return 1 }")
        t.eval("proc ::ufv::layers::show {args} {}")
        t.eval("proc ::ufv::cartoon::_hide_modes {args} {}")
        t.eval("proc ::ufv::palette::scale_release {mol} {}")
        t.eval("proc ::ufv::palette::base {} { return 6 }")
        t.eval("proc ::ufv::palette::id {hex} { return [dict get {#d55e00 17 #0072b2 19 #aaaaaa 17} $hex] }")
        t.eval("proc ::ufv::palette::group {hexgroups} { set out [dict create]; "
               "dict for {hex pos} $hexgroups { dict lappend out [::ufv::palette::id $hex] {*}$pos }; return $out }")
        t.eval("proc ::ufv::map::sel {mol positions args} { return \"resid $positions\" }")
        layers = _read("ufv_layers.tcl")
        for name in ("::ufv::cartoon::categorical", "::ufv::cartoon::reshow"):
            t.eval(_proc(layers, name))

    def test_categorical_stores_chain_aware_groups(self):
        self.ev("::ufv::cartoon::categorical 0 hotspots {#d55e00 {1 2} #0072b2 {3} #aaaaaa {4}}")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 cartoon] groups"), "{17 {} {1 2 4}} {19 {} 3}")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 {modes hotspots}] groups"), "{17 {} {1 2 4}} {19 {} 3}")

    def test_reshow_restores_groups(self):
        self.ev("::ufv::cartoon::categorical 0 hotspots {#d55e00 {1 2}}")
        self.ev("::ufv::st::put 0 cartoon [dict create mode none kind none]")
        self.assertEqual(self.ev("::ufv::cartoon::reshow 0 hotspots"), "1")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 cartoon] groups"), "{17 {} {1 2}}")

    def test_selection_based_modes_store_selgroups(self):
        feats = _read("ufv_features.tcl")
        self.tcl.eval("namespace eval ::ufv::feat {}")
        self.tcl.eval(_proc(feats, "::ufv::feat::cartoon_sel"))
        self.ev("::ufv::feat::cartoon_sel 0 chimera {{17 {chain A and resid 5}} {19 {chain B}}}")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 cartoon] selgroups"),
                         "{17 {chain A and resid 5}} {19 {chain B}}")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 {modes chimera}] selgroups"),
                         "{17 {chain A and resid 5}} {19 {chain B}}")
        cmds = _read("ufv_commands.tcl")
        body = _proc(cmds, "ufv_plddt")
        self.assertIn("selgroups $groups", body)


class TestBfactorScale(_TclCase):
    def setUp(self):
        super().setUp()
        t = self.tcl
        t.eval(_read("ufv_palette.tcl"))
        t.eval("set ::CALLS {}")
        t.eval("namespace eval ::ufv::backend {}")
        t.eval("proc ::ufv::backend::call {op {a {}} {timeout {}}} { lappend ::CALLS [list $op $a]; "
               "if {$op ne {bfactor_ramp}} { error $op }; set n [dict get $a n]; set out {}; "
               "for {set i 0} {$i < $n} {incr i} { lappend out [format #%02x%02x%02x [expr {$i % 256}] 0 [expr {$i / 256}]] }; "
               "return $out }")

    def log(self):
        return [self.tcl.splitlist(x) for x in self.tcl.splitlist(self.ev("set ::LOG"))]

    def test_acquire_paints_the_ramp_and_release_restores(self):
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        log = self.log()
        self.assertEqual(log[0], ("color", "scale", "method", "BWR"))
        changes = [x for x in log if x[1] == "change"]
        self.assertEqual(len(changes), 1024)
        self.assertEqual(changes[0][:3], ("color", "change", "rgb"))
        self.assertEqual(int(changes[0][3]), 33)
        self.assertEqual(int(changes[-1][3]), 1056)
        self.assertEqual(self.hex_of(33 + 300), "#2c0001")      # 300 = 0x12c -> r 0x2c, b 1
        self.assertEqual(self.ev("set ::CALLS"), "{bfactor_ramp {n 1024}}")
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_release 0")
        self.assertEqual(self.log(), [("color", "scale", "method", "RWB")])
        self.assertEqual(self.ev("set ::METHOD"), "RWB")

    def test_ramp_is_fetched_once(self):
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.ev("::ufv::palette::scale_release 0")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.assertEqual(len(self.tcl.splitlist(self.ev("set ::CALLS"))), 1)

    def test_user_bwr_is_regenerated_on_release(self):
        # the user's own method is BWR (the borrowed base): releasing must regenerate it (VMD does not regenerate
        # the scale when the method is set to the current one), by switching away and back
        self.ev("set ::METHOD BWR")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.assertNotIn(("color", "scale", "method", "BWR"), self.log())
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_release 0")
        self.assertEqual(self.log(), [("color", "scale", "method", "RWB"), ("color", "scale", "method", "BWR")])

    def test_switch_between_bwr_and_ufvbfactor(self):
        self.ev("::ufv::palette::scale_acquire 1 BWR")          # e.g. a trajectory colouring
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")   # same VMD method: painted over
        self.assertEqual(len([x for x in self.log() if x[1] == "change"]), 1024)
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_acquire 1 BWR")          # back to plain BWR: regenerated
        self.assertEqual(self.log(), [("color", "scale", "method", "RWB"), ("color", "scale", "method", "BWR")])
        self.ev("::ufv::palette::scale_release 0")
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_release 1")
        self.assertEqual(self.log(), [("color", "scale", "method", "RWB")])

    def test_painting_keeps_every_reps_range(self):
        # VMD 2.0 (measured): `color change rgb` on a scale id resets the range of the scale-coloured reps to their data
        # range (auto); painting must put every rep's range back, e.g. a trajectory colouring's fixed -1..1
        t = self.tcl
        t.eval("proc molinfo {what args} { if {$what eq {list}} { return {0 1} }; return 2 }")
        t.eval("array set ::R {0,0 {0.000000 100.000000} 0,1 {28.1 87.9} 1,0 {-1.000000 1.000000} 1,1 {0 0}}")
        t.eval("proc mol {what args} { lappend ::LOG [list mol $what {*}$args]; if {$what eq {scaleminmax}} { "
               "lassign $args m r a b; if {[llength $args] == 2} { return $::R($m,$r) }; set ::R($m,$r) [list $a $b] }; return {} }")
        # every scale-id change resets ranges (as VMD does)
        t.eval("rename color _color; proc color {what args} { _color $what {*}$args; "
               "if {$what eq {change} && [lindex $args 1] >= 33} { foreach k [array names ::R] { set ::R($k) {5 6} } } }")
        self.ev("::ufv::palette::scale_acquire 1 BWR")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.assertEqual(self.ev("set ::R(0,0)"), "0.000000 100.000000")
        self.assertEqual(self.ev("set ::R(1,0)"), "-1.000000 1.000000")
        self.assertEqual(self.ev("set ::R(0,1)"), "28.1 87.9")

    def _fail_backend(self):
        self.tcl.eval("proc ::ufv::backend::call {op {a {}} {timeout {}}} { lappend ::CALLS $op; error {backend unavailable} }")
        self.tcl.eval("set ::STATUS {}; proc ::ufv::status {msg} { lappend ::STATUS $msg }")

    def test_backend_failure_falls_back_to_bwr_and_restores(self):
        # review fix: the ramp is fetched BEFORE the method is touched; without a backend the colouring borrows plain
        # BWR (status message), and release still gives the user's method back
        self._fail_backend()
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.assertEqual(self.log(), [("color", "scale", "method", "BWR")])
        self.assertEqual(self.ev("set ::ufv::palette::SC(users)"), "0")
        self.assertEqual(self.ev("set ::ufv::palette::SC(saved)"), "RWB")
        self.assertIn("backend unavailable", self.ev("set ::STATUS"))
        self.ev("::ufv::palette::scale_release 0")
        self.assertEqual(self.ev("set ::METHOD"), "RWB")
        self.assertEqual(self.ev("list $::ufv::palette::SC(users) $::ufv::palette::SC(saved) $::ufv::palette::SC(ours)"),
                         "{} {} {}")

    def test_backend_failure_ufv_bfactor_still_colours(self):
        self._fail_backend()
        t = self.tcl
        t.eval("namespace eval ::ufv::layers {}; proc ::ufv::layers::batch {script} { uplevel 1 $script }")
        t.eval("proc ::ufv::cartoon::_hide_modes {args} {}; proc ::ufv::resolve {m} { return 0 }")
        layers, cmds = _read("ufv_layers.tcl"), _read("ufv_commands.tcl")
        t.eval("namespace eval ::ufv::cartoon { variable fields {Beta Occupancy User User2 User3 User4} }")
        t.eval(_proc(layers, "::ufv::cartoon::continuous"))
        t.eval(_proc(cmds, "ufv_bfactor"))
        self.ev("set ::LOG {}")
        self.ev("ufv_bfactor 0")
        log = self.log()
        self.assertIn(("mol", "modcolor", "0", "0", "Beta"), log)
        self.assertIn(("mol", "scaleminmax", "0", "0", "0", "100"), log)
        self.assertEqual(self.ev("set ::METHOD"), "BWR")
        self.assertEqual(self.ev("dict get [::ufv::st::get 0 cartoon] kind"), "continuous")

    def test_user_change_while_borrowed_wins(self):
        self.ev("::ufv::palette::scale_acquire 0 UFVBFACTOR")
        self.ev("set ::METHOD viridis")                        # the user picks a method meanwhile
        self.ev("set ::LOG {}")
        self.ev("::ufv::palette::scale_release 0")
        self.assertEqual(self.log(), [])


class TestBfactorRampOp(unittest.TestCase):
    def test_op_returns_the_scale_colours(self):
        out = core._SERVE_OPS["bfactor_ramp"]({})
        self.assertEqual(len(out), 1024)
        self.assertEqual(out[0], "#313695")
        self.assertEqual(out[-1], "#d73027")
        self.assertEqual(out[511], "#%02x%02x%02x" % tuple(core.ramp_rgb(core.BFACTOR_RAMP, 511 / 1023)))
        self.assertTrue(all(re.match(r"^#[0-9a-f]{6}$", h) for h in out))

    def test_op_size(self):
        out = core._SERVE_OPS["bfactor_ramp"]({"n": "256"})
        self.assertEqual(len(out), 256)
        self.assertEqual((out[0], out[-1]), ("#313695", "#d73027"))


class TestSources(unittest.TestCase):
    def test_ufv_bfactor_uses_the_ramp(self):
        body = _proc(_read("ufv_commands.tcl"), "ufv_bfactor")
        self.assertIn("::ufv::cartoon::continuous $mol bfactor Beta 0 100 UFVBFACTOR", body)

    def test_loader_sources_ufv_seq(self):
        src = _read("ufv_vmd.tcl")
        mods = re.search(r"variable modules \{([^}]*)\}", src).group(1).split()
        self.assertIn("ufv_seq", mods)
        self.assertLess(mods.index("ufv_layers"), mods.index("ufv_seq"))
        self.assertLess(mods.index("ufv_seq"), mods.index("ufv_gui"))

    def test_ascii(self):
        for name in ("ufv_seq.tcl", "ufv_palette.tcl", "ufv_layers.tcl", "ufv_commands.tcl", "ufv_features.tcl"):
            with open(os.path.join(VMD, name), "rb") as fh:
                data = fh.read()
            self.assertTrue(all(b < 128 for b in data), name)


if __name__ == "__main__":
    unittest.main()
