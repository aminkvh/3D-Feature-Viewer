# =============================================================================================
# ufv_seq.tcl - sequence strip for the VMD plugin: what colour each residue shows in 3D right now, and the
# panel's Sequence section (a canvas strip of letters; ufv_gui.tcl packs it below Structures).
# OWNER: features.
#
#   ::ufv::seq::colours mol chain  -> dict UniProt position -> #rrggbb (residues of `chain` with a position, CA order)
#   ::ufv::seq::model mol          -> list of tracks {chain letters}, letter = {aa pos bg fg marks}
#                                     (marks from: missing ptm variant shown nearby sel faded)
#   ::ufv::seq::build parent       -> frame (canvas + scrollbar, fixed height = 4 letter rows)
#   ::ufv::seq::redraw mol         -> rebuild the model and draw it (no-op when the panel is closed)
#   ::ufv::seq::pos_at x y         -> {chain pos} of the clickable letter at canvas x y, or ""
#
# The colours are READ from VMD's colour table (`colorinfo rgb <id>`) for the colour ids / scale entries the cartoon
# reps use - never recomputed from a palette or ramp - so they are the colours on screen (VMD maps every requested hex
# to the nearest of its colour ids, ufv_palette.tcl):
#   categorical modes  the colour id of the residue's group ({cartoon groups} {{id chain-or-"" positions} ..}, or
#                      {cartoon selgroups} {{id seltext} ..} for selection-based modes such as pLDDT / chimera);
#                      residues in no group: the base rep's id (basehex -> id, else the neutral base id)
#   continuous modes   the scale entry VMD picks for the residue's CA field value v on the base rep's current
#                      `mol scaleminmax` range: trunc(float32((v - min) * float32((N-1) / (max - min)))), clamped to
#                      0..N-1 (min == max: entry N/2), colour id [colorinfo num] + entry (N = scale size, 1024).
#                      Measured on VMD 2.0 (Tachyon scene export, 406 random B-factors on two ranges: exact;
#                      rounding instead mismatched ~40 %).
#   no colouring       the base id
# =============================================================================================

namespace eval ::ufv::seq {}

# float -> the nearest float32 (VMD stores and scales field values in single precision)
proc ::ufv::seq::_f32 {x} {
    binary scan [binary format f $x] f y
    return $y
}

# Scale entry (0..n-1) VMD uses for value v on the range min..max.
proc ::ufv::seq::scale_entry {v min max n} {
    set v [_f32 $v]; set min [_f32 $min]; set max [_f32 $max]
    set range [_f32 [expr {$max - $min}]]
    if {$range <= 0} { return [expr {$n / 2}] }          ;# VMD: min == max -> the middle entry (min > max is refused)
    set fac [_f32 [expr {($n - 1) / $range}]]
    set p [_f32 [expr {[_f32 [expr {$v - $min}]] * $fac}]]
    if {$p <= 0} { return 0 }
    set i [expr {int($p)}]
    return [expr {$i > $n - 1 ? $n - 1 : $i}]
}

# colour id -> #rrggbb from VMD's colour table (memoised in the caller's array `memo`)
proc ::ufv::seq::_hex {memoName id} {
    upvar 1 $memoName memo
    if {![info exists memo($id)]} {
        lassign [colorinfo rgb $id] r g b
        set memo($id) [format "#%02x%02x%02x" [expr {round($r * 255)}] [expr {round($g * 255)}] [expr {round($b * 255)}]]
    }
    return $memo($id)
}

# CA residues of a chain: list of {resid value} (insertion-code residues and repeats skipped; value "" without field)
proc ::ufv::seq::_residues {mol chain {field ""} {within ""}} {
    set text "protein and name CA and chain [::ufv::map::chain_token $chain]"
    if {$within ne ""} { set text "($within) and $text" }
    set keys [expr {$field eq "" ? {resid insertion} : [list resid insertion $field]}]
    set out {}
    ::ufv::with_sel s $mol $text {
        set seen [dict create]
        foreach row [$s get $keys] {
            lassign $row ri ins v
            if {[string trim $ins] ne "" || [dict exists $seen $ri]} continue
            dict set seen $ri 1
            lappend out [list $ri $v]
        }
    }
    return $out
}

proc ::ufv::seq::colours {mol chain} {
    set st [::ufv::st::get $mol cartoon [dict create mode none]]
    set kind [expr {[dict exists $st kind] ? [dict get $st kind] : "none"}]
    set base [::ufv::palette::base]
    if {$kind eq "categorical" && [dict exists $st basehex] && [dict get $st basehex] ne ""} {
        set base [::ufv::palette::id [dict get $st basehex]]
    }
    array set memo {}
    set out [dict create]
    if {$kind eq "continuous"} {
        set field [string tolower [dict get $st field]]
        lassign [mol scaleminmax $mol [::ufv::cartoon::base_idx $mol]] min max
        set first [colorinfo num]
        set n [expr {[colorinfo max] - $first}]
        foreach r [_residues $mol $chain $field] {
            lassign $r ri v
            set pos [::ufv::map::r2u $mol $chain $ri]
            if {$pos eq ""} continue
            dict set out $pos [_hex memo [expr {$first + [scale_entry $v $min $max $n]}]]
        }
        return $out
    }
    # categorical: residue -> colour id (first group wins)
    set idof [dict create]
    if {$kind eq "categorical"} {
        foreach g [expr {[dict exists $st groups] ? [dict get $st groups] : {}}] {
            lassign $g cid ch positions
            if {$ch ne "" && $ch ne $chain} continue
            foreach p $positions { if {![dict exists $idof p:$p]} { dict set idof p:$p $cid } }
        }
        foreach g [expr {[dict exists $st selgroups] ? [dict get $st selgroups] : {}}] {
            lassign $g cid text
            foreach r [_residues $mol $chain "" $text] {
                set ri [lindex $r 0]
                if {![dict exists $idof r:$ri]} { dict set idof r:$ri $cid }
            }
        }
    }
    foreach r [_residues $mol $chain] {
        set ri [lindex $r 0]
        set pos [::ufv::map::r2u $mol $chain $ri]
        if {$pos eq ""} continue
        if {[dict exists $idof p:$pos]} {
            set cid [dict get $idof p:$pos]
        } elseif {[dict exists $idof r:$ri]} {
            set cid [dict get $idof r:$ri]
        } else {
            set cid $base
        }
        dict set out $pos [_hex memo $cid]
    }
    return $out
}

# =============================================================================================
# The strip (Sequence section of the panel)
# A canvas (Tk 8.6 text tags cannot draw a coloured bar above AND below one letter) that draws ONLY the rows in view
# (titin: 34,350 letters), redrawn on scroll / resize. Cell = background rect (the residue's 3D colour) + letter
# (contrast colour from the backend) + variant bar (top) / PTM bar (bottom) + outline: selected = thick dark box,
# nearby = purple, shown in 3D = dark box + bold letter; faded (low confidence) = letter 55 % toward the cell colour;
# not in the structure = pale grey, not clickable. One track per mapped chain (a "Chain X" label row when > 1).
# Click on a letter = the only camera move: zoom_residue pos mol chain (no structure: show_residue).
# The canvas height is fixed (4 letter rows): a redraw never changes the panel's size.
# =============================================================================================
namespace eval ::ufv::seq {
    variable S
    if {![info exists S]} { array set S {} }
    variable events {cartoon layers annot focus report mapped loaded fetched tiers traj confidence}
    # events after which the colours the reps show may differ: the per-molecule colour cache is dropped
    variable recolour {cartoon layers mapped loaded tiers traj}
    variable markbits {missing 1 ptm 2 variant 4 shown 8 nearby 16 sel 32 faded 64}
}

# Monospace fonts sized like the panel's ufvNorm (explicit: VMD's app-wide *font option would win otherwise).
proc ::ufv::seq::_fonts {} {
    set sz 9
    if {"ufvNorm" in [font names]} { set sz [font configure ufvNorm -size] }
    set fams [font families]
    set fam [font actual TkFixedFont -family]
    foreach f {Consolas {Courier New} {DejaVu Sans Mono} Menlo Courier} { if {$f in $fams} { set fam $f; break } }
    foreach {n w} {ufvMono normal ufvMonoB bold} {
        if {$n in [font names]} { font configure $n -family $fam -size $sz -weight $w } else { font create $n -family $fam -size $sz -weight $w }
    }
}

# Cell geometry from the font (scales with the display): cw x ch cells, rh = row pitch, bar = mark bar height.
proc ::ufv::seq::_metrics {} {
    variable S
    set k [expr {[tk scaling] / 1.3333}]
    set S(px) [expr {max(1, int(round($k)))}]
    set S(bar) [expr {max(2, int(round(2 * $k)))}]
    set S(gap) $S(px)
    set S(pad) [expr {2 * $S(px)}]
    set S(cw) [expr {[font measure ufvMonoB W] + 2 * $S(px) + 2 + $S(gap)}]
    set S(ch) [expr {[font metrics ufvMono -linespace] + 2 * $S(bar) + 2}]
    set S(rh) [expr {$S(ch) + $S(gap)}]
}

proc ::ufv::seq::build {parent} {
    variable S; variable events
    _fonts
    _metrics
    set f [frame $parent.seq -bd 0 -highlightthickness 0]
    set c [canvas $f.c -height [expr {4 * $S(rh)}] -width 200 -bg white -highlightthickness 0 -bd 0 \
        -yscrollincrement $S(rh) -yscrollcommand ::ufv::seq::_yscroll]
    ttk::scrollbar $f.sb -orient vertical -command [list $c yview]
    pack $f.sb -side right -fill y
    pack $c -side left -fill x -expand 1
    array set S [list c $c sb $f.sb tracks {} rows {} trow {} cols 1 w 0 drawn "" mol "" sel "" lastsel "" mc {} click {}]
    $c bind hit <Button-1> {::ufv::seq::click [%W canvasx %x] [%W canvasy %y]}
    $c bind hit <Enter> {%W configure -cursor hand2}
    $c bind hit <Leave> {%W configure -cursor {}}
    bind $c <Configure> ::ufv::seq::_resized
    bind $c <MouseWheel> {::ufv::seq::_wheel %W %D; break}
    if {[tk windowingsystem] eq "x11"} {
        bind $c <Button-4> {::ufv::seq::_wheel %W 120; break}
        bind $c <Button-5> {::ufv::seq::_wheel %W -120; break}
    }
    bind $c <Destroy> ::ufv::seq::_destroyed
    foreach ev $events { ::ufv::hook add $ev [list ::ufv::seq::_on_event $ev] }
    return $f
}

proc ::ufv::seq::_alive {} {
    variable S
    return [expr {[info exists S(c)] && [llength [info commands winfo]] && [winfo exists $S(c)]}]
}
proc ::ufv::seq::_destroyed {} {
    variable S; variable events
    foreach ev $events { catch { ::ufv::hook remove $ev [list ::ufv::seq::_on_event $ev] } }
    foreach k {pending scrollpending resizepending} { if {[info exists S($k)]} { catch { after cancel $S($k) } } }
    array unset S
}
proc ::ufv::seq::_on_event {ev args} {
    variable recolour
    if {$ev in $recolour} { forget_colours }
    redraw_later
}
# Colour read-back cache (mol,chain -> dict): a focus / report / annotation event redraws without re-reading VMD.
proc ::ufv::seq::forget_colours {} {
    variable S
    array unset S col,*
}
proc ::ufv::seq::_colours {mol ch} {
    variable S
    if {![info exists S(col,$mol,$ch)]} {
        if {[catch { colours $mol $ch } d]} { return [dict create] }
        set S(col,$mol,$ch) $d
    }
    return $S(col,$mol,$ch)
}

# Coalesced redraw of the active molecule's strip (events, active molecule change).
proc ::ufv::seq::redraw_later {} {
    variable S
    if {![_alive] || [info exists S(pending)]} return
    set S(pending) [after idle ::ufv::seq::_redraw_now]
}
proc ::ufv::seq::_redraw_now {} {
    variable S
    unset -nocomplain S(pending)
    if {[_alive]} { redraw [::ufv::gui::amol] }
}

proc ::ufv::seq::redraw {mol} {
    variable S
    if {![_alive]} return
    if {[catch { model $mol } tracks]} {
        puts "\[UFV\] sequence strip: $tracks"
        return
    }
    set S(mol) $mol
    set S(tracks) $tracks
    set n [expr {[llength $tracks] ? [llength [lindex $tracks 0 1]] : 0}]
    set nt [llength $tracks]
    catch { ::ufv::gui::summary sequence [expr {$n ? "$n aa[expr {$nt > 1 ? " \u00b7 $nt chains" : ""}]" : ""}] }
    _layout
    _show_sel
    _draw 1
}

# letter colour of a faded residue: 55 % of the way from the text colour toward the cell colour
proc ::ufv::seq::_blend {fg bg {t 0.55}} {
    scan $fg "#%2x%2x%2x" r1 g1 b1
    scan $bg "#%2x%2x%2x" r2 g2 b2
    return [format "#%02x%02x%02x" [expr {round($r1 + ($r2 - $r1) * $t)}] [expr {round($g1 + ($g2 - $g1) * $t)}] \
        [expr {round($b1 + ($b2 - $b1) * $t)}]]
}

# integers -> "1-5+9+12-14" (the seq_marks op's position text)
proc ::ufv::seq::_ranges {ints} {
    set out {}
    set a ""; set b ""
    foreach i [lsort -integer -unique $ints] {
        if {$a ne "" && $i == $b + 1} { set b $i; continue }
        if {$a ne ""} { lappend out [expr {$a == $b ? $a : "$a-$b"}] }
        set a $i; set b $i
    }
    if {$a ne ""} { lappend out [expr {$a == $b ? $a : "$a-$b"}] }
    return [join $out +]
}
proc ::ufv::seq::_positions {items} {
    set out {}
    foreach x $items {
        if {[dict exists $x pos] && [string is integer -strict [dict get $x pos]]} { lappend out [dict get $x pos] }
    }
    return $out
}

proc ::ufv::seq::model {mol} {
    variable S; variable markbits
    set S(sel) ""; set S(selchain) ""
    set uid [::ufv::gui::uid_of $mol]
    if {$uid eq "" || ![info exists ::ufv::ann($uid)] || ![dict exists $::ufv::ann($uid) sequence]} { return {} }
    set a $::ufv::ann($uid)
    set seq [dict get $a sequence]
    set n [string length $seq]
    if {!$n} { return {} }
    set has [expr {$mol ne "" && [::ufv::st::has $mol]}]
    set chains {}
    if {$has && [catch { ::ufv::map::chains $mol } chains]} { set chains {} }
    # selected residue + its neighbourhood: the molecule's focus, else the residue in the report
    set sel ""; set near {}
    if {$has} {
        set f [::ufv::st::get $mol focus ""]
        if {$f ne ""} {
            if {[dict exists $f kind] && [dict get $f kind] eq "residue" && [dict exists $f pos]} { set sel [dict get $f pos] }
            if {[dict exists $f near]} { set near [dict get $f near] }
        }
    }
    if {$sel eq "" && [info exists ::ufv::gui::S(curpos)] && [string is integer -strict $::ufv::gui::S(curpos)]
            && (![info exists ::ufv::gui::S(curlig)] || $::ufv::gui::S(curlig) eq "")
            && (![info exists ::ufv::gui::S(curmol)] || [::ufv::gui::uid_of $::ufv::gui::S(curmol)] eq $uid)} {
        set sel $::ufv::gui::S(curpos)
    }
    set shown {}; set faded {}
    if {$has} {
        catch { set shown [::ufv::displayed_positions $mol] }
        catch { set faded [dict keys [::ufv::conf::faded $mol]] }
    }
    # per track: chain + its colours (pos -> hex); no mapped structure: one track, every letter in the base colour
    array set memo {}
    set base [_hex memo [::ufv::palette::base]]
    set names {}; set cols {}; set covs {}
    array set bgset [list $base 1]
    foreach ch $chains {
        set d [_colours $mol $ch]
        lappend names $ch; lappend cols $d
        lappend covs [_ranges [dict keys $d]]
        foreach v [dict values $d] { set bgset($v) 1 }
    }
    set whole [expr {![llength $names]}]
    if {$whole} { set names [list ""]; set cols [list ""]; set covs [list "*"] }
    set r [::ufv::backend::call seq_marks [dict create n $n \
        tracks [::ufv::json::raw [::ufv::json::arr $covs]] \
        ptm [_ranges [_positions [expr {[dict exists $a ptms] ? [dict get $a ptms] : {}}]]] \
        variant [_ranges [_positions [expr {[dict exists $a variants] ? [dict get $a variants] : {}}]]] \
        shown [_ranges $shown] nearby [_ranges $near] selected $sel faded [_ranges $faded] \
        bgs [::ufv::json::raw [::ufv::json::arr [array names bgset]]]]]
    set S(mc) [dict get $r colours]
    array set fgof [dict get $r fg]
    set mbg [dict get $S(mc) missing_bg]; set mfg [dict get $S(mc) missing_fg]
    set chars [split $seq ""]
    # a selection made by a click on one chain's letter: sel / nearby marks on that chain's track only
    set only ""
    if {$sel ne "" && [info exists S(click)] && [llength $S(click)] == 3} {
        lassign $S(click) cm cch cpos
        if {$cm eq $mol && $cpos == $sel && $cch in $names} { set only $cch }
    }
    array set mk {}
    array set fade {}
    set tracks {}
    foreach name $names col $cols fl [dict get $r flags] {
        set letters {}
        set p 0
        set strip [expr {$only ne "" && $name ne $only}]
        foreach aa $chars bits $fl {
            incr p
            if {$strip} { set bits [expr {$bits & ~48}] }
            if {![info exists mk($bits)]} {
                set mk($bits) {}
                foreach {m b} $markbits { if {$bits & $b} { lappend mk($bits) $m } }
            }
            if {$bits & 1} { lappend letters [list $aa $p $mbg $mfg $mk($bits)]; continue }
            set bg [expr {$whole ? $base : [dict get $col $p]}]
            set fg $fgof($bg)
            if {$bits & 64} {
                if {![info exists fade($fg$bg)]} { set fade($fg$bg) [_blend $fg $bg] }
                set fg $fade($fg$bg)
            }
            lappend letters [list $aa $p $bg $fg $mk($bits)]
        }
        lappend tracks [list $name $letters]
    }
    set S(sel) $sel
    set S(selchain) $only
    return $tracks
}

# Rows of the current model at the canvas width: {label track 0} | {aa track firstLetterIndex}; scrollregion.
proc ::ufv::seq::_layout {} {
    variable S
    set c $S(c)
    set w [winfo width $c]
    if {$w <= 1} { set w [winfo reqwidth $c] }
    set S(w) $w
    set S(cols) [expr {max(1, ($w - 2 * $S(pad)) / $S(cw))}]
    set rows {}; set trow {}
    set multi [expr {[llength $S(tracks)] > 1}]
    set ti 0
    foreach tr $S(tracks) {
        if {$multi} { lappend rows [list label $ti 0] }
        lappend trow [llength $rows]
        set nl [llength [lindex $tr 1]]
        for {set i 0} {$i < $nl} {incr i $S(cols)} { lappend rows [list aa $ti $i] }
        incr ti
    }
    set S(rows) $rows; set S(trow) $trow
    $c configure -scrollregion [list 0 0 $w [expr {max(1, [llength $rows]) * $S(rh)}]]
}

# A newly selected residue is scrolled into view (only when the selection changed, and only when no copy of it is in
# view): the clicked chain's copy first (a click never scrolls its own letter away), else the first chain's.
proc ::ufv::seq::_show_sel {} {
    variable S
    if {$S(sel) eq "" || $S(sel) eq $S(lastsel)} { set S(lastsel) $S(sel); return }
    set S(lastsel) $S(sel)
    set c $S(c)
    set h [winfo height $c]; if {$h <= 1} { set h [$c cget -height] }
    set top [$c canvasy 0]
    set rows {}
    set ti 0
    foreach tr $S(tracks) {
        set L [lindex $tr 1 [expr {$S(sel) - 1}]]
        if {$L ne "" && "missing" ni [lindex $L 4]} {
            set row [expr {[lindex $S(trow) $ti] + ($S(sel) - 1) / $S(cols)}]
            set y [expr {$row * $S(rh)}]
            if {$y >= $top && $y + $S(rh) <= $top + $h} return
            if {[info exists S(selchain)] && [lindex $tr 0] eq $S(selchain)} { set rows [linsert $rows 0 $row] } else { lappend rows $row }
        }
        incr ti
    }
    if {![llength $rows]} return
    set y [expr {[lindex $rows 0] * $S(rh)}]
    $c yview moveto [expr {double(max(0, $y - $S(rh))) / (max(1, [llength $S(rows)]) * $S(rh))}]
}

# Draw the rows in view (force: even if the same rows are drawn already).
proc ::ufv::seq::_draw {{force 0}} {
    variable S
    set c $S(c)
    set h [winfo height $c]
    if {$h <= 1} { set h [$c cget -height] }
    set top [$c canvasy 0]
    set r0 [expr {max(0, int($top / $S(rh)))}]
    set r1 [expr {min([llength $S(rows)] - 1, int(($top + $h) / $S(rh)))}]
    set sig [list $r0 $r1 $S(cols) $S(w)]
    if {!$force && $sig eq $S(drawn)} return
    set S(drawn) $sig
    $c delete all
    if {![llength $S(rows)]} {
        $c create text $S(pad) [expr {$S(rh) / 2}] -anchor w -font ufvSmall -fill #6b7280 -tags text \
            -text "Fetch an accession to see its sequence."
        return
    }
    for {set r $r0} {$r <= $r1} {incr r} { _draw_row $r }
}

proc ::ufv::seq::_draw_row {r} {
    variable S
    set c $S(c)
    lassign [lindex $S(rows) $r] kind ti start
    lassign [lindex $S(tracks) $ti] ch letters
    set y0 [expr {$r * $S(rh)}]
    if {$kind eq "label"} {
        $c create text $S(pad) [expr {$y0 + $S(rh) / 2}] -anchor w -font ufvSmall -fill #6b7280 -text "Chain $ch" \
            -tags {text label}
        return
    }
    set y1 [expr {$y0 + $S(ch)}]
    set ym [expr {($y0 + $y1) / 2.0}]
    set w [expr {$S(cw) - $S(gap)}]
    set bar $S(bar); set px $S(px)
    set vcol [dict get $S(mc) variant]; set pcol [dict get $S(mc) ptm]; set ncol [dict get $S(mc) nearby]
    set x $S(pad)
    foreach L [lrange $letters $start [expr {$start + $S(cols) - 1}]] {
        lassign $L aa pos bg fg marks
        set x1 [expr {$x + $w}]
        set tags [expr {"missing" in $marks ? {cell} : {cell hit}}]
        $c create rectangle $x $y0 $x1 $y1 -fill $bg -outline "" -width 0 -tags [list {*}$tags bg]
        if {"variant" in $marks} { $c create rectangle $x $y0 $x1 [expr {$y0 + $bar}] -fill $vcol -outline "" -width 0 -tags [list {*}$tags variant] }
        if {"ptm" in $marks} { $c create rectangle $x [expr {$y1 - $bar}] $x1 $y1 -fill $pcol -outline "" -width 0 -tags [list {*}$tags ptm] }
        set bold [expr {"sel" in $marks || "shown" in $marks}]
        $c create text [expr {($x + $x1) / 2.0}] $ym -text $aa -fill $fg -font [expr {$bold ? "ufvMonoB" : "ufvMono"}] \
            -tags [list {*}$tags text]
        if {"sel" in $marks} {
            set ow [expr {2 * $px}]; set oc #111827; set ot sel
        } elseif {"nearby" in $marks} {
            set ow $px; set oc $ncol; set ot nearby
        } elseif {"shown" in $marks} {
            set ow $px; set oc #111827; set ot shown
        } else {
            set ow 0
        }
        if {$ow} {
            set i [expr {$ow / 2.0}]
            $c create rectangle [expr {$x + $i}] [expr {$y0 + $i}] [expr {$x1 - $i}] [expr {$y1 - $i}] -outline $oc -width $ow \
                -tags [list {*}$tags $ot]
        }
        set x [expr {$x1 + $S(gap)}]
    }
}

proc ::ufv::seq::_yscroll {a b} {
    variable S
    if {[info exists S(sb)] && [winfo exists $S(sb)]} { $S(sb) set $a $b }
    if {![info exists S(scrollpending)]} { set S(scrollpending) [after idle ::ufv::seq::_scrolled] }
}
proc ::ufv::seq::_scrolled {} {
    variable S
    unset -nocomplain S(scrollpending)
    if {[_alive]} { _draw 0 }
}
proc ::ufv::seq::_resized {} {
    variable S
    if {[info exists S(resizepending)]} return
    set S(resizepending) [after idle ::ufv::seq::_resize_now]
}
proc ::ufv::seq::_resize_now {} {
    variable S
    unset -nocomplain S(resizepending)
    if {![_alive]} return
    if {[winfo width $S(c)] == $S(w)} { _draw 0; return }
    _layout
    _draw 1
}
# Wheel over the strip scrolls the strip; when it all fits, the panel.
proc ::ufv::seq::_wheel {w delta} {
    lassign [$w yview] a b
    if {$a <= 0 && $b >= 1} { catch { ::ufv::gui::_wheel_any $w $delta }; return }
    set n [expr {-$delta / 120}]
    if {$n == 0 && $delta != 0} { set n [expr {$delta > 0 ? -1 : 1}] }
    $w yview scroll $n units
}

# Hit test in canvas coordinates: {chain pos} of a clickable letter, else "".
proc ::ufv::seq::pos_at {x y} {
    variable S
    if {![info exists S(rows)] || ![llength $S(rows)]} { return "" }
    set r [expr {int(floor($y / double($S(rh))))}]
    if {$r < 0 || $r >= [llength $S(rows)] || $y - $r * $S(rh) >= $S(ch)} { return "" }
    lassign [lindex $S(rows) $r] kind ti start
    if {$kind ne "aa"} { return "" }
    set col [expr {int(floor(($x - $S(pad)) / double($S(cw))))}]
    if {$col < 0 || $col >= $S(cols) || $x - $S(pad) - $col * $S(cw) >= $S(cw) - $S(gap)} { return "" }
    set L [lindex $S(tracks) $ti 1 [expr {$start + $col}]]
    if {$L eq "" || "missing" in [lindex $L 4]} { return "" }
    return [list [lindex $S(tracks) $ti 0] [lindex $L 1]]
}
# Centre of a letter's cell in canvas coordinates (tests, scripting), "" when the chain has no track.
proc ::ufv::seq::xy_of {chain pos} {
    variable S
    set ti 0
    foreach tr $S(tracks) {
        if {[lindex $tr 0] eq $chain} {
            set i [expr {$pos - 1}]
            set row [expr {[lindex $S(trow) $ti] + $i / $S(cols)}]
            set col [expr {$i % $S(cols)}]
            return [list [expr {$S(pad) + $col * $S(cw) + ($S(cw) - $S(gap)) / 2.0}] [expr {$row * $S(rh) + $S(ch) / 2.0}]]
        }
        incr ti
    }
    return ""
}
# Click on a letter: focus that chain's residue + zoom (the strip's only camera move); no structure: the report only.
proc ::ufv::seq::click {x y} {
    variable S
    set hit [pos_at $x $y]
    if {$hit eq ""} return
    lassign $hit ch pos
    set m $S(mol)
    set S(click) [list $m $ch $pos]
    if {$ch ne "" && $m ne "" && [::ufv::st::has $m]} {
        ::ufv::gui::zoom_residue $pos $m $ch
    } else {
        ::ufv::gui::show_residue $pos $m
    }
}
