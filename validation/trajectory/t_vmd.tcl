# VMD text-mode end-to-end test of the 3D Feature Viewer trajectory commands (both engines).
# vmd -dispdev text -e t_vmd.tcl   (env: UFV_PLUG, UFV_S, UFV_PY)
set S $::env(UFV_S)
set ::ufv_dir $::env(UFV_PLUG)
source $::ufv_dir/vmd/ufv_vmd.tcl
ufv_python $::env(UFV_PY)
set out [open $S/vmd_results.txt w]
proc rec {args} { global out; puts $out [join $args "\t"]; flush $out; puts "REC [join $args { }]" }
proc step {name body} {
    set t [clock milliseconds]
    if {[catch {uplevel 1 $body} r opts]} {
        rec STEP $name FAIL [string range $r 0 300]
        puts [dict get $opts -errorinfo]
    } else { rec STEP $name ok [expr {[clock milliseconds] - $t}]ms }
}
proc dump {tag mol kind} {
    set r [::ufv::traj::result $mol $kind]
    if {$r eq ""} { rec DUMP $tag $kind none; return }
    rec META $tag $kind engine [dict get $r engine] frames [llength [dict get $r frames]] ref [dict get $r ref]
    if {$kind eq "rmsf"} {
        foreach rr [dict get $r res] v [dict get $r rmsf] { rec RMSF $tag [lindex $rr 0] [lindex $rr 2] $v }
        rec RMSD $tag [join [dict get $r rmsd] ,]
    } else {
        foreach o [dict get $r occupancy] { rec OCC $tag $kind [lindex $o 0] [lindex $o 1] [lindex $o 2] }
    }
}

# ---- 1. real MD: ADK, DCD -----------------------------------------------------------------
set m [mol new $S/md/adk_open.pdb waitfor all]
animate delete all $m
mol addfile $S/md/adk_dims.dcd waitfor all molid $m
rec INFO adk frames [molinfo $m get numframes] atoms [molinfo $m get numatoms]
step adk_use { ufv_use $m P69441 }
step adk_map { ufv_map identity -mol $m }
foreach eng {native backend} {
    ufv_traj_engine $eng
    step adk_rmsf_$eng { ufv_traj_rmsf $m }
    dump adk_$eng $m rmsf
    step adk_nearby_$eng { ufv_traj_nearby 156 $m }
    dump adk_$eng $m nearby
}
ufv_traj_engine auto
step adk_dist { ufv_traj_dist "55~169;30~133;10+12+15~200" "" 1 $m }
step adk_pockets { ufv_traj_pockets "9+10+11+12+13+14+15+36+92+156+167" $m }
step adk_tiers { ufv_traj_tiers hubs 50 $m }
step adk_csv { ufv_traj_csv $S/vmd_adk $m }
step adk_bfac { ufv_traj_bfactor $S/vmd_adk_rmsf.pdb rmsf $m }
proc pbcflag {tag mol kind} {
    set r [::ufv::traj::result $mol $kind]
    rec PBC $tag [expr {$r ne "" && [string match "WARNING:*" [dict get $r summary]]}]
}
foreach eng {native backend} { ufv_traj_engine $eng; ufv_traj_rmsf $m; pbcflag adk_$eng $m rmsf }
ufv_traj_engine auto

# ---- 1b. solvated GROMACS run: not PBC-unwrapped (must warn), Na+ counterions -------------------
set m [mol new $S/md/adk_oplsaa.gro waitfor all]
mol addfile $S/md/adk_oplsaa.xtc waitfor all molid $m
rec INFO gro frames [molinfo $m get numframes] atoms [molinfo $m get numatoms]
step gro_use { ufv_use $m P69441 }
step gro_map { ufv_map identity -mol $m }
foreach eng {native backend} {
    ufv_traj_engine $eng
    step gro_rmsf_$eng { ufv_traj_rmsf $m }
    pbcflag gro_$eng $m rmsf
}
ufv_traj_engine backend
rec IONS gro exclude_has_lig [::ufv::with_sel s $m "$::ufv::traj::LIG and ($::ufv::traj::IONS)" { expr {[$s num] > 0} }]
ufv_traj_ions include
rec IONS gro include_has_lig [::ufv::with_sel s $m "$::ufv::traj::LIG and ($::ufv::traj::IONS)" { expr {[$s num] > 0} }]
step gro_lig_ions_included { ufv_traj_contacts ligand "" 1 $m }
ufv_traj_ions exclude
ufv_traj_engine auto

# ---- 2. synthetic 2HI4 (ligand drift 9 Å and 25 Å) / 6HUO (multichain) ------------------------
foreach {tag dir uid pdb} {2hi4 out_2hi4 P05177 2hi4 2hi4u out_2hi4_unbind P05177 2hi4 6huo out_6huo P14867 6huo} {
    set m [mol new $S/$dir/[string range $tag 0 3]_traj.pdb waitfor all]
    rec INFO $tag frames [molinfo $m get numframes] atoms [molinfo $m get numatoms]
    step ${tag}_use { ufv_use $m $uid }
    step ${tag}_map { ufv_map sifts $pdb -mol $m }
    ufv_traj_frames 0 end 1 first
    foreach eng {native backend} {
        ufv_traj_engine $eng
        step ${tag}_rmsf_$eng { ufv_traj_rmsf $m }
        dump ${tag}_$eng $m rmsf
        step ${tag}_lig_$eng { ufv_traj_contacts ligand "" 1 $m }
        dump ${tag}_$eng $m ligand
        if {$tag eq "6huo"} {
            step ${tag}_partner_$eng { ufv_traj_contacts partner "" 1 $m }
            dump ${tag}_$eng $m partner
        }
        if {$tag ne "6huo"} {
            step ${tag}_nearby_$eng { ufv_traj_nearby 458 $m }
            dump ${tag}_$eng $m nearby
        }
        pbcflag ${tag}_$eng $m rmsf
    }
    ufv_traj_engine auto
    step ${tag}_dist_auto { ufv_traj_dist auto "" 1 $m }
    step ${tag}_pockets_auto { ufv_traj_pockets auto $m }
    step ${tag}_annot { ufv_traj_annot $m }
    step ${tag}_tiers_pockets { ufv_traj_tiers pockets 10 $m }
    step ${tag}_csv { ufv_traj_csv $S/vmd_$tag $m }
    step ${tag}_bfac { ufv_traj_bfactor $S/vmd_${tag}_lig.pdb ligocc $m }
}
close $out
quit
