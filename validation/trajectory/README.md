# Trajectory verification (PyMOL + VMD plugins)

These scripts check the `ufv_traj_*` analyses on MD trajectories against independent references. They cover
both PyMOL and VMD, and both VMD engines (`native` = VMD `measure`, `backend` = numpy).

| System | Source | Exercises |
|---|---|---|
| ADK, 98 frames, DCD | MDAnalysis test data (real MD), UniProt P69441 | RMSD/RMSF, distances, pockets, nearby, tiers, CSV / B-factor, windows, stride, reference outside the window |
| ADK, solvated GRO/XTC | MDAnalysis test data | 47k atoms with water + Na⁺, no chain IDs |
| 2HI4 (CYP1A2), synthetic 40 frames | RCSB 2HI4 + random rigid motion + 0.35 Å noise; ligand drifts 9 Å or 25 Å | SIFTS mapping, ligand contact occupancy, mobile / unbinding ligand |
| 6HUO (GABA_A α1β3γ2), synthetic 30 frames | RCSB 6HUO, same perturbation | SIFTS offset (resi 1 = UniProt 28), negative numbering, 5 ligand types + glycans, partner-chain occupancy |

Contacts are fit-invariant, so the synthetic systems have exact ground truth: a brute-force all-heavy-atom
distance check per frame (`t_compare.py`, MDAnalysis). RMSF on the real ADK run is compared with MDAnalysis
(`AlignTraj` to the average structure, then `RMSF`).

## Run

```bash
S=/path/to/workdir; mkdir -p $S/md
B=https://raw.githubusercontent.com/MDAnalysis/mdanalysis/develop/testsuite/MDAnalysisTests/data
for f in adk_open.pdb adk_dims.dcd adk_oplsaa.gro adk_oplsaa.xtc; do curl -sSfL -o $S/md/$f $B/$f; done
for id in 2HI4 6HUO; do curl -sSfL -o $S/md/$id.pdb https://files.rcsb.org/download/$id.pdb; done

PY=<PyMOL's python>            # e.g. %LOCALAPPDATA%/Schrodinger/PyMOL2/python.exe
PL=<repo>/plugins
$PY t_pymol_adk.py $PL $S/md $S/out_adk
$PY t_pymol_adk.py $PL $S/md $S/out_gro adk_oplsaa.gro adk_oplsaa.xtc P69441
$PY t_pymol_lig.py $PL $S/md $S/out_2hi4 2hi4 9
$PY t_pymol_lig.py $PL $S/md $S/out_2hi4_unbind 2hi4 25
$PY t_pymol_lig.py $PL $S/md $S/out_6huo 6huo 6
UFV_S=$S UFV_PLUG=$PL UFV_PY=<python3 with numpy> vmd -dispdev text -e t_vmd.tcl
python -m pip install MDAnalysis && python t_compare.py $S       # prints PASS / FAIL per check
```

## Result (2026-11-14, PyMOL 3.1.4, VMD 2.0.0a7)

- RMSF matches MDAnalysis within 0.0009 Å (PyMOL) and 0.0005 Å (VMD native and backend), across 214 residues.
- Ligand occupancy (57, 71, 156 residues) and partner occupancy (324 residues) match brute force exactly in all three engines.
- Fixed on this branch: a ligand that moved more than ~8 Å from its reference pose lost the residues it touched later.
  Before the fix, the 25 Å case missed 1 of 71 residues (22.5% true occupancy, reported as 0). The cause was that the
  candidate pad came from protein Cα motion only. `_contact_pad` now adds the ligand's own displacement.

- Fixed on this branch:
  - **PBC:** a molecule split across the periodic box is now detected and flagged with a WARNING in PyMOL
    and in both VMD engines. Bonded Cα pairs more than 6 Å apart trigger it. The split `adk_oplsaa.xtc`
    is flagged; the intact runs, including structures with real chain gaps, are not.
  - **Ions:** bulk counterions are excluded from ligand contacts by default (`ufv_traj_ions include` restores them).
  - **Nearby:** the result now lists every neighbour with its own occupancy, not only the centre residue
    with its top 3 neighbours. It matches brute force exactly (ADK R156: 13 neighbours; CYP1A2 C458: 12).
- `t_compare.py`: 38 checks, all passing.
