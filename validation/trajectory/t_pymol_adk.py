"""Headless PyMOL end-to-end test of the 3D Feature Viewer trajectory commands on a real MD trajectory.
usage: <pymol python> t_pymol_adk.py <plugins dir> <md dir> <out dir> [top] [traj] [uid]"""
import sys, os, json, time, traceback
plug, md, out = sys.argv[1:4]
top = sys.argv[4] if len(sys.argv) > 4 else "adk_open.pdb"
trj = sys.argv[5] if len(sys.argv) > 5 else "adk_dims.dcd"
uid = sys.argv[6] if len(sys.argv) > 6 else "P69441"
os.makedirs(out, exist_ok=True)
import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd
sys.path.insert(0, plug)
import ufv_pymol as U
import numpy as np

cmd.load(os.path.join(md, top), "traj")
cmd.load_traj(os.path.join(md, trj), "traj", state=1)   # replace state 1.. with the trajectory frames
print("states:", cmd.count_states("traj"), "atoms:", cmd.count_atoms("traj"))

results, fails = {}, []
def step(name, fn):
    t = time.time()
    try:
        r = fn()
        results[name] = "ok"
        print("== %s ok (%.1fs)" % (name, time.time() - t))
        return r
    except Exception as e:
        results[name] = "FAIL: %s" % e
        fails.append(name)
        print("== %s FAILED: %s" % (name, e))
        traceback.print_exc()

step("map", lambda: U.ufv_map("traj", uid, "identity"))
step("frames", lambda: U.ufv_traj_frames(1, 0, 1, 0))
step("rmsf", lambda: U.ufv_traj_rmsf("traj"))
step("dist_explicit", lambda: U.ufv_traj_dist("traj", "55~169+30~133+10+12+15~200"))
step("dist_auto", lambda: U.ufv_traj_dist("traj", "auto"))
step("pockets_auto", lambda: U.ufv_traj_pockets("traj", "auto"))
step("pockets_explicit", lambda: U.ufv_traj_pockets("traj", "9+10+11+12+13+14+15+36+92+156+167"))
step("contacts_ligand", lambda: U.ufv_traj_contacts("traj", "ligand"))
step("contacts_partner", lambda: U.ufv_traj_contacts("traj", "partner"))
step("nearby", lambda: U.ufv_traj_nearby("traj", 156))
step("annot", lambda: U.ufv_traj_annot("traj"))
step("tiers_hubs_f50", lambda: U.ufv_traj_tiers("traj", "hubs", 50))
step("tiers_pockets_f50", lambda: U.ufv_traj_tiers("traj", "pockets", 50))
step("tiers_hotspots_f50", lambda: U.ufv_traj_tiers("traj", "hotspots", 50))
step("csv", lambda: U.ufv_traj_csv(os.path.join(out, "adk")))
step("bfactor_rmsf", lambda: U.ufv_save_bfactor(os.path.join(out, "adk_rmsf.pdb"), "traj", "rmsf"))
# stride / window / reference variants
step("frames_window", lambda: U.ufv_traj_frames(11, 90, 4, 20))
step("rmsf_window", lambda: U.ufv_traj_rmsf("traj"))
step("nearby_window", lambda: U.ufv_traj_nearby("traj", 156))
step("frames_ref_outside", lambda: U.ufv_traj_frames(30, 60, 2, 5))
step("nearby_ref_outside", lambda: U.ufv_traj_nearby("traj", 156))

# counterions: excluded by default, back with ufv_traj_ions include (solvated systems have Na+ / Cl-)
step("frames_reset", lambda: U.ufv_traj_frames(1, 0, 1, 0))
step("contacts_ligand_ions_excluded", lambda: U.ufv_traj_contacts("traj", "ligand"))
step("ions_include", lambda: U.ufv_traj_ions("include"))
step("contacts_ligand_ions_included", lambda: U.ufv_traj_contacts("traj", "ligand"))
step("ions_exclude", lambda: U.ufv_traj_ions("exclude"))
step("rmsf_final", lambda: U.ufv_traj_rmsf("traj"))
import ufv_core as _C
results["pbc_flagged"] = bool((_C._TRAJ_RESULTS.get("traj", {}).get("rmsf") or {}).get("pbc"))

# dump raw numbers for the independent cross-check
R = U._core._TRAJ_RESULTS.get("traj", {}) if hasattr(U, "_core") else None
if R is None:
    import ufv_core as C
    R = C._TRAJ_RESULTS.get("traj", {})
dump = {}
for k, r in R.items():
    d = {"frames": list(r["frames"]), "ref": r["ref"]}
    if k == "rmsf":
        d.update(rmsd=r["rmsd"].tolist(), rmsf=r["rmsf"].tolist(), res=[list(x) for x in r["res"]])
    if k == "nearby":
        d.update(occ={"%s/%s" % kk: v for kk, v in r["occupancy"].items()}, cutoff=r["cutoff"])
    if k == "dist":
        d.update(series=[(s[0], np.asarray(s[1]).tolist()) for s in r["series"]],
                 pairs=[{kk: (vv if isinstance(vv, (int, float, str, type(None))) else str(vv))
                         for kk, vv in pr.items()} for pr in r["pairs"]])
    dump[k] = d
json.dump({"results": results, "dump": dump}, open(os.path.join(out, "pymol_results.json"), "w"), indent=1, default=str)
print("RESULTS", json.dumps(results, indent=1))
print("FAILS", fails)
