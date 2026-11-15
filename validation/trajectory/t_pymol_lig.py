"""Synthetic-trajectory correctness test of the PyMOL trajectory analyses against brute-force ground truth.
usage: <pymol python> t_pymol_lig.py <plugins dir> <md dir> <out dir> <system: 2hi4|6huo> [drift Å]"""
import sys, os, json, time, traceback
plug, md, out, system = sys.argv[1:5]
DRIFT = float(sys.argv[5]) if len(sys.argv) > 5 else 9.0
os.makedirs(out, exist_ok=True)
import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd
import numpy as np
sys.path.insert(0, plug)
import ufv_pymol as U
import ufv_core as C

CFG = {"2hi4": dict(pdb="2HI4.pdb", uid="P05177", lig="resn BHF", nf=40),
       "6huo": dict(pdb="6HUO.pdb", uid="P14867", lig="resn 08H", nf=30)}[system]
rng = np.random.default_rng(7)

# ---------- build the synthetic trajectory, save it to disk (multi-model PDB topology + DCD) ----------
cmd.load(os.path.join(md, CFG["pdb"]), "src")
cmd.remove("src and hydro")
NF = CFG["nf"]
X0 = cmd.get_coords("src", 1).astype(np.float64)
lig_mask = np.zeros(len(X0), bool)
idx = []
cmd.iterate("src", "idx.append(index)", space={"idx": idx})
lig_idx = set()
cmd.iterate("src and " + CFG["lig"], "lig_idx.add(index)", space={"lig_idx": lig_idx})
lig_mask = np.array([i in lig_idx for i in idx])
axis = rng.normal(size=3); axis /= np.linalg.norm(axis)
def rot(a):
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
frames = [X0.copy()]
for f in range(1, NF):
    X = X0 + rng.normal(scale=0.35, size=X0.shape)
    X[lig_mask] += axis * DRIFT * (f / (NF - 1))          # ligand drifts out of its site, up to DRIFT Å
    cen = X.mean(0)
    X = (X - cen) @ rot(f).T + cen + rng.normal(scale=8.0, size=3)   # random rigid-body motion
    frames.append(X)
cmd.create("gen", "src", 1, 1)
for f in range(1, NF):
    cmd.create("gen", "src", 1, f + 1)
    cmd.load_coords(frames[f], "gen", state=f + 1)
top = os.path.join(out, system + "_top.pdb"); trj = os.path.join(out, system + "_traj.dcd")
cmd.save(top, "gen", state=1)
try:
    cmd.save(trj, "gen", state=0)
except Exception as e:
    print("DCD save failed (%s); using multi-model PDB" % e)
    trj = os.path.join(out, system + "_traj.pdb"); cmd.save(trj, "gen", state=0)
cmd.delete("all")

# ---------- load it back the way a user would ----------
cmd.load(top, "traj")
cmd.load_traj(trj, "traj", state=1)
print("loaded: states", cmd.count_states("traj"), "atoms", cmd.count_atoms("traj"))
assert cmd.count_states("traj") == NF

results, fails = {}, []
def step(name, fn):
    t = time.time()
    try:
        r = fn(); results[name] = "ok"; print("== %s ok (%.1fs)" % (name, time.time() - t)); return r
    except Exception as e:
        results[name] = "FAIL: %s" % e; fails.append(name); print("== %s FAILED: %s" % (name, e)); traceback.print_exc()

step("map_sifts", lambda: U.ufv_map("traj", CFG["uid"], "sifts", system))
step("frames", lambda: U.ufv_traj_frames(1, 0, 1, 0))
step("rmsf", lambda: U.ufv_traj_rmsf("traj"))
step("contacts_ligand", lambda: U.ufv_traj_contacts("traj", "ligand"))
step("contacts_partner", lambda: U.ufv_traj_contacts("traj", "partner"))
step("dist_auto", lambda: U.ufv_traj_dist("traj", "auto"))
step("pockets_auto", lambda: U.ufv_traj_pockets("traj", "auto"))
step("annot", lambda: U.ufv_traj_annot("traj"))
step("tiers_hotspots_f10", lambda: U.ufv_traj_tiers("traj", "hotspots", 10))
step("tiers_hubs_f10", lambda: U.ufv_traj_tiers("traj", "hubs", 10))
step("tiers_pockets_f10", lambda: U.ufv_traj_tiers("traj", "pockets", 10))
step("csv", lambda: U.ufv_traj_csv(os.path.join(out, system)))
step("bfactor_ligocc", lambda: U.ufv_save_bfactor(os.path.join(out, system + "_ligocc.pdb"), "traj", "ligocc"))

# ---------- ground truth: brute-force heavy-atom contacts per frame (fit-invariant) ----------
R = C._TRAJ_RESULTS.get("traj", {})
cut = float(U.TRAJ_SETTINGS["contact"])
rows = []
cmd.iterate("traj and not hydro", "rows.append((chain, resi, resv, resn, name, index))", space={"rows": rows})
XX = cmd.get_coords("traj and not hydro", 0).reshape(NF, len(rows), 3)
pol = set()
cmd.iterate("traj and polymer and not hydro", "pol.add(index)", space={"pol": pol})
sol = set()
cmd.iterate("traj and solvent", "sol.add(index)", space={"sol": sol})
isP = np.array([r[5] in pol for r in rows]); isL = np.array([(r[5] not in pol) and (r[5] not in sol) for r in rows])
def brute(maskA, maskB, keyA):
    A, B = XX[:, maskA], XX[:, maskB]
    ka = [keyA(r) for r, m in zip(rows, maskA) if m]
    occ = {}
    for f in range(NF):
        d2 = ((A[f][:, None] - B[f][None]) ** 2).sum(-1)
        hit = (d2 <= cut * cut).any(1)
        for k in set(k for k, h in zip(ka, hit) if h):
            occ.setdefault(k, set()).add(f)
    return {k: len(v) / NF for k, v in occ.items()}
report = {}
if "ligand" in R:
    truth = brute(isP, isL, lambda r: (r[0], r[2]))
    got = R["ligand"]["occupancy"]
    miss = {k: v for k, v in truth.items() if k not in got}
    diff = {k: (truth.get(k, 0), got.get(k, 0)) for k in set(truth) | set(got) if abs(truth.get(k, 0) - got.get(k, 0)) > 1e-9}
    report["ligand"] = dict(n_truth=len(truth), n_plugin=len(got), missed=len(miss), mismatched=len(diff),
                            examples=sorted(((str(k), v) for k, v in diff.items()), key=lambda x: -abs(x[1][0] - x[1][1]))[:12])
if "partner" in R:
    chains = np.array([r[0] for r in rows])
    ours = set(U._mapped_chains("traj"))
    truth = {}
    for ch in sorted(set(chains[isP])):
        if ours and ch not in ours:
            continue
        mA = isP & (chains == ch); mB = isP & (chains != ch)
        truth.update(brute(mA, mB, lambda r: (r[0], r[2])))
    got = {k: v for k, v in R["partner"]["occupancy"].items() if (not ours or k[0] in ours)}
    diff = {k: (truth.get(k, 0), got.get(k, 0)) for k in set(truth) | set(got) if abs(truth.get(k, 0) - got.get(k, 0)) > 1e-9}
    report["partner"] = dict(n_truth=len(truth), n_plugin=len(got), mismatched=len(diff), ours=sorted(ours),
                             examples=sorted(((str(k), v) for k, v in diff.items()), key=lambda x: -abs(x[1][0] - x[1][1]))[:12])
if "rmsf" in R:
    report["rmsf"] = dict(mean=float(R["rmsf"]["rmsf"].mean()), max=float(R["rmsf"]["rmsf"].max()),
                          rmsd_max=float(R["rmsf"]["rmsd"].max()), expected_noise_rms=0.35 * 3 ** 0.5)
# mapping spot-check: first mapped residue of chain A resi -> UniProt
try:
    report["map_A1"] = C._resi_to_uni("traj", "A", "1") if hasattr(C, "_resi_to_uni") else U._resi_to_uni("traj", "A", "1")
except Exception as e:
    report["map_A1"] = "err %s" % e
# ---------- nearby: one row per neighbour; occupancy vs brute force ----------
NEAR = {"2hi4": 458, "6huo": 129}[system]          # CYP1A2 heme Cys458 / GABA_A α1 His129 (BZD site)
U.NEARBY_SETTINGS["dist"] = 5.0
step("nearby", lambda: U.ufv_traj_nearby("traj", NEAR))
rn = C._TRAJ_RESULTS.get("traj", {}).get("nearby")
if rn:
    csel, _l = U._res_tok_sel("traj", str(NEAR))
    cen = set()
    cmd.iterate("traj and (%s) and not hydro" % csel, "cen.add(index)", space={"cen": cen})
    isC = np.array([r[5] in cen for r in rows]); isS = np.array([r[5] in sol for r in rows])
    ci = set(); cmd.iterate("traj", "ci.add(index) if resn.strip().upper() in CI else None", space={"ci": ci, "CI": C.COUNTERIONS})
    isI = np.array([r[5] in ci for r in rows])
    mB = ~isC & ~isS & ~isI
    occ = {}
    for f in range(NF):
        d2 = ((XX[f][mB][:, None] - XX[f][isC][None]) ** 2).sum(-1)
        hit = (d2 <= 25.0).any(1)
        for k in set((r[0], r[2]) for r, h in zip([r for r, m in zip(rows, mB) if m], hit) if h):
            occ[k] = occ.get(k, 0) + 1
    truth = {k: v / NF for k, v in occ.items()}
    got = rn["occupancy"]
    diff = {k: (truth.get(k, 0), got.get(k, 0)) for k in set(truth) | set(got) if abs(truth.get(k, 0) - got.get(k, 0)) > 1e-9}
    report["nearby"] = dict(center=NEAR, n_truth=len(truth), n_plugin=len(got), mismatched=len(diff),
                            examples=sorted(((str(k), v) for k, v in diff.items()), key=lambda x: -abs(x[1][0] - x[1][1]))[:8])
report["pbc_flagged"] = any(bool(r.get("pbc")) for r in C._TRAJ_RESULTS.get("traj", {}).values())
print("REPORT", json.dumps(report, indent=1, default=str))
print("RESULTS", json.dumps(results, indent=1)); print("FAILS", fails)
json.dump({"results": results, "report": report}, open(os.path.join(out, system + "_report.json"), "w"), indent=1, default=str)
