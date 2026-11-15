"""Cross-check VMD (native + backend) and PyMOL trajectory results against independent references:
MDAnalysis RMSF (ADK real MD) and brute-force heavy-atom contact occupancy (synthetic ligand / multichain)."""
import sys, os, csv, json, collections
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms
S = sys.argv[1]
CUT = 4.5

vmd = collections.defaultdict(dict)
for line in open(os.path.join(S, "vmd_results.txt"), encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    if f[0] == "RMSF":
        vmd[(f[1], "rmsf")][(f[2], int(f[3]))] = float(f[4])
    elif f[0] == "OCC":
        vmd[(f[1], f[2])][(f[3], int(f[4]))] = float(f[5])

def cmp(name, a, b, tol):
    ks = set(a) | set(b)
    d = [abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in ks]
    only_a = len(set(a) - set(b)); only_b = len(set(b) - set(a))
    worst = max(d) if d else 0.0
    ok = worst <= tol and not only_a and not only_b
    print("  %-48s n=%4d/%4d  max|Δ|=%.4f  only-left=%d only-right=%d  %s"
          % (name, len(a), len(b), worst, only_a, only_b, "PASS" if ok else "FAIL"))
    return ok

allok = True
# ---------- ADK real MD: RMSF vs MDAnalysis ----------
print("ADK (real MD, 98 frames): CA RMSF")
u = mda.Universe(os.path.join(S, "md", "adk_open.pdb"), os.path.join(S, "md", "adk_dims.dcd"))
ca = u.select_atoms("name CA")
avg = align.AlignTraj(u, u, select="name CA", in_memory=True).run()   # fit to frame 0 first
ref = mda.Merge(ca).load_new(np.mean([ca.positions.copy() for _ in u.trajectory], axis=0)[None], order="fac")
align.AlignTraj(u, ref, select="name CA", in_memory=True).run()
mda_rmsf = rms.RMSF(ca).run().results.rmsf
ref_rmsf = {("", int(r)): float(v) for r, v in zip(ca.resids, mda_rmsf)}
# VMD uses chain from the PDB; ADK chain may be "A" or "X" there: normalise keys to resid only
norm = lambda d: {k[1]: v for k, v in d.items()}
pym = {}
# line 1 of every CSV is the "# 3D Feature Viewer <version> | ..." provenance header (2.3.0): skip comment lines
for row in csv.DictReader(l for l in open(os.path.join(S, "out_adk", "adk_residues.csv"), encoding="utf-8") if not l.startswith("#")):
    if row["rmsf"]:
        pym[int(row["resi"])] = float(row["rmsf"])
R = norm(ref_rmsf)
allok &= cmp("MDAnalysis  vs PyMOL", R, pym, 0.02)
allok &= cmp("MDAnalysis  vs VMD native", R, norm(vmd[("adk_native", "rmsf")]), 0.02)
allok &= cmp("MDAnalysis  vs VMD backend", R, norm(vmd[("adk_backend", "rmsf")]), 0.02)
allok &= cmp("VMD native  vs VMD backend", norm(vmd[("adk_native", "rmsf")]), norm(vmd[("adk_backend", "rmsf")]), 0.005)

# ---------- synthetic systems: brute-force contacts ----------
def brute(path, kind, ours=()):
    u = mda.Universe(path)       # multi-model PDB -> frames
    heavy = u.select_atoms("not name H*")
    P = heavy.select_atoms("protein")
    L = heavy.select_atoms("not protein and not resname HOH WAT SOL TIP3")
    occ = collections.Counter(); nf = 0
    for ts in u.trajectory:
        nf += 1
        if kind == "ligand":
            pairs = [(P, L)]
        else:
            pairs = [(P.select_atoms("chainID %s" % c), P.select_atoms("not chainID %s" % c)) for c in ours]
        hit = set()
        for A, B in pairs:
            d = np.sqrt(((A.positions[:, None] - B.positions[None]) ** 2).sum(-1))
            m = (d <= CUT).any(1)
            hit |= {(a.chainID, int(a.resid)) for a, h in zip(A, m) if h}
        occ.update(hit)
    return {k: v / nf for k, v in occ.items()}

pyreport = {t: json.load(open(os.path.join(S, d, "%s_report.json" % t[:4]))) for t, d in
            (("2hi4", "out_2hi4"), ("2hi4u", "out_2hi4_unbind"), ("6huo", "out_6huo"))}
for tag, d in (("2hi4", "out_2hi4"), ("2hi4u", "out_2hi4_unbind"), ("6huo", "out_6huo")):
    path = os.path.join(S, d, tag[:4] + "_traj.pdb")
    print("%s: %s" % (tag, {"2hi4": "ligand drifts 9 Å", "2hi4u": "ligand drifts 25 Å (unbinding)",
                             "6huo": "pentamer, 5 ligand types, partner chains"}[tag]))
    T = brute(path, "ligand")
    for eng in ("native", "backend"):
        allok &= cmp("brute-force vs VMD %s  (ligand)" % eng, T, vmd[("%s_%s" % (tag, eng), "ligand")], 1e-9)
    if tag == "6huo":
        T = brute(path, "partner", ours=("A", "D"))
        for eng in ("native", "backend"):
            allok &= cmp("brute-force vs VMD %s  (partner)" % eng, T, vmd[("%s_%s" % (tag, eng), "partner")], 1e-9)
    rp = pyreport[tag]["report"]
    print("  PyMOL vs brute-force (in-process): ligand mismatches=%s%s" % (
        rp["ligand"]["mismatched"], ("  partner mismatches=%s" % rp["partner"]["mismatched"]) if "partner" in rp else ""))
# ---------- nearby: per-neighbour occupancy vs brute force ----------
def brute_nearby(u, center_sel, d=5.0):
    heavy = u.select_atoms("not name H*")
    C = heavy.select_atoms(center_sel)
    B = heavy.select_atoms("not (%s) and not resname HOH WAT SOL TIP3 and not resname %s"
                           % (center_sel, " ".join(n for n in ("NA", "CL", "K", "SOD", "CLA", "POT"))))
    occ = collections.Counter(); nf = 0
    for ts in u.trajectory:
        nf += 1
        dd = np.sqrt(((B.positions[:, None] - C.positions[None]) ** 2).sum(-1))
        occ.update({(a.chainID, int(a.resid)) for a, h in zip(B, (dd <= d).any(1)) if h})
    return {k: v / nf for k, v in occ.items()}
print("nearby (one row per neighbour, 5 Å)")
u = mda.Universe(os.path.join(S, "md", "adk_open.pdb"), os.path.join(S, "md", "adk_dims.dcd"))
T = norm(brute_nearby(u, "resid 156"))
for eng in ("native", "backend"):
    allok &= cmp("ADK 156: brute-force vs VMD %s" % eng, T, norm(vmd[("adk_%s" % eng, "nearby")]), 1e-9)
for tag, dd in (("2hi4", "out_2hi4"), ("2hi4u", "out_2hi4_unbind")):
    u = mda.Universe(os.path.join(S, dd, "2hi4_traj.pdb"))
    T = brute_nearby(u, "chainID A and resid 458")
    for eng in ("native", "backend"):
        allok &= cmp("%s Cys458: brute-force vs VMD %s" % (tag, eng), T, vmd[("%s_%s" % (tag, eng), "nearby")], 1e-9)
    rp = pyreport[tag]["report"].get("nearby")
    if rp:
        ok = rp["mismatched"] == 0 and rp["n_truth"] > 1
        allok &= ok
        print("  %-48s n=%4d/%4d  mismatches=%d  %s" % ("%s Cys458: PyMOL vs brute-force" % tag, rp["n_truth"],
                                                         rp["n_plugin"], rp["mismatched"], "PASS" if ok else "FAIL"))

# ---------- PBC warning + counterions ----------
print("PBC warning (expected only on the un-unwrapped GROMACS run) / counterions")
flags = {}
for line in open(os.path.join(S, "vmd_results.txt"), encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    if f[0] in ("PBC", "IONS"):
        flags[tuple(f[1:-1])] = f[-1]
for k, v in sorted(flags.items()):
    want = {"PBC": "1" if k[0].startswith("gro") else "0"}.get("PBC") if len(k) == 1 else \
        ("0" if k[1] == "exclude_has_lig" else "1")
    ok = v == want
    allok &= ok
    print("  VMD %-44s got %s want %s  %s" % (" ".join(k), v, want, "PASS" if ok else "FAIL"))
for name, d, want in (("ADK dcd", "out_adk", False), ("ADK gro/xtc", "out_gro", True)):
    p = os.path.join(S, d, "pymol_results.json")
    if os.path.exists(p):
        got = json.load(open(p))["results"].get("pbc_flagged")
        ok = bool(got) == want
        allok &= ok
        print("  PyMOL %-42s flagged=%s want %s  %s" % (name, got, want, "PASS" if ok else "FAIL"))
for t in ("2hi4", "2hi4u", "6huo"):
    got = pyreport[t]["report"].get("pbc_flagged")
    ok = got is False
    allok &= ok
    print("  PyMOL %-42s flagged=%s want False  %s" % (t + " (has chain gaps)", got, "PASS" if ok else "FAIL"))

print("\nOVERALL", "PASS" if allok else "FAIL (see above)")
