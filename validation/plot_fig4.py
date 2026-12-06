"""Figure 4: exploratory benchmark checks, drawn from the dated outputs in validation/results/<date>/.
   py -3.12 validation/plot_fig4.py validation/results/2026-12-05 out_dir
Writes Fig4.tiff (600 dpi, LZW) and Fig4.png. Every number is parsed from the run outputs; nothing is typed in."""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES, OUT = sys.argv[1], sys.argv[2]
DATE = os.path.basename(os.path.normpath(RES))
os.makedirs(OUT, exist_ok=True)
FOCAL, BASE, ALT = "#257de0", "#9c9c9c", "#f47230"     # reference palette: series-1, neutral, series-2
INK, INK2 = "#191919", "#666666"


def read(name):
    return open(os.path.join(RES, name), encoding="utf-8").read()


def s1_rows(text):
    rows = {}
    for line in text[text.index("S1 summary"):].splitlines()[2:]:
        c = line.split("\t")
        if len(c) == 11:
            rows[c[0]] = dict(enr2=float(c[4]), p2=c[5], hot0=float(c[9].rstrip("%")), all0=float(c[10].rstrip("%")))
    return rows


s1c, s1p = s1_rows(read("s1_clinical-only.txt")), s1_rows(read("s1_include-predicted.txt"))
s2 = {}
t = read("s2_burden_dms.txt")
for line in t[t.index("protein\tburden+"):].splitlines()[1:]:
    c = line.split("\t")
    if len(c) == 7:
        kN, nN = map(int, c[4].split("/"))
        s2[c[0]] = dict(kB=int(c[3]), nB=int(c[2]), kN=kN, nN=nN, p=c[6])
s4, raw = [], []
t = read("s4_mcsa.txt")
for line in t[t.index("uniprot\tenzyme"):t.index("=== Summary")].splitlines()[1:]:
    c = line.split("\t")
    if len(c) == 16 and c[10] != "NA" and c[13] != "NA":
        s4.append(float(c[10]))
        raw.append(float(c[13]))       # raw mean-AM control, same flag count as PRISM in that enzyme
sign = re.search(r"PRISM more proximal flags in (\d+), fewer in (\d+), tied (\d+) \(exact sign test p = ([^)]+)\)", t)
# burial-matched table: share of each method's flags in the protein core (top-quartile coordination number)
bur = []
for line in t[t.index("Per-enzyme burial table"):].splitlines()[2:]:
    c = line.split("\t")
    if len(c) == 7 and int(c[1]) > 0:
        bur.append(dict(share=float(c[2]), p=int(c[3]) / int(c[1]), r=int(c[4]) / int(c[1]), pnc=int(c[5]), rnc=int(c[6])))
bsign = re.search(r"PRISM more non-core proximal flags in (\d+), fewer in (\d+), tied (\d+) \(sign test p = ([^)]+)\)", t)
btot = re.search(r"Non-core proximal flags, total: PRISM (\d+), raw (\d+)", t)


def median(v):
    s = sorted(v); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


s4med, rawmed = median(s4), median(raw)

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
fig = plt.figure(figsize=(7.2, 5.4))
_m = fig.subplot_mosaic("AABBCC;DDDEEE", gridspec_kw={"hspace": 0.45, "wspace": 1.2})
ax = [_m[k] for k in "ABCDE"]
W = 0.36


def bars(a, xs, vals, color, labels=None):
    b = a.bar(xs, vals, W, color=color, edgecolor="white", linewidth=0.8)
    return b


def ptext(a, x, y, s):
    a.text(x, y, s, ha="center", va="bottom", fontsize=6.5, color=INK2)


# A. S1 >=2-star enrichment at hotspots, clinical-only (default) vs + predicted
prots = [p for p in ("TP53", "BRCA1") if p in s1c]
x = range(len(prots))
a = ax[0]
hA1 = bars(a, [i - W / 2 for i in x], [s1c[p]["enr2"] for p in prots], FOCAL)
hA2 = bars(a, [i + W / 2 for i in x], [s1p[p]["enr2"] for p in prots], ALT)
for i, p in enumerate(prots):
    ptext(a, i - W / 2, s1c[p]["enr2"] + 0.03, "p=" + s1c[p]["p2"])
    ptext(a, i + W / 2, s1p[p]["enr2"] + 0.03, "p=" + s1p[p]["p2"])
a.axhline(1, color=INK2, lw=0.6, ls="--")
a.set_xticks(list(x), prots)
a.set_ylabel("≥2-star enrichment at hotspots")
a.set_ylim(0, 2.5)
a.legend([hA1, hA2], ["clinical only (default)", "+ predicted deleterious"], frameon=False, fontsize=6, loc="upper left")
a.set_title("A  Hotspots", loc="left", fontsize=8, fontweight="bold")

# B. S1 0-star share, clinical-only
a = ax[1]
bars(a, [i - W / 2 for i in x], [s1c[p]["hot0"] for p in prots], FOCAL)
bars(a, [i + W / 2 for i in x], [s1c[p]["all0"] for p in prots], BASE)
a.set_xticks(list(x), prots)
a.set_ylabel("0-star positions, %")
a.legend(["in hotspots", "all pathogenic"], frameon=False, fontsize=6, loc="upper right", borderaxespad=0)
a.set_ylim(0, max(s1c[p]["all0"] for p in prots) * 1.6)
a.set_title("B  Low-evidence share, hotspots", loc="left", fontsize=8, fontweight="bold")

# C. S2 strongest-quintile fraction
pr2 = [p for p in ("TP53", "BRCA1") if p in s2]
a = ax[2]
fb = [100 * s2[p]["kB"] / s2[p]["nB"] for p in pr2]
fn = [100 * s2[p]["kN"] / s2[p]["nN"] for p in pr2]
bars(a, [i - W / 2 for i in range(len(pr2))], fb, FOCAL)
bars(a, [i + W / 2 for i in range(len(pr2))], fn, BASE)
for i, p in enumerate(pr2):
    ptext(a, i, max(fb[i], fn[i]) + 2, "p=" + s2[p]["p"])
a.set_xticks(list(range(len(pr2))), pr2)
a.set_ylabel("in strongest DMS quintile, %")
a.set_ylim(0, 80)
a.legend(["burden-positive", "other variant pos."], frameon=False, fontsize=6, loc="upper right", borderaxespad=0)
a.set_title("C  Recurrent phenotype vs DMS", loc="left", fontsize=8, fontweight="bold")

# D. S4 per-enzyme enrichment over random (log2): PRISM vs raw mean AlphaMissense at the same flag count
import math
a = ax[3]
FLOOR = -3.3
lg = lambda v: math.log2(v) if v > 0 else FLOOR
for u, v in zip(s4, raw):
    a.plot([0, 1], [lg(u), lg(v)], color=BASE, lw=0.5, alpha=0.7, zorder=1)
a.scatter([0] * len(s4), [lg(v) for v in s4], s=12, color=FOCAL, edgecolor="white", linewidth=0.5, zorder=3)
a.scatter([1] * len(raw), [lg(v) for v in raw], s=12, color=ALT, edgecolor="white", linewidth=0.5, zorder=3)
for x0, m in ((0, s4med), (1, rawmed)):
    a.hlines(math.log2(m), x0 - 0.18, x0 + 0.18, color=INK, lw=1.4, zorder=4)
    a.text(x0 + (-0.22 if x0 == 0 else 0.22), math.log2(m), f"{m:.2f}×", va="center",
           ha="right" if x0 == 0 else "left", fontsize=6.5, color=INK)
a.axhline(0, color=INK2, lw=0.6, ls="--", zorder=0)
a.set_xlim(-0.6, 1.6)
a.set_xticks([0, 1], ["burial-adjusted\nclusters", "raw mean\nAlphaMissense"])
a.set_yticks([FLOOR, -1, 0, 1, 2, 3, 4], ["0", "0.5", "1", "2", "4", "8", "16"])
a.set_ylim(FLOOR - 0.4, 5.6)
a.set_ylabel("enrichment over random")
n_above = sum(v > 1 for v in s4)
if sign:
    w, l, tie, sp = sign.groups()
    a.text(0.5, 1.0, f"n = {len(s4)} enzymes, same flag count\nclusters higher in {w}, raw AM in {l}, tied {tie}\nsign test p = {sp}",
           transform=a.transAxes, ha="center", va="top", fontsize=6, color=INK2)
a.set_title("D  Constraint clusters: catalytic sites", loc="left", fontsize=8, fontweight="bold")

# E. Where the flags sit: share of each method's flags in the protein core (top-quartile coordination number)
a = ax[4]
for b in bur:
    a.plot([0, 1], [100 * b["p"], 100 * b["r"]], color=BASE, lw=0.5, alpha=0.7, zorder=1)
a.scatter([0] * len(bur), [100 * b["p"] for b in bur], s=12, color=FOCAL, edgecolor="white", linewidth=0.5, zorder=3)
a.scatter([1] * len(bur), [100 * b["r"] for b in bur], s=12, color=ALT, edgecolor="white", linewidth=0.5, zorder=3)
mp, mr, ms = median([100 * b["p"] for b in bur]), median([100 * b["r"] for b in bur]), median([100 * b["share"] for b in bur])
for x0, m in ((0, mp), (1, mr)):
    a.hlines(m, x0 - 0.18, x0 + 0.18, color=INK, lw=1.4, zorder=4)
    a.text(x0 + (-0.22 if x0 == 0 else 0.22), m, f"{m:.0f}%", va="center", ha="right" if x0 == 0 else "left", fontsize=6.5, color=INK)
a.axhline(ms, color=INK2, lw=0.6, ls="--", zorder=0)
a.text(1.6, ms, "core share\nof residues", va="center", ha="right", fontsize=5.5, color=INK2)
a.set_xlim(-0.6, 1.6)
a.set_ylim(0, 125)
a.set_yticks([0, 25, 50, 75, 100])
a.set_xticks([0, 1], ["burial-adjusted\nclusters", "raw mean\nAlphaMissense"])
a.set_ylabel("flags in the protein core, %")
if bsign and btot:
    w, l, tie, sp = bsign.groups()
    a.text(0.5, 1.0, f"catalytic-site flags outside the core:\nclusters {btot.group(1)}, raw AM {btot.group(2)}; "
           f"more in {w} of {int(w) + int(l) + int(tie)} enzymes (p = {sp})",
           transform=a.transAxes, ha="center", va="top", fontsize=6, color=INK2)
a.set_title("E  Constraint clusters: burial", loc="left", fontsize=8, fontweight="bold")

fig.text(0.995, 0.005, f"data snapshot {DATE}", ha="right", fontsize=5.5, color=INK2)
fig.savefig(os.path.join(OUT, "Fig4.tiff"), dpi=600, bbox_inches="tight", pad_inches=0.04, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(os.path.join(OUT, "Fig4.png"), dpi=200, bbox_inches="tight", pad_inches=0.04)
# Editable vector copies: text stays text (TrueType embedded), lines and points stay vectors; screenshots/renders are
# embedded images. Open the PDF or SVG in Illustrator/Inkscape.
for _ext in ("pdf", "svg"):
    with plt.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none"}):
        fig.savefig(os.path.join(OUT, "Fig4." + _ext), bbox_inches="tight", pad_inches=0.04, dpi=600)
print("S4 median", round(s4med, 2), "raw", round(rawmed, 2), "n", len(s4), "above", n_above, "sign", sign.groups() if sign else None)

# Journals want RGB TIFF without alpha.
from PIL import Image as _Im
for _f in [x for x in os.listdir(OUT) if x.startswith("Fig4") and x.endswith(".tiff")]:
    _p = os.path.join(OUT, _f); _im = _Im.open(_p)
    if _im.mode != "RGB":
        _bg = _Im.new("RGB", _im.size, "white"); _bg.paste(_im, mask=_im.split()[-1] if _im.mode == "RGBA" else None)
        _bg.save(_p, compression="tiff_lzw", dpi=(600, 600))
