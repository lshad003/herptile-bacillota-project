#!/usr/bin/env python3
# Figure 1 is drawn: sampling, genome quality, dereplication by family, chimerism.
# Source: /bigdata/stajichlab/lshad003/ruminococcaceae-agent/scripts/fig1_catalog.py (V2)
# Reads:  data/herptile_bacillota_A_HQ_manifest_with_source.tsv, data/sgb_manifest.tsv,
#         results/gunc_audit_by_sgb.tsv
# Output: results/figures/Figure1_catalog.pdf and .png
#
# Panel a counts MAGs and is broken down by collection source. Panels c and d
# count SGBs. The two units differ and are labelled accordingly, since MAG
# counts and SGB counts diverge most where a single organism was recovered
# repeatedly from the same animals.
import os, sys
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

B = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"
MAN = B + "/data/herptile_bacillota_A_HQ_manifest_with_source.tsv"
SGB = B + "/data/sgb_manifest.tsv"
GUNC = B + "/results/gunc_audit_by_sgb.tsv"
OUTD = B + "/results/figures"
STEM = OUTD + "/Figure1_catalog"

SRCC = {"WILD": "#2E7D32", "ZOO": "#F9A825", "VIVARIUM": "#6A1B9A"}

for p in (MAN, SGB):
    if not os.path.exists(p):
        print("MISSING:", p); sys.exit(1)
if not os.path.isdir(OUTD):
    os.makedirs(OUTD)

mags = []
with open(MAN) as fh:
    h = fh.readline().rstrip("\n").split("\t")
    I = {k: i for i, k in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(h) or not p[I["bin_id"]]:
            continue
        try:
            c = float(p[I["completeness"]]); x = float(p[I["contamination"]])
        except ValueError:
            continue
        fam = ""
        for z in p[I["taxonomy"]].split(";"):
            z = z.strip()
            if z.startswith("f__"):
                fam = z[3:]
        mags.append(dict(fam=fam, comp=c, cont=x,
                         src=p[I["source"]].strip().upper(),
                         at=p[I["animal_type"]].strip(),
                         host=p[I["host_taxon"]].strip(),
                         animal=p[I["sample_id_base"]].strip(),
                         run=p[I["sample_id_full"]].strip()))
print("MAGs: %d" % len(mags))

sgbs = []
with open(SGB) as fh:
    h = fh.readline().rstrip("\n").split("\t")
    J = {k: i for i, k in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(J.values()):
            continue
        sgbs.append(dict(fam=p[J["family"]], wild=p[J["has_wild"]] == "yes"))
print("SGBs: %d" % len(sgbs))

gunc = []
if os.path.exists(GUNC):
    with open(GUNC) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        K = {k: i for i, k in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(K.values()):
                continue
            gunc.append(dict(css=float(p[K["clade_separation_score"]]),
                             rrs=float(p[K["reference_representation_score"]]),
                             ok=p[K["pass_gunc"]] == "pass"))
print("GUNC rows: %d" % len(gunc))

fig, ax = plt.subplots(2, 2, figsize=(14, 10.5))

a = ax[0][0]
ats = [t for t, _ in Counter(m["at"] for m in mags if m["at"]).most_common()]
bot = np.zeros(len(ats))
for s in ("WILD", "ZOO", "VIVARIUM"):
    v = np.array([sum(1 for m in mags if m["at"] == t and m["src"] == s)
                  for t in ats], dtype=float)
    a.bar(range(len(ats)), v, bottom=bot, color=SRCC[s], edgecolor="black",
          lw=0.5, label="%s (%d MAGs)" % (s.lower(), int(v.sum())))
    bot += v
a.set_ylim(0, bot.max() * 1.34)
a.set_xticks(range(len(ats)))
a.set_xticklabels(ats, rotation=32, ha="right", fontsize=9)
a.set_ylabel("MAGs")
a.set_title("a   Sampling", loc="left", fontweight="bold", fontsize=12.5)
a.legend(fontsize=8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.76))
a.grid(axis="y", alpha=0.2, lw=0.5)
# sample_id_base is the animal, sample_id_full the sequenced library.
nA = len(set(m["animal"] for m in mags if m["animal"]))
nR = len(set(m["run"] for m in mags if m["run"]))
nh = len(set(m["host"] for m in mags if m["host"]))
wA = len(set(m["animal"] for m in mags if m["src"] == "WILD" and m["animal"]))
wR = len(set(m["run"] for m in mags if m["src"] == "WILD" and m["run"]))
wh = len(set(m["host"] for m in mags if m["src"] == "WILD" and m["host"]))
a.text(0.98, 0.985,
       "%d animals, %d libraries, %d host taxa\nwild: %d animals, %d libraries, %d host taxa"
       % (nA, nR, nh, wA, wR, wh),
       transform=a.transAxes, ha="right", va="top",
       fontsize=8.2, bbox=dict(fc="white", ec="#999999", lw=0.5))

b = ax[0][1]
for s in ("WILD", "ZOO", "VIVARIUM"):
    sel = [m for m in mags if m["src"] == s]
    b.scatter([m["comp"] for m in sel], [m["cont"] for m in sel],
              s=7, color=SRCC[s], alpha=0.45, lw=0, label=s.lower())
b.add_patch(Rectangle((90, 0), 10, 5, fill=False, ec="black", lw=1.5, ls="--"))
nhq = sum(1 for m in mags if m["comp"] >= 90 and m["cont"] <= 5)
# Labelled near-complete, not MIMAG high quality, which also requires 5S, 16S
# and 23S rRNA genes and at least 18 tRNAs.
b.text(90.4, 4.55,
       "near-complete\n$\\geq$90%% complete, $\\leq$5%% contamination\n%d of %d MAGs (%.1f%%)"
       % (nhq, len(mags), 100.0 * nhq / len(mags)),
       fontsize=8.0, ha="left", va="top",
       bbox=dict(fc="white", ec="none", alpha=0.82, pad=1.5))
b.set_xlabel("CheckM completeness (%)")
b.set_ylabel("CheckM contamination (%)")
b.set_title("b   Genome quality", loc="left", fontweight="bold", fontsize=12.5)
b.legend(fontsize=8, frameon=False, loc="upper left")
b.grid(alpha=0.2, lw=0.5)
b.set_xlim(65, 101)
b.set_ylim(-0.4, 11.2)

c = ax[1][0]
fams = [f for f, _ in Counter(s["fam"] for s in sgbs).most_common(10)]
xm = np.array([sum(1 for m in mags if m["fam"] == f) for f in fams], dtype=float)
xs = np.array([sum(1 for s in sgbs if s["fam"] == f) for f in fams], dtype=float)
xw = np.array([sum(1 for s in sgbs if s["fam"] == f and s["wild"])
               for f in fams], dtype=float)
y = np.arange(len(fams))
hgt = 0.26
c.barh(y - hgt, xm, height=hgt, color="#C8C8C8", edgecolor="black", lw=0.5,
       label="MAGs")
c.barh(y, xs, height=hgt, color="#4C72B0", edgecolor="black", lw=0.5,
       label="SGBs (95% ANI)")
c.barh(y + hgt, xw, height=hgt, color="#2E7D32", edgecolor="black", lw=0.5,
       label="SGBs with a wild MAG")
for i in range(len(fams)):
    c.text(xm[i] + 8, y[i] - hgt, "%d" % int(xm[i]), va="center", fontsize=7.5)
    c.text(xs[i] + 8, y[i], "%d" % int(xs[i]), va="center", fontsize=7.5)
    c.text(xw[i] + 8, y[i] + hgt, "%d" % int(xw[i]), va="center", fontsize=7.5)
c.set_yticks(y)
c.set_yticklabels([f if f else "(no family)" for f in fams], fontsize=9)
c.invert_yaxis()
c.set_xlim(0, xm.max() * 1.16)
c.set_xlabel("count")
c.set_title("c   Dereplication by family", loc="left", fontweight="bold",
            fontsize=12.5)
c.legend(fontsize=8, frameon=False, loc="lower right")
c.grid(axis="x", alpha=0.2, lw=0.5)

d = ax[1][1]
if gunc:
    o = [g for g in gunc if g["ok"]]
    f_ = [g for g in gunc if not g["ok"]]
    d.scatter([g["rrs"] for g in o], [g["css"] for g in o], s=8,
              color="#4C72B0", alpha=0.30, lw=0, label="pass (%d)" % len(o))
    d.scatter([g["rrs"] for g in f_], [g["css"] for g in f_], s=18,
              color="#C44E52", alpha=0.9, lw=0.3, edgecolor="black",
              label="fail (%d)" % len(f_))
    d.axhline(0.45, color="black", ls="--", lw=1.2)
    d.axvline(0.5, color="#666666", ls=":", lw=1.1)
    d.set_xlabel("reference representation score")
    d.set_ylabel("clade separation score")
    d.set_title("d   Chimerism screen (GUNC)", loc="left", fontweight="bold",
                fontsize=12.5)
    d.legend(fontsize=8, frameon=False, loc="upper left")
    d.grid(alpha=0.2, lw=0.5)
    d.set_ylim(-0.05, 1.15)
    d.text(0.905, 0.462, "GUNC default CSS 0.45", fontsize=8,
           ha="right", va="bottom", color="#333333",
           bbox=dict(fc="white", ec="none", pad=1.2))
    d.text(0.508, 1.10, "RRS 0.5", fontsize=8, ha="left", va="top",
           color="#333333")
    rr = np.array([g["rrs"] for g in gunc])
    d.text(0.97, 0.97, "median RRS %.2f\n%.1f%% below 0.5\ndetection is conservative"
           % (np.median(rr), 100.0 * (rr < 0.5).mean()),
           transform=d.transAxes, ha="right", va="top", fontsize=8.5,
           bbox=dict(fc="white", ec="#999999", lw=0.5))
else:
    d.text(0.5, 0.5, "GUNC audit not found", ha="center")

fig.tight_layout()
fig.savefig(STEM + ".png", dpi=300)
fig.savefig(STEM + ".pdf")
print("wrote", STEM + ".png")
print()
print("PANEL A UNITS:")
print("  animals (sample_id_base)  all %d | wild %d" % (nA, wA))
print("  libraries (sample_id_full) all %d | wild %d" % (nR, wR))
print("  host taxa                  all %d | wild %d" % (nh, wh))
print()
print("PANEL C CHECK, top families:")
for i, f in enumerate(fams[:4]):
    print("  %-22s MAGs %4d | SGBs %4d | wild SGBs %4d"
          % (f, int(xm[i]), int(xs[i]), int(xw[i])))
print("DONE_FIG1_V2")
