#!/usr/bin/env python3
# GGDEF/EAL proteins and their domain combinations are drawn per genome with the adjusted ratios.
# Output: figures/Figure_cdg_counts.pdf
"""Reads only results/amphibian_only/, so it runs from a clone of this repository.

Panels A and B: one point per position, area = genomes at that position (all
hits). Shading = protein numbers seen in both groups among genomes with at
least 2 proteins. Panel C: adjusted ratios from script 120 with 95% intervals.
"""
import csv
import os
import sys
from collections import Counter
from decimal import ROUND_HALF_UP, Decimal

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "results/amphibian_only")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "figures/Figure_cdg_counts.pdf")
EXPECT = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
          ("UBA866", "amphibian"): 51, ("UBA866", "reference"): 10}
LOOK = {"amphibian": ("#2c6fbb", "o"), "reference": ("#c1440e", "D")}     # colors of Figure 5
SIZE = 15

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.7, "pdf.fonttype": 42})


def read(name):
    with open(os.path.join(RES, name), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rows = [r for r in read("cdg_protein_counts_genomes.tsv") if r["filter"] == "all_hits"]
if dict(Counter((r["genus"], r["group"]) for r in rows)) != EXPECT:
    sys.exit("STOP: the genomes are not the 97 amphibian and 26 reference genomes expected")
fits = {(r["question"], r["filter"]): r for r in read("cdg_protein_counts.tsv")
        if r["model"] == "genus+host+completeness"}

fig = plt.figure(figsize=(7.2, 5.1))
top = fig.add_gridspec(1, 2, left=0.075, right=0.985, top=0.90, bottom=0.46, wspace=0.12)
first = None
for k, (genus, name) in enumerate((("Anaerotruncus", "Anaerotruncus"), ("UBA866", "Paludihabitans"))):
    ax = fig.add_subplot(top[0, k], sharex=first, sharey=first)
    first = first or ax
    mine = {h: [(int(r["proteins"]), int(r["kinds"])) for r in rows if (r["genus"], r["group"]) == (genus, h)]
            for h in LOOK}
    usable = {h: [p for p, _ in v if p >= 2] for h, v in mine.items()}
    lo, hi = max(min(v) for v in usable.values()), min(max(v) for v in usable.values())
    ax.axvspan(lo - 0.5, hi + 0.5, color="#e6e6e6", lw=0, zorder=0)
    inside = {}
    for h, (color, marker) in LOOK.items():
        at = Counter(mine[h])
        ax.scatter([p for p, _ in at], [q for _, q in at], s=[SIZE * c for c in at.values()], c=color, marker=marker,
                   edgecolors="white", linewidths=0.5, alpha=0.9, zorder=3)
        inside[h] = sum(lo <= p <= hi for p in usable[h])
        if inside[h] != sum(r["inside_shared_range"] == "1" for r in rows if (r["genus"], r["group"]) == (genus, h)):
            sys.exit("STOP: shared range differs from script 120")
    ax.set_xlim(-2, 62)
    ax.set_ylim(-1.2, 26)
    ax.set_xlabel("GGDEF/EAL proteins per genome")
    ax.text(-0.08 if k else -0.15, 1.04, "AB"[k], transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.set_title(name, fontsize=8.5, style="italic", loc="left")
    ax.text(0.985, 0.02, "shared range %d to %d proteins\n%d of %d amphibian genomes\n%d of %d reference genomes" % (
        lo, hi, inside["amphibian"], len(mine["amphibian"]), inside["reference"], len(mine["reference"])),
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7, linespacing=1.2)
    if k:
        ax.tick_params(labelleft=False)
    else:
        ax.set_ylabel("Distinct domain combinations")
    print(genus, "shared", lo, hi, inside, "largest point", max(max(Counter(v).values()) for v in mine.values()))

h = [plt.scatter([], [], s=SIZE * 1.6, c=c, marker=m, edgecolors="white", linewidths=0.5) for c, m in LOOK.values()]
h += [plt.Rectangle((0, 0), 1, 1, fc="#e6e6e6", lw=0)]
h += [plt.scatter([], [], s=SIZE * c, c="#777777", marker="o", edgecolors="white", linewidths=0.5) for c in (1, 2, 3)]
fig.legend(h, ["amphibian (n = 97)", "GTDB reference (n = 26)", "shared range", "1 genome", "2", "3"],
           loc="upper center", ncol=6, frameon=False, bbox_to_anchor=(0.53, 1.0), columnspacing=1.5, handletextpad=0.5)

ax = fig.add_axes([0.40, 0.085, 0.38, 0.235])
LINES = (("number", "all_hits", "Proteins, all"), ("number", "complete_nonoverlap", "Proteins, strict filter"),
         ("kinds", "all_hits", "Domain combinations, all"),
         ("kinds", "complete_nonoverlap", "Domain combinations, strict filter"))
for i, (q, flt, label) in enumerate(LINES):
    texts = tuple(Decimal(fits[(q, flt)][c]).quantize(Decimal("0.01"), ROUND_HALF_UP)
                  for c in ("ratio", "ratio_low", "ratio_high"))
    m, lo, hi = (float(fits[(q, flt)][c]) for c in ("ratio", "ratio_low", "ratio_high"))
    ax.plot([lo, hi], [i, i], color="#222222", lw=1.3)
    ax.plot(m, i, "o", ms=5, mfc="#222222" if flt == "all_hits" else "white", mec="#222222", mew=1.1)
    ax.text(-0.03, i, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
    ax.text(1.03, i, "%s (%s to %s)" % texts, transform=ax.get_yaxis_transform(), va="center")
ax.axvline(1, color="#777777", lw=0.9, ls="--")
ax.set_xlim(0.7, 5.5)
ax.set_ylim(3.6, -0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([1, 2, 3, 4, 5])
ax.set_xlabel("Adjusted ratio of count + 1, amphibian to reference (95% CI)")
fig.text(0.02, 0.345, "C", fontsize=10, fontweight="bold")
fig.savefig(OUT, dpi=300)
print("wrote " + OUT)
