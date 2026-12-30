#!/usr/bin/env python3
# Figure 4 is drawn: recovery of tRNA and rRNA genes against their length.
# Source: /bigdata/stajichlab/lshad003/ruminococcaceae-agent/scripts/fig_feature_length_ratio.py (V3)
# Reads:  results/rrna_trna_catalog_per_genome_merged.tsv, results/rrna_trna_refs_per_genome.tsv
# Output: results/figures/Figure_feature_length_ratio.pdf and .png
#
# The catalog side is all 1,171 SGB representatives. The reference side is the GTDB r220
# Ruminococcaceae genomes. Table S3 has both, and the Ruminococcaceae of the catalog alone.
"""
Ratio of catalog to reference feature recovery against feature length.
Recomputed from the per-genome parse files. rRNA status is three-state
(complete, partial, absent); only complete counts as recovered, and the
partial fraction is reported separately since a partial hit is a gene
truncated by a contig boundary.
Refuses to overwrite an existing figure.
"""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"
CAT = os.path.join(BASE, "results/rrna_trna_catalog_per_genome_merged.tsv")
REF = os.path.join(BASE, "results/rrna_trna_refs_per_genome.tsv")
OUTD = os.path.join(BASE, "results/figures")
STEM = os.path.join(OUTD, "Figure_feature_length_ratio")

FEATURES = [("tRNA", "aa18", 76, "trnascan_ok", "bool"),
            ("5S", "s5", 120, "barrnap_ok", "state"),
            ("16S", "s16", 1540, "barrnap_ok", "state"),
            ("23S", "s23", 2900, "barrnap_ok", "state")]

for e in ("pdf", "png"):
    if os.path.exists(STEM + "." + e):
        sys.exit("REFUSING TO OVERWRITE %s.%s" % (STEM, e))
if not os.path.isdir(OUTD):
    os.makedirs(OUTD)


def load(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    return {n: i for i, n in enumerate(hdr)}, rows


def gate_ok(v):
    v = v.strip().lower()
    if v in ("1", "true", "yes", "t", "y"):
        return True
    try:
        return float(v) > 0
    except ValueError:
        return False


def counts(ix, rows, col, gate, kind):
    tot = comp = part = 0
    for r in rows:
        if not gate_ok(r[ix[gate]]):
            continue
        tot += 1
        v = r[ix[col]].strip().lower()
        if kind == "bool":
            if gate_ok(v):
                comp += 1
        else:
            if v == "complete":
                comp += 1
            elif v == "partial":
                part += 1
    return comp, part, tot


ic, rc = load(CAT)
ir, rr = load(REF)
print("catalog rows %d, reference rows %d" % (len(rc), len(rr)))

pts = []
print("")
print("%-8s %6s %18s %18s %8s" % ("feature", "bp", "catalog complete",
                                  "reference complete", "ratio"))
for name, col, bp, gate, kind in FEATURES:
    cc, cp, ct = counts(ic, rc, col, gate, kind)
    rcp, rp, rt = counts(ir, rr, col, gate, kind)
    c = 100.0 * cc / ct
    r = 100.0 * rcp / rt
    if r == 0:
        sys.exit("REFERENCE RECOVERY IS ZERO FOR %s, NOT PLOTTING" % name)
    print("%-8s %6d %8d/%-4d %5.1f%% %8d/%-4d %5.1f%% %8.3f"
          % (name, bp, cc, ct, c, rcp, rt, r, c / r))
    if kind == "state":
        print("%-8s %6s partial: catalog %d (%.1f%%), reference %d (%.1f%%)"
              % ("", "", cp, 100.0 * cp / ct, rp, 100.0 * rp / rt))
    pts.append((name, bp, c, r, c / r))

fig, ax = plt.subplots(figsize=(7.4, 4.6))
x = [p[1] for p in pts]
y = [p[4] for p in pts]
ax.axhline(1.0, color="#666666", lw=1.1, ls="--", zorder=1)
ax.text(4900, 1.02, "equal recovery", fontsize=8.5, color="#666666",
        va="bottom", ha="right")
ax.plot(x, y, "o-", color="#b2182b", lw=2.2, ms=10,
        markeredgecolor="black", markeredgewidth=0.7, zorder=3)
for name, bp, c, r, ratio in pts:
    ax.annotate("%s\n%.2f" % (name, ratio), (bp, ratio),
                textcoords="offset points", xytext=(0, 14),
                ha="center", fontsize=9.5)
ax.set_xscale("log")
ax.set_xlim(50, 5200)
ax.set_ylim(0, 1.35)
ax.set_xlabel("approximate feature length (bp, log scale)", fontsize=10)
ax.set_ylabel("catalog / reference\ncomplete-recovery ratio", fontsize=10)
ax.grid(alpha=0.2, lw=0.5)
ax.tick_params(labelsize=9)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout()
for e in ("pdf", "png"):
    o = STEM + "." + e
    fig.savefig(o, dpi=250, bbox_inches="tight")
    print("wrote %s" % o)
plt.close(fig)

print("")
print("CAPTION REQUIREMENTS:")
print("  Report the raw percentages for both arms, since the plotted")
print("  quantity is derived.")
print("  rRNA detection is three-state; only complete counts as recovered.")
print("  Lengths are approximate typical bacterial feature lengths, plotted")
print("  to order the features, not as measured values.")
print("  Denominators are genomes on which the detection tool succeeded.")
print("  91.9 percent of the reference arm are themselves MAGs.")
print("  The tRNA rule counts Ile2 as isoleucine and fMet and iMet as")
print("  methionine; SeC, suppressor and undetermined tRNAs are excluded.")
# FIG_FEATURE_RATIO_V3
