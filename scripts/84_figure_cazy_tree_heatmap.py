# The CAZy family heatmap is drawn against a pruned subtree of the focal genomes.
# Source: /bigdata/stajichlab/lshad003/ruminococcaceae-agent/scripts/fig_cazy_tree_heatmap_v2.py
# Changed 2026-12-30: UBA866 UHM207.23041_R.bin.56, a lizard genome, is left out, and the
# test results come from the run without it (script 121). Draws only, tests nothing.
# Output: figures/Figure_cazy_tree_heatmap.pdf (Figure S3) and
#         results/amphibian_only/cazy_tree_heatmap_order.tsv
# It refuses to overwrite either file.
import os, sys, csv
from collections import Counter, OrderedDict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle, Patch
import dendropy

CLUSTER = "/bigdata/stajichlab/lshad003"
ROOT = os.environ.get("CH3_BASE", CLUSTER)          # changed only for tests
BASE = os.path.join(ROOT, "ruminococcaceae-agent")
REPO = os.path.join(ROOT, "herptile-bacillota-project")
TREE = os.path.join(BASE, "work/rep_tree/figure_tree.nwk")
META = os.path.join(BASE, "work/rep_tree/figure_tree_metadata_genus.tsv")
MTX  = os.path.join(BASE, "results/cazy_focal_family_matrix.tsv")
HAP  = os.path.join(REPO, "work/amphibian_only/happi_cazy_focal.tsv")
S9   = os.path.join(REPO, "tables/TableS9_cazy_significant_families.tsv")
FIG  = os.path.join(REPO, "figures/Figure_cazy_tree_heatmap.pdf")
OUTT = os.path.join(REPO, "results/amphibian_only/cazy_tree_heatmap_order.tsv")
DROP = "UHM207.23041_R.bin.56"
EXPECT = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
          ("UBA866", "amphibian"): 51, ("UBA866", "reference"): 10}
Q = 0.05

def die(m):
    print("")
    print("!" * 72)
    print("FAILED: " + m)
    print("!" * 72)
    sys.exit(1)

def norm(s):
    s = str(s).strip()
    return s.split("|")[-1] if "|" in s else s

def cls(f):
    for p in ("GH", "GT", "PL", "CE", "AA", "CBM"):
        if f.startswith(p):
            return p
    return "other"

print("=" * 72)
print("STEP 1  INPUTS")
print("=" * 72)
for p in (TREE, META, MTX, HAP, S9):
    if not os.path.exists(p):
        die("missing " + p)
for p in (FIG, OUTT):
    if os.path.exists(p):
        die("already exists, not overwriting " + p)
rows = list(csv.DictReader(open(MTX), delimiter="\t"))
if sum(r["genome_id"] == DROP for r in rows) != 1:
    die("expected exactly one row for " + DROP)
rows = [r for r in rows if r["genome_id"] != DROP]
cz = {r["genome_id"]: r for r in rows}
meta_cols = {"genome_id", "set", "genus", "arm", "clade", "total"}
allfams = [c for c in rows[0].keys() if c not in meta_cols
           and any(int(r[c]) > 0 for r in rows)]
print("  genomes: %d   families detected: %d" % (len(cz), len(allfams)))
print("  by set: %s" % dict(Counter(r["set"] for r in rows)))

hp = list(csv.DictReader(open(HAP), delimiter="\t"))
tested = {r["family"] for r in hp}
sig, direction = {}, {}
for r in hp:
    if r["q"] not in ("", "NA") and float(r["q"]) < Q:
        sig[r["family"]] = float(r["q"])
        direction[r["family"]] = 1 if float(r["diff"]) > 0 else -1
print("  tested: %d   significant at q<%.2f: %d" % (len(tested), Q, len(sig)))
print("    amphibian-higher %d   reference-higher %d"
      % (sum(1 for v in direction.values() if v > 0),
         sum(1 for v in direction.values() if v < 0)))

s9 = {r["family"]: (1 if r["direction"] == "amphibian_higher" else -1)
      for r in csv.DictReader(open(S9), delimiter="\t")}
if s9 != direction:
    die("the significant families or their directions differ from Table S9")
if not tested <= set(allfams):
    die("a tested family is not in the matrix")
print("  same families and directions as Table S9")

focal = [g for g in cz if cz[g]["set"] == "focal125"]
unass = [g for g in cz if cz[g]["set"] == "unassigned_clade"]
got = Counter((cz[g]["genus"], cz[g]["arm"]) for g in focal
              if cz[g]["arm"] in ("amphibian", "reference"))
if dict(got) != EXPECT:
    die("tested genomes are %s, expected %s" % (dict(got), EXPECT))
n_tested = sum(got.values())
other = [g for g in focal if cz[g]["arm"] not in ("amphibian", "reference")]
if len(other) != 1 or cz[other[0]]["arm"] != "endotherm":
    die("expected one endotherm-labelled genome, found %s" % other)
print("  tested genomes: %d" % n_tested)
print("  focal set without the lizard genome: %d   unassigned_clade: %d" % (len(focal), len(unass)))

print("")
print("=" * 72)
print("STEP 2  COLUMN ORDER")
print("=" * 72)
prev_all = {f: sum(1 for g in cz if int(cz[g][f]) > 0) for f in allfams}
def rank(f):
    s = 0 if f in sig and direction[f] > 0 else (2 if f in sig else 1)
    return (s, cls(f), -prev_all[f], f)
fams = sorted(allfams, key=rank)
print("  columns ordered: amphibian-higher, then untested/ns, then reference-higher")
print("  by class: %s" % dict(Counter(cls(f) for f in fams).most_common()))
print("  NOT tested (too rare or near-universal): %d" % len(set(allfams) - tested))

print("")
print("=" * 72)
print("STEP 3  PRUNE TO THE FOCAL SET ONLY")
print("=" * 72)
mrows = list(csv.DictReader(open(META), delimiter="\t"))
tipof = {norm(r["genome"]): r["tip"].strip() for r in mrows}
want = {g: tipof[g] for g in focal if g in tipof}
if len(want) != len(focal):
    die("not every focal genome has a tip")
tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True)
tree.retain_taxa_with_labels(list(want.values()))
tree.ladderize(ascending=True)
tree.calc_node_root_distances(return_leaf_distances_only=False)
leaves = list(tree.leaf_node_iter())
labels = [nd.taxon.label for nd in leaves if nd.taxon is not None]
n = len(labels)
print("  pruned tips: %d" % n)
print("  THE UNASSIGNED CLADES ARE NOT ON THIS TREE. In v1 they were, and")
print("  pruning collapsed 8 clades with different sisters into one apparent")
print("  block. They are drawn as a separate panel below instead.")
tip2g = {v: k for k, v in want.items()}

M = np.zeros((n, len(fams)), dtype=np.int8)
for i, L in enumerate(labels):
    r = cz[tip2g[L]]
    for j, f in enumerate(fams):
        M[i, j] = 1 if int(r[f]) > 0 else 0
print("  focal matrix: %d x %d   density %.3f" % (M.shape[0], M.shape[1], M.mean()))

unass.sort(key=lambda g: (cz[g]["clade"] == "singleton", cz[g]["clade"], g))
U = np.zeros((len(unass), len(fams)), dtype=np.int8)
for i, g in enumerate(unass):
    for j, f in enumerate(fams):
        U[i, j] = 1 if int(cz[g][f]) > 0 else 0
print("  unassigned matrix: %d x %d   density %.3f" % (U.shape[0], U.shape[1], U.mean()))

ypos = {}
for i, nd in enumerate(leaves):
    ypos[nd] = float(i)
for nd in tree.postorder_node_iter():
    if not nd.is_leaf():
        k = list(nd.child_node_iter())
        ypos[nd] = sum(ypos[c] for c in k) / float(len(k))
segs = []
for nd in tree.preorder_node_iter():
    p = nd.parent_node
    if p is not None:
        x0 = p.root_distance or 0.0
        segs.append([(x0, ypos[nd]), (nd.root_distance or x0, ypos[nd])])
for nd in tree.preorder_node_iter():
    k = list(nd.child_node_iter())
    if k:
        x = nd.root_distance or 0.0
        ys = [ypos[c] for c in k]
        segs.append([(x, min(ys)), (x, max(ys))])
xmax = max((nd.root_distance or 0.0) for nd in tree.preorder_node_iter())

ARM = {"amphibian": "#2c6fbb", "reference": "#c1440e", "endotherm": "#000000"}   # as in Figure 5
GEN = {"Anaerotruncus": "#1b7837", "UBA866": "#a6dba0"}
CLADE = ["#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462",
         "#b3de69", "#fccde5"]

# Panel heights are proportional to row count so that a row in the focal
# block and a row in the unassigned block are drawn at the same height.
N_TOP, N_BOT = M.shape[0], U.shape[0]
ROW_IN = 0.105
GAP_IN = 1.45
MARGIN_TOP_IN, MARGIN_BOT_IN = 1.9, 1.6
FIG_W = 19.0
FIG_H = (MARGIN_BOT_IN + N_BOT * ROW_IN + GAP_IN
         + N_TOP * ROW_IN + MARGIN_TOP_IN)

fig = plt.figure(figsize=(FIG_W, FIG_H))
H_TOP_FRAC = (N_TOP * ROW_IN) / FIG_H
H_BOT_FRAC = (N_BOT * ROW_IN) / FIG_H
HBOT = MARGIN_BOT_IN / FIG_H
HTOP = HBOT + H_BOT_FRAC + (GAP_IN / FIG_H)
TL, TW, CW, GP = 0.040, 0.155, 0.011, 0.003
HX, HW = TL + TW + 0.010 + 2 * (CW + GP), 0.60
print("layout: %d top rows, %d bottom rows, figure %.1f x %.1f inches"
      % (N_TOP, N_BOT, FIG_W, FIG_H))

ax = fig.add_axes([TL, HTOP, TW, H_TOP_FRAC])
ax.add_collection(LineCollection(segs, colors="#3a3a3a", linewidths=0.45))
ax.set_xlim(-0.01 * xmax, xmax * 1.02)
ax.set_ylim(-0.5, n - 0.5)      # same row edges as the heatmap
ax.invert_yaxis()
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_yticks([])
ax.tick_params(axis="x", labelsize=8)
ax.set_xlabel("substitutions per site (bac120 subtree)", fontsize=8)

x = TL + TW + 0.010
for name, fn in [("group", lambda L: ARM[cz[tip2g[L]]["arm"]]),
                 ("genus", lambda L: GEN[cz[tip2g[L]]["genus"]])]:
    a2 = fig.add_axes([x, HTOP, CW, H_TOP_FRAC])
    for i, L in enumerate(labels):
        a2.add_patch(Rectangle((0, i), 1, 1, facecolor=fn(L), edgecolor="none"))
    a2.set_xlim(0, 1)
    a2.set_ylim(0, n)
    a2.invert_yaxis()
    a2.set_xticks([])
    a2.set_yticks([])
    for s in ("top", "right", "left", "bottom"):
        a2.spines[s].set_visible(False)
    a2.text(0.5, -0.004, name, transform=a2.transAxes, fontsize=7.5,
            rotation=90, ha="center", va="top")
    x += CW + GP

cmap = matplotlib.colors.ListedColormap(["#ececec", "#3a3a3a"])
axh = fig.add_axes([HX, HTOP, HW, H_TOP_FRAC])
axh.imshow(M, aspect="auto", interpolation="nearest", vmin=0, vmax=1, cmap=cmap)
STEP_A = max(1, len(fams) // 90)
axh.set_xticks(range(0, len(fams), STEP_A))
axh.set_xticklabels([fams[k] for k in range(0, len(fams), STEP_A)],
                    rotation=90, fontsize=5.5)
axh.set_yticks([])
axh.set_title("a   %d focal genomes, Anaerotruncus and UBA866. The %d amphibian and reference genomes are tested; "
              "the endotherm-labelled genome is drawn but not tested." % (M.shape[0], n_tested),
              loc="left", fontsize=11, fontweight="bold")
for s in ("top", "right", "left", "bottom"):
    axh.spines[s].set_visible(False)

axm = fig.add_axes([HX, HTOP - (0.80 / FIG_H), HW, 0.18 / FIG_H])
for j, f in enumerate(fams):
    c = ARM["amphibian"] if f in sig and direction[f] > 0 else \
        (ARM["reference"] if f in sig else ("#bdbdbd" if f in tested else "#ffffff"))
    axm.add_patch(Rectangle((j, 0), 1, 1, facecolor=c, edgecolor="none"))
axm.set_xlim(0, len(fams))
axm.set_ylim(0, 1)
axm.set_xticks([])
axm.set_yticks([])
for s in ("top", "right", "left", "bottom"):
    axm.spines[s].set_visible(False)
axm.text(-0.004, 0.5, "test", transform=axm.transAxes, fontsize=7.5,
         rotation=0, ha="right", va="center")

axu = fig.add_axes([HX, HBOT, HW, H_BOT_FRAC])
axu.imshow(U, aspect="auto", interpolation="nearest", vmin=0, vmax=1, cmap=cmap)
axu.set_yticks([])
step = max(1, len(fams) // 90)
axu.set_xticks(range(0, len(fams), step))
axu.set_xticklabels([fams[k] for k in range(0, len(fams), step)],
                    rotation=90, fontsize=5.5)
for s in ("top", "right", "left", "bottom"):
    axu.spines[s].set_visible(False)
axu.set_title("b   %d genus-unassigned genomes, DESCRIPTIVE ONLY, not tested. "
              "Row order is by clade, NOT phylogeny: these 8 clades sit in "
              "different parts of the family tree with different sister genera." % len(unass),
              loc="left", fontsize=10, fontweight="bold")
axu.set_xlabel("%d CAZy families detected across all %d genomes, ordered: "
               "amphibian-higher, untested or not significant, reference-higher"
               % (len(fams), len(cz)), fontsize=9)

axc = fig.add_axes([HX - (CW + GP), HBOT, CW, H_BOT_FRAC])
for i, g in enumerate(unass):
    c = cz[g]["clade"]
    if c == "singleton":
        col = "#000000"
    else:
        try:
            col = CLADE[(int(c) - 1) % len(CLADE)]
        except Exception:
            col = "#ffffff"
    axc.add_patch(Rectangle((0, i), 1, 1, facecolor=col, edgecolor="none"))
axc.set_xlim(0, 1)
axc.set_ylim(0, len(unass))
axc.invert_yaxis()
axc.set_xticks([])
axc.set_yticks([])
for s in ("top", "right", "left", "bottom"):
    axc.spines[s].set_visible(False)
axc.text(0.5, -0.004, "clade", transform=axc.transAxes, fontsize=7.5,
         rotation=90, ha="center", va="top")

h = [Patch(facecolor=ARM["amphibian"], label="amphibian"),
     Patch(facecolor=ARM["reference"], label="reference"),
     Patch(facecolor=ARM["endotherm"], label="endotherm-labelled, not tested"),
     Patch(facecolor=GEN["Anaerotruncus"], label="Anaerotruncus"),
     Patch(facecolor=GEN["UBA866"], label="UBA866 / Paludihabitans"),
     Patch(facecolor="#3a3a3a", label="family detected"),
     Patch(facecolor="#ececec", label="family not detected"),
     Patch(facecolor=ARM["amphibian"], label="q<0.05, higher in amphibian (%d)"
           % sum(1 for v in direction.values() if v > 0)),
     Patch(facecolor=ARM["reference"], label="q<0.05, higher in reference (%d)"
           % sum(1 for v in direction.values() if v < 0)),
     Patch(facecolor="#bdbdbd", label="tested, not significant (%d)"
           % (len(tested) - len(sig))),
     Patch(facecolor="#ffffff", edgecolor="#999999",
           label="not tested, too rare or near-universal (%d)"
           % (len(fams) - len(tested)))]
fig.legend(handles=h, loc="upper left",
           bbox_to_anchor=(TL, HTOP + H_TOP_FRAC + (1.32 / FIG_H)),
           frameon=False, fontsize=8.5, ncol=4)
fig.suptitle("CAZy family presence: within-genus amphibian versus reference contrast, "
             "all %d detected families" % len(fams), fontsize=13, x=TL, ha="left",
             y=HTOP + H_TOP_FRAC + (1.65 / FIG_H))

fig.savefig(FIG, bbox_inches="tight")
print("  wrote " + FIG)
if os.environ.get("CH3_BASE"):
    fig.savefig(FIG[:-4] + ".png", dpi=110, bbox_inches="tight")
plt.close(fig)

with open(OUTT, "w") as fh:
    fh.write("panel\torder\tgenome_id\tset\tarm\tgenus\tclade\tn_families\n")
    for i, L in enumerate(labels):
        r = cz[tip2g[L]]
        fh.write("a\t%d\t%s\t%s\t%s\t%s\t%s\t%d\n"
                 % (i, tip2g[L], r["set"], r["arm"], r["genus"], r["clade"],
                    int(M[i].sum())))
    for i, g in enumerate(unass):
        r = cz[g]
        fh.write("b\t%d\t%s\t%s\t%s\t%s\t%s\t%d\n"
                 % (i, g, r["set"], r["arm"], r["genus"], r["clade"],
                    int(U[i].sum())))
print("  wrote " + OUTT)

print("")
print("=" * 72)
print("CAPTION REQUIREMENTS")
print("=" * 72)
print("  1. THE TEST IS WITHIN GENUS. Model is presence ~ amphibian + genus,")
print("     so genus is adjusted for and the amphibian term is the contrast:")
print("     %d vs %d in Anaerotruncus, %d vs %d in UBA866." % tuple(EXPECT.values()))
print("  2. Only these two genera have amphibian and reference genomes")
print("     phylogenetically interleaved (Slatkin-Maddison, >=5 transitions).")
print("     Elsewhere host and lineage are the same variable.")
print("  3. Panel a is a PRUNED SUBTREE, not a new inference.")
print("  4. Panel b rows are NOT phylogenetically ordered and the clades are")
print("     NOT sister to the focal genera. Sisters are Hydrogenoanaerobacterium,")
print("     Faecivivens, Harryflintia, Avimicrobium and UBA1405.")
print("  5. All %d detected families are shown. %d were tested; the rest were" % (len(fams), len(tested)))
print("     too rare or near-universal to fit.")
print("  6. dbCAN v13.0, i-Evalue < 1e-15, coverage > 0.35. ")
print("  7. Presence/absence, not copy number.")
print("")
print("FIG_CAZY_TREE_HEATMAP_V3_20261230 COMPLETE")
# FIG_CAZY_TREE_HEATMAP_V3_20261230
