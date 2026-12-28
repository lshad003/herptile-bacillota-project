#!/usr/bin/env python3
# The Kdp potassium transport locus is checked gene by gene in the two focal genera.
# Output: results/kdp_focal_check.tsv, with _summary and _provenance tables beside it
"""Kdp potassium transport check in Anaerotruncus and Paludihabitans (UBA866 in
GTDB r220), 98 amphibian and 26 reference genomes.

QUESTION
  R8 found COG2060 (kdpA) and COG2216 (kdpB) more common in amphibian genomes.
  Those are orthologous-group labels carried over from cluster representatives.
  Before the text says "potassium transport": are the genes really kdpA and
  kdpB, does the difference hold in each genus, is the whole pump there, are
  the genes next to each other, and does it hold after relatedness?

THIS FOLLOWS UP A RESULT ALREADY SEEN in the same genomes. It checks that
result. It is not an independent discovery.

EVIDENCE, all from files that already exist (nothing is searched again)
  KofamScan calls above the per-KO threshold, on every protein of each genome:
    kdpA K01546, kdpB K01547, kdpC K01548, kdpD K07646, kdpE K07667
  Pfam 38.2 at gathering thresholds: KdpA PF03814, KdpC PF02669, KdpF PF09604.
  Pfam has no family specific to kdpB (it is a P-type ATPase), so kdpB rests
  on KofamScan and on its neighbours.
  Gene order, strand and contig ends from the Prodigal protein headers.

WHAT "CORE" MEANS HERE
  The transporter is KdpFABC. This script scores the KdpABC core, three genes.
  It does not test recovery of the whole KdpFABC complex.
  kdpF (K01545 or Pfam PF09604) is looked for and reported, never required.
  It is about 30 residues, at the lower limit of what Prodigal calls, so not
  finding it says nothing about whether the genome has it. A genome without a
  call gets NA in the table, never 0.
  kdpD and kdpE are the sensor and regulator, not part of the transporter, and
  some Bacillota control kdpFABC without them, through a c-di-AMP riboswitch
  (Bacillus thuringiensis, PMC6488665). They are reported, not required.

ONE OPTION
  --check-only  confirms the kdpF identifiers in the installed KEGG and Pfam
                databases and stops. The full run does the same check first.

Reads   ruminococcaceae-agent/work/ (annot_154, cazy_focal, focal_genus_pangenome, rep_tree)
        /srv/projects/db KEGG 97.0 ko_list and Pfam 38.2 Pfam-A.hmm (identifiers only)
Writes  herptile-bacillota-project/results/kdp_focal_check.tsv (one row per genome)
        and _summary, _provenance (checksums, versions, commit)
One thread, a few minutes, under 1 GB of memory. Submits nothing.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"          # must come before numpy on the login nodes
import hashlib
import platform
import re
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
import scipy
from scipy import stats
import dendropy

ROOT = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"        # data, read only
REPO = "/bigdata/stajichlab/lshad003/herptile-bacillota-project"   # outputs
DB = "/srv/projects/db"                                            # installed databases
KOLIST = os.path.join(DB, "KEGG/97.0/ko_list")
KOPROF = os.path.join(DB, "KEGG/97.0/profiles")
PFAMDB = os.path.join(DB, "pfam/2026-01-27-Pfam38.2/Pfam-A.hmm")
WORK = os.path.join(ROOT, "work/focal_genus_pangenome")
PRES = os.path.join(WORK, "matrices/presence_og_bacteria.tsv")
UNIT = os.path.join(WORK, "matrices/unit_metadata.tsv")
GDIR = os.path.join(WORK, "genomes")
TARGETS = os.path.join(ROOT, "work/cazy_focal/cazy_targets.tsv")
KODIR = os.path.join(ROOT, "work/annot_154/kofam")
PFDIR = os.path.join(ROOT, "work/annot_154/pfam")
TREE = os.path.join(ROOT, "work/rep_tree/figure_tree.nwk")
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(REPO, "results/kdp_focal_check.tsv")
OUT_SUM = os.path.join(REPO, "results/kdp_focal_check_summary.tsv")
OUT_PROV = os.path.join(REPO, "results/kdp_focal_check_provenance.tsv")

GENERA = ["Anaerotruncus", "UBA866"]
EXPECT_CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
                ("UBA866", "amphibian"): 52, ("UBA866", "reference"): 10}
EXPECT_TIPS = 1652
AMPH_ARMS = {"herptile", "ehi_amphibian"}

KO = {"K01545": "kdpF", "K01546": "kdpA", "K01547": "kdpB", "K01548": "kdpC", "K07646": "kdpD", "K07667": "kdpE"}
GENES = ["kdpF", "kdpA", "kdpB", "kdpC", "kdpD", "kdpE"]
CORE = ["kdpA", "kdpB", "kdpC"]
PFAM = {"PF03814": "kdpA", "PF02669": "kdpC", "PF09604": "kdpF"}
PFAM_NAME = {"PF03814": "KdpA", "PF02669": "KdpC"}
COG = {"kdpA": "COG2060", "kdpB": "COG2216", "kdpC": "COG2156"}
R8 = {"COG2060": (0.867, 0.308), "COG2216": (0.857, 0.308), "COG2156": (0.806, 0.308)}
GAP = 3              # neighbours: gene index at most this far apart, same strand
EDGE = 3             # a locus this close to a contig end may be cut off
ALPHA = 0.05         # relatedness test, one planned test
FISHER = 0.05 / 2    # one test per genus
AGREE = 0.90
WHOLE = 0.80
POWER = 0.80
LAMBDAS = np.linspace(0.0, 1.0, 51)
N_SIM_GENES = 10000
CALIBRATE = 0.75     # the cutoff is set at this share of the nominal rate
SEED = 20261225

RULES = """RULES FIXED BEFORE THIS RUN
  1. IDENTITY holds if, among KofamScan kdpA and kdpC proteins, at least 90%
     carry the matching Pfam family; among kdpA, kdpB and kdpC proteins, at
     least 90% have that KO as their best scoring call; and at least 90% of
     genomes agree with R8 on carrying COG2060 and COG2216.
     If it fails, no Kdp claim is made and the other verdicts do not count.
  2. EACH GENUS holds if a genome carrying kdpA, kdpB and kdpC is more common
     in amphibian than reference with Fisher p < 0.025 in each genus alone.
  3. CORE LOCUS holds if, among amphibian loci with kdpA or kdpB that lie at least
     3 genes from both contig ends, at least 80% have kdpA, kdpB and kdpC
     within 3 genes of each other on one strand. Fewer than 10 such loci:
     CANNOT BE JUDGED. Loci near a contig end are counted apart, because a
     broken assembly can hide a gene.
  4. RELATEDNESS holds if the host coefficient (same model as script 116) for
     the share of kdpA, kdpB, kdpC present is positive, below the simulated p
     cutoff, and positive in each genus. The cutoff starts at 0.05 and is
     lowered until simulated false positives are at or below three quarters of
     that (0.0375), both with the three genes changing independently and with
     the locus moving as one unit. The rate at the final cutoff is measured
     again in 10,000 new simulations per cell, and none may exceed the nominal
     0.05. There is no tolerance above it.
     If rule 4 fails but the difference is positive at p < 0.05 without the
     tree: ASSOCIATION NOT DETECTED AFTER PHYLOGENETIC CORRECTION. That does
     not show that ancestry explains it, and power for one locus is low.
     Otherwise NO DIFFERENCE DETECTED. If adding log10 N50 loses it:
     FRAGMENTATION NOT EXCLUDED is added. If a new false positive rate is above
     0.05, this part is NOT TESTED.
  5. Wording. Rules 1, 2 and 3 all hold: "the KdpABC core genes are more
     prevalent in amphibian genomes of both genera". Add "after accounting for relatedness"
     only if rule 4 holds. Rule 2 or 3 fails: report the genes, not a system.
     Never "the KdpFABC complex", because kdpF is not required. Always a
     prevalence contrast, never an absence. Function, expression and
     any benefit to the host are not tested.
"""


def die(msg):
    print("\nSTOP: " + msg)
    sys.exit(1)


def read_tsv(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            rows.append(dict(zip(header, f)))
    return rows


def norm(s):
    return re.sub(r"[^A-Za-z0-9.\-]", "_", s)


def sha256(paths):
    h = hashlib.sha256()
    for p in paths:
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    return h.hexdigest()


def git(*args):
    r = subprocess.run(("git", "-C", REPO) + args, stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, universal_newlines=True)
    return r.stdout.strip() if r.returncode == 0 else "unknown"


def provenance(inputs):
    """What ran, on what. `inputs` maps a label to the files behind it."""
    me = os.path.abspath(__file__)
    rows = [("commit", git("rev-parse", "HEAD")),
            ("branch", git("rev-parse", "--abbrev-ref", "HEAD")),
            ("script_differs_from_commit", "yes" if git("status", "--porcelain", "--", me) else "no"),
            ("script_sha256", sha256([me])),
            ("command", " ".join(sys.argv)),
            ("host", platform.node()),
            ("python", platform.python_version()), ("numpy", np.__version__),
            ("scipy", scipy.__version__), ("dendropy", dendropy.__version__)]
    rows += [("sha256 " + k, sha256(v)) for k, v in inputs.items()]
    print("PROVENANCE")
    for k, v in rows:
        print("  %-34s %s" % (k, v))
    if rows[0][1] == "unknown":
        die("cannot read the git commit of " + REPO)
    if rows[2][1] == "yes":
        die("the script is not the committed version")
    print()
    return rows


def n50(path):
    lens = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                lens.append(0)
            elif lens:
                lens[-1] += len(line.strip())
    lens.sort(reverse=True)
    half, run = sum(lens) / 2.0, 0
    for x in lens:
        run += x
        if run >= half:
            return x
    return 0


# ------------------------------------------------------------------ tree
def genus_subtree(adj, tip_node, want, outside):
    """Hang the tree from a tip outside the genus, so the genus root is its
    stem whatever rooting the file has. Returns the genus MRCA, the children
    map, branch length to parent, and a preorder of nodes under the MRCA."""
    start = tip_node[outside]
    parent, blen, pre = {start: None}, {start: 0.0}, [start]
    for nd in pre:
        for other, length in adj[nd]:
            if other != parent[nd]:
                parent[other] = nd
                blen[other] = length
                pre.append(other)
    count = Counter(tip_node[t] for t in want)
    mrca = None
    for nd in reversed(pre):
        if count[nd] == len(want):
            mrca = nd
            break
        if parent[nd] is not None:
            count[parent[nd]] += count[nd]
    kids = defaultdict(list)
    for nd in pre:
        if parent[nd] is not None:
            kids[parent[nd]].append(nd)
    under = [mrca]
    for nd in under:
        under.extend(kids[nd])
    return mrca, kids, blen, under


def covariance(mrca, kids, blen, under, index):
    n = len(index)
    C, desc = np.zeros((n, n)), {}
    for nd in reversed(under):
        d = [index[nd]] if nd in index else []
        for k in kids[nd]:
            d += desc[k]
        desc[nd] = d
        if nd != mrca and d:
            C[np.ix_(d, d)] += blen[nd]
    return C / np.mean(np.diag(C))


def host_history(mrca, kids, under, state):
    """Fitch parsimony. Returns the number of host changes and one most
    parsimonious host state per node (ties follow the parent; reference at
    the root), used only to simulate genes that follow host."""
    up, score = {}, 0
    for nd in reversed(under):
        if nd in state:
            up[nd] = {state[nd]}
            continue
        ks = [up[k] for k in kids[nd] if up.get(k)]
        if not ks:
            up[nd] = None
            continue
        cur = ks[0]
        for s in ks[1:]:
            if cur & s:
                cur = cur & s
            else:
                cur = cur | s
                score += 1
        up[nd] = cur
    final = {mrca: min(up[mrca])}
    for nd in under:
        for k in kids[nd]:
            if up[k] is None or final[nd] in up[k]:
                final[k] = final[nd]
            else:
                final[k] = min(up[k])
    return score, final


def simulate_genes(sub, rate, p_amph, p_ref, n_genes, block, rng):
    """Set fraction for each genome in one genus, N_SIM_GENES replicates.
    Each gene is redrawn `rate` times on average over the genus tree, from the
    preference of the host on that branch. A share `block` of the genes is
    gained and lost as one unit; the rest change independently."""
    together = int(round(block * n_genes))
    weight = np.array([together] * (together > 0) + [1] * (n_genes - together)) / float(n_genes)
    mrca, kids, blen, under, index, hist = sub
    total = sum(blen[nd] for nd in under if nd != mrca)
    shape = (N_SIM_GENES, len(weight))
    want = {0: p_ref, 1: p_amph}
    st = {mrca: rng.random(shape) < want[hist[mrca]]}
    out = np.zeros((len(index), N_SIM_GENES))
    for nd in under:
        if nd in index:
            out[index[nd]] = st[nd] @ weight
        for k in kids[nd]:
            redraw = rng.random(shape) < 1 - np.exp(-rate * blen[k] / total)
            st[k] = np.where(redraw, rng.random(shape) < want[hist[k]], st[nd])
        del st[nd]
    return out


# ------------------------------------------------------------------- GLS
class GLS:
    """REML fit over a fixed lambda grid; Y may hold many responses at once."""

    def __init__(self, X, C, grid=LAMBDAS):
        self.n, self.p = X.shape
        self.grid, self.fits = grid, []
        for lam in grid:
            V = lam * C
            np.fill_diagonal(V, np.diag(C) + 1e-8)
            L = np.linalg.cholesky(V)
            W = np.linalg.inv(L)
            WX = W @ X
            XtXi = np.linalg.inv(WX.T @ WX)
            logdet = 2 * np.log(np.diag(L)).sum() - np.linalg.slogdet(XtXi)[1]
            self.fits.append((W, WX, XtXi, logdet))

    def fit(self, Y, col):
        Y = Y.reshape(self.n, -1)
        df = self.n - self.p
        best = np.full(Y.shape[1], -np.inf)
        beta, se, lam_hat, sd = (np.zeros(Y.shape[1]) for _ in range(4))
        for lam, (W, WX, XtXi, logdet) in zip(self.grid, self.fits):
            WY = W @ Y
            B = XtXi @ (WX.T @ WY)
            s2 = ((WY - WX @ B) ** 2).sum(0) / df
            ll = -0.5 * (df * np.log(s2 + 1e-300) + logdet)
            up = ll > best
            best[up] = ll[up]
            beta[up] = B[col][up]
            se[up] = np.sqrt(s2[up] * XtXi[col, col])
            lam_hat[up] = lam
            sd[up] = np.sqrt(s2[up])
        t = beta / np.where(se > 0, se, np.inf)
        return beta, se, 2 * stats.t.sf(np.abs(t), df), lam_hat, sd, df


def mde(se, df):
    return (stats.t.ppf(1 - CUT / 2, df) + stats.t.ppf(POWER, df)) * se


# ================================================================== inputs
print(RULES)
for p in (PRES, UNIT, TARGETS, TREE, TMETA):
    if not os.path.isfile(p):
        die("missing input " + p)
for p in (GDIR, KODIR, PFDIR, REPO):
    if not os.path.isdir(p):
        die("missing folder " + p)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
for p in (OUT, OUT_SUM, OUT_PROV):
    if os.path.exists(p):
        die("output exists, refusing to overwrite " + p)

fastas = sorted(os.path.join(GDIR, f) for f in os.listdir(GDIR) if f.endswith(".fna"))
focal = [t for t in read_tsv(TARGETS) if t["set"] == "focal125"]


def check_databases():
    """Do the installed databases call K01545 and PF09604 KdpF? Stops if not."""
    print("DATABASE CHECK, before any genome is read")
    for p in (KOLIST, PFAMDB):
        if not os.path.isfile(p):
            die("database file not found: " + p)
    kos = {r["knum"]: r for r in read_tsv(KOLIST) if r.get("knum") in KO}
    for k in KO:
        r = kos.get(k, {})
        print("  %s %s  threshold %-8s profile %-7s %s"
              % (k, KO[k], r.get("threshold", "none"),
                 "present" if os.path.isfile(os.path.join(KOPROF, k + ".hmm")) else "MISSING",
                 r.get("definition", "NOT IN ko_list")))
    if "kdpf" not in kos.get("K01545", {}).get("definition", "").lower():
        die("K01545 is not described as KdpF in " + KOLIST)
    if kos["K01545"]["threshold"].strip() in ("", "-"):
        print("  K01545 has no threshold, so KofamScan can never call it. Only Pfam can.")
    fams, cur = {}, {}
    with open(PFAMDB, errors="replace") as fh:
        for line in fh:
            if line[:4] in ("NAME", "ACC ", "DESC", "GA  "):
                cur[line[:4].strip()] = line[4:].strip()
            elif line[:2] == "//":
                acc = cur.get("ACC", "").split(".")[0]
                if acc in PFAM:
                    fams[acc] = cur
                    if len(fams) == len(PFAM):
                        break
                cur = {}
    for a in PFAM:
        c = fams.get(a, {})
        print("  %s %s  %-10s %-12s GA %-14s %s"
              % (a, PFAM[a], c.get("ACC", "NOT FOUND"), c.get("NAME", ""), c.get("GA", ""), c.get("DESC", "")))
    f = fams.get("PF09604", {})
    if "kdpf" not in (f.get("NAME", "") + " " + f.get("DESC", "")).lower():
        die("PF09604 is not described as KdpF in " + PFAMDB)
    # The same model version in the existing tables shows they came from this release.
    seen = {}
    for p in call_files(PFDIR, ".domtbl"):
        with open(p) as fh:
            for line in fh:
                if line[0] != "#" and "PF03814" in line:
                    seen[line.split(None, 5)[4]] = os.path.basename(p)
        if seen:
            break
    print("  PF03814 version in the existing Pfam tables: %s" % (", ".join(seen) or "no hit"))
    if set(seen) != {fams.get("PF03814", {}).get("ACC")}:
        die("the existing Pfam tables were not made with this Pfam release")
    print("  K01545 and PF09604 both confirmed as KdpF")




def call_files(folder, suffix):
    return sorted(p for p in (os.path.join(folder, t["genome_id"] + suffix) for t in focal)
                  if os.path.isfile(p))


check_databases()
if "--check-only" in sys.argv[1:]:
    print("CHECK ONLY, stopped before any genome was compared")
    sys.exit(0)
prov = provenance({"ko_list": [KOLIST], "cazy_targets.tsv": [TARGETS], "unit_metadata.tsv": [UNIT],
                   "presence_og_bacteria.tsv": [PRES], "figure_tree.nwk": [TREE],
                   "figure_tree_metadata_genus.tsv": [TMETA],
                   "focal kofam files, by name": call_files(KODIR, ".kofam.tsv"),
                   "focal pfam files, by name": call_files(PFDIR, ".domtbl"),
                   "focal proteomes, by name": sorted(t["proteome"] for t in focal
                                                      if os.path.isfile(t["proteome"])),
                   "%d genome fastas, by name" % len(fastas): fastas})

units = [u for u in read_tsv(UNIT) if u["group"] in ("amphibian", "reference")]
cells = Counter((u["genus"], u["group"]) for u in units)
print("INPUT CHECKS")
for k in sorted(EXPECT_CELLS):
    print("  %-14s %-10s %3d  expected %3d" % (k + (cells[k], EXPECT_CELLS[k])))
if dict(cells) != EXPECT_CELLS:
    die("genome counts differ from CHATINDEX R8")
units.sort(key=lambda u: (GENERA.index(u["genus"]), u["genome"]))
names = [u["genome"] for u in units]
comp = np.array([float(u["completeness"]) for u in units])
host = np.array([u["group"] == "amphibian" for u in units], float)
genus2 = np.array([u["genus"] == GENERA[1] for u in units], float)

target = {}
for t in focal:
    target[norm("%s__%s__%s" % (t["genus"], t["arm"], t["genome_id"]))] = t
lost = [g for g in names if norm(g) not in target]
if lost:
    die("%d genomes are not in cazy_targets.tsv, first: %s" % (len(lost), lost[0]))
fna = {norm(f[:-4]): os.path.join(GDIR, f) for f in os.listdir(GDIR) if f.endswith(".fna")}
lost = [g for g in names if norm(g) not in fna]
if lost:
    die("%d genomes have no staged fasta, first: %s" % (len(lost), lost[0]))
logn50 = np.log10([max(1, n50(fna[norm(g)])) for g in names])

tip_of = defaultdict(list)
for m in read_tsv(TMETA):
    if m["genus"] not in GENERA:
        continue
    if m["arm"] in AMPH_ARMS:
        grp, gid = "amphibian", m["genome"]
    elif m["arm"] == "gtdb_ref":
        grp, gid = "reference", m["tip"].split("|")[-1]
    else:
        continue
    tip_of[norm("%s__%s__%s" % (m["genus"], grp, gid))].append(m["tip"])
bad = [g for g in names if len(tip_of.get(norm(g), [])) != 1]
if bad:
    die("%d genomes do not match exactly one tree tip, first: %s" % (len(bad), bad[0]))

tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True,
                         rooting="force-unrooted")
adj, tip_node = defaultdict(list), {}
for nd in tree.preorder_node_iter():
    if nd.parent_node is not None:
        length = max(0.0, nd.edge.length or 0.0)
        adj[id(nd)].append((id(nd.parent_node), length))
        adj[id(nd.parent_node)].append((id(nd), length))
    if nd.is_leaf():
        tip_node[nd.taxon.label] = id(nd)
print("  tree tips %d  expected %d" % (len(tip_node), EXPECT_TIPS))
if len(tip_node) != EXPECT_TIPS:
    die("tree is not the one described in CHATINDEX")
tips = [tip_of[norm(g)][0] for g in names]
if any(t not in tip_node for t in tips):
    die("a genome is in the tree metadata but not in the tree")

n = len(names)
C = np.zeros((n, n))
gidx = {g: [i for i, u in enumerate(units) if u["genus"] == g] for g in GENERA}
subtree = {}
print("\nTREE WITHIN EACH GENUS")
node_tip = {v: k for k, v in tip_node.items()}
for g in GENERA:
    ix = gidx[g]
    other = GENERA[1 - GENERA.index(g)]
    mrca, kids, blen, under = genus_subtree(
        adj, tip_node, [tips[i] for i in ix], tips[gidx[other][0]])
    index = {tip_node[tips[i]]: k for k, i in enumerate(ix)}
    extra = [node_tip[x] for x in under if x in node_tip and x not in index]
    ntr, hist = host_history(mrca, kids, under, {tip_node[tips[i]]: int(host[i]) for i in ix})
    subtree[g] = (mrca, kids, blen, under, index, hist)
    C[np.ix_(ix, ix)] = covariance(mrca, kids, blen, under, index)
    print("  %-14s %d genomes, host transitions %d, other tips inside the clade %d"
          % (g, len(ix), ntr, len(extra)))
    if len(extra) > 5:
        die("%s is not close to a single clade in this tree" % g)
print("  CHATINDEX transitions: Anaerotruncus 7, UBA866 5, counted with one")
print("  extra endotherm genome that is not in the gene tables.")

one = np.ones(n)
comp_s = (comp - comp.mean()) / 10.0
n50_s = logn50 - logn50.mean()
X_main = np.c_[one, genus2, host, comp_s]
X_frag = np.c_[one, genus2, host, comp_s, n50_s]
HOST = 2

# =============================================== power, before any gene is read
print("\nPOWER ON THE REAL TREE for one locus, before any gene is read")
rng = np.random.default_rng(SEED)
main = GLS(X_main, C)
naive = GLS(X_main, C, np.array([0.0]))


def gene_p(models, block, rate, p_amph, p_ref, rng):
    Y = np.vstack([simulate_genes(subtree[g], rate, p_amph, p_ref, 3, block, rng) for g in GENERA])
    Y = Y[:, Y.std(0) > 0]
    return [m.fit(Y, HOST) for m in models]


CELLS = [(block, rate) for block in (0.0, 1.0) for rate in (5, 15, 40)]
CUT = ALPHA
for block, rate in CELLS:
    for pref in (0.5, 0.8):
        CUT = min(CUT, np.quantile(gene_p([main], block, rate, pref, pref, rng)[0][2], CALIBRATE * ALPHA))
print("  CUTOFF p < %.5f" % CUT)
print("  'block' 1 = kdpA, kdpB, kdpC gained and lost as one unit, 0 = independently.")
print("  'changes' = mean redraws per gene over a genus tree. False positives are at")
print("  the final cutoff, in NEW simulations that did not set it. Power: preference")
print("  0.87 amphibian and 0.31 reference, as in R8.")
print("  %-6s %8s %15s %16s %20s" % ("block", "changes", "false positive", "power at cutoff",
                                    "power, tree ignored"))
check, worst = np.random.default_rng(SEED + 1), 0.0
for block, rate in CELLS:
    fp = max(np.mean(gene_p([main], block, rate, pref, pref, check)[0][2] < CUT) for pref in (0.5, 0.8))
    worst = max(worst, fp)
    a, b = gene_p([main, naive], block, rate, 0.87, 0.31, check)
    print("  %-6.0f %8d %15.3f %16.2f %20.2f"
          % (block, rate, fp, np.mean((a[2] < CUT) & (a[0] > 0)),
             np.mean((b[2] < ALPHA) & (b[0] > 0))))
print("  highest false positive rate at the cutoff %.4f, limit %.2f" % (worst, ALPHA))

# =========================================================== read the calls
HEADER = re.compile(r"^>(\S+)_(\d+) # (\d+) # (\d+) # (-?1) #")


def read_genome(t):
    """kdp proteins of one genome: list of dicts, one per starred KO call."""
    gid = t["genome_id"]
    kof, pff = os.path.join(KODIR, gid + ".kofam.tsv"), os.path.join(PFDIR, gid + ".domtbl")
    for p in (kof, pff, t["proteome"]):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            die("missing or empty " + p)
    star = defaultdict(dict)
    with open(kof) as fh:
        for line in fh:
            if line[0] == "*":
                f = line.rstrip("\n").split("\t")
                star[f[1]][f[2]] = float(f[4])
    # hmmsearch writes the protein in column 1 and the Pfam model in columns 4
    # and 5. hmmscan swaps them, so the program named in the file is checked.
    fam, program = defaultdict(set), ""
    with open(pff) as fh:
        for line in fh:
            if line.startswith("# Program:"):
                program = line.split()[2]
            if line[0] != "#" and any(a in line for a in PFAM):
                f = line.split(None, 5)
                acc = f[4].split(".")[0]
                if acc in PFAM:
                    if f[3] != PFAM_NAME.get(acc, f[3]):
                        die("%s is named %s in the Pfam table" % (acc, f[3]))
                    fam[f[0]].add(acc)
    if program != "hmmsearch":
        die("Pfam table of %s was written by '%s', expected hmmsearch" % (gid, program))
    want = {g for g, k in star.items() if set(k) & set(KO)} | set(fam)
    place, last = {}, {}
    with open(t["proteome"]) as fh:
        for line in fh:
            if line[0] == ">":
                m = HEADER.match(line)
                if m is None:
                    die("protein header is not Prodigal style in " + t["proteome"])
                contig, idx = m.group(1), int(m.group(2))
                last[contig] = max(last.get(contig, 0), idx)
                pid = "%s_%s" % (contig, m.group(2))
                if pid in want:
                    place[pid] = (contig, idx, int(m.group(5)),
                                  (int(m.group(4)) - int(m.group(3)) + 1) // 3)
    if want - set(place):
        die("a called protein is not in the proteome of " + gid)
    rows = []
    for pid in sorted(want):
        for ko in KO:
            called = star.get(pid, {})
            if ko in called or (KO[ko] == "kdpF" and "PF09604" in fam.get(pid, ())):
                contig, idx, strand, aa = place[pid]
                rows.append(dict(pid=pid, gene=KO[ko], contig=contig, idx=idx, strand=strand,
                                 aa=aa, best=not called or max(called, key=called.get) == ko,
                                 pfam={PFAM[a] for a in fam.get(pid, ())},
                                 to_end=min(idx - 1, last[contig] - idx)))
    only_pfam = [PFAM[a] for pid in fam for a in fam[pid]
                 if not any(r["pid"] == pid and r["gene"] == PFAM[a] for r in rows)]
    return rows, only_pfam


def loci(rows):
    """Group neighbouring calls: same contig and strand, index gap <= GAP."""
    out = []
    for r in sorted(rows, key=lambda r: (r["contig"], r["strand"], r["idx"])):
        q = out[-1][-1] if out else None
        if q and (q["contig"], q["strand"]) == (r["contig"], r["strand"]) and r["idx"] - q["idx"] <= GAP:
            out[-1].append(r)
        else:
            out.append([r])
    return [g for g in out if {"kdpA", "kdpB"} & {r["gene"] for r in g}]


calls, only_pfam = [], Counter()
for g in names:
    rows, extra = read_genome(target[norm(g)])
    calls.append(rows)
    only_pfam.update(extra)
has = {x: np.array([any(r["gene"] == x for r in rows) for rows in calls], float) for x in GENES}
core = has["kdpA"] * has["kdpB"] * has["kdpC"]
share = (has["kdpA"] + has["kdpB"] + has["kdpC"]) / 3.0
summary = []


def note(part, item, value):
    summary.append((part, item, value))


# ============================================================ 1. identity
print("\n1. GENE IDENTITY")
flat = [r for rows in calls for r in rows]
ok1 = True
print("  %-6s %9s %15s %16s %11s %22s" % ("gene", "proteins", "best KO is this", "Pfam family too",
                                         "median aa", "Pfam without KO call"))
for x in GENES:
    v = [r for r in flat if r["gene"] == x]
    best = np.mean([r["best"] for r in v]) if v else float("nan")
    pf = np.mean([x in r["pfam"] for r in v]) if v and x in PFAM.values() else None
    print("  %-6s %9d %15s %16s %11s %22s"
          % (x, len(v), "%.1f%%" % (100 * best) if v else "-",
             "%.1f%%" % (100 * pf) if pf is not None else "no family",
             "%d" % np.median([r["aa"] for r in v]) if v else "-",
             only_pfam[x] if x in PFAM.values() else "-"))
    note("identity", x + "_proteins", len(v))
    note("identity", x + "_best_ko_share", "%.4f" % best)
    if pf is not None:
        note("identity", x + "_pfam_share", "%.4f" % pf)
    if x in CORE and not (v and best >= AGREE and (pf is None or pf >= AGREE)):
        ok1 = False
want = set(COG.values())
with open(PRES) as fh:
    header = fh.readline().rstrip("\n").split("\t")[1:]
    og = {}
    for line in fh:
        k = line.split("\t", 1)[0]
        if k in want:
            og[k] = dict(zip(header, line.rstrip("\n").split("\t")[1:]))
print("  Agreement with the R8 orthologous groups, genome by genome:")
for x in CORE:
    c = COG[x]
    if c not in og:
        die(c + " is not in the presence matrix")
    v = np.array([og[c][g] == "1" for g in names], float)
    pa, pr = v[host == 1].mean(), v[host == 0].mean()
    if abs(pa - R8[c][0]) > 0.001 or abs(pr - R8[c][1]) > 0.001:
        die("%s is %.3f / %.3f, R8 has %.3f / %.3f" % ((c, pa, pr) + R8[c]))
    agree = np.mean(v == has[x])
    print("    %s %s  both %3d, only R8 %3d, only KofamScan %3d, agree %.1f%%"
          % (c, x, (v * has[x]).sum(), (v * (1 - has[x])).sum(), ((1 - v) * has[x]).sum(), 100 * agree))
    note("identity", c + "_agreement", "%.4f" % agree)
    if x in ("kdpA", "kdpB") and agree < AGREE:
        ok1 = False

# ========================================================== 2. each genus
print("\n2. EACH GENUS ALONE, genomes carrying each gene")
print("  %-14s %-10s %4s " % ("genus", "group", "n") + " ".join("%6s" % x for x in GENES)
      + "  %6s %6s" % ("A+B+C", "none"))
ok2 = []
for g in GENERA:
    tab = []
    for lab, h in (("amphibian", 1), ("reference", 0)):
        ix = [i for i in gidx[g] if host[i] == h]
        k = int(core[ix].sum())
        tab.append([k, len(ix) - k])
        print("  %-14s %-10s %4d " % (g, lab, len(ix))
              + " ".join("%6d" % has[x][ix].sum() for x in GENES)
              + "  %6d %6d" % (k, (share[ix] == 0).sum()))
        for x in GENES:
            note(g, "%s_%s" % (x, lab), "%d/%d" % (has[x][ix].sum(), len(ix))
                 + (" called, the rest cannot be interpreted" if x == "kdpF" else ""))
        note(g, "core_ABC_" + lab, "%d/%d" % (k, len(ix)))
    p = stats.fisher_exact(tab)[1]
    higher = tab[0][0] / sum(tab[0]) > tab[1][0] / sum(tab[1])
    ok2.append(higher and p < FISHER)
    print("  %-14s kdpA+kdpB+kdpC, amphibian %s, Fisher p %.2g" % (g, "higher" if higher else "NOT higher", p))
    note(g, "core_ABC_fisher_p", "%.4g" % p)

print("  kdpF: only a call counts. No call is NOT a result, because Prodigal can miss")
print("  a gene this short. The kdpF numbers must not be compared between hosts.")
# ============================================================== 3. system
print("\n3. GENE ORDER. A locus = neighbours at most %d genes apart on one strand" % GAP)
print("  %-14s %-10s %6s %13s %14s %15s" % ("genus", "group", "loci", "away from end",
                                           "of those A+B+C", "with kdpD/kdpE"))
free_amph = whole_amph = 0
orders = Counter()
for g in GENERA:
    for lab, h in (("amphibian", 1), ("reference", 0)):
        L = [x for i in gidx[g] if host[i] == h for x in loci(calls[i])]
        free = [x for x in L if min(r["to_end"] for r in x) >= EDGE]
        whole = [x for x in free if set(CORE) <= {r["gene"] for r in x}]
        reg = [x for x in free if {"kdpD", "kdpE"} & {r["gene"] for r in x}]
        print("  %-14s %-10s %6d %13d %14d %15d" % (g, lab, len(L), len(free), len(whole), len(reg)))
        note(g, "loci_away_from_end_" + lab, len(free))
        note(g, "loci_away_from_end_ABC_" + lab, len(whole))
        if h == 1:
            free_amph += len(free)
            whole_amph += len(whole)
        for x in L:
            seq = [r["gene"] for r in x]
            orders["-".join(seq if x[0]["strand"] == 1 else seq[::-1])] += 1
print("  Most common gene orders, read along the coding strand:")
for o, k in orders.most_common(8):
    print("    %4d  %s" % (k, o))

# ========================================================= 4. relatedness
print("\n4. RELATEDNESS. host_diff = amphibian minus reference, share of kdpA, kdpB, kdpC")
tests = {}
if share.std() == 0:
    die("every genome has the same Kdp score")
tests["main"] = main.fit(share, HOST)
tests["main+log10_N50"] = GLS(X_frag, C).fit(share, HOST)
for g in GENERA:
    ix = gidx[g]
    if share[ix].std() == 0:
        die("every %s genome has the same Kdp score" % g)
    tests["only_" + g] = GLS(np.c_[one, host, comp_s][ix], C[np.ix_(ix, ix)]).fit(share[ix], 1)
tests["main, lambda 0"] = naive.fit(share, HOST)
tests["main, lambda 1"] = GLS(X_main, C, np.array([1.0])).fit(share, HOST)
print("  %-20s %9s %7s %9s %7s %6s" % ("model", "host_diff", "SE", "p", "lambda", "MDE"))
for k, (b, se, p, lam, _, df) in tests.items():
    print("  %-20s %+9.3f %7.3f %9.2g %7.2f %6.2f" % (k, b[0], se[0], p[0], lam[0], mde(se[0], df)))
    note("relatedness", k, "diff=%.4f;se=%.4f;p=%.4g;lambda=%.2f" % (b[0], se[0], p[0], lam[0]))
note("relatedness", "p_cutoff", "%.4g" % CUT)

# ============================================================== verdicts
b, _, p, _, _, _ = tests["main"]
if worst > ALPHA:
    v4 = "NOT TESTED, a simulated false positive rate is above the nominal 0.05"
elif b[0] > 0 and p[0] < CUT and all(tests["only_" + g][0][0] > 0 for g in GENERA):
    v4 = "HOLDS"
    f = tests["main+log10_N50"]
    if not (f[0][0] > 0 and f[2][0] < CUT):
        v4 += "; FRAGMENTATION NOT EXCLUDED"
elif tests["main, lambda 0"][0][0] > 0 and tests["main, lambda 0"][2][0] < ALPHA:
    v4 = "ASSOCIATION NOT DETECTED AFTER PHYLOGENETIC CORRECTION (low power for one locus)"
else:
    v4 = "NO DIFFERENCE DETECTED (low power for one locus)"
v1 = "HOLDS" if ok1 else "FAILS, no Kdp claim, ignore the lines below"
v2 = "HOLDS in both genera" if all(ok2) else (
    "ONLY IN " + GENERA[ok2.index(True)] if any(ok2) else "FAILS in both genera")
ok3 = free_amph >= 10 and whole_amph >= WHOLE * free_amph
v3 = ("CANNOT BE JUDGED, only %d loci away from contig ends" % free_amph if free_amph < 10 else
      "%s, %d of %d amphibian loci are whole" % ("HOLDS" if ok3 else "FAILS", whole_amph, free_amph))
print("\n" + "=" * 74)
for k, v in (("1 identity", v1), ("2 each genus", v2), ("3 core locus", v3), ("4 relatedness", v4)):
    print("VERDICT  %-14s %s" % (k, v))
    note("verdict", k, v)
if ok1 and all(ok2) and ok3:
    w = "the KdpABC core genes are more prevalent in amphibian genomes of both genera"
    if v4.startswith("HOLDS"):
        w += ", after accounting for relatedness"
        if "FRAGMENTATION" in v4:
            w += " (fragmentation not excluded)"
    else:
        w += "; do not write that it holds after accounting for relatedness"
elif ok1:
    w = "report single genes as a prevalence contrast, not a potassium transport system"
else:
    w = "no Kdp claim"
print("WORDING  " + w)
print("CAVEATS  A gene missing from a genome assembled from metagenomes may be")
print("         unrecovered, not absent. Completeness is in the model of part 4 but")
print("         not in the Fisher tests of part 2. Differential recovery of this")
print("         locus is not controlled. Presence is not function or expression.")

with open(OUT, "w") as fh:
    fh.write("genome\tgenus\tgroup\tcompleteness\tn50\t" + "\t".join(GENES)
             + "\tcore_ABC\tloci\n")
    for i, u in enumerate(units):
        txt = ";".join("%s:%s" % (x[0]["contig"], ",".join("%s_%d" % (r["gene"], r["idx"]) for r in x))
                       for x in loci(calls[i])) or "-"
        fh.write("%s\t%s\t%s\t%s\t%d\t%s\t%d\t%s\n"
                 % (u["genome"], u["genus"], u["group"], u["completeness"], round(10 ** logn50[i]),
                    "\t".join("NA" if x == "kdpF" and not has[x][i] else "%d" % has[x][i]
                              for x in GENES), core[i], txt))
with open(OUT_SUM, "w") as fh:
    fh.write("part\titem\tvalue\n")
    for r in summary:
        fh.write("%s\t%s\t%s\n" % r)
with open(OUT_PROV, "w") as fh:
    fh.write("item\tvalue\n")
    for k, v in prov + [("p_cutoff", "%.5g" % CUT)]:
        fh.write("%s\t%s\n" % (k, v))
for p in (OUT, OUT_SUM, OUT_PROV):
    print("wrote " + p)
# KDP_FOCAL_CHECK_V4_20261228
