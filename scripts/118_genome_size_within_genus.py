#!/usr/bin/env python3
# Estimated genome size is compared between amphibian and reference genomes within genera, with relatedness in the model.
# Output: results/genome_size_within_genus.tsv, with _genomes, _other_genera and _provenance tables beside it
"""Genome size within genus, amphibian against reference (Chapter 3, Results 3.5).

QUESTION
  Within Anaerotruncus and Paludihabitans (UBA866 in GTDB r220), do amphibian
  and reference genomes differ in estimated genome size, once completeness and
  relatedness are in the model? No direction is predicted, the test is
  two-sided. The older sign test (70 of 94 families) used a retired design and
  plays no part here.

ESTIMATED SIZE = assembled length x (1 - contamination) / completeness, with
  CheckM2 1.1.0 values for every genome. Assembled length alone would make the
  less complete group look smaller. The estimate is still an estimate: it
  assumes that missing marker genes and missing sequence go together. It is a
  proxy, not a reconstruction of the true genome length.

WHY ONLY TWO GENERA ARE TESTED
  They are the only ones where amphibian and reference genomes interleave in
  the tree (7 and 5 host changes, TableS8). In the other genera host and
  lineage cannot be told apart. Those with at least 3 genomes on each side are
  listed as medians, with no test and no p value.

SAME GENOMES AND MODEL AS SCRIPT 116
  log2 size ~ genus + host + completeness, 98 amphibian and 26 reference
  genomes, covariance from the tree within each genus, Pagel lambda by REML.
  Two CheckM2 reports are read. The two tested genera use the report made for
  the 125 focal genomes. The other genera use the report made for all arms.
  results/assembly_quality_all_arms.tsv is not used, because it has no
  completeness. Lengths here come from the fasta files and CheckM2.

Reads   ruminococcaceae-agent/work/ (focal_genus_pangenome, rep_tree,
        checkm2_all_arms)
Writes  herptile-bacillota-project/results/genome_size_within_genus.tsv
        and _genomes, _other_genera, _provenance (checksums, versions, commit)
One thread, about a minute, under 1 GB of memory. Submits nothing.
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
WORK = os.path.join(ROOT, "work/focal_genus_pangenome")
UNIT = os.path.join(WORK, "matrices/unit_metadata.tsv")
GDIR = os.path.join(WORK, "genomes")
QUAL = os.path.join(WORK, "checkm2_out/quality_report.tsv")
QUAL_ALL = os.path.join(ROOT, "work/checkm2_all_arms/checkm2_out_v2/quality_report.tsv")
TREE = os.path.join(ROOT, "work/rep_tree/figure_tree.nwk")
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(REPO, "results/genome_size_within_genus.tsv")
OUT_GEN = os.path.join(REPO, "results/genome_size_within_genus_genomes.tsv")
OUT_OTHER = os.path.join(REPO, "results/genome_size_within_genus_other_genera.tsv")
OUT_PROV = os.path.join(REPO, "results/genome_size_within_genus_provenance.tsv")

GENERA = ["Anaerotruncus", "UBA866"]
EXPECT_CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
                ("UBA866", "amphibian"): 52, ("UBA866", "reference"): 10}
EXPECT_TIPS = 1652
EXPECT_QUAL_ALL = 1957
AMPH_ARMS = {"herptile", "ehi_amphibian"}
PREFIX = {"herptile": "herp", "ehi_amphibian": "amph", "gtdb_ref": "ref"}
UNASSIGNED = {"", "UNASSIGNED", "unassigned", "NA", "na", "None", "-"}

ALPHA = 0.05         # one planned test
POWER = 0.80
CALIBRATE = 0.75     # the cutoff is set at this share of the nominal rate
NEAR_COMP, NEAR_CONT = 90.0, 5.0
MIN_CELL = 5         # near-complete check needs this many genomes in each of the four groups
MIN_SIDE = 3         # other genera are listed from this many genomes per side
LAMBDAS = np.linspace(0.0, 1.0, 51)
TRUE_LAMBDAS = (0.0, 0.25, 0.5, 0.75, 1.0)
N_SIM = 10000
SEED = 20261228

RULES = """RULES FIXED BEFORE THIS RUN
  1. LARGER or SMALLER IN AMPHIBIAN: the host coefficient in the pooled model has
     p below the cutoff AND the same sign in each genus fitted alone. The
     cutoff starts at 0.05 and is lowered until simulated false positives are
     at or below 0.0375 for every strength of relatedness tried. The rate is
     measured again in 10,000 new simulations per setting. If one exceeds 0.05,
     the script stops before any genome size is compared.
  2. p below the cutoff but opposite signs: NOT CONSISTENT, no size claim.
  3. Otherwise NO DIFFERENCE DETECTED, reported with the 95% interval and the
     smallest difference the model finds with 80% power (MDE). It is never
     written as "genome size is the same".
  4. If adding log10 N50 loses the p value or the sign: FRAGMENTATION NOT
     EXCLUDED is added. This check is strict, because N50 itself rises with
     genome size when the number of contigs is similar.
  5. If the sign changes among near-complete genomes (completeness at least
     90%, contamination at most 5%): DEPENDS ON INCOMPLETE GENOMES is added.
     Fewer than 5 such genomes in one of the four groups: that check CANNOT BE
     JUDGED, and this is added instead. The size difference, 95% interval and
     p value in these genomes are always reported, with whether p is below the
     same cutoff. That does not change the verdict: fewer genomes give less
     power, so losing significance alone is not evidence against a difference.
  6. Rows marked "context" cannot change the verdict. The other genera are
     described only.
  7. INPUT LIMITS. 0 < completeness <= 100, 0 <= contamination < 100, assembled
     length and N50 above 0, and a finite estimate above 0, for every genome of
     both CheckM2 reports that is used. One value outside stops the script.
  8. Size is an association with host. No cause (genome reduction, gene gain,
     host adaptation) can be read from it.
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


def length_and_n50(path):
    lens = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                lens.append(0)
            elif lens:
                lens[-1] += len(line.strip())
    lens.sort(reverse=True)
    total, run = sum(lens), 0
    for x in lens:
        run += x
        if run >= total / 2.0:
            return total, x
    return 0, 0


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
    """Fitch parsimony. Returns the number of host changes."""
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
    return score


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
for p in (UNIT, QUAL, QUAL_ALL, TREE, TMETA):
    if not os.path.isfile(p):
        die("missing input " + p)
for p in (GDIR, REPO):
    if not os.path.isdir(p):
        die("missing folder " + p)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
for p in (OUT, OUT_GEN, OUT_OTHER, OUT_PROV):
    if os.path.exists(p):
        die("output exists, refusing to overwrite " + p)
fastas = sorted(os.path.join(GDIR, f) for f in os.listdir(GDIR) if f.endswith(".fna"))
prov = provenance({"unit_metadata.tsv": [UNIT], "focal quality_report.tsv": [QUAL],
                   "all arms quality_report.tsv": [QUAL_ALL], "figure_tree.nwk": [TREE],
                   "figure_tree_metadata_genus.tsv": [TMETA],
                   "%d genome fastas, by name" % len(fastas): fastas})


def read_quality(path):
    rows = read_tsv(path)
    for c in ("Name", "Completeness", "Contamination", "Genome_Size", "Contig_N50"):
        if not rows or c not in rows[0]:
            die("%s has no column %s" % (path, c))
    return rows


def valid(name, length, completeness, contamination, n50):
    """Stops on a value that would give a meaningless size. nan fails every test."""
    if not (0 < completeness <= 100 and 0 <= contamination < 100
            and 0 < length < np.inf and 0 < n50 < np.inf
            and 0 < size(length, completeness, contamination) < np.inf):
        die("value outside the limits of rule 7 for %s: length %s, completeness %s, "
            "contamination %s, N50 %s" % (name, length, completeness, contamination, n50))


def size(length, completeness, contamination):
    return length * (1 - contamination / 100.0) / (completeness / 100.0)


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

fna = {norm(f[:-4]): os.path.join(GDIR, f) for f in os.listdir(GDIR) if f.endswith(".fna")}
lost = [g for g in names if norm(g) not in fna]
if lost:
    die("%d genomes have no staged fasta, first: %s" % (len(lost), lost[0]))
size_bp, n50 = (np.array(v, float) for v in zip(*[length_and_n50(fna[norm(g)]) for g in names]))
quality = {norm(re.sub(r"\.(fna|fa)(\.gz)?$", "", q["Name"])): q for q in read_quality(QUAL)}
lost = [g for g in names if norm(g) not in quality]
if lost:
    die("%d genomes have no CheckM2 row, first: %s" % (len(lost), lost[0]))
rows = [quality[norm(g)] for g in names]
cont = np.array([float(q["Contamination"]) for q in rows])
if np.abs(comp - [float(q["Completeness"]) for q in rows]).max() > 0.05:
    die("completeness differs between unit_metadata.tsv and the CheckM2 report")
for i, g in enumerate(names):
    valid(g, size_bp[i], comp[i], cont[i], n50[i])
logn50 = np.log10(n50)
print("  quality source, tested genera: " + os.path.relpath(QUAL, ROOT))
print("  completeness %.1f to %.1f, contamination %.1f to %.1f, all %d genomes inside the limits"
      % (comp.min(), comp.max(), cont.min(), cont.max(), len(names)))
off = np.abs(size_bp / [float(q["Genome_Size"]) for q in rows] - 1).max()
print("  fasta length against CheckM2 Genome_Size, largest difference %.3f%%" % (100 * off))
if off > 0.01:
    die("fasta length and CheckM2 Genome_Size differ by more than 1%")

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
print("\nTREE WITHIN EACH GENUS")
node_tip = {v: k for k, v in tip_node.items()}
for g in GENERA:
    ix = gidx[g]
    other = GENERA[1 - GENERA.index(g)]
    mrca, kids, blen, under = genus_subtree(
        adj, tip_node, [tips[i] for i in ix], tips[gidx[other][0]])
    index = {tip_node[tips[i]]: k for k, i in enumerate(ix)}
    extra = [node_tip[x] for x in under if x in node_tip and x not in index]
    ntr = host_history(mrca, kids, under, {tip_node[tips[i]]: int(host[i]) for i in ix})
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
HOST = 2
near = (comp >= NEAR_COMP) & (cont <= NEAR_CONT)

# =============== other genera, read and validated before anything is compared
def bare(raw, arm):
    x = re.sub(r"\.(fna|fa)(\.gz)?$", "", raw.strip())
    x = x.split("|")[-1] if arm == "gtdb_ref" else x
    return norm(re.sub(r"^(RS_|GB_)", "", x))


arm_of = {v: k for k, v in PREFIX.items()}
quality_all = read_quality(QUAL_ALL)
if len(quality_all) != EXPECT_QUAL_ALL:
    die("expected %d rows in the all arms CheckM2 report, got %d" % (EXPECT_QUAL_ALL, len(quality_all)))
by_id = {}
for q in quality_all:
    pre, _, rest = q["Name"].partition("__")
    if pre in arm_of:
        by_id[(arm_of[pre], bare(rest, arm_of[pre]))] = q
groups, lost = defaultdict(list), Counter()
for t in read_tsv(TMETA):
    if t["arm"] not in PREFIX or t["genus"] in UNASSIGNED or t["genus"] in GENERA:
        continue
    key = (t["genus"], "amphibian" if t["arm"] in AMPH_ARMS else "reference")
    q = by_id.get((t["arm"], bare(t["genome"], t["arm"])))
    if q is None:
        lost[key] += 1
    else:
        bp, c, k = float(q["Genome_Size"]), float(q["Completeness"]), float(q["Contamination"])
        valid(q["Name"], bp, c, k, float(q["Contig_N50"]))
        groups[key].append((size(bp, c, k) / 1e6, c))
print("  other genera: %d genomes inside the limits" % sum(len(v) for v in groups.values()))

# ============================================== power, before any size is made
print("\nPOWER ON THE REAL TREE, before any genome size is compared")
main = GLS(X_main, C)
rng, check = np.random.default_rng(SEED), np.random.default_rng(SEED + 1)


def noise(lam, rng):
    V = lam * C
    np.fill_diagonal(V, np.diag(C) + 1e-8)
    return np.linalg.cholesky(V) @ rng.standard_normal((n, N_SIM))


CUT = ALPHA
for lam in TRUE_LAMBDAS:
    CUT = min(CUT, np.quantile(main.fit(noise(lam, rng), HOST)[2], CALIBRATE * ALPHA))
print("  CUTOFF p < %.4f" % CUT)
print("  Effects are in residual standard deviations, %d new simulations per row." % N_SIM)
print("  %-12s %14s %9s %9s %9s" % ("true lambda", "false positive", "0.5 SD", "1.0 SD", "1.5 SD"))
worst = 0.0
for lam in TRUE_LAMBDAS:
    e, line = noise(lam, check), []
    for eff in (0.0, 0.5, 1.0, 1.5):
        b, _, p, _, _, _ = main.fit(e + eff * host[:, None], HOST)
        line.append(np.mean(p < CUT) if eff == 0 else np.mean((p < CUT) & (b > 0)))
    worst = max(worst, line[0])
    print("  %-12.2f %14.4f %9.2f %9.2f %9.2f" % ((lam,) + tuple(line)))
if worst > ALPHA:
    die("rule 1, a false positive rate is %.4f, above 0.05" % worst)
print("  highest false positive rate %.4f, limit %.2f, passed" % (worst, ALPHA))

# ================================================================ comparison
est = size(size_bp, comp, cont)
y = np.log2(est)
print("\nMEDIANS. Mb estimated = corrected for completeness and contamination")
print("  %-14s %-10s %4s %14s %14s %13s %14s" % ("genus", "group", "n", "Mb estimated", "Mb assembled",
                                               "completeness", "near-complete"))
for g in GENERA:
    for lab, h in (("amphibian", 1), ("reference", 0)):
        ix = [i for i in gidx[g] if host[i] == h]
        print("  %-14s %-10s %4d %14.2f %14.2f %13.1f %14d"
              % (g, lab, len(ix), np.median(est[ix]) / 1e6, np.median(size_bp[ix]) / 1e6,
                 np.median(comp[ix]), near[ix].sum()))

table = {}


def record(name, role, X, keep, col, response, grid=LAMBDAS):
    b, se, p, lam, _, df = GLS(X[keep], C[np.ix_(keep, keep)], grid).fit(response[keep], col)
    half = stats.t.ppf(0.975, df) * se[0]
    table[name] = dict(role=role, n=len(keep), b=b[0], se=se[0], p=p[0], lam=lam[0], df=df,
                       lo=b[0] - half, hi=b[0] + half, mde=mde(se[0], df))


def percent(b):
    return 100 * (2.0 ** b - 1)


every = np.arange(n)
record("genus+host+completeness", "decision", X_main, every, HOST, y)
record("main+log10_N50", "rule 4", np.c_[X_main, n50_s], every, HOST, y)
for g in GENERA:
    record("only_" + g, "sign used in rule 1", np.c_[one, host, comp_s], np.array(gidx[g]), 1, y)
cell = Counter((units[i]["genus"], units[i]["group"]) for i in np.where(near)[0])
near_ok = all(cell[k] >= MIN_CELL for k in EXPECT_CELLS)
if near_ok:
    record("near-complete genomes only", "rule 5", X_main, np.where(near)[0], HOST, y)
record("main, lambda 0", "context", X_main, every, HOST, y, np.array([0.0]))
record("main, lambda 1", "context", X_main, every, HOST, y, np.array([1.0]))
record("assembled length, not corrected", "context", X_main, every, HOST, np.log2(size_bp))

print("\nRESULTS. difference = amphibian against reference, in percent of the reference size")
print("  %-32s %4s %11s %20s %9s %7s %7s" % ("model", "n", "difference", "95% interval", "p", "lambda", "MDE"))
for k, t in table.items():
    print("  %-32s %4d %+10.1f%% %9.1f to %+6.1f%% %9.2g %7.2f %6.1f%%"
          % (k, t["n"], percent(t["b"]), percent(t["lo"]), percent(t["hi"]), t["p"], t["lam"], percent(t["mde"])))

m = table["genus+host+completeness"]
sign = np.sign(m["b"])
if m["p"] < CUT and all(np.sign(table["only_" + g]["b"]) == sign for g in GENERA):
    verdict = "%s IN AMPHIBIAN" % ("LARGER" if sign > 0 else "SMALLER")
    f = table["main+log10_N50"]
    if not (f["p"] < CUT and np.sign(f["b"]) == sign):
        verdict += "; FRAGMENTATION NOT EXCLUDED"
    if not near_ok:
        verdict += "; NEAR-COMPLETE CHECK CANNOT BE JUDGED"
    elif np.sign(table["near-complete genomes only"]["b"]) != sign:
        verdict += "; DEPENDS ON INCOMPLETE GENOMES"
elif m["p"] < CUT:
    verdict = "NOT CONSISTENT, the two genera have opposite signs"
else:
    verdict = "NO DIFFERENCE DETECTED, which does not show that sizes are the same"

# ============================================================== other genera
print("\nOTHER GENERA with at least %d genomes on each side, medians only, NOT TESTED" % MIN_SIDE)
print("  Host and lineage cannot be separated in these genera.")
print("  quality source, other genera: " + os.path.relpath(QUAL_ALL, ROOT))
print("  This is a different CheckM2 report from the one used for the tested genera.")
print("  %-18s %11s %11s %13s %13s %9s" % ("genus", "n amphibian", "n reference", "Mb amphibian",
                                          "Mb reference", "no match"))
other = []
for g in sorted({k[0] for k in list(groups) + list(lost)}):
    a, r = groups[(g, "amphibian")], groups[(g, "reference")]
    miss = lost[(g, "amphibian")] + lost[(g, "reference")]
    if len(a) + lost[(g, "amphibian")] < MIN_SIDE or len(r) + lost[(g, "reference")] < MIN_SIDE:
        continue
    med = ["%.2f" % np.median([x[i] for x in v]) if v else "NA" for i in (0, 1) for v in (a, r)]
    other.append([g, len(a), len(r)] + med + [miss])
    print("  %-18s %11d %11d %13s %13s %9d" % (g, len(a), len(r), med[0], med[1], miss))

print("\n" + "=" * 74)
print("VERDICT  genome size  " + verdict)
if near_ok:
    t = table["near-complete genomes only"]
    near_text = ("%d genomes, %+.1f%%, 95%% interval %.1f%% to %.1f%%, p %.2g, %s the cutoff"
                 % (t["n"], percent(t["b"]), percent(t["lo"]), percent(t["hi"]), t["p"],
                    "below" if t["p"] < CUT else "not below"))
else:
    near_text = "cannot be judged, fewer than %d genomes in one of the four groups" % MIN_CELL
print("NEAR-COMPLETE GENOMES  " + near_text)
if near_ok and t["p"] >= CUT:
    print("         Fewer genomes give less power. This alone is not evidence against a difference.")
print("QUALITY SOURCES  The tested genera and the other genera use different CheckM2 reports.")
print("CAVEATS  Seven and five host changes are few, and the tree is treated as known.")
print("         Completeness from marker genes does not see missing accessory genes, so")
print("         sizes of genomes assembled from metagenomes may be underestimated.")
print("         An association with host is not evidence of adaptation.")

with open(OUT, "w") as fh:
    fh.write("model\trole\tn\thost_diff_log2\tse\tdf\tp\tcutoff\tlambda\tdiff_percent\t"
             "ci_low_percent\tci_high_percent\tmde80_percent\tverdict\n")
    for k, t in table.items():
        fh.write("%s\t%s\t%d\t%.5f\t%.5f\t%d\t%.4g\t%.4g\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%s\n"
                 % (k, t["role"], t["n"], t["b"], t["se"], t["df"], t["p"], CUT, t["lam"], percent(t["b"]),
                    percent(t["lo"]), percent(t["hi"]), percent(t["mde"]),
                    verdict if t["role"] == "decision" else ""))
with open(OUT_GEN, "w") as fh:
    fh.write("genome\tgenus\tgroup\tassembled_bp\tn50\tcompleteness\tcontamination\testimated_bp\n")
    for i, u in enumerate(units):
        fh.write("%s\t%s\t%s\t%d\t%d\t%.2f\t%.2f\t%d\n" % (u["genome"], u["genus"], u["group"], size_bp[i],
                                                         n50[i], comp[i], cont[i], round(est[i])))
with open(OUT_OTHER, "w") as fh:
    fh.write("genus\tn_amphibian\tn_reference\tmedian_mb_amphibian\tmedian_mb_reference\t"
             "median_completeness_amphibian\tmedian_completeness_reference\tn_without_checkm2_match\n")
    for r in other:
        fh.write("\t".join(map(str, r)) + "\n")
with open(OUT_PROV, "w") as fh:
    fh.write("item\tvalue\n")
    for k, v in prov + [("p_cutoff", "%.5g" % CUT), ("near_complete_check", near_text),
                        ("quality_source_tested_genera", QUAL), ("quality_source_other_genera", QUAL_ALL)]:
        fh.write("%s\t%s\n" % (k, v))
for p in (OUT, OUT_GEN, OUT_OTHER, OUT_PROV):
    print("wrote " + p)
# GENOME_SIZE_WITHIN_GENUS_V2_20261228
