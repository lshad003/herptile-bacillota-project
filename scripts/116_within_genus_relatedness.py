#!/usr/bin/env python3
# Host differences in motility, attachment and sensing genes are tested against relatedness within two genera.
# Output: results/within_genus_relatedness.tsv, within_genus_relatedness_sets.tsv, within_genus_relatedness_scores.tsv
"""Within-genus relatedness test for three gene systems (Chapter 3, Results 3.5).

QUESTION
  R8 (happi) found motility, attachment and sensing genes more common in
  amphibian than reference genomes of Anaerotruncus and Paludihabitans
  (UBA866 in GTDB r220). happi models completeness, not relatedness. Does the
  difference remain when close relatives are allowed to resemble each other?

THIS IS A ROBUSTNESS CHECK, NOT AN INDEPENDENT TEST
  The three systems were chosen because R8 had already flagged them in these
  same genomes. A positive answer means R8 survives one more control. It is
  not new evidence from new data.

METHOD
  1. Each system is a set of orthologous groups (OGs), picked from annotation
     only, never from the direction or q value of the R8 result.
  2. Score of a genome = fraction of the OGs in the set that it carries.
  3. Generalised least squares, score ~ genus + host + completeness. Residual
     covariance comes from the protein tree within each genus (rooted at the
     genus stem, scaled to mean height 1). Pagel's lambda is estimated by REML:
     0 = relatives no more alike than strangers, 1 = Brownian motion.
  4. Power is computed on the real tree, host labels and completeness values
     BEFORE any gene score is made, in two ways: normally distributed traits,
     and genes gained and lost along the branches with a host preference. The
     second is the realistic one. A slowly changing gene that follows host
     looks like ancestry, so the correction can remove a true host effect.

THREE SEPARATE LIMITATIONS, KEPT SEPARATE
  completeness           a covariate in every model
  fragmentation          a second model adds log10 N50; can only add a flag
  differential recovery  translation genes (COG J) are a negative control; if
                         they are also higher in amphibian genomes, their
                         difference is subtracted (rule 3). NOT otherwise controlled.

Reads   ruminococcaceae-agent/work/focal_genus_pangenome/ and work/rep_tree/
Writes  herptile-bacillota-project/results/within_genus_relatedness.tsv
        and within_genus_relatedness_sets.tsv, within_genus_relatedness_scores.tsv
Runs on a login node in under a minute. One thread. Submits nothing.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"          # must come before numpy on the login nodes
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy import stats
import dendropy

ROOT = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"        # data, read only
REPO = "/bigdata/stajichlab/lshad003/herptile-bacillota-project"   # outputs
WORK = os.path.join(ROOT, "work/focal_genus_pangenome")
MATD = os.path.join(WORK, "matrices")
PRES = os.path.join(MATD, "presence_og_bacteria.tsv")
UNIT = os.path.join(MATD, "unit_metadata.tsv")
C2OG = os.path.join(MATD, "cluster_to_og.tsv")
ANN = os.path.join(WORK, "eggnog/focal.emapper.annotations")
GDIR = os.path.join(WORK, "genomes")
TREE = os.path.join(ROOT, "work/rep_tree/figure_tree.nwk")
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(REPO, "results/within_genus_relatedness.tsv")
OUT_SETS = os.path.join(REPO, "results/within_genus_relatedness_sets.tsv")
OUT_SCORES = os.path.join(REPO, "results/within_genus_relatedness_scores.tsv")

GENERA = ["Anaerotruncus", "UBA866"]
EXPECT_CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
                ("UBA866", "amphibian"): 52, ("UBA866", "reference"): 10}
EXPECT_OGS = 3345
EXPECT_TIPS = 1652
AMPH_ARMS = {"herptile", "ehi_amphibian"}

PRIMARY = ["flagellar_assembly", "type_IV_pilus_type", "c_di_GMP"]
CONTROL = "translation_control"
ALPHA = 0.05 / len(PRIMARY)
TARGET = 0.25        # an MDE above this set fraction is marked LOW POWER
POWER = 0.80
MIN_OGS = 5
LAMBDAS = np.linspace(0.0, 1.0, 51)
N_SIM = 2000
N_SIM_GENES = 2000
SEED = 20261225

RULES = """RULES FIXED BEFORE THIS RUN
  1. DETECTED: host coefficient positive (higher in amphibian), p below the
     cutoff in the pooled model with lambda estimated, AND positive in each
     genus fitted alone. Significance is not required in each genus.
     CUTOFF: 0.05/3, lowered to whatever value keeps the simulated false
     positive rate at or below 0.05/3 in every cell of the gene gain and loss
     table. It is set before any gene score is made.
  2. If rule 1 fails and the difference is positive with p below 0.05/3 when
     the tree is ignored (lambda 0): NOT SEPARABLE FROM ANCESTRY. Otherwise: NO
     DIFFERENCE DETECTED. LOW POWER is added when the smallest difference
     detectable with 80% power (MDE) exceeds 0.25 of the set. None of these may
     be written as "no association", because the simulated power below can be
     low even when the MDE is small.
  3. If the translation control is higher in amphibian at p < 0.05, a set must
     also pass rule 1 after the control score is subtracted from its score. If
     it does, it is DETECTED with RECOVERY BIAS FLAG. If it does not, it is
     NOT INTERPRETABLE, recovery bias not excluded.
  4. If adding log10 N50 loses p below the cutoff or the positive sign,
     DETECTED must be reported with FRAGMENTATION NOT EXCLUDED.
  5. If the cutoff has to go below 0.0001, the method is not calibrated for
     this tree and the script stops before any gene score is made.
  6. A set with fewer than 5 OGs is not tested.
  7. Rows marked "context" (lambda fixed at 1, non-gut references removed)
     cannot change a verdict. One-genus rows are used for their sign only.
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


def simulate_genes(sub, rate, p_amph, p_ref, n_genes, rng):
    """Set fraction for each genome in one genus, N_SIM_GENES replicates.
    Each gene is redrawn `rate` times on average over the genus tree, from the
    preference of the host on that branch."""
    mrca, kids, blen, under, index, hist = sub
    total = sum(blen[nd] for nd in under if nd != mrca)
    shape = (N_SIM_GENES, n_genes)
    want = {0: p_ref, 1: p_amph}
    st = {mrca: rng.random(shape) < want[hist[mrca]]}
    out = np.zeros((len(index), N_SIM_GENES))
    for nd in under:
        if nd in index:
            out[index[nd]] = st[nd].mean(1)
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
for p in (PRES, UNIT, C2OG, ANN, TREE, TMETA):
    if not os.path.isfile(p):
        die("missing input " + p)
if not os.path.isdir(GDIR):
    die("missing folder " + GDIR)
if not os.path.isdir(REPO):
    die("missing folder " + REPO)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
for p in (OUT, OUT_SETS, OUT_SCORES):
    if os.path.exists(p):
        die("output exists, refusing to overwrite " + p)

units = [u for u in read_tsv(UNIT) if u["group"] in ("amphibian", "reference")]
cells = Counter((u["genus"], u["group"]) for u in units)
print("INPUT CHECKS")
for k in sorted(EXPECT_CELLS):
    print("  %-14s %-10s %3d  expected %3d" % (k + (cells[k], EXPECT_CELLS[k])))
if dict(cells) != EXPECT_CELLS:
    die("genome counts differ from CHATINDEX R8")
units.sort(key=lambda u: (GENERA.index(u["genus"]), u["genome"]))
names = [u["genome"] for u in units]
try:
    comp = np.array([float(u["completeness"]) for u in units])
except ValueError:
    die("a completeness value in unit_metadata.tsv is not a number")
host = np.array([u["group"] == "amphibian" for u in units], float)
genus2 = np.array([u["genus"] == GENERA[1] for u in units], float)
nongut = np.array([u.get("non_gut_reference", "").strip().lower()
                   in ("1", "true", "yes", "y") for u in units])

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
print("\nQUALITY BY GROUP, median")
for g in GENERA:
    for lab, v in (("amphibian", 1), ("reference", 0)):
        ix = [i for i in gidx[g] if host[i] == v]
        print("  %-14s %-10s completeness %5.1f   N50 %8d"
              % (g, lab, np.median(comp[ix]), 10 ** np.median(logn50[ix])))

# =============================================== power, before any score
print("\nPOWER ON THE REAL TREE, before any gene score is made")
print("  %d simulated traits per cell, p < %.4f, lambda estimated each time." % (N_SIM, ALPHA))
print("  Effects are in residual standard deviations.")
rng = np.random.default_rng(SEED)
main = GLS(X_main, C)
print("  %-12s %14s %9s %9s %9s" % ("true lambda", "false positive", "0.5 SD", "1.0 SD", "1.5 SD"))
for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
    V = lam * C
    np.fill_diagonal(V, np.diag(C) + 1e-8)
    noise = np.linalg.cholesky(V) @ rng.standard_normal((n, N_SIM))
    line = []
    for eff in (0.0, 0.5, 1.0, 1.5):
        b, _, p, _, _, _ = main.fit(noise + eff * host[:, None], HOST)
        line.append(np.mean(p < ALPHA) if eff == 0 else np.mean((p < ALPHA) & (b > 0)))
    print("  %-12.2f %14.3f %9.2f %9.2f %9.2f" % ((lam,) + tuple(line)))

naive = GLS(X_main, C, np.array([0.0]))
SIZES, RATES = (6, 11, 25), (5, 15, 40)


def gene_p(model, size, rate, p_amph, p_ref):
    Y = np.vstack([simulate_genes(subtree[g], rate, p_amph, p_ref, size, rng) for g in GENERA])
    return [m.fit(Y, HOST) for m in model]


print("\n  Genes gained and lost along the tree, %d sets per cell. 'changes' = mean" % N_SIM_GENES)
print("  redraws per gene over a genus tree. False positives: same preference in")
print("  both hosts, 0.5 or 0.8. Rate shown at p < %.4f, worse of the two." % ALPHA)
CUT, null_rate = ALPHA, {}
for size in SIZES:
    for rate in RATES:
        for pref in (0.5, 0.8):
            p = gene_p([main], size, rate, pref, pref)[0][2]
            CUT = min(CUT, np.quantile(p, ALPHA))
            null_rate[size, rate] = max(null_rate.get((size, rate), 0), np.mean(p < ALPHA))
print("  CUTOFF used from here on: p < %.4f" % CUT)
if CUT < 0.0001:
    die("rule 5, the cutoff would have to be %.2g" % CUT)
print("  Power: preference 0.90 amphibian, 0.35 reference, close to R8 pilC.")
print("  %-8s %8s %15s %15s %20s" % ("genes", "changes", "false positive", "power at cutoff",
                                     "power, tree ignored"))
for size in SIZES:
    for rate in RATES:
        a, b = gene_p([main, naive], size, rate, 0.90, 0.35)
        print("  %-8d %8d %15.3f %15.2f %20.2f"
              % (size, rate, null_rate[size, rate], np.mean((a[2] < CUT) & (a[0] > 0)),
                 np.mean((b[2] < ALPHA) & (b[0] > 0))))

# ============================================================= gene sets
with open(PRES) as fh:
    head = fh.readline().rstrip("\n").split("\t")[1:]
    ogs, rows = [], []
    for line in fh:
        f = line.rstrip("\n").split("\t")
        ogs.append(f[0])
        rows.append([int(v) for v in f[1:]])
if len(ogs) != EXPECT_OGS or set(head) != set(names):
    die("presence matrix has %d OGs and %d genomes, expected %d and %d"
        % (len(ogs), len(head), EXPECT_OGS, n))
P = np.array(rows, float)[:, [head.index(g) for g in names]]
ogi = {o: i for i, o in enumerate(ogs)}
a, r = P[ogi["COG1459"]][host == 1].mean(), P[ogi["COG1459"]][host == 0].mean()
print("\nCHECK pilC COG1459 prevalence %.3f / %.3f, R8 has 0.908 / 0.346" % (a, r))
if abs(a - 0.908) > 0.001 or abs(r - 0.346) > 0.001:
    die("presence matrix does not reproduce R8")

ann, hdr = {}, None
with open(ANN) as fh:
    for line in fh:
        if line.startswith("#query"):
            hdr = line.lstrip("#").rstrip("\n").split("\t")
        elif not line.startswith("#") and hdr:
            f = line.rstrip("\n").split("\t")
            if len(f) >= len(hdr):
                ann[f[0]] = dict(zip(hdr, f))
if hdr is None:
    die("no header line in the eggNOG annotations")
for c in ("KEGG_Pathway", "Preferred_name", "PFAMs", "COG_category"):
    if c not in hdr:
        die("column %s missing from the eggNOG annotations" % c)


def marks(x):
    pf = set(x["PFAMs"].split(","))
    out = set()
    if "ko02040" in x["KEGG_Pathway"].split(","):
        out.add("flagellar_assembly")
    if re.match(r"^pil[A-Z]", x["Preferred_name"]) or pf & {"T2SSE", "T2SSF"}:
        out.add("type_IV_pilus_type")
    if pf & {"GGDEF", "EAL"}:
        out.add("c_di_GMP")
    if x["COG_category"] == "J":
        out.add(CONTROL)
    return out


hits, total, gene = defaultdict(Counter), Counter(), defaultdict(Counter)
for row in read_tsv(C2OG):
    o = row["og_bacteria"]
    if o in ogi and row["cluster"] in ann:
        x = ann[row["cluster"]]
        total[o] += 1
        hits[o].update(marks(x))
        gene[o][x["Preferred_name"]] += 1
members = {}
for s in PRIMARY + [CONTROL]:
    # an OG joins a set when at least half of its annotated clusters carry the mark
    m = [o for o in ogs if total[o] and hits[o][s] * 2 >= total[o]]
    if s == CONTROL:
        m = [o for o in m if P[ogi[o]].mean() >= 0.5]
    members[s] = m
print("\nGENE SETS, from annotation only")
for s, m in members.items():
    print("  %-20s %3d OGs%s" % (s, len(m), "  (kept if in half of all genomes)" if s == CONTROL else ""))
shared = [o for o in ogs if sum(o in members[s] for s in PRIMARY) > 1]
print("  OGs in more than one primary set: %d" % len(shared))
if len(members[CONTROL]) < MIN_OGS:
    die("too few translation OGs for the negative control")

scores = {s: P[[ogi[o] for o in m]].mean(0) for s, m in members.items() if len(m) >= MIN_OGS}

# ================================================================= tests
frag = GLS(X_frag, C)
keep = ~nongut
brown = GLS(X_main, C, np.array([1.0]))
gut = GLS(X_main[keep], C[np.ix_(keep, keep)]) if nongut.any() else None
solo = {}
for g in GENERA:
    ix = gidx[g]
    solo[g] = GLS(np.c_[one, host, comp_s][ix], C[np.ix_(ix, ix)])
print("  non-gut references flagged in unit_metadata.tsv: %d" % nongut.sum())

table = []


def record(s, model, role, res):
    b, se, p, lam, _, df = res
    row = dict(set=s, model=model, role=role, n_ogs=len(members[s]), host_diff=b[0],
               se=se[0], p=p[0], lam=lam[0], df=df, mde=mde(se[0], df))
    table.append(row)
    return row


fits = {}
for s, y in scores.items():
    if y.std() == 0:
        die("score of %s is constant" % s)
    d = {}
    d["main"] = record(s, "genus+host+completeness", "decision", main.fit(y, HOST))
    d["frag"] = record(s, "main+log10_N50", "fragmentation flag", frag.fit(y, HOST))
    for g in GENERA:
        d[g] = record(s, "only_" + g, "context, sign used", solo[g].fit(y[gidx[g]], 1))
    d["naive"] = record(s, "main, lambda 0", "used in rule 2", naive.fit(y, HOST))
    record(s, "main, lambda 1", "context", brown.fit(y, HOST))
    if gut is not None:
        record(s, "main, gut references only", "context", gut.fit(y[keep], HOST))
    if s != CONTROL:
        diff = y - scores[CONTROL]
        d["net"] = record(s, "main, minus control", "used in rule 3", main.fit(diff, HOST))
        d["net_ok"] = (d["net"]["host_diff"] > 0 and d["net"]["p"] < CUT and
                       all(solo[g].fit(diff[gidx[g]], 1)[0][0] > 0 for g in GENERA))
    fits[s] = d

print("\nRESULTS. host_diff = amphibian minus reference, as a fraction of the set.")
print("  MDE = smallest difference this model finds with 80%% power at p < %.4f." % CUT)
print("  %-20s %-26s %9s %7s %9s %7s %6s" % ("set", "model", "host_diff", "SE", "p", "lambda", "MDE"))
for t in table:
    print("  %-20s %-26s %+9.3f %7.3f %9.2g %7.2f %6.2f"
          % (t["set"], t["model"], t["host_diff"], t["se"], t["p"], t["lam"], t["mde"]))

ctl = fits[CONTROL]["main"]
ctl_bad = ctl["host_diff"] > 0 and ctl["p"] < 0.05
print("\n" + "=" * 74)
print("CONTROL  translation genes %+.3f, p %.2g: %s"
      % (ctl["host_diff"], ctl["p"],
         "HIGHER IN AMPHIBIAN, rule 3 applies" if ctl_bad else
         "lower in amphibian, bias would work against the claim"
         if ctl["host_diff"] < 0 and ctl["p"] < 0.05 else "no difference detected"))
verdict = {}
for s in PRIMARY:
    if s not in fits:
        verdict[s] = "NOT TESTED, fewer than %d OGs" % MIN_OGS
    else:
        d, m = fits[s], fits[s]["main"]
        if m["host_diff"] > 0 and m["p"] < CUT and all(d[g]["host_diff"] > 0 for g in GENERA):
            v = "DETECTED after relatedness and completeness"
            if ctl_bad and not d["net_ok"]:
                v = "NOT INTERPRETABLE, recovery bias not excluded"
            elif ctl_bad:
                v += "; RECOVERY BIAS FLAG"
            if v.startswith("DETECTED") and not (d["frag"]["host_diff"] > 0 and d["frag"]["p"] < CUT):
                v += "; FRAGMENTATION NOT EXCLUDED"
        elif m["p"] < CUT:
            v = "NOT CONSISTENT, significant but negative or opposite in one genus"
        else:
            if d["naive"]["host_diff"] > 0 and d["naive"]["p"] < ALPHA:
                v = "NOT SEPARABLE FROM ANCESTRY"
            else:
                v = "NO DIFFERENCE DETECTED"
            if m["mde"] > TARGET:
                v += "; LOW POWER"
        verdict[s] = v
    print("VERDICT  %-20s %s" % (s, verdict[s]))
print("CAVEATS  Seven and five transitions are few, and host is tied to lineage")
print("         wherever they do not interleave. The host term is an association.")
print("         The tree is a protein tree treated as known without error.")
print("         Translation genes track general recovery, not recovery of the")
print("         tested genes themselves, so differential recovery stays a limit.")

with open(OUT, "w") as fh:
    fh.write("set\tn_ogs\tmodel\trole\thost_diff\tse\tdf\tp\tcutoff\tlambda\tmde80\tverdict\n")
    for t in table:
        fh.write("%s\t%d\t%s\t%s\t%.5f\t%.5f\t%d\t%.4g\t%.4g\t%.2f\t%.4f\t%s\n"
                 % (t["set"], t["n_ogs"], t["model"], t["role"], t["host_diff"], t["se"], t["df"],
                    t["p"], CUT, t["lam"], t["mde"],
                    verdict.get(t["set"], "") if t["role"] == "decision" else ""))
with open(OUT_SETS, "w") as fh:
    cols = [(g, h) for g in GENERA for h in ("amphibian", "reference")]
    fh.write("set\tog\tgene\t" + "\t".join("%s_%s" % c for c in cols) + "\n")
    for s, m in members.items():
        for o in m:
            prev = [np.mean([P[ogi[o], i] for i in gidx[g] if units[i]["group"] == h]) for g, h in cols]
            fh.write("%s\t%s\t%s\t%s\n" % (s, o, gene[o].most_common(1)[0][0],
                                           "\t".join("%.3f" % v for v in prev)))
with open(OUT_SCORES, "w") as fh:
    fh.write("genome\tgenus\tgroup\tcompleteness\tn50\t" + "\t".join(scores) + "\n")
    for i, u in enumerate(units):
        fh.write("%s\t%s\t%s\t%s\t%d\t%s\n" % (u["genome"], u["genus"], u["group"], u["completeness"],
                                              round(10 ** logn50[i]),
                                              "\t".join("%.4f" % scores[s][i] for s in scores)))
for p in (OUT, OUT_SETS, OUT_SCORES):
    print("wrote " + p)
# WITHIN_GENUS_RELATEDNESS_V1_20261225
