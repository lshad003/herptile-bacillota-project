#!/usr/bin/env python3
# Numbers of GGDEF/EAL proteins and of their domain combinations are compared between amphibian and reference genomes, with relatedness in the model.
# Output: results/cdg_protein_counts.tsv, with _genomes and _provenance tables beside it
"""GGDEF/EAL protein counts within genus, amphibian against reference (Results 3.5).

QUESTIONS, within Anaerotruncus and Paludihabitans (UBA866 in GTDB r220)
  number   Do amphibian and reference genomes differ in the number of proteins
           with a GGDEF or EAL domain?
  kinds    Do they differ in the number of distinct domain combinations on
           those proteins (distinct_core_partner_sets in partners.py: the core
           domains plus the set of other Pfam families, counted for proteins
           with at least one other family)?
  variety  At the same number of proteins, do the kinds still differ?
  Genus, completeness and relatedness are in every model. Tests are two-sided.

THIS IS A ROBUSTNESS CHECK, NOT INDEPENDENT CONFIRMATION
  The questions were asked after the raw medians of these genomes were seen, and
  script 116 had already found the c-di-GMP gene set higher in the same genomes.

TWO FILTERS, AND BOTH MUST AGREE
  all_hits counts every protein. A gene cut in two by a contig end can count
  twice, which could raise the counts of fragmented genomes.
  complete_nonoverlap counts only complete genes without overlapping Pfam hits.
  That misses cut genes, which could lower the counts of fragmented genomes.

MODELS
  number, kinds   log2(count + 1) ~ genus + host + completeness. Covariance from
                  the tree within each genus, Pagel lambda by REML, as in 116.
  variety         log2(kinds + 1) ~ genus + host + completeness + N + N squared,
                  N = log2(proteins + 1). Genomes with fewer than 2 proteins are
                  left out, because their kinds cannot vary. Kinds are much
                  noisier in genomes with few proteins, and most of those are
                  references. The residual variance may therefore fall with the
                  number of proteins, as (proteins + 1)^-a, a chosen by REML.
                  Without this, simulated false positives reached about 20%.

Reads   domain_screen/Chapter2_signaling/domain_screen_33793299 (genomes.tsv,
        proteins.tsv, SUCCESS.txt), results/within_genus_relatedness_scores.tsv,
        ruminococcaceae-agent/work/rep_tree
Writes  herptile-bacillota-project/results/cdg_protein_counts.tsv
        and _genomes, _provenance (checksums, versions, commit)
Four processes, about 10 minutes, under 1 GB of memory. Submits nothing.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"          # must come before numpy on the login nodes
import hashlib
import multiprocessing
import platform
import re
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
import scipy
from scipy import stats
import dendropy

BASE = "/bigdata/stajichlab/lshad003"
ROOT = os.path.join(BASE, "ruminococcaceae-agent")          # data, read only
REPO = os.path.join(BASE, "herptile-bacillota-project")     # outputs
SCREEN = os.path.join(BASE, "domain_screen/Chapter2_signaling/domain_screen_33793299")
COUNTS = os.path.join(SCREEN, "genomes.tsv")
PROTEINS = os.path.join(SCREEN, "proteins.tsv")
SUCCESS = os.path.join(SCREEN, "SUCCESS.txt")
SCORES = os.path.join(REPO, "results/within_genus_relatedness_scores.tsv")
TREE = os.path.join(ROOT, "work/rep_tree/figure_tree.nwk")
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(REPO, "results/cdg_protein_counts.tsv")
OUT_GEN = os.path.join(REPO, "results/cdg_protein_counts_genomes.tsv")
OUT_PROV = os.path.join(REPO, "results/cdg_protein_counts_provenance.tsv")

GENERA = ["Anaerotruncus", "UBA866"]
FILTERS = ["all_hits", "complete_nonoverlap"]
EXPECT_CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
                ("UBA866", "amphibian"): 52, ("UBA866", "reference"): 10}
EXPECT_PROTEINS = 2581
# medians of (proteins, kinds) printed when the screen was run
EXPECT_MEDIANS = {
    ("all_hits", "Anaerotruncus", "amphibian"): (26.0, 12.0),
    ("all_hits", "Anaerotruncus", "reference"): (6.0, 3.5),
    ("all_hits", "UBA866", "amphibian"): (22.0, 9.0),
    ("all_hits", "UBA866", "reference"): (3.0, 1.5),
    ("complete_nonoverlap", "Anaerotruncus", "amphibian"): (17.5, 7.0),
    ("complete_nonoverlap", "Anaerotruncus", "reference"): (3.0, 1.5),
    ("complete_nonoverlap", "UBA866", "amphibian"): (16.0, 5.0),
    ("complete_nonoverlap", "UBA866", "reference"): (2.5, 0.5)}
EXPECT_TIPS = 1652
AMPH_ARMS = {"herptile", "ehi_amphibian"}

ALPHA = 0.05 / 3     # three planned questions
CALIBRATE = 0.75     # the cutoffs are set at this share of the nominal rate
MIN_PROTEINS = 2     # variety: genomes need this many proteins
MIN_CELL = 5         # variety: genomes per group inside the shared range
NEAR_COMP = 90.0
LAMBDAS = np.linspace(0.0, 1.0, 51)
LAMBDAS_V = np.linspace(0.0, 1.0, 11)
SHAPES = (0.0, 0.5, 1.0, 1.5, 2.0)
# simulated repertoires: families, proteins per kind, preference amphibian and
# reference. They give protein numbers like the medians above.
POOLS = ((60, 1.3, 0.43, 0.10), (120, 3.0, 0.22, 0.05), (40, 1.5, 0.43, 0.08))
PARTNER_SHARE = 0.55   # share of families with another domain, about as observed
BLOCKS = (0.0, 0.5)
RATES = (5, 15, 40)
N_COUNT, N_VARIETY = 5000, 2000
PROCESSES = 4
SEED = 20261229

RULES = """RULES FIXED BEFORE THIS RUN
  1. NUMBER and KINDS. HIGHER or LOWER IN AMPHIBIAN if, under BOTH filters, p is
     below the cutoff in the pooled model and the sign is the same there and in
     each genus fitted alone. If only one filter gives this: DEPENDS ON THE
     FILTER, no claim. Otherwise NO DIFFERENCE DETECTED, never "the same".
  2. VARIETY. Same rule, with the number of proteins in the model. It CANNOT BE
     JUDGED if, under either filter, a genus has fewer than 5 amphibian or 5
     reference genomes inside the range of protein numbers that both groups
     share. MORE VARIED must not be claimed without this verdict.
  3. CUTOFFS start at 0.05/3 and are lowered until simulated false positives are
     at or below 0.0125. The rate is measured again in new simulations. If one
     exceeds 0.05/3, the script stops before any comparison between hosts.
     Number and kinds share one cutoff, variety has its own.
  4. ADDED TO A HIGHER OR LOWER VERDICT, under either filter:
     FRAGMENTATION NOT EXCLUDED if log10 N50 in the model loses the p value or
       the sign (this can also happen because N50 differs between hosts);
     DEPENDS ON THE SCALE if square roots instead of logs lose either of them
       (number and kinds);
     DEPENDS ON GENOMES OUTSIDE THE SHARED RANGE if the sign changes among
       genomes inside it (variety);
     EXPLAINED BY MORE PROTEINS WITH ANOTHER DOMAIN if the p value or the sign
       is lost when only proteins that have another domain are counted as the
       number of proteins (variety).
  5. Rows marked "context" cannot change a verdict. The row with lambda fixed at
     1 must be quoted beside any claim, as for script 116.
  6. A count is a number of predicted proteins, a kind is a domain combination.
     Neither shows signalling activity, which signals are sensed, or a host
     effect.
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


class VarietyFit:
    """REML over lambda and the variance shape, for one set of genomes."""

    def __init__(self, C):
        self.fits = []
        for lam in LAMBDAS_V:
            V = lam * C
            np.fill_diagonal(V, np.diag(C) + 1e-8)
            L = np.linalg.cholesky(V)
            self.fits.append((lam, np.linalg.inv(L), 2 * np.log(np.diag(L)).sum()))

    def fit(self, X, y, proteins, col, only_lambda=None):
        n, p = X.shape
        df, best = n - p, None
        for shape in SHAPES:
            sd = (proteins + 1.0) ** (-shape / 2)
            Xs, ys, logsd = X / sd[:, None], y / sd, 2 * np.log(sd).sum()
            for lam, W, logdet in self.fits:
                if only_lambda is not None and lam != only_lambda:
                    continue
                WX, Wy = W @ Xs, W @ ys
                XtXi = np.linalg.inv(WX.T @ WX)
                b = XtXi @ (WX.T @ Wy)
                s2 = ((Wy - WX @ b) ** 2).sum() / df
                ll = -0.5 * (df * np.log(s2 + 1e-300) + logdet + logsd - np.linalg.slogdet(XtXi)[1])
                if best is None or ll > best[0]:
                    best = (ll, b[col], np.sqrt(s2 * XtXi[col, col]), lam)
        _, b, se, lam = best
        return b, se, 2 * stats.t.sf(abs(b / se), df) if se > 0 else 1.0, lam, df


def variety_design(genus2, host, comp_s, proteins):
    """Columns intercept, genus, host, completeness, N, N squared."""
    N = np.log2(proteins + 1.0)
    N = N - N.mean()
    return np.c_[np.ones(len(N)), genus2, host, comp_s, N, N * N]


# ----------------------------------------------------------- simulation
def make_pool(families, per_kind):
    """Kind of each protein family, -1 for families without another domain.
    Some kinds are shared by many families, most by one."""
    rng = np.random.default_rng(families)
    m = int(round(PARTNER_SHARE * families))
    k = max(2, int(round(m / per_kind)))
    w = 1.0 / np.arange(1, k + 1)
    shared = rng.choice(k, m - k, p=w / w.sum())
    return np.r_[np.arange(k), shared, -np.ones(families - m)].astype(int)


def simulate_repertoires(sub, rate, p_amph, p_ref, kinds, block, n_sim, rng):
    """Protein families gained and lost along one genus tree, as in script 116.
    A share `block` of them moves as one unit. All families have the same
    preference, so host can change how many there are, not which kinds.
    Returns the number of proteins and of kinds, genomes x simulations."""
    mrca, kids, blen, under, index, hist = sub
    unit = np.arange(len(kinds))
    together = np.random.default_rng(len(kinds)).permutation(len(kinds))[:int(round(block * len(kinds)))]
    if len(together):
        unit[together] = together[0]
    units, inverse = np.unique(unit, return_inverse=True)
    order = np.argsort(kinds, kind="stable")
    order = order[kinds[order] >= 0]
    starts = np.r_[0, np.where(np.diff(kinds[order]))[0] + 1]
    total = sum(blen[nd] for nd in under if nd != mrca)
    shape, want = (n_sim, len(units)), {0: p_ref, 1: p_amph}
    st = {mrca: rng.random(shape, dtype=np.float32) < want[hist[mrca]]}
    number, kind = np.zeros((len(index), n_sim)), np.zeros((len(index), n_sim))
    for nd in under:
        if nd in index:
            present = st[nd][:, inverse]
            number[index[nd]] = present.sum(1)
            kind[index[nd]] = np.logical_or.reduceat(present[:, order], starts, axis=1).sum(1)
        for k in kids[nd]:
            redraw = rng.random(shape, dtype=np.float32) < 1 - np.exp(-rate * blen[k] / total)
            st[k] = np.where(redraw, rng.random(shape, dtype=np.float32) < want[hist[k]], st[nd])
        del st[nd]
    return number, kind


def log2p(x):
    return np.log2(x + 1.0)


G = {}     # tree, design and fits, shared with the worker processes


def cell(job):
    """One simulated setting. mode 'count': no host difference in number or
    kinds. mode 'variety': host changes the number, not the variety."""
    mode, pool, block, rate, p_amph, p_ref, n_sim, seed, effects = job
    rng = np.random.default_rng(seed)
    kinds = make_pool(*pool)
    sims = [simulate_repertoires(G["subtree"][g], rate, p_amph, p_ref, kinds, block, n_sim, rng) for g in GENERA]
    number, kind = (np.vstack([s[i] for s in sims]) for i in (0, 1))
    host, out = G["host"], {}
    if mode == "count":
        for eff in effects:
            for what, y in (("number", number), ("kinds", kind)):
                y = log2p(y)
                b, _, p, _, _, _ = G["main"].fit(y[:, y.std(0) > 0] + np.log2(eff) * host[:, None], 2)
                out[what, eff] = np.where((eff == 1) | (b > 0), p, 1.0)
        return out
    for eff in effects:
        out["variety", eff] = np.ones(n_sim)
    for j in range(n_sim):
        keep = np.where(number[:, j] >= MIN_PROTEINS)[0]
        cells = Counter(zip(G["genus2"][keep], host[keep]))
        if len(cells) < 4 or min(cells.values()) < MIN_CELL:
            for eff in effects:
                out["variety", eff][j] = np.nan       # would not be judged
            continue
        X = variety_design(G["genus2"][keep], host[keep], G["comp_s"][keep], number[keep, j])
        model = VarietyFit(G["C"][np.ix_(keep, keep)])
        for eff in effects:
            y = log2p(kind[keep, j]) + np.log2(eff) * host[keep]
            b, _, p, _, _ = model.fit(X, y, number[keep, j], 2)
            out["variety", eff][j] = p if eff == 1 or b > 0 else 1.0
    out = {k: v[~np.isnan(v)] for k, v in out.items()}
    return out


def shared_range(proteins, is_amph):
    """Genomes inside the range of protein numbers that both groups cover."""
    a, r = proteins[is_amph], proteins[~is_amph]
    if not len(a) or not len(r):
        return np.zeros(len(proteins), bool)
    return (proteins >= max(a.min(), r.min())) & (proteins <= min(a.max(), r.max()))


# -------------------------------------------------------------- verdicts
def passes(rows, cut):
    """rows: pooled first, then one per genus, each (difference, p)."""
    sign = np.sign(rows[0][0])
    return bool(sign != 0 and rows[0][1] < cut and all(np.sign(r[0]) == sign for r in rows[1:]))


def verdict(main, cut, checks, judged=True):
    """main: filter -> rows for passes(). checks: label -> list of
    (difference, p or None), one per filter; None means only the sign counts."""
    if not judged:
        return "CANNOT BE JUDGED, too few genomes inside the shared range of protein numbers"
    ok = {f: passes(main[f], cut) for f in FILTERS}
    signs = {np.sign(main[f][0][0]) for f in FILTERS}
    if all(ok.values()) and len(signs) == 1:
        sign = signs.pop()
        text = "%s IN AMPHIBIAN, both filters" % ("HIGHER" if sign > 0 else "LOWER")
        for label, rows in checks.items():
            if any(np.sign(b) != sign or (p is not None and p >= cut) for b, p in rows):
                text += "; " + label
        return text
    if any(ok.values()):
        return "DEPENDS ON THE FILTER, no claim"
    return "NO DIFFERENCE DETECTED, which does not show that the groups are the same"


# --------------------------------------------------------------- inputs
def recount(rows):
    """Counts per genome and filter from proteins.tsv, for checking genomes.tsv."""
    seen = defaultdict(list)
    for r in rows:
        seen["all_hits", r["genome"]].append(r)
        if r["partial"] == "00" and r["overlap"] == "0":
            seen["complete_nonoverlap", r["genome"]].append(r)
    out = {}
    for key, v in seen.items():
        extra = [(r["core"], r["extra_accessions"]) for r in v if r["extra_accessions"]]
        out[key] = (len(v), len(extra), len(set(extra)))
    return out


def need_columns(rows, path, columns):
    missing = [c for c in columns if not rows or c not in rows[0]]
    if missing:
        die("%s has no column %s" % (path, missing[0]))


def load():
    scores = read_tsv(SCORES)
    need_columns(scores, SCORES, ("genome", "genus", "group", "completeness", "n50"))
    cells = Counter((u["genus"], u["group"]) for u in scores)
    print("INPUT CHECKS")
    for k in sorted(EXPECT_CELLS):
        print("  %-14s %-10s %3d  expected %3d" % (k + (cells[k], EXPECT_CELLS[k])))
    if dict(cells) != EXPECT_CELLS:
        die("genome counts differ from script 116")
    units = sorted(scores, key=lambda u: (GENERA.index(u["genus"]), u["genome"]))
    at = {u["genome"]: i for i, u in enumerate(units)}
    if len(at) != len(units):
        die("a genome is listed twice in " + SCORES)
    with open(SUCCESS) as fh:
        if "124 genomes. %d proteins." % EXPECT_PROTEINS not in fh.read():
            die("SUCCESS.txt is not from the expected domain screen")
    rows = read_tsv(COUNTS)
    need_columns(rows, COUNTS, ("genome", "genus", "group", "filter", "eligible_proteome", "completeness", "n50",
                                "proteins", "with_partner", "distinct_core_partner_sets"))
    again = read_tsv(PROTEINS)
    need_columns(again, PROTEINS, ("genome", "core", "extra_accessions", "partial", "overlap"))
    again = recount(again)
    data = {f: np.full((3, len(units)), np.nan) for f in FILTERS}
    for r in rows:
        i, f = at.get(r["genome"]), r["filter"]
        if i is None or f not in data or not np.isnan(data[f][0, i]):
            die("unknown or repeated row in genomes.tsv: %s %s" % (r["genome"], f))
        u = units[i]
        if any(r[c] != u[c] for c in ("genus", "group")) or any(
                abs(float(r[c]) - float(u[c])) > 1e-6 for c in ("completeness", "n50")):
            die("genomes.tsv and the script 116 table disagree on " + r["genome"])
        if r["eligible_proteome"] != "1":
            die("no gene completeness flags for " + r["genome"])
        v = tuple(int(r[c]) for c in ("proteins", "with_partner", "distinct_core_partner_sets"))
        if v != again.get((f, r["genome"]), (0, 0, 0)):
            die("genomes.tsv and proteins.tsv give different counts for %s %s" % (r["genome"], f))
        data[f][:, i] = v
    if any(np.isnan(d).any() for d in data.values()):
        die("a genome has no row for one of the filters")
    if data["all_hits"][0].sum() != EXPECT_PROTEINS:
        die("expected %d proteins, got %d" % (EXPECT_PROTEINS, data["all_hits"][0].sum()))
    for (f, g, h), want in EXPECT_MEDIANS.items():
        ix = [i for i, u in enumerate(units) if u["genus"] == g and u["group"] == h]
        got = tuple(float(np.median(data[f][k, ix])) for k in (0, 2))
        if got != want:
            die("medians for %s %s %s are %s, expected %s" % (f, g, h, got, want))
    print("  %d proteins, counts confirmed from proteins.tsv, medians as printed by the screen" % EXPECT_PROTEINS)
    return units, data


def load_tree(units, host):
    names = [u["genome"] for u in units]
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
    tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True, rooting="force-unrooted")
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
    C, subtree = np.zeros((len(names), len(names))), {}
    gidx = {g: [i for i, u in enumerate(units) if u["genus"] == g] for g in GENERA}
    print("\nTREE WITHIN EACH GENUS")
    node_tip = {v: k for k, v in tip_node.items()}
    for g in GENERA:
        ix = gidx[g]
        other = GENERA[1 - GENERA.index(g)]
        mrca, kids, blen, under = genus_subtree(adj, tip_node, [tips[i] for i in ix], tips[gidx[other][0]])
        index = {tip_node[tips[i]]: k for k, i in enumerate(ix)}
        extra = [node_tip[x] for x in under if x in node_tip and x not in index]
        ntr, hist = host_history(mrca, kids, under, {tip_node[tips[i]]: int(host[i]) for i in ix})
        subtree[g] = (mrca, kids, blen, under, index, hist)
        C[np.ix_(ix, ix)] = covariance(mrca, kids, blen, under, index)
        print("  %-14s %d genomes, host transitions %d, other tips inside the clade %d"
              % (g, len(ix), ntr, len(extra)))
        if len(extra) > 5:
            die("%s is not close to a single clade in this tree" % g)
    return C, subtree, gidx


# ------------------------------------------------------------- the run
def calibrate(workers):
    """Sets both cutoffs, measures them again, and prints power."""
    settings = [(pool, block, rate) for pool in POOLS for block in BLOCKS for rate in RATES]

    def jobs(seed, effects):
        out = []
        for i, (pool, block, rate) in enumerate(settings):
            families, per_kind, hi, lo = pool
            for j, pref in enumerate((hi, lo)):
                out.append(("count", (families, per_kind), block, rate, pref, pref, N_COUNT,
                            [SEED, seed, i, j], effects[0]))
            out.append(("variety", (families, per_kind), block, rate, hi, lo, N_VARIETY,
                        [SEED, seed, i, 2], effects[1]))
        return out

    cut = {"count": ALPHA, "variety": ALPHA}
    for job, res in zip(jobs(0, ((1,), (1,))), workers.map(cell, jobs(0, ((1,), (1,))), 1)):
        for p in res.values():
            if len(p) >= 500:
                cut[job[0]] = min(cut[job[0]], np.quantile(p, CALIBRATE * ALPHA))
    print("\nPOWER ON THE REAL TREE, before any comparison between hosts")
    print("  CUTOFF number and kinds p < %.3g, variety p < %.3g" % (cut["count"], cut["variety"]))
    print("  Protein families are gained and lost along the tree, in NEW simulations that")
    print("  did not set the cutoffs. 'block' = share of families that move together,")
    print("  'changes' = mean redraws per family. False positive: worst value. For number")
    print("  and kinds neither host differs. For variety the number differs about fourfold,")
    print("  the variety does not. Power: amphibian counts multiplied by the factor shown.")
    print("  'judged' = simulated data sets with enough genomes for the variety test.")
    print("  %8s %6s %8s | %8s %6s %6s | %8s %6s %6s %7s" % (
        "families", "block", "changes", "counts", "x1.5", "x3", "variety", "x1.25", "x1.5", "judged"))
    check = jobs(1, ((1, 1.5, 3), (1, 1.25, 1.5)))
    results, worst, rows = workers.map(cell, check, 1), {"count": 0.0, "variety": 0.0}, []
    for i, (pool, block, rate) in enumerate(settings):
        a, b, v = results[3 * i:3 * i + 3]
        rate_at = lambda res, eff, c: [np.mean(p < c) for (_, e), p in res.items() if e == eff]
        fp = max(rate_at(a, 1, cut["count"]) + rate_at(b, 1, cut["count"]))
        power = [min(rate_at(a, e, cut["count"]) + rate_at(b, e, cut["count"])) for e in (1.5, 3)]
        judged = len(v["variety", 1])
        vr = [rate_at(v, e, cut["variety"])[0] if judged >= 500 else np.nan for e in (1, 1.25, 1.5)]
        worst["count"] = max(worst["count"], fp)
        if judged >= 500:
            worst["variety"] = max(worst["variety"], vr[0])
        rows.append(vr[0])
        print("  %8d %6.1f %8d | %8.4f %6.2f %6.2f | %8.4f %6.2f %6.2f %6.0f%%"
              % ((pool[0], block, rate, fp) + tuple(power) + tuple(vr) + (100.0 * judged / N_VARIETY,)))
    if np.all(np.isnan(rows)):
        die("rule 3, the variety test could not be calibrated in any setting")
    print("  highest false positive rate: counts %.4f, variety %.4f, limit %.4f"
          % (worst["count"], worst["variety"], ALPHA))
    if max(worst.values()) > ALPHA:
        die("rule 3, a false positive rate is above the limit")
    print("  rule 3 passed")
    return cut


def main():
    print(RULES)
    inputs = {"domain screen genomes.tsv": [COUNTS], "domain screen proteins.tsv": [PROTEINS],
              "domain screen SUCCESS.txt": [SUCCESS], "within_genus_relatedness_scores.tsv": [SCORES],
              "figure_tree.nwk": [TREE], "figure_tree_metadata_genus.tsv": [TMETA]}
    for v in inputs.values():
        if not os.path.isfile(v[0]):
            die("missing input " + v[0])
    for p in (OUT, OUT_GEN, OUT_PROV):
        if os.path.exists(p):
            die("output exists, refusing to overwrite " + p)
    prov = provenance(inputs)
    units, data = load()
    n = len(units)
    host = np.array([u["group"] == "amphibian" for u in units], float)
    genus2 = np.array([u["genus"] == GENERA[1] for u in units], float)
    comp = np.array([float(u["completeness"]) for u in units])
    logn50 = np.log10([float(u["n50"]) for u in units])
    comp_s, n50_s, one = (comp - comp.mean()) / 10.0, logn50 - logn50.mean(), np.ones(n)
    C, subtree, gidx = load_tree(units, host)
    X = np.c_[one, genus2, host, comp_s]
    G.update(subtree=subtree, C=C, host=host, genus2=genus2, comp_s=comp_s, main=GLS(X, C))
    with multiprocessing.get_context("fork").Pool(PROCESSES) as workers:
        cut = calibrate(workers)

    every, near, table = np.arange(n), np.where(comp >= NEAR_COMP)[0], []

    def add(question, f, model, role, m, b, se, p, lam, df):
        half = stats.t.ppf(0.975, df) * se
        table.append(dict(question=question, filter=f, model=model, role=role, n=m, b=b, se=se, p=p, lam=lam, df=df,
                          lo=b - half, hi=b + half, log=model != "square roots"))
        return b, p

    def count_fit(question, f, model, role, y, design, keep, col, grid=LAMBDAS):
        b, se, p, lam, _, df = GLS(design[keep], C[np.ix_(keep, keep)], grid).fit(y[keep], col)
        return add(question, f, model, role, len(keep), b[0], se[0], p[0], lam[0], df)

    def variety_fit(f, model, role, keep, by, more=None, lam=None, genus=None):
        P, K = by[keep], data[f][2][keep]
        design = variety_design(genus2[keep], host[keep], comp_s[keep], P)
        if more is not None:
            design = np.c_[design, more[keep]]
        if genus is not None:
            design = np.delete(design, 1, 1)
        b, se, p, lam, df = VarietyFit(C[np.ix_(keep, keep)]).fit(
            design, log2p(K), P, 2 if genus is None else 1, lam)
        return add("variety", f, model, role, len(keep), b, se, p, lam, df)

    verdicts = {}
    for question, row in (("number", 0), ("kinds", 2)):
        rows, frag, scale = {}, [], []
        for f in FILTERS:
            y = log2p(data[f][row])
            rows[f] = [count_fit(question, f, "genus+host+completeness", "decision", y, X, every, 2)]
            for g in GENERA:
                rows[f].append(count_fit(question, f, "only_" + g, "sign, rule 1", y, np.c_[one, host, comp_s],
                                         np.array(gidx[g]), 1))
            frag.append(count_fit(question, f, "main+log10_N50", "rule 4", y, np.c_[X, n50_s], every, 2))
            scale.append(count_fit(question, f, "square roots", "rule 4", np.sqrt(data[f][row]), X, every, 2))
            count_fit(question, f, "at least 90% complete", "context", y, X, near, 2)
            count_fit(question, f, "main, lambda 0", "context", y, X, every, 2, np.array([0.0]))
            count_fit(question, f, "main, lambda 1", "context", y, X, every, 2, np.array([1.0]))
        verdicts[question] = verdict(rows, cut["count"], {"FRAGMENTATION NOT EXCLUDED": frag,
                                                          "DEPENDS ON THE SCALE": scale})

    print("\nVARIETY, genomes with at least %d proteins and those inside the shared range" % MIN_PROTEINS)
    print("  %-20s %-14s %-10s %6s %7s %9s %12s" % ("filter", "genus", "group", "all", "usable", "in range",
                                                  "shared range"))
    judged, keep, inside = True, {}, {}
    for f in FILTERS:
        P = data[f][0]
        keep[f] = np.where(P >= MIN_PROTEINS)[0]
        inside[f] = []
        for g in GENERA:
            ix = np.array([i for i in gidx[g] if P[i] >= MIN_PROTEINS])
            here = ix[shared_range(P[ix], host[ix] == 1)]
            inside[f] += list(here)
            for lab, h in (("amphibian", 1), ("reference", 0)):
                k = int((host[here] == h).sum())
                judged = judged and k >= MIN_CELL
                print("  %-20s %-14s %-10s %6d %7d %9d %12s" % (
                    f, g, lab, sum(host[i] == h for i in gidx[g]), (host[ix] == h).sum(), k,
                    "%d to %d" % (P[here].min(), P[here].max()) if len(here) else "none"))
    if judged:
        rows, frag, near_range, partner = {}, [], [], []
        for f in FILTERS:
            P, W = data[f][0], data[f][1]
            rows[f] = [variety_fit(f, "genus+host+completeness+number", "decision", keep[f], P)]
            for g in GENERA:
                rows[f].append(variety_fit(f, "only_" + g, "sign, rule 2",
                                           np.array([i for i in keep[f] if units[i]["genus"] == g]), P, genus=g))
            frag.append(variety_fit(f, "main+log10_N50", "rule 4", keep[f], P, more=n50_s))
            near_range.append((variety_fit(f, "inside the shared range", "rule 4, sign", np.array(inside[f]), P)[0],
                               None))
            partner.append(variety_fit(f, "number = with another domain", "rule 4",
                                       np.where(W >= MIN_PROTEINS)[0], W))
            variety_fit(f, "main, lambda 0", "context", keep[f], P, lam=LAMBDAS_V[0])
            variety_fit(f, "main, lambda 1", "context", keep[f], P, lam=LAMBDAS_V[-1])
        verdicts["variety"] = verdict(rows, cut["variety"], {
            "FRAGMENTATION NOT EXCLUDED": frag, "DEPENDS ON GENOMES OUTSIDE THE SHARED RANGE": near_range,
            "EXPLAINED BY MORE PROTEINS WITH ANOTHER DOMAIN": partner})
    else:
        verdicts["variety"] = verdict({}, None, {}, judged=False)

    print("\nRESULTS. ratio = amphibian over reference for count + 1, with 95% interval")
    print("  Square root rows show a difference in square roots instead of a ratio.")
    last = None
    for t in table:
        if (t["question"], t["filter"]) != last:
            last = (t["question"], t["filter"])
            print("\n  %s, %s" % last)
            print("    %-32s %4s %7s %16s %9s %7s" % ("model", "n", "ratio", "95% interval", "p", "lambda"))
        show = [2 ** t[k] if t["log"] else t[k] for k in ("b", "lo", "hi")]
        print("    %-32s %4d %7.2f %7.2f to %5.2f %9.2g %7.2f  %s"
              % ((t["model"], t["n"]) + tuple(show) + (t["p"], t["lam"], t["role"])))

    print("\n" + "=" * 74)
    for q in ("number", "kinds", "variety"):
        print("VERDICT  %-8s %s" % (q, verdicts[q]))
    print("CAVEATS  Seven and five host changes are few, and the tree is treated as known.")
    print("         The questions followed from the raw medians of the same genomes, so this")
    print("         is a robustness check. Uneven recovery of these genes between hosts is")
    print("         not excluded. An association with host is not a host effect.")

    with open(OUT, "w") as fh:
        fh.write("question\tfilter\tmodel\trole\tn\tdifference\tse\tdf\tp\tcutoff\tlambda\tscale\tratio\t"
                 "ratio_low\tratio_high\tverdict\n")
        for t in table:
            ratio = ["%.3f" % 2 ** t[k] if t["log"] else "NA" for k in ("b", "lo", "hi")]
            fh.write("\t".join([t["question"], t["filter"], t["model"], t["role"], str(t["n"]), "%.5f" % t["b"],
                                "%.5f" % t["se"], str(t["df"]), "%.4g" % t["p"],
                                "%.4g" % cut["variety" if t["question"] == "variety" else "count"],
                                "%.2f" % t["lam"], "log2(count+1)" if t["log"] else "sqrt(count)"] + ratio
                               + [verdicts[t["question"]] if t["role"] == "decision" else ""]) + "\n")
    with open(OUT_GEN, "w") as fh:
        fh.write("genome\tgenus\tgroup\tcompleteness\tn50\tfilter\tproteins\twith_partner\tkinds\t"
                 "inside_shared_range\n")
        for f in FILTERS:
            for i, u in enumerate(units):
                fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\n" % (
                    (u["genome"], u["genus"], u["group"], u["completeness"], u["n50"], f)
                    + tuple(data[f][:, i]) + (i in inside[f],)))
    with open(OUT_PROV, "w") as fh:
        fh.write("item\tvalue\n")
        for k, v in prov + [("p_cutoff_number_and_kinds", "%.5g" % cut["count"]),
                            ("p_cutoff_variety", "%.5g" % cut["variety"])] + [
                                ("verdict " + q, v) for q, v in verdicts.items()]:
            fh.write("%s\t%s\n" % (k, v))
    for p in (OUT, OUT_GEN, OUT_PROV):
        print("wrote " + p)


if __name__ == "__main__":
    main()
# CDG_PROTEIN_COUNTS_V1_20261228
