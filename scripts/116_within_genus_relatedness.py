#!/usr/bin/env python3
# Host differences in motility, attachment and sensing genes are tested against relatedness within two genera.
# Output: results/within_genus_relatedness.tsv, with _sets, _scores and _provenance tables beside it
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
  1. Each system is a set of orthologous groups (OGs) from a fixed candidate
     list. An OG is kept only if at least 80% of its own proteins in these
     genomes carry direct evidence for the function (KofamScan call above
     threshold, or a Pfam 38.2 domain at gathering threshold). The direction
     and q value of the R8 result play no part.
  2. A genome carries an OG only through a protein that has that evidence.
     Score of a genome = fraction of the kept OGs that it carries.
  3. Generalised least squares, score ~ genus + host + completeness. Residual
     covariance comes from the protein tree within each genus (rooted at the
     genus stem, scaled to mean height 1). Pagel's lambda is estimated by REML:
     0 = relatives no more alike than strangers, 1 = Brownian motion.
  4. Power is computed on the real tree, host labels and completeness values
     BEFORE any gene score is made, in two ways: normally distributed traits,
     and genes gained and lost along the branches with a host preference. The
     second is the realistic one. Genes of one system often move together, so
     it is run with none, half and all of the genes moving as one block. A
     slowly changing gene that follows host looks like ancestry, so the
     correction can remove a true host effect.

THREE SEPARATE LIMITATIONS, KEPT SEPARATE
  completeness           a covariate in every model
  fragmentation          a second model adds log10 N50; can only add a flag
  differential recovery  translation genes (COG J) are a diagnostic negative
                         control. They can raise a flag. They are not used to
                         correct any score, and recovery of the tested genes
                         themselves is NOT controlled.

WHY PROTEIN EVIDENCE
  The eggNOG table gives domains and KOs gathered over a whole orthologous
  group in many species. COG1490 (dtd) is listed with GGDEF that way. Those
  labels do not show what the proteins in these genomes contain. The KofamScan
  and Pfam files of work/annot_154 were made from the proteins themselves.

WHAT THE GENE SETS CAN AND CANNOT SAY
  type_IV_pilus_core  best KO is a type IV pilus KO, not its type II secretion
                      or competence relative. No candidate OG reached 80%, so
                      this system is NOT TESTED. That is a limit of the
                      annotation, not evidence that the genes are absent, and
                      no attachment claim can be made from this script.
                      COG2804 (pilB) was added as a candidate after its host
                      difference was known (post hoc). It did not pass.
  c_di_GMP_domains    proteins with a GGDEF or EAL domain. Possible c-di-GMP
                      metabolism, not proven enzyme activity or signalling.

TWO WAYS TO RUN
  --sets-only  tests every candidate OG against the protein evidence, writes
               the include/exclude table and stops. Nothing is split by host.
  (no option)  the full test. It needs that table committed, and stops if it
               would now choose different OGs.

Reads   ruminococcaceae-agent/work/ (focal_genus_pangenome, annot_154,
        cazy_focal, rep_tree)
Writes  herptile-bacillota-project/results/within_genus_relatedness.tsv
        and _sets, _scores, _provenance (checksums, versions, commit)
        with --sets-only: within_genus_relatedness_curation.tsv only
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
WORK = os.path.join(ROOT, "work/focal_genus_pangenome")
MATD = os.path.join(WORK, "matrices")
PRES = os.path.join(MATD, "presence_og_bacteria.tsv")
UNIT = os.path.join(MATD, "unit_metadata.tsv")
C2OG = os.path.join(MATD, "cluster_to_og.tsv")
ANN = os.path.join(WORK, "eggnog/focal.emapper.annotations")
CLU = os.path.join(WORK, "clu_covmode1_cluster.tsv")
PDIR = os.path.join(WORK, "proteomes")
TARGETS = os.path.join(ROOT, "work/cazy_focal/cazy_targets.tsv")
KODIR = os.path.join(ROOT, "work/annot_154/kofam")
PFDIR = os.path.join(ROOT, "work/annot_154/pfam")
GDIR = os.path.join(WORK, "genomes")
TREE = os.path.join(ROOT, "work/rep_tree/figure_tree.nwk")
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(REPO, "results/within_genus_relatedness.tsv")
OUT_PROV = os.path.join(REPO, "results/within_genus_relatedness_provenance.tsv")
OUT_CUR = os.path.join(REPO, "results/within_genus_relatedness_curation.tsv")
OUT_SETS = os.path.join(REPO, "results/within_genus_relatedness_sets.tsv")
OUT_SCORES = os.path.join(REPO, "results/within_genus_relatedness_scores.tsv")

GENERA = ["Anaerotruncus", "UBA866"]
EXPECT_CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
                ("UBA866", "amphibian"): 52, ("UBA866", "reference"): 10}
EXPECT_OGS = 3345
EXPECT_TIPS = 1652
AMPH_ARMS = {"herptile", "ehi_amphibian"}

PRIMARY = ["flagellar_assembly", "type_IV_pilus_core", "c_di_GMP_domains"]
CONTROL = "translation_control"
ALPHA = 0.05 / len(PRIMARY)
TARGET = 0.25        # an MDE above this set fraction is marked LOW POWER
POWER = 0.80
MIN_OGS = 3
POST_HOC = {"COG2804": "pilB, added as a candidate after its host difference was known"}
LAMBDAS = np.linspace(0.0, 1.0, 51)
N_SIM = 2000
N_SIM_GENES = 10000
RATES, BLOCKS = (5, 15, 40), (0.0, 0.5, 1.0)
CALIBRATE = 0.75     # cutoffs are set at this share of the nominal rate
SEED = 20261225
SETS_ONLY = "--sets-only" in sys.argv[1:]

KEEP_SHARE = 0.80    # an OG is kept if this share of its proteins has evidence
CANDIDATES = {
    "flagellar_assembly": """COG0373 COG1157 COG1256 COG1291 COG1298 COG1317 COG1338
        COG1344 COG1345 COG1360 COG1377 COG1516 COG1536 COG1558 COG1648 COG1677 COG1684
        COG1749 COG1766 COG1815 COG1843 COG1868 COG1886 COG1987 COG3190 COG4786""".split(),
    "type_IV_pilus_core": """COG1459 COG2165 COG2804 COG2805 COG3850 COG4968 COG4969
        COG4972""".split(),
    "c_di_GMP_domains": """COG0705 COG1490 COG1587 COG1691 COG1776 COG2199 COG2200 COG2202
        COG2203 COG3287 COG3292 COG3434 COG3437 COG3629 COG3706 COG3887 COG4252
        COG5001""".split()}
# Left out whatever the evidence says, because the main function is another one.
EXCLUDE = {
    "COG0373": "hemA, tetrapyrrole synthesis",
    "COG1648": "cysG/hemA, tetrapyrrole synthesis",
    "COG3850": "mixes pilJ with other sensor kinases, sensing and not pilus machinery",
    "COG1490": "dtd, D-aminoacyl-tRNA deacylase",
    "COG1587": "cobA/hemC, tetrapyrrole synthesis",
    "COG1691": "larB/cpmA, AIR carboxylase family",
    "COG3887": "gdpP/yybT, degenerate GGDEF, cleaves c-di-AMP (PMID 19901023)"}
# KOs that name the function itself. Relatives with their own KO do not count.
FLAGELLAR_KO = set("""K02387 K02388 K02389 K02390 K02391 K02392 K02396 K02397 K02400 K02401
    K02406 K02407 K02408 K02409 K02410 K02411 K02412 K02416 K02417 K02418 K02419 K02420
    K02421 K02422 K02556 K02557""".split())
PILUS_KO = set("K02650 K02652 K02653 K02655 K02662 K02669".split())
# Pfam families specific to flagella. Families shared with type III secretion
# or with other motors (FliP, Bac_export, FHIPEP, MotA_ExbB, OmpA) are not used.
FLAGELLAR_PFAM = set("""Flagellin_N Flagellin_C FliD_N FliD_C Flg_bb_rod Flg_bbr_C FlaE FlgD
    FlgD_ig FLgD_tudor FliE FliS FliO FliG_N FliG_M FliG_C FliM""".split())
CDG_PFAM = {"PF00990": "GGDEF", "PF00563": "EAL"}

RULES = """RULES FIXED BEFORE THIS RUN
  1. DETECTED: host coefficient positive (higher in amphibian), p below the
     cutoff in the pooled model with lambda estimated, AND positive in each
     genus fitted alone. Significance is not required in each genus.
     CUTOFF: 0.05/3, lowered to whatever value keeps the simulated false
     positive rate at or below three quarters of 0.05/3 (0.0125) in every cell
     of the gene gain and loss table with none or half of the genes moving as
     one block. A second, STRICT cutoff also covers all genes moving as one
     block, the worst case.
     Both are set before any gene score is made. DETECTED is decided by the
     first and says whether the second is also passed.
  2. If rule 1 fails and the difference is positive with p below 0.05/3 when
     the tree is ignored (lambda 0): ASSOCIATION NOT DETECTED AFTER
     PHYLOGENETIC CORRECTION. This does not show that ancestry explains the
     association. Otherwise: NO DIFFERENCE DETECTED. LOW POWER is added when
     the smallest difference detectable with 80% power (MDE) exceeds 0.25 of
     the set. None of these may be written as "no association", because the
     simulated power below can be low even when the MDE is small.
  3. Translation genes are a diagnostic only. If they are higher in amphibian
     at p < 0.05, every DETECTED carries RECOVERY BIAS NOT EXCLUDED and must be
     reported with it. No score is corrected.
  4. If adding log10 N50 loses p below the cutoff or the positive sign,
     DETECTED must be reported with FRAGMENTATION NOT EXCLUDED.
  5. The false positive rates at both cutoffs are measured again in 10,000 new
     simulations per cell with a different seed. None may exceed the nominal
     0.05/3. There is no tolerance above it: the margin comes from setting the
     cutoffs at 0.0125. If one does exceed it, the script stops before any
     score.
  6. A set with fewer than 3 kept OGs is reported as NOT TESTED: insufficient
     verified OGs. That says nothing about whether the genes are present. The
     cutoff stays at 0.05/3 although fewer sets are tested, which is stricter.
  7. Rows marked "context" (lambda fixed at 1, non-gut references removed)
     cannot change a verdict. One-genus rows are used for their sign only.
  8. GENE SETS. A candidate OG is kept if at least 80% of its proteins have
     direct evidence: flagellar, best KO is a flagellar KO or a flagellum
     specific Pfam domain; pilus, best KO is a type IV pilus KO; c-di-GMP, a
     GGDEF (PF00990) or EAL (PF00563) domain in the protein itself. Below 80%
     it is AMBIGUOUS and only listed. Seven OGs are excluded beforehand
     because their main function is another one.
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


def read_calls(gid):
    """Direct evidence for each protein of one genome: the best KofamScan KO
    above its threshold (highest score) and the Pfam accessions and names."""
    ko, score, pfam, program = {}, {}, defaultdict(set), ""
    with open(os.path.join(KODIR, gid + ".kofam.tsv")) as fh:
        for line in fh:
            if line[0] == "*":
                f = line.rstrip("\n").split("\t")
                if float(f[4]) > score.get(f[1], -1e9):
                    ko[f[1]], score[f[1]] = f[2], float(f[4])
    with open(os.path.join(PFDIR, gid + ".domtbl")) as fh:
        for line in fh:
            if line[0] == "#":
                if line.startswith("# Program:"):
                    program = line.split()[2]
                continue
            f = line.split(None, 5)
            pfam[f[0]].add((f[4].split(".")[0], f[3]))
    # hmmsearch puts the protein in column 1 and the Pfam model in columns 4
    # and 5. hmmscan swaps them.
    if program != "hmmsearch":
        die("Pfam table of %s was written by '%s', expected hmmsearch" % (gid, program))
    return ko, pfam


def read_faa(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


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
for p in (PRES, UNIT, C2OG, ANN, CLU, TARGETS, TREE, TMETA):
    if not os.path.isfile(p):
        die("missing input " + p)
for p in (GDIR, PDIR, KODIR, PFDIR):
    if not os.path.isdir(p):
        die("missing folder " + p)
if not os.path.isdir(REPO):
    die("missing folder " + REPO)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
for p in ((OUT_CUR,) if SETS_ONLY else (OUT, OUT_SETS, OUT_SCORES, OUT_PROV)):
    if os.path.exists(p):
        die("output exists, refusing to overwrite " + p)

fastas = sorted(os.path.join(GDIR, f) for f in os.listdir(GDIR) if f.endswith(".fna"))
focal = [t for t in read_tsv(TARGETS) if t["set"] == "focal125"]
for t in focal:
    for p in (os.path.join(KODIR, t["genome_id"] + ".kofam.tsv"),
              os.path.join(PFDIR, t["genome_id"] + ".domtbl"), t["proteome"]):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            die("missing or empty " + p)
prov = provenance({"presence_og_bacteria.tsv": [PRES], "unit_metadata.tsv": [UNIT],
                   "cluster_to_og.tsv": [C2OG], "focal.emapper.annotations": [ANN],
                   "clu_covmode1_cluster.tsv": [CLU], "cazy_targets.tsv": [TARGETS],
                   "focal kofam files, by name": sorted(
                       os.path.join(KODIR, t["genome_id"] + ".kofam.tsv") for t in focal),
                   "focal pfam files, by name": sorted(
                       os.path.join(PFDIR, t["genome_id"] + ".domtbl") for t in focal),
                   "figure_tree.nwk": [TREE], "figure_tree_metadata_genus.tsv": [TMETA],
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
        % (len(ogs), len(head), EXPECT_OGS, len(names)))
P = np.array(rows, float)[:, [head.index(g) for g in names]]
ogi = {o: i for i, o in enumerate(ogs)}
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
for c in ("Preferred_name", "COG_category"):
    if c not in hdr:
        die("column %s missing from the eggNOG annotations" % c)

gene, total, trans = defaultdict(Counter), Counter(), Counter()
cluster_og = {}
wanted = {o for v in CANDIDATES.values() for o in v}
for row in read_tsv(C2OG):
    o = row["og_bacteria"]
    if o in wanted:
        cluster_og[row["cluster"]] = o
    if o in ogi and row["cluster"] in ann:
        x = ann[row["cluster"]]
        total[o] += 1
        trans[o] += x["COG_category"] == "J"
        if x["Preferred_name"].strip() not in ("", "-"):
            gene[o][x["Preferred_name"].strip()] += 1
lost = sorted(wanted - set(ogi))
if lost:
    die("candidate OGs missing from the presence matrix: " + " ".join(lost))
name_of = {o: gene[o].most_common(1)[0][0] if gene[o] else "-" for o in ogs}
# negative control: at least half of the clusters are COG category J, and the
# OG is in at least half of all genomes
control = [o for o in ogs if total[o] and trans[o] * 2 >= total[o] and P[ogi[o]].mean() >= 0.5]
if len(control) < 5:
    die("too few translation OGs for the negative control")

# ---------------------------------------------- evidence from the proteins
unit_ix = {g: i for i, g in enumerate(names)}
proteins = defaultdict(dict)          # genome -> protein -> candidate OG
with open(CLU) as fh:
    for line in fh:
        rep, mem = line.rstrip("\n").split("\t")[:2]
        if rep in cluster_og:
            g, pid = mem.split("|", 1)
            if g in unit_ix:
                proteins[g][pid] = cluster_og[rep]
target = {norm("%s__%s__%s" % (t["genus"], t["arm"], t["genome_id"])): t for t in focal}
lost = [g for g in names if norm(g) not in target]
if lost:
    die("%d genomes are not in cazy_targets.tsv, first: %s" % (len(lost), lost[0]))


def has_evidence(kind, ko, pfam):
    if kind == "flagellar_assembly":
        return ko in FLAGELLAR_KO or bool({n for _, n in pfam} & FLAGELLAR_PFAM)
    if kind == "type_IV_pilus_core":
        return ko in PILUS_KO
    return bool({a for a, _ in pfam} & set(CDG_PFAM))


kind_of = {o: s for s, v in CANDIDATES.items() for o in v}
n_prot, n_good = Counter(), Counter()
kos, fams = defaultdict(Counter), defaultdict(Counter)
verified = {o: np.zeros(len(names)) for o in wanted}
unmatched = n_all = 0
cdg_all, cdg_in = 0, Counter()
for g in names:
    t = target[norm(g)]
    ko, pfam = read_calls(t["genome_id"])
    for pid, v in pfam.items():
        for a, nm in v:
            if a in CDG_PFAM and nm != CDG_PFAM[a]:
                die("%s is named %s in the Pfam table" % (a, nm))
    cdg_all += sum(bool({a for a, _ in v} & set(CDG_PFAM)) for v in pfam.values())
    # The clusters and the annotation come from two Prodigal runs on the same
    # genome, so proteins are matched by sequence, not by name.
    clustered, annotated = read_faa(os.path.join(PDIR, g + ".faa")), defaultdict(list)
    for pid, q in read_faa(t["proteome"]).items():
        annotated[q].append(pid)
    for pid, o in proteins[g].items():
        if pid not in clustered:
            die("protein %s of %s is not in its proteome" % (pid, g))
        n_all += 1
        same = annotated.get(clustered[pid])
        if not same:
            unmatched += 1
            continue
        q = pid if pid in same else same[0]
        n_prot[o] += 1
        kos[o][ko.get(q, "no KO")] += 1
        fams[o].update({nm for _, nm in pfam.get(q, ())} or {"no Pfam"})
        if has_evidence(kind_of[o], ko.get(q), pfam.get(q, set())):
            n_good[o] += 1
            verified[o][unit_ix[g]] = 1
        cdg_in[o] += bool({a for a, _ in pfam.get(q, set())} & set(CDG_PFAM))
print("\nPROTEIN EVIDENCE, all genomes together, host not used")
print("  candidate proteins %d, without an identical annotated protein %d" % (n_all, unmatched))
if unmatched > 0.01 * n_all:
    die("more than 1% of the candidate proteins cannot be matched to the annotation")

members, curation = {}, []
for s in PRIMARY:
    members[s] = []
    for o in CANDIDATES[s]:
        share = n_good[o] / float(n_prot[o]) if n_prot[o] else 0.0
        if o in EXCLUDE:
            what, why = "EXCLUDED", EXCLUDE[o]
        elif share >= KEEP_SHARE:
            what, why = "INCLUDED", "at least 80% of its proteins have direct evidence"
            members[s].append(o)
        else:
            what, why = "AMBIGUOUS", "fewer than 80% of its proteins have direct evidence, not scored"
        show = lambda c, k: "; ".join("%s (%d)" % v for v in c.most_common(k)) or "-"
        curation.append((s, o, name_of[o], what, why, n_prot[o], n_good[o], "%.3f" % share,
                         int(P[ogi[o]].sum()), int(verified[o].sum()), show(kos[o], 5), show(fams[o], 6)))
members[CONTROL] = control
CUR_COLS = ("set", "og", "eggnog_name", "decision", "reason", "n_proteins", "n_with_evidence",
            "share", "genomes_in_R8_matrix", "genomes_with_evidence", "best_KOs", "pfam_domains")
for s in PRIMARY:
    print("\n  %s, %d kept" % (s, len(members[s])))
    print("    %-9s %-8s %-10s %8s %6s %13s  %s" % ("og", "name", "decision", "proteins", "share",
                                                "genomes", "best KOs | Pfam domains"))
    for r in curation:
        if r[0] == s:
            print("    %-9s %-8s %-10s %8d %6s %5d of %4d  %s | %s"
                  % (r[1], r[2][:8], r[3], r[5], r[7], r[9], r[8],
                     "; ".join(r[10].split("; ")[:3]), "; ".join(r[11].split("; ")[:3])))
print("\n  genomes = with an evidenced protein, of those carrying the OG in the R8 matrix")
print("  %s, %d OGs" % (CONTROL, len(control)))
print("  proteins with a GGDEF or EAL domain in these genomes: %d, of which in kept OGs: %d"
      % (cdg_all, sum(cdg_in[o] for o in members["c_di_GMP_domains"])))
if SETS_ONLY:
    with open(OUT_CUR, "w") as fh:
        fh.write("\t".join(CUR_COLS) + "\n")
        for r in curation:
            fh.write("\t".join(map(str, r)) + "\n")
    print("wrote " + OUT_CUR)
    print("SETS ONLY, stopped before any score, prevalence by host or test")
    sys.exit(0)
rel = os.path.relpath(OUT_CUR, REPO)
if not os.path.isfile(OUT_CUR) or not git("ls-files", "--", rel) or git("status", "--porcelain", "--", rel):
    die("the gene set table must be made with --sets-only and committed first")
if [(r["og"], r["decision"]) for r in read_tsv(OUT_CUR)] != [(r[1], r[3]) for r in curation]:
    die("the gene sets differ from the committed table " + rel)
print("  gene sets are the same as in the committed table")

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
naive = GLS(X_main, C, np.array([0.0]))
main = GLS(X_main, C)
rng = np.random.default_rng(SEED)


def gene_p(model, size, rate, block, p_amph, p_ref, rng):
    Y = np.vstack([simulate_genes(subtree[g], rate, p_amph, p_ref, size, block, rng) for g in GENERA])
    Y = Y[:, Y.std(0) > 0]
    return [m.fit(Y, HOST) for m in model]


SIZES = sorted({len(members[s]) for s in PRIMARY if len(members[s]) >= MIN_OGS})
if not SIZES:
    die("no gene set has %d or more OGs left" % MIN_OGS)
CELLS = [(size, block, rate) for size in SIZES for block in BLOCKS for rate in RATES]
CUT = STRICT = ALPHA
for size, block, rate in CELLS:
    for pref in (0.5, 0.8):
        q = np.quantile(gene_p([main], size, rate, block, pref, pref, rng)[0][2], CALIBRATE * ALPHA)
        STRICT = min(STRICT, q)
        if block < 1:
            CUT = min(CUT, q)
print("\nPOWER ON THE REAL TREE, before any gene score is made")
print("  CUTOFF used from here on: p < %.3g. STRICT cutoff: p < %.3g" % (CUT, STRICT))
print("\n  Normally distributed traits, %d per cell, at the cutoff, lambda estimated" % N_SIM)
print("  each time. Effects are in residual standard deviations.")
print("  %-12s %14s %9s %9s %9s" % ("true lambda", "false positive", "0.5 SD", "1.0 SD", "1.5 SD"))
for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
    V = lam * C
    np.fill_diagonal(V, np.diag(C) + 1e-8)
    noise = np.linalg.cholesky(V) @ rng.standard_normal((n, N_SIM))
    line = []
    for eff in (0.0, 0.5, 1.0, 1.5):
        b, _, p, _, _, _ = main.fit(noise + eff * host[:, None], HOST)
        line.append(np.mean(p < CUT) if eff == 0 else np.mean((p < CUT) & (b > 0)))
    print("  %-12.2f %14.4f %9.2f %9.2f %9.2f" % ((lam,) + tuple(line)))
print("\n  Genes gained and lost along the tree, %d sets per cell. 'genes' = the real" % N_SIM_GENES)
print("  set sizes. 'changes' = mean redraws per gene over a genus tree. 'block' =")
print("  share of the genes gained and lost as one unit. False positives: same")
print("  preference in both hosts, 0.5 or 0.8, worse of the two, in NEW simulations")
print("  that did not set the cutoffs. Power: preference 0.90 amphibian, 0.35")
print("  reference, close to R8 pilC.")
print("  %-6s %6s %8s %16s %16s %10s %13s" % ("genes", "block", "changes", "false positive",
                                               "at STRICT", "power", "tree ignored"))
check, worst, worst_strict = np.random.default_rng(SEED + 1), 0.0, 0.0
for size, block, rate in CELLS:
    ps = [gene_p([main], size, rate, block, pref, pref, check)[0][2] for pref in (0.5, 0.8)]
    fp, fs = (max(np.mean(p < c) for p in ps) for c in (CUT, STRICT))
    worst_strict = max(worst_strict, fs)
    if block < 1:
        worst = max(worst, fp)
    a, b = gene_p([main, naive], size, rate, block, 0.90, 0.35, check)
    print("  %-6d %6.1f %8d %16.4f %16.4f %10.2f %13.2f"
          % (size, block, rate, fp, fs, np.mean((a[2] < CUT) & (a[0] > 0)),
             np.mean((b[2] < ALPHA) & (b[0] > 0))))
print("  Rows with block 1.0 are covered by the STRICT cutoff only.")
print("  highest false positive rate %.4f at the cutoff, %.4f at STRICT, limit %.4f"
      % (worst, worst_strict, ALPHA))
if max(worst, worst_strict) > ALPHA:
    die("rule 5, a false positive rate is above the nominal %.4f" % ALPHA)
print("  rule 5 passed")

a, r = P[ogi["COG1459"]][host == 1].mean(), P[ogi["COG1459"]][host == 0].mean()
print("\nCHECK pilC COG1459 prevalence %.3f / %.3f, R8 has 0.908 / 0.346" % (a, r))
if abs(a - 0.908) > 0.001 or abs(r - 0.346) > 0.001:
    die("presence matrix does not reproduce R8")

V_OG = {o: verified[o] if o in verified else P[ogi[o]] for m in members.values() for o in m}
scores = {s: np.mean([V_OG[o] for o in m], axis=0) for s, m in members.items() if len(m) >= MIN_OGS}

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
    fits[s] = d

print("\nRESULTS. host_diff = amphibian minus reference, as a fraction of the set.")
print("  MDE = smallest difference this model finds with 80%% power at p < %.3g." % CUT)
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
        verdict[s] = ("NOT TESTED: insufficient verified OGs (%d kept, %d needed). "
                      "Not evidence of biological absence" % (len(members[s]), MIN_OGS))
    else:
        d, m = fits[s], fits[s]["main"]
        if m["host_diff"] > 0 and m["p"] < CUT and all(d[g]["host_diff"] > 0 for g in GENERA):
            v = "DETECTED after relatedness and completeness"
            v += ("; ALSO PASSES THE STRICT CUTOFF" if m["p"] < STRICT else
                  "; NOT SHOWN IF ALL GENES MOVE AS ONE BLOCK")
            if ctl_bad:
                v += "; RECOVERY BIAS NOT EXCLUDED"
            if not (d["frag"]["host_diff"] > 0 and d["frag"]["p"] < CUT):
                v += "; FRAGMENTATION NOT EXCLUDED"
        elif m["p"] < CUT:
            v = "NOT CONSISTENT, significant but negative or opposite in one genus"
        else:
            if d["naive"]["host_diff"] > 0 and d["naive"]["p"] < ALPHA:
                v = "ASSOCIATION NOT DETECTED AFTER PHYLOGENETIC CORRECTION"
            else:
                v = "NO DIFFERENCE DETECTED"
            if m["mde"] > TARGET:
                v += "; LOW POWER"
        verdict[s] = v
    print("VERDICT  %-20s %s" % (s, verdict[s]))
post_hoc = ["%s post hoc candidate (%s), decision %s" % (r[1], POST_HOC[r[1]], r[3])
            for r in curation if r[1] in POST_HOC]
for x in post_hoc:
    print("NOTE     " + x)
print("CAVEATS  Seven and five transitions are few, and host is tied to lineage")
print("         wherever they do not interleave. The host term is an association.")
print("         The tree is a protein tree treated as known without error.")
print("         Translation genes track general recovery, not recovery of the")
print("         tested genes themselves, so differential recovery stays a limit.")
print("         GGDEF or EAL domains are not proven signalling. This is a")
print("         robustness check of R8, not an independent discovery.")

with open(OUT, "w") as fh:
    fh.write("set\tn_ogs\tmodel\trole\thost_diff\tse\tdf\tp\tcutoff\tlambda\tmde80\tverdict\n")
    for t in table:
        fh.write("%s\t%d\t%s\t%s\t%.5f\t%.5f\t%d\t%.4g\t%.4g\t%.2f\t%.4f\t%s\n"
                 % (t["set"], t["n_ogs"], t["model"], t["role"], t["host_diff"], t["se"], t["df"],
                    t["p"], CUT, t["lam"], t["mde"],
                    verdict.get(t["set"], "") if t["role"] == "decision" else ""))
    for s in PRIMARY:
        if s not in fits:
            fh.write("%s\t%d\tnone\tnot tested\t%s\t%s\n"
                     % (s, len(members[s]), "\t".join(["NA"] * 7), verdict[s]))
with open(OUT_SETS, "w") as fh:
    cols = [(g, h) for g in GENERA for h in ("amphibian", "reference")]
    fh.write("set\tog\tgene\t" + "\t".join("%s_%s" % c for c in cols) + "\n")
    for s, m in members.items():
        for o in m:
            prev = [np.mean([V_OG[o][i] for i in gidx[g] if units[i]["group"] == h]) for g, h in cols]
            fh.write("%s\t%s\t%s\t%s\n" % (s, o, name_of[o],
                                           "\t".join("%.3f" % v for v in prev)))
with open(OUT_SCORES, "w") as fh:
    fh.write("genome\tgenus\tgroup\tcompleteness\tn50\t" + "\t".join(scores) + "\n")
    for i, u in enumerate(units):
        fh.write("%s\t%s\t%s\t%s\t%d\t%s\n" % (u["genome"], u["genus"], u["group"], u["completeness"],
                                              round(10 ** logn50[i]),
                                              "\t".join("%.4f" % scores[s][i] for s in scores)))
with open(OUT_PROV, "w") as fh:
    fh.write("item\tvalue\n")
    for k, v in prov + [("p_cutoff", "%.5g" % CUT), ("p_cutoff_strict", "%.5g" % STRICT)] + [
            ("post_hoc_candidate", x) for x in post_hoc]:
        fh.write("%s\t%s\n" % (k, v))
for p in (OUT, OUT_SETS, OUT_SCORES, OUT_PROV):
    print("wrote " + p)
# WITHIN_GENUS_RELATEDNESS_V4_20261228
