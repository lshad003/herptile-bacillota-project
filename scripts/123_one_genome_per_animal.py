#!/usr/bin/env python3
# The tree-based comparisons of section 3.5 are repeated with one genome per animal, drawn at random many times.
# Output: results/one_per_animal/ (summary.tsv, draws.tsv, animals.tsv, provenance.tsv)
"""Section 3.5 with one genome per animal.

WHY
  Several amphibian genomes can come from one animal (81 wild genomes from 19
  animals). The models of scripts 116, 117 and 120 account for relatedness
  between bacteria, not for genomes sharing an animal. This script asks whether
  their results remain when an animal contributes one genome to a genus.

THIS IS A ROBUSTNESS CHECK. It uses the same genomes and the same values as
  results/amphibian_only/. No gene is counted again and nothing there is changed.

QUESTIONS, within Anaerotruncus and Paludihabitans (UBA866 in GTDB r220)
  number     GGDEF/EAL proteins per genome, log2(count + 1), both filters
  kinds      combinations of GGDEF/EAL with other domains, same scale, both filters
  cdg_set    share of the 6 GGDEF/EAL orthologous groups (script 116)
  flagellar  share of the 22 flagellar orthologous groups (script 116)
  kdp        share of kdpA, kdpB and kdpC (script 117)

METHOD
  One amphibian genome is drawn at random per animal within each genus. All 26
  reference genomes stay. The same model is fitted: value ~ genus + host +
  completeness, covariance from the tree, Pagel lambda by REML. This is done for
  100 draws. The draws share genomes, so they are not 100 independent tests.
  They are summarized by ONE number, the median p over the draws, and the cutoff
  for that number comes from simulated data put through the same 100 draws.

ANIMALS
  Wild catalog: the text before the first period of the genome ID (UHM207).
  EHI newts: the EHI sample, read from a table on the cluster (see find_samples).
  If no table gives a sample, the 16 newt genomes are LEFT OUT of every draw and
  the output says so. They are never treated as 16 animals by assumption.

  --animals-only  prints the animals and stops. Compares nothing, writes nothing.

Reads   results/amphibian_only/, ruminococcaceae-agent/work/rep_tree, and tables
        in ch3-chitin-evolution and ruminococcaceae-agent/results
Writes  herptile-bacillota-project/results/one_per_animal/
Four processes, under 2 GB of memory. Submits nothing.
"""
import csv
import importlib.util
import multiprocessing
import os
import re
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, "120_cdg_protein_counts.py")
_spec = importlib.util.spec_from_file_location("s120", SOURCE)
s120 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s120)        # first: it sets the thread limits before numpy
import numpy as np

die, read_tsv, GLS, GENERA = s120.die, s120.read_tsv, s120.GLS, s120.GENERA
IN = os.path.join(s120.REPO, "results/amphibian_only")
COUNTS = os.path.join(IN, "cdg_protein_counts_genomes.tsv")
SCORES = os.path.join(IN, "within_genus_relatedness_scores.tsv")
KDP = os.path.join(IN, "kdp_focal_check.tsv")
OLD_COUNTS = os.path.join(IN, "cdg_protein_counts.tsv")
OLD_SETS = os.path.join(IN, "within_genus_relatedness.tsv")
OLD_KDP = os.path.join(IN, "kdp_focal_check_summary.tsv")
OUTDIR = os.path.join(s120.REPO, "results/one_per_animal")
CH3 = os.path.join(s120.BASE, "ch3-chitin-evolution")
EHI_LIST = os.path.join(CH3, "data/ehi_amphibian_genome_list.tsv")
SEARCH = (CH3, os.path.join(s120.ROOT, "results"))

CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
         ("UBA866", "amphibian"): 51, ("UBA866", "reference"): 10}
WILD, WILD_ANIMALS, N_EHI = 81, 19, 16
FILTERS = s120.FILTERS
# question -> responses that must agree, nominal level (as in the original scripts)
QUESTIONS = {"number": (["number " + f for f in FILTERS], 0.05 / 3),
             "kinds": (["kinds " + f for f in FILTERS], 0.05 / 3),
             "cdg_set": (["cdg_set"], 0.05 / 3), "flagellar": (["flagellar"], 0.05 / 3), "kdp": (["kdp"], 0.05)}
LOG = ("number", "kinds")
SET_SIZE = {"cdg_set": 6, "flagellar": 22, "kdp": 3}
POWER_PREF = {"cdg_set": (0.90, 0.35), "flagellar": (0.90, 0.35), "kdp": (0.87, 0.31)}   # as in 116 and 117
SET_BLOCKS = {"cdg_set": (0.0, 0.5), "flagellar": (0.0, 0.5), "kdp": (0.0, 1.0)}         # as in 116 and 117
CALIBRATE, STEADY, LOW_POWER, MIN_CHANGES = 0.75, 0.90, 0.80, 5
N_DRAWS, N_SIM = 100, 5000
GRID = np.linspace(0.0, 1.0, 21)      # 0.05 steps, for draws and simulations alike
PROCESSES, SEED = 4, 20261230

RULES = """RULES FIXED BEFORE THIS RUN
  1. The models with all 123 genomes must first reproduce the committed results.
     Otherwise the script stops.
  2. HOLDS WITH ONE GENOME PER ANIMAL if the median p over the draws is below the
     cutoff, the median difference is positive, and the median difference is
     positive in each genus fitted alone. For number and kinds both filters must
     do this. Otherwise NOT SUPPORTED WITH ONE GENOME PER ANIMAL.
  3. CUTOFFS start at the level of the original scripts (0.05/3, and 0.05 for
     kdp) and are lowered until simulated false positives are at or below 3/4 of
     it. New simulations measure the rate again. If one is above the level, the
     script stops before any host comparison with one genome per animal.
  4. ADDED TO THE VERDICT
     VARIES WITH THE GENOMES DRAWN if fewer than 90% of the draws are below the
       cutoff with a positive difference (when it holds);
     FEW HOST CHANGES if the median number of host changes in a genus is below 5,
       the criterion of Table S8. The result is then not used for a claim about
       that genus;
     LOW POWER if simulated power is below 0.80 in any setting (when it does not
       hold). Nonsupport is then not evidence that there is no difference;
     SMALLER SAMPLE ALONE LOSES IT if the same number of amphibian genomes drawn
       without regard to animal also fails (when it does not hold).
  5. Context rows cannot change a verdict. They are lambda fixed at 1, log10 N50
     in the model, draws of the same size without regard to animal, and one
     genome per animal across both genera. The lambda 1 row must be quoted beside
     any claim, as before.
  6. The result is reported whatever it is. If a result does not hold, the text of
     section 3.5 must say so beside that result.
"""


# --------------------------------------------------------------- animals
def genome_id(name):
    return name.split("__", 2)[2]


def is_ehi(name):
    return re.fullmatch(r"EHM\d+", genome_id(name)) is not None


SAMPLE_COLUMNS = ("sample_id", "sample", "ehi_sample", "ehi_sample_id", "sample_name", "sample_code",
                  "ehi_number", "ehi_id", "individual", "individual_id", "animal_id")    # not biosample: MAGs have their own


def same_assembly(rows):
    """Pairs of EHI genomes binned from one assembly, from the contig names of script 117."""
    of = defaultdict(set)
    for r in rows:
        for a in set(re.findall(r"EHA\d+", r["loci"])):
            of[a].add(genome_id(r["genome"]))
    return [v for v in of.values() if len(v) > 1]


def samples_in(path, wanted, together=()):
    """(column, genome -> sample) for every sample column of one table that names all
    wanted genomes. A blank, a genome with two samples, a column that only repeats
    genome or assembly codes, or one that splits genomes of the same assembly
    (`together`) does not count."""
    out = []
    with open(path, newline="", errors="replace") as fh:
        first = fh.readline()
        sep = "\t" if "\t" in first else ","
        head = [h.strip().strip('"') for h in first.rstrip("\r\n").split(sep)]
        cols = [i for i, h in enumerate(head) if re.sub(r"[^a-z]+", "_", h.lower()) in SAMPLE_COLUMNS]
        if not cols:
            return out
        got = {i: defaultdict(set) for i in cols}
        for row in csv.reader(fh, delimiter=sep):
            found = {m for v in row for m in re.findall(r"(?<![A-Za-z0-9])EHM\d+(?!\d)", v)} & wanted
            if len(found) == 1:
                for i in cols:
                    got[i][next(iter(found))].add(row[i].strip() if i < len(row) else "")
    for i in cols:
        one = {g: next(iter(v)) for g, v in got[i].items() if len(v) == 1}
        if set(one) == wanted and all(v and v.upper() not in ("NA", "NAN", "NONE") for v in one.values()) \
                and not any(re.match(r"(EHM|EHA)\d", v) for v in one.values()) \
                and all(len({one[g] for g in group}) == 1 for group in together):
            out.append((head[i], one))
    return out


def tables():
    seen = [EHI_LIST] if os.path.isfile(EHI_LIST) else []
    for top in SEARCH:
        for folder, sub, files in os.walk(top):
            sub[:] = [] if folder[len(top):].count(os.sep) >= 3 else sorted(
                d for d in sub if not d.startswith(".") and d not in ("mags", "work", "node_modules"))
            for f in sorted(files):
                p = os.path.join(folder, f)
                if f.lower().endswith((".tsv", ".csv", ".txt")) and p not in seen \
                        and os.path.isfile(p) and os.path.getsize(p) < 3e8:
                    seen.append(p)
    return seen


def grouping(mapping):
    """The genomes that share a sample, whatever the samples are called."""
    groups = defaultdict(set)
    for g, s in mapping.items():
        groups[s].add(g)
    return frozenset(frozenset(v) for v in groups.values())


def find_samples(wanted, paths, together=()):
    """genome -> EHI sample and the source, or (None, reason). Stops if two tables
    group the genomes differently, because then the animal is not known."""
    hits = []
    for p in paths:
        try:
            hits += [(p, c, m) for c, m in samples_in(p, wanted, together)]
        except (OSError, csv.Error) as err:
            print("  not read: %s (%s)" % (p, err))
    for p, c, m in hits:
        print("  sample table: %s, column %s, %d samples for %d genomes" % (p, c, len(set(m.values())), len(m)))
    if not hits:
        return None, "no table with a sample for all %d EHI genomes among %d tables" % (len(wanted), len(paths))
    if len({grouping(m) for _, _, m in hits}) > 1:
        die("the tables above group the EHI genomes into samples differently. The right column must be chosen first")
    return hits[0][2], "%s, column %s" % hits[0][:2]


def assign_animals(names, samples):
    """name -> animal, or None for a genome that is left out."""
    return {n: ("EHI:" + samples[genome_id(n)] if samples else None) if is_ehi(n)
            else genome_id(n).split(".")[0] for n in names}


# ----------------------------------------------------------------- draws
def groups_of(units, animal, across=False):
    """Lists of genome positions, one list per animal and genus (or per animal)."""
    groups = defaultdict(list)
    for i, u in enumerate(units):
        if u["group"] == "amphibian" and animal[u["genome"]] is not None:
            groups[(animal[u["genome"]],) + (() if across else (u["genus"],))].append(i)
    return [groups[k] for k in sorted(groups)]


def draw_animals(groups, reference, rng):
    return np.array(sorted([v[rng.integers(len(v))] for v in groups] + list(reference)))


def draw_size(groups, units, reference, rng):
    """As many amphibian genomes per genus, without regard to animal."""
    out = list(reference)
    for g in GENERA:
        lists = [v for v in groups if units[v[0]]["genus"] == g]
        out += list(rng.choice([i for v in lists for i in v], len(lists), replace=False))
    return np.array(sorted(out))


# ---------------------------------------------------------- fits over draws
G = {}


class FastGLS:
    """The same REML fit as GLS of script 120, written for many responses.
    With D = diag(C), D^-1/2 (lambda C + (1 - lambda) D) D^-1/2 has the same
    eigenvectors for every lambda, so the data are rotated once per draw."""

    def __init__(self, X, C, grid=GRID):
        root = 1 / np.sqrt(np.diag(C))
        values, U = np.linalg.eigh(C * np.outer(root, root))
        self.R, self.df = (U * root[:, None]).T, X.shape[0] - X.shape[1]
        Z = self.R @ X
        self.w = 1 / (np.outer(grid, values) + 1 - grid[:, None] + 1e-8)            # lambda x genome
        self.ZW = self.w[:, None, :] * Z.T[None]                                    # lambda x column x genome
        self.inv = np.linalg.inv(self.ZW @ Z)
        self.logdet = -np.log(self.w).sum(1) - np.linalg.slogdet(self.inv)[1]

    def fit(self, Y, col):
        """Difference and two-sided p for one column of the design."""
        L, k, n = self.ZW.shape
        Q = self.R @ Y
        XY = (self.ZW.reshape(L * k, n) @ Q).reshape(L, k, -1)                      # one product for all lambda
        B = self.inv @ XY
        s2 = np.maximum(self.w @ (Q * Q) - (XY * B).sum(1), 0) / self.df
        pick = np.argmax(-0.5 * (self.df * np.log(s2 + 1e-300) + self.logdet[:, None]), 0)
        j = np.arange(len(pick))
        b, se = B[pick, col, j], np.sqrt(s2[pick, j] * self.inv[pick, col, col])
        return b, 2 * s120.stats.t.sf(np.abs(b) / np.where(se > 0, se, np.inf), self.df)


def models(draws, kind):
    """One fitted design per draw. kind: main, n50, or a genus name."""
    out = []
    for ix in draws:
        if kind in GENERA:
            ix = np.array([i for i in ix if G["genus"][i] == kind])
            X = np.c_[np.ones(len(ix)), G["host"][ix], G["comp"][ix]]
        else:
            X = np.c_[np.ones(len(ix)), G["host"][ix], G["comp"][ix], G["genus2"][ix]]
            if kind == "n50":
                X = np.c_[X, G["n50"][ix]]
        out.append((ix, FastGLS(X, G["C"][np.ix_(ix, ix)], np.array([1.0]) if kind == "lambda1" else GRID)))
    return out


def over_draws(fits, Y):
    """Differences and p values, draws x columns of Y."""
    b, p = np.zeros((len(fits), Y.shape[1])), np.ones((len(fits), Y.shape[1]))
    for k, (ix, model) in enumerate(fits):
        y = Y[ix]
        ok = y.std(0) > 0
        if ok.any():
            b[k, ok], p[k, ok] = model.fit(y[:, ok], 1)
    return b, p


# ------------------------------------------------------------ simulation
def simulate_set(sub, rate, p_amph, p_ref, n_genes, block, n_sim, rng):
    """Share of a gene set per genome, genes gained and lost along the tree.
    The simulation of scripts 116 and 117."""
    together = int(round(block * n_genes))
    weight = np.array([together] * (together > 0) + [1] * (n_genes - together)) / float(n_genes)
    mrca, kids, blen, under, index, hist = sub
    total = sum(blen[nd] for nd in under if nd != mrca)
    shape, want = (n_sim, len(weight)), {0: p_ref, 1: p_amph}
    st = {mrca: rng.random(shape) < want[hist[mrca]]}
    out = np.zeros((len(index), n_sim))
    for nd in under:
        if nd in index:
            out[index[nd]] = st[nd] @ weight
        for k in kids[nd]:
            redraw = rng.random(shape) < 1 - np.exp(-rate * blen[k] / total)
            st[k] = np.where(redraw, rng.random(shape) < want[hist[k]], st[nd])
        del st[nd]
    return out


def cell(job):
    """Median p over the draws for each simulated data set of one setting."""
    family, setting, prefs, effect, n_sim, seed = job
    rng = np.random.default_rng(seed)
    subs = [G["subtree"][g] for g in GENERA]
    if family == "counts":
        pool, block, rate = setting
        kinds = s120.make_pool(*pool)
        sims = [s120.simulate_repertoires(s, rate, prefs[0], prefs[1], kinds, block, n_sim, rng) for s in subs]
        ys = [s120.log2p(np.vstack([s[i] for s in sims])) + np.log2(effect) * G["host"][:, None] for i in (0, 1)]
    else:
        block, rate = setting
        ys = [np.vstack([simulate_set(s, rate, prefs[0], prefs[1], SET_SIZE[family], block, n_sim, rng)
                         for s in subs])]
    out = []
    for y in ys:
        b, p = over_draws(G["main"], y)
        out.append(np.where((prefs[0] == prefs[1]) & (effect == 1) | (np.median(b, 0) > 0), np.median(p, 0), 1.0))
    return out


def calibrate(workers):
    """Cutoffs, the false positive rates in new simulations, and power."""
    settings = [("counts", (pool, b, r)) for pool in s120.POOLS for b in s120.BLOCKS for r in s120.RATES]
    settings += [(q, (b, r)) for q in SET_SIZE for b in SET_BLOCKS[q] for r in s120.RATES]
    level = {"counts": 0.05 / 3, "cdg_set": 0.05 / 3, "flagellar": 0.05 / 3, "kdp": 0.05}

    def jobs(stage, power=False):
        out = []
        for i, (fam, st) in enumerate(settings):
            if power:
                if fam == "counts":
                    st, prefs, effect = (tuple(st[0][:2]), st[1], st[2]), (st[0][3],) * 2, 3.0
                else:
                    prefs, effect = POWER_PREF[fam], 1.0
                out.append((fam, st, prefs, effect, N_SIM // 4, [SEED, stage, i, 0]))
                continue
            for j in (0, 1):
                pref = (st[0][2 + j] if fam == "counts" else (0.5, 0.8)[j],) * 2
                out.append((fam, (tuple(st[0][:2]), st[1], st[2]) if fam == "counts" else st, pref, 1.0, N_SIM,
                            [SEED, stage, i, j]))
        return out

    cut = dict(level)
    todo = jobs(0)
    for job, res in zip(todo, workers.map(cell, todo, 1)):
        for p in res:
            cut[job[0]] = min(cut[job[0]], np.quantile(p, CALIBRATE * level[job[0]]))
    print("\nCUTOFFS FOR THE MEDIAN P, AND POWER, before any host comparison with one genome per animal")
    worst, low, high = Counter(), {f: 1.0 for f in level}, Counter()
    todo = jobs(1)
    for job, res in zip(todo, workers.map(cell, todo, 1)):
        worst[job[0]] = max([worst[job[0]]] + [np.mean(p < cut[job[0]]) for p in res])
    todo = jobs(2, power=True)
    for job, res in zip(todo, workers.map(cell, todo, 1)):
        share = [np.mean(p < cut[job[0]]) for p in res]
        low[job[0]], high[job[0]] = min([low[job[0]]] + share), max([high[job[0]]] + share)
    print("  Power: lowest and highest over the settings. It is low for genes that change")
    print("  slowly along the tree, as before. Counts: amphibian counts three times higher.")
    print("  Sets: gene preference 0.90 against 0.35, kdp 0.87 against 0.31, as before.")
    print("  %-10s %10s %22s %8s %8s %8s" % ("family", "cutoff", "worst false positive", "level", "power", "to"))
    for f in level:
        print("  %-10s %10.3g %22.4f %8.4f %8.2f %8.2f" % (f, cut[f], worst[f], level[f], low[f], high[f]))
    bad = [f for f in level if worst[f] > level[f]]
    if bad:
        die("rule 3, the false positive rate is above the level for " + ", ".join(bad))
    print("  rule 3 passed")
    spread = lambda d: {"number": d["counts"], "kinds": d["counts"], **{q: d[q] for q in SET_SIZE}}
    return spread(cut), spread(low), spread(worst)


# --------------------------------------------------------------- verdict
def passes(main, genera, cut):
    """main: (median difference, median p). genera: median differences."""
    return bool(main[1] < cut and main[0] > 0 and all(b > 0 for b in genera))


def verdict(ok, steady, few, power, size_ok):
    """ok, size_ok: one value per response. steady: share of draws below the
    cutoff per response. few: genera with fewer than 5 host changes."""
    if all(ok):
        text = "HOLDS WITH ONE GENOME PER ANIMAL"
        if min(steady) < STEADY:
            text += "; VARIES WITH THE GENOMES DRAWN"
    else:
        text = "NOT SUPPORTED WITH ONE GENOME PER ANIMAL"
        if power < LOW_POWER:
            text += "; LOW POWER"
        if not all(size_ok):
            text += "; SMALLER SAMPLE ALONE LOSES IT"
    return text + ("; FEW HOST CHANGES in " + " and ".join(few) if few else "")


# ---------------------------------------------------------------- inputs
def load():
    scores = read_tsv(SCORES)
    units = sorted(scores, key=lambda u: (GENERA.index(u["genus"]), u["genome"]))
    cells = Counter((u["genus"], u["group"]) for u in units)
    print("INPUT CHECKS\n  genomes: " + ", ".join("%s %s %d" % (k + (v,)) for k, v in sorted(cells.items())))
    if dict(cells) != CELLS or len({u["genome"] for u in units}) != len(units):
        die("these are not the 97 amphibian and 26 reference genomes")
    at = {u["genome"]: i for i, u in enumerate(units)}
    Y = {r: np.full(len(units), np.nan) for rs, _ in QUESTIONS.values() for r in rs}
    for r in read_tsv(COUNTS):
        i = at[r["genome"]]
        if abs(float(r["completeness"]) - float(units[i]["completeness"])) > 1e-6:
            die("two tables disagree on " + r["genome"])
        Y["number " + r["filter"]][i] = s120.log2p(float(r["proteins"]))
        Y["kinds " + r["filter"]][i] = s120.log2p(float(r["kinds"]))
    for i, u in enumerate(units):
        Y["cdg_set"][i], Y["flagellar"][i] = float(u["c_di_GMP_domains"]), float(u["flagellar_assembly"])
    for r in read_tsv(KDP):
        Y["kdp"][at[r["genome"]]] = np.mean([float(r[k]) for k in ("kdpA", "kdpB", "kdpC")])
    if any(np.isnan(v).any() for v in Y.values()):
        die("a genome has no value for one of the tests")
    return units, Y


def committed():
    """response -> (difference, p) of the model with all genomes."""
    old = {"%s %s" % (r["question"], r["filter"]): (float(r["difference"]), float(r["p"]))
           for r in read_tsv(OLD_COUNTS) if r["role"] == "decision" and r["question"] in LOG}
    for r in read_tsv(OLD_SETS):
        name = {"c_di_GMP_domains": "cdg_set", "flagellar_assembly": "flagellar"}.get(r["set"])
        if name and r["role"] == "decision":
            old[name] = float(r["host_diff"]), float(r["p"])
    row = next(r for r in read_tsv(OLD_KDP) if (r["part"], r["item"]) == ("relatedness", "main"))
    v = dict(x.split("=") for x in row["value"].split(";"))
    old["kdp"] = float(v["diff"]), float(v["p"])
    return old


def reproduce(Y, old):
    X = np.c_[np.ones(len(G["host"])), G["host"], G["comp"], G["genus2"]]
    model = GLS(X, G["C"])
    print("\nRULE 1, all 123 genomes, against the committed results")
    for r in Y:
        b, _, p, lam, _, _ = model.fit(Y[r], 1)
        ok = abs(b[0] - old[r][0]) < 6e-4 and abs(p[0] / old[r][1] - 1) < 0.05
        print("  %-28s difference %.4f (committed %.4f)  p %.3g (%.3g)  %s"
              % (r, b[0], old[r][0], p[0], old[r][1], "same" if ok else "DIFFERENT"))
        if not ok:
            die("rule 1, a committed result is not reproduced")


def host_changes(draws):
    """Host changes in the tree of each draw, per genus."""
    out = {}
    for g in GENERA:
        mrca, kids, _, under, index, _ = G["subtree"][g]
        first = next(i for i, x in enumerate(G["genus"]) if x == g)
        out[g] = []
        for ix in draws:
            keep = set(ix)
            state = {nd: int(G["host"][first + k]) for nd, k in index.items() if first + k in keep}
            out[g].append(s120.host_history(mrca, kids, under, state)[0])
    return out


def main():
    print(__doc__)
    print(RULES)
    only = "--animals-only" in sys.argv[1:]
    inputs = {os.path.basename(p): [p] for p in (COUNTS, SCORES, KDP, OLD_COUNTS, OLD_SETS, OLD_KDP, s120.TREE,
                                                 s120.TMETA, SOURCE)}
    for v in inputs.values():
        if not os.path.isfile(v[0]):
            die("missing input " + v[0])
    if os.path.exists(OUTDIR) and not only:
        die("output exists, refusing to overwrite " + OUTDIR)
    s120.__file__ = os.path.abspath(__file__)            # provenance then records this script
    if s120.git("status", "--porcelain", "--", SOURCE):
        die("script 120, whose functions are used, is not the committed version")
    prov = s120.provenance(inputs)
    units, Y = load()

    print("\nANIMALS")
    amph = [u["genome"] for u in units if u["group"] == "amphibian"]
    ehi = {genome_id(n) for n in amph if is_ehi(n)}
    wild = [genome_id(n).split(".")[0] for n in amph if not is_ehi(n)]
    print("  wild catalog: %d genomes from %d animals, at most %d from one" % (
        len(wild), len(set(wild)), max(Counter(wild).values())))
    if (len(wild), len(set(wild)), len(ehi)) != (WILD, WILD_ANIMALS, N_EHI):
        die("expected %d wild genomes from %d animals and %d EHI genomes" % (WILD, WILD_ANIMALS, N_EHI))
    samples, source = find_samples(ehi, tables(), same_assembly(read_tsv(KDP)))
    print("  EHI newts: " + (source if samples else "LEFT OUT of every draw, " + source))
    animal = assign_animals(amph, samples)
    if samples:
        for g, s in sorted(samples.items()):
            print("    %s  %s" % (g, s))
    groups = groups_of(units, animal)
    for g in GENERA:
        size = [len(v) for v in groups if units[v[0]]["genus"] == g]
        print("  %-14s %d amphibian genomes from %d animals" % (g, sum(size), len(size)))
    if only:
        print("\nANIMALS ONLY, nothing was compared or written")
        return

    host = np.array([u["group"] == "amphibian" for u in units], float)
    comp = np.array([float(u["completeness"]) for u in units])
    logn = np.log10([float(u["n50"]) for u in units])
    C, subtree, _ = s120.load_tree(units, host)
    G.update(C=C, subtree=subtree, host=host, comp=(comp - comp.mean()) / 10.0, n50=logn - logn.mean(),
             genus=[u["genus"] for u in units],
             genus2=np.array([u["genus"] == GENERA[1] for u in units], float))
    old = committed()
    reproduce(Y, old)

    rng = np.random.default_rng(SEED)
    ref = [i for i, u in enumerate(units) if u["group"] == "reference"]
    both = groups_of(units, animal, across=True)
    draws = [draw_animals(groups, ref, rng) for _ in range(N_DRAWS)]
    sized = [draw_size(groups, units, ref, rng) for _ in range(N_DRAWS)]
    across = [draw_animals(both, ref, rng) for _ in range(N_DRAWS)]
    print("\nDRAWS  %d, each %d amphibian and %d reference genomes. Across both genera: %d amphibian"
          % (N_DRAWS, len(groups), len(ref), len(both)))
    changes = host_changes(draws)
    few = []
    for g in GENERA:
        print("  %-14s host changes: median %g, range %d to %d"
              % (g, np.median(changes[g]), min(changes[g]), max(changes[g])))
        if np.median(changes[g]) < MIN_CHANGES:
            few.append(g)

    G["main"] = models(draws, "main")
    start = time.time()
    with multiprocessing.get_context("fork").Pool(PROCESSES) as workers:
        cut, power, worst = calibrate(workers)
    print("  simulations took %.0f minutes" % ((time.time() - start) / 60))

    fits = {"one per animal": (G["main"], "decision")}
    for g in GENERA:
        fits["one per animal, only " + g] = models(draws, g), "sign, rule 2"
    fits["one per animal, main+log10_N50"] = models(draws, "n50"), "context"
    fits["one per animal, lambda 1"] = models(draws, "lambda1"), "context"
    fits["same size, any animal"] = models(sized, "main"), "rule 4"
    fits["one per animal across both genera"] = models(across, "main"), "context"
    names = list(Y)
    values = np.column_stack([Y[r] for r in names])
    res = {k: over_draws(f, values) for k, (f, _) in fits.items()}

    show = lambda q, b: 2 ** b if q in LOG else 100 * b
    summary, verdicts = [], {}
    print("\nRESULTS. number and kinds: ratio of count + 1. Sets: percentage points.")
    print("  'middle 95%' is the spread over the draws, not a confidence interval.")
    for q, (responses, _) in QUESTIONS.items():
        ok, steady, size_ok = [], [], []
        for r in responses:
            j = names.index(r)
            med = {k: (np.median(b[:, j]), np.median(p[:, j])) for k, (b, p) in res.items()}
            share = {k: np.mean((p[:, j] < cut[q]) & (b[:, j] > 0)) for k, (b, p) in res.items()}
            solo = [med["one per animal, only " + g][0] for g in GENERA]
            ok.append(passes(med["one per animal"], solo, cut[q]))
            steady.append(share["one per animal"])
            size_ok.append(med["same size, any animal"][1] < cut[q] and med["same size, any animal"][0] > 0)
            print("\n  %s, cutoff %.3g. All genomes: %.2f, p %.2g" % (r, cut[q], show(q, old[r][0]), old[r][1]))
            print("    %-36s %8s %18s %10s %12s" % ("model", "median", "middle 95%", "median p", "below cutoff"))
            for k, (b, p) in res.items():
                lo, hi = np.quantile(b[:, j], (0.025, 0.975))
                print("    %-36s %8.2f %8.2f to %6.2f %10.2g %11.0f%%  %s" % (
                    k, show(q, med[k][0]), show(q, lo), show(q, hi), med[k][1], 100 * share[k], fits[k][1]))
                summary.append((q, r, k, fits[k][1], len(fits[k][0][0][0]), "%.5f" % med[k][0], "%.5f" % lo,
                                "%.5f" % hi, "%.3f" % show(q, med[k][0]), "%.4g" % med[k][1], "%.4g" % cut[q],
                                "%.2f" % share[k], "%.5f" % old[r][0], "%.4g" % old[r][1]))
        verdicts[q] = verdict(ok, steady, few, power[q], size_ok)

    print("\n" + "=" * 74)
    for q in QUESTIONS:
        print("VERDICT  %-10s %s" % (q, verdicts[q]))
    print("CAVEATS  An animal can still contribute one genome to each genus (see the row across")
    print("         both genera). Animals of one species or site are not independent either.")
    print("         The reference genomes are the same in every draw. Association is not a host effect.")

    os.makedirs(OUTDIR)

    def write(name, head, rows):
        with open(os.path.join(OUTDIR, name), "w") as fh:
            fh.write("\n".join("\t".join(str(x) for x in r) for r in [head] + list(rows)) + "\n")
        print("wrote " + os.path.join(OUTDIR, name))

    write("summary.tsv", ("question", "response", "model", "role", "n", "median_difference", "draws_low", "draws_high",
                          "median_ratio_or_points", "median_p", "cutoff", "share_of_draws_below_cutoff",
                          "all_genomes_difference", "all_genomes_p", "verdict"),
          [s + (verdicts[s[0]] if s[3] == "decision" else "",) for s in summary])
    write("draws.tsv", ("model", "draw", "response", "difference", "p"),
          [(k, d + 1, r, "%.5f" % b[d, j], "%.4g" % p[d, j]) for k, (b, p) in res.items()
           for d in range(N_DRAWS) for j, r in enumerate(names)])
    write("animals.tsv", ("genome", "genus", "animal", "times_drawn"),
          [(u["genome"], u["genus"], animal[u["genome"]] or "not known, left out", sum(i in d for d in map(set, draws)))
           for i, u in enumerate(units) if u["group"] == "amphibian"])
    write("provenance.tsv", ("item", "value"),
          prov + [("ehi_sample_source", source), ("draws", N_DRAWS), ("seed", SEED)]
          + [("host changes %s, median and range" % g, "%g, %d to %d" % (np.median(v), min(v), max(v)))
             for g, v in changes.items()]
          + [("%s %s" % (n, q), "%.4g" % d[q]) for n, d in (("cutoff", cut), ("worst false positive", worst),
                                                            ("lowest power", power)) for q in QUESTIONS]
          + [("verdict " + q, v) for q, v in verdicts.items()])
    print("\nFINISHED")


if __name__ == "__main__":
    main()
# ONE_GENOME_PER_ANIMAL_V1_20261229
