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
  EHI newts: only from config/ehi_animals.tsv (genome, animal, source), a
  mapping that was reviewed by a person and committed. The script never picks a
  sample column by itself. Without that file the 16 newt genomes are LEFT OUT of
  every draw and the output says so. A genome with animal "not_known" is left out
  too. The file is refused if a genome is missing or repeated, if an ID is a
  placeholder such as "unknown", if one animal has two host species, or if
  genomes of one assembly have different animals.

  --animals-only  lists what the metadata on the cluster say about the 16 newt
                  genomes, for that review, and stops. It also looks for the
                  script that counted host animals for the Amphibiicola work and
                  for the tables it reads. Compares nothing, writes nothing.

Reads   results/amphibian_only/, config/ehi_animals.tsv if present, and
        ruminococcaceae-agent/work/rep_tree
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
RECOUNT = "recount_host_animals_corrected_unit.py"     # the animal rule of the Amphibiicola work
HOSTS = os.path.join(IN, "host_check.tsv")
EHI_MAP = os.path.join(s120.REPO, "config/ehi_animals.tsv")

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
GRID = s120.LAMBDAS                   # the grid of scripts 116, 117 and 120, steps of 0.02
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


PLACEHOLDER = re.compile(r"(|[\W_]*|0+|n/?a|nan|none|null|nil|tbd|test|unk|unknown.*|unspecified.*|undetermined|"
                         r"missing.*|blank|empty|other|not[ _-]?(known|applicable|available|provided|collected|"
                         r"recorded|determined).*|no[ _-]?(data|sample|id).*|(sample|animal|individual|specimen)?[ _-]?"
                         r"(unknown|na|id))", re.I)
NOT_KNOWN = "not_known"


def same_assembly(rows):
    """Groups of EHI genomes binned from one assembly, from the contig names of script 117."""
    of = defaultdict(set)
    for r in rows:
        for a in set(re.findall(r"EHA\d+", r["loci"])):
            of[a].add(genome_id(r["genome"]))
    return [v for v in of.values() if len(v) > 1]


def problem(mapping, wanted, species, together):
    """Why genome -> animal cannot be right, or None."""
    if set(mapping) != set(wanted):
        return "gives an ID for %d of %d genomes" % (len(set(mapping) & set(wanted)), len(wanted))
    known = {g: a for g, a in mapping.items() if a != NOT_KNOWN}
    bad = sorted(set(a for a in known.values() if PLACEHOLDER.fullmatch(a.strip())))
    if bad:
        return "placeholder instead of an ID: '%s'" % bad[0]
    if any(re.match(r"(EHM|EHA)\d", a) for a in known.values()):
        return "repeats genome or assembly codes"
    hosts = defaultdict(set)
    for g, a in known.items():
        hosts[a].add(species[g])
    two = sorted(a for a, v in hosts.items() if len(v) > 1)
    if two:
        return "'%s' would be one animal of two host species" % two[0]
    if {a.lower() for a in known.values()} & {v.lower() for v in species.values()}:
        return "holds host species, not animals"
    if any(len({mapping[g] for g in group}) > 1 for group in together):
        return "splits genomes of one assembly"
    return None


def read_map(wanted, species, together):
    """genome -> animal from the reviewed file (None if there is no file)."""
    if not os.path.exists(EHI_MAP):
        return None
    if s120.git("ls-files", "--", EHI_MAP) == "" or s120.git("status", "--porcelain", "--", EHI_MAP) != "":
        die("config/ehi_animals.tsv is not the committed version")
    rows = read_tsv(EHI_MAP)
    s120.need_columns(rows, EHI_MAP, ("genome", "animal", "source"))
    mapping = {r["genome"]: r["animal"].strip() for r in rows}
    if len(mapping) != len(rows):
        die("a genome is listed twice in config/ehi_animals.tsv")
    if any(not r["source"].strip() for r in rows):
        die("a row of config/ehi_animals.tsv has no source")
    why = problem(mapping, wanted, species, together)
    if why:
        die("config/ehi_animals.tsv " + why)
    return {g: a for g, a in mapping.items() if a != NOT_KNOWN}


# --- the listing for the review. Nothing below is used by the tests
def codes(row, assembly):
    """The wanted genome(s) that a table row is about, by genome code, else by assembly code."""
    text = " ".join(row)
    found = set(re.findall(r"(?<![A-Za-z0-9])EHM\d+(?!\d)", text))
    if found:
        return found & set(assembly) if len(found) == 1 else set()
    of = set(re.findall(r"(?<![A-Za-z0-9])EHA\d+(?!\d)", text))
    return {g for g, a in assembly.items() if a in of} if len(of) == 1 else set()


def look_up(path, assembly):
    """header and genome -> list of rows, for the wanted genomes in one table."""
    with open(path, newline="", errors="replace") as fh:
        first = fh.readline()
        sep = "\t" if "\t" in first else ","
        head = [h.strip().strip('"') for h in first.rstrip("\r\n").split(sep)]
        got = defaultdict(list)
        for line in fh:
            if "EHM" in line or "EHA" in line:
                row = [v.strip().strip('"') for v in next(csv.reader([line.rstrip("\r\n")], delimiter=sep))]
                for g in codes(row, assembly):
                    got[g].append(row)
    return head, got


def files_below(top, depth, wanted):
    for folder, sub, files in os.walk(top):
        sub[:] = [] if folder[len(top):].count(os.sep) >= depth else sorted(
            d for d in sub if not d.startswith(".") and d not in ("condaenvs", "mags", "node_modules", "__pycache__"))
        for f in sorted(files):
            if wanted(f):
                yield os.path.join(folder, f)


def is_table(name):
    return name.lower().endswith((".tsv", ".csv"))


def listing(wanted, species, together):
    """Prints every ID-like column that the metadata give for the EHI genomes."""
    print("\nMETADATA ON THE CLUSTER, for review. Nothing here is accepted automatically.")
    tops = [CH3]
    for p in files_below(s120.BASE, 3, lambda f: f == RECOUNT):
        project = os.path.dirname(os.path.dirname(p))
        print("\n  Animal rule of the Amphibiicola work: " + p)
        with open(p, errors="replace") as fh:
            for i, line in enumerate(fh, 1):
                if re.search(r"sample_id|animal|\.tsv|\.csv", line):
                    print("    %4d  %s" % (i, line.rstrip()[:150]))
        if project not in tops:
            tops.append(project)
    if len(tops) == 1 and not os.path.isdir(CH3):
        print("  neither %s nor %s was found" % (CH3, RECOUNT))
    assembly = {g: "" for g in wanted}
    if os.path.isfile(EHI_LIST):
        assembly.update({r["genome_id"].strip(): r["assembly_id"].strip() for r in read_tsv(EHI_LIST)
                         if r["genome_id"].strip() in wanted})
    print("\n  genome      assembly    host species")
    for g in sorted(wanted):
        print("  %-11s %-11s %s" % (g, assembly[g] or "not found", species[g]))
    shown = {}
    for top in tops:
        for path in files_below(top, 4, is_table):
            try:
                if os.path.getsize(path) > 3e8:
                    print("  not read, over 300 MB: " + path)
                    continue
                head, got = look_up(path, assembly)
            except (OSError, csv.Error, StopIteration) as err:
                print("  not read: %s (%s)" % (path, err))
                continue
            if not got:
                continue
            print("\n  TABLE %s, %d of %d genomes\n    columns: %s" % (path, len(got), len(wanted), ", ".join(head)[:600]))
            for i, name in enumerate(head):
                if not re.search(r"sample|animal|individual|specimen|subject|ehi|host_id|capture", name, re.I):
                    continue
                values = {g: {r[i] if i < len(r) else "" for r in rows} for g, rows in got.items()}
                if any(len(v) > 1 for v in values.values()):
                    print("    %-24s several IDs for one genome" % name)
                    continue
                mapping = {g: next(iter(v)) for g, v in values.items()}
                why = problem(mapping, wanted, species, together)
                key = tuple(sorted(mapping.items()))
                print("    %-24s %d different IDs%s%s" % (name, len(set(mapping.values())),
                      ". Problem: " + why if why else ". No problem found, its MEANING must be confirmed",
                      ". Same values as column %s above" % shown[key] if key in shown else ""))
                if key not in shown:
                    shown[key] = "%s of %s" % (name, os.path.basename(path))
                    for g, v in key:
                        print("      %-11s %s" % (g, v[:80]))


def assign_animals(names, samples):
    """name -> animal, or None for a genome that is left out."""
    samples = samples or {}
    return {n: ("EHI:" + samples[genome_id(n)] if genome_id(n) in samples else None) if is_ehi(n)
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
    inputs = {os.path.basename(p): [p] for p in (COUNTS, SCORES, KDP, OLD_COUNTS, OLD_SETS, OLD_KDP, HOSTS,
                                                 s120.TREE, s120.TMETA, SOURCE)}
    for v in inputs.values():
        if not os.path.isfile(v[0]):
            die("missing input " + v[0])
    if os.path.exists(OUTDIR) and not only:
        die("output exists, refusing to overwrite " + OUTDIR)
    if os.path.isfile(EHI_MAP):
        inputs["ehi_animals.tsv"] = [EHI_MAP]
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
    species = {r["genome"]: r["host_species"] for r in read_tsv(HOSTS) if r["genome"] in ehi}
    if set(species) != ehi:
        die("an EHI genome has no host species in host_check.tsv")
    together = same_assembly(read_tsv(KDP))
    samples = read_map(ehi, species, together)
    source = "no reviewed mapping, all %d LEFT OUT of every draw" % N_EHI if samples is None else \
        "reviewed mapping config/ehi_animals.tsv, %d genomes from %d animals, %d LEFT OUT" % (
            len(samples), len(set(samples.values())), N_EHI - len(samples))
    print("  EHI newts: " + source)
    for g in sorted(samples or ()):
        print("    %s  %s" % (g, samples[g]))
    animal = assign_animals(amph, samples)
    groups = groups_of(units, animal)
    for g in GENERA:
        size = [len(v) for v in groups if units[v[0]]["genus"] == g]
        print("  %-14s %d amphibian genomes from %d animals" % (g, sum(size), len(size)))
    if only:
        listing(ehi, species, together)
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
          prov + [("ehi_animals", source), ("draws", N_DRAWS), ("seed", SEED)]
          + [("host changes %s, median and range" % g, "%g, %d to %d" % (np.median(v), min(v), max(v)))
             for g, v in changes.items()]
          + [("%s %s" % (n, q), "%.4g" % d[q]) for n, d in (("cutoff", cut), ("worst false positive", worst),
                                                            ("lowest power", power)) for q in QUESTIONS]
          + [("verdict " + q, v) for q, v in verdicts.items()])
    print("\nFINISHED")


if __name__ == "__main__":
    main()
# ONE_GENOME_PER_ANIMAL_V2_20261229
