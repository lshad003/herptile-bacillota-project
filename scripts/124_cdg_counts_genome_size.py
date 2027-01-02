#!/usr/bin/env python3
# The GGDEF/EAL protein counts are compared between amphibian and reference genomes with genome size added to the model.
# Output: results/cdg_counts_genome_size/ (models.tsv, provenance.tsv)
"""GGDEF/EAL protein counts with genome size in the model (section 3.5).

WHY
  A larger genome can hold more proteins of any kind. Scripts 118 and 120 tested
  size and counts separately. This script puts size into the model of the counts.

THIS IS A SENSITIVITY ANALYSIS of results/amphibian_only/, with the same 97
  amphibian and 26 reference genomes, the same counts, sizes, tree, filters and
  cutoff. No gene is counted again and nothing there is changed. The rules were
  written after the counts and sizes were known, and after a rough version without
  the tree had suggested that size changes the ratio little.

MODEL
  log2(count + 1) ~ genus + host + completeness + log2(estimated genome size)
  Covariance from the tree within each genus, Pagel lambda by REML, as in script
  120. Done for the number of proteins and for the number of domain combinations,
  because both are reported, and under both filters of script 120.
  Estimated size = assembled length x (1 - contamination) / completeness.

ONE POOLED MODEL, not one per collection. The four European newt genomes of
  Anaerotruncus allow at most four host changes, and five are required.

Reads   results/amphibian_only/, ruminococcaceae-agent/work/rep_tree
Writes  results/cdg_counts_genome_size/
Four processes, a few minutes, under 2 GB of memory. Submits nothing.
"""
import importlib.util
import multiprocessing
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, "120_cdg_protein_counts.py")
_spec = importlib.util.spec_from_file_location("s120", SOURCE)
s120 = importlib.util.module_from_spec(_spec)
sys.modules["s120"] = s120            # the worker processes look its functions up by name
_spec.loader.exec_module(s120)        # first: it sets the thread limits before numpy
import numpy as np

die, read_tsv, GLS, GENERA, FILTERS = s120.die, s120.read_tsv, s120.GLS, s120.GENERA, s120.FILTERS
IN = os.path.join(s120.REPO, "results/amphibian_only")
COUNTS = os.path.join(IN, "cdg_protein_counts_genomes.tsv")
OLD = os.path.join(IN, "cdg_protein_counts.tsv")
SIZES = os.path.join(IN, "genome_size_within_genus_genomes.tsv")
OUTDIR = os.path.join(s120.REPO, "results/cdg_counts_genome_size")
CELLS = {("Anaerotruncus", "amphibian"): 46, ("Anaerotruncus", "reference"): 16,
         ("UBA866", "amphibian"): 51, ("UBA866", "reference"): 10}
QUESTIONS = {"number": "proteins", "kinds": "kinds"}
LIMIT = 0.05 / 3                      # highest false positive rate allowed, as in script 120
NEAR_COMP, NEAR_CONT = 90.0, 5.0
SEED = 20270101
HOST = 2                              # column of the host term in the pooled design

RULES = """RULES FIXED BEFORE THIS RUN
  1. The model without size must first reproduce the committed results of
     results/amphibian_only/. Otherwise the script stops.
  2. CUTOFF. The one of results/amphibian_only/ is kept. New simulations without
     a host difference measure its false positive rate in the model with size.
     Above 0.05/3, the script stops before any comparison with size.
  3. HOLDS WITH GENOME SIZE IN THE MODEL if, under BOTH filters, p is below the
     cutoff, the difference is positive, and it is positive in each genus fitted
     alone. Under one filter only: DEPENDS ON THE FILTER. Otherwise NOT SEPARATED
     FROM GENOME SIZE. Number and kinds are judged separately.
  4. ADDED when it holds, if the named row loses the p value or the sign under
     either filter:
     FRAGMENTATION NOT EXCLUDED, with log10 N50 also in the model;
     DEPENDS ON THE SIZE ESTIMATE, with assembled length instead of estimated size;
     DEPENDS ON THE SCALE, with square roots of the counts;
     DEPENDS ON GENOMES OUTSIDE THE SHARED SIZE RANGE, only if the sign changes
     among genomes inside the size range that both groups cover in their genus.
  5. Rows marked "context" cannot change a verdict. The lambda 1 row must be quoted
     beside any claim, as before.
  6. HOW IT IS READ
     Holds: the difference in counts is not accounted for by estimated genome size
       in this model. It does not show that size plays no part.
     A smaller ratio than without size: that part of the difference goes together
       with genome size. Size may itself differ between the groups and be part of
       the same difference, so the model with size does not replace the one
       without it, and the smaller ratio is not the "true" one. Both are reported.
     Not separated: the claim in section 3.5 must say that the difference cannot be
       told apart from genome size. It is then not evidence of no difference.
     Estimated size has error, so adjustment for it may be incomplete.
     Neither outcome shows a cause or a host effect.
  7. The result is reported whatever it is.
"""


def load():
    size = {r["genome"]: r for r in read_tsv(SIZES)}
    rows = read_tsv(COUNTS)
    units = sorted((r for r in rows if r["filter"] == FILTERS[0]),
                   key=lambda u: (GENERA.index(u["genus"]), u["genome"]))
    at = {u["genome"]: i for i, u in enumerate(units)}
    cells = Counter((u["genus"], u["group"]) for u in units)
    print("INPUT CHECKS\n  genomes: " + ", ".join("%s %s %d" % (k + (v,)) for k, v in sorted(cells.items())))
    if dict(cells) != CELLS or len(at) != len(units) or set(size) != set(at):
        die("these are not the 97 amphibian and 26 reference genomes")
    data = {(q, f): np.full(len(units), np.nan) for q in QUESTIONS for f in FILTERS}
    for r in rows:
        for q, column in QUESTIONS.items():
            data[q, r["filter"]][at[r["genome"]]] = float(r[column])
    if any(np.isnan(v).any() for v in data.values()):
        die("a genome has no count for one of the filters")
    for u in units:
        s = size[u["genome"]]
        if (s["genus"], s["group"]) != (u["genus"], u["group"]) or any(
                abs(float(s[c]) - float(u[c])) > 0.01 for c in ("completeness", "n50")):
            die("the count and size tables disagree on " + u["genome"])
        u.update(estimated=float(s["estimated_bp"]), assembled=float(s["assembled_bp"]),
                 contamination=float(s["contamination"]))
        if not (u["estimated"] > 0 and u["assembled"] > 0):
            die("no usable size for " + u["genome"])
    return units, data


def inside_range(size, host, genus2):
    """Genomes inside the size range that both groups cover in their genus."""
    keep = np.zeros(len(size), bool)
    for g in (0, 1):
        ix = np.where(genus2 == g)[0]
        keep[ix] = s120.shared_range(size[ix], host[ix] == 1)
    return np.where(keep)[0]


def read_out(main, cut, checks):
    """main: filter -> [(difference, p) pooled, then one per genus]. checks: label ->
    one (difference, p or None) per filter. None means only the sign counts."""
    ok = {f: s120.passes(rows, cut) and rows[0][0] > 0 for f, rows in main.items()}
    if all(ok.values()):
        return "HOLDS WITH GENOME SIZE IN THE MODEL, both filters" + "".join(
            "; " + label for label, rows in checks.items()
            if any(b <= 0 or (p is not None and p >= cut) for b, p in rows))
    if any(ok.values()):
        return "DEPENDS ON THE FILTER, no claim"
    return "NOT SEPARATED FROM GENOME SIZE, which does not show that there is no difference"


def false_positives(workers, cut, seed=SEED, n_sim=s120.N_COUNT):
    """Highest rate over the count settings of script 120. s120.G["main"] is the model with size."""
    jobs = []
    for i, (pool, block, rate) in enumerate((p, b, r) for p in s120.POOLS for b in s120.BLOCKS for r in s120.RATES):
        families, per_kind, hi, lo = pool
        for j, pref in enumerate((hi, lo)):
            jobs.append(("count", (families, per_kind), block, rate, pref, pref, n_sim, [seed, i, j], (1,)))
    rates = [np.mean(p < cut) for res in workers.map(s120.cell, jobs, 1) for p in res.values()]
    return max(rates)


def main():
    print(__doc__)
    print(RULES)
    inputs = {"cdg_protein_counts_genomes.tsv": [COUNTS], "cdg_protein_counts.tsv": [OLD],
              "genome_size_within_genus_genomes.tsv": [SIZES], "script 120": [SOURCE],
              "figure_tree.nwk": [s120.TREE], "figure_tree_metadata_genus.tsv": [s120.TMETA]}
    for v in inputs.values():
        if not os.path.isfile(v[0]):
            die("missing input " + v[0])
    if os.path.exists(OUTDIR):
        die("output exists, refusing to overwrite " + OUTDIR)
    s120.__file__ = os.path.abspath(__file__)      # provenance() describes this script
    prov = s120.provenance(inputs)
    units, data = load()
    host = np.array([u["group"] == "amphibian" for u in units], float)
    genus2 = np.array([u["genus"] == GENERA[1] for u in units], float)
    comp = np.array([float(u["completeness"]) for u in units])
    cont = np.array([u["contamination"] for u in units])
    n50 = np.log10([float(u["n50"]) for u in units])
    est, assembled = (np.array([u[k] for u in units]) for k in ("estimated", "assembled"))
    comp_s, n50_s, one = (comp - comp.mean()) / 10.0, n50 - n50.mean(), np.ones(len(units))
    size, length = (np.log2(v) - np.log2(v).mean() for v in (est, assembled))
    C, subtree, gidx = s120.load_tree(units, host)
    base = np.c_[one, genus2, host, comp_s]
    X = np.c_[base, size]
    SIZE = X.shape[1] - 1
    every = np.arange(len(units))

    old = {(r["question"], r["filter"]): r for r in read_tsv(OLD) if r["role"] == "decision"}
    cut = float(old["number", FILTERS[0]]["cutoff"])
    print("\nRULE 1, the model without size, against the committed results")
    table, without = [], {}

    def fit(q, f, model, role, design, keep, col=HOST, y=None, grid=s120.LAMBDAS, sqrt=False):
        y = s120.log2p(data[q, f]) if y is None else y
        b, se, p, lam, _, df = GLS(design[keep], C[np.ix_(keep, keep)], grid).fit(y[keep], col)
        half = s120.stats.t.ppf(0.975, df) * se[0]
        table.append((q, f, model, role, len(keep), b[0], se[0], df, p[0], lam[0],
                      "sqrt(count)" if sqrt else "log2(count+1)", b[0] - half, b[0] + half))
        return b[0], p[0]

    for q in QUESTIONS:
        for f in FILTERS:
            b, p = without[q, f] = fit(q, f, "without size", "committed model", base, every)
            want = float(old[q, f]["difference"]), float(old[q, f]["p"])
            same = abs(b - want[0]) < 6e-4 and abs(p / want[1] - 1) < 0.05
            print("  %-7s %-20s difference %.4f (committed %.4f)  p %.3g (%.3g)  %s"
                  % (q, f, b, want[0], p, want[1], "same" if same else "DIFFERENT"))
            if not same:
                die("rule 1, a committed result is not reproduced")

    s120.G.update(subtree=subtree, C=C, host=host, genus2=genus2, comp_s=comp_s, main=GLS(X, C))
    with multiprocessing.get_context("fork").Pool(s120.PROCESSES) as workers:
        rate = false_positives(workers, cut)
    print("\nRULE 2, cutoff p < %.4g, highest simulated false positive rate %.4f, limit %.4f" % (cut, rate, LIMIT))
    if rate > LIMIT:
        die("rule 2, the false positive rate is above the limit")

    print("\nESTIMATED SIZE, Mb (smallest, median, largest)")
    shared = inside_range(est, host, genus2)
    for g in (0, 1):
        for h, label in ((1, "amphibian"), (0, "reference")):
            ix = np.where((genus2 == g) & (host == h))[0]
            print("  %-14s %-10s %3d  %.2f  %.2f  %.2f  inside the shared range %d" % (
                (GENERA[g], label, len(ix)) + tuple(np.percentile(est[ix], [0, 50, 100]) / 1e6)
                + (len(set(ix) & set(shared)),)))
    near = np.where((comp >= NEAR_COMP) & (cont <= NEAR_CONT))[0]
    verdicts = {}
    for q in QUESTIONS:
        rows, checks = {}, {k: [] for k in (
            "FRAGMENTATION NOT EXCLUDED", "DEPENDS ON THE SIZE ESTIMATE", "DEPENDS ON THE SCALE",
            "DEPENDS ON GENOMES OUTSIDE THE SHARED SIZE RANGE")}
        frag, other, scale, inner = checks.values()
        for f in FILTERS:
            rows[f] = [fit(q, f, "with size", "decision", X, every)]
            for g in GENERA:
                rows[f].append(fit(q, f, "only_" + g, "sign, rule 3", np.delete(X, 1, 1), np.array(gidx[g]), HOST - 1))
            frag.append(fit(q, f, "with size + log10_N50", "rule 4", np.c_[X, n50_s], every))
            other.append(fit(q, f, "with assembled length", "rule 4", np.c_[base, length], every))
            scale.append(fit(q, f, "with size, square roots", "rule 4", X, every, y=np.sqrt(data[q, f]), sqrt=True))
            inner.append((fit(q, f, "inside the shared size range", "rule 4, sign", X, shared)[0], None))
            fit(q, f, "near-complete genomes", "context", X, near)
            fit(q, f, "with size, lambda 0", "context", X, every, grid=np.array([0.0]))
            fit(q, f, "with size, lambda 1", "context", X, every, grid=np.array([1.0]))
            fit(q, f, "slope of log2 size", "context", X, every, SIZE)
        verdicts[q] = read_out(rows, cut, checks)

    print("\nRESULTS. ratio = amphibian over reference for count + 1, with 95% interval")
    print("  Square root rows show a difference in square roots. The slope row shows the")
    print("  ratio of count + 1 for a doubling of estimated size.")
    last = None
    for t in table:
        if t[:2] != last:
            last = t[:2]
            print("\n  %s, %s" % last)
        show = [v if t[10].startswith("sqrt") else 2 ** v for v in (t[5], t[11], t[12])]
        print("    %-30s %4d %7.2f %7.2f to %5.2f  p %8.2g  lambda %.2f  %s"
              % ((t[2], t[4]) + tuple(show) + (t[8], t[9], t[3])))
    print("\n" + "=" * 74)
    for q in QUESTIONS:
        print("VERDICT  %-7s %s" % (q, verdicts[q]))
        for f in FILTERS:
            b0, b1 = without[q, f][0], next(t[5] for t in table if t[:3] == (q, f, "with size"))
            print("         %-20s ratio %.2f without size, %.2f with size" % (f, 2 ** b0, 2 ** b1))

    os.makedirs(OUTDIR)
    with open(os.path.join(OUTDIR, "models.tsv"), "w") as fh:
        fh.write("question\tfilter\tmodel\trole\tn\tdifference\tse\tdf\tp\tcutoff\tlambda\tscale\t"
                 "difference_low\tdifference_high\tratio\tratio_low\tratio_high\tverdict\n")
        for t in table:
            ratio = ["NA"] * 3 if t[10].startswith("sqrt") else ["%.3f" % 2 ** v for v in (t[5], t[11], t[12])]
            fh.write("\t".join(list(t[:4]) + [str(t[4]), "%.5f" % t[5], "%.5f" % t[6], str(t[7]), "%.4g" % t[8],
                                              "%.4g" % cut, "%.2f" % t[9], t[10], "%.5f" % t[11], "%.5f" % t[12]]
                               + ratio + [verdicts[t[0]] if t[3] == "decision" else ""]) + "\n")
    with open(os.path.join(OUTDIR, "provenance.tsv"), "w") as fh:
        fh.write("item\tvalue\n")
        for k, v in prov + [("false_positive_rate", "%.4f" % rate)] + [("verdict " + q, v) for q, v in verdicts.items()]:
            fh.write("%s\t%s\n" % (k, v))
    print("\nwrote " + OUTDIR + "\nFINISHED")


if __name__ == "__main__":
    main()
# CDG_COUNTS_GENOME_SIZE_V1_20270101
