# Shared genus counts between gut genome catalogs are compared with two chance
# models: a uniform draw of genera, and a draw of units weighted by GTDB r220.
# Output: results/genus_overlap_null.tsv
import os, sys, csv
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
import numpy as np

BASE = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"
CDB = os.path.join(BASE, "work/pooled_drep_rum/drep_out/data_tables/Cdb.csv")
MAP = os.path.join(BASE, "work/pooled_drep_rum/genome_arms.tsv")
SUMS = {"herptile": "results/gtdbtk_wild_sgb_r220/gtdbtk.bac120.summary.tsv",
        "ehi_amphibian": "results/gtdbtk_ehi_amphibian_r220/gtdbtk.bac120.summary.tsv",
        "ehi": "results/gtdbtk_ehi_r220_classify/gtdbtk.bac120.summary.tsv",
        "youngblut": "results/gtdbtk_youngblut_r220/gtdbtk.bac120.summary.tsv"}
SUMS = {a: os.path.join(BASE, p) for a, p in SUMS.items()}
GTDB_TAX = "/srv/projects/db/gtdbtk/220/taxonomy/gtdb_taxonomy.tsv"
OUT = os.path.join(BASE, "results/genus_overlap_null.tsv")

SEED = 20261225
N_DRAW = 9999
# units and genera per arm, from CHATINDEX R3
EXPECT = {"herptile": (193, 23), "ehi_amphibian": (43, 14), "ehi": (79, 23),
          "youngblut": (46, 20), "gtdb_ref": (1183, 133)}
NICE = {"herptile": "wild herptile", "ehi_amphibian": "EHI newt",
        "ehi": "EHI mammal/bird", "youngblut": "Youngblut"}
CATS = list(NICE)
PAIRS = list(combinations(CATS, 2))
ALPHA = 0.05 / len(PAIRS)

print("RULES FIXED BEFORE THIS RUN")
print("  A pair is ABOVE or BELOW chance only if the uniform null and the")
print("  GTDB-weighted null in BOTH directions all agree at p < %.4f" % ALPHA)
print("  (0.05 over %d pairs). Anything else is NOT DISTINGUISHABLE FROM CHANCE." % len(PAIRS))
print("  1. Section 3.3 leads with replication only if wild herptile vs EHI")
print("     newt is ABOVE chance. If not, the replication claim is dropped.")
print("  2. Low wild herptile vs EHI mammal/bird overlap is called lower than")
print("     expected only if that pair is BELOW chance.")
print("  3. EHI mammal/bird vs Youngblut is cited as support only if ABOVE.")
print("  DISCLOSURE: this is a formal rerun, not a blind test. Rough versions were")
print("  seen before it was written, and the three pairs without newts were run")
print("  from Table S6 while testing it. The rules were not changed afterwards.")
print("")

for p in [CDB, MAP, GTDB_TAX] + list(SUMS.values()):
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        sys.exit("STOP: missing or empty input:\n" + p)
if os.path.exists(OUT):
    sys.exit("STOP: output exists, refusing to overwrite:\n" + OUT)


def tax(s, rank):
    for part in s.split(";"):
        part = part.strip()
        if part.startswith(rank + "__"):
            g = part[3:].strip()
            return "" if g.upper() in ("UNASSIGNED", "NA", "N/A") else g
    return ""


genus = {}
for a, p in SUMS.items():
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genus[(a, r["user_genome"].strip())] = tax(r["classification"], "g")
with open(GTDB_TAX) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and tax(f[1], "f") == "Ruminococcaceae":
            acc = f[0].strip().replace("GB_", "").replace("RS_", "")
            genus[("gtdb_ref", acc)] = tax(f[1], "g")

key_of = {}
with open(MAP) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        key_of[r["staged_name"]] = (r["arm"], r["genome_id"])

# one unit per arm per pooled dRep cluster, labelled by its majority genus
members = defaultdict(list)
n_bad = 0
with open(CDB) as fh:
    for r in csv.DictReader(fh):
        k = key_of.get(r["genome"])
        if k is None:
            n_bad += 1
            continue
        g = genus.get(k, "")
        if g:
            members[(k[0], r["secondary_cluster"])].append(g)
if n_bad:
    sys.exit("STOP: %d Cdb genomes are not in genome_arms.tsv" % n_bad)
units = defaultdict(Counter)
for (a, _), labs in members.items():
    units[a][Counter(labs).most_common(1)[0][0]] += 1

print("CHECK AGAINST CHATINDEX R3")
bad = False
for a, (eu, eg) in EXPECT.items():
    u, g = sum(units[a].values()), len(units[a])
    ok = (u, g) == (eu, eg)
    bad = bad or not ok
    print("  %-14s %5d units %4d genera  expected %5d %4d  %s"
          % (a, u, g, eu, eg, "ok" if ok else "DIFFERS"))
if bad:
    sys.exit("STOP: units do not reproduce R3. Paste this output.")
pool = sorted(units["gtdb_ref"])
outside = sorted(set().union(*[units[a] for a in CATS]) - set(pool))
if outside:
    sys.exit("STOP: genera outside the GTDB pool: %s" % outside)
N = len(pool)
weight = np.array([units["gtdb_ref"][g] for g in pool], dtype=float)
weight /= weight.sum()
print("  genus pool: %d genera, all catalog genera are inside it" % N)
print("")

rng = np.random.default_rng(SEED)


def uniform(a, b, k):
    tot = comb(N, b)
    pr = [comb(a, x) * comb(N - a, b - x) / tot for x in range(min(a, b) + 1)]
    return a * b / N, min(1.0, sum(pr[k:])), min(1.0, sum(pr[:k + 1]))


def weighted(fixed, drawn):
    """Units of `drawn` are redrawn from GTDB; `fixed` keeps its genera.
    The statistic is the fraction of drawn genera that lie in `fixed`."""
    inside = np.array([g in units[fixed] for g in pool])
    hit = rng.multinomial(sum(units[drawn].values()), weight, size=N_DRAW) > 0
    fr = (hit & inside).sum(axis=1) / hit.sum(axis=1)
    obs = len(set(units[fixed]) & set(units[drawn])) / len(units[drawn])
    up = (1 + int((fr >= obs - 1e-12).sum())) / (N_DRAW + 1)
    lo = (1 + int((fr <= obs + 1e-12).sum())) / (N_DRAW + 1)
    return obs, fr.mean(), np.quantile(fr, 0.025), np.quantile(fr, 0.975), up, lo


rows, call = [], {}
for a, b in PAIRS:
    A, B = set(units[a]), set(units[b])
    k = len(A & B)
    e, up, lo = uniform(len(A), len(B), k)
    w1, w2 = weighted(a, b), weighted(b, a)
    ups, los = (up, w1[4], w2[4]), (lo, w1[5], w2[5])
    c = ("ABOVE" if max(ups) < ALPHA else "BELOW" if max(los) < ALPHA
         else "NOT DISTINGUISHABLE FROM CHANCE")
    call[(a, b)] = c
    rows.append([a, b, len(A), len(B), k, e, up, lo] + list(w1) + list(w2) + [c])
    print("=" * 72)
    print("%s vs %s: %d and %d genera, %d shared" % (NICE[a], NICE[b], len(A), len(B), k))
    print("  uniform null    expected %.2f | P(this many or more) %.2g | P(this few or fewer) %.2g"
          % (e, up, lo))
    for x, y, w in ((a, b, w1), (b, a, w2)):
        print("  weighted null   fraction of %s genera found in %s: %.2f" % (NICE[y], NICE[x], w[0]))
        print("                  null %.2f [%.2f, %.2f] | p high %.4f | p low %.4f" % w[1:])
    print("  CALL: %s" % c)
    print("  shared: %s" % ", ".join(sorted(A & B)))

with open(OUT, "w") as fh:
    w = ["obs_frac", "null_mean", "null_lo", "null_hi", "p_high", "p_low"]
    fh.write("\t".join(["arm_a", "arm_b", "genera_a", "genera_b", "shared",
                        "uniform_expected", "uniform_p_high", "uniform_p_low"]
                       + ["b_drawn_" + x for x in w] + ["a_drawn_" + x for x in w]
                       + ["call"]) + "\n")
    for r in rows:
        fh.write("\t".join("%.6g" % x if isinstance(x, float) else str(x) for x in r) + "\n")

print("")
print("=" * 72)
c1 = call[("herptile", "ehi_amphibian")]
c2 = call[("herptile", "ehi")]
c3 = call[("ehi", "youngblut")]
print("RULE 1  wild herptile vs EHI newt: %s. %s"
      % (c1, "REPLICATION LEADS 3.3" if c1 == "ABOVE" else "REPLICATION CLAIM DROPPED"))
print("RULE 2  wild herptile vs EHI mammal/bird: %s. %s"
      % (c2, "LOWER THAN EXPECTED MAY BE WRITTEN" if c2 == "BELOW"
         else "DO NOT WRITE LOWER THAN EXPECTED"))
print("RULE 3  EHI mammal/bird vs Youngblut: %s. %s"
      % (c3, "MAY BE CITED AS SUPPORT" if c3 == "ABOVE" else "NOT CITED AS SUPPORT"))
print("CAVEATS  GTDB is an imperfect prior for what a gut catalog samples.")
print("         Units are treated as independent, but some share a host animal.")
print("         p floor for the weighted null is %.4f, seed %d" % (1 / (N_DRAW + 1), SEED))
print("wrote %s" % OUT)
# GENUS_OVERLAP_NULL_V1_20261225
