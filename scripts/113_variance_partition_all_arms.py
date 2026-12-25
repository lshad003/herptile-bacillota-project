# Gene content variance is partitioned between bacterial genus and catalog arm
# on Jaccard distances across the all-arms Ruminococcaceae protein catalog.
# Sums of squares are those of PERMANOVA (vegan adonis2) and the shared
# component is that of variation partitioning (vegan varpart, adjusted R2).
# Output: results/variance_partition_all_arms.tsv
#         work/all_arms_pangenome/jaccard_ge2_all_arms.npz
import os, sys, csv, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "2"
from collections import Counter, defaultdict
import numpy as np
from scipy import sparse

BASE = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"
CLU = os.path.join(BASE, "work/all_arms_pangenome/mmseqs/all_arms_clusters.tsv")
META = os.path.join(BASE, "work/rep_tree/figure_tree_metadata_genus.tsv")
OUT = os.path.join(BASE, "results/variance_partition_all_arms.tsv")
OUTD = os.path.join(BASE, "work/all_arms_pangenome/jaccard_ge2_all_arms.npz")

SEED = 20261225
N_PERM = 499
MIN_SIDE = 3
AMPH = {"herptile", "ehi_amphibian"}
ARMS = {"herptile", "ehi_amphibian", "gtdb_ref", "youngblut", "ehi"}
UNASSIGNED = {"", "UNASSIGNED", "unassigned", "NA", "na", "None", "-"}
t0 = time.time()


def norm_gid(raw, arm):
    x = raw.strip()
    if x.startswith(arm + "__"):
        x = x[len(arm) + 2:]
    for _ in range(2):
        if x.startswith(arm + "|"):
            x = x[len(arm) + 1:]
    if x.startswith(("RS_", "GB_")):
        x = x[3:]
    return x


print("RULES FIXED BEFORE THIS RUN")
print("  1. The lineage statement stands only if the unique genus fraction")
print("     exceeds the unique arm fraction (adjusted R2) in EVERY model below.")
print("     One failure and the statement is dropped.")
print("  2. If the shared fraction exceeds the unique arm fraction in any")
print("     primary model, genus and arm are NOT cleanly separable and the")
print("     section is written as a stated limitation.")
print("  3. The strongest wording allowed is 'adds little beyond genus'.")
print("     Host and genus are collinear here, so 'host does not matter' is")
print("     not a possible conclusion whatever the numbers are.")
print("")

for p in (CLU, META):
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        sys.exit("STOP: missing or empty input:\n" + p)
for p in (OUT, OUTD):
    if os.path.exists(p):
        sys.exit("STOP: output exists, refusing to overwrite:\n" + p)

genus_of, arm_of = {}, {}
with open(META) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        arm = r["arm"].strip()
        if arm not in ARMS:
            continue
        g = (r["genus"] or "").strip()
        if g.startswith("g__"):
            g = g[3:]
        k = arm + "__" + norm_gid(r["genome"], arm)
        genus_of[k] = "" if g in UNASSIGNED else g
        arm_of[k] = arm
print("genomes in tree metadata, outgroup excluded: %d" % len(arm_of))

gix, cix = {}, {}
gi, ci = [], []
n = 0
with open(CLU) as fh:
    for line in fh:
        rep, mem = line.rstrip("\n").split("\t")
        n += 1
        pre = mem.split("|", 1)[0]
        arm, gid = pre.split("__", 1)
        k = arm + "__" + norm_gid(gid, arm)
        gi.append(gix.setdefault(k, len(gix)))
        ci.append(cix.setdefault(rep, len(cix)))
n_clu = len(cix)
del cix
names = sorted(gix, key=gix.get)
X = sparse.csr_matrix((np.ones(n, dtype=np.int32), (np.array(gi, dtype=np.int32),
                       np.array(ci, dtype=np.int32))), shape=(len(gix), n_clu))
del gi, ci
X.data[:] = 1
prev = np.asarray(X.sum(axis=0)).ravel()
print("")
print("CHECK AGAINST CHATINDEX R11")
bad = False
for lab, got, want in (("proteins", n, 3780443),
                       ("genomes", len(names), 1640),
                       ("clusters", n_clu, 752943),
                       ("clusters in >=2 genomes", int((prev >= 2).sum()), 282321),
                       ("clusters in >=51 genomes", int((prev >= 51).sum()), 8468)):
    ok = got == want
    bad = bad or not ok
    print("  %-26s %10d  expected %10d  %s" % (lab, got, want, "ok" if ok else "DIFFERS"))
if bad:
    sys.exit("STOP: the cluster file does not reproduce R11. Paste this output.")
miss = [k for k in names if k not in arm_of]
if miss:
    print("  example: %s" % miss[:3])
    sys.exit("STOP: %d genomes have no metadata row." % len(miss))

arm = np.array([arm_of[k] for k in names])
gen = np.array([genus_of[k] for k in names])
host = np.array(["amphibian_reptile" if a in AMPH else "non_amphibian" for a in arm])
print("")
print("genomes by arm: %s" % dict(Counter(arm.tolist())))
print("no genus assignment, excluded: %d %s"
      % (int((gen == "").sum()), dict(Counter(arm[gen == ""].tolist()))))


def jaccard(M):
    inter = (M @ M.T).toarray().astype(np.float64)
    s = np.diag(inter).copy()
    D = 1.0 - inter / (s[:, None] + s[None, :] - inter)
    np.fill_diagonal(D, 0.0)
    return D, s


def dummies(lab):
    u, ix = np.unique(lab, return_inverse=True)
    Z = np.zeros((len(lab), len(u)))
    Z[np.arange(len(lab)), ix] = 1.0
    return Z


def basis(Z):
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    return U[:, s > s[0] * 1e-9] if s[0] > 1e-9 else U[:, :0]


def ss(Q, G):
    return float(np.sum(Q * (G @ Q)))


def fit(G, *terms):
    """R2, adjusted R2 and rank for the centred joint design."""
    nn = G.shape[0]
    Z = np.hstack(terms)
    Q = basis(Z - Z.mean(axis=0))
    m = Q.shape[1]
    r2 = ss(Q, G) / np.trace(G)
    return r2, 1 - (1 - r2) * (nn - 1) / (nn - m - 1), m


def perm_p(G, block, lab, rng):
    """Labels are permuted within blocks, testing lab after block."""
    nn = len(lab)
    Qb = basis(dummies(block))
    H = G - Qb @ (Qb.T @ G)
    H = H - (H @ Qb) @ Qb.T
    tot = np.trace(H)
    Z = dummies(lab)
    groups = [np.where(block == b)[0] for b in np.unique(block)]

    def f(Zp):
        Q = basis(Zp - Qb @ (Qb.T @ Zp))
        q = Q.shape[1]
        if q == 0:
            return 0.0
        a = ss(Q, H)
        return (a / q) / ((tot - a) / (nn - Qb.shape[1] - q))
    obs = f(Z)
    hits = 0
    for _ in range(N_PERM):
        ix = np.arange(nn)
        for g in groups:
            ix[g] = rng.permutation(g)
        hits += f(Z[ix]) >= obs * (1 - 1e-12)
    return obs, (hits + 1) / (N_PERM + 1)


side = defaultdict(Counter)
for g, h in zip(gen, host):
    if g:
        side[g][h] += 1
both = sorted(g for g, c in side.items()
              if c["amphibian_reptile"] >= MIN_SIDE and c["non_amphibian"] >= MIN_SIDE)
print("genera with >=%d genomes on each side: %d" % (MIN_SIDE, len(both)))
for g in both:
    print("  %-26s %3d amphibian/reptile arms, %3d other"
          % (g, side[g]["amphibian_reptile"], side[g]["non_amphibian"]))

sets = (("all_genus_assigned", gen != ""), ("both_sided_genera", np.isin(gen, both)))
feats = (("ge2_PRIMARY", 2), ("ge51_sensitivity", 51))
rng = np.random.default_rng(SEED)
rows = []
for fl, mn in feats:
    M = X[:, np.where(prev >= mn)[0]].tocsr()
    D, size = jaccard(M)
    if mn == 2:
        np.savez_compressed(OUTD, D=D.astype(np.float32), genome=np.array(names),
                            arm=arm, genus=gen)
    if size.min() == 0:
        sys.exit("STOP: a genome has no clusters in set " + fl)
    for sl, keep in sets:
        d = D[np.ix_(keep, keep)]
        A = -0.5 * d ** 2
        G = A - A.mean(axis=0) - A.mean(axis=1)[:, None] + A.mean()
        Zg = dummies(gen[keep])
        cov = np.log(size[keep])[:, None]
        for al, lab in (("catalog_5", arm), ("host_2", host)):
            Za = dummies(lab[keep])
            rg, ag, mg = fit(G, Zg)
            ra, aa, ma = fit(G, Za)
            rb, ab, mb = fit(G, Zg, Za)
            fa, pa = perm_p(G, gen[keep], lab[keep], rng)
            fg, pg = perm_p(G, lab[keep], gen[keep], rng)
            cf, cg, ca = fit(G, Zg, Za, cov), fit(G, Zg, cov), fit(G, Za, cov)
            rows.append(dict(
                clusters=fl, genomes=sl, arm_coding=al, n_genomes=int(keep.sum()),
                n_genera=len(set(gen[keep])), df_genus=mg, df_arm=ma, df_both=mb,
                R2_genus_alone=rg, R2_arm_alone=ra, R2_both=rb,
                R2_genus_after_arm=rb - ra, R2_arm_after_genus=rb - rg,
                adj_genus_unique=ab - aa, adj_arm_unique=ab - ag,
                adj_shared=ag + aa - ab, adj_residual=1 - ab,
                F_genus_after_arm=fg, p_genus_after_arm=pg,
                F_arm_after_genus=fa, p_arm_after_genus=pa,
                adj_genus_unique_given_size=cf[1] - ca[1],
                adj_arm_unique_given_size=cf[1] - cg[1]))
            print("done %s / %s / %s, %.0f s" % (fl, sl, al, time.time() - t0), flush=True)

with open(OUT, "w") as fh:
    cols = list(rows[0])
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join("%.6g" % r[c] if isinstance(r[c], float) else str(r[c])
                           for c in cols) + "\n")

for r in rows:
    print("")
    print("=" * 72)
    print("%s | %s | %s" % (r["clusters"], r["genomes"], r["arm_coding"]))
    print("  %d genomes, %d genera, df genus %d, arm %d, both %d"
          % (r["n_genomes"], r["n_genera"], r["df_genus"], r["df_arm"], r["df_both"]))
    print("  R2 raw       genus alone %.4f | arm alone %.4f | both %.4f"
          % (r["R2_genus_alone"], r["R2_arm_alone"], r["R2_both"]))
    print("  R2 raw       genus after arm %.4f (p %.3f) | arm after genus %.4f (p %.3f)"
          % (r["R2_genus_after_arm"], r["p_genus_after_arm"],
             r["R2_arm_after_genus"], r["p_arm_after_genus"]))
    print("  R2 adjusted  genus unique %.4f | shared %.4f | arm unique %.4f | residual %.4f"
          % (r["adj_genus_unique"], r["adj_shared"], r["adj_arm_unique"], r["adj_residual"]))
    print("  given size   genus unique %.4f | arm unique %.4f"
          % (r["adj_genus_unique_given_size"], r["adj_arm_unique_given_size"]))

r1 = [r["adj_genus_unique"] > r["adj_arm_unique"] for r in rows]
prim = [r for r in rows if r["clusters"] == "ge2_PRIMARY"]
r2 = [r["adj_shared"] > r["adj_arm_unique"] for r in prim]
print("")
print("=" * 72)
print("RULE 1  genus unique > arm unique in %d of %d models: %s"
      % (sum(r1), len(r1), "LINEAGE STATEMENT STANDS" if all(r1) else "STATEMENT DROPPED"))
print("RULE 2  shared > arm unique in %d of %d primary models: %s"
      % (sum(r2), len(r2), "NOT SEPARABLE, WRITE AS LIMITATION" if any(r2) else "SEPARABLE"))
print("CAVEATS  no completeness correction; gene set size is only a proxy for it.")
print("         Phylogeny within genus is not modelled. PERMANOVA also responds to")
print("         unequal spread between groups, and the arms are unequal in size.")
print("p floor with %d permutations is %.3f, seed %d" % (N_PERM, 1 / (N_PERM + 1), SEED))
print("wrote %s" % OUT)
print("wrote %s" % OUTD)
print("total %.0f s" % (time.time() - t0))
# VARIANCE_PARTITION_ALL_ARMS_V1_20261225
