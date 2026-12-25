# Direction of the amphibian minus reference difference is compared between the
# two interleaved genera (R8) and Angelakisella (R15), orthologous group by
# orthologous group, with the groups significant in neither test as the control.
# Output: results/direction_agreement_r8_r15.tsv
#         results/direction_agreement_r8_r15_summary.tsv
import os, sys

BASE = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"
MATD = os.path.join(BASE, "work/focal_genus_pangenome/matrices")
R8 = os.path.join(MATD, "happi_results_og_bacteria.tsv")
FILT = os.path.join(MATD, "happi_og_genus_filtered.tsv")
R15 = os.path.join(BASE, "results/happi_angelakisella_og.tsv")
OUT = os.path.join(BASE, "results/direction_agreement_r8_r15.tsv")
OUTS = os.path.join(BASE, "results/direction_agreement_r8_r15_summary.tsv")
Q = 0.05
NEAR_FIXED = ["COG3882", "COG2060", "COG2216", "COG3853", "COG4915",
              "30ET7", "32UD1", "33ABJ"]

print("RULES FIXED BEFORE THIS RUN")
print("  1. CONTROL: orthologous groups significant in NEITHER test. If more")
print("     than 50% of them agree in direction, agreement is reported as a")
print("     property of the measurement and NO recurrence claim is made.")
print("  2. If the control is at or below 50%, agreement among groups")
print("     significant in BOTH tests may be described, but only as descriptive")
print("     concordance. Host and lineage stay confounded in Angelakisella.")
print("  3. Every other line below is context and cannot change rules 1 and 2.")
print("  4. No p-value is given: groups in one genome are not independent.")
print("")

for p in (R8, FILT, R15):
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        sys.exit("STOP: missing or empty input:\n" + p)
for p in (OUT, OUTS):
    if os.path.exists(p):
        sys.exit("STOP: output exists, refusing to overwrite:\n" + p)


def read_tsv(path, need):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        gone = [c for c in need if c not in hdr]
        if gone:
            sys.exit("STOP: %s has no column %s. Header: %s" % (path, gone, hdr))
        return [dict(zip(hdr, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()]


def num(s):
    try:
        x = float(s)
    except ValueError:
        return None
    return x if x == x else None


def load(path, qcol, refcol):
    d = {}
    for r in read_tsv(path, ["og", "diff", qcol, "prev_amphibian", refcol]):
        if r["og"] in d:
            sys.exit("STOP: duplicate group %s in %s" % (r["og"], path))
        d[r["og"]] = (num(r["diff"]), num(r[qcol]),
                      num(r["prev_amphibian"]), num(r[refcol]))
    return d


a = load(R8, "q", "prev_reference")
b = load(R15, "qvalue", "prev_non_amphibian")
kept = {r["og"]: r["direction"] for r in
        read_tsv(FILT, ["og", "direction", "direction_consistent"])
        if r["direction_consistent"] == "yes"}


def sig(t, up):
    return t[1] is not None and t[1] < Q and (t[0] > 0 if up else t[0] < 0)


print("CHECK AGAINST CHATINDEX R8 AND R15")
bad = False
for lab, got, want in (
        ("R8 groups fitted", len(a), 3278),
        ("R8 amphibian-higher", sum(sig(t, True) for t in a.values()), 293),
        ("R8 reference-higher", sum(sig(t, False) for t in a.values()), 325),
        ("R8 passing genus filter, amph", sum(v == "amphibian" for v in kept.values()), 234),
        ("R8 passing genus filter, ref", sum(v == "reference" for v in kept.values()), 188),
        ("R15 groups fitted", len(b), 3023),
        ("R15 amphibian-higher", sum(sig(t, True) for t in b.values()), 504),
        ("R15 reference-higher", sum(sig(t, False) for t in b.values()), 362)):
    ok = got == want
    bad = bad or not ok
    print("  %-32s %5d  expected %5d  %s" % (lab, got, want, "ok" if ok else "DIFFERS"))
if bad:
    sys.exit("STOP: inputs do not reproduce R8 and R15. Paste this output.")

rows = []
no_q = tie = 0
for og in sorted(set(a) & set(b)):
    x, y = a[og], b[og]
    if x[1] is None or y[1] is None:
        no_q += 1
        continue
    sx, sy = x[1] < Q, y[1] < Q
    st = "both" if sx and sy else "R8_only" if sx else "R15_only" if sy else "neither"
    if x[0] == 0 or y[0] == 0:
        tie += 1
        ag = "tie"
    else:
        ag = "agree" if (x[0] > 0) == (y[0] > 0) else "disagree"
    rows.append((og, st, ag, x, y, kept.get(og, "-")))
print("")
print("groups shared by the two tests: %d" % len(set(a) & set(b)))
print("  dropped, no q value: %d | zero difference in one test, no direction: %d" % (no_q, tie))
if not any(r[1] == "neither" and r[2] != "tie" for r in rows):
    sys.exit("STOP: the control stratum is empty.")

summ = []


def show(name, sub):
    s = [r for r in sub if r[2] != "tie"]
    n = len(s)
    c = [0, 0, 0, 0]
    for r in s:
        c[(0 if r[3][0] > 0 else 2) + (0 if r[4][0] > 0 else 1)] += 1
    if n == 0:
        print("  %-38s no groups" % name)
        summ.append([name, 0, "NA", "NA"] + c)
        return None
    agree = (c[0] + c[3]) / n
    pa, pb = (c[0] + c[1]) / n, (c[0] + c[2]) / n
    exp = pa * pb + (1 - pa) * (1 - pb)
    print("  %-38s %5d %7.1f%% %9.1f%%   %5d %5d %5d %5d"
          % (name, n, 100 * agree, 100 * exp, c[0], c[3], c[1], c[2]))
    summ.append([name, n, "%.4f" % agree, "%.4f" % exp] + c)
    return agree


print("")
print("  Columns: agree % | % expected from how common each direction is |")
print("  up/up, down/down, up/down, down/up. Up means higher in amphibian,")
print("  R8 direction first, then R15.")
print("")
print("  %-38s %5s %8s %10s   %5s %5s %5s %5s"
      % ("stratum", "n", "agree", "expected", "u/u", "d/d", "u/d", "d/u"))
ctrl = show("CONTROL significant in neither", [r for r in rows if r[1] == "neither"])
both = show("significant in both", [r for r in rows if r[1] == "both"])
print("  context only:")
show("significant in R8 only", [r for r in rows if r[1] == "R8_only"])
show("significant in R15 only", [r for r in rows if r[1] == "R15_only"])
show("all shared groups", rows)
show("control, q > 0.5 in both", [r for r in rows if r[3][1] > 0.5 and r[4][1] > 0.5])
show("both, amphibian-higher in R8", [r for r in rows if r[1] == "both" and r[3][0] > 0])
show("both, reference-higher in R8", [r for r in rows if r[1] == "both" and r[3][0] < 0])
show("both, and passing R8 genus filter",
     [r for r in rows if r[1] == "both" and r[5] != "-"])

print("")
print("THE 8 NEAR-FIXED ANGELAKISELLA GROUPS IN R8")
for og in NEAR_FIXED:
    if og not in a:
        print("  %-9s not tested in R8" % og)
    else:
        t = a[og]
        qs = "NA" if t[1] is None else "%.2g" % t[1]
        print("  %-9s R8 prevalence %.2f amphibian, %.2f reference, q %s"
              % (og, t[2], t[3], qs))

with open(OUT, "w") as fh:
    fh.write("og\tstratum\tdirection_call\tr8_diff\tr8_q\tr8_prev_amphibian\t"
             "r8_prev_reference\tr15_diff\tr15_q\tr15_prev_amphibian\t"
             "r15_prev_non_amphibian\tr8_genus_filter\n")
    for og, st, ag, x, y, k in rows:
        fh.write("\t".join([og, st, ag] + ["%.6g" % v for v in x + y] + [k]) + "\n")
with open(OUTS, "w") as fh:
    fh.write("stratum\tn\tagree\texpected_from_margins\tup_up\tdown_down\tup_down\tdown_up\n")
    for r in summ:
        r = r[:5] + [r[7], r[5], r[6]]
        fh.write("\t".join(str(v) for v in r) + "\n")

print("")
print("=" * 72)
if ctrl > 0.5:
    print("RULE 1  control agreement %.1f%%, above 50%%: MEASUREMENT PROPERTY," % (100 * ctrl))
    print("        NO RECURRENCE CLAIM")
else:
    print("RULE 1  control agreement %.1f%%, not above 50%%: rule not triggered" % (100 * ctrl))
    print("RULE 2  both-significant agreement %s: DESCRIPTIVE CONCORDANCE ONLY"
          % ("not available" if both is None else "%.1f%%" % (100 * both)))
print("CAVEATS  R8 and R15 share gene calling, annotation and reference source.")
print("         R8 labels a protein cluster by its representative, R15 labels")
print("         each protein, so a group is not built identically in the two.")
print("         Single groups are unchecked at gene level in both tests.")
print("wrote %s" % OUT)
print("wrote %s" % OUTS)
# DIRECTION_AGREEMENT_R8_R15_V1_20261225
