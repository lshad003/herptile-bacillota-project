#!/usr/bin/env python3
# pyrG and thyX are searched for in the proteins and the raw contigs of the Angelakisella genomes, with positive controls.
# Output: results/pyrg_thyx_check.tsv, with _summary, _hits, _lists and _provenance tables beside it
"""Sequence check of pyrG and thyX in Angelakisella (Chapter 3, Results 3.6).

QUESTION
  The orthologous group table has pyrG (COG0504) and thyX (COG1351) in 0 of 31
  amphibian Angelakisella genomes and in about 0.81 of the 26 others. That
  rests on eggNOG labels alone. Are the genes also missing from a direct
  search of the proteins and of the raw contigs, in a search that is shown to
  find them where they are expected?

TWO LAYERS, both with HMMER 3.4 and Pfam 38.2 models
  proteins  the predicted proteins, at Pfam gathering thresholds
  contigs   the raw contigs translated in all six frames, stop to stop, pieces
            of 30 or more residues. This finds genes that gene prediction
            missed or that a contig end cut. Hits are taken at gathering
            thresholds, and weak hits are followed up.
  WEAK HITS  A piece is a weak hit if it is below the model's threshold but has
            E 1e-3 or better, either for the whole piece or for one domain in
            it. It is compared with the whole of Pfam. It is called a relative
            only if another family passes its own threshold, covers at least
            half of the weak hit and scores at least 10 bits more there, and no
            overlapping family is described as the same enzyme. Everything else
            stays an UNRESOLVED TRACE. Every competing family is written to _hits.

MODELS  pyrG CTP_synth_N PF06418, thyX Thy1 PF02511.
  thyA Thymidylat_synt PF00303 is context only. It makes the same product as
  thyX, so a genome without thyX that has thyA can still make thymidylate.

POSITIVE CONTROLS
  for the search   the non-amphibian Angelakisella genomes labelled as carriers
  for the genomes  five housekeeping families expected in every genome

SECOND, SEPARATE PART
  pyrG was found in 24 of the 125 focal genomes (Anaerotruncus and
  Paludihabitans, UBA866 in GTDB r220) by KofamScan (K01937) and in 24 by Pfam
  (PF06418). Only the counts had been compared. Here the two lists are
  compared genome by genome.

Reads   ruminococcaceae-agent/results/ and work/ (paths below), Pfam 38.2
Writes  herptile-bacillota-project/results/pyrg_thyx_check.tsv (one row per
        Angelakisella genome) and _summary, _hits, _lists, _provenance
Tests   scripts/test_119_pyrg_thyx_check.py (translation, parser, weak hits)
Four threads, some minutes, under 4 GB of memory. Submits nothing.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"          # must come before numpy on the login nodes
import hashlib
import platform
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np

ROOT = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent"        # data, read only
REPO = "/bigdata/stajichlab/lshad003/herptile-bacillota-project"   # outputs
DB = "/srv/projects/db"                                            # installed databases
BIN = "/opt/linux/rocky/8.x/x86_64/pkgs/hmmer/3.4/bin"
PFAMDB = os.path.join(DB, "pfam/2026-01-27-Pfam38.2/Pfam-A.hmm")
GROUPS = os.path.join(ROOT, "results/angelakisella_matrix_genomes_v2.tsv")
OGS = os.path.join(ROOT, "results/angelakisella_matrix_og_v2.tsv")
COMP = os.path.join(ROOT, "results/angelakisella_happi_metadata.tsv")
PROT = os.path.join(ROOT, "work/all_arms_pangenome/proteomes")
ARMS = os.path.join(ROOT, "work/pooled_drep_rum/genome_arms.tsv")
CONTIGS = os.path.join(ROOT, "work/pooled_drep_rum/genomes")
TARGETS = os.path.join(ROOT, "work/cazy_focal/cazy_targets.tsv")
KOTAB = os.path.join(ROOT, "results/annot_154_kofam_presence.tsv")
PFTAB = os.path.join(ROOT, "results/annot_154_pfam_presence.tsv")
OUT = os.path.join(REPO, "results/pyrg_thyx_check.tsv")
OUT_SUM = os.path.join(REPO, "results/pyrg_thyx_check_summary.tsv")
OUT_HITS = os.path.join(REPO, "results/pyrg_thyx_check_hits.tsv")
OUT_LISTS = os.path.join(REPO, "results/pyrg_thyx_check_lists.tsv")
OUT_PROV = os.path.join(REPO, "results/pyrg_thyx_check_provenance.tsv")

EXPECT = {"amphibian": 31, "non_amphibian": 26}
GENES = {"pyrG": ("PF06418", "COG0504"), "thyX": ("PF02511", "COG1351")}
CONTEXT = {"thyA": "PF00303"}
PANEL = {"recA": "PF00154", "purA": "PF00709", "rpsC": "PF00189", "eno": "PF00113", "pgk": "PF00162"}
ACC = {**{g: a for g, (a, _) in GENES.items()}, **CONTEXT, **PANEL}
# a word the Pfam description must hold, so that a wrong accession stops the run
WORD = {"pyrG": "ctp synth", "thyX": "thymidylate synthase", "thyA": "thymidylate synthase",
        "recA": "reca", "purA": "adenylosuccinate synth", "rpsC": "ribosomal protein s3",
        "eno": "enolase", "pgk": "phosphoglycerate kinase"}
MIN_PIECE = 30       # shortest translated piece, residues
WEAK_E = 1e-3
MARGIN = 10.0        # bits by which another family must win a weak hit
COVER = 0.5          # and the share of the weak hit it must cover
Z = "1000000"        # fixed search space, so E values do not depend on file size
MIN_CARRIERS = 10
CONFIRM = 0.90
PANEL_MIN = 0.70
LISTS = (("K01937", KOTAB), ("PF06418", PFTAB))
LIST_COUNT = 24
THREADS = "4"

RULES = """RULES FIXED BEFORE THIS RUN
  1. THE SEARCH WORKS for a gene if at least 10 of the 26 non-amphibian genomes
     carry its eggNOG label and the protein search finds it in at least 90% of
     those. If not, that gene CANNOT BE JUDGED.
  2. THE GENOMES ARE GOOD ENOUGH if the protein search finds at least 70% of
     the 5 x 31 housekeeping genes in the amphibian genomes. If not, neither
     gene can be judged.
  3. A genome HAS the gene if either layer finds it at the gathering threshold.
  4. Verdict for the 31 amphibian genomes:
       none has it and no unresolved trace    NOT DETECTED AT SEQUENCE LEVEL
       none has it, one or more traces        NOT DETECTED, TRACES UNRESOLVED
       one or more has it                     DETECTED IN n OF 31, and the
                                              eggNOG zero must not be quoted
  5. For a gene in no genome, the script gives the largest share of genomes
     that could truly carry it and still be missed in all 31 with probability
     0.05, if each gene is recovered as often as its genome is complete. The
     31 genomes are one clade and not independent, so this is a guide only.
  6. WORDING. "Not detected in the 31 amphibian Angelakisella genomes", never
     lost, absent or missing. All 31 are one clade, so any contrast is
     clade-associated and says nothing about host. No statement on CTP or
     thymidylate supply, or on pyrimidine synthesis.
  7. LISTS. "The same 24 genomes" may be written only if both lists hold 24 of
     the 125 and every genome is on both.
  8. thyA and the per-gene housekeeping counts are context only.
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
            ("hmmer", HMMER)]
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


def run(cmd):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if r.returncode != 0:
        die("%s failed: %s" % (os.path.basename(cmd[0]), r.stderr.strip()[-500:]))
    return r.stdout


def bare(arm_and_id):
    """arm__id with the GTDB prefixes removed; ids may themselves hold '__'."""
    arm, _, gid = arm_and_id.partition("__")
    return arm + "__" + (gid[3:] if gid.startswith(("RS_", "GB_")) else gid)


# ================================================================== inputs
print(RULES)
for p in (PFAMDB, GROUPS, OGS, COMP, ARMS, TARGETS, KOTAB, PFTAB):
    if not os.path.isfile(p):
        die("missing input " + p)
for p in (PROT, CONTIGS, REPO):
    if not os.path.isdir(p):
        die("missing folder " + p)
for p in ("hmmsearch", "hmmscan"):
    if not os.path.isfile(os.path.join(BIN, p)):
        die("missing program " + os.path.join(BIN, p))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
for p in (OUT, OUT_SUM, OUT_HITS, OUT_LISTS, OUT_PROV):
    if os.path.exists(p):
        die("output exists, refusing to overwrite " + p)
HMMER = run([os.path.join(BIN, "hmmsearch"), "-h"]).split("\n")[1].lstrip("# ")

group = {r["genome"]: r["group"] for r in read_tsv(GROUPS) if r["group"] in EXPECT}
names = sorted(group, key=lambda g: (group[g], g))
cells = Counter(group.values())
if dict(cells) != EXPECT:
    die("expected %s genomes, got %s" % (EXPECT, dict(cells)))
comp = {r["genome"]: float(r["completeness"]) for r in read_tsv(COMP)}
staged = {bare(r["arm"] + "__" + r["genome_id"]): r["staged_name"] for r in read_tsv(ARMS)}
proteome, contigs = {}, {}
for g in names:
    if not 0 < comp.get(g, -1) <= 100:
        die("no usable completeness for " + g)
    proteome[g] = os.path.join(PROT, g + ".faa")
    contigs[g] = os.path.join(CONTIGS, staged.get(bare(g), "not in genome_arms.tsv"))
    for p in (proteome[g], contigs[g]):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            die("missing or empty file for %s: %s" % (g, p))
prov = provenance({"angelakisella_matrix_genomes_v2.tsv": [GROUPS], "angelakisella_matrix_og_v2.tsv": [OGS],
                   "angelakisella_happi_metadata.tsv": [COMP], "genome_arms.tsv": [ARMS],
                   "cazy_targets.tsv": [TARGETS], "annot_154_kofam_presence.tsv": [KOTAB],
                   "annot_154_pfam_presence.tsv": [PFTAB],
                   "57 proteomes, by name": [proteome[g] for g in names],
                   "57 genome fastas, by name": [contigs[g] for g in names]})
print("INPUT CHECKS")
for k in EXPECT:
    v = [comp[g] for g in names if group[g] == k]
    print("  %-14s %3d genomes, completeness mean %.1f, lowest %.1f" % (k, len(v), np.mean(v), min(v)))

tmp = tempfile.TemporaryDirectory(prefix="pyrg_thyx_", dir=os.environ.get("SCRATCH") or None)
MODELS = os.path.join(tmp.name, "models.hmm")
gene_of, model_len = {}, {}
want = {a: g for g, a in ACC.items()}
print("\nMODELS from " + PFAMDB)
with open(PFAMDB, errors="replace") as fh, open(MODELS, "w") as out:
    rec, field, threshold = [], {}, {}
    for line in fh:
        rec.append(line)
        if line[:4] in ("NAME", "ACC ", "DESC", "LENG", "GA  "):
            field[line[:4].strip()] = line[4:].strip()
        elif line[:2] == "//":
            threshold[field.get("ACC", "")] = field.get("GA", "none").rstrip(";")
            g = want.get(field.get("ACC", "").split(".")[0])
            if g:
                print("  %-5s %-11s %-18s GA %-13s %s"
                      % (g, field["ACC"], field["NAME"], field.get("GA", "none"), field["DESC"]))
                if WORD[g] not in field["DESC"].lower() or "GA" not in field:
                    die("%s is not the expected model for %s" % (field["ACC"], g))
                gene_of[field["ACC"]] = g
                model_len[g] = int(field["LENG"])
                out.writelines(rec)
            rec, field = [], {}
if set(gene_of.values()) != set(ACC):
    die("models not found: " + ", ".join(sorted(set(ACC) - set(gene_of.values()))))

# ============================================================= sequence files
code = np.full(256, 4, np.uint8)
for i, b in enumerate("TCAG"):
    code[ord(b)] = code[ord(b.lower())] = i
AMINO = np.frombuffer(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG" + b"X", np.uint8)


def translate(seq):
    """Pieces between stops in all six frames: frame, position in the frame,
    residues, and whether the piece runs into an end of the contig."""
    fwd = code[np.frombuffer(seq.encode(), np.uint8)]
    # codes are T 0, C 1, A 2, G 3, other 4, so the complement is A 2, G 3, T 0, C 1, 4
    rev = np.array([2, 3, 0, 1, 4], np.uint8)[fwd][::-1]
    for strand, x in (("+", fwd), ("-", rev)):
        for frame in range(3):
            n = (len(x) - frame) // 3
            c = x[frame:frame + 3 * n].reshape(n, 3).astype(int)
            aa = AMINO[np.where((c < 4).all(1), c @ np.array([16, 4, 1]), 64)].tobytes().decode()
            at = 0
            for piece in aa.split("*"):
                if len(piece) >= MIN_PIECE:
                    yield "%s%d" % (strand, frame + 1), at, piece, at == 0 or at + len(piece) == n
                at += len(piece) + 1


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


PFAA, CFAA = os.path.join(tmp.name, "proteins.faa"), os.path.join(tmp.name, "contigs.faa")
where = {}
n_prot, n_piece = 0, 0
with open(PFAA, "w") as out:
    for g in names:
        for name, seq in read_fasta(proteome[g]):
            where["p%d" % n_prot] = (g, name)
            out.write(">p%d\n%s\n" % (n_prot, seq.rstrip("*")))
            n_prot += 1
with open(CFAA, "w") as out:
    for i, g in enumerate(names):
        for name, seq in read_fasta(contigs[g]):
            for frame, at, piece, at_end in translate(seq):
                out.write(">%d|c%d|%s|%s|%d|%s\n%s\n" % (i, n_piece, frame, name, at,
                                                        "end" if at_end else "inside", piece))
                n_piece += 1
print("  %d proteins, %d translated pieces of %d or more residues" % (n_prot, n_piece, MIN_PIECE))


def locate(target):
    """genome, readable position, and whether the piece runs into a contig end"""
    if target in where:
        return where[target] + ("-",)
    i, _, frame, rest = target.split("|", 3)
    name, at, at_end = rest.rsplit("|", 2)
    return names[int(i)], "%s frame %s residue %s" % (name, frame, at), "yes" if at_end == "end" else "no"


def parse_domtbl(lines, program):
    """HMMER 3 domain table to {(sequence, model accession): hit}. Whole-sequence
    and domain numbers are kept apart. hmmsearch writes the sequence in column
    1 and the model in 4 and 5, hmmscan the model in 1 and 2 and the sequence
    in 4. One line per domain; the whole-sequence numbers repeat on each."""
    hits = {}
    for line in lines:
        if line[0] == "#" or not line.strip():
            continue
        f = line.split(None, 22)
        seq, name, acc = (f[0], f[3], f[4]) if program == "hmmsearch" else (f[3], f[0], f[1])
        h = hits.setdefault((seq, acc), dict(seq=seq, name=name, acc=acc, desc=f[22].strip(),
                                             seq_evalue=float(f[6]), seq_score=float(f[7]), domains=[]))
        h["domains"].append(dict(evalue=float(f[12]), score=float(f[13]), model_from=int(f[15]),
                                 model_to=int(f[16]), seq_from=int(f[17]), seq_to=int(f[18])))
    return hits


def best_domain(h):
    return max(h["domains"], key=lambda d: d["score"])


def is_weak(h):
    """Whole piece or any single domain at E 1e-3 or better. i-Evalue for domains."""
    return h["seq_evalue"] <= WEAK_E or min(d["evalue"] for d in h["domains"]) <= WEAK_E


def residues(domains):
    out = set()
    for d in domains:
        out.update(range(d["seq_from"], d["seq_to"] + 1))
    return out


def judge(gene, h, claims):
    """Is a weak hit explained by another family? `claims` passed their own
    gathering thresholds on the same piece. Returns status and the evidence."""
    top = best_domain(h)
    region = residues([d for d in h["domains"] if d["evalue"] <= 1] + [top])   # chance matches left out
    won, blocked, evidence = False, False, []
    for c in sorted(claims, key=lambda c: c["acc"]):
        if c["acc"].split(".")[0] == ACC[gene]:
            continue
        inside = [d for d in c["domains"] if residues([d]) & region]
        if not inside:
            continue
        cover = len(residues(inside) & region) / float(len(region))
        score = max(d["score"] for d in inside)
        same = WORD[gene] in c["desc"].lower()
        wins = cover >= COVER and score >= top["score"] + MARGIN and not same
        won, blocked = won or wins, blocked or same
        evidence.append("%s %s score %.1f E %.2g threshold %s covers %.0f%% residues %s: %s"
                        % (c["acc"], c["name"], score, min(d["evalue"] for d in inside),
                           threshold.get(c["acc"], "unknown"), 100 * cover,
                           ",".join("%d-%d" % (d["seq_from"], d["seq_to"]) for d in inside),
                           "wins" if wins else "same enzyme" if same else "not decisive"))
    # one overlapping family that suggests the same enzyme keeps the hit unresolved
    return "relative" if won and not blocked else "UNRESOLVED TRACE", "; ".join(evidence)


def search(program, first, second, options):
    table = os.path.join(tmp.name, "hits.txt")
    run([os.path.join(BIN, program), "--cpu", THREADS, "-Z", Z, "--domtblout", table, "-o", os.devnull]
        + options + [first, second])
    with open(table) as fh:
        return parse_domtbl(fh, program)


# --cut_ga applies the model's two gathering thresholds, one to the whole
# sequence and one to each domain. The weak search reports almost everything
# and is_weak() decides, so that neither number alone can drop a partial gene.
GA = ["--cut_ga"]
strong = {"proteins": search("hmmsearch", MODELS, PFAA, GA), "contigs": search("hmmsearch", MODELS, CFAA, GA)}
passed = set(strong["contigs"])
weak = [h for k, h in sorted(search("hmmsearch", MODELS, CFAA, ["-E", "10", "--domE", "10"]).items())
        if gene_of[h["acc"]] in GENES and k not in passed and is_weak(h)]
found = {layer: defaultdict(set) for layer in strong}
rows = []
for layer, hits in strong.items():
    for h in hits.values():
        g, pos, at_end = locate(h["seq"])
        gene = gene_of[h["acc"]]
        found[layer][gene].add(g)
        if gene in GENES:
            rows.append((g, group[g], gene, layer, "at threshold", pos, at_end, h, ""))

# weak hits: does another family claim the piece?
trace = defaultdict(set)
if weak:
    ids, sub = {h["seq"] for h in weak}, os.path.join(tmp.name, "weak.faa")
    with open(CFAA) as fh, open(sub, "w") as out:
        keep = False
        for line in fh:
            if line[0] == ">":
                keep = line[1:].strip() in ids
            if keep:
                out.write(line)
    claims = defaultdict(list)
    for c in search("hmmscan", PFAMDB, sub, GA).values():
        claims[c["seq"]].append(c)
    for h in weak:
        g, pos, at_end = locate(h["seq"])
        gene = gene_of[h["acc"]]
        status, evidence = judge(gene, h, claims[h["seq"]])
        if status != "relative":
            trace[gene].add(g)
        rows.append((g, group[g], gene, "contigs", status, pos, at_end, h, evidence))
print("  weak hits followed up: %d, called relatives: %d" % (len(weak), sum(r[4] == "relative" for r in rows)))

has = {x: found["proteins"][x] | found["contigs"][x] for x in ACC}
trace = {x: trace[x] - has[x] for x in GENES}
side = {k: [g for g in names if group[g] == k] for k in EXPECT}


def count(genomes, k):
    return sum(g in genomes for g in side[k])


# ================================================================= controls
label = {}
with open(OGS) as fh:
    header = fh.readline().rstrip("\n").split("\t")[1:]
    for line in fh:
        k = line.split("\t", 1)[0]
        if k in {og for _, og in GENES.values()}:
            label[k] = {g for g, v in zip(header, line.rstrip("\n").split("\t")[1:]) if v == "1"}
summary = []
print("\nCONTROL 1. Does the protein search find the gene in genomes labelled as carriers?")
works = {}
for x, (_, og) in GENES.items():
    if og not in label:
        die(og + " is not in the orthologous group table")
    carriers = [g for g in side["non_amphibian"] if g in label[og]]
    ok = sum(g in found["proteins"][x] for g in carriers)
    works[x] = len(carriers) >= MIN_CARRIERS and ok >= CONFIRM * len(carriers)
    print("  %-5s %s  labelled carriers %d of 26 non-amphibian, found in %d of them: %s"
          % (x, og, len(carriers), ok, "passed" if works[x] else "FAILED"))
    print("        amphibian genomes with the label: %d of 31" % count(label[og], "amphibian"))
    summary += [(x, "labelled_non_amphibian", len(carriers)), (x, "confirmed_by_protein_search", ok),
                (x, "labelled_amphibian", count(label[og], "amphibian"))]
print("\nCONTROL 2. Housekeeping genes, protein search")
share = {}
for k in EXPECT:
    share[k] = sum(count(found["proteins"][x], k) for x in PANEL) / float(len(PANEL) * EXPECT[k])
    print("  %-14s %s   all %.1f%%" % (k, "  ".join("%s %d/%d" % (x, count(found["proteins"][x], k), EXPECT[k])
                                                    for x in PANEL), 100 * share[k]))
    summary.append(("housekeeping", "share_found_" + k, "%.4f" % share[k]))
good = share["amphibian"] >= PANEL_MIN
print("  amphibian genomes %s" % ("passed" if good else "FAILED"))

# ================================================================== results
print("\nRESULTS, genomes with the gene")
print("  %-6s %-14s %9s %9s %11s %18s" % ("gene", "group", "proteins", "contigs", "either", "unresolved traces"))
for x in list(GENES) + list(CONTEXT):
    for k in EXPECT:
        v = [count(found["proteins"][x], k), count(found["contigs"][x], k), count(has[x], k)]
        t = count(trace[x], k) if x in GENES else "-"
        print("  %-6s %-14s %9d %9d %8d/%-2d %18s" % (x, k, v[0], v[1], v[2], EXPECT[k], t))
        summary += [(x, "%s_%s" % (n, k), a) for n, a in zip(("proteins", "contigs", "either"), v)]
        if x in GENES:
            summary.append((x, "unresolved_traces_" + k, t))
print("  thyA is context only.")


def largest_share(c):
    """Largest q with prod(1 - q c_i) >= 0.05, by bisection."""
    lo, hi = 0.0, 1.0
    if np.prod(1 - np.array(c)) >= 0.05:
        return 1.0
    for _ in range(60):
        q = (lo + hi) / 2
        lo, hi = (q, hi) if np.prod(1 - q * np.array(c)) >= 0.05 else (lo, q)
    return lo


bound = largest_share([comp[g] / 100.0 for g in side["amphibian"]])
print("\n" + "=" * 74)
for x in GENES:
    a, t = count(has[x], "amphibian"), count(trace[x], "amphibian")
    if not works[x]:
        v = "CANNOT BE JUDGED, the search does not find it in labelled carriers"
    elif not good:
        v = "CANNOT BE JUDGED, too few housekeeping genes recovered"
    elif a:
        v = "DETECTED IN %d OF 31 amphibian genomes, do not quote the eggNOG zero" % a
    elif t:
        v = "NOT DETECTED, TRACES UNRESOLVED in %d of 31 amphibian genomes" % t
    else:
        v = "NOT DETECTED AT SEQUENCE LEVEL in 31 amphibian genomes"
    v += "; found in %d of 26 others" % count(has[x], "non_amphibian")
    print("VERDICT  %-5s %s" % (x, v))
    summary.append((x, "verdict", v))
    if works[x] and good and not a and not t:
        print("         A true share of up to %.0f%% of such genomes could go unseen (rule 5)." % (100 * bound))
        summary.append((x, "largest_unseen_share", "%.3f" % bound))

# ===================================================== the two pyrG lists
focal = {t["genome_id"]: t for t in read_tsv(TARGETS) if t["set"] == "focal125"}
if len(focal) != 125:
    die("expected 125 focal genomes, got %d" % len(focal))
carry = {}
for col, path in LISTS:
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if col not in header:
            die("%s is not a column of %s" % (col, path))
        j = header.index(col)
        table = {f[0]: f[j] for f in (line.rstrip("\n").split("\t") for line in fh)}
    if set(focal) - set(table):
        die("focal genomes are not all in " + path)
    carry[col] = {g for g in focal if table[g] == "1"}
A, B = (carry[c] for c, _ in LISTS)
print("\nTHE TWO pyrG LISTS, 125 focal genomes")
print("  KofamScan K01937 %d, Pfam PF06418 %d, earlier counts were 24 and 24" % (len(A), len(B)))
print("  on both %d, only KofamScan %d, only Pfam %d" % (len(A & B), len(A - B), len(B - A)))
for (gn, arm), n in sorted(Counter((focal[g]["genus"], focal[g]["arm"]) for g in A | B).items()):
    both = sum((focal[g]["genus"], focal[g]["arm"]) == (gn, arm) for g in A & B)
    print("    %-14s %-10s on either list %2d, on both %2d" % (gn, arm, n, both))
if A == B and len(A) == LIST_COUNT:
    v = "THE SAME 24 GENOMES"
elif A == B:
    v = "THE SAME %d GENOMES, which is not the earlier count of 24" % len(A)
else:
    v = "NOT THE SAME GENOMES, %d on both" % len(A & B)
print("VERDICT  lists %s" % v)
summary += [("lists", "K01937", len(A)), ("lists", "PF06418", len(B)), ("lists", "both", len(A & B)),
            ("lists", "verdict", v)]
print("CAVEATS  Not detected is not lost: a gene can sit in sequence that was not")
print("         assembled or binned, or be too divergent for the model.")
print("         Short pieces of a gene, below about 70 residues, can also be missed.")
print("         The 31 amphibian Angelakisella genomes are one clade, so the contrast")
print("         is clade-associated and cannot be tied to host.")

# ================================================================== outputs
with open(OUT, "w") as fh:
    cols = [(x, layer) for x in ACC for layer in ("proteins", "contigs")]
    fh.write("genome\tgroup\tcompleteness\t" + "\t".join("%s_%s" % c for c in cols)
             + "\t" + "\t".join(x + "_unresolved_trace" for x in GENES) + "\n")
    for g in names:
        fh.write("%s\t%s\t%.2f\t%s\t%s\n" % (g, group[g], comp[g],
                                            "\t".join(str(int(g in found[layer][x])) for x, layer in cols),
                                            "\t".join(str(int(g in trace[x])) for x in GENES)))
with open(OUT_HITS, "w") as fh:
    fh.write("genome\tgroup\tgene\tlayer\tstatus\tposition\truns_into_contig_end\tsequence_evalue\t"
             "sequence_score\tdomains\tbest_domain_evalue\tbest_domain_score\tmodel_from\tmodel_to\t"
             "model_length\tresidues\tcompeting_families\n")
    for g, k, x, layer, status, pos, at_end, h, evidence in sorted(rows, key=lambda r: r[:6]):
        d = best_domain(h)
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.2g\t%.1f\t%d\t%.2g\t%.1f\t%d\t%d\t%d\t%d-%d\t%s\n"
                 % (g, k, x, layer, status, pos, at_end, h["seq_evalue"], h["seq_score"], len(h["domains"]),
                    d["evalue"], d["score"], d["model_from"], d["model_to"], model_len[x],
                    d["seq_from"], d["seq_to"], evidence or "-"))
with open(OUT_SUM, "w") as fh:
    fh.write("part\titem\tvalue\n")
    for r in summary:
        fh.write("%s\t%s\t%s\n" % r)
with open(OUT_LISTS, "w") as fh:
    fh.write("genome\tgenus\tgroup\tK01937_kofamscan\tPF06418_pfam\n")
    for g in sorted(A | B, key=lambda g: (focal[g]["genus"], focal[g]["arm"], g)):
        fh.write("%s\t%s\t%s\t%d\t%d\n" % (g, focal[g]["genus"], focal[g]["arm"], g in A, g in B))
with open(OUT_PROV, "w") as fh:
    fh.write("item\tvalue\n")
    for k, v in prov + [("model " + g, a) for a, g in sorted(gene_of.items())]:
        fh.write("%s\t%s\n" % (k, v))
for p in (OUT, OUT_SUM, OUT_HITS, OUT_LISTS, OUT_PROV):
    print("wrote " + p)
tmp.cleanup()
# PYRG_THYX_CHECK_V3_20261228
