#!/usr/bin/env python3
# The comparisons of section 3.5 are repeated without the one lizard genome found in the amphibian group.
# Output: results/amphibian_only/, with before_after.tsv comparing every reported result with the original
"""Section 3.5 without the lizard genome.

WHY
  The amphibian group of Anaerotruncus and Paludihabitans (UBA866 in GTDB r220)
  was taken from catalog names, not from host records. A check of the host
  records found that 97 of its 98 genomes come from amphibians. One, UBA866
  UHM207.23041_R.bin.56, comes from a lizard (Plestiodon fasciatus).

WHAT THIS DOES
  Leaves that genome out (46 and 51 amphibian genomes instead of 46 and 52) and
  runs the committed scripts again. Each script is read from this repository,
  a short list of exact text changes is applied (CHANGES below), and it is run.
  Rules, gene sets, models, seeds and the way cutoffs are set are not changed.
  A change whose old text is not found the expected number of times stops the run.

  hosts     host records of the tree genomes (nothing is compared)
  tree      genus interleaving, script 49. Wild catalog genomes without an
            amphibian host record are left out in every genus
  matrix    orthologous group matrix, script 53, same 10% prevalence filter
  screens   happi for orthologous groups and CAZy families, scripts 56 and 63,
            each with the same two label permutations, then script 58
  tests     scripts 116, 117, 118 and 120
  after     scripts 115, 69, 85 and 59 (Figure 5)
  compare   before_after.tsv

RULES FIXED BEFORE THIS RUN
  1. The genomes' own host records must name exactly this one genome as not amphibian among
     the 98. Otherwise the script stops.
  2. Both genera must still have at least 5 host transitions, the criterion of
     Table S8. Leaving a genome out can only keep or lower that number. If a
     genus has fewer than 5, the script stops before any gene is compared.
  3. The CAZy screen is first repeated WITH the lizard genome. It must give the
     committed 22 families (12 and 10). Otherwise the software differs from the
     original run and the script stops.
  4. The gene sets of script 116 must equal the committed table. Scripts 116 and
     117 use the original 3,345 orthologous groups with one column removed.
  5. The new results replace the old ones in the text whatever they show. A
     verdict that changes is reported as changed.
  6. If one of the 21 wild Angelakisella genomes is not from an amphibian,
     script 115 is skipped, because section 3.6 then needs its own decision.

Original results are not touched. Intermediate files go to work/amphibian_only
in this repository, which git ignores. A step that has finished is not repeated,
so the same command can be given again if the time limit is reached.
Four cores, about one to two hours. Submits nothing.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import csv
import subprocess
import sys
import types
from collections import Counter

CLUSTER = "/bigdata/stajichlab/lshad003"
BASE = os.environ.get("CH3_BASE", CLUSTER)          # changed only by the unit tests
ROOT = os.path.join(BASE, "ruminococcaceae-agent")
REPO = os.path.join(BASE, "herptile-bacillota-project")
SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(REPO, "work/amphibian_only")
RES = os.path.join(REPO, "results/amphibian_only")
MATD = os.path.join(ROOT, "work/focal_genus_pangenome/matrices")
HOSTS = os.path.join(ROOT, "data/herptile_bacillota_A_HQ_manifest_with_source.tsv")
AMPHIBIANS = ("Frog", "Toad", "Salamander")          # animal_type, as in script 46
TMETA = os.path.join(ROOT, "work/rep_tree/figure_tree_metadata_genus.tsv")
R_HOME = "/opt/linux/rocky/8.x/x86_64/pkgs/R/4.5.2/bin"
R_LIBS = "/rhome/lshad003/R/x86_64-pc-linux-gnu-library/4.5"

DROP_ID = "UHM207.23041_R.bin.56"
DROP = "UBA866__amphibian__" + DROP_ID
GENERA = ("Anaerotruncus", "UBA866")
N_FOCAL = {("Anaerotruncus", "herptile"): 42, ("Anaerotruncus", "ehi_amphibian"): 4,
           ("UBA866", "herptile"): 40, ("UBA866", "ehi_amphibian"): 12}
MIN_TRANSITIONS = 5

CELLS = ('("UBA866", "amphibian"): 52', '("UBA866", "amphibian"): 51', 1)
NOT_AMPH = '(m["genome"] in open("%s/not_amphibian.txt").read().split())' % WORK


def results_of(*stems):
    """Send an output from results/ to results/amphibian_only/."""
    return [('"results/%s.tsv"' % s, '"results/amphibian_only/%s.tsv"' % s, 1) for s in stems]


# script -> list of (old text, new text, how often the old text must occur)
CHANGES = {
    "49_check_genus_interleaving.py": [
        ('"results/genus_interleaving.tsv")', '"%s/genus_interleaving.tsv")' % WORK, 1),
        ('if not m or not m["genus"] or m["arm"] == "outgroup":',
         'if not m or not m["genus"] or m["arm"] == "outgroup" or %s:' % NOT_AMPH, 1),
        ('if not m or m["arm"] == "outgroup":', 'if not m or m["arm"] == "outgroup" or %s:' % NOT_AMPH, 1)],
    "53_merge_clusters_by_og.py": [
        ('MATD = os.path.join(WORK, "matrices")', 'MATD = "%s"' % WORK, 1)],
    "56_run_happi_merged.R": [
        ('file.path(ROOT, "work/focal_genus_pangenome/matrices")', '"%s"' % WORK, 1)],
    "63_run_happi_cazy.R": [
        ('sprintf("results/happi_cazy_focal_perm%d.tsv", SEED)',
         'sprintf("../herptile-bacillota-project/work/amphibian_only/happi_cazy_focal_perm%d.tsv", SEED)', 1),
        ('"results/happi_cazy_focal.tsv")',
         '"../herptile-bacillota-project/work/amphibian_only/happi_cazy_focal.tsv")', 1),
        ('m <- m[m$set == "focal125" & m$arm %in% c("amphibian", "reference"), ]',
         'm <- m[m$set == "focal125" & m$arm %%in%% c("amphibian", "reference") & m$genome_id != "%s", ]'
         % DROP_ID, 1)],
    "58_genus_filter_merged.py": [
        ('MATD = os.path.join(WORK, "matrices")', 'MATD = "%s"' % WORK, 1)],
    "116_within_genus_relatedness.py": [
        CELLS,
        ('PRES = os.path.join(MATD, "presence_og_bacteria.tsv")',
         'PRES = "%s/presence_original_groups.tsv"' % WORK, 1),
        ('UNIT = os.path.join(MATD, "unit_metadata.tsv")', 'UNIT = "%s/unit_metadata.tsv"' % WORK, 1),
        # 89 of 98 amphibian genomes had pilC. Without one genome it is 88 or 89 of 97.
        ("if abs(a - 0.908) > 0.001 or", "if round(a * 97) not in (88, 89) or", 1)]
        + results_of("within_genus_relatedness", "within_genus_relatedness_provenance",
                     "within_genus_relatedness_sets", "within_genus_relatedness_scores"),
    "117_kdp_focal_check.py": [
        CELLS,
        ('PRES = os.path.join(WORK, "matrices/presence_og_bacteria.tsv")',
         'PRES = "%s/presence_original_groups.tsv"' % WORK, 1),
        ('UNIT = os.path.join(WORK, "matrices/unit_metadata.tsv")', 'UNIT = "%s/unit_metadata.tsv"' % WORK, 1),
        ("if abs(pa - R8[c][0]) > 0.001 or",
         "if round(R8[c][0] * 98) - round(pa * 97) not in (0, 1) or", 1)]
        + results_of("kdp_focal_check", "kdp_focal_check_summary", "kdp_focal_check_provenance"),
    "118_genome_size_within_genus.py": [
        CELLS,
        ('UNIT = os.path.join(WORK, "matrices/unit_metadata.tsv")', 'UNIT = "%s/unit_metadata.tsv"' % WORK, 1),
        ('if t["arm"] not in PREFIX or', 'if t["arm"] not in PREFIX or %s or' % NOT_AMPH.replace("m[", "t["), 1)]
        + results_of("genome_size_within_genus", "genome_size_within_genus_genomes",
                     "genome_size_within_genus_other_genera", "genome_size_within_genus_provenance"),
    "120_cdg_protein_counts.py": [
        CELLS,
        ('"results/within_genus_relatedness_scores.tsv"',
         '"results/amphibian_only/within_genus_relatedness_scores.tsv"', 1),
        ("EXPECT_PROTEINS = 2581", "EXPECT_PROTEINS = 2561", 1),
        ('"124 genomes. %d proteins." % EXPECT_PROTEINS', '"124 genomes. 2581 proteins."', 1),
        ("rows = read_tsv(COUNTS)", 'rows = [r for r in read_tsv(COUNTS) if r["genome"] != "%s"]' % DROP, 1)]
        + results_of("cdg_protein_counts", "cdg_protein_counts_genomes", "cdg_protein_counts_provenance"),
    "115_direction_agreement_r8_r15.py": [
        ('MATD = os.path.join(BASE, "work/focal_genus_pangenome/matrices")', 'MATD = "%s"' % WORK, 1),
        ('os.path.join(BASE, "results/direction_agreement_r8_r15.tsv")',
         '"%s/direction_agreement_r8_r15.tsv"' % RES, 1),
        ('os.path.join(BASE, "results/direction_agreement_r8_r15_summary.tsv")',
         '"%s/direction_agreement_r8_r15_summary.tsv"' % RES, 1),
        # the R8 counts are the ones expected to change; R15 must still match
        ("    ok = got == want\n", '    ok = got == want or lab.startswith("R8")\n', 1)],
    "69_annot_rate_by_arm.py": [
        ('os.path.join(BASE, "results/annot_rate_by_arm_v2.tsv")', '"%s/annot_rate_by_arm.tsv"' % RES, 1),
        ('m = [r for r in recs if r["set"] == "focal125" and',
         'm = [r for r in recs if r["genome_id"] != "%s" and r["set"] == "focal125" and' % DROP_ID, 1),
        ("if len(m) != 124:", "if len(m) != 123:", 1)],
    "85_make_step5_tables.py": [
        ('os.path.join(AG, "results/genus_interleaving.tsv")', '"%s/genus_interleaving.tsv"' % WORK, 1),
        ('os.path.join(AG, "results/happi_cazy_focal.tsv")', '"%s/happi_cazy_focal.tsv"' % WORK, 1),
        ('os.path.join(RP, "tables/TableS8_genus_interleaving.tsv")',
         '"%s/TableS8_genus_interleaving.tsv"' % RES, 1),
        ('os.path.join(RP, "tables/TableS9_cazy_significant_families.tsv")',
         '"%s/TableS9_cazy_significant_families.tsv"' % RES, 1)],
    "59_figure_gene_content.py": [
        ('os.path.join(BASE, "results", "genus_interleaving.tsv")', '"%s/genus_interleaving.tsv"' % WORK, 1),
        ('os.path.join(BASE, "work", "focal_genus_pangenome", "matrices",\n                     '
         '"happi_results_og_bacteria.tsv")', '"%s/happi_results_og_bacteria.tsv"' % WORK, 1),
        ('OUTD = os.path.join(BASE, "results", "figures")', 'OUTD = "%s"' % RES, 1),
        ('if r and len(r) >= 2]', 'if r and len(r) >= 2 and "%s" not in r[0]]' % DROP_ID, 1),
        ('for r in qr if qi < len(r))', 'for r in qr if qi < len(r) and "%s" not in r[qi])' % DROP_ID, 1),
        ('"C   pyrG absence is arm-structured;\\n"\n              "NDK misses are not"',
         '"C   pyrG detection differs between groups"', 1)],
}


def die(msg):
    print("\nSTOP: " + msg)
    sys.exit(1)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def changed_source(name, skip=()):
    """The committed script with its changes applied. Stops if one does not fit."""
    with open(os.path.join(SCRIPTS, name)) as fh:
        text = fh.read()
    for old, new, times in CHANGES[name]:
        if old in skip:
            continue
        if text.count(old) != times:
            die("%s: expected %d time(s), found %d: %s" % (name, times, text.count(old), old))
        text = text.replace(old, new)
    return text.replace(CLUSTER, BASE)


def run_part(name):
    """Runs one changed Python script as the main program of this process."""
    module = types.ModuleType("__main__")
    run_part.keep = sys.modules["__main__"]          # or Python may clear this script
    module.__file__ = os.path.abspath(__file__)      # provenance then records this script
    sys.modules["__main__"] = module
    exec(compile(changed_source(name), name + " (changed by script 121)", "exec"), module.__dict__)


# ---------------------------------------------------------------- steps
def done(step):
    return os.path.exists(os.path.join(WORK, step + ".done"))


def mark(step):
    open(os.path.join(WORK, step + ".done"), "w").close()


def script(name):
    step = name.split("_")[0]
    if done(step):
        print("\n##### script %s was finished earlier" % step)
        return
    print("\n##### SCRIPT %s, with these changes" % name)
    for old, new, _ in CHANGES[name]:
        print("  - %s\n  + %s" % (" ".join(old.split()), " ".join(new.split())))
    sys.stdout.flush()
    if subprocess.run([sys.executable, os.path.abspath(__file__), "--part", name]).returncode:
        die("script %s did not finish, see above" % name)
    mark(step)


def own_host(rows, manifest):
    """Adds each genome's own animal type and host species. The tree table holds
    the hosts of the whole species-level group, which is not the same thing."""
    kind = {}
    for r in manifest:
        name = r["bin_id"].strip()
        for ext in (".fasta", ".fna", ".fa"):
            name = name[:-len(ext)] if name.endswith(ext) else name
        kind.setdefault(name, set()).add((r["animal_type"].strip(), r["host_taxon"].strip()))
    for r in rows:
        if r["arm"] == "ehi_amphibian":
            r["animal"], r["species"] = "Newt (EHI)", r["host_detail"]
        elif r["arm"] == "herptile":
            found = kind.get(r["genome"], set())
            r["animal"], r["species"] = found.pop() if len(found) == 1 else ("no single record", "")
            r["animal"] = r["animal"] or "blank"
        else:
            continue
        r["amphibian"] = r["animal"] in AMPHIBIANS + ("Newt (EHI)",)


def check_hosts(rows):
    """Returns the wild genomes, of any genus, that are not from an amphibian."""
    wild = [r for r in rows if r["arm"] in ("herptile", "ehi_amphibian")]
    if dict(Counter((r["genus"], r["arm"]) for r in wild if r["genus"] in GENERA)) != N_FOCAL:
        die("the 98 focal genomes are not the ones expected")
    other = [r for r in wild if not r["amphibian"]]
    found = [r["genome"] for r in other if r["genus"] in GENERA]
    print("  focal genomes not recorded as amphibian: %s" % (", ".join(found) or "none"))
    if found != [DROP_ID]:
        die("rule 1, expected exactly %s" % DROP_ID)
    return other


def hosts():
    print("\n##### HOST RECORDS, the genome's own host")
    rows = read_tsv(TMETA)
    own_host(rows, read_tsv(HOSTS))
    other = check_hosts(rows)
    print("  all wild catalog genomes in the tree not recorded as amphibian: %d" % len(other))
    for r in other:
        print("    %-26s %-18s %-10s %s" % (r["genome"], r["genus"] or "unassigned", r["animal"], r["species"]))
    with open(os.path.join(WORK, "not_amphibian.txt"), "w") as fh:
        fh.write("".join(r["genome"] + "\n" for r in other))
    ang = [r for r in rows if r["genus"] == "Angelakisella" and r["arm"] == "herptile"]
    print("  Angelakisella, wild catalog, %d genomes (21 expected)" % len(ang))
    for (c, d), k in sorted(Counter((r["animal"], r["species"]) for r in ang).items()):
        print("    %3d  %-10s %s" % (k, c, d))
    with open(os.path.join(RES, "host_check.tsv"), "w") as fh:
        fh.write("genome\tgenus\tcatalog\tanimal_type\thost_species\tspecies_group_hosts\n")
        for r in rows:
            if "animal" in r and (r["genus"] in GENERA + ("Angelakisella",) or r in other):
                fh.write("\t".join([r["genome"], r["genus"], r["arm"], r["animal"], r["species"],
                                    r["host_category"]]) + "\n")
    return len(ang) == 21 and all(r["amphibian"] for r in ang)


def check_transitions(rows):
    got = {r["genus"]: int(r["obs_changes"]) for r in rows if r["genus"] in GENERA}
    print("\n  host transitions: " + ", ".join("%s %s" % (g, got.get(g, "not tested")) for g in GENERA))
    low = [g for g in GENERA if got.get(g, 0) < MIN_TRANSITIONS]
    if low:
        die("rule 2, fewer than %d host transitions in %s. No gene was compared." % (MIN_TRANSITIONS, ", ".join(low)))


def reduced_inputs():
    """Unit table without the genome, and the original matrix without its column."""
    with open(os.path.join(MATD, "unit_metadata.tsv")) as fh:
        lines = fh.readlines()
    col = lines[0].rstrip("\n").split("\t").index("genome")
    keep = [x for x in lines if x.rstrip("\n").split("\t")[col] != DROP]
    if len(lines) - len(keep) != 1:
        die("the genome is not listed exactly once in unit_metadata.tsv")
    with open(os.path.join(WORK, "unit_metadata.tsv"), "w") as fh:
        fh.writelines(keep)
    with open(os.path.join(MATD, "presence_og_bacteria.tsv")) as fh, \
            open(os.path.join(WORK, "presence_original_groups.tsv"), "w") as out:
        head = fh.readline().rstrip("\n").split("\t")
        if head.count(DROP) != 1:
            die("the genome is not a column of the presence matrix")
        k = head.index(DROP)
        out.write("\t".join(head[:k] + head[k + 1:]) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out.write("\t".join(f[:k] + f[k + 1:]) + "\n")


def screens():
    """Rule 3 first, then the real fits and their permutations, at most 4 at once."""
    env = dict(os.environ, R_LIBS_USER=R_LIBS, PATH=R_HOME + ":/usr/bin:/bin", CLUSTERING="og_bacteria")
    cazy, og = "63_run_happi_cazy.R", "56_run_happi_merged.R"
    keep_lizard = CHANGES[cazy][-1][0]
    again = changed_source(cazy, skip=(keep_lizard,)).replace(
        "work/amphibian_only/happi_cazy_focal.tsv", "work/amphibian_only/cazy_with_lizard.tsv")
    for name, text in ((cazy, changed_source(cazy)), (og, changed_source(og)), ("again", again)):
        with open(os.path.join(WORK, name + ".txt"), "w") as fh:
            fh.write(text)

    def start(step, name, perm, seed):
        left = os.path.join(WORK, "cazy_with_lizard.tsv" if step == "cazy_with_lizard" else "%s%s.tsv" % (
            "happi_cazy_focal" if name == cazy else "happi_results_og_bacteria", "_perm%d" % seed if perm else ""))
        if os.path.exists(left):            # from a run that was cut off before it was marked finished
            os.remove(left)
        log = open(os.path.join(WORK, step + ".log"), "w")
        return step, subprocess.Popen([os.path.join(R_HOME, "Rscript"), os.path.join(WORK, name + ".txt")],
                                      env=dict(env, PERMUTE=str(perm), PERM_SEED=str(seed)),
                                      stdout=log, stderr=subprocess.STDOUT)

    def finish(jobs):
        for step, job in jobs:
            job.wait()
        for step, job in jobs:
            if job.returncode:
                die("%s failed, see work/amphibian_only/%s.log" % (step, step))
            mark(step)

    print("\n##### SCREENS, happi, output of each fit in work/amphibian_only/*.log")
    sys.stdout.flush()
    if not done("cazy_with_lizard"):
        finish([start("cazy_with_lizard", "again", 0, 0)])
    got = significant(os.path.join(WORK, "cazy_with_lizard.tsv"))
    print("  CAZy screen repeated with the lizard genome: %d of %d families differ (%d and %d)" % got)
    if got != (22, 196, 12, 10):
        die("rule 3, the committed CAZy screen is not reproduced")
    for name, stem in ((cazy, "cazy"), (og, "og")):
        finish([start(s, name, perm, seed) for s, perm, seed in (
            (stem + "_real", 0, 0), (stem + "_perm101", 1, 101), (stem + "_perm202", 1, 202)) if not done(s)])
    for f in ("happi_cazy_focal", "happi_results_og_bacteria"):
        for t in ("", "_perm101", "_perm202"):
            print("  %-34s %4d of %4d differ (%d higher, %d lower)"
                  % ((f + t,) + significant(os.path.join(WORK, f + t + ".tsv"))))


def significant(path):
    """Rows with q < 0.05, rows tested, higher and lower in amphibian."""
    rows = read_tsv(path)
    diff = [float(r["diff"]) for r in rows if r["q"] not in ("", "NA") and float(r["q"]) < 0.05]
    return len(diff), len(rows), sum(d > 0 for d in diff), sum(d < 0 for d in diff)


# -------------------------------------------------------------- compare
def interval(diff, se, df):
    """95% interval of a difference, as in scripts 118 and 120."""
    from scipy import stats
    half = stats.t.ppf(0.975, int(df)) * float(se)
    return "%.4f (%.4f to %.4f)" % (float(diff), float(diff) - half, float(diff) + half)


def with_interval(name, rows, dropped):
    """Adds the interval that scripts 116 and 117 did not write. dropped: 1
    for the new results, which have one UBA866 genome less."""
    size = {"only_Anaerotruncus": 62 - 3, "only_UBA866": 62 - 3 - dropped, "main+log10_N50": 124 - 5 - dropped}
    for r in rows:
        if name == "within_genus_relatedness.tsv":
            r["difference_95"] = "NA" if r["se"] == "NA" else interval(r["host_diff"], r["se"], r["df"])
        elif name == "kdp_focal_check_summary.tsv" and r["value"].startswith("diff="):
            v = dict(x.split("=") for x in r["value"].split(";"))
            r["value"] = "%s, p %s, lambda %s" % (interval(v["diff"], v["se"], size.get(r["item"], 124 - 4 - dropped)),
                                                  v["p"], v["lambda"])
    return rows


def compare(with_115):
    old_dir, out = os.path.join(REPO, "results"), []

    def add(section, item, old, new):
        out.append((section, item, str(old), str(new), "" if str(old) == str(new) else "changed"))

    def both(name):
        return [with_interval(name, read_tsv(os.path.join(d, name)), k) for k, d in enumerate((old_dir, RES))]

    def table(section, name, keys, cols):
        a, b = ({tuple(r[k] for k in keys): r for r in t} for t in both(name))
        for k in list(a) + [k for k in b if k not in a]:
            for c in cols:
                x, y = a.get(k, {}).get(c, "-"), b.get(k, {}).get(c, "-")
                if x or y:
                    add(section, " | ".join(k + (c,)), x, y)

    s8 = {r["genus"]: r for r in read_tsv(os.path.join(REPO, "tables/TableS8_genus_interleaving.tsv"))}
    n8 = {r["genus"]: r for r in read_tsv(os.path.join(RES, "TableS8_genus_interleaving.tsv"))}
    for g in s8:
        for c in ("n_amphibian", "observed_transitions"):
            add("Table S8", g + " | " + c, s8[g][c], n8.get(g, {}).get(c, "-"))
    for label, old, new in (
            ("orthologous groups", os.path.join(MATD, "happi_results_og_bacteria.tsv"), "happi_results_og_bacteria.tsv"),
            ("CAZy families", os.path.join(ROOT, "results/happi_cazy_focal.tsv"), "happi_cazy_focal.tsv")):
        for item, x, y in zip(("differ", "tested", "higher in amphibian", "higher in reference"),
                              significant(old), significant(os.path.join(WORK, new))):
            add("screen, " + label, item, x, y)
    rows = [sum(1 for _ in open(p)) - 1 for p in (os.path.join(MATD, "presence_og_bacteria.tsv"),
                                                 os.path.join(WORK, "presence_og_bacteria.tsv"))]
    add("screen, orthologous groups", "constructed", *rows)
    table("116 gene sets", "within_genus_relatedness.tsv", ("set", "model"), ("difference_95", "p", "cutoff", "verdict"))
    table("117 Kdp", "kdp_focal_check_summary.tsv", ("part", "item"), ("value",))
    table("118 genome size", "genome_size_within_genus.tsv", ("model",),
          ("diff_percent", "ci_low_percent", "ci_high_percent", "p", "mde80_percent", "verdict"))
    table("120 GGDEF/EAL proteins", "cdg_protein_counts.tsv", ("question", "filter", "model"),
          ("ratio", "ratio_low", "ratio_high", "p", "cutoff", "verdict"))
    if with_115:
        table("115 direction agreement", "direction_agreement_r8_r15_summary.tsv", ("stratum",), ("n", "agree"))
    pyrg = [r for r in read_tsv(os.path.join(old_dir, "pyrg_thyx_check_lists.tsv")) if r["K01937_kofamscan"] == "1"]
    for g, a, b in ((GENERA[0], 46, 46), (GENERA[1], 52, 51)):
        ids = [r["genome"] for r in pyrg if (r["genus"], r["group"]) == (g, "amphibian")]
        add("pyrG", g + " | amphibian genomes", "%d/%d" % (len(ids), a),
            "%d/%d" % (len([x for x in ids if x != DROP_ID]), b))
    with open(os.path.join(RES, "before_after.tsv"), "w") as fh:
        fh.write("section\titem\twith_lizard\twithout_lizard\tchanged\n")
        for r in out:
            fh.write("\t".join(r) + "\n")
    print("\n##### BEFORE AND AFTER, main rows. All rows are in results/amphibian_only/before_after.tsv")
    for r in out:
        if (r[1].endswith("verdict") or r[0] in ("Table S8", "pyrG") or r[0].startswith("screen")
                or "genus+host+completeness" in r[1] or "lambda 1" in r[1] or r[1].startswith("relatedness") or r[1].startswith(("verdict", "CONTROL"))):
            print("  %-26s %-58s %s -> %s" % (r[0], r[1], r[2], r[3]))
    flips = [r for r in out if (r[1].endswith("verdict") or r[1].startswith("verdict")) and r[4]]
    print("\nVERDICTS THAT CHANGED: %d" % len(flips))
    for r in flips:
        print("  %s, %s: %s -> %s" % r[:4])


def git(*args):
    r = subprocess.run(("git", "-C", REPO) + args, stdout=subprocess.PIPE, universal_newlines=True)
    return r.stdout.strip() if r.returncode == 0 else None


def main():
    print(__doc__)
    for p in (TMETA, HOSTS):
        if not os.path.isfile(p):
            die("missing input " + p)
    used = ["scripts/" + name for name in list(CHANGES) + [os.path.basename(__file__)]]
    if git("status", "--porcelain", "--", *used) != "":
        die("a script used here differs from its committed version")
    print("COMMIT %s" % git("rev-parse", "HEAD"))
    for name in CHANGES:                       # every change must fit before anything runs
        changed_source(name)
    print("ALL CHANGES FIT")
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(RES, exist_ok=True)
    angelakisella_ok = hosts()
    script("49_check_genus_interleaving.py")
    check_transitions(read_tsv(os.path.join(WORK, "genus_interleaving.tsv")))
    if not done("inputs"):
        reduced_inputs()
        mark("inputs")
    script("53_merge_clusters_by_og.py")
    screens()
    script("58_genus_filter_merged.py")
    for name in ("116_within_genus_relatedness.py", "117_kdp_focal_check.py", "118_genome_size_within_genus.py",
                 "120_cdg_protein_counts.py"):
        script(name)
    if angelakisella_ok:
        script("115_direction_agreement_r8_r15.py")
    else:
        print("\nRULE 6  script 115 SKIPPED, a wild Angelakisella genome is not recorded as amphibian")
    script("69_annot_rate_by_arm.py")
    script("85_make_step5_tables.py")
    compare(angelakisella_ok)
    script("59_figure_gene_content.py")        # last, so a drawing problem cannot hide a result
    print("\nFINISHED")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--part"]:
        run_part(sys.argv[2])
    else:
        main()
# AMPHIBIAN_ONLY_RERUN_V1_20261228
