#!/usr/bin/env python3
# The genera of Table S7 are looked up in the Kraken2 database, and the meaning of "detected" in script 41 is checked.
# Output: results/bracken_database_check.tsv
"""Was a genus of Table S7 detectable at all, and was it listed with reads?

TWO QUESTIONS, both about script 41
  database   Is the NCBI genus in the published PlusPF index of 15 October 2025? A
             genus that is not in the database cannot receive reads.
  zero rows  Script 41 counts a sample when the genus NAME is in the Bracken file,
             whatever the value beside it. Is any genus listed with no reads?

THE DATABASE LIST. config/pluspf_20251015_genera.tsv holds every genus (rank G) of
  inspect.txt, published with the database at
  https://genome-idx.s3.amazonaws.com/kraken/pluspf_20251015/inspect.txt
  (md5 bfa0d192dfedee3ea78df2c981684d23). Every genus in the sample files is looked
  up in it by NCBI taxonomy ID, and the names must agree. If all do, the files are
  COMPATIBLE WITH THE PUBLISHED INDEX. That cannot prove which copy or version of
  the database was used: the observed genera are only a part of it.

SAMPLES, NOT ROWS. A genus counts once per sample, however often it is listed.

COUNTS ONLY. No test, no threshold, no change to Table S7 or to any other file.

Reads   the 44 genus files of script 41, its sample list, Table S7
Writes  results/bracken_database_check.tsv
One thread, under a minute.
"""
import csv
import os
import sys

BASE = os.environ.get("CH3_BASE", "/bigdata/stajichlab")          # changed only for tests
AG = os.path.join(BASE, "lshad003/ruminococcaceae-agent")
REPO = os.path.join(BASE, "lshad003/herptile-bacillota-project")
BRACK = os.path.join(BASE, "shared/projects/Herptile/Metagenome/Fecal/results_bracken")
MAGS = os.path.join(AG, "data/herptile_bacillota_A_HQ_manifest_with_source.tsv")
DB = "pluspf_20251015"
GENERA = os.path.join(REPO, "config/pluspf_20251015_genera.tsv")
S7 = os.path.join(REPO, "tables/TableS7_read_recovery_testability.tsv")
OUT = os.path.join(REPO, "results/bracken_database_check.tsv")
N_SAMPLES, N_GENERA = 44, 5551


def die(msg):
    print("\nSTOP: " + msg)
    sys.exit(1)


def read_tsv(path):
    if not os.path.isfile(path):
        die("missing input " + path)
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    print(__doc__)
    if os.path.exists(OUT):
        die("output exists, refusing to overwrite " + OUT)
    database = {r["taxonomy_id"]: r["name"] for r in read_tsv(GENERA)}
    if len(database) != N_GENERA:
        die("expected %d genera in the published index, got %d" % (N_GENERA, len(database)))
    table = [r for r in read_tsv(S7) if r["bucket"] != "not_testable"]
    wild = sorted({r["sample_id_full"].strip() for r in read_tsv(MAGS) if r["source"].strip().upper() == "WILD"})
    path = lambda s: os.path.join(BRACK, s, "%s.%s.bracken.G.tsv" % (s, DB))
    samples = [s for s in wild if os.path.exists(path(s))]
    print("SAMPLES  %d wild samples with a genus file, %d expected" % (len(samples), N_SAMPLES))
    if len(samples) != N_SAMPLES:
        die("these are not the samples of Table S7")

    # name -> sample -> [most reads, highest fraction, last fraction, the one script 41 keeps]
    seen, unknown, renamed, n_rows, zero_reads, zero_fraction, repeats = {}, {}, {}, 0, 0, 0, 0
    for s in samples:
        rows = read_tsv(path(s))
        need = ("name", "taxonomy_id", "new_est_reads", "fraction_total_reads")
        if not rows or any(c not in rows[0] for c in need):
            die("%s does not have the columns %s" % (path(s), ", ".join(need)))
        for r in rows:
            reads, fraction = float(r["new_est_reads"]), float(r["fraction_total_reads"])
            n_rows += 1
            zero_reads += reads <= 0
            zero_fraction += fraction <= 0
            taxid, name = r["taxonomy_id"].strip(), r["name"].strip()
            if taxid not in database:
                unknown[taxid] = name
            elif database[taxid] != name:
                renamed[taxid] = "%s, in the index %s" % (name, database[taxid])
            here = seen.setdefault(name, {})
            repeats += s in here
            old = here.get(s, (0.0, 0.0, 0.0))
            here[s] = (max(old[0], reads), max(old[1], fraction), fraction)
    print("DATABASE  genera in the sample files: %d, taxonomy ID not in the published index: %d, "
          "ID with another name: %d" % (len(seen), len(unknown), len(renamed)))
    for taxid, name in (sorted(unknown.items()) + sorted(renamed.items()))[:10]:
        print("  %s %s" % (taxid, name))
    print("  DATABASE %s" % ("NOT COMPATIBLE WITH PUBLISHED INDEX, so the column in_published_index may not apply"
                             if unknown or renamed else "COMPATIBLE WITH PUBLISHED INDEX"))
    print("  This does not prove which copy or version of the database was used.")
    everywhere = sum(len(v) == N_SAMPLES for v in seen.values())
    print("  genera of the published index listed in all %d samples: %d of %d" % (N_SAMPLES, everywhere, len(database)))
    print("ZERO ROWS  rows in all files: %d, with no reads: %d, with a fraction printed as zero: %d, "
          "repeats of a genus within a sample: %d" % (n_rows, zero_reads, zero_fraction, repeats))

    names, out = set(database.values()), []
    for r in table:
        hits = list(seen.get(r["best_ncbi_genus"], {}).values())
        with_reads = [x for x in hits if x[0] > 0]
        if len(hits) != int(r["n_wild_samples_detected"]):
            die("script 41 counted %s samples for %s, this script %d"
                % (r["n_wild_samples_detected"], r["gtdb_genus"], len(hits)))
        mean = sum(x[2] for x in hits) / N_SAMPLES
        if abs(mean - float(r["mean_fraction_wild"])) > 1e-7:
            die("the mean fraction of %s differs from Table S7" % r["gtdb_genus"])
        out.append((r["gtdb_genus"], r["best_ncbi_genus"], r["in_wild_catalog"], r["bucket"],
                    "yes" if r["best_ncbi_genus"] in names else "no", len(hits), len(with_reads),
                    sum(x[1] > 0 for x in hits), "%d" % min([x[0] for x in hits], default=0),
                    "yes" if bool(hits) != bool(with_reads) else "no"))
    print("\nTABLE S7 is reproduced for all %d comparable genera" % len(out))
    for w, label in (("yes", "in the wild catalog"), ("no", "from captive animals only")):
        for d in ("yes", "no"):
            x = [r for r in out if (r[2], r[4]) == (w, d)]
            print("  %-26s in the published index: %-3s  genera %2d, listed in a sample %2d, with reads %2d"
                  % (label, d, len(x), sum(r[5] > 0 for r in x), sum(r[6] > 0 for r in x)))
    print("  genera whose bucket changes when rows without reads are ignored: %d" % sum(r[9] == "yes" for r in out))
    print("  genera whose number of samples changes: %d" % sum(r[5] != r[6] for r in out))
    with open(OUT, "w") as fh:
        fh.write("gtdb_genus\tncbi_genus\tin_wild_catalog\tbucket_table_s7\tin_published_index\tn_samples_listed\t"
                 "n_samples_with_reads\tn_samples_fraction_above_zero\tlowest_reads_when_listed\tbucket_changes\n")
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")
    print("\nwrote " + OUT + "\nFINISHED")


if __name__ == "__main__":
    main()
# BRACKEN_DATABASE_CHECK_V2_20270102
