#!/usr/bin/env python3
# Unit tests for script 121. They need no project data.
"""Run with: python scripts/test_121_amphibian_only_rerun.py"""
import contextlib
import importlib.util
import io
import os
import shutil
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp()
os.environ["CH3_BASE"] = TMP
spec = importlib.util.spec_from_file_location("s121", os.path.join(HERE, "121_amphibian_only_rerun.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
for folder in (m.WORK, m.RES, m.MATD):
    os.makedirs(folder)


def tearDownModule():
    shutil.rmtree(TMP)


def quiet(f, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*args)


def focal_rows():
    rows = []
    for (g, arm), k in m.N_FOCAL.items():
        rows += [dict(genome="%s_%s_%d" % (g, arm, i), genus=g, arm=arm, amphibian=True)
                 for i in range(k)]
    lizard = next(r for r in rows if (r["genus"], r["arm"]) == ("UBA866", "herptile"))
    lizard.update(genome=m.DROP_ID, amphibian=False)
    return rows


class Changes(unittest.TestCase):
    def test_every_change_fits_and_compiles(self):
        for name in m.CHANGES:
            text = m.changed_source(name)
            if name.endswith(".py"):
                compile(text, name, "exec")
            self.assertNotIn(m.CLUSTER, text)

    def test_a_change_that_does_not_fit_stops(self):
        saved = m.CHANGES["58_genus_filter_merged.py"]
        m.CHANGES["58_genus_filter_merged.py"] = [("text that is not there", "x", 1)]
        try:
            with self.assertRaises(SystemExit):
                quiet(m.changed_source, "58_genus_filter_merged.py")
        finally:
            m.CHANGES["58_genus_filter_merged.py"] = saved

    def test_rules_and_constants_are_untouched(self):
        for name in m.CHANGES:
            if name[:3] not in ("116", "117", "118", "120"):
                continue
            with open(os.path.join(HERE, name)) as fh:
                old = fh.read()
            new = m.changed_source(name)
            for text in (old, new):
                self.assertIn("RULES = ", text)
            cut = lambda t: t[t.index('RULES = """'):t.index("def die")]
            self.assertEqual(cut(old), cut(new))
            for key in ("ALPHA = ", "CALIBRATE = ", "SEED = ", "LAMBDAS = "):
                pick = lambda t: [x for x in t.split("\n") if x.startswith(key)]
                self.assertEqual(pick(old), pick(new))

    def test_every_output_goes_to_the_new_folder(self):
        for name in ("116_within_genus_relatedness.py", "117_kdp_focal_check.py",
                     "118_genome_size_within_genus.py", "120_cdg_protein_counts.py"):
            for line in m.changed_source(name).split("\n"):
                if line.startswith("OUT") and "OUT_CUR" not in line:
                    self.assertIn("results/amphibian_only/", line)


class Rules(unittest.TestCase):
    def test_rule_1(self):
        rows = focal_rows()
        self.assertEqual([r["genome"] for r in quiet(m.check_hosts, rows)], [m.DROP_ID])
        rows[0]["amphibian"] = False                # a second one
        self.assertRaises(SystemExit, quiet, m.check_hosts, rows)
        rows[0]["amphibian"] = True
        self.assertRaises(SystemExit, quiet, m.check_hosts, rows[1:])

    def test_own_host_is_used(self):
        # species-level group mixed, the genome itself from a frog; and the reverse; a blank; two records
        rows = [dict(genome=g, arm="herptile", host_category=c, host_detail="") for g, c in
                (("a", "mixed"), ("b", "amphibian"), ("c", "amphibian"), ("d", "amphibian"), ("e", "amphibian"))]
        rows.append(dict(genome="n", arm="ehi_amphibian", host_category="amphibian", host_detail="newt"))
        m.own_host(rows, [dict(bin_id=g, animal_type=k, host_taxon="s") for g, k in
                          (("a", "Frog"), ("b", "Lizard"), ("c", ""), ("d", "Toad"), ("d", "Snake"))])
        self.assertEqual([r["amphibian"] for r in rows], [True, False, False, False, False, True])

    def test_rule_2(self):
        ok = [dict(genus="Anaerotruncus", obs_changes="7"), dict(genus="UBA866", obs_changes="5")]
        quiet(m.check_transitions, ok)
        ok[1]["obs_changes"] = "4"
        self.assertRaises(SystemExit, quiet, m.check_transitions, ok)
        self.assertRaises(SystemExit, quiet, m.check_transitions, ok[:1])


class Inputs(unittest.TestCase):
    def test_reduced_inputs(self):
        with open(os.path.join(m.MATD, "unit_metadata.tsv"), "w") as fh:
            fh.write("genome\tgroup\na\tamphibian\n%s\tamphibian\nb\treference\n" % m.DROP)
        with open(os.path.join(m.MATD, "presence_og_bacteria.tsv"), "w") as fh:
            fh.write("cluster\ta\t%s\tb\nCOG1\t1\t0\t1\nCOG2\t0\t1\t0\n" % m.DROP)
        m.reduced_inputs()
        with open(os.path.join(m.WORK, "unit_metadata.tsv")) as fh:
            self.assertEqual(fh.read(), "genome\tgroup\na\tamphibian\nb\treference\n")
        with open(os.path.join(m.WORK, "presence_original_groups.tsv")) as fh:
            self.assertEqual(fh.read(), "cluster\ta\tb\nCOG1\t1\t1\nCOG2\t0\t0\n")

    def test_significant(self):
        path = os.path.join(TMP, "x.tsv")
        with open(path, "w") as fh:
            fh.write("og\tdiff\tq\na\t0.2\t0.01\nb\t-0.2\t0.04\nc\t0.3\t0.05\nd\t0.1\tNA\n")
        self.assertEqual(m.significant(path), (2, 4, 1, 1))


if __name__ == "__main__":
    unittest.main()
