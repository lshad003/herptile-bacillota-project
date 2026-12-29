#!/usr/bin/env python3
# Unit tests for script 123, on made-up values only. Run: python3 -B scripts/test_123_one_genome_per_animal.py
import contextlib
import importlib.util
import io
import os
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s123", os.path.join(HERE, "123_one_genome_per_animal.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
import numpy as np


def quiet(f, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*args)


def units():
    rows = [("Anaerotruncus", "amphibian", "UHM1.1_R.bin.1"), ("Anaerotruncus", "amphibian", "UHM1.2_R.bin.4"),
            ("Anaerotruncus", "amphibian", "UHM10.1_R.bin.1"), ("Anaerotruncus", "amphibian", "EHM000001"),
            ("Anaerotruncus", "reference", "GCF_1.1"), ("UBA866", "amphibian", "UHM1.1_R.bin.9"),
            ("UBA866", "amphibian", "EHM000002"), ("UBA866", "reference", "GCF_2.1")]
    return [dict(genome="__".join(r), genus=r[0], group=r[1]) for r in rows]


class Animals(unittest.TestCase):
    def setUp(self):
        self.u = units()
        self.names = [x["genome"] for x in self.u if x["group"] == "amphibian"]

    def test_animal_is_text_before_first_period(self):
        a = m.assign_animals(self.names, {"EHM000001": "S1", "EHM000002": "S1"})
        self.assertEqual([a[n] for n in self.names], ["UHM1", "UHM1", "UHM10", "EHI:S1", "UHM1", "EHI:S1"])

    def test_only_the_unknown_newt_is_left_out(self):
        a = m.assign_animals(self.names, {"EHM000001": "S1"})
        self.assertEqual([a[n] for n in self.names], ["UHM1", "UHM1", "UHM10", "EHI:S1", "UHM1", None])

    def test_unknown_newts_are_left_out(self):
        a = m.assign_animals(self.names, None)
        self.assertEqual(m.groups_of(self.u, a), [[0, 1], [5], [2]])

    def test_draw_has_one_genome_per_animal_and_all_references(self):
        a = m.assign_animals(self.names, None)
        groups, rng, seen = m.groups_of(self.u, a), np.random.default_rng(1), set()
        for _ in range(40):
            d = list(m.draw_animals(groups, [4, 7], rng))
            self.assertEqual(d, sorted(d))
            self.assertEqual(len(d), 5)
            self.assertEqual(sum(i in d for i in (0, 1)), 1)
            self.assertTrue({2, 4, 5, 7} <= set(d))
            seen |= set(d)
        self.assertTrue({0, 1} <= seen)

    def test_across_genera_and_same_size(self):
        a = m.assign_animals(self.names, None)
        self.assertEqual(m.groups_of(self.u, a, across=True), [[0, 1, 5], [2]])
        d = m.draw_size(m.groups_of(self.u, a), self.u, [4, 7], np.random.default_rng(1))
        self.assertEqual((len(set(d)), sum(i in (0, 1, 2) for i in d)), (5, 2))


class ReviewedMapping(unittest.TestCase):
    want = {"EHM1", "EHM2", "EHM3"}
    species = dict(EHM1="Newt a", EHM2="Newt a", EHM3="Newt b")

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        saved = m.EHI_MAP, m.s120.git
        self.addCleanup(lambda: (setattr(m, "EHI_MAP", saved[0]), setattr(m.s120, "git", saved[1])))
        m.EHI_MAP = os.path.join(self.tmp.name, "ehi_animals.tsv")
        m.s120.git = lambda *a: m.EHI_MAP if a[0] == "ls-files" else ""       # committed and unchanged

    def read(self, *animals, source="table x", genomes=("EHM1", "EHM2", "EHM3"), together=()):
        with open(m.EHI_MAP, "w") as fh:
            fh.write("genome\tanimal\tsource\n" + "".join(
                "%s\t%s\t%s\n" % (g, a, source) for g, a in zip(genomes, animals)))
        return quiet(m.read_map, self.want, self.species, together)

    def refused(self, *args, **kw):
        with self.assertRaises(SystemExit):
            self.read(*args, **kw)

    def test_no_file_means_left_out(self):
        self.assertIsNone(m.read_map(self.want, self.species, ()))

    def test_good_mapping(self):
        self.assertEqual(self.read("EHI00012", "EHI00012", "EHI00044"),
                         dict(EHM1="EHI00012", EHM2="EHI00012", EHM3="EHI00044"))

    def test_not_known_is_left_out(self):
        self.assertEqual(self.read("A7", "B2", "not_known"), dict(EHM1="A7", EHM2="B2"))

    def test_unknown_for_every_genome_is_refused(self):
        self.refused("unknown", "unknown", "unknown")

    def test_placeholders_are_refused(self):
        for x in ("", " ", "-", ".", "?", "0", "NA", "n/a", "NaN", "None", "null", "Unknown", "unknown_1", "UNK", "missing",
                  "missing: not collected", "not applicable", "not collected", "Not provided", "unspecified", "TBD",
                  "sample_unknown", "no sample"):
            self.assertIsNotNone(m.problem(dict(EHM1="A7", EHM2="B2", EHM3=x), self.want, self.species, ()), x)
            self.refused("A7", "B2", x)

    def test_real_looking_ids_are_not_placeholders(self):
        for x in ("EHI00012", "SAMEA1234", "12", "N1", "Nat3", "C10", "LH-04", "nullarbor7"):
            self.assertIsNone(m.PLACEHOLDER.fullmatch(x), x)

    def test_ambiguous_mappings_are_refused(self):
        self.refused("A7", "B2", "B2")                                       # one animal, two host species
        self.refused("A7", "B2", "C1", together=[{"EHM1", "EHM2"}])         # one assembly, two animals
        self.refused("EHM1", "EHM2", "EHM3")
        self.refused("Newt a", "Newt a", "Newt b")
        self.refused("A7", "B2")                                             # a genome is missing
        self.refused("A7", "B2", "C1", source="")
        self.refused("A7", "B2", "C1", "C2", genomes=("EHM1", "EHM2", "EHM3", "EHM3"))

    def test_uncommitted_file_is_refused(self):
        m.s120.git = lambda *a: ""
        self.refused("A7", "B2", "C1")

    def test_same_assembly(self):
        rows = [dict(genome="g__amphibian__EHM1", loci="EHA7_bin.1^_4:kdpA_1"),
                dict(genome="g__amphibian__EHM2", loci="EHA7_bin.2^_4:kdpA_1"),
                dict(genome="g__amphibian__EHM3", loci="-")]
        self.assertEqual(m.same_assembly(rows), [{"EHM1", "EHM2"}])


class Listing(unittest.TestCase):
    def test_lookup_by_genome_or_assembly(self):
        assembly = dict(EHM1="EHA7", EHM2="EHA7", EHM3="EHA8")
        self.assertEqual(m.codes(["EHM1", "EHA8"], assembly), {"EHM1"})      # the genome code comes first
        self.assertEqual(m.codes(["EHA7", "x"], assembly), {"EHM1", "EHM2"})
        self.assertEqual(m.codes(["EHM11", "EHA7"], assembly), set())
        self.assertEqual(m.codes(["EHM1 EHM3"], assembly), set())

    def test_listing_shows_problems_and_returns_nothing(self):
        with tempfile.TemporaryDirectory() as top:
            os.makedirs(top + "/other/scripts")
            with open(top + "/other/scripts/" + m.RECOUNT, "w") as fh:
                fh.write("animal = row['sample_id']\n")
            with open(top + "/other/catalog.csv", "w") as fh:
                fh.write("genome,sample_id,individual\nEHM1,unknown,A7\nEHM2,unknown,B2\nEHM3,unknown,C1\n")
            saved = m.s120.BASE, m.CH3, m.EHI_LIST
            m.s120.BASE, m.CH3, m.EHI_LIST = top, top + "/none", top + "/none.tsv"
            out = io.StringIO()
            try:
                with contextlib.redirect_stdout(out):
                    got = m.listing({"EHM1", "EHM2", "EHM3"}, ReviewedMapping.species, ())
            finally:
                m.s120.BASE, m.CH3, m.EHI_LIST = saved
            self.assertIsNone(got)
            self.assertIn("placeholder instead of an ID: 'unknown'", out.getvalue())
            self.assertIn("MEANING must be confirmed", out.getvalue())
            self.assertIn("animal = row", out.getvalue())


class Verdict(unittest.TestCase):
    def test_passes(self):
        self.assertTrue(m.passes((1, 0.001), (1, 1), 0.01))
        for main, genera in (((1, 0.02), (1, 1)), ((-1, 0.001), (1, 1)), ((1, 0.001), (1, -1))):
            self.assertFalse(m.passes(main, genera, 0.01))

    def test_text(self):
        v = m.verdict
        self.assertEqual(v([True, True], [1, 0.9], [], 0.1, [False]), "HOLDS WITH ONE GENOME PER ANIMAL")
        self.assertIn("VARIES", v([True], [0.89], [], 1, [True]))
        self.assertTrue(v([True, False], [1, 0], [], 1, [True, True]).startswith("NOT SUPPORTED"))
        self.assertNotIn(";", v([False], [0], [], 0.8, [True]))
        self.assertIn("LOW POWER", v([False], [0], [], 0.79, [True]))
        self.assertIn("SMALLER SAMPLE", v([False], [0], [], 1, [False]))
        self.assertIn("FEW HOST CHANGES in UBA866", v([True], [1], ["UBA866"], 1, [True]))


class Models(unittest.TestCase):
    def test_grid_is_the_one_of_script_120(self):
        self.assertIs(m.GRID, m.s120.LAMBDAS)
        self.assertEqual(len(m.GRID), 51)

    def test_draw_fit_equals_direct_fit(self):
        r = np.random.default_rng(3)
        root = r.standard_normal((40, 60))
        C = root @ root.T
        host, comp, g2 = np.r_[np.ones(25), np.zeros(15)], r.standard_normal(40), np.arange(40) % 2.0
        m.G.update(C=C / np.mean(np.diag(C)), host=host, comp=comp, n50=comp, genus2=g2)
        ix = r.permutation(40)[:30]
        chol = np.linalg.cholesky(m.G["C"])
        X = np.c_[np.ones(30), g2[ix], host[ix], comp[ix]]
        # unrelated, related and mixed traits, each with a host difference
        Y = np.c_[r.standard_normal((40, 20)), chol @ r.standard_normal((40, 20)),
                  r.standard_normal((40, 20)) + chol @ r.standard_normal((40, 20))] + host[:, None]
        want = m.GLS(X, m.G["C"][np.ix_(ix, ix)], m.GRID).fit(Y[ix], 2)
        self.assertGreater(len(set(want[3])), 3)             # several lambda values are chosen
        b, p = m.over_draws(m.models([ix], "main"), np.c_[Y, np.ones(40)])
        np.testing.assert_allclose(b[0, :60], want[0], rtol=1e-4)
        np.testing.assert_allclose(p[0, :60], want[2], rtol=1e-4)
        self.assertEqual((b[0, 60], p[0, 60]), (0, 1))       # no variation is no evidence
        b, p = m.over_draws(m.models([ix], "lambda1"), Y)
        want = m.GLS(X, m.G["C"][np.ix_(ix, ix)], np.array([1.0])).fit(Y[ix], 2)
        np.testing.assert_allclose(p[0], want[2], rtol=1e-4)


if __name__ == "__main__":
    unittest.main()
