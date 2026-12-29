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


class Samples(unittest.TestCase):
    want = {"EHM000001", "EHM000002", "EHM000003"}

    def table(self, text):
        fh = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
        self.addCleanup(os.remove, fh.name)
        with fh:
            fh.write(text)
        return fh.name

    def rows(self, head, *samples, sep="\t"):
        return self.table("\n".join([sep.join(("genome_id", head))] + [
            sep.join(("EHM00000%d" % (i + 1), s)) for i, s in enumerate(samples)]) + "\n")

    def test_found(self):
        for sep in "\t,":
            p = self.rows("sample_id", "A", "A", "B", sep=sep)
            self.assertEqual(m.samples_in(p, self.want)[0][1], dict(EHM000001="A", EHM000002="A", EHM000003="B"))

    def test_not_accepted(self):
        for p in (self.rows("sample_id", "A", "", "B"), self.rows("sample_id", "A", "B"),
                  self.rows("sample_id", "EHA01", "EHA01", "EHA02"), self.rows("assembly_id", "A", "A", "B")):
            self.assertEqual(m.samples_in(p, self.want), [])

    def test_column_that_splits_an_assembly_is_not_a_sample(self):
        p = self.rows("sample_id", "A", "B", "C")
        self.assertEqual(m.samples_in(p, self.want, [{"EHM000001", "EHM000002"}]), [])

    def test_none_found_and_disagreement(self):
        self.assertIsNone(quiet(m.find_samples, self.want, [])[0])
        a, b = self.rows("sample_id", "A", "A", "B"), self.rows("individual", "x", "y", "y")
        with self.assertRaises(SystemExit):
            quiet(m.find_samples, self.want, [a, b])
        c = self.rows("individual", "x", "x", "y")      # other names, same grouping
        self.assertEqual(quiet(m.find_samples, self.want, [a, c])[0]["EHM000003"], "B")

    def test_same_assembly(self):
        rows = [dict(genome="g__amphibian__EHM1", loci="EHA7_bin.1^_4:kdpA_1"),
                dict(genome="g__amphibian__EHM2", loci="EHA7_bin.2^_4:kdpA_1"),
                dict(genome="g__amphibian__EHM3", loci="-")]
        self.assertEqual(m.same_assembly(rows), [{"EHM1", "EHM2"}])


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
