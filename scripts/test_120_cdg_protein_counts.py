#!/usr/bin/env python3
# Unit tests for scripts/120_cdg_protein_counts.py, on made-up values only. Run: python3 -B scripts/test_120_cdg_protein_counts.py
import importlib.util
import os
import unittest
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cdg", os.path.join(HERE, "120_cdg_protein_counts.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)          # first, so its thread limits are set before numpy
import numpy as np

UP, DOWN, WEAK = (1.0, 1e-6), (-1.0, 1e-6), (1.0, 0.2)
A, B = m.FILTERS
CUT = 0.001


def rows(pooled, one=UP, two=UP):
    return [pooled, one, two]


class Recount(unittest.TestCase):
    def test_counts(self):
        def p(core, extra, partial="00", overlap="0"):
            return dict(genome="g", core=core, extra_accessions=extra, partial=partial, overlap=overlap)
        got = m.recount([p("GGDEF", ""), p("GGDEF", "PF1"), p("GGDEF", "PF1"), p("EAL", "PF1"),
                         p("GGDEF", "PF1,PF2", partial="10"), p("GGDEF", "PF3", overlap="1")])
        # same extra domain on another core is another kind, no extra domain is no kind
        self.assertEqual(got[A, "g"], (6, 5, 4))
        self.assertEqual(got[B, "g"], (4, 3, 2))


class Verdict(unittest.TestCase):
    def check(self, a, b, checks=None):
        return m.verdict({A: a, B: b}, CUT, checks or {})

    def test_both_filters(self):
        self.assertTrue(self.check(rows(UP), rows(UP)).startswith("HIGHER"))
        low = rows(DOWN, DOWN, DOWN)
        self.assertTrue(self.check(low, low).startswith("LOWER"))

    def test_one_filter_is_no_claim(self):
        self.assertTrue(self.check(rows(UP), rows(WEAK)).startswith("DEPENDS ON THE FILTER"))
        self.assertTrue(self.check(rows(WEAK), rows(UP)).startswith("DEPENDS ON THE FILTER"))

    def test_opposite_signs_between_filters(self):
        self.assertTrue(self.check(rows(UP), rows(DOWN, DOWN, DOWN)).startswith("DEPENDS ON THE FILTER"))

    def test_one_genus_disagrees(self):
        self.assertTrue(self.check(rows(UP, UP, DOWN), rows(UP, UP, DOWN)).startswith("NO DIFFERENCE"))

    def test_genus_p_value_is_not_needed(self):
        self.assertTrue(self.check(rows(UP, WEAK, WEAK), rows(UP, WEAK, WEAK)).startswith("HIGHER"))

    def test_qualifiers(self):
        self.assertIn("; X", self.check(rows(UP), rows(UP), {"X": [UP, WEAK]}))
        self.assertIn("; X", self.check(rows(UP), rows(UP), {"X": [UP, DOWN]}))
        self.assertIn("; X", self.check(rows(UP), rows(UP), {"X": [UP, (-1.0, None)]}))
        self.assertNotIn("X", self.check(rows(UP), rows(UP), {"X": [UP, (0.1, None)]}))

    def test_not_judged(self):
        self.assertTrue(m.verdict({}, None, {}, judged=False).startswith("CANNOT BE JUDGED"))


class Models(unittest.TestCase):
    def setUp(self):
        r = np.random.default_rng(1)
        root = r.standard_normal((30, 40))
        C = root @ root.T
        self.C = C / np.mean(np.diag(C))
        self.host = np.r_[np.ones(18), np.zeros(12)]
        self.proteins = r.integers(2, 30, 30).astype(float)
        self.X = np.c_[np.ones(30), self.host, self.proteins]
        self.y = r.standard_normal(30) + self.host

    def test_equal_variance_matches_the_count_model(self):
        shapes, m.SHAPES = m.SHAPES, (0.0,)
        try:
            b, se, p, lam, _ = m.VarietyFit(self.C).fit(self.X, self.y, self.proteins, 1)
        finally:
            m.SHAPES = shapes
        g = m.GLS(self.X, self.C, m.LAMBDAS_V).fit(self.y, 1)
        for x, y in zip((b, se, p, lam), g):
            self.assertAlmostEqual(x, y[0], places=8)

    def test_against_direct_matrix_formula(self):
        best = None
        for a in m.SHAPES:
            for lam in m.LAMBDAS_V:
                V = lam * self.C
                np.fill_diagonal(V, np.diag(self.C) + 1e-8)
                d = (self.proteins + 1) ** (-a / 2)
                Vi = np.linalg.inv(V * np.outer(d, d))
                S = np.linalg.inv(self.X.T @ Vi @ self.X)
                beta = S @ self.X.T @ Vi @ self.y
                e = self.y - self.X @ beta
                s2 = e @ Vi @ e / 27
                ll = -0.5 * (27 * np.log(s2) - np.linalg.slogdet(Vi)[1] - np.linalg.slogdet(S)[1])
                if best is None or ll > best[0]:
                    best = (ll, beta[1], np.sqrt(s2 * S[1, 1]), lam)
        got = m.VarietyFit(self.C).fit(self.X, self.y, self.proteins, 1)
        for x, y in zip((got[0], got[1], got[3]), best[1:]):
            self.assertAlmostEqual(x, y, places=6)


class Simulation(unittest.TestCase):
    # root r with children a and i, i with children b and c
    SUB = ("r", defaultdict(list, {"r": ["a", "i"], "i": ["b", "c"]}), {"a": 1.0, "i": 0.5, "b": 0.5, "c": 0.5},
           ["r", "a", "i", "b", "c"], {"a": 0, "b": 1, "c": 2}, {k: 1 for k in "raibc"})

    def test_all_present_and_all_absent(self):
        kinds = np.array([2, 0, -1, 1, 0, 0])
        for block in (0.0, 0.5):
            for pref, want in ((1.0, (6, 3)), (0.0, (0, 0))):
                N, K = m.simulate_repertoires(self.SUB, 10, pref, pref, kinds, block, 4, np.random.default_rng(0))
                self.assertTrue((N == want[0]).all() and (K == want[1]).all())

    def test_kinds_never_exceed_proteins(self):
        kinds = m.make_pool(60, 1.3)
        N, K = m.simulate_repertoires(self.SUB, 10, 0.4, 0.4, kinds, 0.5, 200, np.random.default_rng(0))
        self.assertTrue((K <= N).all() and (K <= kinds.max() + 1).all() and K.max() > 0)

    def test_pool(self):
        kinds = m.make_pool(60, 1.3)
        self.assertEqual((len(kinds), (kinds >= 0).sum()), (60, 33))
        self.assertEqual(set(kinds) - {-1}, set(range(kinds.max() + 1)))


class SharedRange(unittest.TestCase):
    def test_range(self):
        got = m.shared_range(np.array([4, 10, 30, 2, 5, 12.0]), np.array([1, 1, 1, 0, 0, 0], bool))
        self.assertEqual(list(got), [True, True, False, False, True, True])

    def test_no_overlap(self):
        self.assertFalse(m.shared_range(np.array([9, 10, 2, 3.0]), np.array([1, 1, 0, 0], bool)).any())


if __name__ == "__main__":
    unittest.main()
