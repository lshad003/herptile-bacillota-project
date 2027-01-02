#!/usr/bin/env python3
# Unit tests for script 124, on made-up values only. Run: python3 -B scripts/test_124_cdg_counts_genome_size.py
import importlib.util
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s124", os.path.join(HERE, "124_cdg_counts_genome_size.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
import numpy as np

UP, DOWN, WEAK = (1.0, 1e-6), (-1.0, 1e-6), (1.0, 0.2)
A, B = m.FILTERS
CUT = 0.001


class ReadOut(unittest.TestCase):
    def check(self, a, b, checks=None):
        return m.read_out({A: a, B: b}, CUT, checks or {})

    def test_holds_needs_both_filters_and_both_genera(self):
        self.assertTrue(self.check([UP, WEAK, WEAK], [UP, UP, UP]).startswith("HOLDS"))
        self.assertTrue(self.check([UP, UP, UP], [WEAK, UP, UP]).startswith("DEPENDS ON THE FILTER"))
        self.assertTrue(self.check([UP, UP, DOWN], [UP, UP, DOWN]).startswith("NOT SEPARATED"))
        self.assertTrue(self.check([WEAK, UP, UP], [WEAK, UP, UP]).startswith("NOT SEPARATED"))

    def test_a_lower_count_never_holds(self):
        self.assertTrue(self.check([DOWN] * 3, [DOWN] * 3).startswith("NOT SEPARATED"))

    def test_additions(self):
        ok = [UP] * 3
        self.assertIn("; X", self.check(ok, ok, {"X": [UP, WEAK]}))
        self.assertIn("; X", self.check(ok, ok, {"X": [(-0.1, None), UP]}))
        self.assertNotIn("X", self.check(ok, ok, {"X": [(0.1, None), (0.2, None)]}))


class Range(unittest.TestCase):
    def test_range_is_taken_within_each_genus(self):
        size = np.array([1, 3, 5, 2, 4, 10, 30, 20, 40.0])
        host = np.array([1, 1, 1, 0, 0, 1, 1, 0, 0.0])
        genus2 = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1.0])
        self.assertEqual(list(m.inside_range(size, host, genus2)), [1, 3, 4, 6, 7])


class Model(unittest.TestCase):
    def test_size_absorbs_a_difference_that_follows_size(self):
        rng = np.random.default_rng(1)
        n = 120
        host = np.repeat([1.0, 0.0], n // 2)
        size = host + rng.normal(0, 1, n)
        y = 1.5 * size + rng.normal(0, 0.3, n)
        base = np.c_[np.ones(n), rng.integers(0, 2, n), host, rng.normal(0, 1, n)]
        without = m.GLS(base, np.eye(n)).fit(y, m.HOST)
        with_size = m.GLS(np.c_[base, size], np.eye(n)).fit(y, m.HOST)
        self.assertGreater(without[0][0], 0.8)
        self.assertLess(abs(with_size[0][0]), 0.3)
        y2 = y + 1.0 * host                                  # a difference of its own stays
        self.assertAlmostEqual(m.GLS(np.c_[base, size], np.eye(n)).fit(y2, m.HOST)[0][0] - with_size[0][0], 1.0, 6)


if __name__ == "__main__":
    unittest.main()
