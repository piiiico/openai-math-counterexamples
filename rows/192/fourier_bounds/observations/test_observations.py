import unittest
from fractions import Fraction as Q
from itertools import product
from math import comb

from observations import CheckError, Outputs, measure, report
from profiles import layer_counts, profiles


class CubeTests(unittest.TestCase):
    def test_end_enumeration_matches_direct_layer_moments(self) -> None:
        # A split in the wrong place can silently skip valid profiles.
        n = 4
        for d in range(1, n + 1):
            k = n - d
            direct = {
                b
                for b in product(*(range(comb(n, w) + 1) for w in range(n + 1)))
                if any(b)
                and all(
                    sum((-1) ** w * count * comb(w, r) for w, count in enumerate(b))
                    == 0
                    for r in range(k)
                )
            }
            generated = [layer_counts(q, k) for q in profiles(n, d)]
            self.assertEqual(len(generated), len(direct))
            self.assertEqual(set(generated), direct)

    def test_zero_mean_cell_still_costs_degree(self) -> None:
        # A scalar score alone cannot detect a parity label.
        def parity(x: int) -> int:
            return x.bit_count() % 2

        self.assertEqual(measure(3, parity, 3).variance, Q(0))
        with self.assertRaises(CheckError):
            measure(3, parity, 2)

    def test_unanimous_and_mixed_are_pooled(self) -> None:
        obs = measure(9, lambda v: report(v, 9, Outputs.THREE), 5)
        self.assertEqual(
            {(cell.mean, cell.count, cell.degree) for cell in obs.cells},
            {(Q(-3), 144, 5), (Q(3), 144, 5), (Q(0), 224, 4)},
        )
        self.assertEqual(obs.variance, Q(81, 16))
