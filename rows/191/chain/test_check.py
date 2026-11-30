"""Unit tests for check.py (run: python -m unittest -q test_check).

They pass under normal and optimized (-O) Python: check.py uses no assert.
"""

import math
import unittest
from fractions import Fraction as Fr

import check


def run_item(ident, control=None):
    check.CONTROL = control
    check.VERDICT.clear()
    check.NOTES.clear()
    check.NORM_CACHE.clear()
    check.LN2 = None
    fn = next(f for f in check.ITEMS if f.ident == ident)
    fn()
    check.CONTROL = None
    return check.VERDICT[ident]


class Helpers(unittest.TestCase):
    def test_ln_bounds_enclose(self):
        for y in (1, 2, 3, 936, 937, Fr(7, 3), 10 ** 6):
            lo, hi = check.ln_bounds(y)
            self.assertLess(lo, hi)
            self.assertLess(hi - lo, Fr(1, 10 ** 60))
            # float only as a coarse sanity reference, never as a verdict
            self.assertAlmostEqual(float(lo), math.log(float(y)), places=12)

    def test_ln_bounds_rejects_small(self):
        with self.assertRaises(check.CheckFailure):
            check.ln_bounds(Fr(1, 2))

    def test_sqrt_bounds(self):
        lo, hi = check.sqrt_bounds(936)
        self.assertTrue(lo * lo <= 936 <= hi * hi)

    def test_sign_of(self):
        self.assertEqual(check.sign_of((Fr(1), Fr(2)), "x"), 1)
        self.assertEqual(check.sign_of((Fr(-2), Fr(-1)), "x"), -1)
        with self.assertRaises(check.CheckFailure):
            check.sign_of((Fr(-1), Fr(1)), "x")

    def test_bertrand_boundary(self):
        check.LN2 = None
        self.assertEqual(check.sign_of(check.bertrand_f_bounds(467), "f"), -1)
        self.assertEqual(check.sign_of(check.bertrand_f_bounds(468), "f"), 1)

    def test_is_prime(self):
        primes = set(check.sieve(5000))
        for n in range(5000):
            self.assertEqual(check.is_prime(n), n in primes)
        self.assertFalse(check.is_prime(3215031751))  # strong pseudoprime to 2,3,5,7
        with self.assertRaises(check.CheckFailure):
            check.is_prime(2 ** 127 - 1)  # no factor <= 41, out of range

    def test_field_norm_in_prime_field(self):
        K = check.Field(3, 3)
        self.assertEqual(K.Q, 27)
        for t in range(1, 27):
            n = K.norm(t)
            self.assertIn(n, (1, 2))
            self.assertEqual(K.frob[n], n)
        self.assertEqual(K.norm(0), 0)

    def test_positions(self):
        self.assertEqual([check.ell_pos(3, a) for a in range(3)], [9, 5, 1])


class Items(unittest.TestCase):
    def test_fast_items_hold(self):
        for ident in ("N01", "N02", "E02", "E03", "E04", "E08", "E09",
                      "A01", "A02", "A04", "A08", "S02", "D01", "D02",
                      "D03", "D04", "D05", "D07", "D08", "D09", "D11"):
            with self.subTest(ident=ident):
                self.assertEqual(run_item(ident), "holds")

    def test_controls_break_their_items(self):
        cases = {
            "d-even": ("N01", "D04"),
            "positions-shift": ("E03", "E04", "E07"),
            "base-10": ("E02", "E08"),
            "bertrand-467": ("B03", "B04"),
            "q-exponent-99": ("D07", "D08", "D09"),
            "cap-square": ("A02",),
        }
        for control, idents in cases.items():
            for ident in idents:
                with self.subTest(control=control, ident=ident):
                    self.assertEqual(run_item(ident, control), "fails")

    def test_d_even_breaks_alternation(self):
        self.assertEqual(run_item("N04", "d-even"), "fails")

    def test_controls_leave_other_items(self):
        self.assertEqual(run_item("E04", "base-10"), "holds")
        self.assertEqual(run_item("A02", "positions-shift"), "holds")
        # N <= 2^10 h^1000 still implies the printed N <= 2^10 h^1010
        self.assertEqual(run_item("D04", "q-exponent-99"), "holds")


if __name__ == "__main__":
    unittest.main()
