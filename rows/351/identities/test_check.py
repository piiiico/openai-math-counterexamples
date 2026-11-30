"""Unit tests for check.py (run with sympy==1.14.0, see README.md)."""
import json
import pathlib
import unittest
from fractions import Fraction

import sympy as sp

import check

HERE = pathlib.Path(__file__).resolve().parent


class TestHelpers(unittest.TestCase):
    def test_zero_accepts_identity_and_rejects_residual(self):
        x = sp.Symbol("x")
        check.zero((x + 1)**2 - x**2 - 2 * x - 1, "identity")
        with self.assertRaises(check.CheckFailure):
            check.zero((x + 1)**2 - x**2, "not an identity")

    def test_certificate_rejects_wrong_or_negative_terms(self):
        x, y = sp.symbols("x y", positive=True)
        check.nonneg_certificate(x * y + 2 * x, [(1, [x, y]), (2, [x])], "ok")
        with self.assertRaises(check.CheckFailure):
            check.nonneg_certificate(x * y + 2 * x, [(1, [x, y])], "missing term")
        with self.assertRaises(check.CheckFailure):
            check.nonneg_certificate(-x, [(-1, [x])], "negative coefficient")

    def test_d_window(self):
        self.assertFalse(check.d_between(10, 2, Fraction(5, 2)))
        self.assertFalse(check.d_between(11, 2, Fraction(5, 2)))
        self.assertTrue(check.d_between(12, 2, Fraction(5, 2)))
        self.assertFalse(check.d_between(6, 2, Fraction(5, 2)))   # d not real
        self.assertFalse(check.d_between(30, 2, 2))               # a = 2
        self.assertEqual(check.d_sign_data(11), (True, False))
        self.assertEqual(check.d_sign_data(12), (True, True))

    def test_operator_on_power(self):
        r, t, z, q, al = sp.symbols("r t z q alpha")
        check.zero(check.heat_op(r**al, r, t, z, q)
                   + al * (q - 1 + al * z) * r**(al - 2), "power")

    def test_jet_total_derivative_order_guard(self):
        with self.assertRaises(check.CheckFailure):
            check.Dx(check.JR[check.NJ - 1])


class TestItems(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None
        check.VERDICT.clear()
        check.NOTES.clear()

    def run_item(self, fn, control=None):
        check.CONTROL = control
        check._DX_CACHE.clear()
        fn()
        check.CONTROL = None
        return check.VERDICT[fn.ident]

    def test_fast_items_hold(self):
        for fn in check.ITEMS:
            if fn.ident in ("G01", "G02", "G07", "G11", "K01"):
                continue
            self.assertEqual(self.run_item(fn), "holds", fn.ident)

    def test_controls_break_their_items(self):
        cases = {"drift-sign": check.r05, "q-plus-z": check.g07,
                 "drop-pv3": check.g06, "L-equals-k": check.b05,
                 "a-equals-2": check.b01, "q-eleven": check.c03}
        for control, fn in cases.items():
            self.assertEqual(self.run_item(fn, control), "fails", control)

    def test_one_coordinate_sample(self):
        check.coordinate_riemann_check(2, 2)
        check.coordinate_norm_check(2, 2)
        check.coordinate_ricci_check(2, 2)
        check.coordinate_laplacian_check(2, 2)
        check.cone_coordinate_check(2, 3)

    def test_coordinate_check_detects_wrong_formula(self):
        orig = check.predicted_sectional

        def wrong(pp, qq):
            K = orig(pp, qq)
            K[("p", "q")] = -K[("p", "q")]
            return K
        check.predicted_sectional = wrong
        try:
            with self.assertRaises(check.CheckFailure):
                check.coordinate_riemann_check(1, 1)
        finally:
            check.predicted_sectional = orig


class TestLedger(unittest.TestCase):
    def test_ledger_matches_items(self):
        data = json.loads((HERE / "identities.json").read_text())
        ids = [row["id"] for row in data["checked"]]
        self.assertEqual(ids, list(check.ORDER))
        self.assertTrue(all(row["result"] == "holds" for row in data["checked"]))
        self.assertEqual(data["source_commit"], check.SOURCE_COMMIT)


if __name__ == "__main__":
    unittest.main()
