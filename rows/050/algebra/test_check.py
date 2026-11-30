"""Unit tests for check.py (run under python3 and python3 -O)."""

import contextlib
import io
import json
import unittest
from fractions import Fraction
from pathlib import Path

import sympy as sp

import check
from check import QF, I_, R2, R3, ONE, ZERO

HERE = Path(__file__).resolve().parent


class FieldTests(unittest.TestCase):
    def test_basis_relations(self):
        self.assertEqual(R2 * R2, QF.rat(2))
        self.assertEqual(R3 * R3, QF.rat(3))
        self.assertEqual(I_ * I_, QF.rat(-1))
        self.assertEqual((R2 * R3) * (R2 * R3), QF.rat(6))

    def test_inverse_random_elements(self):
        x = QF({(0, 0, 0): 3, (1, 0, 0): -2, (0, 1, 1): Fraction(5, 7), (1, 1, 1): 1})
        self.assertEqual(x * x.inv(), ONE)
        with self.assertRaises(ZeroDivisionError):
            ZERO.inv()

    def test_field_against_sympy(self):
        # the QF value of a mixed expression agrees with sympy's exact radsimp
        x = (1 + 2 * R2) / (2 * R3) * I_ + QF.rat(Fraction(1, 2))
        expr = sp.Rational(1, 2) + sp.I * (1 + 2 * sp.sqrt(2)) / (2 * sp.sqrt(3))
        back = sum(sp.Rational(v.numerator, v.denominator)
                   * sp.sqrt(2) ** k[0] * sp.sqrt(3) ** k[1] * sp.I ** k[2]
                   for k, v in x.c.items())
        self.assertEqual(sp.simplify(sp.radsimp(back - expr)), 0)

    def test_sign_q_sqrt2(self):
        self.assertEqual(check.sign_q_sqrt2(2 * R2 - 1), 1)
        self.assertEqual(check.sign_q_sqrt2(R2 - Fraction(3, 2)), -1)
        self.assertEqual(check.sign_q_sqrt2(R2 * 0), 0)
        self.assertEqual(check.sign_q_sqrt2(QF.rat(-5) + 4 * R2), 1)  # 5.65 > 5
        with self.assertRaises(ValueError):
            check.sign_q_sqrt2(R3)

    def test_zeta24_primitive(self):
        z = check.zeta(24)
        self.assertEqual(z ** 24, ONE)
        self.assertEqual(z ** 12, QF.rat(-1))
        self.assertNotEqual(z ** 8, ONE)
        self.assertEqual(len(set(check.unit_roots())), 24)


class LedgerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text, cls.digest, cls.verdicts = check.run()

    def test_all_hold_and_pinned(self):
        self.assertEqual(self.verdicts, check.EXPECTED)
        self.assertEqual(self.digest, check.PINNED_SUMMARY_SHA256)

    def test_output_file_matches(self):
        recorded = (HERE / "output.txt").read_text()
        self.assertTrue(recorded.startswith(self.text))

    def test_ledger_ids_match_items(self):
        ledger = json.loads((HERE / "identities.json").read_text())
        ids = [x["id"] for x in ledger["checked"]]
        self.assertEqual(ids, [name for name, _ in check.ITEMS])
        self.assertTrue(all(x["result"] == "holds" for x in ledger["checked"]))
        self.assertTrue(all(x["result"] == "not-checked" for x in ledger["not_checked"]))

    def test_values(self):
        p = check.params()
        self.assertEqual(check.orders(p), (6, 6, 8))
        self.assertEqual(check.lam_orders(p), [6, 6, 6, 6, 8, 8])
        self.assertEqual(check.range_thresholds(p)[:3], [4, 8, 10])


class ControlTests(unittest.TestCase):
    def failing(self, control):
        _, _, v = check.run(control)
        return {k for k, x in v.items() if x != "holds"}

    def test_each_control_fails_something(self):
        for c in check.CONTROLS:
            with self.subTest(control=c):
                self.assertTrue(self.failing(c))

    def test_range_control_is_targeted(self):
        self.assertEqual(self.failing("range-n-ge-3m"), {"A07", "X03"})

    def test_twist_control_is_targeted(self):
        self.assertEqual(self.failing("twist-P-n"), {"A06", "A08", "X03"})

    def test_conjugate_s_swaps_roles(self):
        p = check.params("s-conjugate")
        A, B = p["A"], p["B"]
        self.assertEqual(check.mtr(check.mmul(check.minv(A), B)), 1 + R2)
        self.assertEqual(check.mtr(check.mmul(A, B)), -R2)

    def test_b12_witness(self):
        p = check.params("b-12")
        C = check.mmul(check.minv(p["A"]), p["B"])
        self.assertTrue(check.meq(check.mpow(C, 12), check.NEG_IDM))
        self.assertIn("B02", self.failing("b-12"))

    def test_s_conjugate_gluing_fails(self):
        # A^{-1}B becomes hyperbolic: its nodes leave the field and the
        # gluing verdicts must fail, not silently drop the pair
        p = check.params("s-conjugate")
        self.assertFalse(check.nodes_complete(p))
        self.assertIsNone(check.min_common_b(p))
        self.assertTrue({"B02", "B03", "X02"} <= self.failing("s-conjugate"))

    def test_drop_gamma_B_witness(self):
        self.assertEqual(len(check.nodes(check.params("drop-gamma-B"))), 2)

    def test_range_witness(self):
        p = check.params("range-n-ge-3m")
        # (m, n, j) = (2, 6, 0) satisfies n >= 3m and has a coordinate -1
        vals, _ = check.entries(p, 0, 6, 2)
        self.assertIn(-1, vals)

    def test_twist_witness(self):
        p = check.params("twist-P-n")
        self.assertEqual(sp.expand(p["twist"](check.n) + 1 - (check.n + 1)), 0)

    def test_A07_rejects_last_row_coordinate(self):
        # the last factor's second coordinate is tested too
        p = dict(check.params())
        orig = check.twisted_computed

        def mutated(pp, jj, nn):
            rows = orig(pp, jj, nn)
            rows[2] = (rows[2][0], sp.Integer(-1))
            return rows
        check.twisted_computed = mutated
        try:
            self.assertFalse(check.item_A07(p))
        finally:
            check.twisted_computed = orig

    def test_main_exit_codes(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            code = check.main(["--negative-control", "twist-P-n"])
        self.assertEqual(code, 1)
        self.assertIn("RESULT: fails", buf.getvalue())


class HelperTests(unittest.TestCase):
    def test_order_none_for_hyperbolic(self):
        X = check.mat(2, 0, 0, Fraction(1, 2))
        self.assertIsNone(check.order(X, limit=30))

    def test_multiplier_chart_at_infinity(self):
        # T = diag(1, 2): fixed points [1:0] (z = 0) and [0:1] (w = 0)
        T = check.mat(1, 0, 0, 2)
        self.assertEqual(check.mobius_multiplier(T, (ONE, ZERO)), QF.rat(2))
        self.assertEqual(check.mobius_multiplier(T, (ZERO, ONE)), QF.rat(Fraction(1, 2)))

    def test_symr_det_exponent(self):
        self.assertEqual(check.symr_det_exponent(3), 6)


if __name__ == "__main__":
    unittest.main()
