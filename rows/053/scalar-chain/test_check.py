"""Unit tests for check.py (run: python3 -m unittest -q test_check)."""

import contextlib
import io
import json
import os
import unittest
from fractions import Fraction
from math import comb, factorial

import check


class ControlState(unittest.TestCase):
    """Reset the module-level control and chi sets around every test."""

    def setUp(self):
        self._saved = (check.CONTROL, check.SERIES_CHI, check.SIGN_CHI)
        check.CONTROL = None

    def tearDown(self):
        check.CONTROL, check.SERIES_CHI, check.SIGN_CHI = self._saved


class TestHelpers(ControlState):
    def test_gbinom_matches_comb_and_negative_upper(self):
        for n in range(0, 9):
            for k in range(0, 11):
                self.assertEqual(check.gbinom(n, k), comb(n, k) if k <= n else 0)
        # (1+x)^(-3) = 1 - 3x + 6x^2 - 10x^3
        self.assertEqual([check.gbinom(-3, k) for k in range(4)], [1, -3, 6, -10])
        self.assertEqual(check.gbinom(Fraction(1, 2), 2), Fraction(-1, 8))
        self.assertEqual(check.gbinom(5, -1), 0)

    def test_binom_row(self):
        self.assertEqual(check.binom_row(-4, 4), [check.gbinom(-4, k) for k in range(5)])
        self.assertEqual(check.binom_row(6, 8), [comb(6, k) for k in range(9)])

    def test_w0_series_is_signed_catalan(self):
        w = check.w0_series(25)
        self.assertEqual(w[0], 0)
        for k in range(1, 26):
            self.assertEqual(w[k], (-1) ** (k - 1) * comb(2 * k - 2, k - 1) // k)
        product = check.ser_mul(w, [1] + w[1:], 25)
        self.assertEqual(product, [0, 1] + [0] * 24)

    def test_ser_pow_against_repeated_product(self):
        h = [1, 3, -2, 5]
        power = [1]
        for _ in range(4):
            power = check.ser_mul(power, h, 10)
        self.assertEqual(check.ser_pow(h, 4, 10), power)
        half = check.ser_pow([1, 4], Fraction(1, 2), 8)
        self.assertEqual(check.ser_mul(half, half, 8), [1, 4] + [0] * 7)
        with self.assertRaises(ValueError):
            check.ser_pow([2, 1], 2, 3)

    def test_residues_against_brute_force(self):
        # Res_{v=1} by direct expansion of (1+(1+e)^2)^t (1+e)^(2E+1).
        t, two_e1, m = 4, -3, 3
        poly = [1]
        for _ in range(t):
            poly = check.ser_mul(poly, [2, 2, 1], 2 * t)
        tail = check.binomial_series(1, two_e1, m)
        brute = sum(poly[k] * tail[m - 1 - k] for k in range(m) if k < len(poly))
        self.assertEqual(check.residue_at_one(t, two_e1, m), brute)
        # Res_0 printed form at chi = 1: [v^22] (1+v^2)^24 (1-v)^(-24).
        expected = sum(comb(24, k) * comb(23 + 22 - 2 * k, 22 - 2 * k) for k in range(12))
        self.assertEqual(check.residue_at_zero(24, 22, 24, 1), expected)
        self.assertEqual(check.residue_at_zero(3, -1, 2, 1), 0)

    def test_residue_theorem_and_direct_infinity(self):
        # Res_inf = -[u^(3-chi)] (1+u^2)^(25chi-1) (1-u)^(-24chi): -324, -48, -1, 0.
        values = []
        for chi in (1, 2, 3, 4):
            p = check.params(chi)
            two_e1 = int(2 * p["E"] + 1)
            res_inf = check.residue_at_infinity(p["t"], two_e1, p["ds_K"])
            res0 = check.residue_at_zero_direct(p["t"], two_e1, p["ds_K"])
            res1 = check.residue_at_one(p["t"], two_e1, p["ds_K"])
            self.assertEqual(res0 + res1 + res_inf, 0)
            values.append(res_inf)
        self.assertEqual(values, [-324, -48, -1, 0])

    def test_parameters(self):
        p = check.params(16)
        self.assertEqual((p["s_K"], p["t"], p["N"], p["ds_K"]), (128, 399, 782, 384))
        self.assertEqual(p["E"], Fraction(3 - 27 * 16, 2))


class TestItems(ControlState):
    def test_low_ratio_sign(self):
        ctx = {"comments": []}
        self.assertEqual(check.item_h01(ctx), "holds")
        self.assertEqual(check.item_h02(ctx), "holds")
        self.assertTrue(ctx["comments"])

    def test_algebraic_items_hold(self):
        for item in ("P01", "P02", "P03", "H03", "H04", "H05", "H06", "H07",
                     "H08", "H09", "H10", "H11", "H12", "H15"):
            with self.subTest(item=item):
                self.assertEqual(check.ITEMS[item]({"comments": []}), "holds")

    def test_unmarked_exponents_at_paper_parameters(self):
        e1, e2 = check.unmarked_exponents(3, 128)
        self.assertEqual((e1, e2), (384, 768))

    def test_chain_small_chi(self):
        check.SERIES_CHI = (1, 2, 16)
        check.SIGN_CHI = tuple(range(1, 21))
        ctx = {"comments": []}
        for item in ("H13", "H14", "H16", "H17", "H18", "H19", "H20"):
            with self.subTest(item=item):
                self.assertEqual(check.ITEMS[item](ctx), "holds")
        self.assertEqual(ctx["res_inf_nonzero"], [1, 2, 3])
        self.assertTrue(all(value < 0 for value in ctx["a_values"].values()))

    def test_a16_matches_residue_closed_form(self):
        p = check.params(16)
        res0 = check.residue_at_zero(399, 27 * 16 - 5, 384, 1)
        expected = -Fraction(2) ** (-16) * res0 / (6 ** 399 * factorial(399))
        check.SERIES_CHI = (16,)
        ctx = {"comments": []}
        self.assertEqual(check.item_h13(ctx), "holds")
        self.assertEqual(ctx["a_values"][16], expected)
        self.assertEqual(p["ds_K"] - p["t"] - 1, -16)


class TestLedger(unittest.TestCase):
    def test_ledger_matches_expected_verdicts(self):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "identities.json")
        with open(path, encoding="utf-8") as handle:
            ledger = json.load(handle)
        checked = {row["id"]: row["result"] for row in ledger["checked"]}
        self.assertEqual(tuple(checked), check.ITEM_IDS)
        self.assertEqual(checked, check.EXPECTED)
        self.assertEqual(ledger["source_commit"], check.SOURCE_COMMIT)
        counts = ledger["counts"]
        self.assertEqual(counts["checked"], len(checked))
        self.assertEqual(counts["not_checked"], len(ledger["not_checked"]))


class TestControls(ControlState):
    CASES = {
        "d-two": ("P01",),
        "E-sign": ("H13",),
        "drop-1p2q": ("H13",),
        "N-plus-one": ("P02", "H13"),
        "lagrange-no-jacobian": ("H07",),
        "genus-exponent": ("H05",),
    }

    def test_each_control_breaks_its_item(self):
        self.assertEqual(set(self.CASES), set(check.CONTROLS))
        for control, items in self.CASES.items():
            check.CONTROL = control
            check.SERIES_CHI = (1, 2, 16)
            for item in items:
                with self.subTest(control=control, item=item):
                    self.assertEqual(check.ITEMS[item]({"comments": []}), "fails")
        check.CONTROL = None

    def test_final_result_requires_a_rejecting_item(self):
        pinned = check.PINNED_SUMMARY_SHA256
        self.assertEqual(check.final_result(True, None, pinned), "holds")
        self.assertEqual(check.final_result(True, None, "0" * 64), "hash")
        self.assertEqual(check.final_result(False, None, pinned), "fails")
        # A control whose items all pass would not exit 1.
        self.assertEqual(check.final_result(True, "E-sign", "0" * 64), "holds")
        self.assertEqual(check.final_result(False, "E-sign", "0" * 64), "fails")

    def test_unknown_control_rejected(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                check.main(["--negative-control", "no-such-control"])


if __name__ == "__main__":
    unittest.main()
