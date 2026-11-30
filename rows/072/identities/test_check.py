"""Unit tests for check.py (run: python3 -m unittest -q test_check; also under -O)."""

import io
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Fr

import sympy as sp

import check


def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class TestHelpers(unittest.TestCase):
    def test_is_zero(self):
        a = sp.symbols("a")
        self.assertTrue(check.is_zero((a ** 2 - 1) / (a - 1) - a - 1))
        self.assertFalse(check.is_zero(a))

    def test_group_product(self):
        self.assertEqual(check.mul((Fr(1), Fr(2)), (Fr(3), Fr(4))), (Fr(7), Fr(8)))
        self.assertEqual(check.sharp((Fr(1), Fr(2))), (Fr(-1, 2), Fr(1, 2)))

    def test_dyadic_n2(self):
        prods = sorted(check.dyadic_products(2))
        self.assertEqual(prods, [(Fr(-3, 4), Fr(1, 4)), (Fr(-1, 4), Fr(1, 4)),
                                 (Fr(1, 4), Fr(1, 4)), (Fr(3, 4), Fr(1, 4))])
        self.assertEqual(sorted(check.grid(2)), prods)

    def test_certificate_accepts_and_rejects(self):
        r, t = check.r_, check.t_
        bnd = [1 - r, 1 - t, r - sp.Rational(1, 2)]
        self.assertTrue(check.certificate_ok(r * (1 - r) + t, [(1, [r, 1 - r]), (1, [t])], bnd))
        # wrong identity
        self.assertFalse(check.certificate_ok(r * (1 - r) + 2 * t, [(1, [r, 1 - r]), (1, [t])], bnd))
        # negative coefficient
        self.assertFalse(check.certificate_ok(-t, [(-1, [t])], bnd))
        # factor with a negative coefficient that is not a boundary factor
        self.assertFalse(check.certificate_ok(r - t, [(1, [r - t])], bnd))

    def test_j_formula(self):
        check.CONTROL = None
        J = check.J_formula()
        k, a, b = check.kk, check.a_, check.b_
        self.assertTrue(check.is_zero(J - (k * (k - 1) + (2 * k - 1) * a + a ** 2 + b ** 2)))

    def test_kkEJ_root(self):
        check.CONTROL = None
        val = check.kkEJ()
        self.assertEqual(val.subs(check.beta, sp.Rational(1, 4)), 0)
        self.assertEqual(sp.factor(val * 9), sp.factor((4 * check.beta - 1) * (check.beta + 2)))

    def test_moment_mutation_breaks_j03(self):
        check.CONTROL = None
        saved = check.moments
        try:
            check.moments = lambda: (check.beta, check.beta * (check.beta + 1))
            self.assertFalse(check.j03())
        finally:
            check.moments = saved
        self.assertTrue(check.j03())

    def test_review_mutations_are_rejected(self):
        """Mutations found by the AI review must fail their items."""
        from unittest.mock import patch
        check.CONTROL = None
        prior = check.J_formula()
        with patch.object(check, "J_formula", lambda: prior + check.b_):
            self.assertFalse(check.b01())
        b, f, e, o = check.bfun()
        with patch.object(check, "bfun", lambda: (b + 100, f, e, o)):
            self.assertFalse(check.b03())
        with patch.object(check, "barrier_freq", lambda: -3 * sp.pi / 2):
            self.assertFalse(check.b03())
        self.assertTrue(check.b01() and check.b03())

    def test_non_boolean_verdict_fails(self):
        from unittest.mock import patch
        with patch.object(check, "ITEMS", [("X01", lambda: sp.Symbol("undecided")),
                                           ("X02", lambda: 1 / 0)]):
            buf = io.StringIO()
            with redirect_stdout(buf):
                verdicts = check.run_items()
        self.assertEqual(verdicts, [("X01", "fails"), ("X02", "fails")])
        self.assertIn("non-boolean", buf.getvalue())
        self.assertIn("X02 raised ZeroDivisionError", buf.getvalue())

    def test_posy_nonneg(self):
        e, g = sp.symbols("e g", nonnegative=True)
        self.assertTrue(check.posy_nonneg(e / (e + g + 1), [e, g]))
        self.assertFalse(check.posy_nonneg((e - g) / (e + 1), [e, g]))

    def test_dxdtheta_witness_at_zero(self):
        val = check.dxdtheta().subs({check.r_: 0, check.th: sp.pi})
        self.assertEqual(sp.nsimplify(val), 0)


class TestLedger(unittest.TestCase):
    def test_ledger_matches_checker_and_sources(self):
        import json
        import os
        import sys
        here = os.path.dirname(os.path.abspath(__file__))
        sys.path.insert(0, os.path.join(here, "tools"))
        import make_ledger
        with open(os.path.join(here, "identities.json")) as fh:
            ledger = json.load(fh)
        self.assertEqual([e["id"] for e in ledger["checked"]], [i for i, _ in check.ITEMS])
        self.assertTrue(all(e["result"] == "holds" for e in ledger["checked"]))
        entries = [(e["id"], e["location"]) for e in ledger["checked"] + ledger["not_checked"]]
        self.assertEqual(make_ledger.bad_locations(entries), [])
        self.assertEqual(make_ledger.bad_locations([("Z", "03:150")]), [("Z", "03:150")])


class TestRuns(unittest.TestCase):
    def test_normal_run(self):
        status, out = run([])
        self.assertEqual(status, 0, out)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)
        self.assertIn("RESULT: holds", out)
        ids = {i for i, _ in check.ITEMS}
        held = [l.split()[0] for l in out.splitlines() if l.endswith(" holds") and l.split()[0] in ids]
        self.assertEqual(len(held), len(check.ITEMS))

    def test_controls_fail(self):
        expected = {
            "k-unshifted": {"K02", "E04", "E06", "J03", "J04", "C03", "B01"},
            "moment-sign": {"K04", "K05", "J03", "J04"},
            "r-from-zero": {"P04"},
            "G-plus": {"J01", "J02", "J03", "J04", "C02", "C03", "H01", "H02", "T03", "B01"},
            "cell-shift-one": {"L02"},
            "barrier-cos-pi": {"B02", "B03"},
        }
        for name, items in expected.items():
            status, out = run(["--negative-control", name])
            self.assertEqual(status, 1, name)
            self.assertIn("RESULT: fails", out)
            self.assertNotIn(" raised ", out, name)
            self.assertNotIn("non-boolean", out, name)
            failed = {line.split()[0] for line in out.splitlines() if line.endswith(" fails") and not line.startswith("RESULT")}
            self.assertEqual(failed, items, name)
        check.CONTROL = None


if __name__ == "__main__":
    unittest.main()
