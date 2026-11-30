"""Unit tests for check.py (family 278).  Run: python -m unittest -q test_check"""
import io
import json
import pathlib
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Fr

import sympy as sp
from flint import arb

import check

HERE = pathlib.Path(__file__).resolve().parent


def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class TestHelpers(unittest.TestCase):
    def test_polynomial_sign_rejects_interior_root(self):
        x = check.X
        # (x - 1/200) changes sign inside (0, 1/100)
        self.assertFalse(check.holds_for_D_ge_100((x - sp.Rational(1, 200)) ** 2))
        self.assertFalse(check.holds_for_D_ge_100(sp.Rational(1, 200) - x))
        self.assertTrue(check.holds_for_D_ge_100(1 - 50 * x))
        self.assertFalse(check.holds_for_D_ge_100(1 - 100 * x))
        self.assertTrue(check.holds_for_D_ge_100(1 - 100 * x, strict=False))
        # zero at the endpoint but negative inside (review counterexample)
        self.assertFalse(check.holds_for_D_ge_100(100 * x - 1, strict=False))
        self.assertFalse(check.holds_for_D_ge_100(100 * x - 1))
        self.assertFalse(check.holds_for_D_ge_100(0 * x))
        self.assertTrue(check.holds_for_D_ge_100(0 * x, strict=False))

    def test_certain_floor(self):
        self.assertEqual(check.certain_floor(arb(7) / 2), 3)
        self.assertEqual(check.certain_floor(-arb(7) / 2), -4)

    def test_series_bracket(self):
        check.CONTROL = None
        lo, hi = check.series_bracket(100, 10)
        self.assertTrue(Fr(8480189) < lo < hi < Fr(8480190))
        self.assertLess(hi - lo, Fr(1, 10 ** 100))

    def test_zero(self):
        t = sp.Symbol("t")
        self.assertTrue(check.zero(sp.sin(t) ** 2 + sp.cos(t) ** 2 - 1))
        self.assertFalse(check.zero(t))

    def test_rational_orthogonal(self):
        Q = check.rational_orthogonal(4, 3)
        self.assertEqual(Q.T * Q, sp.eye(4))

    def test_wedge_sign(self):
        basis = check.wedge_basis(6)
        e = [sp.eye(6)[:, i] for i in range(6)]
        self.assertEqual(check.wedge_vector([e[1], e[0], e[2]], basis),
                         -check.wedge_vector([e[0], e[1], e[2]], basis))


class TestLedger(unittest.TestCase):
    def test_ledger_matches_order(self):
        led = json.loads((HERE / "identities.json").read_text())
        self.assertEqual([i["id"] for i in led["checked"]], list(check.ORDER))
        self.assertTrue(all(i["result"] == "holds" for i in led["checked"]))
        self.assertEqual(led["main_tex_sha256"],
                         "7bfe00dff9d6e8ddba2a03041deb180a819079233a06445a156b2f46033df2c5")


class TestRuns(unittest.TestCase):
    def test_holds(self):
        status, out = run([])
        self.assertEqual(status, 0, out)
        self.assertIn("RESULT: holds", out)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)

    def test_controls(self):
        expect = {"mu-fifth": {"A07", "A09"}, "strip-L5": {"A07"},
                  "a-099": {"P05"}, "eta0-1e-200": {"P02"},
                  "cutoff-tenth": {"S08", "C01", "P05"},
                  "C-1000": {"A09", "A11"}}
        for name, idents in expect.items():
            status, out = run(["--negative-control", name])
            self.assertEqual(status, 1, name)
            failed = {line.split()[0] for line in out.splitlines()
                      if line.endswith(" fails") and len(line.split()) == 2
                      and line.split()[0] in check.ORDER}
            self.assertEqual(failed, idents, name)
            self.assertTrue(out.rstrip().endswith("RESULT: fails"), name)
        check.CONTROL = None

    def test_eta0_mutation_changes_a_verdict(self):
        # review mutation: a tenfold larger eta0 must not pass silently
        orig = check.eta0
        try:
            check.eta0 = lambda: Fr(1, 10 ** 59)
            status, out = run([])
        finally:
            check.eta0 = orig
        self.assertEqual(status, 1)
        self.assertIn("A13 fails", out)


if __name__ == "__main__":
    unittest.main()
