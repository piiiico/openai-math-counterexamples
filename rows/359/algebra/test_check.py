"""Unit tests for check.py (family 359).  Run from the packet directory:

    uv run --no-project --python 3.13 --with-requirements requirements.txt \
        python -m unittest -q test_check
"""

import contextlib
import io
import json
import pathlib
import unittest

import sympy as sp

import check

Q = sp.Rational
HERE = pathlib.Path(__file__).resolve().parent


def run_main(argv):
    check.VERDICT.clear()
    check.VALUES.clear()
    check.NOTES.clear()
    check._MODEL.clear()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    check.CONTROL = None
    check._MODEL.clear()
    return status, buf.getvalue()


class Helpers(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None

    def test_fmt(self):
        self.assertEqual(check.fmt(Q(-1, 2)), "-1/2")
        self.assertEqual(check.fmt(Q(8, 4)), "2")
        self.assertEqual(check.fmt(0), "0")

    def test_fmt_rejects_irrational(self):
        with self.assertRaises(check.CheckFailure):
            check.fmt(sp.sqrt(2))
        # close to 1 but irrational (AI review finding 12)
        with self.assertRaises(check.CheckFailure):
            check.fmt(sp.sqrt(10 ** 10 + 1) / 10 ** 5)

    def test_nonneg_coeffs(self):
        x, y = sp.symbols("x y", positive=True)
        self.assertTrue(check.nonneg_coeffs(x / (1 + y), (x, y), strict=True))
        self.assertTrue(check.nonneg_coeffs(-x / (-1 - y), (x, y), strict=True))
        self.assertTrue(check.nonneg_coeffs(sp.Integer(0), (x,)))
        self.assertFalse(check.nonneg_coeffs(sp.Integer(0), (x,), strict=True))
        self.assertFalse(check.nonneg_coeffs(x - y, (x, y)))
        self.assertFalse(check.nonneg_coeffs((x - 1) ** 2, (x,)))
        self.assertFalse(check.nonneg_coeffs(x / (x - y), (x, y)))

    def test_reduce_sq(self):
        sq, x = check.sq, check.x
        self.assertTrue(check.is_zero(check.reduce_sq(sq ** 2) - x * (1 + x)))
        self.assertTrue(check.is_zero(check.reduce_sq(sq ** 3) - x * (1 + x) * sq))
        self.assertFalse(check.is_zero(check.reduce_sq(sq) - x))
        # (sq^2 - q)/(sq^4 - q^2) is 1/(sq^2 + q) = 1/(2q), not 0
        # (AI review finding 5)
        q = x * (1 + x)
        val = check.reduce_sq((sq ** 2 - q) / (sq ** 4 - q ** 2))
        self.assertTrue(check.is_zero(val - 1 / (2 * q)))
        # a sq-dependent denominator is rationalized
        self.assertTrue(check.is_zero(check.reduce_sq(1 / (1 + sq)) - (1 - sq) / (1 - q)))

    def test_need(self):
        with self.assertRaises(check.CheckFailure):
            check.need(False, "x")
        check.need(True, "x")

    def test_model_metric_at_point(self):
        check._MODEL.clear()
        g = check.gauged_model().metric()
        x, lam = check.x, check.lam
        expect = sp.zeros(3, 3)
        for i in range(2):
            for j in range(2):
                expect[i, j] = lam * int(i == j) + x * check.hs[i][j]
        expect[2, 2] = x * (1 + x)
        self.assertTrue(all(check.is_zero(g[a, b] - expect[a, b])
                            for a in range(3) for b in range(3)))
        check._MODEL.clear()

    def test_S_contraction_rejects_other_coefficients(self):
        # a_P + 3 b_P^2 holds; a_P + 2 b_P^2 must not
        P = check.herm_generic("P", 3)
        u1, u2 = check.cvec("u", 3), check.cvec("v", 3)
        HS = check.H_of(check.S_of(P), u1, u2)
        a, b = check.a_of(P, u1, u2), check.b_of(P, u1, u2)
        self.assertEqual(sp.expand(HS - a - 3 * b ** 2), 0)
        self.assertNotEqual(sp.expand(HS - a - 2 * b ** 2), 0)


class Errors(unittest.TestCase):
    def test_implementation_error_is_not_a_verdict(self):
        # an exception that is not a CheckFailure must give exit 2 and
        # RESULT: error, never a clean rejection (AI review finding 6)
        saved = list(check.ITEMS)

        def broken():
            raise RuntimeError("injected")
        try:
            check.ITEMS[:] = [(i, broken if i == "P08" else f) for i, f in saved]
            check.ERRORS.clear()
            status, out = run_main(["--negative-control", "E-equals-3h", "--only", "P08"])
        finally:
            check.ITEMS[:] = saved
            check.ERRORS.clear()
        self.assertEqual(status, 2)
        self.assertIn("RESULT: error", out)

    def test_focused_run(self):
        status, out = run_main(["--only", "P11"])
        self.assertEqual(status, 0)
        self.assertIn("P11 holds", out)
        self.assertIn("RESULT: holds", out)


class Ledger(unittest.TestCase):
    def test_ledger_matches_order(self):
        data = json.loads((HERE / "identities.json").read_text())
        ids = [it["id"] for it in data["checked"]]
        self.assertEqual(ids, check.ORDER)
        self.assertEqual(data["counts"]["checked"], len(check.ORDER))
        self.assertTrue(all(it["result"] == "holds" for it in data["checked"]))
        self.assertEqual([i for i, _ in check.ITEMS], check.ORDER)


class Runs(unittest.TestCase):
    def test_normal_run(self):
        status, out = run_main([])
        self.assertEqual(status, 0, out)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)
        self.assertIn("RESULT: holds", out)
        self.assertEqual(out, (HERE / "output.txt").read_text())

    def test_controls_fail(self):
        expected = {
            "fourth-derivative-5x": {"C01", "C05", "C06", "C09"},
            "gauge-pure-second": {"C03", "C04"},
            "D-coefficient-x": {"C06", "C09", "C10", "P10", "P16"},
            "E-equals-3h": {"P01", "P08"},
            "vertical-same-orientation": {"P01", "P08"},
            "S-contraction-2b": {"C13", "C17", "C18", "P17"},
        }
        for control, must in expected.items():
            with self.subTest(control=control):
                status, out = run_main(["--negative-control", control])
                self.assertEqual(status, 1)
                self.assertIn("RESULT: fails", out)
                line = [ln for ln in out.splitlines() if ln.startswith("# not holding:")]
                self.assertEqual(len(line), 1)
                failed = set(line[0].split(":", 1)[1].split())
                self.assertEqual(must, failed)
        # the gauge change is a holomorphic coordinate change: the tensor
        # identity itself keeps holding
        status, out = run_main(["--negative-control", "gauge-pure-second"])
        self.assertIn("C09 holds", out)


if __name__ == "__main__":
    unittest.main()
