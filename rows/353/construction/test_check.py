"""Unit tests for check.py (family 353).  Run from the packet directory:

    uv run --no-project --python 3.13 --with-requirements requirements.txt \
        python -m unittest -q test_check
"""

import contextlib
import io
import unittest

import sympy as sp

import check

Q = sp.Rational


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class Helpers(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None

    def test_fmt(self):
        self.assertEqual(check.fmt(Q(-11, 9)), "-11/9")
        self.assertEqual(check.fmt(Q(66, 2)), "33")
        self.assertEqual(check.fmt(0), "0")

    def test_univariate_nonneg(self):
        x = sp.Symbol("x")
        self.assertTrue(check.univariate_nonneg(x * (11 - x), x, 0, Q(33, 7)))
        self.assertFalse(check.univariate_nonneg(x * (11 - x), x, 0, 12))
        self.assertTrue(check.univariate_nonneg((x - 1) ** 2, x, 0, 2))
        self.assertFalse(check.univariate_nonneg((x - 1) ** 3, x, 0, 2))
        self.assertFalse(check.univariate_nonneg(-x ** 2 + x - Q(1, 5), x, 0, 1))

    def test_root_gt(self):
        # roots of B^2 - 3 B + 1: (3 +- sqrt 5)/2 = 2.618..., 0.381...
        b, disc = Q(-3), Q(5)
        self.assertTrue(check.root_gt(b, disc, 1, Q(5, 2)))
        self.assertFalse(check.root_gt(b, disc, 1, Q(27, 10)))
        self.assertTrue(check.root_gt(b, disc, -1, Q(3, 10)))
        self.assertFalse(check.root_gt(b, disc, -1, Q(2, 5)))

    def test_univariate_nonneg_many_even_roots(self):
        # AI review reproducer: nonnegative with a double root at every one of
        # the 63 old sample points
        x = sp.Symbol("x")
        p = sp.prod([(x - j) ** 2 for j in range(1, 64)])
        self.assertTrue(check.univariate_nonneg(p, x, 0, 64))
        self.assertFalse(check.univariate_nonneg(-p, x, 0, 64))

    def test_root_lt(self):
        # roots of (B - 1)(B - 3) = B^2 - 4 B + 3: 1 and 3
        b, disc = Q(-4), Q(4)
        self.assertFalse(check.root_lt(b, disc, -1, 1))   # 1 < 1 is false
        self.assertTrue(check.root_lt(b, disc, -1, Q(3, 2)))
        self.assertFalse(check.root_lt(b, disc, 1, 3))
        self.assertTrue(check.root_lt(b, disc, 1, 4))
        self.assertFalse(check.root_gt(b, disc, 1, 3))
        self.assertTrue(check.root_gt(b, disc, -1, Q(1, 2)))

    def test_jet_zero_rejects(self):
        J = check.jet(1)
        self.assertTrue(check.Jet.zero(J, check.U ** 2 - J.F0 ** 2 - check.t ** 2))
        self.assertFalse(check.Jet.zero(J, check.U - J.F0))
        self.assertFalse(check.Jet.zero(J, check.U * check.t))

    def test_sym_zero_rejects(self):
        g = sp.Symbol("gamma", positive=True)
        P = sp.Symbol("P", positive=True)
        self.assertTrue(check.sym_zero(P ** (-g) * P - P ** (1 - g)))
        self.assertFalse(check.sym_zero(P ** (-g) - P ** (1 - g)))
        # AI review reproducer: distinct arguments must not collapse
        r = sp.Symbol("r", positive=True)
        f = sp.Function("f")
        self.assertFalse(check.sym_zero(f(2 * r) - f(r)))
        self.assertFalse(check.sym_zero(sp.diff(f(2 * r), r) - 2 * sp.diff(f(r), r)))
        self.assertTrue(check.sym_zero(f(r) * f(2 * r) - f(2 * r) * f(r)))

    def test_stationary_structure(self):
        q9, _, _ = check.stationary_quadratic(9)
        self.assertEqual(sp.roots(q9.as_expr(), check.B_), {Q(7, 2): 2})
        self.assertEqual(check.interior_stationary(8), [])
        self.assertEqual(len(check.interior_stationary(9)), 1)
        self.assertEqual(len(check.interior_stationary(10)), 2)
        for mm in range(2, 9):
            self.assertEqual(check.interior_stationary(mm), [], mm)

    def test_face_forms(self):
        self.assertEqual(check.face_form(0), [Q(9, 2), 0])
        self.assertEqual(check.face_form(1), [Q(7, 2), Q(147, 11)])
        self.assertEqual(check.face_form(2), [Q(44, 7), Q(132, 49)])

    def test_face_form_detects_perturbation(self):
        check.CONTROL = "corner-perturbed"
        try:
            with self.assertRaises(check.CheckFailure):
                check.face_form(1)
        finally:
            check.CONTROL = None


class FullRun(unittest.TestCase):
    def test_normal_run_matches_pin(self):
        status, out = run_main([])
        self.assertEqual(status, 0, out)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)
        self.assertTrue(out.rstrip().endswith("RESULT: holds"))
        for ident in check.ORDER:
            self.assertIn(f"\n{ident} holds\n", out)

    def test_face_signs(self):
        for i, u in enumerate(check.box_upper()):
            self.assertTrue(check.face_sign_ok(i, u, 1))
            self.assertTrue(check.face_sign_ok(i, 0, -1))
        check.CONTROL = "corner-perturbed"
        try:
            self.assertFalse(check.face_sign_ok(1, check.box_upper()[1], 1))
        finally:
            check.CONTROL = None

    def test_box_control_fails(self):
        status, out = run_main(["--negative-control", "d-bound-12"])
        self.assertEqual(status, 1)
        self.assertIn("B02 fails", out)
        self.assertTrue(out.rstrip().endswith("RESULT: fails"))
        check.CONTROL = None


if __name__ == "__main__":
    unittest.main()
