"""Tests for check.py (row 046 Frattini involution algebra and margin)."""

import io
import os
import subprocess
import sys
import unittest
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import check  # noqa: E402


def run_quiet(control=None):
    return check.run(control, stream=io.StringIO())


class TestRing(unittest.TestCase):
    def test_truncation(self):
        xi3 = check.power(check.XI, 3)
        self.assertEqual(check.mul(xi3, check.XI), 0)
        self.assertEqual(check.power(check.XI, 4), 0)
        self.assertEqual(check.power(check.ETA, 0), check.ONE)

    def test_inverse_of_shift(self):
        self.assertEqual(check.mul(check.X, check.X_INV), check.ONE)
        self.assertEqual(check.mul(check.Y, check.Y_INV), check.ONE)
        self.assertEqual(check.XS, 0b1000100010000)   # xi + xi^2 + xi^3

    def test_rank_and_kernel(self):
        self.assertEqual(check.rank([1, 2, 3]), 2)
        self.assertEqual(check.rank([]), 0)
        zero = [0] * check.DIM
        self.assertEqual(len(check.kernel(zero)), check.DIM)
        self.assertEqual(check.kernel(check.identity()), [])

    def test_lowest_part(self):
        x = check.XI ^ check.mul(check.XI, check.ETA)   # weights 2 and 3
        self.assertEqual(check.lowest_part(x), (2, check.XI))


class TestInvolution(unittest.TestCase):
    def test_sigma_of_one_is_shift(self):
        sigma = check.sigma_matrix((1, 0))
        self.assertEqual(sigma[0], check.X)

    def test_d_matches_formula_for_every_odd_class(self):
        for b in check.ODD_CLASSES:
            s_plus = check.add(check.sigma_matrix(b), check.identity())
            self.assertEqual(check.weight_one_part(s_plus), check.formula_d(b))

    def test_even_class_has_fixed_points(self):
        report = check.Report()
        entry, ok = check.class_data((0, 0), None, report)
        self.assertFalse(ok)
        self.assertEqual(entry["fixed_points"], 4)
        self.assertEqual(entry["u"], 0)

    def test_each_odd_class_passes(self):
        for b in check.ODD_CLASSES:
            entry, ok = check.class_data(b, None, check.Report())
            self.assertTrue(ok, b)
            self.assertEqual(len(entry["complements"]), 2)


class TestPolynomials(unittest.TestCase):
    def test_closed_forms(self):
        _, summary = run_quiet()
        polys = summary["polynomials"]
        self.assertEqual(polys["G"], [0, 3, 3, 6, 6, 3, 3])
        self.assertEqual(polys["P"], [0, 3, 6, 9, 12, 9, 6, 3])
        self.assertEqual(check.poly_mul(check.ONE_PLUS_T, polys["G"]),
                         polys["P"])

    def test_poly_helpers(self):
        self.assertEqual(check.poly_mul([], [1]), [])
        self.assertEqual(check.poly_add([1, 1], [-1, -1]), [])
        self.assertEqual(check.poly_eval([0, 1], Fraction(1, 3)),
                         Fraction(1, 3))


class TestMargin(unittest.TestCase):
    def test_exact_values(self):
        _, summary = run_quiet()
        m = summary["margin"]
        self.assertEqual(m["G"], "65806513251003/64000000000000")
        self.assertEqual(m["lower_bound"], "102817827/100000000")
        self.assertEqual(m["margin_t_sq_minus_3_50"], "1/40000")
        self.assertEqual(m["monodromy_J_min"], 579)

    def test_j_min_is_least(self):
        t = check.PAPER_T
        cost = lambda j: 97 * t * (4 * t) ** j / (1 - 4 * t)
        self.assertLess(cost(579), Fraction(1, 100))
        self.assertGreaterEqual(cost(578), Fraction(1, 100))

    def test_brackets(self):
        _, summary = run_quiet()
        th = summary["thresholds"]
        G = summary["polynomials"]["G"]
        for key, c in (("G_eq_1", 1), ("G_eq_51_50", Fraction(51, 50)),
                       ("G_eq_257_250", Fraction(257, 250))):
            k = th[key]
            self.assertLess(check.poly_eval(G, Fraction(k, check.SCALE)), c)
            self.assertGreaterEqual(
                check.poly_eval(G, Fraction(k + 1, check.SCALE)), c)
        self.assertEqual(th["G_quarter"], "4335/4096")

    def test_bracket_reports_missing_root(self):
        self.assertIsNone(check.bracket(lambda t: t, Fraction(1)))
        self.assertIsNone(check.bracket(lambda t: t + 1, Fraction(1)))
        self.assertEqual(check.bracket(lambda t: t, Fraction(1, 8)),
                         check.SCALE // 8 - 1)

    def test_one_class_run_is_rejected(self):
        original = check.ODD_CLASSES
        try:
            check.ODD_CLASSES = original[:1]
            report, _ = run_quiet()
        finally:
            check.ODD_CLASSES = original
        failed = [l for l in report.lines if l.startswith("FAIL")]
        self.assertTrue(any("cover exactly the 12 odd classes" in l
                            for l in failed), failed)

    def test_drop_block_quotient_rank(self):
        _, summary = run_quiet("drop-block")
        self.assertEqual(summary["assembly"]["quotient_rank"], 32)
        self.assertEqual(summary["assembly"]["involution_quotient_rank"], 24)
        self.assertIsNone(summary["thresholds"]["G_eq_1"])


class TestCounts(unittest.TestCase):
    def test_counts(self):
        _, summary = run_quiet()
        c = summary["counts"]
        self.assertEqual(c["schreier_rank_K"], 97)
        self.assertEqual(c["excluded_points"], 5)
        self.assertEqual(c["collisions"], 24)
        self.assertEqual(len(c["shift_classes"]), 12)


class TestDriver(unittest.TestCase):
    def test_paper_parameters_hold(self):
        report, _ = run_quiet()
        self.assertEqual(report.failed, 0, [l for l in report.lines
                                            if l.startswith("FAIL")])

    def test_controls_fail_in_both_modes(self):
        for control in check.CONTROLS:
            for flags in ([], ["-O"]):
                proc = subprocess.run(
                    [sys.executable, *flags, os.path.join(HERE, "check.py"),
                     "--negative-control", control],
                    capture_output=True, text=True)
                self.assertEqual(proc.returncode, 1, (control, flags))
                self.assertTrue(proc.stdout.endswith("RESULT: fails\n"))

    def test_controls_in_process(self):
        for control in check.CONTROLS:
            report, _ = run_quiet(control)
            self.assertGreater(report.failed, 0, control)

    def test_main_writes_summary(self):
        import contextlib
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "summary.json")
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                status = check.main(["--summary-json", path])
            with open(path, "rb") as handle:
                data = handle.read()
        _, summary = run_quiet()
        self.assertEqual(data, check.summary_bytes(summary))
        self.assertEqual(status, 0)
        self.assertTrue(buf.getvalue().endswith("RESULT: holds\n"))
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.main(["--negative-control", "t-6-25"]), 1)

    def test_summary_is_deterministic(self):
        _, a = run_quiet()
        _, b = run_quiet()
        self.assertEqual(check.summary_bytes(a), check.summary_bytes(b))


if __name__ == "__main__":
    unittest.main()
