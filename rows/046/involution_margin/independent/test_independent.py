"""Tests for independent_check.py (family 046 involution and margin).

Run from this directory:  python3 -B -m unittest test_independent -v
"""

import hashlib
import os
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "independent_check.py")
sys.path.insert(0, HERE)

import independent_check as ic  # noqa: E402

CONTROLS = ["even-shift", "odd-complement", "d-no-shift",
            "t-quarter", "t-6-25", "drop-block"]


def run_script(*args, optimize=False):
    cmd = [sys.executable, "-B"] + (["-O"] if optimize else []) + [SCRIPT] + list(args)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, env=env)


def sha_line(stdout):
    lines = [line for line in stdout.splitlines() if line.startswith("summary_sha256 = ")]
    if len(lines) != 1:
        raise AssertionError("expected exactly one summary_sha256 line")
    return lines[0].split(" = ", 1)[1]


class TestRuns(unittest.TestCase):

    def test_default_run_holds(self):
        for optimize in (False, True):
            proc = run_script(optimize=optimize)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            lines = proc.stdout.splitlines()
            self.assertEqual(lines[-1], "RESULT: holds")
            self.assertFalse([line for line in lines if line.startswith("FAIL")])

    def test_hash_is_stable_and_matches_json(self):
        first = run_script()
        second = run_script(optimize=True)
        self.assertEqual(first.stdout, second.stdout)
        digest = sha_line(first.stdout)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "summary.json")
            third = run_script("--summary-json", path)
            self.assertEqual(third.returncode, 0, third.stderr)
            with open(path, "rb") as handle:
                payload = handle.read()
        self.assertEqual(hashlib.sha256(payload).hexdigest(), digest)
        self.assertEqual(sha_line(third.stdout), digest)
        recorded = os.path.join(HERE, "output.txt")
        if os.path.exists(recorded):
            with open(recorded, encoding="utf-8") as handle:
                self.assertEqual(handle.read(), first.stdout)

    def test_negative_controls_fail(self):
        for control in CONTROLS:
            for optimize in (False, True):
                with self.subTest(control=control, optimize=optimize):
                    proc = run_script("--negative-control", control, optimize=optimize)
                    self.assertEqual(proc.returncode, 1, proc.stderr)
                    lines = proc.stdout.splitlines()
                    self.assertEqual(lines[-1], "RESULT: fails")
                    self.assertTrue([line for line in lines if line.startswith("FAIL: ")])

    def test_unexpected_error_exits_2_without_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad = os.path.join(tmp, "missing-dir", "summary.json")
            proc = run_script("--summary-json", bad)
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("RESULT:", proc.stdout)

    def test_unknown_control_exits_2(self):
        proc = run_script("--negative-control", "no-such-control")
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("RESULT:", proc.stdout)


class TestHandValues(unittest.TestCase):
    """Values derived by hand, independently of the script's code paths."""

    @classmethod
    def setUpClass(cls):
        cls.summary = ic.build_summary()

    def test_polynomials(self):
        pol = self.summary["polynomials"]
        # Per block t(1+t+t^2+t^3)^2 = t + 2t^2 + 3t^3 + 4t^4 + 3t^5 + 2t^6 + t^7.
        self.assertEqual(pol["P"], [0, 3, 6, 9, 12, 9, 6, 3])
        # Per block weights 1,2,3,4,3,4,5,6.
        self.assertEqual(pol["G"], [0, 3, 3, 6, 6, 3, 3])
        self.assertEqual(pol["relator_cost"], [0, 0, 3, 3, 6, 6, 3, 3])
        self.assertEqual(self.summary["assembly"]["relator_weights"],
                         sorted([1, 2, 3, 4, 3, 4, 5, 6] * 3))

    def test_G_at_paper_t(self):
        mar = self.summary["margin"]
        # G = 3 * 49 * 249 * 42401^2 / (200^2 * 40000^2); 42401^2 = 1797844801.
        self.assertEqual(mar["G"], "65806513251003/64000000000000")
        # 257/250 = 65792000000000/64000000000000.
        self.assertEqual(mar["margin_G_minus_257_250"], "14513251003/64000000000000")
        # 1 + 1/50 - G = (65280000000000 - 65806513251003)/64000000000000.
        self.assertEqual(mar["expression"], "-526513251003/64000000000000")
        self.assertEqual(mar["lower_bound"], "102817827/100000000")
        self.assertEqual(mar["t_sq"], "2401/40000")
        self.assertEqual(mar["margin_t_sq_minus_3_50"], "1/40000")

    def test_G_quarter(self):
        # 3/4 * 5/4 * (17/16)^2 = 4335/4096.
        self.assertEqual(self.summary["thresholds"]["G_quarter"], "4335/4096")

    def test_monodromy_J(self):
        # 97 t (4t)^J/(1-4t) = (97*49/4)(49/50)^J < 1/100  <=>  50^J > 118825 * 49^J.
        j = self.summary["margin"]["monodromy_J_min"]
        self.assertTrue(50 ** j > 118825 * 49 ** j)
        self.assertFalse(50 ** (j - 1) > 118825 * 49 ** (j - 1))

    def test_square_root_bracket(self):
        # k^2 < 0.06 * 10^24 <= (k+1)^2.
        k = self.summary["thresholds"]["t_sq_eq_3_50"]
        self.assertTrue(k * k < 6 * 10 ** 22 <= (k + 1) * (k + 1))

    def test_brackets_against_definition(self):
        thr = self.summary["thresholds"]
        G = self.summary["polynomials"]["G"]

        def g(x):
            return sum(c * x ** i for i, c in enumerate(G))

        s = 10 ** 12
        for key, c in (("G_eq_1", Fraction(1)), ("G_eq_51_50", Fraction(51, 50)),
                       ("G_eq_257_250", Fraction(257, 250))):
            k = thr[key]
            self.assertTrue(g(Fraction(k, s)) < c <= g(Fraction(k + 1, s)), key)
        k = thr["bound_route"]

        def bound(x):
            return 3 * x * (1 + x) * Fraction(2809, 2500)

        self.assertTrue(bound(Fraction(k, s)) < Fraction(257, 250) <= bound(Fraction(k + 1, s)))

    def test_sigma_and_d_spot_values(self):
        by_class = {tuple(rec["b"]): rec for rec in self.summary["classes"]}
        self.assertEqual(len(by_class), 12)
        # b = (1,0): sigma(1) = 1 + xi (mask 1 + 16); sigma(xi) = (1+xi)(xi+xi^2+xi^3) = xi.
        self.assertEqual(by_class[(1, 0)]["sigma"][0], 17)
        self.assertEqual(by_class[(1, 0)]["sigma"][4], 16)
        # b = (1,1): d(1) = xi + eta (mask 18); u = xi + eta.
        self.assertEqual(by_class[(1, 1)]["d"][0], 18)
        self.assertEqual(by_class[(1, 1)]["u"], 18)
        # b = (1,1): complements for v = xi and v = eta, skipping v = u.
        self.assertEqual([e["v"] for e in by_class[(1, 1)]["complements"]], [16, 2])
        # b = (0,1), v = xi: C = 1, xi, xi^2, xi^3, eta^2, xi eta^2, xi^2 eta^2, xi^3 eta^2.
        entry = by_class[(0, 1)]["complements"][0]
        self.assertEqual(entry["C"], [1, 16, 256, 4096, 4, 64, 1024, 16384])
        self.assertEqual(entry["weights"], [1, 2, 3, 4, 3, 4, 5, 6])

    def test_counts(self):
        cnt = self.summary["counts"]
        self.assertEqual(cnt["excluded_points"], 5)
        self.assertEqual(cnt["collisions"], 24)
        self.assertEqual(cnt["schreier_rank_K"], 97)
        self.assertEqual(cnt["rank_from_euler"], 97)
        self.assertEqual(cnt["euler_T"], -6)

    def test_revision2_assembly(self):
        asm = self.summary["assembly"]
        self.assertEqual(asm["quotient_rank"], 24)
        self.assertEqual(asm["involution_quotient_rank"], 24)
        self.assertEqual(self.summary["counts"]["rank_Pi_pair"], 24)
        for rec in self.summary["classes"]:
            self.assertEqual(len(rec["complements"]), 2)
            for entry in rec["complements"]:
                self.assertEqual(entry["rank_relators"], 8)

    def test_revision2_drop_block(self):
        summary = ic.build_summary("drop-block")
        # Blocks 0, 1 keep 16 - 8 generators each; block 2 keeps all 16.
        self.assertEqual(summary["assembly"]["quotient_rank"], 32)
        self.assertEqual(summary["assembly"]["involution_quotient_rank"], 24)
        thr = summary["thresholds"]
        # G = 2t(1+t)(1+t^2)^2 has G(1/4) = 2/3 * 4335/4096 = 1445/2048 < 1.
        self.assertEqual(thr["G_quarter"], "1445/2048")
        for key in ("G_eq_1", "G_eq_51_50", "G_eq_257_250"):
            self.assertIsNone(thr[key])
        self.assertFalse(thr["paper_t_inside"])

    def test_revision2_even_shift(self):
        summary = ic.build_summary("even-shift")
        rec = summary["classes"][-1]
        self.assertEqual(rec["b"], [2, 0])
        # u = 0, so no linear form is removed: three complement entries.
        self.assertEqual([e["v"] for e in rec["complements"]], [16, 2, 18])
        self.assertIn("complement forms = linear forms without u, exactly 2",
                      ic.class_failures(rec))
        # For b = (2,0), v = xi: C = 1, xi, xi^2, xi^3, 0, 0, 0, 0 and
        # (sigma + id) maps them to xi^2, xi^2, 0, 0 (sigma(xi) = (1+xi^2)
        # (xi+xi^2+xi^3) = xi + xi^2), so rank 1 and 3 * (16 - 1) = 45.
        self.assertEqual(rec["complements"][0]["rank_relators"], 1)
        self.assertEqual(min(e["rank_relators"] for e in rec["complements"]), 1)
        self.assertEqual(summary["assembly"]["quotient_rank"], 45)

    def test_revision3_one_class_run_is_rejected(self):
        summary = ic.build_summary(classes_override=[(1, 1)])
        checks = ic.evaluate_checks(summary)
        failed = [text for passed, text in checks if not passed]
        self.assertTrue(any(text.startswith("coverage: the per-class records") for text in failed))
        self.assertTrue(any(text.startswith("coverage: the set of record classes") for text in failed))
        self.assertFalse(all(passed for passed, _ in checks))

    def test_revision3_reordered_classes_are_rejected(self):
        summary = ic.build_summary(classes_override=list(reversed(ic.ODD_CLASSES)))
        checks = dict((text.split(" (")[0], passed) for passed, text in ic.evaluate_checks(summary))
        # The set still matches the lattice, but the order does not.
        self.assertFalse(checks["coverage: the per-class records are the 12 odd classes in the conventional order"])
        self.assertTrue(checks["coverage: the set of record classes equals the lattice shift classes -2v"])

    def test_revision3_involution_quotient_is_worst_case(self):
        summary = ic.build_summary("even-shift")
        # quotient_dim is 8 for each odd class and 16 - 6 = 10 for b = (2,0): max 10.
        self.assertEqual(summary["classes"][-1]["quotient_dim"], 10)
        self.assertEqual(summary["assembly"]["involution_quotient_rank"], 30)
        failed = [text for passed, text in ic.evaluate_checks(summary) if not passed]
        self.assertTrue(any(text.startswith("assembly: for each choice (b, v)") for text in failed))

    def test_bracket_none_outside_range(self):
        def square(x):
            return x * x

        self.assertIsNone(ic.decimal_bracket(square, Fraction(1, 10)))  # > f(1/4)
        self.assertIsNone(ic.decimal_bracket(square, Fraction(0)))      # f(0) = c
        self.assertEqual(ic.decimal_bracket(square, Fraction(1, 16)), 249999999999)

    def test_rank_helper(self):
        self.assertEqual(ic.rank_of([[1, 1, 0], [0, 1, 1], [1, 0, 1]], 3), 2)
        self.assertEqual(ic.null_space([[1, 1], [1, 1]], 2), [[1, 1]])


if __name__ == "__main__":
    unittest.main()
